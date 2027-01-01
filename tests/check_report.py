#!/usr/bin/env python3
"""Static checks for the analysis report, the R scripts and the Nextflow modules.

    python3 tests/check_report.py

Exits non-zero if anything fails, so it can gate a commit or a CI job.

Why this exists: the report is rendered by the very last process of a pipeline
run, inside a container. A mistake in it is not visible until every expensive
stage has already completed, and some mistakes do not fail the render at all --
they quietly produce a broken document. Each check below corresponds to a bug
that actually shipped.

  1. Non-ASCII in emitted code.  The rendering container runs in the C locale,
     where R escapes any non-ASCII byte to "<U+XXXX>" on output. This is not
     specific to raw HTML: it hit a cat() call, a DT table caption and a plotly
     facet label, so anything R emits has to stay ASCII. Use an HTML entity
     (&mdash;) where the output is HTML, and a plain ASCII character where it is
     text drawn inside a plot.

  2. R chunk syntax.  At R's top level a statement ends at the newline after an
     `if` body, so an `else` that starts the next line never parses. This broke
     rendering twice, and only at the end of a full run.

  3. Raw-HTML block balance.  The report carries one ```{=html} block holding
     its CSS and a small script. An unbalanced brace or <style> tag silently
     mangles the page rather than erroring.

  4. Chunk gates.  Every `eval=` option must name a variable the document
     defines, or the chunk silently never runs.

  5. Module heredocs.  Nextflow strips a script block's COMMON leading
     whitespace, so one line at column 0 leaves `<<-END_VERSIONS` unable to
     match its terminator. versions.yml then comes out malformed, the aggregated
     software_versions.yml becomes invalid YAML, and MULTIQC fails a long way
     from the cause. Shipped twice.
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # tests/ sits at the repo root
QMD = os.path.join(ROOT, "assets", "analysis_report.qmd")
R_SCRIPTS = os.path.join(ROOT, "assets")
MODULES = os.path.join(ROOT, "modules", "local")

failures = []


def report(label, ok, detail=""):
    print(f"  {'PASS' if ok else 'FAIL'}  {label}" + (f"  {detail}" if detail and not ok else ""))
    if not ok:
        failures.append(label)


def emitted_code(line):
    """The part of a line that R will execute, i.e. not a whole-line comment.

    Deliberately crude: a '#' inside a string literal would truncate the line
    early, which can only ever *miss* a problem, never invent one. The check is
    a guard, not a parser.
    """
    stripped = line.lstrip()
    if stripped.startswith("#"):
        return ""
    return line.split("#", 1)[0]


def check_non_ascii(path, chunks=None):
    """Non-ASCII inside code that R will emit. Comments are fine -- they only
    ever appear in the folded source view."""
    bad = []
    if chunks is None:
        blocks = [("", open(path, encoding="utf-8").read())]
    else:
        blocks = chunks
    for name, body in blocks:
        for i, line in enumerate(body.split("\n"), 1):
            chars = sorted({c for c in emitted_code(line) if ord(c) >= 128})
            if chars:
                where = f"{name}:{i}" if name else f"line {i}"
                codes = " ".join(f"U+{ord(c):04X} ({c})" for c in chars)
                bad.append((where, codes, line.strip()[:88]))
    return bad


def gate_exprs(src):
    """Every chunk's complete `eval=` expression.

    Scans forward from each `eval=` tracking bracket depth, so the expression
    ends at the comma or closing brace that ends the option rather than at the
    first punctuation. `eval=(a && b), fig.width=9` yields "(a && b)".
    """
    out = []
    for m in re.finditer(r"eval\s*=\s*", src):
        i = m.end()
        depth = 0
        while i < len(src):
            c = src[i]
            if c in "([":
                depth += 1
            elif c in ")]":
                if depth == 0:
                    break
                depth -= 1
            elif c == "\n" or (depth == 0 and c in ",}"):
                break
            i += 1
        out.append(src[m.end():i])
    return out


def check_heredocs():
    """Every `<<-` heredoc terminator must survive Nextflow's stripIndent().

    Nextflow removes the COMMON leading whitespace from a script block. One line
    at column 0 makes that common indent zero, so nothing is stripped -- and
    `<<-` strips tabs, not spaces, so a space-indented terminator then never
    matches. The heredoc runs to EOF: versions.yml comes out indented with a
    literal END_VERSIONS inside it, the aggregated software_versions.yml becomes
    invalid YAML, and MULTIQC dies with a ScannerError far from the cause.

    This has shipped twice -- multiqc.nf documents it and works around it by
    going flush-left throughout, and rmats.nf reintroduced it during the C3 fix.
    """
    problems, checked = [], 0
    if not os.path.isdir(MODULES):
        return problems, checked

    for fname in sorted(os.listdir(MODULES)):
        if not fname.endswith(".nf"):
            continue
        checked += 1
        lines = open(os.path.join(MODULES, fname), encoding="utf-8").read().split("\n")

        # Collect each triple-quoted script block.
        blocks, i = [], 0
        while i < len(lines):
            if lines[i].strip() == '"""':
                body, i = [], i + 1
                while i < len(lines) and lines[i].strip() != '"""':
                    body.append(lines[i])
                    i += 1
                blocks.append(body)
            i += 1

        for body in blocks:
            content = [l for l in body if l.strip()]
            if not content:
                continue
            common = min(len(l) - len(l.lstrip()) for l in content)
            for n, line in enumerate(body):
                # multiqc.nf's own note about this trap contains the literal
                # text "<<- strips tabs, not spaces".
                if line.lstrip().startswith("#"):
                    continue
                m = re.search(r"<<-\s*(\w+)", line)
                if not m:
                    continue
                delim = m.group(1)
                term = next((len(l) - len(l.lstrip())
                             for l in body[n + 1:] if l.strip() == delim), None)
                if term is None:
                    problems.append(f"{fname}: <<-{delim} has no terminator")
                elif term - common != 0:
                    problems.append(
                        f"{fname}: <<-{delim} terminator keeps {term - common} space(s) "
                        f"after stripIndent (block common indent {common}) -- the heredoc "
                        f"will not terminate")
    return problems, checked


def main():
    src = open(QMD, encoding="utf-8").read()
    chunks = [((o.strip().split(",")[0] or f"chunk{n}").strip(), b)
              for n, (o, b) in enumerate(
                  re.findall(r"^```\{r([^}]*)\}\n(.*?)^```", src, re.S | re.M), 1)]
    raw = re.findall(r"^```\{=html\}\n(.*?)^```", src, re.S | re.M)

    print(f"analysis_report.qmd: {len(chunks)} R chunk(s), {len(raw)} raw-html block(s)\n")

    # ---- 1. non-ASCII ------------------------------------------------------
    print("non-ASCII in emitted code")
    bad = check_non_ascii(QMD, chunks)
    for f in sorted(os.listdir(R_SCRIPTS)):
        if f.endswith(".R"):
            p = os.path.join(R_SCRIPTS, f)
            bad += [(f"{f}:{w.split()[-1]}", c, l)
                    for w, c, l in check_non_ascii(p)]
    report("no non-ASCII reaches R output", not bad)
    for where, codes, line in bad:
        print(f"        {where}  {codes}")
        print(f"          {line}")

    # ---- 1b. non-ASCII in rendered text ------------------------------------
    # The check above covers code R executes. It missed an em dash in a MultiQC
    # section name, which reached the report heading as raw bytes, because
    # nothing here looked at the document's own prose or at multiqc_config.yml.
    # Both are rendered, so both have to stay ASCII for the same reason: use an
    # HTML entity, or plain punctuation.
    print("\nnon-ASCII in rendered text")
    prose = re.sub(r"^```.*?^```", "", src, flags=re.S | re.M)
    text_bad = []
    for i, line in enumerate(prose.split("\n"), 1):
        chars = sorted({c for c in line if ord(c) >= 128})
        if chars:
            text_bad.append(("analysis_report.qmd prose", chars, line.strip()[:88]))
    mqc = os.path.join(ROOT, "assets", "multiqc_config.yml")
    if os.path.exists(mqc):
        for i, line in enumerate(open(mqc, encoding="utf-8").read().split("\n"), 1):
            chars = sorted({c for c in line if ord(c) >= 128})
            if chars:
                text_bad.append((f"multiqc_config.yml:{i}", chars, line.strip()[:88]))
    report("no non-ASCII in report prose or MultiQC config", not text_bad)
    for where, chars, line in text_bad:
        print(f"        {where}  " + " ".join(f"U+{ord(c):04X} ({c})" for c in chars))
        print(f"          {line}")

    # ---- 2. chunk syntax ---------------------------------------------------
    print("\nR chunk syntax")
    rscript = shutil.which("Rscript")
    if not rscript:
        report("Rscript available to parse chunks", False,
               "-- install R, or run this where R is present")
    else:
        broken = []
        for name, body in chunks:
            with tempfile.NamedTemporaryFile("w", suffix=".R", delete=False,
                                             encoding="utf-8") as fh:
                fh.write(body)
                tmp = fh.name
            r = subprocess.run([rscript, "-e", f'invisible(parse("{tmp}"))'],
                               capture_output=True, text=True)
            os.unlink(tmp)
            if r.returncode != 0:
                broken.append((name, r.stderr.strip().splitlines()[:3]))
        report(f"all {len(chunks)} chunks parse", not broken)
        for name, err in broken:
            print(f"        {name}")
            for line in err:
                print(f"          {line}")

        # The scripts themselves, not only the report's chunks. They were
        # scanned for non-ASCII above and never parsed, so a syntax error in
        # assets/deseq2.R reached a run and failed the step that used it,
        # minutes in, with an R parse error and nothing said here.
        scripts = sorted(f for f in os.listdir(R_SCRIPTS) if f.endswith(".R"))
        unparsed = []
        for f in scripts:
            p = os.path.join(R_SCRIPTS, f).replace("\\", "/")
            r = subprocess.run([rscript, "-e", f'invisible(parse("{p}"))'],
                               capture_output=True, text=True)
            if r.returncode != 0:
                unparsed.append((f, r.stderr.strip().splitlines()[:3]))
        report(f"all {len(scripts)} R scripts parse", not unparsed)
        for f, err in unparsed:
            print(f"        {f}")
            for line in err:
                print(f"          {line}")

    # ---- 3. raw-html balance ----------------------------------------------
    print("\nraw HTML block")
    html = "".join(raw)
    report("braces balanced", html.count("{") == html.count("}"),
           f"-- {html.count('{')} open / {html.count('}')} close")
    report("<style> tags balanced", html.count("<style>") == html.count("</style>"))
    report("<script> tags balanced", html.count("<script>") == html.count("</script>"))

    # ---- 4. chunk gates ----------------------------------------------------
    print("\nchunk eval= gates")
    # Every name in the gate, not just the first. A compound gate such as
    # eval=(have_rmats && rmats_ok) hides its second condition from a regex that
    # stops at the first identifier, which is exactly where an undefined gate
    # would sit: the outer have_* is always defined in setup, the inner flag is
    # the one that gets forgotten. A chunk gated on an undefined variable does
    # not error, it silently never runs.
    #
    # An identifier immediately followed by '(' is a function call, not a gate
    # variable. Taking every identifier reported `length` as undefined from
    # eval=(have_dtu && length(dtu_figs) > 0), so this check failed on a
    # correct document (M9). A check that always fails stops being read, which
    # costs more than the check was worth.
    #
    # Done with finditer and a look at the next character rather than a
    # negative lookahead: `[A-Za-z0-9_.]*(?!\s*\()` backtracks to a shorter
    # match, so 'length(' yields the identifier 'lengt' instead of nothing.
    gates = set()
    for expr in gate_exprs(src):
        for m in re.finditer(r"[A-Za-z_][A-Za-z0-9_.]*", expr):
            if expr[m.end():].lstrip().startswith('('):
                continue
            gates.add(m.group())
    defined = set(re.findall(r"^\s*([A-Za-z_][A-Za-z0-9_.]*)\s*<-", src, re.M))
    # R's own constants are never assigned anywhere, so they are not "defined".
    builtins = {"TRUE", "FALSE", "T", "F", "NULL", "NA", "Inf", "NaN"}
    missing = sorted(g for g in gates if g not in defined and g not in builtins)
    report(f"all {len(gates)} gates resolve to a defined variable", not missing,
           f"-- undefined: {missing}")

    # ---- 5. module heredocs ------------------------------------------------
    print("\nNextflow module heredocs")
    hd, n_mod = check_heredocs()
    report(f"all <<- terminators survive stripIndent ({n_mod} modules)", not hd)
    for p in hd:
        print(f"        {p}")

    print()
    if failures:
        print(f"{len(failures)} CHECK(S) FAILED: {', '.join(failures)}")
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
