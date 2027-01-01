#!/usr/bin/env python3
"""
Static topology validator for the rnaseq-flow Nextflow DSL2 pipeline.

It is NOT a Nextflow parser. It mechanically checks the things most likely to
break a run that a human review can miss:

  1. Every process invoked in a workflow gets the same number of positional
     arguments as the process declares input channels.
  2. Every `<PROCESS>.out.<name>` reference uses a name the process `emit:`s.
  3. Every process has a `stub:` block (needed for -stub-run validation).
  4. Process labels referenced by modules exist in conf/base.config.
  5. conf files referenced by includeConfig exist.
  6. Every publishDir in conf/modules.config sets overwrite.
  7. Every module declaring conda also names a container.

Exit code is non-zero if any ERROR is found.
"""
import glob, os, re, sys

# Defaults to the repository root, the parent of tests/, so the checker works
# from any working directory rather than only from the root. An explicit path
# still wins, which is how it was called when it lived at the root itself.
ROOT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MOD_DIR = os.path.join(ROOT, "modules", "local")
WF_DIR  = os.path.join(ROOT, "workflows")

errors, warnings = [], []
def err(m):  errors.append(m)
def warn(m): warnings.append(m)

# ----------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------
def strip_comments(text):
    """Remove // line comments and /* */ block comments (good enough here)."""
    text = re.sub(r'/\*.*?\*/', '', text, flags=re.S)
    out = []
    for line in text.split('\n'):
        # drop // comments but keep '//' that are inside quotes (rare here)
        in_s = None
        res = ''
        i = 0
        while i < len(line):
            c = line[i]
            if in_s:
                res += c
                if c == in_s:
                    in_s = None
            elif c in ('"', "'"):
                in_s = c
                res += c
            elif c == '/' and i + 1 < len(line) and line[i+1] == '/':
                break
            else:
                res += c
            i += 1
        out.append(res)
    return '\n'.join(out)

def split_top_args(s):
    """Split a process-call argument string on top-level commas."""
    args, depth, cur = [], 0, ''
    for c in s:
        if c in '([{':
            depth += 1; cur += c
        elif c in ')]}':
            depth -= 1; cur += c
        elif c == ',' and depth == 0:
            args.append(cur.strip()); cur = ''
        else:
            cur += c
    if cur.strip():
        args.append(cur.strip())
    return args

def match_paren(text, open_idx):
    """Given index of '(', return index of the matching ')'."""
    depth = 0
    for i in range(open_idx, len(text)):
        if text[i] == '(':
            depth += 1
        elif text[i] == ')':
            depth -= 1
            if depth == 0:
                return i
    return -1

# ----------------------------------------------------------------------
# Parse modules
# ----------------------------------------------------------------------
INPUT_KW = ('tuple', 'path', 'val', 'each', 'env', 'stdin')
processes = {}   # name -> {'inputs': int, 'emits': set, 'stub': bool, 'file': str}

for fn in sorted(os.listdir(MOD_DIR)):
    if not fn.endswith('.nf'):
        continue
    raw = open(os.path.join(MOD_DIR, fn)).read()
    text = strip_comments(raw)
    m = re.search(r'process\s+([A-Z][A-Z0-9_]*)\s*\{', text)
    if not m:
        warn(f"{fn}: no process block found")
        continue
    name = m.group(1)

    # input block: from 'input:' to the next section keyword
    inp = re.search(r'\binput:\s*(.*?)\n\s*(output:|script:|shell:|exec:|stub:)',
                     text, flags=re.S)
    n_inputs = 0
    if inp:
        for line in inp.group(1).split('\n'):
            t = line.strip()
            if t and t.split('(')[0].split()[0] if t else False:
                kw = t.split('(')[0].split()[0]
                if kw in INPUT_KW:
                    n_inputs += 1

    # output block
    out = re.search(r'\boutput:\s*(.*?)\n\s*(script:|shell:|exec:|stub:)',
                    text, flags=re.S)
    emits = set()
    if out:
        for em in re.finditer(r'emit:\s*([A-Za-z_][A-Za-z0-9_]*)', out.group(1)):
            emits.add(em.group(1))

    has_stub = bool(re.search(r'\n\s*stub:\s*\n', text))
    label    = re.findall(r"label\s+'([^']+)'", text)

    processes[name] = {'inputs': n_inputs, 'emits': emits, 'stub': has_stub,
                       'file': fn, 'labels': label}

print(f"Parsed {len(processes)} process modules.\n")

# ----------------------------------------------------------------------
# Check 3: stub blocks present
# ----------------------------------------------------------------------
for name, info in sorted(processes.items()):
    if not info['stub']:
        err(f"{info['file']}: process {name} has no stub: block")

# ----------------------------------------------------------------------
# Check 4: labels exist in conf/base.config
# ----------------------------------------------------------------------
base_cfg = os.path.join(ROOT, 'conf', 'base.config')
known_labels = set()
if os.path.exists(base_cfg):
    btext = open(base_cfg).read()
    known_labels = set(re.findall(r'withLabel:\s*([A-Za-z0-9_]+)', btext))
else:
    err("conf/base.config not found")
for name, info in processes.items():
    for lab in info['labels']:
        if lab not in known_labels:
            err(f"{info['file']}: process {name} uses label '{lab}' "
                f"not defined in conf/base.config")

# ----------------------------------------------------------------------
# Check 5: includeConfig targets exist
# ----------------------------------------------------------------------
nf_cfg = os.path.join(ROOT, 'nextflow.config')
if os.path.exists(nf_cfg):
    for inc in re.findall(r"includeConfig\s+'([^']+)'", open(nf_cfg).read()):
        if not os.path.exists(os.path.join(ROOT, inc)):
            err(f"nextflow.config: includeConfig '{inc}' -> file missing")

# ----------------------------------------------------------------------
# Check 7: a module declaring conda also names a container
# ----------------------------------------------------------------------
# Wave is off, so a conda line on its own leaves the process with no image
# under docker or singularity. It would also be absent from the offline bundle,
# which is built from the container lines, and the TRE is a bad place to find
# that out. scripts/freeze_images.sh mints an address for a new conda spec.
for path in sorted(glob.glob(os.path.join(MOD_DIR, "*.nf"))):
    text = open(path).read()
    if not re.search(r"^\s*conda\s+'", text, re.M):
        continue
    if not re.search(r"^\s*container\s+'[^']+'", text, re.M):
        err(f"{os.path.basename(path)}: declares conda but names no container, "
            f"so it has no image with Wave off")

# ----------------------------------------------------------------------
# Check 6: every publishDir sets overwrite
# ----------------------------------------------------------------------
# Nextflow's default for overwrite is true on an ordinary run and false on a
# resumed one, so a step taken from the cache leaves whatever is already in
# --outdir untouched. Going back to an earlier setting with -resume then gives
# a correct run and a results folder holding the previous run's tables, with
# nothing to say so. A block added later without the setting would reopen that
# for its own outputs alone, which is exactly the kind of gap nobody notices.
mod_cfg = os.path.join(ROOT, 'conf', 'modules.config')
if os.path.exists(mod_cfg):
    cfg = open(mod_cfg).read()
    pos, blocks = 0, 0
    while True:
        pos = cfg.find('publishDir', pos)
        if pos < 0:
            break
        start = cfg.find('[', pos)
        if start < 0:
            break
        depth, end = 0, start
        while end < len(cfg):
            if cfg[end] == '[':
                depth += 1
            elif cfg[end] == ']':
                depth -= 1
                if depth == 0:
                    break
            end += 1
        block = cfg[start:end + 1]
        blocks += 1
        named = re.findall(r"withName:\s*'([^']*)'", cfg[:pos])
        who = named[-1] if named else 'the process-wide default'
        pos = end + 1          # before any continue below, or this never ends
        # A block that publishes nothing has nothing to overwrite.
        if 'enabled: false' in block:
            continue
        # One block can hold several destinations; each needs its own setting.
        if block.count('overwrite') < block.count('mode:'):
            err(f"conf/modules.config: publishDir for {who} does not set overwrite "
                f"on every destination")
    if blocks == 0:
        warn("conf/modules.config: no publishDir blocks found; check 6 did nothing")

# ----------------------------------------------------------------------
# Checks 1 & 2: process calls and .out references in workflow files
# ----------------------------------------------------------------------
wf_files = [os.path.join(WF_DIR, f) for f in os.listdir(WF_DIR) if f.endswith('.nf')]
wf_files.append(os.path.join(ROOT, 'main.nf'))

def include_aliases(text):
    """Map each `include { X as Y }` alias to the process it points at.

    Without this, an aliased include is invisible to both checks below: they
    look the called name up in `processes` and skip anything they do not find,
    so SAMTOOLS_INDEX_DEDUP was silently unchecked -- wrong argument count,
    wrong emit name, either would have passed. The alias is the one case where
    a name in a workflow is not the name in modules/local/.
    """
    aliases = {}
    for block in re.findall(r'include\s*\{([^}]*)\}', text):
        for entry in block.split(';'):
            m = re.search(r'\b([A-Za-z_][A-Za-z0-9_]*)\s+as\s+([A-Za-z_][A-Za-z0-9_]*)',
                          entry)
            if m:
                aliases[m.group(2)] = m.group(1)
    return aliases

for wf in wf_files:
    if not os.path.exists(wf):
        continue
    text = strip_comments(open(wf).read())
    rel = os.path.relpath(wf, ROOT)
    aliases = include_aliases(text)

    # An alias pointing at something that is not a process in modules/local/ is
    # either a typo or an include from somewhere this checker does not read.
    for alias, target in sorted(aliases.items()):
        if target not in processes and target.isupper():
            warn(f"{rel}: include {{ {target} as {alias} }} -> {target} is not a "
                 f"process in modules/local/; calls to {alias} are unchecked")

    def resolve(name):
        """The module process a called name refers to, following any alias."""
        return aliases.get(name, name)

    # process invocations: NAME ( ... )
    for m in re.finditer(r'\b([A-Z][A-Z0-9_]+)\s*\(', text):
        name = m.group(1)
        target = resolve(name)
        if target not in processes:
            continue   # workflow call (RNASEQ/DOWNLOAD/BUILD_INDICES) or Groovy
        via = '' if target == name else f" (alias of {target})"
        open_idx = text.index('(', m.start())
        close_idx = match_paren(text, open_idx)
        if close_idx < 0:
            err(f"{rel}: unbalanced parentheses in call to {name}")
            continue
        arg_str = text[open_idx+1:close_idx]
        n_args = len(split_top_args(arg_str))
        expected = processes[target]['inputs']
        if n_args != expected:
            err(f"{rel}: {name}(){via} called with {n_args} args but module "
                f"declares {expected} input channel(s)")
        else:
            print(f"  OK  {rel}: {name}({n_args} args){via} == {expected} inputs")

    # .out.<emit> references
    for m in re.finditer(r'\b([A-Z][A-Z0-9_]+)\.out\.([A-Za-z0-9_]+)', text):
        name, emit = m.group(1), m.group(2)
        target = resolve(name)
        if target not in processes:
            continue
        if emit not in processes[target]['emits']:
            via = '' if target == name else f" (alias of {target})"
            err(f"{rel}: {name}.out.{emit}{via} -> '{emit}' is not an emit of "
                f"{target} (emits: {sorted(processes[target]['emits'])})")

# ----------------------------------------------------------------------
# Report
# ----------------------------------------------------------------------
print()
for w in warnings:
    print(f"WARNING: {w}")
for e in errors:
    print(f"ERROR:   {e}")
print()
if errors:
    print(f"FAILED: {len(errors)} error(s), {len(warnings)} warning(s)")
    sys.exit(1)
print(f"PASSED: 0 errors, {len(warnings)} warning(s)")
