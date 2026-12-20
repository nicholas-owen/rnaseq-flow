#!/usr/bin/env python3
"""
Consistency checks for overview.html, the interactive workflow map.

The map carries its own model of the pipeline: a NODES list, an EDGES list, a
results/ listing and a set of MultiQC taps. That is a third copy of knowledge
that already lives in workflows/rnaseq.nf and in the docs, and the static map it
replaced drifted twice before anyone noticed, both times in a way that looked
fine on screen. These checks are cheap, need no browser, and catch the drift
that actually happened:

  1. Every id used by an edge, an output or a MultiQC tap exists in NODES.
     A typo here silently drops a line from the diagram rather than erroring.
  2. Every NODES entry names a `mod:` that corresponds to a real process in
     modules/local/, or is one of the few pseudo-stations that are not
     processes (channel inputs, the RO-Crate hook).
  3. Every process in modules/local/ appears somewhere in the map, so a module
     added to the pipeline cannot be quietly missing from the diagram. This is
     the check that would have caught Picard being absent.
  4. The writing rules: no em dashes in the shipped page.

Exits non-zero on any failure, so it works as a CI gate beside
validate_topology.py and check_report.py.
"""
import io
import os
import re
import sys

ROOT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAGE = os.path.join(ROOT, "overview.html")
MOD_DIR = os.path.join(ROOT, "modules", "local")

errors = []


def err(m):
    errors.append(m)


if not os.path.exists(PAGE):
    print("overview.html not found")
    sys.exit(1)

page = io.open(PAGE, encoding="utf-8").read()

# The model lives between explicit markers so this check and docs/build_map.js
# both lift the same text. Losing the markers breaks the static map silently,
# so it is an error here rather than a fallback.
START, END = "// ---- WORKFLOW MODEL START ----", "// ---- WORKFLOW MODEL END ----"
if START not in page or END not in page:
    print("overview.html has no WORKFLOW MODEL markers; docs/build_map.js cannot lift the model")
    sys.exit(1)
model = page.split(START, 1)[1].split(END, 1)[0]


def block(name, nxt):
    """The text of a top-level `const <name> = [...]` array in the model."""
    m = re.search(r"const %s = \[(.*?)\n\];" % name, model, re.S)
    if not m:
        m = re.search(r"const %s = \[(.*?)const %s" % (name, nxt), model, re.S)
    return m.group(1) if m else ""


nodes_src = block("NODES", "EDGES")
edges_src = block("EDGES", "OUTPUTS")
outs_src = block("OUTPUTS", "MQC_TAPS")
taps_src = block("MQC_TAPS", "function")

node_ids = re.findall(r"\{\s*id:'([a-z0-9_]+)'", nodes_src)
if not node_ids:
    err("could not parse NODES; has the array been renamed or reformatted?")

seen = set()
for n in node_ids:
    if n in seen:
        err("NODES: duplicate id '%s'" % n)
    seen.add(n)

# ---- 1. referenced ids exist -------------------------------------------
for a, b in re.findall(r"\['([a-z0-9_]+)','([a-z0-9_]+)'", edges_src):
    for ref in (a, b):
        if ref not in seen:
            err("EDGES: '%s' is not a node id" % ref)

for ref in re.findall(r"(?:node|altNode):'([a-z0-9_]+)'", outs_src):
    if ref not in seen:
        err("OUTPUTS: '%s' is not a node id" % ref)

for ref in re.findall(r"\{\s*id:'([a-z0-9_]+)'", taps_src):
    if ref not in seen:
        err("MQC_TAPS: '%s' is not a node id" % ref)

# ---- 2 and 3. the map against modules/local/ ----------------------------
# Stations that are deliberately not processes: channel inputs, entry points
# and the shutdown hook that writes the crate.
NOT_PROCESSES = {"fastq", "counts_in", "rocrate"}

processes = set()
for fn in sorted(os.listdir(MOD_DIR)):
    if fn.endswith(".nf"):
        text = io.open(os.path.join(MOD_DIR, fn), encoding="utf-8").read()
        processes.update(re.findall(r"^process\s+([A-Z][A-Z0-9_]*)", text, re.M))

# Quoted strings from the whole model, not just the NODES `mod:` fields,
# because the helper workflows name their processes inside HELPERS chains
# instead. Strings only, never the raw text: a process named in a passing
# comment would otherwise satisfy this and hide a station that is missing.
mods_in_page = " ".join(re.findall(r"'([^'\n]*)'", model))
for node, mod in zip(node_ids, re.findall(r"mod:'([^']*)'", nodes_src)):
    if node in NOT_PROCESSES:
        continue
    named = re.findall(r"[A-Z][A-Z0-9_]{2,}", mod)
    if not any(p in processes for p in named):
        err("NODES: '%s' names mod '%s', which matches no process in modules/local/" % (node, mod))

for p in sorted(processes):
    # The only processes with no station anywhere on the page. GTF2BED and
    # GTF2GENEINFO prepare annotation for a step that does have one, and
    # SAMTOOLS_INDEX is drawn as part of the aligner's own station. Everything
    # else, the helper workflows included, must appear.
    if p in {"GTF2BED", "GTF2GENEINFO", "SAMTOOLS_INDEX"}:
        continue
    if p not in mods_in_page:
        err("modules/local/ has %s but overview.html never mentions it" % p)

# ---- 4. writing rules ---------------------------------------------------
if "\u2014" in page:
    err("overview.html contains an em dash; CLAUDE.md forbids them")

# ---- report -------------------------------------------------------------
print("overview.html: %d nodes, %d edges, %d outputs, %d MultiQC taps"
      % (len(node_ids),
         len(re.findall(r"\['[a-z0-9_]+','[a-z0-9_]+'", edges_src)),
         len(re.findall(r"path:'", outs_src)),
         len(re.findall(r"\{\s*id:'", taps_src))))
print("%d process(es) in modules/local/" % len(processes))
print()
for e in errors:
    print("ERROR:   %s" % e)
print()
if errors:
    print("FAILED: %d error(s)" % len(errors))
    sys.exit(1)
print("PASSED: 0 errors")
