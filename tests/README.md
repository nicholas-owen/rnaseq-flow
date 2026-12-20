# Developer checks

Static checks that run without containers or data. The runnable yeast example
for users is in [examples/yeast/](../examples/yeast/README.md).

## Static checks (`check_report.py`)

Run before a pipeline run, not after. No containers, no data, a second or two:

```bash
python3 tests/check_report.py
```

It catches five classes of mistake, each of which has reached a real run at
least once. All of them share a property that makes them expensive: they surface
at the *end* of a pipeline, or not at all.

| Check | Why |
|---|---|
| Non-ASCII in emitted R code | The rendering container runs in the C locale, so R escapes any non-ASCII byte to `<U+XXXX>` on output. Not confined to raw HTML: it reached a `cat()` call, a DT table caption and a plotly facet label |
| R chunk syntax | At R's top level a statement ends at the newline after an `if` body, so an `else` starting the next line never parses. Broke report rendering twice |
| Raw-HTML balance | An unbalanced brace or `<style>` tag mangles the page silently rather than erroring |
| Chunk `eval=` gates | A gate naming an undefined variable makes its chunk silently never run |
| Module heredocs | Nextflow strips a script block's *common* leading whitespace, so one line at column 0 leaves `<<-END_VERSIONS` unable to match its terminator. `versions.yml` comes out malformed, the aggregated `software_versions.yml` becomes invalid YAML, and MULTIQC fails a long way from the cause. Shipped twice |

It covers `assets/analysis_report.qmd`, every `assets/*.R`, and all the modules
in `modules/local/`. Exits non-zero on failure, so it works as a commit or CI
gate. `Rscript` is needed for the chunk-parsing check; its absence is reported
as a failure rather than skipped, so a green run means all five checks ran.

Pair it with `nextflow lint .`: between them they cover the static failures
that would otherwise cost a full run to discover.

## Channel topology (`validate_topology.py`)

```bash
python3 tests/validate_topology.py
```

Not a Nextflow parser. It checks five mechanical things a reading eye misses:
every process call gets as many positional arguments as the process declares
inputs, every `<PROCESS>.out.<name>` names something the process emits, every
process has a `stub:` block, every label a module references exists in
`conf/base.config`, and every `includeConfig` target is on disk. Non-zero exit
on any error.

It resolves `include { X as Y }` aliases as of 2026-11-17. Before that an
aliased call was invisible to the first two checks, which look the called name
up in the module set and skip anything they do not find: `SAMTOOLS_INDEX_DEDUP`
could have been called with the wrong number of arguments, or read for an emit
it does not have, and the check would have passed. An alias pointing at
something that is not a process in `modules/local/` is now a warning, so a typo
in the alias target is reported rather than quietly turning the checks off.

It takes the repository root as an optional argument and otherwise works it out
from its own location, so it runs from any directory.

This file was absent from the repository until 2026-10-30. `.gitignore` carried
an unanchored `validate*.py`, which matched it at any depth, so the one check
that would have caught a wrong call arity was in nobody's clone. The rule is now
`/validate*.py`, which ignores scratch validators at the root and nothing else.

## Workflow map (`check_overview.py`)

```bash
python3 tests/check_overview.py
```

`overview.html` carries its own model of the pipeline: a node list, an edge
list, a `results/` listing and a set of MultiQC taps. That is a third copy of
what `workflows/rnaseq.nf` already knows, and the static map it replaced
drifted twice without anyone noticing, because a wrong diagram still renders
perfectly.

Four checks, no browser needed. Every id used by an edge, an output or a tap
resolves to a real node, since a typo there silently drops a line rather than
erroring. Every node names a module that exists in `modules/local/`. Every
process in `modules/local/` is mentioned somewhere in the map, which is the
check that would have caught Picard being absent from the static version. And
the page carries no em dashes, per the writing rules.

Three plumbing processes are exempt from the third check, since they are not
stations on the map and no helper table lists them: `GTF2BED`, `GTF2GENEINFO`
and `SAMTOOLS_INDEX`. The index builders and downloaders are not exempt, because
the helper tables on the page name them. Only quoted strings in the model count
as a mention, so a process named in a comment does not pass.

A second CI step regenerates `workflow_map.svg` from the same model and fails
if the committed file differs, so a model edit without a rebuild cannot ship:

```bash
node docs/build_map.js && git diff --exit-code -- workflow_map.svg
```

That needs no `npm install`, because the SVG path of `build_map.js` uses only
`fs`, `path` and `vm`, and requires the rasteriser lazily inside its `--png`
branch. `workflow_map.png` is deliberately not diffed: it is a raster of the
SVG, and rasterisers choose different fonts on a runner than on a workstation,
so its bytes differ legitimately while the SVG, which names fonts rather than
embedding glyphs, is byte-identical anywhere.

## Unit test (`unit_rmats_libtype.nf`)

```bash
nextflow run ./tests/unit_rmats_libtype.nf
```

Seven assertions against `rmatsLibType()`, which collapses the per-sample RSeQC
verdicts to the one `--libType` rMATS takes for a whole cohort. Nextflow is
needed to resolve the include; nothing else is, since the function is pure and
takes a plain list.

Keep the `./`. A script path containing a slash is read as a `<owner>/<repo>`
project name, so `nextflow run tests/unit_rmats_libtype.nf` tries to pull
`nextflow-io/tests` from GitHub.

Six `no process matching config selector` warnings are expected. The selectors
are in `conf/modules.config` and this script includes no process at all.

The mapping is worth asserting because getting it the wrong way round is
silent: rMATS accepts any `--libType` and produces a full set of PSI values
either way. The three error paths are worth asserting because no dataset here
reaches them, the yeast cohort agreeing on `reverse` and GSE151251 being
unstranded.

## Stub run (`stub_fixtures.sh` and CI)

```bash
bash tests/stub_fixtures.sh /tmp/fixtures
nextflow run main.nf -profile test -stub-run \
    --input /tmp/fixtures/samplesheet.csv --aligner star \
    --star_index /tmp/fixtures/star_index \
    --gtf /tmp/fixtures/genome.gtf.gz --outdir /tmp/out
```

A stub run executes each process's `stub:` block, so it exercises the whole
channel graph in seconds with no tool, no container and no data. The fixture
script builds the empty inputs Nextflow still insists on staging.

`.github/workflows/ci.yml` runs this on both the genome and pseudo-aligner
routes and then asserts each result directory exists. The assertions carry the
value: a silently skipped analysis is an absent directory and nothing in the
log, which is how a release shipped with `--aligner star --gtf`-less runs
completing green and empty. Six negative cases sit beside them: STAR refusing
a GTF-less run by name, a run with no `--gtf` saying so and skipping, an
analysis dropped by `--stop_at` saying so, `--umi` with no pattern being
refused by name, and a condition or a `--design` covariate value
`make.names()` would rewrite being refused before any work begins.

Two steps cover duplication QC, which runs by default so the genome-route
assertion above already sees `dupradar/`. The first checks the parts a default
step makes easy to get wrong: that `reproduce/` carries its three scripts and
one matrix for each of the four samples, that the figures and Picard's metrics are
published, and that the marked BAM is **not**, since a third BAM per sample is
the mistake worth catching. The second runs `--skip_dupradar` and asserts both
that `dupradar/` is absent and that `star/`, `rseqc/`, `featurecounts/` and
`deseq2_output/` are still there, which is what separates a working skip from a
gate that took half the route with it.

Two further steps cover the optional read-processing steps. One runs `--umi`
and `--remove_rrna` together on the STAR route and asserts that `umitools/` and
`sortmerna/` exist and that the deduplicated BAM has an index beside it, since
a `.dedup.bam` with no `.dedup.bam.bai` is what a missed reindex looks like.
The other runs `--umi` on Salmon and asserts the console says deduplication did
not happen, which is the case where the pipeline could most easily report UMI
handling while counting every PCR duplicate.

The job sets `defaults.run.shell: bash` for `pipefail`. Without it a step's
`nextflow ... | tee log` reports `tee`'s exit status, which is always zero, so
a negative test fires its failure branch on a pipeline that refused exactly as
intended.

Deliberately no container engine in that job. A stub run still containerises
its tasks when an engine is enabled, so it would pull around thirty images to
run `mkdir` and `touch`; `checkParameters()` exempts stub runs from the engine
requirement for this reason.
