# Regression checks

Use Python 3.10 or newer and install the checkout first:

```bash
python -m pip install -e .
```

Run from the repository root so `tests` is available. Production imports must work
outside that directory without changing `sys.path`. BAM checks need samtools;
alignment needs minimap2; pileup needs modkit. Independent oracles need R;
viewer JavaScript checks need Node.js. Neither is a production Python dependency.

## Architecture and lint gate

The required, tool-independent architecture/contract command and optional Ruff
installation are maintained in the [developer guide](../docs/DEVELOPMENT.md#required-quality-gates).
Ruff runs without automatic fixes; its required rules cover definite Python errors,
not wholesale formatting or compatibility-export removal. The `check_*.py` names
require explicit unittest modules; default discovery does not run this suite.

## Automated quality gates

Install `python -m pip install -e ".[dev]"`, then run these explicit groups from the
checkout. The runner uses the existing unittest modules and standalone commands
below; it does not replace their assertions or use default discovery.

| Group / local command suffix | Checks | Required external dependencies |
| --- | --- | --- |
| `fast` | `pip check`, Python compilation, Ruff, architecture, layer boundaries, circular imports, fresh independent imports, immutable execution contracts, report coordination, configuration migration and gate inventory | Developer extra (Ruff) |
| `headless` | Application/post-analysis, minimum-read-length selection parity, saved sources, reports/Excel/PDF, BAM routing/policy, process lifecycle/memory, preparation, Summary cancellation, motif equivalence and small stress-harness correctness tests | Real BAM cases require Samtools; absent-tool skips are printed and repeated in integration |
| `cli` | Unified New/Refilter/Reports, Full/Summary, real CLI contracts, TVR/KM/multiple-canonical exports and viewer JavaScript | Node.js on PATH; absence fails |
| `qt` | BAM controls, report mode, log/completion dialogs, execution contracts, Summary progress and preparation responsiveness | PySide6; offscreen platform, one fresh process per case |
| `scientific` | 147 independent TVR, 213 KM, 61 methylation R comparisons, plus methylation command parity | Rscript and oracle R packages; absence fails |
| `integration` | Actual BAM reuse/reference checks, direct BAM input, streaming, preparation/trimming, MM/ML/MN retention and Modkit pileup | Samtools, Minimap2, Modkit; absence or any skipped integration test fails |
| `index-compat` | Nine controlled/real index publication, replacement, rollback, cancellation, query, source preservation and sorting checks | Samtools; no skipped tests allowed |

```bash
python -m tests.quality_gates fast
python -m tests.quality_gates headless
python -m tests.quality_gates cli
python -m tests.quality_gates qt
python -m tests.quality_gates scientific
python -m tests.quality_gates integration
python -m tests.quality_gates index-compat
```

The exact module lists are `FAST`, `HEADLESS`, `QT`, `CLI`, `SCIENTIFIC`,
`INTEGRATION` and `INDEX_COMPAT` in [quality_gates.py](quality_gates.py). Every
`check_*.py` must be assigned explicitly; an unclassified or missing module fails
the fast gate. Add focused unittest checks or a standalone module to the appropriate
list. Keep Qt cases isolated and scientific/tool prerequisites explicit. Do not
put long synthetic stress workloads in ordinary PR jobs.

[GitHub Actions](../.github/workflows/quality.yml) runs fast checks once on Ubuntu /
Python 3.10. Regression, CLI and isolated Qt run on Ubuntu 24.04 and Windows with
Python 3.10 and 3.12. Scientific R comparisons run once on Linux / Python 3.12;
real tools run once with newer Samtools (>=1.20), Minimap2 and Modkit. An Ubuntu
22.04 / Python 3.10 job asserts Samtools 1.13 and exercises positional indexing.
Actual resolved tool versions and Python dependency compatibility are checked in
job logs. Scientific/tool dependency installation failures fail their jobs.

Fast tests are not repeated in regression jobs; real-tool methods intentionally
repeat the mocked/headless policy group under installed tools. Missing personal
Mac profiles and unavailable Windows symlink privileges are explicit environment
skips, not cross-platform qualification. Native Windows external BAM tools are
not covered by the Linux integration jobs. Hosted CI results remain unverified
until the workflow is pushed and executes successfully. An administrator must
require `Required quality gates` in branch rules to block merging on failures.
Authentic POD5/GPU, large stress tests and visual/browser qualification remain
separate opt-in checks; no unavailable production data is assumed.

The oracle environment needs only Biostrings, IRanges, stringr, testit, jsonlite,
tibble, dplyr, readr and survival (and their R dependencies); it parses the retained
R functions without starting the historical application. The broader optional R
installation in INSTALL.md is also sufficient. R remains a validation dependency.

## Motif-policy consistency

`analysis.motif_policy` is the shared coordinate-free category/ranking policy.
The native adapter uses 1-based inclusive intervals and raw local tandem evidence;
the report adapter uses 0-based half-open tracks, persisted TSQ metadata and
interval-scoped tandem evidence. Preserve explicit coordinate conversion and
historical metadata behavior. `check_motif_policy` compares selected occurrences,
exclusive base counts, labels and summaries from raw legacy tracks without a
compact summary, including forward/reverse patterns, ties, mismatches, clipping,
empty hits and fixed-seed competition. Extend it before changing either adapter,
then run the independent scientific gate. Do not change detection/filtering or
motif definitions to make report reconstruction agree.

## Headless checks

```bash
python -m unittest tests.check_architecture tests.check_dependency_boundaries tests.check_application_execution tests.check_execution_contracts tests.check_report_coordination -q
python -m unittest tests.check_post_analysis_execution tests.check_post_analysis_names tests.check_read_length_propagation -q
python -m unittest tests.check_project_source_inspection tests.check_project_source_restore tests.check_project_mapping_sources tests.check_settings_bundled_paths tests.check_trim_status_and_archived_sources -q
python -m unittest tests.check_report_locations tests.check_report_recovery tests.check_report_edge_cases tests.check_detail_import tests.check_flat_summary_methylation -q
python -m unittest tests.check_direct_bam tests.check_bam_mapping_stream tests.check_methylation_routing tests.check_alignment_policy -q
python -m unittest tests.check_command_executor tests.check_preparation tests.check_summary_cancellation -q
```

Checks cover dependency rules/independent imports, immutable requests, shared
outcomes, selected read IDs between modes, source recovery, publication rollback,
filtering, BAM policy and subprocess lifecycle. Compare selected populations, not
only forwarded parameters. Alignment tests cover valid new/replaced indexes,
linked-source protection, failure and cancellation; exercise samtools 1.13 and a
current version. See [runtime behavior](../docs/EXECUTION.md).

## GUI checks

Use temporary profiles and a fresh process per Qt group:

```bash
QT_QPA_PLATFORM=offscreen python -m unittest tests.check_bam_methylation_ui -q
QT_QPA_PLATFORM=offscreen python -m unittest tests.check_report_mode_ui -q
QT_QPA_PLATFORM=offscreen python -m unittest tests.check_execution_log tests.check_completion_dialog -q
QT_QPA_PLATFORM=offscreen python -m unittest tests.check_execution_contracts_ui -q
QT_QPA_PLATFORM=offscreen python -m unittest tests.check_summary_progress_ui -q
```

On PowerShell set `$env:QT_QPA_PLATFORM='offscreen'` first and omit the shell prefix.
Run preparation UI methods individually to avoid intermittent native Qt/import-state
hangs. This snippet launches existing cases without changing assertions:

```python
import os
import subprocess
import sys
import unittest
from tests.check_preparation_ui import PreparationUiChecks

for method in unittest.TestLoader().getTestCaseNames(PreparationUiChecks):
    subprocess.run([
        sys.executable, '-m', 'unittest',
        'tests.check_preparation_ui.PreparationUiChecks.' + method, '-q',
    ], env={**os.environ, 'QT_QPA_PLATFORM': 'offscreen'}, check=True, timeout=90)
```

GUI checks exercise thread affinity, live timers, stale results, cleanup, mode
controls, progress and cancellation. They do not replace actual desktop/cold-start
testing. Summary progress tests load rendering dependencies before Qt's inspection
hook; assess ordinary cold startup separately.

## CLI, real tools and scientific comparisons

```bash
python -m tests.check_unified_run
python -m tests.check_execution_contracts_cli
python -m tests.check_tvr_cli
python -m tests.check_km_cli
python -m tests.check_multiple_canonical_cli
python -m tests.check_methylation_cli
python -m tests.check_methylation_bam_tools
python -m tests.check_methylation_viewer --node /path/to/node
python -m tests.check_tvr_port
python -m tests.check_km_port
python -m tests.check_methylation_port
```

Real-tool checks exercise tags, forward/reverse alignments and pileup on generated
fixtures. R checks independently compare TVR, KM and methylation; see
[oracle requirements above](#automated-quality-gates).

Compare GUI/CLI and Full/Summary using identical inputs/parameters: native tables,
read populations, deterministic SAM records, Excel cells, HTML data and PDF content.
Exclude only documented non-scientific metadata such as generated IDs/timestamps.
Do not change algorithms to hide differences.

The suite assumes an editable checkout. Bundled-path assertions in
`check_settings_bundled_paths` are not an installed-wheel resource contract.
Separately check noneditable entry points/assets, external references, GUI startup
and representative workflows. Report platform skips explicitly. Actual POD5/GPU
validation requires approved signals and recorded Dorado/model/kit versions;
generated sequence fixtures cannot replace it.


## Incremental report investigation

Start here rather than launching the opt-in 130,000-read stress workload. The
Linux-only `tests.incremental_reports` controller reuses the native detector,
filtering, publication, scientific snapshots and Excel validation. It generates
96 fixed-seed profiles with complete density/motif/TVR tracks and repeatable read
IDs independent of barcode partitioning. These report fixtures differ from the
older default A fixture, which omits optional motif tracks. They are synthetic
report workloads, not independent analysis of every read or production validation.

Use an isolated environment outside `/tmp`, and a fresh output root on the Linux
disk. From the checkout, run one case at a time:

```python
from pathlib import Path
from tests.incremental_reports import generate, controlled_case

root = Path('/path/to/new-synthetic-investigation')
root.mkdir()  # Refuse to reuse an unrelated output root.
fixture = generate(root, 1, 1000)
result = controlled_case(root, fixture, root/'full-1b-1000r', 120)
# Inspect metrics.csv/stages.csv before deciding to generate a larger fixture.
```

Planned barcode/read/time budgets are 1/1,000/120s; 2/5,000/180s;
6/10,000/240s; 12/30,000/300s; 24/65,000/420s; 24/130,000/600s.
A stopped/failed case is not a completed benchmark: do not advance the ladder.
The controller sends SIGINT at the wall limit, allows 15s for cleanup, then
terminates/kills and reaps its owned process group if necessary. Generation has
a separate timeout of 120s + one second per 1,000 records. Report workers check
3 GiB RSS, 6 GiB tracked scratch, and 750 MiB HTML limits. Small controlled
comparisons should vary only reads or barcode count, using the same seed/tracks.

Normal runs use no tracemalloc or allocation tracing. RSS (including summed child
RSS) and known temporary-file sizes are sampled at 1 Hz; no monitoring directory
walks are performed. These sampled peaks are lower bounds and do not measure
unrelated system temporary files. Kernel peak RSS is also captured on completion.
Stage timings include nested calls and report self time separately; do not add
inclusive parent and child times. Iterator timing excludes consumer work.
`report_seconds` includes instrumentation/preloading and publication;
`verification_seconds` measures post-run payload/Excel checks separately.
Fixture creation, clone time, whole worker time and controller wall are separate.
RSS/scratch measurements apply to the report worker, not fixture generation.

CLI controls use `python -m tests.incremental_reports case FIXTURE OUTPUT
--seconds 120` with optional `--summary`, `--private-tmp`, `--referenced`,
`--basic`, `--stop-at model_validation`, or `--fail-at html_writing`. Each output
must be new. `--basic` omits detailed stage/file instrumentation for an overhead
control. Zero counters in basic mode are unobserved, not proof of zero IO.
`--referenced` retains every synthetic source and exercises a saved-source
manifest. Full/Summary toggles only the cloned reporting configuration, replacing
the hardlink safely. Filtering/source inputs remain immutable.

Private `/tmp` uses the existing mount-namespace guard, 16 MiB capacity with 14 MiB
prefilled, and a real ENOSPC control; it never changes the parent's `/tmp`.
Test it on a completed smaller fixture whose spill exceeds 16 MiB. Cancellation
and failure controls must leave no tracked open scratch handles or named files.
For a targeted importer optimization, `--baseline-importer /path/to/original_importers.py`
substitutes only the three import adapters in an isolated benchmark worker.
Pair it with `--motif-snapshot` on baseline/candidate cases to hash every motif
fact, hit, method, ordered row evidence and warning immediately after import,
before publication releases detailed tracks. Its separately recorded verification
time is subtracted from `report_seconds`; total wall time and resource samples
include it. Optional verification reloads also appear in the detailed temporary
reload counters, so use the same flag for paired cases. Only clone-root locations
are normalized; source content hashes remain part of the comparison. Keep the
frozen source and all benchmark artifacts outside the repo.

`--profile-import` enables cProfile only for a separate small diagnostic (for
example 100 reads); its timing must never enter normal scaling comparisons.

CSV artifacts (`metrics.csv`, `stages.csv`, `state.csv`, and
`temporary_locations.csv`) stay in the explicit synthetic output, not this repo.
Post-run payload accounting separates sequences, density/motif values, passed/
excluded metadata/tracks, inline Plotly JSON, population figures, assets and
markup. Compact nested-value byte counts exclude their surrounding JSON keys;
within-read aliases and intentionally repeated synthetic templates are reported
separately and are not additive to total HTML size. Detailed import profiles are
optional `.prof`/CSV diagnostics. Review evidence before changing application code;
preserve filtering, calculations, retained read data and report semantics.

## Opt-in synthetic report stress tests

These are controlled synthetic workloads, not production-run validation. They do
not search for or require any production dataset. The generator reuses the real
NanoTel detector, native export formats and filtering; 96 fixed-seed sequence
profiles repeat under unique read IDs. A has 24 barcodes/130,000 records with
per-read sequences and native density samples. B has 11 barcodes/11,000 longer
reads with density and full motif coordinates. Both retain filtered-out reads.
No alignment/methylation/TVR analysis is claimed by these fixtures.

Run on a Linux disk with sufficient free space; use WSL/Ubuntu rather than
`/mnt/c` for generated data. The runner requires Linux `/proc` for RSS and an
explicit per-worker memory limit. Do not run concurrent measured workers.
Fixture generation and cloning times are recorded separately from report time.
Timings include the selected allocation profiler and instrumentation overhead.
The default is tracemalloc. For large Linux runs, optional Memray 1.21.0 records
Python allocator events with native capture, then reconstructs live Python bytes
at 250 ms snapshot boundaries. Exact tracked-heap peak includes native allocations;
RSS is recorded separately. Allocation-profile analysis time is also recorded.
Scratch usage is sampled at 250 ms, including anonymous spill files. HTML JSON sizes count UTF-8 payload
bytes, excluding script wrappers; read JSON is also reported separately.

```bash
python -m unittest tests.check_stress_reports -q
python -m pip install memray==1.21.0  # Optional, in the isolated Linux test environment only
python -m tests.stress_reports generate A /path/to/synthetic-work/A
python -m tests.stress_reports generate B /path/to/synthetic-work/B
python -m tests.stress_reports run /path/to/synthetic-work/A /path/to/synthetic-work/A-current --memory-profiler memray
python -m tests.stress_reports run /path/to/synthetic-work/B /path/to/synthetic-work/B-current --memory-profiler memray
python -m tests.stress_reports run /path/to/synthetic-work/B /path/to/synthetic-work/C-current --private-tmp --memory-profiler memray
```

C reruns exactly B's inputs inside a private mount namespace, with a 16 MiB
`/tmp`, 14 MiB prefilled and a verified ENOSPC control. It requires permission
to create/mount that namespace; the global `/tmp` is never filled or remounted.
Keep the interpreter/environment outside `/tmp` for this experiment. Mounts
are destroyed when the namespace exits. Report scratch remains run-owned.

Each run writes `metrics.csv` in its explicit output directory. Memray also
retains its allocation capture there, outside system temporary storage. See the
[profiler API](https://bloomberg.github.io/memray/api.html) for capture semantics. A fresh hardlink
clone isolates publication/archiving from immutable fixture files. Validation
compares selected original IDs, imported scientific calls before/after rendering,
retained source hashes and all Excel read IDs, lengths, densities and statuses.
A nonzero exit or `status=failed` is a failed stress test, not a partial success.
Keep generated fixtures/metrics outside the repository. For any optimization,
run baseline and candidate with the identical fixture, environment, memory limit
and instrumentation; do not infer a speedup from different scenarios or pilots.

### Report-mode retention checks

`check_report_edge_cases` covers lossless track encoding, preservation of Full
read IDs, Summary export-only records and offline JavaScript decoding/cache/export
cell equivalence. The JavaScript case uses the existing Node locator, including
`TELOTALE_NODE`; an unavailable runtime is an explicit skip. `check_stress_reports`
compares Full/Summary scientific populations, per-method statistics and aggregates.
The payload audit counts compact wire bytes separately from expanded logical track
values and records Summary export-only cells separately from browser metadata.

The saved-project CLI is `python -m telotale.cli refilter PROJECT`; use
`reports PROJECT` for report-only recovery. The removed `reanalyze` command is
covered by rejection tests in `check_execution_contracts`. Payload edge checks
also verify separate Full/Summary caches, omitted Summary motif/mapping details,
missing/corrupt offline tracks and document-scoped bounded decoding.
