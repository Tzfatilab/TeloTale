# TeloTale architecture

TeloTale is one installed package under `src/telotale`. The Qt GUI and CLI submit
immutable requests to the same application service. Dorado is an external tool
for POD5 basecalling/demultiplexing; production analysis and reports use Python.

## Responsibilities

| Package | Responsibility |
| --- | --- |
| `ui` | Windows, widgets, main-thread presentation and background worker adapters |
| `application` | Requests, preparation, planning, coordination and outcomes |
| `contracts` | Neutral events, stage interfaces and shared analysis/alignment contracts |
| `workflow/stages` | Scientific stage adapters and saved-project restoration |
| `analysis/nanotel` | Sequence detection, TVR/TSQ, Kaplan-Meier and native exports |
| `analysis/post_analysis` | Filtering, mapping selection and methylation calculations |
| `analysis/inputs` | Read identity, BAM/sequence input and subtelomeric queries |
| `reports` | Saved-result import, visualization, HTML, Excel and PDF publication |
| `storage` | Discovery, archives, models, workbook IO and safe file operations |
| `infrastructure` | Configuration/resources, external tools, logging and system services |

`cli.py` translates arguments. `ui.main` and `__main__` launch the desktop.
The installed GUI command is `telomere-analyzer`.

## Execution contract

`application.execution.run_outcome(request, ...)` is the GUI/CLI boundary. It calls
`run`, translating exceptions and cancellation into the shared `RunResult`. Direct
Python callers may use `run` to retain original exception propagation.

`RunRequest` has eleven canonical fields: `mode`, `operation`, `inputs`, `output`,
`organism`, `configuration`, `stages`, `filtering`, `detection`, `reports` and `state`.
Frozen groups in `application.run_options` separate intent from inspected facts.
Configuration snapshots own recursively immutable values; runtime copies cannot
change an already submitted request.

Unspecified filtering values inherit configuration; explicit zero remains a value
where supported. `min_read_length` is the canonical minimum-length setting. An absent
detection group inherits the profile; an explicit `DetectionOptions()` selects its
stated choices. Prompts, CLI requirements and output naming are adapter policies.
Legacy flat keywords and read-only request views remain for compatibility.

1. GUI/CLI captures paths, parameters, stages and report mode.
2. GUI `PreparationWorker` calls toolkit-independent `prepare_inputs` in a background
   thread. Scans, trimming detection, BAM probes and project discovery return structured
   facts. One preparation runs at a time; generation checks reject stale results.
   Prompts and widget changes stay on Qt's main thread.
3. The application validates, creates the context and applies explicit overrides once.
   New runs share `_execute_pipeline_request`.
4. `WorkflowOperator` coordinates scientific stages. `options` normalizes overrides;
   `planning` selects operations. Widgets/workers do not duplicate these decisions.
5. The application publishes completed measurements through `reports.publication`
   and returns one outcome with events, diagnostic paths and report status.

New runs execute applicable basecalling, detection, mapping and post-analysis.
Refilter restores original measurements and saved alignments, changing post-detection
thresholds without new detection/alignment. Reports-only loads raw/archived outputs
without scientific stages. Full/Summary is independent of execution mode.
See [execution](EXECUTION.md).

## Alignment and BAM reuse

`workflow.alignment_policy.plan_alignment` is the sole action authority.
`infrastructure.external_tools.bam_metadata` inspects integrity, complete headers and
mapping counts into `contracts.alignment`. `AlignmentProcessor.plan_input` combines
these facts with the selected reference. GUI/CLI hints or `@SQ` presence alone cannot
authorize reuse/remapping. The immutable plan passes through NanoTel to alignment.

| Input/request | Decision |
| --- | --- |
| Mapped BAM | Reuse its original coordinates with Run mapping on or off |
| Partially mapped BAM | Reuse all records; retain unmapped records without fill-in alignment |
| External mapped BAM with a different/unverified selected FASTA | Reuse BAM; do not attach the selected FASTA or its NCBI annotations |
| Unmapped BAM without mapping/methylation | NanoTel/reporting without alignment |
| Unmapped BAM with explicit mapping permission | Existing cut-query or tag-preserving workflow as appropriate |
| Unmapped BAM requesting methylation without mapping permission | Error requesting permission or compatible mapped BAM |
| Refilter | Restore validated saved provenance; no aligner |
| Reports-only | No BAM inspection, planning or aligner |

**Run mapping permits necessary new alignment; it is not force-remapping.**
Reuse is based on observed mapped records, not the currently selected FASTA.
The plan carries `reference_verified` separately: reference-dependent annotations
and FASTA forwarding require matching SN/LN/M5 identity or same-run alignment
provenance. Without verification, the saved pipeline records a null reference
path, reports retain exact local BAM coordinates, and Modkit uses existing
modification tags without `--ref`. Refilter preserves this decision; Reports-only
uses the saved settings without inspecting or realigning BAMs.

Original BAMs/indexes remain read-only. Sorting creates run-owned derivatives.
Indexing uses `samtools index <bam> <temporary-index>` and atomic final replacement,
protecting linked source indexes. Failure/cancellation cleans staging. Positional
output supports samtools 1.13 and newer without version-specific branching.

Retained limits: mixed collections of separate mapped/wholly unmapped BAMs may need
separate workflows; paired-end BAM is unsupported; use one sequence format per
collection. Unknown sort order can require sorting. Inspection needs a linear
flagstat scan. Reuse requires same-volume hardlinks or usable symlinks, without a
silent large-file copy fallback. BAI requirements apply; no general CSI policy exists.

## Scientific and report boundaries

`PostAnalyzer` runs scientific post-analysis and returns `ProcessorResult`, without
final HTML/Excel/PDF. Application coordination publishes afterward. Native NanoTel
exports remain available to its CLI. Report adapters consume recorded measurements
without inventing absent data. See the [report contract](RESULT_SCHEMA.md).

Full reports retain every detected read, including filtered-out reads, with
sequences, annotations, filtering status and mappings available in the Read Browser.
`storage.html_stream` deduplicates equal arrays within each serialized read; the
browser supports both plain and versioned payloads and decodes only the selected
read, caching at most one selection. Native scientific exports remain unchanged.
Summary omits detailed read tracks and excluded-read browser records. Its filtered
read table and all scientific figures remain; minimal columnar excluded-read cells
are retained solely for the existing offline Excel export and decoded on export.
Server workbook exports retain their complete existing populations in both modes.

The shared CIGAR query-span utility lives in `infrastructure.external_tools.bam_metadata`.
Workflow alignment summaries and report adapters use this parser; report adapters
apply only explicitly established analyzed-read orientation and length checks.
Reference resolution belongs to `storage.reference_metadata`. Browser assets own
local interval/NCBI ideogram presentation and metadata layout without selecting or
ranking scientific alignments.

Summary publication/recovery share `reports.summary.publish_summary_artifacts`.
Import, validation, aggregation, rendering and publication receive cancellation and
events. HTML/Excel/PDF are staged on the report disk. Cancellation before commit
restores existing reports. Concurrent publication and general crash recovery are
not supported transactions.

`PipelineEvent` lives in `contracts.events`. Subprocesses emit JSON prefixed
`@@TELOTALE_EVENT@@`, decoded separately from human logs. Stage/count events do not
imply later publication is complete. The Qt worker forwards events and terminal
results without reconstructing their meaning.

## Dependency rules

Imports within a layer remain allowed and acyclic; cross-layer imports follow:

| Layer | Allowed dependencies |
| --- | --- |
| `contracts` | None |
| `infrastructure` | `contracts` |
| `storage` | `contracts`, `infrastructure` |
| `analysis` | `contracts`, `infrastructure`, `storage` |
| `reports` | `contracts`, `infrastructure`, `storage`, `analysis` |
| `workflow` | `contracts`, `infrastructure`, `storage`, `analysis` |
| `application` | The layers above except `ui` |
| `ui` | `application`, `contracts`, `infrastructure`; only `storage.output_paths` for storage constants |
| `cli` | `application`, `infrastructure` |

Qt belongs in `ui` and the root desktop launcher; headless services do not initialize
Qt. Storage cannot import report implementation; workflow cannot import GUI or final
report generation. Shared contracts live below consumers. Lazy imports may defer
heavy libraries, not hide cycles. `tests.check_dependency_boundaries` enforces this.

Resources resolve through `infrastructure.resources`, independent of cwd. Production
code does not alter `sys.path`. `resources/design.json` owns interface configuration;
the scientific theme owns biological visualization roles. See
[configuration](CONFIGURATION.md), [visualization](VISUALIZATION.md),
[development](DEVELOPMENT.md) and [release requirements](../packaging/README.md).

Full and Summary read payloads have separate barcode-scoped row caches. Summary
rows are built directly without motif-count annotations or paired mapping
details. Consumers retain the following fields:

- The Summary table needs read ID, source ID/number, label, read length, canonical
  and mismatch starts, reported lengths/densities, repeat percentages, TVR pattern
  names, chromosome labels and optional completeness. Status is derived from the
  filtered population.
- Dashboard Excel needs the same measurement cells for the before-filter
  population. Excluded records are columnar export cells, not browser details.
- The disk workbook additionally retains the NanoTel source read number.
- Aggregate plots/statistics use imported scientific facts rather than these
  presentation rows. Full detail views retain the original annotations and tracks.

Offline Full reports embed the retained data, but parse/decode detailed track
objects only for an opened read, using a one-read cache scoped to the document.
This avoids initial decoding, not the cost of reading the standalone HTML bytes.
Switching reads evicts the previous decoded track. Individual synchronous JSON
parsing is not interruptible; no background fetch or lazy-load worker is left
running when navigation changes.

Execution modes are `new`, `refilter` and `reports`. The GUI creates new-analysis
requests from POD5, BAM or FASTQ input and offers Basecalling and NanoTel Analysis.
Saved-project operations are CLI-only: `refilter` (alias `reanalyze`) and `reports`.
The alias uses the existing canonical `refilter` contract and service; original
source files are not migrated or deleted.
