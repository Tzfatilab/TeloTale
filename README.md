# TeloTale

Analyze Oxford Nanopore telomere sequencing data through a graphical workflow
for Human, Mouse and Zebrafish. Start from raw POD5 signals, basecalled BAM or
FASTQ reads. Saved projects can be processed through the CLI.

The workflow combines Dorado basecalling and barcode separation, NanoTel
telomere detection, optional chromosome mapping, and downstream filtering and
statistics. Results are saved as an interactive HTML dashboard and an Excel
workbook, with barcode summaries and read-level measurements.

Use the CLI `refilter` (or `reanalyze`) and `reports` commands to change post-analysis filters and rebuild reports
from saved NanoTel measurements without repeating basecalling or sequence-level
telomere detection. The GUI is the installed entry point; backend commands remain
available for source-based workflows.

## Application architecture

The GUI and command line share one installed package, `src/telotale`, and one
request-based execution service. See [architecture](docs/ARCHITECTURE.md),
[execution modes](docs/EXECUTION.md), [configuration](docs/CONFIGURATION.md),
and the [developer guide](docs/DEVELOPMENT.md). Regression checks live in `tests/`.
Remaining distribution requirements are in the [release checklist](packaging/README.md).


## Installation and tools

See the [installation guide](INSTALL.md) for Windows, Linux and macOS setup.
After installing, you can create a shortcut to open TeloTale by
double-clicking its icon. Follow the instructions for your operating system:

- [macOS](INSTALL.md#macos-app-icon-for-double-click-launching)
- [Linux](INSTALL.md#linux-app-icon-for-double-click-launching)
- [Windows](INSTALL.md#windows-app-icon-for-double-click-launching)

Use Python 3.10 or newer. Install the Python package from the repository root:

```sh
python -m pip install .
```

Python dependencies are declared in `pyproject.toml` (PySide6, openpyxl, reportlab and Plotly).
Install external tools separately and make them available in `PATH`:

- Dorado for basecalling and demultiplexing, plus the appropriate model.
- R is optional, for standalone legacy scripts and R/Python validation only; see [validation requirements](tests/README.md#automated-quality-gates).
- samtools for direct BAM reading, indexing and inspection.
- minimap2 for new reference alignments.
- modkit when methylation pileup is requested, and when refiltering a run that had methylation.

Reference FASTA files and Dorado models must be supplied locally. See
[packaging notes](packaging/README.md) for resource and distribution limitations.

## Run the GUI

```sh
telomere-analyzer
```

From a source checkout:

```sh
python -m telotale.ui.main
```

### Choose input and analysis steps

On **Pipeline Setup**, choose a saved **Profile**, select the organism, and set
the input folder and **Output Path**. Then select the required **Analysis Steps**:

| Input Data | Analysis Steps | Purpose |
| --- | --- | --- |
| **POD5 (Raw Signals)** | **Basecalling**, optionally followed by **NanoTel Analysis** | Call bases and separate barcodes; add NanoTel to analyze telomeres. |
| **BAM (Basecalled)** | **NanoTel Analysis** | Analyze BAM reads directly, keeping the original BAM and modification tags; no FASTQ copy is created. |
| **FASTQ** | **NanoTel Analysis** | Analyze sequence reads; use barcode folders directly or demultiplex unsplit input with the configured kit. |

For a complete POD5-to-telomere workflow, select both **Basecalling** and
**NanoTel Analysis**. Select Basecalling first for POD5; NanoTel becomes available
after that selection. For BAM and FASTQ, Basecalling is disabled. Switching inputs
clears incompatible step selections while retaining advanced parameter values.
Saved-project operations are available only through the CLI.
Basecalling retains demultiplexed BAM when alignment or modifications are
requested. Otherwise, Dorado can emit FASTQ directly. Existing BAM is never
converted into additional FASTQ files for NanoTel or basecalling-only runs.
Explicitly requested alignment of unmapped BAM uses a tag-preserving pipe into Minimap2 without a FASTQ file.
Mapping and base-modification options are available in their corresponding
analysis panels and require the appropriate reference files and tools.

For **BAM** input, enable **Display methylation** beside **Run mapping** in Analysis Options to analyze
existing modification tags (MM/ML). It is off by default; tags alone do not start
methylation analysis. This option requires Modkit and a compatible mapped BAM.
For unmapped BAM, select **Run mapping** explicitly; methylation alone never starts
alignment. NanoTel Analysis must be selected. With the option off, the
original BAM and its tags are still retained.

For **BAM** and **FASTQ** input the app checks the reads for adapter and barcode
sequences to tell whether they were trimmed, which sets the telomere-start limit. It
asks only when the result is unclear; the execution log shows what was detected.

Each run creates a new timestamped output directory. Its dashboard HTML,
Excel workbook and barcode-summary PDF are saved directly inside `results/`.
Scientific source files remain in `results/` and intermediate files in `processing/`.
Follow progress in the
execution log and open the generated HTML report when the run completes.
**Cancel** stops active commands and prevents subsequent stages from starting.

### Analysis Options

Profile and organism defaults fill these controls; edit them on Pipeline Setup
to override them for the next run.

| Control | Meaning |
| --- | --- |
| **Minimum read length (bp)** | Minimum total read length, including sequence outside the telomere. |
| **Latest telomere start (bp)** | Latest accepted telomere start in the analyzed read. The same value also sets the read-margin/edge-distance threshold internally. |
| **Minimum density (%)** | Minimum telomeric repeat density, entered as a percentage in the GUI. |
| **Short telomere cutoff (bp)** | Length strictly below which a telomere is counted as short. This reporting cutoff does not itself remove reads. |
| **Run mapping** | Permit mapping when needed; compatible mapped BAMs are reused even when this is off. |
| **Allow 1 mismatch** | Allow one mismatch for canonical telomere motifs only. TVR and TSQ matches are always exact. |
| **Summary only** | Generate the shared dashboard with barcode pages and read tables, plus Excel, while omitting individual-read pages and detailed NanoTel outputs. |

Under **TVR Mode**, select **Preset**, **TSQ1**, **Manual**, or a combination.
Leave all modes unselected to analyze canonical telomeres without selected TVR
patterns. **Preset** forces exact matching and disables **Allow 1 mismatch**.
**TSQ1** initially enables that checkbox; it can be cleared when Preset is not
selected. Manual patterns must contain at least five A/C/G/T bases.

### Refilter saved NanoTel results

Saved-project operations are CLI-only; the GUI accepts POD5, BAM and FASTQ.
Run `python -m telotale.cli refilter PROJECT` (alias: `reanalyze`) to apply
numeric filtering options to saved measurements and regenerate reports. Select
`--summary-only` or `--full` as needed. Saved alignments are refiltered when the
original run included mapping; no new alignment is performed. Outputs are
written to a new run folder, preserving the original project. If the original
run included methylation, the existing refilter service recalculates it using
that run's reference; unavailable dependencies are explained in the log.

Original TVR and mismatch settings are loaded from the source run and locked;
changing them requires a new NanoTel detection run. The recorded trimming state
is reused when available; legacy projects may require confirmation of whether
the reads were trimmed.

Refiltering uses original before-filter NanoTel CSVs, including native sources
compressed in `results/supporting_data/source_data.zip` (or the legacy
`results/nanotel/supporting_data/source_data.zip` location), together with
the recorded settings. Legacy source worksheets remain supported. New Excel
files are presentation reports: keep the complete results folder for refiltering;
a standalone dashboard or workbook is insufficient.
Mapping recalculation reuses the original unfiltered BAMs and alignment summary
in `processing/aligned`, applying the current filters without running alignment
again. Already filtered mapping outputs or Excel alone are insufficient; missing
original alignments produce an error instead of silently rerunning alignment.
The source project is preserved,
and each recalculation creates a new dashboard and Excel workbook. Read sequences
and detail tracks are read from the original project without copying, per-read
links, or ZIP extraction; keep that project available for future rebuilds.

A full report can reuse saved read sequences and detail tracks. Recalculation
does not recreate details that were never exported by the original run.

A completed full refiltering saves its dashboard, `nanotel_results.xlsx` and
`barcode_summary.pdf` directly in `results/`, with one internal `supporting_data/source_data.zip` archive. The archive retains
exact native numeric tables, analysis fields and original detail references.
Loose sources are removed only after the archive has been saved and verified.
Logs and configuration remain in the technical directories. Legacy workbook-only
sources are retained separately under `reports/post_analysis_sources`.

### View results

The dashboard provides an overview and individual barcode pages with statistics,
length plots and searchable, sortable read tables. Available mapping and repeat
details depend on the selected analyses and saved source data. Full reports also
provide individual-read views; **Summary only** omits those views. For mapped reads,
these views show where the read maps on the chromosome; with the bundled human and
mouse references they add NCBI chromosome names, cytobands and a genome browser link
(see [genomic mapping](docs/VISUALIZATION.md#single-read-genomic-mapping)).

Barcode display names can be edited while keeping the original barcode ID
visible. Excluding a barcode removes it from overview graphs and the Key Statistics
table; its barcode page remains accessible. Graphs and tables have save controls,
and an Excel workbook is saved automatically with the run. Browser-only names
and exclusions do not modify that automatic workbook.

The unified Excel workbook combines before/after filtration data in one sheet
per barcode, using a filtration-status column. The summary distinguishes exact,
mismatch and TVR-inclusive measurements, their measured-read denominators and
short-telomere percentages. Barcode summary medians and short percentages use
after-filtration reads; per-barcode sheets retain all detected reads and their
filtration status. Excel is written row by row with centered cells and grouped
measurement headers. Raw sources are retained outside Excel in the verified
compressed source archive. Missing measurements remain **Unavailable**.
Original FASTQ inputs are not copied into `original_reads` in either Full or
Summary mode; keep the original input folder for access to those sequences.
Summary-only runs also remove local `reads` copies after successful report
publication. Numeric summaries and saved mapping results remain available for
refiltering.

`barcode_summary.pdf` is saved automatically beside the Excel workbook in Full
and Summary modes, including CLI runs. It uses the same summary values and
grouped headers, with landscape pages and repeated headings for longer tables.

### Repeat composition and length statistics

Composition assigns each telomere base once. Exact canonical and TSQ matches
have priority. A longer TVR can override them only where the same TVR occurs
in at least two consecutive, complete copies inside the called telomere.
Equal-length canonical or TSQ matches retain priority over ordinary TVRs.
Lower-priority TVR and TSQ matches are rejected as whole matches rather than
shown as partial motifs. These rules affect composition, not telomere detection.

A run-log warning identifies selected TVRs made solely of multiple copies of
canonical or TSQ motifs, including cyclic phases and reverse complements.
The warning does not remove motifs or block analysis.

Barcode length summaries use medians; chromosome-end comparisons use means.
Statistics use available measurements for each method, so denominators can differ.

### Settings and profiles

Open **Settings & Configuration** in the sidebar:

- **Profile settings** stores the sequencing kit, organism-specific TVR presets
  and analysis defaults. Each organism has its own minimum read length, latest
  telomere start, minimum density and short-telomere cutoff within the profile.
- **App settings** stores shared Dorado model paths, reference genomes and the
  default output folder. **Save app settings** saves these independently of profile edits.

The analysis engine is selected automatically. NanoTel supports canonical exact/one-mismatch
searches and exact TVR/TSQ searches, including independent category calls and
repeat composition, and Kaplan–Meier estimates with the existing censoring and
confidence-interval reporting policy. Filtering, mapping post-analysis and
methylation reports also run in Python. Multiple canonical search motifs are
supported without R. Methylation pileup requires modkit.

NanoTel reads BAM directly through Samtools, using primary mapped and unmapped
reads in their original sequence orientation. Secondary/supplementary alignments
are excluded. The source BAM is read-only and retains all modification tags.
Use one source format per input folder; do not mix BAMs with FASTQ copies of the
same reads. Direct BAM input supports single-end Nanopore reads; paired-end inputs
are rejected explicitly. The engine CLI also accepts `--format bam`.

Existing mapped or partially mapped BAMs are reused in their original reference
coordinates, including custom references and BAMs without M5 checksums. A selected
FASTA is not required for reuse. **Run mapping** permits new mapping when needed;
it does not force existing alignments to be remapped. Selected FASTA annotations
require matching reference names, lengths and M5 checksums (or same-run alignment
provenance). Otherwise reports use local BAM coordinates and Modkit receives no
unverified FASTA. Unmapped BAMs align only when mapping is explicitly selected.
Partial BAMs keep their unmapped records. Sorting/index preparation, if necessary,
uses run-owned files and preserves the original BAM and index. See
[alignment policy](docs/ARCHITECTURE.md#alignment-and-bam-reuse) for reference provenance and supported inputs.

TVR presets are separate for Human, Mouse and Zebrafish. Add sequences individually
or paste a list; removal and restoring defaults support Undo. Empty presets are
allowed, and each pattern must contain at least five A/C/G/T bases. Canonical
telomere and TSQ1 motifs remain in the configuration and are not editable on the
Settings page. Choose a kit supported by your installed Dorado version; the kit
list follows the official
[Dorado CLI reference](https://software-docs.nanoporetech.com/dorado/latest/barcoding/barcoding/#cli-reference)
and preserves existing profile kit IDs.

Choose the active **Profile** at the bottom of the sidebar. **Save profile** saves
and activates its settings for subsequent runs. Profiles with custom resource
paths retain them; select **Use app paths**, then **Save profile**, to adopt shared paths.
Older settings migrate on save without losing custom paths.

Use **Create new profile**, **Import / Export**, or **Delete profile** to manage
profiles. Import/export uses workflow configuration JSON, also usable with the
backend `--config` option. **Lab default** cannot be deleted; deleting the active
profile switches back to it. Unsaved edits offer Save/Discard/Cancel when leaving
the page.

Profiles are stored in the operating system's user configuration directory at
`TelomereAnalyzer/profiles.json`, separately from `default_config.json`.
Each run receives its own configuration snapshot, so editing settings during a
run does not change that run's parameters.

## Run backend commands

Run these commands from the repository root. Common options `--config` and
`--output-dir` are accepted before or after the subcommand.

```sh
python -m telotale.cli --help
python -m telotale.cli --config lab_config.json --output-dir runs pod5 Trial_75 /data/pod5 --organism mouse
python -m telotale.cli --config lab_config.json --output-dir runs fastq Trial_75 /data/fastq --organism human --trim-status untrimmed
python -m telotale.cli --config lab_config.json --output-dir runs nanotel Trial_75 /data/fastq
python -m telotale.cli --config lab_config.json --output-dir runs align Trial_75 /data/fastq --organism mouse
python -m telotale.cli --config lab_config.json --output-dir runs post-analysis Trial_75 --no-mapping --no-methylation
```

The workflow commands are `pod5`, `fastq`, `nanotel`, `align`, `post-analysis`, `refilter` and `reports`.

| Command | Command-specific options and behavior |
| --- | --- |
| `pod5 TRIAL INPUT` | `--mapping` / `--no-mapping` (off by default), `--methylation`, `--align-during-basecalling` |
| `fastq TRIAL INPUT` | FASTQ or BAM input; `--trim-status trimmed\|untrimmed` (default: detected from the reads), `--mapping` / `--no-mapping` (on by default), `--has-methylation`, `--bam-is-aligned` |
| `nanotel TRIAL INPUT` | Barcode FASTQ folders; Full runs detection only, Summary also filters and publishes reports; `--trim-status` (default: detected from the reads) |
| `align TRIAL INPUT` | Align input sequences only; does not run NanoTel or publish reports |
| `post-analysis TRIAL` | Process existing workspace outputs; filtration, mapping and methylation default to on; disable with `--no-filtration`, `--no-mapping`, `--no-methylation` |
| `refilter PROJECT` | Restore a saved project or results folder, refilter and rebuild reports; see options below |
| `reports PROJECT` | Rebuild dashboard, Excel and PDF in place from saved results, including archived sources; no analysis or refiltering |

The five fresh-run/workspace commands accept `--config`, `--output-dir` and
`--organism`. Of those commands, every command except `align` also accepts `--summary-only` / `--full` and `--include-km` /
`--no-include-km`; omitted values retain the configuration settings.
Use `python -m telotale.cli COMMAND --help` for a command's full syntax.
The top-level `--help` and `--version` options are also available.

The built-in organisms are `mouse`, `human` and `zebrafish`; `--organism` also
accepts registered reference keys from the configuration. Omit it to retain the
configured default organism and its kit/analysis settings. `post-analysis` keeps its
`--no-filtration`, `--no-mapping` and `--no-methylation` switches. Use an individual
subcommand's `--help` for its arguments. The installed `telomere-analyzer` command
launches the GUI; it does not accept these backend subcommands.

The FASTQ workflow prepares barcode inputs, runs NanoTel, aligns and filters.
After successful telomere post-analysis, the shared workflow publishes the
dashboard and Excel workbook for both CLI and GUI runs, in Full or Summary mode.
No manual `publish_run_report` call is needed. An export failure is logged separately
from completed scientific analysis; the workflow finishes with a warning and the
saved results remain available for report recovery.
Use `--summary-only` or `--full` and `--include-km` or `--no-include-km` to override
saved report settings. Other thresholds, TVR/TSQ sequences, mismatch settings,
tool paths and kits are read from `--config` through the shared configuration manager.
POD5 accepts `--mapping`, `--methylation` and `--align-during-basecalling`.
Methylation requires `basecalling.modified_bases` in the config. FASTQ mapping
defaults to on and can be disabled with `--no-mapping`; POD5 mapping defaults to
off unless requested directly or through methylation/basecalling alignment.
For already aligned BAM inputs with modification tags, use `fastq ...
--has-methylation --bam-is-aligned`; omit `--bam-is-aligned` for unmapped tagged BAMs.
Whether adapters/barcodes were trimmed from the reads sets the telomere-start limit:
untrimmed reads (e.g. Dorado `--no-trim`) use 134 bp by default instead of 50 bp; with the
wrong setting nearly every read is filtered out. For BAM/FASTQ input the GUI and CLI detect
it from the reads: the constant native-barcode flank (shared by NB01-NB96) or one of the 96
barcodes left in the first or last 150 bp of nearly all sampled telomeric reads means
untrimmed, almost none means trimmed. File headers are not used, as
MinKNOW FASTQ does not record trimming. When the result is unclear the GUI asks and the CLI
uses a saved config value or requires `--trim-status`; an explicit `--trim-status` always
wins. POD5 runs infer it from the basecalling and demux `no_trim` settings.
FASTQ files cannot provide those tags.
The `nanotel` command accepts a barcode folder, a root with barcode folders, or
a BAM/FASTQ file with a barcodeNN identity in its name or parent. It performs detection only in
Full mode. Its Summary mode also runs filtering to produce the compact reports.
To retry report generation without rerunning analysis, use the CLI. This replaces
the dashboard, Excel and barcode-summary PDF in the source project using saved
filtering parameters and Full/Summary mode:

```sh
python -m telotale.cli reports /data/PROJECT
```

Full dashboards retain detailed pages, plots and analyzed sequences for all
detected reads, including reads excluded by filtering. Summary-only reports keep
their compact tables and summary plots without the individual-read plot/sequence
payloads. Report recovery follows the saved project's original mode. No read is
removed from a Full report to reduce its size.

Track spill files, HTML spools and Excel worksheet XML use
`PROJECT/processing/report_temp`, avoiding system `/tmp` and requiring no `TMPDIR`
setup. They are closed/deleted on normal completion and handled failure/cancellation.
This still requires sufficient free disk space in the project filesystem. Report
generation resolves read-source folders once per render rather than once per read.
FASTQ/BAM input discovery follows linked folders and ignores repeated file links
and directory-link cycles while preserving logical barcode folder names.

Use `refilter` to restore a saved project and rebuild filtered reports:

```sh
python -m telotale.cli refilter /data/PROJECT
python -m telotale.cli refilter /data/PROJECT/results --summary-only --min-density 0.75 --short-telomere-threshold-bp 3000
```

It uses the same saved-project service as GUI Refilter mode. Options are
`--min-read-length` (bp; 0 disables the minimum-length filter),
`--max-telomere-start` (bp, also sets edge distance), `--min-density` (fraction),
`--short-telomere-threshold-bp`, `--summary-only` / `--full`, `--config`, and
`--output-dir`. Unspecified thresholds and report mode use the source settings.
Explicit thresholds are used directly, without the GUI's trimming adjustment.
If the original trimming state is missing, supply
`--trim-status trimmed` or `--trim-status untrimmed`.

Each invocation creates a new run folder, by default inside the source project's
`Recalculated results` folder. The original project is preserved. Organism,
TVR/TSQ, mismatch and KM settings remain inherited from the source; saved mapping
is refiltered if originally enabled. No new detection or alignment is run.
A standalone dashboard or presentation-only workbook is insufficient.

`post-analysis` operates on an existing analysis workspace and can read NanoTel
summary CSVs inside `supporting_data/source_data.zip`. Use `reports` when only
report files need rebuilding; use `refilter` to create a new refiltered project. There is no named GUI-profile selector on the CLI. Supply
workflow configuration JSON explicitly; GUI App settings and the selected GUI
profile are not loaded automatically by backend commands.
The raw NanoTel CLI remains available as `Rscript src/telotale/resources/data/NanoTel.R --help`.
Its options are separate from the Python workflow CLI; for example, raw R accepts
`--max_mismatch`, whereas the Python workflow reads that value from configuration.
Both routes use the same NanoTel detection and repeat-composition implementation.
The advisory warning for redundant canonical/TSQ multiples is emitted by the
Python NanoTel processor; direct R invocation does not emit that warning.

Standalone report helpers are also available for existing results. These rebuild
reports or combine exported statistics; they do not run detection or refilter
saved measurements like `refilter`:

```sh
python -m telotale.reports.overview.dashboard RESULTS --output NEW_REPORT_FOLDER
python -m telotale.reports.interactive RESULTS --output NEW_REPORT_FOLDER
python -m telotale.reports.exports.kaplan_meier --output-dir OUTPUT_FOLDER BARCODE_KM_CSV
```

The interactive compatibility helper also accepts `--metadata FILE` for explicit
run metadata. Keep the source results available when rebuilding reports.

Example barcode layout:

```text
fastq/
  barcode02/reads.fastq
  barcode19/reads.fastq.gz
```

Do not mix unsplit FASTQ files at the root with barcode folders. Missing files,
empty uncompressed FASTQ files, invalid numerical settings and malformed summary
columns produce explicit errors. Missing analysis values are reported; existing
NA filtering rules are retained rather than converting unknown values to zeros.
An empty filtered result is distinct from a failed analysis.

## Configuration and units

Copy `src/telotale/resources/configs/default_config.json` to a lab configuration file,
then set the paths for reference genomes, the Dorado model and the output root.
Relative configured resource paths are resolved against `src/telotale/resources/`
(or the installed `telotale/resources/` directory),
not against the shell's current directory. The GUI combines read-only defaults,
shared App settings, the selected profile and explicit run choices. The backend
also accepts `--config`. See [configuration](docs/CONFIGURATION.md).

Existing setting names and defaults are retained. In `nanotel`:

- `min_density` and `density_threshold` are fractions between 0 and 1.
- `max_mismatch` is 0 or 1 and applies only to canonical motifs; TVR and TSQ searches use exact matches.
- `short_telomere_threshold_bp` is a positive integer in base pairs.
- `min_read_length`, `read_length`, `max_telomere_start` and `max_edge_distance`
  are measured in base pairs. Optional minimum-length filtering can be disabled
  with null. Existing precedence is retained: the R batch reader prefers
  `min_read_length` over `read_length` when both are present.
- TVR presets, manual patterns and TSQ1 settings keep their current behavior.

Operational constants are documented in
`src/telotale/infrastructure/configuration/constants.py`: 10,000
reads per NanoTel chunk (progress estimation), four lines per unwrapped FASTQ
record and a 0.05-second pipeline polling interval. They do not change biological
thresholds. The four-line counter is a progress estimate, not a full FASTQ validator.

## Output files

Default layout (directory names can be configured):

```text
<output_base>/<trial_or_timestamped_run>/
  processing/
    basecalled/
    demultiplexed/
    fastq/
    aligned/
  results/
    Dashboard_<run>.html       # Dashboard_Summary_<run>.html in Summary mode
    nanotel_results.xlsx       # nanotel_summary.xlsx in Summary mode
    barcode_summary.pdf
    nanotel/
    mapping/
    methylation/
    supporting_data/
    reports/
    logs/
```

Full and Summary use one streaming Excel writer. Native raw and filtered CSVs,
analysis metadata and saved barcode figures are compressed under
`supporting_data/source_data.zip` after publication. Per-read motif and
density tracks retain their existing native storage and are omitted from
Summary loading when compact summaries suffice. Imported Full read tracks are
spilled to a temporary file between barcodes; HTML payloads are also written
incrementally. Temporary files are released on completion or failure, trading
temporary disk space for bounded track memory. No source-fact cells
or detailed motif arrays are embedded in newly generated Excel workbooks.
Visible worksheet values and existing output filenames are preserved. `nanotel_summary_statistics.csv` retains its
threshold-dependent `below_<threshold>bp_pct` column. Alignment writes a temporary
BAM and publishes the final filename only if every pipeline tool succeeds.

## Module responsibilities

- `src/telotale/ui/`: presentation, settings forms and the Qt worker adapter.
- `src/telotale/application/`: the shared execution API, requests, events and stage coordination.
- `src/telotale/workflow/stages/`: scientific tool adapters and saved-project restoration.
- `src/telotale/analysis/`: Python NanoTel, filtering, mapping and methylation algorithms.
- `src/telotale/reports/`: dashboard charts and HTML, Excel and PDF exports.
- `src/telotale/storage/`: immutable source discovery, archives and file-backed read tracks.
- `src/telotale/infrastructure/`: configuration, external commands, logging and paths.
- `src/telotale/resources/r_reference/`: independent legacy R comparison scripts.

See [Architecture](docs/ARCHITECTURE.md) for dependency boundaries and
[Execution](docs/EXECUTION.md) for New, Refilter and Reports modes.

## Verification

Before release, validate an installed package and a representative sequencing
run in Full and Summary modes. Check the generated HTML, Excel and PDF, then
reload the saved results to confirm that refiltering preserves source values.
Regression checks are maintained under `tests/`; see [test instructions](tests/README.md).

## Data retention and compatibility

Supporting data lives in `results/supporting_data/`. Refilter also accepts older
`results/nanotel/supporting_data/` layouts. Keep supporting data with the results
when moving a saved project.

Summary mode retains compact per-read mismatch composition counts, so Mismatch
patterns remains available when one-mismatch analysis was requested and complete
measurements exist. Match positions are not retained. Counts support new Refilter
filter selections; runs without the required counts/details cannot reconstruct them.

### Methylation outputs

Modkit supplies pileup BED data; Python processes and reports it. Raw bedMethyl
percentages (0-100) are normalized to fractions (0-1) before statistics. A value of
100 is displayed as 100%, and site counts use the >50% and >75% thresholds.
The merged `pileup-barcodeXX.bed` is processed once when present; otherwise distinct
per-BAM BEDs are combined without counting a merged file again.

Interactive data lives in `processed_data/interactive_methylation_data.json`.
The optional viewer `shiny_app/index.html` opens locally without a server and
supports chromosome/cell-line filters and Export. Per-chromosome and overview
PNGs use Matplotlib; the standalone interactive HTML output is also retained.

### Post-analysis compatibility

`PostAnalyzer` launches the Python engine in `src/telotale/analysis/post_analysis/`.
Runs save `results/reports/post_analysis_config.json`. Use the `post-analysis` CLI
command; `r-analysis` remains an alias. Existing `r_pipeline_config.json` projects
and `r_analysis` profile sections remain readable. These names do not select R.
The retained scripts in `resources/r_reference/` are independent legacy references.

## Operational limits and release requirements

Barcodes run sequentially; workers can process each barcode in parallel. Cancellation
is cooperative at individual third-party/OS operations. Validate actual desktop,
installed-package, Dorado/POD5 and production-scale behavior on promised environments;
see [runtime limits](docs/EXECUTION.md#cancellation-and-practical-limits) and the
[release checklist](packaging/README.md).

The CLI `reanalyze PROJECT` spelling is an alias for `refilter PROJECT`; both
use the canonical `refilter` execution mode. Use `reports PROJECT` to rebuild
reports without scientific processing. The execution contracts remain `new`,
`refilter` and `reports`; saved-project operations are not exposed in the GUI.
