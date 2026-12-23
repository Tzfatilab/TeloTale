# NanoTel R → Python comparison check

Checks that a Python port of `dorado_workflow/data/NanoTel.R` gives the same
results as the R original, read by read, and times both.

## Scripts

- `run_r_baseline.sh IN OUT [barcode ...]` runs `NanoTel.R` on each barcode
  folder in `IN` (a `fastq_pass` folder) with the GUI's "Lab default" human
  settings: pattern `CCCTAA`, TSQ1 `AACCGC`, minimum density 0.75, latest
  telomere start and edge distance 134 bp (untrimmed reads), 1 mismatch, short
  cutoff 2000 bp, no TVRs, `--analysis`, and the subtelomeric FASTA export used
  for mapping. Results go to `OUT/<barcode>/`, timings to `OUT/timing.tsv`.
- `compare_outputs.py REFERENCE CANDIDATE` compares two output folders for one
  barcode. Every reference file must exist in the candidate. Tables are
  compared cell by cell, rows matched on the read ID; numbers within a
  tolerance of 1e-9 count as equal; FASTA files are compared record by record.
  Logs and plot files are skipped. Exit status 0 means everything matches.
  `--verbose` lists every identical file; `--report FILE` saves the report.

## Checks of the check itself

1. Tamper test: one telomere length changed by 6 bp in a copy of the R output
   was the only difference reported, out of 250 files.
2. R against R: a second R run on barcode10 gave identical output (MATCH,
   250 of 250 files), so R is repeatable and exact matching is a fair target.

NanoTel.R already runs on all CPU cores, so timings are only meaningful when
one run has the machine to itself (barcode10's 445 s was).

## Test data

CMRI NanoTelSeq 18-12-2026, human: barcode10 (2,770 reads), barcode02
(17,399 reads), barcode03 (11,344 reads). R took 445 s for barcode10.

## Results: Python port vs NanoTel.R (2026-12-22)

Settings: human, 1 mismatch, no TVRs, untrimmed, mapping on. Times measured
on an idle Mac (arm64, 8 cores), one run at a time.

| Sample | Reads | Telomeric | Post-filter | R | Python | Speed-up | Compare |
|---|---|---|---|---|---|---|---|
| barcode10 | 2,770 | 240 | 224 | 445 s | 5 s | ~90x | MATCH (250 files) |
| barcode02 | 17,399 | 818 | 617 | 2,988 s | 11 s | ~270x | MATCH (828 files) |
| barcode03 | 11,344 | 700 | 608 | 1,875 s | 13 s | ~140x | MATCH (710 files) |
| synthetic edge cases | 3,000 | 1,792 | 178 | 133 s | — | — | MATCH (1,802 files) |

The only byte-level difference: in a few summary cells readr writes 17
significant digits (e.g. `0.98024459078080906`) where Python writes the
shortest form (`0.980244590780809`); both are the same double, and
compare_outputs.py compares numbers numerically.

Run the port: `bash port_check/run_python_port.sh <fastq_pass dir> <output dir> [barcode ...]`
(needs `~/Dorado_python_port/.venv` with numpy). Synthetic reads:
`python port_check/make_synthetic_reads.py <dir> 3000`.

## Post-analysis and figures: Python vs R (2026-12-22)

`dorado_workflow/post_analysis` ports `main_analysis_pipeline.R`, the
filtering step (`batch_nanotel_analysis.R`) and the mapping step
(`batch_mapping_analysis.R`, including candidate ranking, R's `merge()` row
order and the filtered BAM). Methylation was subsequently ported to Python and
validated against R and an official Modkit modified-base BAM fixture; see the
methylation validation section below.
`dorado_workflow/nanotel_port/plots.py` draws NanoTel's two figures and the
report histograms (R's `pretty()`, `hist()` and FFT `density()`), so NanoTel
needs no R either.

- `run_r_analysis_check.sh <r|python> SNAPSHOT OUT` runs either version on a
  copy of a results snapshot. On barcode02, 03 and 10 the outputs match
  (1,822 files; filtered BAMs identical by `samtools view`; only the `@PG`
  paths, and so the `.bai` bytes, differ). R 4 s, Python 1 s.
- `plots/`: `make_cases.py` (22 edge-case inputs: 0, 1, 2 reads, equal
  lengths, missing lengths incl. leading gaps, exact mode, very long reads),
  `run_py.py`, `make_requests.py` (report histograms, with and without
  Kaplan-Meier fields) and `cmp_json.py`. All figures match R's Plotly JSON
  (ignoring plotly's random ids), and the real-data figures for all three
  barcodes match too.
- Full workflow on barcode10 (NanoTel, minimap2, post-analysis, reports):
  all-Python 17 s, Python NanoTel + R post-analysis 23 s, all-R 475 s. All
  outputs, including the Excel cells and zip members, match; only folder paths,
  timestamps, and 1-ulp differences where R's readr misreads its own 17-digit
  numbers differ.

`compare_outputs.py` now also compares BAMs by records (`samtools view -h`
without `@PG`) and other binary files by bytes; `--same-root REF CAND` (give
the same absolute paths as the folders) treats run folders as equal and
`--ignore-line REGEX` skips timestamp lines.


## TVR/TSQ Python migration (2026-12-23)

The Python NanoTel engine now supports exact TVR and TSQ search, the combined
variant-inclusive call, independent TSQ and ordinary-TVR calls, TSQ tandem counts,
raw union coverage, and the existing canonical/TSQ/tandem-TVR composition policy.
Full and Summary use the same compact composition calculation. Full exports
window densities, motif hits and per-read union coverage; the subtelomeric mapping
query uses the combined variant-inclusive boundary, as in R. The NanoTel analysis
filters and length-distribution figures still use canonical exact/one-mismatch
measurements, not the TVR-inclusive length.

`check_tvr_port.py` evaluates the current functions directly from `NanoTel.R` as
an independent reference; it does not copy their outputs into the Python engine.
The 2026-12-23 comparison passed 125 cases: 39 curated cases, 80 deterministic
random cases and six saved real reads. Checked boundaries, densities, raw motif
coordinates, composition, TSQ tandem counts, and Full/Summary agreement. This is
parity on the tested inputs, not a proof for every possible sequence.

```bash
python port_check/check_tvr_port.py
python port_check/check_tvr_port.py --random 80 --real-fasta /path/to/barcode01/reads --real-limit 6
python port_check/check_tvr_cli.py
```

The reference comparison needs R and NanoTel's Bioconductor dependencies. The
CLI integration check needs no R: it runs two Python workers, checks Full/Summary
outputs and mapping FASTA slicing, then imports and assembles both dashboards.
GUI engine routing is checked too: TVR/TSQ, Kaplan-Meier and multiple canonical
motifs use Python. Legacy manual R preferences are ignored.

`python port_check/check_multiple_canonical_cli.py` exercises multiple canonical
motifs with two workers, KM, Full/Summary parity and dashboard import. The R
oracle also covers overlapping motifs, different motif lengths, duplicates,
IUPAC codes, exact/one-mismatch modes, and TVR/TSQ combinations.

Not yet migrated: standalone `--rc`, `--use_filter`, `--check_right_edge` and
nondefault `--subseq_length` options. These standalone options remain available
through direct invocation of NanoTel.R; the GUI no longer falls back to R.

## Kaplan–Meier Python migration

`python port_check/check_km_port.py` compares KM survival steps, risk/event/censor
counts, log-log 95% intervals, medians, reporting decisions, text and statistics
rows against `survival::survfit` and the current `NanoTel.R` functions (213 cases).
Requires R with survival and jsonlite. `python port_check/check_km_cli.py` exercises
Full/Summary CLI exports, KM histogram completeness, run-level CSV aggregation
and dashboard import, together with TVR/TSQ analysis, without R.

KM fits the density/start-filtered population before the edge filter, using a
50 bp read-end margin for complete observations. Visible descriptive completeness
remains based on final-filtered reads. Existing 20% relative CI-width reporting
policy and withheld estimates are preserved.

## Methylation Python migration

`python port_check/check_methylation_port.py` compares the existing R processing
with Python on 58 deterministic boundary, missing-value and randomized BED cases.
Use `--real-bed PATH` to include an existing 18-column pileup BED. R with dplyr,
readr, stringr and jsonlite is required only for the independent oracle.

`python port_check/check_methylation_cli.py` compares the exact modkit argument
list and timeout against the R wrapper, checks the missing-MM/ML skip, and tests
mapping-to-methylation pipeline integration. The mapping output is controlled;
modkit itself is not executed by this test. A real BAM-to-pileup comparison still
requires an installed modkit binary and modified-base BAM data.

The processed CSV, unweighted grouped statistics, coordinate rules and report
match the R reference. A verified unit bug is corrected in both: raw modkit
column 11 percentages are divided by 100 once before summary/display conversion.
Known-value tests cover 0%, 50%, 75% and 100%, including strict threshold behavior. RDS is replaced by `interactive_methylation_data.json`.
`create_shiny_app` now writes `shiny_app/index.html`: an offline Plotly viewer
with chromosome/cell-line filters and the shared Export dropdown. Matplotlib
writes the per-chromosome and overview PNGs. The original interactive HTML
filename remains available. R/Shiny serialization and pixel-identical ggplot
rendering are not promised; the numerical plot inputs are preserved.

A multi-BAM data-loss defect is corrected in both engines: use a barcode's
merged `pileup-barcodeXX.bed` once when present, otherwise concatenate distinct
individual BED exports. An empty individual cannot erase earlier data; an empty
merged file remains authoritative. Multiple merged sources for one barcode fail
explicitly. Row-level summary statistics are unchanged.
Unsupported BED column layouts now fail explicitly rather than generating a
partial or mislabelled analysis.


### Large-report storage and recovery

```sh
python port_check/check_report_recovery.py
```

Checks run-local spill/spool and Excel worksheet XML with an unusable system temp
directory, failed/cancelled report cleanup, preservation of the previous HTML,
loose/archived filtering parity, 1,000 sequence lookups without source discovery,
and linked barcode folders with duplicate/upward-loop links (symlink check skips
when the operating system/account cannot create links). No R or external analysis
tools are required. Full report read detail is retained independently of filtering.


### Dashboard recovery edge cases

```sh
python -m unittest discover -s port_check -p "check_report*.py" -v
```

The recovery and edge-case suites cover fresh source indexes between builds,
legacy direct FASTA storage, empty/plot-only placeholder folders, moved and
relative source paths, archived UTF-8 BOM manifests, invalid/duplicate references,
missing optional detail sources in Summary mode, malformed FASTA/gzip and read
identifiers, disk-full/locked-file/cancellation cleanup, empty-project protection,
unreadable input validation, and ambiguous cross-barcode input links. Symlink
tests skip only when the platform/account cannot create links. Tests intentionally
inject write failures; judge their outcome by the final unittest result.

Full reports retain detected-read details, including reads excluded by filtering.
Full recovery reports missing required original detail folders explicitly. Summary
recovery can use its retained tables/aggregates without optional original tracks;
missing detail-dependent information stays unavailable and is noted in the report.

## Naming and report recovery regressions

```bash
python -m unittest discover -s port_check -p 'check_report*.py' -v
python -m unittest discover -s port_check -p 'check_post_analysis_names.py' -v
```

These maintained checks use self-cleaning temporary directories. They cover old
and new profile/config names, the `post-analysis` CLI and its `r-analysis` alias,
archived inputs, report scratch storage, cancellation, missing details and links.
Generated comparison runs and local dependency installations are not test source.
