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

## Post-analysis (r_analysis) and figures: Python vs R (2026-12-22)

`dorado_workflow/r_analysis_port` ports `main_analysis_pipeline.R`, the
filtering step (`batch_nanotel_analysis.R`) and the mapping step
(`batch_mapping_analysis.R`, including candidate ranking, R's `merge()` row
order and the filtered BAM). Methylation still runs `batch_methylation_prep.R`
(it could not be checked here: no modkit and no MM/ML tags in the test data).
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
