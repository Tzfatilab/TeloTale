# Dorado compatibility and workflow scope

Dorado is external to the Python package and draft Bioconda recipe. The GUI uses
it for POD5 basecalling/demultiplexing; existing FASTQ/BAM analysis does not invoke
Dorado. See [installation](../INSTALL.md).

## Workflow boundary

Desktop workflows include POD5 Basecalling, POD5 Basecalling followed by NanoTel,
and NanoTel on existing FASTQ/BAM. Saved projects support Refilter and Rebuild
reports only. Backend stage commands also support development/composition; their
presence does not establish independent public support guarantees.

The POD5 workflow invokes `dorado basecaller` and `dorado demux`. Basecalling may
include alignment and modified-base calls according to settings. Other alignment
uses minimap2/samtools, not `dorado aligner`. Verified mapped BAMs follow the shared
[reuse policy](../docs/ARCHITECTURE.md#alignment-and-bam-reuse).

## Model and executable

The initial model configuration is `dna_r10.4.1_e8.2_400bps_sup@v5.2.0`.
The model version is not the Dorado executable version. Record the tested
`dorado --version`, model identifier/checksum and supported machine/tool setup
before release. Test new combinations before promising compatibility; update
configuration, installation instructions and this policy together.

## Barcoding kit

Read-only defaults currently select `SQK-NBD114-96`. Settings & Configuration has
a kit selector; profiles may select another kit. It must match library preparation
and be supported by the installed Dorado. A wrong kit can reduce classification or
send reads to `unclassified`. Record validated kit choices in release scope;
the selector does not prove all listed combinations have been tested.

## Methylation

For POD5, the GUI offers no modified-base calling, `5mCpG`, and `5mCpG + 5hmCpG`.
Confirm supported modes against the pinned model/executable and validate their
complete signal-level path before release. BAM methylation is an explicit NanoTel
option requiring modification tags and Modkit, not another Dorado run. Preserve
tags through authorized mapping. FASTQ cannot carry them.

Generated tagged BAMs exercise downstream mapping/pileup, not signal-level calling.
Use approved POD5 input to verify generated BAMs, barcodes, summaries, optional
alignment and MM/ML tags.

## Release requirements

- Record the executable, model and kit combinations to support.
- Decide which modified-base modes are included.
- Validate authentic POD5 basecalling/demultiplexing and applicable NanoTel/report paths.
- Verify output populations, tags and failure/cancellation feedback.
- Retest promised GPU/CPU and operating-system setups.
- Keep the [release checklist](README.md), user instructions and inventory consistent.
