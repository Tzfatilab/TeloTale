# Non-Python Resource Inventory

This document records whether each non-Python resource is installed with the package, supplied by
Conda, kept external, excluded, or awaiting a decision. Update the provenance and checksum whenever
a resource is replaced or regenerated.

Status values:

- `SHIP`: install the resource with this package.
- `CONDA DEPENDENCY`: install it from an existing Conda package.
- `EXTERNAL`: the user obtains it separately and configures or detects its path.
- `EXCLUDE`: do not put it in release archives or installed packages.
- `AWAITING DECISION`: do not package it until the stated question is resolved.

## Current Decisions

| Resource | Status | Reason and remaining work |
| --- | --- | --- |
| Python workflow and GUI source | `SHIP` | The installed `telomere-analyzer` command launches the GUI; backend-only workflow subcommands are not exposed as the public entry point. |
| `src/telotale/resources/data/NanoTel.R` | `SHIP` | Created and owned by the lab; included as package data for standalone legacy use and independent comparisons. |
| Core scripts under `src/telotale/resources/r_reference/` | `SHIP` | Retained for standalone legacy use and R/Python comparisons; the GUI runs the Python implementation. |
| `src/telotale/resources/configs/default_config.json` | `SHIP` | Included as read-only defaults. The GUI supplies input, output, organism, and run settings at runtime; App settings and profiles supply external reference/model choices. |
| GUI icons | `SHIP` | Nine PNG assets and the recalculation SVG are included. Keep icon paths in the explicit package-data allowlist. |
| Human chromosome-end FASTA | `SHIP` after completing provenance | Upstream T2T data is CC0; record the exact source file and transformation procedure. |
| Mouse chromosome-end FASTA and index | `AWAITING DECISION` | Exact upstream assembly, URL, terms, and transformation procedure are unknown. |
| Zebrafish GRCz12tu reference FASTA | `AWAITING DECISION` | Preferred outcome is to ship it like the human and mouse references. It is temporarily excluded because the local file is absent and its exact source/redistribution record still needs confirmation. External download is a fallback only. |
| Dorado executable | `EXTERNAL` | Users install the lab-tested Dorado version separately; its exact executable version still needs to be recorded in `DORADO_COMPATIBILITY.md`. |
| Dorado neural-network model | `EXTERNAL` | The initial package is pinned to `dna_r10.4.1_e8.2_400bps_sup@v5.2.0`; approximately 315 MB and subject to ONT redistribution terms. |
| minimap2, samtools, Modkit, Python, R, and language libraries | `CONDA DEPENDENCY` | Declare these in the Bioconda recipe rather than copying their files into this repository. Modkit is supplied by `ont-modkit` in the base package. R and its libraries are optional legacy/validation dependencies. |
| User POD5, BAM, FASTQ, and result files | `EXCLUDE` | User data and generated output are never distribution resources. |
| Sanitized integration FASTQ/BAM fixtures | `CONDA TEST METADATA` | Sample/run identifiers use anonymous test labels; lab authorization for public redistribution was recorded on 2026-08-05. Excluded from wheel, sdist, and the installed runtime, but conda-build stores `test.source_files` under the downloadable artifact's `info/test` metadata. |
| Windows executable and installer artifacts | `EXCLUDE` | Native Windows distribution is deferred to a separately built and validated executable; it is not part of the Bioconda recipe or Python package archives. |

## How Installed Paths Work

Package resources do not need a fixed path chosen by the team. Conda installs them beneath its
environment prefix, for example under `site-packages/telotale/resources/`, and the application locates
them relative to the installed Python modules.

- The `PostAnalyzer` launches `telotale.analysis.post_analysis` with the
  current Python interpreter; it does not invoke R.
- When invoked directly, legacy R entry scripts determine their own directory and source the sibling files under
  `resources/r_reference/functions/` relative to that directory.
- `ConfigManager` resolves relative resource paths against the installed `telotale/resources`
  directory rather than the user's current working directory.
- The GUI supplies the selected input/output locations and analysis overrides in memory. It does not
  edit the installed default configuration.

The legacy R reference files retained for compatibility and comparisons are:

- `resources/r_reference/main_analysis_pipeline.R`
- `resources/r_reference/batch_mapping_analysis.R`
- `resources/r_reference/batch_methylation_prep.R`
- `resources/r_reference/batch_nanotel_analysis.R`
- the `.R` files under `resources/r_reference/functions/`

Do not include `.RData`, `.Rhistory`, `r_analysis.Rproj`, the `47911FD4/` RStudio session directory,
debug scripts, or notebook/session artifacts. They are development state.

## External resource configuration

App settings and Settings & Configuration provide model/reference selectors. Shared
paths and profile overrides are persisted without editing installed defaults.
**Use app paths** adopts shared choices. CLI supports `--config`; explicit run options
override selected configuration. Relative paths resolve under installed resources.

Tools are discovered through configured mechanisms and PATH as applicable. Workflows
validate required resources; non-POD5 input does not require a Dorado model. Missing
resources need actionable errors. Verify selection, readability, persistence and path
handling on each promised platform. See [configuration](../docs/CONFIGURATION.md)
and [installation](../INSTALL.md).

## Where Shipping Is Declared

This inventory records the decision and provenance, but it does not install files by itself.

- `pyproject.toml` controls which non-Python files enter the Python wheel through
  `[tool.setuptools.package-data]`. Because the resources live under `src/telotale/`, this is the
  main file-level inclusion point.
- The source archive must also be inspected to ensure approved resources are present and excluded
  resources are absent. Add a manifest rule only if the standard build does not match the inventory.
- `packaging/bioconda/meta.yaml` declares runtime dependencies and tests. It normally does not list
  each R script, icon, or configuration file because `build.sh` installs the already-defined Python
  package contents.
- Bioconda tests must verify that installed resources can be found and that excluded resources were
  not bundled accidentally.

## Lab-Owned NanoTel Script

- Local path: `src/telotale/resources/data/NanoTel.R`
- Ownership: created by the lab
- Distribution decision: ship with the package
- Size: 140,443 bytes
- SHA256: `8FE3261EB2F7651E3F236B467060C36CF1E47E8D83525C38E71453A61C0EC2E3`
- Packaged path: resolved through `ConfigManager.get_nanotel_script_path()`

## Human T2T Chromosome-End Reference

- Local path: `src/telotale/resources/data/references/Human/T2T-CHM13-150KchrHeadTail-Yincluded-telo-trimmed.fasta`
- Size: 7,234,382 bytes
- Records: 48 chromosome head/tail sequences
- SHA256: `2756FBA0833F69256F38EDAA992ED99BC8C8E0A6306C05E2DF095AEA0CCF56FD`
- Probable upstream assembly: T2T-CHM13v2.0 (T2T-CHM13 plus chromosome Y)
- Upstream project: https://github.com/marbl/CHM13
- Upstream data terms: CC0/public domain; acknowledge the Telomere-to-Telomere Consortium
- Distribution decision: ship after the two release blockers below are completed

Release blockers:

- `PACKAGING TODO [HUMAN-REFERENCE-SOURCE]`: record the exact downloaded filename, version, URL,
  accession, and download date. Do not rely only on the derived local filename.
- `PACKAGING TODO [HUMAN-REFERENCE-DERIVATION]`: record or add the reproducible commands/script that
  extracted 150 kb chromosome ends, included Y, and trimmed telomeric sequence.

## Mouse Chromosome-End Reference

- Local path: `src/telotale/resources/data/references/Mouse/mouse.241018.v1.1.0.-40k_edges-telo-trimmed-Y-included.fasta`
- Index path: the same filename with `.fai` appended
- FASTA size: 1,435,475 bytes
- Records: 35 chromosome head/tail sequences, including combined head references
- FASTA SHA256: `81E502256D568F250117DBB07B2D8374D642738E6F80AF68A4743D69E769452D`
- Index SHA256: `026C5EFE6DCBE57BE1C54A8DD551E5D0B2623AD0C9F913D22ABD15EBE60E0ADB`
- Distribution decision: await provenance; the local name and headers do not identify the assembly

Release blockers:

- `PACKAGING TODO [MOUSE-REFERENCE-SOURCE]`: obtain the exact database, assembly accession/version,
  download URL, download date, and source terms from the team member who created the derivative.
- `PACKAGING TODO [MOUSE-REFERENCE-DERIVATION]`: document how the 40 kb edges, telomere trimming,
  chromosome Y, and combined head records were produced.
- Regenerate the `.fai` from the final packaged FASTA and verify both checksums.

If the original assembly came from NCBI molecular databases, NCBI itself places no restrictions on
data use or distribution, but it does not transfer or guarantee rights claimed by submitters. Record
the exact assembly before relying on that policy: https://www.ncbi.nlm.nih.gov/home/about/policies/

## Zebrafish GRCz12tu Reference

- Configured path: `src/telotale/resources/data/references/ZebraFish/GCF_049306965.1_GRCz12tu_genomic.fasta`
- Assembly: NCBI RefSeq `GCF_049306965.1`, GRCz12tu
- Source record: https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_049306965.1/
- Local state: missing from this checkout and ignored by the current Git configuration
- Preferred distribution decision: ship the reference with the package, consistent with the human
  and mouse workflow experience
- Temporary status: excluded while the exact download, redistribution terms, file size, and checksum
  are confirmed; this exclusion is not a preference for an external-reference workflow
- Fallback only: if redistribution cannot be approved or package-size limits make bundling impossible,
  document a reproducible NCBI download command and support a per-user external path
- Remaining work: recover the exact local FASTA, confirm its source and terms, record its checksum,
  assess the resulting package size, and determine whether the full assembly or a reproducible
  chromosome-end derivative is the correct runtime resource

When redistributing NCBI-derived molecular data, acknowledge NLM/NCBI, do not imply endorsement, and
state when a bundled snapshot may not be current: https://www.nlm.nih.gov/databases/download.html
