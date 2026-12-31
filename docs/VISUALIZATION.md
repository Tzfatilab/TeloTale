# Visualization standard

The shared scientific theme is
`src/telotale/reports/assets/visualization_theme.json`. Production Python and
browser JavaScript renderers consume it. Use semantic roles and plot-family
overrides rather than disconnected palettes. Interface tokens live in
`resources/design.json`. Presentation changes must preserve measurements,
coordinates, fitting, filtering and biological meaning.

## Semantic roles

Single-read plots use `singleRead.semantic` and `singleRead.nucleotides`, overriding
the generic theme for the restored read view:

| Meaning | Color | Visual form |
| --- | --- | --- |
| Canonical telomere/motifs | `#7C3AED` | Region band and motif blocks |
| Canonical density | `#3979CC` | Connected line |
| Density allowing mismatches | `#D4651B` | Connected line |
| Mismatch extension/motifs | `#008060` | Separate extension and marks |
| Subtelomere | `#000000` | Context segment |
| Genome mapping | `#276BD1` | Separate mapping track |

Distributions use `population`: shorter purple `#8050B0`, longer teal `#007F76`,
combined charcoal `#343A40`, observed neutral gray `#DDE2E8`. Do not imply observed
reads belong to a fitted population without classification. Preserve direct median
labels, subtle fills and existing legend visibility/settings.

`barcodeDistribution` retains green ordinary reads, purple short reads and dark
summary bars. `readLength` retains coral total-read length, a thin green connected
telomere line with small markers and a prominent solid blue running median.
Do not replace plot-family styles globally with the generic semantic palette.

## Interaction and accessibility

Use the reusable Export component for PNG/interactive HTML where supported; export
current data and selected settings. Keep labels, legends, hover values, units and
number formatting consistent. Preserve interactions and reference lines.

Use labels, spatial association and appropriate forms alongside color. Check
contrast, color-vision simulations and grayscale when changing palettes. Faint
fills/gridlines are not the only information source. Avoid unnecessary borders
or markers. Verify full/compact widths, toolbar/label overlap and exported output.
Simulations alone do not establish universal accessibility conformance.


## Single-read genomic mapping

The read density, motif and nucleotide tracks share the analyzed-read axis.
A blue bracket marks the selected exported query interval. The chromosome uses
an independent reference axis; query span and reference span are reported
separately. Selecting an alignment changes presentation only, not mapping selection.
All exported alignments remain selectable. The connector follows zoom/resize and
is recalculated for PNG export; interactive HTML includes its local runtime.

`infrastructure.external_tools.ncbi_metadata` retrieves bounded NCBI Datasets
metadata for an explicit versioned assembly accession. `storage.reference_metadata`
resolves and caches it once during Full report preparation. Summary reports skip
this payload. Viewing either report requires no network access. No genome is
downloaded for visualization. Assembly versions are never inferred from species,
and different builds or paired assemblies are never automatically substituted.

The selected FASTA comes from saved `mapping_analysis.reference_path`. Set
`mapping_analysis.assembly_accession`, or supply `<reference>.metadata.json`:

```json
{
  "assembly_accession": "GCF_009914755.1",
  "reference_sha256": "SHA256 of the local FASTA with CR bytes removed",
  "segments": {
    "local-sequence-name": {
      "accession": "NC_060932.1",
      "start": 100000,
      "end": 120000,
      "reverse": false
    }
  }
}
```

This is a schema example, not an annotation for a bundled reference. Segments
require an authoritative reference-preparation record; never guess their offsets.
Their coordinates are 0-based half-open and their length must equal the local
sequence length. Versioned sequence names require exact sequence-length matches.
Generic aliases and transformed segments additionally require the matching local
FASTA SHA256 binding. A manifest declares reference provenance; its checksum does
not independently prove the scientific correctness of a user-supplied transform.

The reference checksum is the SHA256 of the FASTA with CR bytes removed, so the
LF checkout on macOS/Linux and the CRLF checkout git writes on Windows give the
same value: `tr -d '\r' < reference.fasta | sha256sum` (`shasum -a 256` on
macOS). A checksum of the exact file bytes is also accepted, in manifests and
catalog keys.

Metadata is cached by exact assembly accession in `results/reports/reference_cache`
and snapshotted in `results/reports/reference_metadata.json` for offline/moved
projects. NCBI GDP bands are accepted only for the exact accession, with validated
boundaries. Some GDP files use assembly-unit accessions instead; these are not
silently applied to another accession. Invalid bands disable that sequence's
ideogram, preserving valid chromosomes. Missing bands produce a neutral length-
scaled track without inferred arms or centromeres. Without assembly identity,
FASTA/FAI or BAM-header lengths supply local coordinates and NCBI region links
are omitted. Missing lengths never become inferred chromosome sizes.

For a custom circular sequence without NCBI metadata, the sidecar may include
`"local_sequences": {"plasmid-A": {"length": 5432, "topology": "circular", "role": "plasmid"}}`.
The declared length must match the actual local sequence. Circular sequences are
shown as a coordinate track linearized at the reference origin, explicitly labeled;
origin-crossing supplementary mappings remain separate selectable alignments.


Bundled human and mouse reference metadata is stored in
`src/telotale/resources/reference_metadata/`. `references.json` selects transforms
by the SHA256 of the complete local FASTA with CR bytes removed, regardless of its
filename, location or line endings; new entries must use that checksum.
Human T2T-CHM13v2.0 (`GCF_009914755.1`) has 48 validated chromosome-end segments.
Mouse T2T_mhaESC_v1.0 (`GCA_050437135.1`) has 31 validated segments. Each segment
was compared in full against its versioned NCBI sequence interval. The two mixed
mouse head sequences and two mouse Y records remain local-only; no unique genomic
placement is asserted for them. Reference files and analysis outputs are unchanged.

Official sequence lengths, accessions, aliases and available exact-build cytobands
are embedded once and work offline. NCBI provides no compatible GDP cytobands for
the bundled mouse assembly, so its chromosome track uses a neutral chromosome
with the exact mapped interval. Human chromosome 21 cytobands are omitted because
the official GDP file contains an inverted interval. These cases never borrow
bands or centromeres from GRCh38, GRCm39, or another build. Sources:
https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCF_009914755.1/dataset_report
and
https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCA_050437135.1/dataset_report.

Mapping runs persist the selected reference path for report rendering even when
methylation is disabled. Older projects without that path recover local sequence
lengths from BAM headers in nested workflow alignment directories, once per
report. Without a validated length, the mapping panel uses a compact metadata
layout instead of reserving an empty chromosome track.

The chromosome renderer uses a slim NCBI-style ideogram with rounded end caps,
a fine outline, gray-blue staining and pink acen bands. A curved centromeric waist
is drawn only at a shared boundary between supplied p- and q-arm acen bands.
Rounding changes the silhouette only: all band boundaries, genomic coordinates,
hovers, mapped intervals and export data retain their exact source values.
