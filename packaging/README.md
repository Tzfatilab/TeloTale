# Packaging and release requirements

The Python package and Bioconda recipe are drafts. Do not publish `0.0.0` or submit
a recipe with unresolved `PACKAGING TODO` release blockers.

## Release decisions

| Requirement | Remaining work | Authoritative location |
| --- | --- | --- |
| Identity | Confirm package/command names and maintainers | `pyproject.toml`, `bioconda/meta.yaml` |
| Version | Select version, authoritative source and tag policy | Python metadata, recipe and Git tag |
| License | Approve license/SPDX identifier and add file/metadata | Root license file, Python metadata and recipe |
| Attribution/support | Confirm authors, maintainers and public URLs | Python metadata and recipe |
| Source archive | Supply tagged archive URL and exact checksum | `bioconda/meta.yaml` |
| Resources | Resolve reference provenance, derivation and redistribution | [Resource inventory](RESOURCE_INVENTORY.md) |
| Dorado/POD5 | Record executable/model/kit compatibility; validate real signals | [Dorado compatibility](DORADO_COMPATIBILITY.md) |
| Installation | Build/install on declared Python and platform targets | [Installation](../INSTALL.md), Python metadata and recipe |
| Integration | Validate source/installed paths, GUI/CLI and scientific outputs | [Test guide](../tests/README.md) |

Replace placeholders only after decisions and validation. Keep instructions consistent
with intended distribution and supported tool versions. A local checkout's reference
or model files are not automatically present in a wheel.

## Package boundary

`pyproject.toml` is authoritative for direct Python dependencies and the explicit
package-data allowlist. The package includes code, approved defaults, report assets,
icons and independent R reference scripts. Reference FASTAs, Dorado, model weights,
user data and results are excluded by that allowlist. Resource inclusion still
requires the inventory's approvals.

Production analysis/reporting use Python. samtools processes BAMs, minimap2 performs
new mapping and Modkit performs requested pileup. Dorado and its pinned SUP model
are external POD5 prerequisites. R libraries support only direct legacy scripts and
comparison tests; see [validation requirements](../tests/README.md#automated-quality-gates). The draft Bioconda recipe
separates the Python base package from an optional R extension.

## Resource configuration

App settings provides shared model/reference paths. Profiles can retain custom
paths or adopt shared choices using **Use app paths**. CLI accepts `--config`.
Defaults stay read-only. See [configuration](../docs/CONFIGURATION.md).
External files and credentials are not distribution resources.

## Validation before publication

Build the wheel/source archive and a fresh Conda package; inspect their payloads.
Check commands/imports outside the checkout, assets, external resources and New,
Refilter and Reports workflows in Full/Summary. Test the minimum supported Python
and each promised OS/tool setup.

Indexing uses positional output compatible with samtools 1.13 and newer; preserve
temporary creation and atomic publication. Exercise mapped/partial reuse, sorting,
source/index preservation, cancellation and real Modkit integration.

Native Windows tool builds and desktop platforms need separate qualification.
Editable or WSLg checks do not certify every OS. Keep installed-wheel, actual desktop
startup, authentic POD5 and production-scale performance gates explicit. Keep the checklist current with the supported release scope.
