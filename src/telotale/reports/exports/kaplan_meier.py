"""Combine assessed NanoTel KM rows once per run; never refit or pool medians."""
import argparse
from pathlib import Path
from telotale.contracts.kaplan_meier import KM_FIELDS, RUN_FIELDS, KM_STATUSES
from telotale.analysis.nanotel.km_statistics import write_km_run_statistics


if __name__ == "__main__":
    # Standalone R runs have no run coordinator: supply their barcode CSVs explicitly.
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("sources", nargs="+", type=Path)
    args = parser.parse_args()
    write_km_run_statistics(args.sources, args.output_dir)
