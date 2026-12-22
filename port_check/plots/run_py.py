import csv, json, sys
from pathlib import Path
from dorado_workflow.nanotel_port import plots
cases, out = Path(sys.argv[1]), Path(sys.argv[2])
for f in sorted(cases.glob("*.csv")):
    m = json.load(open(f.with_suffix(".json")))["mismatch"]
    rows = []
    for r in csv.DictReader(open(f)):
        rows.append({k: (v if k == "sequence_ID" else (None if v == "NA" else float(v))) for k, v in r.items()})
    plots.render(rows, out / f.stem, f.stem, 1000.0, m)
