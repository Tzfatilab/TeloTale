import json, math, sys
from pathlib import Path
def load(path):
    """Read a plotly JSON file with its random data id (cur_data) replaced by "ID",
    so the whole figure, build record (attrs) included, can be compared."""
    text = open(path).read()
    data = json.loads(text)
    return json.loads(text.replace(data["cur_data"], "ID")) if "cur_data" in data else data
def walk(a, b, where, out):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in a.keys() | b.keys():
            if k not in a or k not in b: out.append(f"{where}.{k}: only in {'R' if k in a else 'Py'}"); continue
            walk(a[k], b[k], f"{where}.{k}", out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b): out.append(f"{where}: length R={len(a)} Py={len(b)}"); return
        for i, (x, y) in enumerate(zip(a, b)): walk(x, y, f"{where}[{i}]", out)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
        if not math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-9): out.append(f"{where}: R={a} Py={b}")
    elif a != b: out.append(f"{where}: R={str(a)[:90]!r} Py={str(b)[:90]!r}")
bad = 0
for rf in sorted(Path(sys.argv[1]).rglob("*.plotly.json")):
    pf = Path(sys.argv[2]) / rf.relative_to(sys.argv[1])
    if not pf.exists(): print("MISSING", pf); bad += 1; continue
    out = []; walk(load(rf), load(pf), "$", out)
    print(("SAME    " if not out else "DIFFERS ") + str(rf.relative_to(sys.argv[1])))
    for line in out[:6]: print("    " + line)
    bad += bool(out)
print("RESULT:", "MATCH" if not bad else f"{bad} differ")
