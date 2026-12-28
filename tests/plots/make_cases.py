"""Plot-input CSVs (as the NanoTel port writes them) for edge cases."""
import csv, json, random, statistics, sys
from pathlib import Path
out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
rng = random.Random(7)
def case(name, n, mismatch=1, na_every=0, short=False, same=False, odd_ids=False, big=False):
    rows = []
    for i in range(n):
        length = 9000 if same else rng.randint(2500, 9_000_000 if big else 140000)
        telo = 3000 if same else rng.randint(1, 15000)
        if na_every and i % na_every == 1:
            telo = None
        rid = f"read&<{i}> extra" if odd_ids and i % 3 == 0 else f"r{i:05d}-{rng.getrandbits(32):08x}"
        rows.append([rid, length, telo])
    rows.sort(key=lambda r: -r[1])
    s = "" if mismatch == 0 else "_mismatch"
    cols = ["sequence_ID", "sequence_length", "telo_density" + s, "Telomere_start" + s,
            "Telomere_end" + s, "Telomere_length" + s, "TelLenMM_RunningMed", "SeqLen_minus_RunMed"]
    seen = []
    with open(out / f"{name}.csv", "w", newline="") as h:
        w = csv.writer(h); w.writerow(cols)
        for rid, length, telo in rows:
            if telo is not None:
                seen.append(telo)
            med = statistics.median(seen) if seen else None
            edge = length - med if med is not None else None
            if short and edge is not None:
                edge = 100.0
            fmt = lambda v: "NA" if v is None else (str(int(v)) if float(v).is_integer() else repr(float(v)))
            w.writerow([rid, length, 0.97, 1, fmt(telo), fmt(telo), fmt(med), fmt(edge)])
    json.dump({"mismatch": mismatch}, open(out / f"{name}.json", "w"))
case("n0", 0); case("n1", 1); case("n2", 2); case("same3", 3, same=True)
case("na50", 50, na_every=7, odd_ids=True); case("r500", 500); case("exact", 120, mismatch=0)
case("alledge", 30, short=True); case("big", 80, big=True); case("r3000", 3000)
def lead(name):
    rows = []
    for i in range(12):
        rows.append([f"q{i}", 100000 - i * 1000, None if i in (0, 1, 5, 11) else 1000 + 37 * i])
    cols = ["sequence_ID", "sequence_length", "telo_density_mismatch", "Telomere_start_mismatch",
            "Telomere_end_mismatch", "Telomere_length_mismatch", "TelLenMM_RunningMed", "SeqLen_minus_RunMed"]
    seen = []
    with open(out / f"{name}.csv", "w", newline="") as h:
        w = csv.writer(h); w.writerow(cols)
        for rid, length, telo in rows:
            if telo is not None: seen.append(telo)
            med = statistics.median(seen) if seen else None
            f = lambda v: "NA" if v is None else repr(float(v)) if not float(v).is_integer() else str(int(v))
            w.writerow([rid, length, 0.97, 1, f(telo), f(telo), f(med), f(None if med is None else length - med)])
    json.dump({"mismatch": 1}, open(out / f"{name}.json", "w"))
lead("lead")
