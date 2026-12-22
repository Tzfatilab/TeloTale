import json, random
rng = random.Random(3)
reqs = []
def add(i, lengths, km=False, mm=1, bc="barcode07"):
    reqs.append({"id": f"req{i}", "barcode": bc, "mismatch_allowance": mm, "include_km": km,
                 "lengths_bp": lengths, "read_ids": [f"id{j}&x" for j in range(len(lengths))]})
add(1, [rng.randint(100, 20000) for _ in range(800)])
add(2, [rng.gauss(5000, 900) for _ in range(300)], km=True)
add(3, [], km=True); add(4, [4200]); add(5, [0, -5, 300, 300.5, 12000], mm=0, bc="sample A")
add(6, [rng.randint(1, 40) for _ in range(50)], km=True, bc="bc3")
json.dump(reqs, open("requests.json", "w"))
