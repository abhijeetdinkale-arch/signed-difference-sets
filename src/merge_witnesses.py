#!/usr/bin/env python3
"""
Decode results/sa_hits.txt into Gordon's invariant-factor coordinate format and merge
with results/new_witnesses.json (39 total unique Open -> Yes witnesses).
"""

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SDS_PATH = ROOT / "data" / "sds.json"
WITNESS_PATH = ROOT / "results" / "new_witnesses.json"
SA_HITS_PATH = ROOT / "results" / "sa_hits.txt"

NAME_RE = re.compile(r"^SDS\((\d+),(\d+),(-?\d+),\[([^\]]+)\]\)$")


def parse_name(name: str):
    m = NAME_RE.match(name)
    if not m:
        raise ValueError(f"Bad name: {name}")
    return int(m.group(1)), int(m.group(2)), int(m.group(3)), [int(x) for x in m.group(4).split(",")]


def decode_idx(idx: int, G: list):
    d = len(G)
    if d == 1:
        return idx
    el = [0] * d
    tmp = idx
    for i in range(d - 1, -1, -1):
        el[i] = tmp % G[i]
        tmp //= G[i]
    return el


def main():
    with SDS_PATH.open("r", encoding="utf-8") as f:
        sds_data = json.load(f)
    with WITNESS_PATH.open("r", encoding="utf-8") as f:
        witnesses = json.load(f)

    # Keep only deterministic/algebraic entries if re-run
    by_name = {w["name"]: w for w in witnesses if not w.get("family", "").startswith("Family F (")}

    if SA_HITS_PATH.exists():
        with SA_HITS_PATH.open("r", encoding="utf-8") as f:
            for line in f:
                parts = line.strip().split()
                if not parts:
                    continue
                name = parts[0]
                v, k, lam, G = parse_name(name)
                vals = [int(x) for x in parts[1:]]
                assert len(vals) == v, f"Length mismatch for {name}: {len(vals)} != {v}"
                assert sds_data[name]["status"] == "Open", f"{name} is not Open!"
                P = [decode_idx(i, G) for i, val in enumerate(vals) if val == 1]
                N = [decode_idx(i, G) for i, val in enumerate(vals) if val == -1]
                assert len(P) + len(N) == k
                if name not in by_name:
                    by_name[name] = {
                        "name": name,
                        "v": v,
                        "k": k,
                        "lambda": lam,
                        "group": G,
                        "family": "Family F (Parallel SA Search)",
                        "method": "Parallel incremental-swap simulated annealing (sds_search.cpp)",
                        "P": P,
                        "N": N,
                    }

    EXHAUST_PATH = ROOT / "results" / "exact_exhaust.json"
    if EXHAUST_PATH.exists():
        with EXHAUST_PATH.open("r", encoding="utf-8") as f:
            ex = json.load(f)
        for item in ex:
            if item.get("status") == "Yes":
                name = item["name"]
                if name in sds_data and sds_data[name].get("status") == "Open" and name not in by_name:
                    v, k, lam, G = parse_name(name)
                    by_name[name] = {
                        "name": name,
                        "v": v,
                        "k": k,
                        "lambda": lam,
                        "group": G,
                        "family": "Family G (Exact Quotient-Lifting Exhaust)",
                        "method": "Exact Z_13 quotient-lifting exhaustive solver (exhaust_v39.cpp)",
                        "P": item["P"],
                        "N": item["N"],
                    }

    merged = [by_name[k] for k in sorted(by_name.keys(), key=lambda s: (parse_name(s)[0], parse_name(s)[1], parse_name(s)[2], s))]
    with WITNESS_PATH.open("w", encoding="utf-8") as f:
        json.dump(merged, f, indent=2)
    print(f"Merged total unique witnesses: {len(merged)}")


if __name__ == "__main__":
    main()
