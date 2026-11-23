#!/usr/bin/env python3
"""
Completely standalone independent verification suite for all claims in this repository.
Imports NOTHING from src/. Re-implements theorem checks, direct group-ring convolution,
complex DFT character checks, and pure-Python v=39 quotient-lifting exhaust independently.
"""

import cmath
import csv
import itertools
import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SDS_PATH = ROOT / "data" / "sds.json"
THEORY_CSV = ROOT / "results" / "theory_closures.csv"
WITNESS_JSON = ROOT / "results" / "new_witnesses.json"
EXHAUST_JSON = ROOT / "results" / "exact_exhaust.json"

NAME_RE = re.compile(r"^SDS\((\d+),(\d+),(-?\d+),\[([^\]]+)\]\)$")


def parse_name(name: str):
    m = NAME_RE.match(name)
    if not m:
        raise AssertionError(f"Malformed name: {name}")
    return int(m.group(1)), int(m.group(2)), int(m.group(3)), [int(x) for x in m.group(4).split(",")]


# ---------------------------------------------------------------------------
# 1. Independent Witness Verifiers A (Convolution) and B (DFT Characters)
# ---------------------------------------------------------------------------
def verify_witness_convolution(G: list, P: list, N: list, k: int, lam: int):
    d = len(G)
    v = 1
    for gi in G:
        v *= gi

    def norm(el):
        if d == 1:
            assert isinstance(el, int), f"Cyclic element must be int: {el}"
            assert 0 <= el < G[0], f"Out of bounds: {el}"
            return (el,)
        assert isinstance(el, list) and len(el) == d, f"Bad element {el} for {G}"
        for i in range(d):
            assert isinstance(el[i], int) and 0 <= el[i] < G[i], f"Out of bounds {el} for {G}"
        return tuple(el)

    Pt = [norm(x) for x in P]
    Nt = [norm(x) for x in N]
    assert len(set(Pt)) == len(Pt), "Duplicate in P"
    assert len(set(Nt)) == len(Nt), "Duplicate in N"
    assert not (set(Pt) & set(Nt)), "Overlap between P and N"
    assert len(Pt) + len(Nt) == k, f"|P|+|N|={len(Pt)+len(Nt)} != k={k}"

    # Build full dense array a[vec] in {-1, 0, +1}
    a = {}
    for x in Pt:
        a[x] = 1
    for x in Nt:
        a[x] = -1

    all_elems = list(itertools.product(*[range(g) for g in G]))
    zero = tuple([0] * d)
    for diff in all_elems:
        tot = 0
        for x, ax in a.items():
            y = tuple((x[i] - diff[i]) % G[i] for i in range(d))
            tot += ax * a.get(y, 0)
        expected = k if diff == zero else lam
        assert tot == expected, f"Convolution mismatch at {diff}: got {tot}, expected {expected}"


def verify_witness_dft(G: list, P: list, N: list, k: int, lam: int):
    d = len(G)
    v = 1
    for gi in G:
        v *= gi
    Pt = [(x,) if d == 1 else tuple(x) for x in P]
    Nt = [(x,) if d == 1 else tuple(x) for x in N]
    n = k - lam
    s2 = lam * (v - 1) + k

    roots = [[cmath.exp(2j * math.pi * r / gi) for r in range(gi)] for gi in G]
    zero = tuple([0] * d)
    for u in itertools.product(*[range(g) for g in G]):
        chi_D = 0j
        for x in Pt:
            val = 1j * 0 + 1.0
            for i in range(d):
                val *= roots[i][(u[i] * x[i]) % G[i]]
            chi_D += val
        for x in Nt:
            val = 1.0 + 0j
            for i in range(d):
                val *= roots[i][(u[i] * x[i]) % G[i]]
            chi_D -= val
        mag2 = chi_D.real * chi_D.real + chi_D.imag * chi_D.imag
        exp_val = s2 if u == zero else n
        assert abs(mag2 - exp_val) < 1e-6, f"DFT mismatch at {u}: |chi(D)|^2={mag2}, expected {exp_val}"


# ---------------------------------------------------------------------------
# 2. Independent Theorem 1-5 Re-implementation
# ---------------------------------------------------------------------------
def factorize(n: int) -> dict:
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def all_divisors(n: int) -> list:
    res = [1]
    for p, e in factorize(n).items():
        res = [d * (p ** i) for d in res for i in range(e + 1)]
    return sorted(res)


def self_conj(p: int, m: int) -> bool:
    if m == 1:
        return True
    if math.gcd(p, m) != 1:
        return False
    x = p % m
    for _ in range(m):
        if x == m - 1:
            return True
        x = (x * p) % m
    return False


def quot_M_feasible(q: int, h: int, k: int, n: int, s: int, M: int) -> bool:
    if ((q - 1) * n) % (M * M) != 0:
        return False
    T = ((q - 1) * n) // (M * M)
    for ss in (s, -s):
        for c in range(-h, h + 1):
            if (ss - q * c) % M != 0:
                continue
            S1 = (ss - q * c) // M
            if S1 <= 0 or (T + S1 * S1) % q != 0:
                continue
            S2 = (T + S1 * S1) // q
            B = (h - c) // M
            if S1 > (q - 1) * B or (S2 - S1) % 2 != 0:
                continue
            u, r = divmod(S1, q - 1)
            min_s2 = r * (u + 1) ** 2 + (q - 1 - r) * u ** 2
            max_s2 = 0 if B == 0 else (S1 // B) * B * B + (S1 % B) ** 2
            if not (min_s2 <= S2 <= max_s2):
                continue
            if (M * S1) ** 2 < n:
                continue
            if M % 2 == 0:
                if c % 2 == 0 and k > q * (h - (h % 2)):
                    continue
                if c % 2 != 0 and k < q:
                    continue
            if B == 1:
                mn = (q - S1) * abs(c) + S1 * abs(c + M)
                mx = (q - S1) * (h - ((h - c) % 2)) + S1 * (h - ((h - (c + M)) % 2))
                if not (mn <= k <= mx):
                    continue
            return True
    return False


def theorem_closes(v: int, k: int, lam: int, G: list) -> str:
    prod_G = 1
    for gi in G:
        prod_G *= gi
    assert prod_G == v, f"Group order mismatch: {G} != {v}"
    n = k - lam
    s2 = lam * (v - 1) + k
    s = math.isqrt(s2)
    assert s * s == s2 and 0 <= s <= k and (k - s) % 2 == 0, f"Invalid (s, k) for {v},{k},{lam}"
    if 0 < k < v:
        assert n > 0, f"Expected n > 0 for {v},{k},{lam}"
    expG = math.lcm(*G)
    pfn = factorize(n) if n > 0 else {}

    # T1
    if 0 < k < v and n > 0:
        M_full = 1
        for p, en in pfn.items():
            if en // 2 >= 1 and math.gcd(p, v) == 1 and self_conj(p, expG):
                M_full *= p ** (en // 2)
        if M_full >= 2:
            return "T1"
        for d in all_divisors(expG):
            if d == 1:
                continue
            M = 1
            for p, en in pfn.items():
                if en // 2 >= 1 and math.gcd(p, d) == 1 and self_conj(p, d):
                    M *= p ** (en // 2)
            if M < 2:
                continue
            q = 1
            for gi in G:
                q *= math.gcd(gi, d)
            h = v // q
            if h == 1 or not quot_M_feasible(q, h, k, n, s, M):
                return "T1"

    # T2
    if k == v - 1 and lam != -1:
        r = math.isqrt(n)
        if (v - lam) % 4 != 2 or r * r != n or s % r != 0 or ((v - 1) - s // r) % 2 != 0:
            return "T2"
        for p in factorize(v):
            h = v // p
            if not any(
                (s - eps * r) % p == 0
                and abs((s - eps * r) // p) <= h
                and (((s - eps * r) // p) - h) % 2 == 0
                and abs((s + (p - 1) * eps * r) // p) <= h - 1
                and (((s + (p - 1) * eps * r) // p) - (h - 1)) % 2 == 0
                for eps in (1, -1)
            ):
                return "T2"

    # T3
    d0 = v - k
    if ((v - lam) % 2 == 1 and d0 * (d0 - 1) < v - 1) or (d0 == 2 and v % 2 == 1 and v > 3) or (d0 == 3 and v % 2 == 1 and v > 7):
        return "T3"

    # T4
    if 0 < k < v and n > 0:
        r = math.isqrt(n)
        t_max = sum(1 for gi in G if gi % 2 == 0)
        if r * r == n and t_max >= 2:
            e = 0
            r0 = r
            while r0 % 2 == 0:
                e += 1
                r0 //= 2
            for t in range(2, t_max + 1):
                q = 1 << t
                h = v // q
                M = r0 * (1 << max(0, e + 2 - t))
                if M >= 2 and not quot_M_feasible(q, h, k, n, s, M):
                    return "T4"

    # T5
    if 0 < k < v:
        N = (k - s) // 2
        Z = v - k
        mu = v - 2 * s + lam
        if mu < 0 or (N >= 1 and Z >= 1 and mu < 2):
            return "T5"
        if N >= 2:
            c = (N * (N - 1) + (v - 2)) // (v - 1)
            if mu < 4 * c or (Z >= 1 and mu in (4, 5) and N * N > v - 1):
                return "T5"

    return ""


# ---------------------------------------------------------------------------
# 3. Independent Pure-Python Exhaustive Verifier for v = 39
# ---------------------------------------------------------------------------
def py_verify_z39_exhaust(v: int, k: int, lam: int, expected_quots: int, expected_status: str):
    assert v == 39
    q, h = 13, 3
    n = k - lam
    s = math.isqrt(lam * (v - 1) + k)
    assert (k - s) % 2 == 0
    target_N = (k - s) // 2
    target_sq = n + lam * h
    target_corr = lam * h

    # Independently enumerate canonical Z_13 quotients via recursive backtracking with suffix bounds!
    # (Different algorithm from C++ meet-in-the-middle)
    can_quots = []
    vec = [0] * q

    def bt_quot(idx: int, sm: int, sq: int, mn_k: int, mx_k: int):
        rem = q - idx
        if sm + 3 * rem < s or sm - 3 * rem > s:
            return
        if sq + 9 * rem < target_sq or sq > target_sq:
            return
        if mn_k > k or mx_k + 3 * rem < k:
            return
        if idx == q:
            if sm == s and sq == target_sq and mn_k <= k <= mx_k:
                # Check autocorrelation and lex-min shift
                if all(sum(vec[i] * vec[(i + y) % q] for i in range(q)) == target_corr for y in range(1, 7)):
                    tvec = tuple(vec)
                    if all(tvec <= tuple(vec[(i + sh) % q] for i in range(q)) for sh in range(1, q)):
                        can_quots.append(tvec)
            return
        for val in range(-3, 4):
            vec[idx] = val
            # Canonical lex-min pruning: vec[idx] >= vec[0] is NOT valid everywhere, only val >= vec[0] at idx?
            # Actually only skip val < vec[0] (if val < vec[0], shifting by idx makes it smaller)!
            if idx > 0 and val < vec[0]:
                continue
            bt_quot(
                idx + 1,
                sm + val,
                sq + val * val,
                mn_k + abs(val),
                mx_k + (3 - ((3 - val) & 1)),
            )

    bt_quot(0, 0, 0, 0, 0)
    assert len(can_quots) == expected_quots, f"Quotient count mismatch for ({v},{k},{lam}): {len(can_quots)} != {expected_quots}"

    if expected_status == "Yes":
        return

    # For No cases (39,20,8) and (39,17,4), exhaustively lift EVERY canonical quotient in pure Python!
    by_sum = {sm: [] for sm in range(-3, 4)}
    for x0, x1, x2 in itertools.product((-1, 0, 1), repeat=3):
        by_sum[x0 + x1 + x2].append((x0, x1, x2, (x0 == -1) + (x1 == -1) + (x2 == -1)))

    # Valid Z_3 quotient sums
    target_Bsq = n + q * lam
    valid_B = set()
    for b0 in range(-q, q + 1):
        for b1 in range(-q, q + 1):
            b2 = s - b0 - b1
            if abs(b2) <= q and b0 * b0 + b1 * b1 + b2 * b2 == target_Bsq:
                valid_B.add((b0, b1, b2))

    checked = 0
    for A in can_quots:
        cands = [[tr for tr in by_sum[A[j]] if tr[3] <= target_N] for j in range(q)]
        order = sorted(range(q), key=lambda j: len(cands[j]))
        suf_min_n = [0] * (q + 1)
        suf_max_n = [0] * (q + 1)
        for idx in range(q - 1, -1, -1):
            j = order[idx]
            suf_min_n[idx] = suf_min_n[idx + 1] + min(tr[3] for tr in cands[j])
            suf_max_n[idx] = suf_max_n[idx + 1] + max(tr[3] for tr in cands[j])

        a = [0] * v
        def lift(depth: int, curN: int, b0: int, b1: int, b2: int):
            nonlocal checked
            if depth == q:
                if curN == target_N and (b0, b1, b2) in valid_B:
                    checked += 1
                    for d in range(1, 20):
                        if sum(a[i] * a[(i + d) % v] for i in range(v)) == lam:
                            continue
                        return
                    raise AssertionError(f"Unexpected solution found for {v},{k},{lam}!")
                return
            j = order[depth]
            r0, r1, r2 = j % 3, (j + 13) % 3, (j + 26) % 3
            for x0, x1, x2, nc in cands[j]:
                nn = curN + nc
                if nn + suf_min_n[depth + 1] > target_N or nn + suf_max_n[depth + 1] < target_N:
                    continue
                nb = [b0, b1, b2]
                nb[r0] += x0
                nb[r1] += x1
                nb[r2] += x2
                a[j], a[j + 13], a[j + 26] = x0, x1, x2
                lift(depth + 1, nn, nb[0], nb[1], nb[2])

        lift(0, 0, 0, 0, 0)
    print(f"[PURE-PY EXHAUST VERIFIED] SDS({v},{k},{lam},[{v}]) -> No (quots={len(can_quots)}, checked={checked})")
    return checked


def main():
    with SDS_PATH.open("r", encoding="utf-8") as f:
        sds_data = json.load(f)
    assert len(sds_data) == 70543, f"Expected 70543 entries, got {len(sds_data)}"

    # 1. Verify Theorems 1-5 on ALL 70,543 entries and match results/theory_closures.csv
    indep_open_closed = {}
    yes_all_checked = 0
    for name, val in sds_data.items():
        st = val.get("status")
        v, k, lam, G = parse_name(name)
        hit = theorem_closes(v, k, lam, G)
        if st in ("Yes", "All"):
            yes_all_checked += 1
            assert not hit, f"CONFLICT on known {st} entry {name}: {hit}"
        elif st == "Open" and hit:
            indep_open_closed[name] = hit

    with THEORY_CSV.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    csv_map = {r["name"]: r["primary_theorem"] for r in rows}
    assert len(rows) == len(csv_map), "Duplicate rows in theory_closures.csv"
    for name in csv_map:
        assert sds_data[name]["status"] == "Open", f"CSV entry {name} is not Open in sds.json!"
    assert csv_map == indep_open_closed, (
        f"Mismatch between CSV ({len(csv_map)}) and independent check ({len(indep_open_closed)})"
    )
    print(f"[THEOREMS VERIFIED] {yes_all_checked} Yes/All checked (0 conflicts), {len(csv_map)} Open->No closures exact match.")

    # 2. Verify all witnesses in results/new_witnesses.json by BOTH convolution and DFT
    with WITNESS_JSON.open("r", encoding="utf-8") as f:
        witnesses = json.load(f)
    seen_w = set()
    for w in witnesses:
        name = w["name"]
        assert name not in seen_w, f"Duplicate witness {name}"
        seen_w.add(name)
        assert sds_data[name]["status"] == "Open", f"Witness {name} is not Open in sds.json!"
        assert name not in csv_map, f"Witness {name} collides with theory_closures.csv!"
        v, k, lam, G = parse_name(name)
        verify_witness_convolution(G, w["P"], w["N"], k, lam)
        verify_witness_dft(G, w["P"], w["N"], k, lam)
    print(f"[WITNESSES VERIFIED] {len(witnesses)} brand-new Open->Yes witnesses passed both convolution and DFT checks.")

    # 3. Verify v=39 exact exhaust results independently in pure Python
    with EXHAUST_JSON.open("r", encoding="utf-8") as f:
        ex = json.load(f)
    ex_map = {r["name"]: r for r in ex}
    assert ex_map["SDS(15,7,3,[15])"]["status"] == "Yes"
    assert ex_map["SDS(15,8,2,[15])"]["status"] == "No"
    assert ex_map["SDS(21,5,1,[21])"]["status"] == "Yes"
    assert ex_map["SDS(39,20,8,[39])"]["status"] == "No"
    assert ex_map["SDS(39,17,4,[39])"]["status"] == "No"
    assert ex_map["SDS(39,30,3,[39])"]["status"] == "Yes"
    for nm in ("SDS(39,20,8,[39])", "SDS(39,17,4,[39])", "SDS(39,30,3,[39])"):
        assert sds_data[nm]["status"] == "Open"
        assert nm not in csv_map
    assert "SDS(39,30,3,[39])" in seen_w
    c1 = py_verify_z39_exhaust(39, 20, 8, ex_map["SDS(39,20,8,[39])"]["canonical_quotients"], "No")
    assert c1 == ex_map["SDS(39,20,8,[39])"]["full_candidates_checked"]
    c2 = py_verify_z39_exhaust(39, 17, 4, ex_map["SDS(39,17,4,[39])"]["canonical_quotients"], "No")
    assert c2 == ex_map["SDS(39,17,4,[39])"]["full_candidates_checked"]
    py_verify_z39_exhaust(39, 30, 3, ex_map["SDS(39,30,3,[39])"]["canonical_quotients"], "Yes")

    print("\nALL CHECKS PASSED")


if __name__ == "__main__":
    main()
