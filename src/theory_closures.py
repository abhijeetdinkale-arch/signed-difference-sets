#!/usr/bin/env python3
"""
Theorem-based non-existence engine for Gordon's Signed Difference Sets (SDS) database.

Implements Theorems 1-5 with explicit machine-checkable per-cell certificates:
  T1: Multi-prime self-conjugate Turyn-SDS obstruction (full group & quotients G/H)
  T2: Defect-1 (k = v - 1) spectral + C_p quotient obstruction
  T3: Zero-set difference-basis parity obstruction (d0 = v - k)
  T4: Generalized C_2^t dyadic quotient obstruction
  T5: Complement non-negativity (W = G - D) obstruction
"""

import csv
import json
import math
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SDS_PATH = ROOT / "data" / "sds.json"
OUT_CSV = ROOT / "results" / "theory_closures.csv"
OUT_SUMMARY = ROOT / "results" / "theory_summary.json"

NAME_RE = re.compile(r"^SDS\((\d+),(\d+),(-?\d+),\[([^\]]+)\]\)$")


def parse_name(name: str):
    m = NAME_RE.match(name)
    if not m:
        raise ValueError(f"Unexpected SDS name format: {name}")
    v = int(m.group(1))
    k = int(m.group(2))
    lam = int(m.group(3))
    G = [int(x) for x in m.group(4).split(",")]
    return v, k, lam, G


def prime_factors(n: int) -> dict:
    res = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            res[d] = res.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        res[n] = res.get(n, 0) + 1
    return res


def divisors(n: int) -> list:
    ds = [1]
    for p, e in prime_factors(n).items():
        ds = [d * (p ** i) for d in ds for i in range(e + 1)]
    return sorted(ds)


def is_self_conjugate(p: int, m: int) -> bool:
    if m == 1:
        return True
    if math.gcd(p, m) != 1:
        return False
    x = p % m
    seen = set()
    while x not in seen:
        if x == m - 1:
            return True
        seen.add(x)
        x = (x * p) % m
    return False


def feasible_b_sum_sq(q: int, B: int, S1: int, S2: int) -> bool:
    """Check if q-1 integers in [0, B] can sum to S1 with sum of squares S2."""
    if S1 < 0 or S1 > (q - 1) * B:
        return False
    if (S2 - S1) % 2 != 0:
        return False
    u, r = divmod(S1, q - 1)
    min_s2 = r * (u + 1) ** 2 + (q - 1 - r) * u ** 2
    if S2 < min_s2:
        return False
    if B == 0:
        max_s2 = 0
    else:
        num_b, rem = divmod(S1, B)
        max_s2 = num_b * (B ** 2) + rem ** 2
    return S2 <= max_s2


def check_quotient_M_feasibility(q: int, h: int, k: int, n: int, s: int, M: int) -> bool:
    """Return True if a valid coset-sum multiset mod M exists in a quotient of order q, coset size h."""
    if ((q - 1) * n) % (M * M) != 0:
        return False
    T = ((q - 1) * n) // (M * M)
    for ss in (s, -s):
        for c in range(-h, h + 1):
            if (ss - q * c) % M != 0:
                continue
            S1 = (ss - q * c) // M
            if S1 <= 0:
                continue
            if (T + S1 * S1) % q != 0:
                continue
            S2 = (T + S1 * S1) // q
            B = (h - c) // M
            if not feasible_b_sum_sq(q, B, S1, S2):
                continue
            if (M * S1) * (M * S1) < n:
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


def check_T1(v: int, k: int, lam: int, n: int, s: int, G: list):
    """Theorem 1: Multi-prime self-conjugate Turyn-SDS obstruction."""
    if k == 0 or k == v or n <= 0:
        return None
    expG = math.lcm(*G)
    pfn = prime_factors(n)

    # 1a: Full-group test (d = expG, q = v, h = 1)
    m_full = 1
    primes_full = []
    for p, en in sorted(pfn.items()):
        a = en // 2
        if a >= 1 and math.gcd(p, v) == 1 and is_self_conjugate(p, expG):
            m_full *= p ** a
            primes_full.append(f"{p}^{a}")
    if m_full >= 2:
        return f"T1_full(exp={expG},M={m_full},factors={'*'.join(primes_full)})"

    # 1b: Quotient test over divisors d > 1 of expG
    for d in divisors(expG):
        if d == 1:
            continue
        M = 1
        primes_d = []
        for p, en in sorted(pfn.items()):
            a = en // 2
            if a >= 1 and math.gcd(p, d) == 1 and is_self_conjugate(p, d):
                M *= p ** a
                primes_d.append(f"{p}^{a}")
        if M < 2:
            continue
        q = 1
        for gi in G:
            q *= math.gcd(gi, d)
        h = v // q
        if h == 1:
            return f"T1_full_div(d={d},M={M},factors={'*'.join(primes_d)})"
        if not check_quotient_M_feasibility(q, h, k, n, s, M):
            return f"T1_quot(d={d},q={q},h={h},M={M},factors={'*'.join(primes_d)})"
    return None


def check_T2(v: int, k: int, lam: int, n: int, s: int, G: list):
    """Theorem 2: Defect-1 (k = v - 1) spectral + C_p quotient obstruction."""
    if k != v - 1 or lam == -1:
        return None
    if (v - lam) % 4 != 2:
        return f"T2_def1(v-lam={v - lam}%4!=2)"
    r = math.isqrt(n)
    if r * r != n:
        return f"T2_def1(n={n}_nonsquare)"
    if s % r != 0:
        return f"T2_def1(r={r}_not_div_s={s})"
    if ((v - 1) - s // r) % 2 != 0:
        return f"T2_def1(parity_s/r={s // r}_v={v})"
    for p in sorted(prime_factors(v).keys()):
        h = v // p
        ok_p = False
        for eps in (1, -1):
            if (s - eps * r) % p != 0:
                continue
            ax = (s - eps * r) // p
            a0 = (s + (p - 1) * eps * r) // p
            if (
                abs(ax) <= h
                and (ax - h) % 2 == 0
                and abs(a0) <= h - 1
                and (a0 - (h - 1)) % 2 == 0
            ):
                ok_p = True
                break
        if not ok_p:
            return f"T2_def1_Cp(p={p},h={h},s={s},r={r})"
    return None


def check_T3(v: int, k: int, lam: int, n: int, s: int, G: list):
    """Theorem 3: Zero-set difference-basis parity obstruction."""
    d0 = v - k
    if (v - lam) % 2 == 1 and d0 * (d0 - 1) < v - 1:
        return f"T3_zparity(odd_v_minus_lam={v - lam},d0={d0},d0*(d0-1)={d0*(d0-1)}<v-1={v-1})"
    if d0 == 2 and v % 2 == 1 and v > 3:
        return f"T3_zparity(d0=2,v_odd={v})"
    if d0 == 3 and v % 2 == 1 and v > 7:
        return f"T3_zparity(d0=3,v_odd={v})"
    return None


def check_T4(v: int, k: int, lam: int, n: int, s: int, G: list):
    """Theorem 4: Generalized C_2^t dyadic quotient obstruction."""
    if k == 0 or k == v or n <= 0:
        return None
    r = math.isqrt(n)
    if r * r != n:
        return None
    t_max = sum(1 for g in G if g % 2 == 0)
    if t_max < 2:
        return None
    e = 0
    r0 = r
    while r0 % 2 == 0:
        e += 1
        r0 //= 2
    for t in range(2, t_max + 1):
        q = 1 << t
        h = v // q
        M = r0 * (1 << max(0, e + 2 - t))
        if M < 2:
            continue
        if not check_quotient_M_feasibility(q, h, k, n, s, M):
            return f"T4_dyadic(t={t},q={q},h={h},M={M},r={r})"
    return None


def check_T5(v: int, k: int, lam: int, n: int, s: int, G: list):
    """Theorem 5: Complement non-negativity (W = G - D) obstruction."""
    if k == 0 or k == v:
        return None
    N = (k - s) // 2
    Z = v - k
    mu = v - 2 * s + lam
    if mu < 0:
        return f"T5_complement(mu={mu}<0)"
    if N >= 1 and Z >= 1 and mu < 2:
        return f"T5_complement(N={N},Z={Z},mu={mu}<2)"
    if N >= 2:
        c = (N * (N - 1) + (v - 2)) // (v - 1)
        if mu < 4 * c:
            return f"T5_complement(N={N},pigeon_c={c},mu={mu}<4c={4*c})"
        if Z >= 1 and mu in (4, 5) and N * N > v - 1:
            return f"T5_complement(N={N},Z={Z},mu={mu},N^2={N*N}>v-1={v-1})"
    return None


THEOREMS = [
    ("T1", check_T1),
    ("T2", check_T2),
    ("T3", check_T3),
    ("T4", check_T4),
    ("T5", check_T5),
]


def main():
    with SDS_PATH.open("r", encoding="utf-8") as f:
        data = json.load(f)

    conflicts = []
    indiv_counts = Counter()
    first_hit_counts = Counter()
    open_closures = []
    v36_open_check = []
    retro_no_counts = Counter()

    for name in sorted(data.keys()):
        val = data[name]
        st = val.get("status")
        v, k, lam, G = parse_name(name)
        n = k - lam
        s2 = lam * (v - 1) + k
        s = math.isqrt(s2)
        if s * s != s2:
            raise AssertionError(f"Non-square s^2 for {name}: {s2}")

        certs = []
        for tid, fn in THEOREMS:
            cert = fn(v, k, lam, n, s, G)
            if cert is not None:
                certs.append((tid, cert))
                if st == "Open":
                    indiv_counts[tid] += 1

        if certs:
            if st in ("Yes", "All"):
                conflicts.append((name, st, certs))
            elif st == "No":
                retro_no_counts[certs[0][0]] += 1
            elif st == "Open":
                first_tid, first_cert = certs[0]
                first_hit_counts[first_tid] += 1
                all_tids = "+".join(t for t, _ in certs)
                all_certs = "; ".join(c for _, c in certs)
                open_closures.append({
                    "name": name,
                    "v": v,
                    "k": k,
                    "lambda": lam,
                    "n": n,
                    "s": s,
                    "group": "[" + ",".join(str(x) for x in G) + "]",
                    "primary_theorem": first_tid,
                    "all_theorems": all_tids,
                    "primary_certificate": first_cert,
                    "all_certificates": all_certs,
                })

        if v == 36 and st == "Open":
            v36_open_check.append((name, certs))

    if conflicts:
        print("CRITICAL CONFLICT WITH KNOWN YES/ALL:", conflicts[:10])
        raise SystemExit(1)

    with OUT_CSV.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "name", "v", "k", "lambda", "n", "s", "group",
                "primary_theorem", "all_theorems", "primary_certificate", "all_certificates"
            ],
        )
        writer.writeheader()
        writer.writerows(open_closures)

    total_open = sum(1 for v in data.values() if v.get("status") == "Open")
    summary = {
        "total_entries": len(data),
        "total_open_before": total_open,
        "total_open_closed_by_theorems": len(open_closures),
        "remaining_open_after_theorems": total_open - len(open_closures),
        "fraction_closed_percent": round(100.0 * len(open_closures) / total_open, 2),
        "conflicts_with_yes_all": len(conflicts),
        "individual_open_hits": dict(indiv_counts),
        "sequential_first_hit_open_counts": dict(first_hit_counts),
        "retroactive_existing_no_hits": dict(retro_no_counts),
        "v36_open_entries_in_db": [
            {"name": nm, "certs": [c for _, c in cs]} for nm, cs in v36_open_check
        ],
    }
    with OUT_SUMMARY.open("w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
