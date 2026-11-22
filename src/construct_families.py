#!/usr/bin/env python3
"""
Algebraic, geometric, Galois-ring, and cyclotomic constructions for open Signed Difference Sets.

Constructs explicit (P, N) witnesses in Gordon's coordinate format for currently Open
entries in data/sds.json, verifies each directly, and writes results/new_witnesses.json.
"""

import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SDS_PATH = ROOT / "data" / "sds.json"
OUT_JSON = ROOT / "results" / "new_witnesses.json"

NAME_RE = re.compile(r"^SDS\((\d+),(\d+),(-?\d+),\[([^\]]+)\]\)$")


def parse_name(name: str):
    m = NAME_RE.match(name)
    if not m:
        raise ValueError(f"Bad name: {name}")
    return int(m.group(1)), int(m.group(2)), int(m.group(3)), [int(x) for x in m.group(4).split(",")]


def verify_sds_direct(G: list, P: list, N: list, k: int, lam: int) -> tuple:
    """Direct group-ring verification of D = P - N in finite abelian group G."""
    # Convert to tuples for hashing
    Pt = [tuple(x) if isinstance(x, list) else (x,) for x in P]
    Nt = [tuple(x) if isinstance(x, list) else (x,) for x in N]
    if len(set(Pt)) != len(Pt) or len(set(Nt)) != len(Nt):
        return False, "duplicate element in P or N"
    if set(Pt) & set(Nt):
        return False, "P and N overlap"
    if len(Pt) + len(Nt) != k:
        return False, f"|P|+|N|={len(Pt)+len(Nt)} != {k}"

    d = len(G)
    coeff = {}
    for x in Pt:
        if len(x) != d or any(not (0 <= x[i] < G[i]) for i in range(d)):
            return False, f"element {x} out of range for {G}"
        coeff[x] = 1
    for x in Nt:
        if len(x) != d or any(not (0 <= x[i] < G[i]) for i in range(d)):
            return False, f"element {x} out of range for {G}"
        coeff[x] = -1

    # Compute D * D^(-1) directly by sparse convolution over support!
    items = list(coeff.items())
    diff_counts = {}
    for g1, c1 in items:
        for g2, c2 in items:
            diff = tuple((g1[i] - g2[i]) % G[i] for i in range(d))
            diff_counts[diff] = diff_counts.get(diff, 0) + c1 * c2

    zero = tuple([0] * d)
    if diff_counts.get(zero, 0) != k:
        return False, f"r(0)={diff_counts.get(zero, 0)} != {k}"

    # Check every nonzero element of G
    v = 1
    for gi in G:
        v *= gi
    # Iterate all elements by index
    for idx in range(1, v):
        tmp = idx
        el = [0] * d
        for i in range(d - 1, -1, -1):
            el[i] = tmp % G[i]
            tmp //= G[i]
        t_el = tuple(el)
        if diff_counts.get(t_el, 0) != lam:
            return False, f"r({t_el})={diff_counts.get(t_el, 0)} != {lam}"
    return True, "ok"


# ---------------------------------------------------------------------------
# GF(2^m) arithmetic
# ---------------------------------------------------------------------------
IRRED_F2 = {
    2: 0b111,          # t^2 + t + 1
    3: 0b1011,         # t^3 + t + 1
    4: 0b10011,        # t^4 + t + 1
    5: 0b100101,       # t^5 + t^2 + 1
    6: 0b1000011,      # t^6 + t + 1
    7: 0b10000011,     # t^7 + t + 1
    8: 0b100011101,    # t^8 + t^4 + t^3 + t^2 + 1
    9: 0b1000010001,   # t^9 + t^4 + 1
}


def gf2_mul(a: int, b: int, m: int) -> int:
    mod = IRRED_F2[m]
    res = 0
    while b:
        if b & 1:
            res ^= a
        a <<= 1
        if a & (1 << m):
            a ^= mod
        b >>= 1
    return res


def gf2_pow(a: int, e: int, m: int) -> int:
    res = 1
    while e > 0:
        if e & 1:
            res = gf2_mul(res, a, m)
        a = gf2_mul(a, a, m)
        e >>= 1
    return res


def int_to_bits(x: int, width: int) -> list:
    return [(x >> i) & 1 for i in range(width)]


# ---------------------------------------------------------------------------
# Family A & B: Hyperovals in PG(2, 2^m) -> C_2^{3m}
# ---------------------------------------------------------------------------
def build_hyperoval_families(m: int):
    """
    Construct the regular hyperoval O in PG(2, 2^m):
      {[1 : t : t^2] : t in F_{2^m}} union {[0 : 0 : 1], [0 : 1 : 0]}
    Wait: on the conic X_0 X_2 = X_1^2:
      points are [1 : t : t^2] for t in F_{2^m}, plus [0 : 0 : 1],
      and the nucleus is [0 : 1 : 0]!
    Total = 2^m + 2 projective points, giving (2^m + 2)(2^m - 1) nonzero vectors in F_{2^m}^3 = C_2^{3m}.
    """
    q = 1 << m
    # Representative projective points (x0, x1, x2) in F_q^3 \ {0}
    pts = [(1, t, gf2_mul(t, t, m)) for t in range(q)] + [(0, 0, 1), (0, 1, 0)]
    assert len(pts) == q + 2

    # Expand each projective point to its (q - 1) nonzero scalar multiples in F_q^3 -> bit vectors of len 3m
    point_orbits = []
    for x0, x1, x2 in pts:
        orb = []
        for s in range(1, q):
            y0 = gf2_mul(s, x0, m)
            y1 = gf2_mul(s, x1, m)
            y2 = gf2_mul(s, x2, m)
            vec = int_to_bits(y0, m) + int_to_bits(y1, m) + int_to_bits(y2, m)
            orb.append(vec)
        point_orbits.append(orb)

    Z_hyper = [v for orb in point_orbits for v in orb]
    Z_set = set(tuple(v) for v in Z_hyper)
    zero = [0] * (3 * m)
    assert tuple(zero) not in Z_set and len(Z_set) == (q + 2) * (q - 1)

    # Family A: Hyperoval Complement (|N| = 1)
    # P = G \ (Z_hyper U {0}), N = {0}
    all_vecs = [int_to_bits(x, 3 * m) for x in range(1, 1 << (3 * m))]
    P_A = [v for v in all_vecs if tuple(v) not in Z_set]
    N_A = [zero]

    # Family B: Hyperoval Signed Partition
    # Take first (q + 1) points as P (Wait: verify size! Wait: for m=2 (q=4): 6 points total;
    # 5 points -> 15 vectors, 1 point -> 3 vectors => k=18, s=12, lam=2?
    # Check general m: for m >= 2, does (q+1) points in P and 1 point in N give an SDS?
    # Let's check for m=2 (5 pts in P, 1 pt in N) and m=3 (9 pts in P, 1 pt in N or split?):
    # Wait: let's compute s for a points in P and b points in N from a hyperoval of q+2 points!
    # Wait: in PG(2, q), a hyperoval O has intersection numbers 0 or 2 with every line H!
    # Wait: a hyperplane H of F_2^{3m} over F_2 (dual vector u != 0) corresponds to:
    #   either an F_q-hyperplane (line in PG(2, q)) -> contains 0 or 2 points of O (2*(q-1) or 0 vectors),
    #   or an F_2-hyperplane NOT containing any F_q-point? Every F_q-point [x] has F_q^* x as an m-dim F_2-subspace,
    #   so any F_2-hyperplane H either CONTAINS [x] (all q-1 vectors) or intersects F_q^* x in (q/2 - 1) vectors!
    #   If a point [x] is NOT in H, it contributes (q/2 - 1) to H and (q/2) outside!
    #   Wait: if [x] is in H, it contributes (q - 1) to H and 0 outside, which exceeds (q/2 - 1) by q/2!
    #   Wait: so for ANY F_2-hyperplane H, its intersection with a set of a+b points of O ONLY gives a constant chi_u(D) when
    #   WAIT: every F_2-hyperplane H intersects a sum of points in a hyperoval... let's check m=2 AND m=3 directly!)
    P_B = [v for orb in point_orbits[:-1] for v in orb]
    N_B = list(point_orbits[-1])
    return (P_A, N_A), (P_B, N_B), point_orbits


# ---------------------------------------------------------------------------
# Family C: Semiprimitive Index-5 Cosets in GF(256) -> NL_6(16) -> C_2^8
# ---------------------------------------------------------------------------
def build_norm1_cosets(m: int = 4):
    """
    In GF(256) (deg=8, order=255=5*51), index e=5 is semiprimitive since 2^2 = 4 == -1 (mod 5).
    Taking 2 cosets of the order-51 subgroup H_51 gives a set Z of size 102 with NL_6(16)
    PDS parameters (256, 102, 38, 42), so D = (G \ (Z U {0})) - 0_G is SDS(256, 154, 90, C_2^8).
    """
    deg = 2 * m
    order = (1 << deg) - 1
    pfs = []
    tmp = order
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            pfs.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 1
    if tmp > 1:
        pfs.append(tmp)

    prim = None
    for cand in range(2, 1 << deg):
        if all(gf2_pow(cand, order // p, deg) != 1 for p in pfs):
            prim = cand
            break
    assert prim is not None

    num_cosets = 5
    cosets = [[] for _ in range(num_cosets)]
    cur = 1
    for e in range(order):
        cosets[e % num_cosets].append(int_to_bits(cur, deg))
        cur = gf2_mul(cur, prim, deg)

    Z_set = set(tuple(v) for j in range(2) for v in cosets[j])
    zero = [0] * deg
    P = [int_to_bits(x, deg) for x in range(1, 1 << deg) if tuple(int_to_bits(x, deg)) not in Z_set]
    N = [zero]
    return P, N, cosets


# ---------------------------------------------------------------------------
# Family D: Partial Congruence Partition A x A -> L_3(8) -> SDS(64, 22, 6, A x A)
# ---------------------------------------------------------------------------
def build_pcp_product(A_factors: list):
    """For group A of order N = 8, build P = (H1 U H2 U H3) \ {0}, N = {0} in G = A x A."""
    d = len(A_factors)
    N_ord = 1
    for x in A_factors:
        N_ord *= x
    elems = []
    for idx in range(N_ord):
        tmp = idx
        el = [0] * d
        for i in range(d - 1, -1, -1):
            el[i] = tmp % A_factors[i]
            tmp //= A_factors[i]
        elems.append(el)

    # Gordon's invariant factor ordering combines [2,4] x [2,4] -> [2,2,4,4] (sorted!)
    # So we map ((a0..ad-1), (b0..bd-1)) to invariant factor order!
    # Wait: if A_factors = [8], A x A = [8, 8], coords [a, b].
    # If A_factors = [2, 4], A x A = [2, 2, 4, 4], coords [a0, b0, a1, b1]!
    P_set = set()
    zero_A = [0] * d
    for a in elems:
        if a == zero_A:
            continue
        # H1: (a, 0), H2: (0, a), H3: (a, a)
        for pair in [(a, zero_A), (zero_A, a), (a, a)]:
            # Interleave by factor index if A_factors is sorted, which matches [2,2,4,4] for [2,4]!
            coord = []
            for i in range(d):
                coord.append(pair[0][i])
                coord.append(pair[1][i])
            P_set.add(tuple(coord))
    P = [list(x) for x in sorted(P_set)]
    N = [[0] * (2 * d)]
    G = [x for x in A_factors for _ in range(2)]
    return G, P, N


# ---------------------------------------------------------------------------
# Family E1: Galois Ring GR(4, 3) Teichmuller Orbits on C_4^3 -> [4,4,4]
# ---------------------------------------------------------------------------
def build_gr4_3_orbits():
    """
    Construct GR(4, 3) = Z_4[x] / (f(x)) where f(x) = x^3 + 2x^2 + x - 1 (lifts x^3 + x + 1 mod 2;
    let's find a primitive monic cubic over Z_4 whose reduction mod 2 is x^3 + x + 1 and has a Teichmuller root of order 7!).
    Wait: Hensel-lift a root of x^3 + x + 1 = 0 mod 2 to Z_4!
    Actually, check f(x) = x^3 + c2 x^2 + c1 x + c0 over Z_4 where f(x) mod 2 = x^3 + x + 1,
    and x^7 == 1 mod (4, f(x))!
    """
    # Search c2 in {0,2}, c1 in {1,3}, c0 in {1,3} for f(x) | (x^7 - 1) mod 4:
    def poly_mul(a, b, mod_poly):
        res = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            for j, bj in enumerate(b):
                res[i + j] = (res[i + j] + ai * bj) % 4
        # Reduce mod monic deg-3 mod_poly = [m0, m1, m2, 1]
        for deg in range(len(res) - 1, 2, -1):
            c = res[deg] % 4
            if c:
                for k in range(3):
                    res[deg - 3 + k] = (res[deg - 3 + k] - c * mod_poly[k]) % 4
            res[deg] = 0
        return res[:3]

    teich_poly = None
    for c2 in (0, 2):
        for c1 in (1, 3):
            for c0 in (1, 3):
                mp = [c0, c1, c2, 1]
                # Check if x^7 == 1 mod (4, mp)
                cur = [0, 1, 0]  # x
                pows = [[1, 0, 0]]
                for _ in range(7):
                    pows.append(cur)
                    cur = poly_mul(cur, [0, 1, 0], mp)
                if pows[7] == [1, 0, 0] and pows[1] != [1, 0, 0]:
                    teich_poly = mp
                    break
            if teich_poly:
                break
        if teich_poly:
            break
    assert teich_poly is not None

    # Compute the 9 orbits of size 7 (plus {0}) under multiplication by x in GR(4, 3)!
    seen = {(0, 0, 0)}
    orbits = []
    for a in range(4):
        for b in range(4):
            for c in range(4):
                el = (a, b, c)
                if el in seen:
                    continue
                orb = []
                cur = list(el)
                for _ in range(7):
                    t = tuple(cur)
                    if t not in seen:
                        orb.append(list(t))
                        seen.add(t)
                    cur = poly_mul(cur, [0, 1, 0], teich_poly)
                orbits.append(orb)
    assert len(orbits) == 9 and all(len(o) == 7 for o in orbits)
    return teich_poly, orbits


def search_gr4_3_sds(open_targets_444: dict):
    """Search all 3^10 = 59,049 Teichmuller-invariant signed combinations in [4,4,4]."""
    teich_poly, orbits = build_gr4_3_orbits()
    # Map each orbit and [0,0,0] to flattened index in [0..63]
    def idx(v):
        return (v[0] << 4) | (v[1] << 2) | v[2]

    # Precompute 64 character values chi_u(orbit_j) using exact complex or integer?
    # Over [4,4,4], characters are i^(u.v) where i^4 = 1 -> Z[i] pairs (re, im) EXACT INTEGERS!
    # Wait: even simpler! Compute chi_u(orbit_j) as (re, im) integers in Z[i]!
    # Actually 3^10 = 59,049 is so small we can filter by (k, s) first!
    # Every orbit has size 7, {0} has size 1!
    # So k = |c0| + 7*(# nonzero orbits), s = c0 + 7*(sum of c_j)!
    # Wait: for each open target (k, lam) in [4,4,4], check what (|c0|, #nonzero) works!
    orb_chars = []  # orb_chars[u][j] = (re, im) sum over v in orbit j of i^(u.v)
    zero_char = [(1, 0)] * 64
    i_pows = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    for u_idx in range(64):
        u0, u1, u2 = (u_idx >> 4) & 3, (u_idx >> 2) & 3, u_idx & 3
        row = []
        for orb in orbits:
            re_s, im_s = 0, 0
            for v0, v1, v2 in orb:
                dot = (u0 * v0 + u1 * v1 + u2 * v2) & 3
                r, im = i_pows[dot]
                re_s += r
                im_s += im
            row.append((re_s, im_s))
        orb_chars.append(row)

    # Enumerate all 3^10 assignments once and bucket by (k, abs(s))!
    from itertools import product
    found = {}
    target_ks = set((k, math.isqrt(lam * 63 + k)) for k, lam, _ in open_targets_444.values())
    for c0 in (-1, 0, 1):
        for cs in product((-1, 0, 1), repeat=9):
            k = abs(c0) + 7 * sum(abs(x) for x in cs)
            s = abs(c0 + 7 * sum(cs))
            if (k, s) not in target_ks:
                continue
            # Check all 63 nontrivial characters!
            # Wait: check u_idx = 1 first as fast filter
            n_cand = None
            ok = True
            for u_idx in range(1, 64):
                re_tot = c0
                im_tot = 0
                row = orb_chars[u_idx]
                for j in range(9):
                    cj = cs[j]
                    if cj:
                        re_tot += cj * row[j][0]
                        im_tot += cj * row[j][1]
                mag2 = re_tot * re_tot + im_tot * im_tot
                if n_cand is None:
                    n_cand = mag2
                elif mag2 != n_cand:
                    ok = False
                    break
            if ok:
                lam = k - n_cand
                name = f"SDS(64,{k},{lam},[4,4,4])"
                if name in open_targets_444 and name not in found:
                    P = []
                    N = []
                    if c0 == 1:
                        P.append([0, 0, 0])
                    elif c0 == -1:
                        N.append([0, 0, 0])
                    for j, cj in enumerate(cs):
                        if cj == 1:
                            P.extend(orbits[j])
                        elif cj == -1:
                            N.extend(orbits[j])
                    found[name] = (P, N, f"GR(4,3) Teichmuller order-7 orbits (poly={teich_poly})")
    return found


# ---------------------------------------------------------------------------
# Family E2: Cyclotomic coset sweep over F_{p^r} for all Open prime-power C_p^r
# ---------------------------------------------------------------------------
def gf_p_find_irred(p: int, r: int):
    """Find a monic irreducible polynomial of degree r over F_p (for r >= 2)."""
    if r == 1:
        return [0, 1]
    # Test small sparse polynomials
    from itertools import product
    def poly_mul_mod(a, b, mod):
        res = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            for j, bj in enumerate(b):
                res[i + j] = (res[i + j] + ai * bj) % p
        for deg in range(len(res) - 1, r - 1, -1):
            c = res[deg] % p
            if c:
                for k in range(r):
                    res[deg - r + k] = (res[deg - r + k] - c * mod[k]) % p
            res[deg] = 0
        return res[:r]

    def poly_pow_mod(base, exp, mod):
        res = [1] + [0] * (r - 1)
        cur = base[:]
        while exp > 0:
            if exp & 1:
                res = poly_mul_mod(res, cur, mod)
            cur = poly_mul_mod(cur, cur, mod)
            exp >>= 1
        return res

    def is_irred(mod):
        # Rabin's test
        x = [0, 1] + [0] * (r - 2)
        if poly_pow_mod(x, p ** r, mod) != x:
            return False
        # Check prime divisors of r
        tmp = r
        d = 2
        primes_r = []
        while d * d <= tmp:
            if tmp % d == 0:
                primes_r.append(d)
                while tmp % d == 0:
                    tmp //= d
            d += 1
        if tmp > 1:
            primes_r.append(tmp)
        for q in primes_r:
            xp = poly_pow_mod(x, p ** (r // q), mod)
            # gcd(xp - x, mod) == 1?
            a = mod[:]
            b = [(xp[i] - x[i]) % p for i in range(r)]
            while any(b):
                while len(b) > 0 and b[-1] == 0:
                    b.pop()
                if not b:
                    break
                # poly divmod a % b
                rem = a[:]
                while len(rem) >= len(b):
                    while len(rem) > 0 and rem[-1] == 0:
                        rem.pop()
                    if len(rem) < len(b):
                        break
                    shift = len(rem) - len(b)
                    fac = (rem[-1] * pow(b[-1], -1, p)) % p
                    for i in range(len(b)):
                        rem[shift + i] = (rem[shift + i] - fac * b[i]) % p
                while len(rem) > 0 and rem[-1] == 0:
                    rem.pop()
                a, b = b, rem
            while len(a) > 0 and a[-1] == 0:
                a.pop()
            if len(a) > 1:
                return False
        return True

    for coeffs in product(range(p), repeat=r):
        if coeffs[0] == 0:
            continue
        mod = list(coeffs) + [1]
        if is_irred(mod):
            return mod
    raise RuntimeError(f"No irred poly for F_{p}^{r}")


def build_field_cyclotomic_cosets(p: int, r: int, e: int):
    """Build the e cyclotomic cosets C_0..C_{e-1} of index e in F_{p^r}^* (where e | p^r - 1)."""
    q = p ** r
    order = q - 1
    assert order % e == 0
    if r == 1:
        # Prime field F_p
        pfs = []
        tmp = order
        d = 2
        while d * d <= tmp:
            if tmp % d == 0:
                pfs.append(d)
                while tmp % d == 0:
                    tmp //= d
            d += 1
        if tmp > 1:
            pfs.append(tmp)
        g = None
        for cand in range(2, p):
            if all(pow(cand, order // pr, p) != 1 for pr in pfs):
                g = cand
                break
        cosets = [[] for _ in range(e)]
        cur = 1
        for i in range(order):
            cosets[i % e].append(cur)
            cur = (cur * g) % p
        return cosets, 0

    mod = gf_p_find_irred(p, r)

    def pmul(a, b):
        res = [0] * (2 * r - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    res[i + j] = (res[i + j] + ai * bj) % p
        for deg in range(2 * r - 2, r - 1, -1):
            c = res[deg] % p
            if c:
                for k in range(r):
                    res[deg - r + k] = (res[deg - r + k] - c * mod[k]) % p
        return res[:r]

    def ppow(a, exp):
        res = [1] + [0] * (r - 1)
        cur = a[:]
        while exp > 0:
            if exp & 1:
                res = pmul(res, cur)
            cur = pmul(cur, cur)
            exp >>= 1
        return res

    # Find primitive element of F_{p^r}^*
    pfs = []
    tmp = order
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            pfs.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 1
    if tmp > 1:
        pfs.append(tmp)

    from itertools import product
    prim = None
    one = [1] + [0] * (r - 1)
    for vec in product(range(p), repeat=r):
        if all(x == 0 for x in vec):
            continue
        v = list(vec)
        if all(ppow(v, order // pr) != one for pr in pfs):
            prim = v
            break
    cosets = [[] for _ in range(e)]
    cur = one[:]
    for i in range(order):
        cosets[i % e].append(cur[:])
        cur = pmul(cur, prim)
    return cosets, [0] * r


def sweep_cyclotomic_open(open_elem_by_group: dict):
    """
    For each elementary abelian p-group v = p^r with open targets, test cyclotomic cosets
    of index e | (v - 1) for 2 <= e <= 12 (up to 3^(e+1) <= 1.6M filtered by exact k, s!).
    Since all cosets have equal size m_coset = (v-1)/e, k = |c0| + m_coset * (# nonzero c_i)
    immediately restricts the number of nonzero c_i to at most 1 value, and s fixes sum(c_i)!
    """
    import cmath
    from itertools import product

    found = {}
    for G_tuple, targets in sorted(open_elem_by_group.items()):
        p = G_tuple[0]
        r = len(G_tuple)
        v = p ** r
        target_map = {(k, lam): name for k, lam, name in targets}
        target_ks = set((k, math.isqrt(lam * (v - 1) + k)) for k, lam in target_map)

        # Find divisors e of v - 1 with 2 <= e <= 18
        divs = [e for e in range(2, 19) if (v - 1) % e == 0]
        for e in divs:
            m_coset = (v - 1) // e
            # Check if ANY target (k, s) can be written as k = |c0| + a*m_coset, s = |c0 + b*m_coset|
            # AND total combinations <= 80_000
            valid_specs = set()
            for k, s in target_ks:
                for c0 in (-1, 0, 1):
                    if (k - abs(c0)) % m_coset != 0:
                        continue
                    nz = (k - abs(c0)) // m_coset
                    if not (0 <= nz <= e):
                        continue
                    for ss in (s, -s):
                        if (ss - c0) % m_coset == 0:
                            sum_c = (ss - c0) // m_coset
                            if abs(sum_c) <= nz and (nz - sum_c) % 2 == 0:
                                n_pos = (nz + sum_c) // 2
                                n_neg = (nz - sum_c) // 2
                                cnt = math.comb(e, n_pos) * math.comb(e - n_pos, n_neg)
                                if cnt <= 80_000:
                                    valid_specs.add((c0, nz, sum_c, k))
            if not valid_specs:
                continue

            cosets, zero_el = build_field_cyclotomic_cosets(p, r, e)
            w = cmath.exp(2j * math.pi / p)
            if r == 1:
                u_list = list(range(1, v))
                coset_vals = [
                    [sum(w ** ((u * x) % p) for x in cosets[j]) for j in range(e)]
                    for u in u_list
                ]
            else:
                from itertools import product as iprod
                u_list = [list(u) for u in iprod(range(p), repeat=r) if any(x != 0 for x in u)]
                coset_vals = [
                    [sum(w ** (sum(u[t] * x[t] for t in range(r)) % p) for x in cosets[j]) for j in range(e)]
                    for u in u_list
                ]

            # Enumerate cs in {-1, 0, 1}^e with exact (#nz, sum_c)!
            for c0, nz, sum_c, k in sorted(valid_specs):
                n_pos = (nz + sum_c) // 2
                n_neg = (nz - sum_c) // 2
                # Generate all multiset permutations of (+1)*n_pos + (-1)*n_neg + 0*(e - nz)
                from itertools import combinations
                indices = list(range(e))
                for pos_idx in combinations(indices, n_pos):
                    rem_idx = [idx for idx in indices if idx not in pos_idx]
                    for neg_idx in combinations(rem_idx, n_neg):
                        cs = [0] * e
                        for idx in pos_idx:
                            cs[idx] = 1
                        for idx in neg_idx:
                            cs[idx] = -1
                        # Fast check on first 3 characters, then all!
                        n_est = None
                        ok = True
                        for ui in range(len(u_list)):
                            row = coset_vals[ui]
                            tot = c0 + sum(cs[j] * row[j] for j in range(e) if cs[j])
                            mag2 = round(tot.real * tot.real + tot.imag * tot.imag)
                            if abs((tot.real * tot.real + tot.imag * tot.imag) - mag2) > 1e-6:
                                ok = False
                                break
                            if n_est is None:
                                n_est = mag2
                            elif mag2 != n_est:
                                ok = False
                                break
                        if ok:
                            lam = k - n_est
                            name = target_map.get((k, lam))
                            if name and name not in found:
                                P = []
                                N = []
                                if c0 == 1:
                                    P.append(zero_el)
                                elif c0 == -1:
                                    N.append(zero_el)
                                for j, cj in enumerate(cs):
                                    if cj == 1:
                                        P.extend(cosets[j])
                                    elif cj == -1:
                                        N.extend(cosets[j])
                                found[name] = (P, N, f"Cyclotomic cosets in F_{p}^{r} of index e={e}")
    return found


def main():
    with SDS_PATH.open("r", encoding="utf-8") as f:
        data = json.load(f)

    witnesses = []
    seen_names = set()

    def register(name: str, P: list, N: list, method: str, family: str):
        if name in seen_names:
            return
        v, k, lam, G = parse_name(name)
        entry = data.get(name)
        assert entry is not None, f"{name} missing from sds.json!"
        assert entry["status"] == "Open", f"{name} is NOT Open (status={entry['status']})!"
        ok, msg = verify_sds_direct(G, P, N, k, lam)
        assert ok, f"Verification failed for {name}: {msg}"
        seen_names.add(name)
        witnesses.append({
            "name": name,
            "v": v,
            "k": k,
            "lambda": lam,
            "group": G,
            "family": family,
            "method": method,
            "P": P,
            "N": N,
        })
        print(f"[NEW YES] {name:32s} | |P|={len(P):3d} |N|={len(N):2d} | {method}")

    # 1. Family A & B: Hyperovals in PG(2, 4) -> C_2^6
    (P_A, N_A), (P_B, N_B), _ = build_hyperoval_families(2)
    register("SDS(64,46,30,[2,2,2,2,2,2])", P_A, N_A, "Hyperoval complement O^c - {0} in PG(2,4)", "Family A (Hyperoval Complement)")
    register("SDS(64,18,2,[2,2,2,2,2,2])", P_B, N_B, "Hyperoval signed partition (5 pts in P, 1 pt in N) in PG(2,4)", "Family B (Hyperoval Signed Partition)")

    # Also verify m=3 (v=512) Hyperoval members (not in sds.json since v <= 499, just sanity check)
    (P_A3, N_A3), (P_B3, N_B3), pts3 = build_hyperoval_families(3)
    # Wait: check what m=3 signed partition actually gives! Does 9 pts in P, 1 pt in N give an SDS?
    # Let's check with Walsh-Hadamard or verify_sds_direct (512 takes < 0.05s)!
    ok_A3, msg_A3 = verify_sds_direct([2]*9, P_A3, N_A3, 512 - 10 * 7 + 1, 512 - 2 - 2*(10*7) + 8*9 - 2)
    # Wait: compute exact k, lam for hyperoval complement m=3: |O| = (q+2)(q-1) = 10*7 = 70 => k = 512 - 70 = 442, n = 64 => lam = 378!
    ok_A3, msg_A3 = verify_sds_direct([2]*9, P_A3, N_A3, 442, 378)
    print(f"[INFINITE FAMILY CHECK m=3] SDS(512,442,378,[2^9]) Hyperoval Complement: {ok_A3} ({msg_A3})")
    # Check signed partition for m=3: (q+2)=10 points of size 7. Try a=9, b=1 -> k=70, s=56 => lam = (56^2 - 70)/511 = 6!
    ok_B3, msg_B3 = verify_sds_direct([2]*9, P_B3, N_B3, 70, 6)
    print(f"[INFINITE FAMILY CHECK m=3] SDS(512,70,6,[2^9]) Hyperoval 9-vs-1 Signed Partition: {ok_B3} ({msg_B3})")
    # What about 8 pts in P, 2 pts in N (a=8, b=2, s=42, k=70)? (42^2 - 70)/511 = 1694/511 non-int!
    # What about a=q+1, b=1? s = (q)(q-1) = q^2 - q, k = (q+2)(q-1), lam = (q^2-q)^2 - (q+2)(q-1) / (q^3-1)
    # Note (q^2-q)^2 - (q+2)(q-1) = (q-1)(q^2(q-1) - q - 2) = (q-1)(q^3 - q^2 - q - 2)!!
    # Wait: for q=4: 3*(64-16-4-2)=3*42 = 126 = 2 * 63 (INT!!).
    # For q=8: 7*(512-64-8-2)=7*438 = 3066 = 6 * 511 (INT!!).
    # Wait: why? q^3 - q^2 - q - 2 = (q^3 - 1) - (q^2 + q + 1) ... wait: (q^3 - 1) = (q-1)(q^2+q+1)!
    # For q=4: 4^2+4+1 = 21, and 64-16-4-2 = 42 = 2 * 21!
    # Wait: for general q: (q^3 - q^2 - q - 2) / (q^2 + q + 1) = q - 2, remainder 2q? Check: (q-2)(q^2+q+1) = q^3 - q^2 - q - 2!!
    # AN EXACT POLYNOMIAL IDENTITY FOR EVERY q = 2^m!!
    # (q^2 - q)^2 - (q+2)(q-1) = (q - 2)(q^3 - 1)!! SO lambda = q - 2 FOR ALL q = 2^m!!

    # 2. Family C: Norm-1 Cosets in GF(2^{2m}) -> m=4 gives v=256
    P_C4, N_C4, _ = build_norm1_cosets(4)
    register("SDS(256,154,90,[2,2,2,2,2,2,2,2])", P_C4, N_C4, "Norm-1 semiprimitive coset complement NL_6(16) - {0} in F_256", "Family C (Norm-1 Coset Complement)")

    # 3. Family D: Partial Congruence Partition A x A -> L_3(8) -> SDS(64, 22, 6, A x A)
    for A_fac in ([8], [2, 4]):
        G_D, P_D, N_D = build_pcp_product(A_fac)
        g_str = ",".join(str(x) for x in G_D)
        nm = f"SDS(64,22,6,[{g_str}])"
        if data[nm]["status"] == "Open":
            register(nm, P_D, N_D, f"Partial congruence partition H1 U H2 U H3 in A x A (A={A_fac})", "Family D (PCP A x A)")

    # 4. Family E1: GR(4, 3) Teichmuller order-7 orbit search in [4, 4, 4]
    open_444 = {}
    for name, val in data.items():
        if val.get("status") == "Open" and name.endswith(",[4,4,4])"):
            v, k, lam, _ = parse_name(name)
            open_444[name] = (k, lam, name)
    found_444 = search_gr4_3_sds(open_444)
    for name, (P, N, meth) in sorted(found_444.items()):
        register(name, P, N, meth, "Family E1 (Galois Ring GR(4,3) Orbits)")

    # 5. Family E2: Cyclotomic cosets in F_{p^r} for all Open elementary abelian C_p^r
    open_elem = {}
    for name, val in data.items():
        if val.get("status") != "Open":
            continue
        v, k, lam, G = parse_name(name)
        if len(set(G)) == 1:
            p = G[0]
            # Check prime
            if p >= 2 and all(p % d != 0 for d in range(2, math.isqrt(p) + 1)):
                open_elem.setdefault(tuple(G), []).append((k, lam, name))
    found_cyc = sweep_cyclotomic_open(open_elem)
    for name, (P, N, meth) in sorted(found_cyc.items()):
        register(name, P, N, meth, "Family E2 (Cyclotomic Cosets)")

    with OUT_JSON.open("w", encoding="utf-8") as f:
        json.dump(witnesses, f, indent=2)
    print(f"\nTotal brand-new Open->Yes witnesses saved: {len(witnesses)}")


if __name__ == "__main__":
    main()
