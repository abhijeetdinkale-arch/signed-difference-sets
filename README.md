# Signed Difference Sets: Theorems, Algebraic Families, and Exhaustive Settlements

Independent computational and algebraic settlement of **8,492** previously `Open` parameter cells in Daniel M. Gordon's [Signed Difference Sets database](https://github.com/dmgordo/signed-difference-sets) (`sds.json`, commit `0363d5b8`, 2026-11-12; SHA-256 `2d1cbcc49a9db9758592cf2966239d98d9f544aeef3e865cabb0b2a2e1d597ed`).

## Summary of Results

- **8,450 `Open -> No` theorem closures** via 5 general criteria (`src/theory_closures.py` -> `results/theory_closures.csv`), reducing `Open` cells from `22,325` to `13,875` (`37.85%`) with **0 conflicts** across all 176 known `Yes`/`All` entries:
  - **T1 (Multi-prime self-conjugate Turyn–SDS, full & quotient):** 7,739 open cases (including all 3 open cases at $v = 36$).
  - **T2 (Defect-1 spectral + $\mathbb{Z}_p$ quotient):** 190 open cases (130 sequential).
  - **T3 (Zero-set difference-basis parity):** 544 open cases (309 sequential, including $v = 27$).
  - **T4 (Generalized $C_2^t$ dyadic quotient):** 538 open cases (181 sequential).
  - **T5 (Complement $W = G - D$ non-negativity):** 305 open cases (91 sequential).
- **40 brand-new `Open -> Yes` explicit witnesses** (`results/new_witnesses.json`), all verified by both direct group-ring convolution and full character-sum DFT:
  - Hyperoval complement & $(q+1,1)$ signed-partition infinite families in $\mathrm{PG}(2, 2^m)$ ($v = 64$, plus verified $v = 512$),
  - Semiprimitive index-5 coset complement in $\mathbb{F}_{256}$ (`SDS(256,154,90,[2^8])`),
  - Partial congruence partitions $A \times A$ (`SDS(64,22,6,[8,8])`, `[2,2,4,4]`),
  - Galois ring $\mathrm{GR}(4,3)$ Teichmüller orbits (`SDS(64,22,6,[4,4,4])`),
  - Higher-index cyclotomic SDSs (`SDS(343,58,9,[7,7,7])`, `SDS(361,316,141,[19,19])`, `SDS(421,316,25,[421])`) + 9 omitted $e=2$ Paley-and-zero prime powers,
  - 21 non-cyclic witnesses (`v = 48, 54, 64`) via parallel simulated annealing (`src/sds_search.cpp`),
  - 1 witness (`SDS(39,30,3,[39])`) via exact quotient-lifting exhaust (`src/exhaust_v39.cpp`).
- **Complete settlement of order $v = 39$** (`results/exact_exhaust.json`):
  - `SDS(39,20,8,[39]) -> No`
  - `SDS(39,17,4,[39]) -> No`
  - `SDS(39,30,3,[39]) -> Yes`

## Repository Structure

```text
data/
  sds.json                  # Upstream snapshot (70,543 entries)
  snapshot_meta.json        # Commit SHA, date, SHA-256, entry counts
src/
  theory_closures.py        # Theorems 1-5 certificate generator
  construct_families.py     # Families A-E algebraic/cyclotomic builders
  sds_search.cpp            # Parallel C++17 incremental-swap SA search
  exhaust_v39.cpp           # Exact Z_13 quotient-lifting solver + controls
  merge_witnesses.py        # Witness deduplication & Gordon-format merger
verify/
  verify_all.py             # Completely standalone independent audit suite
results/
  theory_closures.csv       # 8,450 per-cell proof certificates
  theory_summary.json       # Theorem summary counts
  new_witnesses.json        # 40 verified Open -> Yes witnesses
  exact_exhaust.json        # Exact v=39 + control exhaust logs
PAPER_DRAFT.md              # Full mathematical writeup & proofs
```

## Quick Verification

```bash
python3 verify/verify_all.py
```
Expect `ALL CHECKS PASSED`.

## How to Submit in Your Name

1. **Dan Gordon's LJCR Database (`dmgordo/signed-difference-sets`):**
   - Fork `https://github.com/dmgordo/signed-difference-sets` or email `dmgordo@gmail.com` attaching `results/new_witnesses.json`, `results/theory_closures.csv`, `results/exact_exhaust.json`, and `PAPER_DRAFT.md` (with `verify/verify_all.py` so he can verify every cell independently in seconds).
2. **GitHub & arXiv (`math.CO`):**
   - Publish this folder as a public GitHub repository under your account, add your author name and affiliation to `PAPER_DRAFT.md` (convert to LaTeX if submitting to arXiv `math.CO`), and cite Gordon's repository commit `0363d5b8`, He–Wu (arXiv:2608.22936v2), Arévalo (Aug 2026), and Masselot (Aug 2026).
