# How to Publish & Claim Credit in Your Name

Everything in this folder is self-contained, reproducible, and independently verified (`python3 verify/verify_all.py` prints `ALL CHECKS PASSED`).

## Step 1: Personalize Author Info
Open `PAPER_COMPLETE.md` and replace the top 2 lines:
- `[Your Full Name]`
- `[Your Email] · [Your GitHub Profile URL]`

## Step 2: Push to Your GitHub
Create a new public repository on GitHub (e.g. `signed-difference-sets-closures`) and push this folder:
```bash
git init
git add README.md PAPER_COMPLETE.md data/snapshot_meta.json src/ verify/ results/
git commit -m "Settle 8,492 open cases in Gordon's Signed Difference Sets database"
git branch -M main
git remote add origin https://github.com/<your-username>/signed-difference-sets-closures.git
git push -u origin main
```
*(Note: `data/sds.json` is 6.1 MB and can either be committed or fetched via `data/snapshot_meta.json`.)*

## Step 3: Submit to Dan Gordon (`dmgordo/signed-difference-sets`)

### Ready-to-Send Email to `dmgordo@gmail.com`

**Subject:** Settling 8,492 open cases in `sds.json` (5 theorems, 40 new witnesses, and order $v = 39$)

Hi Prof. Gordon,

I am writing to share a verified set of closures and new constructions for your Signed Difference Sets database (`sds.json`, commit `0363d5b8`, Nov 12, 2026), settling **8,492** of the **22,325** remaining `Open` entries:

1. **Five general nonexistence theorems (`8,450` `Open -> No` closures):**
   - Multi-prime self-conjugate Turyn-style full-group & quotient obstruction (`7,739` open cases, including all 3 open cases at $v = 36$),
   - Defect-1 ($k = v - 1$) spectral + $\mathbb{Z}_p$-quotient obstruction (`190` open cases),
   - Zero-set difference-basis parity obstruction (`544` open cases, including `SDS(27,25,16,[3,9])`),
   - Generalized $C_2^t$ dyadic quotient obstruction (`538` open cases),
   - Complement $W = G - D$ non-negativity obstruction (`305` open cases).
   - Verified with **0 conflicts** across all `176` `Yes`/`All` entries in `sds.json`.

2. **40 new explicit `Open -> Yes` witnesses:**
   - Hyperoval complements and an infinite $(q+1, 1)$ hyperoval signed-partition family in $C_2^{3m}$ (`SDS(64,46,30,[2^6])`, `SDS(64,18,2,[2^6])`),
   - Semiprimitive index-5 coset complement in $\mathbb{F}_{256}$ (`SDS(256,154,90,[2^8])`),
   - Partial congruence partitions in $A \times A$ (`SDS(64,22,6,[8,8])`, `[2,2,4,4]`),
   - $\mathrm{GR}(4,3)$ Teichmüller order-7 orbits (`SDS(64,22,6,[4,4,4])`),
   - Cyclotomic cosets in $\mathbb{F}_{p^r}$ (`SDS(343,58,9,[7,7,7])` at $e=18$, `SDS(361,316,141,[19,19])` at $e=8$, `SDS(421,316,25,[421])` at $e=4$, plus 9 omitted $e=2$ Paley-and-zero prime powers),
   - 21 non-cyclic witnesses at $v \in \{48, 54, 64\}$ and `SDS(39,30,3,[39])`.

3. **Exact exhaustive settlement of order $v = 39$:**
   - `SDS(39,20,8,[39])` -> `No` (`4` canonical $\mathbb{Z}_{13}$ quotients, `298,368` lifts checked)
   - `SDS(39,17,4,[39])` -> `No` (`2` canonical $\mathbb{Z}_{13}$ quotients, `376,236` lifts checked)
   - `SDS(39,30,3,[39])` -> `Yes` ($|P| = 21, |N| = 9$)

All proofs, code, certificates (`results/theory_closures.csv`, `results/new_witnesses.json`, `results/exact_exhaust.json`), and a standalone verification script (`python3 verify/verify_all.py`) are available at:
`<your-github-repo-url>`

Best regards,  
[Your Full Name]
