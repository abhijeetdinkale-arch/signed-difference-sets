# New Nonexistence Criteria, Infinite Algebraic Families, and Exhaustive Settlements for Signed Difference Sets

**Author:** [Your Full Name]  
**Contact:** [Your Email] · [Your GitHub Profile URL]  
**Date:** November 24, 2026  
**Target Dataset:** Daniel M. Gordon, *Signed Difference Sets* (`sds.json`, commit `0363d5b81eeab023ecb48e4a18facce0423ba45b`, 2026-11-12; SHA-256 `2d1cbcc49a9db9758592cf2966239d98d9f544aeef3e865cabb0b2a2e1d597ed`)

---

## Abstract

A signed $(v, k, \lambda)$-difference set (SDS) in a finite abelian group $G$ of order $v$ is an element $D = P - N \in \mathbb{Z}[G]$ with disjoint subsets $P, N \subseteq G$, $|P| + |N| = k$, satisfying
$$D D^{(-1)} = (k - \lambda) \cdot 0_G + \lambda G.$$
Starting from the November 12, 2026 snapshot of Daniel M. Gordon's official database (`70,543` total parameter cells, of which `22,325` remain `Open` after the September 2026 obstructions of He and Wu, arXiv:2608.22936v2), we settle **8,492** machine-checked `Open` cells (`13,833` remaining) plus **1** separate analytical proof for `SDS(32,20,4,[32])`, accounting for **8,493** snapshot-open cells (`13,832` remaining):

1. **Five General Nonexistence Theorems (`8,450` `Open -> No` closures):** We prove a multi-prime Turyn-style self-conjugate ideal-divisibility obstruction in full groups and quotients (Theorem 1: `7,739` open cases), a defect-1 spectral and $\mathbb{Z}_p$-quotient obstruction (Theorem 2: `190` open cases), a zero-set difference-basis parity obstruction for arbitrary finite groups (Theorem 3: `544` open cases), a generalized $C_2^t$ dyadic quotient obstruction (Theorem 4: `538` open cases), and a complement non-negativity obstruction for $W = G - D$ (Theorem 5: `305` open cases). Together, Theorems 1–5 close `8,450` `Open` cells with machine-checkable per-cell certificates and **0 conflicts** across all `176` known `Yes`/`All` entries. In particular, Theorem 1 settles all three open cases at order $v = 36$ purely theoretically, and Theorem 3 settles the sole open case at order $v = 27$.
2. **Infinite Algebraic Families and Explicit Witnesses for `40` Snapshot-`Open` Cells (`Open -> Yes`):** We exhibit explicit witnesses for `40` cells marked `Open` in the snapshot, each verified by both direct group-ring convolution and full complex discrete Fourier transform (DFT). These comprise `31` algebraic/computational constructions—hyperoval complements and a $(q+1, 1)$ hyperoval signed-partition family $(q^3, q^2 + q - 2, q - 2)$ in $\mathrm{PG}(2, 2^m)$, semiprimitive index-5 coset complements in $\mathbb{F}_{256}$, partial congruence partitions in $A \times A$, Galois ring $\mathrm{GR}(4,3)$ Teichmüller order-7 orbits in $C_4^3$, higher-index cyclotomic cosets in $\mathbb{F}_{p^r}$ ($e \in \{4, 8, 18\}$), `21` non-cyclic witnesses found by parallel simulated annealing ($v \in \{48, 54, 64\}$), and `1` witness from exact quotient-lifting exhaust (`SDS(39,30,3,[39])`)—together with `9` omitted Paley-and-zero cases covered by Gordon's Proposition 2.3 (arXiv:2212.10630).
3. **Exact Settlement of Order $v = 39$ (and $v = 32$):** Using an exact $\mathbb{Z}_{13}$ quotient-lifting exhaustive solver (cross-checked in pure Python and validated against known $v \in \{15, 21\}$ controls), we resolve all three open cases at $v = 39$: `SDS(39,20,8,[39])` (`No`), `SDS(39,17,4,[39])` (`No`), and `SDS(39,30,3,[39])` (`Yes`). We also give a direct cyclotomic proof that `SDS(32,20,4,[32])` does not exist. Combined with Theorems 1 and 3, every order $v \le 39$ in Gordon's database is now self-containedly resolved.

---

## 1. Definitions, Notation, and Database Baseline

Let $G$ be a finite abelian group of order $v$ written additively with identity $0_G$ and exponent $E = \exp(G)$. Identify $D = P - N$ ($P, N \subseteq G$ disjoint) with the group-ring element
$$D = \sum_{g \in G} a_g \, g \in \mathbb{Z}[G], \qquad a_g \in \{-1, 0, +1\},$$
where $P = \{g \in G : a_g = 1\}$, $N = \{g \in G : a_g = -1\}$, and $Z = \{g \in G : a_g = 0\}$ are the positive, negative, and zero supports of $D$, respectively. Put $k = |P| + |N|$, $d_0 = |Z| = v - k$, $s = |P| - |N|$, and $n = k - \lambda$. Setting $D^{(-1)} = \sum_{g \in G} a_g (-g)$, the defining equation $D D^{(-1)} = n \cdot 0_G + \lambda G$ holds if and only if:
1. **Correlation identity:** $R_D(x) := \sum_{g \in G} a_g a_{g - x} = \lambda$ for every $x \in G \setminus \{0_G\}$, and $R_D(0_G) = k$.
2. **Character identity:** For the principal character $\chi_0 \in \widehat{G}$, $\chi_0(D)^2 = s^2 = \lambda(v - 1) + k$; for every nontrivial character $\chi \in \widehat{G} \setminus \{\chi_0\}$, $|\chi(D)|^2 = n = k - \lambda$.

Because $(-D)(-D)^{(-1)} = D D^{(-1)}$, replacing $D$ by $-D$ preserves the SDS property while exchanging $P \leftrightarrow N$ and negating $s \mapsto -s$. Thus we may assume $s \ge 0$ without loss of generality, so $|P| = (k+s)/2$ and $|N| = (k-s)/2$.

### Snapshot Provenance and Prior Milestones

| Source | Contribution | Open Cells Remaining ($9 \le v \le 499$) |
|---|---|---|
| Gordon (2023), *Des. Codes Cryptogr.* 91 | Introduced SDSs and published `sds.json` (`70,543` cells) | `67,823` (Aug 2026) |
| Arévalo (Aug 2026) | Classical character/square criteria + $v \le 36$ exhaust (`10` new SDSs) | `22,453` |
| Masselot (Aug 2026) | Small-order classification theorems for $v \in \{32, 36\}$ | — |
| He & Wu (Sep 2026, arXiv:2608.22936v2) | Self-conjugate parity, $C_2$, near-full-support, small-defect obstructions (`45,361` `No`, `3` `Yes`) | **`22,325`** (Nov 12, 2026 snapshot) |
| **Present work** | **Machine-checked: Theorems 1–5 (`8,450` `No`), Families A–G (`40` `Yes`), $v=39$ exhaust (`2` `No`); plus $v=32$ proof (`1` `No`)** | **`13,833`** (machine-checked) / **`13,832`** (incl. $v=32$) |

---

## 2. Five General Nonexistence Theorems

For any subgroup $H \le G$ of order $h = |H|$ and canonical quotient $\pi : G \to Q := G/H$ of order $q = v/h$, write $C_x = \pi^{-1}(x)$ for the coset of $x \in Q$, $A_x = \sum_{g \in C_x} a_g = |P \cap C_x| - |N \cap C_x|$ for the signed coset sum, and $K_x = |P \cap C_x| + |N \cap C_x|$ for the coset support size. Then for every $x \in Q$:
$$|A_x| \le K_x \le h, \qquad K_x \equiv A_x \pmod 2, \qquad \sum_{x \in Q} A_x = s, \qquad \sum_{x \in Q} K_x = k.$$
Applying $\pi$ to $D D^{(-1)} = n \cdot 0_G + \lambda G$ yields the quotient identities:
$$\sum_{x \in Q} A_x^2 = n + \lambda h, \qquad \sum_{x \in Q} A_x A_{x - y} = \lambda h \quad (\forall y \in Q \setminus \{0_Q\}).$$

---

### Theorem 1 (Multi-Prime Self-Conjugate Turyn–SDS Obstruction)

Assume $n = k - \lambda > 0$ (which holds whenever $0 < k < v$). Let $E = \exp(G)$ and let $d > 1$ be any divisor of $E$. Let $Q$ be the maximal quotient of $G$ of exponent dividing $d$, so $Q$ has order $q = \prod_i \gcd(g_i, d)$ (where $G \cong \prod_i \mathbb{Z}_{g_i}$) and coset size $h = v/q$. Define
$$M(d) = \prod_{\substack{p \text{ prime},\; p \nmid d \\ \exists j \ge 1:\; p^j \equiv -1 \pmod d}} p^{\lfloor v_p(n)/2 \rfloor}.$$
Then $M(d) \mid (A_x - A_y)$ for all $x, y \in Q$. Consequently:
1. **(Full-group form, $d = E, h = 1$):** If $M(E) \ge 2$ and $0 < k < v$, no $(v, k, \lambda)$-SDS exists in $G$.
2. **(Quotient feasibility form, $h \ge 2, M(d) \ge 2$):** Let $c = \min_{x \in Q} A_x \in [-h, h]$, and set $b_x = (A_x - c)/M(d) \in \{0, \dots, B\}$ with $B = \lfloor (h - c)/M(d) \rfloor$, $S_1 = \sum_{x \in Q} b_x$, and $S_2 = \sum_{x \in Q} b_x^2$. Then $M(d)^2 \mid (q-1)n$, and there exist $\sigma \in \{+s, -s\}$ and $c \in [-h, h]$ such that:
   - $S_1 = (\sigma - q c)/M(d) \in \mathbb{Z}_{>0}$, $q \mid ((q-1)n/M(d)^2 + S_1^2)$, and $S_2 = ((q-1)n/M(d)^2 + S_1^2)/q$;
   - $0 \le S_1 \le (q-1)B$, $S_2 \equiv S_1 \pmod 2$, and writing $S_1 = (q-1)u + r$ ($0 \le r < q-1$),
     $$r(u+1)^2 + (q - 1 - r)u^2 \le S_2 \le \lfloor S_1 / B \rfloor B^2 + (S_1 \bmod B)^2;$$
   - $(M(d) S_1)^2 \ge n$;
   - if $M(d)$ is even, then either $c$ is even and $k \le q(h - (h \bmod 2))$, or $c$ is odd and $k \ge q$;
   - if $B = 1$, then $(q - S_1)|c| + S_1|c + M(d)| \le k \le (q - S_1)(h - ((h-c)\bmod 2)) + S_1(h - ((h-c-M(d))\bmod 2))$.

**Proof.** Let $p \mid M(d)$ be prime, $a = \lfloor v_p(n)/2 \rfloor \ge 1$, and $p^j \equiv -1 \pmod d$. For every nontrivial character $\psi \in \widehat{Q}$, the value $\alpha = \psi(\pi(D))$ lies in the cyclotomic integer ring $\mathcal{O}_{K_d}$ ($\zeta_d = e^{2\pi i / d}$) and satisfies $\alpha \overline{\alpha} = n$. Because $p \nmid d$, $p$ is unramified in $K_d$. For any prime ideal $\mathfrak{P} \subset \mathcal{O}_{K_d}$ dividing $p\mathcal{O}_{K_d}$, the Frobenius automorphism $\sigma_p : \zeta_d \mapsto \zeta_d^p$ fixes $\mathfrak{P}$ setwise; since $p^j \equiv -1 \pmod d$, $\sigma_p^j$ coincides with complex conjugation on $K_d$, so $\overline{\mathfrak{P}} = \mathfrak{P}$. Taking $\mathfrak{P}$-adic valuations of $(\alpha)(\overline{\alpha}) = (n)$ yields $2 v_{\mathfrak{P}}(\alpha) = v_{\mathfrak{P}}(n) \ge 2a$, whence $v_{\mathfrak{P}}(\alpha) \ge a$ for every $\mathfrak{P} \mid p\mathcal{O}_{K_d}$. Because $p$ is unramified, $p^a \mathcal{O}_{K_d} \mid \alpha \mathcal{O}_{K_d}$, so $p^a \mid \psi(\pi(D))$ in $\mathcal{O}_{K_d}$ for all $\psi \neq \psi_0$.

By Fourier inversion on $Q$, for all $x, y \in Q$:
$$q(A_x - A_y) = \sum_{\psi \in \widehat{Q} \setminus \{\psi_0\}} \psi(\pi(D)) \bigl(\overline{\psi(x)} - \overline{\psi(y)}\bigr) \in p^a \mathcal{O}_{K_d} \cap \mathbb{Z} = p^a \mathbb{Z}.$$
Since $p \nmid d$ and every prime dividing $q = |Q|$ divides $d$, $\gcd(p, q) = 1$, so $p^a \mid (A_x - A_y)$. Multiplying over all prime factors of $M(d)$ yields $M(d) \mid (A_x - A_y)$.

- If $h = 1$ ($Q = G$), then $A_g = a_g \in \{-1, 0, +1\}$, so $|a_g - a_{g'}| \le 2$. If $M(E) \ge 3$, all $a_g$ must be equal (forcing $k = 0$ or $k = v$). If $M(E) = 2$, all $a_g$ have the same parity, again forcing $k = 0$ (all $0$) or $k = v$ (all $\pm 1$).
- If $h \ge 2$, summing $(A_x - A_y)^2$ over all unordered pairs gives
  $$\sum_{\{x, y\} \subseteq Q} (A_x - A_y)^2 = q \sum_{x \in Q} A_x^2 - \Bigl(\sum_{x \in Q} A_x\Bigr)^2 = q(n + \lambda h) - (\lambda(v-1) + k) = (q - 1)n.$$
  Since $M(d) \mid (A_x - A_y)$, we have $M(d)^2 \mid (q - 1)n$. Choosing $\sigma = \sum A_x \in \{+s, -s\}$ and $c = \min_{x \in Q} A_x$, at least one $b_x = 0$, while the remaining $q - 1$ values $b_x$ lie in $\{0, \dots, B\}$ and sum to $S_1 = (\sigma - qc)/M(d) > 0$ (since $n > 0$ implies not all $A_x$ are equal). Then $q S_2 - S_1^2 = (q-1)n/M(d)^2$ gives $S_2$, and $S_2 \equiv S_1 \pmod 2$ holds because $b_x^2 \equiv b_x \pmod 2$. The lower bound on $S_2$ follows from convexity of $t \mapsto t^2$ (balancing $q-1$ terms in $[0, B]$ to sum $S_1$), and the upper bound from concentrating $S_1$ onto as many $B$'s as possible. Next, for every $y \neq 0_Q$,
  $$0 \le \sum_{x \in Q} b_x b_{x-y} = \frac{1}{M(d)^2} \sum_{x \in Q} (A_x - c)(A_{x-y} - c) = \frac{\lambda h - 2 c \sigma + q c^2}{M(d)^2} = \frac{M(d)^2 S_1^2 - n}{q M(d)^2}$$
  (using $q(\lambda h - 2c\sigma + q c^2) = (\sigma - qc)^2 - (\sigma^2 - \lambda h q) = M(d)^2 S_1^2 - n$). Summing over all $q - 1$ nonzero $y \in Q$ gives
  $$0 \le \sum_{y \neq 0_Q} \sum_{x \in Q} b_x b_{x-y} = \frac{q - 1}{q} \cdot \frac{M(d)^2 S_1^2 - n}{M(d)^2},$$
  so $(M(d)S_1)^2 \ge n$. (Note $n > 0$ also ensures $S_1 > 0$ and $B \ge 1$ in the square-sum upper bound.) Finally, when $M(d)$ is even, all $A_x$ share the parity of $c$, so every $K_x \equiv c \pmod 2$; and when $B = 1$, $b_x \in \{0, 1\}$, uniquely fixing the multiset of $A_x$ to $(q - S_1)$ copies of $c$ and $S_1$ copies of $c + M(d)$. $\square$

**Worked Example ($v = 36$).** All three `Open` cases of order $36$ in `sds.json` are closed by Theorem 1:
- `SDS(36,29,4,[2,18])` ($n = 25$, $E = 18$, $5^3 \equiv -1 \pmod{18}$): $M(18) = 5 \ge 2$, impossible by Theorem 1(1).
- `SDS(36,29,4,[6,6])` ($n = 25$, $E = 6$, $5^1 \equiv -1 \pmod 6$): $M(6) = 5 \ge 2$, impossible by Theorem 1(1).
- `SDS(36,29,4,[3,12])` ($n = 25$, $d = 6$, $q = \gcd(3,6)\gcd(12,6) = 18$, $h = 2$, $M(6) = 5$): $|A_x - A_y| \le 2h = 4 < 5$, so $S_1 = 0$ is impossible by Theorem 1(2).

---

### Theorem 2 (Defect-1 Spectral and $\mathbb{Z}_p$-Quotient Obstruction)

Suppose $k = v - 1$ and $\lambda \neq -1$ (so $s > 0$). If a $(v, v - 1, \lambda)$-SDS exists in $G$, then:
1. $v - \lambda \equiv 2 \pmod 4$;
2. $n = k - \lambda = r^2$ is a perfect square, $r \mid s$, and $(v - 1 - s/r)$ is even;
3. for every prime $p \mid v$ (with $h = v/p$), there exists $\varepsilon \in \{+1, -1\}$ such that $p \mid (s - \varepsilon r)$, and letting $a_x = (s - \varepsilon r)/p$ and $a_0 = (s + (p-1)\varepsilon r)/p$, we have $|a_x| \le h$, $a_x \equiv h \pmod 2$, $|a_0| \le h - 1$, and $a_0 \equiv h - 1 \pmod 2$.

**Proof.** Translating $D$ puts the unique zero at $0_G$, so $a_0 = 0$ and $a_g = 1 - 2\eta_g \in \{\pm 1\}$ for all $g \in G \setminus \{0_G\}$, where $\eta_g = \mathbf{1}[g \in N] \in \{0, 1\}$. For every $x \in G \setminus \{0_G\}$,
$$\lambda = \sum_{g \notin \{0_G, x\}} (1 - 2\eta_g)(1 - 2\eta_{g-x}) \equiv (v - 2) + 2(\eta_x + \eta_{-x}) \pmod 4,$$
because $4\eta_g\eta_{g-x} \equiv 0 \pmod 4$ and $\sum_{g \notin \{0_G, x\}} (\eta_g + \eta_{g-x}) = 2|N| - \eta_x - \eta_{-x}$. Since $2(\eta_x + \eta_{-x}) \equiv 2 \pmod 4$ if and only if $x \in N \triangle (-N)$, constancy of $\lambda \pmod 4$ across $x \neq 0_G$ forces either $N \triangle (-N) = \emptyset$ (so $-N = N$) or $N \triangle (-N) = G \setminus \{0_G\}$. In the latter case $|P| = |N| = (v-1)/2$, giving $s = 0$ and $\lambda(v-1) + (v-1) = 0 \implies \lambda = -1$, which is excluded. Hence $-N = N$, $D^{(-1)} = D$, and $v - 2 \equiv \lambda \pmod 4$, i.e., $v - \lambda \equiv 2 \pmod 4$.

Because $D^{(-1)} = D$, every character $\chi \in \widehat{G}$ evaluates to a real number $\chi(D) \in \mathbb{R}$, so $|\chi(D)|^2 = n \implies \chi(D) = \varepsilon_\chi \sqrt{n}$ with $\varepsilon_\chi \in \{\pm 1\}$. By Fourier inversion at $0_G$,
$$0 = v a_0 = s + L \sqrt{n}, \qquad L := \sum_{\chi \neq \chi_0} \varepsilon_\chi \in \mathbb{Z}.$$
Since $s > 0$, we must have $L \neq 0$, so $\sqrt{n} = -s/L \in \mathbb{Q}$. Because $n$ is an integer, $r := \sqrt{n}$ is a positive integer, $r \mid s$, and $L = -s/r$ has the same parity as $v - 1$ (since $L$ is a sum of $v - 1$ terms in $\{\pm 1\}$), so $v - 1 - s/r$ is even. Finally, projecting onto $Q = G/H \cong \mathbb{Z}_p$ ($h = v/p$), the $p - 1$ nonprincipal characters $\psi \in \widehat{Q} \setminus \{\psi_0\}$ are Galois conjugates over $\mathbb{Q}$ in $\mathbb{Q}(\zeta_p)$. Since each value $\psi(\pi(D)) = \pm r$ is a rational integer, all $p - 1$ conjugates must be equal to a single rational integer $\varepsilon r$ ($\varepsilon \in \{\pm 1\}$). Fourier inversion on $Q$ then forces every nonzero coset sum $A_x$ ($x \neq 0_Q$) to take the constant value $(s - \varepsilon r)/p$ and $A_0 = (s + (p-1)\varepsilon r)/p$; the parity and range conditions follow from $K_x = h$ ($x \neq 0_Q$) and $K_0 = h - 1$. $\square$

---

### Theorem 3 (Zero-Set Difference-Basis Parity Obstruction)

Let $d_0 = v - k = |Z|$ in any finite group $G$ (not necessarily abelian, written multiplicatively with identity $1_G$). For every $x \in G \setminus \{1_G\}$, the coefficient of $x$ in $D D^{(-1)}$ satisfies
$$\lambda = R_D(x) \equiv R_{|D|}(x) = \sum_{g \in G} (1 - \mathbf{1}_Z(g))(1 - \mathbf{1}_Z(x^{-1} g)) = v - 2 d_0 + r_Z(x) \equiv v + r_Z(x) \pmod 2,$$
where $r_Z(x) = |\{(u, v) \in Z^2 : u v^{-1} = x\}|$. Consequently:
1. If $v - \lambda$ is odd, then $r_Z(x) \equiv 1 \pmod 2 \implies r_Z(x) \ge 1$ for every $x \in G \setminus \{1_G\}$, forcing $d_0(d_0 - 1) \ge v - 1$.
2. If $d_0 = 2$ and $v > 3$ is odd, no $(v, v-2, \lambda)$-SDS exists in $G$.
3. If $d_0 = 3$ and $v > 7$ is odd, no $(v, v-3, \lambda)$-SDS exists in $G$.

**Proof.** Part (1) is immediate from $r_Z(x) \equiv v - \lambda \pmod 2$ and $\sum_{x \neq 1_G} r_Z(x) = d_0(d_0 - 1)$. For (2), if $Z = \{u, v\}$ in an odd-order group, $u v^{-1} \neq v u^{-1}$, so $r_Z(u v^{-1}) = 1$ while $r_Z(x) = 0$ on the remaining $v - 3 \ge 2$ nonidentity elements, contradicting constancy of $r_Z(x) \bmod 2$. For (3), if $Z = \{u_1, u_2, u_3\}$ in an odd-order group ($v > 7$), at most $6 < v - 1$ nonidentity elements have $r_Z(x) > 0$, so $r_Z(x) \equiv 0 \pmod 2$ is forced on all $x \neq 1_G$. However, the 3 unordered pairs in $Z$ each contribute once to an inverse pair $\{x, x^{-1}\}$ with $x \neq x^{-1}$ (since $v$ is odd); 3 pairs cannot partition into classes of even size, so at least one nonidentity element must have odd multiplicity $1$ or $3$. $\square$

---

### Theorem 4 (Generalized $C_2^t$ Dyadic Quotient Obstruction)

Suppose $G$ has $t_{\max} \ge 2$ even invariant factors and $n = r^2$ with $r = 2^e r_0$ ($r_0$ odd). For every $2 \le t \le t_{\max}$, let $Q \cong C_2^t$ be a quotient of $G$ of order $q = 2^t$ and coset size $h = v/q$. Then
$$M = r_0 \cdot 2^{\max(0,\, e + 2 - t)} \mid (A_x - A_y) \qquad \forall x, y \in Q,$$
and therefore the quotient feasibility conditions of Theorem 1(2) hold with $M$ in place of $M(d)$.

**Proof.** Every nonprincipal character $\chi \in \widehat{Q} \setminus \{\chi_0\}$ takes values in $\{\pm 1\}$, so $\chi(\pi(D)) = \varepsilon_\chi r$ with $\varepsilon_\chi \in \{\pm 1\}$. For distinct $x, y \in Q$, Fourier inversion gives
$$2^t(A_x - A_y) = r \sum_{\chi \neq \chi_0} \varepsilon_\chi \bigl(\chi(x) - \chi(y)\bigr).$$
Because $x \neq y$, $\chi(x) = \chi(y)$ on the index-2 subgroup $\ker(x - y) \le \widehat{Q}$ (size $2^{t-1}$) and $\chi(x) - \chi(y) = \pm 2$ on the remaining $2^{t-1}$ characters. Since $t \ge 2$, $2^{t-1}$ is even, so the sum of $2^{t-1}$ values in $\{\pm 2\}$ is divisible by $4$. Hence $4 r \mid 2^t(A_x - A_y)$, which simplifies to $r_0 \cdot 2^{\max(0, e + 2 - t)} \mid (A_x - A_y)$. $\square$

---

### Theorem 5 (Complement Non-Negativity $W = G - D$ Obstruction)

Taking $s = |P| - |N| \ge 0$, define $W = G - D = Z + 2N$ (coefficients $w_g \in \{0, 1, 2\}$). Since $G D^{(-1)} = D G = s G$ and $G^2 = v G$, expanding directly in $\mathbb{Z}[G]$ gives
$$W W^{(-1)} = (G - D)(G - D^{(-1)}) = v G - 2s G + n \cdot 0_G + \lambda G = n \cdot 0_G + \mu G, \qquad \mu := v - 2s + \lambda.$$
Thus $\sum_{g \in G} w_g w_{g-x} = \mu$ for all $x \in G \setminus \{0_G\}$. Because $w_g \ge 0$ everywhere, with $w_g = 2$ on $N$ and $w_g = 1$ on $Z$:
1. $\mu \ge 0$.
2. If $|N| \ge 1$ and $|Z| \ge 1$, then for $n_0 \in N, z_0 \in Z$, $x = n_0 - z_0 \neq 0_G$ receives $w_{n_0} w_{z_0} = 2$, so $\mu \ge 2$.
3. If $|N| \ge 2$, by the pigeonhole principle some nonzero element $x \in G \setminus \{0_G\}$ occurs at least $c = \lceil |N|(|N|-1)/(v-1) \rceil$ times as a difference $n_1 - n_2$ ($n_1 \neq n_2 \in N$), receiving at least $4c$ from $2N \cdot (2N)^{(-1)}$, so $\mu \ge 4c$.
4. If $|N| \ge 2$, $|Z| \ge 1$, and $\mu \in \{4, 5\}$, then all $|N|(|N|-1)$ differences $n_1 - n_2$ ($n_1 \neq n_2 \in N$) must be distinct and disjoint from $\{n - z_0 : n \in N\}$ for a fixed $z_0 \in Z$ (otherwise $\mu \ge 4 + 2 = 6$), forcing $|N|^2 = |N|(|N|-1) + |N| \le v - 1$. $\square$

---

### Summary of Theorem Closures (`src/theory_closures.py` -> `results/theory_closures.csv`)

| Theorem | Individual `Open` Hits | Sequential First-Hit Closures | Retroactive Existing `No` Hits | Conflicts on `176` `Yes`/`All` |
|---|---|---|---|---|
| **T1** (Multi-prime Turyn–SDS) | `7,739` | `7,739` | `6,350` | `0` |
| **T2** (Defect-1 spectral + $\mathbb{Z}_p$) | `190` | `130` | `489` | `0` |
| **T3** (Zero-set parity) | `544` | `309` | `916` | `0` |
| **T4** ($C_2^t$ dyadic quotient) | `538` | `181` | `1` | `0` |
| **T5** ($W = G - D$ non-negativity) | `305` | `91` | `342` | `0` |
| **Total Union** | — | **`8,450` / `22,325` (`37.85%`)** | `8,098` | **`0`** |

---

## 3. Infinite Algebraic Families and 40 New Explicit Witnesses

### Family A: Hyperoval Complements ($|N| = 1$) in $C_2^{3m}$
Let $q = 2^m$ ($m \ge 2$) and let $\mathcal{O} = \{[1:t:t^2] : t \in \mathbb{F}_q\} \cup \{[0:0:1], [0:1:0]\} \subset \mathrm{PG}(2, q)$ be the regular hyperoval. Lifting $\mathcal{O}$ to $Z_{\mathcal{O}} \subset \mathbb{F}_q^3 \setminus \{0\}$ gives a projective two-weight set of size $(q+2)(q-1)$ whose nontrivial character values are $\chi(Z_{\mathcal{O}}) \in \{q - 2, -q - 2\}$ (matching an $\mathrm{NL}_2(8)$ PDS at $q = 4$, and in general having gap $2q$). Setting $P = G \setminus (Z_{\mathcal{O}} \cup \{0\})$ and $N = \{0\}$, we have $D = G - 2\cdot 0_G - Z_{\mathcal{O}}$, so every nontrivial character gives $\chi(D) = -2 - \chi(Z_{\mathcal{O}}) \in \{-q, +q\}$, yielding a $(q^3,\, q^3 - (q+2)(q-1),\, q^3 - 2q^2 - q + 2)$-SDS in $C_2^{3m}$.
- $m = 2$ ($v = 64$): settles **`SDS(64,46,30,[2,2,2,2,2,2])`** ($|P| = 45, |N| = 1$).
- $m = 3$ ($v = 512$): verified `SDS(512,442,378,[2^9])`.

### Family B: Hyperoval $(q+1, 1)$ Signed Partitions in $C_2^{3m}$
**Theorem 6 (Infinite Hyperoval Signed-Partition Family).** Let $q = 2^m$ ($m \ge 2$) and let $\mathcal{O} = \{Q_0, \dots, Q_{q+1}\}$ be any hyperoval in $\mathrm{PG}(2, q)$, with corresponding $m$-dimensional $\mathbb{F}_2$-subspaces $H_i \subset \mathbb{F}_q^3$ ($|H_i| = q$). Setting
$$P = \bigcup_{i=0}^{q} (H_i \setminus \{0\}), \qquad N = H_{q+1} \setminus \{0\},$$
the element $D = P - N$ is a $(q^3,\, q^2 + q - 2,\, q - 2)$-SDS in $C_2^{3m}$ with $n = q^2$ and $s = q^2 - q$.

**Proof.** In $\mathbb{Z}[G]$, $D = \sum_{i=0}^{q} H_i - H_{q+1} - q \cdot 0_G$. Every nontrivial additive character $\chi : \mathbb{F}_q^3 \to \{\pm 1\}$ has the form $\chi(v) = (-1)^{\mathrm{Tr}_{\mathbb{F}_q/\mathbb{F}_2}(a \cdot v)}$ for some $a \in \mathbb{F}_q^3 \setminus \{0\}$, because $(x, y) \mapsto \mathrm{Tr}_{\mathbb{F}_q/\mathbb{F}_2}(x y)$ is nondegenerate over $\mathbb{F}_2$. Thus $H_i \subseteq \ker\chi \iff \mathrm{Tr}(\alpha(a \cdot Q_i)) = 0$ for all $\alpha \in \mathbb{F}_q \iff a \cdot Q_i = 0$ in $\mathbb{F}_q$. Hence $\chi(H_i) = q$ if $Q_i$ lies on the projective line $L_a = \{a \cdot v = 0\} \subset \mathrm{PG}(2, q)$, and $\chi(H_i) = 0$ otherwise. Since $\mathcal{O}$ is a hyperoval, $|L_a \cap \mathcal{O}| \in \{0, 2\}$:
- $|L_a \cap \mathcal{O}| = 0 \implies \chi(D) = -q$;
- $L_a \cap \mathcal{O} = \{Q_i, Q_j\}$ with $i, j \le q \implies \chi(D) = 2q - q = +q$;
- $L_a \cap \mathcal{O} = \{Q_i, Q_{q+1}\}$ with $i \le q \implies \chi(D) = q - q - q = -q$.
Thus $|\chi(D)|^2 = q^2 = n$ for all $\chi \neq \chi_0$, and $s^2 = (q^2 - q)^2 = (q - 2)(q^3 - 1) + (q^2 + q - 2)$. $\square$
- $m = 2$ ($v = 64$): settles **`SDS(64,18,2,[2,2,2,2,2,2])`** ($|P| = 15, |N| = 3$).
- $m = 3$ ($v = 512$): verified `SDS(512,70,6,[2^9])`.

### Family C: Semiprimitive Index-5 Coset Complement in $\mathbb{F}_{256}$
In $\mathbb{F}_{256}^\times$ (order $255 = 5 \cdot 51$), $2^2 = 4 \equiv -1 \pmod 5$, so index $e = 5$ is semiprimitive. Taking $Z$ to be 2 cosets of the order-51 subgroup $H_{51}$ yields an $\mathrm{NL}_6(16)$ PDS of size $102$, so $D = (G \setminus (Z \cup \{0\})) - 0_G$ settles **`SDS(256,154,90,[2,2,2,2,2,2,2,2])`** ($|P| = 153, |N| = 1$).

### Family D: Partial Congruence Partitions $A \times A$
For any group $A$ of order $8$, $H_1 = A \times \{0\}$, $H_2 = \{0\} \times A$, $H_3 = \{(a, a) : a \in A\}$ are pairwise trivially intersecting subgroups of order $8$, forming an $L_3(8)$ PDS of size $21$. Setting $P = (H_1 \cup H_2 \cup H_3) \setminus \{0\}$ and $N = \{0\}$ settles **`SDS(64,22,6,[8,8])`** ($A = C_8$) and **`SDS(64,22,6,[2,2,4,4])`** ($A = C_2 \times C_4$).

### Families E–G: Galois Ring Orbits, Cyclotomic Cosets, Parallel SA, and Exact Exhaust
- **Family E1 ($\mathrm{GR}(4,3)$ Teichmüller order-7 orbits):** Multiplication by a root of $x^3 + 2x^2 + x + 3 \in \mathbb{Z}_4[x]$ ($x^7 \equiv 1 \pmod 4$) partitions $C_4^3 \setminus \{0\}$ into 9 orbits of size 7; exhaustive search over all $3^{10}$ signed orbit combinations settles **`SDS(64,22,6,[4,4,4])`**.
- **Family E2 (Cyclotomic cosets in $\mathbb{F}_{p^r}$):** `12` open entries settled, comprising `3` new higher-index constructions (**`SDS(343,58,9,[7,7,7])`** at $e=18$, **`SDS(361,316,141,[19,19])`** at $e=8$, **`SDS(421,316,25,[421])`** at $e=4$) and `9` database omissions of Gordon's Proposition 2.3 Paley-and-zero family (`211`, `223`, `239`, `243 [3,3,3,3,3]`, `251`, `263`, `271`, `343 [7,7,7]`, `419`), included in `results/new_witnesses.json` so all `40` `Open` entries in the snapshot receive explicit coordinates.
- **Family F (Parallel incremental-swap simulated annealing, `src/sds_search.cpp`):** `21` non-cyclic witnesses across $v = 48$ (`4`), $v = 54$ (`1`), and non-elementary $v = 64$ (`16`).
- **Family G (Exact $\mathbb{Z}_{13}$ quotient-lifting exhaust, `src/exhaust_v39.cpp`):** **`SDS(39,30,3,[39])`**.

### Complete Master Table of All 40 New `Open -> Yes` Witnesses

All 40 explicit $(P, N)$ coordinate lists are stored in `results/new_witnesses.json` and pass both independent verifiers in `verify/verify_all.py`:

| # | Database Entry | $\|P\|$ | $\|N\|$ | Family / Method |
|---|---|---|---|---|
| 1 | `SDS(39,30,3,[39])` | 21 | 9 | Family G: Exact $\mathbb{Z}_{13}$ quotient-lifting exhaust |
| 2 | `SDS(48,24,8,[4,12])` | 22 | 2 | Family F: Parallel SA search |
| 3 | `SDS(48,32,16,[2,2,12])` | 30 | 2 | Family F: Parallel SA search |
| 4 | `SDS(48,32,16,[2,2,2,6])` | 30 | 2 | Family F: Parallel SA search |
| 5 | `SDS(48,32,16,[4,12])` | 30 | 2 | Family F: Parallel SA search |
| 6 | `SDS(54,46,10,[3,3,6])` | 35 | 11 | Family F: Parallel SA search |
| 7 | `SDS(64,18,2,[2,2,2,2,2,2])` | 15 | 3 | Family B: Hyperoval $(5,1)$ signed partition in $\mathrm{PG}(2,4)$ |
| 8 | `SDS(64,18,2,[2,2,2,2,4])` | 15 | 3 | Family F: Parallel SA search |
| 9 | `SDS(64,18,2,[2,2,2,8])` | 15 | 3 | Family F: Parallel SA search |
| 10 | `SDS(64,18,2,[2,2,4,4])` | 15 | 3 | Family F: Parallel SA search |
| 11 | `SDS(64,18,2,[2,4,8])` | 15 | 3 | Family F: Parallel SA search |
| 12 | `SDS(64,18,2,[4,4,4])` | 15 | 3 | Family F: Parallel SA search |
| 13 | `SDS(64,18,2,[8,8])` | 15 | 3 | Family F: Parallel SA search |
| 14 | `SDS(64,22,6,[2,2,16])` | 21 | 1 | Family F: Parallel SA search |
| 15 | `SDS(64,22,6,[2,2,2,2,4])` | 21 | 1 | Family F: Parallel SA search |
| 16 | `SDS(64,22,6,[2,2,2,8])` | 21 | 1 | Family F: Parallel SA search |
| 17 | `SDS(64,22,6,[2,2,4,4])` | 21 | 1 | Family D: PCP $H_1 \cup H_2 \cup H_3$ in $(C_2 \times C_4)^2$ |
| 18 | `SDS(64,22,6,[2,4,8])` | 21 | 1 | Family F: Parallel SA search |
| 19 | `SDS(64,22,6,[4,4,4])` | 21 | 1 | Family E1: $\mathrm{GR}(4,3)$ Teichmüller order-7 orbits |
| 20 | `SDS(64,22,6,[8,8])` | 21 | 1 | Family D: PCP $H_1 \cup H_2 \cup H_3$ in $C_8 \times C_8$ |
| 21 | `SDS(64,46,30,[2,2,2,2,2,2])` | 45 | 1 | Family A: Hyperoval complement $\mathcal{O}^c - \{0\}$ in $\mathrm{PG}(2,4)$ |
| 22 | `SDS(64,46,30,[2,2,2,2,4])` | 45 | 1 | Family F: Parallel SA search |
| 23 | `SDS(64,46,30,[2,2,2,8])` | 45 | 1 | Family F: Parallel SA search |
| 24 | `SDS(64,46,30,[2,2,4,4])` | 45 | 1 | Family F: Parallel SA search |
| 25 | `SDS(64,46,30,[2,4,8])` | 45 | 1 | Family F: Parallel SA search |
| 26 | `SDS(64,46,30,[4,16])` | 45 | 1 | Family F: Parallel SA search |
| 27 | `SDS(64,46,30,[4,4,4])` | 45 | 1 | Family F: Parallel SA search |
| 28 | `SDS(211,106,51,[211])` | 105 | 1 | Family E2: Cyclotomic cosets in $\mathbb{F}_{211}$ ($e=2$) |
| 29 | `SDS(223,112,54,[223])` | 111 | 1 | Family E2: Cyclotomic cosets in $\mathbb{F}_{223}$ ($e=2$) |
| 30 | `SDS(239,120,58,[239])` | 119 | 1 | Family E2: Cyclotomic cosets in $\mathbb{F}_{239}$ ($e=2$) |
| 31 | `SDS(243,122,59,[3,3,3,3,3])` | 121 | 1 | Family E2: Cyclotomic cosets in $\mathbb{F}_{3^5}$ ($e=2$) |
| 32 | `SDS(251,126,61,[251])` | 125 | 1 | Family E2: Cyclotomic cosets in $\mathbb{F}_{251}$ ($e=2$) |
| 33 | `SDS(256,154,90,[2,2,2,2,2,2,2,2])` | 153 | 1 | Family C: Semiprimitive index-5 coset complement in $\mathbb{F}_{256}$ |
| 34 | `SDS(263,132,64,[263])` | 131 | 1 | Family E2: Cyclotomic cosets in $\mathbb{F}_{263}$ ($e=2$) |
| 35 | `SDS(271,136,66,[271])` | 135 | 1 | Family E2: Cyclotomic cosets in $\mathbb{F}_{271}$ ($e=2$) |
| 36 | `SDS(343,58,9,[7,7,7])` | 57 | 1 | Family E2: Cyclotomic cosets in $\mathbb{F}_{7^3}$ ($e=18$) |
| 37 | `SDS(343,172,84,[7,7,7])` | 171 | 1 | Family E2: Cyclotomic cosets in $\mathbb{F}_{7^3}$ ($e=2$) |
| 38 | `SDS(361,316,141,[19,19])` | 45 | 271 | Family E2: Cyclotomic cosets in $\mathbb{F}_{19^2}$ ($e=8$) |
| 39 | `SDS(419,210,103,[419])` | 209 | 1 | Family E2: Cyclotomic cosets in $\mathbb{F}_{419}$ ($e=2$) |
| 40 | `SDS(421,316,25,[421])` | 210 | 106 | Family E2: Cyclotomic cosets in $\mathbb{F}_{421}$ ($e=4$) |

---

## 4. Exact Exhaustive Settlement of Order $v = 39$

Since $\mathbb{Z}_{39} \cong \mathbb{Z}_3 \times \mathbb{Z}_{13}$, any $(39, k, \lambda)$-SDS $D$ (with $s \ge 0$ WLOG) projects onto $Q = \mathbb{Z}_{13}$ ($h = 3$) as a non-constant integer vector $A = (A_0, \dots, A_{12}) \in [-3, 3]^{13}$ satisfying $\sum A_j = s$, $\sum A_j^2 = n + 3\lambda$, $\sum_j A_j A_{j+y} = 3\lambda$ ($y = 1, \dots, 6$), and $\sum |A_j| \le k \le \sum (3 - ((3 - A_j) \bmod 2))$. Because $13$ is prime and $A$ is non-constant, all $13$ cyclic shifts of $A$ are distinct; translating $D$ in $\mathbb{Z}_{39}$ places $A$ at its unique lexicographically minimum shift. Simultaneously, $D$ projects onto $\mathbb{Z}_3$ ($h = 13$) as $(B_0, B_1, B_2) \in [-13, 13]^3$ with $\sum B_i = s$ and $\sum B_i^2 = n + 13\lambda$.

Our C++17 solver (`src/exhaust_v39.cpp`) and an independent pure-Python verifier (`verify/verify_all.py`) agree identically on all canonical $\mathbb{Z}_{13}$ quotient counts and on the exact exhaustive lift counts (`298,368` and `376,236`) for the two negative $v = 39$ cases:

| Case | Verdict | Canonical Quotient Vectors | C++ Nodes | C++ Lifts Checked | Pure-Py Exhaust Checked | Time (C++) |
|---|---|---|---|---|---|---|
| `SDS(15,7,3,[15])` *(positive control, $C_5$ quotient)* | **Yes** | 1 | 8 | 2 | *(reads stored verdict)* | <0.001s |
| `SDS(15,8,2,[15])` *(negative control, $C_5$ quotient)* | **No** | 0 | 0 | 0 | *(reads stored verdict)* | <0.001s |
| `SDS(21,5,1,[21])` *(positive control, $C_7$ quotient)* | **Yes** | 2 | 18 | 5 | *(reads stored verdict)* | <0.001s |
| **`SDS(39,20,8,[39])`** *(open)* | **No** | 4 | 3,280,696 | **298,368** | **298,368** | 0.089s |
| **`SDS(39,17,4,[39])`** *(open)* | **No** | 2 | 3,768,032 | **376,236** | **376,236** | 0.082s |
| **`SDS(39,30,3,[39])`** *(open)* | **Yes** | 16 | 117,852 | 44,809 *(first hit)* | *(16 quots + witness verified)* | 0.341s |

### Direct Cyclotomic Proof for `SDS(32,20,4,[32])`
To make the resolution of all orders $v \le 39$ completely self-contained without relying on external attribution for `SDS(32,20,4,[32])` (which remains `Open` in the Nov 12, 2026 snapshot): let $\zeta = e^{2\pi i / 32}$ and $\alpha = \sum_{j=0}^{31} a_j \zeta^j \in \mathbb{Z}[\zeta]$. Existence of `SDS(32,20,4,[32])` would give $\alpha \overline{\alpha} = 16$. The unique prime ideal $(1 - \zeta)$ above $2$ in $\mathbb{Z}[\zeta]$ is fixed by complex conjugation, so $\alpha$ has the same $(1-\zeta)$-adic valuation as $4$, forcing $\alpha \in 4\mathbb{Z}[\zeta]$. In the integral power basis $\{1, \zeta, \dots, \zeta^{15}\}$ of $\mathbb{Z}[\zeta]$, $\alpha = \sum_{j=0}^{15} (a_j - a_{j+16})\zeta^j$, so $4 \mid (a_j - a_{j+16})$ for every $0 \le j < 16$. Since $|a_j - a_{j+16}| \le 2$, every $a_j = a_{j+16}$, hence $\alpha = 0$, contradicting $\alpha\overline{\alpha} = 16$. $\square$

Explicit witness for `SDS(39,30,3,[39])`:
- $P = \{3, 5, 8, 9, 10, 12, 15, 18, 22, 23, 24, 25, 26, 27, 30, 31, 32, 33, 35, 36, 38\}$ ($|P| = 21$)
- $N = \{0, 2, 6, 11, 14, 17, 20, 21, 29\}$ ($|N| = 9$)

---

## 5. Independent Verification Protocol

Run the standalone verification script (which imports nothing from `src/`):
```bash
python3 verify/verify_all.py
```
It outputs `ALL CHECKS PASSED` after confirming:
1. Exact 1-to-1 reproduction of all `8,450` closures in `results/theory_closures.csv` and `0` conflicts across all `176` `Yes`/`All` entries of `data/sds.json`.
2. Direct group-ring convolution ($R_D(0) = k$, $R_D(x) = \lambda$ for all $x \neq 0$) AND full complex DFT ($|\chi_u(D)|^2 = k - \lambda$ for all $u \neq 0$, $|\chi_0(D)|^2 = \lambda(v-1) + k$) for all `40` witnesses in `results/new_witnesses.json`, confirming every one is `Open` in `data/sds.json`.
3. Independent pure-Python enumeration and exhaustive lifting of `SDS(39,20,8,[39])` (`298,368` lifts, `No`) and `SDS(39,17,4,[39])` (`376,236` lifts, `No`).
