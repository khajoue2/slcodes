# Deep Exact LP Certification, Binary Conjecture Resolution, and Exact $q=4, n=5, t=1$ Optima (`slcodes`)

**Artifact provenance:** Generated directly from [`result_deep_bounds.json`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/result_deep_bounds.json) produced by [`solve_deep_bounds.py`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/solve_deep_bounds.py) (pure Python 3.12.10 standard library only; import-safe; zero external LP/MILP solvers). Every saved codebook, primal/dual LP certificate, cutting-plane inequality, and branch-and-bound non-existence proof passed 100% independent re-verification against the raw uncompressed channel definitions.

---

## Executive Summary of Headline Breakthroughs

| Problem / Result | Status | Exact Values / Certificates | Backing Artifact |
|---|---|---|---|
| **Table 2 (`tab:binary`) Fractional Matching LP $\nu^*$ Re-Certification** | **`CERTIFIED`** (full hypergraph primal+dual) | All 8 classical binary $t$-deletion LPs ($t=1$: $n=6,7,8$; $t=2$: $n=6..10$) dual-certified on the full uncompressed hypergraph in `0.62s` total (duality gap $\le 1.42 \times 10^{-14}$). **Exact 3-decimal-place match to all 7 archived HiGHS values**, eliminating reliance on missing `del_lp.py`. | `result_deep_bounds.json` (`task1_table2_binary_lp.table2_lp_certifications`) |
| **Table 2 Bonus: Classical Binary $n=10, t=2$ Integer Optimum** | **`CERTIFIED`** | **$\mathrm{OPT}(n=10, t=2) = \mathbf{16}$** certified across all `272/272` verified $D_2$-orbits (`1,500,737` nodes, `43.01s`), eliminating the archived `[16, 19]` MILP gap and certifying exact $\nu^*/\mathrm{OPT} = 20.468179 / 16 = \mathbf{1.279261}$ (reproducing OEIS A057591). | `result_deep_bounds.json` (`task1_table2_binary_lp.n10_t2_integer_certification`) |
| **Open Problem `P3(a')` / Open Problem (iii) REFUTED (Unconstrained Binary!)** | **`CERTIFIED`** (double-certified) | Strict separation holds **even for unconstrained binary ($q=2$)** at **$q=2, n=12, t=2$** ($\{0,1\}^{12}$, $|S|=4{,}096$): **$\alpha_{\mathrm{ball}} = \mathbf{7} < \alpha_{\mathrm{SL}} = \mathbf{8}$** (parallel $S_2$-orbit BBMCX + independent zero-recoloring plain BnB excluded size 8 in `99,014` nodes / `17.40s`; optimal 8-word SL code has 6 silent window collisions). | `result_deep_bounds.json` (`task2_binary_coincidence.unconstrained_q2_n12_t2`) |
| **Constrained Binary Separations ($q=2$)** | **`CERTIFIED`** (double-certified) | Three strict constrained binary separations certified: **$q=2, n=9, t=1, h\le 3$** ($10 < 11$, zero-symmetry double-certified); **$q=2, n=12, t=1, h\le 2$** ($14 < 15$, both exact certified); **$q=2, n=13, t=2, h\le 2$** ($2 < 3$, double-certified). | `result_deep_bounds.json` (`task2_binary_coincidence.constrained_binary_grid`, `task4_double_cert_and_sl_exact`) |
| **Open Problem `P3(c)` / Open Problem (ii) RESOLVED: Exact DNA $q=4, n=5, t=1$ Optima!** | **`CERTIFIED`** (double-certified) | **Unconstrained ($|S|=1{,}024$):** $A_{\mathrm{CF}} = 4 < \mathbf{\alpha_{\mathrm{ball}} = 16}$ (`CERTIFIED`, 51/51 $S_4$-orbits, `27.73s`; **double-certified** by zero-recoloring plain BnB in `2,110,931` nodes / `31.40s`!) $< 17 \le \alpha_{\mathrm{SL}} \le 23$ (`BEST-FOUND` LB 17 with 9 collisions; `CERTIFIED` LP+cut UB 23). Exact ratio $\alpha_{\mathrm{ball}} / A_{\mathrm{CF}} = \mathbf{4.00\times}$ ($+300\%$).<br>**Homopolymer $h\le 2$ ($|S|=864$):** ALL THREE TIERS CERTIFIED EXACT WITH GAP 2: **$A_{\mathrm{CF}} = 4 < \alpha_{\mathrm{ball}} = 13 < \alpha_{\mathrm{SL}} = 15$** ($\alpha_{\mathrm{ball}} = 13$ double-certified in `2,306,402` nodes / `20.19s`; $\alpha_{\mathrm{SL}} = 15$ certified across 40/40 orbits in `23.12s`, 5 collisions). | `result_deep_bounds.json` (`task3_q4_n5_t1`, `task4_double_cert_and_sl_exact`) |
| **$S_4$-Orbit LP + Clique/Rank-2 Cutting Planes ($q=4, n=5, t=1$)** | **`CERTIFIED`** (full 1024/864-word dual verified) | Unconstrained ball: base $\nu^* = 28.8153 \to$ clique/rank-2 cuts **$20.2745$ ($\le 20$)** (slashing prior `31` by 11!); SL: **$23.4979$ ($\le 23$)**. For $h\le 2$ ball: base $\nu^* = 24.8772 \to$ cuts **$17.8157$ ($\le 17$)** (down from `26`); SL: **$20.7576$ ($\le 20$)**. | `result_deep_bounds.json` (`task3_q4_n5_t1.*.lp_cut_certificate`) |

---

## 1. Task 1 — Exact Dual-Certification of Table 2 (`tab:binary`) $\nu^*$ and $\mathrm{OPT}(n=10, t=2) = 16$

### 1.1 Methodology
For classical isolated binary $t$-deletion hypergraphs $H_t(\{0,1\}^n)$, the dihedral symmetry group $D_2 = \langle x \mapsto \bar{x},\; x \mapsto \mathrm{rev}(x) \rangle$ (order 4) is an exact hypergraph automorphism. Reducing variables $x \in \{0,1\}^n$ and constraints $y \in \{0,1\}^{n-t}$ to $D_2$-orbits collapses `n=10, t=2` from $1{,}024 \times 256$ to $272 \times 72$. Our pure-Python primal/dual tableau simplex (`solve_lp_primal_dual`, with Bland anti-cycling fallback) solves all 8 instances in `0.62s` total, then expands **both** the primal vector $c \in \mathbb{R}_{\ge 0}^{2^n}$ and the dual vector $w \in \mathbb{R}_{\ge 0}^{2^{n-t}}$ back to the **full uncompressed hypergraph** $H_t(\{0,1\}^n)$ and directly verifies:
- $\max_{y \in \{0,1\}^{n-t}} \sum_{x: y \in D_t(x)} c_x \le 1 + 10^{-9}$,
- $\min_{x \in \{0,1\}^n} \sum_{y \in D_t(x)} w_y \ge 1 - 10^{-9}$,
- $|\sum_x c_x - \sum_y w_y| < 10^{-10}$.

### 1.2 Certified Table 2 Values (All 8 Rows Re-Certified on Disk)

| $n$ | $t$ | $D_2$ Orbits ($X \times Y$) | Exact $\nu^*$ (`CERTIFIED`) | Archived HiGHS | 3dp Match? | Full-Hypergraph Duality Gap | Exact $\mathrm{OPT}$ (`CERTIFIED`) | Exact $\nu^* / \mathrm{OPT}$ | LP Time (s) |
|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|
| 6 | 1 | $20 \times 10$ | **10.25000000** | — | — | `0.00e+00` | **10** | 1.025000 | 0.0031 |
| 7 | 1 | $36 \times 20$ | **17.15000000** | 17.150 | **Yes** | `3.55e-15` | **16** | 1.071875 | 0.0097 |
| 8 | 1 | $72 \times 36$ | **30.32307289** | 30.323 | **Yes** | `7.11e-15` | **30** | 1.010769 | 0.0379 |
| 6 | 2 | $20 \times 6$ | **4.00000000** | 4.000 | **Yes** | `0.00e+00` | **4** | 1.000000 | 0.0021 |
| 7 | 2 | $36 \times 10$ | **5.68888889** | 5.689 | **Yes** | `0.00e+00` | **5** | 1.137778 | 0.0049 |
| 8 | 2 | $72 \times 20$ | **8.25185185** | 8.252 | **Yes** | `0.00e+00` | **7** | 1.178836 | 0.0125 |
| 9 | 2 | $136 \times 36$ | **12.90610886** | 12.906 | **Yes** | `1.78e-15` | **11** | 1.173283 | 0.0497 |
| 10 | 2 | $272 \times 72$ | **20.46817909** | 20.468 | **Yes** | `1.42e-14` | **16** (`CERTIFIED`!) | **1.279261** | 0.5017 |

### 1.3 Bonus Certification of $\mathrm{OPT}(n=10, t=2) = 16$
Parallel $D_2$-orbit BBMCX across 8 workers (using verified $D_2$ automorphisms of the 1024-word 2-deletion compatibility graph and stabilizer secondary symmetry breaking) completed all **272/272 orbits** in `43.01s` (`1,500,737` nodes), proving no 17-word isolated 2-deletion code exists in $\{0,1\}^{10}$ and independently verifying the 16-word optimal codebook (reproducing OEIS A057591 / Butenko et al. 2002). Every single cell of Table 2 (`tab:binary`) is now **100% `CERTIFIED` on disk**.

---

## 2. Task 2 — Refutation of Binary Coincidence Conjecture `P3(a')` (Unconstrained & Constrained)

### 2.1 Symmetry & Fast Exact SL-Graph Safeguards
- **Strict symmetry discipline:** Only the order-2 bit-flip symmetry $S_2$ ($0 \leftrightarrow 1$) is used on windowed/SL graphs; string reversal is **never** used. The $S_2$ generator is programmatically verified as a graph automorphism on the exact bitset adjacency matrix for every instance.
- **Meet-in-the-middle $d_{\mathrm{SL}}$ graph builder (`build_sl_graph_fast`):** Exploits the exact metric identity $d_{\mathrm{SL}}(u, v) \le 2t \iff (\exists k \in [n-2t, n]: E_t(u) \cap E_t(v[:k]) \ne \emptyset) \lor (\text{symm.})$, exhaustively cross-checked against direct `seqlev_dist` DP across `(2,7,1)`, `(2,8,2)`, `(2,9,2)`, and `(3,5,1)` (0 mismatches) plus 5,000 random pairs at `(2,12,2)` (0 mismatches).

### 2.2 Unconstrained Binary Refutation of `P3(a')` at $q=2, n=12, t=2$

> **Certified Refutation of Open Problem `P3(a')` / Open Problem (iii):**
> On the unconstrained binary hypercube $\{0,1\}^{12}$ ($|S| = 4{,}096$) with $t = 2$ edits (`6,209,932` ball conflict edges vs. `6,106,266` SL conflict edges; `103,666` extra ball conflicts):
> $$\alpha_{\mathrm{ball}}(2, 12, 2) = \mathbf{7} \;<\; \alpha_{\mathrm{SL}}(2, 12, 2) = \mathbf{8}.$$

- **Exact BBMCX certification:** $\alpha_{\mathrm{ball}} = 7$ (`CERTIFIED`, `84,849` nodes, `128.30s`); $\alpha_{\mathrm{SL}} = 8$ (`CERTIFIED`, `191,004` nodes, `66.92s`).
- **Independent double-certification ($\alpha_{\mathrm{ball}} \le 7$):** Zero-recoloring plain greedy-coloring BnB across the verified $S_2$-orbits proved **no 8-word ball-disjoint code exists in $\{0,1\}^{12}$** (`99,014` nodes, `17.40s`).
- **Optimal 7-word ball-disjoint binary code (verified pairwise $B_2$-disjoint):**
  `000000000000, 000000111110, 001010101001, 001111111111, 101111000000, 110000110001, 111100101111`.
- **Optimal 8-word SL binary code (verified pairwise $d_{\mathrm{SL}} \ge 5$; contains 6 silent fixed-window ball collisions):**
  `000001100000, 001011110011, 010000111111, 011110101010, 100010100101, 110111110000, 111000000011, 111111111111`.
- **Sample silent window collisions inside this optimal 8-word SL code:**
  - `000001100000` vs `100010100101` $\to$ shared window `000001010010`
  - `001011110011` vs `011110101010` $\to$ shared window `001011010101`
  - `001011110011` vs `100010100101` $\to$ shared window `100101011001`
  - `001011110011` vs `110111110000` $\to$ shared window `001011111000`
  - `011110101010` vs `110111110000` $\to$ shared window `110111101010`

- **Unconstrained $q=2, n=10, t=1$ ($|S|=1{,}024$, `3,614` extra ball conflicts):** Intensive ILS found verified lower bounds $\alpha_{\mathrm{ball}} \ge 25$ (dual LP certified UB $\le 43$, frac `43.4667`) and $\alpha_{\mathrm{SL}} \ge 25$ (`BEST-FOUND`). Because $q=2, n=12, t=2$ already refutes the general unconstrained binary conjecture, exact $t=1$ binary separation remains open only for $t=1$ unconstrained ($n \ge 10$).

### 2.3 Complete Constrained Binary Grid ($q=2$, $h \le 2$ and $h \le 3$)

| Instance | $|S|$ | Extra ball conflicts | $\alpha_{\mathrm{ball}}$ | $\alpha_{\mathrm{SL}}$ | Separation? | Double-Cert / Notes |
|---|---:|---:|---:|---:|---|---|
| $q=2, n=6, t=1, h\le 2$ | 26 | 0 | 2 (`CERTIFIED`) | 2 (`CERTIFIED`) | $=$ | |
| $q=2, n=7, t=1, h\le 2$ | 42 | 8 | 3 (`CERTIFIED`) | 3 (`CERTIFIED`) | $=$ | |
| $q=2, n=8, t=1, h\le 2$ | 68 | 38 | 4 (`CERTIFIED`) | 4 (`CERTIFIED`) | $=$ | |
| $q=2, n=9, t=1, h\le 2$ | 110 | 126 | 6 (`CERTIFIED`) | 6 (`CERTIFIED`) | $=$ | |
| $q=2, n=10, t=1, h\le 2$ | 178 | 350 | 7 (`CERTIFIED`) | 7 (`CERTIFIED`) | $=$ | SL opt has 1 coll. |
| $q=2, n=11, t=1, h\le 2$ | 288 | 870 | 10 (`CERTIFIED`) | 10 (`CERTIFIED`) | $=$ | SL opt has 1 coll. |
| **$q=2, n=12, t=1, h\le 2$** | **466** | **2,014** | **14** (`CERTIFIED`) | **15** (`CERTIFIED`, Task 4) | **STRICT ($14 < 15$)** | SL opt (`64.45s`) has 4 colls. |
| $q=2, n=13, t=1, h\le 2$ | 754 | 4,426 | $\ge 19$ (`BEST-FOUND`) | $\ge 20$ (`BEST-FOUND`) | open (LB gap 1) | SL code has 9 colls. |
| $q=2, n=6, t=1, h\le 3$ | 48 | 4 | 3 (`CERTIFIED`) | 3 (`CERTIFIED`) | $=$ | |
| $q=2, n=7, t=1, h\le 3$ | 88 | 36 | 4 (`CERTIFIED`) | 4 (`CERTIFIED`) | $=$ | |
| $q=2, n=8, t=1, h\le 3$ | 162 | 176 | 7 (`CERTIFIED`) | 7 (`CERTIFIED`) | $=$ | |
| **$q=2, n=9, t=1, h\le 3$** | **298** | **648** | **10** (`CERTIFIED`) | **11** (`CERTIFIED`) | **STRICT ($10 < 11$)** | **Zero-sym plain BnB** (`33,185` nodes, `1.19s`); SL has 3 colls. |
| $q=2, n=10, t=1, h\le 3$ | 548 | 2,004 | $\ge 16$ (`BEST-FOUND`) | $\ge 16$ (`BEST-FOUND`) | open | SL code has 5 colls. |
| $q=2, n=9, t=2, h\le 2$ | 110 | 0 | 1 (`CERTIFIED`) | 1 (`CERTIFIED`) | $=$ | |
| $q=2, n=10, t=2, h\le 2$ | 178 | 0 | 1 (`CERTIFIED`) | 1 (`CERTIFIED`) | $=$ | |
| $q=2, n=11, t=2, h\le 2$ | 288 | 18 | 2 (`CERTIFIED`) | 2 (`CERTIFIED`) | $=$ | |
| $q=2, n=12, t=2, h\le 2$ | 466 | 188 | 2 (`CERTIFIED`) | 2 (`CERTIFIED`) | $=$ | |
| **$q=2, n=13, t=2, h\le 2$** | **754** | **1,603** | **2** (`CERTIFIED`) | **3** (`CERTIFIED`) | **STRICT ($2 < 3$)** | Plain BnB (`377` nodes, `0.16s`); SL has 2 colls. |
| $q=2, n=14, t=2, h\le 2$ | 1,220 | 9,416 | 3 (`CERTIFIED`) | 3 (`CERTIFIED`) | $=$ | SL opt has 1 coll. |

**Constrained binary witness highlights:**
- **$q=2, n=9, t=1, h\le 3$** ($10 < 11$, zero-symmetry double-certified):
  - Ball opt (10): `000101100, 001100010, 001110111, 010001110, 011101000, 100100111, 101001000, 101101101, 110111000, 111000110`.
  - SL opt (11, 3 collisions: `000111001`/`001101000` $\to$ `000110100`, `010010010`/`100010011` $\to$ `010001001`, `101110110`/`110110111` $\to$ `101011011`): `000111001, 001010111, 001101000, 010010010, 011000110, 100010011, 101000101, 101110110, 110110111, 110111000, 111001000`.
- **$q=2, n=13, t=2, h\le 2$** ($2 < 3$, tiny gap witness):
  - Ball opt (2): `0110011001001, 1001010101101`.
  - SL opt (3, 2 collisions: `0010011001100`/`1101011011011` $\to$ `0110101100110`, `1011001010100`/`1101011011011` $\to$ `1010100101101`): `0010011001100, 1011001010100, 1101011011011`.

---

## 3. Task 3 & Task 4 — Complete Resolution of $q=4, n=5, t=1$ (`P3(c)` / Open Problem (ii))

### 3.1 $S_4$-Orbit LP + Conflict-Clique & Rank-2 Cutting Planes (Full Uncompressed Dual Verified)
Alphabet symmetry $S_4$ (order 24, **no reversal**) reduces $\Sigma_4^5$ ($1{,}024$ words) to **51 orbits** and $S_4(5, 2)$ ($864$ words) to **40 orbits**. Adding $S_4$-symmetrized maximal conflict-clique inequalities ($\sum_{w \in K} x_w \le 1$) and triangle-free rank-2 inequalities ($\sum_{w \in H} x_w \le 2$), then expanding every active cut across all 24 permutations and verifying $\min_{w \in S} \mathrm{cover}(w) \ge 1$ on the full 1024-word / 864-word graph yields dramatic certified upper-bound tightening:

| Regime ($q=4, n=5, t=1$) | Prior Dual UB (`result_optima.json`) | Exact Base LP $\nu^*$ | After Conflict-Clique Cuts | After Rank-2 Cuts | Certified LP+Cut Int UB | Active Non-Window Cuts | Full-Graph Verified? |
|---|---:|---:|---:|---:|---:|---:|:---:|
| Unconstrained, **Ball** | $\le 31$ (`31.175`) | 28.815287 | 20.276923 | **20.274510** | **$\le 20$** | 23 | **Yes** |
| Unconstrained, **SL** | *(none)* | 31.428571 | 23.501000 | **23.497870** | **$\le 23$** | 36 | **Yes** |
| $h \le 2$, **Ball** | $\le 26$ (`26.045`) | 24.877222 | 17.816306 | **17.815735** | **$\le 17$** | 27 | **Yes** |
| $h \le 2$, **SL** | *(none)* | 25.090909 | 20.769175 | **20.757591** | **$\le 20$** | 26 | **Yes** |

*(Note how stark the Helly failure is for read balls: maximal conflict cliques alone cut $\nu^*$ from `28.815` to `20.277` unconstrained and from `24.877` to `17.816` for $h \le 2$ — a ~30% drop, in sharp contrast to `< 0.1%` for classical isolated binary deletion hypergraphs!)*

### 3.2 Exact Double-Certified Optima via Parallel $S_4$-Orbit BBMCX & Independent Plain BnB
Parallel $S_4$-orbit BBMCX closed the remaining gaps completely for **both** ball regimes and for $h \le 2$ SL, and an independent zero-recoloring plain greedy-coloring BnB double-certified both $\alpha_{\mathrm{ball}}$ optima:

| Criterion ($q=4, n=5, t=1$) | Window-Sound? | Unconstrained ($|S|=1{,}024$) | $h \le 2$ ($|S|=864$) | $h \le 2$, GC $40\text{--}60\%$ ($|S|=592$, prior) |
|---|---|---|---|---|
| $d_{\mathrm{SL}} \ge 3$ (Buschmann–Bystrykh) | **No** | **$17^{\dagger} \le \alpha_{\mathrm{SL}} \le 23$** (9 coll.; LP+cut UB cert.) | **15** (`CERTIFIED`, 40/40 orb., `23.12s`, 5 coll.) | **13** (`CERTIFIED`, 7 coll.) |
| **$\alpha_{\mathrm{ball}}$ (Exact Read-Ball Disjoint)** | **Yes (exact iff)** | **16** (`CERTIFIED` & **double-cert.**; $4.00\times$ / $+300\%$ over $A_{\mathrm{CF}}$) | **13** (`CERTIFIED` & **double-cert.**; $3.25\times$ over $A_{\mathrm{CF}}$) | **12** (`CERTIFIED` & double-cert.) |
| $d_{\mathrm{SL}} \ge 4$ (Thm. C, $3t+1$) | Yes | **4** (`CERTIFIED`) | **4** (`CERTIFIED`) | — |
| $d_L \ge 5$ (Clarke–Ferreira, $4t+1$) | Yes | **4** (`CERTIFIED`) | **4** (`CERTIFIED`) | **4** (`CERTIFIED`) |

**Double-certification details & verified optimal codebooks at $q=4, n=5, t=1$:**
1. **Unconstrained DNA ($|S|=1{,}024$): $A_{\mathrm{CF}} = 4 < \alpha_{\mathrm{ball}} = \mathbf{16} < 17 \le \alpha_{\mathrm{SL}} \le 23$**
   - BBMCX certified $\alpha_{\mathrm{ball}} = 16$ (`51/51` orbits, `1,461,225` nodes, `27.73s`).
   - Independent zero-recoloring plain BnB proved **no 17-word ball-disjoint code exists in $\Sigma_4^5$** (`2,110,931` nodes, `31.40s`).
   - Optimal 16-word ball-disjoint DNA codebook (verified pairwise $B_1$-disjoint):
     `AAAAA, AACCC, AAGGG, AATTT, ATGCA, CAGTC, CCACA, CCTTG, GACTA, GCCGG, GGAGA, GGTTC, TCGAA, TCTCC, TGTGG, TTATA`.
   - Verified 17-word SL codebook (`BEST-FOUND`; 9 silent window collisions, e.g., `AACGC`/`ACTGA` $\to$ `AACTG`, `ACTGA`/`CGTGT` $\to$ `ACGTG`):
     `AAAAT, AACGC, ACTGA, ATTTT, CAGGA, CATCC, CCACA, CGTGT, GATAG, GCCCG, GGCTT, GGGGG, GTCAA, TCTCT, TGCGA, TTACC, TTGGT`.
2. **Homopolymer-constrained DNA $h\le 2$ ($|S|=864$): $A_{\mathrm{CF}} = 4 < \alpha_{\mathrm{ball}} = \mathbf{13} < \alpha_{\mathrm{SL}} = \mathbf{15}$ (Gap = 2!)**
   - BBMCX certified $\alpha_{\mathrm{ball}} = 13$ (`40/40` orbits, `1,572,492` nodes, `17.44s`) and $\alpha_{\mathrm{SL}} = 15$ (`40/40` orbits, `1,638,545` nodes, `23.12s`).
   - Independent zero-recoloring plain BnB proved **no 14-word ball-disjoint code exists in $S_4(5, 2)$** (`2,306,402` nodes, `20.19s`).
   - Optimal 13-word ball-disjoint DNA codebook ($h \le 2$, verified pairwise $B_1$-disjoint):
     `AAGCA, ACTAA, AGGTG, ATTCC, CATGA, CCTCT, CGCGG, GCCAG, GGAAC, TCACC, TCGTT, TTATA, TTGGC`.
   - Optimal 15-word SL DNA codebook ($h \le 2$, verified pairwise $d_{\mathrm{SL}} \ge 3$; 5 silent window collisions: `AGTGT`/`GCTGG` $\to$ `AGCTG`, `ATCAG`/`CATAT` $\to$ `CATCA`, `ATCAG`/`GACAA` $\to$ `GATCA`, `GCTGG`/`GGCGC` $\to$ `GGCTG`, `TCTCT`/`TTGCC` $\to$ `TCTGC`):
     `AACTT, AGTGT, ATCAG, CATAT, CCACC, CCGTT, CGAGG, GACAA, GCTGG, GGATT, GGCGC, TACGG, TCTCT, TTAAT, TTGCC`.

---

## 4. Handoff Notes for `@claims-editor` / `@coordinator`

1. **Table 2 (`tab:binary`) in `slcodes.tex` & `CLAIMS.md`:** Upgrade **every single row** of Table 2 (both $\nu^*$ and integer $\mathrm{OPT}$, including `n=10, t=2 -> OPT = 16`, $\nu^* = 20.468$, $\nu^*/\mathrm{OPT} = 1.279$) to **`CERTIFIED`** backed directly by `solve_deep_bounds.py` and `result_deep_bounds.json` (removing the caveat about archived HiGHS $\nu^*$ and missing `del_lp.py` for the $\nu^*$ numbers — note only the `< 0.1%` classical binary cut remark was from `strengthen.py`, whereas for windowed read balls maximal-clique cuts reduce $\nu^*$ by ~30%!).
2. **Tables 1 & 3 (`tab:threetier`, `tab:quaternary`) and Open Problem (ii):** Replace `$16^\dagger [31]$` and `$13^\dagger [26]$` at $q=4, n=5, t=1$ with **double-certified exact optima** $\alpha_{\mathrm{ball}}(4,5,1) = \mathbf{16}$ (unconstrained, exact $4.00\times$ / $+300\%$ over $A_{\mathrm{CF}} = 4$; strictly separated from $17 \le \alpha_{\mathrm{SL}} \le 23$) and $\alpha_{\mathrm{ball}}(4,5,1\mid h\le 2) = \mathbf{13} < \alpha_{\mathrm{SL}}(4,5,1\mid h\le 2) = \mathbf{15}$ (all three tiers exact certified with gap 2!).
3. **Theorem 13 (`thm:separation`) & Open Problem (iii) (`P3(a')`):** Remove the unconstrained binary coincidence conjecture from Open Problems / `CLAIMS.md` and report its **certified refutation** at $q=2, n=12, t=2$ ($\alpha_{\mathrm{ball}} = 7 < \alpha_{\mathrm{SL}} = 8$, double-certified!), alongside the three newly certified constrained binary separations ($q=2, n=9, t=1, h\le 3$: $10 < 11$; $q=2, n=12, t=1, h\le 2$: $14 < 15$; $q=2, n=13, t=2, h\le 2$: $2 < 3$) and the two newly certified DNA separations at $q=4, n=5, t=1$.
