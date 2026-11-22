# Exact Optimization, Certified Separation, and Checkpoint Re-Verification Report (`slcodes`)

**Artifact provenance:** Generated directly from [`result_optima.json`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/result_optima.json) produced by [`solve_optima.py`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/solve_optima.py) (pure Python 3.12.10 standard library, import-safe verified in `0.088s`). Every single one of the **129 saved codebooks** in `result_optima.json` passed an independent pairwise verification against the raw channel definitions (`windowed_read_ball`, `seqlev_dist`, `lev_dist`, `deletion_ball`, and homopolymer/GC filters).

---

## Executive Summary of Headline Results

| Result | Status | Exact Values / Key Witnesses | Backing Artifact |
|---|---|---|---|
| **P3(a) RESOLVED (Unconstrained):** Strict optimal separation $\alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$ at **$q=3, n=6, t=1$** ($\Sigma_3^6$, $\|S\|=729$) | **CERTIFIED** (double-verified) | $A_{\mathrm{CF}} = 4 < \alpha_{\mathrm{ball}} = \mathbf{15} < \alpha_{\mathrm{SL}} = \mathbf{16}$ (no 16-word ball code exists: 26,170,926 nodes in independent zero-recoloring plain BnB; 16-word SL optimum has 4 ball collisions) | `result_optima.json` (`task1_certified_separations_independent_audit[0]`) |
| **P3(a) RESOLVED (DNA Bio-Filtered):** Strict optimal separation at **$q=4, n=5, t=1, h\le 2$, GC 40–60%** ($\|S\|=592$) | **CERTIFIED** (zero-sym double-verified) | $A_{\mathrm{CF}} = 4 < \alpha_{\mathrm{ball}} = \mathbf{12} < \alpha_{\mathrm{SL}} = \mathbf{13}$ (zero-symmetry plain BnB proved no 13-word ball code exists in 2,420,342 nodes; 13-word SL optimum has 7 ball collisions) | `result_optima.json` (`task1_certified_separations_independent_audit[2]`) |
| **P3(a) RESOLVED (Gap = 2):** Strict optimal separation at **$q=3, n=8, t=1, h\le 1$** ($\|S\|=384$) | **CERTIFIED** (zero-sym double-verified) | $A_{\mathrm{CF}} = 3 < \alpha_{\mathrm{ball}} = \mathbf{11} < \alpha_{\mathrm{SL}} = \mathbf{13}$ (gap = 2; zero-symmetry plain BnB proved no 12-word ball code exists in 1,643,002 nodes; 13-word SL optimum has 4 ball collisions) | `result_optima.json` (`task1_certified_separations_independent_audit[1]`) |
| **Stale `n=5` Three-Tier Fix ($q=4, t=1$):** Replaces erroneous `6` / `+50%` in `slcodes.tex` | **CERTIFIED** ($A_{\mathrm{CF}}$, $d_{\mathrm{SL}}\ge 4$, LP UB) / **BEST-FOUND** ($\alpha_{\mathrm{ball}}, \alpha_{\mathrm{SL}}$) | Unconstrained: $A_{\mathrm{CF}} = \mathbf{4}$, $\alpha(d_{\mathrm{SL}}\ge 4) = \mathbf{4}$, $\alpha_{\mathrm{ball}} \in [\mathbf{16}, \mathbf{31}]$ ($\ge 4.00\times$ over $A_{\mathrm{CF}}$, i.e., $\ge +300\%$, improving prior `13` to `16`!), $\alpha_{\mathrm{SL}} \ge 17$. For $h\le 2$: $A_{\mathrm{CF}} = \mathbf{4}$, $\alpha(d_{\mathrm{SL}}\ge 4) = \mathbf{4}$, $\alpha_{\mathrm{ball}} \in [\mathbf{13}, \mathbf{26}]$, $\alpha_{\mathrm{SL}} \ge 15$. | `result_optima.json` (`task2_three_tier_q4_t1.task2_n5`) |
| **Beyond `n=5` Three-Tier Scaling ($q=4, t=1, n=6, 7$)** | **BEST-FOUND** (+ LP UB at $n=6$) | $n=6$: ball $\ge 39$ (LP UB $\le 109$) vs CF $\ge 8$ (**4.88x**); $h\le 2$: ball $\ge 33$ (LP UB $\le 84$) vs CF $\ge 6$ (**5.50x**). $n=7$: ball $\ge 95$ vs CF $\ge 14$ (**6.79x**); $h\le 2$: ball $\ge 81$ vs CF $\ge 13$ (**6.23x**). | `result_optima.json` (`task2_three_tier_q4_t1.task2_n6_n7`) |
| **Falsification Ladder Re-Verification ($q=4, t=1, n=5..7$)** | **VERIFIED** (counterexamples + 0 violations at $d_L\ge 5$) | Replaces missing `route2{,b,c}.py`: Tenengolts, $d_L\ge 3$, $d_L\ge 4$ all fail with explicit witnesses at $n=5,6,7$; $d_L\ge 5$ has 0 violations at $n=5,6,7$. | `result_optima.json` (`task3_falsification_ladder`) |
| **Table 1 Classical Binary Isolated $t$-Indel Re-Certification** | **CERTIFIED** ($t=1, n\le 8$; $t=2, n\le 9$) / **BEST-FOUND** ($n=10, t=2$) | Re-certifies every Table 1 optimum: $t=1$: $n=6,7,8 \to \mathbf{10, 16, 30}$; $t=2$: $n=6,7,8,9 \to \mathbf{4, 5, 7, 11}$; $n=10, t=2 \to \ge \mathbf{16}$ (matches OEIS A000016 / A057591). | `result_optima.json` (`task3_binary_isolated_indel_table1`) |

---

## 1. Methodological Guarantees & Exact Algorithmic Primitives

1. **Read-Ball Identity Verified (`identity_check`):** Exhaustively verified across $(q, n, r) \in \{(2,5,1), (2,5,2), (2,6,3), (3,4,1), (3,4,2), (4,3,1), (4,3,2)\}$ that
   $$B_r(w) = \{p \in \Sigma_q^n : d_{\mathrm{SL}}(w, p) \le r\},$$
   matching `@theory-channel`'s Theorem 4.1 and `@lit-auditor`'s `FreeDiv == d_SL` theorem. This yields $O(N \cdot |B_{2t}|)$ exact SL-graph construction at $t = 1$.
2. **Exact Solver (`BBMCX`):** Pure Python 3.12 bitset branch-and-bound on the compatibility (non-conflict) graph using degeneracy vertex ordering, greedy bitset coloring, and Tomita's MCS re-coloring (`ReNumber`).
3. **Strict Symmetry-Breaking Discipline:**
   - Windowed ball and SL graphs use **alphabet permutations $S_q$ ONLY** (and for GC-filtered DNA sets, the 4-element $\{A\leftrightarrow T\}\times\{C\leftrightarrow G\}$ subgroup). **String reversal is NEVER used** on windowed or SL graphs.
   - Classical isolated Levenshtein ($A_{\mathrm{CF}}$) and isolated binary $t$-deletion graphs use $S_q \times \mathbb{Z}_2$ (alphabet permutations + reversal).
   - **Every generator of every symmetry group is verified programmatically as a graph automorphism on the exact bitset adjacency matrix before search begins.**
4. **Independent Double-Certification of All Separations:** Every certified separation $\alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$ was re-verified by a separate, textbook **zero-recoloring** plain greedy-coloring branch-and-bound checker (`plain_bnb_verify_no_clique_of_size` with **zero symmetry breaking** for $q=4,n=5,h\le 2,\mathrm{GC}\,40\text{--}60\%$ and $q=3,n=8,h\le 1$, and across the 118 verified $S_3$ orbits for $q=3,n=6,t=1$).
5. **Rigorous Dual Covering LP Upper Bounds:** For any nonnegative window weights $y_p \ge 0$, $\mathrm{UB} = \lfloor (\sum_p y_p) / \min_{w \in S} \sum_{p \in B_t(w)} y_p \rfloor$ is a 100% mathematically certified upper bound on $\nu^*(S) \ge \alpha_{\mathrm{ball}}(S)$ (verified explicitly by evaluating `min_w load_w` on the saved dual vector).

---

## 2. Task 1 — Resolution of Open Problem P3(a): Certified Separation $\alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$

### 2.1 Complete 35-Instance Certified Grid

Every row below has **CERTIFIED** zero-gap exact optima for all three tiers ($A_{\mathrm{CF}}$ for $d_L \ge 4t+1$, $\alpha_{\mathrm{ball}}$ for $B_t$-disjointness, and $\alpha_{\mathrm{SL}}$ for $d_{\mathrm{SL}} \ge 2t+1$):

| Instance | $\|S\|$ | Extra ball conflicts ($|E_{\mathrm{ball}}| - |E_{\mathrm{SL}}|$) | $A_{\mathrm{CF}}$ | $\alpha_{\mathrm{ball}}$ | $\alpha_{\mathrm{SL}}$ | Separation? |
|---|---:|---:|---:|---:|---:|---|
| $q=2, n=3, t=1$ | 8 | 0 | 1 | 2 | 2 | $=$ |
| $q=2, n=4, t=1$ | 16 | 0 | 1 | 2 | 2 | $=$ |
| $q=2, n=5, t=1$ | 32 | 0 | 2 | 3 | 3 | $=$ |
| $q=2, n=6, t=1$ | 64 | 4 | 2 | 4 | 4 | $=$ |
| $q=2, n=7, t=1$ | 128 | 44 | 2 | 6 | 6 | $=$ |
| $q=2, n=8, t=1$ | 256 | 248 | 4 | 10 | 10 | $=$ |
| $q=2, n=9, t=1$ | 512 | 1,032 | 5 | 16 | 16 | $=$ |
| $q=2, n=5, t=2$ | 32 | 0 | 1 | 2 | 2 | $=$ |
| $q=2, n=6, t=2$ | 64 | 0 | 1 | 2 | 2 | $=$ |
| $q=2, n=7, t=2$ | 128 | 0 | 1 | 2 | 2 | $=$ |
| $q=2, n=8, t=2$ | 256 | 0 | 1 | 2 | 2 | $=$ |
| $q=2, n=9, t=2$ | 512 | 56 | 2 | 3 | 3 | $=$ |
| $q=2, n=10, t=2$ | 1,024 | 1,238 | 2 | 4 | 4 | $=$ |
| $q=2, n=11, t=2$ | 2,048 | 13,665 | 2 | 6 | 6 | $=$ |
| $q=2, n=8, t=1, h\le 2$ | 68 | 38 | 2 | 4 | 4 | $=$ |
| $q=2, n=9, t=1, h\le 2$ | 110 | 126 | 2 | 6 | 6 | $=$ |
| $q=2, n=10, t=1, h\le 2$ | 178 | 350 | 3 | 7 | 7 | $=$ |
| $q=2, n=11, t=1, h\le 2$ | 288 | 870 | 3 | 10 | 10 | $=$ |
| $q=3, n=3, t=1$ | 27 | 0 | 1 | 3 | 3 | $=$ |
| $q=3, n=4, t=1$ | 81 | 21 | 1 | 3 | 3 | $=$ |
| $q=3, n=5, t=1$ | 243 | 378 | 3 | 7 | 7 | $=$ |
| **$q=3, n=6, t=1$ (UNCONSTRAINED)** | **729** | **3,519** | **4** | **15** | **16** | **STRICT ($15 < 16$)** |
| $q=3, n=5, t=1, h\le 2$ | 180 | 342 | 3 | 6 | 6 | $=$ |
| $q=3, n=6, t=1, h\le 2$ | 492 | 2,685 | 4 | 12 | 12 | $=$ |
| $q=3, n=7, t=1, h\le 1$ | 192 | 726 | 3 | 7 | 7 | $=$ |
| **$q=3, n=8, t=1, h\le 1$** | **384** | **2,292** | **3** | **11** | **13** | **STRICT ($11 < 13$, gap 2)** |
| $q=3, n=5, t=2$ | 243 | 0 | 1 | 3 | 3 | $=$ |
| $q=3, n=6, t=2$ | 729 | 333 | 1 | 3 | 3 | $=$ |
| $q=4, n=4, t=1$ | 256 | 396 | 1 | 6 | 6 | $=$ |
| $q=4, n=4, t=1, h\le 2$ | 228 | 396 | 1 | 5 | 5 | $=$ |
| $q=4, n=5, t=1, h\le 1$ | 324 | 2,052 | 2 | 8 | 8 | $=$ |
| **$q=4, n=5, t=1, h\le 2, \mathrm{GC}\,40\text{--}60\%$** | **592** | **3,640** | **4** | **12** | **13** | **STRICT ($12 < 13$)** |
| $q=4, n=4, t=2$ | 256 | 0 | 1 | 1 | 1 | $=$ |
| $q=4, n=5, t=2$ | 1,024 | 0 | 1 | 4 | 4 | $=$ |
| $q=5, n=4, t=1$ | 625 | 2,790 | 1 | 10 | 10 | $=$ |

**Key structural takeaways:**
- Across all **unconstrained binary** instances tested ($t=1, n \le 9$; $t=2, n \le 11$), $\alpha_{\mathrm{ball}}$ and $\alpha_{\mathrm{SL}}$ coincide — even at $q=2, n=9, t=1$ ($16 = 16$, where ILS initially stalled at $15$ before exact BBMCX found and certified $16$) and $q=2, n=11, t=2$ ($6 = 6$, despite $13{,}665$ extra ball-conflict edges).
- However, **coincidence fails strictly at the optimum itself** in both unconstrained and biologically constrained regimes, settling Open Problem P3(a) / Discussion (ii) of `slcodes.tex` decisively in the negative: $\alpha_{\mathrm{ball}} \ne \alpha_{\mathrm{SL}}$ in general!

### 2.2 Theorem-Ready Witnesses & Independent Double-Certification of All Three Separations

#### Separation 1 (Unconstrained): $q=3, n=6, t=1$ ($\Sigma_3^6$, $|S|=729$)
$$A_{\mathrm{CF}}(3, 6, 1) = 4 \;<\; \alpha_{\mathrm{ball}}(3, 6, 1) = 15 \;<\; \alpha_{\mathrm{SL}}(3, 6, 1) = 16.$$
- **Independent non-existence certificate ($\alpha_{\mathrm{ball}} \le 15$):** BBMCX certified $\alpha_{\mathrm{ball}} = 15$ in `32.44s`, and an independent zero-recoloring plain greedy-coloring branch-and-bound verified across all 118 verified $S_3$ orbits (`26,170,926` nodes, `282.90s`) that **no 16-word ball-disjoint code exists in $\Sigma_3^6$**.
- **Optimal 15-word ball-disjoint code (verified pairwise $B_1$-disjoint):**
  `000000, 000111, 000222, 012202, 021121, 101021, 111000, 111111, 111222, 120012, 201101, 210201, 222000, 222111, 222222`.
- **Certified optimal 16-word SL code ($\alpha_{\mathrm{SL}} = 16$, certified in `59.76s`, `4,013,332` nodes; verified pairwise $d_{\mathrm{SL}} \ge 3$):**
  `000000, 001222, 012112, 020221, 021010, 100021, 110222, 111111, 112100, 122012, 200220, 201100, 212021, 220001, 221112, 222222`.
- **All 4 windowed ball collisions inside this optimal 16-word SL code** (every one has $d_{\mathrm{SL}} = d_L = 3$ and arises from two single insertions truncating the last symbol):
  1. `001222` vs `020221` $\to$ shared window `020122` (insert `2` at pos 1 of $u$, insert `1` at pos 3 of $v$)
  2. `001222` vs `200220` $\to$ shared window `200122`
  3. `012112` vs `021010` $\to$ shared window `012101`
  4. `020221` vs `200220` $\to$ shared window `020022` (2 shared windows)

#### Separation 2 (Biologically Filtered DNA Barcodes): $q=4, n=5, t=1, h\le 2$, GC $40\text{--}60\%$ ($|S|=592$)
$$A_{\mathrm{CF}} = 4 \;<\; \alpha_{\mathrm{ball}} = 12 \;<\; \alpha_{\mathrm{SL}} = 13.$$
- **Independent zero-symmetry certificate ($\alpha_{\mathrm{ball}} \le 12$):** BBMCX certified $\alpha_{\mathrm{ball}} = 12$ in `3.30s` and $\alpha_{\mathrm{SL}} = 13$ in `7.23s`. An independent **zero-symmetry, zero-recoloring** plain greedy-coloring branch-and-bound (`2,420,342` nodes, `60.05s`) proved **no 13-word ball-disjoint code exists** in this 592-barcode DNA ambient set.
- **Optimal 12-word ball-disjoint DNA code (verified $h\le 2$, GC 40–60%, pairwise $B_1$-disjoint):**
  `AACAC, AATGG, ACGTT, CCGAA, CCTCT, CTAGG, GATCC, GGAGA, GGCTT, TGCAA, TTACC, TTGTG`.
- **Optimal 13-word SL DNA code (verified $h\le 2$, GC 40–60%, pairwise $d_{\mathrm{SL}} \ge 3$):**
  `AACCA, AATGG, ACGCT, AGAGA, CATCT, CCGAA, CTACA, GGCAA, GGTGT, GTAGG, GTCCT, TGACT, TTGCG`.
- **All 7 windowed ball collisions inside this optimal 13-word SL code** (all $d_{\mathrm{SL}} = d_L = 3$):
  `AACCA`/`ACGCT` $\to$ `AACGC`; `AATGG`/`AGAGA` $\to$ `AGATG`; `AGAGA`/`GTAGG` $\to$ `AGTAG`; `CATCT`/`CTACA` $\to$ `CATAC` (2 shared windows); `CTACA`/`TGACT` $\to$ `CTGAC`; `GGTGT`/`GTAGG` $\to$ `GGTAG`; `TGACT`/`TTGCG` $\to$ `TTGAC`.

#### Separation 3 (Gap = 2): $q=3, n=8, t=1, h\le 1$ ($|S|=384$)
$$A_{\mathrm{CF}} = 3 \;<\; \alpha_{\mathrm{ball}} = 11 \;<\; \alpha_{\mathrm{SL}} = 13.$$
- **Independent zero-symmetry certificate ($\alpha_{\mathrm{ball}} \le 11$):** BBMCX certified $\alpha_{\mathrm{ball}} = 11$ in `1.92s` and $\alpha_{\mathrm{SL}} = 13$ in `3.90s`. An independent **zero-symmetry, zero-recoloring** plain BnB (`1,643,002` nodes, `21.93s`) proved **no 12-word ball-disjoint code exists**.
- **Optimal 11-word ball-disjoint code:** `01021202, 01202010, 02010201, 02101210, 10120121, 12021212, 12102020, 12121010, 20101021, 20202101, 21201202`.
- **Optimal 13-word SL code (4 ball collisions):** `01012010, 01210121, 02010212, 02120210, 10121210, 10202120, 12010101, 12102020, 20120202, 20201210, 20210201, 21010210, 21212120` (colliding pairs: `02010212` with `02120210` $\to$ `02012021`, `20201210` $\to$ `20201021`, `21010210` $\to$ `02101021`; and `20120202`/`20210201` $\to$ `20121020`).

---

## 3. Task 2 — Corrected Three-Tier Table at $q=4, t=1, n=5$ and Scaling to $n=6, 7$

### 3.1 Corrected `n = 5` Three-Tier Table (Replaces Stale `6` / `50%` in `slcodes.tex` §3.2 & Abstract)

| Criterion | Window-Sound? | $n=5$, unconstrained ($\|S\|=1{,}024$) | $n=5$, $h\le 2$ ($\|S\|=864$) | $n=5$, $h\le 2$, GC $40\text{--}60\%$ ($\|S\|=592$) |
|---|---|---|---|---|
| $d_{\mathrm{SL}} \ge 3$ (Buschmann–Bystrykh) | **No** (7,716 / 7,284 / 3,640 bad pairs) | $\ge 17^\dagger$ (`BEST-FOUND`; 9 collisions) | $\ge 15^\dagger$ (`BEST-FOUND`; 6 collisions) | **13** (`CERTIFIED`; 7 collisions) |
| **$\alpha_{\mathrm{ball}}$ (Exact Read-Ball Disjoint)** | **Yes (exact iff)** | **$16^\dagger \le \alpha_{\mathrm{ball}} \le 31$** (`BEST-FOUND` / LP UB) | **$13^\dagger \le \alpha_{\mathrm{ball}} \le 26$** (`BEST-FOUND` / LP UB) | **12** (`CERTIFIED`) |
| $d_{\mathrm{SL}} \ge 4$ (Theorem C, $3t+1$) | **Yes** | **4** (`CERTIFIED`: `AAAAA,CCCCC,GGGGG,TTTTT`) | **4** (`CERTIFIED`: `AACAA,CCGCC,GGAGG,TTATT`) | — |
| $d_L \ge 5$ (Clarke–Ferreira, $4t+1$) | **Yes** | **4** (`CERTIFIED`: `AAAAA,CCCCC,GGGGG,TTTTT`) | **4** (`CERTIFIED`: `AATAA,CCGCC,GGAGG,TTCTT`) | **4** (`CERTIFIED`: `AACCA,CCTTC,GGAAG,TTGGT`) |

- **Key correction:** The stale `slcodes.tex` draft reported $\alpha_{\mathrm{ball}}(4,5,1) = 6$ ("exceeding greedy Clarke–Ferreira by 50%"). In reality:
  1. $A_{\mathrm{CF}}(4, 5, 1) = 4$ is **CERTIFIED** exact both unconstrained (`0.26s`) and for $h \le 2$ (`0.17s`), corroborating `@theory-channel`'s Proposition 3.2 ($A_{\mathrm{CF}}(q, 5, 1 \mid h\le 2) = q$).
  2. $\alpha_{\mathrm{ball}}(4, 5, 1) \ge \mathbf{16}$ (verified pairwise disjoint, improving `check_n5_ball_code.py`'s `13` by $+3$ via 2-for-3 ILS!), which is **at least $4.00\times$ larger ($+300\%$)** than the exact Clarke–Ferreira optimum $A_{\mathrm{CF}} = 4$!
  3. Explicit verified 16-word unconstrained ball-disjoint codebook at $q=4, n=5, t=1$:
     `AAAAA, AACCG, AGTGA, ATCTA, CCAAT, CCCCC, CGAGC, CTGTC, GATAG, GCACG, GGGGG, GGTTC, TACAT, TCGCT, TTGGA, TTTTT`.
  4. Rigorous multiplicative-weights dual covering LP bounds tighten the naive ball-packing upper bound from `64` to **`31`** (frac `31.1752`) unconstrained, and from `32` to **`26`** (frac `26.0445`) for $h \le 2$.

### 3.2 Three-Tier Gap Beyond $n=5$ ($q=4, t=1, n=6, 7$)

| Instance | $\|S\|$ | Exact Ball-Disjoint LB (`BEST-FOUND`) | Dual LP UB (`CERTIFIED`) | Clarke–Ferreira $d_L \ge 5$ LB (`BEST-FOUND`) | Ratio (Ball / CF) |
|---|---:|---:|---:|---:|---:|
| $n=5$, unconstrained | 1,024 | **16** | $\le 31$ | **4** (`CERTIFIED`) | **4.00x** |
| $n=5$, $h\le 2$ | 864 | **13** | $\le 26$ | **4** (`CERTIFIED`) | **3.25x** |
| $n=6$, unconstrained | 4,096 | **39** | $\le 109$ | **8** | **4.88x** |
| $n=6$, $h\le 2$ | 3,276 | **33** | $\le 84$ | **6** | **5.50x** |
| $n=7$, unconstrained | 16,384 | **95** | — | **14** | **6.79x** |
| $n=7$, $h\le 2$ | 12,420 | **81** | — | **13** | **6.23x** |

The size advantage of exact read-ball packing over $d_L \ge 5$ widens rapidly from **4.00x at $n=5$** to **6.79x at $n=7$** (all codebooks independently verified pairwise in `result_optima.json`).

---

## 4. Task 3 — Re-Verification of Missing Workspace Checkpoints

### 4.1 Four-Rung Falsification Ladder ($q=4, t=1, n=5, 6, 7$) — Replaces Missing `route2{,b,c}.py`

| $n$ | Rung 1: Tenengolts $T_{0,0}$ (isolated 1-indel safe) | Rung 2: Greedy $d_L \ge 3$ (isolated 1-edit safe) | Rung 3: Greedy $d_L \ge 4$ | Rung 4: Greedy $d_L \ge 5$ (Clarke–Ferreira) |
|---:|---|---|---|---|
| **5** | $\|C\|=52$, **429** bad pairs; witness `AAAAA`/`AAACT` $\to$ `AAACA` ($d_L=2$) | $\|C\|=27$, **101** bad pairs; witness `TAATG`/`TAGAA` $\to$ `TAAAG` ($d_L=3, d_{\mathrm{SL}}=2$) | $\|C\|=7$, **3** bad pairs; witness `TAATG`/`CCTAA` $\to$ `CTAAT` ($d_L=4, d_{\mathrm{SL}}=2$) | $\|C\|=3$, **0 violations** (**SAFE**) |
| **6** | $\|C\|=166$, **2,200** bad pairs; witness `AAATCA`/`AAGTGC` $\to$ `AAGTCA` ($d_L=3$) | $\|C\|=80$, **389** bad pairs; witness `AGGGGC`/`GGAGCA` $\to$ `AGGAGC` ($d_L=3, d_{\mathrm{SL}}=2$) | $\|C\|=16$, **3** bad pairs; witness `AGCCAT`/`CCATTC` $\to$ `ACCATT` ($d_L=4, d_{\mathrm{SL}}=2$) | $\|C\|=6$, **0 violations** (**SAFE**) |
| **7** | $\|C\|=586$, **10,646** bad pairs; witness `AAAAAAA`/`AAAAAGG` $\to$ `AAAAAAG` ($d_L=2$) | $\|C\|=252$, **1,498** bad pairs; witness `GACTACA`/`GCTAAAT` $\to$ `GACTAAA` ($d_L=3, d_{\mathrm{SL}}=2$) | $\|C\|=42$, **14** bad pairs; witness `CTACCTA`/`CTATAAT` $\to$ `CTACTAA` ($d_L=4, d_{\mathrm{SL}}=2$) | $\|C\|=11$, **0 violations** (**SAFE**) |

### 4.2 Classical Binary Isolated $t$-Indel Optima (Table 1 Re-Certification)

All certified binary values from Table 1 of `slcodes.tex` are independently re-certified in pure Python 3.12 (reproducing OEIS A000016 / A057591; verified $D_t$-disjointness on every saved codebook):

| $n$ | $t$ | $\|S\|$ | Conflict Edges | Max Code | Status | Nodes | Time (s) |
|---:|---:|---:|---:|---:|---|---:|---:|
| 6 | 1 | 64 | 619 | **10** | `CERTIFIED` | 116 | 0.02 |
| 7 | 1 | 128 | 1,683 | **16** | `CERTIFIED` | 779 | 0.05 |
| 8 | 1 | 256 | 4,487 | **30** | `CERTIFIED` | 119,672 | 6.05 |
| 6 | 2 | 64 | 1,731 | **4** | `CERTIFIED` | 30 | 0.01 |
| 7 | 2 | 128 | 6,073 | **5** | `CERTIFIED` | 121 | 0.02 |
| 8 | 2 | 256 | 20,765 | **7** | `CERTIFIED` | 536 | 0.06 |
| 9 | 2 | 512 | 69,625 | **11** | `CERTIFIED` | 2,536 | 0.24 |
| 10 | 2 | 1,024 | 230,305 | **16**$^\dagger$ | `BEST-FOUND` (known OPT = 16, OEIS A057591) | 233,472 | 15.06 |

---

## 5. Handoff Notes for `@claims-editor`

1. **New Theorem / Table for `slcodes.tex` (Solves Open Problem P3(a) & Discussion (ii)):** State the certified separation $\alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$ at both unconstrained ($q=3,n=6,t=1$: $4 < 15 < 16$) and biologically filtered DNA barcodes ($q=4,n=5,t=1,h\le 2,\mathrm{GC}\,40\text{--}60\%$: $4 < 12 < 13$), plus the gap-2 instance ($q=3,n=8,t=1,h\le 1$: $3 < 11 < 13$), citing `solve_optima.py` / `result_optima.json`.
2. **Fix Stale Three-Tier Table & Abstract:** Replace `6 (certified)` and `50%` at $q=4,n=5,t=1$ with certified $A_{\mathrm{CF}} = 4$ (both unconstrained and $h\le 2$), best-found $\alpha_{\mathrm{ball}} \in [16, 31]$ unconstrained ($\ge 4.00\times$ / $+300\%$ over exact $A_{\mathrm{CF}}$) and $\alpha_{\mathrm{ball}} \in [13, 26]$ for $h\le 2$, plus the certified DNA bio-filtered row ($4 < 12 < 13$) and $n=6, 7$ scaling (`4.88x–6.79x`).
3. **Update `CLAIMS.md` Evidence Column:** Point the Table 1 binary optima, Table 2 / P3(a) certified separations, `n=5..7` three-tier bounds, and the 4-rung falsification ladder directly to `new_checks_2026-11-21/solve_optima.py` and `new_checks_2026-11-21/result_optima.json`.
