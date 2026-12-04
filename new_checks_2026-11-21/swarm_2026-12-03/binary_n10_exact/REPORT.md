# Exact Certification of $A_{\mathrm{CF}}(2,10,1) = 8$ and $\alpha_{\mathrm{SL}}(2,10,1) = 27$ (Resolving Open Problem (i) for Binary $n=10, t=1$)

## Executive Summary

We completely resolve the unconstrained binary $q=2, n=10, t=1$ flagship row of Table 1 (`project_files/slcodes.tex`, line 2742, Theorem 22, and Open Problem (i), line 2920), upgrading every entry to **`CERTIFIED` exact integer optimality with zero gap**:

$$A_{\mathrm{CF}}(2,10,1) = \mathbf{8} \;<\; \alpha_{\mathrm{ball}}(2,10,1) = \mathbf{26} \;<\; \alpha_{\mathrm{SL}}(2,10,1) = \mathbf{27}.$$

| Quantity | Channel / Distance Criterion on $\{0,1\}^{10}$ | Conflict Edges | Prior Status | New Exact Optimum | Verification & Certification Summary |
|---|---|---:|---|---:|---|
| $A_{\mathrm{CF}}(2,10,1)$ | Conservative isolated $d_L(u,v) \ge 5$ | `327,469` | `---` (missing) | **`8`** (`CERTIFIED`) | Double-certified with **zero symmetry assumptions**: pure Python 3.12 zero-recoloring plain BnB (`54,552` nodes, `0.743 s`) + C99 Tomita MCS (`40,394` nodes, `0.0446 s`); matches classical $E_2(10,5)=8$ (Flack & Houghten 2008). Pairwise $\min d_L = 5$ verified. |
| $\alpha_{\mathrm{ball}}(2,10,1)$ | Fixed-window $\mathcal{B}_1(u) \cap \mathcal{B}_1(v) = \emptyset$ | `106,137` | `26` (`CERTIFIED`) | **`26`** (`CERTIFIED`) | $3.25\times$ larger than $A_{\mathrm{CF}}(2,10,1)=8$. Independently re-verified (`0` $\mathcal{B}_1$ collisions across 325 pairs; FNV-1a `47dd53096b0e167e`). |
| $\alpha_{\mathrm{SL}}(2,10,1)$ | Sequence-Levenshtein $d_{\mathrm{SL}}(u,v) \ge 3$ | `102,523` | `27† [43]` (`BEST-FOUND` LB 27, LP UB 43) | **`27`** (`CERTIFIED`) | **Triple-certified zero-gap exact optimum** closing `[27, 43] -> 27`: `sl_n10_certify.c` (`--T 28`) proves no 28-word code exists in **`446,162,397` deterministic nodes** (`287.566 s` search, `299.280 s` total on 6 threads), corroborated by pure Tomita MCS (`446,205,887` nodes, `339.904 s`) and independent zero-shared-code referee re-certification (`referee_mcs_sl_n10.c`, **`446,202,729` nodes**, `235.959 s` search, verdict **`ACCEPT`**). |

**Mandatory Silent Window Collision Corollary:** Because $\alpha_{\mathrm{ball}}(2,10,1) = 26 < 27 = \alpha_{\mathrm{SL}}(2,10,1)$ are both certified exact, **every** maximum-size ($|C|=27$) sequence-Levenshtein $d_{\mathrm{SL}} \ge 3$ code in $\{0,1\}^{10}$ necessarily suffers at least one silent fixed-window $\mathcal{B}_1$ collision (`gpu_sl_T27` and its distinct bit-complement image $\overline{C_{27}}$ each exhibit `3` silent $\mathcal{B}_1$ colliding pairs, all at $d_{\mathrm{SL}} = d_L = d_H = 3$).

---

## 1. Exact Graph Hierarchy, FNV-1a Parity, and Symmetry Audit

Across all $\binom{1024}{2} = 523{,}776$ unordered pairs in $\{0,1\}^{10}$, `verify_binary_n10_exact.py` and `sl_n10_certify.c` independently construct all three conflict graphs from raw definitions (`lev_dist`, `seqlev_dist`, `window_ball_1`), cross-check all 1,024 read balls against `src/slcodes_lib.py`, and match bit-for-bit on 64-bit FNV-1a hashes of the $1024 \times 16$ `uint64_t` adjacency bitsets:

$$E(G_{\mathrm{SL}}(2,10,1)) \;\subsetneq\; E(G_{\mathrm{ball}}(2,10,1)) \;\subsetneq\; E(G_{\mathrm{CF}}(2,10,1))$$
$$102{,}523 \;<\; 106{,}137 \;<\; 327{,}469.$$

- **64-bit FNV-1a adjacency hashes:**
  - `G_CF(2,10,1)` (`d_L <= 4`): `0707d922cd33f32b` (`327,469` edges; `221,332` conservative excess edges beyond `G_ball`)
  - `G_ball(2,10,1)` (`B_1` overlap): `47dd53096b0e167e` (`106,137` edges; exact match with `REFEREE_REPORT.md`)
  - `G_SL(2,10,1)` (`d_SL <= 2`): `d3bbd9dbc8b8c78a` (`102,523` edges; `3,614` silent fixed-window collision pairs missing from `G_SL`)
- **Exhaustive symmetry checks on $1024 \times 1024$ bitsets:**
  - **Bit-complement ($x \mapsto x \oplus \mathtt{0x3ff}$, $S_2$):** Verified `true` on `G_CF`, `G_ball`, and `G_SL`.
  - **String reversal:** Verified `true` on isolated `G_CF`, and verified **`false`** on both `G_ball` and `G_SL` (**never** used on `G_ball` or `G_SL`).
  - **MSB flip ($x \mapsto x \oplus 512$):** Verified **`false`** as a full-graph automorphism of `G_SL`, **but** verified to induce an exact edge-for-edge isomorphism $G_{\mathrm{SL}}(2,10,1)[H_0] \cong G_{\mathrm{SL}}(2,10,1)[H_1] \cong G_{\mathrm{SL}}(2,9,1)$ (`38,041` edges on `512` vertices).

---

## 2. Task A — Double-Certified Exact $A_{\mathrm{CF}}(2,n,1)$ ($d_L \ge 5$)

Every Task A value is certified independently by **two zero-symmetry exact solvers**:
1. `verify_binary_n10_exact.py:plain_bnb_mis` — pure Python 3.12 stdlib **zero-recoloring** plain greedy clique-cover bitset branch-and-bound.
2. `sl_n10_certify.c:solve_generic_mis` — C99 Tomita MCS bitset branch-and-bound with single-swap re-coloring.

| Instance | $|S|$ | `edges(CF)` | `edges(ball)` | `edges(SL)` | $A_{\mathrm{CF}}$ | $\alpha_{\mathrm{ball}}$ | $\alpha_{\mathrm{SL}}$ | Py Plain-BnB (`A_CF` nodes / s) | C99 BBMC (`A_CF` nodes / s) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $q{=}2, n{=}6, t{=}1$ | 64 | 1,941 | 1,413 | 1,409 | **2** | **4** | **4** | `5` / `0.0011 s` | `5` / `<0.0001 s` |
| $q{=}2, n{=}7, t{=}1$ | 128 | 7,416 | 4,557 | 4,513 | **2** | **6** | **6** | `33` / `0.0044 s` | `33` / `0.0001 s` |
| $q{=}2, n{=}8, t{=}1$ | 256 | 27,307 | 13,731 | 13,483 | **4** | **10** | **10** | `55` / `0.0167 s` | `54` / `0.0003 s` |
| $q{=}2, n{=}9, t{=}1$ | 512 | 96,561 | 39,073 | 38,041 | **5** | **16** | **16** | `1,286` / `0.0748 s` | `1,019` / `0.0019 s` |
| **$q{=}2, n{=}10, t{=}1$** | **1,024** | **327,469** | **106,137** | **102,523** | **8** | **26** | **27** | **`54,552` / `0.7430 s`** | **`40,394` / `0.0446 s`** |
| $q{=}2, n{=}10, t{=}1, h \le 2$ | 178 | — | — | — | **3** | **7** | **7** | `35` / `0.0333 s` | `35` / `0.0001 s` |
| $q{=}2, n{=}10, t{=}1, h \le 3$ | 548 | — | — | — | **5** | — | — | `1,711` / `0.1351 s` | `1,383` / `0.0022 s` |

Optimal 8-word $d_L \ge 5$ codebook on $\{0,1\}^{10}$ (`min d_L = 5`, `min d_SL = 3` [e.g., `0011111111` vs. `1111111000`], `min d_H = 5`, `0` $\mathcal{B}_1$ collisions):
`0000001011`, `0011111111`, `0101100110`, `0110000000`, `1000011100`, `1001100001`, `1110010111`, `1111111000`.

**Classical edit-metric cross-check:** By definition, unconstrained $A_{\mathrm{CF}}(2, n, 1)$ coincides with the classical binary edit-distance code size $E_2(n, 5)$ ($\max |C| \subseteq \{0,1\}^n$ with $d_L \ge 5$). Our zero-symmetry certified values $A_{\mathrm{CF}}(2, n, 1) = 2, 2, 4, 5, 8$ for $n = 6\text{--}10$ match R. Flack and S. Houghten (*"Generation of Good Edit Codes from Classical Hamming Distance Codes,"* *Congressus Numerantium* 190:97–108, 2008) identically, providing an external literature benchmark while establishing the complete three-tier separation $A_{\mathrm{CF}}(2,10,1) = 8 < \alpha_{\mathrm{ball}}(2,10,1) = 26 < \alpha_{\mathrm{SL}}(2,10,1) = 27$.

---

## 3. Task B — Exact Certification of $\alpha_{\mathrm{SL}}(2,10,1) = 27$

### 3.1 Why $G_{\mathrm{SL}}(2,10,1)$ Is Harder Than $G_{\mathrm{ball}}(2,10,1)$ and Why Local Search Plateaus at 26
1. **Shattered window cliques:** In $G_{\mathrm{ball}}(2,10,1)$, each received window $y \in \{0,1\}^{10}$ induces a clique $K_y = \{w : y \in \mathcal{B}_1(w)\}$ of size $\sim 33$, yielding clique-LP bound `39.825` and fast clique-cover pruning (`120.1M` BBMC nodes at $T=27$). Removing the `3,614` silent fixed-window collision edges to form $G_{\mathrm{SL}}(2,10,1)$ shatters those window cliques, inflating the clique-LP bound to `43.821` and requiring $3.7\times$ larger BBMC search trees.
2. **Combinatorial rigidity of the 27-word optimum:** Multi-restart Tabu / `(1,2)`-swap Iterated Local Search (`sl_n10_certify --ils`, `25,651,200` iterations across 4 threads) consistently reaches size `26` (`6` silent $\mathcal{B}_1$ collisions) and never `27`. Exhaustive neighborhood enumeration around the 27-word code $C_{27}$ (`gpu_sl_T27.json`) reveals **zero `(1,1)`-swap neighbors**, **zero `(2,2)`-swap neighbors**, and (verified by the independent referee across all $\binom{27}{3} = 2{,}925$ triples) **zero `(3,3)`-swap neighbors** in the entire 1,024-vertex graph $G_{\mathrm{SL}}(2,10,1)$: every 24-, 25-, or 26-word subset of $C_{27}$ has a unique completion back to size 27.

### 3.2 Exact Pruning Formulation and Mathematical Soundness Proofs (`sl_n10_certify.c`)
To decide whether an independent set $C \subseteq \{0,1\}^{10}$ of size $T = 28$ exists in $G = G_{\mathrm{SL}}(2,10,1)$, `sl_n10_certify.c` uses only mathematically exact, self-certified reductions:

1. **$S_2$ Half-Space Split:** Partition $\{0,1\}^{10} = H_0 \sqcup H_1$ with $H_0 = \mathtt{0}\{0,1\}^9$ (`0..511`) and $H_1 = \mathtt{1}\{0,1\}^9$ (`512..1023`). Since bit-complement $\sigma(x) = x \oplus 1023$ is a verified automorphism of $G$ swapping $H_0 \leftrightarrow H_1$, any independent set $C$ of size $T$ satisfies $\max(|C \cap H_0|, |\sigma(C) \cap H_0|) = \max(|C \cap H_0|, |C \cap H_1|) \ge \lceil T/2 \rceil = \text{need}_0$. For $T = 28$, WLOG $|C \cap H_0| \ge \text{need}_0 = 14$.
2. **Self-Certified Half-Space & Dyadic Prefix-Subcube Capacities:** For any prefix $p \in \{0,1\}^k$ and $a, b \in \{0,1\}^{10-k}$, $d_{\mathrm{SL}}(pa, pb) = d_{\mathrm{SL}}(a, b)$, so $G[p\{0,1\}^{10-k}] \cong G_{\mathrm{SL}}(2, 10-k, 1)$. Rather than trusting any external table or analytical identity, at startup `sl_n10_certify.c` computes from scratch:
   - Exact $2^{16}$-subset DP tables `alpha16_orig[64][65536]` on all 64 blocks of 16 vertices;
   - Exact zero-symmetry BBMC optima on all 32-blocks (`cap32 = 3`), 64-blocks (`cap64 = 4`), 128-octants (`cap128 = 6`), and 256-quadrants (`cap256 = 10`) (`13,480` total nodes, `0.054 s`);
   - Exact BBMC certification of $\alpha(G[H_0]) = 16$ (`5,403,626` nodes to refute 17) and $\alpha(G[H_1]) = 16$ (`5,402,852` nodes to refute 17, `11.659 s`). Note this immediately cuts the naive `[27, 43]` upper bound to $16 + 16 = 32$ prior to Phase-1 search.
3. **$O(1)$ Hierarchical Dyadic Tree Bounds & Saturated Subcube Masking:** Given a partial independent set $S_0 \subseteq H_0$ ($|S_0| = s_0$) and candidate pool $P \subseteq V \setminus (S_0 \cup N_G(S_0))$ (maintained in exact bijection across permuted `P` and natural-order `P_orig`), any valid completion $S_0 \cup A_0 \cup A_1$ ($A_0 \subseteq P \cap H_0$, $A_1 \subseteq P \cap H_1$) satisfies for every dyadic block $B \subseteq H_0$ (of size $16, 32, 64, 128, 256, 512$):
   $$|A_0 \cap B| \;\le\; \min\!\Big(\alpha(G[B]) - |S_0 \cap B|,\; |A_0 \cap B_{\mathrm{left}}| + |A_0 \cap B_{\mathrm{right}}|\Big),$$
   and whenever $|S_0 \cap B| = \alpha(G[B])$, $A_0 \cap B = \emptyset$ so $P \cap B$ is cleared in lockstep on both `P` and `P_orig`. Analogously, `dyadic_ub_h1(P_orig)` bounds $|A_1|$ bottom-up from exact `alpha16_orig` lookups capped by `cap32`, `cap64`, `cap128`, `cap256`, and $\alpha(H_1)=16$.
4. **Tomita MCS Clique-Cover + Single-Swap Re-Coloring:** Any partition of a subset $U \subseteq V$ into $k$ cliques of $G$ proves $\alpha(G[U]) \le k$. In Phase 1:
   - **Case A ($A_0 = \emptyset$):** Valid iff $s_0 \ge \text{need}_0$ and $s_0 + \mathrm{ub}_1 \ge T$; delegates to exact `bbmc_single_half` on $P \cap H_1$ with target $T - s_0$.
   - **Case B ($|A_0| \ge 1$):** Requires $|A_0| \ge \text{min\_take}_0 = \max(1,\; \text{need}_0 - s_0,\; T - s_0 - \mathrm{ub}_1)$, where $\mathrm{ub}_1$ is refined via Tomita MCS `half_cc_ub(P, H_1)`. `color_half_mcs` partitions $P \cap H_0$ into cliques $C_1, \dots, C_{k_0}$, pruning whenever $\min(s_0 + k_0, s_0 + \mathrm{ub}_{0,\mathrm{dy}}, \alpha(H_0)) + \mathrm{ub}_1 < T$, whenever `full_cc_mcs_lt(P, T - s_0)` covers $P$ in $< T - s_0$ joint cliques across $H_0 \cup H_1$, or during reverse branching once remaining candidates lie in cliques $1 \dots c$ with $c < \text{min\_take}_0$.

### 3.3 Positive Controls & Double Certification Ladder

1. **Positive controls (`sl_n10_certify --test-controls`, exit 0):**
   - **200 / 200 random induced subgraphs** (24–30 vertices of $G_{\mathrm{SL}}(2,10,1)$) matched unpruned brute-force DFS with **0 disagreements**, with runtime clique-validity and `P`/`P_orig` popcount-bijection assertions active (`verify_cliques_assertions = true`).
   - **Hidden 27-word SL code control** ($\overline{C_{27}}$ embedded inside a 260-vertex induced subgraph of $G_{\mathrm{SL}}(2,10,1)$): found a verified 27-word code in `498` nodes and rejected $T=28$ in `837` nodes.
   - **Small-$n$ controls (`sl_n10_certify --suite`):** Reproduced exact $\alpha_{\mathrm{SL}}(2,n,1) = 4, 6, 10, 16$ for $n = 6, 7, 8, 9$ (`17`, `102`, `3,074`, `5,498,251` nodes).
2. **Exact upper-bound certification runs on $G_{\mathrm{SL}}(2,10,1)$:**
   - $T = 30$ (`need0 = 15`, `--verify-cliques`): `exists = false`, `60,923,873` nodes (`65.938 s`, **0** invalid cliques across the entire tree).
   - $T = 29$ (`need0 = 15`): `exists = false`, `61,085,390` nodes (`57.610 s` in `--order 0`; `73,495,230` nodes / `84.755 s` in `--order 1` with `--verify-cliques`).
   - **$T = 28$ (`need0 = 14`, Primary `sl_n10_certify --T 28 --threads 6 --order 0`):** Exhaustively searched all `25,315` depth-2 jobs to completion: **`exists_code_of_size_T = false`, `certified_upper_bound = 27`**, **`446,162,397` deterministic nodes**, **`287.566 s` search (`299.280 s` total)**. (Because no solution of size 28 exists, `g_found` is never set and the node count `446,162,397` is strictly thread-count invariant.)
   - **$T = 28$ (`need0 = 14`, Secondary Pure Tomita MCS run without dyadic subcube pruning, depth-1 split, 4 threads):** Independently confirmed **`exists = false`, `certified_upper_bound = 27`** in **`446,205,887` nodes** (`339.904 s` search, `351.385 s` total).
   - **$T = 28$ (`need0 = 14`, Independent Referee Zero-Shared-Code Re-Certification `referee/binary_n10_exact/referee_mcs_sl_n10.c`, verdict `ACCEPT`):** Independently re-certified $\alpha_{\mathrm{SL}}(H_0) = \alpha_{\mathrm{SL}}(H_1) = 16$ (`5,498,251` zero-symmetry nodes each) and searched all `25,315` depth-2 jobs at $T=28, \text{need}_0=14$ with zero shared code and zero dyadic subcube tables, confirming **`exists_T = false`, `certified_upper_bound = 27`** in **`446,202,729` deterministic nodes** (`235.959 s` search, `247.507 s` total on 8 threads), plus `250/250` random subgraph fuzz controls and $T=29$ runtime clique assertions (`61,085,388` nodes, `0` invalid cliques).

Combined with the verified 27-word codebooks $C_{27}$ and $\overline{C_{27}}$, this establishes **$\alpha_{\mathrm{SL}}(2,10,1) = 27$ (`CERTIFIED`)**.

---

## 4. Reproducibility Commands

All deliverables reside in `new_checks_2026-11-21/swarm_2026-12-03/binary_n10_exact/`:
- `sl_n10_certify.c` — standalone C99 + `pthread` exact certifier & ILS solver (zero external libraries).
- `verify_binary_n10_exact.py` — standalone pure Python 3.12 stdlib verifier & Task-A plain-BnB certifier (`if __name__ == "__main__":`, import time `0.033 s`).
- `result_binary_n10_exact.json` — machine-readable exact results, codebooks, hashes, node counts, and runtimes.
- `REPORT.md` — this technical report.

```bash
# 1. Fast pure-Python 3.12 verification (~4.8 s: all 523,776 DP pairs, FNV-1a hashes,
#    symmetries, pure-Python Task A plain-BnB certification, and witness checks):
python3 new_checks_2026-11-21/swarm_2026-12-03/binary_n10_exact/verify_binary_n10_exact.py

# 2. Pure-Python verification + compile sl_n10_certify.c to /tmp and run C controls + suite (~18 s):
python3 new_checks_2026-11-21/swarm_2026-12-03/binary_n10_exact/verify_binary_n10_exact.py --run-c-controls

# 3. Full end-to-end C99 exact re-certification of T=28 (~5 min on 6 threads):
python3 new_checks_2026-11-21/swarm_2026-12-03/binary_n10_exact/verify_binary_n10_exact.py --workers 6 --run-c-full
```
