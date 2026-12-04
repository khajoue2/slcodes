# Independent Adversarial Referee Report — `binary_n10_exact` ($A_{\mathrm{CF}}(2,10,1)=8$ and $\alpha_{\mathrm{SL}}(2,10,1)=27$)

## Overall Verdict: **`ACCEPT`**
*(All mathematical arguments, exact C99/Python certifications, FNV-1a conflict-graph hashes, codebooks, rigidity claims, and JSON checkpoint values in `result_binary_n10_exact.json` are **100% sound and independently re-certified from scratch**. Below we also document **one minor prose-only typo** in `REPORT.md` line 53 and **one classical literature baseline citation** for manuscript integration.)*

---

## Executive Summary of Independent Re-Certification

| Claim | Author Result | Independent Referee Verification | Verdict |
|---|---:|---|---|
| **$A_{\mathrm{CF}}(2,10,1)$** ($d_L \ge 5$) | **`8`** (`CERTIFIED`) | Double-certified with **zero symmetries**: pure Python 3.12 (`40,394` MCS nodes, `0.863 s`) and independent C99 (`40,394` nodes, `0.0451 s`). Matches published classical $E_2(10,5)=8$ (Flack & Houghten 2008). | **`CERTIFIED` (`ACCEPT`)** |
| **$\alpha_{\mathrm{ball}}(2,10,1)$** ($\mathcal{B}_1$-disjoint) | **`26`** (`CERTIFIED`) | 26-word witness verified (`0` $\mathcal{B}_1$ collisions, `0` full-read collisions, $\min d_{\mathrm{SL}} = \min d_L = \min d_H = 3$); $3.25\times$ gain over $A_{\mathrm{CF}}=8$. | **`CERTIFIED` (`ACCEPT`)** |
| **$\alpha_{\mathrm{SL}}(2,10,1) \ge 27$** ($d_{\mathrm{SL}} \ge 3$) | **`27`** | Both $C_{27}$ and $\overline{C_{27}}$ verified in pure Python 3.12 (`27` unique words, $\min d_{\mathrm{SL}} = \min d_L = \min d_H = 3$, `0` full-read collisions, **exact `3` silent $\mathcal{B}_1$ colliding pairs**). | **`CERTIFIED` (`ACCEPT`)** |
| **$\alpha_{\mathrm{SL}}(2,10,1) \le 27$** (`exists_28 = false`) | **`27`** (`446,162,397` nodes, `287.566 s` on 6 threads) | Independently re-certified by `referee_mcs_sl_n10.c` (**zero shared code, zero dyadic subcube tables**, 8 threads): **`exists_28 = false`**, **`446,202,729` deterministic nodes**, **`235.959 s` search (`247.507 s` total)**. | **`CERTIFIED` (`ACCEPT`)** |
| **Rigidity of $C_{27}$ in $G_{\mathrm{SL}}(2,10,1)$** | `0` `(1,1)`- & `0` `(2,2)`-swaps | Confirmed **`0` `(1,1)`-swap**, **`0` `(2,2)`-swap**, **and `0` `(3,3)`-swap neighbors** across all $\binom{27}{3} = 2{,}925$ triples! | **`VERIFIED` (`ACCEPT`)** |
| **Small-$n$ & constrained controls** | $A_{\mathrm{CF}}(2,6..9,1) = 2,2,4,5$; $\alpha_{\mathrm{SL}}(2,6..9,1) = 4,6,10,16$ | All certified independently in **both** pure Python 3.12 (including $n=9 \to 16$ in `119,173` nodes / `4.94 s`) and C99 (`5,498,251` zero-symmetry nodes), plus $n=1..5$, $t=0,2$, and $h \le 1,2,3$ at $n=10$. | **`CERTIFIED` (`ACCEPT`)** |

---

## 1. Line-by-Line Mathematical & C99 Audit of `sl_n10_certify.c`

1. **Exact DP & Symmetry of `lev_and_sl_bits` (`lines 52–75`) and `build_graphs_n` (`lines 93–145`):**
   - `lev_and_sl_bits` unpacks $n$-bit integers MSB-first (`(u >> (n - 1 - i)) & 1`) into `a[0..n-1]`, computes the exact $(n+1)\times(n+1)$ Wagner–Fischer table `dp[i][j] = d_L(a[:i], b[:j])`, sets `*d_lev = dp[n][n]`, and minimizes over **both** the entire last row `dp[n][0..n]` ($\min_{0 \le j \le n} d_L(u, v[:j])$) **and** the entire last column `dp[0..n][n]` ($\min_{0 \le i \le n} d_L(u[:i], v)$).
   - Because $d_L$ is symmetric, swapping $(u,v) \leftrightarrow (v,u)$ transposes `dp` and swaps the last row with the last column; hence `*d_sl` is **identically symmetric** (`d_SL(u,v) == d_SL(v,u)`) and matches `project_files/slcodes.tex` (eq. on line 304), `src/slcodes_lib.py:seqlev`, and `project_files/slcode.py:seqlev` with **zero discrepancies across all 523,776 unordered (1,048,576 ordered) pairs**.
   - Bit-level `B_1` construction (`lines 111–145`) handles 0-edit, 1-substitution, 1-deletion + 1 right-context bit, and 1-insertion + length-$n$ truncation (noting insertion after bit 0 truncates back to `u`), matching `src/slcodes_lib.py:window_ball` across all 1,024 words (`FNV-1a = 47dd53096b0e167e`).

2. **Undefined Behavior (UB), Bitmask Shifts, & Thread Determinism Audit:**
   - All 64-bit bitset accesses (`set_bit`, `get_bit`, `1ULL << (idx & 63)`, `1ULL << b` where `b = __builtin_ctzll(m)` on non-zero `uint64_t m`) have shift counts strictly in `0..63`. Zero `1ULL << 64` or `__builtin_ctzll(0)` hazards exist anywhere.
   - Clamping `limit` to `32` (`Q[32][W]`) in `gbbmc_dfs`, `color_half_mcs`, `half_cc_ub`, and `full_cc_mcs_lt` is sound for arbitrary `T` (and never even reached at $T = 28$, where `need0 = 14` and `T - s0 <= 26 < 32`).
   - During multi-threaded `pthread` execution (`wfn`, `lines 1187–1215`), all graph and subcube arrays are strictly read-only, jobs are claimed via `__atomic_fetch_add(..., __ATOMIC_SEQ_CST)`, and for any infeasible target ($T \ge 28$) `g_found` remains `0` throughout, making total node counts **100% deterministic and thread-count invariant**.

3. **Soundness of the $S_2$ Half-Space Split (`T = 28 -> need0 = 14`), Dyadic Tree Bounds, & MCS Pruning:**
   - **Verified $S_2$ Involution:** Bit-complement $\phi(x) = x \oplus \mathtt{0x3ff}$ is verified across all $1024 \times 1024$ pairs to be an exact graph automorphism of $G_{\mathrm{SL}}(2,10,1)$ swapping $H_0 = \{0,\dots,511\}$ and $H_1 = \{512,\dots,1023\}$ (while string reversal is verified `false` and never used). For any independent set $C$ with $|C| = 28$, $|C \cap H_0| + |C \cap H_1| = 28 \implies \max(|C \cap H_0|, |\phi(C) \cap H_0|) \ge 14$. Searching all independent sets with $|C \cap H_0| \ge 14$ and $|C| \ge 28$ (with **no** tie-breaking on the $|C \cap H_0| = 14$ boundary and **no** further symmetry quotienting) cannot drop any valid configuration.
   - **Monotonicity & Soundness of Dyadic Subcube Bounds (`lines 478–606, 1113, 1130–1147`):** Each `alpha16_orig[blk][m]` is computed by exact subset DP over $m \in \{0,\dots,2^{16}-1\}$, `cap32/64/128/256` and $\alpha(H_0)=\alpha(H_1)=16$ are certified from scratch via zero-symmetry MCS (`solve_generic_mis`), and for any completion $S_0 \sqcup A_0 \subseteq H_0$, every block $B$ satisfies $|A_0 \cap B| \le \min(\alpha(G[P_{\text{orig}}\cap B]),\, \alpha(G[B]) - |S_0 \cap B|)$. Crucially, `dyadic_ub_h0(P_orig, hc_in, s0)` is **monotone non-decreasing** in the bitset `P_orig`, so the early `return 0` inside the reverse branching loop (`line 1113`) is mathematically valid (if the current `P_orig` has `dyadic_ub_h0 < min_take0`, every subsequent iteration removes further bits from `P_orig` and also satisfies `< min_take0`). Saturated block masking (`lines 1131–1146`) clears `Pnext` and `Pnext_orig` in lockstep only inside $H_0$ (`w < 8`) when $|S_0 \cap B| = \alpha(G[B])$.
   - **Tomita MCS Clique-Cover + Single-Swap Recoloring (`lines 630–962`):** Every clique $Q_c$ maintains pairwise adjacency in $G_{\mathrm{SL}}$; partitioning a candidate set $U$ into $k$ cliques proves $\alpha(G[U]) \le k$ with zero metric assumptions.

---

## 2. Independent From-Scratch Verification & Re-Certification

### 2.1 Pure-Python 3.12 Verifier (`referee_verify_binary_n10.py`)
- **Import safety:** `0.0337 s` (`< 2 s` requirement), zero third-party packages.
- **523,776-pair raw DP & library parity (`n=10`):** Rebuilt `G_CF`, `G_ball`, and `G_SL` from textbook $(n+1)\times(n+1)$ Wagner–Fischer DP and explicit edit balls:
  - `0` asymmetry errors (`d_L(u,v) == d_L(v,u)`, `d_SL(u,v) == d_SL(v,u)` across all pairs);
  - `0` mismatches against `src/slcodes_lib.py` (`lev`, `seqlev`, `window_ball`) and `project_files/slcode.py` (`seqlev`);
  - `0` mismatches on Theorem 2 (`v in B_2(u) <=> d_SL(u,v) <= 2`);
  - Exact edge hierarchy `102,523 < 106,137 < 327,469` and exact 64-bit FNV-1a parity (`0707d922cd33f32b`, `47dd53096b0e167e`, `d3bbd9dbc8b8c78a`).
- **Pure-Python exact MIS certifications:** Certified $A_{\mathrm{CF}}(2,n,1) = 1,1,1,1,2,2,2,4,5,8$ for $n = 1..10$, constrained $A_{\mathrm{CF}}(2,10,1 \mid h \le 1,2,3) = 1,3,5$, and $\alpha_{\mathrm{SL}}(2,n,1) = 1,1,2,2,3,4,6,10,16$ for $n = 1..9$ (certifying $n=9 \to 16$ in pure Python via verified $S_2$ half-split MCS in `119,173` nodes / `4.94 s`).
- **Codebook & extended rigidity checks:** Verified all codebooks and proved $C_{27}$ has **`0` `(1,1)`-swap**, **`0` `(2,2)`-swap**, **and `0` `(3,3)`-swap neighbors** in $G_{\mathrm{SL}}(2,10,1)$ (removing any 3 of the 27 words leaves at most `8` compatible candidates in $\{0,1\}^{10}$, whose unique size-3 independent set is the removed triple itself).

### 2.2 Independent C99 Pure-MCS Re-Certification (`referee_mcs_sl_n10.c`)
To eliminate any shared algorithmic complexity with `sl_n10_certify.c`'s dyadic subcube data structures (`alpha16_orig`, `H0Counts`, dual `P`/`P_orig` bitsets, saturated subcube masking), we wrote a completely independent C99 solver (`referee_mcs_sl_n10.c`) using **only** textbook DP graph construction, verified $S_2$ bit-complement half-split, self-certified $\alpha(H_0)=\alpha(H_1)=16$, and a single unified Tomita MCS clique-cover + single-swap recoloring routine:
1. **Controls (`--controls`):** Compiled cleanly under `/usr/bin/gcc -std=c99 -Wall -Wextra -Werror -O3 -mpopcnt -march=native -pthread` (`0` warnings); passed `250 / 250` random induced subgraph fuzz tests against brute-force with runtime clique assertions active; recovered a planted 27-word code inside a 280-vertex subgraph (`434` nodes) and rejected size 28 (`2,503` nodes).
2. **`T = 29` with runtime clique assertions (`--T 29 --threads 8 --assert-cliques`):** Certified `exists_29 = false` in **`61,085,388` nodes** (`38.244 s`) with **`0` invalid cliques** across every node.
3. **`T = 28` full re-certification (`--T 28 --threads 8`):**
   - Certified $\alpha_{\mathrm{SL}}(H_0) = 16$ (`5,498,251` zero-symmetry nodes) and $\alpha_{\mathrm{SL}}(H_1) = 16$ (`5,498,251` zero-symmetry nodes) in `11.481 s`.
   - Exhaustively searched all **`25,315`** depth-2 jobs at `T = 28, need0 = 14`: **`exists_T = false`, `certified_upper_bound = 27`**, **`total_nodes = 446,202,729`**, **`235.959 s` search (`247.507 s` total)**.
   - Temporary `/tmp/` binary deleted upon completion (`tmp_clean = true`).

---

## 3. Discrepancies, Edge Cases, & Literature Audit Notes

1. **Minor Prose-Only Discrepancy in `REPORT.md` Line 53 (`min d_SL = 5` vs. true `min d_SL = 3`):**
   - `REPORT.md` line 53 writes: *`Optimal 8-word d_L >= 5 codebook on {0,1}^10 (min d_L = 5, min d_SL = 5, min d_H = 5, 0 B_1 collisions)`*.
   - **Finding:** While $\min d_L = 5$, $\min d_H = 5$, and `0` $\mathcal{B}_1$ collisions hold (so the 8-word codebook is **100% valid and optimal** for $A_{\mathrm{CF}}(2,10,1)$), its true minimum sequence-Levenshtein distance is **`min d_SL = 3`**, **not `5`**. Specifically, for $u = \mathtt{0011111111}$ and $v = \mathtt{1111111000}$ in that codebook, $d_L(u, v) = 5$, whereas free right-end prefix truncation gives $d_L(u, v[:8]) = d_L(\mathtt{0011111111}, \mathtt{11111110}) = 3$ (2 leading deletions + 1 substitution) and $d_L(u, v[:7]) = 3$ (3 deletions), so $d_{\mathrm{SL}}(u, v) = 3$.
   - **Impact:** None on any theorem, bound, or `result_binary_n10_exact.json` (which does not contain this prose typo). Do not copy `min d_SL = 5` into `slcodes.tex`.

2. **Literature Baseline Check for Task A ($A_{\mathrm{CF}}(2, n, 1) \equiv E_2(n, 5)$):**
   - By definition, $A_{\mathrm{CF}}(2, n, 1)$ is the maximum size of a binary code in $\{0,1\}^n$ with Levenshtein distance $d_L \ge 5$, denoted $E_2(n, 5)$ in the classical edit-metric literature.
   - Checking Sheridan Houghten's *Optimal Binary Edit-Metric Codes* table (Brock University; R. Flack and S. Houghten, *"Generation of Good Edit Codes from Classical Hamming Distance Codes,"* *Congressus Numerantium* 190:97–108, 2008) confirms $E_2(n, 5) = 1, 1, 1, 1, 2, 2, 2, 4, 5, 8$ for $n = 1..10$.
   - **Recommendation for `slcodes.tex`:** Cite Flack & Houghten (2008) / Houghten's $E_2(n, 5)$ table as an external benchmark cross-check when filling in $A_{\mathrm{CF}}(2,10,1) = 8$ in Table 3, while highlighting that $\alpha_{\mathrm{ball}}(2,10,1) = 26$, $\alpha_{\mathrm{SL}}(2,10,1) = 27$, and the complete certified three-tier separation $8 < 26 < 27$ (resolving Open Problem (i) for binary $n=10, t=1$) are new.

3. **Inactive CLI Boundary Case (`--T 1` or `--T 2`) in `sl_n10_certify.c` (`lines 1768–1825`):**
   - `sl_n10_certify.c` expands the root to `s0 = 2` in $H_0$ before spawning worker threads without testing Case A (`stop in H_0`) at `s0 = 0, 1`. Because $\text{need}_0 = \lceil T/2 \rceil \ge 2$ for **all $T \ge 3$**, every valid $T$-word code (up to $S_2$) has $|C \cap H_0| \ge 2$, so `sl_n10_certify.c` is **100% exact for all $T \ge 3$** (including $T = 27..30$). Only manual CLI invocations with `--T 1` or `--T 2` could miss a code with $|C \cap H_0| = 1$ (`referee_mcs_sl_n10.c` handles `s0 = 0, 1` explicitly).
