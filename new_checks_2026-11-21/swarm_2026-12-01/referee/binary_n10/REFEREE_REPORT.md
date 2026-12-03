# Independent Referee Report — `binary_n10` ($q=2, n=10, t=1$ Separation)

## Executive Verdicts

| Claim | Verdict | Summary of Independent Evidence |
|---|---|---|
| $\alpha_{\mathrm{SL}}(2,10,1) \ge 27$ | **`CERTIFIED`** | Pure `python3` stdlib verification of `gpu_sl_T27.json` (27 unique 10-bit words, $\min d_{\mathrm{SL}} = \min d_L = \min d_H = 3$, 0 `d_SL <= 2` collisions, exactly 3 silent `B_1` collisions; cross-checked against `src/slcodes_lib.py`). |
| $\alpha_{\mathrm{ball}}(2,10,1) \ge 26$ | **`CERTIFIED`** | Pure `python3` stdlib verification of `seed_ball26.json` (26 unique 10-bit words, $\min d_{\mathrm{SL}} = 3$, 0 `B_1` collisions; cross-checked against `src/slcodes_lib.py`). |
| $\alpha_{\mathrm{ball}}(2,10,1) \le 26$ | **`CERTIFIED`** | **Double-independent exact certification**: (1) Referee's independent CPU exact Tomita MCS clique-cover + re-coloring solver (`bbmc_certify_n10.c`, pure C99+pthreads, 2 CPU threads, zero shared code, zero GPU/CuPy, zero precomputed tables) proves `T=27` infeasible in **116.512 s** (`120,143,445` nodes — 2,188× fewer nodes than the GPU search); (2) Author's GPU exhaustive RDS search (`gpu_ball_T27.json`, `262,875,330,447` nodes, `0` pending, 312.92 s) passed full line-by-line code/table audit and exact node-for-node CPU cross-checks at `T=31` and `T=30`. |
| **Strict separation $26 < 27$** | **`CERTIFIED`** | $\alpha_{\mathrm{ball}}(2,10,1) = 26 \;<\; 27 \le \alpha_{\mathrm{SL}}(2,10,1)$. |
| Intermediate CPU UBs (`30`, `29`, `26`) | **`CERTIFIED`** | `UB <= 30` (`T=31`) certified in pure `python3` stdlib (`114,141,999` nodes) + C match-mode + C BBMC+MCS (with runtime clique assertions); `UB <= 29` (`T=30`) node-for-node matched on CPU (`7,169,441,545` nodes, 63.4 s); `UB <= 26` (`T=27`) certified on CPU by BBMC+MCS (116.5 s). |

> [!NOTE]
> **Pure-Python stdlib scope note:** Per `CLAUDE.md`, all graph constructions, codebook checks, symmetry checks, `cap64` checks, and `T=31` (`UB <= 30`) run under plain `python3` stdlib (`verify_binary_n10.py`). The independent CPU exact certification of `T=27` (`UB <= 26`) uses standalone C99 + pthreads (`bbmc_certify_n10.c`, zero third-party dependencies, compiled with `gcc -O3 -pthread`), with its 1,048,576-bit `B_1` adjacency matrix verified bit-for-bit identical to pure Python via 64-bit FNV-1a hash (`47dd53096b0e167e`). Re-running the 120.1M-node BBMC+MCS tree in pure CPython would take ~20–40 minutes (vs. ~21 hours for `check_exhaustive.py`'s 262.9B nodes).

---

## 1. Independent Codebook Verification (`verify_binary_n10.py`)

`referee/binary_n10/verify_binary_n10.py` runs under plain `python3` stdlib, shares zero code with `binary_n10/`, rebuilds $E_1(w)$, $B_1(w)$, and $d_{\mathrm{SL}}(u,v) = \min(\min_j d_L(u, v_{:j}), \min_i d_L(u_{:i}, v))$ directly from first principles, and cross-checks every word and pair against `src/slcodes_lib.py` (`window_ball`, `seqlev`).

### `gpu_sl_T27.json` ($\alpha_{\mathrm{SL}}(2,10,1) \ge 27$)
- **27 unique valid 10-bit binary words** (`13` in $H_0 = 0*$, `14` in $H_1 = 1*$), `351` pairs checked.
- **Exact distances:** $\min d_{\mathrm{SL}} = 3$, $\min d_L = 3$, $\min d_H = 3$; `0` `d_SL <= 2` collisions; `0` mismatches vs. `slcodes_lib.seqlev` and `slcodes_lib.window_ball`.
- **Exact silent fixed-window ball collisions:** **3** pairs have $d_{\mathrm{SL}} = 3$ yet $B_1(u) \cap B_1(v) \neq \emptyset$:
  1. `0000101110` vs. `0100001111` ($d_{\mathrm{SL}} = d_L = d_H = 3$, 1 shared window: `0100010111`)
  2. `0011001000` vs. `1001001001` ($d_{\mathrm{SL}} = d_L = d_H = 3$, 1 shared window: `1001100100`)
  3. `1110011000` vs. `1110101001` ($d_{\mathrm{SL}} = d_L = d_H = 3$, 2 shared windows, e.g. `1110010100`)

### `seed_ball26.json` ($\alpha_{\mathrm{ball}}(2,10,1) \ge 26$)
- **26 unique valid 10-bit binary words** (`14` in $H_0$, `12` in $H_1$), `325` pairs checked.
- **Exact distances:** $\min d_{\mathrm{SL}} = 3$, $\min d_L = 3$, $\min d_H = 3$; **0** `B_1` collisions, **0** `d_SL <= 2` collisions; `0` mismatches vs. `slcodes_lib`.

*(Bonus check: `seed_sl26.json` verified as 26 unique words, $\min d_{\mathrm{SL}} = 3$, 0 `sl` collisions, 5 silent `B_1` collisions.)*

---

## 2. Exhaustive Graph, Symmetry, Table, and Code Audit

### 2.1 Conflict Graphs Across All $\binom{1024}{2} = 523{,}776$ Pairs
- `ball`: **106,137** edges across 1,024 vertices (1,024 distinct windows); all 1,024 read balls match `src/slcodes_lib.window_ball` identically.
- `sl`: **102,523** edges (`sl` $\subset$ `ball`, with **3,614** silent window-only pairs).
- **Exact edge-for-edge equivalence** confirmed across all 523,776 pairs between `verify_binary_n10.py`, `binary_n10/common.py`, and `binary_n10/check_exhaustive.py` for both `ball` and `sl`.
- **Exact C-to-Python equivalence:** Both independent C solvers (`certify_ball_n10.c` and `bbmc_certify_n10.c`) rebuild $B_1(w)$ via bit operations and hash the full $1024 \times 16$ `uint64_t` adjacency matrix to FNV-1a `47dd53096b0e167e`, matching `verify_binary_n10.py` identically.

### 2.2 Symmetry Audit
- **Bit-complement ($i \mapsto i \oplus 1023$):** Verified exhaustively on all edges to be an automorphism of **both** `ball` and `sl`. Since it is an involution swapping $H_0 = \{0, \dots, 511\}$ and $H_1 = \{512, \dots, 1023\}$, any $T$-code $C$ satisfies $\max(|C \cap H_0|, |C \cap H_1|) \ge \lceil T/2 \rceil$, so assuming $|C \cap H_0| \ge \text{need}_0 = \lceil T/2 \rceil$ (14 for $T=27$) is **100% sound**.
- **String reversal:** Verified **not** an automorphism of either `ball` or `sl`.
- **MSB flip ($i \mapsto i \oplus 512$):** Verified **not** a full-graph automorphism (cross-half edges break it), **but** verified to be an exact isomorphism between the induced subgraphs $G[H_0]$ and $G[H_1]$ (`0` differing vertices out of 512 in both `ball` and `sl`). This explains why `tables_ball_n10.json` and `tables_sl_n10.json` have identical `c0 == c1` and identical `rds_nodes`.

### 2.3 Russian-Doll Tables (`half_tables.py`, `rds_subset.py`, `tables_ball_n10.json`)
- Line-by-line audit of `rds_subset.py` and `half_tables.py` found **no off-by-one errors or invalid prunings**.
- Independent recomputation in C (`certify_ball_n10.c --dump-tables`) matched **all 513 entries of `c0`**, **all 513 entries of `c1`**, and **all 8 entries of `cap64 = [4]*8`** in `tables_ball_n10.json` identically (and `cap64` was also verified in pure Python in `verify_binary_n10.py`).
- Independently certified $\alpha(H_0) = \alpha(H_1) = 16$ by both RDS (`certify_ball_n10.c`) and Tomita MCS (`bbmc_certify_n10.c`: `1,717,926` nodes to refute size 17 in each half).

### 2.4 CUDA Kernel & Search Logic Audit (`gpu_search.py` and `check_exhaustive.py`)
- **Soundness:** **0 soundness bugs found.**
  - Bitmask packing (`int_to_words`), `comp` (`(~adj[j]) & full & ~((1<<(j+1))-1)`), `__ffsll(...) - 1`, `1ull << b`, `__popcll`, and array bounds (`c0[0..511]`, `c1[0..512]` with `c1[512]=0`, `cap64[0..7]`) are all exact and in-bounds.
  - Phase-1 bounds `r0 = min(s0 + c0[j], cap0)` and `ub1 = min_k (sum_{b<k} min(|P_b|, cap64[b]) + c1[64k])` are valid upper bounds; `s1 == 0` is invariant whenever `w < HW` because vertices are chosen in strictly increasing order.
  - Stack depth invariant: `s0 + s1 = s0_r + s1_r + d`, so `d <= T <= 31 < MAXD = 40` for all runs (`T in {27, 29, 30, 31}`).
  - Work-pool management: `atomicAdd(next, 1)` cannot overflow `int32` (`<= 432,768`), unconsumed roots `rP[consumed:]` are pushed back losslessly, `cnt < budget` is checked only after inner-loop termination (so all unexplored skip-siblings reside on `ms[0..d-1]` and are copied back to host pool), and CuPy default-stream synchronization prevents host/device races.
- **Two non-soundness findings discovered during audit:**
  1. **Missing `s0 < need0` guard in Phase 2 (performance bug, strictly sound):** Neither `gpu_search.py` (lines 91–109) nor `check_exhaustive.py` (lines 256–268) checks `if (s0 < need0) break;` upon entering Phase 2 (`w >= HW`). When all $H_0$ candidates vanish with `s0 < need0` (e.g., `s0 = 13` for `need0 = 14`), Phase 2 still searches $H_1$ for `need1 = T - s0`. This explores a strict superset of the required search space (never losing solutions), and explains why `gpu_sl_T27.json` returned a valid 27-code with `(h0_count = 13, h1_count = 14)` despite `need0 = 14`.
  2. **Scope limits (inactive for $16 < T \le 39$):** Solution termination (`s1 >= need1`) is checked only in Phase 2 (requires $T > \alpha(H_0) = 16$), and fixed `MAXD = PL = 40` requires $T \le 39$. Both hold for all $n=10$ runs.

---

## 3. Independent CPU Certification Results

All CPU runs respected the $\le 2$ CPU worker cap.

### 3.1 Exact Node-for-Node Cross-Check of `gpu_search.py` (`certify_ball_n10.c --mode match`)

| Target $T$ | $\text{need}_0$ | `gpu_ball_T*.json` nodes | `check_exhaustive.py` nodes | Referee C `match` nodes | Match? | Referee CPU time (2 threads) |
|---:|---:|---:|---:|---:|:---:|---:|
| 31 (`UB <= 30`) | 16 | `114,141,999` | `114,141,999` | **`114,141,999`** | Exact | 14.79 s (search 1.18 s) |
| 30 (`UB <= 29`) | 15 | `7,169,441,545` | — | **`7,169,441,545`** | Exact | 63.39 s (search 53.23 s) |

### 3.2 Independent CPU Certification of `T = 27` ($\alpha_{\mathrm{ball}}(2,10,1) \le 26$) via Tomita MCS (`bbmc_certify_n10.c`)

To avoid trusting either GPU/CuPy or lexicographic RDS tables, we implemented a completely independent exact solver (`bbmc_certify_n10.c`) using **Tomita MCS bitset clique-cover branching with single-swap re-coloring** (every prune is justified purely by an explicit partition of the conflict graph $G$ into cliques, plus bit-complement symmetry and self-certified $\alpha(H_0) = \alpha(H_1) = 16$):

1. **Positive controls & runtime clique assertions (`--test-controls`, `--verify-cliques`):**
   - **200/200 random induced subgraphs** (24–30 vertices) matched unpruned brute-force DFS with **0 disagreements** and runtime clique-validity assertions enabled (`verify_cliques_assertions = true`).
   - **Hidden `seed_ball26` control** inside a 250-vertex induced subgraph of the real $n=10$ `ball` graph: found a verified 26-code in `415` nodes and rejected `T=27` in `579` nodes.
   - **`T=31` with runtime clique assertions:** proved infeasible in `5,391,192` nodes (`17.63 s`) with **0** invalid cliques across the entire tree.
2. **Main certification (`--T 27 --threads 2`, saved in `cert_cpu_bbmc_ball_T27.json`):**
   - Certified $\alpha(H_0) = 16$ (`1,717,926` nodes to refute 17) and $\alpha(H_1) = 16$ (`1,717,926` nodes to refute 17) in `4.024 s`.
   - Exhaustively searched all `253` root jobs at `T = 27, need0 = 14`: **`exists_code_of_size_T = false`, `complete = true`, `certified_upper_bound = 26`**.
   - **Total nodes:** `120,143,445` (**2,188× fewer nodes** than `gpu_ball_T27.json`'s `262,875,330,447`).
   - **Wall time:** **116.512 s** (`112.479 s` search) on 2 CPU threads.

---

## 4. Referee Artifacts Written (`referee/binary_n10/`)

- `verify_binary_n10.py` — standalone pure-Python 3 stdlib verifier (codebooks, 523,776-pair conflict graphs, symmetries, `cap64`, `slcodes_lib` cross-check).
- `verify_binary_n10_output.json` — saved output of `verify_binary_n10.py`.
- `certify_ball_n10.c` — standalone C99+pthreads exact RDS solver for table verification (`--dump-tables`) and node-for-node `gpu_search.py` CPU cross-checks (`--mode match`). Compile: `gcc -O3 -march=native -pthread certify_ball_n10.c -o certify_ball_n10`.
- `bbmc_certify_n10.c` — standalone C99+pthreads exact Tomita MCS clique-cover certifier (`--test-controls`, `--verify-cliques`, `--T 27 --threads 2`). Compile: `gcc -O3 -march=native -pthread bbmc_certify_n10.c -o bbmc_certify_n10`.
- `ref_tables_ball_n10.json` — independently recomputed `c0`, `c1`, `cap64` tables (exact match with `tables_ball_n10.json`).
- `cert_cpu_match_ball_T30.json` — CPU node-for-node cross-check of `T=30` (`7,169,441,545` nodes).
- `bbmc_controls_output.json` — fuzzing & hidden-codebook positive control output.
- `cert_cpu_bbmc_ball_T27.json` — independent CPU exact certificate for $\alpha_{\mathrm{ball}}(2,10,1) \le 26$.
- `result_referee_binary_n10.json` — consolidated machine-readable referee verdict and metrics.
- `REFEREE_REPORT.md` — this report.
