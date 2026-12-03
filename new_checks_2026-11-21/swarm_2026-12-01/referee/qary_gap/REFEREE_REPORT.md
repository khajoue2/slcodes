# Independent Referee Report — `qary_gap` Workstream

**Target reviewed:** `new_checks_2026-11-21/swarm_2026-12-01/qary_gap/REPORT.md` (and backing scripts/JSONs in `qary_gap/`)
**Referee directory:** `new_checks_2026-11-21/swarm_2026-12-01/referee/qary_gap/`
**Date:** 2026-12-02
**Overall Verdict:** **ACCEPT WITH MINOR REVISIONS AND LITERATURE ATTRIBUTION**

All computational numbers, optimal codes, best-found lower bounds, exact rational LP certificates, Tenengolts/D-VT baselines, sum-class optima, chromatic numbers, and algebraic proofs (Lemmas A–B, Proposition C) in `qary_gap/REPORT.md` were independently re-derived and re-certified from first principles in pure Python 3.12 stdlib (zero imports from `qary_gap/`). **Zero numerical errors were found** in any table entry or JSON checkpoint.

However, the audit identified:
1. **Six mandatory literature attributions** (including **Nozaki 2020**, which already closes `REPORT.md` §4's Tenengolts coset-cardinality open item — with a subtle index-shift reconciliation for even $n$);
2. **Five precision/wording caveats** (most notably $\omega(G_3(2)) = 6 > 5 = (q-1)n+1$, the missing $q \ge 2$ hypothesis in Proposition C, and non-uniqueness of perfection for optimal `(4,4)` codes);
3. **One new referee strengthening:** $\chi(G_3(5)) \ge 12$ (tightening `REPORT.md`'s undecided $11 \le \chi \le 15$ to $12 \le \chi \le 15$);
4. **Independent closure of `(4,4)=24` (and `(3,4)=11`, `(3,5)=24`) via an LP-free symmetry-reduced BnB** (`certify_exact_sym_bnb.py` → `out_exact_sym_bnb.json`), closing the 240 s timeout of the KK-weight run in `out_exact.json`; and
5. **Audit notes on post-report scripts** (`explore_f1_exh.py` bug on line 21; exact scope of the `runs=2` relaxation in `explore_fam_exh.py` / `f1_exh_n7_10.out`).

---

## 1. Referee Verification Stack & Evidence Artifacts

All certifying runs use pure Python 3.12 stdlib (`referee_qgap.py`, `certify_exact_sym_bnb.py`); SciPy/HiGHS (`search_highs.py`) was used strictly for non-certifying floating-point corroboration and search.

| Referee Artifact | Method (Independent from `qary_gap/`) | Scope & Key Result |
|---|---|---|
| `out_lemmas.json` | Pairwise definition + LCS cross-check + exact max-clique + exhaustive DSATUR + explicit Prop. C constructions ($q=2..41$) | Verified Lemma A (51 cases), graph equivalences & $S_q \times \langle\mathrm{rev}\rangle$ automorphisms (17 cases), Lemma B (45 cases + $q=2$ boundary failure), Prop. C ($q=2..41$); caught $\omega(G_3(2))=6>5$ and Prop. C $q=1$ failure |
| `out_baselines.json` | Direct enumeration of Tenengolts & D-VT syndromes from paper definitions | 100% match with `REPORT.md` (16 $(q,n)$ pairs) and existing repo checkpoints (`result_levenshtein_extensions.json`, `result_asymptotics.json`, `result_optima.json`); revealed $T_{0,0} < \mathrm{maxT}$ for even $n$ |
| `out_codebooks.json` | 3-way conflict test (disjoint $D_1$, naive pairwise, LCS) + maximality check | 100% match on all 4 `ls_code_*.json` LBs (all valid & maximal), all 12×2 optimal codes in `result_qary_gap*.json`, and all JSON-to-REPORT fields |
| `out_lp.json` + `lp_certificates.json` | Fraction-free integer (Bareiss/Edmonds) simplex on insertion-ball orbit LP + unreduced / no-reversal cross-checks | 100% exact rational match on all 13 reported $\nu^*$ values (plus $q=2, n=3..6$) |
| `out_lpverify.json` | Standalone symmetry-free verification of saved `lp_certificates.json` (no simplex) | Primal & dual feasibility and strong duality `primal == dual` verified for all 17 cases in 0.1 s |
| `out_exact.json` | Hyperedge-packing BnB branching on deleted words $y \in \Sigma_q^{n-1}$ with verified LP-dual weights; plus LP-free KK weights $w(y)=1/r(y)$ | Independently certified all 12 full optima (incl. `(3,4)=11` in 129 nodes, `(4,4)=24` in 240 nodes / 0.0 s, `(3,5)=24` in 0.2 s) and all 5 sum-class $\alpha(A_a)$ tuples. KK-weight run certified `(3,4)` (4,051 nodes) but timed out on `(4,4)` at 240 s |
| `out_exact_sym_bnb.json` *(new)* | **LP-free** pure-stdlib vertex BnB with programmatically verified $S_q \times \langle\mathrm{rev}\rangle$ root orbit breaking + ascending-degree clique-cover bound (`certify_exact_sym_bnb.py`) | **Closed the LP-free `(4,4)` gap:** certified `(3,4)=11` (56 UB nodes, 0.003 s), **`(4,4)=24`** (715,729 UB nodes, 7.08 s), and `(3,5)=24` (927,453 UB nodes, 9.20 s) with zero LP weights |
| `out_chromatic.json` + `found_colourings.json` | Exhaustive exact-cover search for partitions into perfect codes + independent DSATUR | Independently certified all 5 chromatic numbers in Table 2 (`(3,2):6`, `(3,3):7`, `(3,4):10`, `(4,2):7`, `(4,3):11`); enumerated all perfect codes for $(q,n)$ up to `(4,3)` |
| `out_chi35.json` | Doubly-verified exact-cover enumeration of ALL perfect codes in $\Sigma_3^5$ (MRV + naive static order) | **New referee result:** $\Sigma_3^5$ has **exactly 2** perfect codes (both size 21, zero constant words), so no 11-partition exists → **`chi(G_3(5)) >= 12`** (1.2 s) |
| `out_search_lp_float.json` | HiGHS float LP on full unreduced hypergraph (search/corroboration only) | Agrees with all 13 exact rational $\nu^*$ values to $\le 1.22 \times 10^{-12}$ |
| `out_search_milp.json` | HiGHS MILP (search/corroboration only) | Corroborates exact `(3,3)=5`, `(3,4)=11`, `(3,5)=24`, `(4,3)=8`, `(4,4)=24`, and `(3,5)` sum-class `[19,19,19]` at root node (`nodes=1`, $\le 0.4$ s). At 170 s timeout: `(3,6)` LB=56, uncertified float dual bound `61.0`; `(4,5)` LB=63, dual bound `69.0` |
| `out_tighten_q3_n6_t62.json`, `out_tighten_q4_n5_t69.json` | Pure-stdlib LP-weighted packing BnB targeting $A_3(6) \ge 62$ and $A_4(5) \ge 69$ | Both timed out at 150 s (~286M / ~302M nodes): **undecided** (certified UBs remain 62 and 69) |

---

## 2. Claim-by-Claim Audit Table

| # | Claim in `REPORT.md` | Author Status | Referee Status | Verdict | Evidence & Notes |
|---|---|---|---|---|---|
| 1 | **Exact $q=2$ sanity optima** $A_2(3..7) = 2,4,6,10,16$ | `CERTIFIED` | Independently certified (LP-weighted packing BnB) | **Accept-with-Attribution** | `out_exact.json`, `out_codebooks.json`. Prior work: Sloane (2002), Butenko et al. (2009). |
| 2 | **Exact $q \ge 3$ optima** $A_3(2..5) = 3,5,11,24$; $A_4(2..4) = 4,8,24$ | `CERTIFIED` *(note: author flagged single-order BnB at `(4,4)`)* | **Triple-certified** in pure stdlib (author BnB + referee LP-packing BnB + referee LP-free sym-BnB) + HiGHS MILP | **Accept** *(genuinely new)* | `out_exact.json`, `out_exact_sym_bnb.json`, `out_search_milp.json`. Resolves Kulkarni & Kiyavash (2013, p. 5127) open question for small $n$. |
| 3 | **Best-found LBs** $A_3(6) \ge 56$, $A_3(7) \ge 132$, $A_4(5) \ge 64$, $A_4(6) \ge 202$ | `BEST-FOUND` | Independently verified valid & maximal by 3 conflict tests | **Accept** *(genuinely new)* | `out_codebooks.json`. |
| 4 | **Exact rational LP bounds $\nu^*$** and $\lfloor\nu^*\rfloor$ for $(3,2..7)$, $(4,2..6)$, $(2,7..8)$ (incl. `174/7`, `18048/287`, `15029450980671/97849382272`, `2852/41`, `597394/2575`) | `CERTIFIED` | Independently re-solved (integer simplex) + symmetry-free certificate check + unreduced HiGHS check | **Accept-with-Attribution** *(exact rationals & dual certs are sharper)* | `out_lp.json`, `out_lpverify.json`, `out_search_lp_float.json`. Floating-point $\lfloor\nu^*\rfloor$ values already in Kulkarni & Kiyavash (2013, Table I, p. 5126); orbit LP reduction theorem in Fazeli, Vardy & Yaakobi (2015, Thm. 7 & Cor. 8). |
| 5 | **Tenengolts `maxT` & D-VT `maxDVT` tables** ($q=3, n\le 10$; $q=4, n\le 8$), `maxT/avg` trend, and `A > maxT` strict gaps (`1.135x`–`1.50x`) | `VERIFIED` | Independently enumerated & cross-checked against repo checkpoints | **Accept-with-Attribution** *(fix minor prose rounding `1.13` → `1.135`)* | `out_baselines.json`. `maxT` for $q=3$ ($n\le 8$), $q=4$ ($n\le 6$) already in Kulkarni & Kiyavash (2013, Table I); `A > maxT` ratios are new. Line 47 writes `1.13` vs. Table 1's `>= 1.135` (`202/178 = 1.13483`). |
| 6 | **Graph equivalences & automorphisms** (insertion graph = deletion graph; $S_q$ & reversal are automorphisms of $G_q(n)$ for plain deletion channel) | `VERIFIED` | Independently verified on 17 $(q,n)$ cases (plus LCS $\ge n-1$ check) | **Accept** | `out_lemmas.json`, `out_exact_sym_bnb.json`. Author rightly warns this applies ONLY to plain $G_q(n)$, NOT to $B_t$/$d_{\mathrm{SL}}$. |
| 7 | **Optimal code structure** (skew toward few-run words; `(3,5)` histogram `3,6,3,6,6`; "`(4,4)` optimum is a perfect code") | Observed from optimal codes | Confirmed for author's exhibited codes, **but non-unique**: referee's optimal `(4,4)` code covers only 60/64 | **Revise** *(wording)* | `out_codebooks.json`, `out_exact.json` (lines 320–345: runs `(4,12,0,8)`, covers 60/64). Change to "an optimal `(4,4)` code is perfect (non-perfect size-24 codes also exist)." |
| 8 | **Lemma A** ($|I_1(y)| = (q-1)n+1$, clique bound on partitions, equality iff every class is perfect) | `PROVED` | Proof verified + checked on 51 $(q,n)$ cases; **caveat:** $I_1(y)$ is NOT always a maximum clique ($\omega(G_3(2))=6>5$) | **Accept-with-Attribution** *(clarify natural vs. max clique)* | `out_lemmas.json`. Classical insertion-ball size (Levenshtein 1966/2001); binary coloring precursor $\chi(L_{1,n})=\omega(L_{1,n})=n+1$ in Cullina, Kulkarni & Kiyavash (2012, Lemma 1 & Thm. 1). Fix line 98 / `qgap_color.py` "maximum clique" wording for `(3,2)`. |
| 9 | **Lemma B** (sum-class barrier: for $q\ge 3, n\ge 2$, every partition of $A_a$ into single-deletion codes has $\ge n$ classes; hence any $(\sum x_i \bmod q, g(x))$ syndrome has $\ge qn$ classes) | `PROVED` | Proof verified + formula & witnesses checked for $q=3..7$; boundary $q=2$ verified to fail for even $n$ | **Accept** *(genuinely new; link to Nguyen et al. 2024)* | `out_lemmas.json`. Pair with Nguyen, Cai & Siegel (2024, Lemma 2, p. 6993) to explain why *both* Tenengolts and D-VT are trapped at $\ge qn$ classes, and note Nguyen et al.'s p. 6991 redundancy-gap slip. |
| 10 | **Individual codes inside a sum class $A_a$** can beat `maxT`: $\alpha(A_a)$ at `(3,3)`, `(3,4)`, `(3,5)=[19,19,19]`, `(4,3)`, `(4,4)=[20,16,18,16]` + asymptotic heuristic $\approx q^n/((q-1)n)$ | `CERTIFIED` (exact values) / heuristic | All 5 exact tuples independently certified; heuristic algebra verified sound | **Accept** *(genuinely new)* | `out_exact.json`, `out_search_milp.json`. |
| 11 | **Proposition C** ($n=2$: $\chi(G_q(2)) = 2q$ for odd $q$, $2q-1$ for even $q$) | `PROVED` | Proof verified + explicit constructions verified for $q=2..41$ + exact DSATUR for $q=2..6$; **fails at $q=1$** ($\chi=1 \ne 2$) | **Revise** *(add $q \ge 2$ hypothesis)* | `out_lemmas.json`. Add explicit `q >= 2` to statement. Note $\chi > \omega$ holds for odd $q \ge 5$ (at $q=3$, $\chi=\omega=6>5$). |
| 12 | **Chromatic number table** (`(3,2):6`, `(3,3):7`, `(3,4):10`, `(4,2):7`, `(4,3):11`) + existence/non-existence of perfect-code partitions | `CERTIFIED` | Doubly verified by exact-cover perfect-partition enumeration AND independent DSATUR | **Accept** *(genuinely new; contrast with Cullina et al. 2012)* | `out_chromatic.json`. Demonstrates $\chi(G_q(n)) > \omega(G_q(n))$ at $(5,2), (3,4), (4,3)$ and $\chi(G_q(n)) < qn$ at $(3,3), (3,4), (4,2), (4,3)$. |
| 13 | **`chi(G_3(5))` bounds** (`11 <= chi <= 15`, undecided) | Undecided | **Strictly tightened by referee to `12 <= chi(G_3(5)) <= 15`** | **Revise** *(incorporate referee's `>= 12` proof)* | `out_chi35.json`. Two independent exact-cover enumerators find only 2 perfect codes in $\Sigma_3^5$ (size 21 each), proving no 11-coloring exists. |
| 14 | **Conjectures C1 & C2** ($\liminf n A_q(n)/q^n > 1/q$; $\chi(G_q(n)) = (1+o(1))(q-1)n$) | `CONJECTURE` (appropriately hedged) | Consistent with all small-$n$ data; C1 is the classical Tenengolts-vs-Levenshtein gap question (Kulkarni & Kiyavash 2013, p. 5127); C2 is a clean graph-coloring strengthening | **Accept-with-Attribution** *(keep tagged `CONJECTURE`)* | Cite Kulkarni & Kiyavash (2013, p. 5127) and Cullina et al. (2012, Thm. 1) as context. |
| 15 | **§4 line 126 ("No proof that every individual Tenengolts coset is $\le (1+o(1))q^n/(qn)$")** | Open / not done | **Closed in the literature** by Nozaki (2020, ISIT, Thm. 2 & Cor. 2) | **Revise** *(replace open item with citation + shift note)* | `reference_papers/01_single_deletion/nozaki2020.pdf` pp. 732–733 (verified directly by referee; see §4 below for even-$n$ coset shift). |
| 16 | **Unreferenced post-report scripts** (`explore_f1_exh.py`, `explore_fam_exh.py`, `f1_exh_n7_10.out`) | Not in `REPORT.md` | Spot-checked: `runs=2` refutations for $M < 3n$ ($n=7..10$) are mathematically sound relaxations (though not stdlib-certified); $M=3n$ counts are upper bounds only; `explore_f1_exh.py` line 21 has a bug | **Do Not Promote Without Stdlib Recheck** | See §3 below. |

---

## 3. Deep Technical Findings

### 3.1. Closure of `(4,4) = 24` (and `(3,4) = 11`, `(3,5) = 24`)
`REPORT.md` line 32 candidly noted that for `(3,4)` ($11 < 12$) and `(4,4)` ($24 < 25$), the LP upper bound $\lfloor\nu^*\rfloor$ has a 1-unit integrality gap, so the author's upper bound rested on one BnB implementation (and a single vertex order at `(4,4)`). The referee's initial `out_exact.json` already independently certified both via an **unrelated** algorithm (pure-stdlib hyperedge-packing BnB branching on deleted words $y \in \Sigma_q^{n-1}$ with verified LP-dual weights, refuting target 25 at `(4,4)` in just 240 nodes / 0.0 s), and `out_search_milp.json` corroborated them via HiGHS MILP (root node, 0.1 s).

However, the LP-free second opinion in `out_exact.json` (`kk_weight_runs`, using Kulkarni–Kiyavash weights $w(y) = 1/r(y)$, total weight 28) timed out at 240 s (817M nodes) on `(4,4)`. To remove any residual dependence on LP dual weights, we wrote and ran `certify_exact_sym_bnb.py` (pure Python 3.12 stdlib, zero LP weights, programmatically verified $H = S_q \times \langle\mathrm{rev}\rangle$ root orbit breaking + ascending-degree greedy clique-cover bound), producing `out_exact_sym_bnb.json`:

| $(q, n)$ | Claimed $A_q(n)$ | Verified $|H|$ / Orbits | UB Target Tested | UB Exhaustively Refuted | UB Nodes (Time) | Witness Code Verified |
|---|---|---:|---:|---|---:|---|
| `(3, 4)` | `11` | 12 / 10 | `12` | **Yes** | 56 (0.001 s) | Yes (0.001 s) |
| `(4, 4)` | `24` | 48 / 11 | `25` | **Yes** | 715,729 (7.061 s) | Yes (0.016 s) |
| `(3, 5)` | `24` | 12 / 25 | `25` | **Yes** | 927,453 (9.024 s) | Yes (0.172 s) |

All three optima are now **triple-certified** in pure Python stdlib by three distinct search formulations, plus HiGHS MILP corroboration.

### 3.2. Tightening Attempts on Open Cases (`(3,6)` and `(4,5)`)
- Pure-stdlib LP-weighted packing BnB (`out_tighten_q3_n6_t62.json`, `out_tighten_q4_n5_t69.json`) reached 150 s (~286M and ~302M nodes) without deciding $A_3(6) \stackrel{?}{=} 62$ or $A_4(5) \stackrel{?}{=} 69$.
- Both the author's `milp_3_6.out` (420 s) and the referee's `out_search_milp.json` (170 s) report a HiGHS floating-point MILP dual bound of **`61.0`** for `(3,6)` (and `69.0` for `(4,5)`). Because HiGHS is floating-point and uncertified, `A_3(6) <= 61` must **not** be claimed as certified; the certified bounds remain `56 <= A_3(6) <= 62` and `64 <= A_4(5) <= 69`.

### 3.3. Referee Improvement: $\chi(G_3(5)) \ge 12$
In `out_chi35.json`, `referee_qgap.py chi35` exhaustively enumerated **all** perfect single-deletion codes in $\Sigma_3^5$ using two completely independent exact-cover algorithms (MRV candidate-counting: 43,380 nodes, 0.6 s; naive static lowest-bit order: 774,329 nodes, identical set). Both prove that $\Sigma_3^5$ contains **only 2 perfect codes** (each of size 21, containing no constant word). By the equality clause of Lemma A, an 11-coloring of $G_3(5)$ would be a partition of $\Sigma_3^5$ into 11 perfect codes. Since fewer than 11 perfect codes exist (and none covers the constant words `00000`, `11111`, `22222`), no 11-coloring exists. Therefore:
$$12 \le \chi(G_3(5)) \le 15,$$
providing a fourth certified instance of $\chi(G_q(n)) > \omega(G_q(n))$ (joining $(5,2)$, $(3,4)$, and $(4,3)$).

### 3.4. Subtle Discrepancies in Clique Numbers & Perfection
1. **$\omega(G_3(2)) = 6 > 5 = (q-1)n+1$ (`out_lemmas.json`):** The 6 non-constant ternary length-2 words `{01, 10, 02, 20, 12, 21}` pairwise share a symbol and therefore form a $K_6$ in $G_3(2)$, strictly larger than any natural insertion clique $I_1(y)$ (size 5). (For $n=2$ and $q \ge 4$, the star $I_1(a)$ has size $2q-1 \ge 7 > 6$, so natural cliques regain maximality.) Thus:
   - `REPORT.md` line 98 and `qgap_color.py` line 82 should say "one pre-coloured natural clique $I_1(0^{n-1})$" rather than "maximum clique".
   - When contrasting with Cullina et al. (2012, Thm. 1), note that $(3,2)$ violates $\omega = (q-1)n+1$ (with $\chi = \omega = 6$), whereas $(5,2)$, $(3,4)$, $(4,3)$, and $(3,5)$ strictly separate $\chi(G_q(n)) > \omega(G_q(n)) = (q-1)n+1$.
2. **Non-uniqueness of perfection at `(4,4)`:** While the author's optimal size-24 code in `result_qary_gap.json` (and the witness in `out_exact_sym_bnb.json`) covers all 64 words of $\Sigma_4^3$ (runs histogram `4, 10, 0, 10`), the referee's optimal size-24 code in `out_exact.json` has runs histogram `4, 12, 0, 8` and covers only **60 of 64** words.
3. **Proposition C domain:** Requires $q \ge 2$ (`out_lemmas.json` catches $\chi(G_1(2)) = 1 \ne 2$).

### 3.5. Audit of Post-Report Exploration Scripts (`explore_fam_exh.py`, `explore_f1_exh.py`, `f1_exh_n7_10.out`)
These files are **not cited in `REPORT.md`** and use `numpy`/`cupy` (non-certifying search code):
- **What `f1_exh_n7_10.out` actually shows:** `explore_fam_exh.py` searches over first-order position-weighted adjacent-pair syndromes $f(x) = \sum_{i=1}^n i\,g(x_i, x_{i+1}) \bmod M$ ($q=3$) with `runs=2`, restricting conflict difference vectors $d = c(x) - c(x')$ to deletion cliques $I_1(y)$ where $y$ has at most 2 runs ($\Delta_n^{(\le 2)} \subsetneq \Delta_n$).
  - **Gauge soundness verified:** Because $\sum_{a,b} c_{a,b}(x) = n(n+1)/2$ is constant across all $x \in \Sigma_3^n$, every $d \in \Delta_n$ satisfies $\sum d = 0$. Shifting $g$ by a constant leaves $f(x)-f(x')$ invariant (so $g(0,0)=0$ is a valid gauge), and no nonzero row mod $M$ can have its last nonzero entry at index 0.
  - **Relaxation asymmetry:** Because $\Delta_n^{(\le 2)} \subseteq \Delta_n$, finding **0** solutions for $M \in [2n+1, 3n-1]$ ($n=7,8,9,10$) is a mathematically valid **necessary-condition refutation** of all cyclic F1 syndromes with $M < 3n$ (pending pure-stdlib re-verification before any citation). Conversely, the **nonzero counts** at $M=21$ ($n=7$: `5,433,120`) and $M=24$ ($n=8$: `6,881,280`) count solutions to the *relaxed* `runs <= 2` system only — NOT verified full-graph syndromes — and $M=27$ ($n=9$), $M=30$ ($n=10$) overflowed at level 9.
- **Bug in `explore_f1_exh.py` (line 21):** `Dp = Dp[np.abs(Dp).sum(1) > 0]` silently discards conflict rows that vanish mod $M$ instead of immediately rejecting $M$. Spot-checking confirmed `zero_all = 0` for $n=5, M \in [11, 16]$ (so `f1_exh_n5.out` was unaffected, and its `M=15` example is verified to be the negative of D-VT with 0 bad cosets), and the bug was already fixed in `explore_fam_exh.py` line 74. Still, `explore_f1_exh.py` must be treated as buggy/deprecated.

---

## 4. Literature & Novelty Audit

Cross-checked against `reference_papers/CATALOG.md` and directly verified in `reference_papers/01_single_deletion/nozaki2020.pdf` and `cullina2012.pdf`.

### 4.1. Already in the Literature (Must Cite — Do Not Claim as New)
1. **Numerical hypergraph LP upper bounds $\lfloor\nu^*\rfloor$ and `maxT` for $q=3$ ($n\le 8$), $q=4$ ($n\le 6$), $q=5$ ($n\le 6$):**
   **Kulkarni & Kiyavash (2013)**, *IEEE Trans. Inf. Theory* 59(8):5115–5130 (`10.1109/TIT.2013.2257917`), **Table I, p. 5126** (computed in MATLAB floating point).
2. **Automorphism / orbit reduction of the packing LP:**
   **Fazeli, Vardy & Yaakobi (2015)**, *IEEE Trans. Inf. Theory* 61(5):2313–2334 (`10.1109/TIT.2015.2413418`), **Sec. III-C, Thm. 7 & Cor. 8, pp. 2318–2319** (general orbit reduction; their deletion application in Sec. VI-A is binary $q=2$ only).
3. **Exact Tenengolts coset cardinalities and proof that every coset is $\le \frac{q^n}{qn}(1 + O(nq^{-n/2}))$ (CLOSES `REPORT.md` §4 line 126):**
   **Nozaki (2020)**, *Proc. IEEE ISIT 2020*, pp. 729–733 (`10.1109/ISIT44484.2020.9173950`; journal *IEEE TIT* 68(11):7165–7173, 2022, `10.1109/TIT.2022.3184776`), **Thm. 2 & Cor. 2, pp. 732–733**:
   $$|\mathrm{VT}_{a_1,a_2}(n,q)| = \frac{1}{nq}\sum_{d \mid n} c_d(a_1)\,q^{n/d}\,(q,d)\,\mathbb{I}\{(q,d)\mid a_2\} \le |\mathrm{VT}_{0,0}(n,q)| = \frac{q^n}{qn}\big(1 + O(nq^{-n/2})\big).$$
   - **Referee's convention reconciliation (crucial for consistency with `out_baselines.json` & `result_optima.json`):** Nozaki (Def. 3, p. 730) uses the strict-descent major index $\gamma(x) = \sum_{i=1}^{n-1} i\,\mathbb{I}\{x_i > x_{i+1}\} \bmod n$, whereas Tenengolts (1984) and this repo use $\alpha_i = \mathbb{I}\{x_i \ge x_{i-1}\}$ with $b \equiv \sum_{i=2}^n (i-1)\alpha_i \equiv \frac{n(n-1)}{2} - \gamma(x) \pmod n$. The partitions are **identical**, with Nozaki's maximum coset $(a_1, a_2)=(0,0)$ corresponding to Tenengolts' $T_{0,0}$ for **odd $n$** and $T_{0, n/2}$ for **even $n$**! This resolves why $T_{0,0} < \mathrm{maxT}$ for all even $n$ in `out_baselines.json` and `result_optima.json` (e.g., at $(4,6)$, $|T_{0,0}| = 166$ vs. $|T_{0,3}| = 178 = \mathrm{maxT}$).
4. **Binary coloring precursor of Lemma A:**
   **Cullina, Kulkarni & Kiyavash (2012)**, *Proc. IEEE ISIT 2012*, pp. 513–517 (`10.1109/ISIT.2012.6284100`), **Lemma 1 & Thm. 1, p. 514**, proving $\chi(L_{1,n}) = \omega(L_{1,n}) = n+1$ for $q=2$ via the binary VT coloring (also citing Khajouei, Zolghadr & Kiyavash, ITW 2011). Insertion-ball size $|I_1(y)| = (q-1)n+1$ is classical (Levenshtein 1966, 2001).
5. **Binary ($q=2$) exact single-deletion optima:**
   **Sloane (2002)** (`arXiv:math/0207197`) and **Butenko et al. (2009)** (`10.1007/978-0-387-98096-6_12`) — both are binary ($q=2$) only.
6. **Mixed-indel upper bound:**
   **Cullina & Kiyavash (2014)**, *IEEE TIT* 60(7):3862–3870 (`10.1109/TIT.2014.2317698`), reduces to Tenengolts' $q^n/((q-1)n)$ at $s=1$.

### 4.2. Genuinely New or Sharper Contributions
1. **Exact $q \ge 3$ optima & verified maximal LBs** ($A_3(2..5) = 3,5,11,24$; $A_4(2..4) = 4,8,24$; LBs $A_3(6)\ge 56$, $A_3(7)\ge 132$, $A_4(5)\ge 64$, $A_4(6)\ge 202$): absent from all 10 single-deletion references; directly answers **Kulkarni & Kiyavash (2013, p. 5127)** at small $n$ and proves Tenengolts/D-VT are strictly suboptimal by $1.135\times$–$1.50\times$.
2. **Exact rational $\nu^*$ values and symmetry-free full-hypergraph dual certificates** (`174/7`, `18048/287`, `15029450980671/97849382272`, `2852/41`, `597394/2575`): upgrades Kulkarni & Kiyavash Table I from MATLAB floats to exact verified rational proofs.
3. **Lemma B (sum-class barrier for $q \ge 3, n \ge 2$) + synthesis with Nguyen, Cai & Siegel (2024):** Combined with **Nguyen, Cai & Siegel (2024, *IEEE TIT* 70(10), Lemma 2, p. 6993)** ($\mathrm{Syn}(\mathrm{Diff}(x)) \equiv \sum x_i \pmod q$), Lemma B explains structurally why *both* Tenengolts and Differential VT codes are trapped at $\ge qn$ cosets (density $1/q$), while certified sum-class optima (`19 > 17` at `(3,5)`) show the barrier constrains *partitions/average size*, not individual codes. *(Also flag the slip on p. 6991 of Nguyen et al. 2024 claiming $\lim_{n\to\infty}(r_{\mathcal{C}} - r_{n,q,\mathcal{B}_1}) = 0$, which overlooks the constant gap $\log_q(q/(q-1)) > 0$.)*
4. **Proposition C ($n=2, q \ge 2$) & exact chromatic numbers proving $\chi(G_q(n)) > \omega(G_q(n))$ and $\chi(G_q(n)) < qn$:** Sharply contrasts with **Cullina, Kulkarni & Kiyavash (2012, Thm. 1)** for $q=2$, establishing $\chi > \omega$ at $(5,2)$, $(3,4)$, $(4,3)$, and (via the referee's `out_chi35.json`) **$(3,5)$** ($\chi \ge 12 > 11$), while proving strictly fewer than $qn$ codes can partition $\Sigma_q^n$ at $(3,3), (3,4), (4,2), (4,3)$.

---

## 5. Required Edits Before Any Claim Enters `slcodes.tex` or `CLAIMS.md`

If any subset of `qary_gap/REPORT.md` is promoted into `project_files/slcodes.tex` or `project_files/CLAIMS.md` (via `slc-manuscript`), the following edits are **mandatory**:

1. **Add all six literature attributions (§4.1):**
   - Cite **Kulkarni & Kiyavash (2013, Table I, p. 5126)** for prior numerical $\lfloor\nu^*\rfloor$ and `maxT`, positioning our contribution as exact rational dual certificates + exact $q \ge 3$ optima answering their p. 5127 question.
   - Cite **Fazeli, Vardy & Yaakobi (2015, Thm. 7 & Cor. 8)** for the orbit LP reduction.
   - Cite **Nozaki (2020, ISIT, Thm. 2 & Cor. 2)** (and journal 2022) to **close** the Tenengolts coset-cardinality item in `REPORT.md` §4 line 126, noting the $b \equiv \frac{n(n-1)}{2} - a_1 \pmod n$ convention shift between Tenengolts ($\ge$) and Nozaki ($>$) that makes $T_{0, n/2}$ (not $T_{0,0}$) largest at even $n$.
   - Cite **Cullina, Kulkarni & Kiyavash (2012, Thm. 1)** for the $q=2$ baseline $\chi(L_{1,n}) = \omega(L_{1,n}) = n+1$ when presenting Lemma A, Proposition C, and the $q \ge 3$ $\chi > \omega$ separation.
   - Cite **Nguyen, Cai & Siegel (2024, Lemma 2, p. 6993)** alongside Lemma B (and carefully note their p. 6991 asymptotic-redundancy slip).
   - Cite **Sloane (2002)** and **Butenko et al. (2009)** for $q=2$ exact values.
2. **Fix Proposition C statement:** Add explicit hypothesis **$q \ge 2$** (fails at $q=1$).
3. **Fix clique-number phrasing:** Replace "maximum clique" with "natural insertion clique $I_1(0^{n-1})$" in the DSATUR description (`REPORT.md` line 98), and explicitly distinguish $(3,2)$ ($\chi = \omega = 6 > 5 = (q-1)n+1$) from $(5,2), (3,4), (4,3), (3,5)$ (true $\chi > \omega = (q-1)n+1$ separation).
4. **Fix `(4,4)` perfection wording:** Replace "`(4,4)` optimum is a perfect code" with "an optimal `(4,4)` code is perfect (covering all 64 length-3 words), though non-perfect optimal codes also exist (e.g. covering 60/64 in `out_exact.json`)." Similarly qualify the `(3,5)` run histogram as belonging to an exhibited optimal code.
5. **Fix minor rounding typo:** Line 47 `1.13` → `1.135` (or `1.14`, matching Table 1's `>= 1.135`).
6. **Upgrade `(4,4)=24` and `(3,5)` chromatic status:**
   - Note that `(3,4)=11`, `(4,4)=24`, and `(3,5)=24` are now **triple-certified** in pure Python stdlib (`result_qary_gap.json`, `out_exact.json`, `out_exact_sym_bnb.json`) — removing the "single implementation / single vertex order" caveat on `(4,4)`.
   - Update `chi(G_3(5))` from `11 <= chi <= 15` to **`12 <= chi(G_3(5)) <= 15`** citing `out_chi35.json`.
7. **Keep uncertified / post-report items quarantined:**
   - Do **not** cite HiGHS's float dual bound `61.0` for `(3,6)` as a certified upper bound (keep certified UB `62`).
   - Do **not** cite `f1_exh_n7_10.out` (`explore_fam_exh.py`) or `explore_f1_exh.py` without re-certifying the `runs=2` exclusion in pure stdlib and fixing line 21 of `explore_f1_exh.py`.
   - Maintain `CONJECTURE` epistemic tags on C1 and C2 and run `python3 new_checks_2026-11-21/check_workspace_consistency.py` after any manuscript/CLAIMS integration.
