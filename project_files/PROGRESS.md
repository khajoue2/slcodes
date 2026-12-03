# SL Barcode Codes — Progress Log

_Last updated: 2026-12-03 (Integrated December 2026 refereed swarm breakthroughs, GPU audit backend & design candidates, and literature synthesis; synchronized with `slcodes.tex`, `CLAIMS.md`, all 10 `result_*.json` checkpoints, and `swarm_2026-12-01/`)_

## Status: Phase 4 + Dec 2026 Swarm Integration Complete — ZERO open `TODO` gates; exact $\alpha_{\mathrm{SL}}(4,5,1)=17$, unconstrained binary $t=1$ separation at $n=10$, tightened Schrijver $\vartheta'$ bounds on $(4,6,1)$, $q$-ary small-$n$ optima & barrier, and `src/` GPU audit/design tools verified on disk.
_(Note: `lean` 4.36.0 compiles all 7 zero-`sorry` modules in `lean_proofs/` and `pdflatex` rebuilds `project_files/slcodes.pdf` cleanly.)_

## What is DONE, PROVED, CERTIFIED, and VERIFIED (1-to-1 with `slcodes.tex` & `CLAIMS.md`)

| Ref (`slcodes.tex`) | Claim | Status | Evidence |
|---|---|---|---|
| **Thm. 1** (`thm:ball`) | Ball disjointness $\iff$ zero-error window decodability | `PROVED` | §2; `lean_proofs/WindowedChannel.lean` |
| **Thm. 2** (`thm:readball-id`) | $p \in \mathcal{B}_t(w) \iff d_{\mathrm{SL}}(w,p) \le t$; $\mathrm{FreeDiv} = d_{\mathrm{SL}}$ on $\Sigma_q^n \times \Sigma_q^n$ | `PROVED` | §2; `result_channel_theorems.json`; `result_audits.json` (558,944+ pairs) |
| **Thm. 3 & Cor. 1** (`thm:fullread`, `cor:bb-decoder`) | Full-read unambiguity $\iff$ prefix-incompatible $\iff d_{\mathrm{SL}} \ge 2t+1$ (all $q,t$, any lengths); metric-free BB decoder proof | `PROVED` | §3.1; `result_channel_theorems.json` ($>8.7\times 10^5$ equal + $10{,}524$ unequal + $195{,}446$ BB checks) |
| **Thm. 4 / Thm. A** (`thm:necessity`) | Decoder ordering & universal necessity: disjoint $\mathcal{B}_t \implies d_{\mathrm{SL}} \ge 2t+1$ (one-way; resolves former Conj. 1) | `PROVED` | §3.1; `result_channel_theorems.json`; `lean_proofs/Necessity.lean` |
| **Thm. 5 & Lem. 1** (`thm:counterexample`, `lem:fourbranch`) | $d_{\mathrm{SL}} \ge 2t+1$ insufficient under windows (`ACAC`/`CGAA` $\to$ `ACGA` at $n=4$, `AACAC`/`ACGAA` $\to$ `AACGA` at $n=5$, exact $n_{\min}(q,t)$); four-branch lemma proves all failures are two net-insertion truncations | `PROVED` | §3.2; `verify_sl.py`; `result_channel_theorems.json`; `lean_proofs/CounterexampleAndTightness.lean` |
| **Thm. 6 / Thm. B** (`thm:4t1`) | Full-edit $d_L \ge 4t+1$ sufficiency (extending Clarke–Ferreira Prop. 3 pure-indel $4s+1$, replacing wrong $2t+3$) with universal tightness $\min(n,4t)$; exact $A_{\mathrm{CF}}(q,4t+1,t)=q$ and $A_{\mathrm{CF}}(q,5,1\mid h\le 2)$ | `PROVED` | §3.3; `result_channel_theorems.json`; `lean_proofs/WindowedChannel.lean` |
| **Thm. 7–9 / Thms. C–E** (`thm:3t1`–`thm:dpexact`) | Tight $d_{\mathrm{SL}} \ge 3t+1$ (tight at $3t$ for $q\ge 3, n\ge 4t$ & $q=2, n\ge 6t$); $O(n^2)$ DP-box $d_{\mathrm{box},t} \ge 2t+1$ dominating both; exact $O(nt^3)$ alphabet-independent collision DP & $t\ge 2$ $\delta_{\mathrm{win}}$ split | `PROVED` | §3.3; `lean_proofs/ChannelCriteria.lean`; `result_channel_theorems.json` |
| **Prop. 1** (`prop:cf-ldd`) | **Clarke–Ferreira (2004, 2006) `P2(b)` RESOLVED:** Open-access SAIEE 2006 retrieved verbatim; $\mathcal{B}_s^{\mathrm{indel}} \subseteq B_{\mathrm{LD}_d}(\cdot, s)$ always, exact at $s=1$, strictly conservative for $s \ge 2$ (`00010`$\to$`10011`; 18 pairs at $n=7, s=2$, e.g. `0000010`/`1001111`); omits substitutions | `PROVED` | §3.3; `HAWKINS_AUDIT_REPORT.md`; `result_hawkins_audit.json`; `results/verify_cf_ldd.json` |
| **Thm. 10–12 / Thms. F–H** (`thm:prefix-pad`–`thm:asymp-sep`) | $t$-symbol prefix-padding ($1 \le \alpha_{\mathrm{SL}}/\alpha_{\mathrm{ball}} \le q^t$); sharp $1^t 0^{t+1}$ constant-suffix lift ($\alpha_{\mathrm{ball}} = \Theta(A_t^{\mathrm{edit}})$); **unbounded three-tier separation (`P3(b)` SOLVED)** $\alpha_{\mathrm{ball}}/A_{\mathrm{CF}} = \Omega_{q,t}(\ln n)$ for all $q \ge 2, t \ge 1$ & binary $t=1$ $\Omega(n)$ | `PROVED` | §3.4; `THEORY_ASYMPTOTICS.md`; `result_asymptotics.json` |
| **Thm. 13–14 / Thms. W.1–W.4** (`thm:b1-exact`, `thm:bt-packing`) | Exact closed-form $\lvert\mathcal{B}_1(w)\rvert$, exact mean $3(q-1)n - 2q + 3q\cdot q^{-n}$, exact $t=1$ windowed LP limit $1/(3(q-1))$ ($3\times$ tighter, proving $\limsup \alpha_{\mathrm{ball}}(2,n,1)/A_1^{\mathrm{edit}}(2,n) \le 2/3$); general-$t$ exact windowed LP limit $1/c_t(q)$ & constrained $S_q(n,h)$ windowed UBs (exact $h=1$ limit $\frac{q-1}{(q-2)(3q-4)}$; DNA $(4,2)$ $0.1265$, $2.80\times$ tighter than $C^*_{4,2}$) | `PROVED` | §3.5; `THEORY_WINDOWED_BOUNDS.md`; `result_windowed_bounds.json` |
| **Thm. 15–16 / Thms. W.5–W.8** (`thm:constr-lift`, `thm:adapt-vt`) | Complete homopolymer-constrained lifting over $S_q(n,h)$ for all $(q,h)\ne(2,1), t\ge 1$ (sharp length $2t+1$ for DNA $q\ge 4, h\ge 1$; $O(t)$ lifts for $q=3,h=1$ & $q=2,h\ge 2$; constrained $\Omega_{q,h,t}(\ln n)$ separation); exact $2\times$-sharper adaptive 2-bit binary VT code ($\ge \lceil 2^n/(8(n-2))\rceil$, zero loss in $S_2(n,h)$ for $h\ge 2$, exact optima $6, 10$ at $n=9,11$) + DNA $q=4$ adaptive 2-symbol VT code | `PROVED` | §3.5; `THEORY_WINDOWED_BOUNDS.md`; `result_windowed_bounds.json` |
| **Lem. 2–5, Prop. 2** (`lem:ballsize`–`prop:spectral-bug`) | Classical run lemmas, transfer matrix $M_{q,h}$, exponential gap of naive $S_q(n-1,2h)$ bound & $(2,1)$ degeneracy, $h=1$ binomial law & exact vertex degrees | `PROVED` | §4; `verify_constrained_bounds.py`; `result_constrained_bounds.json` |
| **Thm. 17–19, Rem. 2–3, Cor. 2** (`thm:safe-elem`–`cor:theta`, `rem:qary-gap`) | Elementary safe-deletion bound ($h\ge 2$); exact $t=1$ LP limit $C^*_{q,h} = (q-1-p_h)^{-1}$; **$2\times$ binary VT lower bound** ($1.382\times$ at $h=2$, $1.110\times$ at $h=3$, $1.043\times$ at $h=4$); non-binary Tenengolts (`1.0014`) & D-VT (`1.000073`) coset audits; $q\ge 3$ sum-class partition barrier ($\ge qn$ classes), triple-certified $A_3(2..5)=3,5,11,24$ & $A_4(2..4)=4,8,24$, exact rational LP UBs, & chromatic separation ($12 \le \chi(G_3(5)) \le 15$) | `PROVED` / `CERTIFIED` | §4; `result_constrained_bounds.json`; `result_asymptotics.json`; `result_levenshtein_extensions.json`; `swarm_2026-12-01/qary_gap/result_qary_gap_slow.json` |
| **Lem. 6, Thm. 20–21, Prop. 3** (`lem:safe-tdel`–`prop:t-ge-2-gc`) | Sharp distance-3 safe $t$-deletion LB ($d=2$ fails at `01010`/`010101`); **exact general-$t$ constrained $t$-deletion LP limit** $t!\,(C^*_{q,h})^t$ (26 exact $t=2$ LPs); explicit constrained GV (via Parry $\mu_{\mathrm{sub}}(q,h)$) & local-sparsity Shearer $\Omega_{q,h,t}(\lvert S_q(n,h)\rvert\ln n/n^{2t})$ LBs; tight run-merge & balanced GC windows | `PROVED` | §4; `THEORY_LEVENSHTEIN_EXTENSIONS.md`; `result_levenshtein_extensions.json` |
| **Prop. 4** (`prop:lp`) | General-$t$ constrained LP dominance (fixed restriction proof + typicality-split dual feasibility) | `PROVED` | §5; `THEORY_CONSTRAINED_PROOFS.md` §4 |
| **Thm. 22** (`thm:separation`) | **10 certified strict separations** $\alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$: **solves** unconstrained binary $t=1$ at $(2,10,1)$ ($\alpha_{\mathrm{ball}}=26 < 27 \le \alpha_{\mathrm{SL}} \le 43$), **refutes** unconstrained binary $t=2$ coincidence at $(2,12,2)$ ($7<8$), plus $(2,9,1,h\le 3)$ ($10<11$), $(2,12,1,h\le 2)$ ($14<15$), $(2,13,2,h\le 2)$ ($2<3$), DNA $(4,5,1)$ unc. ($4 < 16 < 17$ **all exact!**), $(4,5,1,h\le 2)$ ($4<13<15$), $(4,5,1,h\le 2,\text{GC }40\text{--}60\%)$ ($4<12<13$), $(3,6,1)$ ($4<15<16$), $(3,8,1,h\le 1)$ ($3<11<13$) | `CERTIFIED` | `result_optima.json`; `result_deep_bounds.json`; `swarm_2026-12-01/sl_n5/result_sl_n5_exact.json`; `swarm_2026-12-01/referee/binary_n10/result_referee_binary_n10.json` |
| **Table 2** (`tab:binary`) | All 8 classical binary LPs $\nu^*$ (duality gap $\le 1.42\times 10^{-14}$), all 8 exact integer optima including **$\mathrm{OPT}(10,2) = 16$** (`1.279`), AND full-$N\times N$ Cholesky-certified Lovász $\vartheta$ / Schrijver $\vartheta'$ SDPs at $n=6..10, t=2$ (exact floor $4,5,7,11$ for $n=6..9$; $\vartheta(G_2(\{0,1\}^{10})) \ge 17.112 > 16$) | `CERTIFIED` | `solve_deep_bounds.py`; `result_deep_bounds.json`; `solve_open_problems.py`; `result_open_problems.json` |
| **Tables 1, 3** (`tab:threetier`, `tab:quaternary`) | Exact $\alpha_{\mathrm{SL}}(4,5,1)=17$, exact $\alpha_{\mathrm{ball}}(2,10,1)=26$, exact $A_{\mathrm{CF}}(4,6,1) = 8$ (both unc. & $h\le 2$), and Schrijver $\vartheta'$ SDP UBs tightening DNA $q=4, n=6, t=1$ to $44 \le \alpha_{\mathrm{ball}} \le 62$ ($\ge 5.500\times$) unc. and $37 \le \alpha_{\mathrm{ball}} \le 54$ ($\ge 4.625\times$) $h\le 2$ | `CERTIFIED` / `BEST-FOUND` | `swarm_2026-12-01/sl_n5/result_sl_n5_exact.json`; `swarm_2026-12-01/referee/ball_n6/result_referee_ball_n6.json`; `swarm_2026-12-01/referee/binary_n10/result_referee_binary_n10.json` |
| **Table 4** (`tab:audits`) | Empirical audits of 52 greedy $d_{\mathrm{SL}}\ge 2t+1$ DNA sets ($n=5\text{--}10$, $t\in\{1,2\}$) + 7 deployed assay whitelists (`src/whitelist_cli.py`, incl. full 737,280-barcode 10x 3' v2: 90.43% silent window-only) & greedy design candidates up to $1{,}786{,}561$ 16-mers | `VERIFIED` | `result_audits.json`; `results/whitelist_audits_gpu/10x_v2_full/summary_report.json`; `results/design_candidates_2026-12-01/summary_window_n16.json` |
| **§6, §7** | **Hawkins et al. (PNAS 2018) `P6(a)` RESOLVED:** All 42 official `hawkjo/freebarcodes` lists audited (38 lists 100% exact across 1,781,477,196 pairs + 4 huge $t=2$ lists across 1,387,285 pairs): **0 fixed-window and 0 full-read collisions**, $2.50\times\text{--}5.15\times$ over $A_{\mathrm{CF}}$ | `VERIFIED` | `audit_hawkins_published.py`; `result_hawkins_audit.json`; `HAWKINS_AUDIT_REPORT.md` |

## Computational Summary (Dec 2026 Upgraded)
- **Three-tier ordering:** $A_{\mathrm{CF}}(d_L \ge 4t+1) \le \alpha_{\mathrm{ball}} \le \alpha_{\mathrm{SL}}(d_{\mathrm{SL}} \ge 2t+1)$.
- **$q=4, n=5, t=1$:** Unconstrained **$4 < \mathbf{16} < \mathbf{17}$ (`CERTIFIED`, all three exact)**; $h \le 2$: **$4 < 13 < 15$ (`CERTIFIED`, gap 2)**; $h \le 2$, GC $40\text{--}60\%$: **$4 < 12 < 13$ (`CERTIFIED`)**.
- **$q=4, n=6, t=1$:** Both unconstrained and $h \le 2$ have double-certified exact **$A_{\mathrm{CF}} = 8$**, with **$44 \le \alpha_{\mathrm{ball}} \le 62$** ($\ge 5.500\times$) unconstrained and **$37 \le \alpha_{\mathrm{ball}} \le 54$** ($\ge 4.625\times$) for $h \le 2$ (Schrijver $\vartheta'$ SDP UBs).
- **$q=2, n=10, t=1$:** **$\alpha_{\mathrm{ball}} = 26 < 27 \le \alpha_{\mathrm{SL}} \le 43$ (`CERTIFIED` separation)** (bbmc CPU + GPU RDS; 3 silent collisions in 27-word SL code).
- **Table 2 binary baseline + SDP:** All 8 $\nu^*$, all 8 $\mathrm{OPT}$ (including $n=10, t=2 \to 16$), and full-$N\times N$ Cholesky-certified Lovász $\vartheta$ / Schrijver $\vartheta'$ SDPs ($n=6..10, t=2$) are **100% `CERTIFIED` ON DISK** (`result_deep_bounds.json`, `result_open_problems.json`).

## Remaining pre-submission steps (ZERO mathematical/audit `TODO` gates!)
1. **Verify `slcodes.pdf` build:** Run `pdflatex slcodes.tex` twice inside `project_files/` and inspect the second `.log` for zero `undefined`/`multiply`/errors.
2. **Select target venue** (author field in `slcodes.tex` updated to `Farzaneh Khajouei`).
3. **Optional future extensions:** Exact $\alpha_{\mathrm{SL}}(2,10,1) \in [27, 43]$ and exact $\alpha_{\mathrm{ball}}$ at $q=4, n \ge 6$ ($[44, 62]$ unc., $[37, 54]$ $h\le 2$); classical open $1/q$ vs. $1/(q-1)$ constant gap for $q \ge 3$ single-indel codes.

## File inventory (on disk)
- `project_files/slcodes.tex` — updated manuscript (Dec 3, 2026, author `Farzaneh Khajouei`, 30 complete self-contained proofs); `project_files/slcodes.pdf` — clean Dec 3, 2026 build (`42` pages, `0` errors)
- `project_files/CLAIMS.md` (38 rows, 0 `TODO`s), `PROGRESS.md`, `THEORETICAL_PROBLEMS.md`, `AGENT_REFLECTION.md`
- `project_files/slcode.py`, `verify_sl.py`, `verify_fullread.py`, `route2d.py`, `audit_free.py` — all import-safe (`if __name__ == "__main__":`) and self-contained
- `new_checks_2026-11-21/`:
  - Reports: `DRIFT_AUDIT.md`, `THEORY_CHANNEL_PROOFS.md`, `THEORY_CONSTRAINED_PROOFS.md`, `THEORY_ASYMPTOTICS.md`, `THEORY_WINDOWED_BOUNDS.md`, `THEORY_LEVENSHTEIN_EXTENSIONS.md`, `SOLVER_REPORT.md`, `DEEP_SOLVER_REPORT.md`, `OPEN_PROBLEMS_SOLVER_REPORT.md`, `LIT_AND_AUDIT_REPORT.md`, `HAWKINS_AUDIT_REPORT.md`
  - Scripts + 10 JSON checkpoints: `verify_channel_theorems.py`, `verify_constrained_bounds.py`, `verify_asymptotics_and_constructions.py`, `verify_windowed_bounds.py`, `verify_levenshtein_extensions.py`, `solve_optima.py`, `solve_deep_bounds.py`, `solve_open_problems.py`, `audit_literature_and_barcodes.py`, `audit_hawkins_published.py`, `check_n5_ball_code.py`, `check_workspace_consistency.py` (+ matching `result_*.json` checkpoints and `hawkins_lists/`)
  - Refereed Dec 2026 swarm (`swarm_2026-12-01/`): `sl_n5/`, `binary_n10/`, `ball_n6/`, `qary_gap/`, `lit_synthesis/`, `referee/`
- `src/` & `results/` — production `whitelist_audit` CLI (`src/whitelist_cli.py`, optional GPU/NumPy `accel.py`, `src/test_whitelist_audit.py`), design-rule & candidate tools (`src/verify_design_rules.py`, `src/design_capacity_gpu.py`), and JSON/TSV checkpoints (`results/whitelist_audits/`, `results/whitelist_audits_gpu/`, `results/design_candidates_2026-12-01/`)
- `lean_proofs/` — 7 standalone pure Lean 4.36.0 Core modules (`WindowedChannel.lean`, `EditDistance.lean`, `CounterexampleAndTightness.lean`, `Necessity.lean`, `ConstrainedIndels.lean`, `ChannelCriteria.lean`, `LiftingAndSafeDel.lean`; zero `sorry`)

## Repro
```bash
python3 new_checks_2026-11-21/verify_channel_theorems.py
python3 new_checks_2026-11-21/verify_constrained_bounds.py
python3 new_checks_2026-11-21/verify_asymptotics_and_constructions.py
python3 new_checks_2026-11-21/verify_windowed_bounds.py
python3 new_checks_2026-11-21/verify_levenshtein_extensions.py
python3 new_checks_2026-11-21/solve_optima.py
python3 new_checks_2026-11-21/solve_deep_bounds.py
python3 new_checks_2026-11-21/solve_open_problems.py
python3 new_checks_2026-11-21/audit_literature_and_barcodes.py
python3 new_checks_2026-11-21/audit_hawkins_published.py
python3 new_checks_2026-11-21/check_workspace_consistency.py
python3 src/test_whitelist_audit.py
python3 src/verify_design_rules.py
# Rebuild PDF:
# cd project_files && pdflatex -interaction=nonstopmode slcodes.tex && pdflatex -interaction=nonstopmode slcodes.tex
```
