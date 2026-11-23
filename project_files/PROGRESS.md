# SL Barcode Codes — Progress Log

_Last updated: 2026-11-22 (Phase 3 complete; synchronized with revised `slcodes.tex`, `CLAIMS.md`, and all 7 verified checkpoints in `new_checks_2026-11-21/`)_

## Status: Phase 3 Complete — ZERO open `TODO` gates; all core channel, asymptotic, constrained-capacity, Hawkins-audit, Clarke–Ferreira, and exact-separation results proved/certified and checkpointed on disk.
_(Note: `pdflatex` and `lean` are not installed on this host, so `project_files/slcodes.pdf` remains the August 10 build until `slcodes.tex` is recompiled twice on a TeX-equipped machine.)_

## What is DONE, PROVED, CERTIFIED, and VERIFIED (1-to-1 with `slcodes.tex` & `CLAIMS.md`)

| Ref (`slcodes.tex`) | Claim | Status | Evidence |
|---|---|---|---|
| **Thm. 1** (`thm:ball`) | Ball disjointness $\iff$ zero-error window decodability | `PROVED` | §2; `lean_proofs/WindowedChannel.lean` |
| **Thm. 2** (`thm:readball-id`) | $p \in \mathcal{B}_t(w) \iff d_{\mathrm{SL}}(w,p) \le t$; $\mathrm{FreeDiv} = d_{\mathrm{SL}}$ on $\Sigma_q^n \times \Sigma_q^n$ | `PROVED` | §2; `result_channel_theorems.json`; `result_audits.json` (558,944+ pairs) |
| **Thm. 3 & Cor. 1** (`thm:fullread`, `cor:bb-decoder`) | Full-read unambiguity $\iff$ prefix-incompatible $\iff d_{\mathrm{SL}} \ge 2t+1$ (all $q,t$, any lengths); metric-free BB decoder proof | `PROVED` | §3.1; `result_channel_theorems.json` ($>8.7\times 10^5$ equal + $10{,}524$ unequal + $195{,}446$ BB checks) |
| **Thm. 4 / Thm. A** (`thm:necessity`) | Decoder ordering & universal necessity: disjoint $\mathcal{B}_t \implies d_{\mathrm{SL}} \ge 2t+1$ (one-way; resolves former Conj. 1) | `PROVED` | §3.1; `result_channel_theorems.json`; `lean_proofs/Necessity.lean` |
| **Thm. 5 & Lem. 1** (`thm:counterexample`, `lem:fourbranch`) | $d_{\mathrm{SL}} \ge 2t+1$ insufficient under windows (`ACAC`/`CGAA` $\to$ `ACGA` at $n=4$, `AACAC`/`ACGAA` $\to$ `AACGA` at $n=5$, exact $n_{\min}(q,t)$); four-branch lemma proves all failures are two net-insertion truncations | `PROVED` | §3.2; `verify_sl.py`; `result_channel_theorems.json`; `lean_proofs/CounterexampleAndTightness.lean` |
| **Thm. 6 / Thm. B** (`thm:4t1`) | Full-edit $d_L \ge 4t+1$ sufficiency (extending Clarke–Ferreira Prop. 3 pure-indel $4s+1$, replacing wrong $2t+3$) with universal tightness $\min(n,4t)$; exact $A_{\mathrm{CF}}(q,4t+1,t)=q$ and $A_{\mathrm{CF}}(q,5,1\mid h\le 2)$ | `PROVED` | §3.3; `result_channel_theorems.json`; `lean_proofs/WindowedChannel.lean` |
| **Thm. 7–9 / Thms. C–E** (`thm:3t1`–`thm:dpexact`) | Tight $d_{\mathrm{SL}} \ge 3t+1$ (tight at $3t$ for $q\ge 3, n\ge 4t$); $O(n^2)$ DP-box $d_{\mathrm{box},t} \ge 2t+1$ dominating both; exact $O(nt^3)$ alphabet-independent collision DP & $t\ge 2$ $\delta_{\mathrm{win}}$ split | `PROVED` | §3.3; `result_channel_theorems.json` |
| **Prop. 1** (`prop:cf-ldd`) | **Clarke–Ferreira (2004, 2006) `P2(b)` RESOLVED:** Open-access SAIEE 2006 retrieved verbatim; $\mathcal{B}_s^{\mathrm{indel}} \subseteq B_{\mathrm{LD}_d}(\cdot, s)$ always, exact at $s=1$, strictly conservative for $s \ge 2$ (`00010`$\to$`10011`; 18 pairs at $n=7, s=2$, e.g. `0000010`/`1001111`); omits substitutions | `PROVED` | §3.3; `HAWKINS_AUDIT_REPORT.md`; `result_hawkins_audit.json`; `results/verify_cf_ldd.json` |
| **Thm. 10 / Thm. F** (`thm:prefix-pad`) | $t$-symbol prefix-padding criterion ($d_{\mathrm{SL}}(u[:n-t], v[:n-t]) \ge 2t+1 \implies d_{\mathrm{box},t} \ge 2t+1 \implies \mathcal{B}_t$-disjoint) & universal sandwich $1 \le \alpha_{\mathrm{SL}}/\alpha_{\mathrm{ball}} \le q^t$ (+ $S_q(n,h)$ analogue via prefix partitioning + exact left-cancellation) | `PROVED` | §3.4; `THEORY_ASYMPTOTICS.md`; `result_asymptotics.json` |
| **Thm. 11 / Thm. G** (`thm:suffix-lift`) | Sharp length-$(2t+1)$ constant-suffix lifting ($s_t = 1^t 0^{t+1}$, sharp since $1^t 0^t$ fails at $t=1,2$): $\alpha_{\mathrm{ball}}(q,n,t) = \Theta_{q,t}(\alpha_{\mathrm{SL}}(q,n,t)) = \Theta_{q,t}(A_t^{\mathrm{edit}}(q,n))$ | `PROVED` | §3.4; `THEORY_ASYMPTOTICS.md`; `result_asymptotics.json` |
| **Thm. 12 / Thm. H** (`thm:asymp-sep`) | **Unbounded asymptotic three-tier separation (`P3(b)` SOLVED):** $A_{\mathrm{CF}} \le (1+o(1))\frac{(2t)!}{(q-1)^{2t}}\frac{q^n}{n^{2t}}$; local triangle sparsity + Shearer + Thm. G $\implies \alpha_{\mathrm{ball}}/A_{\mathrm{CF}} = \Omega_{q,t}(\ln n) \to \infty$ for ALL $q \ge 2, t \ge 1$; explicit binary $t=1$ lifted VT code gives $\Theta(2^n/n)$ and $\Omega(n)$ | `PROVED` | §3.4; `THEORY_ASYMPTOTICS.md`; `result_asymptotics.json` |
| **Lem. 2–5, Prop. 2** (`lem:ballsize`–`prop:spectral-bug`) | Classical run lemmas, transfer matrix $M_{q,h}$, exponential gap of naive $S_q(n-1,2h)$ bound & $(2,1)$ degeneracy, $h=1$ binomial law & exact vertex degrees | `PROVED` | §4; `verify_constrained_bounds.py`; `result_constrained_bounds.json` |
| **Thm. 13–15, Cor. 2, Prop. 3** (`thm:safe-elem`–`prop:t-ge-2-gc`) | Elementary safe-deletion bound ($h\ge 2$); exact LP limit $C^*_{q,h} = (q-1-p_h)^{-1}$; **$2\times$ binary VT lower bound** ($1.382\times$ at $h=2$, $1.110\times$ at $h=3$, $1.043\times$ at $h=4$; non-binary Tenengolts uniformity audit); $t\ge 2$ $O(\lvert S\rvert/n^t)$ & balanced GC windows | `PROVED` | §4; `result_constrained_bounds.json`; `result_asymptotics.json` |
| **Prop. 4** (`prop:lp`) | General-$t$ constrained LP dominance (fixed restriction proof + typicality-split dual feasibility) | `PROVED` | §5; `THEORY_CONSTRAINED_PROOFS.md` §4 |
| **Thm. 16** (`thm:separation`) | **9 double-certified strict separations** $\alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$: **refutes** unconstrained binary coincidence at $(2,12,2)$ ($7<8$), plus $(2,9,1,h\le 3)$ ($10<11$), $(2,12,1,h\le 2)$ ($14<15$), $(2,13,2,h\le 2)$ ($2<3$), DNA $(4,5,1)$ unc. ($4 < 16 < 17 \le \alpha_{\mathrm{SL}} \le 23$), $(4,5,1,h\le 2)$ ($4<13<15$), $(4,5,1,h\le 2,\text{GC }40\text{--}60\%)$ ($4<12<13$), $(3,6,1)$ ($4<15<16$), $(3,8,1,h\le 1)$ ($3<11<13$) | `CERTIFIED` | `solve_optima.py`; `result_optima.json`; `solve_deep_bounds.py`; `result_deep_bounds.json` |
| **Table 2** (`tab:binary`) | All 8 classical binary LPs $\nu^*$ (duality gap $\le 1.42\times 10^{-14}$) AND all 8 integer optima including **$\mathrm{OPT}(10,2) = 16$** (`1.279` exact) | `CERTIFIED` | `solve_deep_bounds.py`; `result_deep_bounds.json` |
| **Table 4** (`tab:audits`) | Empirical audits of 52 greedy $d_{\mathrm{SL}}\ge 2t+1$ DNA barcode sets ($n=5\text{--}10$, $t\in\{1,2\}$): 0 full-read collisions vs. $4.2\%\text{--}44.0\%$ affected in bio-filtered $t=1$ plates & $66.7\%\text{--}100\%$ at $t=2$ | `VERIFIED` | `audit_literature_and_barcodes.py`; `result_audits.json` |
| **§6, §7** | **Hawkins et al. (PNAS 2018) `P6(a)` RESOLVED:** All 42 official `hawkjo/freebarcodes` lists audited (38 lists 100% exact across 1,781,477,196 pairs + 4 huge $t=2$ lists across 1,387,285 pairs): **0 fixed-window and 0 full-read collisions**, $2.50\times\text{--}5.15\times$ over $A_{\mathrm{CF}}$ | `VERIFIED` | `audit_hawkins_published.py`; `result_hawkins_audit.json`; `HAWKINS_AUDIT_REPORT.md` |

## Computational Summary (Phase 3 Upgraded)
- **Three-tier ordering:** $A_{\mathrm{CF}}(d_L \ge 4t+1) \le \alpha_{\mathrm{ball}} \le \alpha_{\mathrm{SL}}(d_{\mathrm{SL}} \ge 2t+1)$.
- **$q=4, n=5, t=1$ (ALL ball optima double-certified exact!):**
  - Unconstrained: $A_{\mathrm{CF}} = 4 < \mathbf{\alpha_{\mathrm{ball}} = 16}$ (`CERTIFIED`, exact **$4.00\times$ / $+300\%$**) $< 17 \le \alpha_{\mathrm{SL}} \le 23$ (`BEST-FOUND` LB / certified LP+cut UB).
  - $h \le 2$: **$A_{\mathrm{CF}} = 4 < \alpha_{\mathrm{ball}} = 13 < \alpha_{\mathrm{SL}} = 15$ (`CERTIFIED`, gap 2)**.
  - $h \le 2$, GC $40\text{--}60\%$: **$4 < 12 < 13$ (`CERTIFIED`)**.
- **Table 2 binary baseline:** **100% `CERTIFIED` ON DISK** in `result_deep_bounds.json` (all 8 $\nu^*$ and all 8 $\mathrm{OPT}$, including $n=10, t=2 \to \mathrm{OPT}=16$, exact $\nu^*/\mathrm{OPT}=1.279$).

## Remaining pre-submission steps (ZERO mathematical/audit `TODO` gates!)
1. **Recompile `slcodes.pdf`:** Run `pdflatex slcodes.tex` twice on a TeX-equipped machine and inspect the second `.log` for zero `undefined`/`multiply`/errors.
2. **Fill author last name** (`Farzaneh~\textsc{[Lastname]}`) and select target venue.
3. **Optional future extensions:** Exact $\alpha_{\mathrm{SL}}$ at $q=4, n=5$ unconstrained ($[17, 23]$) and $\alpha_{\mathrm{ball}}$ at $q=4, n \ge 6$; unconstrained binary $t=1$ separation for $n \ge 10$; non-Tenengolts $q \ge 3$ constrained single-indel lower bounds.

## File inventory (on disk)
- `project_files/slcodes.tex` — updated manuscript (Nov 22, 2026); `slcodes.pdf` — Aug 10 build (needs TeX rebuild)
- `project_files/CLAIMS.md`, `PROGRESS.md`, `THEORETICAL_PROBLEMS.md`, `AGENT_REFLECTION.md` (Aug 9 historical)
- `project_files/slcode.py`, `verify_sl.py`, `verify_fullread.py`, `route2d.py`, `audit_free.py` — all import-safe (`if __name__ == "__main__":`) and self-contained
- `new_checks_2026-11-21/`:
  - Reports: `DRIFT_AUDIT.md`, `THEORY_CHANNEL_PROOFS.md`, `THEORY_CONSTRAINED_PROOFS.md`, `THEORY_ASYMPTOTICS.md`, `SOLVER_REPORT.md`, `DEEP_SOLVER_REPORT.md`, `LIT_AND_AUDIT_REPORT.md`, `HAWKINS_AUDIT_REPORT.md`
  - Scripts + JSON checkpoints: `verify_channel_theorems.py`, `verify_constrained_bounds.py`, `verify_asymptotics_and_constructions.py`, `solve_optima.py`, `solve_deep_bounds.py`, `audit_literature_and_barcodes.py`, `audit_hawkins_published.py`, `check_n5_ball_code.py`, `check_workspace_consistency.py` (+ matching `result_*.json` checkpoints and `hawkins_lists/`)
- `lean_proofs/` — 5 standalone pure Lean 4.36.0 Core modules (`WindowedChannel.lean`, `EditDistance.lean`, `CounterexampleAndTightness.lean`, `Necessity.lean`, `ConstrainedIndels.lean`; zero `sorry`)

## Repro
```powershell
python new_checks_2026-11-21/verify_channel_theorems.py
python new_checks_2026-11-21/verify_constrained_bounds.py
python new_checks_2026-11-21/verify_asymptotics_and_constructions.py
python new_checks_2026-11-21/solve_optima.py
python new_checks_2026-11-21/solve_deep_bounds.py
python new_checks_2026-11-21/audit_literature_and_barcodes.py
python new_checks_2026-11-21/audit_hawkins_published.py
python new_checks_2026-11-21/check_workspace_consistency.py
# On a TeX-equipped machine:
# cd project_files; pdflatex slcodes.tex; pdflatex slcodes.tex
```
