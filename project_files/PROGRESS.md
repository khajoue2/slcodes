# SL Barcode Codes — Progress Log

_Last updated: 2026-11-21 (synchronized with revised `slcodes.tex`, `CLAIMS.md`, and `new_checks_2026-11-21/` checkpoints)_

## Status: Revised manuscript (`project_files/slcodes.tex`) — all core channel, constrained-capacity, and separation theorems proved and checkpointed on disk.
_(Note: `pdflatex` and `lean` are not installed on this host, so `project_files/slcodes.pdf` remains the August 10 build until `slcodes.tex` is recompiled on a TeX-equipped machine.)_

## What is DONE, PROVED, and VERIFIED (1-to-1 with `slcodes.tex` & `CLAIMS.md`)

| Ref (`slcodes.tex`) | Claim | Status | Evidence |
|---|---|---|---|
| **Thm. 1** (`thm:ball`) | Ball disjointness $\iff$ zero-error window decodability | `PROVED` | §2; `lean_proofs/WindowedChannel.lean` |
| **Thm. 2** (`thm:readball-id`) | $p \in \mathcal{B}_t(w) \iff d_{\mathrm{SL}}(w,p) \le t$; $\mathrm{FreeDiv} = d_{\mathrm{SL}}$ on $\Sigma_q^n \times \Sigma_q^n$ | `PROVED` + `VERIFIED` | §2; `result_channel_theorems.json`; `result_audits.json` (558,944+ pairs) |
| **Thm. 3 & Cor. 1** (`thm:fullread`, `cor:bb-decoder`) | Full-read unambiguity $\iff$ prefix-incompatible $\iff d_{\mathrm{SL}} \ge 2t+1$ (all $q,t$, any lengths); metric-free BB decoder proof | `PROVED` + `VERIFIED` | §3.1; `result_channel_theorems.json` ($>8.7\times 10^5$ equal + $10{,}524$ unequal + $195{,}446$ BB checks) |
| **Thm. 4 / Thm. A** (`thm:necessity`) | Decoder ordering & universal necessity: disjoint $\mathcal{B}_t \implies d_{\mathrm{SL}} \ge 2t+1$ (one-way; resolves former Conj. 1) | `PROVED` + `VERIFIED` | §3.1; `result_channel_theorems.json` |
| **Thm. 5 & Lem. 1** (`thm:counterexample`, `lem:fourbranch`) | $d_{\mathrm{SL}} \ge 2t+1$ insufficient under windows (`ACAC`/`CGAA` $\to$ `ACGA` at $n=4$, `AACAC`/`ACGAA` $\to$ `AACGA` at $n=5$, exact $n_{\min}(q,t)$); four-branch lemma proves all failures are two net-insertion truncations | `PROVED` + `VERIFIED` | §3.2; `verify_sl.py`; `result_channel_theorems.json` |
| **Thm. 6 / Thm. B** (`thm:4t1`) | Metric sandwich; tight $d_L \ge 4t+1$ sufficiency (replaces wrong $2t+3$) with universal tightness $\min(n,4t)$; exact $A_{\mathrm{CF}}(q,4t+1,t)=q$ and $A_{\mathrm{CF}}(q,5,1\mid h\le 2)$ | `PROVED` + `VERIFIED` | §3.3; `result_channel_theorems.json`; `WindowedChannel.lean` |
| **Thm. 7–9 / Thms. C–E** (`thm:3t1`–`thm:dpexact`) | Tight $d_{\mathrm{SL}} \ge 3t+1$ (tight at $3t$ for $q\ge 3, n\ge 4t$); $O(n^2)$ DP-box $d_{\mathrm{box},t} \ge 2t+1$ dominating both; exact $O(nt^3)$ alphabet-independent collision DP & $t\ge 2$ $\delta_{\mathrm{win}}$ split | `PROVED` + `VERIFIED` | §3.3; `result_channel_theorems.json` |
| **Lem. 2–5, Prop. 1** (`lem:ballsize`–`prop:spectral-bug`) | Classical run lemmas ($\lvert D_1(x)\rvert=r(x)$, $r(x)\ge\lceil n/h\rceil$, $\text{maxrun}\le h \Rightarrow \le 2h$ tight), transfer matrix $M_{q,h}$, exponential gap of naive $S_q(n-1,2h)$ bound & $(2,1)$ degeneracy, $h=1$ binomial law & exact vertex degrees | `PROVED` + `VERIFIED` | §4; `verify_constrained_bounds.py`; `result_constrained_bounds.json` |
| **Thm. 10–12, Cor. 2, Prop. 2** (`thm:safe-elem`–`prop:t-ge-2-gc`) | Elementary safe-deletion bound ($h\ge 2$); exact LP limit $C^*_{q,h} = (q-1-p_h)^{-1}$; corrected $\Theta(\lvert S_q(n,h)\rvert/n)$ for $(q,h)\ne(2,1)$ ($1.415\times$ ratio at $q=4,h=2$); $t\ge 2$ $O(\lvert S\rvert/n^t)$ & balanced GC windows | `PROVED` + `VERIFIED` | §4; `result_constrained_bounds.json` |
| **Prop. 3** (`prop:lp`) | General-$t$ constrained LP dominance (fixed restriction proof + typicality-split dual feasibility) | `PROVED` | §5; `THEORY_CONSTRAINED_PROOFS.md` §4 |
| **Thm. 13** (`thm:separation`) | Three independently double-certified strict separations $A_{\mathrm{CF}} < \alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$: $(3,6,1)$ unc. ($4<15<16$), $(4,5,1,h\le 2,\text{GC }40\text{--}60\%)$ ($4<12<13$), $(3,8,1,h\le 1)$ ($3<11<13$) | `CERTIFIED` | `solve_optima.py`; `result_optima.json` |
| **Table 3** (`tab:audits`) | Empirical audits of 52 greedy $d_{\mathrm{SL}}\ge 2t+1$ DNA barcode sets ($n=5\text{--}10$, $t\in\{1,2\}$): 0 full-read collisions vs. $4.2\%\text{--}44.0\%$ affected in bio-filtered $t=1$ plates & $66.7\%\text{--}100\%$ at $t=2$ | `VERIFIED` | `audit_literature_and_barcodes.py`; `result_audits.json` |

## Corrected Computational Summary (replacing stale Aug 9 prose)
- **Three-tier ordering (by code size):** $A_{\mathrm{CF}}(d_L \ge 4t+1) \le \alpha_{\mathrm{ball}} \le \alpha_{\mathrm{SL}}(d_{\mathrm{SL}} \ge 2t+1)$.
- **$q=4, n=5, t=1$ (fixed from erroneous `6` / `+50%`):**
  - Unconstrained: $A_{\mathrm{CF}} = 4$ (`CERTIFIED`), $16 \le \alpha_{\mathrm{ball}} \le 31$ (`BEST-FOUND` / certified LP UB; $\ge 4.00\times$ / $+300\%$ over $A_{\mathrm{CF}}$), $\alpha_{\mathrm{SL}} \ge 17$.
  - $h \le 2$: $A_{\mathrm{CF}} = 4$ (`CERTIFIED`), $13 \le \alpha_{\mathrm{ball}} \le 26$, $\alpha_{\mathrm{SL}} \ge 15$.
  - $h \le 2$, GC $40\text{--}60\%$: **$4 < 12 < 13$ (`CERTIFIED`)**.
- **Table 1 binary baseline:** Re-certified in `result_optima.json` ($t=1, n\le 8$: 10, 16, 30; $t=2, n\le 9$: 4, 5, 7, 11; $n=10, t=2 \ge 16$), explicitly citing Sloane (2002) / OEIS A000016 & A057591 / Butenko et al. (2002). Fixed backwards $n=10$ ratio (`>= 1.28` $\to$ `1.08–1.28`, exact `1.279` using published OPT $= 16$).

## OPEN / TODO before submission
1. **Clarke–Ferreira (2004, 2006) full texts (`TODO`, paywalled):** Obtain AFRICON 2004 and *SAIEE Africa Research Journal* 97(2):146–150 (2006) to compare LDD verbatim against $\mathcal{B}_t$-disjointness.
2. **Hawkins et al. (2018) published `freebarcodes` lists (`TODO`):** Download `barcodes*.txt` from `hawkjo/freebarcodes` and audit.
3. **Certify remaining `†` optima:** Exact $\alpha_{\mathrm{ball}}$ at $q=4, n=5$ (unconstrained $[16, 31]$ and $h\le 2$ $[13, 26]$) and $n=6$.
4. **Recompile `slcodes.pdf` & type-check `WindowedChannel.lean`:** Run `pdflatex` twice (and `lean`) on a host with TeX/Lean installed.
5. **Fill author last name** (`Farzaneh~\textsc{[Lastname]}`) and select target venue.

## File inventory (on disk)
- `project_files/slcodes.tex` — updated manuscript (Nov 21, 2026); `slcodes.pdf` — Aug 10 build (needs TeX rebuild)
- `project_files/CLAIMS.md`, `PROGRESS.md`, `THEORETICAL_PROBLEMS.md`, `AGENT_REFLECTION.md` (Aug 9 historical)
- `project_files/slcode.py`, `verify_sl.py`, `verify_fullread.py`, `route2d.py`, `audit_free.py` — all import-safe (`if __name__ == "__main__":`) and self-contained
- `new_checks_2026-11-21/`:
  - `DRIFT_AUDIT.md`, `THEORY_CHANNEL_PROOFS.md`, `THEORY_CONSTRAINED_PROOFS.md`, `SOLVER_REPORT.md`, `LIT_AND_AUDIT_REPORT.md`
  - `verify_channel_theorems.py` + `result_channel_theorems.json`
  - `verify_constrained_bounds.py` + `result_constrained_bounds.json`
  - `solve_optima.py` + `result_optima.json`
  - `audit_literature_and_barcodes.py` + `result_audits.json`
  - `check_n5_ball_code.py` + `result_check_n5_ball_code.json` + `slcode.py`
  - `check_workspace_consistency.py` (static LaTeX, JSON-to-table, stale-claim, and import-safety verifier)
- `lean_proofs/WindowedChannel.lean` — pure Lean 4 Core formalization of 4 core theorems (not re-compiled on this host)

## Repro
```powershell
python new_checks_2026-11-21/verify_channel_theorems.py
python new_checks_2026-11-21/verify_constrained_bounds.py
python new_checks_2026-11-21/solve_optima.py
python new_checks_2026-11-21/audit_literature_and_barcodes.py
python new_checks_2026-11-21/check_workspace_consistency.py
# On a TeX-equipped machine:
# cd project_files; pdflatex slcodes.tex; pdflatex slcodes.tex
```
