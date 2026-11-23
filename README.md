# `slcodes` / Error Correction Project Archive — 2026-11-21 (Revised & Verified)

## Contents

| Path | What it is |
|---|---|
| `AGENTS.md` | Workspace rules and research discipline for agents |
| `WHAT_WE_LEARNED.md` | Consolidated verified results, open problems, method lessons, and caveats |
| `project_files/` | Manuscript (`slcodes.tex`, revised Nov 21; `slcodes.pdf`, Aug 10 build), synchronized `CLAIMS.md`, `PROGRESS.md`, `THEORETICAL_PROBLEMS.md`, historical `AGENT_REFLECTION.md`, and import-safe legacy Python scripts (`slcode.py`, `verify_sl.py`, `verify_fullread.py`, `route2d.py`, `audit_free.py`) |
| `new_checks_2026-11-21/` | Full Nov 21 forensic audit (`DRIFT_AUDIT.md`), four complete proof/solver/audit reports (`THEORY_CHANNEL_PROOFS.md`, `THEORY_CONSTRAINED_PROOFS.md`, `SOLVER_REPORT.md`, `LIT_AND_AUDIT_REPORT.md`), pure Python 3.12 verification/solver/audit scripts + JSON checkpoints (`result_*.json`), and workspace consistency checker (`check_workspace_consistency.py`) |
| `lean_proofs/WindowedChannel.lean` | Zero-`sorry` pure Lean 4 Core formalization of 4 core theorems (Thm 1, full-read prefix criterion, decoder ordering, metric-sandwich sufficiency of $d_L \ge 4t+1$); not re-compiled on this host (`lean` absent) |
| `.agents/skills/` | Workspace skills for coding theory proofs, MILP/LP bounds, audits, Lean 4, and LaTeX hygiene |

## Archive Provenance & Remaining Missing Legacy Files

- **All mathematical errata from the August 9–10 draft have been resolved and fixed in `project_files/slcodes.tex`, `CLAIMS.md`, `PROGRESS.md`, `THEORETICAL_PROBLEMS.md`, and `WHAT_WE_LEARNED.md`** (see `new_checks_2026-11-21/DRIFT_AUDIT.md` for the full itemized log):
  1. Erroneous general-$t$ `d_L >= 2t+3` replaced by proved, universally tight **Theorem B (`d_L >= 4t+1`)** plus new **Theorems C–E** (`d_SL >= 3t+1`, DP-box, $O(nt^3)$ exact collision DP).
  2. Erroneous `n=5` three-tier `6, certified` / `+50%` replaced by certified $A_{\mathrm{CF}} = 4$ vs. $16 \le \alpha_{\mathrm{ball}} \le 31$ ($\ge 4.00\times$ / $+300\%$) and **three double-certified strict optimal separations** $A_{\mathrm{CF}} < \alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$ (`SOLVER_REPORT.md`).
  3. Former Conjecture 1 and full-read soundness both **proved for all $(q, n, t)$** (`THEORY_CHANNEL_PROOFS.md`).
  4. Exponential spectral gap and `(2,1)` degeneracy in Corollary 1 (`cor:theta`) exposed and **fixed** via safe deletions and exact LP limit $C^*_{q,h} = (q-1-p_h)^{-1}$ (`THEORY_CONSTRAINED_PROOFS.md`).
  5. Inverted Table 1 `n=10, t=2` ratio (`>= 1.28` $\to$ `1.08–1.28`, exact `1.279` using published OEIS A057591 `OPT=16`), inverted `prop:lp` "sub-sum" restriction proof, and `AACAC`/`ACGAA` prose errors all fixed.
  6. Legacy scripts (`verify_fullread.py`, `route2d.py`, `audit_free.py`) fixed to be import-safe (`if __name__ == "__main__":`) and self-contained (`route2d.py` no longer depends on missing `route2c.py`).
- **Build caveat:** `pdflatex` and `lean` are not installed on this host, so `project_files/slcodes.pdf` is still the August 10 build (recompile `project_files/slcodes.tex` twice with `pdflatex` on a TeX-equipped machine).
- **Still absent from the original August–October sessions:**
  - `del_lp.py`, `strengthen.py`, `milp10.log` (the August HiGHS fractional LP values $\nu^*$ and $<0.1\%$ cutting-plane summary in Table 1 are preserved with transparent attribution; all integer optima and all missing `verify.py` / `exp_sizes.py` / `route2{,b,c}.py` checks have been replaced by self-contained scripts + JSON checkpoints in `new_checks_2026-11-21/`).
  - `framecodes` v0.1.0 package and `RESEARCH_NOTES_construction.md` (not part of the `slcodes.tex` manuscript).
- **Remaining external `TODO` gates:**
  - Paywalled full texts of Clarke & Ferreira (AFRICON 2004; *SAIEE Africa Research Journal* 97(2):146–150, 2006) for verbatim LDD comparison.
  - Auditing Hawkins et al.'s (PNAS 2018) actual published `barcodes*.txt` files from `hawkjo/freebarcodes`.
