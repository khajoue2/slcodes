# `slcodes` / Error Correction Project Archive — 2026-11-22 (Phase 3 Complete & Verified)

## Contents

| Path | What it is |
|---|---|
| `AGENTS.md` | Workspace rules and research discipline for agents |
| `WHAT_WE_LEARNED.md` | Consolidated verified results, open problems, method lessons, and caveats |
| `project_files/` | Manuscript (`slcodes.tex`, revised Nov 22; `slcodes.pdf`, Aug 10 build), synchronized `CLAIMS.md` (**0 open `TODO` rows**), `PROGRESS.md`, `THEORETICAL_PROBLEMS.md`, historical `AGENT_REFLECTION.md`, and import-safe legacy Python scripts (`slcode.py`, `verify_sl.py`, `verify_fullread.py`, `route2d.py`, `audit_free.py`) |
| `new_checks_2026-11-21/` | Forensic drift audit (`DRIFT_AUDIT.md`), seven complete proof/solver/audit reports (`THEORY_CHANNEL_PROOFS.md`, `THEORY_CONSTRAINED_PROOFS.md`, `THEORY_ASYMPTOTICS.md`, `SOLVER_REPORT.md`, `DEEP_SOLVER_REPORT.md`, `LIT_AND_AUDIT_REPORT.md`, `HAWKINS_AUDIT_REPORT.md`), pure Python 3.12 verification/solver/audit scripts + JSON checkpoints (`result_*.json`), downloaded Hawkins lists (`hawkins_lists/`), and workspace consistency checker (`check_workspace_consistency.py`) |
| `lean_proofs/` | Five standalone zero-`sorry` pure Lean 4.36.0 Core modules (`WindowedChannel.lean`, `EditDistance.lean`, `CounterexampleAndTightness.lean`, `Necessity.lean`, `ConstrainedIndels.lean`) machine-checking core channel, counterexample, tightness, necessity, and constrained-indel theorems |
| `src/`, `results/` | Production assay whitelist audit & minimal-churn repair toolkit (`src/whitelist_audit/`, `src/whitelist_cli.py`, `src/test_whitelist_audit.py`), supplementary verification scripts (`verify_cf_ldd.py`, `audit_deployed.py`, `generate_whitelists.py`), and JSON/TSV audit checkpoints (`results/whitelist_audits/`) |
| `data/whitelist_cache/` | Cached public assay barcode whitelists (10x Genomics 3' v2/v3/v4, BD Rhapsody, SPLiT-seq, inDrop, Quartz-Seq2, PIP-seq) fetched via `whitelist_cli.py` |
| `.agents/skills/` | Workspace skills for coding theory proofs, MILP/LP bounds, audits, Lean 4, and LaTeX hygiene |

## Assay Whitelist Audit & Minimal-Churn Repair Toolkit (`whitelist_audit`)

Pure Python 3.12 stdlib CLI and library (`src/whitelist_cli.py`, `src/whitelist_audit/`) for auditing commercial or custom DNA barcode whitelists across **all four decoder tiers simultaneously** (Hamming $d_H \le 2t$, isolated Levenshtein $d_L \le 2t$, full-read $d_{\mathrm{SL}} \le 2t$, fixed-window $\mathcal{B}_t$ overlap, and silent window-only failures where $d_{\mathrm{SL}} \ge 2t+1$ yet $\mathcal{B}_t$ collides) alongside biological/chemistry QC (homopolymers, GC bounds, forbidden motifs, self-revcomp stems, flanking bleed-through), then computing minimal-churn removals and synthesizing independently verified safe drop-in replacements.

### Quickstart

```powershell
# List all 22 built-in public assay presets (10x v1-v4/5'v3/ATAC/Multiome, BD, SPLiT-seq, inDrop, Quartz-Seq2, PIP-seq, Hawkins)
python src/whitelist_cli.py list-presets

# Audit + minimal-churn repair on 10x GEM-X 3' v4 (or 10x-3p-v2, 10x-3p-v3, or any local .txt/.txt.gz/.tsv/.csv/.json)
python src/whitelist_cli.py repair 10x-3p-v4 -o results/whitelist_audits/my_10x_v4 --bio-profile 10x --target-channel windowed --workers 4

# Forensic check on specific barcodes
python src/whitelist_cli.py check-pair AAACGTAAGCATTAAC AAACGTAAGCATTACG --t 1 --bio-profile 10x

# Run the self-verification suite
python src/test_whitelist_audit.py
```

### Verified Assay Whitelist Audits (`t = 1`, from `results/whitelist_audits/*/audit_report.json`)

| Whitelist | Tested ($n$) | Bio Flags | Hamming ($d_H \le 2$) | Isolated ($d_L \le 2$) | Full-Read ($d_{\mathrm{SL}} \le 2$) | Fixed-Window ($\mathcal{B}_1$) | Silent Window-Only | Minimal-Churn Repair |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `quartzseq2` | 1,536 (15bp) | 0 | 0 (0.00%) | 0 (0.00%) | 0 (0.00%) | 0 (0.00%) | 0 (0.00%) | 1,536 kept, 0 churn |
| `bd-cls1` | 97 (9bp) | 7 | 0 (0.00%) | 2 (4.12%) | 37 (49.48%) | 39 (49.48%) | 2 (4.12%) | 71 kept + 26/26 verified swaps |
| `splitseq-r1` | 96 (8bp) | 0 | 0 (0.00%) | 9 (18.75%) | 91 (87.50%) | 96 (88.54%) | 5 (10.42%) | 55 kept + 41/41 verified swaps |
| `indrop-bc2` | 384 (8bp) | 0 | 115 (46.09%) | 173 (63.54%) | 1,056 (99.74%) | 1,232 (100.00%) | 176 (60.16%) | 132 kept + 84 verified swaps (216 total) |
| `10x-3p-v2` (50K sample) | 50,000 (16bp) | 0 (`10x`) | 23,489 (61.08%) | 30,754 (70.88%) | 62,678 (91.43%) | 67,629 (92.78%) | 4,951 (17.69%) | 26,220 kept + 25/25 verified swaps |
| `10x-3p-v3` (50K sample) | 50,000 (16bp) | 0 (`10x`) | 8,363 (28.30%) | 11,048 (35.58%) | 27,642 (66.44%) | 30,415 (69.66%) | 2,773 (10.38%) | 34,226 kept + 25/25 verified swaps |
| `10x-3p-v4` (50K sample) | 50,000 (16bp) | 0 (`10x`) | 8,952 (29.91%) | 11,122 (35.73%) | 23,533 (60.05%) | 25,994 (63.57%) | 2,461 (9.29%) | 35,767 kept + 25/25 verified swaps |

## Archive Provenance & Phase 1–3 Resolution Summary

- **All mathematical errata from the August 9–10 draft AND all external `TODO` gates have been completely resolved and synchronized across `project_files/slcodes.tex`, `CLAIMS.md`, `PROGRESS.md`, `THEORETICAL_PROBLEMS.md`, and `WHAT_WE_LEARNED.md`:**
  1. **Channel sufficiency & Clarke–Ferreira (`P2(b)` RESOLVED):** Erroneous `d_L >= 2t+3` replaced by proved, universally tight **Theorem B (`d_L >= 4t+1`, crediting Clarke–Ferreira Prop. 3 for pure-indel $4s+1$ and extending to full edits + tightness)**, **Proposition 1** (verbatim comparison with open-access *SAIEE Africa Research Journal* 2006 $\mathrm{LD}_d$: exact at $s=1$ for pure indels, strictly conservative at $s \ge 2$), and **Theorems C–E** (`d_SL >= 3t+1`, DP-box, $O(nt^3)$ exact collision DP).
  2. **Asymptotic three-tier theory (`P3(b)` SOLVED):** New **Theorems F, G, H** (`THEORY_ASYMPTOTICS.md`, `result_asymptotics.json`) establish the universal sandwich $1 \le \alpha_{\mathrm{SL}}/\alpha_{\mathrm{ball}} \le q^t$, sharp length-$(2t+1)$ constant-suffix lifting ($s_t = 1^t 0^{t+1}$, giving $\alpha_{\mathrm{ball}} = \Theta_{q,t}(\alpha_{\mathrm{SL}}) = \Theta_{q,t}(A_t^{\mathrm{edit}})$), and unbounded separation $\alpha_{\mathrm{ball}}/A_{\mathrm{CF}} = \Omega_{q,t}(\ln n) \to \infty$ for all $q \ge 2, t \ge 1$ (plus explicit binary $t=1$ $\Omega(n)$ lifted VT code).
  3. **Double-certified exact optima & binary refutation (`P3(a')`, `P3(c)`):** Replaced erroneous `n=5` three-tier `6` / `+50%` with **double-certified exact DNA optima** at $q=4, n=5, t=1$ ($A_{\mathrm{CF}} = 4 < \alpha_{\mathrm{ball}} = 16 < 17 \le \alpha_{\mathrm{SL}} \le 23$, exact $4.00\times$ / $+300\%$ unconstrained; $4 < 13 < 15$ for $h\le 2$; $4 < 12 < 13$ for $h\le 2$, GC $40\text{--}60\%$), **refuted** unconstrained binary coincidence at $q=2, n=12, t=2$ ($\alpha_{\mathrm{ball}} = 7 < \alpha_{\mathrm{SL}} = 8$, plus 3 constrained binary separations), and **100% dual-certified all 8 Table 2 binary LPs $\nu^*$ and exact $\mathrm{OPT}(10,2)=16$** on disk (`DEEP_SOLVER_REPORT.md`, `result_deep_bounds.json`) — eliminating reliance on missing `del_lp.py`!
  4. **Hawkins et al. (PNAS 2018) published lists (`P6(a)` RESOLVED):** Audited all 42 official `hawkjo/freebarcodes` lists (187,888 barcodes; 38 lists verified 100% exact across 1,781,477,196 pairs + 4 huge $t=2$ lists across 1,387,285 pairs): **0 fixed-window and 0 full-read collisions** (`HAWKINS_AUDIT_REPORT.md`, `result_hawkins_audit.json`).
  5. **Constrained indel capacity & $2\times$ binary VT bound:** Fixed exponential spectral gap and `(2,1)` degeneracy in Corollary 2 via safe deletions and exact LP limit $C^*_{q,h} = (q-1-p_h)^{-1}$, and halved the binary $h \ge 2$ gap via Varshamov–Tenengolts cosets ($2.764\times \to 1.382\times$ at $h=2$; $2.221\times \to 1.110\times$ at $h=3$).
  6. **Script hygiene:** All scripts in `project_files/` and `new_checks_2026-11-21/` are import-safe (`if __name__ == "__main__":`) and pure Python 3.12 stdlib.
- **Build caveat:** `pdflatex` and `lean` are not installed on this Windows host, so `project_files/slcodes.pdf` is still the August 10 build (recompile `project_files/slcodes.tex` twice with `pdflatex` on a TeX-equipped machine).
- **Historical absent files (no longer needed for any manuscript claim):** `del_lp.py`, `strengthen.py`, `milp10.log` (all Table 2 LP values and $\mathrm{OPT}(10,2)=16$ are now fully re-certified on disk in `solve_deep_bounds.py` / `result_deep_bounds.json`); `framecodes` v0.1.0 and `RESEARCH_NOTES_construction.md` (not part of the `slcodes.tex` manuscript).
