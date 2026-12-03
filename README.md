# `slcodes` / Error Correction Project Archive — 2026-12-03 (Integrated & Refereed)

## Contents

| Path | What it is |
|---|---|
| `AGENTS.md`, `CLAUDE.md`, `.gitignore` | Workspace rules/guardrails, tool commands, and Git ignore rules (reference PDFs under `reference_papers/` stay local and untracked) |
| `WHAT_WE_LEARNED.md` | Consolidated verified results, open problems, method lessons, and caveats |
| `project_files/` | Manuscript (`slcodes.tex`, author Farzaneh Khajouei, 30 complete self-contained proofs; `slcodes.pdf`), synchronized `CLAIMS.md` (**38 rows, 0 open `TODO` rows**), `PROGRESS.md`, `THEORETICAL_PROBLEMS.md`, `AGENT_REFLECTION.md`, and import-safe legacy Python scripts (`slcode.py`, `verify_sl.py`, `verify_fullread.py`, `route2d.py`, `audit_free.py`) |
| `new_checks_2026-11-21/` | Forensic drift audit (`DRIFT_AUDIT.md`), ten complete proof/solver/audit reports (`THEORY_*.md`, `*_REPORT.md`), pure Python 3.12 verification/solver/audit scripts + 10 JSON checkpoints (`result_*.json`), downloaded Hawkins lists (`hawkins_lists/`), workspace consistency checker (`check_workspace_consistency.py`), AND refereed December swarm breakthroughs under `swarm_2026-12-01/` (`sl_n5`, `binary_n10`, `ball_n6`, `qary_gap`, `lit_synthesis`, `referee/`) |
| `lean_proofs/` | Seven standalone zero-`sorry` pure Lean 4.36.0 Core modules (`WindowedChannel.lean`, `EditDistance.lean`, `CounterexampleAndTightness.lean`, `Necessity.lean`, `ConstrainedIndels.lean`, `ChannelCriteria.lean`, `LiftingAndSafeDel.lean`), pinned via `lean-toolchain` (`leanprover/lean4:v4.36.0`) with `lean_proofs/README.md` |
| `src/`, `results/` | Production assay whitelist audit & minimal-churn repair toolkit (`src/whitelist_cli.py`, `src/whitelist_audit/`, optional GPU/NumPy `accel.py`, `src/test_whitelist_audit.py`), design-rule & candidate tools (`src/verify_design_rules.py`, `src/design_capacity_gpu.py`), supplementary verification scripts, and JSON/TSV checkpoints (`results/whitelist_audits/`, `results/whitelist_audits_gpu/`, `results/design_candidates_2026-12-01/`) |
| `data/whitelist_cache/` | Cached public assay barcode whitelists (10x Genomics 3' v2/v3/v4, BD Rhapsody, SPLiT-seq, inDrop, Quartz-Seq2, PIP-seq) fetched via `whitelist_cli.py` |
| `.agents/skills/` | Eight synchronized workspace skills + five reference guides for coding theory proofs, MILP/LP/SDP bounds, audits, Lean 4.36.0, and LaTeX hygiene |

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
| `10x-3p-v2` (full, GPU `accel.py`) | 737,280 (16bp) | 0 (`10x`) | 5,130,048 (100.00%) | 6,673,214 (100.00%) | 13,620,992 (100.00%) | 14,694,741 (100.00%) | 666,720 (90.43%) | `summary_report.json` (`results/whitelist_audits_gpu/`) |

## Archive Provenance & Phase 1–4 Resolution Summary

- **All mathematical errata from the August 9–10 draft, all external `TODO` gates, and all Phase 4 Levenshtein extensions & open-problem tasks have been completely resolved and synchronized across `project_files/slcodes.tex`, `CLAIMS.md`, `PROGRESS.md`, `THEORETICAL_PROBLEMS.md`, and `WHAT_WE_LEARNED.md`:**
  1. **Channel sufficiency & Clarke–Ferreira (`P2(b)` RESOLVED):** Erroneous `d_L >= 2t+3` replaced by proved, universally tight **Theorem B (`d_L >= 4t+1`, crediting Clarke–Ferreira Prop. 3 for pure-indel $4s+1$ and extending to full edits + tightness)**, **Proposition 1** (verbatim comparison with open-access *SAIEE Africa Research Journal* 2006 $\mathrm{LD}_d$: exact at $s=1$ for pure indels, strictly conservative at $s \ge 2$), and **Theorems C–E** (`d_SL >= 3t+1`, DP-box, $O(nt^3)$ exact collision DP).
  2. **Windowed sphere-packing limits, constrained lifting, & explicit $t=1$ VT codes (`THEORY_ASYMPTOTICS.md`, `THEORY_WINDOWED_BOUNDS.md`):** **Theorems F–H & W.1–W.8** establish the universal sandwich $1 \le \alpha_{\mathrm{SL}}/\alpha_{\mathrm{ball}} \le q^t$, exact closed-form $|\mathcal{B}_1(w)|$ and exact windowed LP limits $1/(3(q-1))$ ($3\times$ tighter, proving $\limsup \alpha_{\mathrm{ball}}(2,n,1)/A_1^{\mathrm{edit}}(2,n) \le 2/3$) and $1/c_t(q)$, constrained $S_q(n,h)$ windowed UBs (exact $h=1$ limit; DNA $(4,2)$ $0.1265$), complete constant-suffix lifting and unbounded separation $\alpha_{\mathrm{ball}}/A_{\mathrm{CF}} = \Omega(\ln n) \to \infty$ both unconstrained and over every $S_q(n,h)$ with $(q,h)\ne(2,1), t\ge 1$, and a $2\times$-sharper adaptive 2-bit binary VT code (plus DNA $q=4$ counterpart) with zero boundary loss in $S_2(n,h)$ ($h\ge 2$, attaining exact optima $6, 10$ at $n=9,11$).
  3. **Double-certified optimal separations, SDP bounds, & binary $t{=}1,2$ refutations (`SOLVER_REPORT.md`, `DEEP_SOLVER_REPORT.md`, `OPEN_PROBLEMS_SOLVER_REPORT.md`, `swarm_2026-12-01/`):** Certified **exact $\alpha_{\mathrm{SL}}(4,5,1) = 17$** ($4 < 16 < 17$ all three tiers exact at $q=4,n=5,t=1$; $4 < 13 < 15$ for $h\le 2$; $4 < 12 < 13$ for $h\le 2$, GC $40\text{--}60\%$), **resolved unconstrained binary $t=1$ separation at $q=2, n=10, t=1$ ($\alpha_{\mathrm{ball}} = 26 < 27 \le \alpha_{\mathrm{SL}} \le 43$)** via C99 Tomita MCS (`bbmc_certify_n10.c`) + audited GPU RDS, tightened $q=4, n=6, t=1$ via pure-stdlib exact-integer Schrijver $\vartheta'$ SDPs to **$44 \le \alpha_{\mathrm{ball}} \le 62$ ($\ge 5.500\times$) unc. / $37 \le \alpha_{\mathrm{ball}} \le 54$ ($\ge 4.625\times$) $h\le 2$** over double-certified exact $A_{\mathrm{CF}}(4,6,1) = 8$, refuted unconstrained binary coincidence at $q=2, n=12, t=2$ ($7 < 8$, plus 3 constrained binary separations), and **100% dual-certified all 8 Table 2 binary LPs $\nu^*$, exact $\mathrm{OPT}(10,2)=16$, and full-$N\times N$ Cholesky-certified Lovász $\vartheta$ / Schrijver $\vartheta'$ SDPs ($n=6..10, t=2$: exact floor $4,5,7,11$ at $n=6..9$, yet $\vartheta(G_2(\{0,1\}^{10})) \ge 17.112 > 16$)** on disk.
  4. **Hawkins et al. (PNAS 2018) published lists (`P6(a)` RESOLVED):** Audited all 42 official `hawkjo/freebarcodes` lists (187,888 barcodes; 38 lists verified 100% exact across 1,781,477,196 pairs + 4 huge $t=2$ lists across 1,387,285 pairs): **0 fixed-window and 0 full-read collisions** (`HAWKINS_AUDIT_REPORT.md`, `result_hawkins_audit.json`).
  5. **General-$t$ constrained Levenshtein capacity, D-VT audit, & $q$-ary small-$n$ barrier (`THEORY_CONSTRAINED_PROOFS.md`, `THEORY_LEVENSHTEIN_EXTENSIONS.md`, `swarm_2026-12-01/qary_gap/`):** Fixed exponential spectral gap and $(2,1)$ degeneracy via safe deletions; proved sharp distance-3 safe $t$-deletion LB, **exact general-$t$ constrained $t$-deletion LP limit** $t!\,(C^*_{q,h})^t = t!/(q-1-p_h)^t$ (26 exact $t=2$ LPs), sharp constrained GV & Shearer $\Omega(\ln n)$ LBs, $2\times$ binary VT improvement ($1.382\times$ at $h=2$), audited D-VT coset uniformity (`1.000073` at $(4,2,12)$), triple-certified exact $A_3(2..5)=3,5,11,24$ and $A_4(2..4)=4,8,24$, and proved the $q\ge 3$ sum-class partition barrier & chromatic separation ($12 \le \chi(G_3(5)) \le 15$).
  6. **Script hygiene:** All scripts in `project_files/` and `new_checks_2026-11-21/` are import-safe (`if __name__ == "__main__":`) and pure Python 3.12 stdlib.
- **Build status:** All 7 Lean 4.36.0 modules in `lean_proofs/` compile cleanly with zero `sorry` (`leanprover/lean4:v4.36.0` pinned in `lean_proofs/lean-toolchain`). `project_files/slcodes.tex` and the compiled `project_files/slcodes.pdf` (42 pages, zero TeX errors) reflect all 30 complete self-contained proofs and all December 2026 refereed swarm & design updates.
- **Historical absent files (no longer needed for any manuscript claim):** `del_lp.py`, `strengthen.py`, `milp10.log` (all Table 2 LP values, $\mathrm{OPT}(10,2)=16$, and Cholesky SDPs are now fully self-contained and certified on disk in `result_deep_bounds.json` and `result_open_problems.json`); `framecodes` v0.1.0 and `RESEARCH_NOTES_construction.md` (not part of the `slcodes.tex` manuscript).

## Transferring to a New Computer — Setup & Verification Guide

### 1. What to Copy
- Clone or copy this repository (`slcodes/`), **including hidden dotfiles** (`.agents/`, `.claude/`, and `.gitignore`) so all 9 domain skills, 4 subagent definitions, and Git ignore rules transfer intact. (Note: local `reference_papers/` PDFs are intentionally gitignored and must be copied separately if needed.)
- **Zero external state lies outside this folder:** all JSON checkpoints, cached public barcode whitelists (`data/whitelist_cache/`), Hawkins lists (`new_checks_2026-11-21/hawkins_lists/`), Python/C certifiers, Lean proofs, and LaTeX source are self-contained inside this directory.

### 2. Instant Sanity Check (Python 3.12+ Stdlib Only — Zero `pip install`)
```bash
# Master consistency check (54 LaTeX labels, 37 bibitems, 205 JSON-table checks, 38 CLAIMS rows, 18 Python modules)
python3 new_checks_2026-11-21/check_workspace_consistency.py

# Assay whitelist toolkit unit & integration tests & design-rule checks
python3 src/test_whitelist_audit.py
python3 src/verify_design_rules.py
```

### 3. Rebuild `project_files/slcodes.pdf` (TeX Live / MacTeX / MiKTeX / TinyTeX)
Ensure `slcodes.pdf` is closed in any PDF viewer and remove any leftover `slcodes_new.*` temp files:
```bash
cd project_files
rm -f slcodes_new.*
pdflatex -interaction=nonstopmode slcodes.tex
pdflatex -interaction=nonstopmode slcodes.tex
grep -iE "undefined|multiply|^!" slcodes.log || echo "Clean PDF build!"
cd ..
```
*(If using TinyTeX, ensure `microtype`, `cmextra`, and `cm-super` are installed: `tlmgr install microtype cmextra cm-super`.)*

### 4. Optional: Re-Verify All 7 Zero-`sorry` Lean 4.36.0 Proof Modules
Install `elan` (no Mathlib download required; `lean_proofs/lean-toolchain` automatically selects `leanprover/lean4:v4.36.0`). See `lean_proofs/README.md` for full Windows/macOS/Linux commands:
```bash
cd lean_proofs
for f in WindowedChannel.lean EditDistance.lean CounterexampleAndTightness.lean Necessity.lean ConstrainedIndels.lean ChannelCriteria.lean LiftingAndSafeDel.lean; do
  echo "Checking $f..." && lean "$f"
done
cd ..
```

### 5. Git Setup & Agent Integration
This workspace is already a Git repository on `main` (with `.gitignore` keeping `reference_papers/` and third-party PDFs untracked while tracking `project_files/slcodes.pdf`). If exporting a fresh copy:
```bash
git init
git add .
git commit -m "Baseline verified slcodes workspace (Dec 3, 2026)"
```
Opening this folder in Antigravity or Claude Code will automatically load `AGENTS.md` / `CLAUDE.md` and all 9 domain skills in `.agents/skills/`.
