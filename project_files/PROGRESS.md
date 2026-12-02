# Project Status & Reproducibility Guide (`slcodes`)

*High-level status of the manuscript, formal Lean 4 proofs, computational checkpoints, and step-by-step instructions to reproduce every result in the repository. For the full 37-row theorem-to-evidence ledger, see [`CLAIMS.md`](CLAIMS.md).*

---

## Current Status at a Glance

| Component | Status | Where to Look |
|---|---|---|
| **Manuscript (`slcodes.tex` / `slcodes.pdf`)** | Complete & cleanly compiled (39 pp., 22 theorems, 6 lemmas, 4 propositions, 2 corollaries, 30 proofs; 0 warnings/errors) | [`project_files/slcodes.pdf`](slcodes.pdf), [`slcodes.tex`](slcodes.tex) |
| **Non-Technical Reports** | Live interactive web report ([GitHub Pages](https://khajoue2.github.io/slcodes/)) & GitHub-native plain-language summary | [`docs/EXECUTIVE_SUMMARY.md`](../docs/EXECUTIVE_SUMMARY.md), [`docs/index.html`](../docs/index.html) |
| **Lean 4 Formalization** | 7 standalone Lean 4.36.0 Core modules (4,743 lines, 190 theorems/lemmas, zero `sorry`, no Mathlib needed) | [`lean_proofs/`](../lean_proofs/) ([README](../lean_proofs/README.md)) |
| **Verification & Solver Suite** | All 10 JSON checkpoints verified; 184/184 automated JSON-to-LaTeX parity checks passing (`ALL_OK = True`) | [`new_checks_2026-11-21/`](../new_checks_2026-11-21/) |
| **Whitelist Audit & Repair CLI** | Pure Python 3.12 stdlib toolkit tested across 7 commercial/public assays + unit/integration test suite | [`src/whitelist_cli.py`](../src/whitelist_cli.py), [`results/whitelist_audits/`](../results/whitelist_audits/) |
| **Published Hawkins Audit** | All 42 official `hawkjo/freebarcodes` lists audited (38 exact across 1.78B pairs; 0 collisions) | [`HAWKINS_AUDIT_REPORT.md`](../new_checks_2026-11-21/HAWKINS_AUDIT_REPORT.md) |

---

## Key Computational Benchmarks (Certified on Disk)

Recall the three-tier codebook hierarchy: $A_{\mathrm{CF}}(d_L \ge 4t+1) \le \alpha_{\mathrm{ball}}(\mathcal{B}_t\text{-disjoint}) \le \alpha_{\mathrm{SL}}(d_{\mathrm{SL}} \ge 2t+1)$.

- **DNA $q=4, n=5, t=1$:**
  - Unconstrained: $4 < \mathbf{16} < 17 \le \alpha_{\mathrm{SL}} \le 23$ (`23.4001` LP+cut; exact $4.00\times$ gain over $A_{\mathrm{CF}}$).
  - Homopolymer $h \le 2$: **$4 < 13 < 15$** (all three certified exact).
  - Homopolymer $h \le 2$, GC 40–60%: **$4 < 12 < 13$** (all three certified exact).
- **DNA $q=4, n=6, t=1$:** Double-certified exact **$A_{\mathrm{CF}} = 8$** for both unconstrained ($41 \le \alpha_{\mathrm{ball}} \le 73$, $\ge 5.125\times$) and $h \le 2$ ($35 \le \alpha_{\mathrm{ball}} \le 63$, $\ge 4.375\times$).
- **Binary separations:** Unconstrained binary coincidence refuted at $q=2, n=12, t=2$ (**$\alpha_{\mathrm{ball}} = 7 < \alpha_{\mathrm{SL}} = 8$**); at $q=2, n=10, t=1$, tightened to $26 \le \alpha_{\mathrm{ball}} \le 41$ (`41.4676`) and $26 \le \alpha_{\mathrm{SL}} \le 59$ (`59.0349`, 5 silent collisions).
- **Classical binary Table 2 + SDPs:** All 8 fractional LPs $\nu^*$ (duality gap $\le 1.42 \times 10^{-14}$), all 8 exact integer optima (including $\mathrm{OPT}(10, 2) = 16$, exact ratio $1.279$), and full-$N \times N$ Cholesky-certified Lovász $\vartheta$ / Schrijver $\vartheta'$ SDPs ($n = 6\text{--}10, t = 2$: exact floor $4, 5, 7, 11$ at $n = 6\text{--}9$; $\vartheta(G_2(\{0,1\}^{10})) \ge 17.112 > 16$) are certified on disk.

---

## Pre-Submission & Future Work Checklist

1. **Independent human refereeing:** Submit for peer review (all 30 proofs are complete and compiled in [`slcodes.pdf`](slcodes.pdf); core channel, necessity, tightness, lifting, and safe-deletion results are already machine-checked in Lean 4).
2. **Optional future extensions:** Exact $\alpha_{\mathrm{SL}}(4, 5, 1) \in [17, 23]$; exact $\alpha_{\mathrm{ball}}(4, 6, 1)$; smallest $n \ge 10$ for unconstrained binary $t = 1$ separation; classical $1/q$ vs. $1/(q-1)$ constant gap for $q \ge 3$ single-indel codes.

---

## Reproducing All Checks & Experiments

All Python scripts use **only the Python 3.12+ standard library** (zero third-party `pip` packages). Run commands from the repository root:

### 1. Fast Consistency & Toolkit Checks
```bash
# Master consistency check (LaTeX structure, 184 JSON-to-table checks, 37 CLAIMS rows, 18 modules)
python3 new_checks_2026-11-21/check_workspace_consistency.py

# Whitelist audit & repair toolkit self-tests
python3 src/test_whitelist_audit.py
```

### 2. Theory Verification Scripts
```bash
python3 new_checks_2026-11-21/verify_channel_theorems.py
python3 new_checks_2026-11-21/verify_constrained_bounds.py
python3 new_checks_2026-11-21/verify_asymptotics_and_constructions.py
python3 new_checks_2026-11-21/verify_windowed_bounds.py
python3 new_checks_2026-11-21/verify_levenshtein_extensions.py
```

### 3. Exact Solvers & Empirical Barcode Audits
```bash
python3 new_checks_2026-11-21/solve_optima.py
python3 new_checks_2026-11-21/solve_deep_bounds.py
python3 new_checks_2026-11-21/solve_open_problems.py
python3 new_checks_2026-11-21/audit_literature_and_barcodes.py
python3 new_checks_2026-11-21/audit_hawkins_published.py
```

### 4. Build the Manuscript PDF (`pdflatex`)
```bash
cd project_files
pdflatex -interaction=nonstopmode slcodes.tex
pdflatex -interaction=nonstopmode slcodes.tex
grep -iE "undefined|multiply|^!" slcodes.log || echo "Clean PDF build!"
```
