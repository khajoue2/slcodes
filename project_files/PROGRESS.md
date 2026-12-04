# Project Status & Reproducibility Guide (`slcodes` / `safeMux`)

*High-level status of the manuscript, formal Lean 4 proofs, computational checkpoints, and step-by-step instructions to reproduce every result in the repository. For the full 40-row theorem-to-evidence ledger, see [`CLAIMS.md`](CLAIMS.md).*

---

## Current Status at a Glance

| Component | Status | Where to Look |
|---|---|---|
| **Manuscript (`slcodes.tex` / `slcodes.pdf`)** | Complete & cleanly compiled (46 pp., 24 theorems, 6 lemmas, 4 propositions, 2 corollaries, 32 proofs; 0 warnings/errors) | [`project_files/slcodes.pdf`](slcodes.pdf), [`slcodes.tex`](slcodes.tex) |
| **Non-Technical Reports** | Live interactive web report ([GitHub Pages](https://khajoue2.github.io/slcodes/)) & GitHub-native plain-language summary | [`docs/EXECUTIVE_SUMMARY.md`](../docs/EXECUTIVE_SUMMARY.md), [`docs/index.html`](../docs/index.html) |
| **Lean 4 Formalization** | 8 standalone Lean 4.36.0 Core modules (7,517 lines, 330 theorems/lemmas, zero `sorry`, no Mathlib needed) | [`lean_proofs/`](../lean_proofs/) ([README](../lean_proofs/README.md)) |
| **Verification & Solver Suite** | All 10 `result_*.json` + Dec 2026 refereed `swarm_2026-12-01/` & `swarm_2026-12-03/` checkpoints verified; 223/223 parity checks (`ALL_OK = True`) | [`new_checks_2026-11-21/`](../new_checks_2026-11-21/) |
| **Whitelist Audit & Design CLI** | Pure Python 3.12 stdlib `safeMux` toolkit (+ GPU/NumPy `accel.py`, design checks, 16-mer candidates) | [`src/safemux.py`](../src/safemux.py), [`results/whitelist_audits/`](../results/whitelist_audits/) |
| **Published Hawkins Audit** | All 42 official `hawkjo/freebarcodes` lists audited (38 exact across 1.78B pairs; 0 collisions) | [`HAWKINS_AUDIT_REPORT.md`](../new_checks_2026-11-21/HAWKINS_AUDIT_REPORT.md) |

---

## Key Computational Benchmarks (Certified on Disk)

Recall the three-tier codebook hierarchy: $A_{\mathrm{CF}}(d_L \ge 4t+1) \le \alpha_{\mathrm{ball}}(\mathcal{B}_t\text{-disjoint}) \le \alpha_{\mathrm{SL}}(d_{\mathrm{SL}} \ge 2t+1)$.

- **DNA $q=4, n=5, t=1$:**
  - Unconstrained: **$4 < \mathbf{16} < \mathbf{17}$** (all three certified exact! Exact $4.00\times$ gain over $A_{\mathrm{CF}}$; closed $[17, 23]$ via $S_4$/$S_3$-orbit decomposition in `swarm_2026-12-01/sl_n5/`).
  - Homopolymer $h \le 2$: **$4 < 13 < 15$** (all three certified exact).
  - Homopolymer $h \le 2$, GC 40–60%: **$4 < 12 < 13$** (all three certified exact).
- **DNA $q=4, n=6, t=1$:** Double-certified exact **$A_{\mathrm{CF}} = 8$** for both unconstrained and $h \le 2$, with verified codebooks and pure-stdlib exact-integer Schrijver $\vartheta'$ SDP UBs giving **$44 \le \alpha_{\mathrm{ball}} \le 62$** ($\ge 5.500\times$) unconstrained and **$37 \le \alpha_{\mathrm{ball}} \le 54$** ($\ge 4.625\times$) for $h \le 2$.
- **Binary separations:** Unconstrained binary separations certified exact across all tiers at both $q=2, n=10, t=1$ (**$A_{\mathrm{CF}} = \mathbf{8} < \alpha_{\mathrm{ball}} = \mathbf{26} < \alpha_{\mathrm{SL}} = \mathbf{27}$**, double-certified via two independent C99 Tomita MCS solvers, proving $n=10$ is minimal for $t=1$) and $q=2, n=12, t=2$ (**$\alpha_{\mathrm{ball}} = 7 < \alpha_{\mathrm{SL}} = 8$**).
- **$q$-ary single-deletion optima & barriers (`qary_gap` & `qary_theory`):** Triple-certified exact $A_3(2..5) = 3,5,11,24$, $A_4(2..4) = 4,8,24$, and **$A_3(6) \in [57, 61]$**, tightened bounds $(3,7)\in[134,153]$, $(4,5)\in[65,69]$, $(4,6)\in[204,231]$, Lemma B sum-class barrier, exact abelian linear-syndrome thresholds $|G|_{\min}(2k,n)=(n+1)k^n$ & $|G|_{\min}(3,n)=2^{n+1}-1$ (Theorem 24), and chromatic/fractional-chromatic separations ($12 \le \chi(G_3(5)) \le 13$, $\chi_f(G_3(5)) < 12$).
- **Classical binary Table 2 + SDPs:** All 8 fractional LPs $\nu^*$ (duality gap $\le 1.42 \times 10^{-14}$), all 8 exact integer optima (including $\mathrm{OPT}(10, 2) = 16$, exact ratio $1.279$), and full-$N \times N$ Cholesky-certified Lovász $\vartheta$ / Schrijver $\vartheta'$ SDPs ($n = 6\text{--}10, t = 2$: exact floor $4, 5, 7, 11$ at $n = 6\text{--}9$; $\vartheta(G_2(\{0,1\}^{10})) \ge 17.112 > 16$) are certified on disk.

---

## Pre-Submission & Future Work Checklist

1. **Independent human refereeing:** Submit for peer review (all 32 proofs are complete and compiled in [`slcodes.pdf`](slcodes.pdf); core channel, necessity, tightness, lifting, guard-classification, adaptive-VT, sum-class-barrier, and safe-deletion results are already machine-checked in Lean 4).
2. **Optional future extensions:** Exact $\alpha_{\mathrm{ball}}(4, 6, 1)$ ($[44, 62]$ unc., $[37, 54]$ $h\le 2$; binary $(2,10,1)$ is now closed at $8 < 26 < 27$); exact $\chi(G_3(5)) \in \{12, 13\}$; classical $1/q$ vs. $1/(q-1)$ constant gap for $q \ge 3$ single-indel codes.

---

## Reproducing All Checks & Experiments

All Python scripts use **only the Python 3.12+ standard library** (zero third-party `pip` packages). Run commands from the repository root:

### 1. Fast Consistency & Toolkit Checks
```bash
# Master consistency check (57 labels, 43 bibitems, 223 JSON-to-table checks, 40 CLAIMS rows, 18 modules)
python3 new_checks_2026-11-21/check_workspace_consistency.py

# safeMux (whitelist_audit) self-tests & design-rule checks
python3 src/test_whitelist_audit.py
python3 src/verify_design_rules.py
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
