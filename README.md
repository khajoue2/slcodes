# `safeMux` — Uncovering and Repairing Silent Fixed-Window Barcode Collisions in Sequencing Whitelists

**`safeMux`** is a zero-dependency Python toolkit, unified coding-theory framework, and formal Lean 4 proof suite for uncovering, auditing, and minimally repairing silent fixed-window collisions in DNA barcode whitelists used in single-cell and high-throughput sequencing pipelines.

It accompanies the research manuscript:
> **safeMux: Uncovering and Repairing Silent Fixed-Window Barcode Collisions in Sequencing Whitelists**
> *Farzaneh Khajouei* — [**Interactive Web Report**](https://khajoue2.github.io/slcodes/) · [**Plain-Language Summary**](docs/EXECUTIVE_SUMMARY.md) · [**Full Paper (PDF)**](project_files/slcodes.pdf) · [LaTeX Source](project_files/slcodes.tex)

---

## Why This Matters (The 10-Second Example)

Production demultiplexers (such as **STARsolo** and **UMI-tools**) decode DNA barcodes by hard-cutting a fixed $n$-base window from the start of each sequencing read and matching it against a whitelist. When an insertion or deletion (indel) occurs inside a barcode, the window boundary shifts—pushing trailing barcode bases out of the window or pulling downstream read bases in.

As a result, **barcodes that pass standard distance checks can still collide silently under fixed-window extraction**:

```text
Barcode A:  ACAC   ──(insert G at pos 2)──▶  ACGAC  ──(4-bp window)──▶  ACGA
Barcode B:  CGAA   ──(insert A at pos 0)──▶  ACGAA  ──(4-bp window)──▶  ACGA
```

- Both `ACAC` and `CGAA` have **Hamming distance 3**, **Levenshtein distance 3**, and **sequence–Levenshtein distance 3** ($d_{\mathrm{SL}} = 3 \ge 2t + 1$ for $t = 1$).
- Every classical 1-error distance check—including the `DNABarcodes` / Buschmann–Bystrykh full-read rule—marks this pair as safe.
- Yet a single insertion in either barcode produces the **exact same 4-base window `ACGA`**, making unambiguous window decoding impossible.

This repository explains exactly why this happens, gives exact algorithms and tight design criteria to prevent it, proves sharp capacity bounds (many machine-checked in Lean 4), and provides the **`safeMux`** CLI to audit and repair real sequencing whitelists.

---

## Quick Start: Audit & Repair a Barcode Whitelist with `safeMux`

The **`safeMux`** CLI ([`src/safemux.py`](src/safemux.py), also aliased as [`src/whitelist_cli.py`](src/whitelist_cli.py)) requires **only Python 3.12+ standard library** (no `pip install` needed). It evaluates any public or custom barcode list across **all four decoder tiers simultaneously**:

1. **Hamming ($d_H \le 2t$):** substitutions only.
2. **Isolated Levenshtein ($d_L \le 2t$):** indels + substitutions with known barcode boundaries.
3. **Full-Read ($d_{\mathrm{SL}} \le 2t$):** indels + substitutions with access to the entire downstream read.
4. **Fixed-Window ($\mathcal{B}_t$ overlap):** hard-cut $n$-base window extraction—flagging **silent window-only collisions** that pass $d_{\mathrm{SL}} \ge 2t+1$ yet still collide.

It also checks biological and sequencing chemistry QC (homopolymer runs, GC bounds, forbidden motifs, self-complementary stems, and flanking-sequence bleed-through) and computes **minimal-churn removals** paired with independently verified safe drop-in replacements.

```bash
# 1. List all 22 built-in public assay presets
#    (10x Genomics v1–v4 / 5' v3 / ATAC / Multiome, BD Rhapsody, SPLiT-seq, inDrop, Quartz-Seq2, PIP-seq, Hawkins FREE)
python3 src/safemux.py list-presets

# 2. Forensically inspect any pair (or set) of barcodes
python3 src/safemux.py check-pair ACAC CGAA --t 1
python3 src/safemux.py check-pair AAACGTAAGCATTAAC AAACGTAAGCATTACG --t 1 --bio-profile 10x

# 3. Audit a whitelist (preset name, URL, or local .txt/.txt.gz/.tsv/.csv/.json file)
python3 src/safemux.py audit bd-cls1 -o results/my_bd_audit --bio-profile standard

# 4. Audit + minimal-churn repair with verified drop-in replacement barcodes
python3 src/safemux.py repair 10x-3p-v4 -o results/my_10x_v4 --bio-profile 10x --target-channel windowed --workers 4

# 5. Run the toolkit's self-verification suite
python3 src/test_whitelist_audit.py
```

Each `audit` / `repair` run writes clean machine- and human-readable outputs to the target directory (`audit_report.json`, `collision_pairs.tsv`, `problematic_barcodes.tsv`, and for `repair`: `patched_whitelist.txt` and `replacement_mapping.tsv`).

---

## Real-World Assay Audits (`t = 1`)

Using `safeMux`, we audited seven widely used single-cell barcode whitelists (full JSON/TSV artifacts in [`results/whitelist_audits/`](results/whitelist_audits/)):

| Whitelist | Tested ($n$) | Bio QC Flags | Hamming ($d_H \le 2$) | Isolated ($d_L \le 2$) | Full-Read ($d_{\mathrm{SL}} \le 2$) | Fixed-Window ($\mathcal{B}_1$) | Silent Window-Only | Minimal-Churn Repair |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `quartzseq2` | 1,536 (15 bp) | 0 | 0 (0.00%) | 0 (0.00%) | 0 (0.00%) | 0 (0.00%) | 0 (0.00%) | 1,536 kept, 0 churn |
| `bd-cls1` | 97 (9 bp) | 7 | 0 (0.00%) | 2 (4.12%) | 37 (49.48%) | 39 (49.48%) | 2 (4.12%) | 71 kept + 26/26 verified swaps |
| `splitseq-r1` | 96 (8 bp) | 0 | 0 (0.00%) | 9 (18.75%) | 91 (87.50%) | 96 (88.54%) | 5 (10.42%) | 55 kept + 41/41 verified swaps |
| `indrop-bc2` | 384 (8 bp) | 0 | 115 (46.09%) | 173 (63.54%) | 1,056 (99.74%) | 1,232 (100.00%) | 176 (60.16%) | 132 kept + 84 verified swaps (216 total) |
| `10x-3p-v2` (50K sample) | 50,000 (16 bp) | 0 (`10x`) | 23,489 (61.08%) | 30,754 (70.88%) | 62,678 (91.43%) | 67,629 (92.78%) | 4,951 (17.69%) | 26,220 kept + 25/25 verified swaps |
| `10x-3p-v3` (50K sample) | 50,000 (16 bp) | 0 (`10x`) | 8,363 (28.30%) | 11,048 (35.58%) | 27,642 (66.44%) | 30,415 (69.66%) | 2,773 (10.38%) | 34,226 kept + 25/25 verified swaps |
| `10x-3p-v4` (50K sample) | 50,000 (16 bp) | 0 (`10x`) | 8,952 (29.91%) | 11,122 (35.73%) | 23,533 (60.05%) | 25,994 (63.57%) | 2,461 (9.29%) | 35,767 kept + 25/25 verified swaps |
| `10x-3p-v2` (full, GPU `accel.py`) | 737,280 (16 bp) | 0 (`10x`) | 5,130,048 (100.00%) | 6,673,214 (100.00%) | 13,620,992 (100.00%) | 14,694,741 (100.00%) | 666,720 (90.43%) | Full-list GPU audit (`results/whitelist_audits_gpu/`) |

> **Hawkins et al. (PNAS 2018) `freebarcodes` audit:** We also audited all **42 official published `hawkjo/freebarcodes` lists** (187,888 barcodes total; 38 lists checked 100% exhaustively across **1.78 billion pairs** plus 1.39 million targeted/random pairs on the 4 largest $t=2$ lists) and confirmed **zero fixed-window and zero full-read collisions** ([`HAWKINS_AUDIT_REPORT.md`](new_checks_2026-11-21/HAWKINS_AUDIT_REPORT.md)).

---

## Research Highlights

For a friendly narrative walkthrough of all results and lessons learned, see [`WHAT_WE_LEARNED.md`](WHAT_WE_LEARNED.md). For the full 1-to-1 theorem and verification ledger, see [`project_files/CLAIMS.md`](project_files/CLAIMS.md).

1. **Unified Metric-Free Channel Theory (Theorems 1–5 & Lemma 1):**
   - Proves without metric axioms that $d_{\mathrm{SL}}(u, v) \ge 2t + 1$ is **exact** for full-read decoding (rehabilitating Buschmann & Bystrykh's decoder) and **strictly necessary**—but never sufficient—for fixed-window decoding.
   - Proves that Hawkins et al.'s `FreeDiv` equals $d_{\mathrm{SL}}$ identically on $\Sigma_q^n \times \Sigma_q^n$ and that every silent $d_{\mathrm{SL}}$-unsound window collision arises strictly from **two net-insertion truncations**, never downstream context pull-in.
2. **Tight Sufficiency Rules & Exact Algorithms (Theorems 6–9 & Proposition 1):**
   - Extends Clarke & Ferreira's pure-indel $4t+1$ threshold to **full edits** ($d_L \ge 4t + 1$, universally tight at $\min(n, 4t)$) and proves their metric $\mathrm{LD}_d$ is exact for pure indels at $t=1$ yet strictly conservative for $t \ge 2$.
   - Proves tight **$d_{\mathrm{SL}} \ge 3t + 1$** (a drop-in safe threshold for `DNABarcodes`), a dominating $O(n^2)$ DP-box test $d_{\mathrm{box},t} \ge 2t+1$, and an exact $O(nt^3)$ alphabet-independent collision DP.
3. **Windowed Capacity, Constrained Lifting, Guard Classifications, & Certified Separations (Theorems 10–16, 22–23):**
   - Derives the exact closed-form size of 1-edit read balls $|\mathcal{B}_1(w)|$ and exact windowed LP limits ($1/(3(q-1))$ at $t=1$, proving a strict $\le 2/3$ binary 1-edit capacity penalty over isolated codes; general-$t$ limit $1/c_t(q)$; plus homopolymer-constrained $S_q(n,h)$ upper bounds).
   - Proves constant-suffix lifting ($s_t = 1^t 0^{t+1}$ and dual $s'_t = 1^{t+1}0^t$), exact universal constant-guard classifications ($N_1(q) = q^2(q-1) \iff g_1 \ne g_3$ at $t=1$, i.e. $48/64$ DNA guards; $N_2(q) = q(q-1)(q^3 - 2q^2 - 2q + 6)$ at $t=2$, i.e. $360/1024$ DNA guards including $24$ non-disjoint-split `abcbd` guards), and unbounded separation $\alpha_{\mathrm{ball}} / A_{\mathrm{CF}} = \Omega(\ln n) \to \infty$ both unconstrained and over every non-degenerate homopolymer-constrained space $S_q(n,h)$, plus a $2\times$-sharper explicit adaptive 2-symbol VT code.
   - Certifies **10 strict optimal separations** $\alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$ across binary, ternary, and DNA alphabets—including exact DNA optima across all three tiers at $q=4, n=5, t=1$ ($4 < 16 < 17$ unconstrained; $4 < 13 < 15$ for $h \le 2$; $4 < 12 < 13$ with GC 40–60%), exact $A_{\mathrm{CF}}(4,6,1) = 8$ with Schrijver $\vartheta'$ bounds $[44, 62]$ unc. and $[37, 54]$ for $h \le 2$, **exact unconstrained binary $t=1$ separation across all three tiers at $q=2, n=10$ ($A_{\mathrm{CF}} = 8 < \alpha_{\mathrm{ball}} = 26 < \alpha_{\mathrm{SL}} = 27$)**, and unconstrained binary $t=2$ separation at $q=2, n=12$ ($7 < 8$).
4. **Constrained Levenshtein Bounds, Abelian Syndrome Barriers, & Classical SDP Limits (Theorems 17–21, 24 & Table 2):**
   - Resolves homopolymer-constrained $t$-deletion capacity via safe deletions, establishing the exact general-$t$ LP limit $t!\,(C^*_{q,h})^t = t! / (q - 1 - p_h)^t$, sharp constrained Gilbert–Varshamov and Shearer $\Omega(\ln n)$ lower bounds, a $2\times$ binary constrained VT improvement, the $q \ge 3$ sum-class partition barrier, **exact minimum abelian-group thresholds $|G|_{\min}(2k,n) = (n+1)k^n$ (DNA $(n+1)2^n$) and $|G|_{\min}(3,n) = 2^{n+1}-1$** for position-linear deletion syndromes, triple-certified small-$n$ optima ($A_3(2..5)=3,5,11,24$; $A_4(2..4)=4,8,24$; $A_3(6) \in [57, 61]$), and chromatic/fractional-chromatic separations ($12 \le \chi(G_3(5)) \le 13$, $\chi_f(G_3(5)) < 12$).
   - Certifies all 8 classical binary Table 2 LPs, integer optima (including $\mathrm{OPT}(10,2)=16$), and full-$N\times N$ Cholesky-certified Lovász $\vartheta$ and Schrijver $\vartheta'$ SDP bounds through $n=10$ (exact floor at $n=6\text{--}9$, yet $\vartheta \ge 17.112 > 16$ at $n=10$).

---

## Formal Verification in Lean 4

[`lean_proofs/`](lean_proofs/) contains **eight standalone Lean 4.36.0 Core modules** (7,517 lines, 330 `theorem`/`lemma` declarations) that machine-check the core channel hierarchy, read-ball and full-read equivalences, counterexamples, tightness witnesses, universal necessity, constant-suffix & dual $(t+1,t)$ lifting, complete $t=1$ constant-guard characterization, adaptive VT homopolymer preservation, $q$-ary sum-class barriers, and safe-deletion bounds.

- **Zero `sorry`, zero `admit`, zero custom axioms** (standard Lean axioms only).
- **Zero Mathlib dependency:** uses only Lean 4's built-in `Init`/`Std`, so verification requires no large cache downloads.
- See [`lean_proofs/README.md`](lean_proofs/README.md) for the module-by-module coverage map and verification instructions.

---

## Repository Guide

| Path | Description |
|---|---|
| [`docs/EXECUTIVE_SUMMARY.md`](docs/EXECUTIVE_SUMMARY.md), [`docs/index.html`](docs/index.html) | Plain-language summary (renders natively on GitHub) & interactive `safeMux` web report ([live site](https://khajoue2.github.io/slcodes/)) |
| [`project_files/slcodes.pdf`](project_files/slcodes.pdf), [`slcodes.tex`](project_files/slcodes.tex) | Compiled 46-page manuscript PDF & LaTeX source (24 theorems, 6 lemmas, 4 propositions, 2 corollaries, 32 complete proofs) |
| [`src/safemux.py`](src/safemux.py), [`src/whitelist_audit/`](src/whitelist_audit/) | Pure Python 3.12 **`safeMux`** CLI & library for auditing and minimally repairing DNA barcode whitelists (optional GPU/NumPy `accel.py`; alias at [`src/whitelist_cli.py`](src/whitelist_cli.py); design tools [`verify_design_rules.py`](src/verify_design_rules.py), [`design_capacity_gpu.py`](src/design_capacity_gpu.py)) |
| [`results/whitelist_audits/`](results/whitelist_audits/) | Saved JSON/TSV audit reports and patched whitelists for 7 real sequencing assays, full 10x v2 GPU audit (`whitelist_audits_gpu/`), and fixed-window candidate whitelists up to $1.79\text{M}$ 16-mers (`design_candidates_2026-12-01/`) |
| [`data/whitelist_cache/`](data/whitelist_cache/) | Cached public assay barcode whitelists (10x v2/v3/v4, BD, SPLiT-seq, inDrop, Quartz-Seq2, PIP-seq) |
| [`project_files/CLAIMS.md`](project_files/CLAIMS.md) | 1-to-1 manifest mapping all 40 manuscript claims to epistemic tags, proofs, Lean modules, and JSON checkpoints |
| [`project_files/THEORETICAL_PROBLEMS.md`](project_files/THEORETICAL_PROBLEMS.md) | Structured overview of the 7 theoretical problem tracks (`P0`–`P6`) and open questions |
| [`project_files/PROGRESS.md`](project_files/PROGRESS.md) | Project status summary and full script-by-script reproduction commands |
| [`WHAT_WE_LEARNED.md`](WHAT_WE_LEARNED.md) | Accessible summary of key results, open problems, and methodology lessons |
| [`lean_proofs/`](lean_proofs/) | 8 zero-`sorry` Lean 4.36.0 formalization modules + [`lean_proofs/README.md`](lean_proofs/README.md) |
| [`new_checks_2026-11-21/`](new_checks_2026-11-21/) | Pure-Python verification scripts, exact solvers, 10 machine-readable `result_*.json` checkpoints, Hawkins lists, technical reports, and refereed Dec 2026 swarm checkpoints (`swarm_2026-12-01/`, `swarm_2026-12-03/`) |

---

## Reproducibility & Verification

Everything in this repository is self-contained and verified with zero third-party Python dependencies.

### 1. Run Master Consistency & Toolkit Tests (Python 3.12+)
```bash
# Checks LaTeX integrity (57 labels, 43 bibitems), 223 JSON-to-table parity assertions,
# 40 CLAIMS.md rows, stale-claim guards, and import safety across all 18 Python modules:
python3 new_checks_2026-11-21/check_workspace_consistency.py

# Runs the safeMux (whitelist_audit) unit/integration test suite and design-rule verifier:
python3 src/test_whitelist_audit.py
python3 src/verify_design_rules.py
```

### 2. Build the Manuscript PDF (`pdflatex`)
To compile the latest [`project_files/slcodes.tex`](project_files/slcodes.tex) into `project_files/slcodes.pdf` (requires TeX Live, MacTeX, MiKTeX, or TinyTeX with `microtype`):
```bash
cd project_files
pdflatex -interaction=nonstopmode slcodes.tex
pdflatex -interaction=nonstopmode slcodes.tex
grep -iE "undefined|multiply|^!" slcodes.log || echo "Clean PDF build!"
```

### 3. Type-Check the Lean 4 Formalization (Optional)
With [`elan`](https://github.com/leanprover/elan) installed, `lean_proofs/lean-toolchain` automatically selects `leanprover/lean4:v4.36.0`:
```bash
cd lean_proofs
for f in WindowedChannel.lean EditDistance.lean CounterexampleAndTightness.lean Necessity.lean ConstrainedIndels.lean ChannelCriteria.lean LiftingAndSafeDel.lean GuardsAndBarriers.lean; do
  echo "Checking $f..." && lean "$f"
done
```
See [`lean_proofs/README.md`](lean_proofs/README.md) for Windows PowerShell commands and expected runtimes.

---

## Citation

If you use this theory, dataset audit, or the `safeMux` toolkit in your work, please cite the accompanying manuscript:

```bibtex
@unpublished{khajouei2026safemux,
  author = {Khajouei, Farzaneh},
  title  = {safeMux: Uncovering and Repairing Silent Fixed-Window Barcode Collisions in Sequencing Whitelists},
  year   = {2026},
  note   = {Manuscript and formal verification repository: https://github.com/khajoue2/slcodes}
}
```

---

## License

Copyright © 2026 Farzaneh Khajouei.

This repository is dual-licensed:
- **Open-source (Academic / AGPLv3-compatible use):** Available under the **GNU Affero General Public License v3.0 (AGPL-3.0-or-later)** — see [`LICENSE`](LICENSE). Note that under AGPL-3.0, modifications and network-accessible services (SaaS / web pipelines) must release corresponding source code under AGPL-3.0.
- **Commercial / Proprietary use:** A separate commercial license is required to embed `safeMux`, its algorithms, or derived codebooks in closed-source products, commercial sequencing kits, or proprietary cloud/SaaS offerings — see [`COMMERCIAL_LICENSE.md`](COMMERCIAL_LICENSE.md).
