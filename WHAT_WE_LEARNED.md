# What We Learned — `slcodes` Research Summary

*An accessible overview of the mathematical results, empirical barcode audits, open questions, and methodology lessons from the `slcodes` project. For the complete theorem-by-theorem verification ledger, see [`project_files/CLAIMS.md`](project_files/CLAIMS.md); for quick CLI usage, see [`README.md`](README.md).*

---

## 1. The Big Picture

In production single-cell and high-throughput sequencing pipelines (such as STARsolo and UMI-tools), DNA barcodes are decoded by **hard-cutting a fixed $n$-base window** from the start of each read and matching it against a whitelist. When an insertion or deletion (indel) happens inside a barcode, the window boundary shifts—truncating trailing barcode bases or pulling uncontrolled downstream sequence into the window.

That means real barcode demultiplexing operates over a **fixed-window edit channel**, not the classical Levenshtein channel on isolated strings. Building on Clarke & Ferreira (2004, 2006) and Hawkins et al. (PNAS 2018), this project:

- **Unifies** full-read and fixed-window barcode decoding across all alphabet sizes $q$, barcode lengths $n$, and edit budgets $t$ without relying on metric axioms.
- **Explains** why standard sequence–Levenshtein ($d_{\mathrm{SL}} \ge 2t+1$) barcode sets are exact for full-read decoding yet suffer silent collisions under fixed-window extraction—and audits both commercial sequencing whitelists and all 42 published Hawkins `freebarcodes` lists.
- **Establishes** tight sufficiency thresholds, exact collision algorithms, sharp windowed and homopolymer-constrained capacity bounds, explicit constant-suffix lifting and adaptive VT constructions, and double-certified optimal separations.

---

## 2. Key Findings

### 2.1 Why Standard Barcode Rules Fail under Fixed Windows
*(Theorems 1–5, Corollary 1, Lemma 1 — core results machine-checked in [`lean_proofs/`](lean_proofs/))*

- **Exact window decodability is purely combinatorial (Theorem 1):** A codebook $C \subseteq \Sigma_q^n$ admits a zero-error fixed-window decoder if and only if its read balls $\mathcal{B}_t(w)$ are pairwise disjoint—no metric axioms required.
- **Unifying Hawkins `FreeDiv` and `d_SL` (Theorem 2):** A window $p \in \Sigma_q^n$ lies in $\mathcal{B}_t(w)$ if and only if $d_{\mathrm{SL}}(w, p) \le t$. Consequently, Hawkins et al.'s `FreeDiv` equals $d_{\mathrm{SL}}$ identically on $\Sigma_q^n \times \Sigma_q^n$, and their `DecodeSphere` is literally $\mathcal{B}_t(w)$.
- **Buschmann & Bystrykh's rule is exact for *full reads* (Theorem 3 & Corollary 1):** Across all $(q, t)$ and even unequal barcode lengths, full-read unambiguity holds if and only if $d_{\mathrm{SL}}(u, v) \ge 2t + 1$. This gives a clean, metric-free proof that Buschmann & Bystrykh's minimum-$d_{\mathrm{SL}}$ decoder is zero-error whenever the full downstream read is available.
- **Strictly one-way necessity for *fixed windows* (Theorem 4):** Pairwise disjoint fixed-window read balls always imply $d_{\mathrm{SL}}(u, v) \ge 2t + 1$, resolving the universal necessity question for all $(q, n, t)$.
- **Exact failure mechanism (Theorem 5 & Lemma 1):** The converse fails as early as $n = 4$ for DNA ($q = 4, t = 1$): `ACAC` and `CGAA` satisfy $d_{\mathrm{SL}} = 3$, yet both map to `ACGA` after a single insertion—and that exact pair appears in Buschmann & Bystrykh's own worked example! (At $n = 5$, 7,716 of 356,238 $d_{\mathrm{SL}} \ge 3$ DNA pairs collide, e.g., `AACAC`/`ACGAA` $\to$ `AACGA`.) The **Four-Branch Decomposition (Lemma 1)** proves that *every* silent $d_{\mathrm{SL}}$-unsound window collision comes from **two net-insertion truncations**, never from downstream context pull-in.

### 2.2 Tight Sufficiency Rules & Exact Algorithms
*(Theorems 6–9 & Proposition 1)*

- **Full-edit $d_L \ge 4t + 1$ threshold (Theorem 6):** Extends Clarke & Ferreira's pure-indel $4s + 1$ bound to full edits (including substitutions) via the sandwich $E_t(w) \cap \Sigma_q^n \subseteq \mathcal{B}_t(w) \subseteq E_{2t}(w) \cap \Sigma_q^n$, proves universal tightness at $\max d_L = \min(n, 4t)$, and determines exact code sizes $A_{\mathrm{CF}}(q, 4t+1, t) = q$ (and $A_{\mathrm{CF}}(q, 5, 1 \mid h \le 2) = 1$ for $q=2$, $q$ for $q \ge 3$).
- **Clarke & Ferreira's $\mathrm{LD}_d$ metric (Proposition 1):** Verified directly against their 2006 *SAIEE Africa Research Journal* full text: $\mathcal{B}_s^{\mathrm{indel}}(w) \subseteq B_{\mathrm{LD}_d}(w, s)$ always—exact for pure indels at $s = 1$, strictly conservative at $s \ge 2$ (e.g., `00010` $\to$ `10011` at $n=5, s=2$; 18 binary pairs at $n=7, s=2$), and blind to substitutions (46 missed full-edit collisions at $q=2, n=5, s=1$).
- **Drop-in fix for `DNABarcodes` ($d_{\mathrm{SL}} \ge 3t + 1$, Theorem 7):** Raising the sequence–Levenshtein threshold from $2t + 1$ to $3t + 1$ guarantees fixed-window safety across all $(q, n, t)$ and is universally tight at $3t$ for $q \ge 3, n \ge 4t$ and $q = 2, n \ge 6t$.
- **Faster & sharper tests (Theorems 8–9):** An $O(n^2)$ DP-box test $d_{\mathrm{box},t} \ge 2t + 1$ dominates both $d_L \ge 4t + 1$ and $d_{\mathrm{SL}} \ge 3t + 1$, while an exact $O(nt^3)$ alphabet-independent 3-way dynamic program decides $\mathcal{B}_t(u) \cap \mathcal{B}_t(v) \ne \emptyset$ directly.

### 2.3 Windowed Capacity, Lifting Constructions, Guard Classifications, & Certified Separations
*(Theorems 10–16 & 22–23)*

- **Prefix-padding, constant-suffix lifting, & exact constant-guard classifications (Theorems 10–12, 15, & 23):**
  - Prefix-padding proves the universal sandwich $1 \le \alpha_{\mathrm{SL}} / \alpha_{\mathrm{ball}} \le q^t$.
  - Appending a sharp length-$(2t+1)$ constant suffix ($s_t = 1^t 0^{t+1}$ and dual $s'_t = 1^{t+1} 0^t$ unconstrained; alternating $\{\mathsf{A},\mathsf{C}\}^t\{\mathsf{G},\mathsf{T}\}^{t+1}$ for homopolymer-constrained DNA; $O(t)$ suffixes for $q=3, h=1$ and $q=2, h \ge 2$) lifts any classical $t$-edit code into a fixed-window-safe code.
  - **Theorem 23** establishes the complete necessary-and-sufficient $t=1$ constant-guard characterization across all $q \ge 2$: a length-3 guard $g_1 g_2 g_3 \in \Sigma_q^3$ is universal if and only if $g_1 \ne g_3$ ($N_1(q) = q^2(q-1)$: $4/8$ binary, $18/27$ ternary, $48/64$ DNA—machine-checked in `GuardsAndBarriers.lean`, with ternary `012` achieving sharp $L=3$ at $h=1$ under $x_m \ne g_1$), while at $t=2$ ($L=5$), exact universal count $N_2(q) = q(q-1)(q^3 - 2q^2 - 2q + 6)$ gives $4/32$ binary, $54/243$ ternary, and $360/1024$ DNA guards (including $24$ non-disjoint-split `abcbd` guards such as `ACGCT`, $72/1024$ at $h=1$).
  - This proves capacity equivalence $\alpha_{\mathrm{ball}} = \Theta(\alpha_{\mathrm{SL}}) = \Theta(A_t^{\mathrm{edit}})$ and an **unbounded asymptotic advantage over $d_L \ge 4t+1$**: $\alpha_{\mathrm{ball}} / A_{\mathrm{CF}} = \Omega(\ln n) \to \infty$ both unconstrained and over every non-degenerate homopolymer-constrained space $S_q(n, h)$.
- **Exact windowed sphere-packing limits (Theorems 13–14):**
  - Exact closed-form 1-edit read-ball size $|\mathcal{B}_1(w)|$ with uniform mean $3(q-1)n - 2q + 3q\cdot q^{-n}$.
  - Exact $t=1$ windowed fractional-matching LP limit $1/(3(q-1))$ ($3\times$ tighter than classical 1-edit/1-indel packing), proving a **strict capacity penalty** $\limsup \alpha_{\mathrm{ball}}(2, n, 1) / A_1^{\mathrm{edit}}(2, n) \le 2/3 < 1$.
  - Extends to exact general-$t$ windowed LP limits $1/c_t(q)$ and constrained $S_q(n, h)$ windowed upper bounds (exact $h=1$ limit; DNA $(4, 2)$ constant $0.1265$, $2.80\times$ tighter than single-indel $C^*_{4,2}$).
- **$2\times$-sharper explicit adaptive VT codes (Theorem 16):** Appending an adaptive 2-symbol suffix $x \mapsto x \cdot (\overline{x_k})^2$ to a binary VT code achieves $\ge \lceil 2^n / (8(n-2)) \rceil$ with zero boundary loss in $S_2(n, h)$ for $h \ge 2$—attaining exact certified optima $6$ at $n=9$ and $10$ at $n=11$—with a direct DNA ($q=4$) counterpart.
- **Ten certified strict optimal separations $\alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$ (Theorem 22):**
  - **Unconstrained binary separations at both $t = 1$ and $t = 2$:** At $q=2, n=10, t=1$, **all three tiers are certified exact**: $A_{\mathrm{CF}} = 8 < \alpha_{\mathrm{ball}} = 26 < \alpha_{\mathrm{SL}} = 27$ (exact $3.25\times$ gain over $A_{\mathrm{CF}}$, pinning $n = 10$ as the minimal unconstrained binary $t=1$ separation length, double-certified via two independent zero-shared-code C99 Tomita MCS solvers); at $q=2, n=12, t=2$, $\alpha_{\mathrm{ball}} = 7 < \alpha_{\mathrm{SL}} = 8$ (plus 3 constrained binary separations).
  - **Exact DNA optima at $q=4, n=5, t=1$:** Unconstrained $A_{\mathrm{CF}} = 4 < \alpha_{\mathrm{ball}} = 16 < \alpha_{\mathrm{SL}} = 17$ (all three certified exact! $4.00\times$ gain over $A_{\mathrm{CF}}$); for $h \le 2$: $4 < 13 < 15$; for $h \le 2$ and GC 40–60%: $4 < 12 < 13$.
  - **DNA $q=4, n=6, t=1$:** Exact $A_{\mathrm{CF}}(4, 6, 1) = 8$ (both unconstrained and $h \le 2$), with verified codebooks and pure-stdlib exact-integer Schrijver $\vartheta'$ SDP upper bounds tightening $\alpha_{\mathrm{ball}}$ to $[44, 62]$ ($\ge 5.500\times$) unconstrained and $[37, 54]$ ($\ge 4.625\times$) for $h \le 2$.
  - **Ternary separations:** $(3, 6, 1)$ unconstrained ($4 < 15 < 16$) and $(3, 8, 1), h \le 1$ ($3 < 11 < 13$).

### 2.4 Real-World Barcode Audits
- **Hawkins et al. (PNAS 2018) `freebarcodes` lists:** All **42 official lists** (187,888 barcodes; 38 lists verified 100% exhaustively across 1,781,477,196 pairs + 1,387,285 targeted/random pairs on the 4 largest $t=2$ lists) passed with **zero fixed-window and zero full-read collisions**.
- **`DNABarcodes`-style greedy $d_{\mathrm{SL}} \ge 2t + 1$ designs (52 runs):** Zero full-read collisions across all runs, yet silent fixed-window collisions affect **4.2%–44.0%** of barcodes in bio-filtered $t=1$ 96-/384-plex plates ($n=8\text{--}10$) and **66.7%–100%** at $t=2$.
- **Commercial assay whitelists & design candidates (`src/`, $t=1$):** `quartzseq2` is completely collision-free (0%); `bd-cls1` (49.5%), `splitseq-r1` (88.5%), `indrop-bc2` (100%), and 50K samples of 10x 3' v2 / v3 / v4 (92.8% / 69.7% / 63.6%) exhibit substantial fixed-window overlap (and a full GPU-accelerated scan of all 737,280 barcodes in 10x 3' v2 shows 90.43% participate in silent window-only collisions), with verified minimal-churn drop-in repairs computed for each. Exhaustive design-rule checks (`src/verify_design_rules.py`) confirm 48/64 length-3 guards (`0/16` length-2), and `src/design_capacity_gpu.py` constructs verified collision-free 16-mer candidate whitelists up to `1,786,561` barcodes.

### 2.5 Homopolymer-Constrained Levenshtein Bounds & Classical SDP Limits
*(Propositions 2–4, Lemmas 2–6, Theorems 17–21, Corollary 2, Table 2)*

- **Fixing the naive run-merge trap (Proposition 2):** Packing single deletions inside $S_q(n-1, 2h)$ diverges exponentially because $\lambda_{q,2h} > \lambda_{q,h}$ (and fails degenerately at $(q, h) = (2, 1)$).
- **Safe-deletion bounds & general-$t$ exact LP limit (Theorems 17–20 & Lemma 6):** Restricting to *safe deletions* $D_t(x) \cap S_q(n-t, h)$ yields an elementary $h \ge 2$ bound ($r_{\mathrm{safe}} \ge \lceil n/(h+2)\rceil$), a sharp distance-3 safe $t$-deletion ball bound, and the **exact general-$t$ constrained $t$-deletion LP limit** $t!\,(C^*_{q,h})^t = t!/(q - 1 - p_h)^t$ for all $(q, h) \ne (2, 1)$ (generalizing Levenshtein 1966).
- **Sharper lower bounds, coset audits, abelian linear-syndrome thresholds, & $q$-ary small-$n$ barrier (Theorems 19, 21, 24 & Remark 3):** Proves a $2\times$ binary constrained VT improvement ($1.382\times$ gap at $h=2$, $1.110\times$ at $h=3$, $1.043\times$ at $h=4$), sharp constrained Gilbert–Varshamov bounds via Parry $\mu_{\mathrm{sub}}(q, h)$, and constrained Shearer $\Omega(\ln n)$ lower bounds. Audits of Tenengolts and Nguyen–Cai–Siegel (2024) Differential VT (`D-VT`) cosets confirm near-uniform $qn$-coset partitioning (`max/avg = 1.000073` at $q=4, h=2, n=12$), Remark 3 establishes the $q \ge 3$ sum-class partition barrier ($\ge qn$ classes, formalized in Lean), triple-certified small-$n$ optima ($A_3(2..5)=3,5,11,24$; $A_4(2..4)=4,8,24$; $A_3(6) \in [57, 61]$; $A_3(7) \ge 134$; $A_4(5) \ge 65$; $A_4(6) \ge 204$), and tightened chromatic / fractional-chromatic separations ($12 \le \chi(G_3(5)) \le 13$, $\chi_f(G_3(5)) < 12$), while **Theorem 24** proves exact minimum abelian-group thresholds $|G|_{\min}(2k,n) = (n+1)k^n$ (DNA $(n+1)2^n < M_{\min}(4,n) < \Theta(3^n)$) and $|G|_{\min}(3,n) = 2^{n+1}-1$ (asymptotic base $\lceil q/2 \rceil \ge 2$) for position-linear deletion syndromes plus two-part step-comparison codomain barriers.
- **Classical binary Table 2 & Lovász $\vartheta$ / Schrijver $\vartheta'$ SDPs:** All 8 fractional LPs $\nu^*$ and integer optima (including $\mathrm{OPT}(10, 2) = 16$, exact ratio $1.279$) are dual-certified on disk. Full-$N \times N$ Cholesky-certified Lovász $\vartheta$ and Schrijver $\vartheta'$ SDPs cut 50%–68% of the LP integrality gap and certify the exact floor at $n = 6, 7, 8, 9$ ($4, 5, 7, 11$), yet at $n = 10$ our primal PSD witness proves $\vartheta(G_2(\{0,1\}^{10})) \ge 17.112 > 16$, showing that degree-2 SDP still leaves a growing gap.

---

## 3. Open Research Questions

1. **Higher-length exact DNA optima:** Closing exact $\alpha_{\mathrm{ball}}(4, 6, 1)$ ($[44, 62]$ unconstrained, $[37, 54]$ for $h \le 2$; note binary $(2, 10, 1)$ is now closed at $8 < 26 < 27$).
2. **Non-binary $q \ge 3$ single-indel constant gap ($1/q$ vs. $C^*_{q,h}$):** Closing the remaining constant factor ($1.415\times$ at $q=4, h=2$) reduces as $h \to \infty$ to the classical open problem of beating $1/q$ (Tenengolts 1984 / D-VT 2024) toward $1/(q-1)$.
3. **Classical $n^t$ vs. $n^{2t}$ multi-deletion asymptotic gap (out of scope):** Both fractional-matching LPs ($\nu^*_t$) and degree-2 SDPs ($\vartheta, \vartheta'$) are now bounded out through $n = 10$ in Table 2.

---

## 4. Research & Engineering Lessons

- **Start from the physical decoder.** Modeling the exact read-window projection immediately unified Buschmann–Bystrykh, Hawkins `FreeDiv`, and Clarke–Ferreira into one coherent hierarchy.
- **Test before proving—especially at $t \ge 2$ and boundary cases.** Exhaustive small-$n$ enumeration caught an earlier erroneous $2t+3$ extrapolation, exposed the $\mathrm{LD}_d$ metric-closure over-approximation at $s \ge 2$, proved distance-3 sharpness on `01010`/`010101`, and refuted unconstrained binary coincidence at $n = 12, t = 2$.
- **Lock numbers to machine-readable JSON checkpoints.** Automated JSON-to-LaTeX parity verification in [`check_workspace_consistency.py`](new_checks_2026-11-21/check_workspace_consistency.py) (223 checks across all checkpoints) prevents prose and tables from silently drifting out of sync.
- **Double-certify exact optima and verify every symmetry.** String reversal is *not* a symmetry of fixed-window or sequence–Levenshtein conflict graphs; programmatically verifying every symmetry generator on the adjacency bitset and cross-checking exact optima with an independent plain branch-and-bound solver caught subtle bugs early.
- **Keep research code clean and dependency-free.** Pure Python 3.12 standard library scripts guarded by `if __name__ == "__main__":` and zero-Mathlib Lean 4 Core proofs make every single claim trivial to re-verify years later.

---

## 5. Verification Status & Project Notes

- **Formal verification:** Eight standalone Lean 4.36.0 Core modules in [`lean_proofs/`](lean_proofs/) (7,517 lines, 330 theorems/lemmas) compile cleanly with zero `sorry` and standard axioms only.
- **Manuscript & peer review:** All 32 proofs in [`project_files/slcodes.tex`](project_files/slcodes.tex) are complete and self-contained; pen-and-paper proofs beyond the Lean-verified subset await independent human referee review prior to journal publication.
- **Historical note (`framecodes`):** Earlier October 2026 session notes mentioned a separate `framecodes` v0.1.0 experiment for a frame+edit channel. That code is not part of this repository or the `slcodes` manuscript.

<details>
<summary><strong>Project evolution timeline (Aug–Nov 2026)</strong></summary>

| Date | Milestone |
|---|---|
| **Aug 9–10, 2026** | Initial survey, HiGHS LP/MILP baseline, pivot to fixed-window DNA barcodes, discovery of the `AACAC`/`ACGAA` counterexample, four-rung falsification ladder, and initial draft manuscript. |
| **Nov 21, 2026** | Comprehensive audit & proof overhaul: full general-$(q,n,t)$ proofs of Theorems 1–9 and constrained LP limit $C^*_{q,h}$, first 3 double-certified separations, 52 empirical barcode audits, and first 5 zero-`sorry` Lean 4 modules. |
| **Nov 22, 2026** | Full resolution of open audit & theory gates: Clarke–Ferreira 2006 $\mathrm{LD}_d$ analysis, exhaustive audit of all 42 Hawkins `freebarcodes` lists, constant-suffix lifting & unbounded $\Omega(\ln n)$ separation, windowed sphere-packing LP limits, general-$t$ constrained Levenshtein bounds, dual-certified Table 2 LPs + $\mathrm{OPT}(10,2)=16$, Cholesky-certified Lovász $\vartheta$/Schrijver $\vartheta'$ SDPs, refutation of binary coincidence at $(2,12,2)$, exact DNA $n=5$ & $A_{\mathrm{CF}}(4,6,1)=8$ certifications, and the `whitelist_audit` CLI toolkit. |
| **Nov 29–30, 2026** | Referee-grade rewrite of all 30 manuscript proofs (eliminating all proof sketches), tightened constrained lifting constructions ($L=6t$ for $q=3,h=1$ and dyadic $O(t)$ for $q=2,h\ge 2$), universal binary $d_{\mathrm{SL}}=3t$ tightness, and expansion of the zero-`sorry` Lean 4 suite to 7 modules (`ChannelCriteria.lean`, `LiftingAndSafeDel.lean`). |
| **Dec 1–4, 2026** | Rebranded toolkit/manuscript to `safeMux` with GitHub Pages report (`docs/`), GPU/NumPy audit backend (full 737,280-barcode 10x v2 audit) & 16-mer design candidates, and two waves of independently refereed swarm breakthroughs (`swarm_2026-12-01/` & `swarm_2026-12-03/`): exact $\alpha_{\mathrm{SL}}(4,5,1)=17$, **complete binary $(2,10,1)$ resolution $8 < 26 < 27$**, Schrijver $\vartheta'$ bounds $[44,62]$ / $[37,54]$ on $(4,6,1)$, exact $t=1,2$ constant-guard classifications ($N_1(q), N_2(q)$ & dual $s'_t = 1^{t+1}0^t$, Theorem 23), exact abelian linear-syndrome thresholds $|G|_{\min}(2k,n)=(n+1)k^n$ & $|G|_{\min}(3,n)=2^{n+1}-1$ (Theorem 24), triple-certified $A_3(6)\in[57,61]$ & $\chi(G_3(5))\in[12,13]$, and 8th zero-`sorry` Lean 4 module `GuardsAndBarriers.lean` (total 330 theorems/lemmas). |

</details>
