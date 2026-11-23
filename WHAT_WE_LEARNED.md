# What we have learned — Error Correction / `slcodes` project

_Updated 2026-11-21 (synchronized with the revised `project_files/slcodes.tex`, `project_files/CLAIMS.md`, and the four verified reports + JSON checkpoints in `new_checks_2026-11-21/`). Read `README.md` for archive contents._

Status tags used below:
- **[VERIFIED ON DISK]** — backed by complete proofs, runnable Python 3.12 scripts, and machine-readable JSON checkpoints in this workspace (`project_files/` and `new_checks_2026-11-21/`).
- **[ARCHIVED RUN]** — retained from August 2026 HiGHS runs (`del_lp.py` / `strengthen.py` not present in the archive; integer optima independently re-certified).
- **[NOTES ONLY]** — mentioned in older Oct 3 session notes (`framecodes` v0.1.0), not present in this workspace.

---

## 1. The project in one paragraph

DNA barcodes are decoded in production pipelines (STARsolo, UMI-tools) by hard-cutting a fixed $n$-base window from the start of the read. An indel inside the barcode shifts the window boundary, truncating trailing barcode bases or pulling uncontrolled context bases into the window, so the real channel is a *windowed* edit channel rather than the classical Levenshtein channel on isolated strings. Building on Clarke–Ferreira (2004, 2006) and Hawkins et al. (PNAS 2018), this project unifies full-read and fixed-window decoding across all $(q, n, t)$ without metric axioms, proves that Buschmann–Bystrykh's $d_{\mathrm{SL}} \ge 2t+1$ rule is exact for full-read decoding yet unsound for fixed-window decoding (quantified empirically at deployed plate scales), establishes tight general-$t$ sufficient rules ($d_L \ge 4t+1$, $d_{\mathrm{SL}} \ge 3t+1$, DP-box, and an exact $O(nt^3)$ collision DP), certifies strict optimal separations $A_{\mathrm{CF}} < \alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$, and proves sharp constrained indel capacity bounds including the exact fractional-matching LP limit $C^*_{q,h}$.

## 2. Timeline

| When | What happened | Source |
|---|---|---|
| Aug 9–10, 2026 | Initial survey, HiGHS LP + MILP baseline, pivot to windowed DNA barcodes, `AACAC`/`ACGAA` counterexample, BB decoder-mismatch framing, four-rung ladder, initial draft `slcodes.tex`/`slcodes.pdf` | Archived snapshot |
| Aug 10 – Oct 3, 2026 | Session notes recorded necessity (Thm A), $4t+1$ sufficiency (Thm B), decoder ordering, and `framecodes` v0.1.0 (scripts not preserved in archive) | `[NOTES ONLY]` |
| Nov 21, 2026 (Archive sanity check) | Found contradiction in Aug draft's `n=5` three-tier table (`6, certified` / `+50%` vs verified 13-word code in `check_n5_ball_code.py`) | `[VERIFIED ON DISK]` |
| Nov 21, 2026 (Full audit, proofs & re-verification) | Forensic drift audit exposed 4 additional bugs (`cor:theta` exponential spectral gap + `(2,1)` degeneracy, Table 1 `n=10` inverted `>=1.28`, `prop:lp` sub-sum proof inversion, `M6` prose error); full general-$(q,n,t)$ proofs & exhaustive verification of Thms 1–13 (`THEORY_CHANNEL_PROOFS.md`, `THEORY_CONSTRAINED_PROOFS.md`); 3 independently double-certified separations $\alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$ (`SOLVER_REPORT.md`); Hawkins $\mathrm{FreeDiv} = d_{\mathrm{SL}}$ proof, Sloane/OEIS attribution, & 52 empirical barcode audits (`LIT_AND_AUDIT_REPORT.md`); synchronized revision of `slcodes.tex`, `CLAIMS.md`, docs, and import-safe scripts | `[VERIFIED ON DISK]` |

## 3. Results

### 3.1 Windowed & full-read channel foundations `[VERIFIED ON DISK]`

- **Exact window decodability (Thm 1, `PROVED`).** A set $C \subseteq \Sigma_q^n$ has a zero-error window decoder iff its read balls $\mathcal{B}_t(w)$ are pairwise disjoint (metric-free; formalized in `lean_proofs/WindowedChannel.lean`).
- **Exact read-ball identity & Hawkins FREE equivalence (Thm 2, `PROVED` + `VERIFIED`).** For all $q, n, t$ and $w, p \in \Sigma_q^n$, $p \in \mathcal{B}_t(w) \iff d_{\mathrm{SL}}(w, p) \le t$. Consequently, on $\Sigma_q^n \times \Sigma_q^n$, Hawkins et al.'s $\mathrm{FreeDiv}(u, v) = d_{\mathrm{SL}}(u, v)$ identically (checked across 558,944+ pairs, 0 discrepancies), and their `DecodeSphere` coincides identically with $\mathcal{B}_t(w)$. Naive $\mathrm{FreeDiv} \ge 2t+1$ fails identically to $d_{\mathrm{SL}} \ge 2t+1$, which is why `freebarcodes` packs non-overlapping decode spheres.
- **Unifying full-read exact characterization (Thm 3 & Cor 1, `PROVED` + `VERIFIED`).** For ALL $q \ge 1, t \ge 0$ and ALL $u, v \in \Sigma_q^*$ (equal or unequal lengths):
  $$\mathcal{F}_t(u) \cap \mathcal{F}_t(v) = \emptyset \;\Longleftrightarrow\; \text{no prefix-compatible pair in } E_t(u) \times E_t(v) \;\Longleftrightarrow\; d_{\mathrm{SL}}(u, v) \ge 2t + 1.$$
  **Corollary 1** gives a valid metric-free proof that Buschmann–Bystrykh's minimum-$d_{\mathrm{SL}}$ decoder recovers $u$ uniquely from any finite full read $R = x_u \cdot z_{\mathrm{fin}}$ (0/195,446 violations).
- **Decoder ordering & universal necessity — Theorem A (Thm 4, `PROVED` + `VERIFIED`).** Resolves former Conjecture 1 for ALL $q, n, t$:
  $$\mathcal{B}_t(u) \cap \mathcal{B}_t(v) = \emptyset \;\Longrightarrow\; \mathcal{F}_t(u) \cap \mathcal{F}_t(v) = \emptyset \;\Longleftrightarrow\; d_{\mathrm{SL}}(u, v) \ge 2t + 1.$$
  Strictly one-way ($\implies$, never $\iff$).
- **Insufficiency of $d_{\mathrm{SL}} \ge 2t+1$ & exact failure mechanism (Thm 5 & Lem 1, `PROVED` + `VERIFIED`).** Minimal strict separation lengths $n_{\min}(q, t)$: $(2,1)\to 6$, $(2,2)\to 9$, $(3,1),(4,1)\to 4$ (`ACAC`/`CGAA` $\to$ `ACGA`, 396 pairs at $q=4$), $(3,2),(4,2)\to 6$ (`AAACAC`/`GCGAGG` $\to$ `AAGCGA`). At $q=4, n=5, t=1$: 7,716 of 356,238 pairs (`AACAC`/`ACGAA` $\to$ `AACGA`). **Lemma 1 (Four-Branch Decomposition)** proves every $d_{\mathrm{SL}}$-unsound window collision arises strictly from **two net-insertion truncations** ($i, j \le n-1$), never context pull-in (correcting the Aug draft's `M6` prose error).

### 3.2 Tight general-$t$ sufficient rules & exact collision DP `[VERIFIED ON DISK]`

- **Theorem B — Tight $d_L \ge 4t+1$ sufficiency & exact $A_{\mathrm{CF}}$ (Thm 6, `PROVED` + `VERIFIED`).** Metric sandwich $E_t(w) \cap \Sigma_q^n \subseteq \mathcal{B}_t(w) \subseteq E_{2t}(w) \cap \Sigma_q^n$ proves $d_L \ge 4t+1 \implies \mathcal{B}_t$-disjoint (correcting the Aug draft's erroneous $2t+3$). Universally tight: $\max\{d_L(u,v) : \mathcal{B}_t(u)\cap\mathcal{B}_t(v) \ne \emptyset\} = \min(n, 4t)$ for ALL $q \ge 2, t \ge 1, n \ge 1$. Exact $A_{\mathrm{CF}}(q, 4t+1, t) = q$, and $A_{\mathrm{CF}}(q, 5, 1 \mid h \le 2) = 1$ ($q=2$) or $q$ ($q \ge 3$).
- **Theorem C — Tight $d_{\mathrm{SL}} \ge 3t+1$ sufficiency (Thm 7, `PROVED` + `VERIFIED`).** $d_{\mathrm{SL}} \ge 3t+1 \implies \mathcal{B}_t$-disjoint for all $(q,n,t)$, universally tight at $d_{\mathrm{SL}} = 3t$ for all $q \ge 3, t \ge 1, n \ge 4t$ (drop-in sound fix for `DNABarcodes`; binary $n=6t$ verified $t=1..5$).
- **Theorem D — Sharp $O(n^2)$ DP-box criterion (Thm 8, `PROVED` + `VERIFIED`).** $d_{\mathrm{box},t}(u,v) = \min(d_{\mathrm{SL}}(u,v), \min_{\max(0,n-t)\le i,j\le n} D[i,j]) \ge 2t+1$ suffices and simultaneously dominates both $d_L \ge 4t+1$ and $d_{\mathrm{SL}} \ge 3t+1$ (certifying 88.2% of safe pairs at $q=4, n=5, t=1$: 307,542 vs 83,490 vs 66,954).
- **Theorem E — Exact $O(nt^3)$ alphabet-independent collision DP (Thm 9, `PROVED` + `VERIFIED`).** Decides $\mathcal{B}_t(u)\cap\mathcal{B}_t(v) \ne \emptyset$ (and emits a witness $p$) in $O(nt^3)$ time independent of $q$ (0 errors across all 27+ regimes). Additive $\delta_{\mathrm{win}} \ge 2t+1$ is exact at $t=1$ but strictly stronger for $t \ge 2$ (`AAACAC`/`CGAGGG` via `AAACGA`).

### 3.3 Certified optimal separations, corrected `n=5` three-tier table, & empirical audits `[VERIFIED ON DISK]`

- **Open Problem P3(a) SOLVED — Three independently double-certified strict separations $A_{\mathrm{CF}} < \alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$ (Thm 13, `CERTIFIED`):**
  1. Unconstrained $q=3, n=6, t=1$ ($|S|=729$): **$4 < 15 < 16$** (26,170,926 nodes across 118 verified $S_3$ orbits).
  2. Bio-filtered DNA $q=4, n=5, t=1, h \le 2$, GC $40\text{--}60\%$ ($|S|=592$): **$4 < 12 < 13$** (zero-symmetry plain BnB, 2,420,342 nodes).
  3. Homopolymer-free ternary $q=3, n=8, t=1, h \le 1$ ($|S|=384$, gap $= 2$): **$3 < 11 < 13$** (zero-symmetry plain BnB, 1,643,002 nodes).
  All 14 unconstrained binary instances tested ($t=1, n\le 9$; $t=2, n\le 11$) coincide ($\alpha_{\mathrm{ball}} = \alpha_{\mathrm{SL}}$).
- **Corrected $q=4, n=5, t=1$ three-tier table (replaces erroneous `6` / `+50%`):**
  - Unconstrained: $A_{\mathrm{CF}} = 4$ (`CERTIFIED`), $\alpha(d_{\mathrm{SL}}\ge 4) = 4$ (`CERTIFIED`), $16 \le \alpha_{\mathrm{ball}} \le 31$ (`BEST-FOUND` / certified dual LP UB; $\ge 4.00\times$ / $+300\%$ over exact $A_{\mathrm{CF}}$!), $\alpha_{\mathrm{SL}} \ge 17$ (9 collisions).
  - $h \le 2$: $A_{\mathrm{CF}} = 4$ (`CERTIFIED`), $13 \le \alpha_{\mathrm{ball}} \le 26$ (`BEST-FOUND` / LP UB), $\alpha_{\mathrm{SL}} \ge 15$ (6 collisions).
  - Scaling: $n=6$ unc. $39$ vs $8$ ($4.88\times$), $n=6, h\le 2$: $33$ vs $6$ ($5.50\times$), $n=7$ unc. $95$ vs $14$ ($6.79\times$), $n=7, h\le 2$: $81$ vs $13$ ($6.23\times$).
- **Empirical `DNABarcodes`-style audits (52 runs, `result_audits.json`):** 0 full-read collisions across all 52 sets; pervasive silent fixed-window collisions affecting $4.2\%\text{--}44.0\%$ of barcodes in bio-filtered $t=1$ 96-/384-plex plates ($n=8,9,10$) and $66.7\%\text{--}100\%$ of barcodes at $t=2$ ($n=7\text{--}10$). Exact ball-disjoint greedy packing achieves $4.5\times\text{--}6\times$ larger codebooks than $d_L \ge 4t+1$ with 0 collisions.

### 3.4 Sharp constrained indel capacity & general-$t$ LP dominance `[VERIFIED ON DISK]`

- **Bug in Aug draft's `cor:theta` exposed (Prop 1, `PROVED`).** Naive $S_q(n-1, 2h)$ packing diverges exponentially because $\lambda_{q,2h} > \lambda_{q,h}$ strictly, and $(q,h)=(2,1)$ is degenerate ($|S_2(n,1)|=2, \max|C|=1 \ne \Theta(2/n)$).
- **Safe-deletion theorems (Thms 10–12 & Cor 2, `PROVED` + `VERIFIED`).**
  - Elementary non-asymptotic bound ($h \ge 2$): $r_{\mathrm{safe}}(x) \ge \lceil n/(h+2) \rceil$ (tight), giving $|C| \le \nu^*(S_q(n,h)) \le |S_q(n-1,h)| / \lceil n/(h+2) \rceil$.
  - **Exact fractional-matching LP limit** for all $(q, h) \ne (2, 1)$:
    $$\lim_{n\to\infty} \frac{n\,\nu^*(S_q(n,h))}{|S_q(n,h)|} \;=\; C^*_{q,h} \;=\; \frac{1}{q - 1 - p_h(q,h)}, \qquad p_h = \frac{1}{\sum_{m=1}^h m\,\lambda_{q,h}^{h-m}},$$
    proving merging deletions yield zero asymptotic constant gain and closing the upper/lower constant ratio to $q\,C^*_{q,h}$ (**$1.415\times$** at $q=4, h=2$; **$1.350\times$** at $q=4, h=3$).
  - Extended to $t \ge 2$ ($D_t(S_q(n,h)) \subseteq S_q(n-t,(t+1)h)$ tight; $|C| = O(|S_q(n,h)|/n^t)$) and balanced GC windows (preserving $C^*_{4,h}$, Prop 2).
- **Fixed general-$t$ LP dominance (Prop 3, `PROVED`).** Generalized to $1 \le t \le n$, explicitly covers typicality-split bounds, and fixes the Aug draft's inverted "sub-sum" restriction proof ($D_t(x) \subseteq D_t(S)$ keeps every surviving dual constraint *identical*).
- **Classical binary Table 1 baseline (`CERTIFIED` / `[ARCHIVED RUN]`).** Integer optima re-certified ($t=1, n\le 8$: 16, 30; $t=2, n\le 9$: 4, 5, 7, 11; $n=10, t=2 \ge 16$), explicitly citing Sloane (2002) / Applegate (OEIS A000016) and OEIS A057591 / Butenko et al. (2002). Fixed backwards $n=10$ ratio (`>= 1.28` $\to$ `[1.08, 1.28]`, exact `1.279` using published OPT $= 16$).

### 3.5 `framecodes` package `[NOTES ONLY]`
Older Oct 3 notes mention a `framecodes` v0.1.0 Python package for a frame+edit channel. It is **not** in this archive and is kept strictly separate from the `slcodes` manuscript.

## 4. What is still open

1. **Clarke–Ferreira (2004, 2006) full-text check (`TODO`, paywalled):** Verify verbatim whether their LDD equals exact adversarial-context ball disjointness and whether they proved general-$t$ $4t+1$.
2. **Hawkins et al. (PNAS 2018) published lists audit (`TODO`):** Download `barcodes*.txt` from `hawkjo/freebarcodes` and run `audit_literature_and_barcodes.py`.
3. **Certify remaining `†` entries:** Exact $\alpha_{\mathrm{ball}}$ at $q=4, n=5$ (unconstrained $[16, 31]$ and $h\le 2$ $[13, 26]$) and $q=4, n=6$.
4. **Unconstrained binary coincidence (`CONJECTURE`):** Does $\alpha_{\mathrm{ball}} = \alpha_{\mathrm{SL}}$ hold for all unconstrained $q=2$ instances (verified through $t=1, n\le 9$ and $t=2, n\le 11$)?
5. **Constrained capacity constants:** Close the remaining constant factor $q C^*_{q,h}$ ($1.415\times$ at $q=4, h=2$) between Tenengolts and $\nu^*$ for $t=1$, and sharpen $K_{q,h,t}$ for $t \ge 2$.
6. **Classical $n^t$ vs $n^{2t}$ asymptotic gap (out of scope):** Lovász $\vartheta$ at $n=9, 10, t=2$ remains an open exploratory experiment.

## 5. Method lessons

- **Decoder-first framing & exact channel identities** unified Buschmann–Bystrykh, Hawkins FREE divergence, and Clarke–Ferreira into one coherent hierarchy.
- **Verify before proving (including $t \ge 2$ and edge cases like $(q,h)=(2,1)$).** Extrapolating from $t=1$ created the $2t+3$ bug; checking $t=2$ revealed both $4t+1$ tightness and the $\delta_{\mathrm{win}}$ split.
- **Trust JSON over prose & enforce strict anti-drift audits.** A single forensic pass caught four subtle mathematical/proof errors (`cor:theta` spectral gap, Table 1 inverted ratio, `prop:lp` sub-sum inversion, `M6` prose error) alongside stale table numbers and numbering drift.
- **Independent double-certification & verified symmetry groups.** Never apply string reversal to windowed/SL graphs; programmatically verify every symmetry generator on the adjacency bitset, and double-check headline separations with a zero-recoloring plain BnB checker.
- **Script hygiene.** All scripts in `project_files/` and `new_checks_2026-11-21/` are now import-safe (`if __name__ == "__main__":`) and verified by `check_workspace_consistency.py`.

## 6. Epistemic caveats

- All pen-and-paper proofs still await independent human mathematician referee review prior to publication.
- `lean_proofs/WindowedChannel.lean` could not be re-compiled on this host (`lean` not installed), and `slcodes.tex` could not be compiled to PDF on this host (`pdflatex` not installed; static consistency and JSON-to-table parity were verified by `check_workspace_consistency.py`).
- The archived August 2026 HiGHS fractional LP values $\nu^*$ and $<0.1\%$ cutting-plane summary in Table 1 come from runs whose original `del_lp.py` / `strengthen.py` scripts are not in this archive.
