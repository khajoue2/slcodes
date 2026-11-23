# THEORETICAL_PROBLEMS.md
## Status of the theoretical problems of the `slcodes` project

_Updated 2026-11-21. Companion to `project_files/slcodes.tex`, `project_files/CLAIMS.md`, and the four verification reports in `new_checks_2026-11-21/`. Notation: $\Sigma_q$ alphabet of size $q$ ($q=4$ for DNA); $d_L$ = Levenshtein distance; $d_{\mathrm{SL}}$ = sequence--Levenshtein distance (Buschmann--Bystrykh 2013); $E_t(w) = \{x : d_L(w,x) \le t\}$; $\mathcal{F}_t(w) = \{x\cdot z : x \in E_t(w), z \in \Sigma_q^{\mathbb{N}}\}$; $\mathcal{B}_t(w) = \mathrm{win}_n(\mathcal{F}_t(w))$._

---

## P0. Channel framing, exact read-ball identity, and full-read unification (**SOLVED**, all $q, n, t$)

- **Exact window decodability (`slcodes.tex` Thm. 1, `PROVED`):** $C \subseteq \Sigma_q^n$ admits a zero-error window decoder iff $\{\mathcal{B}_t(w)\}_{w\in C}$ are pairwise disjoint (metric-free; formalized in `lean_proofs/WindowedChannel.lean`).
- **Exact read-ball identity & Hawkins FREE equivalence (Thm. 2, `PROVED` + `VERIFIED`):** $p \in \mathcal{B}_t(w) \iff d_{\mathrm{SL}}(w,p) \le t$ for all $q,n,t$; hence $\mathrm{FreeDiv}(u,v) = d_{\mathrm{SL}}(u,v)$ identically on $\Sigma_q^n \times \Sigma_q^n$, and Hawkins et al.'s `DecodeSphere` equals $\mathcal{B}_t(w)$.
- **Unifying full-read characterization (Thm. 3 & Cor. 1, `PROVED` + `VERIFIED`):** For ALL $q \ge 1, t \ge 0$ and ALL $u, v \in \Sigma_q^*$ (equal or unequal lengths):
  $$\mathcal{F}_t(u) \cap \mathcal{F}_t(v) = \emptyset \;\Longleftrightarrow\; \text{no prefix-compatible pair in } E_t(u)\times E_t(v) \;\Longleftrightarrow\; d_{\mathrm{SL}}(u,v) \ge 2t + 1.$$
  Rehabilitates the Buschmann–Bystrykh minimum-$d_{\mathrm{SL}}$ full-read decoder without metric axioms.
- **Insufficiency & exact failure mechanism (Thm. 5 & Lem. 1, `PROVED` + `VERIFIED`):** $d_{\mathrm{SL}} \ge 2t+1$ fails under fixed windows starting at minimal lengths $n_{\min}(2,1)=6$, $n_{\min}(2,2)=9$, $n_{\min}(3,1)=n_{\min}(4,1)=4$ (`ACAC`/`CGAA` $\to$ `ACGA`, 396 pairs at $q=4$), $n_{\min}(3,2)=n_{\min}(4,2)=6$ (`AAACAC`/`GCGAGG` $\to$ `AAGCGA`). Every $d_{\mathrm{SL}}$-unsound window collision arises strictly via two net-insertion truncations ($i, j \le n-1$), never context pull-in.

---

## P1. Universal necessity conjecture (**SOLVED**, all $q, n, t$ — `slcodes.tex` Thm. 4 / Thm. A)

**Theorem (PROVED + VERIFIED):** For all $q \ge 1, n \ge 1, t \ge 0$ and $u, v \in \Sigma_q^n$,
$$\mathcal{B}_t(u) \cap \mathcal{B}_t(v) = \emptyset \;\Longrightarrow\; \mathcal{F}_t(u) \cap \mathcal{F}_t(v) = \emptyset \;\Longleftrightarrow\; d_{\mathrm{SL}}(u,v) \ge 2t + 1.$$
Strictly one-way ($\implies$, never $\iff$). Proved directly by combining window projection $\mathcal{B}_t(w) = \mathrm{win}_n(\mathcal{F}_t(w))$ with Theorem 3 (using geodesic midpoint splitting + right-invariance of $d_L$). Backing: `THEORY_CHANNEL_PROOFS.md` §2, `result_channel_theorems.json`.

---

## P2. Exact windowed sufficiency vs. Clarke–Ferreira (**P2(a) SOLVED; P2(b) OPEN / PAYWALLED**)

- **P2(a) General-$t$ sufficiency & sharper criteria — SOLVED (`PROVED` + `VERIFIED`):**
  1. **Theorem B (`thm:4t1`):** $d_L(u,v) \ge 4t + 1 \implies \mathcal{B}_t(u) \cap \mathcal{B}_t(v) = \emptyset$ for all $(q,n,t)$ (correcting the erroneous $2t+3$ pattern of the Aug draft), with universal exact tightness $\max\{d_L(u,v) : \mathcal{B}_t(u)\cap\mathcal{B}_t(v)\ne\emptyset\} = \min(n, 4t)$ for all $q \ge 2, t \ge 1, n \ge 1$, plus exact $A_{\mathrm{CF}}(q, 4t+1, t) = q$ and $A_{\mathrm{CF}}(q, 5, 1 \mid h\le 2) = 1$ ($q=2$) or $q$ ($q\ge 3$).
  2. **Theorem C (`thm:3t1`):** $d_{\mathrm{SL}}(u,v) \ge 3t + 1 \implies \mathcal{B}_t$-disjoint for all $(q,n,t)$, universally tight at $3t$ for all $q \ge 3, t \ge 1, n \ge 4t$ (binary $n=6t$ verified $t=1..5$).
  3. **Theorem D (`thm:dpbox`):** $O(n^2)$ DP-box criterion $d_{\mathrm{box},t}(u,v) \ge 2t+1$ suffices and simultaneously dominates both $d_L \ge 4t+1$ and $d_{\mathrm{SL}} \ge 3t+1$.
  4. **Theorem E (`thm:dpexact`):** Exact $O(nt^3)$ alphabet-independent 3-way collision DP decides $\mathcal{B}_t(u)\cap\mathcal{B}_t(v)\ne\emptyset$; additive $\delta_{\mathrm{win}} \ge 2t+1$ is exact at $t=1$ but strictly stronger for $t \ge 2$.
- **P2(b) Novelty gate — STILL OPEN (`TODO`, paywalled):** Verified both citations for Clarke & Ferreira (AFRICON 2004, pp. 297–300; *SAIEE Africa Research Journal* 97(2):146–150, 2006), confirming synchronous fixed-length decoding windows and equal-length LDD, but full texts remain paywalled (`LIT_AND_AUDIT_REPORT.md` §1). Comparing LDD verbatim against exact adversarial-context $\mathcal{B}_t$-disjointness and checking whether they proved general-$t$ $4t+1$ remains `TODO`.

---

## P3. The three-tier gap (**P3(a) SOLVED; P3(b)–(c) OPEN**)

Define $A_{\mathrm{CF}}(n) = \max\{|C| : d_L \ge 4t+1\}$, $\alpha_{\mathrm{ball}}(n) = \max\{|C| : \mathcal{B}_t\text{-disjoint}\}$, and $\alpha_{\mathrm{SL}}(n) = \max\{|C| : d_{\mathrm{SL}} \ge 2t+1\}$. Always $A_{\mathrm{CF}} \le \alpha_{\mathrm{ball}} \le \alpha_{\mathrm{SL}}$.

- **P3(a) Separation $\alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$ — SOLVED (`CERTIFIED`, `slcodes.tex` Thm. 13):**
  Three independently double-certified strict separations (`SOLVER_REPORT.md`, `result_optima.json`):
  1. Unconstrained $q=3, n=6, t=1$: **$A_{\mathrm{CF}} = 4 < \alpha_{\mathrm{ball}} = 15 < \alpha_{\mathrm{SL}} = 16$**.
  2. Bio-filtered DNA $q=4, n=5, t=1, h\le 2$, GC $40\text{--}60\%$: **$4 < 12 < 13$**.
  3. Homopolymer-free ternary $q=3, n=8, t=1, h\le 1$: **$3 < 11 < 13$** (gap $= 2$).
  *(At $q=4, n=5, t=1$ unconstrained, correcting the Aug draft's stale `6`: $A_{\mathrm{CF}}=4$ certified, $16 \le \alpha_{\mathrm{ball}} \le 31$, $\alpha_{\mathrm{SL}} \ge 17$, widening to $95$ vs $14$ [$6.79\times$] at $n=7$.)*
- **Open:**
  - **(a') Unconstrained binary coincidence (`CONJECTURE`):** All 14 unconstrained binary instances tested ($t=1, n\le 9$; $t=2, n\le 11$) satisfy $\alpha_{\mathrm{ball}} = \alpha_{\mathrm{SL}}$. Does coincidence hold for all unconstrained $q=2$?
  - **(b) Asymptotics** of $\alpha_{\mathrm{ball}} / A_{\mathrm{CF}}$ and $\alpha_{\mathrm{SL}} / \alpha_{\mathrm{ball}}$ as $n \to \infty$.
  - **(c) Exact certification** of $\alpha_{\mathrm{ball}}$ at $q=4, n=5$ (unconstrained and $h\le 2$) and $n \ge 6$ with alphabet-permutation ($S_4$) symmetry breaking only (never reversal).

---

## P4. Constrained indel capacity (**P4(a)–(c) SOLVED; sharp constants for $t\ge 1$ & $t\ge 2$ OPEN**)

- **Bug in Aug draft exposed (Prop. 1):** Naive $S_q(n-1, 2h)$ packing diverges exponentially ($\lambda_{q,2h} > \lambda_{q,h}$ strictly), and $(q,h)=(2,1)$ is degenerate ($|S_2(n,1)|=2, \max|C|=1 \ne \Theta(2/n)$).
- **P4(a) Resolved for all $(q,h)\ne(2,1)$ (`slcodes.tex` Thms. 10–12 & Cor. 2):**
  - Elementary non-asymptotic bound ($h\ge 2$): $|C| \le \nu^*(S_q(n,h)) \le |S_q(n-1,h)| / \lceil n/(h+2) \rceil$.
  - **Exact fractional-matching LP limit:** $\lim_{n\to\infty} n\,\nu^*(S_q(n,h))/|S_q(n,h)| = C^*_{q,h} = (q - 1 - p_h(q,h))^{-1}$, proving merging deletions give zero asymptotic constant gain and establishing $\frac{1}{q}\frac{|S_q(n,h)|}{n} \le \max|C| \le (C^*_{q,h}+o(1))\frac{|S_q(n,h)|}{n}$ (constant ratio $q\,C^*_{q,h} = 1.415\times$ at $q=4, h=2$ and $1.350\times$ at $q=4, h=3$).
- **P4(b) General $t \ge 2$ (`slcodes.tex` Prop. 2(1)):** Proved tight run-merge $D_t(S_q(n,h)) \subseteq S_q(n-t, (t+1)h)$ and packing bound $|C| \le (K_{q,h,t} + o(1))|S_q(n,h)|/n^t$ for all $(q,h)\ne(2,1)$ and fixed $t \ge 1$.
- **P4(c) GC-content windows (`slcodes.tex` Prop. 2(2)):** Proved GC composition-shift lemma, non-asymptotic combined bound, and preservation of $C^*_{4,h}$ on balanced GC windows $[\alpha n, \beta n]$ ($\alpha < 1/2 < \beta$).
- **Remaining open:** Closing the finite constant gap $q\,C^*_{q,h}$ ($1.415\times$ at $q=4, h=2$) between Tenengolts and $\nu^*$ for $t=1$, and determining the optimal leading constant in $O(|S_q(n,h)|/n^t)$ for $t \ge 2$.

---

## P5. The classical asymptotic gap (OPEN, out of scope — scoped)

For binary $t$-deletion codes, upper bounds give size $\lesssim 2^n / n^t$ while best constructions give $\sim 2^n / n^{2t}$ up to logs.
- **Scoping result (`slcodes.tex` §5 & Table 1):** All sphere-packing-family bounds are dominated by $\nu^*_t$ (Prop. 3, proof fixed). Re-certified Table 1 optima reproduce Sloane (2002) / OEIS A000016 & A057591 / Butenko et al. (2002); fixing the Aug draft's backwards ratio at $n=10, t=2$, the archived MILP $[16, 19]$ gives $\nu^*/\mathrm{OPT} \in [1.08, 1.28]$ (exact $20.468/16 = 1.279$ using published $\mathrm{OPT} = 16$), across $n=7..10$: $1.138, 1.179, 1.173, 1.279$. Decisive undone experiment: Lovász $\vartheta$ at $n=9, 10, t=2$.

---

## P6. Audit problems (**P6(b) SOLVED; P6(a) PARTIALLY SOLVED / LIST AUDIT OPEN**)

- **P6(a) Hawkins et al. (PNAS 2018) FREE divergence:** Exact definition verified and proved equal to $d_{\mathrm{SL}}$ on $\Sigma_q^n \times \Sigma_q^n$ (`FreeDiv == d_SL`, `DecodeSphere == B_t`), confirming `freebarcodes` targets non-overlapping decode spheres rather than naive `FreeDiv >= 2t+1`. Auditing their actual published `barcodes*.txt` lists from `hawkjo/freebarcodes` remains `TODO`.
- **P6(b) `DNABarcodes`-style greedy $d_{\mathrm{SL}} \ge 2t+1$ audits — SOLVED (`VERIFIED`, `result_audits.json`):** Across 52 runs ($n=5\text{--}10, t\in\{1,2\}$), 0 full-read collisions vs. $4.2\%\text{--}44.0\%$ affected barcodes in bio-filtered 96-/384-plex $t=1$ plates and $66.7\%\text{--}100\%$ at $t=2$, with $4.5\times\text{--}6\times$ size recovery via exact ball-disjoint greedy vs. $d_L \ge 4t+1$.
