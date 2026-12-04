# Theoretical Problems & Research Roadmap (`slcodes`)

*A structured guide to the seven theoretical and audit tracks (`P0`–`P6`) investigated in [`project_files/slcodes.tex`](slcodes.tex). For the 1-to-1 theorem-to-evidence ledger, see [`CLAIMS.md`](CLAIMS.md).*

### Quick Notation
- $\Sigma_q$: alphabet of size $q$ ($q = 4$ for DNA).
- $d_L$: classical Levenshtein edit distance; $d_{\mathrm{SL}}$: sequence–Levenshtein distance (Buschmann & Bystrykh 2013).
- $E_t(w) = \{x : d_L(w, x) \le t\}$: isolated $t$-edit ball.
- $\mathcal{F}_t(w) = \{x \cdot z : x \in E_t(w),\; z \in \Sigma_q^{\mathbb{N}}\}$: full-read channel output set.
- $\mathcal{B}_t(w) = \mathrm{win}_n(\mathcal{F}_t(w))$: fixed $n$-base window read ball.
- $S_q(n, h)$: length-$n$ strings over $\Sigma_q$ with maximum homopolymer run length $\le h$.

---

## Status at a Glance

| Track | Core Question | Status | Manuscript Reference |
|---|---|---|---|
| **P0** | Channel unification & exact full-read characterization | **Solved** (all $q, n, t$) | Thms. 1–3, 5; Cor. 1; Lem. 1 |
| **P1** | Universal necessity of $d_{\mathrm{SL}} \ge 2t+1$ for window decodability | **Solved** (all $q, n, t$) | Thm. 4 (`Necessity.lean`) |
| **P2** | Tight windowed sufficiency rules, exact DP, & Clarke–Ferreira $\mathrm{LD}_d$ | **Solved** (all $q, n, t$) | Thms. 6–10; Prop. 1 |
| **P3** | Three-tier separation ($A_{\mathrm{CF}} \le \alpha_{\mathrm{ball}} \le \alpha_{\mathrm{SL}}$), windowed packing, & lifting | **Solved** (minor DNA $n=6$ gap remains) | Thms. 10–16, 22–23; Tables 1, 3 |
| **P4** | Homopolymer-constrained Levenshtein capacity & $q$-ary syndrome barriers | **Solved** (classical $q \ge 3$ constant gap open) | Lems. 2–6; Props. 2–3; Thms. 17–21, 24; Cor. 2 |
| **P5** | Classical binary $n^t$ vs. $n^{2t}$ multi-deletion gap (LP & SDP limits) | **Scoped & Certified** through $n=10$ (classical open) | Prop. 4; Table 2 |
| **P6** | Real-world audits of Hawkins `freebarcodes` & `DNABarcodes`-style sets | **Solved** | §6–§7; Table 4 |

---

## P0. Channel Unification & Exact Full-Read Characterization (**Solved**, all $q, n, t$)

- **Exact window decodability (Theorem 1):** A codebook $C \subseteq \Sigma_q^n$ admits a zero-error fixed-window decoder if and only if its read balls $\{\mathcal{B}_t(w)\}_{w \in C}$ are pairwise disjoint (metric-free; formalized in [`WindowedChannel.lean`](../lean_proofs/WindowedChannel.lean)).
- **Exact read-ball identity & Hawkins FREE equivalence (Theorem 2):** For all $q, n, t$ and $w, p \in \Sigma_q^n$, $p \in \mathcal{B}_t(w) \iff d_{\mathrm{SL}}(w, p) \le t$. Hence Hawkins et al.'s `FreeDiv` equals $d_{\mathrm{SL}}$ identically on $\Sigma_q^n \times \Sigma_q^n$, and their `DecodeSphere` coincides with $\mathcal{B}_t(w)$.
- **Full-read exact characterization (Theorem 3 & Corollary 1):** For all $q \ge 1, t \ge 0$ and all $u, v \in \Sigma_q^*$ (even unequal lengths):
  $$\mathcal{F}_t(u) \cap \mathcal{F}_t(v) = \emptyset \;\Longleftrightarrow\; \text{no prefix-compatible pair in } E_t(u)\times E_t(v) \;\Longleftrightarrow\; d_{\mathrm{SL}}(u,v) \ge 2t + 1.$$
  This yields a valid metric-free proof that Buschmann & Bystrykh's minimum-$d_{\mathrm{SL}}$ decoder is zero-error on full reads.
- **Insufficiency under fixed windows & exact failure mechanism (Theorem 5 & Lemma 1):** Minimal separation lengths $n_{\min}(q, t)$ are $(2,1)\to 6$, $(2,2)\to 9$, $(3,1),(4,1)\to 4$ (`ACAC`/`CGAA` $\to$ `ACGA`, 396 pairs at $q=4$—verbatim inside Buschmann & Bystrykh's own Table 2 example), and $(3,2),(4,2)\to 6$ (`AAACAC`/`GCGAGG` $\to$ `AAGCGA`). Lemma 1 proves that every $d_{\mathrm{SL}}$-unsound window collision comes strictly from **two net-insertion truncations**, never downstream context pull-in.

---

## P1. Universal Necessity of $d_{\mathrm{SL}} \ge 2t+1$ (**Solved**, all $q, n, t$)

- **Theorem 4 (resolves former Conjecture 1):** For all $q \ge 1, n \ge 1, t \ge 0$ and $u, v \in \Sigma_q^n$,
  $$\mathcal{B}_t(u) \cap \mathcal{B}_t(v) = \emptyset \;\Longrightarrow\; \mathcal{F}_t(u) \cap \mathcal{F}_t(v) = \emptyset \;\Longleftrightarrow\; d_{\mathrm{SL}}(u,v) \ge 2t + 1.$$
  The implication is strictly one-way ($\implies$, never $\iff$). Proved via window projection $\mathcal{B}_t(w) = \mathrm{win}_n(\mathcal{F}_t(w))$ together with Theorem 3, and machine-checked in [`Necessity.lean`](../lean_proofs/Necessity.lean).

---

## P2. Tight Windowed Sufficiency Criteria & Clarke–Ferreira Comparison (**Solved**)

### General-$t$ Sufficiency & Exact Algorithms
1. **Full-edit $d_L \ge 4t+1$ (Theorem 6):** Extends Clarke & Ferreira's pure-indel $4s+1$ bound to full edits (correcting an earlier erroneous $2t+3$ extrapolation), proves universal tightness $\max\{d_L(u,v) : \mathcal{B}_t(u)\cap\mathcal{B}_t(v)\ne\emptyset\} = \min(n, 4t)$, and determines exact $A_{\mathrm{CF}}(q, 4t+1, t) = q$ and $A_{\mathrm{CF}}(q, 5, 1 \mid h\le 2) = 1$ ($q=2$) or $q$ ($q\ge 3$).
2. **Tight $d_{\mathrm{SL}} \ge 3t+1$ (Theorem 7):** Guarantees $\mathcal{B}_t$-disjointness for all $(q, n, t)$ and is universally tight at $3t$ for $q \ge 3, n \ge 4t$ and $q = 2, n \ge 6t$.
3. **Dominating $O(n^2)$ DP-box test (Theorem 8):** $d_{\mathrm{box},t}(u, v) \ge 2t+1$ guarantees $\mathcal{B}_t$-disjointness and simultaneously dominates both $d_L \ge 4t+1$ and $d_{\mathrm{SL}} \ge 3t+1$.
4. **Exact $O(nt^3)$ collision DP (Theorem 9):** Alphabet-independent 3-way dynamic program deciding $\mathcal{B}_t(u)\cap\mathcal{B}_t(v)\ne\emptyset$; also shows additive $\delta_{\mathrm{win}} \ge 2t+1$ is exact at $t=1$ yet strictly conservative for $t \ge 2$.
5. **$t$-symbol prefix-padding (Theorem 10):** $d_{\mathrm{SL}}(u[:n-t], v[:n-t]) \ge 2t+1 \implies d_{\mathrm{box},t}(u,v) \ge 2t+1 \implies \mathcal{B}_t$-disjoint, proving the universal sandwich $1 \le \alpha_{\mathrm{SL}}/\alpha_{\mathrm{ball}} \le q^t$ (plus a constrained $S_q(n,h)$ analogue).

### Comparison with Clarke & Ferreira's $\mathrm{LD}_d$ Metric (Proposition 1)
Verified directly against the open-access full text of Clarke & Ferreira (*SAIEE Africa Research Journal* 97(2):146–150, 2006, `DOI:10.23919/saiee.2006.9488003`):
- Their channel is pure-indel only (no substitutions), and their Prop. 3 proves pure-indel $4s+1$ sufficiency without substitutions or tightness.
- Their metric $\mathrm{LD}_d$ satisfies $\mathcal{B}_s^{\mathrm{indel}}(w) \subseteq B_{\mathrm{LD}_d}(w, s) = (\mathcal{B}_1^{\mathrm{indel}})^s(w)$ always: **exact** for pure indels at $s = 1$, **strictly conservative** for $s \ge 2$ (`00010` $\to$ `10011` at $n=5, s=2$; 18 binary pairs at $n=7, s=2$, e.g. `0000010`/`1001111`), and unsound under substitutions (46 missed full-edit collisions at $q=2, n=5, s=1$).

---

## P3. The Three-Tier Gap, Windowed Sphere-Packing, & Lifting (**Solved**; minor finite gaps open)

Let $A_{\mathrm{CF}}(n) = \max\{|C| : d_L \ge 4t+1\}$, $\alpha_{\mathrm{ball}}(n) = \max\{|C| : \mathcal{B}_t\text{-disjoint}\}$, and $\alpha_{\mathrm{SL}}(n) = \max\{|C| : d_{\mathrm{SL}} \ge 2t+1\}$, so $A_{\mathrm{CF}} \le \alpha_{\mathrm{ball}} \le \alpha_{\mathrm{SL}}$.

- **Ten certified strict optimal separations (Theorem 22):**
  - **Unconstrained binary separations at both $t=1$ and $t=2$:** At $q=2, n=10, t=1$, **all three tiers are certified exact**: $A_{\mathrm{CF}} = 8 < \alpha_{\mathrm{ball}} = 26 < \alpha_{\mathrm{SL}} = 27$ ($3.25\times$ over $A_{\mathrm{CF}}$, pinning $n=10$ as the minimal unconstrained binary $t=1$ separation length, double-certified via independent C99 Tomita MCS certifiers); at $q=2, n=12, t=2$, $\alpha_{\mathrm{ball}} = 7 < \alpha_{\mathrm{SL}} = 8$ (plus three constrained binary separations: $(2,9,1,h\le 3)$ [$10<11$], $(2,12,1,h\le 2)$ [$14<15$], and $(2,13,2,h\le 2)$ [$2<3$]).
  - **Exact DNA optima:** At $q=4, n=5, t=1$, unconstrained $4 < 16 < 17$ (all three certified exact! $4.00\times$ gain over $A_{\mathrm{CF}}$); $h \le 2$: $4 < 13 < 15$; $h \le 2$ with GC 40–60%: $4 < 12 < 13$. At $q=4, n=6, t=1$, exact double-certified $A_{\mathrm{CF}} = 8$ for both unconstrained and $h \le 2$, with Schrijver $\vartheta'$ SDP UBs giving $44 \le \alpha_{\mathrm{ball}} \le 62$ ($\ge 5.500\times$) unconstrained and $37 \le \alpha_{\mathrm{ball}} \le 54$ ($\ge 4.625\times$) for $h \le 2$.
  - **Ternary optima:** $(3,6,1)$ unconstrained ($4 < 15 < 16$) and $(3,8,1), h\le 1$ ($3 < 11 < 13$).
- **Windowed sphere-packing limits (Theorems 13–14):**
  - Exact closed-form $|\mathcal{B}_1(w)|$ with uniform mean $3(q-1)n - 2q + 3q\cdot q^{-n}$.
  - Exact $t=1$ windowed LP limit $1/(3(q-1))$ ($3\times$ sharper than classical 1-edit/1-indel, proving a strict capacity penalty $\limsup \alpha_{\mathrm{ball}}(2,n,1)/A_1^{\mathrm{edit}}(2,n) \le 2/3 < 1$).
  - General-$t$ exact windowed LP limit $1/c_t(q)$ plus constrained $S_q(n,h)$ windowed upper bounds (exact $h=1$ limit $(q-1)/((q-2)(3q-4))$; DNA $(4,2)$ constant $0.1265$, $2.80\times$ tighter than $C^*_{4,2}$).
- **Unconstrained & constrained lifting, guard classifications, + unbounded separation (Theorems 11–12, 15–16, & 23):**
  - Sharp constant-suffix lifting over $\Sigma_q^n$ ($s_t = 1^t 0^{t+1}$ and dual $s'_t = 1^{t+1}0^t$, length $2t+1$) and over *every* $S_q(n,h)$ with $(q,h)\ne(2,1)$ and $t \ge 1$ (sharp length $2t+1$ via $\{\mathsf{A},\mathsf{C}\}^t\{\mathsf{G},\mathsf{T}\}^{t+1}$ for DNA $q \ge 4, h \ge 1$; $L = 6t$ and dyadic $O(t)$ lifts for $q=3,h=1$ and $q=2,h\ge 2$), plus **exact universal constant-guard classifications** (Theorem 23: $N_1(q) = q^2(q-1) \iff g_1 \ne g_3$ at $t=1$, machine-checked in `GuardsAndBarriers.lean`, sharpening ternary $(3,1,1)$ to $L=3$ via `012`; and $N_2(q) = q(q-1)(q^3-2q^2-2q+6)$ at $t=2$, uncovering $24$ non-disjoint `abcbd` DNA guards).
  - Proves capacity equivalence $\alpha_{\mathrm{ball}} = \Theta(\alpha_{\mathrm{SL}}) = \Theta(A_t^{\mathrm{edit}})$ and unconditional separation $\alpha_{\mathrm{ball}}/A_{\mathrm{CF}} = \Omega(\ln n) \to \infty$ both unconstrained and over $S_q(n,h)$.
  - Explicit $2\times$-sharper adaptive 2-bit binary VT code ($\ge \lceil 2^n/(8(n-2))\rceil$, zero boundary loss in $S_2(n,h)$ for $h\ge 2$, attaining exact optima $6, 10$ at $n=9,11$) and DNA $q=4$ counterpart.
- **Remaining minor open item:** Exact $\alpha_{\mathrm{ball}}(4,6,1)$ ($[44, 62]$ unc., $[37, 54]$ $h\le 2$).

---

## P4. Homopolymer-Constrained Levenshtein Capacity (**Solved**; classical $q \ge 3$ constant gap open)

- **Why naive run-merge packing fails (Proposition 2):** Packing single deletions in $S_q(n-1, 2h)$ diverges exponentially because $\lambda_{q,2h} > \lambda_{q,h}$, and $(q, h) = (2, 1)$ is degenerate ($\max|C| = 1$).
- **Exact $t=1$ & general-$t$ LP limits via safe deletions (Lemmas 2–6, Theorems 17–20, Corollary 2):**
  - Elementary non-asymptotic $h \ge 2$ bound ($r_{\mathrm{safe}}(x) \ge \lceil n/(h+2)\rceil$) and sharp distance-3 safe $t$-deletion ball bound ($d=2$ fails at `01010`/`010101`).
  - Exact general-$t$ constrained $t$-deletion LP limit $\lim n^t\,\nu^*_t(S_q(n,h))/|S_q(n,h)| = t!\,(C^*_{q,h})^t = t!/(q - 1 - p_h)^t$ for all $(q, h) \ne (2, 1)$ and fixed $t \ge 1$ (generalizing Levenshtein 1966; verified on 26 exact $t=2$ constrained LPs).
- **Sharp lower bounds & coset audits (Theorems 19 & 21, Proposition 3):**
  - $2\times$ binary constrained VT improvement ($1.382\times$ gap at $h=2$, $1.110\times$ at $h=3$, $1.043\times$ at $h=4$).
  - Exact Parry safe-substitution mean $\mu_{\mathrm{sub}}(q,h)$, explicit constrained $t$-deletion and $t$-edit GV lower bounds, and local triangle sparsity + Shearer (1983) proving $A_t^{\mathrm{del}}(S_q(n,h)) \ge A_t^{\mathrm{edit}}(S_q(n,h)) = \Omega_{q,h,t}(|S_q(n,h)|\ln n / n^{2t})$.
  - Preservation of $t!\,(C^*_{4,h})^t$ on balanced GC windows.
  - Audits of Tenengolts (`max/avg = 1.0014`) and Nguyen–Cai–Siegel (2024) Differential VT (`max/avg = 1.000073` at $q=4,h=2,n=12$) confirm that $qn$-coset partitions remain at $1/q$; Remark 3 proves the $q \ge 3$ sum-class partition barrier ($\ge qn$ classes for any $(\sum x_i \bmod q, g(x))$ syndrome, formalized in `GuardsAndBarriers.lean`), triple-certifies $A_3(2..5)=3,5,11,24$, $A_4(2..4)=4,8,24$, and $A_3(6) \in [57, 61]$ (with $A_3(7)\in[134,153]$, $A_4(5)\in[65,69]$, $A_4(6)\in[204,231]$), and tightens chromatic / fractional-chromatic separations ($12 \le \chi(G_3(5)) \le 13$, $\chi_f(G_3(5)) < 12$), while **Theorem 24** establishes exact abelian-group thresholds $|G|_{\min}(2k,n) = (n+1)k^n$ (DNA $(n+1)2^n$) and $|G|_{\min}(3,n) = 2^{n+1}-1$ (base $\lceil q/2 \rceil \ge 2$) for position-linear deletion syndromes plus two-part step-comparison codomain barriers; beating $1/q$ toward $1/(q-1)$ asymptotically remains open even unconstrained ($h = \infty$).

---

## P5. Classical Binary Multi-Deletion Gap (**Scoped & Certified** through $n = 10$; classical open)

For binary $t$-deletion codes, upper bounds scale like $\lesssim 2^n / n^t$ while best constructions scale like $\sim 2^n / n^{2t}$ up to logarithmic factors.

- **LP & OPT certification (Proposition 4 & Table 2):** All sphere-packing-family bounds are dominated by $\nu^*_t$. All 8 classical binary fractional LPs $\nu^*$ (duality gap $\le 1.42 \times 10^{-14}$) and all 8 exact integer optima—including $\mathrm{OPT}(n=10, t=2) = 16$ (exact ratio $1.279$, OEIS A000016 & A057591)—are certified on disk ([`result_deep_bounds.json`](../new_checks_2026-11-21/result_deep_bounds.json)).
- **Degree-2 SDP limits (Lovász $\vartheta$ & Schrijver $\vartheta'$):** Full-$N \times N$ Cholesky+Gershgorin certified SDPs on $G_2(\{0,1\}^n)$ for $n = 6\text{--}10, t = 2$ cut 50%–68% of $\nu^* - \mathrm{OPT}$ and certify the exact floor at $n = 6, 7, 8, 9$ ($4, 5, 7, 11$). At $n = 10$, however, our full-$1024 \times 1024$ primal PSD witness proves $\vartheta(G_2(\{0,1\}^{10})) \ge 17.112 > 16 = \mathrm{OPT}$, showing degree-2 SDP still leaves a growing integrality gap ([`result_open_problems.json`](../new_checks_2026-11-21/result_open_problems.json)).

---

## P6. Real-World Barcode Audits (**Solved**)

- **Hawkins et al. (PNAS 2018) published `freebarcodes` lists:** All **42 official lists** (`hawkjo/freebarcodes` `master`, SHA `2aa1e6f4`, 187,888 barcodes total) were audited: 38 lists 100% exhaustively across 1,781,477,196 pairs plus 1,387,285 neighbor+random pairs on the 4 largest $t=2$ lists. Result: **zero fixed-window and zero full-read collisions**, operating at $\min d_{\mathrm{SL}} = \min d_L = 2t+1 < 4t+1$ (43.9% of `barcodes14-2.txt` pairs have $d_L \le 8$), achieving $2.50\times\text{--}5.15\times$ over $A_{\mathrm{CF}}$ and 10/12 (83.3%) of our certified bio-filtered optimum at $n=5, t=1$ ([`HAWKINS_AUDIT_REPORT.md`](../new_checks_2026-11-21/HAWKINS_AUDIT_REPORT.md)).
- **`DNABarcodes`-style greedy $d_{\mathrm{SL}} \ge 2t+1$ designs:** Across 52 runs ($n = 5\text{--}10, t \in \{1, 2\}$), full-read collisions are identically zero while silent fixed-window collisions affect **4.2%–44.0%** of barcodes in bio-filtered 96-/384-plex $t=1$ plates and **66.7%–100%** at $t=2$, with $4.5\times\text{--}6\times$ size recovery via exact ball-disjoint greedy versus $d_L \ge 4t+1$ ([`result_audits.json`](../new_checks_2026-11-21/result_audits.json)).
