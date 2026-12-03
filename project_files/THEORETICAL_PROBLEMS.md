# THEORETICAL_PROBLEMS.md
## Status of the theoretical problems of the `slcodes` project

_Updated 2026-11-22 (Phase 4 complete). Companion to `project_files/slcodes.tex`, `project_files/CLAIMS.md`, and the ten verification reports in `new_checks_2026-11-21/`. Notation: $\Sigma_q$ alphabet of size $q$ ($q=4$ for DNA); $d_L$ = Levenshtein distance; $d_{\mathrm{SL}}$ = sequence--Levenshtein distance (Buschmann--Bystrykh 2013); $E_t(w) = \{x : d_L(w,x) \le t\}$; $\mathcal{F}_t(w) = \{x\cdot z : x \in E_t(w), z \in \Sigma_q^{\mathbb{N}}\}$; $\mathcal{B}_t(w) = \mathrm{win}_n(\mathcal{F}_t(w))$._

---

## P0. Channel framing, exact read-ball identity, and full-read unification (**SOLVED**, all $q, n, t$)

- **Exact window decodability (`slcodes.tex` Thm. 1, `PROVED`):** $C \subseteq \Sigma_q^n$ admits a zero-error window decoder iff $\{\mathcal{B}_t(w)\}_{w\in C}$ are pairwise disjoint (metric-free; formalized in `lean_proofs/WindowedChannel.lean`).
- **Exact read-ball identity & Hawkins FREE equivalence (Thm. 2, `PROVED` + `VERIFIED`):** $p \in \mathcal{B}_t(w) \iff d_{\mathrm{SL}}(w,p) \le t$ for all $q,n,t$; hence $\mathrm{FreeDiv}(u,v) = d_{\mathrm{SL}}(u,v)$ identically on $\Sigma_q^n \times \Sigma_q^n$, and Hawkins et al.'s `DecodeSphere` equals $\mathcal{B}_t(w)$.
- **Unifying full-read characterization (Thm. 3 & Cor. 1, `PROVED` + `VERIFIED`):** For ALL $q \ge 1, t \ge 0$ and ALL $u, v \in \Sigma_q^*$ (equal or unequal lengths):
  $$\mathcal{F}_t(u) \cap \mathcal{F}_t(v) = \emptyset \;\Longleftrightarrow\; \text{no prefix-compatible pair in } E_t(u)\times E_t(v) \;\Longleftrightarrow\; d_{\mathrm{SL}}(u,v) \ge 2t + 1.$$
  Rehabilitates the Buschmann–Bystrykh minimum-$d_{\mathrm{SL}}$ full-read decoder without metric axioms.
- **Insufficiency & exact failure mechanism (Thm. 5 & Lem. 1, `PROVED` + `VERIFIED`):** $d_{\mathrm{SL}} \ge 2t+1$ fails under fixed windows starting at minimal lengths $n_{\min}(2,1)=6$, $n_{\min}(2,2)=9$, $n_{\min}(3,1)=n_{\min}(4,1)=4$ (`ACAC`/`CGAA` $\to$ `ACGA`, 396 pairs at $q=4$, verbatim inside Buschmann–Bystrykh's own p. 5 / Table 2 example), $n_{\min}(3,2)=n_{\min}(4,2)=6$ (`AAACAC`/`GCGAGG` $\to$ `AAGCGA`). Every $d_{\mathrm{SL}}$-unsound window collision arises strictly via two net-insertion truncations ($i, j \le n-1$), never context pull-in.

---

## P1. Universal necessity conjecture (**SOLVED**, all $q, n, t$ — `slcodes.tex` Thm. 4 / Thm. A)

**Theorem (PROVED + VERIFIED):** For all $q \ge 1, n \ge 1, t \ge 0$ and $u, v \in \Sigma_q^n$,
$$\mathcal{B}_t(u) \cap \mathcal{B}_t(v) = \emptyset \;\Longrightarrow\; \mathcal{F}_t(u) \cap \mathcal{F}_t(v) = \emptyset \;\Longleftrightarrow\; d_{\mathrm{SL}}(u,v) \ge 2t + 1.$$
Strictly one-way ($\implies$, never $\iff$). Proved via window projection $\mathcal{B}_t(w) = \mathrm{win}_n(\mathcal{F}_t(w))$ + Theorem 3 (formalized in `lean_proofs/Necessity.lean`). Backing: `THEORY_CHANNEL_PROOFS.md` §2, `result_channel_theorems.json`.

---

## P2. Exact windowed sufficiency vs. Clarke–Ferreira (**P2(a) & P2(b) BOTH SOLVED!**)

- **P2(a) General-$t$ sufficiency & sharper criteria — SOLVED (`PROVED` + `VERIFIED`):**
  1. **Theorem B (`thm:4t1`):** Extends Clarke–Ferreira's pure-indel $4s+1$ bound to full edits $d_L(u,v) \ge 4t + 1 \implies \mathcal{B}_t(u) \cap \mathcal{B}_t(v) = \emptyset$ for all $(q,n,t)$ (correcting the erroneous $2t+3$ of the Aug draft), with universal exact tightness $\max\{d_L(u,v) : \mathcal{B}_t(u)\cap\mathcal{B}_t(v)\ne\emptyset\} = \min(n, 4t)$ for all $q \ge 2, t \ge 1, n \ge 1$, plus exact $A_{\mathrm{CF}}(q, 4t+1, t) = q$ and $A_{\mathrm{CF}}(q, 5, 1 \mid h\le 2) = 1$ ($q=2$) or $q$ ($q\ge 3$).
  2. **Theorem C (`thm:3t1`):** $d_{\mathrm{SL}}(u,v) \ge 3t + 1 \implies \mathcal{B}_t$-disjoint for all $(q,n,t)$, universally tight at $3t$ for all $q \ge 3, t \ge 1, n \ge 4t$ AND all $q = 2, t \ge 1, n \ge 6t$ ($n=6t$ verified minimal at $t=1, 2$).
  3. **Theorem D (`thm:dpbox`):** $O(n^2)$ DP-box criterion $d_{\mathrm{box},t}(u,v) \ge 2t+1$ suffices and simultaneously dominates both $d_L \ge 4t+1$ and $d_{\mathrm{SL}} \ge 3t+1$.
  4. **Theorem E (`thm:dpexact`):** Exact $O(nt^3)$ alphabet-independent 3-way collision DP decides $\mathcal{B}_t(u)\cap\mathcal{B}_t(v)\ne\emptyset$; additive $\delta_{\mathrm{win}} \ge 2t+1$ is exact at $t=1$ but strictly stronger for $t \ge 2$.
  5. **Theorem F (`thm:prefix-pad`):** $t$-symbol prefix-padding $d_{\mathrm{SL}}(u[:n-t], v[:n-t]) \ge 2t+1 \implies d_{\mathrm{box},t}(u,v) \ge 2t+1 \implies \mathcal{B}_t$-disjoint (dominating Thm. C) and universal sandwich $1 \le \alpha_{\mathrm{SL}}/\alpha_{\mathrm{ball}} \le q^t$ (plus $S_q(n,h)$ analogue).
- **P2(b) Clarke–Ferreira novelty gate — SOLVED (`PROVED` + `VERIFIED`, Prop. 1 / `prop:cf-ldd`):**
  Retrieved the official open-access full text of Clarke & Ferreira, *SAIEE Africa Research Journal* 97(2):146–150 (June 2006, `DOI:10.23919/saiee.2006.9488003`, expanded reprint of AFRICON 2004; also ISIT 2004):
  1. Their channel is **pure-indel only** (*"This study assumes no additive errors are present"*, §2 p. 146) and their Prop. 3 already proves general-$s$ pure-indel $LD(Q) \ge 2(|i-d|+i+d)+1 \le 4s+1$ (without substitutions or tightness).
  2. Their metric $\mathrm{LD}_d$ satisfies $\mathcal{B}_s^{\mathrm{indel}}(w) \subseteq B_{\mathrm{LD}_d}(w, s) = (\mathcal{B}_1^{\mathrm{indel}})^s(w)$ always: **exact** for pure indels at $s = 1$, **strictly conservative** for $s \ge 2$ (`00010` $\to$ `10011` at $n=5, s=2$; 18 binary pairs at $n=7, s=2$, e.g. `0000010`/`1001111`), and unsound under substitutions ($46$ missed full-edit collisions at $q=2, n=5, s=1$). Backing: `HAWKINS_AUDIT_REPORT.md`, `result_hawkins_audit.json`, `results/verify_cf_ldd.json`.

---

## P3. The three-tier gap & windowed sphere-packing theory (**P3(a), P3(a'), P3(b) unconstrained & constrained, windowed packing, and $n=5$ / $n=6$ $A_{\mathrm{CF}}$ ALL SOLVED!**)

Define $A_{\mathrm{CF}}(n) = \max\{|C| : d_L \ge 4t+1\}$, $\alpha_{\mathrm{ball}}(n) = \max\{|C| : \mathcal{B}_t\text{-disjoint}\}$, and $\alpha_{\mathrm{SL}}(n) = \max\{|C| : d_{\mathrm{SL}} \ge 2t+1\}$. Always $A_{\mathrm{CF}} \le \alpha_{\mathrm{ball}} \le \alpha_{\mathrm{SL}}$.

- **P3(a) & P3(a') Finite optimal separations — SOLVED (`CERTIFIED`, `slcodes.tex` Thm. 22):**
  **Ten** double-certified strict optimal separations across $q \in \{2, 3, 4\}, t \in \{1, 2\}$ (`SOLVER_REPORT.md`, `DEEP_SOLVER_REPORT.md`, `OPEN_PROBLEMS_SOLVER_REPORT.md`, `swarm_2026-12-01/`):
  - **Unconstrained binary $t=1$ AND $t=2$ BOTH SEPARATED (`P3(a')` + `binary_n10`):** At $q=2, n=10, t=1$: **$\alpha_{\mathrm{ball}} = 26 < 27 \le \alpha_{\mathrm{SL}} \le 43$** (double-independent certified via C99 Tomita MCS `bbmc_certify_n10.c` + audited GPU RDS + stdlib check of 27-word SL code `gpu_sl_T27.json` with 3 silent collisions), proving $n=10$ is the exact minimal separation length for unconstrained binary $t=1$. At $q=2, n=12, t=2$ ($\{0,1\}^{12}$): **$\alpha_{\mathrm{ball}} = 7 < \alpha_{\mathrm{SL}} = 8$** (double-certified; 6 collisions). Plus three constrained binary separations: $(2,9,1,h\le 3)$ ($10 < 11$), $(2,12,1,h\le 2)$ ($14 < 15$), $(2,13,2,h\le 2)$ ($2 < 3$).
  - **DNA $q=4, n=5, t=1$ & $n=6, t=1$ (`sl_n5` + `ball_n6`):** At $n=5$: Unconstrained **$A_{\mathrm{CF}} = 4 < \alpha_{\mathrm{ball}} = 16 < \alpha_{\mathrm{SL}} = 17$** (**all three certified exact!** $4.00\times$); $h \le 2$: **$4 < 13 < 15$**; $h \le 2$, GC $40\text{--}60\%$: **$4 < 12 < 13$**. At $n=6$: **double-certified exact $A_{\mathrm{CF}} = 8$** for both unconstrained and $h \le 2$, with verified codebooks and pure-stdlib exact-integer-certified Schrijver $\vartheta'$ SDP UBs giving **$44 \le \alpha_{\mathrm{ball}} \le 62$** ($\ge 5.500\times$) unconstrained and **$37 \le \alpha_{\mathrm{ball}} \le 54$** ($\ge 4.625\times$) for $h \le 2$.
  - **Ternary:** $(3,6,1)$ unconstrained **$4 < 15 < 16$**; $(3,8,1), h\le 1$ **$3 < 11 < 13$** (gap 2).
- **P3(b) Asymptotic three-tier separation & windowed sphere-packing — SOLVED BOTH UNCONSTRAINED AND OVER $S_q(n,h)$ (`PROVED` + `VERIFIED`, `slcodes.tex` Thms. 10–16 / F–H & W.1–W.8):**
  - **Theorems G & H (`thm:suffix-lift`, `thm:asymp-sep`):** Unconstrained sharp $1^t 0^{t+1}$ lift ($\alpha_{\mathrm{ball}} = \Theta(\alpha_{\mathrm{SL}}) = \Theta(A_t^{\mathrm{edit}})$) and $\alpha_{\mathrm{ball}}/A_{\mathrm{CF}} = \Omega_{q,t}(\ln n) \to \infty$ for all $q \ge 2, t \ge 1$.
  - **Theorems W.1–W.4 (`thm:b1-exact`, `thm:bt-packing`):** Exact closed-form $|\mathcal{B}_1(w)|$, exact uniform mean $3(q-1)n - 2q + 3q\cdot q^{-n}$, exact $t=1$ windowed LP limit $\frac{1}{3(q-1)}$ ($3\times$ sharper than classical 1-edit/1-indel, proving strict capacity penalty $\limsup \alpha_{\mathrm{ball}}(2,n,1)/A_1^{\mathrm{edit}}(2,n) \le 2/3 < 1$), exact general-$t$ windowed LP limit $1/c_t(q)$, and constrained $S_q(n,h)$ windowed UBs (exact $h=1$ limit $\frac{q-1}{(q-2)(3q-4)}$; DNA $(4,2)$ $0.1265$, $2.80\times$ tighter than $C^*_{4,2}$).
  - **Theorems W.5–W.6 (`thm:constr-lift`):** Complete homopolymer-constrained lifting over $S_q(n,h)$ for ALL $(q,h)\ne(2,1)$ and ALL $t \ge 1$ (sharp length $2t+1$ via $\{\mathsf{A},\mathsf{C}\}^t\{\mathsf{G},\mathsf{T}\}^{t+1}$ for DNA $q \ge 4, h \ge 1$; $O(t)$ lifts for $q=3,h=1$ & $q=2,h\ge 2$), proving constrained $\alpha_{\mathrm{ball}}(S_q(n,h),t)=\Theta(\alpha_{\mathrm{SL}})=\Theta(A_t^{\mathrm{edit}})$ and unconditional $\alpha_{\mathrm{ball}}(S_q(n,h),t)/A_{\mathrm{CF}}(S_q(n,h),t) = \Omega_{q,h,t}(\ln n) \to \infty$.
  - **Theorem W.7 & Prop. W.8 (`thm:adapt-vt`):** Exact $2\times$-sharper explicit binary $t=1$ adaptive 2-bit suffix VT code ($\ge \lceil 2^n/(8(n-2))\rceil$, zero loss in $S_2(n,h)$ for $h\ge 2$, attaining exact optima $6, 10$ at $n=9,11$) + DNA $q=4$ counterpart $x \mapsto x\cdot(3-x_k)^2$. Backing: `THEORY_WINDOWED_BOUNDS.md`, `result_windowed_bounds.json`.
- **Remaining minor open items:** Exact $\alpha_{\mathrm{SL}}(2,10,1) \in [27, 43]$; exact $\alpha_{\mathrm{ball}}$ at $q=4, n=6, t=1$ ($[44, 62]$ unc., $[37, 54]$ $h\le 2$).

---

## P4. Constrained Levenshtein capacity (**P4(a)–(c) & General-$t$ Upper/Lower Bounds SOLVED; classical $q \ge 3$ $1/q$ vs. $1/(q-1)$ constant gap OPEN**)

- **Bug in Aug draft exposed (Prop. 2):** Naive $S_q(n-1, 2h)$ packing diverges exponentially ($\lambda_{q,2h} > \lambda_{q,h}$ strictly), and $(q,h)=(2,1)$ is degenerate ($|S_2(n,1)|=2, \max|C|=1 \ne \Theta(2/n)$).
- **P4(a) Resolved for all $(q,h)\ne(2,1)$ (`slcodes.tex` Thms. 17–19, Rem. 2, Cor. 2):**
  - Elementary non-asymptotic bound ($h\ge 2$): $|C| \le \nu^*(S_q(n,h)) \le |S_q(n-1,h)| / \lceil n/(h+2) \rceil$; exact $t=1$ LP limit $C^*_{q,h} = (q - 1 - p_h(q,h))^{-1}$; **$2\times$ binary VT improvement** ($1.382\times$ at $h=2$, $1.110\times$ at $h=3$, $1.043\times$ at $h=4$).
  - **Honest Non-Binary Audit & `qary_gap` (`THEORY_LEVENSHTEIN_EXTENSIONS.md` §3, `swarm_2026-12-01/qary_gap/`, `slcodes.tex` Rem. 3):** Both Tenengolts (`max/avg = 1.0014`) and **Nguyen–Cai–Siegel (2024) Differential VT (`D-VT`)** (`max/avg = 1.000073` at $q=4, h=2, n=12$) partition into $qn$ cosets and converge rapidly to uniformity at rate $1/q$; Lemma B proves any $(\sum x_i \bmod q, g(x))$ syndrome requires $\ge qn$ classes; triple-certified small-$n$ optima $A_3(2..5)=3,5,11,24$ & $A_4(2..4)=4,8,24$ exceed `maxT` by $1.20\times\text{--}1.50\times$ and $\chi(G_q(n)) < qn$ at $(3,3),(3,4),(4,2),(4,3)$ alongside $12 \le \chi(G_3(5)) \le 15$; beating $1/q$ toward $1/(q-1)$ asymptotically remains open even unconstrained ($h=\infty$).
- **P4(b)–(c) General-$t$ exact LP limit, constrained GV/Shearer LBs, & GC windows — SOLVED (`slcodes.tex` Lem. 6, Thms. 20–21, Prop. 3; `THEORY_LEVENSHTEIN_EXTENSIONS.md`):**
  - **Safe distance-3 $t$-deletion ball LB** $|D_t(x)\cap S_q(n-t,h)| \ge \binom{r_{\mathrm{safe}}(x)-2(t-1)}{t}$ (sharp at $d=3$ for $h\ge 2$ since $d=2$ fails at `01010`/`010101`), elementary non-asymptotic $h\ge 2$ bound, and **exact general-$t$ constrained $t$-deletion LP limit** $\lim n^t\,\nu^*_t(S_q(n,h))/|S_q(n,h)| = t!\,(C^*_{q,h})^t = t!/(q-1-p_h)^t$ for ALL $(q,h)\ne(2,1)$ and fixed $t\ge 1$ (generalizing Levenshtein 1966 & Thm. 2B; corroborated by 26 exact $t=2$ constrained LPs).
  - **Sharp constrained GV & local-sparsity Shearer LBs:** Explicit Parry safe-substitution mean $\mu_{\mathrm{sub}}(q,h)$, explicit constrained $t$-deletion & $t$-edit GV bounds, and constrained local triangle sparsity + Shearer (1983) proving $A_t^{\mathrm{del}}(S_q(n,h)) \ge A_t^{\mathrm{edit}}(S_q(n,h)) = \Omega_{q,h,t}(|S_q(n,h)|\ln n / n^{2t})$ for all $(q,h)\ne(2,1), t\ge 1$.
  - Tight run-merge $D_t(S_q(n,h)) \subseteq S_q(n-t, (t+1)h)$ and preservation of $t!\,(C^*_{4,h})^t$ on balanced GC windows.

---

## P5. The classical asymptotic gap (OPEN, out of scope — Table 2 LP, OPT, AND Lovász $\vartheta$ / Schrijver $\vartheta'$ SDP 100% CERTIFIED ON DISK)

For binary $t$-deletion codes, upper bounds give size $\lesssim 2^n / n^t$ while best constructions give $\sim 2^n / n^{2t}$ up to logs.
- **Scoping result (`slcodes.tex` §5 & Table 2):** All sphere-packing-family bounds are dominated by $\nu^*_t$ (Prop. 4, proof fixed). All 8 fractional LPs $\nu^*$ (duality gap $\le 1.42 \times 10^{-14}$) and all 8 integer optima — including **$\mathrm{OPT}(n=10, t=2) = 16$** (exact ratio $1.279$, OEIS A000016 & A057591) — are **100% certified on disk** (`result_deep_bounds.json`).
- **Decisive SDP experiment COMPLETED (`OPEN_PROBLEMS_SOLVER_REPORT.md`, `result_open_problems.json`):** Full uncompressed $N \times N$ Cholesky+Gershgorin certified Lovász $\vartheta$ and Schrijver $\vartheta'$ SDPs on $G_2(\{0,1\}^n)$ for $n = 6..10, t = 2$ (`4.000`, `[5.236, 5.248]` floor 5, `[7.299, 7.407]` floor 7, `[11.315, 11.699]` floor 11) cut **50%–68%** of $\nu^* - \mathrm{OPT}$ and certify exact $\lfloor\vartheta\rfloor = \mathrm{OPT}$ for all $n \in \{6, 7, 8, 9\}$, yet at **$n = 10$** the full-$1024 \times 1024$ primal PSD witness proves **$\vartheta(G_2(\{0,1\}^{10})) \ge 17.112 > 16 = \mathrm{OPT}$**, proving degree-2 SDP still incurs a growing integrality gap exceeding 1 full codeword by $n = 10$.

---

## P6. Audit problems (**P6(a) & P6(b) BOTH SOLVED!**)

- **P6(a) Hawkins et al. (PNAS 2018) FREE divergence & published `freebarcodes` lists — SOLVED (`PROVED` + `VERIFIED`):**
  Proved $\mathrm{FreeDiv} = d_{\mathrm{SL}}$ and `DecodeSphere` $= \mathcal{B}_t$ identically on $\Sigma_q^n \times \Sigma_q^n$ (Thm. 2), AND downloaded/audited all **42 official published `hawkjo/freebarcodes` lists** (`master`, SHA `2aa1e6f4`, 187,888 barcodes total): **38 lists audited 100% EXACTLY across 1,781,477,196 pairs with ZERO fixed-window and ZERO full-read collisions (`WINDOWED-SAFE (EXACT)`)**, plus 0 collisions across 1,387,285 neighbor+random pairs on the 4 huge $t=2$ lists (`15-2..18-2`). Operates at $\min d_{\mathrm{SL}} = \min d_L = 2t+1 < 4t+1$ (43.9% of `barcodes14-2.txt` pairs have $d_L \le 8$), achieving $2.50\times\text{--}5.15\times$ over $A_{\mathrm{CF}}$ and 10/12 (83.3%) of our certified bio-filtered optimum at $n=5, t=1$. Backing: `HAWKINS_AUDIT_REPORT.md`, `result_hawkins_audit.json`.
- **P6(b) `DNABarcodes`-style greedy $d_{\mathrm{SL}} \ge 2t+1$ audits — SOLVED (`VERIFIED`, `result_audits.json`):** Across 52 runs ($n=5\text{--}10, t\in\{1,2\}$), 0 full-read collisions vs. $4.2\%\text{--}44.0\%$ affected barcodes in bio-filtered 96-/384-plex $t=1$ plates and $66.7\%\text{--}100\%$ at $t=2$, with $4.5\times\text{--}6\times$ size recovery via exact ball-disjoint greedy vs. $d_L \ge 4t+1$.
