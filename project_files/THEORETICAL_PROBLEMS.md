# THEORETICAL_PROBLEMS.md
## Status of the theoretical problems of the `slcodes` project

_Updated 2026-11-22 (Phase 3 complete). Companion to `project_files/slcodes.tex`, `project_files/CLAIMS.md`, and the seven verification reports in `new_checks_2026-11-21/`. Notation: $\Sigma_q$ alphabet of size $q$ ($q=4$ for DNA); $d_L$ = Levenshtein distance; $d_{\mathrm{SL}}$ = sequence--Levenshtein distance (Buschmann--Bystrykh 2013); $E_t(w) = \{x : d_L(w,x) \le t\}$; $\mathcal{F}_t(w) = \{x\cdot z : x \in E_t(w), z \in \Sigma_q^{\mathbb{N}}\}$; $\mathcal{B}_t(w) = \mathrm{win}_n(\mathcal{F}_t(w))$._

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
  2. **Theorem C (`thm:3t1`):** $d_{\mathrm{SL}}(u,v) \ge 3t + 1 \implies \mathcal{B}_t$-disjoint for all $(q,n,t)$, universally tight at $3t$ for all $q \ge 3, t \ge 1, n \ge 4t$ (binary $n=6t$ verified $t=1..5$).
  3. **Theorem D (`thm:dpbox`):** $O(n^2)$ DP-box criterion $d_{\mathrm{box},t}(u,v) \ge 2t+1$ suffices and simultaneously dominates both $d_L \ge 4t+1$ and $d_{\mathrm{SL}} \ge 3t+1$.
  4. **Theorem E (`thm:dpexact`):** Exact $O(nt^3)$ alphabet-independent 3-way collision DP decides $\mathcal{B}_t(u)\cap\mathcal{B}_t(v)\ne\emptyset$; additive $\delta_{\mathrm{win}} \ge 2t+1$ is exact at $t=1$ but strictly stronger for $t \ge 2$.
  5. **Theorem F (`thm:prefix-pad`):** $t$-symbol prefix-padding $d_{\mathrm{SL}}(u[:n-t], v[:n-t]) \ge 2t+1 \implies d_{\mathrm{box},t}(u,v) \ge 2t+1 \implies \mathcal{B}_t$-disjoint (dominating Thm. C) and universal sandwich $1 \le \alpha_{\mathrm{SL}}/\alpha_{\mathrm{ball}} \le q^t$ (plus $S_q(n,h)$ analogue).
- **P2(b) Clarke–Ferreira novelty gate — SOLVED (`PROVED` + `VERIFIED`, Prop. 1 / `prop:cf-ldd`):**
  Retrieved the official open-access full text of Clarke & Ferreira, *SAIEE Africa Research Journal* 97(2):146–150 (June 2006, `DOI:10.23919/saiee.2006.9488003`, expanded reprint of AFRICON 2004; also ISIT 2004):
  1. Their channel is **pure-indel only** (*"This study assumes no additive errors are present"*, §2 p. 146) and their Prop. 3 already proves general-$s$ pure-indel $LD(Q) \ge 2(|i-d|+i+d)+1 \le 4s+1$ (without substitutions or tightness).
  2. Their metric $\mathrm{LD}_d$ satisfies $\mathcal{B}_s^{\mathrm{indel}}(w) \subseteq B_{\mathrm{LD}_d}(w, s) = (\mathcal{B}_1^{\mathrm{indel}})^s(w)$ always: **exact** for pure indels at $s = 1$, **strictly conservative** for $s \ge 2$ (`00010` $\to$ `10011` at $n=5, s=2$; 18 binary pairs at $n=7, s=2$, e.g. `0000010`/`1001111` with $\mathrm{LD}_d = 4 < 5$ yet disjoint physical $\mathcal{B}_2^{\mathrm{indel}}$ balls), and unsound under substitutions ($46$ missed full-edit collisions at $q=2, n=5, s=1$). Backing: `HAWKINS_AUDIT_REPORT.md`, `result_hawkins_audit.json`, `results/verify_cf_ldd.json`.

---

## P3. The three-tier gap (**P3(a), P3(a'), P3(b), and $n=5$ P3(c) ALL SOLVED!**)

Define $A_{\mathrm{CF}}(n) = \max\{|C| : d_L \ge 4t+1\}$, $\alpha_{\mathrm{ball}}(n) = \max\{|C| : \mathcal{B}_t\text{-disjoint}\}$, and $\alpha_{\mathrm{SL}}(n) = \max\{|C| : d_{\mathrm{SL}} \ge 2t+1\}$. Always $A_{\mathrm{CF}} \le \alpha_{\mathrm{ball}} \le \alpha_{\mathrm{SL}}$.

- **P3(a) & P3(a') Finite optimal separations — SOLVED (`CERTIFIED`, `slcodes.tex` Thm. 16):**
  **Nine** double-certified strict optimal separations across $q \in \{2, 3, 4\}, t \in \{1, 2\}$ (`SOLVER_REPORT.md`, `DEEP_SOLVER_REPORT.md`):
  - **Unconstrained binary coincidence REFUTED (`P3(a')`):** $q=2, n=12, t=2$ ($\{0,1\}^{12}$): **$\alpha_{\mathrm{ball}} = 7 < \alpha_{\mathrm{SL}} = 8$** (double-certified; 6 collisions in optimal SL code). Plus three constrained binary separations: $(2,9,1,h\le 3)$ ($10 < 11$), $(2,12,1,h\le 2)$ ($14 < 15$), $(2,13,2,h\le 2)$ ($2 < 3$).
  - **DNA $q=4, n=5, t=1$ (`P3(c)` for $n=5$ RESOLVED):** Unconstrained $A_{\mathrm{CF}} = 4 < \mathbf{\alpha_{\mathrm{ball}} = 16} < 17 \le \alpha_{\mathrm{SL}} \le 23$ (exact $4.00\times$ / $+300\%$); $h \le 2$: **$4 < 13 < 15$** (all three exact, gap 2); $h \le 2$, GC $40\text{--}60\%$: **$4 < 12 < 13$**.
  - **Ternary:** $(3,6,1)$ unconstrained **$4 < 15 < 16$**; $(3,8,1), h\le 1$ **$3 < 11 < 13$** (gap 2).
- **P3(b) Asymptotic three-tier separation — SOLVED FOR ALL $q \ge 2, t \ge 1$ (`PROVED` + `VERIFIED`, `slcodes.tex` Thms. 10–12 / F–H):**
  - **Theorem G (`thm:suffix-lift`):** Sharp length-$(2t+1)$ constant suffix $s_t = 1^t 0^{t+1}$ lifts any isolated $t$-edit code ($d_L \ge 2t+1$) into a fixed-window code ($d_{\mathrm{box},t} \ge 2t+1$), proving $\alpha_{\mathrm{ball}}(q,n,t) = \Theta_{q,t}(\alpha_{\mathrm{SL}}(q,n,t)) = \Theta_{q,t}(A_t^{\mathrm{edit}}(q,n))$.
  - **Theorem H (`thm:asymp-sep`):** $A_{\mathrm{CF}}(q,n,t) \le (1+o(1))\frac{(2t)!}{(q-1)^{2t}} \frac{q^n}{n^{2t}}$, while local triangle sparsity + Shearer (1983) + Theorem G prove $\alpha_{\mathrm{ball}}(q,n,t)/A_{\mathrm{CF}}(q,n,t) = \Omega_{q,t}(\ln n) \to \infty$ for ALL $q \ge 2, t \ge 1$ (and $1 \le \alpha_{\mathrm{SL}}/\alpha_{\mathrm{ball}} \le q^t$ by Theorem F). Explicit binary $t=1$ code $\mathrm{VT}_{a^*}(n-3;2(n-3))\cdot 100$ pins $\alpha_{\mathrm{ball}}(2,n,1) = \Theta(2^n/n)$ and $\alpha_{\mathrm{ball}}/A_{\mathrm{CF}} = \Omega(n)$ (and $\Omega_q(n/\log^c n)$ for $q \ge 3$ via Cai et al. 2021). Backing: `THEORY_ASYMPTOTICS.md`, `result_asymptotics.json`.
- **Remaining minor open items:** Exact $\alpha_{\mathrm{SL}}$ at $q=4, n=5, t=1$ unconstrained ($[17, 23]$); exact $\alpha_{\mathrm{ball}}$ at $q=4, n \ge 6$; minimal $n \ge 10$ (if any) for unconstrained binary $t=1$ separation.

---

## P4. Constrained indel capacity (**P4(a)–(c) SOLVED + $2\times$ Binary VT Improvement; non-binary constant gap OPEN**)

- **Bug in Aug draft exposed (Prop. 2):** Naive $S_q(n-1, 2h)$ packing diverges exponentially ($\lambda_{q,2h} > \lambda_{q,h}$ strictly), and $(q,h)=(2,1)$ is degenerate ($|S_2(n,1)|=2, \max|C|=1 \ne \Theta(2/n)$).
- **P4(a) Resolved for all $(q,h)\ne(2,1)$ (`slcodes.tex` Thms. 13–15 & Cor. 2):**
  - Elementary non-asymptotic bound ($h\ge 2$): $|C| \le \nu^*(S_q(n,h)) \le |S_q(n-1,h)| / \lceil n/(h+2) \rceil$.
  - **Exact fractional-matching LP limit:** $\lim_{n\to\infty} n\,\nu^*(S_q(n,h))/|S_q(n,h)| = C^*_{q,h} = (q - 1 - p_h(q,h))^{-1}$.
  - **$2\times$ Binary VT Lower Bound Improvement (Thm. 15(2), `THEORY_ASYMPTOTICS.md` §4.1):** For $q=2, h \ge 2$, $\max_a |\mathrm{VT}_a(n) \cap S_2(n,h)| \ge \lceil |S_2(n,h)|/(n+1)\rceil$ halves the asymptotic gap to $C^*_{2,h}$: $2.764\times \to \mathbf{1.382\times}$ at $h=2$, $2.221\times \to \mathbf{1.110\times}$ at $h=3$, $2.086\times \to \mathbf{1.043\times}$ at $h=4$ (noting `VT_0` is not always optimal in $S_2(n,h)$).
  - **Honest Non-Binary Audit (Rem. 2, `THEORY_ASYMPTOTICS.md` §4.2):** For $q \ge 3$, Tenengolts cosets on $S_q(n,h)$ rapidly approach uniformity (`max/avg = 1.0014` at $q=4,h=2,n=12$) and modulus $n-1$ fails at $n=4$; closing the remaining $q C^*_{q,h}$ gap ($1.415\times$ at $q=4, h=2$) requires a non-Tenengolts construction.
- **P4(b)–(c) General $t \ge 2$ & GC windows (`slcodes.tex` Prop. 3):** Proved tight run-merge $D_t(S_q(n,h)) \subseteq S_q(n-t, (t+1)h)$, $|C| \le (K_{q,h,t}+o(1))|S_q(n,h)|/n^t$, and preservation of $C^*_{4,h}$ on balanced GC windows.

---

## P5. The classical asymptotic gap (OPEN, out of scope — Table 2 100% CERTIFIED ON DISK)

For binary $t$-deletion codes, upper bounds give size $\lesssim 2^n / n^t$ while best constructions give $\sim 2^n / n^{2t}$ up to logs.
- **Scoping result (`slcodes.tex` §5 & Table 2):** All sphere-packing-family bounds are dominated by $\nu^*_t$ (Prop. 4, proof fixed). All 8 fractional LPs $\nu^*$ (duality gap $\le 1.42 \times 10^{-14}$) AND all 8 integer optima — including **$\mathrm{OPT}(n=10, t=2) = 16$** across 272/272 $D_2$-orbits — are now **100% certified on disk** (`solve_deep_bounds.py`, `result_deep_bounds.json`), giving exact ratios $1.000, 1.138, 1.179, 1.173, \mathbf{1.279}$ at $t=2, n=6..10$ (reproducing Sloane 2002 / OEIS A000016 & A057591 / Butenko et al. 2002). Decisive undone experiment: Lovász $\vartheta$ at $n=9, 10, t=2$.

---

## P6. Audit problems (**P6(a) & P6(b) BOTH SOLVED!**)

- **P6(a) Hawkins et al. (PNAS 2018) FREE divergence & published `freebarcodes` lists — SOLVED (`PROVED` + `VERIFIED`):**
  Proved $\mathrm{FreeDiv} = d_{\mathrm{SL}}$ and `DecodeSphere` $= \mathcal{B}_t$ identically on $\Sigma_q^n \times \Sigma_q^n$ (Thm. 2), AND downloaded/audited all **42 official published `hawkjo/freebarcodes` lists** (`master`, SHA `2aa1e6f4`, 187,888 barcodes total): **38 lists audited 100% EXACTLY across 1,781,477,196 pairs with ZERO fixed-window and ZERO full-read collisions (`WINDOWED-SAFE (EXACT)`)**, plus 0 collisions across 1,387,285 neighbor+random pairs on the 4 huge $t=2$ lists (`15-2..18-2`). Operates at $\min d_{\mathrm{SL}} = \min d_L = 2t+1 < 4t+1$ (43.9% of `barcodes14-2.txt` pairs have $d_L \le 8$), achieving $2.50\times\text{--}5.15\times$ over $A_{\mathrm{CF}}$ and 10/12 (83.3%) of our certified bio-filtered optimum at $n=5, t=1$. Backing: `HAWKINS_AUDIT_REPORT.md`, `result_hawkins_audit.json`.
- **P6(b) `DNABarcodes`-style greedy $d_{\mathrm{SL}} \ge 2t+1$ audits — SOLVED (`VERIFIED`, `result_audits.json`):** Across 52 runs ($n=5\text{--}10, t\in\{1,2\}$), 0 full-read collisions vs. $4.2\%\text{--}44.0\%$ affected barcodes in bio-filtered 96-/384-plex $t=1$ plates and $66.7\%\text{--}100\%$ at $t=2$, with $4.5\times\text{--}6\times$ size recovery via exact ball-disjoint greedy vs. $d_L \ge 4t+1$.
