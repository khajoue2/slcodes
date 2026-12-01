# Channel Models, Three-Tier Separation, and Biological Constraints

## 1. Three-Tier Separation (Windowed Channel)

For fixed-window decoding of length-$n$ barcodes correcting $t$ edits ($A_{\mathrm{CF}} \le \alpha_{\mathrm{ball}} \le \alpha_{\mathrm{SL}}$):

1. **Too weak for fixed windows (unsound):** Sequence–Levenshtein rule $d_{\mathrm{SL}} \ge 2t + 1$ (exact for full-read, Theorem 3).
   - Fails under fixed-window extraction ($396$ pairs at $q=4, n=4, t=1$, e.g. `ACAC` / `CGAA` $\to$ `ACGA`; $7{,}716$ pairs at $q=4, n=5, t=1$, e.g. `AACAC` / `ACGAA` $\to$ `AACGA`).
   - Size upper bound: $\alpha_{\mathrm{SL}}(q, n, t)$, with universal sandwich $1 \le \alpha_{\mathrm{SL}}/\alpha_{\mathrm{ball}} \le q^t$ (Theorem 10).
2. **Exact windowed optimum (recommended):** Independence number $\alpha_{\mathrm{ball}}(q, n, t)$ of the read-ball conflict graph ($\mathcal{B}_t(u) \cap \mathcal{B}_t(v) \neq \emptyset$, exact $O(nt^3)$ collision DP in Theorem 9).
   - Sound and complete by definition (Theorem 1).
   - **Double-certified exact DNA & binary benchmarks** (`result_deep_bounds.json`, `result_open_problems.json`):
     - $q=4, n=4, t=1$: $\alpha_{\mathrm{ball}} = 6$ unconstrained ($A_{\mathrm{CF}} = 4, \alpha_{\mathrm{SL}} = 6$); $5$ for $h \le 2$.
     - $q=4, n=5, t=1$: **$A_{\mathrm{CF}} = 4 < \alpha_{\mathrm{ball}} = 16 < 17 \le \alpha_{\mathrm{SL}} \le 23$** unconstrained ($4.00\times$ over $A_{\mathrm{CF}}$); **$4 < 13 < 15$** for $h \le 2$; **$4 < 12 < 13$** for $h \le 2$, GC $40\text{--}60\%$.
     - $q=4, n=6, t=1$: **$A_{\mathrm{CF}} = 8$** certified exact both unconstrained ($41 \le \alpha_{\mathrm{ball}} \le 73$) and $h \le 2$ ($35 \le \alpha_{\mathrm{ball}} \le 63$).
     - $q=2, n=12, t=2$: **$\alpha_{\mathrm{ball}} = 7 < \alpha_{\mathrm{SL}} = 8$** unconstrained (refutes binary coincidence).
   - **Asymptotic constructive codes:** Constant-suffix lifting (sharp length $2t+1$ via $\{\mathsf{A},\mathsf{C}\}^t\{\mathsf{G},\mathsf{T}\}^{t+1}$ for DNA $q \ge 4, h \ge 1$, Theorems 11 & 15) proves $\alpha_{\mathrm{ball}} = \Theta(\alpha_{\mathrm{SL}}) = \Theta(A_t^{\mathrm{edit}})$ and $\alpha_{\mathrm{ball}}/A_{\mathrm{CF}} = \Omega(\ln n) \to \infty$; at $t = 1$, adaptive 2-bit suffix VT codes (Theorem 16) achieve $\ge \lceil 2^n/(8(n-2))\rceil$ (attaining exact constrained optima $6, 10$ at $n=9, 11$).
3. **Sound metric/DP shortcuts (smaller size, fast screening):**
   - $d_L \ge 4t + 1$ (Theorem 6, tight at $\min(n, 4t)$) and $d_{\mathrm{SL}} \ge 3t + 1$ (Theorem 7, drop-in fix for `DNABarcodes`, tight at $3t$ for $q \ge 3, n \ge 4t$ and $q = 2, n \ge 6t$).
   - $O(n^2)$ DP-box $d_{\mathrm{box},t}(u,v) \ge 2t + 1$ (Theorem 8) strictly dominates both $d_L \ge 4t+1$ and $d_{\mathrm{SL}} \ge 3t+1$.

## 2. Symmetries & Exact Solver Notes

- **Valid symmetries of the windowed channel:** Alphabet permutations $S_q$ ($|S_4| = 24$ for DNA; restricted to $\{\mathsf{A}\leftrightarrow\mathsf{T}, \mathsf{C}\leftrightarrow\mathsf{G}, \mathsf{AC}\leftrightarrow\mathsf{GT}\}$ of order 8 under GC filtering). Always verify each symmetry generator programmatically on the graph adjacency bitset before orbit reduction, and double-certify headline exact optima with an independent zero-recoloring branch-and-bound solver.
- **Invalid symmetry:** String reversal does **not** preserve $\mathcal{B}_t(w)$ or $d_{\mathrm{SL}}$ because the window is anchored at the left boundary while context enters at the right boundary. Never apply reversal symmetry breaking in windowed or SL solvers.
- **Pruning bounds:** Any pair with $d_{\mathrm{SL}} \le 2t$ is automatically a conflict edge (Theorem 4), and any pair with $d_L \ge 4t + 1$, $d_{\mathrm{SL}} \ge 3t + 1$, or $d_{\mathrm{box},t} \ge 2t + 1$ is automatically a non-edge (Theorems 6–8).

## 3. Biological Constraints & Constrained Ambient Space $S_q(n, h)$

- **Homopolymer run limit $h$:** No more than $h$ identical consecutive bases (`maxrun(w) <= h`, with $(q, h) \ne (2, 1)$).
  - Exact count $|S_q(n, h)| = \Theta(\lambda_{q,h}^n)$ obeys $|S_q(n,h)| = (q-1)\sum_{j=1}^h |S_q(n-j, h)|$ for $n > h$.
  - **Warning:** Naive run-merge packing $|S_q(n-1, 2h)| / \lceil n/h \rceil$ diverges exponentially ($\lambda_{q,2h} > \lambda_{q,h}$, Proposition 2). Use **safe deletions** $D_1^{\mathrm{safe}}(x) = D_1(x) \cap S_q(n-1, h)$:
    $$\frac{|S_q(n, h)|}{q n} \;\le\; \max |C| \;\le\; \nu^*(S_q(n, h)) \;=\; \bigl(C^*_{q,h} + o(1)\bigr)\frac{|S_q(n, h)|}{n}, \qquad C^*_{q,h} = \frac{1}{q - 1 - p_h(q,h)},$$
    with elementary $h \ge 2$ bound $\le |S_q(n-1,h)|/\lceil n/(h+2)\rceil$ (Theorem 17), $2\times$ binary VT lower bound $\ge \lceil |S_2(n,h)|/(n+1)\rceil$ (Theorem 19), and general-$t$ LP limit $t!(C^*_{q,h})^t$ (Theorem 20).
- **GC content & boundary QC:** Fraction of `G`/`C` bases in $[g_{\min}, g_{\max}]$ (commonly $[0.40, 0.60]$), plus forbidden motifs, self-revcomp hairpins, and flanking adapter bleed-through (`src/whitelist_cli.py`).
