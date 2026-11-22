# Channel Models, Three-Tier Separation, and Biological Constraints

## 1. Three-Tier Separation (Windowed Channel)

For fixed-window decoding of length-$n$ barcodes correcting $t$ edits:

1. **Too weak (unsound):** Sequence–Levenshtein rule $d_{\mathrm{SL}} \ge 2t + 1$.
   - Fails under fixed-window extraction (7,716 violating pairs at $q=4, n=5, t=1$; canonical pair `AACAC` / `ACGAA` colliding at `AACGA`).
   - Size upper bound: $\alpha_{\mathrm{SL}}(n)$.
2. **Exact optimum (recommended):** Independence number $\alpha_{\mathrm{ball}}(n)$ of the read-ball intersection graph ($B_t(u) \cap B_t(v) \neq \emptyset$).
   - Sound and complete by definition.
   - Known exact / lower-bound benchmarks ($q = 4, t = 1$):
     - $n = 4$: $\alpha_{\mathrm{ball}} = 6$ unconstrained, $5$ for $h \le 2$ (certified optimal).
     - $n = 5$: $\alpha_{\mathrm{ball}} \ge 13$ both unconstrained and $h \le 2$ (randomized greedy / time-limited MILP; not yet certified optimal). *(Note: ignore the stale "6" in the Aug 2026 draft table.)*
3. **Sound shortcut (smaller size):** Plain Levenshtein $d_L \ge 4t + 1$ (Clarke–Ferreira at $t = 1$: $d_L \ge 5$).
   - Always windowed-safe for all $(q, n, t)$ (Theorem B).
   - Greedy size at $q=4, n=5, t=1$ is only $4$ (vs $\ge 13$ for exact ball-disjoint codes).

## 2. Symmetries & Exact Solver Notes

- **Valid symmetries of the windowed channel:** Alphabet permutations $S_q$ ($|S_4| = 24$ for DNA). Safe to fix the first codeword's canonical symbol relabeling (e.g., first symbol `A`, first distinct symbol `C`, etc.) when running MILP or branch-and-bound.
- **Invalid symmetry:** String reversal does **not** preserve $B_t(w)$ because the window is anchored at the left (prefix) boundary while context enters at the right (suffix) boundary. Never apply reversal symmetry breaking in windowed solvers.
- **Pruning bounds:** Because $B_t(u) \cap B_t(v) = \emptyset \implies d_{\mathrm{SL}}(u, v) \ge 2t + 1$ (necessity) and $d_L(u, v) \ge 4t + 1 \implies B_t(u) \cap B_t(v) = \emptyset$ (sufficiency), any pair with $d_{\mathrm{SL}} \le 2t$ is automatically an edge in the conflict graph, and any pair with $d_L \ge 4t + 1$ is automatically a non-edge. Only the intermediate band needs explicit ball-intersection checking!

## 3. Biological Constraints & Ambient Set $S_q(n, h)$

- **Homopolymer run limit $h$:** No more than $h$ identical consecutive bases (`maxrun(w) <= h`).
  - Exact count $|S_q(n, h)|$ obeys the linear recurrence $f(n) = (q-1)\sum_{j=1}^h f(n-j)$ (with $|S_q(n, h)| = q \cdot f(n)$ for $n \ge 1$).
  - Single-indel bounds over $S_q(n, h)$:
    $$\frac{|S_q(n, h)|}{q n} \le \max |C| \le \frac{|S_q(n-1, 2h)|}{\lceil n/h \rceil}.$$
- **GC content:** Fraction of `G` and `C` bases in $[g_{\min}, g_{\max}]$, commonly $[0.40, 0.60]$ for uniform PCR/hybridization behavior.
- **Boundary / context considerations:** Adapter or UMI sequences immediately following the barcode can create unintended homopolymers or reverse-complement hairpins at the boundary; when known, check `w + adapter_prefix` against the same filters.
