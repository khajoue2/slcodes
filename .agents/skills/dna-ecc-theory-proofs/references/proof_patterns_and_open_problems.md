# Proof Patterns, Pitfalls, and Open Problems for DNA Edit Channels

## 1. Core Definitions

- Alphabet $\Sigma_q$ of size $q$ ($q = 4$ for DNA: $\{\mathsf{A}, \mathsf{C}, \mathsf{G}, \mathsf{T}\}$).
- Plain Levenshtein (edit) distance $d_L(u, v)$: minimum substitutions, insertions, and deletions transforming $u$ into $v$ (true metric).
- Sequence–Levenshtein distance $d_{\mathrm{SL}}(u, v)$ (Buschmann–Bystrykh 2013): minimum over the last row and last column of the edit-distance DP table (free truncation at the right end of either string). **Not a metric** (`110`, `101`, `011` violate triangle inequality at $t=1$).
- Edit ball $E_t(w) = \{x \in \Sigma_q^* : d_L(w, x) \le t\}$.
- Fixed-window read ball of $w \in \Sigma_q^n$:
  $$\mathcal{B}_t(w) = \{\mathrm{win}_n(x \cdot z) : x \in E_t(w),\; z \in \Sigma_q^{\mathbb{N}}\} = \{p \in \Sigma_q^n : d_{\mathrm{SL}}(w, p) \le t\}$$
  (exact read-ball identity, Theorem 2; proves Hawkins $\mathrm{FreeDiv}(u,v) = d_{\mathrm{SL}}(u,v)$ identically on $\Sigma_q^n \times \Sigma_q^n$).

## 2. Established Proof Patterns (in `slcodes.tex` & `lean_proofs/`)

- **Exact Window & Full-Read Decodability (Metric-Free, Thms 1 & 3, `WindowedChannel.lean`, `ChannelCriteria.lean`):**
  - Windowed ($C \neq \emptyset$): zero-error window decoder $\iff \{\mathcal{B}_t(w)\}_{w \in C}$ pairwise disjoint.
  - Full-read (all $q \ge 1, t \ge 0$, arbitrary lengths): $\mathcal{F}_t(u) \cap \mathcal{F}_t(v) = \emptyset \iff$ no prefix-compatible pair in $E_t(u) \times E_t(v) \iff d_{\mathrm{SL}}(u, v) \ge 2t + 1$.
- **Universal Necessity & Four-Branch Unsoundness (Thms 4–5 & Lem 1, `Necessity.lean`, `ChannelCriteria.lean`):**
  - $\mathcal{B}_t(u) \cap \mathcal{B}_t(v) = \emptyset \implies d_{\mathrm{SL}}(u, v) \ge 2t + 1$ (strictly one-way; fails at $q=4, n=4, t=1$ on `ACAC`/`CGAA` $\to$ `ACGA`).
  - Every $d_{\mathrm{SL}}$-unsound collision arises strictly from **two net-insertion truncations** ($|x_u|, |x_v| > n$), never context pull-in.
- **Windowed Sufficiency Hierarchy (Thms 6–9, `EditDistance.lean`, `ChannelCriteria.lean`):**
  - $d_L(u, v) \ge 4t + 1$ (tight at $\min(n, 4t)$) and $d_{\mathrm{SL}}(u, v) \ge 3t + 1$ (tight at $3t$ for $q \ge 3, n \ge 4t$ and $q = 2, n \ge 6t$) are both dominated by $d_{\mathrm{box},t}(u, v) \ge 2t + 1$, while exact collision testing runs in $O(nt^3)$ time via 3-way profile DP.
- **Constant-Suffix Lifting & Local-Sparsity Shearer Bounds (Thms 11, 14, 15, 20, `LiftingAndSafeDel.lean`):**
  - Disjoint-alphabet suffix $B_1 B_2$ ($L = 2t + 1$, e.g. $1^t 0^{t+1}$ unconstrained or $\{\mathsf{A},\mathsf{C}\}^t\{\mathsf{G},\mathsf{T}\}^{t+1}$ in $S_4(\cdot, h)$ for all $h \ge 1$) lifts $d_L \ge 2t + 1$ to $d_{\mathrm{box},t} \ge 2t + 1$.
  - For $q=3, h=1$: 3-block suffix $(01)^t(21)^t(01)^t \in S_3(6t, 1)$ ($L = 6t$). For $q=2, h \ge 2$: dyadic halving-block suffix $\bigl(\prod_{r=0}^{S-1}(A_{\ell_r} B_{\ell_r})^4\bigr)\cdot A_1 \cdot B_{t+1} \in S_2(L(t), 2)$ ($L(t) \le 67t + O(\log t)$).
  - **Referee pitfalls to avoid:**
    1. *Deletion vs. insertion column-offset sign:* Deleting from $u$ shifts column offset by $\Delta\phi = -1$; inserting into $v$ shifts by $\Delta\phi = +1$. Always verify block-balance inequalities directly against `lev_dist` before telescoping, and remember fixed-$M$ equal-length periodic blocks fail binary $h=2$ self-shift at $m = 3\cdot 4^{M-1}, g = 3$.
    2. *Symmetric Shearer intervals:* Center forbidden-repeat intervals $J_p^{(v)}$ around $\tau_p(v)$ with **half-width $L' + 3r$** ($M := L' + 5r$), not $L'$, so $\ge L'$ unedited coordinates survive on both sides of $\tau^* \in [-3r, 3r]$ when $p \in P(\sigma_w)$.
- **Constrained Safe-Deletion Theory over $S_q(n, h)$, $(q, h) \ne (2, 1)$ (Prop 2, Thms 17–20, Lem 6, `ConstrainedIndels.lean`, `LiftingAndSafeDel.lean`):**
  - **Pitfall:** Naive run-merge packing $|S_q(n-1, 2h)| / \lceil n/h \rceil$ diverges exponentially ($\lambda_{q,2h} > \lambda_{q,h}$).
  - Pack **safe deletions** $D_t(x) \cap S_q(n-t, h)$: for $h \ge 2$, $r_{\mathrm{safe}}(x) \ge \lceil n/(h+2)\rceil$; at general $t$, distance-3 safe subsets give $|D_t(x) \cap S_q(n-t, h)| \ge \binom{r_{\mathrm{safe}}(x) - 2(t-1)}{t}$ (spacing $d = 3$ sharp at `01010`/`010101`), pinning the exact general-$t$ LP limit $\lim n^t\,\nu^*_t(S_q(n,h))/|S_q(n,h)| = t!\,(C^*_{q,h})^t$ where $C^*_{q,h} = (q - 1 - p_h(q,h))^{-1}$.

## 3. Remaining Open Theoretical & Computational Problems

1. **Finite-length exact DNA & binary $t=1$ gaps:** Close unconstrained $\alpha_{\mathrm{SL}}(4,5,1) \in [17, 23]$, tighten $\alpha_{\mathrm{ball}}(4,6,1)$ ($[41, 73]$ unc., $[35, 63]$ for $h \le 2$), and determine whether unconstrained binary $t=1$ separates $\alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$ at $n = 10$ ($[26, 41]$ vs. $[26, 59]$) or larger $n$.
2. **Sharp leading constant of binary $h=2$ suffix length $L^*(2, 2, t)$:** Proved $2t + 1 \le L^*(2, 2, t) \le 67t + O(\log t)$ (with $L^*(2, 2, 2) = 7$); exact asymptotic slope $\lim_{t\to\infty} L^*(2, 2, t)/t$ is open.
3. **Windowed binary capacity ratio $\lim_{n\to\infty} \alpha_{\mathrm{ball}}(2, n, 1) / (2^n / n)$:** Proved to lie in $[\frac{1}{8}, \frac{1}{3}]$ (strictly below classical $1$-edit capacity $1/2$ by Theorem 12(3) and bounded below by the adaptive 2-bit suffix VT code of Theorem 16).
4. **Classical non-binary $q \ge 3$ single-indel constant gap ($1/q$ vs. $C^*_{q,h} \to 1/(q-1)$):** Open even unconstrained ($h = \infty$).
