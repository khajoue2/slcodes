# Proof Patterns, Pitfalls, and Open Problems for DNA Edit Channels

## 1. Core Definitions

- Alphabet $\Sigma_q$ of size $q$ ($q = 4$ for DNA: $\{\mathsf{A}, \mathsf{C}, \mathsf{G}, \mathsf{T}\}$).
- Plain Levenshtein (edit) distance $d_L(u, v)$: minimum substitutions, insertions, and deletions transforming $u$ into $v$. Metric (satisfies triangle inequality).
- Sequence–Levenshtein distance $d_{\mathrm{SL}}(u, v)$ (Buschmann–Bystrykh 2013): minimum over the last row and last column of the edit-distance DP table (free truncation at the right end of either string). **Not a metric** (violates triangle inequality; Hawkins et al. 2018).
- Edit ball $E_t(w) = \{x \in \Sigma_q^* : d_L(w, x) \le t\}$.
- Fixed-window read ball of $w \in \Sigma_q^n$:
  $$B_t(w) = \{\mathrm{win}_n(x \cdot z) : x \in E_t(w),\; z \in \Sigma_q^{\mathbb{N}}\} \subseteq \Sigma_q^n.$$

## 2. Established Proof Patterns

### Exact Window Decodability (Metric-Free)
- **Statement:** $C \subseteq \Sigma_q^n$ admits a zero-error window decoder iff $\{B_t(w)\}_{w \in C}$ are pairwise disjoint.
- **Proof shape:** Constructive table decoder $D(p) = w$ when $p \in B_t(w)$; converse via adversarial choice of colliding output $p \in B_t(u) \cap B_t(v)$. Uses no metric axioms.

### SL Insufficiency (Witness Proof)
- **Statement:** $d_{\mathrm{SL}}(u, v) \ge 2t + 1$ does **not** imply $B_t(u) \cap B_t(v) = \emptyset$.
- **Canonical witness ($q=4, n=5, t=1$):** $u = \mathsf{AACAC}$, $v = \mathsf{ACGAA}$ have $d_{\mathrm{SL}}(u, v) = 3$, yet inserting $\mathsf{G}$ after pos 3 in $u$ and $\mathsf{A}$ after pos 1 in $v$ both yield length-5 window $\mathsf{AACGA}$.
- **Pitfall:** Do not claim this refutes Buschmann–Bystrykh's full-read simulations; it is a **decoder mismatch** between full-read matching and fixed-window extraction.

### Necessity for All Parameters (Theorem A Pattern)
- **Statement:** For all $q, n, t$, $B_t(u) \cap B_t(v) = \emptyset \implies d_{\mathrm{SL}}(u, v) \ge 2t + 1$.
- **Contrapositive proof skeleton (right-invariance):** Suppose $d_{\mathrm{SL}}(u, v) \le 2t$. Take an optimal SL alignment turning $u$ into a prefix of $v$ (or vice versa by symmetry) using $k \le 2t$ edits, where some suffix $s$ of $v$ is discarded free. Split the edit script at $\lfloor k/2 \rfloor \le t$ edits to get an intermediate string $m$, and **re-attach the discarded suffix** (or pad/truncate consistently) rather than dropping it prematurely, yielding corrupted strings $x_u \in E_t(u)$, $x_v \in E_t(v)$ whose length-$n$ windows under suitable context $z$ coincide.
- **Careful check:** Direction is strictly one-way (`⇒`), never `iff`.

### Tight Sufficiency for All Parameters (Theorem B Pattern)
- **Statement:** For all $q, n, t$, $d_L(u, v) \ge 4t + 1 \implies B_t(u) \cap B_t(v) = \emptyset$, and $4t + 1$ is tight whenever $n$ is large enough to admit a $2t$-shift pair.
- **Proof skeleton (metric sandwich):**
  1. Show every $p \in B_t(w)$ satisfies $d_L(w, p) \le 2t$:
     - Suppose $p = \mathrm{win}_n(x \cdot z)$ with $d_L(w, x) \le t$.
     - Since $|w| = n$ and $d_L(w, x) \le t$, we have $n - t \le |x| \le n + t$.
     - Forming $p$ from $x$ either deletes $|x| - n \le t$ trailing symbols (if $|x| \ge n$) or appends $n - |x| \le t$ context symbols (if $|x| < n$). In either case $d_L(x, p) \le t$.
     - By the triangle inequality on the true metric $d_L$: $d_L(w, p) \le d_L(w, x) + d_L(x, p) \le 2t$.
  2. Therefore, if $p \in B_t(u) \cap B_t(v)$, then $d_L(u, v) \le d_L(u, p) + d_L(p, v) \le 4t$.
  3. Contrapositive: $d_L(u, v) \ge 4t + 1 \implies B_t(u) \cap B_t(v) = \emptyset$.
- **Tightness witness ($d_L = 4t$, universal for all $q \ge 2, t \ge 1, n \ge 4t$):**
  Take $u = 0^{n-2t}\,1^{2t}$ and $v = 0^{n-4t}\,1^{2t}\,0^{2t}$, which satisfy $d_L(u, v) = d_L(0^{2t}1^{2t}, 1^{2t}0^{2t}) = 4t$.
  Inserting $1^t$ after $0^{n-4t}$ in $u$ ($t$ edits) and truncating to length $n$ yields $p = 0^{n-4t}\,1^t\,0^{2t}\,1^t$.
  Deleting $1^t$ from $v$ ($t$ edits) and pulling context $1^t$ into the length-$n$ window yields the same $p \in B_t(u) \cap B_t(v)$.
- **Pitfall:** `2t + 3` is WRONG for $t \ge 2$! Only equals $4t + 1$ at $t = 1$.

### Full-Read Decodability & Decoder Ordering
- **Full-read criterion:** $u \ne v$ are ambiguous for a full-read decoder iff $\exists x_u \in E_t(u), x_v \in E_t(v)$ with $x_u$ a prefix of $x_v$ (or vice versa).
- **Strict ordering:** If $u, v$ are full-read ambiguous via prefix-compatible $x_u, x_v$, then appending an identical suffix $z$ to the longer one and matching prefix+suffix to the shorter produces identical infinite reads $x_u z_u = x_v z_v$, hence identical length-$n$ windows in $B_t(u) \cap B_t(v)$. Thus window decodability strictly implies full-read decodability.

### Constrained Single-Indel Capacity over $S_q(n, h)$
- $|D_1(x)| = r(x)$ (number of runs).
- $x \in S_q(n, h) \implies r(x) \ge \lceil n/h \rceil$.
- Run-merge lemma: $D_1(S_q(n, h)) \subseteq S_q(n-1, 2h)$, tight at $a^h b a^h$.
- Packing upper bound: $|C| \le |S_q(n-1, 2h)| / \lceil n/h \rceil$.
- Pigeonhole lower bound (Tenengolts partition intersected with $S_q(n, h)$): $|C| \ge |S_q(n, h)| / (q n)$.
- Asymptotic growth: $|S_q(n, h)| = \Theta(\lambda_{q,h}^n)$ via transfer matrix on run-length states.

## 3. Active Open Theoretical Problems

1. **Full-read soundness of SL rule in general:** Does $d_{\mathrm{SL}}(u, v) \ge 2t + 1$ imply prefix-incompatibility for all $(q, n, t)$? Verified exhaustively at $q=4, n=5, t=1$ (0 of 356,238 pairs); open in general.
2. **Exact optimum separation ($\alpha_{\mathrm{ball}}$ vs $\alpha_{\mathrm{SL}}$):** Is $\alpha_{\mathrm{ball}}(q, n, t) < \alpha_{\mathrm{SL}}(q, n, t)$ for some finite $(q, n, t)$, or do the optima coincide despite the strict edge refinement?
3. **Three-tier asymptotic ratios:** Growth rates of $\alpha_{\mathrm{ball}} / A_{\mathrm{CF}}$ and $\alpha_{\mathrm{SL}} / \alpha_{\mathrm{ball}}$ as $n \to \infty$.
4. **Constrained capacity for $t \ge 2$ and sharp constants for $t = 1$:** Closing the $\lambda_{q,2h}/\lambda_{q,h}$ constant gap; replacing $r(x)$ for $t \ge 2$ constrained deletion balls; extending run-merge to GC-content windows (composition-shift lemma).
5. **Frame+edit channel vs burst-deletion theory:** Formal equivalence/differences relative to Levenshtein burst deletions and Schoeny et al.
6. **Classical $n^t$ vs $n^{2t}$ binary gap (separate program):** Fractional-matching LP + clique/odd-cycle cuts are empirically exhausted; candidate next tools are Lovász $\vartheta$ (SDP) at $n=9, 10, t=2$ and hypergraph containers.
