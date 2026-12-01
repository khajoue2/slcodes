# Channel-Theory Proofs & Exhaustive Verification (`slcodes`)

_Prepared by `@theory-channel`. Backing script: [verify_channel_theorems.py](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/verify_channel_theorems.py). Machine-readable checkpoint: [result_channel_theorems.json](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/result_channel_theorems.json)._

All theorems below are proved from first principles using **zero metric axioms on non-metric distances** (every triangle inequality is applied solely to the true Levenshtein metric $d_L$). Every statement, edge case, witness family, and algorithm was verified exhaustively at both $t = 1$ and $t = 2$ (and witnesses up to $t = 5$) before finalizing proofs.

---

## 0. Preliminaries & Foundational Edit-Distance Lemmas

Let $\Sigma = \Sigma_q$ be a finite alphabet of size $q \ge 1$, $\Sigma^*$ the set of finite strings, $\varepsilon$ the empty string, and $\Sigma^{\mathbb{N}}$ the set of infinite right contexts. Write $a \preceq b$ to mean $a$ is a prefix of $b$ (allowing $a = \varepsilon$ or $a = b$), and $w[:i]$ for the prefix of $w$ of length $i$ ($0 \le i \le |w|$).

- **Levenshtein (edit) distance** $d_L(u, v)$: minimum number of single-symbol insertions, deletions, and substitutions transforming $u$ into $v$. It is a metric on $\Sigma^*$, equal to the shortest-path weight from $(0,0)$ to $(|u|, |v|)$ in the Wagner–Fischer edit grid on $\{0, \dots, |u|\} \times \{0, \dots, |v|\}$ with nonnegative edge weights (vertical/horizontal cost $1$; diagonal cost $0$ if $u_i = v_j$ else $1$). Let $D[i, j] = d_L(u[:i], v[:j])$.
- **Sequence–Levenshtein distance** $d_{\mathrm{SL}}(u, v)$ (Buschmann–Bystrykh 2013):
  $$d_{\mathrm{SL}}(u, v) \;:=\; \min\!\Bigl(\min_{0 \le j \le |v|} D[|u|, j],\; \min_{0 \le i \le |u|} D[i, |v|]\Bigr) \;=\; \min\!\Bigl(\min_{v' \preceq v} d_L(u, v'),\; \min_{u' \preceq u} d_L(u', v)\Bigr).$$
  Note $d_{\mathrm{SL}}$ is symmetric and nonnegative with $d_{\mathrm{SL}}(u, v) \le d_L(u, v)$, but violates the triangle inequality (Hawkins et al. 2018).
- **Edit ball:** $E_t(w) := \{x \in \Sigma^* : d_L(w, x) \le t\}$.
- **Full-read ball:** $F_t(w) := \{x \cdot z : x \in E_t(w),\; z \in \Sigma^{\mathbb{N}}\} \subseteq \Sigma^{\mathbb{N}}$.
- **Fixed-window read ball** (for $w \in \Sigma^n$):
  $$B_t(w) \;:=\; \bigl\{\mathrm{win}_n(x \cdot z) : x \in E_t(w),\; z \in \Sigma^{\mathbb{N}}\bigr\} \;=\; \mathrm{win}_n\bigl(F_t(w)\bigr) \;\subseteq\; \Sigma^n,$$
  where $\mathrm{win}_n(y)$ extracts the first $n$ symbols of $y \in \Sigma^{\mathbb{N}}$.

We collect four elementary lemmas on $d_L$ (all `PROVED` for all $q \ge 1$):

### Lemma 0.1 (Prefix Restriction of an Optimal Alignment)
*For all $a, b \in \Sigma^*$ and every prefix $p \preceq b$, there exists a prefix $a' \preceq a$ such that $d_L(a', p) \le d_L(a, b)$.*

**Proof.** Fix a minimum-cost path $\pi$ in the Wagner–Fischer edit grid from $(0,0)$ to $(|a|, |b|)$ of total weight $d_L(a, b)$. Every step increments the second coordinate $j$ by $0$ or $1$, starting at $j = 0$ and ending at $j = |b| \ge |p|$. Hence $\pi$ visits at least one grid vertex $(i, |p|)$ with $0 \le i \le |a|$. Because all edge weights are nonnegative, the subpath of $\pi$ from $(0,0)$ to $(i, |p|)$ has weight at most $d_L(a, b)$. By optimality of $d_L$, setting $a' := a[:i] \preceq a$ gives $d_L(a', p) \le d_L(a, b)$. *(Boundary cases: $p = \varepsilon \implies a' = \varepsilon$, $d_L(\varepsilon, \varepsilon) = 0$; $p = b \implies a' = a$; $a = \varepsilon \implies a' = \varepsilon$, $d_L(\varepsilon, p) = |p| \le |b| = d_L(\varepsilon, b)$.)* $\square$

### Lemma 0.2 (Right-Invariance / Suffix Concatenation Subadditivity)
*For all $x, y, s \in \Sigma^*$, $d_L(x \cdot s, y \cdot s) \le d_L(x, y)$.*

**Proof.** Applying any optimal edit script of length $d_L(x, y)$ transforming $x$ into $y$ exclusively to the prefix $x$ of $x \cdot s$ while leaving $s$ untouched transforms $x \cdot s$ into $y \cdot s$ in $d_L(x, y)$ edits. $\square$

### Lemma 0.3 (Geodesic Midpoint Splitting)
*For all $x, y \in \Sigma^*$ and $t \ge 0$, if $d_L(x, y) = k \le 2t$, there exists $m \in \Sigma^*$ with $d_L(x, m) \le t$ and $d_L(m, y) \le t$.*

**Proof.** Take a shortest sequence of unit edits $x = w_0 \to w_1 \to \dots \to w_k = y$ ($d_L(w_{r-1}, w_r) = 1$). Setting $j := \lfloor k/2 \rfloor$ and $m := w_j$ yields $d_L(x, m) \le j \le t$ and $d_L(m, y) \le k - j = \lceil k/2 \rceil \le t$. $\square$

### Lemma 0.4 (Exact Left-Cancellation for $d_L$ and $d_{\mathrm{SL}}$)
*For all $w, x, y \in \Sigma^*$, $d_L(w \cdot x, w \cdot y) = d_L(x, y)$ and $d_{\mathrm{SL}}(w \cdot x, w \cdot y) = d_{\mathrm{SL}}(x, y)$.*

**Proof.** By induction on $|w|$, it suffices to show the case $w = c \in \Sigma$. Matching the leading $c$ at cost $0$ immediately yields $d_L(c x, c y) \le d_L(x, y)$ and $d_{\mathrm{SL}}(c x, c y) \le d_{\mathrm{SL}}(x, y)$. Conversely, let $\pi$ be any minimum-cost path in the edit grid of $(c x, c y)$ starting at $(0,0)$ and ending at either $(1+|x|, 1+|y|)$ (for $d_L$) or any vertex on the last row/column (for $d_{\mathrm{SL}}$).
- If $\pi$ begins with the zero-cost diagonal edge $(0,0) \to (1,1)$, the remainder of $\pi$ is a valid path for $(x, y)$ of identical cost.
- Otherwise, $\pi$ leaves $(0,0)$ horizontally to $(0,1)$ or vertically to $(1,0)$; by symmetry assume horizontal.
  - If $\pi$ never enters row $1$ (only possible for $d_{\mathrm{SL}}$ ending at $(0, 1+|y|)$), its cost is $1 + |y|$, whereas $(0,0) \to (1,1) \to (1,2) \to \dots \to (1, 1+|y|)$ reaches the last column at cost $|y| < 1 + |y|$, contradicting optimality.
  - Thus $\pi$ visits a first vertex $(1, j)$ in row $1$, with $j \ge 1$. If $\pi$ enters $(1, j)$ vertically from $(0, j)$, the prefix $(0,0) \to \dots \to (0,j) \to (1,j)$ costs $j + 1$; if diagonally from $(0, j-1)$ ($j \ge 2$), the prefix costs at least $(j-1) + 0 = j - 1$. In either case, replacing the prefix up to $(1, j)$ by the path $(0,0) \to (1,1) \to (1,2) \to \dots \to (1, j)$ (cost $0 + (j-1) = j - 1$) does not increase total cost and keeps the same endpoint.
Hence an optimal path starts with $(0,0) \to (1,1)$, giving $d_L(cx, cy) \ge d_L(x, y)$ and $d_{\mathrm{SL}}(cx, cy) \ge d_{\mathrm{SL}}(x, y)$. $\square$

---

## 1. Unifying Full-Read Exact Characterization Theorem (Resolves Open Problem in §3.1 & Discussion (ii))

**Epistemic status:** `PROVED` (all $q \ge 1$, all $t \ge 0$, all lengths $|u|, |v| \ge 0$ including unequal lengths) + `VERIFIED` exhaustively across 27 equal-length regimes ($>8.7 \times 10^5$ pairs) and 10,524 unequal-length pairs ($t \in \{0,1,2,3\}$), 0 violations.

### Theorem 1 (Exact Characterization of Full-Read Decodability)
*For every alphabet size $q \ge 1$, every error budget $t \ge 0$, and every pair of strings $u, v \in \Sigma_q^*$ (not necessarily of equal length), the following are equivalent:*
1. *$F_t(u) \cap F_t(v) = \emptyset$ (i.e., $u$ and $v$ are zero-error distinguishable under full-read observation of $x \cdot z \in \Sigma_q^{\mathbb{N}}$).*
2. *There is no prefix-compatible pair $(x_u, x_v) \in E_t(u) \times E_t(v)$ (neither $x_u \preceq x_v$ nor $x_v \preceq x_u$).*
3. *$d_{\mathrm{SL}}(u, v) \ge 2t + 1$.*

**Proof.**
- **(1) $\Leftrightarrow$ (2):** Identical to Proposition 2 of `slcodes.tex` (for $q \ge 1$): if $x_u \preceq x_v$ with $x_v = x_u \cdot w$, pick any $z \in \Sigma_q^{\mathbb{N}}$ and set $z_u = w \cdot z$, $z_v = z$ to get $x_u z_u = x_v z_v \in F_t(u) \cap F_t(v)$; conversely $x_u z_u = x_v z_v$ forces the shorter of $x_u, x_v$ to be a prefix of the longer.
- **(3) $\Rightarrow$ (2) (contrapositive):** Suppose $(x_u, x_v) \in E_t(u) \times E_t(v)$ is prefix-compatible. By symmetry assume WLOG $x_u \preceq x_v$. Applying Lemma 0.1 to $(a, b, p) = (v, x_v, x_u)$ yields a prefix $v' \preceq v$ with
  $$d_L(v', x_u) \le d_L(v, x_v) \le t.$$
  Since $d_L$ is a metric (symmetric, triangle inequality),
  $$d_{\mathrm{SL}}(u, v) \;\le\; d_L(u, v') \;\le\; d_L(u, x_u) + d_L(x_u, v') \;\le\; t + t \;=\; 2t.$$
- **(2) $\Rightarrow$ (3) (contrapositive):** Suppose $d_{\mathrm{SL}}(u, v) \le 2t$. By definition of $d_{\mathrm{SL}}$ and symmetry, assume WLOG there exists a prefix $v' \preceq v$ such that $d_L(u, v') \le 2t$, and write $v = v' \cdot s$ ($s \in \Sigma_q^*$). By Lemma 0.3, there exists $m \in \Sigma_q^*$ with $d_L(u, m) \le t$ and $d_L(m, v') \le t$. Set
  $$x_u := m, \qquad x_v := m \cdot s.$$
  Then $d_L(u, x_u) = d_L(u, m) \le t$, so $x_u \in E_t(u)$; by Lemma 0.2,
  $$d_L(v, x_v) = d_L(v' \cdot s, m \cdot s) \le d_L(v', m) = d_L(m, v') \le t,$$
  so $x_v \in E_t(v)$; and $x_u = m \preceq m \cdot s = x_v$. Thus $(x_u, x_v)$ is prefix-compatible. $\square$

**Boundary-case verification:**
- $|u| \le t$ (including $u = \varepsilon$): $\varepsilon \in E_t(u)$ is a prefix of $v \in E_t(v)$, while $d_{\mathrm{SL}}(u, v) \le d_L(u, \varepsilon) = |u| \le t \le 2t$. Both sides indicate ambiguity.
- $t < |u| \le 2t$: taking $v' = \varepsilon$ gives $d_{\mathrm{SL}}(u, v) \le |u| \le 2t$; splitting $u \to \varepsilon$ yields $m = u[t:]$ ($|m| \le t$), giving $x_u = m \in E_t(u)$ and $x_v = m \cdot v \in E_t(v)$ with $x_u \preceq x_v$.
- $t = 0$: $d_{\mathrm{SL}}(u, v) \ge 1 \iff$ neither $u \preceq v$ nor $v \preceq u$ (standard prefix-free condition!).

### Corollary 1.1 (Metric-Free Rehabilitation of the Buschmann–Bystrykh Minimum-SL Decoder)
*Let $C \subseteq \Sigma_q^*$ satisfy $d_{\mathrm{SL}}(u, v) \ge 2t + 1$ for all distinct $u, v \in C$. Suppose $u \in C$ is transmitted and corrupted to $x_u \in E_t(u)$, and the decoder observes ANY finite full read $R = x_u \cdot z_{\mathrm{fin}}$ ($z_{\mathrm{fin}} \in \Sigma_q^*$, possibly empty). Then:*
$$d_{\mathrm{SL}}(u, R) \;\le\; t \qquad \text{and} \qquad d_{\mathrm{SL}}(v, R) \;\ge\; t + 1 \quad \text{for every } v \in C \setminus \{u\}.$$
*Consequently, the Buschmann–Bystrykh minimum-SL decoder $D_{\mathrm{BB}}(R) := \arg\min_{c \in C} d_{\mathrm{SL}}(c, R)$ recovers $u$ uniquely and with zero error, bypassing the refuted metric argument of Buschmann–Bystrykh (2013) without invoking any triangle inequality on $d_{\mathrm{SL}}$.*

**Proof.** Since $x_u \preceq R$, $d_{\mathrm{SL}}(u, R) \le d_L(u, x_u) \le t$. Now suppose for contradiction that $d_{\mathrm{SL}}(v, R) \le t$ for some $v \in C \setminus \{u\}$.
- *Case 1:* $\exists R' \preceq R$ with $d_L(v, R') \le t$. Set $x_v := R' \in E_t(v)$. Both $x_u$ and $x_v$ are prefixes of $R$, hence one is a prefix of the other.
- *Case 2:* $\exists v' \preceq v$ with $d_L(v', R) \le t$; write $v = v' \cdot s$. Set $x_v := R \cdot s$. By Lemma 0.2, $d_L(v, x_v) = d_L(v' \cdot s, R \cdot s) \le d_L(v', R) \le t$, so $x_v \in E_t(v)$. Since $x_u \preceq R \preceq R \cdot s = x_v$, we have $x_u \preceq x_v$.

In either case $(x_u, x_v) \in E_t(u) \times E_t(v)$ is prefix-compatible, contradicting Theorem 1 since $d_{\mathrm{SL}}(u, v) \ge 2t + 1$. $\square$

*Remark (Why fixed-window extraction breaks Corollary 1.1):* The proof uses $x_u \preceq R$ (the entire corrupted barcode lies inside the observed read $R$). When a fixed-window extractor hard-cuts $R = \mathrm{win}_n(x_u \cdot z)$ and $|x_u| > n$, we have $x_u \not\preceq R$, and rival codewords can indeed satisfy $d_{\mathrm{SL}}(v, R) \le t$. Exhaustive check of Corollary 1.1 across 195,446 `(u, v, R)` tests (`q=2, n=5,6, t=1`; `q=2, n=6, t=2`; `q=3, n=4, t=1`): **0 violations**.

---

## 2. Decoder Ordering, Theorem A (Resolves Conjecture 1), and Minimal Strict Separation

**Epistemic status:** `PROVED` (all $q \ge 1, n \ge 1, t \ge 0$) + `VERIFIED` exhaustively across all 27 regimes and extended $t=2$ regimes, 0 violations.

### Lemma 2.1 (Decoder Ordering: Window Decodability $\implies$ Full-Read Decodability)
*For all $q \ge 1$, $n \ge 1$, $t \ge 0$, and $u, v \in \Sigma_q^n$:*
$$B_t(u) \cap B_t(v) = \emptyset \;\Longrightarrow\; F_t(u) \cap F_t(v) = \emptyset.$$

**Proof.** Because $B_t(w) = \mathrm{win}_n(F_t(w))$ for the deterministic function $\mathrm{win}_n : \Sigma_q^{\mathbb{N}} \to \Sigma_q^n$, any element $y \in F_t(u) \cap F_t(v)$ maps to $\mathrm{win}_n(y) \in B_t(u) \cap B_t(v)$. Taking the contrapositive yields the result. $\square$

### Theorem A (Universal Necessity of $d_{\mathrm{SL}} \ge 2t + 1$ for Window Decodability — Resolves Conjecture 1)
*For ALL $q \ge 1$, $n \ge 1$, $t \ge 0$, and $u, v \in \Sigma_q^n$:*
$$B_t(u) \cap B_t(v) = \emptyset \;\Longrightarrow\; d_{\mathrm{SL}}(u, v) \ge 2t + 1.$$
*Equivalently, the read-ball intersection graph contains the $d_{\mathrm{SL}} \le 2t$ graph as a spanning subgraph, so $\alpha_{\mathrm{ball}}(q, n, t) \le \alpha_{\mathrm{SL}}(q, n, t)$ for all $(q, n, t)$. This implication is **strictly one-way** ($\implies$, never $\iff$).*

**Proof.** Immediate by chaining Lemma 2.1 with Theorem 1:
$$B_t(u) \cap B_t(v) = \emptyset \;\xRightarrow{\text{Lem. 2.1}}\; F_t(u) \cap F_t(v) = \emptyset \;\xLeftrightarrow{\text{Thm. 1}}\; d_{\mathrm{SL}}(u, v) \ge 2t + 1.$$
(Directly: if $d_{\mathrm{SL}}(u, v) \le 2t$, WLOG $d_L(u, v') \le 2t$ for $v = v' \cdot s$; Lemma 0.3 gives $m$ with $x_u = m \in E_t(u)$ and $x_v = m \cdot s \in E_t(v)$ by Lemma 0.2; then for any $z \in \Sigma_q^{\mathbb{N}}$, $\mathrm{win}_n(m \cdot s \cdot z) \in B_t(u) \cap B_t(v)$.) Strictness of the implication for all $q \ge 3, t \ge 1, n \ge 4t$ is proved in Theorem C below (and verified for $q = 2, t = 1..5$ at $n = 6t$). $\square$

### Minimal $(q, n, t)$ for Strict Window vs. Full-Read Separation

Exhaustive search in [result_channel_theorems.json](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/result_channel_theorems.json) pins the exact minimal codeword length $n_{\min}(q, t)$ at which there exists a pair $(u, v) \in \Sigma_q^n \times \Sigma_q^n$ that is full-read unambiguous ($d_{\mathrm{SL}}(u, v) \ge 2t + 1$) yet window-ambiguous ($B_t(u) \cap B_t(v) \ne \emptyset$):

| $(q, t)$ | Exact $n_{\min}$ | Unsound pairs at $n_{\min}$ / total $d_{\mathrm{SL}} \ge 2t+1$ | Minimal witness $(u, v \to p)$ | $(d_{\mathrm{SL}}, d_L)$ | Status |
|---|---|---|---|---|---|
| $(2, 1)$ | **6** | 4 / 607 (0 for $n \le 5$) | `001010`, `100011` $\to$ `100101` | $(3, 3)$ | `VERIFIED` (exhaustive $n \le 8$) |
| $(2, 2)$ | **9** | 56 / 8,621 (0 for $n \le 8$) | `000010101`, `111001100` $\to$ `011001010` | $(5, 5)$ | `VERIFIED` (exhaustive $n \le 10$) |
| $(3, 1)$ | **4** | 21 / 726 (0 for $n \le 3$) | `ACAC`, `CGAA` $\to$ `ACGA` | $(3, 3)$ | `VERIFIED` (exhaustive $n \le 6$) |
| $(3, 2)$ | **6** | 333 / 5,334 (0 for $n \le 5$) | `AAACAC`, `GCGAGG` $\to$ `AAGCGA` | $(5, 6)$ | `VERIFIED` (exhaustive $n \le 6$) |
| $(4, 1)$ | **4** | 396 / 12,618 (0 for $n \le 3$) | `ACAC`, `CGAA` $\to$ `ACGA` | $(3, 3)$ | `VERIFIED` (exhaustive $n \le 5$) |
| $(4, 2)$ | **6** | $\ge 333$ (0 at $n = 5$; `q=3` witness embeds into `q=4`) | `AAACAC`, `GCGAGG` $\to$ `AAGCGA` | $(5, 6)$ | `VERIFIED` ($n=5$ exhaustive + $n=6$ witness) |

*Note:* For $q = 4, t = 1$, the minimal length is **$n = 4$** (`ACAC` / `CGAA` $\to$ `ACGA`, 396 pairs), one base shorter than the $n = 5$ witness `AACAC` / `ACGAA` $\to$ `AACGA` in the August draft (which is simply `A` prepended to the $n = 4$ witness). For $n \le 2t$, $d_{\mathrm{SL}}(u, v) \le n \le 2t$ for all pairs, so $\alpha_{\mathrm{ball}}(q, n, t) = \alpha_{\mathrm{SL}}(q, n, t) = 1$.

---

## 3. Metric Sandwich, Theorem B ($d_L \ge 4t + 1$), Universal Tightness at $\min(n, 4t)$, and Exact $A_{\mathrm{CF}}$ Bounds

**Epistemic status:** `PROVED` (all $q, n, t$) + `VERIFIED` exhaustively across all 27 regimes + witness families for $t = 1..5$, 0 violations.

### Lemma 3.1 (Metric Sandwich)
*For all $q \ge 1$, $n \ge 1$, $t \ge 0$, and $w \in \Sigma_q^n$:*
$$E_t(w) \cap \Sigma_q^n \;\subseteq\; B_t(w) \;\subseteq\; E_{2t}(w) \cap \Sigma_q^n.$$

**Proof.**
- **Left inclusion:** If $p \in E_t(w) \cap \Sigma_q^n$, then $d_L(w, p) \le t$ and $|p| = n$, so $\mathrm{win}_n(p \cdot z) = p \in B_t(w)$ for any $z \in \Sigma_q^{\mathbb{N}}$.
- **Right inclusion:** Let $p \in B_t(w)$, so $p = \mathrm{win}_n(x \cdot z)$ for some $x \in E_t(w)$ and $z \in \Sigma_q^{\mathbb{N}}$. Each edit changes string length by at most $1$, so $\bigl||x| - n\bigr| = \bigl||x| - |w|\bigr| \le d_L(w, x) \le t$.
  - If $|x| \ge n$, $p = x[:n]$ is obtained by deleting the final $|x| - n$ symbols of $x$, so $d_L(x, p) \le |x| - n \le t$.
  - If $|x| < n$, $p = x \cdot z[:(n - |x|)]$ is obtained by appending $n - |x|$ symbols to $x$, so $d_L(x, p) \le n - |x| \le t$.
  By the triangle inequality on the metric $d_L$, $d_L(w, p) \le d_L(w, x) + d_L(x, p) \le 2t$, so $p \in E_{2t}(w) \cap \Sigma_q^n$. $\square$

### Theorem B (Tight $d_L$ Sufficiency for All Parameters)
*For all $q \ge 1$, $n \ge 1$, $t \ge 0$, and $u, v \in \Sigma_q^n$:*
$$d_L(u, v) \ge 4t + 1 \;\Longrightarrow\; B_t(u) \cap B_t(v) = \emptyset.$$
*Moreover, for ALL $q \ge 2$, $t \ge 1$, and $n \ge 1$, the maximum Levenshtein distance attained by a colliding pair is exact:*
$$\max\bigl\{d_L(u, v) : u, v \in \Sigma_q^n,\; B_t(u) \cap B_t(v) \ne \emptyset\bigr\} \;=\; \min(n,\, 4t).$$
*In particular, $4t + 1$ is universally tight for all $n \ge 4t$, and for $n \le 4t$ NO non-vacuous $d_L$-threshold ($d \le n$) guarantees windowed decodability. (This corrects the August draft's erroneous $d_L \ge 2t + 3$ generalization, which matches $4t + 1$ only at $t = 1$.)*

**Proof.**
1. **Sufficiency ($d_L \ge 4t + 1$):** Contrapositive. If $p \in B_t(u) \cap B_t(v)$, Lemma 3.1 gives $d_L(u, p) \le 2t$ and $d_L(v, p) \le 2t$, so by the triangle inequality on $d_L$, $d_L(u, v) \le d_L(u, p) + d_L(p, v) \le 4t$. Together with $d_L(u, v) \le n$ (Hamming bound), this establishes the upper bound $\max d_L \le \min(n, 4t)$.
2. **Helper Lemma (Exact distance of flipped binary two-block words):** *For any integers $b \ge a \ge 0$ with $m = a + b$ and distinct symbols $0, 1 \in \Sigma_q$, $d_L(0^b 1^a, 1^b 0^a) = a + b = m$.*
   *Proof of Helper Lemma:* Clearly $d_L(0^b 1^a, 1^b 0^a) \le m$ (substitute all $m$ positions). Conversely, fix any optimal edit alignment (grid path from $(0,0)$ to $(m, m)$) between $x = 0^b 1^a$ and $y = 1^b 0^a$:
   - *Case 0 (zero matched pairs):* Every one of the $m$ positions of $x$ is either deleted or substituted (distinct cost-$1$ steps), so $\text{cost} \ge m$.
   - *Case 1 (at least one $0$-match $(i, j)$ with $x_i = y_j = 0$):* Then $1 \le i \le b$ and $b + 1 \le j \le m$. Splitting the grid path at the zero-cost diagonal edge $(i-1, j-1) \to (i, j)$ yields two edge-disjoint subpaths:
     - The prefix path $(0,0) \to (i-1, j-1)$ transforms $x[:i-1] = 0^{i-1}$ (no $1$s) into $y[:j-1] = 1^b 0^{j-1-b}$ (containing $b$ copies of $1$). None of those $b$ copies of $1$ can match any symbol of $x[:i-1]$, so each corresponds to a distinct insertion or substitution (cost $1$), giving prefix cost $\ge b$.
     - The suffix path $(i, j) \to (m, m)$ transforms $x[i:] = 0^{b-i} 1^a$ (containing $a$ copies of $1$) into $y[j:] = 0^{m-j}$ (no $1$s). None of those $a$ copies of $1$ can match any symbol of $y[j:]$, so each corresponds to a distinct deletion or substitution (cost $1$), giving suffix cost $\ge a$.
     Summing the edge-disjoint subpaths gives $\text{cost} \ge b + a = m$.
   - *Case 2 (at least one $1$-match $(i, j)$ with $x_i = y_j = 1$):* Then $b + 1 \le i \le m$ and $1 \le j \le b$. Symmetrically, $x[:i-1]$ contains $b$ zeros against $y[:j-1] = 1^{j-1}$ (prefix cost $\ge b$), and $y[j:]$ contains $a$ zeros against $x[i:] = 1^{m-i}$ (suffix cost $\ge a$), giving total cost $\ge b + a = m$. $\blacksquare$
3. **Matching lower-bound witnesses for ALL $n \ge 1, t \ge 1, q \ge 2$:**
   - **Regime $n \ge 4t$ (hits $4t$):** Set
     $$u = 0^{n-2t}\,1^{2t}, \qquad v = 0^{n-4t}\,1^{2t}\,0^{2t}, \qquad p = 0^{n-4t}\,1^t\,0^{2t}\,1^t.$$
     By Lemma 0.4 (left-cancellation of $0^{n-4t}$) and the Helper Lemma with $a = b = 2t$:
     $$d_L(u, v) = d_L(0^{2t} 1^{2t},\; 1^{2t} 0^{2t}) = 4t.$$
     Furthermore:
     - Inserting $1^t$ into $u$ immediately after $0^{n-4t}$ ($t$ edits) gives $x_u = 0^{n-4t} 1^t 0^{2t} 1^{2t} = p \cdot 1^t$, so $\mathrm{win}_n(x_u \cdot z) = p \in B_t(u)$.
     - Deleting $1^t$ from $v$ ($t$ edits) gives $x_v = 0^{n-4t} 1^t 0^{2t}$ (length $n - t$); appending context $1^t$ gives $\mathrm{win}_n(x_v \cdot 1^t \cdot z) = p \in B_t(v)$.
     Thus $p \in B_t(u) \cap B_t(v)$ with $d_L(u, v) = 4t$.
   - **Regime $2t \le n < 4t$ (hits $n$):** Set $a := \lfloor n/2 \rfloor \ge t$ and $b := \lceil n/2 \rceil \le 2t$ (so $a + b = n$ and $b - t \le t$). Take
     $$u = 0^b 1^a, \qquad v = 1^b 0^a, \qquad p = 1^t 0^b 1^{a-t}.$$
     By the Helper Lemma, $d_L(u, v) = a + b = n$. Inserting $1^t$ at the front of $u$ ($t$ edits) gives $x_u = 1^t 0^b 1^a$, whose length-$n$ window is $p \in B_t(u)$. Deleting $b - t \le t$ copies of $1$ from $v$ gives $x_v = 1^t 0^a$ (length $t + a = n - (b - t)$); appending the length-$(b-t)$ context $0^{b-a} 1^{a-t}$ yields $1^t 0^b 1^{a-t} = p \in B_t(v)$.
   - **Regime $1 \le n < 2t$ (hits $n$):** Take $u = 0^n$, $v = 1^n$ (no shared symbols $\implies d_L(u, v) = n$). If $n \le t$, $0^n \in B_t(0^n) \cap B_t(1^n)$ (substitute all $n \le t$ symbols); if $t < n < 2t$, $p = 0^{n-t} 1^t \in B_t(0^n) \cap B_t(1^n)$ ($t$ substitutions from $0^n$, $n - t < t$ substitutions from $1^n$). $\square$

### Proposition 3.2 (Exact Clarke–Ferreira Code Sizes $A_{\mathrm{CF}}$ at $n = 4t + 1$, Unconstrained and $h \le 2$)
Let $A_{\mathrm{CF}}(q, n, t) := \max\{|C| : C \subseteq \Sigma_q^n,\; d_L(u, v) \ge 4t + 1\ \forall u \ne v \in C\}$, and $A_{\mathrm{CF}}(q, n, t \mid h \le 2)$ the same over $S_q(n, 2)$.
1. **Unconstrained (`PROVED`, all $q \ge 1, t \ge 0$):**
   $$A_{\mathrm{CF}}(q, 4t + 1, t) \;=\; q.$$
   *Proof.* Every distinct pair $u, v \in C$ has $d_H(u, v) \ge d_L(u, v) \ge 4t + 1 = n$, so $u$ and $v$ must disagree in position $1$. By the pigeonhole principle on position $1$, $|C| \le q$. Conversely, $C = \{a^{4t+1} : a \in \Sigma_q\}$ has $|C| = q$, and distinct words share no symbols, so $d_L(a^{4t+1}, b^{4t+1}) = 4t + 1$. $\square$
2. **Homopolymer-constrained $h \le 2$ at $n = 5, t = 1$ (`PROVED` for $q \ge 3$ + `VERIFIED` exhaustively for $q = 2, 3, 4$):**
   $$A_{\mathrm{CF}}(q, 5, 1 \mid h \le 2) \;=\; \begin{cases} 1 & \text{if } q = 2, \\ q & \text{if } q \ge 3. \end{cases}$$
   *Proof.* The upper bound $\le q$ follows from part (1).
   - For $q \ge 3$, identify $\Sigma_q = \mathbb{Z}_q$ and define $w_a := a\,a\,(a{+}1)\,a\,a \in S_q(5, 2)$ for each $a \in \mathbb{Z}_q$ (for $q = 4$: `AACAA`, `CCGCC`, `GGTGG`, `TTATT`). Take distinct $a \ne b \in \mathbb{Z}_q$. If $b \ne a + 1$ and $a \ne b + 1$, $w_a$ and $w_b$ share no symbols, so $d_L(w_a, w_b) = 5$. Otherwise assume WLOG $b = a + 1$ (since $q \ge 3$, $b + 1 \ne a$), so the *only* symbol shared by $w_a = aabaa$ and $w_b = bbcbb$ ($c = b+1 \notin \{a,b\}$) is $b$, appearing solely at index $3$ in $w_a$ and indices $\{1, 2, 4, 5\}$ in $w_b$. Any alignment of $(w_a, w_b)$ has either $0$ matches (cost $\ge 5$) or exactly $1$ match $(3, j)$ ($j \in \{1,2,4,5\}$), splitting into disjoint prefix/suffix alignments with no further matches:
     $$\text{cost} \;\ge\; \max(2, j - 1) + \max(2, 5 - j) \;\in\; \{2+4,\; 2+3,\; 3+2,\; 4+2\} \;\ge\; 5.$$
     Hence $d_L(w_a, w_b) = 5$ for all $a \ne b$, attaining $|C| = q$.
   - For $q = 2$, any pair $u, v \in S_2(5, 2)$ with $d_L(u, v) = 5$ must satisfy $d_H(u, v) = 5$, forcing $v = \bar{u}$ (bitwise complement). Because $u \in S_2(5, 2)$ has max run $\le 2$, it has $r(u) \ge \lceil 5/2 \rceil = 3$ runs, hence at least $r(u) - 1 \ge 2$ adjacent transitions $i \in \{1, 2, 3, 4\}$ with $u_{i+1} \ne u_i$, i.e., $u_{i+1} = \bar{u}_i = v_i$. Therefore deleting $u_1$ (1 edit), substituting at most $4 - 2 = 2$ mismatching positions between $u[2..5]$ and $v[1..4]$ ($\le 2$ edits), and inserting $v_5$ (1 edit) transforms $u$ into $v$ in at most $1 + 2 + 1 = 4$ edits, so $d_L(u, v) \le 4 < 5$. Thus $A_{\mathrm{CF}}(2, 5, 1 \mid h \le 2) = 1$ (also verified exhaustively over all $\binom{16}{2} = 120$ pairs in [result_channel_theorems.json](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/result_channel_theorems.json)). $\square$

---

## 4. New Structural Results: Exact Read-Ball Identity, Tight $d_{\mathrm{SL}} \ge 3t+1$ Theorem, Sharp DP-Box Criterion, and Exact $O(n t^3)$ Collision DP

### Theorem 4.1 (Exact Read-Ball Identity: $B_t(w)$ IS the $d_{\mathrm{SL}}$-Ball of Radius $t$)
*For ALL $q \ge 1$, $n \ge 1$, $t \ge 0$, and $w, p \in \Sigma_q^n$:*
$$p \in B_t(w) \;\Longleftrightarrow\; d_{\mathrm{SL}}(w, p) \le t.$$
*(Equivalently, the minimum edit count $\min\{t \ge 0 : p \in B_t(w)\}$ to produce length-$n$ window $p$ from $w$ equals $d_{\mathrm{SL}}(w, p)$ identically! Note `@lit-auditor` independently proved `FreeDiv(w, p) = d_SL(w, p)`, connecting this directly to Hawkins et al.'s `DecodeSphere_t(w) = B_t(w)`.)*

**Proof.**
Note that $p = \mathrm{win}_n(x \cdot z)$ for some $z \in \Sigma_q^{\mathbb{N}}$ holds iff either $x \preceq p$ (when $|x| \le n$) or $p \preceq x$ (when $|x| \ge n$).
- **($\Rightarrow$):** Let $p \in B_t(w)$ via $x \in E_t(w)$.
  - If $x \preceq p$, then $d_{\mathrm{SL}}(w, p) \le d_L(w, x) \le t$.
  - If $p \preceq x$, Lemma 0.1 applied to $(w, x, p)$ yields $w' \preceq w$ with $d_L(w', p) \le d_L(w, x) \le t$, so $d_{\mathrm{SL}}(w, p) \le d_L(w', p) \le t$.
- **($\Leftarrow$):** Suppose $d_{\mathrm{SL}}(w, p) \le t$.
  - *Row branch:* $\exists p' \preceq p$ with $d_L(w, p') \le t$. Write $p = p' \cdot s$, set $x := p' \in E_t(w)$; for any $z' \in \Sigma_q^{\mathbb{N}}$, $\mathrm{win}_n(x \cdot s \cdot z') = p' \cdot s = p \in B_t(w)$.
  - *Column branch:* $\exists w' \preceq w$ with $d_L(w', p) \le t$. Write $w = w' \cdot s$, set $x := p \cdot s$. By Lemma 0.2, $d_L(w, x) = d_L(w' \cdot s, p \cdot s) \le d_L(w', p) \le t$, so $x \in E_t(w)$, and $|x| \ge n \implies \mathrm{win}_n(x \cdot z) = x[:n] = p \in B_t(w)$. $\square$

### Lemma 4.2 (Four-Branch Collision Decomposition & Exact Mechanism of SL Failure)
*Let $u, v, p \in \Sigma_q^n$ with $p \in B_t(u) \cap B_t(v)$ (equivalently $d_{\mathrm{SL}}(u, p) \le t$ and $d_{\mathrm{SL}}(v, p) \le t$). Then EITHER:*
1. *$d_{\mathrm{SL}}(u, v) \le 2t$ (full-read ambiguous; occurs whenever either $(u, p)$ or $(v, p)$ achieves its $\le t$ bound via the row branch $\exists p' \preceq p$); OR*
2. *BOTH $(u, p)$ and $(v, p)$ strictly use the column branch: there exist strict prefixes $u[:i]$ and $v[:j]$ with $\max(0, n - t) \le i, j \le n - 1$ such that $d_L(u[:i], p) \le t$ and $d_L(v[:j], p) \le t$.*

**Proof.** Suppose $(u, p)$ satisfies the row branch: $\exists p' \preceq p$ with $d_L(u, p') \le t$. Set $x_u := p' \in E_t(u)$.
- If $(v, p)$ also satisfies the row branch ($\exists p'' \preceq p$ with $d_L(v, p'') \le t$), then $x_v := p'' \in E_t(v)$ and $x_u, x_v$ are both prefixes of $p$, hence prefix-compatible.
- If $(v, p)$ satisfies the column branch ($\exists v' \preceq v$ with $v = v' \cdot s$ and $d_L(v', p) \le t$), then $x_v := p \cdot s \in E_t(v)$ by Lemma 0.2, and $x_u = p' \preceq p \preceq p \cdot s = x_v$, again prefix-compatible.
In both cases Theorem 1 implies $d_{\mathrm{SL}}(u, v) \le 2t$. By symmetry the same holds if $(v, p)$ uses the row branch.
Hence if $d_{\mathrm{SL}}(u, v) \ge 2t + 1$, neither $(u, p)$ nor $(v, p)$ can use the row branch (which includes $i = n$ or $j = n$, since $p \preceq p$); therefore $\exists i, j \le n - 1$ with $d_L(u[:i], p) \le t$ and $d_L(v[:j], p) \le t$. Since $|p| = n$, $n - i = |p| - |u[:i]| \le d_L(u[:i], p) \le t$, so $i \ge n - t$, and likewise $j \ge n - t$. $\square$

*Correction to `slcodes.tex` §3 prose (`M6`):* Lemma 4.2 proves that **every** SL-unsound colliding pair (including `AACAC`/`ACGAA` $\to$ `AACGA`) collides exclusively via **two net-insertion truncations** ($x_u = p \cdot u[i:]$, $x_v = p \cdot v[j:]$, both strictly longer than $n$) pushing trailing symbols past the window boundary — NEVER by pulling context symbols in, and NOT via "different edit types".

### Theorem C (Tight $d_{\mathrm{SL}}$ Sufficiency: $d_{\mathrm{SL}} \ge 3t + 1$, Universally Tight at $3t$) — NEW!
*For ALL $q \ge 1$, $n \ge 1$, $t \ge 0$, and $u, v \in \Sigma_q^n$:*
$$d_{\mathrm{SL}}(u, v) \ge 3t + 1 \;\Longrightarrow\; B_t(u) \cap B_t(v) = \emptyset.$$
*Moreover, this threshold is **universally tight at $d_{\mathrm{SL}} = 3t$** for ALL $q \ge 3$, $t \ge 1$, and $n \ge 4t$, witnessed by*
$$u = \mathsf{A}^{n-3t}\mathsf{C}^t\mathsf{A}^t\mathsf{C}^t, \qquad v = \mathsf{A}^{n-4t}\mathsf{C}^t\mathsf{G}^t\mathsf{A}^{2t}, \qquad p = \mathsf{A}^{n-3t}\mathsf{C}^t\mathsf{G}^t\mathsf{A}^t \in B_t(u) \cap B_t(v),$$
*which satisfies $d_{\mathrm{SL}}(u, v) = 3t$ (exceeding the SL design threshold $2t + 1$ by a growing gap $t - 1$!). Moreover, for binary alphabets $q = 2$, $d_{\mathrm{SL}} = 3t$ is ALSO **universally tight for ALL $t \ge 1$ and ALL $n \ge 6t$**, witnessed by*
$$u = 0^{n-4t}1^t0^t1^t0^t, \qquad v = 0^{n-6t}1^t0^{3t}1^{2t}, \qquad p = 0^{n-6t}1^t0^{2t}1^t0^t1^t \in B_t(u) \cap B_t(v)$$
*(with $n = 6t$ exhaustively certified minimal at $t = 1$ and $t = 2$: zero binary colliding pairs have $d_{\mathrm{SL}} \ge 3t$ for $n \le 5$ at $t = 1$ or $n \le 11$ at $t = 2$).*

**Proof.**
1. **Sufficiency ($d_{\mathrm{SL}} \ge 3t + 1$):** Contrapositive. Suppose $p \in B_t(u) \cap B_t(v)$. By Lemma 4.2, either $d_{\mathrm{SL}}(u, v) \le 2t \le 3t$, or there exist $i, j \in [n - t, n - 1]$ with $d_L(u[:i], p) \le t$ and $d_L(v[:j], p) \le t$. In the latter case, by the triangle inequality on the true metric $d_L$:
   $$d_{\mathrm{SL}}(u, v) \;\le\; d_L(u[:i], v) \;\le\; d_L(u[:i], p) + d_L(p, v[:j]) + d_L(v[:j], v) \;\le\; t + t + (n - j) \;\le\; 3t.$$
   *(Note: $d_L(v[:j], v) \le n - j \le t$ by appending the $n - j$ trailing symbols of $v$.)*
2. **Tightness for ALL $q \ge 3, t \ge 1, n \ge 4t$:**
   - *Collision:* Inserting $\mathsf{G}^t$ into $u$ after $\mathsf{A}^{n-3t}\mathsf{C}^t$ ($t$ edits) gives $x_u = p \cdot \mathsf{C}^t$ ($\mathrm{win}_n(x_u) = p \in B_t(u)$). Inserting $\mathsf{A}^t$ into $v$ at the front ($t$ edits) gives $x_v = p \cdot \mathsf{A}^t$ ($\mathrm{win}_n(x_v) = p \in B_t(v)$). Hence $p \in B_t(u) \cap B_t(v)$, which by part (1) also forces $d_{\mathrm{SL}}(u, v) \le 3t$.
   - *Lower bound $d_{\mathrm{SL}}(u, v) \ge 3t$:* By Lemma 0.4 (left-cancellation of $\mathsf{A}^{n-4t}$), it suffices to prove $d_{\mathrm{SL}}(\tilde{u}, \tilde{v}) \ge 3t$ for $\tilde{u} = \mathsf{A}^t\mathsf{C}^t\mathsf{A}^t\mathsf{C}^t$ and $\tilde{v} = \mathsf{C}^t\mathsf{G}^t\mathsf{A}^{2t}$.
     - **Subclaim (a): $d_L(\tilde{u}, v') \ge 3t$ for every prefix $v' \preceq \tilde{v}$.**
       Fix an optimal alignment of $(\tilde{u}, v')$; let $m_A, m_C$ be the counts of matched $\mathsf{A}$s and $\mathsf{C}$s (note $\tilde{u}$ contains zero $\mathsf{G}$s, so $m_G = 0$).
       - *If $m_A = 0$:* Since $v'$ contains at most $t$ copies of $\mathsf{C}$, total matches $m = m_C \le t$, leaving at least $|\tilde{u}| - m \ge 4t - t = 3t$ unmatched symbols of $\tilde{u}$ (each deleted or substituted, cost $1$), so $\text{cost} \ge 3t$.
       - *If $m_C = 0$ and $m_A \ge 1$:* Let $(i_1, j_1)$ be the first matched $\mathsf{A}$. Because every $\mathsf{A}$ in $\tilde{v}$ follows $\mathsf{C}^t \mathsf{G}^t$, $j_1 \ge 2t + 1$, and because $\tilde{u}$ ends with $\mathsf{C}^t$, $i_1 \le 3t$. Before $(i_1, j_1)$ there are no matches and $|v'[:j_1-1]| = j_1 - 1 \ge 2t$, giving prefix cost $\ge 2t$. After $(i_1, j_1)$, $\tilde{u}[i_1:]$ contains the entire trailing $\mathsf{C}^t$ while $v'[j_1:]$ consists solely of $\mathsf{A}$s (no $\mathsf{C}$s), giving suffix cost $\ge t$. Total cost $\ge 2t + t = 3t$.
       - *If $m_A \ge 1$ and $m_C \ge 1$:* In $\tilde{v}$, every $\mathsf{C}$ precedes every $\mathsf{A}$, so the last matched $\mathsf{C}$ $(i_C, j_C)$ strictly precedes the first matched $\mathsf{A}$ $(i_A, j_A)$. Thus $t+1 \le i_C \le 2t$, $2t+1 \le i_A \le 3t$, $1 \le j_C \le t$, and $2t+1 \le j_A \le |v'|$. Split into three edge-disjoint subpaths:
         1. Before $(i_C, j_C)$: $\tilde{u}[:i_C-1]$ contains $\mathsf{A}^t$, while $v'[:j_C-1] = \mathsf{C}^{j_C-1}$ has no $\mathsf{A}$s $\implies$ cost $\ge t$.
         2. Between $(i_C, j_C)$ and $(i_A, j_A)$: $v'[j_C:j_A-1]$ contains $\mathsf{G}^t$, while $\tilde{u}[i_C:i_A-1]$ has no $\mathsf{G}$s $\implies$ cost $\ge t$.
         3. After $(i_A, j_A)$: $\tilde{u}[i_A:]$ contains $\mathsf{C}^t$, while $v'[j_A:]$ has only $\mathsf{A}$s $\implies$ cost $\ge t$.
         Total cost $\ge t + t + t = 3t$.
     - **Subclaim (b): $d_L(u', \tilde{v}) \ge 3t$ for every prefix $u' \preceq \tilde{u}$.**
       Fix an optimal alignment of $(u', \tilde{v})$ with match counts $m_A, m_C$ ($m_G = 0$).
       - *If $m_A = 0$:* Total matches $m = m_C \le t$, leaving $\ge |\tilde{v}| - m \ge 4t - t = 3t$ unmatched symbols of $\tilde{v}$, so $\text{cost} \ge 3t$.
       - *If $m_C = 0$ and $m_A \ge 1$:* If all matched $\mathsf{A}$s lie in a single $\mathsf{A}^t$-block of $u'$, then $m = m_A \le t$, leaving $\ge 4t - t = 3t$ unmatched symbols of $\tilde{v}$ (cost $\ge 3t$). Otherwise matched $\mathsf{A}$s occur in both $\mathsf{A}^t$-blocks of $u'$: let $(i_1, j_1)$ be the first matched $\mathsf{A}$ (in the first $\mathsf{A}^t$-block, so $j_1 \ge 2t + 1$) and $(i_2, j_2)$ the first matched $\mathsf{A}$ in the second $\mathsf{A}^t$-block. Before $(i_1, j_1)$, zero matches and $|\tilde{v}[:j_1-1]| \ge 2t$ give cost $\ge 2t$; between $(i_1, j_1)$ and $(i_2, j_2)$, $u'[i_1:i_2-1]$ contains the entire middle $\mathsf{C}^t$ while $\tilde{v}[j_1:j_2-1]$ consists solely of $\mathsf{A}$s, giving cost $\ge t$. Total cost $\ge 3t$.
       - *If $m_A \ge 1$ and $m_C \ge 1$:* Let $(i_C, j_C)$ be the last matched $\mathsf{C}$ ($t+1 \le i_C \le 2t$, $1 \le j_C \le t$). Since every matched $\mathsf{A}$ in $\tilde{v}$ follows $j_C$ and hence must follow $i_C$ in $u'$, all matched $\mathsf{A}$s lie inside the second $\mathsf{A}^t$-block of $u'$, so $m_A \le t$. Split at $(i_C, j_C)$:
         1. Before $(i_C, j_C)$: $u'[:i_C-1]$ contains $\mathsf{A}^t$ while $\tilde{v}[:j_C-1] = \mathsf{C}^{j_C-1}$ has no $\mathsf{A}$s $\implies$ cost $\ge t$.
         2. After $(i_C, j_C)$: $\tilde{v}[j_C:]$ contains all $t$ copies of $\mathsf{G}$ (none matched) plus all $2t$ copies of $\mathsf{A}$ (at most $m_A \le t$ matched), hence at least $t + (2t - t) = 2t$ unmatched symbols of $\tilde{v}$, each costing $1$ (insertion or substitution) $\implies$ cost $\ge 2t$.
         Total cost $\ge t + 2t = 3t$.
   Combining (a) and (b) yields $d_{\mathrm{SL}}(\tilde{u}, \tilde{v}) \ge 3t$, hence $d_{\mathrm{SL}}(u, v) = 3t$.
3. **Tightness for binary $q = 2$ and ALL $t \ge 1, n \ge 6t$:**
   - *Collision:* Inserting $1^t$ into $u = 0^{n-4t}1^t0^t1^t0^t$ immediately after $0^{n-6t}$ ($t$ edits) gives $x_u = 0^{n-6t}1^t0^{2t}1^t0^t1^t0^t = p \cdot 0^t$ ($\mathrm{win}_n(x_u) = p \in B_t(u)$). Inserting $1^t$ into $v = 0^{n-6t}1^t0^{3t}1^{2t}$ immediately after $0^{n-6t}1^t0^{2t}$ ($t$ edits) gives $x_v = 0^{n-6t}1^t0^{2t}1^t0^t1^{2t} = p \cdot 1^t$ ($\mathrm{win}_n(x_v) = p \cdot 1^t[:n] = p \in B_t(v)$). Thus $p \in B_t(u) \cap B_t(v)$, forcing $d_{\mathrm{SL}}(u, v) \le 3t$ by part (1).
   - *Lower bound $d_{\mathrm{SL}}(u, v) \ge 3t$:* Left-cancelling $0^{n-6t}$ via Lemma 0.4 reduces to proving $d_{\mathrm{SL}}(\tilde{u}, \tilde{v}) \ge 3t$ for $\tilde{u} = 0^{2t}1^t0^t1^t0^t$ and $\tilde{v} = 1^t0^{3t}1^{2t}$ ($|\tilde{u}| = |\tilde{v}| = 6t$). Observe the **key substring property of $\tilde{u}$**: the three $0$-runs of $\tilde{u}$ have lengths $2t, t, t$ and are separated by full $1^t$-runs of length $t$, so any contiguous substring $w$ of $\tilde{u}$ with $\#_0(w) = z$ and $\#_1(w) = o$ having $z \ge 2t + 1$ must touch at least two $0$-runs and hence contain an entire $1^t$-run ($o \ge t$). Contrapositively, $o < t \implies z \le 2t \implies 3t - z \ge t$, so **every contiguous substring $w$ of $\tilde{u}$ satisfies $d_L(w, 0^{3t}) \ge \max(o, 3t - z) \ge t$**.
     - *Column branch ($d_L(\tilde{u}[:i], \tilde{v}) \ge 3t$ for $0 \le i \le 6t$):* Split an optimal alignment of $(\tilde{u}[:i], 1^t 0^{3t} 1^{2t})$ at columns $t$ and $4t$ into $(w_1, 1^t)$, $(w_2, 0^{3t})$, $(w_3, 1^{2t})$ with `0`-counts $z_1, z_2, z_3$ and `1`-counts $o_1, o_2, o_3$ ($\tilde{u}[:i] = w_1 w_2 w_3$). Then $e_1 \ge \max(z_1, t - o_1)$, $e_2 \ge \max(o_2, 3t - z_2) \ge t$, and $e_3 \ge \max(z_3, 2t - o_3)$:
       - If $o_1 \ge 1$, the prefix $w_1$ contains the entire leading $0^{2t}$ ($z_1 \ge 2t$), so $e_1 + e_2 \ge 2t + t = 3t$.
       - If $o_1 = 0$ and $o_3 \le t$, then $e_1 \ge t$, $e_2 \ge t$, and $e_3 \ge 2t - o_3 \ge t$, giving $e_1 + e_2 + e_3 \ge 3t$.
       - If $o_1 = 0$ and $o_3 \ge t + 1$, then $w_3$ touches both $1^t$-runs of $\tilde{u}$ and hence contains the entire middle $0^t$-run between them ($z_3 \ge t$), giving $e_1 + e_2 + e_3 \ge t + t + t = 3t$.
     - *Row branch ($d_L(\tilde{u}, \tilde{v}[:j]) \ge 3t$ for $0 \le j \le 6t$):*
       - If $j \le 3t$, $|\tilde{u}| - j = 6t - j \ge 3t$.
       - If $3t + 1 \le j \le 4t$ ($\tilde{v}[:j] = 1^t 0^{j-t}$), split at column $t$ into $(w_1, 1^t)$ and $(w_2, 0^{j-t})$ ($\tilde{u} = w_1 w_2$, $o_1 + o_2 = 2t$): $e_1 \ge \max(z_1, t - o_1)$ and $e_2 \ge o_2$. If $o_1 = 0$, $e_1 + e_2 \ge t + 2t = 3t$; if $1 \le o_1 \le t$, $z_1 \ge 2t$ and $o_2 = 2t - o_1 \ge t$, giving $e_1 + e_2 \ge 2t + t = 3t$; if $o_1 \ge t + 1$, $w_1$ touches both $1^t$-runs of $\tilde{u}$ and thus contains $0^{2t}$ and the middle $0^t$ ($z_1 \ge 3t$), giving $e_1 \ge 3t$.
       - If $4t + 1 \le j \le 6t$ ($\tilde{v}[:j] = 1^t 0^{3t} 1^{j-4t}$), split at columns $t$ and $4t$ into $(w_1, 1^t)$, $(w_2, 0^{3t})$, $(w_3, 1^{j-4t})$ ($\tilde{u} = w_1 w_2 w_3$): $e_1 \ge \max(z_1, t - o_1)$, $e_2 \ge \max(o_2, 3t - z_2) \ge t$, and $e_3 \ge z_3$. If $o_1 \ge 1$, $z_1 \ge 2t \implies e_1 + e_2 \ge 3t$; if $o_1 = 0$ and $o_2 = 2t$, $e_1 + e_2 \ge t + 2t = 3t$; if $o_1 = 0$ and $o_2 < 2t$, the suffix $w_3$ of $\tilde{u}$ begins before position $5t$ and therefore contains the entire trailing $0^t$-run ($z_3 \ge t$), giving $e_1 + e_2 + e_3 \ge t + t + t = 3t$. $\square$

*Practical impact:* Theorem C gives an immediate drop-in fix for deployed SL software such as `DNABarcodes`: raising its minimum SL distance parameter from $2t + 1$ to $3t + 1$ guarantees zero-error fixed-window decodability for all $(q, n, t)$, and strictly admits more safe pairs than $d_L \ge 4t + 1$ (e.g., at $q=4, n=5, t=1$: 83,490 vs. 66,954; at $q=2, n=10, t=2$: 1,998 vs. 211).

### Theorem D (Sharp $O(n^2)$ DP-Box Sufficient Criterion Dominating Both Theorem B and Theorem C) — NEW!
Define from the standard Wagner–Fischer DP table $D[i, j] = d_L(u[:i], v[:j])$ the **DP-box distance**:
$$d_{\mathrm{box}, t}(u, v) \;:=\; \min\!\Bigl(d_{\mathrm{SL}}(u, v),\; \min_{\max(0, n-t) \le i, j \le n} D[i, j]\Bigr).$$
*For ALL $q \ge 1$, $n \ge 1$, $t \ge 0$, and $u, v \in \Sigma_q^n$:*
1. **Sufficiency:** $d_{\mathrm{box}, t}(u, v) \ge 2t + 1 \;\Longrightarrow\; B_t(u) \cap B_t(v) = \emptyset$.
2. **Simultaneous Dominance:** Both $d_L(u, v) \ge 4t + 1$ and $d_{\mathrm{SL}}(u, v) \ge 3t + 1$ imply $d_{\mathrm{box}, t}(u, v) \ge 2t + 1$.

**Proof.**
1. If $p \in B_t(u) \cap B_t(v)$, Lemma 4.2 yields either $d_{\mathrm{SL}}(u, v) \le 2t$ or $i, j \in [\max(0, n-t), n-1]$ with $D[i, j] = d_L(u[:i], v[:j]) \le d_L(u[:i], p) + d_L(p, v[:j]) \le 2t$. In both cases $d_{\mathrm{box}, t}(u, v) \le 2t$.
2. For any $i, j \in [\max(0, n-t), n]$:
   - $d_L(u, v) \le D[i, j] + (n - i) + (n - j) \le D[i, j] + 2t$, so $d_L(u, v) \ge 4t + 1 \implies D[i, j] \ge 2t + 1$ (and $d_{\mathrm{SL}}(u, v) \ge 2t + 1$ by Theorem B + Theorem A), hence $d_{\mathrm{box}, t}(u, v) \ge 2t + 1$.
   - $d_{\mathrm{SL}}(u, v) \le d_L(u[:i], v) \le D[i, j] + (n - j) \le D[i, j] + t$, so $d_{\mathrm{SL}}(u, v) \ge 3t + 1 \implies D[i, j] \ge 2t + 1$ (and $d_{\mathrm{SL}}(u, v) \ge 3t + 1 \ge 2t + 1$), hence $d_{\mathrm{box}, t}(u, v) \ge 2t + 1$. $\square$

### Theorem E (Exact $O(n t^3)$ Alphabet-Independent Window-Collision DP & Additive-vs-Minimax Split) — NEW!
Define the **exact minimax window radius** and **additive window sum** on $\Sigma_q^n$:
$$\mu_{\mathrm{win}}(u, v) \;:=\; \min_{p \in \Sigma_q^n} \max\bigl(d_{\mathrm{SL}}(u, p),\, d_{\mathrm{SL}}(v, p)\bigr), \qquad \delta_{\mathrm{win}}(u, v) \;:=\; \min_{p \in \Sigma_q^n} \bigl(d_{\mathrm{SL}}(u, p) + d_{\mathrm{SL}}(v, p)\bigr).$$
1. **Exact characterization (`PROVED`):** For all $q, n, t$, $B_t(u) \cap B_t(v) = \emptyset \iff \mu_{\mathrm{win}}(u, v) \ge t + 1$.
2. **Exact $O(n t^3)$ decision & witness algorithm (`PROVED` + `VERIFIED` with 0 errors across all 27 regimes and extended $t=2$):** Deciding $B_t(u) \cap B_t(v) \ne \emptyset$ (and reconstructing a colliding window $p \in B_t(u) \cap B_t(v)$ when nonempty) reduces to a banded 3-way alignment DP over $(\ell, a, b, c_u) \mapsto \min c_v$, where $\ell \in \{0, \dots, n\}$ is the length of $p[:\ell]$, $a, b \in [\max(0, \ell - t), \min(n, \ell + t)]$ are the consumed prefixes of $u, v$, $c_u, c_v \in \{0, \dots, t\}$ are the edit costs on $u, v$, and once $a = n$ (resp. $b = n$) further symbols of $p$ are emitted at zero cost to $u$ (resp. $v$).
   *Proof of correctness:* Any pair of optimal alignments realizing $d_{\mathrm{SL}}(u, p) \le t$ and $d_{\mathrm{SL}}(v, p) \le t$ aligns each emitted symbol $p_\ell$ ($1 \le \ell \le n$) against either a match/substitution/insertion from $u$ (or free context once all $n$ symbols of $u$ have been consumed, corresponding to the row branch $p[:\ell_1] \preceq p$) and simultaneously from $v$, while unmatched symbols of $u[:i], v[:j]$ are intra-layer deletions. In every emission column, any choice of $p_\ell \notin \{u_a, v_b\}$ when at least one side aligns a symbol is weakly dominated in $(c_u, c_v)$ by choosing $p_\ell \in \{u_a, v_b\}$ (or arbitrary symbol $0$ when both sides insert or are in free context). Every reachable state with $c_u, c_v \le t$ maintains $|a - \ell| \le c_u \le t$ (since once $a = n$ at $\ell_1 \ge n - t$, $n \le \ell + t$ continues to hold for all $\ell \in [\ell_1, n]$) and $|b - \ell| \le t$. Thus there are at most $(n+1)(2t+1)^2(t+1)$ states with $O(1)$ transitions each, giving total time **$O(n t^3)$ independent of alphabet size $q$** (avoiding the $\Theta((qn)^t)$ blowup of explicit read-ball enumeration). $\square$
3. **Additive $\delta_{\mathrm{win}}$ splits strictly at $t \ge 2$ (`PROVED` + `VERIFIED`):**
   - For ALL $q, n, t$: $\delta_{\mathrm{win}}(u, v) \ge 2t + 1 \implies B_t(u) \cap B_t(v) = \emptyset$ (since $p \in B_t(u) \cap B_t(v) \implies d_{\mathrm{SL}}(u, p) + d_{\mathrm{SL}}(v, p) \le 2t$).
   - At $t = 1$: $\delta_{\mathrm{win}}(u, v) \ge 3 \iff B_1(u) \cap B_1(v) = \emptyset$ (**EXACT!** Proof: if $d_{\mathrm{SL}}(u, p) + d_{\mathrm{SL}}(v, p) \le 2$, either both terms are $\le 1$, giving $p \in B_1(u) \cap B_1(v)$, or one term is $0$, say $p = u$, giving $d_{\mathrm{SL}}(v, u) \le 2 \implies B_1(u) \cap B_1(v) \ne \emptyset$ by Theorem A.)
   - At $t \ge 2$: **STRICTLY STRONGER than exact ball-disjointness!** Witness at $q = 3, n = 6, t = 2$:
     $$u = \mathsf{AAACAC}, \qquad v = \mathsf{CGAGGG}, \qquad p = \mathsf{AAACGA}.$$
     Here $d_{\mathrm{SL}}(u, p) = 1$ (insert $\mathsf{G}$ after $\mathsf{AAAC}$), $d_{\mathrm{SL}}(v, p) = 3$ (insert $\mathsf{AAA}$ at front of $v$), so $\delta_{\mathrm{win}}(u, v) \le 1 + 3 = 4 = 2t$, yet exhaustive enumeration confirms $B_2(u) \cap B_2(v) = \emptyset$ (42 such pairs at $q=3, n=6, t=2$; 10 pairs at $q=2, n=9, t=2$ e.g. `000101010`/`111000011` $\to$ `111000101`; 168 pairs at $q=2, n=10, t=2$).

---

## 5. Complete Criterion Hierarchy & Quantitative Comparison (from `result_channel_theorems.json`)

For all $q \ge 1, n \ge 1, t \ge 0$ and $u, v \in \Sigma_q^n$:
$$\begin{aligned}
\bigl[\; d_L(u, v) \ge 4t+1 \;\text{ (Thm B, tight at } 4t\text{)} \;\bigr] &\;\Longrightarrow\; \bigl[\; d_{\mathrm{box}, t}(u, v) \ge 2t+1 \;\text{ (Thm D, } O(n^2)\text{)} \;\bigr] \\
\bigl[\; d_{\mathrm{SL}}(u, v) \ge 3t+1 \;\text{ (Thm C, tight at } 3t\text{)} \;\bigr] &\;\Longrightarrow\; \bigl[\; d_{\mathrm{box}, t}(u, v) \ge 2t+1 \;\bigr] \\
d_{\mathrm{box}, t}(u, v) \ge 2t+1 &\;\Longrightarrow\; \bigl[\; B_t(u) \cap B_t(v) = \emptyset \iff \mu_{\mathrm{win}}(u, v) \ge t+1 \iff \text{DP}(u,v,t)=\text{False} \;\text{ (Thm E, } O(nt^3)\text{)} \;\bigr] \\
\delta_{\mathrm{win}}(u, v) \ge 2t+1 &\;\Longrightarrow\; B_t(u) \cap B_t(v) = \emptyset \quad (\text{exact at } t=1,\text{ strict at } t \ge 2) \\
B_t(u) \cap B_t(v) = \emptyset &\;\Longrightarrow\; \bigl[\; F_t(u) \cap F_t(v) = \emptyset \iff d_{\mathrm{SL}}(u, v) \ge 2t+1 \;\text{ (Thm 1 \& Thm A)} \;\bigr]
\end{aligned}$$

### Verified Pair-Count Separation Across Criteria (0 Violations Everywhere)

| Regime $(q, n, t)$ | Total pairs | $d_L \ge 4t+1$ (Thm B) | $d_{\mathrm{SL}} \ge 3t+1$ (Thm C) | $d_{\mathrm{box},t} \ge 2t+1$ (Thm D) | **Exact $B_t$ disjoint** (Thm E) | $d_{\mathrm{SL}} \ge 2t+1$ (Full-read, Thm 1) | Unsound window pairs |
|---|---:|---:|---:|---:|---:|---:|---:|
| $(2, 6, 1)$ | 2,016 | 75 | 114 | 495 | **603** | 607 | 4 |
| $(2, 8, 1)$ | 32,640 | 5,333 | 5,986 | 17,761 | **18,909** | 19,157 | 248 |
| $(2, 9, 2)$ | 130,816 | 9 | 219 | 3,982 | **8,565** | 8,621 | 56 |
| $(2, 10, 2)$ | 523,776 | 211 | 1,998 | 34,598 | **58,190** | 59,428 | 1,238 |
| $(3, 4, 1)$ | 3,240 | 0 | 45 | 426 | **705** | 726 | 21 |
| $(3, 6, 1)$ | 265,356 | 47,865 | 53,973 | 164,757 | **178,335** | 181,854 | 3,519 |
| $(3, 6, 2)$ | 265,356 | 0 | 0 | 0 | **5,001** | 5,334 | 333 |
| $(4, 4, 1)$ | 32,640 | 0 | 906 | 8,286 | **12,222** | 12,618 | 396 |
| $(4, 5, 1)$ | 523,776 | 66,954 | 83,490 | 307,542 | **348,522** | 356,238 | 7,716 |

---

## 6. Epistemic Summary for `CLAIMS.md` & `slcodes.tex`

| Claim | New Status | Scope | Evidence |
|---|---|---|---|
| **Theorem 1** (Full-read unambiguous $\iff d_{\mathrm{SL}} \ge 2t+1$) | `PROVED` + `VERIFIED` | All $q \ge 1, t \ge 0$, equal & unequal lengths | This doc §1 + `verify_channel_theorems.py` (0 viol / 870k+ equal & 10.5k unequal pairs) |
| **Corollary 1.1** (BB min-SL decoder zero-error on full reads) | `PROVED` + `VERIFIED` | All $q, n, t$, any finite suffix $z_{\mathrm{fin}}$ | This doc §1 + `result_channel_theorems.json` (0 viol / 195,446 checks) |
| **Lemma 2.1** (Window decodability $\implies$ full-read decodability) | `PROVED` + `VERIFIED` | All $q, n, t$ | This doc §2 + `result_channel_theorems.json` (0 viol) |
| **Theorem A** ($B_t(u) \cap B_t(v) = \emptyset \implies d_{\mathrm{SL}} \ge 2t+1$; resolves Conj. 1) | `PROVED` + `VERIFIED` | All $q, n, t$ (strictly one-way $\implies$) | This doc §2 + `result_channel_theorems.json` (0 viol) |
| **Theorem B** ($d_L \ge 4t+1 \implies B_t(u) \cap B_t(v) = \emptyset$, tight at $\min(n, 4t)$) | `PROVED` + `VERIFIED` | All $q, n, t$ (tight $q \ge 2, t \ge 1, n \ge 1$); replaces erroneous $2t+3$ | This doc §3 + `result_channel_theorems.json` (0 viol + witnesses $t=1..5$) |
| **Prop. 3.2** ($A_{\mathrm{CF}}(q, 4t+1, t) = q$; $A_{\mathrm{CF}}(q, 5, 1 \mid h \le 2) = 1$ if $q=2$, $q$ if $q \ge 3$) | `PROVED` + `VERIFIED` | All $q, t$ (unconstrained); all $q$ at $n=5, t=1, h \le 2$ | This doc §3 + `result_channel_theorems.json` |
| **Theorem 4.1** ($B_t(w) = \{p \in \Sigma_q^n : d_{\mathrm{SL}}(w, p) \le t\}$) | `PROVED` + `VERIFIED` | All $q, n, t$ | This doc §4 + `result_channel_theorems.json` (0 viol) |
| **Theorem C** ($d_{\mathrm{SL}} \ge 3t+1 \implies B_t(u) \cap B_t(v) = \emptyset$, tight at $3t$ for $q \ge 3, n \ge 4t$ and $q = 2, n \ge 6t$) | `PROVED` + `VERIFIED` | All $q, n, t$ (tightness proved for ALL $q \ge 3, n \ge 4t$ AND ALL $q = 2, n \ge 6t$) | This doc §4 + `lean_proofs/ChannelCriteria.lean` + `result_channel_theorems.json` (0 viol) |
| **Theorem D** (DP-box $d_{\mathrm{box},t} \ge 2t+1$ suffices and dominates both $4t+1$ and $3t+1$) | `PROVED` + `VERIFIED` | All $q, n, t$ | This doc §4 + `result_channel_theorems.json` (0 viol) |
| **Theorem E** (Exact $O(n t^3)$ 3-way DP for $B_t(u) \cap B_t(v) \ne \emptyset$; $\delta_{\mathrm{win}}$ splits at $t \ge 2$) | `PROVED` + `VERIFIED` | All $q, n, t$ ($\delta_{\mathrm{win}}$ split witnessed at $t=2$) | This doc §4 + `result_channel_theorems.json` (0 DP errors + $t=2$ split witnesses) |
