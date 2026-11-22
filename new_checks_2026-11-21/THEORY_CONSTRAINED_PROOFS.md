# Constrained Indel Capacity (§4) & LP Dominance (§5): Audit, Bug Fixes, and Sharp Theorems

**Owner:** `@theory-constrained`  
**Backing code & JSON checkpoint:**
- [`verify_constrained_bounds.py`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/verify_constrained_bounds.py) (pure Python 3.12 stdlib only, import-safe)
- [`result_constrained_bounds.json`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/result_constrained_bounds.json)

> **Epistemic caveat:** All pen-and-paper proofs below have been audited line-by-line and exhaustively corroborated on finite regimes by `verify_constrained_bounds.py` (all assertions passing with exit code 0), but still require independent human mathematician referee review prior to publication.

---

## 0. Executive Summary & Epistemic Status

| Claim / Fix | Status | Regime | Evidence |
|---|---|---|---|
| Lemmas 1–3 (`lem:ballsize`, `lem:runcount`, `lem:merge`) & $|S_q(n,h)|$ recurrence | `PROVED` + `VERIFIED` | L1: $q=2,n\le 10$; $q=3,4,n\le 7$. L2–3 & rec: $q=2,n\le 10$; $q=3,n\le 7$; $q=4,n\le 8$; $h\le 3$ | Replaces missing `verify.py`; `result_constrained_bounds.json` |
| **Bug in `cor:theta` (`slcodes.tex` L417–427):** $\lambda_{q,2h} > \lambda_{q,h}$ strictly $\implies$ old Thm 2 / Thm 3 diverges exponentially as $\Theta((\lambda_{q,2h}/\lambda_{q,h})^n)$ | `PROVED` + `VERIFIED` | All $q \ge 2, h \ge 1$; exact tables $q \in \{2,3,4\}, h \in \{1,2,3\}, n = 5..30$ | Prop. 1.1; `result_constrained_bounds.json` |
| **Edge-case bug in `cor:theta` at $(q, h) = (2, 1)$:** $|S_2(n,1)| = 2$ and $\max|C| = 1 \neq \Theta(2/n)$ | `PROVED` + `VERIFIED` | All $n \ge 1$; checked $n = 1..12$ | Remark 1.2; `result_constrained_bounds.json` |
| **Theorem 2A (Elementary Non-Asymptotic Safe-Deletion Bound, $h \ge 2$):** $r_{\mathrm{safe}}(x) \ge \lceil n/(h+2) \rceil$ (tight), hence $|C| \le \nu^*(S_q(n,h)) \le |S_q(n-1,h)| / \lceil n/(h+2) \rceil$ | `PROVED` + `VERIFIED` | All $q \ge 2, h \ge 2, n \ge 1$; exhaustive $q=2,n\le 12$; $q=3,n\le 7$; $q=4,n\le 8$; witnesses $h\le 4$ | §2.1; `result_constrained_bounds.json` |
| **Lemma 2.2 (Exact Binomial Law, $h = 1$):** $r_{\mathrm{safe}}(x) - 2 \sim \mathrm{Bin}(n-2, \frac{q-2}{q-1})$ under uniform $S_q(n, 1)$ | `PROVED` + `VERIFIED` | All $q \ge 2, n \ge 2$; exhaustive $q=2,n\le 10$; $q=3,4,n\le 8$ | §2.2; `result_constrained_bounds.json` |
| **Lemma 2.3 (Exact Constrained Insertion-Ball & Merged-Vertex Degree):** $|I_1(y)\cap S_q(n,h)| = (q-1)n + 1 - m_h(y)$ on $S_q(n-1,h)$ and $(q-1)(2h-\ell+1)$ on merged vertices | `PROVED` + `VERIFIED` | All $q \ge 2, h \ge 1, n \ge 2$; exhaustive $q=2,n\le 10$; $q=3,4,n\le 7$; $h\le 3$ | §2.3; `result_constrained_bounds.json` |
| **Theorem 2B (Sharp Asymptotic Bound, Certified Non-Asymptotic Cramér Bound & Exact LP Limit):** For all $(q,h)\neq(2,1)$, $\lim_{n\to\infty} \frac{n\,\nu^*(S_q(n,h))}{|S_q(n,h)|} = C^*_{q,h} = \frac{1}{q-1-p_h}$, fixing `cor:theta` and proving merging deletions give zero asymptotic constant gain | `PROVED` + `VERIFIED` | All $(q,h)\neq(2,1)$; exact TM checks $n\le 11$, exact LP comparisons (33 cases up to $q=4,h=2,n=6$ & $q=2,h=2,n=11$) | §2.4–§2.5; `result_constrained_bounds.json` |
| **Lemma 3.1 & Theorem 3.2 (General-$t$ Run-Merge & $O(|S_q(n,h)|/n^t)$ Packing Bound):** $D_t(S_q(n,h)) \subseteq S_q(n-t,(t+1)h)$ (tight at $(a^h b)^t a^h$); $|C| = O_{q,h,t}(|S_q(n,h)|/n^t)$ for all $(q,h)\neq(2,1)$ and fixed $t \ge 1$ | `PROVED` + `VERIFIED` | All $(q,h)\neq(2,1), t\ge 1$; exhaustive $t=2,3$ up to $n=9$ ($q=2$), $n=6$ ($q=3$); witnesses $t\le 5$ | §3.1–§3.2; `result_constrained_bounds.json` |
| **Proposition 3.3 (GC Composition-Shift & Combined Constraints):** $D_t(S_4(n,h,[g_{\min},g_{\max}])) \subseteq S_4(n-t,(t+1)h,[g_{\min}-t,g_{\max}])$, non-asymptotic safe-deletion bound, and preservation of $C^*_{4,h}$ for balanced GC windows | `PROVED` + `VERIFIED` | All $h, t, [g_{\min},g_{\max}]$; exhaustive $q=4, n=6, h=2, t\in\{1,2\}$ | §3.3; `result_constrained_bounds.json` |
| **Audit & Fix of `prop:lp` (`slcodes.tex` L432–464):** Fixes inverted "sub-sum" proof, clarifies $c_x \le 1$ / typicality-split dual feasibility, generalizes to arbitrary $t \ge 1$ | `PROVED` | All $q, n, t, S$ | §4 |

---

## 1. Audit of `slcodes.tex` §4: Lemmas 1–3, Recurrence, and the Bug in Corollary 1 (`cor:theta`)

### 1.1 Verification of Lemmas 1–3 and Ambient Recurrence

Lemmas 1–3 (`lem:ballsize`, `lem:runcount`, `lem:merge` in `slcodes.tex` L339–374) are **mathematically valid**, and their missing `verify.py` checkpoint is now replaced by `verify_constrained_bounds.py` (`result_constrained_bounds.json["lemmas_1_to_3_and_recurrence"]`):
- **Lemma 1 ($|D_1(x)| = r(x)$):** Verified exhaustively with 0 failures for $q=2$ ($n \le 10$), $q=3$ ($n \le 7$), and $q=4$ ($n \le 7$; $21,844$ strings across $n=1..7$).
- **Lemma 2 ($r(x) \ge \lceil n/h \rceil$) & Lemma 3 ($D_1(S_q(n,h)) \subseteq S_q(n-1, 2h)$, tight at $a^h b a^h$):** Verified exhaustively with 0 failures for $q=2$ ($n \le 10$), $q=3$ ($n \le 7$), and $q=4$ ($n \le 8$), $h \in \{1, 2, 3\}$, confirming exact attainment of max run $2h$ whenever $n \ge 2h + 1$.

**Recurrence wording audit (`slcodes.tex` L392–396):**  
The draft writes "$|S_q(n,h)| = q \cdot f(n)$ where $f(n) = (q-1)\sum_{j=1}^h f(n-j)$ with $f(0) = 1/(q-1)$ interpreted suitably."
- **Check:** This IS arithmetically exact when $f(m) = 0$ for all $m < 0$ and $f(0) = \frac{1}{q-1}$ (verified identically against brute-force enumeration and the transfer matrix in `count_S_q_n_h_via_f_recurrence`). Indeed, decomposing $x \in S_q(n, h)$ by its final run length $j \in \{1, \dots, h\}$ yields
  $$|S_q(n, h)| = (q - 1)\sum_{j=1}^{\min(h, n-1)} |S_q(n - j, h)| + q \cdot \mathbf{1}_{1 \le n \le h},$$
  and dividing by $q$ makes the boundary term $\mathbf{1}_{1 \le n \le h} = (q-1) \cdot f(0)$ for $j = n$.
- **Recommended cleaner wording for `slcodes.tex`:** Avoid the opaque phrase "$f(0) = 1/(q-1)$ interpreted suitably" by writing the integer transfer-matrix recursion directly: let $v_n = (v_{n,1}, \dots, v_{n,h})^\top$ count strings in $S_q(n, h)$ ending in a run of length $r \in \{1, \dots, h\}$. Then $v_1 = (q, 0, \dots, 0)^\top$, $v_{n+1} = M_{q,h} v_n$, and $|S_q(n, h)| = \mathbf{1}^\top v_n$, where $M_{q,h} \in \mathbb{Z}_{\ge 0}^{h \times h}$ has first row $(q-1, \dots, q-1)$, subdiagonal ones $(M_{q,h})_{r+1, r} = 1$ ($1 \le r \le h-1$), and zeros elsewhere. Equivalently, $|S_q(n, h)| = q^n$ for $1 \le n \le h$ and $|S_q(n, h)| = (q-1)\sum_{j=1}^h |S_q(n-j, h)|$ for all $n > h$.

Notice also a useful structural property of $M_{q,h}$:
- **Primitivity of $M_{q,h}$:** For every $q \ge 2$ and $h \ge 1$, $M_{q,h}^h > 0$ entrywise (from any state $i$, one step reaches state $1$ with weight $q-1 \ge 1$, waiting $h - j \ge 0$ steps at state $1$ via the self-loop $1 \to 1$, then stepping $1 \to 2 \to \dots \to j$ in $j - 1$ steps takes $h$ steps total). Thus $M_{q,h}$ is **primitive** for all $q \ge 2, h \ge 1$.
- Its characteristic polynomial is $P_{q,h}(\lambda) = \det(\lambda I - M_{q,h}) = \lambda^h - (q-1)\sum_{j=0}^{h-1} \lambda^j = \lambda^h\bigl(1 - g_{q,h}(\lambda)\bigr)$, where
  $$g_{q,h}(\lambda) := (q - 1)\sum_{j=1}^h \lambda^{-j}.$$
- Since $M_{q,h}$ is primitive, by the Perron–Frobenius theorem its unique positive eigenvalue $\lambda_{q,h}$ (the unique positive root of $g_{q,h}(\lambda) = 1$) is simple and strictly dominates all other eigenvalues, so $|S_q(n, h)| = c_{q,h} \lambda_{q,h}^n \bigl(1 + O(\gamma^n)\bigr)$ for an explicit constant $c_{q,h} > 0$ and some $\gamma < 1$. Moreover, $g_{q,h}(1) = (q-1)h$, so $\lambda_{q,h} > 1 \iff (q-1)h \ge 2 \iff (q, h) \neq (2, 1)$ (while $\lambda_{2,1} = 1$).

### 1.2 Exposing the Bug in Corollary 1 (`cor:theta`, `slcodes.tex` L417–427)

In `slcodes.tex` L417–427, Corollary 1 asserts that $\max |C| = \Theta(|S_q(n, h)|/n)$ follows from Theorem 2 (`|C| <= (h/n)|S_q(n-1, 2h)|`) and Theorem 3 (`|C| >= |S_q(n, h)|/(qn)`), claiming *"The gap between the two sides is a bounded multiplicative constant in $n$ (depending on $q$, $h$ through $\lambda_{q,h}$)"*. This is **false** for two independent reasons:

**Proposition 1.1 (Strict Spectral Gap $\lambda_{q,h'} > \lambda_{q,h}$).**  
*For every $q \ge 2$ and every integers $h' > h \ge 1$, the Perron–Frobenius growth rates satisfy $\lambda_{q, h'} > \lambda_{q, h}$ strictly. In particular, $\lambda_{q, 2h} > \lambda_{q, h}$ for all $q \ge 2, h \ge 1$, and the ratio of old Theorem 2's upper bound to Theorem 3's lower bound grows exponentially in $n$:*
$$\frac{(h/n)\,|S_q(n-1, 2h)|}{|S_q(n, h)|/(qn)} \;=\; qh \cdot \frac{|S_q(n-1, 2h)|}{|S_q(n, h)|} \;=\; \Theta\!\left(\left(\frac{\lambda_{q, 2h}}{\lambda_{q, h}}\right)^n\right) \;\xrightarrow{n \to \infty}\; +\infty.$$

*Proof.* On $(0, \infty)$, the function $g_{q,h}(\lambda) = (q-1)\sum_{j=1}^h \lambda^{-j}$ is continuous and strictly decreasing, with $\lim_{\lambda \to 0^+} g_{q,h}(\lambda) = +\infty$ and $\lim_{\lambda \to \infty} g_{q,h}(\lambda) = 0$. Hence $\lambda_{q,h} > 0$ is the unique positive root of $g_{q,h}(\lambda) = 1$. For any $h' > h$,
$$g_{q, h'}(\lambda_{q, h}) \;=\; g_{q, h}(\lambda_{q, h}) + (q - 1)\sum_{j=h+1}^{h'} \lambda_{q, h}^{-j} \;=\; 1 + (q - 1)\sum_{j=h+1}^{h'} \lambda_{q, h}^{-j} \;>\; 1 \;=\; g_{q, h'}(\lambda_{q, h'}).$$
Since $g_{q, h'}$ is strictly decreasing on $(0, \infty)$, it follows immediately that $\lambda_{q, h'} > \lambda_{q, h}$. Combining with $|S_q(n, h)| = \Theta(\lambda_{q,h}^n)$ and $|S_q(n-1, 2h)| = \Theta(\lambda_{q,2h}^n)$ gives the exponential divergence of the ratio. $\blacksquare$

**Remark 1.2 (Degeneracy at $(q, h) = (2, 1)$).**  
Even the *conclusion* of Corollary 1 ($\max |C| = \Theta(|S_q(n, h)|/n)$) is **false** at $(q, h) = (2, 1)$. For every $n \ge 1$, $S_2(n, 1) = \{x_0, x_1\}$ consists solely of the two alternating strings $x_0 = 0101\dots$ and $x_1 = 1010\dots$, so $|S_2(n, 1)| = 2$ and $|S_2(n, 1)|/n = 2/n \to 0$. Deleting the first symbol of $x_0$ produces the same length-$(n-1)$ string as deleting the last symbol of $x_1$, so $D_1(x_0) \cap D_1(x_1) \neq \emptyset$. Hence $\max |C| = 1$ for all $n \ge 1$, which is $\Theta(1) \neq \Theta(2/n)$. Every corrected statement of Corollary 1 must therefore require $(q, h) \neq (2, 1)$ (equivalently $(q-1)h \ge 2$).

**Numerical witness table (from `result_constrained_bounds.json["corollary1_bug_audit"]`):**

| $(q, h)$ | $\lambda_{q, h}$ | $\lambda_{q, 2h}$ | $\lambda_{q, 2h} / \lambda_{q, h}$ | $\frac{|S_q(n-1, 2h)|}{|S_q(n, h)|}$ at $n=10$ | $\frac{|S_q(n-1, 2h)|}{|S_q(n, h)|}$ at $n=20$ | $\frac{|S_q(n-1, 2h)|}{|S_q(n, h)|}$ at $n=30$ | Old UB / LB at $n=30$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $(2, 1)$ | $1.000000$ | $1.618034$ | $1.618034$ | $55.000$ | $6{,}765.000$ | $832{,}040.000$ | $1{,}664{,}080.00\times$ |
| $(2, 2)$ | $1.618034$ | $1.927562$ | $1.191299$ | $2.337$ | $13.458$ | $77.480$ | $309.92\times$ |
| $(2, 3)$ | $1.839287$ | $1.983583$ | $1.078452$ | $0.905$ | $1.926$ | $4.100$ | $24.60\times$ |
| $(3, 1)$ | $2.000000$ | $2.732051$ | $1.366025$ | $6.531$ | $147.770$ | $3{,}343.279$ | $10{,}029.84\times$ |
| $(3, 2)$ | $2.732051$ | $2.974449$ | $1.088724$ | $0.686$ | $1.604$ | $3.754$ | $22.52\times$ |
| $(3, 3)$ | $2.919640$ | $2.997241$ | $1.026579$ | $0.406$ | $0.541$ | $0.686$ | $6.17\times$ |
| $(4, 1)$ | $3.000000$ | $3.791288$ | $1.263763$ | $3.255$ | $30.727$ | $244.824$ | $979.30\times$ |
| $(4, 2)$ | $3.791288$ | $3.988141$ | $1.051923$ | $0.371$ | $0.625$ | $1.049$ | $8.39\times$ |
| $(4, 3)$ | $3.951373$ | $3.999267$ | $1.012121$ | $0.275$ | $0.308$ | $0.347$ | $4.17\times$ |

**Why single-defect ambient counting $S_q^{(1)}(n-1, h, 2h)$ alone does NOT fix Theorem 2:**  
Every $y \in D_1(S_q(n, h))$ has at most *one* run of length in $[h+1, 2h]$ (so $D_1(S_q(n, h)) \subseteq S_q^{(1)}(n-1, h, 2h)$). However, choosing the position of that single merged run introduces a factor of $\Theta(n)$, giving $|S_q^{(1)}(n-1, h, 2h)| = \Theta(n \cdot \lambda_{q,h}^n)$. Dividing by $\lceil n/h \rceil$ cancels $n$ and yields only $O(|S_q(n, h)|)$, not $O(|S_q(n, h)|/n)$. The true fix is to count **non-merging (safe) deletions** $D_1^{\mathrm{safe}}(x) := D_1(x) \cap S_q(n-1, h)$!

---

## 2. Fixing and Sharpening Theorem 2 (and Proving Corollary 1 Rigorously)

For $x \in S_q(n, h)$ with run decomposition $x = a_1^{\ell_1} a_2^{\ell_2} \cdots a_r^{\ell_r}$ ($a_i \neq a_{i+1}$, $1 \le \ell_i \le h$), Lemma 1 gives a bijection between runs $R_i$ ($i=1, \dots, r$) and elements $y_i \in D_1(x)$. Call run $R_i$ **merging (unsafe)** if $y_i \notin S_q(n-1, h)$, which occurs if and only if
$$2 \le i \le r - 1, \qquad \ell_i = 1, \qquad a_{i-1} = a_{i+1}, \qquad \text{and} \qquad \ell_{i-1} + \ell_{i+1} \ge h + 1.$$
Otherwise call $R_i$ **safe**, and let $r_{\mathrm{safe}}(x) := |D_1(x) \cap S_q(n-1, h)|$ denote the number of safe runs of $x$.

### 2.1 Elementary Non-Asymptotic Fix for All $h \ge 2$ (Theorem 2A)

**Lemma 2.1 (Safe-Deletion Lower Bound for $h \ge 2$, Tight).**  
*For every $q \ge 2$, $h \ge 2$, $n \ge 1$, and every $x \in S_q(n, h)$,*
$$r_{\mathrm{safe}}(x) \;=\; \bigl|D_1(x) \cap S_q(n-1, h)\bigr| \;\ge\; \left\lceil \frac{n}{h + 2} \right\rceil.$$
*Moreover, the bound is tight for every $h \ge 2$ and infinitely many $n$.*

*Proof.* Partition the run indices $\{1, \dots, r\}$ of $x$ into three disjoint sets:
- $S_{\ge 2} = \{i : \ell_i \ge 2\}$ (all safe, since shortening a run of length $\ge 2$ cannot merge adjacent runs),
- $S_1 = \{i : \ell_i = 1 \text{ and } R_i \text{ is safe}\}$,
- $U = \{i : R_i \text{ is unsafe (merging)}\}$.

Thus $r_{\mathrm{safe}}(x) = |S_1| + |S_{\ge 2}|$. If $i \in U$, then $2 \le i \le r - 1$, $\ell_i = 1$, and $\ell_{i-1} + \ell_{i+1} \ge h + 1 \ge 3$ (since $h \ge 2$). Because $\ell_{i-1}, \ell_{i+1}$ are positive integers summing to at least $3$, at least one of $i - 1, i + 1$ satisfies $\ell \ge 2$ and therefore belongs to $S_{\ge 2}$. Assigning each $i \in U$ to an adjacent index in $S_{\ge 2}$ maps at most two elements of $U$ (namely $j-1$ and $j+1$) to any given $j \in S_{\ge 2}$, so
$$|U| \;\le\; 2 |S_{\ge 2}|.$$
(If $S_{\ge 2} = \emptyset$, then every run has length $1$, so $\ell_{i-1} + \ell_{i+1} = 2 \le h$ and $U = \emptyset$, so $|U| \le 2|S_{\ge 2}|$ holds vacuously.) Summing run lengths across all runs gives
$$n \;=\; \sum_{i \in S_1} 1 + \sum_{i \in S_{\ge 2}} \ell_i + \sum_{i \in U} 1 \;\le\; |S_1| + h |S_{\ge 2}| + 2 |S_{\ge 2}| \;=\; |S_1| + (h + 2)|S_{\ge 2}| \;\le\; (h + 2)\bigl(|S_1| + |S_{\ge 2}|\bigr) \;=\; (h + 2)\, r_{\mathrm{safe}}(x).$$
Since $r_{\mathrm{safe}}(x)$ is an integer, $r_{\mathrm{safe}}(x) \ge \lceil n / (h+2) \rceil$.

*Tightness:* For any $h \ge 2$ and $k \ge 1$, concatenate $k$ alternating blocks of length $h + 2$ of the form $0^h 1 0$ (even index) and $1^h 0 1$ (odd index), followed by $0^h$ (if $k$ even) or $1^h$ (if $k$ odd). The resulting string $x$ has length $n = k(h + 2) + h$ and belongs to $S_q(n, h)$. Every length-$h$ run is safe ($k + 1$ such runs), while every interior length-$1$ run lies between two runs of the opposite symbol of lengths $h$ and $1$ (sum $h + 1 > h$), so all $2k$ length-$1$ runs are unsafe. Thus $r_{\mathrm{safe}}(x) = k + 1 = \lceil (k(h+2)+h)/(h+2) \rceil = \lceil n/(h+2) \rceil$. $\blacksquare$

**Theorem 2A (Non-Asymptotic Safe-Deletion Packing Bound, $h \ge 2$).**  
*For every $q \ge 2$, $h \ge 2$, $n \ge 1$, every single-indel-correcting code $C \subseteq S_q(n, h)$ (and indeed the fractional matching optimum $\nu^*(S_q(n, h))$) satisfies*
$$|C| \;\le\; \nu^*(S_q(n, h)) \;\le\; \frac{|S_q(n - 1, h)|}{\lceil n / (h + 2) \rceil} \;\le\; \frac{h + 2}{n}\, |S_q(n - 1, h)|.$$

*Proof.* Set $w_y = 1 / \lceil n/(h+2) \rceil$ for all $y \in S_q(n-1, h)$ and $w_y = 0$ for all $y \notin S_q(n-1, h)$. By Lemma 2.1, every $x \in S_q(n, h)$ satisfies $\sum_{y \in D_1(x)} w_y = r_{\mathrm{safe}}(x) / \lceil n/(h+2) \rceil \ge 1$, so $w$ is dual-feasible for the fractional covering LP $\tau^*(H(S_q(n,h))) = \nu^*(S_q(n,h))$ (and for a code $C$, the sets $D_1(x) \cap S_q(n-1, h)$, $x \in C$, are pairwise disjoint subsets of $S_q(n-1, h)$ of size $\ge \lceil n/(h+2) \rceil$). $\blacksquare$

> **Impact of Theorem 2A:** With a 4-line elementary proof and **zero** asymptotics, Theorem 2A completely eliminates the exponential error $S_q(n-1, 2h)$ for all $h \ge 2$! Combined with Theorem 3 (`|C| >= |S_q(n,h)|/(qn)`), it already proves $\max|C| = \Theta(|S_q(n,h)|/n)$ for all $q \ge 2, h \ge 2$ (with finite-$n$ upper constant $\frac{h+2}{\lambda_{q,h}}$; e.g., $1.0551$ vs Tenengolts $0.2500$ at $q=4, h=2$).

### 2.2 Exact Binomial Law for $h = 1, q \ge 3$

At $h = 1$, a worst-case lower bound $r_{\mathrm{safe}}(x) = \Omega(n)$ fails because the $q(q-1)$ alternating strings $abab\dots$ have $r_{\mathrm{safe}}(x) = 2$. However, the exact distribution of $r_{\mathrm{safe}}(x)$ on $S_q(n, 1)$ is binomial:

**Lemma 2.2 (Exact Distribution of Safe Deletions at $h = 1$).**  
*For every $q \ge 2$ and $n \ge 2$, the number of strings $x \in S_q(n, 1)$ with $r_{\mathrm{safe}}(x) = k + 2$ ($0 \le k \le n - 2$) is*
$$\bigl|\{x \in S_q(n, 1) : r_{\mathrm{safe}}(x) = k + 2\}\bigr| \;=\; q(q - 1)\binom{n - 2}{k}(q - 2)^k.$$
*Equivalently, under the uniform distribution on $S_q(n, 1)$, $r_{\mathrm{safe}}(x) - 2 \sim \mathrm{Bin}\!\left(n - 2,\, \frac{q-2}{q-1}\right)$.*

*Proof.* A string $x = x_1 \dots x_n \in S_q(n, 1)$ has all runs of length $1$. Positions $1$ and $n$ are always safe, while interior position $i \in \{2, \dots, n-1\}$ is safe iff $x_{i+1} \neq x_{i-1}$. Choose $x_1$ ($q$ ways) and $x_2 \neq x_1$ ($q-1$ ways). For each $t = 3, \dots, n$ sequentially, conditioned on $(x_1, \dots, x_{t-1})$ we must choose $x_t \in \Sigma_q \setminus \{x_{t-1}\}$ ($q-1$ choices). Because $x_{t-2} \neq x_{t-1}$, we have $x_{t-2} \in \Sigma_q \setminus \{x_{t-1}\}$ identically, so exactly $1$ choice sets $x_t = x_{t-2}$ (making position $t-1$ unsafe) and exactly $q - 2$ choices set $x_t \neq x_{t-2}$ (making position $t-1$ safe), independently of all earlier choices. $\blacksquare$

**Immediate Consequence for $h = 1, q \ge 3$:**  
Let $p = \frac{q-2}{q-1} > 0$, $\varepsilon_n = \sqrt{\frac{\ln n}{n - 2}}$, $c_n = p - \varepsilon_n$, $G_n = \{x \in S_q(n, 1) : r_{\mathrm{safe}}(x) \ge c_n(n-2) + 2\}$, and $B_n = S_q(n, 1) \setminus G_n$. By Hoeffding's inequality on $\mathrm{Bin}(n-2, p)$, $|B_n| \le |S_q(n, 1)| \exp(-2\varepsilon_n^2 (n-2)) = |S_q(n, 1)| / n^2$. Disjointness of safe deletions on $G_n$ yields
$$|C| \;\le\; \nu^*(S_q(n, 1)) \;\le\; \frac{|S_q(n-1, 1)|}{c_n(n-2) + 2} + |B_n| \;=\; \left(\frac{1}{q - 2} + O\!\left(\sqrt{\frac{\ln n}{n}}\right)\right)\frac{|S_q(n, 1)|}{n},$$
since $|S_q(n-1, 1)| = |S_q(n, 1)| / (q-1)$ and $(q-1)p = q - 2$.

### 2.3 Exact Constrained Insertion-Ball and Merged-Vertex Degree Formulas

To unify all $(q, h) \neq (2, 1)$ and determine the **exact** asymptotic limit of $\nu^*(S_q(n, h))$ (resolving whether merging deletions can sharpen the leading constant), we first compute the exact vertex degrees in the deletion hypergraph $H(S_q(n, h))$.

**Lemma 2.3 (Exact Vertex Degrees in $H(S_q(n, h))$).**  
*Let $q \ge 2$, $h \ge 1$, $n \ge 2$, and for $y \in D_1(S_q(n, h))$ let $\deg_{S_q(n,h)}(y) := |\{x \in S_q(n, h) : y \in D_1(x)\}| = |I_1(y) \cap S_q(n, h)|$. Then:*
1. *(Safe vertices)* *For every $y \in S_q(n - 1, h)$,*
   $$\deg_{S_q(n, h)}(y) \;=\; (q - 1)n + 1 - m_h(y),$$
   *where $m_h(y)$ is the number of runs of $y$ of length exactly $h$.*
2. *(Merged vertices)* *Every $y \in D_1(S_q(n, h)) \setminus S_q(n - 1, h)$ has a unique run of length $\ell \in [h + 1, 2h]$ (and all other runs of length $\le h$), and*
   $$\deg_{S_q(n, h)}(y) \;=\; (q - 1)(2h - \ell + 1) \;\le\; (q - 1)h.$$

*Proof.*  
(1) By Levenshtein (1966), the unconstrained single-insertion ball $I_1(y) \subseteq \Sigma_q^n$ of any $y \in \Sigma_q^{n-1}$ has exact cardinality $(q - 1)(n - 1) + q = (q - 1)n + 1$. When $y \in S_q(n-1, h)$, inserting one symbol $b$ into $y$ produces a string $x \notin S_q(n, h)$ if and only if $b$ is inserted adjacent to or inside a run $R'_j$ of $y$ of length exactly $h$ and $b$ equals the symbol of $R'_j$. All such insertions into a fixed run $R'_j$ yield the exact same string $x$ (replacing $R'_j$ of length $h$ by length $h + 1$), and distinct length-$h$ runs yield distinct strings $x$ (differing in which run has length $h+1$). Hence exactly $m_h(y)$ strings in $I_1(y)$ fall outside $S_q(n, h)$, giving $|I_1(y) \cap S_q(n, h)| = (q - 1)n + 1 - m_h(y)$.

(2) If $y \in D_1(x) \setminus S_q(n-1, h)$ for some $x \in S_q(n, h)$, deleting one symbol from $x$ merges at most one pair of adjacent runs, so $y$ contains a unique run $a^\ell$ with $h + 1 \le \ell \le 2h$. To obtain $x \in S_q(n, h)$ by inserting one symbol $b$ into $y$, one must break $a^\ell$ into $a^j b a^{\ell - j}$ with $b \neq a$, $1 \le j \le h$, and $1 \le \ell - j \le h$, i.e., $\ell - h \le j \le h$. There are $h - (\ell - h) + 1 = 2h - \ell + 1$ valid split positions $j$ and $q - 1$ choices for $b \neq a$, all yielding distinct strings $x \in S_q(n, h)$. $\blacksquare$

### 2.4 Tilted Transfer Matrix $T(\theta)$, Exact Parry Mean, and Certified Finite-$n$ Cramér Bound

For general $(q, h) \neq (2, 1)$, we track $r_{\mathrm{safe}}(x)$ exactly via a finite-state automaton on $S_q(n, h)$ that scores $+1$ upon starting each new run (total $+r(x)$) and $-1$ at the exact step a preceding length-$1$ run is discovered to merge (total $-r_{\mathrm{merge}}(x)$), so the net path score is $r(x) - r_{\mathrm{merge}}(x) = r_{\mathrm{safe}}(x)$.

**Automaton states (recurrent block, size $\frac{h(h+3)}{2} - 1$):**
- `S(c)` ($2 \le c \le h$): current run has length $c \ge 2$, no pending merge.
- `O(p)` ($1 \le p \le h$): current run has length $1$, immediately preceding run had length $p$, no pending merge.
- `M(c, d)` ($c \ge 1, d \ge 1, c + d \le h$): current run has length $c$, immediately preceding run had length $1$, and the run before that had the same symbol as the current run with length $d$ (merge pending because $c + d \le h$).
- Transient $t = 1$ start state `O(0)` (initial weight $q e^{-\theta}$), transitioning at $t = 2$ to `S(2)` (weight $1$, $\Delta = 0$, if $h \ge 2$) and `O(1)` (weight $q - 1$, $\Delta = +1$), defining the step-2 vector $w_2(\theta)$.

**Recurrent transitions (multiplicity $m$, score $\Delta \in \{-1, 0, +1\}$, matrix entry $m e^{-\theta \Delta}$):**
- From `S(c)`: same symbol ($c < h$, mult $1$, $\Delta = 0$) $\to$ `S(c+1)`; different symbol (mult $q-1$, $\Delta = +1$) $\to$ `O(c)`.
- From `O(p)`: same symbol ($h \ge 2$, mult $1$, $\Delta = 0$) $\to$ `S(2)`; new symbol $\neq a_{k-1}$ (mult $q-2$, $\Delta = +1$) $\to$ `O(1)`; symbol $= a_{k-1}$ (mult $1$): if $p = h$ then immediate merge ($\Delta = +1 - 1 = 0$) $\to$ `O(1)`, else ($p \le h-1$) $\to$ `M(1, p)` with $\Delta = +1$.
- From `M(c, d)`: same symbol (always allowed since $c \le h - d \le h - 1$, mult $1$): if $c + d = h$ then merge occurs ($\Delta = -1$) $\to$ `S(c+1)`, else ($\Delta = 0$) $\to$ `M(c+1, d)`; different symbol: if $c \ge 2$ then (mult $q-1$, $\Delta = +1$) $\to$ `O(c)`; if $c = 1$ (note $h \ge 2$ and $\ell_{k-1} = 1$) then (mult $q-2$, $\Delta = +1$) $\to$ `O(1)` and (mult $1$, $\Delta = +1$) $\to$ `M(1, 1)`.

Let $T(\theta)$ be the resulting nonnegative transfer matrix on the recurrent states. By construction, for every $n \ge 2$ and $\theta \in \mathbb{R}$,
$$Z_n(\theta) \;:=\; \sum_{x \in S_q(n, h)} e^{-\theta r_{\mathrm{safe}}(x)} \;=\; \mathbf{1}^\top T(\theta)^{n-2} w_2(\theta).$$

**Lemma 2.4 (Primitivity & Exact Parry Mean of $r_{\mathrm{safe}}$).**  
*For every $(q, h) \neq (2, 1)$ (i.e., $q \ge 2, h \ge 1, (q-1)h \ge 2$):*
1. *For every $\theta \in \mathbb{R}$, $T(\theta)$ is **primitive** with Perron–Frobenius spectral radius $\rho(\theta) > 0$, analytic in $\theta$, and $\rho(0) = \lambda_{q, h}$.*
2. *The asymptotic Parry mean of $r_{\mathrm{safe}}(x)/n$ is*
   $$\mu_{\mathrm{safe}}(q, h) \;=\; -\left.\frac{d}{d\theta}\log \rho(\theta)\right|_{\theta = 0} \;=\; \frac{\bar{d}_0(q, h)}{\lambda_{q, h}} \;>\; 0,$$
   *where*
   $$\bar{d}_0(q, h) \;:=\; q - 1 - p_h(q, h), \qquad p_h(q, h) \;:=\; \frac{1}{\sum_{m=1}^h m\, \lambda_{q, h}^{h - m}}.$$

*Proof.*  
(1) At $h = 1, q \ge 3$, the sole recurrent state is `O(1)` and $T(\theta) = \bigl((q-2)e^{-\theta} + 1\bigr)$ is $1 \times 1$ strictly positive. For $h \ge 2$ and any $q \ge 2$, every transition has strictly positive weight for all $\theta \in \mathbb{R}$ whenever its multiplicity is nonzero:
- Every state reaches `S(h)`: from `S(c)` extend to `S(h)`; from `O(p)` go `S(2) -> ... -> S(h)`; from `M(c, d)` extend to merge into `S(h-d+1) -> ... -> S(h)`.
- From `S(h)` every state is reachable: `S(h) -> O(h) -> S(2) -> ... -> S(c) -> O(c) -> M(1, c) -> ... -> M(h-c, c)` covers all `S(c)`, all `O(c)` for $c \ge 2$, and all `M(c, d)` for $d \ge 2$; and `S(h) -> O(h) -> O(1) -> M(1, 1) -> ... -> M(h-1, 1)` covers `O(1)` and all `M(c, 1)`.
- Moreover `M(1, 1) -> M(1, 1)` is a self-loop (period $1$).
Hence $T(\theta)$ is irreducible and aperiodic, i.e., **primitive**. Since $Z_n(0) = |S_q(n, h)| = \Theta(\lambda_{q,h}^n)$ and $T(0)$ is primitive with $w_2(0) > 0$, we have $\rho(0) = \lambda_{q, h}$.

(2) By Perron–Frobenius perturbation theory for primitive matrices, $\rho(\theta)$ is analytic near $\theta = 0$ and $\lim_{n \to \infty} \frac{1}{n} \mathbb{E}_{x \sim \mathrm{Unif}(S_q(n,h))}[r_{\mathrm{safe}}(x)] = -\left.\frac{d}{d\theta}\log \rho(\theta)\right|_{\theta=0}$. On the other hand, double counting edges between $S_q(n, h)$ and $S_q(n-1, h)$ using Lemma 2.3(1) gives
$$\frac{1}{n}\mathbb{E}_{x \sim \mathrm{Unif}(S_q(n,h))}[r_{\mathrm{safe}}(x)] \;=\; \frac{|S_q(n-1, h)|}{|S_q(n, h)|} \cdot \frac{1}{n}\mathbb{E}_{y \sim \mathrm{Unif}(S_q(n-1,h))}\bigl[(q-1)n + 1 - m_h(y)\bigr].$$
As $n \to \infty$, $|S_q(n-1, h)| / |S_q(n, h)| \to \lambda_{q, h}^{-1}$, while $m_h(y)/n$ converges in expectation to the Parry stationary probability $p_h$ of state $h$ in the primitive Markov chain $M_{q, h}$. The right and left Perron eigenvectors of $M_{q, h}$ are explicitly $v_r = \lambda_{q,h}^{-(r-1)}$ and $u_r = (q-1)\sum_{j=1}^{h-r+1} \lambda_{q,h}^{-j}$ ($1 \le r \le h$), giving
$$u_h v_h = (q - 1)\lambda_{q,h}^{-h}, \qquad \sum_{r=1}^h u_r v_r = (q-1)\sum_{r=1}^h \sum_{j=1}^{h-r+1} \lambda_{q,h}^{-(r+j-1)} = (q-1)\sum_{m=1}^h m\, \lambda_{q,h}^{-m},$$
whence $p_h(q, h) = \frac{u_h v_h}{\sum_r u_r v_r} = \frac{1}{\sum_{m=1}^h m\, \lambda_{q,h}^{h-m}}$. Finally, $\bar{d}_0(q, h) = q - 1 - p_h(q, h) > 0$ for all $(q, h) \neq (2, 1)$: if $h = 1$ and $q \ge 3$ then $p_1 = 1$ and $q - 1 - 1 = q - 2 \ge 1 > 0$; if $h \ge 2$ then $\sum_{m=1}^h m \lambda_{q,h}^{h-m} \ge \lambda_{q,h} + 2 > 3$, so $p_h < \frac{1}{3} < 1 \le q - 1$. $\blacksquare$

### 2.5 Main Constrained Capacity Theorem, Certified Non-Asymptotic Bound, and Exact LP Limit

**Theorem 2B (Sharp Constrained Single-Indel Capacity & Exact LP Asymptotics).**  
*Let $q \ge 2$ and $h \ge 1$ with $(q, h) \neq (2, 1)$, and set $C^*_{q, h} := \frac{1}{\bar{d}_0(q, h)} = \frac{1}{q - 1 - p_h(q, h)}$. Then:*
1. *(Certified Non-Asymptotic Bound)* *For every $0 < c < \mu_{\mathrm{safe}}(q, h)$, there exist $\theta^* > 0$, $\mu^* = e^{\theta^* c}\rho(\theta^*) < \lambda_{q, h}$, and an explicit constant $K(\theta^*) = \frac{(v^*)^\top w_2(\theta^*)}{\rho(\theta^*)^2}$ (where $v^* > 0$ is the left Perron eigenvector of $T(\theta^*)$ normalized to $\min_i v^*_i = 1$) such that for **every** $n \ge 2$, every single-indel code $C \subseteq S_q(n, h)$ satisfies*
   $$|C| \;\le\; \nu^*(S_q(n, h)) \;\le\; \frac{|S_q(n - 1, h)|}{\lceil c n \rceil} + K(\theta^*)\, (\mu^*)^n.$$
2. *(Exact Asymptotic Limit of the Fractional Matching LP)*
   $$\lim_{n \to \infty} \frac{n \cdot \nu^*(S_q(n, h))}{|S_q(n, h)|} \;=\; C^*_{q, h} \;=\; \frac{1}{q - 1 - p_h(q, h)}.$$
3. *(Corrected Corollary 1 — Tight $\Theta(|S_q(n,h)|/n)$ Capacity)* *For every $(q, h) \neq (2, 1)$, the maximum single-indel-correcting code $C \subseteq S_q(n, h)$ satisfies*
   $$\frac{1}{q} \cdot \frac{|S_q(n, h)|}{n} \;\le\; \max |C| \;\le\; \bigl(C^*_{q, h} + o(1)\bigr)\frac{|S_q(n, h)|}{n},$$
   *so $\max |C| = \Theta(|S_q(n, h)| / n)$ with a genuine bounded multiplicative constant gap $q \cdot C^*_{q, h} = \frac{q}{q - 1 - p_h(q, h)}$ independent of $n$.*

*Proof.*  
(1) Let $B_n(c) := \{x \in S_q(n, h) : r_{\mathrm{safe}}(x) < \lceil c n \rceil\}$ and $G_n(c) := S_q(n, h) \setminus B_n(c)$. For any $\theta > 0$, Markov's inequality yields
$$|B_n(c)| \;\le\; e^{\theta c n} \sum_{x \in S_q(n, h)} e^{-\theta r_{\mathrm{safe}}(x)} \;=\; e^{\theta c n}\, \mathbf{1}^\top T(\theta)^{n-2} w_2(\theta).$$
By Lemma 2.4, $\left.\frac{d}{d\theta}(\theta c + \log \rho(\theta))\right|_{\theta=0} = c - \mu_{\mathrm{safe}}(q, h) < 0$, so there exists $\theta^* > 0$ with $\mu^* := e^{\theta^* c} \rho(\theta^*) < \rho(0) = \lambda_{q, h}$. Letting $v^*$ be the strictly positive left Perron eigenvector of $T(\theta^*)$ scaled so $\min_i v^*_i = 1$, we have $\mathbf{1}^\top \le (v^*)^\top$ entrywise, and nonnegativity of $T(\theta^*)$ and $w_2(\theta^*)$ gives for all $n \ge 2$:
$$\mathbf{1}^\top T(\theta^*)^{n-2} w_2(\theta^*) \;\le\; (v^*)^\top T(\theta^*)^{n-2} w_2(\theta^*) \;=\; \rho(\theta^*)^{n-2} (v^*)^\top w_2(\theta^*) \;=\; K(\theta^*)\, \rho(\theta^*)^n,$$
hence $|B_n(c)| \le K(\theta^*)(\mu^*)^n$. For the LP upper bound, assign primal-dual weights (or directly bound any feasible primal $c_x$): on $G_n(c)$ every $x$ has $r_{\mathrm{safe}}(x) \ge \lceil c n \rceil$, so summing $\sum_{x \in G_n(c): y \in D_1(x)} c_x \le 1$ over all $y \in S_q(n-1, h)$ gives
$$\lceil c n \rceil \sum_{x \in G_n(c)} c_x \;\le\; \sum_{x \in G_n(c)} r_{\mathrm{safe}}(x)\, c_x \;=\; \sum_{y \in S_q(n-1, h)} \sum_{\substack{x \in G_n(c)\\ y \in D_1(x)}} c_x \;\le\; |S_q(n-1, h)|,$$
while $0 \le c_x \le 1$ gives $\sum_{x \in B_n(c)} c_x \le |B_n(c)|$. Adding the two inequalities yields (1).

(2) *Upper bound:* For any $0 < c < \mu_{\mathrm{safe}}(q, h)$, since $\mu^* < \lambda_{q, h}$ and $|S_q(n, h)| = \Theta(\lambda_{q,h}^n)$, the second term $K(\theta^*)(\mu^*)^n$ is $o(|S_q(n,h)|/n)$, while $|S_q(n-1, h)| / |S_q(n, h)| \to \lambda_{q,h}^{-1}$. Thus
$$\limsup_{n \to \infty} \frac{n \cdot \nu^*(S_q(n, h))}{|S_q(n, h)|} \;\le\; \frac{1}{\lambda_{q,h}\, c}.$$
Letting $c \uparrow \mu_{\mathrm{safe}}(q, h) = \bar{d}_0(q, h)/\lambda_{q,h}$ gives $\limsup_{n\to\infty} \frac{n \cdot \nu^*(S_q(n, h))}{|S_q(n, h)|} \le \frac{1}{\bar{d}_0(q, h)} = C^*_{q,h}$.

*Lower bound:* Fix $\varepsilon > 0$ and define $T_n := \{x \in S_q(n, h) : m_h(x) \ge (p_h - \varepsilon) n\}$.
- We first verify $|T_n| = (1 - o(1))|S_q(n, h)|$: if $h = 1$, $m_1(x) = n$ for all $x \in S_q(n, 1)$, so $T_n = S_q(n, 1)$. If $h \ge 2$, define the tilted matrix $M_{q,h}(\phi)$ by multiplying entry $(h, h-1)$ of $M_{q,h}$ by $e^{-\phi}$; since entry $(h, h-1)$ is the unique transition entering state $h$, $\sum_{x \in S_q(n,h)} e^{-\phi m_h(x)} = \mathbf{1}^\top M_{q,h}(\phi)^{n-1} v_1$. Because $M_{q,h}(\phi)$ is primitive with $\left.\frac{d}{d\phi}\log \rho_M(\phi)\right|_{\phi=0} = -p_h$, the same Cramér argument gives $|S_q(n,h) \setminus T_n| = O(\mu'^n)$ for some $\mu' < \lambda_{q,h}$, hence $|T_n|/|S_q(n,h)| \to 1$.
- Next, for any $x \in S_q(n, h)$ and any $y \in D_1(x) \cap S_q(n-1, h)$, deleting one symbol from $x$ reduces the number of length-$h$ runs by at most $1$ (shortening a length-$h$ run drops $m_h$ by $1$; shortening a shorter run or deleting a non-merging length-$1$ run when $h \ge 2$ leaves $m_h$ unchanged; a safe merge can only increase $m_h$). Hence $m_h(y) \ge m_h(x) - 1$.
- Therefore, every safe vertex $y \in D_1(T_n) \cap S_q(n-1, h)$ has at least one preimage $x \in T_n$, so by Lemma 2.3(1),
  $$\deg_{T_n}(y) \;\le\; \deg_{S_q(n, h)}(y) \;=\; (q-1)n + 1 - m_h(y) \;\le\; \bigl(q - 1 - p_h + \varepsilon\bigr)n + 2 \;=\; \bigl(\bar{d}_0(q, h) + \varepsilon\bigr)n + 2.$$
- Every merged vertex $y \in D_1(T_n) \setminus S_q(n-1, h)$ satisfies $\deg_{T_n}(y) \le (q-1)h$ by Lemma 2.3(2).
- Consequently, for all $n$ sufficiently large that $(q-1)h \le (\bar{d}_0(q, h) + \varepsilon)n + 2$, the assignment $c_x = \bigl((\bar{d}_0(q, h) + \varepsilon)n + 2\bigr)^{-1}$ for $x \in T_n$ and $c_x = 0$ for $x \notin T_n$ is primal-feasible for $\nu^*(S_q(n, h))$, yielding
  $$\nu^*(S_q(n, h)) \;\ge\; \frac{|T_n|}{(\bar{d}_0(q, h) + \varepsilon)n + 2} \implies \liminf_{n \to \infty} \frac{n \cdot \nu^*(S_q(n, h))}{|S_q(n, h)|} \;\ge\; \frac{1}{\bar{d}_0(q, h) + \varepsilon}.$$
Letting $\varepsilon \downarrow 0$ completes (2). Finally, (3) follows by combining (2) with Theorem 3 (Tenengolts lower bound $|C| \ge |S_q(n,h)|/(qn)$). $\blacksquare$

**Answer to the Merging-Deletion Bonus Question:**  
Can weighting merging deletions $y \in D_1(S_q(n, h)) \setminus S_q(n-1, h)$ in a Kulkarni–Kiyavash / dual-LP argument improve the asymptotic leading constant beyond safe deletions? **NO!** By Proposition 3 (`prop:lp`), $\nu^*(S_q(n, h))$ dominates *every* dual-feasible weighting over all of $D_1(S_q(n, h))$ (including merging deletions), and Theorem 2B(2) proves that $\nu^*(S_q(n, h))$ has the **exact same** asymptotic constant $C^*_{q,h} = 1/\bar{d}_0(q, h)$ achieved using safe deletions alone!

**Parry constants, certified finite-$n$ Cramér parameters ($c = 0.8\,\mu_{\mathrm{safe}}$), and exact small-$n$ LP comparisons (from `result_constrained_bounds.json`):**

| $(q, h)$ | $\lambda_{q,h}$ | $p_h$ | $\bar{d}_0$ | $\mu_{\mathrm{safe}}$ | Elem. Thm 2A $\frac{h+2}{\lambda}$ | Exact LP limit $C^*_{q,h}$ | Tenengolts $1/q$ | Ratio $q C^*_{q,h}$ | Cramér ($80\%$) $\mu^*/\lambda$ | Cramér ($80\%$) $K(\theta^*)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $(2, 2)$ | $1.618034$ | $0.276393$ | $0.723607$ | $0.447214$ | $2.472136$ | $1.381966$ | $0.5000$ | $2.764\times$ | $0.958932$ | $1.025525$ |
| $(2, 3)$ | $1.839287$ | $0.099388$ | $0.900612$ | $0.489653$ | $2.718445$ | $1.110356$ | $0.5000$ | $2.221\times$ | $0.975684$ | $1.102124$ |
| $(3, 1)$ | $2.000000$ | $1.000000$ | $1.000000$ | $0.500000$ | — | $1.000000$ | $0.3333$ | $3.000\times$ | $0.980066$ | $0.855986$ |
| $(3, 2)$ | $2.732051$ | $0.211325$ | $1.788675$ | $0.654701$ | $1.464102$ | $0.559073$ | $0.3333$ | $1.677\times$ | $0.959252$ | $1.045796$ |
| $(3, 3)$ | $2.919640$ | $0.057592$ | $1.942408$ | $0.665290$ | $1.712540$ | $0.514825$ | $0.3333$ | $1.544\times$ | $0.964503$ | $1.113514$ |
| $(4, 1)$ | $3.000000$ | $1.000000$ | $2.000000$ | $0.666667$ | — | $0.500000$ | $0.2500$ | $2.000\times$ | $0.962703$ | $0.853333$ |
| $(4, 2)$ | $3.791288$ | $0.172673$ | $2.827327$ | $0.745743$ | $1.055050$ | $0.353691$ | $0.2500$ | $1.415\times$ | $0.947418$ | $1.070037$ |
| $(4, 3)$ | $3.951373$ | $0.037713$ | $2.962287$ | $0.749685$ | $1.265383$ | $0.337577$ | $0.2500$ | $1.350\times$ | $0.951355$ | $1.116011$ |

**Exact small-$n$ LP check ($\nu^*_{\mathrm{all}}$ vs safe-only $\nu^*_{\mathrm{safe}}$, selected rows from 33 computed in `result_constrained_bounds.json`):**

| $(q, h, n)$ | $|S_q(n,h)|$ | $\nu^*_{\mathrm{all}}$ | $\nu^*_{\mathrm{safe}}$ | $\nu^*_{\mathrm{safe}}/\nu^*_{\mathrm{all}}$ | $n\,\nu^*_{\mathrm{all}}/|S|$ | Limit $C^*_{q,h}$ |
|---|---:|---:|---:|---:|---:|---:|
| $(2, 2, 11)$ | $288$ | $32.620$ | $32.620$ | $1.0000$ | $1.2459$ | $1.3820$ |
| $(2, 3, 9)$ | $298$ | $34.744$ | $34.744$ | $1.0000$ | $1.0493$ | $1.1104$ |
| $(3, 1, 8)$ | $384$ | $43.500$ | $43.714$ | $1.0049$ | $0.9062$ | $1.0000$ |
| $(4, 1, 6)$ | $972$ | $79.000$ | $79.500$ | $1.0063$ | $0.4877$ | $0.5000$ |
| $(4, 2, 5)$ | $864$ | $62.400$ | $62.400$ | $1.0000$ | $0.3611$ | $0.3537$ |
| $(4, 2, 6)$ | $3{,}276$ | $200.660$ | $209.263$ | $1.0429$ | $0.3675$ | $0.3537$ |

Notably, at $(q, h) = (2, 2)$, $\nu^*_{\mathrm{safe}} = \nu^*_{\mathrm{all}}$ identically for every $n = 3..11$, and across all cases $\nu^*_{\mathrm{safe}}/\nu^*_{\mathrm{all}} \to 1$ while $n\,\nu^*_{\mathrm{all}}/|S_q(n,h)|$ tracks $C^*_{q,h}$ closely even at $n = 6$.

---

## 3. Extensions to $t \ge 2$ Deletions and GC-Content Windows (P4(b)–(c))

### 3.1 Exact $t$-Deletion Run-Merge Lemma (Tight)

**Lemma 3.1 (General-$t$ Run Merging under Deletion).**  
*For every $q \ge 2$, $h \ge 1$, $t \ge 1$, and $n > t$, if $x \in S_q(n, h)$ and $y \in D_t(x)$, then $y \in S_q\bigl(n - t,\, (t + 1)h\bigr)$ (with at most $t$ runs of length $> h$). Moreover, the bound $(t + 1)h$ is tight for all $n \ge (t + 1)h + t$.*

*Proof.* Consider any run $a^L$ in $y \in D_t(x)$, and let $x[i..j]$ be the minimal contiguous substring of $x$ containing the $L$ surviving positions that form $a^L$. Every symbol in $x[i..j]$ other than these $L$ surviving copies of $a$ was deleted, so $x[i..j]$ contains at most $t$ non-$a$ positions. Removing those at most $t$ non-$a$ positions partitions the $a$-positions in $x[i..j]$ into at most $t + 1$ maximal runs of $a$ in $x$, each of length at most $h$. Therefore $L \le (t + 1)h$. (Moreover, each run of length $> h$ in $y$ must consume at least one deleted non-$a$ separator in $x$, so $y$ has at most $t$ runs of length $> h$.)

*Tightness:* For $b \neq a$, the string $x = (a^h b)^t a^h \in S_q((t+1)h + t, h)$ (padded arbitrarily to any $n \ge (t+1)h + t$ while maintaining runs $\le h$) yields a run $a^{(t+1)h}$ upon deleting the $t$ copies of $b$. (Strictly sharper than naive iterated application of Lemma 3, which gives $2^t h$.) $\blacksquare$

### 3.2 Constrained $t$-Indel Packing Upper Bound $O(|S_q(n, h)| / n^t)$

**Theorem 3.2 (Constrained $t$-Indel Sphere-Packing Upper Bound for All $(q, h) \neq (2, 1)$).**  
*For every $q \ge 2, h \ge 1$ with $(q, h) \neq (2, 1)$ and every fixed integer $t \ge 1$, every $t$-indel-correcting code $C \subseteq S_q(n, h)$ satisfies*
$$|C| \;\le\; \nu^*_t(S_q(n, h)) \;\le\; \bigl(K_{q, h, t} + o(1)\bigr) \frac{|S_q(n, h)|}{n^t}$$
*as $n \to \infty$, where explicitly:*
- *for $h \ge 2$: $K_{q, h, t} = \dfrac{t!}{\bigl(\lambda_{q, h}\, p_2(q, h)\bigr)^t}$ with $p_2(q, h) = \dfrac{\sum_{j=1}^{h-1} \lambda_{q,h}^{-j-1}}{\sum_{m=1}^h m\, \lambda_{q,h}^{-m}} > 0$ (the Parry frequency of runs of length $\ge 2$);*
- *for $h = 1, q \ge 3$: $K_{q, 1, t} = \dfrac{t!}{\bigl((q-1)\,\frac{q-2}{q(q-1)}\bigr)^t} = t!\left(\frac{q}{q-2}\right)^t$.*

*Proof.* It suffices to exhibit an explicit statistic $M(x)$ on $S_q(n, h)$ such that: (a) $|D_t(x) \cap S_q(n-t, h)| \ge \binom{M(x)}{t}$ for every $x \in S_q(n, h)$, and (b) $M(x)/n$ concentrates exponentially around a strictly positive Parry mean $\mu_M > 0$. Once (a) and (b) hold, splitting $S_q(n, h) = G_n \cup B_n$ at $M(x) \ge (\mu_M - \varepsilon) n$ gives $|B_n| = O(\mu^n)$ with $\mu < \lambda_{q,h}$, while disjointness of $D_t(x) \cap S_q(n-t, h)$ on $G_n$ yields
$$|C| \;\le\; \frac{|S_q(n-t, h)|}{\binom{\lceil (\mu_M - \varepsilon) n \rceil}{t}} + |B_n| \;=\; \left(\frac{t!}{\lambda_{q,h}^t (\mu_M - \varepsilon)^t} + o(1)\right)\frac{|S_q(n, h)|}{n^t},$$
and letting $\varepsilon \downarrow 0$ yields the theorem.

- **Case 1 ($h \ge 2$, any $q \ge 2$):** Let $M(x) = |S_{\ge 2}(x)|$ be the number of runs of $x$ of length $\ge 2$. For any $t$-element subset $A \subseteq S_{\ge 2}(x)$, define $y_A \in D_t(x)$ by deleting one symbol from each run $R_i$ with $i \in A$. Because every run in $A$ had length $\ge 2$, every run of $y_A$ retains length $\ell'_i = \ell_i - \mathbf{1}_{i \in A} \in \{1, \dots, h\}$. Thus no runs vanish or merge, so $y_A \in S_q(n - t, h)$, and $y_A$ has the identical run-symbol sequence as $x$ with run-length vector $(\ell'_1, \dots, \ell'_r)$, which uniquely recovers $A$. Hence $A \mapsto y_A$ is injective, giving $|D_t(x) \cap S_q(n-t, h)| \ge \binom{|S_{\ge 2}(x)|}{t}$. Moreover, a run has length $\ge 2$ iff the run-length chain $M_{q,h}$ visits state $2$ during that run (which happens exactly once per run of length $\ge 2$). Tilting entry $(2, 1)$ of the primitive matrix $M_{q,h}$ by $e^{-\phi}$ gives exponential concentration of $|S_{\ge 2}(x)|/n$ around the strictly positive stationary probability $p_2(q, h) = u_2 v_2 / \sum_{r=1}^h u_r v_r > 0$.

- **Case 2 ($h = 1, q \ge 3$):** Fix symbol $0 \in \Sigma_q$ and split $x \in S_q(n, 1)$ at its occurrences of $0$: $x = w_0\, 0\, w_1\, 0 \cdots 0\, w_k$ where each $w_j \in (\Sigma_q \setminus \{0\})^*$. Let $M_0(x)$ be the number of blocks $w_j$ of length $\ge 2$. For any $t$-element subset $A$ of these blocks, define $y_A \in D_t(x)$ by deleting the **first symbol** of $w_j$ for each $j \in A$. Each shortened block $w'_j$ still has length $|w_j| - 1 \ge 1$, contains no $0$'s, and has no adjacent equal symbols; since no $0$ was deleted, $y_A = w'_0\, 0\, w'_1\, 0 \cdots 0\, w'_k \in S_q(n - t, 1)$. Splitting $y_A$ at its $0$'s recovers the length vector $(|w'_0|, \dots, |w'_k|)$ and hence $A$ uniquely. Thus $|D_t(x) \cap S_q(n-t, 1)| \ge \binom{M_0(x)}{t}$. Finally, $M_0(x)$ differs by at most $1$ from the count of contiguous triples `0ab` ($a \neq 0, b \notin \{0, a\}$) in $x$, which under the uniform Markov chain on $S_q(n, 1)$ is a primitive finite-memory count with strictly positive mean $\mu_M = \frac{1}{q} \cdot \frac{q-1}{q-1} \cdot \frac{q-2}{q-1} = \frac{q-2}{q(q-1)} > 0$ and exponential concentration. $\blacksquare$

*(Both injective lower bounds $\binom{|S_{\ge 2}(x)|}{t}$ and $\binom{M_0(x)}{t}$ were verified exhaustively with 0 violations at $t = 2, 3$ in `verify_constrained_bounds.py`.)*

### 3.3 GC-Content Window Extensions (Composition-Shift Lemma & Combined Bounds)

For DNA ($q = 4$, $\Sigma_4 = \{\mathsf{A}, \mathsf{C}, \mathsf{G}, \mathsf{T}\}$), let $w_{\mathrm{GC}}(x) := |\{i : x_i \in \{\mathsf{G}, \mathsf{C}\}\}|$ and define
$$S_4(n, h, [g_{\min}, g_{\max}]) \;:=\; \bigl\{x \in S_4(n, h) : g_{\min} \le w_{\mathrm{GC}}(x) \le g_{\max}\bigr\}.$$

**Proposition 3.3 (GC Composition-Shift & Combined Homopolymer + GC Capacity).**  
1. *(Composition-Shift Lemma)* *For every $t \ge 1$ and $x \in S_4(n, h, [g_{\min}, g_{\max}])$, every $y \in D_t(x)$ satisfies*
   $$y \;\in\; S_4\bigl(n - t,\, (t + 1)h,\, [\max(0, g_{\min} - t),\, \min(n - t, g_{\max})]\bigr).$$
2. *(Non-Asymptotic Safe-Deletion Bound, $t = 1, h \ge 2$)* *For every $h \ge 2$ and arbitrary window $[g_{\min}, g_{\max}]$, every single-indel code $C \subseteq S_4(n, h, [g_{\min}, g_{\max}])$ satisfies*
   $$\frac{|S_4(n, h, [g_{\min}, g_{\max}])|}{4n} \;\le\; \max |C| \;\le\; \frac{|S_4(n - 1, h, [\max(0, g_{\min} - 1),\, \min(n - 1, g_{\max})])|}{\lceil n / (h + 2) \rceil}.$$
3. *(Balanced GC Windows Preserve the Exact Asymptotic Constant $C^*_{4, h}$)* *For any $h \ge 1$ and any balanced GC fraction window $[\alpha n, \beta n]$ with $0 \le \alpha < \frac{1}{2} < \beta \le 1$ (e.g., standard $40\%$–$60\%$ DNA barcode filters),*
   $$|S_4(n, h, [\alpha n, \beta n])| \;=\; \bigl(1 - e^{-\Omega(n)}\bigr)\, |S_4(n, h)|,$$
   *and hence every single-indel code $C \subseteq S_4(n, h, [\alpha n, \beta n])$ satisfies the exact same asymptotic upper bound as in Theorem 2B:*
   $$\frac{1}{4}\frac{|S_4(n, h, [\alpha n, \beta n])|}{n} \;\le\; \max |C| \;\le\; \bigl(C^*_{4, h} + o(1)\bigr)\frac{|S_4(n, h, [\alpha n, \beta n])|}{n}.$$

*Proof.*  
(1) Deleting $t$ symbols removes between $0$ and $t$ symbols from $\{\mathsf{G}, \mathsf{C}\}$, so $g_{\min} - t \le w_{\mathrm{GC}}(y) \le g_{\max}$; combining with Lemma 3.1 gives (1).  
(2) The lower bound is Tenengolts's partition intersected with $S_4(n, h, [g_{\min}, g_{\max}])$. For the upper bound, every $x \in S_4(n, h, [g_{\min}, g_{\max}])$ has at least $\lceil n/(h+2) \rceil$ safe deletions in $S_4(n-1, h)$ by Lemma 2.1, and by (1) every such deletion has GC count in $[\max(0, g_{\min}-1), \min(n-1, g_{\max})]$.  
(3) By the automorphism swapping $\{\mathsf{A}, \mathsf{T}\} \leftrightarrow \{\mathsf{G}, \mathsf{C}\}$ on the primitive Markov chain for $S_4(n, h)$ (which tracks only run length and GC/AT class, a $2h$-state primitive chain), $w_{\mathrm{GC}}(x)/n$ has exact mean $\frac{1}{2}$ and exponential concentration around $\frac{1}{2}$ via Cramér tilting. Since $\alpha < \frac{1}{2} < \beta$, $|S_4(n, h) \setminus S_4(n, h, [\alpha n, \beta n])| = e^{-\Omega(n)} |S_4(n, h)|$. Because any code in $S_4(n, h, [\alpha n, \beta n])$ is also a code in $S_4(n, h)$, Theorem 2B gives $|C| \le (C^*_{4,h} + o(1)) |S_4(n, h)|/n = (C^*_{4,h} + o(1)) |S_4(n, h, [\alpha n, \beta n])|/n$. $\blacksquare$

---

## 4. Audit and Rigorous Fix of `prop:lp` (LP Dominance, `slcodes.tex` §5)

### 4.1 Three Issues Found in `slcodes.tex` L432–464

1. **Logical inversion in the proof of the restriction claim (L452–455, CRITICAL — matches `@claims-editor` M5):**  
   The draft reads: *"restricting to $S$ deletes hyperedges (primal variables) and possibly vertices; each surviving dual constraint is a sub-sum of an original satisfied constraint with nonnegative weights, hence still satisfied."*  
   - **Why this is wrong:** Each dual constraint is a **lower bound** $\sum_{y \in D_1(x)} w_y \ge 1$ with $w_y \ge 0$. Taking a strict *sub-sum* of a sum of nonnegative terms makes it **smaller**, NOT larger, so a sub-sum does **not** preserve $\ge 1$!
   - **Why the theorem statement IS true:** Because the vertex set of $H(S)$ is $D_1(S) = \bigcup_{x \in S} D_1(x)$, for every surviving hyperedge $x \in S$, **every** vertex $y \in D_1(x)$ remains in $D_1(S)$. Thus no vertex of any surviving hyperedge is deleted; each surviving dual constraint $\sum_{y \in D_1(x)} w_y \ge 1$ is **identical** (not a strict sub-sum) to its unconstrained counterpart! Meanwhile, the deleted vertices $y \in \Sigma_q^{n-1} \setminus D_1(S)$ appear in no surviving constraint and dropping their nonnegative weights only **improves** (weakly decreases) the dual objective $\sum_{y \in D_1(S)} w_y \le \sum_{y \in \Sigma_q^{n-1}} w_y$.

2. **Redundant primal constraint $c_x \le 1$ and dual feasibility of typicality-split bounds (L436–449):**  
   - For $1 \le t \le n$, every hyperedge $D_t(x)$ is nonempty ($|D_t(x)| \ge 1$), so $\sum_{x: y \in D_t(x)} c_x \le 1$ with $c_x \ge 0$ automatically implies $c_x \le 1$. Thus the primal optimum $\nu^*_t(S)$ equals the pure fractional transversal (covering) LP
     $$\tau^*_t(S) \;=\; \min\Bigl\{\sum_{y \in D_t(S)} w_y \;:\; \sum_{y \in D_t(x)} w_y \ge 1\;\;\forall x \in S,\;\; w_y \ge 0\Bigr\},$$
     as well as the extended dual $\min\bigl\{\sum_{y \in D_t(S)} w_y + \sum_{x \in S} z_x : \sum_{y \in D_t(x)} w_y + z_x \ge 1\;\forall x \in S,\; w_y, z_x \ge 0\bigr\}$ arising when $c_x \le 1$ is kept explicitly.
   - **Why this matters for Levenshtein (1966) and Theorem 2B:** The draft cites Levenshtein (1966) as a dual-feasible point without explaining the exception set $B$ in a typicality split $S = G \cup B$ giving $|C| \le |V'|/r + |B|$. In the extended dual, setting $w_y = 1/r$ on $V'$ and $z_x = 1$ on $B$ (equivalently, in $\tau^*_t(S)$, bumping $w_{y_x}$ by $+1$ at one arbitrary $y_x \in D_t(x)$ for each $x \in B$) produces an explicit dual-feasible solution of objective at most $|V'|/r + |B|$. Thus $\nu^*_t(S)$ rigorously dominates Levenshtein (1966), Kulkarni–Kiyavash (2013), Fazeli–Vardy–Yaakobi (2015), AND our Theorems 2A, 2B, and 3.2!

3. **General-$t$ scope mismatch (L432 vs L462):**  
   Lines 432–449 state $H(S)$ and `prop:lp` only for $D_1(S)$ ($t = 1$), whereas line 462 immediately invokes $\nu^*$ for $t \ge 2$ (Table 1). Formulating $H_t(S)$ with hyperedges $D_t(x)$ for any $1 \le t \le n$ fixes this cleanly with zero extra complexity.

### 4.2 Ready-to-Use Replacement Text for `slcodes.tex` §5 (`prop:lp`)

```latex
For any $1 \le t \le n$ and constrained ambient set $S \subseteq \Sig_q^n$,
let $H_t(S)$ be the hypergraph with vertex set $D_t(S) = \bigcup_{x \in S} D_t(x)
\subseteq \Sig_q^{n-t}$ and one nonempty hyperedge $D_t(x)$ per $x \in S$.
A $t$-indel-correcting code in $S$ is a matching of $H_t(S)$, so every such
code satisfies $|C| \le \nu^*_t(S)$, where
\[
  \nu^*_t(S)
  \;=\; \max\Bigl\{\sum_{x \in S} c_x \;:\;
        \sum_{x \in S :\, y \in D_t(x)} c_x \le 1\;\;\forall y \in D_t(S),\;\;
        c_x \ge 0\Bigr\}
\]
(note $c_x \le 1$ is implied automatically since $|D_t(x)| \ge 1$). By strong LP
duality, $\nu^*_t(S)$ equals the fractional transversal number
\[
  \tau^*_t(S)
  \;=\; \min\Bigl\{\sum_{y \in D_t(S)} w_y \;:\;
        \sum_{y \in D_t(x)} w_y \ge 1\;\;\forall x \in S,\;\;
        w_y \ge 0\Bigr\}.
\]

\begin{proposition}[LP dominance, constrained, all $t$]
\label{prop:lp}
For every $1 \le t \le n$ and $S \subseteq \Sig_q^n$, $\nu^*_t(S)$ is at most
every upper bound obtained from a feasible solution of the dual covering LP
$\tau^*_t(S)$, as well as every typicality-split bound of the form
$|V'|/r + |B|$ where $S = G \cup B$ and $|D_t(x) \cap V'| \ge r$ for all
$x \in G$. In particular, $\nu^*_t(S)$ dominates the constrained and
unconstrained bounds of Kulkarni--Kiyavash~\cite{kulkarni2013},
Fazeli--Vardy--Yaakobi~\cite{fazeli2015}, Levenshtein~\cite{levenshtein1966},
and Theorems~\ref{thm:safe-elem}--\ref{thm:safe-asymp}. Moreover, any
dual-feasible weighting $w$ for $H_t(\Sig_q^n)$ remains dual-feasible when
restricted to $D_t(S)$, with objective $\sum_{y \in D_t(S)} w_y \le
\sum_{y \in \Sig_q^{n-t}} w_y$.
\end{proposition}

\begin{proof}
The first claim is weak LP duality ($\nu^*_t(S) \le \sum_{y \in D_t(S)} w_y$ for
every dual-feasible $w$). For a typicality-split bound $|V'|/r + |B|$, pick one
arbitrary $y_x \in D_t(x)$ for each $x \in B$ (possible since $|D_t(x)| \ge 1$)
and set $w_y = \tfrac{1}{r}\mathbf{1}_{y \in V'} + |\{x \in B : y_x = y\}|$;
then $\sum_{y \in D_t(x)} w_y \ge 1$ holds for every $x \in G$ (via $V'$) and
every $x \in B$ (via $y_x$), with objective $\sum_y w_y = |V'|/r + |B|$.
Finally, if $w$ is dual-feasible for $H_t(\Sig_q^n)$ and $w|_S$ is its
restriction to $D_t(S)$, then for every $x \in S$ we have $D_t(x) \subseteq
D_t(S)$ by definition of $D_t(S)$; hence no vertex of any surviving hyperedge
is removed, so each surviving constraint $\sum_{y \in D_t(x)} w_y \ge 1$ is
\emph{identical} to the original satisfied constraint, while omitting the
nonnegative terms $w_y$ for $y \notin D_t(S)$ weakly decreases the objective.
\end{proof}
```

---

## 5. Checklist of Required Manuscript Edits for `@claims-editor`

1. **`slcodes.tex` Abstract & §1 (Contributions item 4):** Replace the old Theorem 2 / Corollary 1 summary with Theorem 2A (non-asymptotic safe-deletion bound $|C| \le |S_q(n-1, h)| / \lceil n/(h+2) \rceil$ for $h \ge 2$), Theorem 2B (exact LP limit $C^*_{q,h} = 1/(q - 1 - p_h)$ and corrected Corollary 1 for all $(q, h) \neq (2, 1)$), and Remark 1.2 noting the $(q, h) = (2, 1)$ degeneracy.
2. **`slcodes.tex` §4:**
   - Clean up recurrence wording at L392–396 (integer transfer matrix $M_{q,h}$).
   - Keep old Theorem 2 as a remark/motivating lemma (or note explicitly why $D_1(S_q(n, h)) \subseteq S_q(n-1, 2h)$ cannot prove $\Theta(|S_q(n,h)|/n)$ because $\lambda_{q,2h} > \lambda_{q,h}$ strictly, Prop. 1.1).
   - Insert Lemma 2.1 + Theorem 2A ($h \ge 2$ non-asymptotic), Lemma 2.2 ($h = 1$ binomial), Lemma 2.3 (exact vertex degrees), and Theorem 2B (tilted transfer matrix + exact LP limit $C^*_{q,h}$ + fixed Corollary 1 for $(q,h) \neq (2,1)$).
   - Add Lemma 3.1 + Theorem 3.2 ($t \ge 2$ constrained $O(|S_q(n,h)|/n^t)$ packing bound) and Proposition 3.3 (GC composition-shift & combined bounds).
3. **`slcodes.tex` §5 (`prop:lp`):** Replace L432–456 with the fixed general-$t$ statement and proof in §4.2 above (fixing the inverted "sub-sum" argument and rigorously covering typicality-split bounds).
4. **`slcodes.tex` §6 (Discussion Open Problems (iii)–(iv)) & §7 (Claim Inventory) & `CLAIMS.md` / `THEORETICAL_PROBLEMS.md` P4:**
   - Replace `verify.py` reference with `new_checks_2026-11-21/verify_constrained_bounds.py` + `result_constrained_bounds.json`.
   - Update P4: P4(a) is now resolved to the exact LP-optimal constant $C^*_{q,h} = 1/(q-1-p_h)$ (leaving only the constant gap $q C^*_{q,h}$ between the Tenengolts lower bound $1/q$ and the exact LP ceiling $C^*_{q,h}$, e.g. $1.415\times$ at $q=4, h=2$); P4(b) ($O(|S_q(n,h)|/n^t)$ for $t \ge 2$) and P4(c) (GC composition-shift + balanced GC windows) are now proved!
