# General-$t$ Constrained Levenshtein Extensions on $S_q(n, h)$: Sharp Upper Bounds, Exact $t$-Deletion LP Limits, Constrained GV/Shearer Lower Bounds, and Non-Binary Single-Indel Literature Audit

**Owner:** `@levenshtein-constrained`  
**Backing verification script & JSON checkpoint:**
- [`verify_levenshtein_extensions.py`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/verify_levenshtein_extensions.py) (pure Python 3.12 stdlib, import-safe)
- [`result_levenshtein_extensions.json`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/result_levenshtein_extensions.json) (all assertions passed in 9.092s)

> **Epistemic caveat:** All pen-and-paper proofs below have been audited line-by-line under adversarial referee checks and exhaustively corroborated on finite regimes by `verify_levenshtein_extensions.py` (exit code `0`), but still require independent human mathematician referee review prior to publication.

---

## 0. Executive Summary & Epistemic Status

This document resolves the general-$t$ homopolymer-constrained Levenshtein capacity problem (Open Problem (iii) of `project_files/slcodes.tex`, extending classical Levenshtein 1966, Theorem 2B of [THEORY_CONSTRAINED_PROOFS.md](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/THEORY_CONSTRAINED_PROOFS.md), and Alon–Bourla–Graham–He–Kravitz 2024 / Theorem H.3 of [THEORY_ASYMPTOTICS.md](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/THEORY_ASYMPTOTICS.md)) to **all** $(q, h) \neq (2, 1)$ and **every** fixed $t \ge 1$, and delivers an honest literature and computational audit of the remaining $1/q$ vs.\ $1/(q-1)$ constant gap for $q \ge 3$ single-indel codes.

| Result | Statement Summary | Status | Scope | Backing Evidence |
|---|---|---|---|---|
| **Lemma 1.1** (Safe Distance-3 $t$-Del LB & $d=2$ Falsification) | $\|D_t(x)\cap S_q(n-t,h)\| \ge \binom{r_{\mathrm{safe}}(x) - 2(t-1)}{t}$; $d=3$ is sharp for $h \ge 2$ (both map and numeric $d=2$ fail at $x=01010$ / $010101$), while $d=2$ suffices at $h=1$ | `PROVED` + `VERIFIED` | All $q \ge 2, h \ge 1, t \ge 1, n \ge t$; 56,434 exhaustive checks ($q\in\{2,3,4\}, h\in\{1,2,3\}, t\le 4$, 0 viol.) | §1.1; `result_levenshtein_extensions.json["safe_t_deletion_bounds"]` |
| **Lemma 1.2 & 1.3** (Safe $t$-Del UB, $m_h$ Stability, & Constrained $t$-Ins Degrees) | $\|D_t(x)\cap S_q(n-t,h)\| \le \binom{r_{\mathrm{safe}}(x)}{t} + 3(t-1)\binom{r(x)+t-2}{t-1}$; $m_h(y) \ge m_h(x) - t$ on safe $y$; $\|I_t(y)\cap S_q(n,h)\| \le \frac{((q-1)(n-t)-\max(0,m_h(y)-1))^t}{t!} + O_{q,h,t}(n^{t-1})$ on safe $y$ and $O_{q,h,t}(n^{t-1})$ on merged $y$ | `PROVED` + `VERIFIED` | All $q \ge 2, h \ge 1, t \ge 1$; 227,169 $m_h$ pairs, 2,493 safe & 1,338 merged vertices at $t\in\{2,3\}$ (0 viol.) | §1.2–§1.3; `result_levenshtein_extensions.json["t_insertion_degrees_and_mh"]` |
| **Theorem 1.4** (Sharp Constrained $t$-Del UB, Elementary $h\ge 2$ UB, & Exact $t$-Del LP Limit) | For all $(q,h)\ne(2,1)$ and fixed $t\ge 1$: $\lim_{n\to\infty}\frac{n^t\,\nu^*_t(S_q(n,h))}{|S_q(n,h)|} = \lim_{n\to\infty}\frac{n^t\,\nu^*_{t,\mathrm{safe}}(S_q(n,h))}{|S_q(n,h)|} = t!(C^*_{q,h})^t = \frac{t!}{(q-1-p_h)^t}$; certified non-asymptotic Cramér bound; elementary $h\ge 2$ bound $\frac{|S_q(n-t,h)|}{\binom{\lceil n/(h+2)\rceil - 2(t-1)}{t}}$ | `PROVED` + `VERIFIED` | All $(q,h)\ne(2,1), t\ge 1$; corroborated by 26 exact $t=2$ constrained LPs (symmetry-reduced & unreduced cross-checked) | §1.4–§1.5; `result_levenshtein_extensions.json["small_n_t2_constrained_lps"]` |
| **Theorem 2.1** (Sharp Constrained GV Lower Bounds) | Explicit Parry substitution mean $\mu_{\mathrm{sub}}(q,h)$; $A_t^{\mathrm{del}}(S_q(n,h)) \ge (1-o(1))\frac{(t!)^2\lambda_{q,h}^t}{\bar{d}_0^{2t}}\frac{|S_q(n,h)|}{n^{2t}}$ and $A_t^{\mathrm{edit}}(S_q(n,h)) \ge (1-o(1))(K^{\mathrm{edit}}_{q,h,t})^{-1}\frac{|S_q(n,h)|}{n^{2t}}$ (recovering Levenshtein 1966 as $h\to\infty$) | `PROVED` + `VERIFIED` | All $(q,h)\ne(2,1), t\ge 1$; $\mu_{\mathrm{sub}}$ verified identically by BF & exact DP at $n=200$ (err $\le 0.0067$) | §2.1–§2.2; `result_levenshtein_extensions.json["parry_mu_sub_and_gv_bounds"]` |
| **Theorem 2.2** (Constrained Local Sparsity + Shearer 1983) | $\bar{T}(G_{2t}(S_q(n,h))) = O_{q,h,t}(n^{4t-1}\ln n) \implies A_t^{\mathrm{del}}(S_q(n,h)) \ge A_t^{\mathrm{edit}}(S_q(n,h)) = \Omega_{q,h,t}(\frac{|S_q(n,h)|\ln n}{n^{2t}})$, beating constrained GV by $\Omega(\ln n)$ | `PROVED` + `VERIFIED` | All $(q,h)\ne(2,1), t\ge 1$; empirical sparsity decay tables on 20 $(q,h,n)$ regimes | §2.3; `result_levenshtein_extensions.json["constrained_local_sparsity"]` |
| **Section 3** ($q \ge 3$ Single-Indel Literature & D-VT Audit) | Closing the $1/q$ vs.\ $1/(q-1)$ constant gap remains **open even unconstrained ($h=\infty$)**; Nguyen–Cai–Siegel (2024) D-VT codes improve encoders but have $qn$ cosets with `max/avg = 1.000073` on $S_4(12, 2)$ | `VERIFIED` | Literature audit (1966–2025) + exact D-VT DP up to $n=12$ ($14.98\times 10^6$ strings) | §3; `result_levenshtein_extensions.json["dvt_constrained_audit"]` |

**Notation.** We inherit all notation from `THEORY_CONSTRAINED_PROOFS.md`: $\Sigma_q = \{0, \dots, q-1\}$, $S_q(n, h) \subseteq \Sigma_q^n$ is the set of $q$-ary strings with maximum run length $\le h$, $\lambda_{q,h}$ is the Perron–Frobenius spectral radius of $M_{q,h}$ (strictly $> 1$ iff $(q, h) \neq (2, 1)$), $p_h(q, h) = \bigl(\sum_{m=1}^h m\lambda_{q,h}^{h-m}\bigr)^{-1}$, $\bar{d}_0(q, h) = q - 1 - p_h(q, h)$, $\mu_{\mathrm{safe}}(q, h) = \bar{d}_0(q, h) / \lambda_{q, h}$, and $C^*_{q, h} = 1/\bar{d}_0(q, h)$. For $x \in S_q(n, h)$, $r(x)$ is the number of maximal runs, $r_{\mathrm{safe}}(x) = |D_1(x) \cap S_q(n-1, h)|$ is the number of safe runs, and $m_h(x)$ is the number of runs of length exactly $h$. We write $A_t^{\mathrm{del}}(S_q(n, h))$ for the maximum size of a $t$-indel-correcting code $C \subseteq S_q(n, h)$ ($D_t(u) \cap D_t(v) = \emptyset$), $A_t^{\mathrm{edit}}(S_q(n, h))$ for the maximum size of a $t$-edit-correcting code ($d_L(u, v) \ge 2t + 1$), $\nu^*_t(S_q(n, h))$ for the fractional matching optimum of the full $t$-deletion hypergraph $H_t(S_q(n, h))$ (vertices $D_t(S_q(n, h))$), and $\nu^*_{t, \mathrm{safe}}(S_q(n, h))$ for the fractional matching optimum restricted to safe vertices $S_q(n - t, h)$. We use the standard binomial convention $\binom{M}{t} = 0$ for $t \ge 1$ and $M < t$.

---

## 1. Sharp Constrained $t$-Deletion Upper Bound & Exact $t$-Deletion LP Limit

### 1.1 Safe Distance-3 $t$-Deletion Ball Lower Bound (and Sharpness vs.\ Distance 2)

Let $x \in S_q(n, h)$ have maximal run decomposition $x = a_1^{\ell_1} a_2^{\ell_2} \cdots a_r^{\ell_r}$ ($a_i \neq a_{i+1}$, $1 \le \ell_i \le h$). Recall from `THEORY_CONSTRAINED_PROOFS.md` §2 that run $i \in \{1, \dots, r\}$ is **safe** ($i \in S_{\mathrm{safe}}(x)$, $|S_{\mathrm{safe}}(x)| = r_{\mathrm{safe}}(x)$) iff deleting one symbol from run $i$ keeps the string in $S_q(n - 1, h)$, i.e., **not** ($2 \le i \le r - 1$, $\ell_i = 1$, $a_{i-1} = a_{i+1}$, and $\ell_{i-1} + \ell_{i+1} \ge h + 1$). For any subset $A \subseteq \{1, \dots, r\}$ of size $t$, let
$$y_A \;:=\; \prod_{j=1}^{r} s_j(A), \qquad s_j(A) \;:=\; a_j^{\ell_j - \mathbf{1}_{j \in A}} \;\in\; D_t(x)$$
denote the string obtained by deleting one symbol from each run $j \in A$.

**Lemma 1.1 (Safe Distance-3 $t$-Deletion Ball Lower Bound).**
*For every $q \ge 2$, $h \ge 1$, $t \ge 1$, $n \ge t$, and every $x \in S_q(n, h)$:*
1. *(Distance-2 injectivity)* *The map $A \mapsto y_A$ is **injective** on the family of all $t$-subsets $A = \{i_1 < \dots < i_t\} \subseteq \{1, \dots, r(x)\}$ satisfying pairwise spacing $i_{k+1} - i_k \ge 2$ ($1 \le k \le t - 1$).*
2. *(Distance-3 safe membership)* *If $A \subseteq S_{\mathrm{safe}}(x)$ satisfies pairwise spacing $i_{k+1} - i_k \ge 3$ ($1 \le k \le t - 1$), then $y_A \in S_q(n - t, h)$. (When $h = 1$, spacing $i_{k+1} - i_k \ge 2$ already implies $y_A \in S_q(n - t, 1)$.)*
3. *(Universal lower bound)* *Consequently,*
   $$\bigl|D_t(x) \cap S_q(n - t, h)\bigr| \;\ge\; \binom{r_{\mathrm{safe}}(x) - 2(t - 1)}{t}$$
   *(and at $h = 1$, $|D_t(x) \cap S_q(n - t, 1)| \ge \binom{r_{\mathrm{safe}}(x) - (t - 1)}{t}$).*

*Proof.*
1. Suppose $A \neq B$ are two distinct $t$-subsets of $\{1, \dots, r\}$ with pairwise spacing $\ge 2$. Let $i := \min(A \triangle B)$ be the smallest run index where $A$ and $B$ differ; by symmetry assume $i \in A \setminus B$. Then $A \cap \{1, \dots, i - 1\} = B \cap \{1, \dots, i - 1\}$, so the prefix $P := \prod_{j=1}^{i-1} s_j(A) = \prod_{j=1}^{i-1} s_j(B)$ is identical in $y_A$ and $y_B$. Moreover, $i < r$: if $i = r$, then agreeing on $\{1, \dots, r-1\}$ while $r \in A \setminus B$ would force $|A| = |B| + 1$, contradicting $|A| = |B| = t$. Because $i \in A$ and $A$ has spacing $\ge 2$, we have $i + 1 \notin A$, so $s_{i+1}(A) = a_{i+1}^{\ell_{i+1}}$ is nonempty ($\ell_{i+1} \ge 1$). Thus immediately after $P$, the string $y_B$ begins with $a_i^{\ell_i}$ (since $i \notin B$), whereas $y_A$ begins with $a_i^{\ell_i - 1} a_{i+1}^{\ell_{i+1}}$. Looking at the $(|P| + \ell_i)$-th symbol (1-indexed), $y_B$ has $a_i$ while $y_A$ has $a_{i+1} \neq a_i$. Hence $y_A \neq y_B$.

2. Let $A = \{i_1 < \dots < i_t\} \subseteq S_{\mathrm{safe}}(x)$ have $i_{k+1} - i_k \ge 3$ for all $1 \le k \le t - 1$. In $y_A = \prod_{j=1}^r s_j(A)$, a block $s_j(A)$ is empty ($\varepsilon$) only if $j \in A$ and $\ell_j = 1$. Consider any such deleted length-$1$ run $i \in A$. Because $A$ has pairwise spacing $\ge 3$:
   - Neither $i - 1$ nor $i + 1$ lies in $A$, so $s_{i-1}(A) = a_{i-1}^{\ell_{i-1}}$ (if $i \ge 2$) and $s_{i+1}(A) = a_{i+1}^{\ell_{i+1}}$ (if $i \le r - 1$) are nonempty with their original lengths $\ell_{i-1}, \ell_{i+1}$.
   - Neither $i - 2$ nor $i + 2$ lies in $A$, so $s_{i-2}(A)$ (if $i \ge 3$) and $s_{i+2}(A)$ (if $i \le r - 2$) are also nonempty, with symbols $a_{i-2} \neq a_{i-1}$ and $a_{i+2} \neq a_{i+1}$.
   Consequently, if $2 \le i \le r - 1$ and $a_{i-1} = a_{i+1}$, then $s_{i-1}(A)$ and $s_{i+1}(A)$ merge **exclusively with each other** into a maximal run of $y_A$ of length $\ell_{i-1} + \ell_{i+1} \le h$ (because $i \in S_{\mathrm{safe}}(x)$). No three nonempty blocks can ever merge, and every unmerged nonempty block $s_j(A)$ has length $\le \ell_j \le h$. Thus $y_A \in S_q(n - t, h)$. (When $h = 1$, a safe interior run $i$ satisfies $a_{i-1} \neq a_{i+1}$ since $1 + 1 > 1$, so deleting $i$ never merges $i-1$ and $i+1$; hence spacing $\ge 2$ keeps $s_{i-1}(A), s_{i+1}(A)$ nonempty with $a_{i-1} \neq a_{i+1}$, giving $y_A \in S_q(n - t, 1)$.)

3. Write $S_{\mathrm{safe}}(x) = \{u_1 < u_2 < \dots < u_m\}$ where $m := r_{\mathrm{safe}}(x)$. If $m < 3t - 2$, then $\binom{m - 2(t-1)}{t} = 0$ and the bound holds trivially. Otherwise, any $t$-tuple $1 \le j_1 < \dots < j_t \le m$ with $j_{k+1} - j_k \ge 3$ maps to $A = \{u_{j_1}, \dots, u_{j_t}\} \subseteq S_{\mathrm{safe}}(x)$ satisfying $u_{j_{k+1}} - u_{j_k} \ge j_{k+1} - j_k \ge 3$. Setting $j'_k := j_k - 2(k - 1)$ yields a bijection with strictly increasing $t$-tuples $1 \le j'_1 < \dots < j'_t \le m - 2(t - 1)$, of which there are $\binom{m - 2(t-1)}{t}$. By (1) and (2), these yield $\binom{m - 2(t-1)}{t}$ distinct elements of $D_t(x) \cap S_q(n - t, h)$. (At $h = 1$, setting $j'_k := j_k - (k - 1)$ counts spacing-$\ge 2$ subsets as $\binom{m - (t-1)}{t}$.) $\blacksquare$

**Falsification Ladder — Why Spacing $d = 3$ Is Strictly Sharp for All $h \ge 2$:**
Exhaustive testing in `verify_levenshtein_extensions.py` (`56,434` string-$t$ checks across $q \in \{2, 3, 4\}$, $h \in \{1, 2, 3\}$, $t \in \{1, 2, 3, 4\}$) yielded **0 failures** of Lemma 1.1 ($d = 3$ injectivity, membership, and numerical inequality, plus $h = 1, d = 2$) while exposing two sharp failure mechanisms at $d = 2$ for $h \ge 2$:
1. **Map-level chained-merge failure ($d = 2$ escapes $S_q(n - t, h)$):** Deleting two safe length-$1$ runs at distance $2$ can chain through a shared middle run to exceed $h$. Minimal witnesses (`result_levenshtein_extensions.json["safe_t_deletion_bounds"]["d2_map_escapes_minimal_witnesses"]`):
   - $q \ge 2, h = 2, n = 5, t = 2$: $x = \texttt{01010}$ has all $5$ runs safe, and $A = \{2, 4\}$ (spacing $2$) yields $y_A = \texttt{000} \notin S_q(3, 2)$.
   - $q \ge 2, h = 3, n = 6, t = 2$: $x = \texttt{001010}$ has all $5$ runs safe, and $A = \{2, 4\}$ (spacing $2$) yields $y_A = \texttt{0000} \notin S_q(4, 3)$.
2. **Numerical inequality failure at $d = 2$:** Even the raw inequality $|D_t(x) \cap S_q(n - t, h)| \ge \binom{r_{\mathrm{safe}}(x) - (t-1)}{t}$ is **false** for $h = 2$ across all $q \ge 2$ and $t \in \{2, 3, 4\}$ (`d2_numeric_ineq_minimal_witnesses`):
   - $h = 2, t = 2, n = 6$: $x = \texttt{010101}$ has $r_{\mathrm{safe}}(x) = 6$, $|D_2(x) \cap S_q(4, 2)| = 9 < 10 = \binom{6 - 1}{2}$ (two length-$4$ subsequences, $\texttt{0001}$ and $\texttt{0111}$, exceed $h = 2$), while $\binom{6 - 2}{2} = 6 \le 9$.
   - $h = 2, t = 3, n = 8$: $x = \texttt{01010101}$ has $r_{\mathrm{safe}}(x) = 8$, $|D_3(x) \cap S_q(5, 2)| = 16 < 20 = \binom{6}{3}$ (while $\binom{4}{3} = 4 \le 16$).
   - $h = 2, t = 4, n = 10$: $x = \texttt{0101010101}$ has $r_{\mathrm{safe}}(x) = 10$, $|D_4(x) \cap S_q(6, 2)| = 26 < 35 = \binom{7}{4}$ (while $\binom{4}{4} = 1 \le 26$).

---

### 1.2 Matching Safe $t$-Deletion Ball Upper Bound and $m_h$ Stability

**Lemma 1.2 (Safe $t$-Deletion Ball Upper Bound & $m_h$-Stability).**
*For every $q \ge 2$, $h \ge 1$, $t \ge 1$, $n \ge t$, and $x \in S_q(n, h)$:*
1. *(Safe ball upper bound)*
   $$\bigl|D_t(x) \cap S_q(n - t, h)\bigr| \;\le\; \binom{r_{\mathrm{safe}}(x)}{t} + 3(t - 1)\binom{r(x) + t - 2}{t - 1}.$$
2. *(Stability of length-$h$ run count)* *For every $y \in D_t(x) \cap S_q(n - t, h)$,*
   $$m_h(y) \;\ge\; m_h(x) - t.$$

*Proof.*
1. Every $y \in D_t(x)$ is obtained by choosing a $t$-multiset $M = \{1 \le i_1 \le \dots \le i_t \le r(x)\}$ of run indices (with multiplicity at most $\ell_i$) and deleting one symbol from each run in $M$.
   - If $i_{k+1} - i_k \ge 3$ for all $1 \le k \le t - 1$, then as in Lemma 1.1(2) each deletion $i_k$ acts on an untouched triple $\{i_k - 1, i_k, i_k + 1\}$. If any $i_k \notin S_{\mathrm{safe}}(x)$, then $2 \le i_k \le r - 1$, $\ell_{i_k} = 1$, $a_{i_k-1} = a_{i_k+1}$, and $\ell_{i_k-1} + \ell_{i_k+1} \ge h + 1$, so $y$ contains $a_{i_k-1}^{\ell_{i_k-1} + \ell_{i_k+1}}$ and $y \notin S_q(n - t, h)$. Hence every such $y \in D_t(x) \cap S_q(n - t, h)$ arises from a $t$-subset of $S_{\mathrm{safe}}(x)$, giving at most $\binom{r_{\mathrm{safe}}(x)}{t}$ strings.
   - Otherwise ($t \ge 2$), let $k \in \{1, \dots, t - 1\}$ be the smallest index with $\delta := i_{k+1} - i_k \in \{0, 1, 2\}$. Removing one copy of $i_{k+1}$ produces a $(t - 1)$-multiset $M'$ of $\{1, \dots, r(x)\}$ (at most $\binom{r(x) + t - 2}{t - 1}$ choices) whose $k$-th sorted element is $i_k$, and $(M', k, \delta)$ uniquely reconstructs $M$. Thus at most $3(t - 1)\binom{r(x) + t - 2}{t - 1}$ clustered multisets exist.
2. Fix a set $D \subseteq \{1, \dots, n\}$ of $|D| = t$ deleted positions producing $y \in D_t(x) \cap S_q(n - t, h)$. At least $m_h(x) - t$ of the $m_h(x)$ length-$h$ runs of $x$ are disjoint from $D$. Each untouched length-$h$ run $R = a^h$ survives as $h$ contiguous copies of $a$ in $y$, hence lies inside a maximal run of $a$ in $y$ of length $L \ge h$. Since $y \in S_q(n - t, h)$ forces $L \le h$, we must have $L = h$; distinct untouched length-$h$ runs of $x$ consist of disjoint sets of surviving positions and therefore map to distinct length-$h$ runs of $y$. Thus $m_h(y) \ge m_h(x) - t$. $\blacksquare$

*(Verified exhaustively with **0 violations** across 56,434 checks for part (1) and 227,169 $(x, y)$ pairs for part (2).)*

---

### 1.3 Greedy Leftmost Embedding & Exact-Order Constrained $t$-Insertion Degrees

To prove the matching lower bound on $\nu^*_t(S_q(n, h))$, we upper-bound the vertex degrees $\deg_{S_q(n, h)}(y) = |I_t(y) \cap S_q(n, h)|$ for **both** safe vertices $y \in S_q(n - t, h)$ and merged vertices $y \in D_t(S_q(n, h)) \setminus S_q(n - t, h)$.

**Lemma 1.3 (Constrained $t$-Insertion Degree Bounds — Safe and Merged Vertices).**
*Let $q \ge 2$, $h \ge 1$, $t \ge 1$, and $n > t$. Recall Levenshtein's exact unconstrained $t$-insertion ball size $|I_t(y)| = \sum_{j=0}^t \binom{n}{j}(q - 1)^j$ for every $y \in \Sigma_q^{n - t}$.*
1. *(Safe vertices)* *For every $y \in S_q(n - t, h)$,*
   $$\bigl|I_t(y) \cap S_q(n, h)\bigr| \;\le\; \frac{\bigl((q - 1)(n - t) - \max(0, m_h(y) - 1)\bigr)^t}{t!} + N_{\mathrm{multi}}(q, n, t) + (t - 1) h (q - 1)^t \binom{n - t}{t - 1},$$
   *where $N_{\mathrm{multi}}(q, n, t) := \sum_{j=0}^t \binom{n}{j}(q - 1)^j - \binom{n - t}{t}(q - 1)^t = O_{q, t}(n^{t - 1})$. In particular,*
   $$\bigl|I_t(y) \cap S_q(n, h)\bigr| \;\le\; \frac{\bigl((q - 1)n - m_h(y) + 1\bigr)^t}{t!} + O_{q, h, t}(n^{t - 1}).$$
2. *(Merged vertices)* *Every $y \in D_t(S_q(n, h)) \setminus S_q(n - t, h)$ has maximum run length $\ell \in [h + 1, (t + 1)h]$, and*
   $$\bigl|I_t(y) \cap S_q(n, h)\bigr| \;\le\; (\ell - 1)(q - 1)\sum_{j=0}^{t - 1} \binom{n}{j}(q - 1)^j \;\le\; \bigl((t + 1)h - 1\bigr)(q - 1)\sum_{j=0}^{t - 1} \binom{n}{j}(q - 1)^j \;=\; O_{q, h, t}(n^{t - 1}).$$

*Proof.*
1. **Greedy leftmost embedding bijection:** Fix $y = y_1 \dots y_{n - t} \in S_q(n - t, h)$. For each $x = x_1 \dots x_n \in I_t(y)$, define its greedy leftmost subsequence indices recursively by $p_1 := \min\{j \ge 1 : x_j = y_1\}$ and $p_k := \min\{j > p_{k-1} : x_j = y_k\}$ ($2 \le k \le n - t$). Splitting $x$ at $(p_1, \dots, p_{n-t})$ writes $x = w_0\, y_1\, w_1\, y_2 \cdots y_{n - t}\, w_{n - t}$ with $\sum_{i=0}^{n-t} |w_i| = t$. By definition of greedy leftmost matching, $x \leftrightarrow (w_0, \dots, w_{n-t})$ is a bijection between $I_t(y)$ and tuples satisfying $w_i \in (\Sigma_q \setminus \{y_{i+1}\})^*$ for $0 \le i \le n - t - 1$, $w_{n-t} \in \Sigma_q^*$, and $\sum_{i=0}^{n-t} |w_i| = t$. (Indeed, the generating function in $z = \sum |w_i|$ is $(1 - (q-1)z)^{-(n-t)}(1 - qz)^{-1} = \sum_{k \ge 0} z^k (1 - (q-1)z)^{-(n-t+1+k)}$, whose $[z^t]$ coefficient equals $\sum_{j=0}^t \binom{n}{j}(q - 1)^j = |I_t(y)|$.)

   Partition $I_t(y)$ into three disjoint subsets of tuples $(w_0, \dots, w_{n-t})$:
   - **Non-simple tuples** ($|w_{n-t}| \ge 1$, or $|w_i| \ge 2$ for some $i \le n - t - 1$): since the complementary set of **simple tuples** ($|w_{n-t}| = 0$ and $|w_i| \in \{0, 1\}$ for all $0 \le i \le n - t - 1$) has exact cardinality $\binom{n - t}{t}(q - 1)^t$, the exact number of non-simple tuples is $N_{\mathrm{multi}}(q, n, t) = |I_t(y)| - \binom{n-t}{t}(q - 1)^t = O_{q, t}(n^{t - 1})$ (the leading $\frac{(q-1)^t}{t!} n^t$ terms cancel identically).
   - **Clustered simple tuples** (simple tuples whose $t$ active slots $I = \{i_1 < \dots < i_t\} \subseteq \{0, \dots, n - t - 1\}$ satisfy $i_{k+1} - i_k \le h$ for some $1 \le k \le t - 1$): letting $k$ be the smallest such index, removing $i_{k+1}$ leaves a $(t - 1)$-subset $I'$ (at most $\binom{n - t}{t - 1}$ choices) with $i_{k+1} - i_k \in \{1, \dots, h\}$, giving at most $(t - 1) h \binom{n - t}{t - 1}(q - 1)^t$ clustered simple tuples.
   - **Well-separated simple tuples** (simple tuples with $i_{k+1} - i_k \ge h + 1$ for all $1 \le k \le t - 1$): let slot $i_k \in \{1, \dots, n - t - 1\}$ immediately follow a length-$h$ run $y_{i_k - h + 1} \cdots y_{i_k} = a^h$ (so $y_{i_k + 1} \neq a$). Because $i_{k-1} \le i_k - h - 1$ (if $k \ge 2$), no insertion lands at slots $i_k - h + 1, \dots, i_k - 1$; hence $y_{i_k - h + 1} \cdots y_{i_k} = a^h$ appears contiguously immediately before the inserted symbol $b_k$ in $x$. Choosing $b_k = a$ therefore creates $a^{h+1}$ and violates $x \in S_q(n, h)$. Since $a \neq y_{i_k + 1}$, the forbidden symbol $a$ belongs to $\Sigma_q \setminus \{y_{i_k + 1}\}$, leaving at most $q - 2$ valid choices for $b_k$.

   Define $a_i := q - 2$ if $i \in \{1, \dots, n - t - 1\}$ immediately follows a length-$h$ run of $y$, and $a_i := q - 1$ otherwise ($0 \le i \le n - t - 1$). Every length-$h$ run of $y$ except possibly the final run ends at a distinct slot $i \in \{1, \dots, n - t - 1\}$, so at least $\max(0, m_h(y) - 1)$ slots have $a_i = q - 2$, giving $\sum_{i=0}^{n-t-1} a_i \le (q - 1)(n - t) - \max(0, m_h(y) - 1)$. Since $a_i \ge 0$, every well-separated simple $x \in I_t(y) \cap S_q(n, h)$ is counted in the elementary symmetric sum
   $$e_t(a_0, \dots, a_{n-t-1}) \;=\; \sum_{0 \le i_1 < \dots < i_t \le n-t-1} \prod_{k=1}^t a_{i_k} \;\le\; \frac{1}{t!}\left(\sum_{i=0}^{n-t-1} a_i\right)^t$$
   (expanding $(\sum a_i)^t$ hits each $t$-subset $t!$ times plus nonnegative repeated-index terms). Adding the three classes proves (1).

2. By Lemma 3.1 of `THEORY_CONSTRAINED_PROOFS.md`, every $y \in D_t(S_q(n, h)) \setminus S_q(n - t, h)$ contains a maximal run $a^\ell$ with $h + 1 \le \ell \le (t + 1)h$, say at positions $r, r + 1, \dots, r + \ell - 1$ of $y$. For any $x \in I_t(y) \cap S_q(n, h)$, fix an embedding $p_1 < \dots < p_{n - t}$ of $y$ as a subsequence of $x$. Because $x$ has no run of length $\ge h + 1$, the substring $x[p_r .. p_{r + \ell - 1}]$ cannot consist solely of $a$'s; hence there exists an inserted position $m \in (p_r, p_{r + \ell - 1}) \setminus \{p_1, \dots, p_{n-t}\}$ with $x_m = b \neq a$, lying in some interior gap $p_{r + j - 1} < m < p_{r + j}$ ($1 \le j \le \ell - 1$). Inserting $b$ between $y_{r + j - 1}$ and $y_{r + j}$ yields a length-$(n - t + 1)$ string $y^{(j, b)}$ that is still a subsequence of $x$, so $x \in I_{t - 1}(y^{(j, b)})$. Taking the union over all $\ell - 1$ gaps $j$ and $q - 1$ symbols $b \neq a$ gives
   $$\bigl|I_t(y) \cap S_q(n, h)\bigr| \;\le\; (\ell - 1)(q - 1) \cdot \bigl|I_{t-1}(\cdot)\bigr| \;=\; (\ell - 1)(q - 1)\sum_{j=0}^{t - 1}\binom{n}{j}(q - 1)^j. \quad \blacksquare$$

*(Verified exhaustively across 2,493 safe vertices and 1,338 merged vertices at $t \in \{2, 3\}$ with **0 violations** in `result_levenshtein_extensions.json["t_insertion_degrees_and_mh"]`.)*

---

### 1.4 Main Theorem: Sharp Constrained $t$-Deletion Upper Bound & Exact $t$-Deletion LP Limit

**Theorem 1.4 (General-$t$ Constrained Levenshtein Upper Bound & Exact $t$-Deletion LP Limit).**
*Let $q \ge 2$, $h \ge 1$ with $(q, h) \neq (2, 1)$, and fix any integer $t \ge 1$. Recall $C^*_{q, h} = (q - 1 - p_h(q, h))^{-1}$.*
1. *(Elementary non-asymptotic bound, $h \ge 2$)* *For every $q \ge 2$, $h \ge 2$, and every $n$ with $\lceil n / (h + 2) \rceil \ge 3t - 2$,*
   $$A_t^{\mathrm{del}}\bigl(S_q(n, h)\bigr) \;\le\; \nu^*_t\bigl(S_q(n, h)\bigr) \;\le\; \nu^*_{t, \mathrm{safe}}\bigl(S_q(n, h)\bigr) \;\le\; \frac{|S_q(n - t, h)|}{\binom{\lceil n / (h + 2) \rceil - 2(t - 1)}{t}}.$$
2. *(Certified non-asymptotic Cramér bound, all $(q, h) \neq (2, 1)$)* *For every $0 < c < \mu_{\mathrm{safe}}(q, h)$, using the identical certified Perron–Frobenius parameters $(\theta^*, \mu^*, K(\theta^*))$ of the tilted transfer matrix $T(\theta^*)$ from Theorem 2B(1) of `THEORY_CONSTRAINED_PROOFS.md` ($\mu^* = e^{\theta^* c}\rho(\theta^*) < \lambda_{q, h}$), for every $n \ge \max(2, \lceil (3t - 2)/c \rceil)$:*
   $$A_t^{\mathrm{del}}\bigl(S_q(n, h)\bigr) \;\le\; \nu^*_t\bigl(S_q(n, h)\bigr) \;\le\; \nu^*_{t, \mathrm{safe}}\bigl(S_q(n, h)\bigr) \;\le\; \frac{|S_q(n - t, h)|}{\binom{\lceil c n \rceil - 2(t - 1)}{t}} + K(\theta^*)\, (\mu^*)^n.$$
3. *(Exact $t$-deletion LP limit & sharp asymptotic Levenshtein upper bound)* *For every $(q, h) \neq (2, 1)$ and every fixed $t \ge 1$:*
   $$\lim_{n \to \infty} \frac{n^t \cdot \nu^*_t\bigl(S_q(n, h)\bigr)}{|S_q(n, h)|} \;=\; \lim_{n \to \infty} \frac{n^t \cdot \nu^*_{t, \mathrm{safe}}\bigl(S_q(n, h)\bigr)}{|S_q(n, h)|} \;=\; \frac{t!}{\bigl(q - 1 - p_h(q, h)\bigr)^t} \;=\; t!\, (C^*_{q, h})^t.$$
   *In particular, every $t$-indel-correcting code $C \subseteq S_q(n, h)$ satisfies*
   $$|C| \;\le\; \bigl(1 + o(1)\bigr)\, t!\, (C^*_{q, h})^t\, \frac{|S_q(n, h)|}{n^t} \;=\; \bigl(1 + o(1)\bigr)\, \frac{t!}{\bigl(q - 1 - p_h(q, h)\bigr)^t}\, \frac{|S_q(n, h)|}{n^t},$$
   *which recovers classical Levenshtein (1966) $\frac{t!\, q^n}{((q-1)n)^t}$ as $h \to \infty$ and Theorem 2B of `THEORY_CONSTRAINED_PROOFS.md` at $t = 1$, and proves that for every fixed $t \ge 1$, weighting merged $t$-deletion vertices gives **zero** asymptotic leading-constant improvement over safe deletions alone.*

*Proof.*
1. For $h \ge 2$, Lemma 2.1 of `THEORY_CONSTRAINED_PROOFS.md` gives $r_{\mathrm{safe}}(x) \ge \lceil n / (h + 2) \rceil$ for every $x \in S_q(n, h)$. By Lemma 1.1(3), every $x \in S_q(n, h)$ has $|D_t(x) \cap S_q(n - t, h)| \ge \binom{\lceil n/(h+2) \rceil - 2(t-1)}{t} =: R_n \ge 1$. Setting $w_y = 1/R_n$ for $y \in S_q(n - t, h)$ and $w_y = 0$ otherwise is dual-feasible for $\tau^*_{t, \mathrm{safe}}(S_q(n, h)) = \nu^*_{t, \mathrm{safe}}(S_q(n, h)) \ge \nu^*_t(S_q(n, h)) \ge A_t^{\mathrm{del}}(S_q(n, h))$.

2. Split $S_q(n, h) = G_n(c) \sqcup B_n(c)$ with $B_n(c) := \{x \in S_q(n, h) : r_{\mathrm{safe}}(x) < \lceil c n \rceil\}$. By Theorem 2B(1) of `THEORY_CONSTRAINED_PROOFS.md`, $|B_n(c)| \le K(\theta^*) (\mu^*)^n$ for all $n \ge 2$. Every $x \in G_n(c)$ satisfies $|D_t(x) \cap S_q(n - t, h)| \ge \binom{\lceil c n \rceil - 2(t-1)}{t}$ by Lemma 1.1(3). Applying Proposition 3 (`prop:lp`, typicality-split dual feasibility) to the safe-$t$-deletion hypergraph immediately yields (2).

3. **Upper bound on $\limsup$:** Fix $0 < c < \mu_{\mathrm{safe}}(q, h)$. Since $|S_q(n - t, h)| / |S_q(n, h)| \to \lambda_{q, h}^{-t}$, $\binom{\lceil c n \rceil - 2(t-1)}{t} = (1 - o(1))\frac{c^t n^t}{t!}$, and $(\mu^*)^n = o(|S_q(n, h)|/n^t)$ (as $\mu^* < \lambda_{q, h}$), part (2) gives
   $$\limsup_{n \to \infty} \frac{n^t \cdot \nu^*_{t, \mathrm{safe}}\bigl(S_q(n, h)\bigr)}{|S_q(n, h)|} \;\le\; \frac{t!}{(\lambda_{q, h}\, c)^t}.$$
   Letting $c \uparrow \mu_{\mathrm{safe}}(q, h) = \bar{d}_0(q, h) / \lambda_{q, h}$ yields $\limsup_{n\to\infty} \frac{n^t \nu^*_t(S_q(n,h))}{|S_q(n,h)|} \le \limsup_{n\to\infty} \frac{n^t \nu^*_{t,\mathrm{safe}}(S_q(n,h))}{|S_q(n,h)|} \le \frac{t!}{\bar{d}_0(q, h)^t} = t!(C^*_{q, h})^t$.

   **Matching lower bound on $\liminf$:** Fix $\varepsilon > 0$ and define the typical set $T_n := \{x \in S_q(n, h) : m_h(x) \ge (p_h - \varepsilon) n\}$. As proved in Theorem 2B(2) of `THEORY_CONSTRAINED_PROOFS.md` (trivially $T_n = S_q(n, 1)$ at $h = 1$, and via the primitive tilted matrix $M_{q, h}(\phi)$ at $h \ge 2$), $|T_n| = (1 - o(1))|S_q(n, h)|$. Consider any vertex $y \in D_t(T_n)$:
   - *If $y \in S_q(n - t, h)$:* Pick any $x \in T_n$ with $y \in D_t(x)$. By Lemma 1.2(2), $m_h(y) \ge m_h(x) - t \ge (p_h - \varepsilon) n - t$. Substituting into Lemma 1.3(1) gives
     $$\deg_{T_n}(y) \;\le\; \bigl|I_t(y) \cap S_q(n, h)\bigr| \;\le\; \frac{\bigl((\bar{d}_0(q, h) + \varepsilon) n + t + 1\bigr)^t}{t!} + O_{q, h, t}(n^{t - 1}) \;=\; \frac{(\bar{d}_0(q, h) + \varepsilon)^t}{t!}\, n^t + O_{q, h, t}(n^{t - 1}).$$
   - *If $y \in D_t(T_n) \setminus S_q(n - t, h)$:* By Lemma 1.3(2), $\deg_{T_n}(y) \le |I_t(y) \cap S_q(n, h)| = O_{q, h, t}(n^{t - 1})$.

   Let $D_n(\varepsilon)$ be the maximum of these two explicit bounds over all $y \in D_t(T_n)$; then $D_n(\varepsilon) = \bigl(1 + o(1)\bigr)\frac{(\bar{d}_0(q, h) + \varepsilon)^t}{t!} n^t$. Setting $c_x := 1 / D_n(\varepsilon)$ for $x \in T_n$ and $c_x := 0$ for $x \notin T_n$ is primal-feasible for $\nu^*_t(S_q(n, h))$ (every vertex constraint $\sum_{x : y \in D_t(x)} c_x = \deg_{T_n}(y) / D_n(\varepsilon) \le 1$ is satisfied!), yielding
   $$\nu^*_{t, \mathrm{safe}}\bigl(S_q(n, h)\bigr) \;\ge\; \nu^*_t\bigl(S_q(n, h)\bigr) \;\ge\; \frac{|T_n|}{D_n(\varepsilon)} \;\Longrightarrow\; \liminf_{n \to \infty} \frac{n^t \cdot \nu^*_t\bigl(S_q(n, h)\bigr)}{|S_q(n, h)|} \;\ge\; \frac{t!}{(\bar{d}_0(q, h) + \varepsilon)^t}.$$
   Letting $\varepsilon \downarrow 0$ completes the proof. $\blacksquare$

> **Sharpening over Theorem 3.2 of `THEORY_CONSTRAINED_PROOFS.md`:** Theorem 3.2 proved $O(|S_q(n, h)|/n^t)$ using only runs of length $\ge 2$ (for $h \ge 2$) or $0$-delimited blocks (for $h = 1$), yielding loose constants $t!/(\lambda_{q,h} p_2)^t$ (e.g., $4.901$ vs.\ exact $0.250$ at $q = 4, h = 2, t = 2$ — a **$19.6\times$** tightening!) and $t!(q/(q-2))^t$ (e.g., $8.000$ vs.\ exact $0.500$ at $q = 4, h = 1, t = 2$ — a **$16.0\times$** tightening!). Theorem 1.4 replaces both with the **exact** LP-optimal constant $t!(C^*_{q, h})^t$.

---

### 1.5 Exact Small-$n$ $t = 2$ Constrained LP Corroboration

All 26 exact $t = 2$ constrained LPs in `result_levenshtein_extensions.json["small_n_t2_constrained_lps"]` were solved via exact $S_q \times \mathbb{Z}_2$ orbit reduction and pure-Python simplex (cross-checked identically against the unreduced full-hypergraph LP at small $n$ to tolerance $< 10^{-8}$). Selected rows:

| $(q, h)$ | $n$ | $|S_q(n, h)|$ | $\nu^*_2$ (all) | $\nu^*_{2, \mathrm{safe}}$ | $\nu^*_{2, \mathrm{safe}} / \nu^*_2$ | $\frac{n^2 \nu^*_2}{|S_q(n, h)|}$ | Exact Limit $2(C^*_{q, h})^2$ | Ratio to Limit |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $(2, 2)$ | 8 | 68 | 3.388889 | 3.388889 | **1.000000** | 3.189542 | 3.819660 | 0.8350 |
| $(2, 2)$ | 10 | 178 | 5.959799 | 5.959799 | **1.000000** | 3.348202 | 3.819660 | 0.8766 |
| $(2, 2)$ | 12 | 466 | 11.185605 | 11.185605 | **1.000000** | 3.456496 | 3.819660 | **0.9049** |
| $(2, 3)$ | 8 | 162 | 6.143667 | 6.250000 | 1.017308 | 2.427128 | 2.465783 | 0.9843 |
| $(2, 3)$ | 10 | 548 | 13.509188 | 13.603820 | 1.007005 | 2.465180 | 2.465783 | **0.9998** |
| $(3, 1)$ | 7 | 192 | 7.714286 | 9.000000 | 1.166667 | 1.968750 | 2.000000 | 0.9844 |
| $(3, 1)$ | 8 | 384 | 11.792727 | 12.136364 | 1.029140 | 1.965455 | 2.000000 | 0.9827 |
| $(3, 1)$ | 9 | 768 | 18.773987 | 18.959016 | 1.009856 | 1.980069 | 2.000000 | **0.9900** |
| $(3, 2)$ | 7 | 1,344 | 19.828395 | 20.311349 | 1.024357 | 0.722910 | 0.625125 | 1.1564 |
| $(4, 1)$ | 6 | 972 | 16.547368 | 16.838710 | 1.017607 | 0.612865 | 0.500000 | 1.2257 |
| $(4, 1)$ | 7 | 2,916 | 35.452282 | 40.222222 | 1.134545 | 0.595735 | 0.500000 | 1.1915 |
| $(4, 2)$ | 5 | 864 | 10.769231 | 12.000000 | 1.114286 | 0.311610 | 0.250195 | 1.2455 |
| $(4, 2)$ | 6 | 3,276 | 27.921569 | 28.745763 | 1.029518 | 0.306830 | 0.250195 | 1.2264 |

Notably, at $(q, h) = (2, 2)$, $\nu^*_{2, \mathrm{safe}} = \nu^*_2$ holds **identically** for every $n = 5..12$, while at $(2, 3, 10)$ and $(3, 1, 9)$, $n^2 \nu^*_2 / |S_q(n, h)|$ already sits within $0.02\%$ and $1.00\%$ of the exact theoretical limit $2(C^*_{q, h})^2$.

---

## 2. Sharp Constrained $t$-Deletion & $t$-Edit Lower Bounds on $S_q(n, h)$

### 2.1 Exact Parry Mean of Safe $1$-Substitutions $\mu_{\mathrm{sub}}(q, h)$

For $x \in S_q(n, h)$, let $N_{\mathrm{sub}}(x) := |\{v \in S_q(n, h) : d_H(x, v) = 1\}|$ be the number of Hamming-$1$ neighbors of $x$ inside $S_q(n, h)$. Under the Parry stationary measure on $S_q(n, h)$ (which is the renewal process whose consecutive runs have i.i.d.\ lengths $\ell_k \in \{1, \dots, h\}$ with distribution $\pi_r := (q - 1)\lambda_{q, h}^{-r}$ and uniform independent next symbol in $\Sigma_q \setminus \{a_k\}$, with mean run length $\mathbb{E}[\ell] = \sum_{r=1}^h r\pi_r = 1/p_1(q, h)$ where $p_1(q, h) = \frac{\lambda_{q,h}^h}{q-1} p_h(q, h)$):

**Lemma 2.1 (Exact Parry Substitution Mean & Concentration of $N_{\mathrm{sub}}$).**
*For every $(q, h) \neq (2, 1)$, let $\pi_r := (q - 1)\lambda_{q, h}^{-r}$ ($1 \le r \le h$), $p_1(q, h) := \bigl(\sum_{r=1}^h r \pi_r\bigr)^{-1}$, and*
$$\mu_{\mathrm{sub}}(q, h) \;:=\; q - 1 - 2 p_h(q, h) - \frac{p_1(q, h)\,\pi_1}{q - 1}\!\left(\sum_{\substack{1 \le r, s \le h \\ r + s \ge h}} \pi_r \pi_s - 2 \pi_h\right).$$
*Then $\lim_{n \to \infty} \frac{1}{n}\mathbb{E}_{x \sim \mathrm{Unif}(S_q(n, h))}[N_{\mathrm{sub}}(x)] = \mu_{\mathrm{sub}}(q, h)$, and for every $\varepsilon > 0$ there exists $\gamma < \lambda_{q, h}$ such that*
$$\bigl|\{x \in S_q(n, h) : N_{\mathrm{sub}}(x) > (\mu_{\mathrm{sub}}(q, h) + \varepsilon) n\}\bigr| \;=\; O(\gamma^n).$$

*Proof.* Whether changing an interior symbol $x_i$ to $b \neq x_i$ preserves $S_q(n, h)$ depends solely on the length-$(2h+1)$ sliding window $x[i - h .. i + h]$ (an illegal run of length $\ge h + 1$ containing $i$ lies entirely in $[i - h, i + h]$). Let $A_{2h}$ be the transition matrix on the finite state set $S_q(2h, h)$ with an edge $w \to w'$ whenever $w[2..2h] = w'[1..2h-1]$ and $w \cdot w'[2h] \in S_q(2h+1, h)$, weighted by $f(w \cdot w'[2h]) \in \{0, \dots, q-1\}$, the number of safe substitutions at the center of $w \cdot w'[2h]$. We check that $A_{2h}$ is **primitive** for all $(q, h) \neq (2, 1)$: for any $u, v \in S_q(2h, h)$ ending in $a := u_{2h}$ and starting in $b := v_1$,
- if $q \ge 3$, picking $c \notin \{a, b\}$ gives a valid bridge $u \cdot c \cdot v$ (length $1$), while picking $c_1 \neq a$ and $c_2 \notin \{c_1, b\}$ gives a valid bridge $u \cdot c_1 c_2 \cdot v$ (length $2$);
- if $q = 2$ and $h \ge 2$, setting $\bar{a} := 1 - a$: when $a = b$, both $u \cdot \bar{a} \cdot v$ (length $1$) and $u \cdot \bar{a}\bar{a} \cdot v$ (length $2$) lie in $S_2(\cdot, h)$; when $a \neq b$, both $u \cdot \bar{a} a \cdot v$ (length $2$) and $u \cdot \bar{a}\bar{a} a \cdot v$ (length $3$) lie in $S_2(\cdot, h)$.

Having valid bridges of coprime lengths between every pair $(u, v)$ implies $A_{2h}$ is irreducible and aperiodic, hence primitive with $\rho(A_{2h}(0)) = \lambda_{q, h}$. Tilting each edge by $e^{\eta f}$ gives a primitive analytic transfer matrix $A_{2h}(\eta)$, yielding exponential Cramér concentration of $N_{\mathrm{sub}}(x)/n$ around its Parry mean. To evaluate the Parry mean, count expected **unsafe** substitutions per run $R_k$ of length $\ell_k$:
- If $\ell_k \ge 2$ (prob $1 - \pi_1$): only the two endpoints of $R_k$ can fail, failing iff the adjacent run has length $h$ (expected unsafe $= 2\pi_h$).
- If $\ell_k = 1$ (prob $\pi_1$): with prob $\frac{q-2}{q-1}$, $a_{k-1} \neq a_{k+1}$ (left and right neighbors block independently iff of length $h$, expected unsafe $= 2\pi_h$); with prob $\frac{1}{q-1}$, $a_{k-1} = a_{k+1} = b$, and changing $R_k$ to $b$ fails iff $\ell_{k-1} + 1 + \ell_{k+1} \ge h + 1 \iff \ell_{k-1} + \ell_{k+1} \ge h$ (prob $\sum_{r+s \ge h} \pi_r \pi_s$).

Combining gives expected unsafe substitutions per run $u_{\mathrm{run}} = 2\pi_h + \frac{\pi_1}{q-1}(\sum_{r+s\ge h}\pi_r\pi_s - 2\pi_h)$. Dividing by the mean run length $1/p_1$ and subtracting from $q - 1$ (noting $p_1 \pi_h = p_h$) yields $\mu_{\mathrm{sub}}(q, h)$. $\blacksquare$

*(Verified in `verify_levenshtein_extensions.py`: exact $O(n h^2)$ integer DP matches brute force identically on small $n$ and matches $\mu_{\mathrm{sub}}(q, h)$ to within $0.0019$–$0.0067$ at $n = 200$ across all 8 $(q, h)$ pairs.)*

---

### 2.2 Explicit Constrained Gilbert–Varshamov Lower Bounds ($t$-Deletion and $t$-Edit)

**Theorem 2.1 (Sharp Constrained Gilbert–Varshamov Lower Bounds on $S_q(n, h)$).**
*For every $(q, h) \neq (2, 1)$ and every fixed integer $t \ge 1$:*
1. *(Constrained $t$-deletion / $t$-indel GV bound)*
   $$A_t^{\mathrm{del}}\bigl(S_q(n, h)\bigr) \;\ge\; \bigl(1 - o(1)\bigr)\, \frac{(t!)^2\, \lambda_{q, h}^t}{\bigl(q - 1 - p_h(q, h)\bigr)^{2t}} \cdot \frac{|S_q(n, h)|}{n^{2t}}.$$
2. *(Constrained $t$-edit GV bound)*
   $$A_t^{\mathrm{edit}}\bigl(S_q(n, h)\bigr) \;\ge\; \bigl(1 - o(1)\bigr)\, \bigl(K^{\mathrm{edit}}_{q, h, t}\bigr)^{-1} \cdot \frac{|S_q(n, h)|}{n^{2t}}, \qquad K^{\mathrm{edit}}_{q, h, t} \;:=\; \sum_{d=0}^{t} \frac{(\mu_{\mathrm{safe}}\, \bar{d}_0)^d}{(d!)^2} \cdot \frac{\mu_{\mathrm{sub}}(q, h)^{2t - 2d}}{(2t - 2d)!}.$$
*As $h \to \infty$, part (1) recovers Levenshtein's classical $t$-deletion GV bound $\frac{(t!)^2 q^t}{(q-1)^{2t}} \frac{q^n}{n^{2t}}$, and part (2) recovers the classical $t$-edit GV bound $\bigl((q-1)^{2t} \sum_{d=0}^t \frac{q^{-d}}{(d!)^2(2t-2d)!}\bigr)^{-1} \frac{q^n}{n^{2t}}$.*

*Proof.* Fix $\varepsilon > 0$.
1. **Constrained $t$-deletion GV bound:** Define
   $$T_n^{\mathrm{del}} \;:=\; \bigl\{x \in S_q(n, h) : r_{\mathrm{safe}}(x) \le (\mu_{\mathrm{safe}} + \varepsilon) n \;\;\text{and}\;\; m_h(x) \ge (p_h - \varepsilon) n\bigr\}.$$
   For the upper tail of $r_{\mathrm{safe}}(x)$, apply Markov's inequality to the primitive tilted matrix $T(-\eta)$ ($\eta > 0$) from `THEORY_CONSTRAINED_PROOFS.md` Lemma 2.4: $\left.\frac{d}{d\eta}(-\eta(\mu_{\mathrm{safe}} + \varepsilon) + \log \rho(-\eta))\right|_{\eta=0} = -\varepsilon < 0$, so $|\{x : r_{\mathrm{safe}}(x) > (\mu_{\mathrm{safe}} + \varepsilon)n\}| = O(\mu_1^n)$ with $\mu_1 < \lambda_{q, h}$. Combined with the lower-tail bound on $m_h(x)$, $|T_n^{\mathrm{del}}| = (1 - o(1))|S_q(n, h)|$.

   Now fix any $x \in T_n^{\mathrm{del}}$ and bound its $t$-deletion conflict neighborhood $N_t^{\mathrm{del}}(x) := I_t(D_t(x)) \cap S_q(n, h)$:
   $$|N_t^{\mathrm{del}}(x)| \;\le\; \sum_{y \in D_t(x) \cap S_q(n-t, h)} |I_t(y) \cap S_q(n, h)| + \sum_{y \in D_t(x) \setminus S_q(n-t, h)} |I_t(y) \cap S_q(n, h)|.$$
   - For the safe sum: by Lemma 1.2(1), $|D_t(x) \cap S_q(n-t, h)| \le \frac{(\mu_{\mathrm{safe}} + \varepsilon)^t}{t!} n^t + O_t(n^{t-1})$; and for each such $y$, Lemma 1.2(2) gives $m_h(y) \ge (p_h - \varepsilon) n - t$, so Lemma 1.3(1) gives $|I_t(y) \cap S_q(n, h)| \le \frac{(\bar{d}_0 + \varepsilon)^t}{t!} n^t + O_{q,h,t}(n^{t-1})$.
   - For the merged sum: $|D_t(x)| \le \binom{r(x)+t-1}{t} = O_t(n^t)$, while by Lemma 1.3(2) every merged $y$ satisfies $|I_t(y) \cap S_q(n, h)| = O_{q,h,t}(n^{t-1})$, so the entire merged sum is $O_{q, h, t}(n^{2t - 1}) = o(n^{2t})$.

   Multiplying and using $\mu_{\mathrm{safe}} = \bar{d}_0 / \lambda_{q, h}$ yields, for every $x \in T_n^{\mathrm{del}}$,
   $$|N_t^{\mathrm{del}}(x)| \;\le\; \frac{(\mu_{\mathrm{safe}} + \varepsilon)^t (\bar{d}_0 + \varepsilon)^t}{(t!)^2}\, n^{2t} + O_{q, h, t}(n^{2t - 1}) \;=\; \bigl(1 + O_{q,h,t}(\varepsilon) + o(1)\bigr)\frac{\bar{d}_0^{2t}}{(t!)^2 \lambda_{q, h}^t}\, n^{2t}.$$
   Greedy independent-set extraction on $G_t^{\mathrm{del}}[T_n^{\mathrm{del}}]$ gives a $t$-deletion code of size $\ge |T_n^{\mathrm{del}}| / (\max_{x \in T_n^{\mathrm{del}}} |N_t^{\mathrm{del}}(x)|)$. Letting $\varepsilon \downarrow 0$ proves (1).

2. **Constrained $t$-edit GV bound:** Define
   $$T_n^{\mathrm{edit}} \;:=\; \bigl\{x \in T_n^{\mathrm{del}} : N_{\mathrm{sub}}(x) \le (\mu_{\mathrm{sub}}(q, h) + \varepsilon) n\bigr\}.$$
   By Lemma 2.1, $|T_n^{\mathrm{edit}}| = (1 - o(1))|S_q(n, h)|$. Fix $x \in T_n^{\mathrm{edit}}$ and consider any $v \in E_{2t}(x) \cap S_q(n, h)$, generated by an edit script $\sigma$ with $d$ deletions, $d$ insertions, and $s$ substitutions ($2d + s \le 2t$).
   - Scripts with $2d + s \le 2t - 1$, or with $2d + s = 2t$ having any two edit coordinates within distance $2h + 2$ of each other (or any edit within $2h + 2$ of the string boundaries, or two insertions in the same slot), contribute at most $O_{q, h, t}(n^{2t - 1})$ strings.
   - For **well-separated** scripts ($2d + s = 2t$, all $2t$ edit coordinates pairwise separated by $> 2h + 2$ and $> 2h + 2$ from $\{1, n\}$), we canonicalize each isolated insertion $(i, b)$ between $x_i$ and $x_{i+1}$ by requiring $b \neq x_{i+1}$ (any insertion extending a run of $x$ can be canonically placed immediately after that run, where $b = x_i \neq x_{i+1}$). Because the local $(2h+1)$-neighborhoods of all $2t$ edits are pairwise disjoint, $v \in S_q(n, h)$ forces independently:
     - each of the $d$ deletions to lie in $S_{\mathrm{safe}}(x)$ ($\le \binom{r_{\mathrm{safe}}(x)}{d}$ unordered choices),
     - each of the $s$ substitutions to be a safe $1$-substitution of $x$ ($\le \binom{N_{\mathrm{sub}}(x)}{s}$ unordered choices),
     - each of the $d$ canonical insertions $(i, b)$ ($b \neq x_{i+1}$) not to set $b = x_i$ at any slot $i$ following a length-$h$ run of $x$ ($\le \frac{((q-1)n - m_h(x) + 1)^d}{d!}$ unordered choices via $e_d(a) \le (\sum a_i)^d / d!$).

   Summing over $d = 0, \dots, t$ ($s = 2t - 2d$) yields for every $x \in T_n^{\mathrm{edit}}$:
   $$\bigl|E_{2t}(x) \cap S_q(n, h)\bigr| \;\le\; \bigl(K^{\mathrm{edit}}_{q, h, t} + O_{q, h, t}(\varepsilon) + o(1)\bigr)\, n^{2t}.$$
   Greedy extraction on $G_{2t}^{\mathrm{edit}}[T_n^{\mathrm{edit}}]$ and letting $\varepsilon \downarrow 0$ completes (2). $\blacksquare$

**Numerical Table of Sharp Upper Constants $t!(C^*_{q, h})^t$ and Explicit Constrained GV Lower Constants (from `result_levenshtein_extensions.json["parry_mu_sub_and_gv_bounds"]`):**

| $(q, h)$ | $\lambda_{q,h}$ | $p_h$ | $\bar{d}_0$ | $\mu_{\mathrm{sub}}$ | $n{=}200$ DP $\mu_{\mathrm{sub}}$ | $t=1$: LP UB / Del-GV / Edit-GV | $t=2$: LP UB / Del-GV / Edit-GV | $t=3$: LP UB / Del-GV / Edit-GV |
|---|---:|---:|---:|---:|---:|---|---|---|
| $(2, 2)$ | 1.6180 | 0.2764 | 0.7236 | 0.3416 | 0.3468 | 1.382 / 3.090 / 2.618 | 3.820 / 38.197 / 21.914 | 15.836 / 1062.31 / 376.63 |
| $(2, 3)$ | 1.8393 | 0.0994 | 0.9006 | 0.6725 | 0.6764 | 1.110 / 2.268 / 1.499 | 2.466 / 20.569 / 6.376 | 8.214 / 419.78 / 57.94 |
| $(3, 1)$ | 2.0000 | 1.0000 | 1.0000 | 0.5000 | 0.5050 | 1.000 / 2.000 / 1.600 | 2.000 / 16.000 / 7.837 | 6.000 / 288.00 / 79.31 |
| $(3, 2)$ | 2.7321 | 0.2113 | 1.7887 | 1.4434 | 1.4481 | 0.559 / 0.854 / 0.452 | 0.625 / 2.917 / 0.574 | 1.048 / 22.42 / 1.60 |
| $(3, 3)$ | 2.9196 | 0.0576 | 1.9424 | 1.7940 | 1.7966 | 0.515 / 0.774 / 0.345 | 0.530 / 2.395 / 0.341 | 0.819 / 16.68 / 0.75 |
| $(4, 1)$ | 3.0000 | 1.0000 | 2.0000 | 1.3333 | 1.3400 | 0.500 / 0.750 / 0.450 | 0.500 / 2.250 / 0.568 | 0.750 / 15.19 / 1.55 |
| $(4, 2)$ | 3.7913 | 0.1727 | 2.8273 | 2.5275 | 2.5317 | 0.354 / 0.474 / 0.189 | 0.250 / 0.900 / 0.105 | 0.265 / 3.84 / 0.129 |
| $(4, 3)$ | 3.9514 | 0.0377 | 2.9623 | 2.8605 | 2.8624 | 0.338 / 0.450 / 0.158 | 0.228 / 0.811 / 0.076 | 0.231 / 3.29 / 0.081 |

*(Note: LP UB multiplies $|S_q(n,h)|/n^t$, whereas Del-GV and Edit-GV multiply $|S_q(n,h)|/n^{2t}$.)*

---

### 2.3 Constrained Local Triangle Sparsity + Shearer (1983): Beating GV by $\Omega(\ln n)$

We now prove that the logarithmic improvement over Gilbert–Varshamov (Jiang–Vardy 2004; Alon–Bourla–Graham–He–Kravitz 2024; Theorem H.3 of `THEORY_ASYMPTOTICS.md`) extends cleanly to **homopolymer-constrained** $t$-deletion and $t$-edit codes $S_q(n, h)$ for **every** $(q, h) \neq (2, 1)$ and **every** fixed $t \ge 1$.

**Theorem 2.2 (Constrained Local Triangle Sparsity & $\Omega_{q, h, t}(|S_q(n, h)| \ln n / n^{2t})$ Lower Bound).**
*For every $q \ge 2, h \ge 1$ with $(q, h) \neq (2, 1)$ and every fixed $t \ge 1$, let $G_{2t}(S_q(n, h))$ be the induced subgraph of the $2t$-edit graph on $S_q(n, h)$ ($u \sim v \iff 1 \le d_L(u, v) \le 2t$). Then:*
1. *(Maximum degree)* $\Delta_{\max}\bigl(G_{2t}(S_q(n, h))\bigr) \le C_1(q, 2t)\, n^{2t}$.
2. *(Local triangle sparsity)* *Let $T(u)$ be the number of ordered pairs $(v, w) \in N(u) \times N(u)$ with $v \neq w$ and $d_L(v, w) \le 2t$. Then*
   $$\bar{T} \;:=\; \mathbb{E}_{u \sim \mathrm{Unif}(S_q(n, h))}\bigl[T(u)\bigr] \;\le\; C_2(q, h, 2t)\, n^{4t - 1} \ln n.$$
3. *(Logarithmic improvement over constrained GV)* *Consequently,*
   $$A_t^{\mathrm{del}}\bigl(S_q(n, h)\bigr) \;\ge\; A_t^{\mathrm{edit}}\bigl(S_q(n, h)\bigr) \;=\; \alpha\bigl(G_{2t}(S_q(n, h))\bigr) \;=\; \Omega_{q, h, t}\!\left(\frac{|S_q(n, h)|\, \ln n}{n^{2t}}\right).$$

*Proof.*
1. Immediate from $G_{2t}(S_q(n, h)) \subseteq G_{2t}(\Sigma_q^n)$ and Lemma H.2(1) of `THEORY_ASYMPTOTICS.md`.

2. Set $r := 2t$. Since $(q, h) \neq (2, 1)$, $\lambda_{q, h} > 1$ strictly, and by Perron–Frobenius on the primitive matrix $M_{q, h}$ there exist constants $0 < C_-(q, h) \le C_+(q, h) < \infty$ such that $C_- \lambda_{q, h}^m \le |S_q(m, h)| \le C_+ \lambda_{q, h}^m$ for every integer $m \ge 0$ (with $|S_q(0, h)| = 1$). Set
   $$L' \;:=\; \left\lceil \frac{2 \ln n}{\ln \lambda_{q, h}} \right\rceil + h + 2 \;=\; \Theta_{q, h}(\ln n), \qquad M \;:=\; L' + 2r.$$
   Assume $n \ge 12 r M$. Following Lemma H.2(2) of `THEORY_ASYMPTOTICS.md`, decompose pairs $(v, w)$ counted by $T(u)$ into:
   - **Class A** ($d_L(u, v) \le r - 1$ or $d_L(u, w) \le r - 1$): deterministically at most $O_{q, r}(n^{2r - 1})$ per $u$.
   - **Class B, non-well-separated** pairs of cost-$r$ scripts $(\sigma_v, \sigma_w)$: deterministically at most $O_{q, r}(M n^{2r - 1}) = O_{q, h, r}(n^{2r - 1} \ln n)$ per $u$.
   - **Class B, well-separated** pairs of cost-$r$ scripts $(\sigma_v, \sigma_w)$ (all $2r$ edit coordinates pairwise separated by $\ge 3M$ and in $[3M, n - 3M]$): let $\mathcal{E}(\sigma_v, \sigma_w)$ be the event that $u \in S_q(n, h)$ satisfies $d_L(u, \sigma_v(u)) = r$, $d_L(u, \sigma_w(u)) = r$, and $d_L(\sigma_v(u), \sigma_w(u)) \le r$ (dropping $\sigma_v(u), \sigma_w(u) \in S_q(n, h)$ only enlarges the event). By the exact pigeonhole/zero-edit-interval argument of Lemma H.2(2), whenever $\mathcal{E}(\sigma_v, \sigma_w)$ occurs, there exist a coordinate $p \in P(\sigma_v) \cup P(\sigma_w)$ ($2r$ choices) and a shift $\Delta \in [-3r, 3r]$ such that:
     - **Case $\Delta = 0$** (possible only for deletion or insertion at $p$): $u$ contains a contiguous constant run of length at least $L'$ ($u[p] = \dots = u[p + L']$ or $u[p+1] = \dots = u[p + L']$). Because $L' > h$, **no** string $u \in S_q(n, h)$ can satisfy this event (probability **identically $0$**!).
     - **Case $1 \le |\Delta| \le 3r$:** setting $P := |\Delta| \in \{1, \dots, 3r\}$, there is a deterministic starting index $a \in [p - L' - 3r, p + 1]$ (depending only on $p, \Delta$, and the edit type at $p$) such that the interval $[a, a + L' + P - 1] \subseteq [1, n]$ satisfies
       $$u[a + j] \;=\; u[a + j + P] \qquad \forall\, 0 \le j \le L' - 1.$$
       We bound the number of $u \in S_q(n, h)$ satisfying this periodicity directly by splitting $u = u_1 \cdot u_2 \cdot u_3$:
       - $u_1 := u[1 .. a - 1] \in S_q(a - 1, h)$ has at most $C_+ \lambda_{q, h}^{a - 1}$ choices;
       - $u_2 := u[a .. a + L' + P - 1]$ is **uniquely determined** by its first $P$ symbols $u[a .. a + P - 1] \in \Sigma_q^P$ (by induction on index $m \ge P$, $u[a + m] = u[a + m - P]$), giving at most $q^P \le q^{3r}$ choices;
       - $u_3 := u[a + L' + P .. n] \in S_q(n - a - L' - P + 1, h)$ has at most $C_+ \lambda_{q, h}^{n - a - L' - P + 1}$ choices.
       Multiplying and dividing by $|S_q(n, h)| \ge C_- \lambda_{q, h}^n$ yields
       $$\Pr_{u \sim \mathrm{Unif}(S_q(n, h))}\bigl[u[a + j] = u[a + j + P]\;\forall 0 \le j < L'\bigr] \;\le\; \frac{C_+^2 q^{3r}}{C_-}\, \lambda_{q, h}^{-(L' + P)} \;\le\; \frac{C_+^2 q^{3r}}{C_-}\, n^{-2}.$$

   Taking a union bound over all $2r$ coordinates $p$ and $6r$ nonzero shifts $\Delta$ gives $\Pr[\mathcal{E}(\sigma_v, \sigma_w)] \le 12 r^2 \frac{C_+^2 q^{3r}}{C_-} n^{-2}$. Summing over all $\le (C_1(q, r) n^r)^2$ well-separated script pairs gives well-separated contribution $O_{q, h, r}(n^{2r - 2})$. Adding Class A and non-well-separated pairs establishes $\bar{T} \le C_2(q, h, 2t) n^{4t - 1} \ln n$.

3. Applying Lemma H.3 of `THEORY_ASYMPTOTICS.md` (random alteration + Shearer 1983 triangle-free bound) to $G_{2t}(S_q(n, h))$ with $N = |S_q(n, h)|$, $\Delta = C_1(q, 2t) n^{2t}$, and $\bar{T}_{\mathrm{ub}} = C_2(q, h, 2t) n^{4t - 1} \ln n$ gives $4 p \Delta = \Theta_{q, h, t}(\sqrt{n / \ln n})$, hence $\alpha(G_{2t}(S_q(n, h))) = \Omega_{q, h, t}(|S_q(n, h)| \ln n / n^{2t})$. Finally, every $t$-edit code in $S_q(n, h)$ is also a $t$-deletion code ($D_t(u) \cap D_t(v) \neq \emptyset \implies d_L(u, v) \le 2t$). $\blacksquare$

**Empirical Corroboration of Constrained Local Sparsity on $G_2(S_q(n, h))$ (selected rows from `result_levenshtein_extensions.json["constrained_local_sparsity"]`):**

| $(q, h)$ | $n$ | $N = |S_q(n, h)|$ | $\Delta_{\max}$ | $\bar{d}$ | Max codegree | Avg edges in $N(u)$ | $\text{Avg edges}/\Delta_{\max}^2$ | $\text{Max codeg}/\Delta_{\max}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $(2, 2)$ | 5 | 16 | 13 | 11.125 | 10 | 41.250 | 0.24408 | 0.7692 |
| $(2, 2)$ | 8 | 68 | 33 | 26.206 | 21 | 161.382 | 0.14819 | 0.6364 |
| $(2, 2)$ | 10 | 178 | 53 | 40.101 | 31 | 303.472 | **0.10804** | **0.5849** |
| $(2, 3)$ | 9 | 298 | 68 | 50.745 | 39 | 460.691 | **0.09963** | **0.5735** |
| $(3, 1)$ | 4 | 24 | 18 | 16.000 | 13 | 82.750 | 0.25540 | 0.7222 |
| $(3, 1)$ | 7 | 192 | 51 | 41.500 | 24 | 307.250 | **0.11813** | **0.4706** |
| $(3, 2)$ | 6 | 492 | 103 | 75.171 | 46 | 956.317 | **0.09014** | **0.4466** |
| $(4, 1)$ | 5 | 324 | 68 | 63.889 | 34 | 691.519 | **0.14955** | **0.5000** |

Every tested $(q, h)$ family exhibits monotone decay of both $\text{Avg edges}/\Delta_{\max}^2$ and $\text{Max codeg}/\Delta_{\max}$ as $n$ increases.

---

## 3. Literature & Construction Audit: The $1/q$ vs.\ $1/(q - 1)$ Gap for $q \ge 3$ Single-Indel Codes

Open Problem (iii) of `slcodes.tex` asks whether the remaining $q C^*_{q, h} = \frac{q}{q - 1 - p_h(q, h)}$ constant gap ($1.415\times$ at $q = 4, h = 2$; $1.350\times$ at $q = 4, h = 3$) between Tenengolts's constrained lower bound $\frac{1}{q}\frac{|S_q(n, h)|}{n}$ and our exact LP limit $C^*_{q, h}\frac{|S_q(n, h)|}{n}$ can be closed for $q \ge 3$. (By contrast, for $q = 2, h \ge 2$, binary VT codes already close the factor-$2$ gap from $1/2$ to $1 = 1/(q - 1)$, matching the unconstrained $h = \infty$ ceiling.)

### 3.1 Honest State of the Art in the Coding-Theory Literature (1966–2025)

A systematic literature audit confirms that **even in the unconstrained setting ($h = \infty$), NO published $q$-ary ($q \ge 3$) single-deletion construction asymptotically beats $\frac{q^n}{q n} = \frac{q^{n-1}}{n}$ toward the Levenshtein / Kulkarni–Kiyavash upper bound $\frac{q^n}{(q - 1) n}$:**

1. **Upper bounds ($1/(q-1)$ ceiling):**
   - **Levenshtein (1966)** established the asymptotic upper bound $(1 + o(1))\frac{q^n}{(q-1)n}$ (redundancy $\ge \log_q n + \log_q(q-1) - o(1)$ symbols).
   - **Kulkarni & Kiyavash (2013, *IEEE Trans. Inf. Theory* 59(8):5115–5130)** and **Fazeli, Vardy, & Yaakobi (2015, *IEEE Trans. Inf. Theory* 61(5):2313–2334)** proved the non-asymptotic hypergraph dual-LP upper bound $|C| \le \frac{q^n - q}{(q-1)(n-1)} \sim \frac{q^n}{(q-1)n}$ (recovered as $h \to \infty$ of our Theorem 2B / Theorem 1.4).
2. **Tenengolts (1984, *IEEE Trans. Inf. Theory* 30(5):766–769):**
   - Partitions $\Sigma_q^n$ into $q n$ cosets $T_{a, b}(n; q)$ via $\sum x_i \equiv a \pmod q$ and binary-signature VT sum $\pmod n$, giving $\max_{a, b} |T_{a, b}(n; q)| \ge \frac{q^n}{q n}$ (redundancy $\le \log_q n + 1$ symbols). On $S_q(n, h)$, exact DP in `THEORY_ASYMPTOTICS.md` §4.2 showed `max/avg` collapses to $1.0014$ at $(4, 2, 12)$.
3. **Differential VT (D-VT) codes — Nguyen, Cai, & Siegel (2024, *IEEE Trans. Inf. Theory*, Oct. 2024; arXiv:2311.04578) and Babu, Krishnamoorthy, Roth, & Siegel (ISIT 2025):**
   - Replace Tenengolts's two-stage binary signature with a single congruence directly on the $q$-ary differential vector $y_k = (x_k - x_{k+1}) \bmod q$ ($x_{n+1} = 0$):
     $$\mathrm{DVT}_s(q, n) \;:=\; \left\{x \in \Sigma_q^n \;:\; \sum_{k=1}^n k\, y_k \equiv s \pmod{q n}\right\}.$$
   - **What they improve:** Linear-time systematic encoders achieving redundancy $\le \lceil \log_q n \rceil + 1$ symbols (saving $\ge 2 + \log_q 3$ redundant symbols over prior encoders).
   - **What they do NOT improve:** The number of cosets is still $q n$. Babu et al. (ISIT 2025) characterized exact D-VT cardinalities for all $(q, n, s)$, showing coset sizes are uniform or within $\pm 1$ of $q^n/(qn)$ in their characterized classes — still asymptotic constant $\frac{1}{q}$, not $\frac{1}{q - 1}$.
4. **Levenshtein (1992, *Discrete Math. Appl.* 2(3):241–258), Cullina–Kulkarni–Kiyavash (2012/2014), & Helberg codes (Helberg–Ferreira 2002; Le–Nguyen 2016):**
   - Levenshtein (1992) studies perfect single-deletion codes over $\Sigma_q^n$ and permutations; while binary VT codes match $2^n/n$, no $q \ge 3$ family beating $q^n/(qn)$ asymptotically is obtained.
   - Cullina, Kulkarni, & Kiyavash (*Restricted Composition Deletion Correcting Codes*; *Two Approaches...*) recover Tenengolts's $q$-ary codes as a special case without asymptotically surpassing $q^n/(qn)$ for general $q \ge 3$.
   - Helberg codes use exponentially growing weights for $t \ge 2$ deletions and suffer $\Omega(n)$ redundancy (exponentially smaller than $q^n/(qn)$).
5. **Why standard probabilistic hypergraph-packing tools (Rödl nibble / Pippenger–Spencer) do not close $1/q$ vs.\ $1/(q-1)$:**
   - In $H_1(\Sigma_q^n)$, typical hyperedge size is $k = r(x) \approx \frac{q-1}{q} n$ (growing linearly with $n$) while vertex degree is $D = (q - 1) n + 1$, so the degree-to-uniformity ratio $D/k \approx q = O(1)$ is constant rather than diverging; hence constant-uniformity / $D \gg k$ nibble theorems do not apply.

### 3.2 Computational Audit of Differential VT (D-VT) Codes Restricted to $S_q(n, h)$

Although D-VT codes restrict cleanly to $S_q(n, h)$ and yield a valid single-indel lower bound $\ge |S_q(n, h)| / (qn)$ (with simpler single-syndrome structure than Tenengolts), exact DP evaluation in `verify_levenshtein_extensions.py` (`dvt_constrained_audit`, verified $0$ unconstrained collisions for $q=3, n \le 6$ and $q=4, n \le 5$, and cross-checked against brute force at $n = 4$) shows that D-VT cosets on $S_q(n, h)$ converge **even more rapidly** to uniformity than Tenengolts cosets:

| $(q, h)$ | $n = 4$ `max/avg` | $n = 6$ `max/avg` | $n = 8$ `max/avg` | $n = 10$ `max/avg` | $n = 12$ `max/avg` | $n = 12$ `min/avg` | $|S_q(12, h)|$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $(3, 1)$ | 1.000000 | 1.125000 | 1.000000 | 1.015625 | 1.007812 | 0.996094 | 6,144 |
| $(3, 2)$ | 1.272727 | 1.097561 | 1.045752 | 1.011384 | 1.004458 | 0.997771 | 204,576 |
| $(4, 1)$ | 1.185185 | 1.037037 | 1.016918 | 1.004928 | 1.001473 | 0.998628 | 708,588 |
| $(4, 2)$ | 1.052632 | 1.010989 | 1.003058 | 1.000124 | **1.000073** | 0.999940 | 9,728,748 |
| $(4, 3)$ | 1.015873 | 1.012195 | 1.000846 | 1.000467 | **1.000066** | 0.999970 | 14,980,572 |

**Bottom line for Open Problem (iii):**
1. The **upper-bound / LP-limit half** of Open Problem (iii) is now **completely resolved for all $(q, h) \neq (2, 1)$ and all fixed $t \ge 1$** (Theorem 1.4: exact limit $t!(C^*_{q, h})^t$, plus sharp constrained GV and $\Omega(\ln n)$-improved Shearer lower bounds in Theorems 2.1–2.2).
2. For $q \ge 3, t = 1$, closing the remaining constant factor $q C^*_{q, h} = \frac{q}{q - 1 - p_h(q, h)}$ ($1.415\times$ at $q = 4, h = 2$) reduces as $h \to \infty$ to the **still-open classical unconstrained problem** of improving the $\frac{1}{q}$ leading constant of Tenengolts (1984) and Nguyen–Cai–Siegel (2024) toward Levenshtein's $\frac{1}{q - 1}$ upper bound.
