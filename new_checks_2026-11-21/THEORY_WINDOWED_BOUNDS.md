# Windowed Levenshtein Sphere-Packing Bounds, Constrained Constant-Suffix Lifting over $S_q(n, h)$, and Sharper Explicit $t = 1$ Codes (`slcodes`)

_Prepared by `@levenshtein-windowed`. Backing script: [verify_windowed_bounds.py](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/verify_windowed_bounds.py) (pure Python 3.12 stdlib, import-safe). Machine-readable checkpoint: [result_windowed_bounds.json](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/result_windowed_bounds.json) (all assertions passed in 5.952s)._

> **Epistemic caveat:** All pen-and-paper proofs below were verified by exhaustive small-parameter testing across $t = 1$ and $t = 2$ (plus $t = 3, 4$ universal-criterion and scaling checks) and audited line-by-line against boundary cases and metric-free discipline (zero metric axioms invoked on $d_{\mathrm{SL}}$), but still require independent human mathematician referee review prior to publication.

---

## 0. Executive Summary & Epistemic Status

This document extends classical Levenshtein sphere-packing bounds and constant-suffix lifting theorems to the fixed-window edit channel $B_t$ (both unconstrained $\Sigma_q^n$ and homopolymer-constrained $S_q(n, h)$) and sharpens explicit $t = 1$ windowed constructions:

| Result | Statement Summary | Status | Scope | Backing Evidence (`result_windowed_bounds.json`) |
|---|---|---|---|---|
| **Theorem W.1** | Exact closed-form $|B_1(w)| = 2(q-1)n + q\,r(w) - (q-1)k(w) - a(w) - q + 1 - \mathbf{1}_{r(w)\ge 2}$, exact 4-way overlaps, exact global min/max, and exact mean $\mathbb{E}[|B_1(w)|] = 3(q-1)n - 2q + 3q\cdot q^{-n}$ | `PROVED` + `VERIFIED` | All $q \ge 2, n \ge 1$ | §1; 3,478 strings exhaustively checked (`q=2,n=1..9`; `q=3,n=1..6`; `q=4,n=1..5`), 0 violations |
| **Theorem W.2 & Cor. W.2.1** | Exact LP limit $\lim_{n\to\infty}\frac{n\,\nu^*_{\mathrm{ball}}(q,n,1)}{q^n} = \frac{1}{3(q-1)}$ ($3\times$ tighter than classical 1-edit/1-indel); strict asymptotic capacity penalty $\limsup \frac{\alpha_{\mathrm{ball}}(2,n,1)}{A_1^{\mathrm{edit}}(2,n)} \le \frac{2}{3} < 1$ | `PROVED` + `VERIFIED` | All $q \ge 2$ | §2; 12 exact orbit-reduced Simplex LPs (`q=2..4`, unreduced diff `0.0`) |
| **Theorem W.3** | General-$t$ typical windowed ball constant $c_t(q) = \frac{(q-1)^t}{t!}\sum_{a+b+c=t}\binom{t}{a,b,c}q^{-\min(b,c)}$ and exact LP limit $\lim_{n\to\infty}\frac{n^t\,\nu^*_{\mathrm{ball}}(q,n,t)}{q^n} = \frac{1}{c_t(q)}$ ($7 + 2/q$ times tighter than $D_2$ at $t=2$) | `PROVED` + `VERIFIED` | All $q \ge 2$, fixed $t \ge 1$ | §3; exact $|B_2|$ enumeration (`q=2..4`), 6-bucket $O(1/n)$ overlap scaling to $n=100$, 7 exact $t=2$ LPs |
| **Theorem W.4** | Constrained windowed packing UBs over $S_q(n,h)$ for $t=1$ and general $t\ge 1$ via closed-form Parry $c_{\mathrm{sub}}(q,h)$, bimodal boundary dual $V_t^*$, and exact $h=1$ LP limit $\frac{q-1}{(q-2)(3q-4)}$ | `PROVED` + `VERIFIED` | All $(q,h)\ne(2,1)$, fixed $t \ge 1$ | §4; 6 empirical $c_{\mathrm{sub}}$ checks, 17 exact constrained LPs (`q=2..4, h=1,2`) |
| **Theorem W.5** | Complete constrained constant-suffix lifting for ALL $(q,h)\ne(2,1)$ and ALL $t \ge 1$: sharp length $2t+1$ via disjoint-alphabet $(B_1, B_2)$ for DNA $q \ge 4, h \ge 1$ (and $q=3, h\ge t$; $q=2, h\ge t+1$); explicit $L = 6t$ 3-block suffix $(01)^t(21)^t(01)^t$ for $q=3,h=1$ and explicit $O(t)$ dyadic halving-block suffix for $q=2,h\ge 2$ + exact shortest $t=2$ witnesses (`010212` len 6; `0011010` len 7) | `PROVED` + `VERIFIED` | All $(q,h)\ne(2,1)$, all $t \ge 1$ | §5; universal $k$-independent criterion $t=1..4$, 8 exhaustive pairwise regimes (0 viol.), 4,008 `lev_dist` block checks (0 viol.) |
| **Theorem W.6** | Constrained three-tier capacity equivalence $\alpha_{\mathrm{ball}}(S_q(n,h),t) = \Theta(\alpha_{\mathrm{SL}}) = \Theta(A_t^{\mathrm{edit}})$ and unconditional separation $\alpha_{\mathrm{ball}}(S_q(n,h),t)/A_{\mathrm{CF}}(S_q(n,h),t) = \Omega_{q,h,t}(\ln n) \to \infty$ | `PROVED` + `VERIFIED` | All $(q,h)\ne(2,1)$, all $t \ge 1$ | §6; 11 constrained $G_2(S_q(k,h))$ local-sparsity tables |
| **Theorem W.7** | Exact $2\times$-sharper explicit binary fixed-window 1-edit code $C^{\mathrm{adapt}}_{n,a} = \{x\cdot(\overline{x_k})^2 : x \in \mathrm{VT}_a(n-2; 2(n-2))\}$: size $\ge \lceil\frac{2^n}{8(n-2)}\rceil$ (beats `16(n-3)`), zero-loss in $S_2(n,h)$ ($h \ge 2$, attains exact optima at $n=9, 11$!), plus proved sharpness obstructions (`2k-1`, all constant 2-bit & adaptive 1-bit suffixes for $M = \infty$) | `PROVED` + `VERIFIED` | All $n \ge 3$ (constrained: all $h \ge 2$) | §7.1; exhaustive 0-collision checks across ALL cosets $n=3..13$ (unconstrained & $h=2,3$) + sharpness witnesses |
| **Proposition W.8** | Explicit DNA ($q=4$) bit-channel adaptive 2-symbol VT code $x \mapsto x \cdot (3-x_k)^2$ (zero $B_1$-collisions, zero-loss in $S_4(n,h)$ for $h \ge 2$) and constrained lifting of $q$-ary 1-edit codes | `PROVED` + `VERIFIED` | All $n \ge 3, h \ge 2$ | §7.2; exhaustive 0-collision verification across all 36 ($n=5$) and 64 ($n=6$) cosets |

**Notation & Dependencies.** We follow [THEORY_CHANNEL_PROOFS.md](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/THEORY_CHANNEL_PROOFS.md), [THEORY_ASYMPTOTICS.md](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/THEORY_ASYMPTOTICS.md), and [THEORY_CONSTRAINED_PROOFS.md](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/THEORY_CONSTRAINED_PROOFS.md) verbatim: $d_L$ is the Levenshtein metric, $d_{\mathrm{SL}}$ is sequence–Levenshtein distance, $B_t(w) = \{\mathrm{win}_n(x\cdot z) : x \in E_t(w), z \in \Sigma_q^{\mathbb{N}}\} = \{p \in \Sigma_q^n : d_{\mathrm{SL}}(w, p) \le t\}$ (Theorem 4.1 of `THEORY_CHANNEL_PROOFS.md`), $r(w)$ is the number of maximal runs of $w$, and $S_q(n, h) \subseteq \Sigma_q^n$ is the set of strings with maximum homopolymer run length $\le h$ and Perron–Frobenius growth rate $\lambda_{q, h}$. For any ambient set $S \subseteq \Sigma_q^n$, the windowed fractional packing optimum is
$$\nu^*_{\mathrm{ball}}(S, t) \;:=\; \max\Bigl\{\sum_{w \in S} c_w \;:\; \sum_{w \in S :\, p \in B_t(w)} c_w \le 1\;\;\forall p \in B_t(S),\;\; c_w \ge 0\Bigr\} \;=\; \min\Bigl\{\sum_{p \in B_t(S)} y_p \;:\; \sum_{p \in B_t(w)} y_p \ge 1\;\;\forall w \in S,\;\; y_p \ge 0\Bigr\},$$
and $\nu^*_{\mathrm{ball}}(q, n, t) := \nu^*_{\mathrm{ball}}(\Sigma_q^n, t)$. Every zero-error fixed-window $t$-edit code $C \subseteq S$ satisfies $|C| \le \alpha_{\mathrm{ball}}(S, t) \le \nu^*_{\mathrm{ball}}(S, t)$.

---

## 1. Exact Closed-Form Formula for $|B_1(w)|$, Pairwise Overlaps, Extrema, and Moments

For any $q \ge 2$, $n \ge 1$, and $w = w_1 \cdots w_n \in \Sigma_q^n$, define three exact structural statistics of $w$:
- $r(w) \in \{1, \dots, n\}$: the number of maximal homopolymer runs of $w$,
- $k(w) \in \{1, \dots, n\}$: the length of the **final run** of $w$ (so $w_{n-k(w)+1} = \dots = w_n$, and $w_{n-k(w)} \ne w_n$ if $k(w) < n$),
- $a(w) \in \{0, \dots, n - 1\}$: the **alternating-suffix excess** of $w$, defined by $a(w) = 0$ if $n = 1$ or $w_{n-1} = w_n$ (equivalently $k(w) \ge 2$), and otherwise
  $$a(w) \;:=\; \max\bigl\{m \in \{1, \dots, n - 1\} : w_{n - j} = w_{n - (j \bmod 2)}\ \forall\, 0 \le j \le m\bigr\}$$
  (so $a(w) + 1$ is the length of the longest period-2 strictly alternating suffix of $w$). Note that $k(w) \ge 2 \implies a(w) = 0$, and $a(w) \ge 1 \implies k(w) = 1$.

Decompose $B_1(w) = S(w) \cup D(w) \cup I(w)$ into the three single-edit window branches:
- $S(w) := \{p \in \Sigma_q^n : d_H(w, p) \le 1\}$ (0 or 1 substitution),
- $D(w) := \{y \cdot c : y \in D_1(w),\; c \in \Sigma_q\}$ (1 deletion + 1 appended context symbol),
- $I(w) := \{\mathrm{win}_n(x) : x \in I_1(w)\} = I_1(w[:n-1])$ (1 insertion + truncation of $w_n$; note inserting $w_n$ at the end of $w[:n-1]$ yields $w$, and inserting after position $n$ of $w$ truncates back to $w$).

### Theorem W.1 (Exact Closed-Form Size of $|B_1(w)|$, Exact Overlaps, Extrema, and Uniform Mean)
*For EVERY $q \ge 2$, $n \ge 1$, and EVERY string $w \in \Sigma_q^n$:*
1. *(Exact branch & intersection cardinalities)*
   $$\begin{aligned}
   |S(w)| &= (q - 1)n + 1, & |D(w)| &= q\, r(w), & |I(w)| &= (q - 1)n + 1, \\
   |S(w) \cap D(w)| &= q + \mathbf{1}_{r(w) \ge 2}, & |S(w) \cap I(w)| &= (q - 1)k(w) + 1, \\
   |D(w) \cap I(w)| &= q + a(w), & |S(w) \cap D(w) \cap I(w)| &= q.
   \end{aligned}$$
2. *(Exact closed-form ball size)*
   $$|B_1(w)| \;=\; 2(q - 1)n + q\, r(w) - (q - 1)k(w) - a(w) - q + 1 - \mathbf{1}_{r(w) \ge 2}.$$
3. *(Exact global extrema)* For all $n \ge 1$, $\min_{w \in \Sigma_q^n} |B_1(w)| = (q - 1)n + 1$ (attained uniquely by the $q$ constant strings $c^n$). Furthermore,
   $$\max_{w \in \Sigma_q^n} |B_1(w)| \;=\; \begin{cases} (3q - 2)n - 2q & \text{if } q \ge 3,\; n \ge 3, \\ 4n - 6 & \text{if } q = 2,\; n \ge 4. \end{cases}$$
4. *(Exact uniform expectation)* Under $w \sim \mathrm{Unif}(\Sigma_q^n)$, for EVERY $q \ge 2$ and EVERY $n \ge 1$:
   $$\mathbb{E}\bigl[|B_1(w)|\bigr] \;=\; 3(q - 1)n - 2q + 3q \cdot q^{-n}.$$
   *In particular, the exact typical linear growth constant is $c_1(q) = 3(q - 1)$.*

**Proof.**
If $n = 1$, then $r = k = 1$, $a = 0$, $S = D = I = \Sigma_q$, and every identity reduces to $q$. Assume $n \ge 2$.
1. **Branch sizes:** $|S(w)| = (q-1)n + 1$ is immediate; $|D_1(w)| = r(w)$ (Levenshtein 1966) gives $|D(w)| = q\,r(w)$; and $|I_1(w[:n-1])| = (q-1)(n-1) + q = (q-1)n + 1$ (Levenshtein 1966).
   - **$S(w) \cap D(w)$:** Write $p = y \cdot c$ with $y \in D_1(w)$, $c \in \Sigma_q$, and $d_H(w, p) \le 1$. Deleting $w_n$ gives $p = w[:n-1]\cdot c$ ($q$ strings, all in $S(w)$). Otherwise $y$ is obtained by deleting a symbol from run $i < r(w)$, say at the rightmost position $m$ of run $i$ (so $w_m \ne w_{m+1}$). Then $p_m = w_{m+1} \ne w_m$ is already a Hamming mismatch against $w$, so $d_H(w, p) \le 1$ holds iff every position $j \in \{m+1, \dots, n-1\}$ satisfies $w_{j+1} = w_j$ AND $c = w_n$. This forces $m = n - k(w)$ (the penultimate run, which exists iff $r(w) \ge 2$) and $c = w_n$, producing the unique extra string $p^* := w[:n-k(w)-1]\cdot w_n^{k(w)+1}$ (distinct from $w[:n-1]\cdot c$ since $p^*_{n-k(w)} = w_n \ne w_{n-k(w)}$). Hence $|S(w) \cap D(w)| = q + \mathbf{1}_{r(w) \ge 2}$.
   - **$S(w) \cap I(w)$:** Clearly $w \in S(w) \cap I(w)$. Let $p \in (S(w) \cap I(w)) \setminus \{w\}$, so $d_H(w, p) = 1$ and $p$ is obtained by inserting some symbol $c$ into $w[:n-1]$ at slot $j \in \{1, \dots, n\}$ (shifting $w_j, \dots, w_{n-1}$ right by 1). Taking the rightmost slot $j$ that produces $p$ ensures either $j = n$ (giving $p = w[:n-1]\cdot c$, $c \ne w_n$: $q - 1$ strings) or $j \le n - 1$ with $c \ne w_j$. In the latter case $p_j = c \ne w_j$ is already a mismatch, so $d_H(w, p) = 1$ forces $p_\ell = w_{\ell-1} = w_\ell$ for all $\ell \in \{j+1, \dots, n\}$, i.e., $w_j = w_{j+1} = \dots = w_n$, meaning $j \in \{n - k(w) + 1, \dots, n - 1\}$. For each of these $k(w) - 1$ slots and each of the $q - 1$ choices $c \ne w_n$, $p$ differs from $w$ solely at position $j$ with symbol $c$, so all $(q - 1)k(w)$ strings are pairwise distinct and distinct from $w$. Thus $|S(w) \cap I(w)| = (q - 1)k(w) + 1$.
   - **$S(w) \cap D(w) \cap I(w)$:** All $q$ strings $w[:n-1]\cdot c$ ($c \in \Sigma_q$) lie in all three branches. When $r(w) \ge 2$, the only remaining element of $S(w) \cap D(w)$ is $p^* = w[:n-k-1]\cdot w_n^{k+1}$ (where $b := w_{n-k} \ne w_n$). In $w[:n-1] = w[:n-k-1]\cdot b \cdot w_n^{k-1}$, symbol $b$ appears at position $n - k$, whereas $p^*$ agrees with $w[:n-1]$ on the prefix of length $n - k - 1$ and has zero copies of $b$ in its remaining suffix $w_n^{k+1}$; hence inserting one symbol into $w[:n-1]$ cannot produce $p^*$, so $p^* \notin I(w)$. Therefore $|S(w) \cap D(w) \cap I(w)| = q$.
   - **$D(w) \cap I(w)$:** Write $u := w[:n-1]$. The $q$ strings $u \cdot c$ ($c \in \Sigma_q$) lie in $D(w) \cap I(w)$. Let $p \in (D(w) \cap I(w)) \setminus \{u \cdot c : c \in \Sigma_q\}$. Then $p = y \cdot c$ where $y \in D_1(w) \setminus \{u\}$ deletes the rightmost position $i \in \{1, \dots, n - k(w)\}$ of a non-final run of $w$ (so $w_i \ne w_{i+1}$), and simultaneously $p$ is obtained by inserting a symbol $d$ into $u$ at its rightmost valid slot $j \in \{1, \dots, n - 1\}$ (slot $j = n$ would give $p = u \cdot d$, excluded; rightmost choice forces $d \ne u_j$). On the deletion side, $p_\ell = u_\ell$ for all $\ell < i$ and $p_i = w_{i+1} \ne w_i = u_i$, so the first mismatch between $p$ and $u$ is strictly at index $i$; on the insertion side, $p_\ell = u_\ell$ for all $\ell < j$ and $p_j = d \ne u_j$, so the first mismatch is strictly at index $j$. Hence **$j = i$** and $d = w_{i+1}$ identically! Comparing the remaining positions $\ell \in \{i + 1, \dots, n\}$ gives $c = p_n = u_{n-1} = w_{n-1}$ at $\ell = n$, and $w_{\ell + 1} = p_\ell = u_{\ell - 1} = w_{\ell - 1}$ for every $\ell \in \{i + 1, \dots, n - 1\}$.
     - If $k(w) \ge 2$: then $i \le n - k(w) \le n - 2$, so $\ell^* := n - k(w) + 1 \in \{i + 1, \dots, n - 1\}$; yet $w_{\ell^* + 1} = w_n$ (inside the final run) while $w_{\ell^* - 1} = w_{n - k(w)} \ne w_n$, contradiction. Thus no extra strings exist, giving $|D(w) \cap I(w)| = q = q + a(w)$.
     - If $k(w) = 1$: then $w_{n-1} \ne w_n$, and the condition $w_{\ell + 1} = w_{\ell - 1}$ for all $\ell \in \{i + 1, \dots, n - 1\}$ holds **if and only if** the suffix $w_i w_{i+1} \cdots w_n$ strictly alternates between $w_n$ and $w_{n-1}$, i.e., $i \in \{n - a(w), \dots, n - 1\}$. Each of these $a(w)$ indices $i$ yields a distinct string $p^{(i)}$ (uniquely distinguished by its first mismatch index $i$ against $u$). Thus $|D(w) \cap I(w)| = q + a(w)$ identically.
2. **Inclusion–exclusion:**
   $$|B_1(w)| = |S| + |D| + |I| - |S \cap D| - |S \cap I| - |D \cap I| + |S \cap D \cap I| = 2(q-1)n + q\,r(w) - (q-1)k(w) - a(w) - q + 1 - \mathbf{1}_{r(w) \ge 2}.$$
3. **Extrema:** Since $S(w) \subseteq B_1(w)$, $|B_1(w)| \ge (q - 1)n + 1$, with equality for $w = c^n$ ($r = 1, k = n, a = 0$); if $r(w) \ge 2$ and $n \ge 2$, then either $k(w) \ge 2$ (so $a = 0, k \le n - 1$, giving $|B_1(w)| \ge (q-1)n + 2q - 1 > (q-1)n + 1$) or $k(w) = 1$ (so $a \le r - 1$, giving $q r - a \ge (q-1)r + 1 \ge 2q - 1$ and $|B_1(w)| \ge 2(q-1)n > (q-1)n + 1$). For the maximum: $k(w) \ge 1$, and whenever $r(w) \ge 2$ and $k(w) = 1$ we have $a(w) \ge 1$. For $q \ge 3, n \ge 3$, maximizing $q r - (q-1)k - a - \mathbf{1}_{r\ge 2}$ achieves $r = n, k = 1, a = 1$ (e.g., $w = 012012\dots$ with $w_{n-2} \ne w_n$), yielding $(3q - 2)n - 2q$ (any $k \ge 2$ has $r \le n - k + 1$, losing at least $(2q - 1)(k - 1) - 1 > 0$). For $q = 2, n \ge 4$, $r = n$ forces $w$ to alternate, so $a = n - 1$ and $|B_1(w)| = 3n - 2$, whereas $r = n - 1, k = 1, a = 1$ (e.g., $w = 010\dots 001$) achieves $2n + 2(n-1) - 1 - 1 - 2 = 4n - 6$ (and any $r \le n - 2$ or $k \ge 2$ gives $\le 4n - 6$).
4. **Uniform expectation:** Under $w \sim \mathrm{Unif}(\Sigma_q^n)$,
   - $\mathbb{E}[r(w)] = 1 + \frac{q-1}{q}(n - 1) \implies q\,\mathbb{E}[r(w)] = (q - 1)n + 1$,
   - $\mathbb{E}[k(w)] = \sum_{j=1}^{n-1} j \frac{q-1}{q} q^{-(j-1)} + n q^{-(n-1)} = \frac{q(1 - q^{-n})}{q - 1} \implies (q-1)\mathbb{E}[k(w)] = q - q \cdot q^{-n}$,
   - $\mathbb{E}[a(w)] = \sum_{m=1}^{n-1} \Pr[a(w) \ge m] = \sum_{m=1}^{n-1} \frac{q-1}{q} q^{-(m-1)} = 1 - q^{-(n-1)} = 1 - q \cdot q^{-n}$,
   - $\mathbb{E}[\mathbf{1}_{r(w) \ge 2}] = 1 - q^{-(n-1)} = 1 - q \cdot q^{-n}$.
   Substituting into (2) yields $\mathbb{E}[|B_1(w)|] = 3(q - 1)n - 2q + 3q \cdot q^{-n}$ identically. $\square$

*Exhaustive verification (`result_windowed_bounds.json["section1_b1_exact"]`, 3,478 strings, 0 violations):*

| $q$ | $n$ | $\min |B_1|$ | $\max |B_1|$ | Exact $\mathbb{E}[|B_1|]$ | Decimal $\mathbb{E}[|B_1|]$ | $\mathbb{E}[|B_1|]/n$ | Limit $c_1(q)$ |
|---:|---:|---:|---:|---|---:|---:|---:|
| 2 | 3 | 4 | 7 | $23/4$ | 5.750000 | 1.916667 | 3 |
| 2 | 5 | 6 | 14 | $179/16$ | 11.187500 | 2.237500 | 3 |
| 2 | 7 | 8 | 22 | $1091/64$ | 17.046875 | 2.435268 | 3 |
| 2 | 9 | 10 | 30 | $5891/256$ | 23.011719 | 2.556858 | 3 |
| 3 | 4 | 9 | 22 | $163/9$ | 18.111111 | 4.527778 | 6 |
| 3 | 6 | 13 | 36 | $2431/81$ | 30.012346 | 5.002058 | 6 |
| 4 | 4 | 13 | 32 | $1795/64$ | 28.046875 | 7.011719 | 9 |
| 4 | 5 | 16 | 42 | $9475/256$ | 37.011719 | 7.402344 | 9 |

---

## 2. Exact Asymptotic Limit of $\nu^*_{\mathrm{ball}}(q, n, 1)$ & Strict Windowed Capacity Penalty

Because $p \in B_t(w) \iff d_{\mathrm{SL}}(w, p) \le t \iff d_{\mathrm{SL}}(p, w) \le t \iff w \in B_t(p)$ (Theorem 4.1 of `THEORY_CHANNEL_PROOFS.md`), the windowed read-ball hypergraph $H_{\mathrm{ball}, t}(\Sigma_q^n)$ has a **symmetric** incidence matrix: every vertex $p \in \Sigma_q^n$ has exact degree $\deg(p) = |B_t(p)|$ identically! This symmetry pins the **exact** asymptotic limit of $\nu^*_{\mathrm{ball}}(q, n, 1)$.

### Theorem W.2 (Windowed Levenshtein Sphere-Packing Bound & Exact LP Limit at $t = 1$)
*For every fixed alphabet size $q \ge 2$:*
$$\frac{n \cdot \nu^*_{\mathrm{ball}}(q, n, 1)}{q^n} \;=\; \frac{1}{3(q - 1)} + O_q\!\left(\sqrt{\frac{\ln n}{n}}\right), \qquad \text{hence} \qquad \lim_{n \to \infty} \frac{n \cdot \nu^*_{\mathrm{ball}}(q, n, 1)}{q^n} \;=\; \frac{1}{3(q - 1)}.$$
*In particular, every zero-error fixed-window 1-edit code $C \subseteq \Sigma_q^n$ satisfies*
$$\alpha_{\mathrm{ball}}(q, n, 1) \;\le\; \nu^*_{\mathrm{ball}}(q, n, 1) \;=\; \left(\frac{1}{3(q - 1)} + o(1)\right) \frac{q^n}{n},$$
*sharpening the classical isolated 1-edit / 1-indel Levenshtein sphere-packing ceiling $\frac{1}{q-1}\frac{q^n}{n}$ by an exact factor of **$3\times$**.*

**Proof.** Set $\varepsilon_n := \sqrt{\frac{\ln n}{n - 1}}$ and $L_n := \lceil 2 \log_q n \rceil + 1$, and define the typical set
$$G_n \;:=\; \left\{w \in \Sigma_q^n \;:\; \left|r(w) - 1 - \frac{q - 1}{q}(n - 1)\right| \le \varepsilon_n (n - 1),\;\; k(w) \le L_n,\;\; a(w) \le L_n\right\},$$
and $B_n := \Sigma_q^n \setminus G_n$. Since $r(w) - 1 \sim \mathrm{Bin}(n - 1, \frac{q-1}{q})$ under $w \sim \mathrm{Unif}(\Sigma_q^n)$, Hoeffding's inequality gives $\Pr[|r(w) - \mathbb{E}[r(w)]| > \varepsilon_n(n-1)] \le 2 e^{-2\varepsilon_n^2(n-1)} = 2 n^{-2}$, while $\Pr[k(w) > L_n] = q^{-L_n} \le q^{-1} n^{-2}$ and $\Pr[a(w) > L_n] = \frac{q-1}{q} q^{-L_n} \le n^{-2}$. By the union bound, $|B_n| \le 4 q^n / n^2 = o(q^n / n)$.
- **Upper bound (dual feasible):** For every $w \in G_n$, Theorem W.1(2) gives
  $$|B_1(w)| \;\ge\; 2(q - 1)n + q\left(\frac{q - 1}{q} - \varepsilon_n\right)(n - 1) - q L_n - q \;=\; \bigl(3(q - 1) - q \varepsilon_n\bigr) n - O_q(\ln n) \;=:\; M_{\min}(n).$$
  Setting $y_p := \frac{1}{M_{\min}(n)} + \mathbf{1}_{p \in B_n}$ for all $p \in \Sigma_q^n$ is dual-feasible for $\tau^*_{\mathrm{ball}} = \nu^*_{\mathrm{ball}}$ (for $w \in G_n$, $\sum_{p \in B_1(w)} y_p \ge |B_1(w)|/M_{\min}(n) \ge 1$; for $w \in B_n$, $w \in B_1(w)$ contributes $\ge 1$). Hence
  $$\nu^*_{\mathrm{ball}}(q, n, 1) \;\le\; \frac{q^n}{M_{\min}(n)} + |B_n| \;=\; \left(\frac{1}{3(q - 1)} + O_q\!\left(\sqrt{\frac{\ln n}{n}}\right)\right) \frac{q^n}{n}.$$
- **Lower bound (primal feasible):** For any $w \in G_n$ and any $p \in B_1(w)$, Lemma 3.1 (`THEORY_CHANNEL_PROOFS.md`) gives $d_L(w, p) \le 2$, and each single edit changes the run count by at most $2$, so $r(p) \le r(w) + 4$. By symmetry ($w \in B_1(p)$) and Theorem W.1(2) (dropping the nonpositive terms $-(q-1)k(p) - a(p) - q + 1 - \mathbf{1}_{r\ge 2} \le 0$), every $p \in B_1(G_n)$ satisfies
  $$\deg_{G_n}(p) \;\le\; |B_1(p)| \;\le\; 2(q - 1)n + q\, r(p) \;\le\; \bigl(3(q - 1) + q \varepsilon_n\bigr) n + 5q \;=:\; M_{\max}(n).$$
  Setting $c_w := 1 / M_{\max}(n)$ for $w \in G_n$ and $c_w := 0$ for $w \in B_n$ is primal-feasible, yielding
  $$\nu^*_{\mathrm{ball}}(q, n, 1) \;\ge\; \frac{|G_n|}{M_{\max}(n)} \;=\; \left(\frac{1}{3(q - 1)} - O_q\!\left(\sqrt{\frac{\ln n}{n}}\right)\right) \frac{q^n}{n}. \quad \square$$

### Corollary W.2.1 (Asymptotic Strict Capacity Penalty vs. Classical Isolated 1-Edit Coding)
*For binary alphabets ($q = 2, t = 1$), fixed-window extraction provably incurs an asymptotic capacity loss of at least $1/3$ relative to classical isolated single-edit codes:*
$$\limsup_{n \to \infty} \frac{\alpha_{\mathrm{ball}}(2, n, 1)}{A_1^{\mathrm{edit}}(2, n)} \;\le\; \frac{1/3}{1/2} \;=\; \frac{2}{3} \;<\; 1.$$

**Proof.** Levenshtein's binary single-edit code $\mathrm{VT}_{a^*}(n; 2n)$ (self-contained proof in Theorem H.4(1) of `THEORY_ASYMPTOTICS.md`) attains $A_1^{\mathrm{edit}}(2, n) \ge \frac{2^n}{2n}$, while Theorem W.2 gives $\alpha_{\mathrm{ball}}(2, n, 1) \le (\frac{1}{3} + o(1))\frac{2^n}{n}$. $\square$

*Exact small-$n$ Simplex LP verification (`result_windowed_bounds.json["section2_general_t_and_lp"]["lp_unconstrained_t1"]`; orbit-reduced vs. unreduced diff $= 0.0$ for all $q^n \le 32$):*

| $(q, n)$ | $q^n$ | $S_q$ orbits | Exact $\nu^*_{\mathrm{ball}}(q, n, 1)$ | $n\,\nu^*_{\mathrm{ball}}/q^n$ | Exact limit $\frac{1}{3(q-1)}$ |
|---|---:|---:|---:|---:|---:|
| $(2, 4)$ | 16 | 8 | 2.000000 | 0.500000 | 0.333333 |
| $(2, 6)$ | 64 | 32 | 5.048658 | 0.473312 | 0.333333 |
| $(2, 8)$ | 256 | 128 | 13.502071 | 0.421940 | 0.333333 |
| $(3, 4)$ | 81 | 14 | 4.893660 | 0.241662 | 0.166667 |
| $(3, 5)$ | 243 | 41 | 10.758736 | 0.221373 | 0.166667 |
| $(4, 4)$ | 256 | 15 | 9.813820 | 0.153341 | 0.111111 |
| $(4, 5)$ | 1,024 | 51 | **28.815287** | 0.140700 | 0.111111 |

*(Note: exact $\nu^*_{\mathrm{ball}}(4, 5, 1) = 28.815$ immediately sharpens the certified integer upper bound $\alpha_{\mathrm{ball}}(4, 5, 1) \le 31$ from `SOLVER_REPORT.md` to $\alpha_{\mathrm{ball}}(4, 5, 1) \le \lfloor 28.815 \rfloor = \mathbf{28}$!)*

---

## 3. General-$t$ Typical Windowed Ball Constant $c_t(q)$ & Exact Limit of $\nu^*_{\mathrm{ball}}(q, n, t)$

### Theorem W.3 (General-$t$ Windowed Sphere-Packing Bound & Exact LP Limit)
*Fix any alphabet size $q \ge 2$ and any integer error budget $t \ge 1$, and define*
$$c_t(q) \;:=\; \frac{(q - 1)^t}{t!} \sum_{\substack{a, b, c \ge 0 \\ a + b + c = t}} \binom{t}{a, b, c}\, q^{-\min(b, c)} \;=\; (q - 1)^t \sum_{\substack{a, b, c \ge 0 \\ a + b + c = t}} \frac{q^{-\min(b, c)}}{a!\, b!\, c!}.$$
*(Explicitly: $c_1(q) = 3(q-1)$, $c_2(q) = (q-1)^2(\frac{7}{2} + \frac{1}{q})$, $c_3(q) = (q-1)^3(\frac{5}{2} + \frac{2}{q})$.)*
1. *(Typical ball concentration)* *There exists a subset $G_n \subseteq \Sigma_q^n$ with $|\Sigma_q^n \setminus G_n| = O_{q,t}(q^n / n^{t+1})$ such that every $w \in G_n$ satisfies $|B_t(w)| = (c_t(q) \pm o(1)) n^t$.*
2. *(Exact asymptotic LP limit)*
   $$\lim_{n \to \infty} \frac{n^t \cdot \nu^*_{\mathrm{ball}}(q, n, t)}{q^n} \;=\; \frac{1}{c_t(q)}, \qquad \text{and hence} \qquad \alpha_{\mathrm{ball}}(q, n, t) \;\le\; \left(\frac{1}{c_t(q)} + o(1)\right) \frac{q^n}{n^t}.$$

**Proof.**
Set $L := \lceil (t + 4) \log_q n \rceil$ and $\varepsilon_n := \sqrt{\frac{(t + 2)\ln n}{2(n - 1)}}$. Call $w \in \Sigma_q^n$ **$L$-unique** if all $n - L + 1$ length-$L$ substrings $w[i : i + L - 1]$ ($1 \le i \le n - L + 1$) are pairwise distinct. For any $1 \le i < j \le n - L + 1$, conditioning left-to-right on $w_1, \dots, w_{j-1}$ determines $w_j = w_i, w_{j+1} = w_{i+1}, \dots, w_{j+L-1} = w_{i+L-1}$ sequentially (even when the windows overlap, since $i + r < j + r$), which holds with exact probability $q^{-L}$. Union bounding over all $\binom{n - L + 1}{2} \le n^2$ pairs gives $\Pr[w \text{ not } L\text{-unique}] \le n^2 q^{-L} \le n^{-(t + 2)}$. Define
$$G_n \;:=\; \left\{w \in \Sigma_q^n : w \text{ is } L\text{-unique and } \left|r(w) - 1 - \frac{q - 1}{q}(n - 1)\right| \le \varepsilon_n (n - 1)\right\}.$$
By Hoeffding's inequality and the union bound, $|B_n| := |\Sigma_q^n \setminus G_n| \le (2 + 1) q^n / n^{t+2} = o(q^n / n^t)$.

**Step 1 (Lower bound on $|B_t(w)|$ for $w \in G_n$ via canonical well-separated edit scripts):**
For $w \in G_n$ ($n$ large enough that $n > 6t L$), let $A := \{L + 1, \dots, n - 2L\}$ and $R(w) := \{i \in A : w_i \ne w_{i+1}\}$ (run-ends inside $A$, so $|R(w)| \ge r(w) - 3L - 1 = (\frac{q-1}{q} - \varepsilon_n - O(\frac{\ln n}{n})) n$). Define a **canonical well-separated tuple** $(\sigma, z)$ for $w$ by:
- choosing $(a, b, c)$ with $a + b + c = t$ and $t$ sorted positions $i_1 < i_2 < \dots < i_t$ in $A$ with pairwise spacing $i_{m+1} - i_m \ge 3L$, partitioned into $a$ substitutions, $b$ deletions (all required to lie in $R(w)$), and $c$ insertions;
- for each substitution at $i_m$, choosing $s_m \in \Sigma_q \setminus \{w_{i_m}\}$ ($q - 1$ choices) and replacing $w_{i_m} \to s_m$;
- for each deletion at $i_m \in R(w)$, deleting $w_{i_m}$;
- for each insertion at $i_m$, choosing $s_m \in \Sigma_q \setminus \{w_{i_m}\}$ ($q - 1$ choices) and inserting $s_m$ immediately before $w_{i_m}$;
- if $b > c$, choosing a right context $z \in \Sigma_q^{b - c}$ ($q^{b - c}$ choices) and outputting $p = \sigma(w) \cdot z$; if $b \le c$, outputting $p = \sigma(w)[:n]$ (truncating $c - b$ symbols).

*Injectivity claim:* For every $L$-unique $w$, the map $(\sigma, z) \mapsto p \in B_t(w)$ is **injective**. Indeed, suppose two canonical tuples $(\sigma, z)$ and $(\sigma', z')$ produce the identical length-$n$ window $p$. We prove by induction on $m = 1, \dots, t$ that their $m$-th edits agree identically (position, type, and symbol). Assume edits $1, \dots, m - 1$ match, yielding a known cumulative shift $\delta_{m-1} := (\#\text{dels} - \#\text{ins}) \in [-(m-1), m-1]$ after edit $m - 1$. For any canonical edit at position $i_m$:
- substitution sets $p[i_m - \delta_{m-1}] = s_m \ne w[i_m]$;
- deletion at $i_m \in R(w)$ sets $p[i_m - \delta_{m-1}] = w[i_m + 1] \ne w[i_m]$;
- insertion before $i_m$ sets $p[i_m - \delta_{m-1}] = s_m \ne w[i_m]$.
Hence in all three cases, $j_m := i_m - \delta_{m-1}$ is the **first index** after edit $m - 1$ where $p[j] \ne w[j + \delta_{m-1}]$, uniquely determining $i_m = i'_m$. Because both $\sigma$ and $\sigma'$ have spacing $\ge 3L$ and $i_m \le n - 2L$ (so $j_m + L \le n - 2L + t + L < n - t$), neither script modifies the next $L$ emitted symbols $p[j_m + 1 : j_m + L]$, which equal $w[i_m + \Delta : i_m + \Delta + L - 1]$ with $\Delta = 0$ (insertion), $\Delta = 1$ (substitution), or $\Delta = 2$ (deletion). By $L$-uniqueness of $w$, these three length-$L$ substrings are pairwise distinct, uniquely identifying the edit type $\tau_m = \tau'_m$, and when $\tau_m \in \{\mathrm{sub}, \mathrm{ins}\}$, $s_m = p[j_m] = s'_m$. After recovering all $t$ edits identically, $(b, c)$ is known, and if $b > c$ then $z = p[n - (b - c) + 1 : n] = z'$.

*Counting canonical tuples:* For fixed $(a, b, c)$ with $a + b + c = t$, choosing $b$ distinct positions from $R(w)$ ($\binom{|R(w)|}{b}$ ways) and $a$ substitution + $c$ insertion positions from $A$ ($\frac{|A|!}{a!\,c!\,(|A|-a-c)!}$ ways), then removing tuples where any two chosen positions lie within distance $< 3L$ (at most $\binom{t}{2}(6L)n^{t-1} = O_t(L n^{t-1})$ tuples), and multiplying by $(q - 1)^{a + c} q^{\max(0, b - c)}$ gives
$$\frac{|R(w)|^b}{b!}\, \frac{n^{a + c}}{a!\, c!}\, (q - 1)^{a + c}\, q^{\max(0, b - c)} - O_{q, t}(L n^{t - 1}) \;=\; \frac{(q - 1)^t\, q^{-\min(b, c)}}{a!\, b!\, c!}\, n^t - O_{q, t}(\varepsilon_n n^t),$$
since $q^{-b} \cdot q^{\max(0, b - c)} = q^{-\min(b, c)}$. Summing over all $a + b + c = t$ yields $|B_t(w)| \ge (c_t(q) - O_{q, t}(\varepsilon_n)) n^t$ for every $w \in G_n$.

**Step 2 (Upper bound on $|B_t(p)|$ for every $p \in \Sigma_q^n$ as a function of $r(p)$):**
Every $u \in B_t(p)$ arises from a minimum-cost edit script of $a$ substitutions, $b$ deletions, and $c$ insertions ($a + b + c \le t$) followed by appending $\max(0, b - c)$ context symbols or truncating $\max(0, c - b)$ symbols. Scripts with $a + b + c \le t - 1$ contribute at most $O_{q, t}(n^{t - 1})$ strings. In any minimum-cost script of length $a + b + c = t$, no inserted symbol is subsequently deleted or substituted and no deleted symbol is substituted, so we may apply:
1. the $b$ deletions directly to $p$, yielding $v_1 \in D_b(p)$: deleting $d_j$ symbols from run $j$ ($1 \le j \le r(p)$, $\sum d_j = b$) determines $v_1$ uniquely, so $|D_b(p)| \le \binom{r(p) + b - 1}{b}$;
2. the $a$ substitutions on $v_1$, yielding $v_2$ ($\le \binom{n}{a}(q - 1)^a$ choices);
3. the $c$ insertions on $v_2$, yielding $x \in I_c(v_2)$ (by Levenshtein 1966, $|I_c(v_2)| = \sum_{j=0}^c \binom{|v_2| + c}{j}(q - 1)^j = \frac{(q - 1)^c}{c!} n^c + O_{q, c}(n^{c - 1})$);
4. windowing to length $n$ ($\le q^{\max(0, b - c)}$ choices).
Summing over $a + b + c = t$ yields, for EVERY $p \in \Sigma_q^n$:
$$|B_t(p)| \;\le\; \sum_{a + b + c = t} \frac{r(p)^b\, n^{a + c}}{a!\, b!\, c!}\, (q - 1)^{a + c}\, q^{\max(0, b - c)} + O_{q, t}(n^{t - 1}).$$

**Step 3 (Exact asymptotic LP limit):**
- *Dual UB:* Weight $y_p = \frac{1}{(c_t(q) - O(\varepsilon_n)) n^t} + \mathbf{1}_{p \in B_n}$ gives $\nu^*_{\mathrm{ball}}(q, n, t) \le (\frac{1}{c_t(q)} + O_{q,t}(\varepsilon_n)) q^n / n^t$.
- *Primal LB:* For every $w \in G_n$ and every $p \in B_t(w)$, Lemma 3.1 gives $d_L(w, p) \le 2t$, hence $r(p) \le r(w) + 4t \le (\frac{q-1}{q} + \varepsilon_n) n + 4t + 1$. By symmetry ($w \in B_t(p)$) and Step 2, $\deg_{G_n}(p) \le |B_t(p)| \le (c_t(q) + O_{q,t}(\varepsilon_n)) n^t$ for every $p \in B_t(G_n)$. Setting $c_w = 1 / ((c_t(q) + O_{q,t}(\varepsilon_n)) n^t)$ on $G_n$ and $0$ on $B_n$ is primal-feasible, yielding $\nu^*_{\mathrm{ball}}(q, n, t) \ge (\frac{1}{c_t(q)} - O_{q,t}(\varepsilon_n)) q^n / n^t$. $\square$

### Direct Comparison with Classical Isolated $t$-Deletion and $t$-Edit Sphere-Packing Bounds

In the classical isolated $t$-edit channel ($E_t(w) \subseteq \bigcup_{\Delta = -t}^t \Sigma_q^{n + \Delta}$), the length-$(n + \Delta)$ layer yields effective packing constant $c_t^{\mathrm{iso},\Delta}(q) = (q-1)^t \sum_{a+b+c=t,\, c-b=\Delta} \frac{q^{-c}}{a!\,b!\,c!}$ (with the pure $t$-deletion layer $\Delta = -t$ giving $c_t^{\mathrm{del}}(q) = \frac{(q-1)^t}{t!}$). Under fixed-window extraction $B_t(w)$, **all $2t + 1$ length layers collapse into $\Sigma_q^n$ and add together** (with positive-$\Delta$ truncation layers further boosted from $q^{-c}$ to $q^{-b}$):

| $t$ | $q$ | Exact $c_t(q)$ | Windowed limit $1/c_t(q)$ | Classical $D_t$ limit $t!/(q-1)^t$ | Sharpening vs. $D_t$ | Best isolated layer $\Delta^*$ | Sharpening vs. best isolated layer |
|---:|---:|---|---:|---:|---:|---:|---:|
| 1 | 2 | $3$ | 0.333333 | 1.000000 | **$3.00\times$** | $-1$ (tied $0$) | **$3.00\times$** |
| 1 | 3 | $6$ | 0.166667 | 0.500000 | **$3.00\times$** | $-1$ (tied $0$) | **$3.00\times$** |
| 1 | 4 | $9$ | 0.111111 | 0.333333 | **$3.00\times$** | $-1$ (tied $0$) | **$3.00\times$** |
| 2 | 2 | $4$ | 0.250000 | 2.000000 | **$8.00\times$** | $-1$ | **$4.00\times$** |
| 2 | 3 | $46/3$ | 0.065217 | 0.500000 | **$7.67\times$** | $-1$ | **$3.83\times$** |
| 2 | 4 | $135/4$ | 0.029630 | 0.222222 | **$7.50\times$** | $-1$ | **$3.75\times$** |
| 3 | 2 | $7/2$ | 0.285714 | 6.000000 | **$21.00\times$** | $-1$ | **$4.67\times$** |
| 3 | 4 | $81$ | 0.012346 | 0.222222 | **$18.00\times$** | $-1$ | **$4.80\times$** |
| 4 | 4 | $9153/64$ | 0.006992 | 0.296296 | **$42.38\times$** | $-2$ | **$6.05\times$** |

*(Corroborated by exact $|B_2(w)|$ enumeration at $q=2, n=4..8$; $q=3, n=4..5$; $q=4, n=4$, and large-$n$ 6-bucket decomposition in `result_windowed_bounds.json["section2_general_t_and_lp"]["b2_large_n_bucket_scaling"]`, showing pairwise overlap fraction scaling strictly as $O(1/n)$: e.g., at $q = 2$, $\mathrm{ov}\cdot n = 19.23, 17.05, 16.49$ at $n = 30, 60, 100$ with $|B_2(w)|/n^2 = 3.7715 \to 4.0000$.)*

---

## 4. Constrained Windowed Sphere-Packing Upper Bounds over $S_q(n, h)$

Over $S_q(n, h)$ with $(q, h) \ne (2, 1)$ (i.e., $(q - 1)h \ge 2$, ensuring $\lambda_{q, h} > 1$), let $P(\ell) := (q - 1)\lambda_{q, h}^{-\ell}$ ($\ell = 1, \dots, h$) be the Parry stationary run-length distribution, $\mathbb{E}[L] = \sum_{\ell=1}^h \ell P(\ell)$, $p_h(q, h) = P(h)/\mathbb{E}[L]$ (stationary frequency of length-$h$ runs), $\bar{d}_0(q, h) = q - 1 - p_h(q, h)$ (safe insertion rate, Lemma 2.3 of `THEORY_CONSTRAINED_PROOFS.md`), and $\mu_{\mathrm{safe}}(q, h) = \bar{d}_0(q, h)/\lambda_{q, h}$ (safe deletion rate, Lemma 2.4).

### Lemma W.4.1 (Exact Closed-Form Parry Safe-Substitution Rate $c_{\mathrm{sub}}(q, h)$)
*For every $(q, h) \ne (2, 1)$, let $N_{\mathrm{sub}}(w) := |\mathrm{Sub}_1(w) \cap S_q(n, h)|$ be the number of homopolymer-preserving single substitutions of $w \in S_q(n, h)$. Under $w \sim \mathrm{Unif}(S_q(n, h))$, $N_{\mathrm{sub}}(w)/n$ concentrates exponentially around the exact Parry mean*
$$c_{\mathrm{sub}}(q, h) \;=\; (q - 1) - \frac{1}{\mathbb{E}[L]}\left[\bigl(1 - P(1)\bigr)\cdot 2 P(h) + P(1)\left(\frac{q - 2}{q - 1}\cdot 2 P(h) + \frac{1}{q - 1}\sum_{\substack{1 \le a, b \le h \\ a + b \ge h}} P(a) P(b)\right)\right] \;>\; 0.$$
*(In particular, at $h = 1, q \ge 3$: $P(1) = 1$, $\mathbb{E}[L] = 1$, giving $c_{\mathrm{sub}}(q, 1) = \frac{(q - 2)^2}{q - 1}$.)*

**Proof.** Consider any interior run $R = a^\ell$ of $w \in S_q(n, h)$ flanked by adjacent runs $b^{\ell_-}$ and $d^{\ell_+}$ ($b \ne a, d \ne a$). Substituting a symbol $w_i \to c \ne a$ inside $R$ violates $S_q(n, h)$ in exactly these cases:
- If $\ell \ge 2$: interior positions $2 \le j \le \ell - 1$ never create an illegal run; the left endpoint ($j = 1$) fails iff $c = b$ and $\ell_- = h$; the right endpoint ($j = \ell$) fails iff $c = d$ and $\ell_+ = h$. Under the Parry chain, $\ell_-, \ell_+$ are independent with law $P$, giving expected lost substitutions $2 P(h)$ per run of length $\ell \ge 2$.
- If $\ell = 1$: if $b \ne d$ (prob $\frac{q - 2}{q - 1}$), $c = b$ fails iff $\ell_- = h$ and $c = d$ fails iff $\ell_+ = h$ (expected loss $2 P(h)$); if $b = d$ (prob $\frac{1}{q - 1}$), $c = b$ merges $b^{\ell_-} b b^{\ell_+}$ into length $\ell_- + \ell_+ + 1$, failing iff $\ell_- + \ell_+ \ge h$ (expected loss $\sum_{a+b \ge h} P(a)P(b)$).

Dividing expected lost substitutions per run by expected run length $\mathbb{E}[L]$ and subtracting from $q - 1$ yields $c_{\mathrm{sub}}(q, h)$. Because whether a substitution at $i$ is safe depends solely on the length-$(2h + 1)$ sliding-block window $w[i - h : i + h]$ of the primitive chain on $S_q(\cdot, h)$ (primitive for all $(q, h) \ne (2, 1)$ since any two valid factors connect via $\le 1$ bridge symbol and have coprime return lengths), Cramér tilting of the corresponding primitive sliding-block transfer matrix gives $\Pr[|N_{\mathrm{sub}}(w)/n - c_{\mathrm{sub}}(q, h)| > \varepsilon] = e^{-\Omega_\varepsilon(n)}$. $\square$

### Theorem W.4 (Constrained Windowed Sphere-Packing Upper Bounds over $S_q(n, h)$ — $t = 1$ & General $t \ge 1$)
*Let $(q, h) \ne (2, 1)$ and $t \ge 1$. Define*
$$c_t^{\mathrm{in}}(q, h) \;:=\; \sum_{a + b + c = t} \frac{c_{\mathrm{sub}}(q, h)^a\, \mu_{\mathrm{safe}}(q, h)^b\, \bar{d}_0(q, h)^c}{a!\, b!\, c!}\, (q - 1)^{\max(0, b - c)},$$
$$c_t^{\mathrm{ext}}(q, h) \;:=\; \sum_{a + b + c = t} \frac{c_{\mathrm{sub}}(q, h)^a\, \mu_{\mathrm{safe}}(q, h)^b\, \bar{d}_0(q, h)^c}{a!\, b!\, c!}\, q^{\max(0, b - c)}.$$
1. *(General-$t$ constrained windowed packing upper bound)* *Every zero-error fixed-window $t$-edit code $C \subseteq S_q(n, h)$ satisfies*
   $$\alpha_{\mathrm{ball}}\bigl(S_q(n, h), t\bigr) \;\le\; \nu^*_{\mathrm{ball}}\bigl(S_q(n, h), t\bigr) \;\le\; \left(\min\!\left(\frac{1}{c_t^{\mathrm{in}}(q, h)},\; \frac{(q / \lambda_{q, h})^t}{c_t^{\mathrm{ext}}(q, h)}\right) + o(1)\right) \frac{|S_q(n, h)|}{n^t}.$$
2. *(Exact $h = 1$ asymptotic LP limit at $t = 1$)* *For every $q \ge 3$ and $h = 1$:*
   $$\lim_{n \to \infty} \frac{n \cdot \nu^*_{\mathrm{ball}}\bigl(S_q(n, 1), 1\bigr)}{|S_q(n, 1)|} \;=\; \frac{1}{c_1^{\mathrm{in}}(q, 1)} \;=\; \frac{q - 1}{(q - 2)(3q - 4)}.$$

**Proof.**
1. **Transfer-matrix $L$-uniqueness on $S_q(n, h)$:** Set $L := \lceil (t + 4) \log_{\lambda_{q, h}} n \rceil$ (valid since $\lambda_{q, h} > 1$). For any $1 \le i < j \le n - L + 1$, fixing any valid prefix $w[1 : j - 1] \in S_q(j - 1, h)$ sequentially forces $w[j + r] = w[i + r]$ ($0 \le r < L$) uniquely, while the remaining suffix lies in $S_q(n - j - L + 1, h)$. Since $|S_q(m, h)| = \Theta_{q, h}(\lambda_{q, h}^m)$, summing over all $\le n^2$ pairs $(i, j)$ gives
   $$\Pr_{w \sim \mathrm{Unif}(S_q(n, h))}\bigl[w \text{ is not } L\text{-unique}\bigr] \;\le\; \sum_{1 \le i < j \le n - L + 1} \frac{|S_q(j - 1, h)|\, |S_q(n - j - L + 1, h)|}{|S_q(n, h)|} \;=\; O_{q, h}\!\bigl(n^2 \lambda_{q, h}^{-L}\bigr) \;=\; O_{q, h}(n^{-(t + 2)}).$$
   By Lemma W.4.1 and Lemmas 2.3–2.4 / Theorem 2B of `THEORY_CONSTRAINED_PROOFS.md`, for any $\varepsilon > 0$ the set $G_n \subseteq S_q(n, h)$ of $L$-unique strings whose counts $N_{\mathrm{sub}}(w)$, $r_{\mathrm{safe}}(w)$, and $(q - 1)n - m_h(w)$ are all within $\varepsilon n$ of $c_{\mathrm{sub}} n$, $\mu_{\mathrm{safe}} n$, and $\bar{d}_0 n$ satisfies $|S_q(n, h) \setminus G_n| = O_{q, h}(|S_q(n, h)| / n^{t + 2})$.

   For $w \in G_n$, apply the canonical well-separated edit construction of Theorem W.3 with spacing $\ge 3L > 4h + 2$ inside $[L + 1, n - 2L]$, restricting every substitution, deletion, and insertion to locally $S_q(\cdot, h)$-preserving edits. Because each edit's $S_q(\cdot, h)$-validity depends only on a local radius-$h$ window and the $t$ edit positions are separated by $> 4h + 2$, all $t$ local windows are disjoint and the edited string $\sigma(w)$ lies in $S_q(n - b + c, h)$ identically!
   - **Ambient set $S_q(n, h)$:** When $b > c$, choosing each of the $b - c$ appended context symbols to differ from the immediately preceding symbol yields $(q - 1)^{b - c}$ valid context suffixes keeping $p = \sigma(w) \cdot z \in S_q(n, h)$. By the identical $L$-uniqueness injectivity proof, $|B_t(w) \cap S_q(n, h)| \ge (c_t^{\mathrm{in}}(q, h) - O(\varepsilon)) n^t$, so assigning uniform dual weight on $S_q(n, h)$ (plus $+1$ on $B_n$) yields $\limsup n^t \nu^*_{\mathrm{ball}} / |S_q(n, h)| \le 1 / c_t^{\mathrm{in}}(q, h)$.
   - **Extended boundary ambient set $V_t^* := \{p \in \Sigma_q^n : p[:n - t] \in S_q(n - t, h)\}$:** Note $|V_t^*| = q^t |S_q(n - t, h)| = (1 + o(1))(q / \lambda_{q, h})^t |S_q(n, h)|$. When $b > c$, ALL $q^{b - c}$ context suffixes $z \in \Sigma_q^{b - c}$ yield $p = \sigma(w) \cdot z \in V_t^*$ (since $n - b + c \ge n - t$ and $\sigma(w) \in S_q(n - b + c, h)$). Thus $|B_t(w) \cap V_t^*| \ge (c_t^{\mathrm{ext}}(q, h) - O(\varepsilon)) n^t$, so uniform dual weight on $V_t^*$ yields $\limsup n^t \nu^*_{\mathrm{ball}} / |S_q(n, h)| \le (q / \lambda_{q, h})^t / c_t^{\mathrm{ext}}(q, h)$. Taking the minimum of the two dual-feasible bounds proves (1).

2. **Exact $h = 1, t = 1$ LP limit:** For $w \in S_q(n, 1)$ ($q \ge 3$), $c_1^{\mathrm{in}}(q, 1) = \frac{(q-2)^2}{q-1} + (q - 2) + (q - 2) = \frac{(q-2)(3q-4)}{q-1}$, giving the upper bound. For the matching primal lower bound, fix $\varepsilon > 0$ and take $T_n \subseteq S_q(n, 1)$ with $|T_n| = (1 - o(1))|S_q(n, 1)|$ where every $w \in T_n$ has $N_{\mathrm{sub}}(w) \le (\frac{(q-2)^2}{q-1} + \varepsilon) n$ and $r_{\mathrm{safe}}(w) \le (\frac{q-2}{q-1} + \varepsilon) n$. Consider any $p \in B_1(T_n)$:
   - If $p \in S_q(n, 1)$: by symmetry ($w \in B_1(p) \cap S_q(n, 1)$), $\deg_{T_n}(p) \le |B_1(p) \cap S_q(n, 1)| \le N_{\mathrm{sub}}(p) + (q - 1) r_{\mathrm{safe}}(p) + ((q - 2)n + 2) + 1$; since $d_L(w, p) \le 2$ changes both $N_{\mathrm{sub}}$ and $r_{\mathrm{safe}}$ by at most $O(1)$, $\deg_{T_n}(p) \le (c_1^{\mathrm{in}}(q, 1) + q \varepsilon) n + O(1)$.
   - If $p \notin S_q(n, 1)$ has an illegal length-2 run strictly before the final pair $(p_{n-1}, p_n)$: any $w \in S_q(n, 1)$ with $p \in B_1(w)$ must apply its single edit inside that specific length-2 run, so $\deg_{T_n}(p) = O_q(1)$.
   - If $p \notin S_q(n, 1)$ has its sole length-2 run at the very end ($p = y \cdot y_{n-1}$ with $y \in S_q(n - 1, 1)$): $p \in B_1(w)$ via `DelCtx_1` gives $|I_1(y) \cap S_q(n, 1)| = (q - 2)n + 2$ preimages $w$, while `Sub_1` and `InsTrunc_1` must touch the final run ($O_q(1)$ preimages), giving $\deg_{T_n}(p) \le (q - 2)n + O_q(1) < c_1^{\mathrm{in}}(q, 1)\, n$ strictly!
   Setting $c_w = 1 / ((c_1^{\mathrm{in}}(q, 1) + q \varepsilon)n + O(1))$ on $T_n$ is primal-feasible, yielding $\liminf n\,\nu^*_{\mathrm{ball}} / |S_q(n, 1)| \ge 1 / c_1^{\mathrm{in}}(q, 1)$. $\square$

*Remark (Bimodal boundary effect at $h \ge 2$):* Unlike $h = 1$, for $h \ge 2$ the in-set ball size $|B_1(w) \cap S_q(n, h)|$ is bimodal in the final run length $k(w)$: $w$ with $k(w) < h$ receives $q \mu_{\mathrm{safe}} n$ safe `DelCtx` outputs in $S_q(n, h)$, whereas $w$ with $k(w) = h$ receives $(q - 1)\mu_{\mathrm{safe}} n$ in $S_q(n, h)$ plus $\mu_{\mathrm{safe}} n$ in $V_1^* \setminus S_q(n, h)$. Consequently, uniform weighting on $V_1^*$ strictly beats uniform weighting on $S_q(n, h)$ for every $h \ge 2$ (e.g., at DNA $q = 4, h = 2$: $0.126538$ vs. $0.131716$ — **$2.80\times$** sharper than single-indel $C^*_{4, 2} = 0.353691$), while exact Simplex LPs show that non-uniform weights across $k(p) \in \{1, \dots, h\}$ can tighten the constant slightly further (e.g., $n\,\nu^*_{\mathrm{ball}}/|S| = 0.5700$ at $q=2, h=2, n=9$ vs. $0.6308$).

*Constrained Parry constants & exact constrained LP verification (`result_windowed_bounds.json["section3_constrained_windowed"]`):*

| $(q, h)$ | $\lambda_{q,h}$ | $c_{\mathrm{sub}}$ | $\bar{d}_0$ | $\mu_{\mathrm{safe}}$ | UB $S$-only ($t=1$) | UB $V_1^*$ ($t=1$) | Best windowed UB ($t=1$) | Single-indel $C^*_{q,h}$ | Gain vs. indel | Exact LP check ($n$, $n\nu^*/|S|$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $(2, 2)$ | 1.6180 | 0.3416 | 0.7236 | 0.4472 | 0.6612 | **0.6308** | 0.6308 | 1.3820 | $2.19\times$ | $n=9$: $\nu^*=6.967$ (`0.5700`) |
| $(2, 3)$ | 1.8393 | 0.6725 | 0.9006 | 0.4897 | 0.4848 | **0.4260** | 0.4260 | 1.1104 | $2.61\times$ | — |
| $(3, 1)$ | 2.0000 | 0.5000 | 1.0000 | 0.5000 | **0.4000** | 0.5000 | **0.4000** (exact!) | 1.0000 | $2.50\times$ | $n=7$: $\nu^*=10.484$ (`0.3822` $\to$ `0.4000`) |
| $(3, 2)$ | 2.7321 | 1.4434 | 1.7887 | 0.6547 | 0.2202 | **0.2113** | 0.2113 | 0.5591 | $2.65\times$ | $n=6$: $\nu^*=18.535$ (`0.2260`) |
| $(4, 1)$ | 3.0000 | 1.3333 | 2.0000 | 0.6667 | **0.1875** | 0.2222 | **0.1875** (exact!) | 0.5000 | $2.67\times$ | $n=5$: $\nu^*=12.625$ (`0.1948` $\to$ `0.1875`) |
| $(4, 2)$ | 3.7913 | 2.5275 | 2.8273 | 0.7457 | 0.1317 | **0.1265** | 0.1265 | 0.3537 | $2.80\times$ | $n=5$: $\nu^*=\mathbf{24.877}$ (`0.1440`; sharpens UB $26 \to 24$!) |
| $(4, 3)$ | 3.9514 | 2.8605 | 2.9623 | 0.7497 | 0.1239 | **0.1148** | 0.1148 | 0.3376 | $2.94\times$ | — |

---

## 5. Homopolymer-Constrained Constant-Suffix Lifting over $S_q(n, h)$ (Extending Theorem G)

Theorem G of `THEORY_ASYMPTOTICS.md` used the constant suffix $s_t = 1^t 0^{t+1}$, which contains a run of length $t + 1$ and therefore exits $S_q(n, h)$ whenever $h \le t$ (including DNA $h = 2, t = 2$ and no-homopolymer $h = 1, t \ge 1$). We resolve **every** non-degenerate regime $(q, h) \ne (2, 1)$ and **every** $t \ge 1$ via two general structural lemmas.

### Lemma W.5.1 (Generalized Disjoint-Alphabet Constant-Suffix Lifting — Sharp Length $2t + 1$)
*Let $q \ge 2$, $t \ge 1$, and let $B_1 \in \Sigma_1^t$, $B_2 \in \Sigma_2^{t+1}$ be ANY strings over **disjoint** subsets $\Sigma_1, \Sigma_2 \subseteq \Sigma_q$ ($\Sigma_1 \cap \Sigma_2 = \emptyset$). Set $s := B_1 \cdot B_2 \in \Sigma_q^{2t + 1}$. Then for EVERY $k \ge 1$ and all $x, y \in \Sigma_q^k$:*
$$d_L(x, y) \ge 2t + 1 \;\Longrightarrow\; d_{\mathrm{box}, t}(x \cdot s,\; y \cdot s) \ge 2t + 1 \;\Longrightarrow\; B_t(x \cdot s) \cap B_t(y \cdot s) = \emptyset \;\text{ and }\; d_{\mathrm{SL}}(x \cdot s,\; y \cdot s) \ge 2t + 1.$$

**Proof.** Set $u := x \cdot B_1 \cdot B_2$ and $v := y \cdot B_1 \cdot B_2$ of length $n = k + 2t + 1$, assuming $d_L(x, y) \ge 2t + 1$. Note that neither $B_1$ nor $B_2$ need be constant (so we cannot right-cancel partial prefixes of $B_1$ or $B_2$; instead we use exact right-cancellation of the *full* block $B_1$ via Lemma G.0 plus the triangle inequality on $d_L$).
1. **Box entries ($n - t \le i, j \le n$):** Write $a := i - (k + t) \in \{1, \dots, t + 1\}$ and $b := j - (k + t) \in \{1, \dots, t + 1\}$, assuming WLOG $a \ge b$, so $U := u[:i] = x \cdot B_1 \cdot B_2[:a]$ and $V := v[:j] = y \cdot B_1 \cdot B_2[:b]$. Split an optimal edit grid path $\pi$ for $(U, V)$ at a vertex $(k + t, j^*)$ ($0 \le j^* \le k + t + b$) into $\pi_1$ (aligning $x \cdot B_1$ to $V[:j^*]$) and $\pi_2$ (aligning $B_2[:a]$ to $V[j^*:]$):
   - *Case 1 ($k + t \le j^* \le k + t + b$):* Set $m' := j^* - (k + t) \in \{0, \dots, b\}$. By Lemma G.0 (right-cancelling full $B_1$) and the triangle inequality on $d_L$, $\mathrm{cost}(\pi_1) = d_L(x \cdot B_1, y \cdot B_1 \cdot B_2[:m']) \ge d_L(x \cdot B_1, y \cdot B_1) - m' = d_L(x, y) - m'$. Meanwhile $\mathrm{cost}(\pi_2) = d_L(B_2[:a], B_2[m':b]) \ge |B_2[:a]| - |B_2[m':b]| = a - (b - m') = (a - b) + m' \ge m'$ (since $a \ge b$). Summing gives $\mathrm{cost}(\pi) \ge d_L(x, y) + (a - b) \ge 2t + 1$.
   - *Case 2 ($k \le j^* < k + t$):* Set $d := k + t - j^* \in \{1, \dots, t\}$, so $V[:j^*] = y \cdot B_1[:t - d]$ and $V[j^*:] = B_1[t - d:] \cdot B_2[:b]$. By Lemma G.0 and the triangle inequality, $\mathrm{cost}(\pi_1) \ge d_L(x \cdot B_1, y \cdot B_1) - d = d_L(x, y) - d$. On $\pi_2$, $B_2[:a] \in \Sigma_2^a$ contains zero symbols from $\Sigma_1$, so none of the $d$ symbols of $B_1[t - d:] \in \Sigma_1^d$ can match any symbol of $B_2[:a]$; each requires a distinct cost-$1$ edit, giving $\mathrm{cost}(\pi_2) \ge d$. Summing gives $\mathrm{cost}(\pi) \ge d_L(x, y) \ge 2t + 1$.
   - *Case 3 ($0 \le j^* < k$):* Set $m := k - j^* \ge 1$. On $\pi_1$, $|x \cdot B_1| - |y[:j^*]| = t + m \implies \mathrm{cost}(\pi_1) \ge t + m$. On $\pi_2$, none of the $t$ symbols of $B_1 \in \Sigma_1^t$ inside $V[j^*:] = y[j^*:] \cdot B_1 \cdot B_2[:b]$ can match any symbol of $B_2[:a] \in \Sigma_2^a$, giving $\mathrm{cost}(\pi_2) \ge t$. Summing gives $\mathrm{cost}(\pi) \ge 2t + m \ge 2t + 1$.
2. **SL entries ($d_L(u, v[:n - r]) \ge 2t + 1$ for $0 \le r \le n$):**
   - $r \ge 2t + 1$: length difference $\ge 2t + 1$.
   - $0 \le r \le t + 1$: $v[:n - r] = y \cdot B_1 \cdot B_2[:t + 1 - r]$, which is literally part (1) with $a = t + 1$ and $b = t + 1 - r \in \{0, \dots, t + 1\}$ (note the exact proof of Cases 1–3 above holds unchanged at $b = 0$!).
   - $t + 2 \le r \le 2t$: set $c := r - (t + 1) \in \{1, \dots, t - 1\}$, so $V = y \cdot B_1[:t - c]$. Split $\pi$ at $(k + t, j^*)$ ($0 \le j^* \le k + t - c$):
     - If $k \le j^* \le k + t - c$, set $d := k + t - j^* \in \{c, \dots, t\}$: $\mathrm{cost}(\pi_1) \ge d_L(x, y) - d$, while $B_2 \in \Sigma_2^{t+1}$ and $B_1[t - d : t - c] \in \Sigma_1^{d - c}$ share zero symbols, so $\mathrm{cost}(\pi_2) = \max(t + 1, d - c) = t + 1 > d$, giving $\mathrm{cost}(\pi) \ge d_L(x, y) + 1 \ge 2t + 2$.
     - If $0 \le j^* < k$, set $m := k - j^* \ge 1$: $\mathrm{cost}(\pi_1) \ge t + m$; on $\pi_2$, since $B_1[:t-c]$ has zero $\Sigma_2$-symbols, at most $|y[j^*:]| = m$ symbols of $B_2$ can match, leaving $\mathrm{cost}(\pi_2) \ge \max(0, t + 1 - m)$. Summing gives $\mathrm{cost}(\pi) \ge \max(t + m, 2t + 1) \ge 2t + 1$. $\square$

### Lemma W.5.2 (Universal $k$-Independent Self-Shift Lifting Criterion)
*Let $q \ge 2$, $t \ge 1$, and $s \in \Sigma_q^L$ with $L \ge 2t + 1$. Suppose that for EVERY pair $(p, q')$ in the box family ($L - t \le q' \le p \le L$) and the SL family ($p = L$, $L - 2t \le q' \le L$), $s$ satisfies:*
- **(C2)** $d_L\bigl(s[:q'],\; s[m : p]\bigr) \;\ge\; \min(m,\; 2t + 1 - m)$ *for all $1 \le m \le \min(p, 2t)$.*

*(Note: the companion inequality **(C1)** $d_L(s[:p], s[d:q']) \ge \min(d, 2t + 1 - d)$ for $1 \le d \le \min(q', 2t)$ holds **automatically for every string $s \in \Sigma_q^L$**, because $p \ge q'$ in both families implies $|s[:p]| - |s[d:q']| = (p - q') + d \ge d \ge \min(d, 2t + 1 - d)$.)*

*Then for EVERY $k \ge 1$ and EVERY pair $x, y \in \Sigma_q^k$ with $d_L(x, y) \ge 2t + 1$, we have $d_{\mathrm{box}, t}(x \cdot s, y \cdot s) \ge 2t + 1$ (and hence $B_t(x \cdot s) \cap B_t(y \cdot s) = \emptyset$ and $d_{\mathrm{SL}}(x \cdot s, y \cdot s) \ge 2t + 1$).*

**Proof.** By symmetry of $d_L$, it suffices to show $d_L(x \cdot s[:p],\; y \cdot s[:q']) \ge 2t + 1$ for every $(p, q')$ in the two families. Split an optimal grid path $\pi$ at a vertex $(k, j^*)$ ($0 \le j^* \le k + q'$) into $\pi_1$ (aligning $x$ to $V[:j^*]$) and $\pi_2$ (aligning $s[:p]$ to $V[j^*:]$):
- **Case 0 ($j^* = k$):** $\mathrm{cost}(\pi_1) = d_L(x, y) \ge 2t + 1$.
- **Case 1 ($j^* = k + d$, $1 \le d \le q'$):** $\mathrm{cost}(\pi_1) = d_L(x, y \cdot s[:d]) \ge \max(d,\; d_L(x, y) - d) \ge \max(d,\; 2t + 1 - d)$. If $d \ge 2t + 1$, $\mathrm{cost}(\pi_1) \ge 2t + 1$; otherwise $1 \le d \le \min(q', 2t)$, and since $p \ge q'$, $\mathrm{cost}(\pi_2) = d_L(s[:p], s[d:q']) \ge |s[:p]| - |s[d:q']| = (p - q') + d \ge \min(d, 2t + 1 - d)$, so $\mathrm{cost}(\pi) \ge \max(d, 2t+1-d) + \min(d, 2t+1-d) = 2t + 1$.
- **Case 2 ($j^* = k - m$, $1 \le m \le k$):** $\mathrm{cost}(\pi_1) = d_L(x, y[:k - m]) \ge \max(m,\; 2t + 1 - m)$. If $m \ge 2t + 1$, $\mathrm{cost}(\pi_1) \ge 2t + 1$. Otherwise $1 \le m \le 2t$, and $\pi_2$ aligns $s[:p]$ to $w \cdot s[:q']$ where $w := y[k - m : k]$ has length $m$. Splitting $\pi_2$ at a vertex $(c^*, m)$ ($0 \le c^* \le p$) yields
  $$\mathrm{cost}(\pi_2) \;=\; d_L(s[:c^*], w) + d_L(s[c^*:p], s[:q']) \;\ge\; |c^* - m| + d_L(s[c^*:p], s[:q']).$$
  - If $m \le p$: since $d_L(s[m:p], s[c^*:p]) \le |c^* - m|$, the triangle inequality on $d_L$ gives $\mathrm{cost}(\pi_2) \ge d_L(s[m:p], s[:q']) = d_L(s[:q'], s[m:p]) \ge \min(m, 2t + 1 - m)$ by (C2), so $\mathrm{cost}(\pi) \ge 2t + 1$.
  - If $m > p$: since $L \ge 2t + 1$, this can only happen for a box pair ($p, q' \ge L - t \ge t + 1$), so $m \ge p + 1 \ge t + 2$ and $c^* \le p < m$. Then $|c^* - m| + d_L(s[c^*:p], s[:q']) = (m - p) + (p - c^*) + d_L(s[c^*:p], s[:q']) \ge (m - p) + d_L(\varepsilon, s[:q']) = (m - p) + q'$, giving $\mathrm{cost}(\pi) \ge m + (m - p) + q' \ge (p + 1) + 1 + q' \ge 2t + 4 > 2t + 1$. $\square$

### Theorem W.5 (Complete Homopolymer-Constrained Constant-Suffix Lifting for ALL $(q, h) \ne (2, 1)$ and ALL $t \ge 1$)
*For EVERY $(q, h) \ne (2, 1)$ and EVERY $t \ge 1$, there exists an explicit constant lifting suffix $s \in S_q(L, h)$ of length $L = L(q, h, t) = O(t)$ such that, for every isolated $t$-edit code $C_0 \subseteq S_q(k, h)$, dropping the least frequent final symbol $a^* \in \Sigma_q$ (retaining at least $\frac{q-1}{q}|C_0|$ words) and appending $s$ (permuted so $s_1 \ne a^*$ — or so $x_k \cdot s \in S_q(k + L, h)$ on the retained $(q-1)/q$ fraction) yields a zero-error fixed-window $t$-edit code in $S_q(k + L, h)$:*
$$\frac{q - 1}{q}\, A_t^{\mathrm{edit}}\bigl(S_q(n - L, h)\bigr) \;\le\; \alpha_{\mathrm{ball}}\bigl(S_q(n, h), t\bigr) \;\le\; \alpha_{\mathrm{SL}}\bigl(S_q(n, h), t\bigr) \;\le\; A_t^{\mathrm{edit}}\bigl(S_q(n, h)\bigr).$$
*Explicit lengths $L(q, h, t)$ and constructions:*
1. **DNA & $q \ge 4$, ALL $h \ge 1, t \ge 1$:** **Sharp minimal length $L = 2t + 1$**, via $B_1 = (\mathsf{AC}\dots)$ of length $t$ in $\{\mathsf{A}, \mathsf{C}\}$ and $B_2 = (\mathsf{GT}\dots)$ of length $t + 1$ in $\{\mathsf{G}, \mathsf{T}\}$ (max run $1 \le h$).
2. **$q = 3$, $h \ge t \ge 1$:** **Sharp minimal length $L = 2t + 1$**, via $B_1 = \mathsf{G}^t$ and $B_2 = (\mathsf{AC}\dots)$ of length $t + 1$ (max run $t \le h$).
3. **$q = 2$, $h \ge t + 1 \ge 2$:** **Sharp minimal length $L = 2t + 1$**, via $s_t = 1^t 0^{t + 1}$ (max run $t + 1 \le h$).
4. **$q = 3$, $h = 1$, ALL $t \ge 1$:** Explicit 3-block suffix $s = (01)^t (21)^t (01)^t \in S_3(6t, 1)$ of length **$L = 6t$** (max run $1$). *(At $t = 2$, exhaustive search certifies the exact shortest universal suffix in $S_3(\cdot, 1)$ has length **6**, e.g., `010212`, while length 5 is impossible.)*
5. **$q = 2$, $h \ge 2$, ALL $t \ge 1$:** Explicit dyadic halving-block suffix
   $$s \;=\; \Bigl(\prod_{r=0}^{S-1} (A_{\ell_r} B_{\ell_r})^4\Bigr) \cdot A_1 \cdot B_{t+1} \;\in\; S_2\bigl(L(t), 2\bigr)$$
   of length **$L(t) \le 67t + O(\log t) = O(t)$** (`30, 105, 156, 231` at $t = 1, 2, 3, 4$), where $A_\ell := (110)^\ell$, $B_\ell := (010)^\ell$, $U^{(0)} := 2t - 1$, $U^{(r+1)} := \lfloor \frac{3}{4} U^{(r)} \rfloor$ until $U^{(S)} = 0$, and $\ell_r := \lceil (U^{(r)} + 1)/3 \rceil$. *(At $t = 2$, exhaustive search certifies the exact shortest universal suffix in $S_2(\cdot, 2)$ has length **7**, e.g., `0011010`, while lengths 5 and 6 are impossible. Conversely, any fixed-$M$ equal-length periodic construction $(A \cdot B)^M \cdot A$ fails (C2) for large $t$: e.g., at $M = 2, t = 12, m = 12$, $d_L(s[:L-3], s[12:]) = 11 < 12$.)*

**Proof.**
Parts (1)–(3) follow directly from Lemma W.5.1 (machine-checked with zero `sorry` in `lean_proofs/LiftingAndSafeDel.lean`; dropping the least frequent final symbol $a^* \in \Sigma_q$ and permuting $\Sigma_q$ so $s_1 = a^*$ ensures $x_k \ne s_1$ on all retained words, so no homopolymer run crosses the $x \mid s$ boundary). For parts (4)–(5), we verify condition (C2) of Lemma W.5.2 directly.

- **Part (4) ($q = 3, h = 1, L = 6t$):** Clearly $s = (01)^t (21)^t (01)^t$ has adjacent transitions `1|0`, `0|1`, `1|2`, `2|1`, hence lies in $S_3(6t, 1)$. Fix any $(p, q')$ in Lemma W.5.2 (so $p, q' \ge 6t - 2t = 4t$) and $1 \le m \le 2t$, and suppose for contradiction $e := d_L(s[:q'], s[m:p]) \le \min(m, 2t + 1 - m) - 1$. Split an optimal edit path $\pi$ aligning $u := s[:q']$ to $v := s[m:p]$ at row $2t$, visiting vertex $(2t, j_1)$ with costs $e_1 + e_2 = e$. Since $|j_1 - 2t| \le e_1 \le e$, the $s$-coordinate shift $\Delta_1 := m + j_1 - 2t$ satisfies $1 \le m - e \le \Delta_1 \le m + e \le 2t$, so $2t + \Delta_1 \le 4t \le p$.
  - *Prefix piece $\pi_1$:* Aligns $u[:2t] = (01)^t$ (which contains zero symbols `2`) to $s[m : 2t + \Delta_1] = (01)^t[m:] \cdot (21)^t[:\Delta_1]$. Write $e_1 = d_1^- + d_1^+ + s_1$ ($d_1^-$ deletions from $u$, $d_1^+$ insertions into $v$, $s_1$ substitutions). Length balance gives $j_1 - 2t = d_1^+ - d_1^-$, so $d_1^- = m - \Delta_1 + d_1^+ \ge m - \Delta_1$. Meanwhile every one of the $\lceil \Delta_1 / 2 \rceil$ symbols `2` in $(21)^t[:\Delta_1]$ must be produced by an insertion into $v$ or substitution ($d_1^+ + s_1 \ge \lceil \Delta_1 / 2 \rceil$, disjoint from $d_1^-$!). Summing gives $e_1 = d_1^- + (d_1^+ + s_1) \ge (m - \Delta_1) + \lceil \Delta_1 / 2 \rceil = m - \lfloor \Delta_1 / 2 \rfloor$.
  - *Suffix piece $\pi_2$:* Aligns $s[2t : q'] = (21)^t \cdot (01)^t[:q' - 4t]$ (containing exactly $t$ symbols `2`) to $s[2t + \Delta_1 : p] = (21)^t[\Delta_1:] \cdot (01)^t[:p - 4t]$ (containing exactly $t - \lceil \Delta_1 / 2 \rceil$ symbols `2`, since $p \ge 4t$ and $(01)^t$ has zero `2`s). Symbol-count difference gives $e_2 \ge t - (t - \lceil \Delta_1 / 2 \rceil) = \lceil \Delta_1 / 2 \rceil$.
  Adding yields $e = e_1 + e_2 \ge (m - \lfloor \Delta_1 / 2 \rfloor) + \lceil \Delta_1 / 2 \rceil = m$, contradicting $e \le m - 1$.

- **Part (5) ($q = 2, h \ge 2$, dyadic $O(t)$ suffix):** Every block boundary `...110|010...`, `...010|110...`, `...110|110...`, `...010|010...` has max run $\le 2$, and $s$ begins with `110` (retaining words with $x_k = 0$ preserves $S_2(k + L(t), h)$ for all $h \ge 2$). Fix $(p, q')$ ($p, q' \ge L(t) - 2t$) and $1 \le m \le 2t$, and suppose for contradiction $e := d_L(s[:q'], s[m:p]) \le \min(m, 2t + 1 - m) - 1$. Write $s = W_1 W_2 \cdots W_R \cdot B_{t+1}$ where $W_1, \dots, W_{R-1}$ are the $8S$ stage blocks and $W_R = A_1 = 110$, so $\sum_{r=1}^R |W_r| = L(t) - 3(t + 1)$.

  Track an optimal alignment $\pi$ of $(s[:q'], s[m:p])$ across block rows $i_r := \sum_{j=1}^r |W_j|$ ($0 \le r \le R$), letting $(i_r, j_r)$ be the vertex at row $i_r$, $\Delta_r := m + j_r - i_r$ the $s$-shift, $e_r$ the edit cost on block $W_r$, and $E_r := e - \sum_{j=1}^r e_j \ge 0$ the remaining edit budget. Note $\Delta_0 = m$, $E_0 = e$, and across every block $|\Delta_r - \Delta_{r-1}| \le e_r = E_{r-1} - E_r$. Hence:
  1. $\Delta_r - E_r \ge \Delta_{r-1} - E_{r-1} \ge \dots \ge m - e \ge 1$, so $\Delta_r \ge E_r + 1 \ge 1$ everywhere;
  2. $\Delta_r + E_r \le \Delta_{r-1} + E_{r-1} \le \dots \le m + e \le 2t$, so $m + j_r = i_r + \Delta_r \le L(t) - 3(t+1) + 2t < L(t) - 2t \le p, q'$, confirming $\pi$ stays strictly inside $s[:q']$ and $s[m:p]$ through all $R$ blocks!

  Define the non-increasing integer potential $U_r := \Delta_r + E_r - 1 \ge 2 E_r \ge 0$ (so $U_0 = m + e - 1 \le 2t - 1 = U^{(0)}$ and $E_0 \le U_0 / 2$). Whenever a block $W_r \in \{A_\ell, B_\ell\}$ is followed by $W_{r+1}$ of the opposite type with $|W_r| = 3\ell \ge \Delta_{r-1}$ and $|W_{r+1}| \ge \Delta_r$, $W_r[\Delta_{r-1}:]$ cancels identically between $W_r$ and $W_r[\Delta_{r-1}:] \cdot W_{r+1}[:\Delta_r]$:
  - On $A_\ell \to B_{\ell'}$ ($\sigma = 1$): $\#_1(A_\ell[:x]) = \lceil 2x/3 \rceil \ge \frac{2x}{3}$ and $\#_1(B_{\ell'}[:y]) = \lfloor (y+1)/3 \rfloor \le \frac{y+1}{3}$, so $3 e_r \ge 3\bigl(\#_1(A_\ell[:\Delta_{r-1}]) - \#_1(B_{\ell'}[:\Delta_r])\bigr) \ge 2\Delta_{r-1} - \Delta_r - 1$.
  - On $B_\ell \to A_{\ell'}$ ($\sigma = 0$): $\#_0(B_\ell[:x]) = \lceil 2x/3 \rceil \ge \frac{2x}{3}$ and $\#_0(A_{\ell'}[:y]) = \lfloor y/3 \rfloor \le \frac{y}{3}$, so $3 e_r \ge 2\Delta_{r-1} - \Delta_r \ge 2\Delta_{r-1} - \Delta_r - 1$.

  Substituting $\Delta_{r-1} = U_{r-1} + 1 - E_{r-1}$ and $\Delta_r = U_r + 1 - E_{r-1} + e_r$ into $3 e_r \ge 2\Delta_{r-1} - \Delta_r - 1$ cancels the constant $-1$ identically:
  $$3 e_r \;\ge\; 2(U_{r-1} + 1 - E_{r-1}) - (U_r + 1 - E_{r-1} + e_r) - 1 \;\Longleftrightarrow\; 4 e_r + E_{r-1} \;\ge\; 2 U_{r-1} - U_r \;\ge\; U_r.$$
  By induction on stage $s = 0, \dots, S - 1$, suppose $U_{8s} \le U^{(s)}$. Then for all $8s \le r \le 8s + 8$, $\Delta_r \le U_r + 1 \le U^{(s)} + 1 \le 3\ell_s$ (and at $r = 8s + 8$, $\Delta_{8s+8} \le U_{8s+8} + 1$ also fits inside the next block once we verify $U_{8s+8} \le U^{(s+1)}$, since $3\ell_{s+1} \ge U^{(s+1)} + 1$ and $|A_1| = 3 \ge 1$ when $U^{(S)} = 0$!). Summing $U_{8s + 8} \le U_{8s + j} \le 4 e_{8s + j} + E_{8s + j - 1}$ over $j = 1, \dots, 8$ gives
  $$8 U_{8s + 8} \;\le\; 4\sum_{j=1}^8 e_{8s + j} + 8 E_{8s} \;\le\; 12 E_{8s} \;\le\; 6 U_{8s} \;\Longrightarrow\; U_{8s + 8} \;\le\; \left\lfloor \frac{3}{4} U_{8s} \right\rfloor \;\le\; U^{(s + 1)}.$$
  At the end of stage $S - 1$, $U_{8S} \le U^{(S)} = 0$, which forces $E_{8S} = 0$ and $\Delta_{8S} = 1$. On the final block $W_R = A_1 = 110$ followed by $B_{t+1} = (010)^{t+1}$, zero remaining budget ($E_{8S} = 0$) forces $e_R = 0$ and $\Delta_R = 1$, yet aligning $A_1 = 110$ to $A_1[1:] \cdot B_{t+1}[:1] = 100$ has $d_L(110, 100) = 1 \le e_R = 0$, contradiction! Finally, $S \le \lceil \log_{4/3}(2t) \rceil + 1$ and $L(t) = 24 \sum_{s=0}^{S-1} \ell_s + 3t + 6 \le 8 \sum_{s=0}^{S-1} (U^{(s)} + 3) + 3t + 6 \le 67t + O(\log t) = O(t)$. $\square$

*(Exhaustively corroborated in `result_windowed_bounds.json["section4_constrained_lifting"]`: universal criterion verified for $t = 1..4$ on ALL five families (1)–(5); 8 exhaustive pairwise regimes up to 1,725 pairs each with 0 violations; 4,008 ground-truth `lev_dist` block checks across $m = 1..8$ with 0 violations; plus explicit $M = 2, t = 12$ refutation of fixed-$M$ equal-length periodic blocks.)*

---

## 6. Constrained Three-Tier Capacity Equivalence & Unbounded Separation over $S_q(n, h)$

### Theorem W.6 (Constrained Three-Tier Dichotomy over $S_q(n, h)$ — ALL $(q, h) \ne (2, 1)$, ALL $t \ge 1$)
*For EVERY alphabet size $q \ge 2$, EVERY run-length bound $h \ge 1$ with $(q, h) \ne (2, 1)$, and EVERY fixed $t \ge 1$:*
1. *(Constrained capacity equivalence of isolated, windowed, and full-read $t$-edit codes)*
   $$\frac{q - 1}{q\, |S_q(L, h)|}\, A_t^{\mathrm{edit}}\bigl(S_q(n, h)\bigr) \;\le\; \alpha_{\mathrm{ball}}\bigl(S_q(n, h), t\bigr) \;\le\; \alpha_{\mathrm{SL}}\bigl(S_q(n, h), t\bigr) \;\le\; A_t^{\mathrm{edit}}\bigl(S_q(n, h)\bigr),$$
   *where $L = L(q, h, t) = O(t)$ is the suffix length of Theorem W.5 (specifically $L = 2t + 1$ for DNA $q = 4, h \ge 1$). In particular,*
   $$\alpha_{\mathrm{ball}}\bigl(S_q(n, h), t\bigr) \;=\; \Theta_{q, h, t}\!\Bigl(\alpha_{\mathrm{SL}}\bigl(S_q(n, h), t\bigr)\Bigr) \;=\; \Theta_{q, h, t}\!\Bigl(A_t^{\mathrm{edit}}\bigl(S_q(n, h)\bigr)\Bigr).$$
2. *(Unconditional unbounded separation vs. Clarke–Ferreira over $S_q(n, h)$)*
   $$\alpha_{\mathrm{ball}}\bigl(S_q(n, h), t\bigr) \;=\; \Omega_{q, h, t}\!\left(\frac{|S_q(n, h)| \ln n}{n^{2t}}\right), \qquad \text{while} \qquad A_{\mathrm{CF}}\bigl(S_q(n, h), t\bigr) \;\le\; \bigl(K_{q, h, 2t} + o(1)\bigr)\frac{|S_q(n, h)|}{n^{2t}},$$
   *and therefore*
   $$\frac{\alpha_{\mathrm{ball}}\bigl(S_q(n, h), t\bigr)}{A_{\mathrm{CF}}\bigl(S_q(n, h), t\bigr)} \;=\; \Omega_{q, h, t}(\ln n) \;\xrightarrow{n \to \infty}\; +\infty.$$

**Proof.**
1. Partition an optimal isolated $t$-edit code $C \subseteq S_q(n, h)$ by its length-$L$ prefix $p = w[:L] \in S_q(L, h)$. By pigeonhole, some prefix $p^*$ yields at least $|C|/|S_q(L, h)|$ suffixes $w[L:] \in S_q(n - L, h)$, which by exact left-cancellation for $d_L$ (Lemma 0.4) retain $d_L \ge 2t + 1$. Thus $A_t^{\mathrm{edit}}(S_q(n - L, h)) \ge |S_q(L, h)|^{-1} A_t^{\mathrm{edit}}(S_q(n, h))$. Combining with Theorem W.5 yields (1).
2. **Upper bound on $A_{\mathrm{CF}}(S_q(n, h), t)$:** Any code $C \subseteq S_q(n, h)$ with $d_L(u, v) \ge 4t + 1$ has pairwise disjoint $2t$-deletion balls $D_{2t}(u)$, so Theorem 3.2 of `THEORY_CONSTRAINED_PROOFS.md` applied at radius $2t$ immediately gives $A_{\mathrm{CF}}(S_q(n, h), t) \le (K_{q, h, 2t} + o(1)) |S_q(n, h)| / n^{2t}$.
3. **Constrained local triangle sparsity + Shearer lower bound on $A_t^{\mathrm{edit}}(S_q(k, h))$:** Consider the induced $2t$-edit conflict graph $G_{2t}(S_q(k, h))$ ($u \sim v \iff 1 \le d_L(u, v) \le 2t$). Every deterministic bound of Lemma H.2 (`THEORY_ASYMPTOTICS.md` §3.2) holds verbatim on the induced subgraph: $\Delta_{\max} \le C_1(q, 2t) k^{2t}$, Class A pairs contribute $\le O(k^{4t - 1})$, and non-well-separated script pairs $(\sigma_v, \sigma_w)$ contribute $\le O(k^{4t - 1} \ln k)$ when $L' := \lceil 2 \log_{\lambda_{q, h}} k \rceil + h + 2$ and $M := L' + 10t$. For any well-separated pair $(\sigma_v, \sigma_w)$, the event $\mathcal{E}(\sigma_v, \sigma_w)$ on $u \sim \mathrm{Unif}(S_q(k, h))$ forces (by the exact case split of Lemma H.2) either a constant run of length $L' > h$ inside $u$ (probability **$0$** in $S_q(k, h)$!) or a contiguous block of length $L' - 1$ satisfying $u[p + \tau] = u[p + \tau + \Delta]$ for a fixed shift $1 \le |\Delta| \le 6t$. In the latter case, every symbol of that length-$(L' - 1)$ block is uniquely determined by the prefix before it (or suffix after it, if $\Delta > 0$), so by the exact transfer-matrix counting bound of Theorem W.4,
   $$\Pr_{u \sim \mathrm{Unif}(S_q(k, h))}\bigl[\mathcal{E}(\sigma_v, \sigma_w)\bigr] \;\le\; 4t(12t + 1) \cdot O_{q, h}\!\bigl(\lambda_{q, h}^{-(L' - 1)}\bigr) \;=\; O_{q, h, t}(k^{-2}).$$
   *(Note `@levenshtein-constrained` independently established the same constrained local-sparsity bound in `THEORY_LEVENSHTEIN_EXTENSIONS.md` Theorem 2.2.)* Summing over all $\le (C_1 k^{2t})^2$ well-separated pairs yields $\bar{T}(G_{2t}(S_q(k, h))) = O_{q, h, t}(k^{4t - 1} \ln k)$. Applying Lemma H.3 (Alteration + Shearer 1983) gives $A_t^{\mathrm{edit}}(S_q(k, h)) = \Omega_{q, h, t}(|S_q(k, h)| \ln k / k^{2t})$, and lifting via Theorem W.5 ($k = n - L$, losing only the constant factor $\Theta_{q, h, t}(1)$) yields $\alpha_{\mathrm{ball}}(S_q(n, h), t) = \Omega_{q, h, t}(|S_q(n, h)| \ln n / n^{2t})$. Dividing by the $A_{\mathrm{CF}}$ upper bound completes (2). $\square$

*(Empirical corroboration in `result_windowed_bounds.json["section4_constrained_lifting"]["constrained_edit_graph_local_sparsity"]`: for $(2, 2)$, $\text{avg edges in } N(u) / \Delta_{\max}^2$ drops steadily from `0.2441` at $k = 5$ to `0.1080` at $k = 10$; for $(3, 1)$, `0.2554` at $k = 4$ to `0.1477` at $k = 6$; for DNA $(4, 2)$, `0.2863` at $k = 3$ to `0.1752` at $k = 4$.)*

---

## 7. Sharper Explicit Fixed-Window 1-Edit Codes ($t = 1$)

### 7.1 Exact $2\times$-Sharper Explicit Binary Code via Adaptive 2-Bit Suffix (Improving Theorem H.4)

Theorem H.4 (`THEORY_ASYMPTOTICS.md`) constructed $C_{n, a} = \mathrm{VT}_a(n - 3; 2(n - 3)) \cdot 100$ of size $\ge \frac{2^n}{16(n - 3)}$. We prove that replacing the 3-bit constant suffix `100` by the **2-bit adaptive complement suffix** $(\overline{x_k})(\overline{x_k})$ doubles the code rate (from $\frac{1}{16}$ to $\frac{1}{8}$), preserves $S_2(n, h)$ with **zero boundary loss** for all $h \ge 2$, and is **strictly sharp** in both modulus and suffix length.

### Theorem W.7 (Adaptive 2-Bit Suffix Binary Fixed-Window 1-Edit VT Code & Sharpness)
*For every integer $n \ge 3$ (set $k := n - 2$) and every $a \in \{0, 1, \dots, 2k - 1\}$, define*
$$C^{\mathrm{adapt}}_{n, a} \;:=\; \left\{x \cdot (\overline{x_k})(\overline{x_k}) \in \{0, 1\}^n \;:\; x \in \{0, 1\}^k,\;\; S(x) := \sum_{i=1}^k i\, x_i \equiv a \pmod{2k}\right\}.$$
1. *(Zero-error fixed-window 1-edit decodability)* *For EVERY $n \ge 3$ and EVERY $a \in \mathbb{Z}_{2k}$, $B_1(u) \cap B_1(v) = \emptyset$ for all distinct $u, v \in C^{\mathrm{adapt}}_{n, a}$.*
2. *(Exact $2\times$ tightening over Theorem H.4)* *Picking the largest coset $a^*$ gives*
   $$\bigl|C^{\mathrm{adapt}}_{n, a^*}\bigr| \;\ge\; \left\lceil \frac{2^{n - 2}}{2(n - 2)} \right\rceil \;=\; \left\lceil \frac{2^n}{8(n - 2)} \right\rceil, \qquad \text{and hence} \qquad \frac{\alpha_{\mathrm{ball}}(2, n, 1)}{A_{\mathrm{CF}}(2, n, 1)} \;\ge\; \left(\frac{1}{16} - o(1)\right) n.$$
3. *(Zero-loss homopolymer preservation for all $h \ge 2$)* *For every $h \ge 2$ and every $x \in S_2(n - 2, h)$, we have $x \cdot (\overline{x_k})(\overline{x_k}) \in S_2(n, h)$. Hence*
   $$\max_{a \in \mathbb{Z}_{2k}} \bigl|C^{\mathrm{adapt}}_{n, a} \cap S_2(n, h)\bigr| \;\ge\; \left\lceil \frac{|S_2(n - 2, h)|}{2(n - 2)} \right\rceil \;=\; \left(\frac{1}{2 \lambda_{2, h}^2} - o(1)\right) \frac{|S_2(n, h)|}{n},$$
   *giving an explicit $\Omega_h(n)$ separation vs. $A_{\mathrm{CF}}(S_2(n, h), 1)$ and a $4\times$ improvement over naive constrained constant-suffix lifting.*
4. *(Exact sharpness obstructions — modulus and suffix length)*
   - *Reducing the modulus from $2k$ to $2k - 1$ creates $B_1$-collisions for every $k \ge 4$.*
   - *NO constant 2-bit suffix $ab \in \{0, 1\}^2$ works for ANY modulus $M$ (not even exact integer equality $S(x) = S(y)$ AND exact Hamming weight $\mathrm{wt}(x) = \mathrm{wt}(y)$ in $\mathbb{Z}$), witnessed by $x = \texttt{0110}, y = \texttt{1001}$ ($S(x) = S(y) = 5$, $\mathrm{wt}(x) = \mathrm{wt}(y) = 2$).*
   - *The 1-bit adaptive suffix $x \mapsto x \cdot \overline{x_k}$ fails for EVERY modulus $M$ (even $M = \infty$), witnessed by $x = \texttt{0010}, y = \texttt{1100}$ ($S(x) = S(y) = 3$, $u = \texttt{00101}, v = \texttt{11001} \to p = \texttt{10010}$).*

**Proof.**
1. Let $x \ne y \in \mathrm{VT}_a(k; 2k)$ (so $d_L(x, y) \ge 3$ by Theorem H.4(1) of `THEORY_ASYMPTOTICS.md`), and set $u := x \cdot (\overline{x_k})^2$, $v := y \cdot (\overline{y_k})^2$.
   - *Case 1 ($x_k = y_k$):* Assume WLOG $x_k = y_k = 1$ (otherwise complement all bits). Then $u = x[:k-1] \cdot 100$ and $v = y[:k-1] \cdot 100$, and Lemma G.0 (exact right-cancellation) gives $d_L(x[:k-1], y[:k-1]) = d_L(x, y) \ge 3$, so Theorem G ($t = 1, s_1 = 100$) yields $B_1(u) \cap B_1(v) = \emptyset$.
   - *Case 2 ($x_k \ne y_k$):* By bitwise complementation ($0 \leftrightarrow 1$, which maps $\mathrm{VT}_a(k; 2k)$ bijectively onto $\mathrm{VT}_{a'}(k; 2k)$ with $a' = \binom{k+1}{2} - a \pmod{2k}$), assume WLOG $x_k = 1$ and $y_k = 0$. Write $x = x' \cdot 1$, $y = y' \cdot 0$ ($|x'| = |y'| = k - 1$), so $u = x' \cdot 100$ and $v = y' \cdot 011$. Suppose for contradiction $p \in B_1(u) \cap B_1(v)$, and set $z := p[:k] \in \{0, 1\}^k$. Inspecting the last two bits $(p_{k+1}, p_{k+2})$ across all single windowed edits of $u = x \cdot 00$ and $v = y \cdot 11$:
     - For $u$: every edit inside $x$ gives $(p_{k+1}, p_{k+2}) \in \{00\}$ (sub), $\{00, 01\}$ (del+ctx), or $\{10\}$ (ins+trunc, which shifts $x_k = 1$ into $p_{k+1}$ and $0$ into $p_{k+2}$, yielding $z \in I_1(x')$); every edit inside `00` leaves $z = x$ and gives $(p_{k+1}, p_{k+2}) \in \{00, 01, 10\}$. In particular, $p[k+1..k+2]$ is **never** `11`.
     - Symmetrically for $v$: every edit inside $y$ gives $(p_{k+1}, p_{k+2}) \in \{11\}$ (sub), $\{10, 11\}$ (del+ctx, yielding $z = y^{\mathrm{del}} \cdot 1$ with $y^{\mathrm{del}} \in D_1(y)$), or $\{01\}$ (ins+trunc, yielding $z \in I_1(y')$); every edit inside `11` leaves $z = y$ and gives $(p_{k+1}, p_{k+2}) \in \{11, 10, 01\}$. In particular, $p[k+1..k+2]$ is **never** `00`.

     Thus $(p_{k+1}, p_{k+2}) \in \{10, 01\}$. By complement symmetry (which swaps $u \leftrightarrow v$ and $10 \leftrightarrow 01$), assume WLOG $(p_{k+1}, p_{k+2}) = 10$. Then from $u$, either $z = x$ or $z \in I_1(x')$; from $v$, either $z = y$ or $z = y^{\mathrm{del}} \cdot 1$ ($y^{\mathrm{del}} \in D_1(y)$).
     - $z = x$ and $z = y$ is impossible ($x \ne y$);
     - $z = x$ and $z = y^{\mathrm{del}} \cdot 1 \implies d_L(x, y) \le 2$, contradicting $d_L(x, y) \ge 3$;
     - $z \in I_1(x')$ and $z = y \implies d_L(x, y) \le 2$, contradicting $d_L(x, y) \ge 3$.
     - **Remaining case: $z \in I_1(x')$ AND $z = y^{\mathrm{del}} \cdot 1$ ($y^{\mathrm{del}} \in D_1(y)$).** Using the exact VT insertion identity (Theorem H.4(1) of `THEORY_ASYMPTOTICS.md`: inserting one bit into any $w \in \{0, 1\}^{k - 1}$ increases $S$ by an integer in $[0, k]$, attaining $0$ iff appending `0` at the end and attaining $k$ iff appending `1` at the end):
       $$S(z) - S(x) = \bigl(S(z) - S(x')\bigr) - k \in [-k, 0], \qquad S(z) - S(y) = k - \bigl(S(y) - S(y^{\mathrm{del}})\bigr) \in [0, k].$$
       Subtracting yields $S(x) - S(y) = (S(z) - S(y)) - (S(z) - S(x)) \in [0, 2k]$. Because $S(x) \equiv S(y) \pmod{2k}$, either:
       - $S(x) - S(y) = 0 \implies S(z) - S(x') = k$ (forcing $z = x' \cdot 1 = x$) AND $S(y) - S(y^{\mathrm{del}}) = k$ (forcing $y = y^{\mathrm{del}} \cdot 1 = z$), whence $x = z = y$, contradiction; OR
       - $S(x) - S(y) = 2k \implies S(z) - S(x') = 0$ (forcing $z = x' \cdot 0$, so $z_k = 0$), contradicting $z = y^{\mathrm{del}} \cdot 1$ ($z_k = 1$).

2. Pigeonhole over the $2k$ cosets gives $|C^{\mathrm{adapt}}_{n, a^*}| \ge \lceil 2^k / (2k) \rceil = \lceil 2^n / (8(n - 2)) \rceil$; dividing by $A_{\mathrm{CF}}(2, n, 1) \le (2 + o(1)) 2^n / n^2$ gives $(\frac{1}{16} - o(1)) n$.
3. Because $\overline{x_k} \ne x_k$, appending $(\overline{x_k})(\overline{x_k})$ initiates a fresh run of length $2 \le h$, so $x \in S_2(k, h) \implies x \cdot (\overline{x_k})^2 \in S_2(n, h)$ identically for all $h \ge 2$; pigeonhole over the $2k$ cosets gives $\ge \lceil |S_2(n - 2, h)| / (2(n - 2)) \rceil$.
4. All sharpness witnesses are directly verified in `result_windowed_bounds.json["section5_explicit_t1_codes"]`: for $M = 2k - 1$, `000011` and `001100` collide at `000110` ($k = 4$); for all four constant 2-bit suffixes, `0110` and `1001` collide (`001000`, `001101`, `010010`, `010011`); and for adaptive 1-bit suffix, `00101` and `11001` collide at `10010`. $\square$

*Verified comparison (`result_windowed_bounds.json["section5_explicit_t1_codes"]`; **0 collisions** across all cosets for $n = 3..13$):*

| $n$ | Old Thm H.4 (`100`) | **New $C^{\mathrm{adapt}}_{n, a^*}$** | Formula LB $\frac{2^n}{8(n-2)}$ | Certified $A_{\mathrm{CF}}$ | Certified $\alpha_{\mathrm{ball}}$ | Constrained $h \le 2$: $|C^{\mathrm{adapt}} \cap S_2(n, 2)|$ | Certified $\alpha_{\mathrm{ball}}(S_2(n, 2), 1)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 1 | **2** | 1.33 | 2 | 3 | 2 | — |
| 6 | 2 | **2** | 2.00 | 2 | 4 | 2 | — |
| 7 | 2 | **4** | 3.20 | 2 | 6 | 3 | — |
| 8 | 4 | **6** | 5.33 | 4 | 10 | 3 | 4 |
| 9 | 6 | **10** | 9.14 | 5 | 16 | **6** | **6** (exact optimum!) |
| 10 | 10 | **16** | 16.00 | — | — | 6 | 7 |
| 11 | 16 | **30** | 28.44 | — | — | **10** | **10** (exact optimum!) |
| 12 | 30 | **52** | 51.20 | — | — | 12 | — |
| 13 | 52 | **94** | 93.09 | — | — | 22 | — |

Notably, $C^{\mathrm{adapt}}_{n, a^*}$ strictly beats $A_{\mathrm{CF}}(2, n, 1)$ already at $n = 7$ ($4 > 2$), and in the constrained binary $h \le 2$ regime $C^{\mathrm{adapt}}_{n, a^*} \cap S_2(n, 2)$ actually **attains the exact certified global optima** at $n = 9$ ($6 = 6$) and $n = 11$ ($10 = 10$)!

### 7.2 Explicit DNA ($q = 4$) Fixed-Window 1-Edit Codes

### Proposition W.8 (Explicit DNA $q = 4$ Bit-Channel Adaptive 2-Symbol VT Code & Constrained Lifting)
1. *(Zero-loss DNA $h \ge 2$ bit-channel adaptive 2-symbol VT code)* Identify $\Sigma_4 = \{0, 1, 2, 3\}$ with bit-pairs $c \leftrightarrow (\lfloor c/2 \rfloor, c \bmod 2) = (u, v) \in \{0, 1\}^2$, so bitwise complementation on both channels is $c \mapsto 3 - c$ ($\mathsf{A} \leftrightarrow \mathsf{T}$, $\mathsf{C} \leftrightarrow \mathsf{G}$). For every $n \ge 3$ ($k := n - 2$) and $(a_1, a_2) \in \mathbb{Z}_{2k}^2$, define
   $$C^{\mathrm{DNA}}_{n, a_1, a_2} \;:=\; \bigl\{x \cdot (3 - x_k)(3 - x_k) \in \Sigma_4^n \;:\; u(x) \in \mathrm{VT}_{a_1}(k; 2k),\;\; v(x) \in \mathrm{VT}_{a_2}(k; 2k)\bigr\}.$$
   Then EVERY coset $C^{\mathrm{DNA}}_{n, a_1, a_2}$ is a zero-error fixed-window 1-edit code ($B_1(w^{(1)}) \cap B_1(w^{(2)}) = \emptyset$) and preserves $S_4(n, h)$ with **zero boundary loss** for all $h \ge 2$ (size $\ge \frac{4^{n-2}}{4(n-2)^2}$ unconstrained, $\ge \frac{|S_4(n-2, h)|}{4(n-2)^2}$ constrained).
2. *(Asymptotically optimal-order explicit DNA lifting)* Combining Theorem W.5(1) (length-3 homopolymer-free suffix $\mathsf{AGT} \in S_4(3, 1)$, boundary retention $\ge \frac{3}{4}$) with any explicit $q$-ary isolated 1-edit code of size $\Omega_q(q^k / (k \log^c k))$ (e.g., Cai et al. 2021 for unconstrained $\Sigma_4^k$) directly yields explicit DNA fixed-window 1-edit codes of size $\Omega(4^n / (n \log^c n))$; over $S_4(n, h)$ ($h \ge 1$), Theorem W.6(2) unconditionally yields $\Omega_{4, h}(|S_4(n, h)| \ln n / n^2)$ with zero external encoder assumptions.

**Proof of (1).** Because symbolwise projections $\pi_u, \pi_v : \Sigma_4^n \to \{0, 1\}^n$ map any single windowed edit in $\Sigma_4^n$ to a valid single (or zero) windowed edit in $\{0, 1\}^n$, $p \in B_1(w^{(1)}) \cap B_1(w^{(2)})$ implies $\pi_u(p) \in B_1(\pi_u(w^{(1)})) \cap B_1(\pi_u(w^{(2)}))$ and $\pi_v(p) \in B_1(\pi_v(w^{(1)})) \cap B_1(\pi_v(w^{(2)}))$. By construction $\pi_u(x \cdot (3-x_k)^2) = u(x) \cdot (\overline{u_k})^2 \in C^{\mathrm{adapt}}_{n, a_1}$ and $\pi_v(x \cdot (3-x_k)^2) = v(x) \cdot (\overline{v_k})^2 \in C^{\mathrm{adapt}}_{n, a_2}$, so Theorem W.7(1) forces $u(x^{(1)}) = u(x^{(2)})$ and $v(x^{(1)}) = v(x^{(2)})$, hence $w^{(1)} = w^{(2)}$. Finally, $3 - x_k \ne x_k$, so appending $(3 - x_k)^2$ preserves $S_4(n, h)$ for every $h \ge 2$. $\square$

*(Verified exhaustively in `result_windowed_bounds.json["section5_explicit_t1_codes"]["dna_q4_bitchannel_adaptive_2sym_vt"]` across all 36 cosets at $n = 5$ and all 64 cosets at $n = 6$: 0 $B_1$-collisions and 100% $S_4(n, 2)$ preservation.)*

---

## 8. Recommended Integration Notes for `CLAIMS.md` & `slcodes.tex`

1. **Windowed Sphere-Packing & Exact LP Limits (Theorems W.1–W.4):** Add directly to `slcodes.tex` §3/§5 as the exact fixed-window analogue of Levenshtein (1966) and `THEORY_CONSTRAINED_PROOFS.md` Theorem 2B, highlighting the exact closed-form $|B_1(w)|$, the exact $3\times$ sharpening ($1/(3(q-1))$ vs. $1/(q-1)$), the strict asymptotic capacity penalty $\limsup \alpha_{\mathrm{ball}}(2, n, 1) / A_1^{\mathrm{edit}}(2, n) \le 2/3$, the general-$t$ constant $c_t(q)$, and the exact $n=5$ Simplex LP sharpenings $\alpha_{\mathrm{ball}}(4, 5, 1) \le 28$ (unconstrained) and $\le 24$ ($h \le 2$).
2. **Constrained Lifting & Three-Tier Dichotomy over $S_q(n, h)$ (Theorems W.5–W.6):** Upgrades Theorem G and Theorem H.3 from unconstrained $\Sigma_q^n$ to **every** homopolymer-constrained space $S_q(n, h)$ with $(q, h) \ne (2, 1)$ (including sharp length $2t + 1$ for DNA $q = 4, h \ge 1$ via disjoint-alphabet alternating blocks), proving $\alpha_{\mathrm{ball}}(S_q(n, h), t) / A_{\mathrm{CF}}(S_q(n, h), t) = \Omega_{q, h, t}(\ln n) \to \infty$ unconditionally.
3. **Adaptive 2-Bit Suffix VT Code (Theorem W.7):** Upgrades Theorem H.4's explicit binary construction from $\frac{2^n}{16(n - 3)}$ to $\frac{2^n}{8(n - 2)}$ (exact $2\times$ gain unconstrained; $4\times$ gain with zero boundary loss in $S_2(n, h)$ for $h \ge 2$, hitting exact certified optima at $n = 9, 11$).
