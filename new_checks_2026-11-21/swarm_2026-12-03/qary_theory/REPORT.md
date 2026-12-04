# Advance on Open Problem (ii): $q$-ary Single-Deletion Syndrome Barriers, Chromatic Bounds on $G_3(5)$, and Tightened Small-$n$ Optima

**Directory:** `new_checks_2026-11-21/swarm_2026-12-03/qary_theory/`  
**Backing Checkpoint:** `result_qary_theory.json`  
**Independent Pure-Stdlib Verifier:** `verify_qary_theory.py` (`ALL_OK = true` in `0.72 s`; import-safe in `20.6 ms` with zero stdout/stderr)  
**Date:** December 3, 2026

> **Epistemic & Referee Note:** Every theorem, lemma, corollary, table entry, and computational claim below carries an explicit epistemic status tag (`PROVED`, `VERIFIED(<regime>)`, `CERTIFIED`, `BEST-FOUND`, or `CONJECTURE`). All small-parameter regimes ($t=1$ and $t=2$), column-shift signs ($\Delta\phi = +1$ for insertion vs. $\Delta\phi = -1$ for deletion), codebooks, colorings, and rational LP dual certificates are independently verified from scratch by `verify_qary_theory.py` using pure Python 3.12 stdlib. Pen-and-paper mathematical proofs (`PROVED`) have been audited clause-by-clause against adversarial small-$n$ tests and still warrant independent human mathematician review prior to manuscript integration.
>
> **Symmetry & Non-Metric Guardrail:** Throughout this report, $G_q(n)$ denotes the **isolated** single-deletion confusion graph on $\Sigma_q^n = \{0,1,\dots,q-1\}^n$, where $u \neq v$ are adjacent iff $D_1(u) \cap D_1(v) \neq \emptyset$. On $G_q(n)$, both alphabet permutations $S_q$ and string reversal $\mathrm{rev}$ are programmatically verified graph automorphisms ($H = S_q \times \langle\mathrm{rev}\rangle$). String reversal is **never** a symmetry of the windowed edit ball $B_t$ or shifted Levenshtein divergence $d_{\mathrm{SL}}$ (verified explicitly by the witness $u = \mathsf{00001}, v = \mathsf{00220} \in \Sigma_3^5$, where $\mathsf{00200} \in B_1(u) \cap B_1(v)$ via right-truncation of the trailing $\mathsf{1}$, whereas $B_1(\mathrm{rev}(u)) \cap B_1(\mathrm{rev}(v)) = B_1(\mathsf{10000}) \cap B_1(\mathsf{02200}) = \emptyset$). No triangle inequality is ever invoked on $d_{\mathrm{SL}}$ or $\mathrm{FreeDiv}$.

---

## Executive Summary of New Results

1. **Universal Exponential Modulus Barrier & Exact Abelian-Group Thresholds for Position-Linear $q$-ary Deletion Syndromes (`PROVED`):**
   - For any finite abelian group $(G, +, 0_G)$ and any weight tuple $(w_1,\dots,w_n) \in G^n$ whose level sets $S^{-1}(g)$ of $S(x) = \sum_{i=1}^n x_i w_i$ are single-deletion codes on $\Sigma_q^n$:
     - **Theorem 1 (Ordered-Spread Lower Bound; `PROVED`):** $|G| \ge |T_n^{(q)}|$ for all $q \ge 2$ and $n \ge 1$, where
       $$|T_n^{(q)}| = \begin{cases} (n+1)\left(\dfrac{q}{2}\right)^n & \text{if } q = 2k \text{ is even}, \\[8pt] \left(\dfrac{q+1}{2}\right)^{n+1} - \left(\dfrac{q-1}{2}\right)^{n+1} & \text{if } q = 2k+1 \text{ is odd}. \end{cases}$$
     - **Theorem 2 (Universal Quotient-VT Abelian Construction; `PROVED`):** For all $q \ge 2$ and $n \ge 1$, setting $d := \lceil q/2 \rceil$ and $G = \mathbb{Z}_d^{n-1} \times \mathbb{Z}_{d(n+1)}$ of order $(n+1)\lceil q/2 \rceil^n$ with weights $w_1 = (0^{n-1}, 1)$ and $w_i = (e_{i-1}, i)$ ($2 \le i \le n$) yields a valid single-deletion linear syndrome with an explicit two-stage decoder.
     - **Corollary 1 (Exact Determination & Exponential Barrier; `PROVED`):**
       1. For **all even $q = 2k \ge 2$ and all $n \ge 1$**, the exact minimum abelian group order is **$|G|_{\min}(2k, n) = (n+1)k^n$** with zero gap (recovering Varshamov–Tenengolts $|G|_{\min}(2,n) = n+1$ at $q=2$, and establishing $|G|_{\min}(4,n) = (n+1)2^n$ for DNA $q=4$ — strictly beating Le & Nguyen's 2016 cyclic Helberg modulus $\frac{3^{n+1}-1}{2} = \Theta(3^n)$ in exponential base $2 < 3$, and strictly beating every cyclic group $\mathbb{Z}_M$ via non-cyclic $2$-torsion!).
       2. For **$q = 3$ and all $n \ge 1$**, **$|G|_{\min}(3,n) = M_{\min}(3,n) = 2^{n+1} - 1$** with zero gap (proving exact optimality of $w_i = 2^i - 1 \bmod (2^{n+1}-1)$ across all finite abelian groups).
       3. For **every $q \ge 3$**, $\lim_{n\to\infty} |G|_{\min}(q,n)^{1/n} = \lceil q/2 \rceil \ge 2$, proving an unconditional exponential modulus barrier $|G| \ge \Omega(\lceil q/2 \rceil^n) \gg qn$ whenever one avoids Tenengolts's non-linear step split in favor of a single position-linear congruence.
2. **Step-Comparison Barrier Theorem (`PROVED`) & Abelian Analysis of Family $F_1$ (`CERTIFIED`):**
   - **Theorem 3 (`PROVED`):** Under Tenengolts's convention $\sigma_\star(x_i, x_{i+1}) := \mathbf{1}[x_{i+1} \star x_i]$, any two-part step syndrome $S(x) = \bigl(g_0(x), \sum_{i=1}^{n-1} \sigma_\star(x_i, x_{i+1}) w_i\bigr) \in \mathcal{A} \times G$ ($q \ge 3, n \ge 2$) fails for **all** $|G|$ when $|\mathcal{A}| = 1$; fails for **all** finite $(\mathcal{A}, G)$ when $g_0$ is coordinate-symmetric and $\star \in \{\neq, =\}$; and satisfies $|\mathcal{A}| \ge q$ (even for *arbitrary* unconstrained $g_0$) together with $|G| \ge n$ — hence **product codomain cardinality $|\mathcal{A} \times G| = |\mathcal{A}| \cdot |G| \ge qn$** — whenever $g_0$ is coordinate-symmetric and $\star \in \{\ge, <, \le, >\}$.
   - For `explore_fam_exh.py`'s 12-parameter adjacent-pair family $F_1$, exhaustive search over **all finite abelian groups** proves $|G|_{\min}(F_1) = 3n$ at $q=3, n=2,3,4,5,6$ (`6, 9, 12, 15, 18`) and $|G|_{\min}(F_1) = 12 = 4n$ at $(q,n)=(4,3)$, while uncovering a genuine small-$n$ boundary exception at $(q,n)=(4,2)$ where **$|G|_{\min}(F_1) = 7 = \chi(G_4(2)) < 8 = qn$** over $\mathbb{Z}_7$ (`CERTIFIED`).
3. **Chromatic & Fractional Chromatic Tightening on $G_3(5)$ (`CERTIFIED`):**
   - Constructed and verified an explicit proper **13-coloring** of $G_3(5)$ (`243` vertices, `4,029` edges), slashing `slcodes.tex`'s interval $12 \le \chi(G_3(5)) \le 15$ down to **$12 \le \chi(G_3(5)) \le 13$** (`CERTIFIED`).
   - Derived exact rational certificates proving **$11 = \omega(G_3(5)) < \frac{892}{81} \le \frac{11835}{1069} \le \chi_f(G_3(5)) \le \frac{432708685}{36670849} < 12$** (`CERTIFIED`) — providing both a human-readable closed-form proof of $\chi_f(G_3(5)) \ge \frac{892}{81} > 11$ (hence $\chi(G_3(5)) \ge 12$) and an exact rational proof that $\chi_f(G_3(5)) < 12$ (explaining why no fractional/SDP relaxation can separate $12$ from $13$). Also proved `Z_3 x <rev>` and `Klein-4` equivariant 12-colorings `UNSAT`, `|MIS(G_3(5))| > 343,932,928`, and minimum candidate 13-critical core size $\ge 196$.
4. **Tightened Small-$n$ Optima & Certified $A_3(6) \le 61$ (`CERTIFIED` / `BEST-FOUND`):**
   - Proved the **Simplicial Constant-Word Lemma (`PROVED`)** ($A_q(n) = q + \alpha(G_q(n)[\Sigma_q^n \setminus \bigcup_c I_1(c^{n-1})])$ for all $q \ge 2, n \ge 2$, extending Sloane's 2002 binary constant-word rule to all $q$-ary alphabets).
   - **Certified $A_3(6) \le 61$ (`CERTIFIED`)** via two independent exact integer C99 solvers (243-point insertion-LP packing BnB in `26,368,531` nodes and 315-clique full-Clique-LP BnB in `4,794,070` nodes, and independently triple-certified by the referee) and improved the lower bound $56 \to 57$, tightening $A_3(6)$ from `[56, 62]` to **`[57, 61]`**.
   - Strictly improved **all four** open small-$n$ lower bounds (`BEST-FOUND`, all verified 1-maximal via 3 independent tests): **$A_3(6) \ge 57$** (`[57, 61]`), **$A_4(5) \ge 65$** (`[65, 69]`), **$A_3(7) \ge 134$** (`[134, 153]`), and **$A_4(6) \ge 204$** (`[204, 231]`), and tightened fractional upper bounds via exact rational Full-Clique Orbit LPs (closing `(3,4)` `12 -> 45/4 -> 11` and `(4,4)` `25 -> 24` with zero BnB, and tightening `(3,6)` to `364914/5831 \approx 62.5817` and `(4,5)` to `3400/49 \approx 69.3878`).

---

## 1. Track 1: Exponential Modulus Barrier for Single-Congruence Position-Linear Deletion Syndromes

### 1.1 Literature Context and Attribution

- **Binary single-congruence optimality ($q=2$):** Varshamov & Tenengolts (1965) introduced the linear congruence $\sum_{i=1}^n i x_i \equiv a \pmod{n+1}$ for asymmetric errors, and Levenshtein (1966) proved its level sets are single-deletion codes on $\{0,1\}^n$. With $M = n+1$ syndrome classes, pigeonhole averaging gives $A_2(n) \ge 2^n/(n+1)$, matching Levenshtein's asymptotic upper bound $2^n/n \cdot (1+o(1))$ (exact constant $1/(q-1) = 1$).
- **$q$-ary two-part non-linear step syndromes ($q \ge 3$):** Tenengolts (1984) abandoned linear weights on $x_i$ for $q \ge 3$, using the two-part syndrome $\bigl(\sum_{i=1}^n x_i \bmod q,\; \sum_{i=1}^{n-1} i\,\mathbf{1}[x_{i+1} < x_i] \bmod n\bigr)$ with $qn$ classes (size $\ge q^n/(qn)$, losing a multiplicative factor $\frac{q}{q-1}$ relative to Levenshtein's upper bound $\frac{q^n}{(q-1)n}(1+o(1))$). Nozaki (2020, ISIT; 2022, *IEEE Trans. Inf. Theory*) determined exact Tenengolts coset sizes, proving $\max_{a,b} |T_{a,b}(q,n)| = \frac{q^n}{qn}(1 + O(n q^{-n/2}))$. Differential-VT codes (Nguyen, Cai & Siegel 2024, *IEEE Trans. Inf. Theory*) likewise preserve $\sum_{i=1}^n x_i \bmod q$ as a coordinate (their Lemma 2) and are therefore trapped at $\ge qn$ cosets by the sum-class clique barrier (`qary_gap` Lemma B; cf. Kulkarni & Kiyavash 2013 for hypergraph LP upper bounds and Fazeli, Vardy & Yaakobi 2015 for orbit-LP reductions).
- **Number-theoretic & abelian-group position-linear syndromes (prior work):** Position-linear group syndromes $\sum_{i=1}^n x_i g_i \in G$ over general finite abelian groups $G$ were introduced for *asymmetric* channels by Constantin & Rao (1979) and Abdel-Ghaffar & Ferreira (1998). For *deletion* channels, Helberg (1993) and Helberg & Ferreira (2002) constructed $t$-deletion binary codes via single linear congruences $\sum_{i=1}^n w_i x_i \equiv a \pmod M$ using generalized-Fibonacci weights (exponential in $n$ for $t \ge 2$), and Abdel-Ghaffar, Palunčić, Ferreira & Clarke (2012) showed Helberg's binary $t=2$ modulus is non-minimal at $n=5$ ($M_{\min} = 20 < 21$). Le & Nguyen (2016, *IEEE Trans. Inf. Theory*) extended Helberg's weight recurrence to $q$-ary $s$-deletion codes; specialized to $s = 1$ deletion over $\Sigma_q^n$ ($q \ge 3$), the Helberg–Le–Nguyen weights satisfy $w_i = 1 + (q-1)\sum_{j=1}^{i-1} w_j \implies w_i = \frac{(q-1)^i - 1}{q-2}$ with cyclic modulus
  $$M_{\mathrm{LN}}(q, n) = 1 + (q-1) w_n = \frac{(q-1)^{n+1} - 1}{q - 2} = \Theta\bigl((q-1)^n\bigr)$$
  (giving $2^{n+1}-1$ at $q=3$ and $\frac{3^{n+1}-1}{2}$ at $q=4$). Related parity/number-theoretic conditions and weight enumerators for linear-congruence codes were studied by Ginzburg (1967), Stanley & Yoder (1972) (who noted naive $\sum i x_i \bmod M$ fails for $q \ge 3$), Sakurai (2018), and Bibak & Milenkovic (2018, 2019). Separately, decomposing $q$-ary symbols into binary bit-planes or upper/lower sequences (e.g., $u_i = \lfloor x_i/2 \rfloor, \ell_i = x_i \bmod 2$ in Cai, Chee, Gabrys, Kiah & Nguyen 2021, Sec. II-A; binary matrix representations in Sima, Gabrys & Bruck 2020 and Song, Polyanskii, Cai & He 2022, Remark 6; cf. Schoeny et al. 2017) is an established tool for *non-linear* Shifted-VT / run-syndrome indel codes with $O(\log n)$ bits of redundancy.
- **What is new here:** Prior number-theoretic papers provide *sufficient* super-increasing weight recurrences over cyclic $\mathbb{Z}_M$ with base $q-1$, while bit-plane constructions rely on *non-linear* run/Shifted-VT constraints. Theorems 1 and 2 resolve the exact threshold of *purely position-linear* deletion syndromes $S(x) = \sum_{i=1}^n x_i w_i \in G$ over arbitrary finite abelian groups:
  1. Over **every** finite abelian group $G$, any valid position-linear single-deletion syndrome satisfies $|G| \ge |T_n^{(q)}| = \Theta(\lceil q/2 \rceil^n)$.
  2. By multiplexing all $n-1$ symbol remainders $x_2 \bmod d, \dots, x_n \bmod d$ ($d = \lceil q/2 \rceil$) linearly alongside $\sum_{i=1}^n i x_i \bmod d(n+1)$ inside $G = \mathbb{Z}_d^{n-1} \times \mathbb{Z}_{d(n+1)}$, Theorem 2 achieves $(n+1)\lceil q/2 \rceil^n$ purely position-linearly — proving the true exponential base is **$\lceil q/2 \rceil$** (NOT $q-1$!), matching Theorem 1 **with zero gap** for all even $q = 2k \ge 2$ (for $q = 4$, $|G|_{\min}(4,n) = (n+1)2^n$ strictly beats both Le–Nguyen's $\Theta(3^n)$ construction and every cyclic group $\mathbb{Z}_M$).

---

### 1.2 Prefix/Suffix Shift Identity and Ordered-Spread Cardinality

Following Constantin & Rao (1979), let $(G, +, 0_G)$ be an arbitrary abelian group, let $w = (w_1, \dots, w_n) \in G^n$, and define the position-linear syndrome $S : \Sigma_q^n \to G$ by
$$S(x) := \sum_{i=1}^n x_i w_i, \qquad x = (x_1, \dots, x_n) \in \Sigma_q^n = \{0, 1, \dots, q-1\}^n,$$
where $c g$ ($c \in \mathbb{Z}, g \in G$) denotes the standard $\mathbb{Z}$-module scalar multiple. Level sets of $S$ are single-deletion codes on $\Sigma_q^n$ if and only if $S(x) \neq S(x')$ for all $x \neq x' \in \Sigma_q^n$ satisfying $D_1(x) \cap D_1(x') \neq \emptyset$.

#### Lemma 1 (Insertion/Deletion Shift & Telescoping Identity — `PROVED`)
Let $q \ge 2$, $n \ge 2$, $y = (y_1, \dots, y_{n-1}) \in \Sigma_q^{n-1}$, $1 \le j \le m \le n$, and $a, b \in \Sigma_q$. Define the two 1-insertions into $y$:
$$x := (y_1, \dots, y_{j-1}, a, y_j, \dots, y_{n-1}), \qquad x' := (y_1, \dots, y_{m-1}, b, y_m, \dots, y_{n-1}),$$
so $y \in D_1(x) \cap D_1(x')$. Then:
1. On the intermediate symbols $y_t$ ($j \le t \le m-1$), inserting $a$ at position $j$ shifts $y_t$ rightward to index $t+1$ in $x$ ($\Delta\phi = +1$ relative to $y$), whereas deleting position $j$ from $x$ and inserting $b$ at position $m$ shifts $y_t$ leftward from index $t+1$ back to index $t$ in $x'$ ($\Delta\phi = -1$).
2. The syndrome difference equals
   $$S(x) - S(x') = a w_j - b w_m + \sum_{t=j}^{m-1} y_t (w_{t+1} - w_t).$$
3. Moreover, $x = x'$ if and only if either ($j = m$ and $a = b$) or ($j < m$ and $a = y_j = y_{j+1} = \dots = y_{m-1} = b$), in which case the right-hand side telescopes identically to $0_G$.

**Proof.** For $1 \le i \le j-1$, $x_i = y_i = x'_i$; for $m+1 \le i \le n$, $x_i = y_{i-1} = x'_i$. Canceling these identical prefix and suffix coordinates leaves indices $i \in \{j, \dots, m\}$:
$$\sum_{i=j}^m x_i w_i = a w_j + \sum_{t=j}^{m-1} y_t w_{t+1}, \qquad \sum_{i=j}^m x'_i w_i = \sum_{t=j}^{m-1} y_t w_t + b w_m.$$
Subtracting the second sum from the first yields the stated identity. Comparing $(x_j, \dots, x_m) = (a, y_j, \dots, y_{m-1})$ coordinatewise with $(x'_j, \dots, x'_m) = (y_j, \dots, y_{m-1}, b)$ gives $x = x' \iff a = y_j = \dots = y_{m-1} = b$ (when $j < m$) or $a = b$ (when $j = m$). Substituting $a = y_t = b = c$ yields $c\bigl(w_j - w_m + \sum_{t=j}^{m-1}(w_{t+1} - w_t)\bigr) = c(w_j - w_m + w_m - w_j) = 0_G$. $\blacksquare$

---

#### Definition 1 (Ordered-Spread Set $T_n^{(q)}$)
For $q \ge 2$ and $n \ge 1$, set $L_q := \lfloor (q-1)/2 \rfloor$ and $U_q := \lceil (q-1)/2 \rceil$ (so $L_q + U_q = q - 1$), and define
$$T_n^{(q)} := \left\{ u = (u_0, u_1, \dots, u_{n-1}) \in \{0, 1, \dots, q-1\}^n \;:\; \forall\, 0 \le s < t \le n-1,\; -L_q \le u_s - u_t \le U_q \right\}.$$

#### Lemma 2 (Exact Cardinality of $T_n^{(q)}$ — `PROVED`)
For every $q \ge 2$ and every $n \ge 1$:
1. If $q = 2k + 1$ is odd ($k \ge 1$), then $|T_n^{(2k+1)}| = (k+1)^{n+1} - k^{n+1}$.
2. If $q = 2k$ is even ($k \ge 1$), then $|T_n^{(2k)}| = (n+1) k^n$.

**Proof.**
*Case 1: Odd $q = 2k+1$ ($k \ge 1$).* Here $L_q = U_q = k$ and $q - 1 = 2k$, so $-k \le u_s - u_t \le k$ for all $s < t$ holds iff $\max_{0 \le t < n} u_t - \min_{0 \le t < n} u_t \le k$. For each $m \in \{0, 1, \dots, k\}$, put $I_m := \{m, m+1, \dots, m+k\} \subseteq \{0, \dots, 2k\}$. Every $u \in I_m^n$ satisfies $\max u - \min u \le k$; conversely, if $\max u - \min u \le k$, setting $m := \min(\min_t u_t, k) \in \{0, \dots, k\}$ gives $m \le u_t \le m + k$ for all $t$, so $T_n^{(2k+1)} = \bigcup_{m=0}^k I_m^n$. For $1 \le m \le k$, if $u \in I_m^n \cap I_j^n$ for some $0 \le j < m$, then $\max u \le j + k \le m + k - 1$, so $u \in \{m, \dots, m+k-1\}^n = I_m^n \cap I_{m-1}^n$. Hence the disjoint decomposition
$$T_n^{(2k+1)} = I_0^n \sqcup \bigsqcup_{m=1}^k \bigl(I_m^n \setminus I_{m-1}^n\bigr)$$
gives $|T_n^{(2k+1)}| = (k+1)^n + \sum_{m=1}^k \bigl((k+1)^n - k^n\bigr) = (k+1)^{n+1} - k^{n+1}$.

*Case 2: Even $q = 2k$ ($k \ge 1$).* Here $L_q = k - 1$ and $U_q = k$. Write each $u_t \in \{0, \dots, 2k-1\}$ uniquely as $u_t = k b_t + r_t$ with $b_t = \lfloor u_t / k \rfloor \in \{0, 1\}$ and $r_t = u_t \bmod k \in \{0, \dots, k-1\}$. Fix any remainder vector $r = (r_0, \dots, r_{n-1}) \in \{0, \dots, k-1\}^n$ and check the constraint $-(k-1) \le u_s - u_t \le k$ across all pairs $0 \le s < t \le n-1$:
- If $b_s = b_t$, then $u_s - u_t = r_s - r_t \in [-(k-1), k-1] \subseteq [-(k-1), k]$, which always holds.
- If $(b_s, b_t) = (1, 0)$, then $u_s - u_t = k + r_s - r_t \ge 1 \ge -(k-1)$, and $u_s - u_t \le k \iff r_s \le r_t$. Thus $(b_s, b_t) = (1, 0)$ is forbidden iff $r_s > r_t$.
- If $(b_s, b_t) = (0, 1)$, then $u_s - u_t = -k + r_s - r_t \le -1 \le k$, and $u_s - u_t \ge -(k-1) \iff r_s \ge r_t + 1$. Thus $(b_s, b_t) = (0, 1)$ is forbidden iff $r_s \le r_t$.

Endow $\{0, 1, \dots, n-1\}$ with the strict total order $i \prec_r j \iff (r_i < r_j) \text{ or } (r_i = r_j \text{ and } i < j)$ (lexicographic order on the $n$ distinct pairs $(r_i, i)$). For any $0 \le s < t \le n-1$:
- If $r_s \le r_t$, then $s \prec_r t$, and the condition $(b_s, b_t) \neq (0, 1)$ is $b_s \ge b_t$.
- If $r_s > r_t$, then $t \prec_r s$, and the condition $(b_s, b_t) \neq (1, 0)$ is $b_t \ge b_s$.

Consequently, $b \in \{0, 1\}^n$ satisfies all pairwise constraints for $r$ if and only if $b_{i_1} \ge b_{i_2} \ge \dots \ge b_{i_n}$ along the unique $\prec_r$-sorted index sequence $i_1 \prec_r i_2 \prec_r \dots \prec_r i_n$. There are **exactly $n + 1$** weakly decreasing binary sequences of length $n$ (namely $m$ ones followed by $n - m$ zeros, for $m = 0, 1, \dots, n$). Multiplying by the $k^n$ choices of $r \in \{0, \dots, k-1\}^n$ yields $|T_n^{(2k)}| = (n+1) k^n$. $\blacksquare$

---

### 1.3 Main Lower and Upper Bound Theorems

#### Theorem 1 (Universal Abelian-Group Ordered-Spread Lower Bound — `PROVED`)
Let $q \ge 2$ and $n \ge 1$, let $G$ be any finite abelian group, and let $w = (w_1, \dots, w_n) \in G^n$ be any weight tuple such that every level set of $S(x) = \sum_{i=1}^n x_i w_i$ is a single-deletion code on $\Sigma_q^n$. Then the map $\Phi : T_n^{(q)} \to G$ defined by
$$\Phi(u) := u_0 w_1 + \sum_{t=1}^{n-1} u_t (w_{t+1} - w_t)$$
is strictly injective. In particular, $|G| \ge |T_n^{(q)}|$.

**Proof.** For $n = 1$, $T_1^{(q)} = \{(u_0) : u_0 \in \Sigma_q\}$ and $\Phi((u_0)) = u_0 w_1 = S((u_0))$. Since $\varepsilon \in D_1((u_0)) \cap D_1((v_0))$ for all $u_0 \neq v_0 \in \Sigma_q$, $S((u_0)) \neq S((v_0))$, so $\Phi$ is injective and $|G| \ge q = |T_1^{(q)}|$.

Assume now $n \ge 2$, and let $u, v \in T_n^{(q)}$ with $u \neq v$. Put $d_t := u_t - v_t$ for $0 \le t \le n-1$, and let
$$M_+ := \max_{0 \le t < n} d_t = d_a, \qquad M_- := \min_{0 \le t < n} d_t = d_b$$
for some indices $a, b \in \{0, \dots, n-1\}$. We bound the spread $M_+ - M_-$:
- If $a = b$, then $M_+ - M_- = 0 \le q - 1$.
- If $a < b$, then $u \in T_n^{(q)} \implies u_a - u_b \le U_q$, and $v \in T_n^{(q)} \implies v_a - v_b \ge -L_q \iff v_b - v_a \le L_q$. Adding gives $M_+ - M_- = (u_a - u_b) + (v_b - v_a) \le U_q + L_q = q - 1$.
- If $b < a$, then $u \in T_n^{(q)} \implies u_b - u_a \ge -L_q \iff u_a - u_b \le L_q$, and $v \in T_n^{(q)} \implies v_b - v_a \le U_q$. Adding again gives $M_+ - M_- = (u_a - u_b) + (v_b - v_a) \le L_q + U_q = q - 1$.

Now define $c := \max(0, -M_-)$ and $z_t := c + d_t$ for $0 \le t \le n-1$. We verify $c \in \Sigma_q$ and $z_t \in \Sigma_q$:
- If $M_- \ge 0$, then $c = 0 \in \Sigma_q$ and $0 \le d_t = u_t - v_t \le u_t \le q - 1$, so $z_t = d_t \in \Sigma_q$.
- If $M_- < 0$, then $c = -M_- = v_b - u_b \in \{1, \dots, q-1\} \subseteq \Sigma_q$, and for every $t$, $z_t = d_t - M_- \ge 0$ while $z_t = d_t - M_- \le M_+ - M_- \le q - 1$, so $z_t \in \Sigma_q$.

Define $y := (z_1, \dots, z_{n-1}) \in \Sigma_q^{n-1}$ and the two $n$-words
$$x := (z_0, z_1, \dots, z_{n-1}) \in \Sigma_q^n, \qquad x' := (z_1, \dots, z_{n-1}, c) \in \Sigma_q^n.$$
Clearly $y \in D_1(x) \cap D_1(x')$ (deleting index $1$ of $x$ and index $n$ of $x'$). If $x = x'$, then $z_0 = z_1 = \dots = z_{n-1} = c$, forcing $d_t = z_t - c = 0$ for all $t$, contradicting $u \neq v$. Thus $x \neq x'$, so the single-deletion code property requires $S(x) \neq S(x')$. Applying Lemma 1 with $j = 1, m = n, a = z_0 = c + d_0, b = c$, and $y_t = z_t = c + d_t$ ($1 \le t \le n-1$):
$$\begin{aligned}
S(x) - S(x') &= (c + d_0) w_1 - c w_n + \sum_{t=1}^{n-1} (c + d_t)(w_{t+1} - w_t) \\
&= c\left(w_1 - w_n + \sum_{t=1}^{n-1} (w_{t+1} - w_t)\right) + d_0 w_1 + \sum_{t=1}^{n-1} d_t (w_{t+1} - w_t) \\
&= 0_G + \Phi(u) - \Phi(v) = \Phi(u) - \Phi(v).
\end{aligned}$$
Hence $\Phi(u) \neq \Phi(v)$, proving $\Phi$ is injective and $|G| \ge |T_n^{(q)}|$. $\blacksquare$

---

#### Theorem 2 (Universal Quotient-VT Abelian-Group Construction — `PROVED`)
Let $q \ge 2$ and $n \ge 1$, and put $d := \lceil q/2 \rceil$. Define the finite abelian group
$$G := \mathbb{Z}_d^{n-1} \times \mathbb{Z}_{d(n+1)}, \qquad |G| = d^{n-1} \cdot d(n+1) = (n+1)\left\lceil \frac{q}{2} \right\rceil^n,$$
and define the position weights $w_1, \dots, w_n \in G$ by
$$w_1 := (0, \dots, 0,\; 1), \qquad w_i := (e_{i-1},\; i) \quad (2 \le i \le n),$$
where $e_1, \dots, e_{n-1}$ denote the standard unit generators of $\mathbb{Z}_d^{n-1}$. Then every level set of $S(x) = \sum_{i=1}^n x_i w_i \in G$ is a single-deletion code on $\Sigma_q^n$.

**Proof.** For $n = 1$, $G = \mathbb{Z}_{2d}$ with $w_1 = (1)$; since $2d = 2\lceil q/2 \rceil \ge q$, $S((x_1)) = x_1 \bmod 2d$ is injective on $\Sigma_q^1$. Assume $n \ge 2$. Given $x = (x_1, \dots, x_n) \in \Sigma_q^n$, write its syndrome as
$$S(x) = (s_2, \dots, s_n,\; s_{\mathrm{VT}}) \in \mathbb{Z}_d^{n-1} \times \mathbb{Z}_{d(n+1)}, \quad \text{where } s_i = x_i \bmod d \;(2 \le i \le n),\;\; s_{\mathrm{VT}} = \left(\sum_{i=1}^n i x_i\right) \bmod d(n+1),$$
and suppose a single deletion produces $y = (y_1, \dots, y_{n-1}) \in D_1(x)$. We uniquely reconstruct $x$ from $(y, S(x))$ in two stages:

1. *Exact recovery of all remainders modulo $d$ from $S(x)$ alone:* Write each $x_i = d b_i + r_i$ with $r_i := x_i \bmod d \in \{0, \dots, d-1\}$ and $b_i := \lfloor x_i / d \rfloor$. Since $0 \le x_i \le q - 1 \le 2d - 1$, every quotient satisfies $b_i \in \{0, 1\}$. For $2 \le i \le n$, $r_i = s_i$ is read directly from $S(x)$. Reducing $s_{\mathrm{VT}}$ modulo $d$ (well-defined since $d \mid d(n+1)$) yields
   $$s_{\mathrm{VT}} \equiv \sum_{i=1}^n i x_i \equiv r_1 + \sum_{i=2}^n i s_i \pmod d \implies r_1 = \left(s_{\mathrm{VT}} - \sum_{i=2}^n i s_i\right) \bmod d \in \{0, \dots, d-1\}.$$
   Hence $r = (r_1, \dots, r_n)$ is uniquely determined by $S(x)$.

2. *Binary VT decoding of the quotient vector $b \in \{0,1\}^n$:* Since $y$ is obtained by deleting some index $j^*$ from $x$, the binary $(n-1)$-word $\beta := (\lfloor y_1/d \rfloor, \dots, \lfloor y_{n-1}/d \rfloor) \in \{0, 1\}^{n-1}$ is obtained by deleting the same index $j^*$ from $b = (b_1, \dots, b_n)$, i.e., $\beta \in D_1(b)$. Substituting $x_i = d b_i + r_i$ into $s_{\mathrm{VT}}$ gives
   $$d \sum_{i=1}^n i b_i \equiv s_{\mathrm{VT}} - \sum_{i=1}^n i r_i \pmod{d(n+1)}.$$
   By Stage 1, the integer $\Delta := \bigl(s_{\mathrm{VT}} - \sum_{i=1}^n i r_i\bigr) \bmod d(n+1) \in \{0, \dots, d(n+1)-1\}$ is divisible by $d$, so $\Delta / d \in \{0, \dots, n\}$ equals $\sum_{i=1}^n i b_i \bmod (n+1)$. By Levenshtein's binary Varshamov–Tenengolts theorem (Levenshtein 1966), the binary word $b \in \{0,1\}^n$ is uniquely determined by $\beta \in D_1(b)$ and $\sum_{i=1}^n i b_i \bmod (n+1)$. Combining $b$ and $r$ uniquely recovers $x_i = d b_i + r_i$ for all $1 \le i \le n$. $\blacksquare$

---

#### Corollary 1 (Exact Minimum Abelian Orders & Exponential Barrier — `PROVED`)
Let $|G|_{\min}(q, n)$ and $M_{\min}(q, n)$ denote the minimum order of a finite abelian group $G$ and of a cyclic group $\mathbb{Z}_M$, respectively, admitting a single-deletion position-linear syndrome on $\Sigma_q^n$.
1. **All even alphabets $q = 2k \ge 2$:** $|G|_{\min}(2k, n) = (n+1) k^n$ for all $n \ge 1$. In particular, $|G|_{\min}(2, n) = n + 1$ and $|G|_{\min}(4, n) = (n+1) 2^n$.
2. **Ternary alphabet $q = 3$:** $|G|_{\min}(3, n) = M_{\min}(3, n) = 2^{n+1} - 1$ for all $n \ge 1$, achieved over cyclic $\mathbb{Z}_{2^{n+1}-1}$ by $w_i = 2^i - 1$ ($1 \le i \le n$).
3. **General $q \ge 3$ asymptotic base:** For every fixed $q \ge 3$ and every $n \ge 1$,
   $$\left(\frac{q+1}{2}\right)^{n+1} - \left(\frac{q-1}{2}\right)^{n+1} \le |G|_{\min}(q, n) \le (n+1)\left\lceil \frac{q}{2} \right\rceil^n \quad (q \text{ odd}),$$
   so $\lim_{n \to \infty} |G|_{\min}(q, n)^{1/n} = \lceil q/2 \rceil \ge 2$. Consequently, any single position-linear congruence over any abelian group creates exponentially many syndrome classes $\Omega(\lceil q/2 \rceil^n) \gg qn$ for every $q \ge 3$.

**Proof.** Part (1) follows immediately by combining Lemma 2(2), Theorem 1 ($|G|_{\min}(2k,n) \ge (n+1)k^n$), and Theorem 2 ($d = k \implies |G| = (n+1)k^n$). For Part (2), Lemma 2(1) and Theorem 1 give $|G|_{\min}(3,n) \ge 2^{n+1} - 1$. Conversely, set $G = \mathbb{Z}_{2^{n+1}-1}$ and $w_i = 2^i - 1 \in \mathbb{Z}$ ($w_{t+1} - w_t = 2^t$). Let $x \neq x' \in \Sigma_3^n$ share a deletion $y$ via Lemma 1 ($1 \le j \le m \le n$), and consider the integer difference
$$\Delta := \sum_{i=1}^n x_i(2^i - 1) - \sum_{i=1}^n x'_i(2^i - 1) = a(2^j - 1) - b(2^m - 1) + \sum_{t=j}^{m-1} y_t 2^t.$$
Since $a, b, y_t \in \{0, 1, 2\}$, we have $\Delta \le 2(2^j - 1) + \sum_{t=j}^{m-1} 2 \cdot 2^t = 2^{m+1} - 2 \le 2^{n+1} - 2$ and $\Delta \ge -2(2^m - 1) \ge -(2^{n+1} - 2)$, so $|\Delta| < 2^{n+1} - 1$. It remains to show $\Delta \neq 0$. Suppose $\Delta = 0$. If $j = m$, $(a - b)(2^j - 1) = 0 \implies a = b$, contradicting $x \neq x'$. Assume $j < m$; reducing $\Delta = 0$ modulo $2^j$ gives $b - a \equiv 0 \pmod{2^j}$ with $|b - a| \le 2$. If $b \neq a$, then $j = 1$ and $\{a, b\} = \{0, 2\}$: for $(a, b) = (2, 0)$, $\Delta = 2 + \sum_{t=1}^{m-1} y_t 2^t \ge 2$; for $(a, b) = (0, 2)$, $\Delta \le -2(2^m - 1) + 2(2^m - 2) = -2$, both impossible. Hence $b = a$, so $\sum_{t=j}^{m-1} (y_t - a) 2^t = 0$. For $a \in \{0, 2\}$, all summands $(y_t - a)2^t$ share the same sign, forcing $y_t = a$ for all $t$; for $a = 1$, $y_t - 1 \in \{-1, 0, 1\}$, and if some $y_t \neq 1$, choosing the largest $s$ with $y_s \neq 1$ yields $\bigl|\sum_{t=j}^s (y_t - 1)2^t\bigr| \ge 2^s - \sum_{t=j}^{s-1} 2^t = 2^j > 0$, impossible. Thus $a = y_j = \dots = y_{m-1} = b$, contradicting $x \neq x'$ by Lemma 1(3). Hence $0 < |\Delta| < 2^{n+1} - 1$, proving $S(x) \not\equiv S(x') \pmod{2^{n+1}-1}$. Part (3) follows from Lemma 2(1), Theorem 1, and Theorem 2 since $(k+1)^{n+1} - k^{n+1} = \Theta((k+1)^n) = \Theta(\lceil q/2 \rceil^n)$ for $q = 2k+1$. $\blacksquare$

---

### 1.4 Exhaustive Minimum Modulus Tables ($t=1$ and $t=2$)

All values in Table 1 and Table 2 are loaded directly from `result_qary_theory.json` and re-verified by `verify_qary_theory.py` (with `(3,6)` and `(4,5)` cyclic exhaustions certified in C99 by `solve_m45_cyclic.c`).

#### Table 1: Exact Single-Deletion ($t=1$) Linear Syndrome Thresholds over Cyclic $\mathbb{Z}_M$ vs. Arbitrary Finite Abelian Groups $G$

| $q$ | $n$ | $|T_n^{(q)}|$ (Thm. 1 LB) | $|G|_{\min}(q,n)$ (Abelian) | Optimal Abelian Group $G$ | Cyclic $M_{\min}(q,n)$ | Cyclic Witness $w \in \mathbb{Z}_M^n$ | Quotient-VT UB (Thm. 2) | Le–Nguyen / Helberg $M_{\mathrm{LN}}$ | Tenengolts $qn$ | Status ($|G|_{\min}$ / $M_{\min}$) |
|---:|---:|---:|---:|:---|---:|:---|---:|---:|---:|:---|
| 2 | 2 | 3 | **3** | $\mathbb{Z}_3$ | **3** | `[1, 2]` | 3 | 3 | 4 | `PROVED` / `PROVED` |
| 2 | 3 | 4 | **4** | $\mathbb{Z}_4$ | **4** | `[1, 2, 3]` | 4 | 4 | 6 | `PROVED` / `PROVED` |
| 2 | 4 | 5 | **5** | $\mathbb{Z}_5$ | **5** | `[1, 2, 3, 4]` | 5 | 5 | 8 | `PROVED` / `PROVED` |
| 2 | 5 | 6 | **6** | $\mathbb{Z}_6$ | **6** | `[1, 2, 3, 4, 5]` | 6 | 6 | 10 | `PROVED` / `PROVED` |
| 2 | 6 | 7 | **7** | $\mathbb{Z}_7$ | **7** | `[1, 2, 3, 4, 5, 6]` | 7 | 7 | 12 | `PROVED` / `PROVED` |
| 3 | 2 | 7 | **7** | $\mathbb{Z}_7$ | **7** | `[1, 3]` | 12 | 7 | 6 | `PROVED` / `PROVED` |
| 3 | 3 | 15 | **15** | $\mathbb{Z}_{15}$ | **15** | `[1, 3, 7]` | 32 | 15 | 9 | `PROVED` / `PROVED` |
| 3 | 4 | 31 | **31** | $\mathbb{Z}_{31}$ | **31** | `[1, 3, 7, 15]` | 80 | 31 | 12 | `PROVED` / `PROVED` |
| 3 | 5 | 63 | **63** | $\mathbb{Z}_{63}$ | **63** | `[1, 3, 7, 15, 31]` | 192 | 63 | 15 | `PROVED` / `PROVED` |
| 3 | 6 | 127 | **127** | $\mathbb{Z}_{127}$ | **127** | `[1, 3, 7, 15, 31, 63]` | 448 | 127 | 18 | `PROVED` / `PROVED` |
| 4 | 2 | 12 | **12** | $\mathbb{Z}_2 \times \mathbb{Z}_6$ | **13** | `[1, 4]` | 12 | 13 | 8 | `PROVED` / `CERTIFIED` |
| 4 | 3 | 32 | **32** | $\mathbb{Z}_2^2 \times \mathbb{Z}_8$ | **36** | `[1, 20, 6]` | 32 | 40 | 12 | `PROVED` / `CERTIFIED` |
| 4 | 4 | 80 | **80** | $\mathbb{Z}_2^3 \times \mathbb{Z}_{10}$ | **100** | `[1, 19, 11, 53]` | 80 | 121 | 16 | `PROVED` / `CERTIFIED` |
| 4 | 5 | 192 | **192** | $\mathbb{Z}_2^4 \times \mathbb{Z}_{12}$ | **258** | `[1, 37, 78, 8, 88]` | 192 | 364 | 20 | `PROVED` / `CERTIFIED` |
| 5 | 2 | 19 | **19** | $\mathbb{Z}_{19}$ | **19** | `[1, 8]` | 27 | 21 | 10 | `VERIFIED(5,2)` / `CERTIFIED` |
| 5 | 3 | 65 | **65** | $\mathbb{Z}_{65}$ | **65** | `[1, 35, 14]` | 108 | 85 | 15 | `VERIFIED(5,3)` / `CERTIFIED` |
| 6 | 2 | 27 | **27** | $\mathbb{Z}_3 \times \mathbb{Z}_9$ | **30** | `[1, 9]` | 27 | 31 | 12 | `PROVED` / `CERTIFIED` |
| 6 | 3 | 108 | **108** | $\mathbb{Z}_3^2 \times \mathbb{Z}_{12}$ | **114** | `[2, 42, 9]` | 108 | 156 | 18 | `PROVED` / `CERTIFIED` |

**Key structural takeaways from Table 1:**
1. **Non-cyclic torsion strictly beats cyclic moduli for even $q \ge 4$:** At DNA alphabet size $q = 4$, $|G|_{\min}(4,n) = (n+1)2^n = 12, 32, 80, 192$ is strictly smaller than cyclic $M_{\min}(4,n) = 13, 36, 100, 258$, which in turn is strictly smaller than Le & Nguyen's super-increasing Helberg modulus $\frac{3^{n+1}-1}{2} = 13, 40, 121, 364$. Moreover, exhaustive group enumeration verifies that at `(4,2), (4,3), (4,4), (6,2)`, $G \cong \mathbb{Z}_{q/2}^{n-1} \times \mathbb{Z}_{(q/2)(n+1)}$ is the **unique** abelian group up to isomorphism achieving $|G|_{\min}(q,n)$ (`VERIFIED((4,2..4),(6,2))`; general uniqueness and odd-$q$ tightness $|G|_{\min}(2k+1,n) = (k+1)^{n+1} - k^{n+1}$, verified at `(5,2)=19, (5,3)=65`, are natural `CONJECTURE`s).
2. **Comparison with $t = 2$ (two-deletion) linear syndromes (Table 2):** For $t = 2$, even binary ($q=2$) already jumps from linear $M_{\min}^{(t=1)}(2,n) = n+1$ to exponential $M_{\min}^{(t=2)}(2,n)$, while both `(2,5)` (`20 < 21`, reproducing Abdel-Ghaffar et al. 2012) and `(3,4)` (`67 < 69`) strictly improve upon Helberg / Le–Nguyen $s = 2$ moduli.

#### Table 2: Exact Two-Deletion ($t=2$) Minimum Linear Syndrome Moduli (`CERTIFIED`)

| $q$ | $n$ | $t$ | $|G|_{\min}^{(t=2)}(q,n)$ | $M_{\min}^{(t=2)}(q,n)$ | Cyclic Witness $w \in \mathbb{Z}_M^n$ | Helberg / Le–Nguyen $s=2$ Modulus | Status |
|---:|---:|---:|---:|---:|:---|---:|:---|
| 2 | 3 | 2 | **7** | **7** | `[1, 2, 4]` | 7 | `CERTIFIED` |
| 2 | 4 | 2 | **12** | **12** | `[1, 2, 4, 7]` | 12 | `CERTIFIED` |
| 2 | 5 | 2 | **20** | **20** | `[1, 2, 4, 7, 12]` | 21 | `CERTIFIED` |
| 3 | 3 | 2 | **25** | **25** | `[1, 3, 9]` | 25 | `CERTIFIED` |
| 3 | 4 | 2 | **67** | **67** | `[1, 3, 38, 46]` | 69 | `CERTIFIED` |

---

### 1.5 Step-Comparison Barrier Theorem and Abelian Analysis of Family $F_1$

#### Theorem 3 (Step-Comparison Barrier Theorem — `PROVED`)
Let $q \ge 3$ and $n \ge 2$, let $\mathcal{A}$ be a finite set of cardinality $K = |\mathcal{A}|$, let $G$ be a finite abelian group of order $M = |G|$, let $g_0 : \Sigma_q^n \to \mathcal{A}$ be a map, let $w = (w_1, \dots, w_{n-1}) \in G^{n-1}$, and for $\star \in \{\ge, <, \le, >, \neq, =\}$, adopt Tenengolts's step convention $\sigma_\star(x_i, x_{i+1}) := \mathbf{1}[x_{i+1} \star x_i] \in \{0, 1\}$ and define
$$S(x) := \left(g_0(x),\; S_2(x)\right) \in \mathcal{A} \times G, \qquad S_2(x) := \sum_{i=1}^{n-1} \sigma_\star(x_i, x_{i+1}) w_i.$$
Suppose every level set of $S$ is a single-deletion code on $\Sigma_q^n$. Then:
1. **Pure step congruence ($K = 1$):** For all six comparison relations $\star \in \{\ge, <, \le, >, \neq, =\}$, **no** finite abelian group $G$ and weight tuple $w \in G^{n-1}$ works.
2. **Monotone step predicates $\star \in \{\ge, <, \le, >\}$:**
   - For **arbitrary** (even completely unconstrained!) $g_0 : \Sigma_q^n \to \mathcal{A}$, one necessarily has $K = |\mathcal{A}| \ge q$.
   - Whenever $g_0$ is coordinate-permutation-invariant (symmetric in $(x_1, \dots, x_n)$, which includes all symbol-sum/histogram maps $g_0(x) = \sum_{i=1}^n \psi(x_i)$), one also necessarily has $M = |G| \ge n$, and hence **product codomain cardinality $|\mathcal{A} \times G| = |\mathcal{A}| \cdot |G| = K M \ge qn$**.
3. **Equality/inequality step predicates $\star \in \{\neq, =\}$:** Whenever $g_0$ is coordinate-permutation-invariant, **no** finite $(\mathcal{A}, G)$ and weight tuple $w \in G^{n-1}$ works.

*(Remarks on sharpness in Part 2b:* (i) *Coordinate symmetry is necessary: if $g_0$ is unconstrained, one may set $M = 1$, $K = \chi(G_q(n)) < qn$, and let $g_0$ be an optimal proper coloring of $G_q(n)$.* (ii) *Bounding the product codomain $|\mathcal{A} \times G| \ge qn$ rather than the nonempty image size $|\mathrm{Im}(S)|$ is necessary at $n = 2$ for even $q \ge 4$: at $(q,n) = (4,2)$, setting $\mathcal{A} = \mathbb{Z}_2^2$, $G = \mathbb{Z}_2$, coordinate-symmetric $g_0(x_1, x_2) = x_1 \oplus x_2 \in \mathbb{Z}_2^2$ (bitwise XOR), and $S_2(x_1, x_2) = \mathbf{1}[x_2 \ge x_1] \in \mathbb{Z}_2$ yields valid single-deletion codes with $|\mathcal{A} \times G| = 4 \cdot 2 = 8 = qn$, yet $|\mathrm{Im}(S)| = 7 = \chi(G_4(2))$ because fiber $((0,0), 0)$ is empty — as $x_1 \oplus x_2 = (0,0) \implies x_1 = x_2 \implies \mathbf{1}[x_2 \ge x_1] = 1$.)*

**Proof.**
1. Suppose $K = 1$, so $g_0$ is constant. Consider $u = 0^{n-1} 1$ and $v = 0^{n-1} 2$ ($1 \neq 2 \in \Sigma_q$ since $q \ge 3$), which share $0^{n-1} \in D_1(u) \cap D_1(v)$. For $\star \in \{\ge, <, \neq, =\}$, $(\sigma_\star(u_i, u_{i+1}))_{i=1}^{n-1} = (\sigma_\star(v_i, v_{i+1}))_{i=1}^{n-1}$ (since $1 > 0$ and $2 > 0$ both satisfy $\ge 0$ and $\neq 0$). For $\star \in \{\le, >\}$, take $u' = (q-1)^{n-1} 0$ and $v' = (q-1)^{n-1} 1$ sharing $(q-1)^{n-1}$; since $0 < q-1$ and $1 < q-1$ (as $q \ge 3$), both have identical step vectors. Thus $S(u) = S(v)$ (resp. $S(u') = S(v')$) for all $w \in G^{n-1}$, a contradiction.
2. For $\star \in \{\ge, <\}$, consider the $q$-word set $W_{\text{end}} := \{ 0^{n-1} c : c \in \Sigma_q \}$. Every pair in $W_{\text{end}}$ shares the deletion $0^{n-1}$, and since $c \ge 0$ for every $c \in \Sigma_q$, every $x \in W_{\text{end}}$ has $\mathbf{1}[x_{i+1} \ge x_i] = 1$ (and $\mathbf{1}[x_{i+1} < x_i] = 0$) for all $1 \le i \le n-1$. Hence $S_2$ is constant on $W_{\text{end}}$, forcing $g_0$ to take $q$ distinct values on $W_{\text{end}}$, so $K \ge q$ (for $\star \in \{\le, >\}$, use $W_{\text{end}}^{\max} := \{(q-1)^{n-1} c : c \in \Sigma_q\}$, on which $c \le q-1$ for all $c \in \Sigma_q$). Next, assume $g_0$ is symmetric in $(x_1, \dots, x_n)$ and consider the $n$-word single-symbol family $P_n := \{ 0^{p-1} 1 0^{n-p} : 1 \le p \le n \}$. All $n$ words in $P_n$ are coordinate permutations of $(1, 0^{n-1})$, so $g_0$ is constant on $P_n$; moreover, all $n$ words share the deletion $0^{n-1} \in D_1(0^{p-1} 1 0^{n-p})$. Hence $S_2$ must take $n$ distinct values on $P_n$, forcing $M = |G| \ge n$ and $|\mathcal{A} \times G| = K M \ge qn$.
3. Suppose $g_0$ is symmetric and $\star \in \{\neq, =\}$. Take $x = 1 2 0^{n-2}$ and $x' = 2 1 0^{n-2}$ ($q \ge 3, n \ge 2$). Clearly $x \neq x'$, $2 0^{n-2} \in D_1(x) \cap D_1(x')$ (delete index $1$ of $x$ and index $2$ of $x'$), and $x'$ is a transposition of $x$ so $g_0(x) = g_0(x')$. For $n = 2$, $\mathbf{1}[2 \neq 1] = 1 = \mathbf{1}[1 \neq 2]$; for $n \ge 3$, $(\mathbf{1}[x_{i+1} \neq x_i])_{i=1}^{n-1} = (1, 1, 0, \dots, 0) = (\mathbf{1}[x'_{i+1} \neq x'_i])_{i=1}^{n-1}$ (and complements for $=$). Hence $S(x) = S(x')$ identically for all $w \in G^{n-1}$. $\blacksquare$

---

#### Exhaustive Abelian-Group Analysis of `explore_fam_exh.py`'s Family $F_1$ (`CERTIFIED`)

In `explore_fam_exh.py`, Family $F_1$ generalizes Tenengolts and Differential-VT to an arbitrary adjacent-pair lookup table $g : \Sigma_q \times (\Sigma_q \cup \{\$\}) \to G$ over an abelian group $G$:
$$f(x) = \sum_{i=1}^{n-1} i\,g(x_i, x_{i+1}) + n\,g(x_n, \$) \in G.$$
Because $\sum_{i=1}^{n-1} i = \binom{n}{2}$ and the boundary count is $1$ on every word $x \in \Sigma_q^n$, shifting $g(a,b)$ ($b \in \Sigma_q$) and $g(a,\$)$ by constants fixes $g(0,0) = 0_G$ and $g(0,\$) = 0_G$ with zero loss of generality ($10$ free group parameters for $q=3$, $18$ for $q=4$). Extending `qary_gap`'s cyclic $\mathbb{Z}_M$ check ($q=3, n=3..5$) to **all finite abelian groups $G$** yields Table 3:

#### Table 3: Exact Minimum Abelian Group Order $|G|_{\min}(F_1)$ for Adjacent-Pair Family $F_1$ (`CERTIFIED`)

| $q$ | $n$ | $(q-1)n + 1$ | $qn$ | Exact $|G|_{\min}(F_1)$ | Achieving Abelian Group $G$ | Status |
|---:|---:|---:|---:|---:|:---|:---|
| 3 | 2 | 5 | 6 | **6** | $\mathbb{Z}_2 \times \mathbb{Z}_3 \cong \mathbb{Z}_6$ | `CERTIFIED` |
| 3 | 3 | 7 | 9 | **9** | $\mathbb{Z}_9$ (and $\mathbb{Z}_3^2$) | `CERTIFIED` |
| 3 | 4 | 9 | 12 | **12** | $\mathbb{Z}_3 \times \mathbb{Z}_4 \cong \mathbb{Z}_{12}$ | `CERTIFIED` |
| 3 | 5 | 11 | 15 | **15** | $\mathbb{Z}_3 \times \mathbb{Z}_5 \cong \mathbb{Z}_{15}$ | `CERTIFIED` |
| 3 | 6 | 13 | 18 | **18** | $\mathbb{Z}_2 \times \mathbb{Z}_9 \cong \mathbb{Z}_{18}$ (and $\mathbb{Z}_3 \times \mathbb{Z}_6$) | `CERTIFIED` |
| **4** | **2** | **7** | **8** | **7** | $\mathbb{Z}_7$ (`< qn = 8`!) | `CERTIFIED` |
| 4 | 3 | 10 | 12 | **12** | $\mathbb{Z}_3 \times \mathbb{Z}_4 \cong \mathbb{Z}_{12}$ | `CERTIFIED` |

**Why $(q,n) = (4,2)$ beats $qn = 8$ while all $n \ge 3$ cases hit $qn$:** At $n = 2$, $f(x_1, x_2) = g(x_1, x_2) + 2 g(x_2, \$)$ assigns an independent group element $g(x_1, x_2)$ to *every* word $(x_1, x_2) \in \Sigma_q^2$, so $|G|_{\min}(F_1, q, 2) = \chi(G_q(2))$ unconditionally. By `qary_gap` Proposition C, $\chi(G_3(2)) = 6 = 3 \cdot 2$ (odd $q$), whereas $\chi(G_4(2)) = 7 = 2q - 1 < 8$ (even $q$, via 1-factorization of $K_4$)! Explicitly, `verify_qary_theory.py` verifies the $\mathbb{Z}_7$ witness $g(0,*)=0$, $g(1,0..3,\$)=(1,1,1,1,2)$, $g(2,0..3,\$)=(2,6,6,3,3)$, $g(3,0..3,\$)=(3,5,5,2,6)$, which partitions $\Sigma_4^2$ into the 7 single-deletion codes $\{\mathsf{00,12,33}\}$, $\{\mathsf{10,23}\}$, $\{\mathsf{20,31}\}$, $\{\mathsf{21,30}\}$, $\{\mathsf{01,32}\}$, $\{\mathsf{03,11,22}\}$, $\{\mathsf{02,13}\}$. For $n \ge 3$, $F_1$ reverts to $|G|_{\min}(F_1) = qn$ across all tested regimes (`(3,3..6)` and `(4,3)`).

---

## 2. Track 2: Simplicial Reduction, Chromatic Bounds on $G_3(5)$, and Tightened Small-$n$ Optima

### 2.1 Simplicial Constant-Word Lemma

For binary single-deletion codes ($q = 2$), Sloane (2002, Sec. 2) observed that $0^n$ and $1^n$ may always be included in an optimal code because their closed neighborhoods $I_1(0^{n-1})$ and $I_1(1^{n-1})$ are cliques. Lemma 3 records the general $q$-ary extension ($q \ge 2, n \ge 2$); for instance, on $G_3(6)$ ($729$ vertices), each $I_1(c^5)$ has size $(3-1)\cdot 6 + 1 = 13$, so fixing $\{0^6, 1^6, 2^6\}$ immediately removes $3 \times 13 = 39$ vertices, leaving $729 - 39 = \mathbf{690}$ vertices (and $690 - 18 = \mathbf{672}$ after iterated neighborhood dominance).

#### Lemma 3 (Simplicial Constant-Word Reduction — `PROVED`)
For every $q \ge 2$ and every $n \ge 2$:
1. Each constant word $c^n \in \Sigma_q^n$ ($c \in \Sigma_q$) has closed neighborhood $N_{G_q(n)}[c^n] = I_1(c^{n-1})$, which is a clique of size $(q-1)n + 1$ in $G_q(n)$ (so $c^n$ is a simplicial vertex of degree $(q-1)n$).
2. Whenever $n \ge 3$, the $q$ cliques $I_1(0^{n-1}), I_1(1^{n-1}), \dots, I_1((q-1)^{n-1})$ are pairwise disjoint.
3. For all $q \ge 2$ and $n \ge 2$, there exists a maximum single-deletion code containing all $q$ constant words $\{c^n : c \in \Sigma_q\}$, and
   $$A_q(n) = q + \alpha\!\left(G_q(n)\Big[\Sigma_q^n \setminus \bigcup_{c=0}^{q-1} I_1(c^{n-1})\Big]\right).$$

**Proof.** Since $D_1(c^n) = \{c^{n-1}\}$ is a singleton, $w \in N_{G_q(n)}[c^n] \iff c^{n-1} \in D_1(w) \iff w \in I_1(c^{n-1})$. Every pair $u, v \in I_1(c^{n-1})$ shares $c^{n-1} \in D_1(u) \cap D_1(v)$, so $I_1(c^{n-1})$ is a clique of size $(q-1)n + 1$. For $n \ge 3$ and $c \neq c'$, every word in $I_1(c^{n-1})$ contains at least $n - 1$ copies of $c$, whereas every word in $I_1((c')^{n-1})$ contains at least $n - 1$ copies of $c'$; since $2(n-1) > n$ for $n \ge 3$, $I_1(c^{n-1}) \cap I_1((c')^{n-1}) = \emptyset$.

For any finite graph $G$ and simplicial vertex $v$ ($N_G[v]$ a clique), any maximum independent set $I$ satisfies $|I \cap N_G[v]| \le 1$; if $I \cap N_G[v] = \emptyset$, $I \cup \{v\}$ contradicts maximality, and if $I \cap N_G[v] = \{u\}$, replacing $u$ by $v$ preserves independence and size $|I|$. Hence $\alpha(G) = 1 + \alpha(G - N_G[v])$. Applying this sequentially for $c = 0, 1, \dots, q-1$ to $G^{(c)} := G_q(n) - \bigcup_{j < c} I_1(j^{n-1})$ — noting that for $n \ge 2$, $c^n \notin I_1(j^{n-1})$ for $j \neq c$, and $N_{G^{(c)}}[c^n] = I_1(c^{n-1}) \cap V(G^{(c)})$ remains a clique as a subset of $I_1(c^{n-1})$ — yields Part (3). $\blacksquare$

---

### 2.2 Chromatic and Fractional Chromatic Structure of $G_3(5)$

Previously (`slcodes.tex` line 2216; `qary_gap/REPORT.md`), $\chi(G_3(5))$ ($243$ vertices, $4{,}029$ edges, $\omega(G_3(5)) = 11$, $\alpha(G_3(5)) = 24$) stood at $12 \le \chi(G_3(5)) \le 15$. We investigated $G_3(5)$ via streaming Bron–Kerbosch enumeration (`solve_chi35.c`), exact DSATUR with 4-run clique pre-coloring, $H$-symmetry-reduced Tomita weighted-MIS column generation (`sym_mwis_g35.c`), 1-UIP CDCL equivariant coloring (`search_sym12.c`), and 12-core destructive reduction (`find_critical13_core.c`):

1. **Why naive MIS set-cover fails (`CERTIFIED`):** Streaming Bron–Kerbosch (`solve_chi35.c`) certified in `15.07 s` that $G_3(5)$ possesses **strictly more than $343{,}932{,}928$ maximal independent sets**, ruling out full in-memory MIS table enumeration.
2. **Certified Tightening $\chi(G_3(5)) \le 13$ (`CERTIFIED`):** Pre-coloring the 11-clique $I_1(\mathsf{0000})$ in exact bitset DSATUR (`solve_chi35.c`) discovered a proper **13-coloring** of $G_3(5)$ in `1.884 s` (`2,155,088` nodes), slashing the upper bound $15 \to 13$ and narrowing the interval to
   $$12 \le \chi(G_3(5)) \le 13 \qquad (\texttt{CERTIFIED}).$$
   The explicit 243-entry coloring (saved in `result_qary_theory.json["track2_exact_computation"]["chromatic_G3_5"]["coloring_13_lex_order"]`) has color class sizes `[19, 20, 19, 21, 18, 18, 19, 18, 21, 19, 20, 16, 15]` and zero monochromatic edges among all $4{,}029$ edges of $G_3(5)$.
3. **Closed-Form & Exact Rational Fractional Chromatic Sandwich $11 < \chi_f(G_3(5)) < 12$ (`CERTIFIED`):**
   - **Closed-form lower bound $\chi_f(G_3(5)) \ge \frac{892}{81} = 11 + \frac{1}{81} > 11$ (independent proof of $\chi(G_3(5)) \ge 12$):** Assign vertex weights
     $$w(v) := 3|D_1(v)| + \mathbf{1}_{v \in \{\mathsf{00000}, \mathsf{11111}, \mathsf{22222}\}}, \qquad \sum_{v \in \Sigma_3^5} w(v) = 3 \cdot 891 + 3 = 2676.$$
     For any independent set $I$ containing $k \in \{0, 1, 2, 3\}$ constant words: if $k = 0$, disjointness of $D_1(v)$ gives $\sum_{v \in I} |D_1(v)| \le |\Sigma_3^4| = 81$, so $w(I) \le 243$; if $k \ge 1$ (WLOG $\mathsf{00000} \in I$ by $S_3$ symmetry), Algorithm X exact-cover in `verify_qary_theory.py` certifies in `< 5 ms` that no independent set containing $\mathsf{00000}$ covers all $81$ words of $\Sigma_3^4$, so $\sum_{v \in I} |D_1(v)| \le 80$ and $w(I) \le 3 \cdot 80 + 3 = 243$. Thus $\alpha_w(G_3(5)) = 243$, certifying
     $$\chi_f(G_3(5)) \ge \frac{2676}{243} = \frac{892}{81} \approx 11.012346 > 11 = \omega(G_3(5)) \implies \chi(G_3(5)) \ge \lceil \chi_f(G_3(5)) \rceil = 12.$$
     Iterated column generation with `sym_mwis_g35.c` further strengthens the lower bound to **$\chi_f(G_3(5)) \ge \frac{11835}{1069} \approx 11.071094$** (`49,486,790` $H$-reduced C99 nodes, and independently certified without symmetry reduction in `64,445,089` C99 nodes on the full $243$-vertex graph by the referee). Unlike binary deletion graphs where $\chi = \chi_f = \omega = n+1$ (Cullina, Kulkarni & Kiyavash 2012), $G_3(5)$ exhibits strict fractional separation $\chi_f(G_3(5)) > \omega(G_3(5))$.
   - **Exact rational upper bound $\chi_f(G_3(5)) \le \frac{432708685}{36670849} \approx 11.799800 < 12$:** Saved as $24$ explicit independent-set orbits with exact positive rational weights in `result_qary_theory.json` (and improved numerically to $\le 11.665241$ at iteration 158 of `sym_mwis_g35.c`). Because $\chi_f(G_3(5)) < 12$, **no fractional coloring LP, Lovász $\vartheta$, or Schrijver $\vartheta'$ relaxation can ever refute $k = 12$**.
4. **Anatomy of the remaining $k = 12$ vs. $13$ question:**
   - 12-core peeling of $G_3(5)$ immediately removes the three constant words $\mathsf{00000, 11111, 22222}$ (degree $10 < 12$), leaving a $240$-vertex 12-core.
   - Destructive vertex-deletion reduction (`find_critical13_core.c`) shows that induced subgraphs $\{x : |D_1(x)| \ge 4\}$ ($144$ vertices in 12-core) are 12-colorable, and any 13-vertex-critical induced subgraph of $G_3(5)$ (if $\chi = 13$) has **at least $\sim 196$ vertices**.
   - Exact 1-UIP CDCL (`search_sym12.c`) proves that **no $\mathbb{Z}_3 \times \langle\mathrm{rev}\rangle$-equivariant** (`0.013 s`) and **no Klein-4 $\langle (1\,2), \mathrm{rev}\rangle$-equivariant** (`0.038 s`) 12-coloring of $G_3(5)$ exists (`CERTIFIED`), while unconstrained `TabuCol(12)` reached minimum $4$ monochromatic edges across $3.2 \times 10^7$ moves without finding a 12-coloring. Thus $\chi(G_3(5)) \in \{12, 13\}$ remains open by a single color.

---

### 2.3 Tightened Small-$n$ $q$-ary Optima, Double-Certified $A_3(6) \le 61$, and Full-Clique Orbit LPs

Combining Lemma 3 (fixing the $q$ simplicial constant words) with iterated neighborhood dominance ($N'[v] \subseteq N'[u] \implies$ delete $u$, removing $18, 24, 24, 36$ additional vertices on `(3,6), (4,5), (3,7), (4,6)`) and a fast C99 bitset `(1,2)`-swap + plateau tabu solver (`solve_tabu_and_exact.c`) **strictly improved every open small-$n$ lower bound** from `qary_gap/REPORT.md`.

For upper bounds, augmenting Fazeli–Vardy–Yaakobi's insertion-ball orbit LP ($\nu^*$ from `qary_gap/result_qary_gap_slow.json`) with **all maximal cliques** of $G_q(n)$ (solved in exact `Fraction` arithmetic via `int_simplex`) tightened every fractional bound — eliminating the `12 -> 11` insertion-LP integrality gap on `(3,4)` (`45/4 = 11.25`) and the `25 -> 24` gap on `(4,4)` (`24`) with zero branch-and-bound. Finally, **two independent exact integer C99 branch-and-bound solvers** (plus an independent standalone C99 solver `referee_a36.c` in `referee/qary_theory/`, triple-certifying the bound) certified the exact upper bound tightening **$A_3(6) \le 61$**:
- **Solver 1 (`solve_exact_packing_c99.c`):** 243-point insertion-ball LP dual weights ($L = 3444, \sum W_y = 216576$, ratio $62.885017$) + mandatory-point unit propagation ($W_y > \text{slack} \text{ and } \deg(y)=1$) + simplicial constant words (`690` remaining vertices) + $66$ verified $S_3 \times \langle\mathrm{rev}\rangle$ orbits $\implies$ **Target 62 refuted in `15.701 s` (`26,368,531` nodes)**.
- **Solver 2 (`solve_exact_clique_bnb.c`):** 315-clique full-Clique-LP dual weights ($L = 23324, \sum W_K = 1459656$, ratio $364914/5831 \approx 62.581718$) + mandatory-clique unit propagation + exact graph-neighborhood bitset pruning $\implies$ **Target 62 refuted in `5.377 s` (`4,794,070` nodes)**.

#### Table 4: Summary of Small-$n$ $q$-ary Single-Deletion Bounds and Exact Certificates

| $q$ | $n$ | $\max T_{a,b}$ (Nozaki) | Insertion Orbit-LP $\nu^*$ (`qary_gap`) | Full-Clique Orbit-LP $\nu_{\mathrm{clq}}^*$ | Previous `[LB, UB]` | **New `[LB, UB]`** | LB Status | UB Status |
|---:|---:|---:|:---|:---|:---:|:---:|:---|:---|
| 3 | 4 | 8 | $12 = 12.0000$ | **$45/4 = 11.2500$** | `[11, 11]` | **`[11, 11]`** | `CERTIFIED` | `CERTIFIED` (0 BnB; closes `12->11` LP gap) |
| 4 | 4 | 20 | $25 = 25.0000$ | **$24 = 24.0000$** | `[24, 24]` | **`[24, 24]`** | `CERTIFIED` | `CERTIFIED` (0 BnB; closes `25->24` LP gap) |
| 3 | 5 | 17 | $174/7 \approx 24.8571$ | $174/7 \approx 24.8571$ | `[24, 24]` | **`[24, 24]`** | `CERTIFIED` | `CERTIFIED` (0 BnB) |
| **3** | **6** | **46** | $18048/287 \approx 62.8850$ | **$364914/5831 \approx 62.5817$** | `[56, 62]` | **`[57, 61]`** | `BEST-FOUND` (`+1`) | `CERTIFIED` (`-1`, triple-certified) |
| **4** | **5** | 52 | $2852/41 \approx 69.5610$ | **$3400/49 \approx 69.3878$** | `[64, 69]` | **`[65, 69]`** | `BEST-FOUND` (`+1`) | `CERTIFIED` |
| **3** | **7** | **105** | $15029450980671/97849382272 \approx 153.5978$ | — | `[132, 153]` | **`[134, 153]`** | `BEST-FOUND` (`+2`) | `CERTIFIED` ($\lfloor\nu^*\rfloor = 153$) |
| **4** | **6** | 178 | $597394/2575 \approx 231.9977$ | — | `[202, 231]` | **`[204, 231]`** | `BEST-FOUND` (`+2`) | `CERTIFIED` ($\lfloor\nu^*\rfloor = 231$) |

All seven codebooks (`11, 24, 24, 57, 65, 134, 204`) are stored explicitly in `result_qary_theory.json["track2_exact_computation"]["codebooks"]` and pass all four independent checks in `verify_qary_theory.py`: (A) disjoint $D_1$ balls, (B) pairwise non-adjacency in $G_q(n)$, (C) dynamic-programming $\mathrm{LCS}(u,v) \le n-2$, and (D) 1-maximality on $\Sigma_q^n$ plus membership of all $q$ simplicial constant words $c^n$.

---

## 3. Reproducibility & Deliverables Manifest

All files reside strictly inside `/home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-03/qary_theory/`:

- `verify_qary_theory.py` — Pure Python 3.12 stdlib verification suite (`if __name__ == "__main__":`, import-safe in `20.6 ms` with zero output; full verification `ALL_OK = true` in `0.72 s`).
- `result_qary_theory.json` — Complete machine-readable checkpoint containing all $t=1$ and $t=2$ modulus tables and witness weights, $F_1$ abelian group thresholds and $\mathbb{Z}_7$ witness, the 243-entry 13-coloring of $G_3(5)$, exact rational fractional chromatic certificates (`892/81`, `11835/1069`, and `432708685/36670849`), all 7 verified codebooks (`57`, `65`, `134`, `204`, plus exact `11, 24, 24`), and all 5 exact rational Clique-LP dual certificates.
- `solve_m45_cyclic.c` — C99 bitmask + hoisted last-coordinate modulus solver certifying $M_{\min}(3,6)=127$ and $M_{\min}(4,5)=258$.
- `solve_chi35.c`, `sym_mwis_g35.c`, `search_sym12.c`, `find_critical13_core.c` — C99 solvers for the 13-coloring, streaming MIS lower bound, $\chi_f(G_3(5))$ Tomita MWIS pricing, equivariant 12-coloring UNSAT proofs, and 12-core analysis on $G_3(5)$.
- `solve_tabu_and_exact.c`, `solve_exact_packing_c99.c`, `solve_exact_clique_bnb.c` — C99 `(1,2)`-swap + plateau tabu MIS codebook solver and the two independent exact integer LP-weighted branch-and-bound solvers double-certifying $A_3(6) \le 61$.

### References
- K. A. S. Abdel-Ghaffar and H. C. Ferreira, "Systematic encoding of the Varshamov–Tenengolts codes and the Constantin–Rao codes," *IEEE Trans. Inf. Theory*, vol. 44, no. 1, pp. 340–345, Jan. 1998.
- K. A. S. Abdel-Ghaffar, F. Palunčić, H. C. Ferreira, and W. A. Clarke, "On Helberg's generalization of the Levenshtein code for multiple deletion/insertion error correction," *IEEE Trans. Inf. Theory*, vol. 58, no. 3, pp. 1804–1808, Mar. 2012.
- K. Bibak and O. Milenkovic, "Explicit formulas for the weight enumerators of some classes of deletion correcting codes," *IEEE Trans. Commun.*, vol. 67, no. 3, pp. 1809–1816, Mar. 2019 (DOI: `10.1109/TCOMM.2018.2886354`; conf. *Proc. IEEE ISIT 2018*, pp. 431–435).
- K. Cai, Y. M. Chee, R. Gabrys, H. M. Kiah, and T. T. Nguyen, "Correcting a single indel/edit for DNA-based data storage: linear-time encoders and order-optimality," *IEEE Trans. Inf. Theory*, vol. 67, no. 6, pp. 3438–3451, June 2021.
- S. D. Constantin and T. R. N. Rao, "On the theory of binary asymmetric error correcting codes," *Information and Control*, vol. 40, no. 1, pp. 20–36, Jan. 1979.
- D. Cullina, A. A. Kulkarni, and N. Kiyavash, "A coloring approach to constructing deletion correcting codes from constant weight subgraphs," *Proc. IEEE ISIT 2012*, pp. 513–517, 2012.
- A. Fazeli, A. Vardy, and E. Yaakobi, "Generalized sphere packing bound," *IEEE Trans. Inf. Theory*, vol. 61, no. 5, pp. 2313–2334, May 2015.
- B. D. Ginzburg, "A certain number-theoretic function which has an application in coding theory," *Problemy Kibernet.*, vol. 19, pp. 249–252, 1967.
- A. S. J. Helberg, *Coding for the Correction of Synchronization Errors*, Ph.D. thesis, Rand Afrikaans Univ., 1993; A. S. J. Helberg and H. C. Ferreira, "On multiple insertion/deletion correcting codes," *IEEE Trans. Inf. Theory*, vol. 48, no. 1, pp. 305–308, Jan. 2002.
- A. A. Kulkarni and N. Kiyavash, "Nonasymptotic upper bounds for deletion correcting codes," *IEEE Trans. Inf. Theory*, vol. 59, no. 8, pp. 5115–5130, Aug. 2013.
- T. A. Le and H. D. Nguyen, "New multiple insertion/deletion correcting codes for non-binary alphabets," *IEEE Trans. Inf. Theory*, vol. 62, no. 5, pp. 2682–2693, May 2016 (DOI: `10.1109/TIT.2016.2541139`; `arXiv:1502.02727`).
- V. I. Levenshtein, "Binary codes capable of correcting deletions, insertions, and reversals," *Soviet Phys. Dokl.*, vol. 10, no. 8, pp. 707–710, 1966.
- T. T. Nguyen, K. Cai, and P. H. Siegel, "A new version of $q$-ary Varshamov–Tenengolts codes with more efficient encoders: the differential VT codes and the differential shifted VT codes," *IEEE Trans. Inf. Theory*, vol. 70, no. 10, pp. 6989–7004, Oct. 2024.
- T. Nozaki, "Weight enumerators for number-theoretic codes and cardinalities of Tenengolts' non-binary codes," *Proc. IEEE ISIT 2020*, pp. 729–733, 2020 (DOI: `10.1109/ISIT44484.2020.9173950`); journal version in *IEEE Trans. Inf. Theory*, vol. 68, no. 11, pp. 7165–7173, Nov. 2022 (DOI: `10.1109/TIT.2022.3184776`).
- T. Sakurai, "An explicit formula for a weight enumerator of linear-congruence codes," `arXiv:1808.09365`, 2018.
- C. Schoeny, A. Wachter-Zeh, R. Gabrys, and E. Yaakobi, "Codes correcting a burst of deletions or insertions," *IEEE Trans. Inf. Theory*, vol. 63, no. 4, pp. 1971–1985, Apr. 2017.
- J. Sima, R. Gabrys, and J. Bruck, "Optimal codes for the $q$-ary deletion channel," *Proc. IEEE ISIT 2020*, pp. 740–745, 2020.
- N. J. A. Sloane, "On single-deletion-correcting codes," in *Codes and Designs* (Ohio State Univ., 2000), de Gruyter, pp. 273–291, 2002 (`arXiv:math/0207197`).
- W. Song, N. Polyanskii, K. Cai, and X. He, "Systematic codes correcting multiple-deletion and multiple-substitution errors," *IEEE Trans. Inf. Theory*, vol. 68, no. 10, pp. 6402–6416, Oct. 2022.
- R. P. Stanley and M. F. Yoder, "A study of Varshamov codes for asymmetric channels," JPL Tech. Rep. 32-1526, vol. XIV, pp. 117–123, 1972.
- G. Tenengolts, "Nonbinary codes, correcting single deletion or insertion," *IEEE Trans. Inf. Theory*, vol. 30, no. 5, pp. 766–769, Sept. 1984.
- R. R. Varshamov and G. M. Tenengolts, "Codes which correct single asymmetric errors," *Avtomat. i Telemekh.*, vol. 26, no. 2, pp. 288–292, 1965.
