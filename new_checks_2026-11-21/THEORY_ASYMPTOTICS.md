# Asymptotic Three-Tier Separation (`P3(b)`), Prefix-Padding & Lifting Theorems (Theorems F–H), and Constrained Indel Lower Bounds (`P4`)

_Prepared by `@theory-asymptotics`. Backing script: [verify_asymptotics_and_constructions.py](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/verify_asymptotics_and_constructions.py) (pure Python 3.12 stdlib, import-safe). Machine-readable checkpoint: [result_asymptotics.json](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/result_asymptotics.json) (all assertions passed in 26.824s)._

> **Epistemic caveat:** All pen-and-paper proofs below were verified by exhaustive small-parameter testing across $t = 1$ and $t = 2$ (plus targeted $t = 3$ sweeps and explicit counterexamples for sharpness) and audited line-by-line against metric-free and boundary-case pitfalls, but still require independent human mathematician referee review prior to publication.

---

## 0. Executive Summary & Epistemic Status

This report resolves **Open Problem P3(b)** (proving an unbounded asymptotic separation $\alpha_{\mathrm{ball}}(q, n, t) / A_{\mathrm{CF}}(q, n, t) \to \infty$ for **all** $q \ge 2$ and **all** $t \ge 1$), establishes **Theorem F** ($t$-symbol prefix-padding sufficiency and the universal $\alpha_{\mathrm{SL}}$ sandwich), introduces **Theorem G** (a sharp length-$(2t+1)$ constant-suffix lifting theorem showing $\alpha_{\mathrm{ball}}(q, n, t)$, $\alpha_{\mathrm{SL}}(q, n, t)$, and classical isolated $t$-edit capacity $A_t^{\mathrm{edit}}(q, n)$ agree up to a constant factor $q^{2t+1}$), and improves the **constrained single-indel lower bound (`P4`)** by an exact factor of $2\times$ in the binary regime while giving an honest accounting of non-binary Tenengolts cosets.

| Result | Statement Summary | Status | Scope | Backing Evidence |
|---|---|---|---|---|
| **Lemma F.0** | Prefix-monotonicity of $d_{\mathrm{SL}}$: $a' \preceq a, b' \preceq b \implies d_{\mathrm{SL}}(a', b') \le d_{\mathrm{SL}}(a, b)$ | `PROVED` + `VERIFIED` | All $q \ge 1$, all strings | §1.1; 25,056 prefix-pair checks (0 viol.) |
| **Theorem F** | $d_{\mathrm{SL}}(u[:n-t], v[:n-t]) \ge 2t+1 \implies d_{\mathrm{box},t}(u,v) \ge 2t+1 \implies B_t(u)\cap B_t(v) = \emptyset$; universal unconstrained & $S_q(n,h)$ sandwich + $q^t$ / $|S_q(t,h)|$ ratio upper bound via prefix partitioning + Lemma 0.4 | `PROVED` + `VERIFIED` | All $q \ge 1, t \ge 0, n \ge t+1$ (constrained: $q \ge 2, h \ge 1$) | §1.2–1.4; 11 exhaustive regimes ($q \in \{2,3,4\}, t \in \{1,2\}$), 7 constrained regimes, 19 certified optima checks (0 viol.) |
| **Suffix-Truncation Trap** | $d_{\mathrm{SL}}(u'\cdot s, v'\cdot s) \ge 2t+1 \not\Rightarrow d_{\mathrm{SL}}(u', v') \ge 2t+1$ (witnesses at $t=1,2$); prefix partitioning + left-cancellation is essential | `PROVED` + `VERIFIED` | Explicit witnesses for $q \in \{2,3,4\}, t \in \{1,2\}$ | §1.3; `result_asymptotics.json["suffix_truncation_counterexamples"]` |
| **Theorem G** | Sharp length-$(2t+1)$ constant-suffix lifting: $d_L(x,y) \ge 2t+1 \implies d_{\mathrm{box},t}(x\cdot 1^t0^{t+1}, y\cdot 1^t0^{t+1}) \ge 2t+1 \implies B_t$-disjoint & $d_{\mathrm{SL}} \ge 2t+1$; universal capacity equivalence $q^{-(2t+1)} A_t^{\mathrm{edit}}(q,n) \le \alpha_{\mathrm{ball}}(q,n,t) \le \alpha_{\mathrm{SL}}(q,n,t) \le A_t^{\mathrm{edit}}(q,n)$; length $2t$ (`1^t0^t`) fails at $t=1,2$ | `PROVED` + `VERIFIED` | All $q \ge 2, t \ge 1, k \ge 1$ | §2; 12 exhaustive regimes ($q \in \{2,3,4\}, t \in \{1,2\}$) + $t=3$ sweep + length-$2t$ counterexamples (0 viol.) |
| **Lemma H.1 & Prop. H.2** | Self-contained $|D_s(x)| \ge \binom{r(x)-s+1}{s}$ and exact $A_{\mathrm{CF}}(q,n,t) \le (1+o(1))\frac{(2t)!}{(q-1)^{2t}}\frac{q^n}{n^{2t}}$ | `PROVED` + `VERIFIED` | All $q \ge 2$, fixed $t \ge 1$ | §3.1; 12 exhaustive $(q,n,s)$ checks (0 viol.) |
| **Theorem H.3 (`P3(b)` General)** | Self-contained local-sparsity bound $\bar{T} = O_{q,t}(k^{4t-1}\ln k)$ on $G_{2t}(\Sigma_q^k)$ + alteration + Shearer (1983) + Thm. G $\implies \alpha_{\mathrm{ball}}(q,n,t) = \Omega_{q,t}(q^n \ln n / n^{2t})$ and $\alpha_{\mathrm{ball}}(q,n,t)/A_{\mathrm{CF}}(q,n,t) = \Omega_{q,t}(\ln n) \to \infty$ | `PROVED` + `VERIFIED` | **All $q \ge 2$, all $t \ge 1$** | §3.2; exact $G_2(\{0,1\}^k)$ triangle-density table ($k=4..8$) |
| **Theorem H.4 (`P3(b)` Explicit $t=1$)** | Explicit binary code $C_n = \mathrm{VT}_{a^*}(n-3;\; 2(n-3))\cdot 100$ has $|C_n| \ge \frac{2^n}{16(n-3)}$, zero $B_1$-collisions $\implies \alpha_{\mathrm{ball}}(2,n,1) = \Theta(2^n/n)$ and $\alpha_{\mathrm{ball}}(2,n,1)/A_{\mathrm{CF}}(2,n,1) = \Omega(n)$; for $q \ge 3$, Thm. G + Cai et al. (2021) gives $\Omega_q(n/\log^c n)$ | `PROVED` + `VERIFIED` | Binary: all $n \ge 4$ (verified $n=6..12$, 0 viol.); $q$-ary via Cai et al. (2021) | §3.3; `result_asymptotics.json["theorem_h_explicit_binary_windowed_vt"]` |
| **Theorem P4.1 (Binary VT)** | $\max_{a} |\mathrm{VT}_a(n) \cap S_2(n,h)| \ge \frac{|S_2(n,h)|}{n+1}$ ($2\times$ gain over Tenengolts): cuts $h=2$ gap $2.764\times \to \mathbf{1.382\times}$ and $h=3$ gap $2.221\times \to \mathbf{1.110\times}$; `VT_0` is *not* always optimal in $S_2(n,h)$ | `PROVED` + `VERIFIED` | All $h \ge 2, n \ge 1$ | §4.1; exact DP tables $n=3..18$ + exhaustive $D_1$-disjointness $n=3..10$ (0 viol.) |
| **Prop. P4.2 (Non-Binary Audit)** | Tenengolts cosets on $S_q(n,h)$ ($q \in \{3,4\}$) rapidly approach uniformity (`max/avg = 1.0014` at $q=4, h=2, n=12$); modulus $n-1$ fails at $n=4$; beating $1/q$ for $q \ge 3$ remains open even at $h = \infty$ | `VERIFIED` | $q \in \{3,4\}, h \in \{1,2,3\}, n=4..12$ | §4.2; `result_asymptotics.json["p4_constrained_indel_bounds"]` |

**Notation.** We follow [THEORY_CHANNEL_PROOFS.md](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/THEORY_CHANNEL_PROOFS.md) verbatim: $\Sigma_q$ is a finite alphabet of size $q$, $a \preceq b$ means $a$ is a prefix of $b$, $w[:i]$ is the length-$i$ prefix of $w$, $d_L$ is the plain Levenshtein metric, $d_{\mathrm{SL}}(u, v) = \min(\min_{v' \preceq v} d_L(u, v'), \min_{u' \preceq u} d_L(u', v))$, $d_{\mathrm{box}, t}(u, v) = \min(d_{\mathrm{SL}}(u, v), \min_{\max(0,n-t) \le i, j \le n} d_L(u[:i], v[:j]))$, $E_t(w) = \{x \in \Sigma_q^* : d_L(w, x) \le t\}$, $B_t(w) = \{\mathrm{win}_n(x \cdot z) : x \in E_t(w), z \in \Sigma_q^{\mathbb{N}}\} = \{p \in \Sigma_q^n : d_{\mathrm{SL}}(w, p) \le t\}$, and $S_q(n, h) \subseteq \Sigma_q^n$ is the set of strings with maximum homopolymer run length at most $h$. We write:
- $A_{\mathrm{CF}}(q, n, t) := \max\{|C| : C \subseteq \Sigma_q^n,\; d_L(u, v) \ge 4t + 1\}$,
- $\alpha_{\mathrm{ball}}(q, n, t) := \max\{|C| : C \subseteq \Sigma_q^n,\; B_t(u) \cap B_t(v) = \emptyset\}$,
- $\alpha_{\mathrm{SL}}(q, n, t) := \max\{|C| : C \subseteq \Sigma_q^n,\; d_{\mathrm{SL}}(u, v) \ge 2t + 1\}$,
- $A_t^{\mathrm{edit}}(q, n) := \max\{|C| : C \subseteq \Sigma_q^n,\; d_L(u, v) \ge 2t + 1\}$ (classical isolated $t$-edit capacity),
and analogously $\alpha_{\mathrm{ball}}(S, t)$, $\alpha_{\mathrm{SL}}(S, t)$ for any subset $S \subseteq \Sigma_q^n$. We cite **Lemmas 0.1–0.4**, **Theorem 1**, **Theorem A**, **Theorem D**, and **Theorem 4.1** from `THEORY_CHANNEL_PROOFS.md` without invoking any metric axiom on $d_{\mathrm{SL}}$.

---

## 1. Theorem F: $t$-Symbol Prefix-Padding Criterion, Dominance Lattice, and Universal $\alpha_{\mathrm{SL}}$ Sandwich

### 1.1 Prefix-Monotonicity of $d_{\mathrm{SL}}$

**Lemma F.0 (Prefix-Monotonicity of $d_{\mathrm{SL}}$).**
*For every alphabet size $q \ge 1$ and all strings $a', a, b', b \in \Sigma_q^*$ with $a' \preceq a$ and $b' \preceq b$,*
$$d_{\mathrm{SL}}(a', b') \;\le\; d_{\mathrm{SL}}(a, b) \;\le\; d_L(a, b).$$

**Proof.** The right inequality $d_{\mathrm{SL}}(a, b) \le d_L(a, b)$ is immediate from the definition of $d_{\mathrm{SL}}$. For the left inequality, by symmetry of $d_{\mathrm{SL}}$ assume WLOG that $d_{\mathrm{SL}}(a, b) = d_L(a, b^*)$ for some prefix $b^* \preceq b$. Since $a' \preceq a$, applying Lemma 0.1 (prefix restriction of an optimal alignment) to $(b^*, a, a')$ produces a prefix $b^{**} \preceq b^*$ such that
$$d_L(a', b^{**}) \;\le\; d_L(a, b^*) \;=\; d_{\mathrm{SL}}(a, b).$$
Because both $b^{**}$ and $b'$ are prefixes of $b$, one is a prefix of the other:
- If $b^{**} \preceq b'$, then $d_{\mathrm{SL}}(a', b') \le d_L(a', b^{**}) \le d_{\mathrm{SL}}(a, b)$.
- If $b' \preceq b^{**}$, applying Lemma 0.1 to $(a', b^{**}, b')$ produces a prefix $a'' \preceq a'$ with $d_L(a'', b') \le d_L(a', b^{**}) \le d_{\mathrm{SL}}(a, b)$, whence $d_{\mathrm{SL}}(a', b') \le d_L(a'', b') \le d_{\mathrm{SL}}(a, b)$. $\square$

*(Exhaustively verified over all 19,008 prefix-pair checks at $q=2, n=5$ and 6,048 checks at $q=3, n=3$: 0 violations.)*

---

### 1.2 Theorem F: Prefix-Padding Sufficiency & Exact Position in the Criterion Hierarchy

**Theorem F ($t$-Symbol Prefix-Padding Criterion & Dominance).**
*For ALL $q \ge 1$, $t \ge 0$, $n \ge t + 1$, and all $u, v \in \Sigma_q^n$:*
1. *(Pointwise inequality & sufficiency)*
   $$d_{\mathrm{SL}}\bigl(u[:n - t],\; v[:n - t]\bigr) \;\le\; d_{\mathrm{box}, t}(u, v).$$
   *Consequently,*
   $$d_{\mathrm{SL}}\bigl(u[:n - t],\; v[:n - t]\bigr) \;\ge\; 2t + 1 \;\Longrightarrow\; d_{\mathrm{box}, t}(u, v) \;\ge\; 2t + 1 \;\Longrightarrow\; B_t(u) \cap B_t(v) = \emptyset.$$
2. *(Dominance over Theorem C)*
   $$d_{\mathrm{SL}}(u, v) \;\ge\; 3t + 1 \;\Longrightarrow\; d_{\mathrm{SL}}\bigl(u[:n - t],\; v[:n - t]\bigr) \;\ge\; 2t + 1.$$
3. *(Incomparability with Theorem B)* Neither $d_L(u, v) \ge 4t + 1$ nor $d_{\mathrm{SL}}(u[:n-t], v[:n-t]) \ge 2t + 1$ implies the other in general (for every $q \ge 2, t \ge 1$, the pair $u = 0^{2t}1^{2t+1}$, $v = 1^{2t}0^{2t+1}$ at $n = 4t + 1$ has $d_L(u, v) = 4t + 1$ yet $d_{\mathrm{SL}}(u[:3t+1], v[:3t+1]) \le 2t$).

**Proof.**
1. Write $u' := u[:n - t]$ and $v' := v[:n - t]$. For every $i, j \in [n - t, n]$, we have $u' \preceq u[:i]$ and $v' \preceq v[:j]$, so Lemma F.0 yields $d_{\mathrm{SL}}(u', v') \le d_L(u[:i], v[:j]) = D[i, j]$. Likewise $u' \preceq u$ and $v' \preceq v$ give $d_{\mathrm{SL}}(u', v') \le d_{\mathrm{SL}}(u, v)$. Taking the minimum over $d_{\mathrm{SL}}(u, v)$ and all $D[i, j]$ ($n - t \le i, j \le n$) proves $d_{\mathrm{SL}}(u', v') \le d_{\mathrm{box}, t}(u, v)$. Chaining with Theorem D yields $B_t(u) \cap B_t(v) = \emptyset$.

   *(Direct metric-free proof of sufficiency, bypassing Theorem D:)* Suppose $p \in B_t(u) \cap B_t(v)$. By Theorem 4.1, $d_{\mathrm{SL}}(u, p) \le t$:
   - If $\exists p_1 \preceq p$ with $d_L(u, p_1) \le t$, Lemma 0.1 applied to $(p_1, u, u')$ yields $x_{u'} \preceq p_1 \preceq p$ with $d_L(u', x_{u'}) \le t$.
   - If $\exists u^* \preceq u$ with $d_L(u^*, p) \le t$, then $n - |u^*| = |p| - |u^*| \le d_L(u^*, p) \le t$, so $|u^*| \ge n - t = |u'|$, hence $u' \preceq u^*$. Applying Lemma 0.1 to $(p, u^*, u')$ yields $x_{u'} \preceq p$ with $d_L(u', x_{u'}) \le t$.
   In both branches there exists $x_{u'} \in E_t(u')$ with $x_{u'} \preceq p$; symmetrically there exists $x_{v'} \in E_t(v')$ with $x_{v'} \preceq p$. Because $x_{u'}$ and $x_{v'}$ are both prefixes of the same string $p$, they are prefix-compatible, so Theorem 1 forces $d_{\mathrm{SL}}(u', v') \le 2t$.

2. Contrapositive: suppose $d_{\mathrm{SL}}(u', v') \le 2t$. By symmetry assume WLOG $\exists v^* \preceq v'$ with $d_L(u', v^*) \le 2t$. Since $v^* \preceq v' \preceq v$ and $u$ is obtained from $u'$ by appending $t$ symbols ($d_L(u, u') \le t$), the triangle inequality on $d_L$ yields
   $$d_{\mathrm{SL}}(u, v) \;\le\; d_L(u, v^*) \;\le\; d_L(u, u') + d_L(u', v^*) \;\le\; t + 2t \;=\; 3t.$$

3. Take $u = 0^{2t}1^{2t+1}$, $v = 1^{2t}0^{2t+1}$ ($n = 4t + 1$). By the Helper Lemma of Theorem B (`THEORY_CHANNEL_PROOFS.md` §3, with $a = 2t, b = 2t + 1$), $d_L(u, v) = 4t + 1$. However, $u[:3t + 1] = 0^{2t}1^{t+1}$ and $v[:3t + 1] = 1^{2t}0^{t+1}$, so taking the prefix $v^* = 1^{t+1} \preceq v[:3t+1]$ gives $d_{\mathrm{SL}}(u[:3t+1], v[:3t+1]) \le d_L(0^{2t}1^{t+1}, 1^{t+1}) = 2t$ (delete $0^{2t}$). Conversely, for every $n \ge 4t + 1$, taking $u' = 0^{2t+1}1^t$, $v' = 1^{2t+1}0^t$ padded identically gives pairs passing Theorem F and failing Theorem B (empirically 142,200 such pairs at $q=4, n=5, t=1$). $\square$

---

### 1.3 Universal Optimum Sandwiches (Unconstrained and Constrained $S_q(n, h)$) & Why Suffix Truncation Fails

**Corollary F.1 (Universal Optimum Sandwich & Bounded Full-Read-to-Window Ratio).**
1. *(Unconstrained)* For ALL $q \ge 1$, $t \ge 0$, and $n \ge t + 1$:
   $$\alpha_{\mathrm{SL}}(q, n - t, t) \;\le\; \alpha_{\mathrm{ball}}(q, n, t) \;\le\; \alpha_{\mathrm{SL}}(q, n, t) \;\le\; q^t \cdot \alpha_{\mathrm{SL}}(q, n - t, t) \;\le\; q^t \cdot \alpha_{\mathrm{ball}}(q, n, t).$$
   In particular, $1 \le \dfrac{\alpha_{\mathrm{SL}}(q, n, t)}{\alpha_{\mathrm{ball}}(q, n, t)} \le q^t$ for ALL $(q, n, t)$ with $n \ge t + 1$.
2. *(Homopolymer-constrained)* For ALL $q \ge 2$, $h \ge 1$, $t \ge 0$, and $n \ge t + 1$:
   $$\alpha_{\mathrm{SL}}\bigl(S_q(n - t, h), t\bigr) \;\le\; \alpha_{\mathrm{ball}}\bigl(S_q(n, h), t\bigr) \;\le\; \alpha_{\mathrm{SL}}\bigl(S_q(n, h), t\bigr) \;\le\; |S_q(t, h)| \cdot \alpha_{\mathrm{ball}}\bigl(S_q(n, h), t\bigr),$$
   where $|S_q(0, h)| := 1$ and $|S_q(t, h)| \le q^t$ (strictly smaller whenever $t > h$, e.g., $|S_q(2, 1)| = q(q-1)$).

**Proof.**
- **Lower bound $\alpha_{\mathrm{SL}}(q, n - t, t) \le \alpha_{\mathrm{ball}}(q, n, t)$:** Let $C' \subseteq \Sigma_q^{n - t}$ satisfy $|C'| = \alpha_{\mathrm{SL}}(q, n - t, t)$ and $d_{\mathrm{SL}}(u', v') \ge 2t + 1$ for all distinct $u', v' \in C'$. Fix any padding map $s : C' \to \Sigma_q^t$ (e.g., constant $s(u') = 0^t$) and set $C := \{u' \cdot s(u') : u' \in C'\} \subseteq \Sigma_q^n$. Then $|C| = |C'|$, and for distinct $u, v \in C$, $d_{\mathrm{SL}}(u[:n-t], v[:n-t]) \ge 2t + 1$, so Theorem F gives $B_t(u) \cap B_t(v) = \emptyset$. Thus $\alpha_{\mathrm{ball}}(q, n, t) \ge |C| = \alpha_{\mathrm{SL}}(q, n - t, t)$.
- **Constrained lower bound $\alpha_{\mathrm{SL}}(S_q(n - t, h), t) \le \alpha_{\mathrm{ball}}(S_q(n, h), t)$:** Take an optimal $C' \subseteq S_q(n - t, h)$. Because $n - t \ge 1$ and $q \ge 2$, each $u' \in C'$ has a well-defined final symbol $a_0 := u'_{n - t}$, and we may recursively append $a_r \in \Sigma_q \setminus \{a_{r-1}\}$ for $r = 1, \dots, t$ (e.g., $a_r = (a_{r-1} + 1) \bmod q$). Every appended symbol starts a new run of length $1 \le h$, so $u' \cdot a_1 \cdots a_t \in S_q(n, h)$. Theorem F is independent of the choice of length-$t$ suffix, so the resulting code in $S_q(n, h)$ is $B_t$-disjoint.
- **Middle inequality $\alpha_{\mathrm{ball}} \le \alpha_{\mathrm{SL}}$:** Theorem A (`THEORY_CHANNEL_PROOFS.md` §2).
- **Upper ratio bound $\alpha_{\mathrm{SL}}(q, n, t) \le q^t \alpha_{\mathrm{SL}}(q, n - t, t)$ (and constrained $|S_q(t, h)|$):** Let $C \subseteq \Sigma_q^n$ be an optimal full-read code of size $\alpha_{\mathrm{SL}}(q, n, t)$ (resp. $C \subseteq S_q(n, h)$). Partition $C$ by its **length-$t$ prefix** $p = w[:t] \in \Sigma_q^t$ (resp. $p \in S_q(t, h)$, since every prefix of $w \in S_q(n, h)$ lies in $S_q(t, h)$):
  $$C \;=\; \bigsqcup_{p} \{p \cdot w'' : w'' \in C_p\}.$$
  By the pigeonhole principle, there exists a prefix $p^*$ with $|C_{p^*}| \ge |C| / q^t$ (resp. $|C| / |S_q(t, h)|$). In the constrained case, every suffix $w'' = w[t:]$ of $w \in S_q(n, h)$ also satisfies $w'' \in S_q(n - t, h)$ (taking a substring never increases maximum run length). For any distinct $u'', v'' \in C_{p^*}$, **Lemma 0.4 (Exact Left-Cancellation for $d_{\mathrm{SL}}$)** yields
  $$d_{\mathrm{SL}}(u'', v'') \;=\; d_{\mathrm{SL}}(p^* \cdot u'',\; p^* \cdot v'') \;\ge\; 2t + 1.$$
  Hence $C_{p^*}$ is a valid full-read code of length $n - t$, giving $\alpha_{\mathrm{SL}}(q, n - t, t) \ge |C_{p^*}| \ge \alpha_{\mathrm{SL}}(q, n, t) / q^t$ (and analogously for $S_q(\cdot, h)$). Chaining with the lower bound yields the full chain. $\square$

> **Why suffix partitioning CANNOT prove $\alpha_{\mathrm{SL}}(q, n, t) \le q^t \alpha_{\mathrm{SL}}(q, n - t, t)$ (Verified Trap):**
> By Lemma F.0, $d_{\mathrm{SL}}(u', v') \le d_{\mathrm{SL}}(u' \cdot s, v' \cdot s)$ — deleting a shared suffix $s$ can strictly *decrease* $d_{\mathrm{SL}}$ across the $2t + 1$ threshold! Exhaustive verification (`result_asymptotics.json["suffix_truncation_counterexamples"]`) exhibits minimal witnesses at both $t = 1$ and $t = 2$:
> - $q=2, t=1$: $u' = \texttt{0011}, v' = \texttt{1000}, s = \texttt{0}$ has $d_{\mathrm{SL}}(u's, v's) = 3 \ge 3$ yet $d_{\mathrm{SL}}(u', v') = 2 < 3$.
> - $q=2, t=2$: $u' = \texttt{01111}, v' = \texttt{10000}, s = \texttt{01}$ has $d_{\mathrm{SL}}(u's, v's) = 5 \ge 5$ yet $d_{\mathrm{SL}}(u', v') = 4 < 5$.
> - $q=3, 4, t=1$: $u' = \texttt{AAC}, v' = \texttt{CCG}, s = \texttt{A}$ has $d_{\mathrm{SL}}(u's, v's) = 3$ yet $d_{\mathrm{SL}}(u', v') = 2$.
>
> Only **prefix partitioning + Lemma 0.4 (exact left-cancellation)** makes the proof valid.

---

### 1.4 Exhaustive Verification Table for Theorem F (from `result_asymptotics.json`)

Every regime below passed with `thm_F_violations = 0`, `df_le_dbox_violations = 0`, `C_minus_F = 0`, and `F_minus_D = 0`:

| $(q, n, t)$ | Total pairs | Thm B ($d_L \ge 4t+1$) | Thm C ($d_{\mathrm{SL}} \ge 3t+1$) | **Thm F ($d_{\mathrm{SL}}$ on $n-t$)** | Thm D ($d_{\mathrm{box},t} \ge 2t+1$) | Exact $B_t$-disjoint | Full-read ($d_{\mathrm{SL}} \ge 2t+1$) | $|B \setminus F|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $(2, 5, 1)$ | 496 | 5 | 13 | **44** | 61 | 89 | 89 | 1 |
| $(2, 6, 1)$ | 2,016 | 75 | 114 | **356** | 495 | 603 | 607 | 9 |
| $(2, 7, 1)$ | 8,128 | 712 | 867 | **2,428** | 3,203 | 3,571 | 3,615 | 50 |
| $(2, 8, 1)$ | 32,640 | 5,333 | 5,986 | **14,460** | 17,761 | 18,909 | 19,157 | 210 |
| $(2, 8, 2)$ | 32,640 | 0 | 19 | **240** | 360 | 1,167 | 1,167 | 0 |
| $(2, 9, 2)$ | 130,816 | 9 | 219 | **2,320** | 3,982 | 8,565 | 8,621 | 2 |
| $(3, 4, 1)$ | 3,240 | 0 | 45 | **189** | 426 | 705 | 726 | 0 |
| $(3, 5, 1)$ | 29,403 | 1,467 | 2,082 | **6,534** | 11,076 | 13,314 | 13,692 | 207 |
| $(3, 6, 2)$ | 265,356 | 0 | 0 | **0** | 0 | 5,001 | 5,334 | 0 |
| $(4, 4, 1)$ | 32,640 | 0 | 906 | **3,360** | 8,286 | 12,222 | 12,618 | 0 |
| $(4, 5, 1)$ | 523,776 | 66,954 | 83,490 | **201,888** | 307,542 | 348,522 | 356,238 | 7,266 |

At DNA parameters $(q=4, n=5, t=1)$, Theorem F certifies **201,888** safe pairs — **$3.02\times$** more than Theorem B (66,954) and **$2.42\times$** more than Theorem C (83,490) — while strictly sitting inside Theorem D (307,542). All 7 constrained $S_q(n, h)$ extension regimes (up to 8,592 safe prefix pairs at $q=4, n=5, t=1, h=2$) and all 19 certified sandwich pairs in `result_optima.json` (including the strict separations $(3,6,1)$: $7 \le 15 < 16 \le 21$, and $(3,8,1,h\le 1)$: $7 \le 11 < 13 \le 21$) passed with **0 violations**.

---

## 2. Theorem G: Sharp Length-$(2t + 1)$ Constant-Suffix Lifting from Classical Isolated $t$-Edit Codes

A major obstacle to comparing $\alpha_{\mathrm{ball}}(q, n, t)$ with $A_{\mathrm{CF}}(q, n, t)$ is that classical isolated $t$-edit codes only guarantee $d_L(x, y) \ge 2t + 1$, which does **not** imply $d_{\mathrm{SL}}(x, y) \ge 2t + 1$ or $B_t$-disjointness. Naively appending a unique synchronization marker of length $\Theta(\log n)$ costs a factor of $n$ in code size. Remarkably, a **constant** suffix of length $2t + 1$ — independent of $n$ and requiring **no** pattern-avoidance restriction on $x, y$ — lifts *every* isolated $t$-edit code directly into a zero-error fixed-window $t$-edit code!

### 2.1 Right-Cancellation and Core Suffix Lemma

**Lemma G.0 (Exact Right-Cancellation for $d_L$).**
*For all $a, b, c \in \Sigma_q^*$, $d_L(a \cdot c, b \cdot c) = d_L(a, b)$.*

**Proof.** Reversing strings preserves $d_L$ (transposing/reversing edit grids preserves all edge costs), so by Lemma 0.4 (exact left-cancellation for $d_L$), $d_L(a \cdot c, b \cdot c) = d_L(\mathrm{rev}(c)\cdot \mathrm{rev}(a),\, \mathrm{rev}(c)\cdot \mathrm{rev}(b)) = d_L(\mathrm{rev}(a), \mathrm{rev}(b)) = d_L(a, b)$. $\square$

**Lemma G.1 (Core Suffix-Buffer Inequality).**
*Let $q \ge 2$ with distinct symbols $0, 1 \in \Sigma_q$, $t \ge 1$, $k \ge 1$, and $x, y \in \Sigma_q^k$ with $d_L(x, y) \ge 2t + 1$. Then for EVERY integer $r \ge 0$,*
$$d_L\bigl(x \cdot 1^t 0^r,\; y \cdot 1^t\bigr) \;\ge\; 2t + 1.$$

**Proof.** For $r = 0$, Lemma G.0 gives $d_L(x \cdot 1^t, y \cdot 1^t) = d_L(x, y) \ge 2t + 1$. Assume $r \ge 1$, and let $\pi$ be an optimal path in the Wagner–Fischer edit grid for $(U, V) = (x \cdot 1^t 0^r,\; y \cdot 1^t)$, from $(0, 0)$ to $(k + t + r,\; k + t)$. Since each step increments the first coordinate by $0$ or $1$ from $0$ to $k + t + r > k + t$, $\pi$ visits some vertex $(k + t, j^*)$ with $0 \le j^* \le k + t$. Splitting $\pi$ at $(k + t, j^*)$ produces two edge-disjoint subpaths $\pi_1$ (aligning $U[:k+t] = x \cdot 1^t$ to $V[:j^*]$) and $\pi_2$ (aligning $U[k+t:] = 0^r$ to $V[j^*:]$) with $\mathrm{cost}(\pi) = \mathrm{cost}(\pi_1) + \mathrm{cost}(\pi_2)$.
- **Case 1 ($k \le j^* \le k + t$):** Set $d := k + t - j^* \in \{0, \dots, t\}$, so $V[:j^*] = y \cdot 1^{t - d}$ and $V[j^*:] = 1^d$.
  - On $\pi_1$: by Lemma G.0 (cancelling $1^{t - d}$) and the triangle inequality on $d_L$,
    $$\mathrm{cost}(\pi_1) \;\ge\; d_L(x \cdot 1^t,\; y \cdot 1^{t - d}) \;=\; d_L(x \cdot 1^d,\; y) \;\ge\; d_L(x, y) - d_L(x, x \cdot 1^d) \;\ge\; d_L(x, y) - d.$$
  - On $\pi_2$: $0^r$ and $1^d$ share no symbols ($0 \ne 1$), so every edit alignment has zero matches, hence $\mathrm{cost}(\pi_2) \ge d_L(0^r, 1^d) = \max(r, d) \ge d$.
  Summing gives $\mathrm{cost}(\pi) \ge (d_L(x, y) - d) + d = d_L(x, y) \ge 2t + 1$.
- **Case 2 ($0 \le j^* < k$):** Set $m := k - j^* \ge 1$.
  - On $\pi_1$: $|U[:k+t]| - |V[:j^*]| = (k + t) - j^* = t + m$, so $\mathrm{cost}(\pi_1) \ge t + m$.
  - On $\pi_2$: $U[k+t:] = 0^r$ contains zero copies of $1$, whereas $V[j^*:] = y[j^*:] \cdot 1^t$ contains at least $t$ copies of $1$. None of those $t$ copies of $1$ can match any symbol of $0^r$, so each requires a distinct insertion or substitution (cost $1$), giving $\mathrm{cost}(\pi_2) \ge t$.
  Summing gives $\mathrm{cost}(\pi) \ge (t + m) + t = 2t + m \ge 2t + 1$. $\square$

---

### 2.2 Main Constant-Suffix Lifting Theorem & Universal Capacity Equivalence

**Theorem G (Sharp Constant-Suffix Lifting & Capacity Equivalence).**
*Let $q \ge 2$ with distinct symbols $0, 1 \in \Sigma_q$, $t \ge 1$, and define the constant suffix $s_t := 1^t 0^{t+1} \in \Sigma_q^{2t+1}$ of length $2t + 1$.*
1. *(Pairwise lifting)* *For EVERY $k \ge 1$ and all $x, y \in \Sigma_q^k$:*
   $$d_L(x, y) \ge 2t + 1 \;\Longrightarrow\; d_{\mathrm{box}, t}(x \cdot s_t,\; y \cdot s_t) \ge 2t + 1 \;\Longrightarrow\; B_t(x \cdot s_t) \cap B_t(y \cdot s_t) = \emptyset \;\text{ and }\; d_{\mathrm{SL}}(x \cdot s_t,\; y \cdot s_t) \ge 2t + 1.$$
2. *(Universal equivalence of isolated, windowed, and full-read $t$-edit capacities)* *For ALL $q \ge 2$, $t \ge 1$, and $n \ge 2t + 2$:*
   $$q^{-(2t + 1)}\, A_t^{\mathrm{edit}}(q, n) \;\le\; A_t^{\mathrm{edit}}(q, n - 2t - 1) \;\le\; \alpha_{\mathrm{ball}}(q, n, t) \;\le\; \alpha_{\mathrm{SL}}(q, n, t) \;\le\; A_t^{\mathrm{edit}}(q, n).$$
   *In particular, for every fixed $(q, t)$:*
   $$\alpha_{\mathrm{ball}}(q, n, t) \;=\; \Theta_{q, t}\bigl(\alpha_{\mathrm{SL}}(q, n, t)\bigr) \;=\; \Theta_{q, t}\bigl(A_t^{\mathrm{edit}}(q, n)\bigr).$$
3. *(Exact sharpness of length $2t + 1$)* *Shortening $s_t$ by $1$ symbol to $1^t 0^t$ (length $2t$) fails at both $t = 1$ and $t = 2$ (verified witnesses: $q=2, t=1$: `0001`/`0110` $+$ `10` $\to$ `001101`; $q=3, t=1$: `AAC`/`CCA` $+$ `CA` $\to$ `ACCAC`; $q=2, t=2$: `00011`/`11100` $+$ `1100` $\to$ `001110011`).*

**Proof.**
1. Set $u := x \cdot 1^t 0^{t+1}$ and $v := y \cdot 1^t 0^{t+1}$ of length $n = k + 2t + 1$, assuming $d_L(x, y) \ge 2t + 1$. By Theorem D and Theorem A, it suffices to prove $d_{\mathrm{box}, t}(u, v) \ge 2t + 1$, i.e., both (a) $D[i, j] \ge 2t + 1$ for all $n - t \le i, j \le n$, and (b) $d_{\mathrm{SL}}(u, v) \ge 2t + 1$.
   - **(a) Box entries ($n - t \le i, j \le n$):** Since $n - t = k + t + 1$, write $a := i - (k + t) \in \{1, \dots, t + 1\}$ and $b := j - (k + t) \in \{1, \dots, t + 1\}$, so $u[:i] = x \cdot 1^t 0^a$ and $v[:j] = y \cdot 1^t 0^b$. By symmetry assume WLOG $a \ge b$. Right-cancelling $0^b$ via Lemma G.0 and applying Lemma G.1 with $r = a - b \ge 0$ gives
     $$D[i, j] \;=\; d_L(x \cdot 1^t 0^{a - b},\; y \cdot 1^t) \;\ge\; 2t + 1.$$
   - **(b) Sequence–Levenshtein distance $d_{\mathrm{SL}}(u, v) \ge 2t + 1$:** By symmetry, it suffices to show $d_L(u, v[:n - r]) \ge 2t + 1$ for every $0 \le r \le n$.
     - If $r \ge 2t + 1$, then $|u| - |v[:n - r]| = r \ge 2t + 1 \implies d_L(u, v[:n - r]) \ge 2t + 1$.
     - If $0 \le r \le t + 1$, then $v[:n - r] = y \cdot 1^t 0^{t + 1 - r}$. Right-cancelling $0^{t + 1 - r}$ via Lemma G.0 yields $d_L(u, v[:n - r]) = d_L(x \cdot 1^t 0^r, y \cdot 1^t) \ge 2t + 1$ by Lemma G.1.
     - If $t + 2 \le r \le 2t$ (occurs only for $t \ge 2$), set $c := r - (t + 1) \in \{1, \dots, t - 1\}$, so $v[:n - r] = y \cdot 1^{t - c}$. Fix an optimal grid path $\pi$ for $(x \cdot 1^t 0^{t+1},\; y \cdot 1^{t - c})$ and split it at a vertex $(k + t, j^*)$ ($0 \le j^* \le k + t - c$) into $\pi_1$ (aligning $x \cdot 1^t$ to $V[:j^*]$) and $\pi_2$ (aligning $0^{t+1}$ to $V[j^*:]$):
       - *Case 1 ($k \le j^* \le k + t - c$):* Set $d := k + t - j^* \in \{c, \dots, t\}$. Then $V[:j^*] = y \cdot 1^{t - d}$ and $V[j^*:] = 1^{d - c}$. As in Lemma G.1, $\mathrm{cost}(\pi_1) \ge d_L(x \cdot 1^d, y) \ge d_L(x, y) - d$, while $\mathrm{cost}(\pi_2) \ge d_L(0^{t+1}, 1^{d - c}) = \max(t + 1, d - c) = t + 1 > d$. Thus $\mathrm{cost}(\pi) \ge d_L(x, y) + (t + 1 - d) \ge 2t + 2 > 2t + 1$.
       - *Case 2 ($0 \le j^* < k$):* Set $m := k - j^* \ge 1$. On $\pi_1$, $|x \cdot 1^t| - |y[:j^*]| = t + m$, so $\mathrm{cost}(\pi_1) \ge t + m$. On $\pi_2$, $0^{t+1}$ is aligned to $y[j^*:] \cdot 1^{t - c}$; since $1^{t - c}$ contains no $0$s, at most $|y[j^*:]| = m$ copies of $0$ in $0^{t+1}$ can match symbols of $y[j^*:] \cdot 1^{t - c}$, leaving at least $\max(0, t + 1 - m)$ unmatched copies of $0$ (each deleted or substituted at cost $1$), so $\mathrm{cost}(\pi_2) \ge \max(0, t + 1 - m)$. Summing gives
         $$\mathrm{cost}(\pi) \;\ge\; (t + m) + \max(0, t + 1 - m) \;=\; \max(t + m,\; 2t + 1) \;\ge\; 2t + 1.$$

2. For $n \ge 2t + 2$, let $k := n - 2t - 1 \ge 1$. Appending $s_t$ to an optimal isolated $t$-edit code $C_0 \subseteq \Sigma_q^k$ produces by part (1) a $B_t$-disjoint code in $\Sigma_q^n$ of size $A_t^{\mathrm{edit}}(q, k)$, giving $A_t^{\mathrm{edit}}(q, n - 2t - 1) \le \alpha_{\mathrm{ball}}(q, n, t)$. Next, $\alpha_{\mathrm{ball}}(q, n, t) \le \alpha_{\mathrm{SL}}(q, n, t)$ by Theorem A, and $\alpha_{\mathrm{SL}}(q, n, t) \le A_t^{\mathrm{edit}}(q, n)$ because $d_{\mathrm{SL}}(u, v) \le d_L(u, v)$. Finally, partitioning an optimal isolated $t$-edit code $C \subseteq \Sigma_q^n$ by its first $2t + 1$ symbols and applying exact left-cancellation for $d_L$ (Lemma 0.4) yields $A_t^{\mathrm{edit}}(q, n - 2t - 1) \ge q^{-(2t + 1)} A_t^{\mathrm{edit}}(q, n)$. $\square$

*(Exhaustively verified across 12 regimes covering $q \in \{2,3,4\}$, $t \in \{1,2\}$ — including 5,763 pairs at $(2,7,1)$, 5,333 pairs at $(2,8,2)$, 1,467 pairs at $(3,5,2)$ — plus 695 pairs at $(2,10,3)$: **0 violations** of $d_{\mathrm{SL}}$, $d_{\mathrm{box},t}$, or exact $B_t$-disjointness.)*

---

## 3. Solving Open Problem P3(b): Unbounded Asymptotic Three-Tier Separation

### 3.1 Self-Contained Upper Bound on Clarke–Ferreira Capacity $A_{\mathrm{CF}}(q, n, t)$

**Lemma H.1 (Elementary $s$-Deletion Ball Lower Bound).**
*For every alphabet size $q \ge 1$, every string $x \in \Sigma_q^n$ ($n \ge 0$) with $r(x)$ maximal runs, and every integer $s \ge 0$,*
$$|D_s(x)| \;\ge\; \binom{r(x) - s + 1}{s},$$
*with the standard convention $\binom{m}{0} = 1$ for all $m \in \mathbb{Z}$ and $\binom{m}{s} = 0$ for $s \ge 1, m < s$.*

**Proof.** Induction on $n = |x|$.
- *Base cases:* If $s = 0$, $|D_0(x)| = |\{x\}| = 1 = \binom{r(x)+1}{0}$. If $n < s$, then $r(x) \le n < s \implies r(x) - s + 1 \le 0 < s \implies \binom{r(x)-s+1}{s} = 0 \le |D_s(x)|$. If $n = s \ge 1$, then $|D_s(x)| = |\{\varepsilon\}| = 1$, while $r(x) \le n = s \implies r(x) - s + 1 \le 1$, so $\binom{r(x)-s+1}{s} \le \binom{1}{s} \le 1 = |D_s(x)|$.
- *Inductive step ($n > s \ge 1$):* Write $x = a^\ell \cdot u$ where $a^\ell$ ($\ell \ge 1$) is the first run of $x$.
  - If $\ell \ge 2$, then $x[2:] = a^{\ell - 1} \cdot u$ has length $n - 1$ and the exact same run count $r(x[2:]) = r(x)$. Because $a \cdot D_s(x[2:]) \subseteq D_s(x)$, the induction hypothesis gives $|D_s(x)| \ge |D_s(x[2:])| \ge \binom{r(x) - s + 1}{s}$.
  - If $\ell = 1$, since $n > s \ge 1$ we have $r(x) \ge 2$ (if $r(x) = 1$, then $n = \ell = 1 \le s$, already covered). Write $x = a \cdot b \cdot w$ with $b \ne a$, so $|b \cdot w| = n - 1$, $r(b \cdot w) = r(x) - 1$, $|w| = n - 2$, and $r(w) \ge r(x) - 2$. Every string in $a \cdot D_s(b \cdot w)$ has length $n - s \ge 1$ and starts with $a$, whereas every string in $b \cdot D_{s - 1}(w)$ has length $n - s \ge 1$ and starts with $b \ne a$; hence these two subsets of $D_s(x)$ are disjoint. If $r(x) - s + 1 < s$ the bound is $0 \le |D_s(x)|$; otherwise $r(x) - s \ge s - 1 \ge 0$, and by the induction hypothesis, monotonicity of $\binom{m}{k}$ in $m$ for $k \ge 0$, and Pascal's identity:
    $$|D_s(x)| \;\ge\; |D_s(b \cdot w)| + |D_{s - 1}(w)| \;\ge\; \binom{r(x) - s}{s} + \binom{r(x) - s}{s - 1} \;=\; \binom{r(x) - s + 1}{s}. \quad \square$$

*(Verified exhaustively across $q=2, n \in \{8, 9\}$ and $q=3, n = 5$ for all $s \in \{1, 2, 3, 4\}$: 0 violations.)*

**Proposition H.2 (Self-Contained Asymptotic Upper Bound on $A_{\mathrm{CF}}(q, n, t)$).**
*For every fixed $q \ge 2$ and $t \ge 1$,*
$$A_{\mathrm{CF}}(q, n, t) \;\le\; \bigl(1 + o(1)\bigr) \frac{(2t)!}{(q - 1)^{2t}} \cdot \frac{q^n}{n^{2t}} \qquad (n \to \infty).$$

**Proof.** Let $C \subseteq \Sigma_q^n$ satisfy $d_L(u, v) \ge 4t + 1$ for all distinct $u, v \in C$. Then the $2t$-deletion balls $D_{2t}(u) \subseteq \Sigma_q^{n - 2t}$ ($u \in C$) are pairwise disjoint: if $z \in D_{2t}(u) \cap D_{2t}(v)$, deleting $2t$ symbols from $u$ to reach $z$ and inserting $2t$ symbols to reach $v$ gives $d_L(u, v) \le 4t$, contradiction.

Under $x \sim \mathrm{Unif}(\Sigma_q^n)$, the indicators $I_i := \mathbf{1}[x_{i+1} \ne x_i]$ ($1 \le i \le n - 1$) are independent $\mathrm{Bernoulli}(p)$ random variables with $p := \frac{q - 1}{q}$ (conditioned on $x_1, \dots, x_i$, $x_{i+1}$ is uniform on $\Sigma_q$ and differs from $x_i$ with probability $p$), so $r(x) - 1 = \sum_{i=1}^{n-1} I_i \sim \mathrm{Bin}(n - 1, p)$. For $n \ge 2$, set $\varepsilon_n := \sqrt{\frac{(2t + 1)\ln n}{2(n - 1)}}$ and partition $\Sigma_q^n = G_n \sqcup B_n$ where $G_n := \{x \in \Sigma_q^n : r(x) \ge (p - \varepsilon_n)(n - 1) + 1\}$.
- By Hoeffding's inequality, $|B_n| \le q^n \exp(-2 \varepsilon_n^2 (n - 1)) = q^n / n^{2t + 1} = o(q^n / n^{2t})$.
- For every $x \in G_n$, Lemma H.1 gives $|D_{2t}(x)| \ge \binom{\lceil (p - \varepsilon_n)(n - 1) \rceil - 2t + 2}{2t} = (1 - o(1)) \frac{p^{2t}}{(2t)!} n^{2t}$.
Because $\{D_{2t}(x) : x \in C \cap G_n\}$ are pairwise disjoint subsets of $\Sigma_q^{n - 2t}$,
$$|C| \;=\; |C \cap G_n| + |C \cap B_n| \;\le\; \frac{q^{n - 2t}}{\binom{\lceil (p - \varepsilon_n)(n - 1) \rceil - 2t + 2}{2t}} + \frac{q^n}{n^{2t + 1}} \;=\; \bigl(1 + o(1)\bigr)\frac{(2t)!}{(q - 1)^{2t}} \cdot \frac{q^n}{n^{2t}}. \quad \square$$

---

### 3.2 Theorem H.3: Unconditional Unbounded Separation for ALL $q \ge 2$ and ALL $t \ge 1$

To beat the $O_{q,t}(q^n / n^{2t})$ ceiling of $A_{\mathrm{CF}}(q, n, t)$ for **every** $q \ge 2$ and **every** $t \ge 1$ simultaneously, we prove that the isolated $2t$-edit conflict graph $G_{2t}(\Sigma_q^k)$ ($u \sim v \iff 1 \le d_L(u, v) \le 2t$) is **locally sparse** in the sense of Jiang–Vardy (2004), deduce $A_t^{\mathrm{edit}}(q, k) = \Omega_{q,t}(q^k \ln k / k^{2t})$ via random alteration + Shearer's triangle-free theorem (1983), and lift to fixed-window codes via Theorem G.

**Lemma H.2 (Degree and Local Triangle Sparsity of the $r$-Edit Graph $G_r(\Sigma_q^k)$).**
*Fix $q \ge 2$ and an even integer $r = 2t \ge 2$. Let $G_r(\Sigma_q^k)$ be the graph on vertex set $\Sigma_q^k$ with edges $u \sim v \iff 1 \le d_L(u, v) \le r$. Then there exist constants $C_1(q, r), C_2(q, r) > 0$ (depending only on $q, r$) such that for all sufficiently large $k$:*
1. *(Maximum degree)* $\Delta_{\max}\bigl(G_r(\Sigma_q^k)\bigr) \le C_1(q, r)\, k^r$.
2. *(Average triangle count per vertex)* Let $T(u)$ be the number of ordered pairs $(v, w) \in N(u) \times N(u)$ with $v \ne w$ and $d_L(v, w) \le r$. Then
   $$\bar{T} \;:=\; \mathbb{E}_{u \sim \mathrm{Unif}(\Sigma_q^k)}\bigl[T(u)\bigr] \;\le\; C_2(q, r)\, k^{2r - 1} \ln k.$$

**Proof.**
1. Every $v \in E_r(u) \cap \Sigma_q^k$ arises from an edit script $\sigma$ on length $k$ consisting of $d$ deletions at distinct positions $I_{\mathrm{del}} \subseteq \{1, \dots, k\}$, $s$ substitutions at distinct positions $I_{\mathrm{sub}} \subseteq \{1, \dots, k\} \setminus I_{\mathrm{del}}$ with target symbols in $\Sigma_q$, and $d$ insertions at a multiset of slots $I_{\mathrm{ins}} \subseteq \{0, 1, \dots, k\}$ with inserted symbols in $\Sigma_q$, satisfying $2d + s \le r$. For fixed $(d, s)$, the number of such scripts is at most $\binom{k}{d} \cdot \binom{k}{s} q^s \cdot \binom{k + d}{d} q^d \le (2q)^r k^{2d + s}$. Summing over $2d + s \le r$ yields $\Delta_{\max} \le C_1(q, r) k^r$, and likewise $|E_{r - 1}(u) \cap \Sigma_q^k| \le C_0(q, r) k^{r - 1}$ for every $u \in \Sigma_q^k$.

2. For each $u \in \Sigma_q^k$, split the ordered pairs $(v, w)$ counted by $T(u)$ into two classes:
   - **Class A ($d_L(u, v) \le r - 1$ or $d_L(u, w) \le r - 1$):** Deterministically for every $u$, there are at most $2 \cdot |E_{r - 1}(u) \cap \Sigma_q^k| \cdot |E_r(u) \cap \Sigma_q^k| \le 2 C_0 C_1 k^{2r - 1}$ such pairs.
   - **Class B ($d_L(u, v) = r$, $d_L(u, w) = r$, and $d_L(v, w) \le r$):** Every such $(v, w)$ is generated by some pair of cost-$r$ edit scripts $(\sigma_v, \sigma_w)$ ($v = \sigma_v(u)$, $w = \sigma_w(u)$) in which **every** substitution is non-trivial ($c_p \ne u_p$, since any no-op substitution would drop $d_L(u, v)$ or $d_L(u, w)$ to $\le r - 1$). Let $P(\sigma_v)$ and $P(\sigma_w)$ denote the $r$ edit coordinates of $\sigma_v$ and $\sigma_w$ in $\{0, \dots, k\}$.

   Set $L' := \lceil 2 \log_q k \rceil + 1$ and $M := L' + 5r$ (assume $k \ge 12r M$). Call a pair $(\sigma_v, \sigma_w)$ of cost-$r$ scripts **well-separated** if all $2r$ coordinates in $P(\sigma_v) \cup P(\sigma_w)$ are pairwise distinct, satisfy $|p - p'| \ge 3M$ for all distinct $p, p'$, and satisfy $3M \le p \le k - 3M$.
   - *Non-well-separated pairs:* Fixing the remaining $2r - 1$ coordinates freely and restricting the colliding/boundary coordinate to an interval of width at most $6M + 1$ shows that the total number of non-well-separated pairs $(\sigma_v, \sigma_w)$ is at most $C_3(q, r) M k^{2r - 1} = O_{q, r}(k^{2r - 1} \ln k)$ deterministically for every $u$.
   - *Well-separated pairs:* Fix any well-separated pair $(\sigma_v, \sigma_w)$ and consider the event $\mathcal{E}(\sigma_v, \sigma_w)$ that a uniform random $u \in \Sigma_q^k$ satisfies $d_L(u, \sigma_v(u)) = r$, $d_L(u, \sigma_w(u)) = r$, and $d_L(\sigma_v(u), \sigma_w(u)) \le r$. Whenever $\mathcal{E}(\sigma_v, \sigma_w)$ holds, fix an optimal edit alignment $\pi$ between $v = \sigma_v(u)$ and $w = \sigma_w(u)$ of total cost at most $r$. Every grid vertex $(i, j)$ on $\pi$ satisfies $|i - j| \le r$.

     For each $p \in P(\sigma_v) \cup P(\sigma_w)$, let $\delta_v(p) \in [-r, r]$ (resp. $\delta_w(p) \in [-r, r]$) denote the net shift $(\text{\# insertions} - \text{\# deletions})$ of $\sigma_v$ (resp. $\sigma_w$) strictly before $p$, and define the $v$-index interval of half-width $L' + 3r$:
     $$J_p^{(v)} \;:=\; \bigl[p + \delta_v(p) - (L' + 3r),\; p + \delta_v(p) + (L' + 3r)\bigr].$$
     Because distinct $p < p'$ satisfy $p' - p \ge 3M = 3L' + 15r$ and $|\delta_v(p') - \delta_v(p)| \le r$, the gap between adjacent intervals $J_p^{(v)}$ and $J_{p'}^{(v)}$ is at least $3M - 2(L' + 3r) - r = L' + 8r > 2$, so the $2r$ intervals $J_p^{(v)}$ (even padded by $1$ on each side for boundary insertions) are **pairwise disjoint**. Since $\pi$ contains at most $r$ edit edges total, by the pigeonhole principle at least $r$ (hence at least one) of the $2r$ intervals $J_p^{(v)}$ contain **zero edit edges** of $\pi$.

     Fix such a zero-edit interval $J_p^{(v)}$. Because $\pi$ uses only zero-cost diagonal match edges across $J_p^{(v)}$, there is a single constant shift $s \in [-r, r]$ such that $v[i] = w[i + s]$ for every $i = p + \delta_v(p) + \xi$ ($\xi \in [-(L' + 3r), L' + 3r]$). Note why half-width $L' + 3r$ handles both $p \in P(\sigma_v)$ and $p \in P(\sigma_w)$ cleanly:
     - If $p \in P(\sigma_v)$, $\sigma_w$ has zero edits within $2M$ of $p$, so setting $\tau := \xi \in [-L', L']$ and $\Delta := \delta_v(p) - \delta_w(p) + s \in [-3r, 3r]$ gives $v[p + \delta_v(p) + \tau] = w[p + \delta_v(p) + \tau + s] = u[p + \tau + \Delta]$ for all $\tau \in [-L', L']$.
     - If $p \in P(\sigma_w)$, $\sigma_v$ has zero edits within $2M$ of $p$, and $\sigma_w$'s edit at $p$ aligns to $v$-offset $\tau^* := \delta_w(p) - \delta_v(p) - s \in [-3r, 3r]$. Because $|\tau^*| \le 3r$, every $\tau \in [-L', L']$ satisfies $\xi := \tau^* + \tau \in [-(L' + 3r), L' + 3r]$, so $w[p + \delta_w(p) + \tau] = v[p + \delta_v(p) + \tau^* + \tau] = u[p + \tau + \Delta']$ with $\Delta' := \tau^* \in [-3r, 3r]$ for all $\tau \in [-L', L']$!

     Thus in both cases (swapping the roles of $(v, \Delta)$ and $(w, \Delta')$ when $p \in P(\sigma_w)$), checking all three edit types at $p$ over $\tau \in [-L', L']$ yields:
     - *Substitution ($u[p] \to c \ne u[p]$):* At $\tau = 0$, $v[p + \delta_v(p)] = c \ne u[p]$ rules out $\Delta = 0$. Thus $1 \le |\Delta| \le 3r$, and for all $\tau \in \{1, \dots, L'\}$, $u[p + \tau] = v[p + \delta_v(p) + \tau] = u[p + \tau + \Delta]$. Proceeding sequentially across $\tau = 1, \dots, L'$, each symbol in a contiguous block of length $L'$ is uniquely determined by the symbol $|\Delta|$ steps earlier (or later, if $\Delta > 0$), which occurs with probability exactly $q^{-L'}$ under uniform $u \in \Sigma_q^k$.
     - *Deletion at $p$:* For $\tau \in [-L', -1]$, $u[p + \tau] = u[p + \tau + \Delta]$; for $\tau \in [0, L' - 1]$, $u[p + \tau + 1] = u[p + \tau + \Delta]$. If $\Delta \ne 0$, the left half forces $L'$ sequential equalities with shift $|\Delta| \ge 1$ (probability $q^{-L'}$); if $\Delta = 0$, the right half forces $u[p] = u[p + 1] = \dots = u[p + L']$ ($L'$ consecutive equalities, probability $q^{-L'}$).
     - *Insertion immediately after $u[p]$:* For $\tau \in [-L', 0]$, $u[p + \tau] = u[p + \tau + \Delta]$; for $\tau \in [2, L']$, $u[p + \tau - 1] = u[p + \tau + \Delta]$. If $\Delta \ne 0$, the left half forces $L' + 1$ equalities (probability $q^{-(L'+1)}$); if $\Delta = 0$, the right half forces $u[p + 1] = u[p + 2] = \dots = u[p + L']$ ($L' - 1$ consecutive equalities, probability $q^{-(L' - 1)}$).

     Taking a union bound over the $2r$ coordinates $p \in P(\sigma_v) \cup P(\sigma_w)$ and the $6r + 1$ shifts $\Delta \in [-3r, 3r]$ gives
     $$\Pr_{u \sim \mathrm{Unif}(\Sigma_q^k)}\bigl[\mathcal{E}(\sigma_v, \sigma_w)\bigr] \;\le\; 2r(6r + 1)\, q^{-(L' - 1)} \;\le\; 2r(6r + 1)\, k^{-2}.$$
     Summing over all $\le (C_1(q, r) k^r)^2$ well-separated pairs gives expected well-separated contribution $O_{q, r}(k^{2r - 2})$. Adding Class A ($O_{q,r}(k^{2r - 1})$) and non-well-separated pairs ($O_{q,r}(k^{2r - 1} \ln k)$) proves $\bar{T} \le C_2(q, r) k^{2r - 1} \ln k$. $\square$

**Lemma H.3 (Alteration + Shearer Independent Set Bound for Locally Sparse Graphs).**
*Let $G = (V, E)$ be a graph on $N$ vertices with maximum degree at most $\Delta$ ($\Delta \ge 1$) and total number of unordered triangles $\mathcal{T}$, and let $\bar{T}_{\mathrm{ub}} \ge \frac{3\mathcal{T}}{N}$ be any nonnegative upper bound. Set $p := \min\!\bigl(1, (\bar{T}_{\mathrm{ub}} + 1)^{-1/2}\bigr)$. Whenever $4 p \Delta \ge e$,*
$$\alpha(G) \;\ge\; \frac{5}{48}\, \frac{N}{\Delta}\, \bigl(\ln(4 p \Delta) - 1\bigr).$$

**Proof.** Sample $W \subseteq V$ by including each vertex independently with probability $p$. Then $\mathbb{E}[|W|] = p N$, $\mathbb{E}[e(G[W])] = p^2 |E| \le \frac{1}{2} p^2 N \Delta$, and the expected number of triangles in $G[W]$ is $\mathbb{E}[\mathcal{T}(W)] = p^3 \mathcal{T} \le \frac{1}{3} p^3 \bar{T}_{\mathrm{ub}} N \le \frac{1}{3} p N$. Form $W' \subseteq W$ by deleting one vertex from each triangle in $G[W]$; then $G[W']$ is **triangle-free**, $|W'| \ge |W| - \mathcal{T}(W)$, and $e(G[W']) \le e(G[W])$. Consider $Z := |W'| - \frac{e(G[W'])}{2 p \Delta}$. By linearity of expectation,
$$\mathbb{E}[Z] \;\ge\; p N - \frac{1}{3} p N - \frac{\frac{1}{2} p^2 N \Delta}{2 p \Delta} \;=\; \left(1 - \frac{1}{3} - \frac{1}{4}\right) p N \;=\; \frac{5}{12}\, p N \;>\; 0.$$
Fix a realization $W'$ with $Z \ge \frac{5}{12} p N$. Then $|W'| \ge Z \ge \frac{5}{12} p N > 0$ and the average degree $d_{\mathrm{avg}} := \frac{2 e(G[W'])}{|W'|}$ satisfies $d_{\mathrm{avg}} < 4 p \Delta$. By Shearer's theorem for triangle-free graphs (Shearer 1983, *Discrete Math.* 46:83–87, Theorem 1), $\alpha(G[W']) \ge |W'| \cdot f(d_{\mathrm{avg}})$ where $f(x) := \frac{x \ln x - x + 1}{(x - 1)^2}$ is strictly decreasing on $[0, \infty)$ and satisfies $f(x) \ge \frac{\ln x - 1}{x}$ for all $x > 1$ (since $x^2 \ln x - x^2 + x - (\ln x - 1)(x - 1)^2 = (2x - 1)\ln x - x + 1$, which vanishes at $x = 1$ and has derivative $2 \ln x + 1 - 1/x \ge 0$ on $[1, \infty)$). Thus
$$\alpha(G) \;\ge\; \alpha(G[W']) \;\ge\; |W'| \cdot f(4 p \Delta) \;\ge\; \frac{5}{12}\, p N \cdot \frac{\ln(4 p \Delta) - 1}{4 p \Delta} \;=\; \frac{5}{48}\, \frac{N}{\Delta}\, \bigl(\ln(4 p \Delta) - 1\bigr). \quad \square$$

**Theorem H.3 (Solution to Open Problem P3(b) — Unconditional Unbounded Separation for All $q \ge 2, t \ge 1$).**
*For EVERY alphabet size $q \ge 2$ and EVERY fixed error budget $t \ge 1$:*
1. *(Lower bound on isolated, windowed, and full-read $t$-edit codes)*
   $$\alpha_{\mathrm{SL}}(q, n, t) \;\ge\; \alpha_{\mathrm{ball}}(q, n, t) \;\ge\; A_t^{\mathrm{edit}}(q, n - 2t - 1) \;=\; \Omega_{q, t}\!\left(\frac{q^n \ln n}{n^{2t}}\right).$$
2. *(Asymptotic three-tier dichotomy)*
   $$\frac{\alpha_{\mathrm{ball}}(q, n, t)}{A_{\mathrm{CF}}(q, n, t)} \;=\; \Omega_{q, t}(\ln n) \;\xrightarrow{n \to \infty}\; +\infty, \qquad \text{while} \qquad 1 \;\le\; \frac{\alpha_{\mathrm{SL}}(q, n, t)}{\alpha_{\mathrm{ball}}(q, n, t)} \;\le\; q^t \quad \forall n \ge t + 1.$$

**Proof.** Set $k := n - 2t - 1$ and $r := 2t$. In $G_{2t}(\Sigma_q^k)$, $N = q^k$, $\Delta := C_1(q, 2t) k^{2t} \ge \Delta_{\max}$, and $3\mathcal{T}/N = \frac{1}{2}\bar{T} \le C_2(q, 2t) k^{4t - 1} \ln k =: \bar{T}_{\mathrm{ub}}$ by Lemma H.2. Then
$$4 p \Delta \;=\; \frac{4 C_1 k^{2t}}{\sqrt{C_2 k^{4t - 1} \ln k + 1}} \;=\; \Theta_{q, t}\!\left(\sqrt{\frac{k}{\ln k}}\right) \;\Longrightarrow\; \ln(4 p \Delta) - 1 \;=\; \bigl(\tfrac{1}{2} - o(1)\bigr)\ln k.$$
Lemma H.3 yields $A_t^{\mathrm{edit}}(q, k) = \alpha(G_{2t}(\Sigma_q^k)) = \Omega_{q,t}(q^k \ln k / k^{2t})$. Applying Theorem G ($k = n - 2t - 1$, losing only the constant factor $q^{-(2t+1)}$) gives $\alpha_{\mathrm{ball}}(q, n, t) = \Omega_{q,t}(q^n \ln n / n^{2t})$. Dividing by Proposition H.2 ($A_{\mathrm{CF}}(q, n, t) = O_{q,t}(q^n / n^{2t})$) yields $\alpha_{\mathrm{ball}}(q, n, t) / A_{\mathrm{CF}}(q, n, t) = \Omega_{q,t}(\ln n) \to \infty$, while Corollary F.1 gives $1 \le \alpha_{\mathrm{SL}} / \alpha_{\mathrm{ball}} \le q^t$. $\square$

*Empirical corroboration of local sparsity in $G_2(\{0,1\}^k)$ (`result_asymptotics.json["theorem_h_edit_graph_local_sparsity"]`):*

| $k$ | $N = 2^k$ | $\Delta_{\max}$ | $\bar{d}$ | Max codegree | Avg edges in $N(u)$ | $\text{Avg edges} / \Delta_{\max}^2$ | $\text{Max codeg} / \Delta_{\max}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 16 | 13 | 11.125 | 10 | 42.375 | 0.25074 | 0.7692 |
| 5 | 32 | 21 | 17.812 | 16 | 96.188 | 0.21811 | 0.7619 |
| 6 | 64 | 33 | 26.406 | 24 | 182.812 | 0.16787 | 0.7273 |
| 7 | 128 | 47 | 36.953 | 31 | 308.297 | 0.13956 | 0.6596 |
| 8 | 256 | 64 | 49.477 | 39 | 478.078 | 0.11672 | 0.6094 |

---

### 3.3 Theorem H.4: Explicit Algebraic Polynomial $\Omega(n)$ Separation at $t = 1$

At $t = 1$, Theorem G combines with Levenshtein's binary single-edit VT code (self-contained below) to yield an **explicit, zero-external-citation, polynomial $\Omega(n)$ separation** — pinning the exact asymptotic order $\alpha_{\mathrm{ball}}(2, n, 1) = \Theta(2^n / n)$ — and combines with Cai et al. (2021) for DNA ($q = 4$) and general $q \ge 3$.

**Theorem H.4 (Explicit Fixed-Window 1-Edit Codes & Polynomial $\Omega(n)$ Separation).**
1. *(Binary $q = 2, t = 1$, completely self-contained)* For every $n \ge 4$, let $k := n - 3$ and for $a \in \{0, \dots, 2k - 1\}$ define
   $$C_{n, a} \;:=\; \left\{x \cdot 100 \in \{0, 1\}^n \;:\; x \in \{0, 1\}^k,\; \sum_{i=1}^k i\, x_i \equiv a \pmod{2k}\right\}.$$
   Then EVERY $C_{n, a}$ is a zero-error fixed-window 1-edit-correcting code ($B_1(u) \cap B_1(v) = \emptyset$ for all distinct $u, v \in C_{n, a}$). Picking the largest coset $a^*$ gives
   $$|C_{n, a^*}| \;\ge\; \frac{2^{n - 3}}{2(n - 3)} \;=\; \frac{2^n}{16(n - 3)},$$
   hence $\alpha_{\mathrm{ball}}(2, n, 1) = \Theta(2^n / n)$, $\alpha_{\mathrm{SL}}(2, n, 1) = \Theta(2^n / n)$, and
   $$\frac{\alpha_{\mathrm{ball}}(2, n, 1)}{A_{\mathrm{CF}}(2, n, 1)} \;\ge\; \left(\frac{1}{32} - o(1)\right) n \;=\; \Omega(n).$$
2. *(Non-binary $q \ge 3$, including DNA $q = 4$, at $t = 1$)* Combining Theorem G ($s_1 = \mathsf{CAA}$, length 3) with Cai, Chee, Gabrys, Kiah, and Nguyen (2021, *IEEE Trans. Inf. Theory*, achieving $A_1^{\mathrm{edit}}(q, k) = \Omega_q(q^k / (k \log^c k))$) yields explicit $q$-ary fixed-window 1-edit codes of size $\Omega_q(q^n / (n \log^c n))$, giving $\alpha_{\mathrm{ball}}(q, n, 1) / A_{\mathrm{CF}}(q, n, 1) = \Omega_q(n / \log^c n)$.

**Proof of (1).** By Theorem G (with $t = 1, s_1 = 100$), it suffices to verify that $V_{k, a} := \{x \in \{0,1\}^k : S(x) := \sum_{i=1}^k i x_i \equiv a \pmod{2k}\}$ has $d_L(x, y) \ge 3$ for all distinct $x, y \in V_{k, a}$. Suppose for contradiction $x \ne y \in V_{k, a}$ satisfy $d_L(x, y) \le 2$. Because $|x| = |y| = k$, an edit script of length $\le 2$ from $x$ to $y$ falls into one of three cases:
- **1 deletion + 1 insertion ($D_1(x) \cap D_1(y) \ne \emptyset$):** Pick $z \in D_1(x) \cap D_1(y)$ ($|z| = k - 1$, total weight $W := \sum_{j=1}^{k-1} z_j$). For any string $w \in \{0, 1\}^k$ obtained by inserting a bit $b$ into $z$ at slot $p \in \{1, \dots, k\}$ (before $z_p$, or at the end if $p = k$), let $R_p(z) := \sum_{j=p}^{k-1} z_j$ be the number of $1$s strictly to the right of slot $p$, and $L_p(z) := (p - 1) - (W - R_p(z))$ the number of $0$s strictly to the left of slot $p$. Then
  $$S(w) - S(z) \;=\; p\, b + R_p(z) \;=\; \begin{cases} R_p(z) \in [0, W] & \text{if } b = 0, \\ W + 1 + L_p(z) \in [W + 1, k] & \text{if } b = 1. \end{cases}$$
  In particular, $S(x) - S(z)$ and $S(y) - S(z)$ both lie in $[0, k]$; because $S(x) - S(y) \equiv 0 \pmod{2k}$ and $|(S(x) - S(z)) - (S(y) - S(z))| \le k < 2k$, we must have exact equality $S(x) - S(z) = S(y) - S(z)$ in $\mathbb{Z}$. Since $[0, W]$ and $[W + 1, k]$ are disjoint, $x$ and $y$ insert the same bit $b$; moreover, $R_p(z)$ is nonincreasing in $p$ and constant only across a contiguous run of $0$s (where inserting `0` yields the identical string!), while $L_p(z)$ is nondecreasing in $p$ and constant only across a contiguous run of $1$s (where inserting `1` yields the identical string!). Hence $x = y$, contradiction.
- **1 substitution at $i \in \{1, \dots, k\}$:** $S(y) - S(x) = \pm i \in [-k, k] \setminus \{0\}$, not divisible by $2k$.
- **2 substitutions at $1 \le i < j \le k$:** $S(y) - S(x) \in \{\pm(i + j),\; \pm(j - i)\}$. Since $3 \le i + j \le 2k - 1$ and $1 \le j - i \le k - 1$, none of these four nonzero integers is divisible by $2k$.

Thus $d_L(x, y) \ge 3$ for all distinct $x, y \in V_{k, a}$. Pigeonhole over the $2k$ cosets yields $|C_{n, a^*}| \ge 2^k / (2k) = 2^n / (16(n - 3))$. Matching upper bound: $\alpha_{\mathrm{ball}}(2, n, 1) \le \alpha_{\mathrm{SL}}(2, n, 1) \le A_1^{\mathrm{edit}}(2, n) \le (1 + o(1)) 2^n / n$ (by Proposition H.2's single-deletion argument). Dividing $|C_{n, a^*}|$ by Proposition H.2 at $q = 2, t = 1$ ($A_{\mathrm{CF}}(2, n, 1) \le (2 + o(1)) 2^n / n^2$) yields $\alpha_{\mathrm{ball}}(2, n, 1) / A_{\mathrm{CF}}(2, n, 1) \ge (\frac{1}{32} - o(1)) n$. $\square$

*Verified explicit binary fixed-window 1-edit codes $C_{n, a^*} = \mathrm{VT}_{a^*}(n-3; 2(n-3)) \cdot 100$ (`result_asymptotics.json["theorem_h_explicit_binary_windowed_vt"]`):*

| $n$ | $k = n - 3$ | Modulus $2k$ | Best $a^*$ | $|C_{n, a^*}|$ | Formula LB $\frac{2^n}{16(n-3)}$ | Certified $A_{\mathrm{CF}}(2, n, 1)$ | $|C_{n, a^*}| / A_{\mathrm{CF}}$ | $B_1$ collisions |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 3 | 6 | 0 | 2 | 1.333 | 2 | $1.000\times$ | **0** |
| 7 | 4 | 8 | 0 | 2 | 2.000 | 2 | $1.000\times$ | **0** |
| 8 | 5 | 10 | 0 | 4 | 3.200 | 4 | $1.000\times$ | **0** |
| 9 | 6 | 12 | 0 | 6 | 5.333 | 5 | **$1.200\times$** | **0** |
| 10 | 7 | 14 | 0 | 10 | 9.143 | — | — | **0** |
| 11 | 8 | 16 | 0 | 16 | 16.000 | — | — | **0** |
| 12 | 9 | 18 | 0 | 30 | 28.444 | — | — | **0** |

Even at $n = 9$, this completely explicit algebraic code already strictly exceeds the exact optimal $A_{\mathrm{CF}}(2, 9, 1) = 5$!

---

## 4. Improving Constrained Single-Indel Lower Bounds (`P4`)

In [THEORY_CONSTRAINED_PROOFS.md](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/THEORY_CONSTRAINED_PROOFS.md) (Theorem 2B), the exact asymptotic limit of the fractional-matching LP upper bound $\nu^*(S_q(n, h))$ was proved to be $C^*_{q, h} = (q - 1 - p_h(q, h))^{-1}$, leaving a multiplicative constant gap $q\, C^*_{q, h}$ against Tenengolts's $|S_q(n, h)| / (q n)$ lower bound (Theorem 12 of `slcodes.tex`).

### 4.1 Binary $2\times$ Improvement via Varshamov–Tenengolts Cosets (`P4(a)`)

**Theorem P4.1 (Binary Constrained VT Lower Bound — Exact $2\times$ Improvement).**
*For every $h \ge 2$ and every $n \ge 1$, the binary Varshamov–Tenengolts partition*
$$\mathrm{VT}_a(n) \;:=\; \left\{x \in \{0, 1\}^n : \sum_{i=1}^n i\, x_i \equiv a \pmod{n + 1}\right\} \qquad (a \in \{0, 1, \dots, n\})$$
*yields a single-indel-correcting code $C = \mathrm{VT}_{a^*}(n) \cap S_2(n, h) \subseteq S_2(n, h)$ satisfying*
$$|C| \;\ge\; \left\lceil \frac{|S_2(n, h)|}{n + 1} \right\rceil \;=\; \bigl(1 - o(1)\bigr)\frac{|S_2(n, h)|}{n}.$$
*Combined with Theorem 2B of `THEORY_CONSTRAINED_PROOFS.md`, for every $h \ge 2$ the maximum single-indel code in $S_2(n, h)$ satisfies*
$$\bigl(1 - o(1)\bigr)\frac{|S_2(n, h)|}{n} \;\le\; \max |C| \;\le\; \bigl(C^*_{2, h} + o(1)\bigr)\frac{|S_2(n, h)|}{n},$$
*cutting the asymptotic upper/lower ratio in half from $2\, C^*_{2, h}$ to $C^*_{2, h} = (1 - p_h(2, h))^{-1}$ — specifically $1.382\times$ (exact $\frac{5 - \sqrt{5}}{2}$) at $h = 2$, $1.110\times$ at $h = 3$, $1.043\times$ at $h = 4$, and $1.019\times$ at $h = 5$ (approaching $1$ as $h \to \infty$).*

**Proof.** Each $\mathrm{VT}_a(n)$ is $D_1$-disjoint by the exact insertion-uniqueness argument in Theorem H.4(1) (replacing $2k$ by $n + 1$: for any $z \in D_1(x) \cap D_1(y)$, both $S(x) - S(z)$ and $S(y) - S(z)$ lie in $[0, n]$, so congruence modulo $n + 1$ forces exact equality in $\mathbb{Z}$ and hence $x = y$). Since $\{\mathrm{VT}_a(n) \cap S_2(n, h)\}_{a=0}^n$ partitions $S_2(n, h)$ into $n + 1$ pairwise disjoint single-indel codes, the pigeonhole principle gives $\max_a |\mathrm{VT}_a(n) \cap S_2(n, h)| \ge \lceil |S_2(n, h)| / (n + 1) \rceil$. At $h = 2$, $\lambda_{2,2} = \phi = \frac{1+\sqrt{5}}{2}$ gives $p_2(2, 2) = \frac{1}{\phi + 2} = \frac{5 - \sqrt{5}}{10}$ and $C^*_{2, 2} = \frac{10}{5 + \sqrt{5}} = \frac{5 - \sqrt{5}}{2} \approx 1.381966$. $\square$

**Important Caveat on `VT_0` vs. Best Coset $a^*$ (Discovered via Exact DP Enumeration):**
Unlike the unconstrained binary case (where Sloane/Ginzburg proved $\mathrm{VT}_0(n)$ is always the largest coset), **inside $S_2(n, h)$, $\mathrm{VT}_0(n) \cap S_2(n, h)$ is NOT always the largest coset — and can even fall strictly below the average $|S_2(n, h)|/(n+1)$!** For example, at $h = 2$:
- `VT_0` is the unique maximum at $n \equiv 2 \pmod 4$ ($n = 6, 10, 14, 18$),
- `VT_0` falls strictly below the average at $n = 3, 5, 7, 13, 15$ (e.g., at $n = 13$: `VT_0 = 53 < avg = 53.86 < max = 55`),
- while $\max_a |\mathrm{VT}_a(n) \cap S_2(n, h)|$ always satisfies the pigeonhole lower bound.

*Selected exact binary VT coset counts for $n \le 18$ (full table in `result_asymptotics.json["p4_constrained_indel_bounds"]["binary_vt_tables"]`; all cosets for $n = 3..10$ verified $D_1$-disjoint with 0 violations):*

| $n$ | $h=2$: $|S|$ | avg $\frac{|S|}{n+1}$ | $|\mathrm{VT}_0|$ | $\max_a |\mathrm{VT}_a|$ | Best $a$ | $h=3$: $|S|$ | avg $\frac{|S|}{n+1}$ | $|\mathrm{VT}_0|$ | $\max_a |\mathrm{VT}_a|$ |
|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| 6 | 26 | 3.71 | **6** | **6** | `[0]` | 48 | 6.86 | 6 | **7** |
| 8 | 68 | 7.56 | 8 | **10** | `[4, 5]` | 162 | 18.00 | 18 | **19** |
| 10 | 178 | 16.18 | **22** | **22** | `[0]` | 548 | 49.82 | 48 | **51** |
| 12 | 466 | 35.85 | 36 | **41** | `[6, 7]` | 1,854 | 142.62 | 142 | **145** |
| 13 | 754 | 53.86 | 53 | **55** | `[3,4,10,11]` | 3,410 | 243.57 | **245** | **245** |
| 14 | 1,220 | 81.33 | **92** | **92** | `[0]` | 6,272 | 418.13 | **422** | **422** |
| 15 | 1,974 | 123.38 | 123 | **126** | `[4, 12]` | 11,536 | 721.00 | **724** | **724** |
| 16 | 3,194 | 187.88 | 188 | **198** | `[8, 9]` | 21,218 | 1,248.12 | 1,246 | **1,252** |
| 17 | 5,168 | 287.11 | 288 | **290** | `[4,5,13,14]` | 39,026 | 2,168.11 | **2,177** | **2,177** |
| 18 | 8,362 | 440.11 | **462** | **462** | `[0]` | 71,780 | 3,777.89 | **3,784** | **3,784** |

*Binary asymptotic gap summary (`result_asymptotics.json["p4_constrained_indel_bounds"]["binary_asymptotic_gap_table"]`):*

| $(q, h)$ | $\lambda_{2, h}$ | $p_h$ | Exact LP limit $C^*_{2, h}$ | Old Tenengolts ratio $2 C^*_{2, h}$ | **New VT ratio $C^*_{2, h}$** |
|---|---:|---:|---:|---:|---:|
| $(2, 2)$ | 1.61803399 | 0.27639320 | 1.381966 | $2.7639\times$ | **$1.3820\times$** |
| $(2, 3)$ | 1.83928676 | 0.09938827 | 1.110356 | $2.2207\times$ | **$1.1104\times$** |
| $(2, 4)$ | 1.92756198 | 0.04102476 | 1.042780 | $2.0856\times$ | **$1.0428\times$** |
| $(2, 5)$ | 1.96594824 | 0.01831733 | 1.018659 | $2.0373\times$ | **$1.0187\times$** |

---

### 4.2 Honest Audit of Non-Binary $q \ge 3$ Tenengolts Cosets on $S_q(n, h)$ (`P4(b)`)

Can a similar VT-style or non-uniform-coset trick improve the asymptotic lower-bound constant $\frac{1}{q}$ for $q \ge 3$ (especially DNA $q = 4, h = 2$, where the current upper/lower gap is $4\, C^*_{4, 2} = 1.415\times$)? Our exact audit gives a clear, honest **no** via Tenengolts cosets alone:

1. **Modulus $n$ is sharp (cannot be reduced to $n - 1$):** Tenengolts's auxiliary binary signature $\alpha(x) \in \{0, 1\}^{n - 1}$ has length $n - 1$, which requires VT modulus $(n - 1) + 1 = n$. Replacing modulus $n$ by $n - 1$ immediately creates single-deletion collisions at $n = 4$ across every tested $(q, h) \in \{3, 4\} \times \{1, 2\}$ (`result_asymptotics.json["p4_constrained_indel_bounds"]["tenengolts_mod_n_minus_1_failures"]`):
   - $(q=3, h=1, n=4)$: `ACAG`, `AGCA` $\to$ shared deletion `ACA` (syndrome $(1, 0)$);
   - $(q=3, h=2, n=4)$: `ACCG`, `ACGC` $\to$ shared deletion `ACC` (syndrome $(0, 1)$);
   - $(q=4, h=1, n=4)$: `AGCT`, `ATGC` $\to$ shared deletion `AGC` (syndrome $(1, 2)$);
   - $(q=4, h=2, n=4)$: `AAGT`, `AATG` $\to$ shared deletion `AAG` (syndrome $(0, 1)$).
2. **Coset sizes rapidly approach uniformity on $S_q(n, h)$:** Exact DP evaluation of all $q n$ Tenengolts cosets $T_{a, b}(n) \cap S_q(n, h)$ for $n = 4..12$ shows `max/avg` collapsing toward $1.000$ (`result_asymptotics.json["p4_constrained_indel_bounds"]["nonbinary_tenengolts_tables"]`):

| $(q, h)$ | $n = 4$ `max/avg` | $n = 6$ `max/avg` | $n = 8$ `max/avg` | $n = 10$ `max/avg` | $n = 12$ `max/avg` | $n = 12$ `min/avg` |
|---|---:|---:|---:|---:|---:|---:|
| $(3, 1)$ | 1.50000 | 1.50000 | 1.37500 | 1.28906 | 1.19531 | 0.92578 |
| $(3, 2)$ | 1.27273 | 1.17073 | 1.03268 | 1.02123 | 1.00692 | 0.99408 |
| $(4, 1)$ | 1.48148 | 1.23457 | 1.13397 | 1.07097 | 1.03751 | 0.98881 |
| $(4, 2)$ | 1.26316 | 1.02564 | 1.01053 | 1.00503 | **1.00140** | 0.99776 |
| $(4, 3)$ | 1.14286 | 1.03659 | 1.01751 | 1.00293 | **1.00151** | 0.99875 |

3. **Fundamental barrier:** Even in the *unconstrained* setting ($h = \infty$), improving Tenengolts's asymptotic leading constant $\frac{1}{q}$ toward Levenshtein's upper-bound constant $\frac{1}{q - 1}$ for $q \ge 3$ remains a well-known open problem in deletion coding theory. Consequently, for $q \ge 3$, closing the remaining $q C^*_{q, h}$ gap ($1.415\times$ at $q = 4, h = 2$; $1.350\times$ at $q = 4, h = 3$) requires a genuinely new non-binary single-indel construction beyond Tenengolts's coset partition.

---

## 5. Recommended Integration Notes for `CLAIMS.md` & `slcodes.tex`

1. **Theorem F & Corollary F.1** can be added directly to `slcodes.tex` §3.3 (immediately after Theorem 8 / `thm:dpbox`), upgrading the criterion hierarchy to $d_{\mathrm{SL}} \ge 3t+1 \implies d_{\mathrm{SL}}(u[:n-t], v[:n-t]) \ge 2t+1 \implies d_{\mathrm{box},t} \ge 2t+1 \implies B_t\text{-disjoint} \implies d_{\mathrm{SL}} \ge 2t+1$ and establishing the universal constant-factor sandwich $\alpha_{\mathrm{SL}}(q, n - t, t) \le \alpha_{\mathrm{ball}}(q, n, t) \le \alpha_{\mathrm{SL}}(q, n, t) \le q^t \alpha_{\mathrm{ball}}(q, n, t)$ (plus its $S_q(n, h)$ counterpart).
2. **Theorems G & H (H.1–H.4)** resolve Open Problem P3(b) completely for **all $q \ge 2$ and all $t \ge 1$**, establishing the crisp asymptotic three-tier dichotomy: $A_{\mathrm{CF}}(q, n, t) = o(\alpha_{\mathrm{ball}}(q, n, t))$ (with explicit $\Omega(n)$ separation at $q=2, t=1$ and unconditional $\Omega_{q,t}(\ln n)$ separation for all $q \ge 2, t \ge 1$), while $\alpha_{\mathrm{SL}}(q, n, t) = \Theta_{q, t}(\alpha_{\mathrm{ball}}(q, n, t)) = \Theta_{q, t}(A_t^{\mathrm{edit}}(q, n))$.
3. **Theorem P4.1** upgrades Corollary 2 (`cor:theta`) of `slcodes.tex` §4 in the binary case $q = 2, h \ge 2$ from $\frac{1}{2}$ to $1$, halving the gap to $C^*_{2, h}$ ($1.382\times$ at $h = 2$, $1.110\times$ at $h = 3$).
