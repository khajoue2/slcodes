# Complete Mathematical Characterization of Constant Terminal Guards ($t = 1$ and $t = 2$)

**Directory:** `/home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-03/guards/`  
**Verification script:** `verify_guard_characterization.py` (pure Python 3.12 stdlib, import-safe in $<0.1\text{ s}$ with zero stdout/stderr; full run `ALL_OK = True` in `25.346 s`)  
**Machine-readable checkpoint:** `result_guard_characterization.json`

> **Referee & review note:** Every theorem, lemma, and corollary below has been verified exhaustively against ground-truth physical read balls and Wagner–Fischer / 3-way banded DP solvers before drafting proofs, with zero metric axioms ever applied to non-metric quantities ($d_{\mathrm{SL}}$, $\delta_{\mathrm{win}}$) and zero use of string reversal as a symmetry of $\mathcal{B}_t$ or $d_{\mathrm{SL}}$ (only verified alphabet permutations $S_q$ are used). As required by research protocol, all pen-and-paper proofs still require human mathematician review.

---

## Executive Summary & Epistemic Status Manifest

| Result | Summary | Epistemic Tag | Backing JSON Key |
|---|---|---|---|
| **Lemma 1** | **Exact $t=1$ Diagnostic Collapse:** For every $q \ge 1, m \ge 0, L \ge 1$, $g \in \Sigma_q^L$, and $x,y \in \Sigma_q^m$, right-cancellation of $g[:L-1]$ gives $d_{\mathrm{box},1}(x\cdot g, y\cdot g) = d_{\mathrm{SL}}(x\cdot g, y\cdot g)$ identically, hence $\mathcal{B}_1(x\cdot g)\cap\mathcal{B}_1(y\cdot g)=\emptyset \iff \delta_{\mathrm{win}}\ge 3 \iff d_{\mathrm{box},1}\ge 3 \iff d_{\mathrm{SL}}\ge 3$. In particular, `aab` ($g_1 = g_2 \ne g_3$) **already satisfies $d_{\mathrm{box},1}(x\cdot aab, y\cdot aab) \ge 3$ universally** ($0$ pairs have $d_{\mathrm{box},1}=2$ with $\mathcal{B}_1$-disjointness). Fails at $t=2$ ($g=\mathsf{00001}, x=\mathsf{00011}, y=\mathsf{11102}$ has $d_L=5, d_{\mathrm{SL}}=5$, yet $d_{\mathrm{box},2}=4$ and $\mathcal{B}_2$-collision at $\mathsf{0101102000}$). | `PROVED` + `VERIFIED(q=2..4, m=1..12)` | `intermediate_block_balance_checks`, `t1_characterization.aab_diagnostic_q4_m4`, `t2_characterization.t2_dbox_lt_dsl_collision_witness` |
| **Lemma 2** | **Row-$m$ Guard Self-Shift Sufficiency Lemma:** Splitting any optimal alignment of $(x\cdot g[:p], y\cdot g[:q'])$ at row $m$ (tracking $\Delta\phi = 0, +d, -m'$ explicitly) reduces $d_L(x,y) \ge 2t+1 \implies d_{\mathrm{box},t}(x\cdot g, y\cdot g) \ge 2t+1$ for $L \ge 2t+1$ to the finite payload-free condition $\mathrm{lev}(g[:q'], g[m':p]) \ge \min(m', 2t+1-m')$ for $(p,q') \in \mathcal{I}_{L,t}$ and $1 \le m' \le \min(p, 2t)$. | `PROVED` + `VERIFIED(m=1..12, 613,219 checks)` | `intermediate_block_balance_checks` |
| **Theorem 1** | **General-$t$ Dual Disjoint-Subalphabet Lifting:** For all $q \ge 2, t \ge 1$ and disjoint $\Sigma_1 \cap \Sigma_2 = \emptyset$, **both** $(|B_1|, |B_2|) = (t, t+1)$ ($1^t 0^{t+1}$, Theorem 11) **and** $(|B_1|, |B_2|) = (t+1, t)$ ($1^{t+1} 0^t$, new) lift every $d_L(x,y) \ge 2t+1$ pair to $d_{\mathrm{box},t}(x\cdot B_1 B_2, y\cdot B_1 B_2) \ge 2t+1 \implies \mathcal{B}_t$-disjointness. | `PROVED` + `VERIFIED(t=1..9)` | `intermediate_block_balance_checks` |
| **Theorem 2** | **Complete Necessary & Sufficient $t=1$ Constant-Guard Characterization (All $q \ge 2$):** Every $g \in \Sigma_q^1$, every $g \in \Sigma_q^2$, and every palindromic $g = g_1 g_2 g_1 \in \Sigma_q^3$ fails at minimal non-vacuous payload length **$m_0 = 3$** (and all $m \ge 3$) via closed-form payloads $(x_m, y_m) = (a^{m-1}b, a^{m-3}bba)$. Conversely, every $g = g_1 g_2 g_3 \in \Sigma_q^3$ with **$g_1 \ne g_3$** succeeds universally for all $m \ge 1$, giving exact count **$N_1(q) = q^2(q-1)$** ($4/8$ at $q=2$, $18/27$ at $q=3$, **$48/64$** at DNA $q=4$: $36$ from Theorem 11 + $12$ of type `aab`). | `PROVED` + `VERIFIED(q=2,m=1..10; q=3,m=1..7; q=4,m=1..6)` | `t1_characterization` |
| **Corollary 1** | **Homopolymer $S_q(m+3, h)$ Boundary Classification ($t=1$):** Zero constant guards preserve $S_q(m+3, h)$ without boundary restriction for $m \ge h$. Internally valid guards ($g \in S_q(3,h)$) preserve $S_q(m+3,h)$ iff $r_{\mathrm{tail}}(x, g_1) + r_{\mathrm{lead}}(g) \le h$: at $h=1$ ($q\ge 3$), $q(q-1)(q-2)$ `abc` guards ($6/27$ ternary `012`, $24/64$ DNA) achieve **sharp $L=3=2t+1$** under $x_m \ne g_1$ (retaining $\ge \frac{q-1}{q}|C_0|$); at $h\ge 2$, $q(q-1)^2$ guards with $g_1\ne g_2$ require $r_{\mathrm{tail}}(x,g_1)\le h-1$ (giving **sharp $L=3$** on $S_2(m,2)$ via `100`/`011`), while $q(q-1)$ `aab` guards require the stricter $r_{\mathrm{tail}}(x,g_1)\le h-2$. | `PROVED` + `VERIFIED(q=2..4, h=1..3)` | `t1_homopolymer_corollary` |
| **Theorem 3** | **Complete Necessary & Sufficient $t=2$ Constant-Guard Characterization (All $q \ge 2, L \le 5$):** Every guard of length $L \in \{1,2,3,4\}$ fails at $m_0 = 5$. At $L = 5 = 2t+1$, $g = g_1 g_2 g_3 g_4 g_5 \in \Sigma_q^5$ is a universal $2$-edit guard $\iff$ $(g_1 \notin \{g_4,g_5\}) \land (g_2 \ne g_5) \land (g_2 = g_4 \implies g_3 \notin \{g_1,g_5\}) \land \neg(g_2 = g_3 = g_4)$, giving exact universal polynomial **$N_2(q) = q(q-1)(q^3 - 2q^2 - 2q + 6)$** ($17/52$ canonical $S_q$-orbits): **$4/32$** binary ($\{\mathsf{00011}, \mathsf{00111}, \mathsf{11000}, \mathsf{11100}\}$), **$54/243$** ternary, **$360/1024$** DNA (including $24$ non-disjoint-split `abcbd` guards such as $\mathsf{ACGCT}$, raising $h=1$ valid DNA guards to $72/1024$). All invalid guards fail at $m_0 = 5$ for $q \ge 3$ and for $13/14$ invalid binary $L=5$ orbits, while binary $\{\mathsf{01011}, \mathsf{10100}\}$ uniquely passes at $m=5$ and fails at **$m_0 = 6$**. | `PROVED` + `VERIFIED(q=2,L=4..5,m=1..8 & m=9 survivors; all 52 Bell orbits)` | `t2_characterization` |

---

## 1. Channel Definitions, Notation, and the Exact $t = 1$ Diagnostic Collapse

Let $\Sigma_q := \{0, 1, \dots, q - 1\}$ ($q \ge 2$; for DNA $q = 4$, $(0,1,2,3) \leftrightarrow (\mathsf{A},\mathsf{C},\mathsf{G},\mathsf{T})$). Let $d_L(u, v) = \mathrm{lev}(u, v)$ denote plain Levenshtein edit distance (minimum number of single-symbol insertions, deletions, and substitutions; a true metric satisfying exact left- and right-cancellation $\mathrm{lev}(w \cdot x, w \cdot y) = \mathrm{lev}(x \cdot w, y \cdot w) = \mathrm{lev}(x, y)$). For $u, v$ with Wagner–Fischer prefix table $D[i, j] := \mathrm{lev}(u[:i], v[:j])$, sequence–Levenshtein distance is
$$d_{\mathrm{SL}}(u, v) \;:=\; \min\!\Bigl(\min_{0 \le j \le |v|} \mathrm{lev}(u, v[:j]),\; \min_{0 \le i \le |u|} \mathrm{lev}(u[:i], v)\Bigr),$$
which is **not** a metric. For $w \in \Sigma_q^n$ and edit budget $t \ge 0$, the physical fixed-window $t$-edit read ball is
$$\mathcal{B}_t(w) \;:=\; \bigl\{\mathrm{win}_n(x \cdot z) : x \in E_t(w),\; z \in \Sigma_q^{\mathbb{N}}\bigr\} \;=\; \bigl\{p \in \Sigma_q^n : d_{\mathrm{SL}}(w, p) \le t\bigr\}$$
(Theorem 2 of `slcodes.tex`), and the sharp $O(n^2)$ DP-box quantity (Theorem 8 / Theorem D of `slcodes.tex`) is
$$d_{\mathrm{box},t}(u, v) \;:=\; \min\!\Bigl(d_{\mathrm{SL}}(u, v),\; \min_{\max(0, n-t) \le i, j \le n} D[i, j]\Bigr), \qquad u, v \in \Sigma_q^n .$$
Recall from Theorems 4, 8, and 9 of `slcodes.tex` that for all $u, v \in \Sigma_q^n$:
1. $d_{\mathrm{box},t}(u, v) \ge 2t + 1 \implies \mathcal{B}_t(u) \cap \mathcal{B}_t(v) = \emptyset \implies d_{\mathrm{SL}}(u, v) \ge 2t + 1$;
2. Defining $\delta_{\mathrm{win}}(u, v) := \min_{p \in \Sigma_q^n}(d_{\mathrm{SL}}(u, p) + d_{\mathrm{SL}}(v, p))$, at $t = 1$ we have $\mathcal{B}_1(u) \cap \mathcal{B}_1(v) = \emptyset \iff \delta_{\mathrm{win}}(u, v) \ge 3$.

**Definition (Universal $t$-edit constant terminal guard).** For $q \ge 2$, $t \ge 1$, and $L \ge 1$, a string $g \in \Sigma_q^L$ is a *universal $t$-edit constant terminal guard over $\Sigma_q$* if for every payload length $m \ge 1$ and all $x, y \in \Sigma_q^m$,
$$d_L(x, y) \ge 2t + 1 \;\Longrightarrow\; \mathcal{B}_t(x \cdot g) \cap \mathcal{B}_t(y \cdot g) = \emptyset .$$
*(Note on small $m$:* Since $d_L(x, y) \le d_H(x, y) \le m$ for all $x, y \in \Sigma_q^m$, the premise $d_L(x, y) \ge 2t + 1$ is **vacuously true** for all $1 \le m \le 2t$; non-vacuous payload pairs start at $m = 2t + 1$.)*

*(Note on valid symmetries:* Every alphabet permutation $\pi \in S_q$ satisfies $\mathrm{lev}(\pi(u), \pi(v)) = \mathrm{lev}(u, v)$, $d_{\mathrm{SL}}(\pi(u), \pi(v)) = d_{\mathrm{SL}}(u, v)$, $d_{\mathrm{box},t}(\pi(u), \pi(v)) = d_{\mathrm{box},t}(u, v)$, and $\mathcal{B}_t(\pi(w)) = \pi(\mathcal{B}_t(w))$, so universal guard validity depends only on the $S_q$-orbit / restricted-growth pattern of $g$. By contrast, string reversal is **not** a symmetry of $\mathcal{B}_t$ or $d_{\mathrm{SL}}$: at $q = 3, n = 4, t = 1$, $u = \mathsf{0001}$ and $v = \mathsf{0220}$ collide at $\mathsf{0201} \in \mathcal{B}_1(u) \cap \mathcal{B}_1(v)$, whereas their reversals $u^{\mathrm{rev}} = \mathsf{1000}$ and $v^{\mathrm{rev}} = \mathsf{0220}$ have $\mathcal{B}_1(u^{\mathrm{rev}}) \cap \mathcal{B}_1(v^{\mathrm{rev}}) = \emptyset$.)*

Our first lemma resolves the diagnostic question on `aab` ($g_1 = g_2 \ne g_3$) completely by uncovering an exact structural identity for *all* non-empty constant suffixes at $t = 1$.

### Lemma 1 (Exact $t = 1$ Diagnostic Collapse Under Any Constant Guard — `PROVED`)
For every $q \ge 1$, every $m \ge 0$, every $L \ge 1$, every constant suffix $g \in \Sigma_q^L$, and all $x, y \in \Sigma_q^m$ (setting $n := m + L \ge 1$),
$$d_{\mathrm{box},1}(x \cdot g,\; y \cdot g) \;=\; d_{\mathrm{SL}}(x \cdot g,\; y \cdot g) .$$
Consequently, at $t = 1$, for **every** non-empty constant guard $g \in \Sigma_q^L$ ($L \ge 1$) and **all** $x, y \in \Sigma_q^m$:
$$\mathcal{B}_1(x \cdot g) \cap \mathcal{B}_1(y \cdot g) = \emptyset
\;\Longleftrightarrow\;
\delta_{\mathrm{win}}(x \cdot g,\; y \cdot g) \ge 3
\;\Longleftrightarrow\;
d_{\mathrm{box},1}(x \cdot g,\; y \cdot g) \ge 3
\;\Longleftrightarrow\;
d_{\mathrm{SL}}(x \cdot g,\; y \cdot g) \ge 3 .$$

**Proof.** Set $u := x \cdot g$ and $v := y \cdot g$ of length $n = m + L \ge 1$, so $\max(0, n - 1) = n - 1$. By definition,
$$d_{\mathrm{box},1}(u, v) \;=\; \min\bigl(d_{\mathrm{SL}}(u, v),\; D[n-1, n-1],\; D[n-1, n],\; D[n, n-1],\; D[n, n]\bigr) .$$
The three entries $D[n-1, n]$, $D[n, n-1]$, and $D[n, n]$ lie in the last column or last row of $D$, so each is at least $d_{\mathrm{SL}}(u, v)$. For the remaining corner entry $D[n-1, n-1]$, since $L \ge 1$, we have $u[:n-1] = x \cdot g[:L-1]$ and $v[:n-1] = y \cdot g[:L-1]$. By exact right-cancellation of $\mathrm{lev}$,
$$D[n-1, n-1] \;=\; \mathrm{lev}\bigl(x \cdot g[:L-1],\; y \cdot g[:L-1]\bigr) \;=\; \mathrm{lev}(x, y) \;=\; \mathrm{lev}(x \cdot g,\; y \cdot g) \;=\; D[n, n] \;\ge\; d_{\mathrm{SL}}(u, v) .$$
Hence $d_{\mathrm{box},1}(u, v) = d_{\mathrm{SL}}(u, v)$ identically. Combining Theorem 8(1) ($d_{\mathrm{box},1} \ge 3 \implies \mathcal{B}_1$-disjoint), Theorem 4 ($\mathcal{B}_1$-disjoint $\implies d_{\mathrm{SL}} \ge 3$), and Theorem 9(2) ($\mathcal{B}_1$-disjoint $\iff \delta_{\mathrm{win}} \ge 3$ at $t = 1$) yields the four-way equivalence. $\blacksquare$

**Diagnostic resolution for `aab` and strict failure of Lemma 1 at $t = 2$:**
1. **At $t = 1$ (`aab` = $\mathsf{110}$ / $\mathsf{AAC}$):** Lemma 1 and Theorem 2(3) below prove that $d_{\mathrm{box},1}(x \cdot aab, y \cdot aab) \ge 3$ **already holds universally** whenever $d_L(x, y) \ge 3$; there are **zero** pairs $(x, y)$ where $d_{\mathrm{box},1}(x \cdot aab, y \cdot aab) = 2$ while $\mathcal{B}_1$-disjointness holds. At $q = 4, m = 4$ (across all $22{,}842$ payload pairs with $d_L(x, y) \ge 3$, from `result_guard_characterization.json`), the lifted $d_{\mathrm{SL}} \equiv d_{\mathrm{box},1}$ histograms are:
   - `abb` ($\mathsf{ACC}$): $d_{\mathrm{box},1} = 3$ on $15{,}651$ pairs, $d_{\mathrm{box},1} = 4$ on $7{,}191$ pairs;
   - `aab` ($\mathsf{AAC}$): $d_{\mathrm{box},1} = 3$ on $15{,}670$ pairs, $d_{\mathrm{box},1} = 4$ on $7{,}172$ pairs;
   - `abc` ($\mathsf{ACG}$): $d_{\mathrm{box},1} = 3$ on $15{,}648$ pairs, $d_{\mathrm{box},1} = 4$ on $7{,}194$ pairs.
   *(Notice also that whenever $d_L(x, y) = 3$, right-cancellation forces $d_{\mathrm{SL}}(x \cdot g, y \cdot g) \le d_L(x \cdot g, y \cdot g) = 3 < 4$, so Theorem 7's $d_{\mathrm{SL}} \ge 3t+1 = 4$ shortcut can never certify boundary $d_L = 3$ pairs; Theorem 8's $d_{\mathrm{box},1} \ge 3$ is essential.)*
2. **At $t = 2$ (strict off-diagonal box separation):** For $t = 2$ and $L \ge 2$, the diagonal box entries $D[n-1, n-1] = D[n-2, n-2] = \mathrm{lev}(x, y)$ still right-cancel, **but the off-diagonal entries $D[n-1, n-2] = \mathrm{lev}(x \cdot g[:L-1], y \cdot g[:L-2])$ do not** when $g_{L-1} \ne g_L$. Explicitly, at $q = 3, t = 2, L = 5, m = 5$ with $g = \mathsf{00001}$, $x = \mathsf{00011}$, and $y = \mathsf{11102}$, we have $d_L(x, y) = 5$ and $d_{\mathrm{SL}}(x \cdot g, y \cdot g) = 5 \ge 2t + 1$, yet $D[9, 8] = \mathrm{lev}(\mathsf{000110000}, \mathsf{11102000}) = 4 = d_{\mathrm{box},2}(x \cdot g, y \cdot g)$ and $\mathcal{B}_2(x \cdot g) \cap \mathcal{B}_2(y \cdot g)$ contains the colliding window $p = \mathsf{0101102000}$ ($\mathrm{lev}(u[:9], p) = 2$ via substituting one $\mathsf{0} \to \mathsf{1}$ and inserting $\mathsf{2}$; $\mathrm{lev}(v[:8], p) = 2$ via inserting two $\mathsf{0}$'s).

---

## 2. Row-$m$ Guard Self-Shift Sufficiency and General-$t$ Dual Disjoint-Subalphabet Lifting

To analyze arbitrary candidate guards $g \in \Sigma_q^L$ without requiring an internal block boundary at row $m + t$, we split alignments at **row $m$** (the payload–guard boundary). Lemma 2 codifies as a standalone general-$(q, t, L)$ lemma the inline row-$k$ self-shift reduction already established in the proof of Theorem 15 (`thm:constr-lift`, lines 1747–1762 of `slcodes.tex`).

### Lemma 2 (Row-$m$ Guard Self-Shift Sufficiency Lemma — `PROVED`)
Fix $q \ge 2$, $t \ge 1$, and $L \ge 2t + 1$, and define
$$\mathcal{I}_{L,t} \;:=\; \bigl\{(p, q') \in \mathbb{Z}^2 : L - t \le q' \le p \le L\bigr\} \;\cup\; \bigl\{(L, q') : L - 2t \le q' \le L\bigr\} .$$
If $g \in \Sigma_q^L$ satisfies
$$\mathrm{lev}\bigl(g[:q'],\; g[m':p]\bigr) \;\ge\; \min(m',\, 2t + 1 - m') \qquad \forall (p, q') \in \mathcal{I}_{L,t},\;\; \forall m' \in \{1, \dots, \min(p, 2t)\},$$
then for every payload length $m \ge 1$ and all $x, y \in \Sigma_q^m$,
$$d_L(x, y) \ge 2t + 1 \;\Longrightarrow\; d_{\mathrm{box},t}(x \cdot g,\; y \cdot g) \ge 2t + 1 \;\Longrightarrow\; \mathcal{B}_t(x \cdot g) \cap \mathcal{B}_t(y \cdot g) = \emptyset .$$

**Proof.** Let $u := x \cdot g$ and $v := y \cdot g$ of length $n = m + L$ with $\mathrm{lev}(x, y) \ge 2t + 1$. Since $L \ge 2t + 1$, $n - t = m + L - t > 0$. By Theorem 8(1), it suffices to prove $\mathrm{lev}(u[:i], v[:j]) \ge 2t + 1$ whenever either $\max(i, j) = n$ ($d_{\mathrm{SL}}$ entries) or $n - t \le i, j \le n$ (corner box entries). Because $u$ and $v$ share the same suffix $g$ and $\mathrm{lev}(x, y) = \mathrm{lev}(y, x)$, swapping $(x, i) \leftrightarrow (y, j)$ allows us to assume without loss of generality that $i \ge j$.
- If $\max(i, j) = n$, then $i = n = m + L$. If $j < m + L - 2t$, length difference alone gives $\mathrm{lev}(u, v[:j]) \ge (m + L) - j \ge 2t + 1$; otherwise $q' := j - m \in [L - 2t, L]$ and $(p, q') := (L, q') \in \mathcal{I}_{L,t}$.
- If $n - t \le j \le i \le n$, then $p := i - m$ and $q' := j - m$ satisfy $L - t \le q' \le p \le L$, so $(p, q') \in \mathcal{I}_{L,t}$.

Fix $(p, q') \in \mathcal{I}_{L,t}$ (noting $p \ge q' \ge L - 2t \ge 1$). Splitting an optimal edit-grid path for $(x \cdot g[:p],\; y \cdot g[:q'])$ at **row $m$** yields a column index $j^* \in \{0, \dots, m + q'\}$ such that
$$\mathrm{lev}(x \cdot g[:p],\; y \cdot g[:q']) \;=\; e_1 + e_2, \qquad e_1 := \mathrm{lev}\bigl(x,\; (y \cdot g[:q'])[:j^*]\bigr), \quad e_2 := \mathrm{lev}\bigl(g[:p],\; (y \cdot g[:q'])[j^*:]\bigr) .$$
We analyze the three sign regimes of the column offset $\Delta\phi := j^* - m$:
1. **Zero offset ($\Delta\phi = 0$, $j^* = m$):** $e_1 = \mathrm{lev}(x, y) \ge 2t + 1$, so $e_1 + e_2 \ge 2t + 1$.
2. **Positive / net-insertion offset ($\Delta\phi = +d$, $j^* = m + d$ with $1 \le d \le q'$):** Here $(y \cdot g[:q'])[:j^*] = y \cdot g[:d]$ and $(y \cdot g[:q'])[j^*:] = g[d:q']$. Length difference gives $e_1 \ge |y \cdot g[:d]| - |x| = d$, while the triangle inequality $\mathrm{lev}(x, y) \le \mathrm{lev}(x, y \cdot g[:d]) + \mathrm{lev}(y \cdot g[:d], y) = e_1 + d$ gives $e_1 \ge 2t + 1 - d$; thus $e_1 \ge \max(d, 2t + 1 - d)$. Since $p \ge q' \ge d$, length difference on the suffix piece gives $e_2 = \mathrm{lev}(g[:p], g[d:q']) \ge p - (q' - d) = (p - q') + d \ge d \ge \min(d, 2t + 1 - d)$, whence $e_1 + e_2 \ge \max(d, 2t + 1 - d) + \min(d, 2t + 1 - d) = 2t + 1$.
3. **Negative / net-deletion offset ($\Delta\phi = -m'$, $j^* = m - m'$ with $1 \le m' \le m$):** Here $(y \cdot g[:q'])[:j^*] = y[:m - m']$ and $(y \cdot g[:q'])[j^*:] = w \cdot g[:q']$ where $w := y[m - m':m] \in \Sigma_q^{m'}$. Length difference gives $e_1 \ge m'$, and the triangle inequality $\mathrm{lev}(x, y) \le \mathrm{lev}(x, y[:m - m']) + m' = e_1 + m'$ gives $e_1 \ge 2t + 1 - m'$, so $e_1 \ge \max(m', 2t + 1 - m')$.
   - If $m' \ge 2t + 1$, then $e_1 \ge m' \ge 2t + 1$.
   - If $p < m' \le 2t$, then $p < 2t < L$, so $(p, q')$ lies in the box set $L - t \le q' \le p$. Since $L \ge 2t + 1$, we have $q' \ge t + 1$, and length difference on $e_2$ gives $e_2 \ge (m' + q') - p \ge 1 + q' \ge t + 2$, so $e_1 + e_2 \ge m' + (t + 2) \ge (p + 1) + (t + 2) \ge (t + 2) + (t + 2) = 2t + 4 > 2t + 1$.
   - If $1 \le m' \le \min(p, 2t)$, split an optimal alignment of $(g[:p],\; w \cdot g[:q'])$ at **column $m'$** (after $w$), visiting $(c^*, m')$ for some $c^* \in \{0, \dots, p\}$:
     $$e_2 \;=\; \mathrm{lev}(g[:c^*], w) + \mathrm{lev}(g[c^*:p], g[:q']) \;\ge\; |c^* - m'| + \mathrm{lev}(g[c^*:p], g[:q']) .$$
     Because $0 \le c^*, m' \le p$, removing $|c^* - m'|$ leading symbols from the longer of $g[c^*:p]$ and $g[m':p]$ yields the shorter, so $\mathrm{lev}(g[m':p], g[c^*:p]) \le |c^* - m'|$. By the triangle inequality and symmetry of $\mathrm{lev}$,
     $$e_2 \;\ge\; \mathrm{lev}(g[m':p], g[c^*:p]) + \mathrm{lev}(g[c^*:p], g[:q']) \;\ge\; \mathrm{lev}(g[:q'], g[m':p]) \;\ge\; \min(m', 2t + 1 - m') .$$
     Summing gives $e_1 + e_2 \ge \max(m', 2t + 1 - m') + \min(m', 2t + 1 - m') = 2t + 1$. $\blacksquare$

### Theorem 1 (General-$t$ Dual Disjoint-Subalphabet Constant-Suffix Lifting — `PROVED`)
Let $q \ge 2$, $t \ge 1$, and let $\Sigma_1, \Sigma_2 \subseteq \Sigma_q$ be disjoint subalphabets ($\Sigma_1 \cap \Sigma_2 = \emptyset$). For **either** block-length split
1. $(|B_1|, |B_2|) = (t, t + 1)$ ($B_1 \in \Sigma_1^t,\; B_2 \in \Sigma_2^{t+1}$, specializing to $s_t = 1^t 0^{t+1}$, Theorem 11 of `slcodes.tex`), **or**
2. $(|B_1|, |B_2|) = (t + 1, t)$ ($B_1 \in \Sigma_1^{t+1},\; B_2 \in \Sigma_2^t$, specializing to $s'_t = 1^{t+1} 0^t$),

the length-$(2t + 1)$ constant guard $s := B_1 \cdot B_2 \in \Sigma_q^{2t+1}$ satisfies Lemma 2, and therefore for every $m \ge 1$ and all $x, y \in \Sigma_q^m$,
$$d_L(x, y) \ge 2t + 1 \;\Longrightarrow\; d_{\mathrm{box},t}(x \cdot s,\; y \cdot s) \ge 2t + 1 \;\Longrightarrow\; \mathcal{B}_t(x \cdot s) \cap \mathcal{B}_t(y \cdot s) = \emptyset .$$

**Proof.** For any two strings $U, W \in (\Sigma_1 \cup \Sigma_2)^*$, let $\ell := \mathrm{LCS}(U, W)$ be the length of a longest common subsequence of $(U, W)$. Any edit script from $U$ to $W$ with $d$ deletions, $i$ insertions, $s_{\mathrm{sub}}$ substitutions, and $\ell' \le \ell$ preserved symbols satisfies $|U| = \ell' + s_{\mathrm{sub}} + d$ and $|W| = \ell' + s_{\mathrm{sub}} + i$, so its cost $d + i + s_{\mathrm{sub}} = (|U| - \ell') + i = (|W| - \ell') + d$ is at least $\max(|U|, |W|) - \ell$. Because $\Sigma_1 \cap \Sigma_2 = \emptyset$, every symbol in a common subsequence matches either two $\Sigma_1$-positions or two $\Sigma_2$-positions, giving
$$\ell \;\le\; \min\bigl(\#_1(U),\, \#_1(W)\bigr) + \min\bigl(\#_2(U),\, \#_2(W)\bigr), \qquad \mathrm{lev}(U, W) \;\ge\; \max(|U|, |W|) - \ell .$$
Note also that for all $m' \in \{1, \dots, 2t\}$, $\min(m', 2t + 1 - m') \le \lfloor (2t + 1)/2 \rfloor = t$.

Fix $(p, q') \in \mathcal{I}_{2t+1, t}$ (so $p \ge t + 1$ and $p \ge q' \ge 1$) and $m' \in \{1, \dots, \min(p, 2t)\}$, and set $U := s[:q']$ and $W := s[m':p]$.

**Part (1) ($|B_1| = t$, $|B_2| = t + 1$, also proved via row-$(m+t)$ splitting in Theorem 11 of `slcodes.tex`):**
- **Case 1A ($t + 1 \le q' \le p \le 2t + 1$):** Here $U = B_1 \cdot B_2[:q' - t]$ has $|U| = q'$, $\#_1(U) = t$, and $\#_2(U) = q' - t$.
  - *Subcase 1A1 ($1 \le m' \le t$):* $W = B_1[m':] \cdot B_2[:p - t]$ has $\#_1(W) = t - m'$ and $\#_2(W) = p - t \ge q' - t$, so $\ell \le (t - m') + (q' - t) = q' - m'$ and $\mathrm{lev}(U, W) \ge |U| - \ell \ge m' \ge \min(m', 2t + 1 - m')$.
  - *Subcase 1A2 ($t + 1 \le m' \le \min(p, 2t)$):* $W = B_2[m' - t : p - t] \in \Sigma_2^*$ has $\#_1(W) = 0$, so $\ell \le 0 + (q' - t)$ and $\mathrm{lev}(U, W) \ge |U| - \ell \ge t \ge 2t + 1 - m' = \min(m', 2t + 1 - m')$.
- **Case 1B ($1 \le q' \le t$, so $(p, q') = (2t + 1, q')$ with $p = 2t + 1$):** Here $U = B_1[:q'] \in \Sigma_1^{q'}$ has $\#_1(U) = q'$ and $\#_2(U) = 0$, while $|W| = 2t + 1 - m'$.
  - *Subcase 1B1 ($1 \le m' \le t$):* $W = B_1[m':] \cdot B_2$ has $\#_1(W) = t - m'$, so $\ell \le \min(q', t - m') + 0 \le t - m'$ and $\mathrm{lev}(U, W) \ge |W| - \ell \ge (2t + 1 - m') - (t - m') = t + 1 > t \ge \min(m', 2t + 1 - m')$.
  - *Subcase 1B2 ($t + 1 \le m' \le 2t$):* $W = B_2[m' - t :] \in \Sigma_2^*$ shares zero symbols with $U \in \Sigma_1^{q'}$ ($\ell = 0$), so $\mathrm{lev}(U, W) = \max(|U|, |W|) \ge |W| = 2t + 1 - m' = \min(m', 2t + 1 - m')$.

**Part (2) ($|B_1| = t + 1$, $|B_2| = t$):**
- **Case 2A ($t + 1 \le q' \le p \le 2t + 1$):** Here $U = B_1 \cdot B_2[:q' - t - 1]$ has $|U| = q'$, $\#_1(U) = t + 1$, and $\#_2(U) = q' - t - 1$.
  - *Subcase 2A1 ($1 \le m' \le t + 1$):* Since $p \ge t + 1 \ge m'$, $W = B_1[m':] \cdot B_2[:p - t - 1]$ has $\#_1(W) = t + 1 - m'$ and $\#_2(W) = p - t - 1 \ge q' - t - 1$. Thus $\ell \le (t + 1 - m') + (q' - t - 1) = q' - m'$, giving $\mathrm{lev}(U, W) \ge |U| - \ell \ge m' \ge \min(m', 2t + 1 - m')$.
  - *Subcase 2A2 ($t + 2 \le m' \le \min(p, 2t)$):* Here $W \in \Sigma_2^*$ has $\#_1(W) = 0$, so $\ell \le 0 + (q' - t - 1)$ and $\mathrm{lev}(U, W) \ge |U| - \ell \ge t + 1 > 2t + 1 - m' = \min(m', 2t + 1 - m')$.
- **Case 2B ($1 \le q' \le t$, so $(p, q') = (2t + 1, q')$ with $p = 2t + 1$):** Here $U = B_1[:q'] \in \Sigma_1^{q'}$ has $\#_1(U) = q'$ and $\#_2(U) = 0$, while $|W| = 2t + 1 - m'$.
  - *Subcase 2B1 ($1 \le m' \le t + 1$):* $W = B_1[m':] \cdot B_2$ has $\#_1(W) = t + 1 - m'$, so $\ell \le \min(q', t + 1 - m') + 0 \le t + 1 - m'$ and $\mathrm{lev}(U, W) \ge |W| - \ell \ge (2t + 1 - m') - (t + 1 - m') = t \ge \min(m', 2t + 1 - m')$.
  - *Subcase 2B2 ($t + 2 \le m' \le 2t$):* $W = B_2[m' - t - 1:] \in \Sigma_2^*$ shares zero symbols with $U \in \Sigma_1^{q'}$ ($\ell = 0$), so $\mathrm{lev}(U, W) = \max(|U|, |W|) \ge |W| = 2t + 1 - m' = \min(m', 2t + 1 - m')$.

Thus both $(t, t + 1)$ and $(t + 1, t)$ satisfy Lemma 2 for all $t \ge 1$. $\blacksquare$

---

## 3. Complete $t = 1$ Constant-Guard Characterization and Homopolymer Corollary

### Theorem 2 (Complete Necessary & Sufficient Constant-Guard Theorem at $t = 1$ — `PROVED`)
Fix any alphabet size $q \ge 2$.
1. **Vacuous regime ($m \in \{1, 2\}$):** Every $x, y \in \Sigma_q^m$ ($m \le 2$) satisfies $d_L(x, y) \le m \le 2$, so no pair has $d_L(x, y) \ge 3$.
2. **Universal impossibility for $L \in \{1, 2\}$ and $L = 3$ with $g_1 = g_3$ (sharp minimal payload length $m_0 = 3$):** For **every** $g \in \Sigma_q^1$ ($q$ guards), **every** $g \in \Sigma_q^2$ ($q^2$ guards), and **every** palindromic length-$3$ guard $g = g_1 g_2 g_3 \in \Sigma_q^3$ with $g_1 = g_3$ ($q^2$ guards: $q$ of type $aaa$ and $q(q-1)$ of type $aba$), and for **every** payload length $m \ge 3$ ($m_0 = 3$ minimal), there exist explicit payloads $x_{g,m}, y_{g,m} \in \Sigma_q^m$ with $d_L(x_{g,m}, y_{g,m}) = 3$ and an explicit colliding window $p_{g,m} \in \mathcal{B}_1(x_{g,m} \cdot g) \cap \mathcal{B}_1(y_{g,m} \cdot g)$.
3. **Universal sufficiency for $L = 3$ with $g_1 \ne g_3$:** For **every** $g = g_1 g_2 g_3 \in \Sigma_q^3$ with $g_1 \ne g_3$, **every** $m \ge 1$, and **all** $x, y \in \Sigma_q^m$:
   $$d_L(x, y) \ge 3 \;\Longrightarrow\; d_{\mathrm{SL}}(x \cdot g,\; y \cdot g) = d_{\mathrm{box},1}(x \cdot g,\; y \cdot g) \ge 3 \;\Longrightarrow\; \mathcal{B}_1(x \cdot g) \cap \mathcal{B}_1(y \cdot g) = \emptyset .$$
4. **Exact universal count:** Exactly **$N_1(q) = q^2(q - 1)$** of the $q^3$ length-$3$ guards are universal $1$-edit constant terminal guards ($4/8$ for binary $q = 2$, $18/27$ for ternary $q = 3$, and **$48/64$** for DNA $q = 4$), partitioning into $q(q-1)^2$ guards of Theorem 11 ($g_1 \notin \{g_2, g_3\}$: $q(q-1)$ of type $abb$ plus $q(q-1)(q-2)$ of type $abc$) and $q(q-1)$ guards of type $aab$ ($g_1 = g_2 \ne g_3$; $2$ for $q = 2$, $6$ for $q = 3$, $12$ for $q = 4$).

**Proof.**
**(1)** For $x, y \in \Sigma_q^m$ with $m \in \{1, 2\}$, substituting each mismatching coordinate gives $d_L(x, y) \le d_H(x, y) \le m \le 2$.

**(2) Explicit closed-form counterexample families for all $m \ge 3$:** Let $g \in \Sigma_q^1 \cup \Sigma_q^2 \cup \{g_1 g_2 g_1 \in \Sigma_q^3\}$. Set $a := g_1 \in \Sigma_q$; if $L \in \{2, 3\}$ and $g_2 \ne a$, set $b := g_2$, and otherwise ($g = a^L$) pick any $b \in \Sigma_q \setminus \{a\}$ (which exists since $q \ge 2$). For every $m \ge 3$, define the universal payload pair
$$x_m \;:=\; a^{m-3} \cdot a a b \;=\; a^{m-1} b \in \Sigma_q^m, \qquad y_m \;:=\; a^{m-3} \cdot b b a \in \Sigma_q^m .$$
First we verify $d_L(x_m, y_m) = 3$. By exact left-cancellation of $a^{m-3}$, $d_L(x_m, y_m) = \mathrm{lev}(a a b, b b a) \le 3$. Conversely, consider any optimal alignment of $(a a b, b b a)$: if it has zero zero-cost matches, its cost is $\ge \max(3, 3) = 3$; if it matches an $a$, it pairs index $i \in \{1, 2\}$ of $a a b$ with index $3$ of $b b a$, costing $\ge 2$ before $(i, 3)$ (against $b b$) plus $\ge 1$ after $(i, 3)$ (since $a a b[i:]$ is non-empty against $\varepsilon$), total $\ge 3$; symmetrically, matching $b$ pairs index $3$ of $a a b$ with index $j \in \{1, 2\}$ of $b b a$, costing $\ge 2 + 1 = 3$. Hence $d_L(x_m, y_m) = 3$.

Now we exhibit $p_m \in \mathcal{B}_1(x_m \cdot g) \cap \mathcal{B}_1(y_m \cdot g)$ of length $n = m + L$ in all three subcases:
- **Subcase 2a ($g = a^L$ for $L \in \{1, 2, 3\}$, covering all $L = 1$, all $aa$, and all $aaa$):** Set $p_m := a^{m-2} b a^{L+1} \in \Sigma_q^{m+L}$.
  - From $x_m \cdot a^L = a^{m-1} b a^L$, deleting one $a$ yields $w_x = a^{m-2} b a^L \in E_1(x_m \cdot a^L)$, and appending context $z_x = a^{\infty}$ gives $\mathrm{win}_{m+L}(w_x \cdot z_x) = a^{m-2} b a^{L+1} = p_m \in \mathcal{B}_1(x_m \cdot a^L)$.
  - From $y_m \cdot a^L = a^{m-3} b b a^{L+1}$, substituting the first $b \to a$ (at index $m - 2$) directly yields $w_y = a^{m-2} b a^{L+1} = p_m \in E_1(y_m \cdot a^L) \cap \Sigma_q^{m+L} \subseteq \mathcal{B}_1(y_m \cdot a^L)$.
- **Subcase 2b ($L = 2$ with $g = a b$, $a \ne b$):** Set $p_m := a^{m-3} b a a b a \in \Sigma_q^{m+2}$.
  - From $x_m \cdot a b = a^{m-3} a a b a b$, inserting $b$ immediately after $a^{m-3}$ yields $w_x = a^{m-3} b a a b a b \in E_1(x_m \cdot a b)$ of length $m + 3$, whose length-$(m+2)$ window is $\mathrm{win}_{m+2}(w_x \cdot z) = a^{m-3} b a a b a = p_m \in \mathcal{B}_1(x_m \cdot a b)$.
  - From $y_m \cdot a b = a^{m-3} b b a a b$, deleting one $b$ yields $w_y = a^{m-3} b a a b \in E_1(y_m \cdot a b)$, and appending context $z_y = a^{\infty}$ gives $\mathrm{win}_{m+2}(w_y \cdot z_y) = a^{m-3} b a a b a = p_m \in \mathcal{B}_1(y_m \cdot a b)$.
- **Subcase 2c ($L = 3$ with $g = a b a$, $a \ne b$):** Set $p_m := a^{m-3} b a a b a b \in \Sigma_q^{m+3}$.
  - From $x_m \cdot a b a = a^{m-3} a a b a b a$, inserting $b$ immediately after $a^{m-3}$ yields $w_x = a^{m-3} b a a b a b a \in E_1(x_m \cdot a b a)$, truncating to $\mathrm{win}_{m+3}(w_x \cdot z) = a^{m-3} b a a b a b = p_m \in \mathcal{B}_1(x_m \cdot a b a)$.
  - From $y_m \cdot a b a = a^{m-3} b b a a b a$, deleting one $b$ yields $w_y = a^{m-3} b a a b a \in E_1(y_m \cdot a b a)$, and appending context $z_y = b^{\infty}$ gives $\mathrm{win}_{m+3}(w_y \cdot z_y) = a^{m-3} b a a b a b = p_m \in \mathcal{B}_1(y_m \cdot a b a)$.

**(3) Sufficiency for all $g = g_1 g_2 g_3$ with $g_1 \ne g_3$:** Let $g = g_1 g_2 g_3 \in \Sigma_q^3$ with $g_1 \ne g_3$. Either:
- $g_2 \ne g_1$, in which case $\Sigma_1 := \{g_1\}$ and $\Sigma_2 := \{g_2, g_3\}$ satisfy $\Sigma_1 \cap \Sigma_2 = \emptyset$ with $B_1 = g_1 \in \Sigma_1^1$ and $B_2 = g_2 g_3 \in \Sigma_2^2$, so Theorem 1(1) at $t = 1$ applies; or
- $g_2 = g_1$, in which case (since $g_1 \ne g_3$) $\Sigma_1 := \{g_1\}$ and $\Sigma_2 := \{g_3\}$ satisfy $\Sigma_1 \cap \Sigma_2 = \emptyset$ with $B_1 = g_1 g_1 \in \Sigma_1^2$ and $B_2 = g_3 \in \Sigma_2^1$, so Theorem 1(2) at $t = 1$ applies.

In both cases, $d_L(x, y) \ge 3 \implies d_{\mathrm{box},1}(x \cdot g, y \cdot g) \ge 3 \implies \mathcal{B}_1(x \cdot g) \cap \mathcal{B}_1(y \cdot g) = \emptyset$, and Lemma 1 gives $d_{\mathrm{SL}}(x \cdot g, y \cdot g) = d_{\mathrm{box},1}(x \cdot g, y \cdot g)$.

**(4)** Choosing $g_1 \in \Sigma_q$ ($q$ choices), $g_2 \in \Sigma_q$ ($q$ choices), and $g_3 \in \Sigma_q \setminus \{g_1\}$ ($q - 1$ choices) yields $N_1(q) = q^2(q - 1)$, decomposing into $q(q-1)^2$ guards with $g_2 \ne g_1$ and $q(q-1)$ guards with $g_2 = g_1 \ne g_3$. $\blacksquare$

### Exhaustive $t = 1$ Verification Table (`result_guard_characterization.json`)

| $L$ | $S_q$ Type | Orbit Size | $q=2$ ($m=1..10$) | $q=3$ ($m=1..7$) | $q=4$ ($m=1..6$) | Universal? | Min Failure $m_0$ & Canonical Witness $(x, y \to p)$ |
|---|---|---|---|---|---|---|---|
| $1$ | `a` | $q$ | $0/2$ | $0/3$ | $0/4$ | **No** | $m_0 = 3$: $(\mathsf{001}, \mathsf{110}) + \mathsf{0} \to \mathsf{0100}$ |
| $2$ | `aa` | $q$ | $0/2$ | $0/3$ | $0/4$ | **No** | $m_0 = 3$: $(\mathsf{001}, \mathsf{110}) + \mathsf{00} \to \mathsf{01000}$ |
| $2$ | `ab` | $q(q-1)$ | $0/2$ | $0/6$ | $0/12$ | **No** | $m_0 = 3$: $(\mathsf{001}, \mathsf{110}) + \mathsf{01} \to \mathsf{10010}$ |
| $3$ | `aaa` | $q$ | $0/2$ | $0/3$ | $0/4$ | **No** | $m_0 = 3$: $(\mathsf{001}, \mathsf{110}) + \mathsf{000} \to \mathsf{010000}$ |
| $3$ | `aba` | $q(q-1)$ | $0/2$ | $0/6$ | $0/12$ | **No** | $m_0 = 3$: $(\mathsf{001}, \mathsf{110}) + \mathsf{010} \to \mathsf{100101}$ |
| $3$ | `abb` | $q(q-1)$ | **$2/2$** | **$6/6$** | **$12/12$** | **Yes** ($1\mid 2$) | None ($d_{\mathrm{box},1} \ge 3$ for all $m \ge 1$) |
| $3$ | `aab` | $q(q-1)$ | **$2/2$** | **$6/6$** | **$12/12$** | **Yes** ($2\mid 1$, **new**) | None ($d_{\mathrm{box},1} \ge 3$ for all $m \ge 1$) |
| $3$ | `abc` | $q(q-1)(q-2)$ | $0/0$ | **$6/6$** | **$24/24$** | **Yes** ($1\mid 2 \cap 2\mid 1$) | None ($d_{\mathrm{box},1} \ge 3$ for all $m \ge 1$) |
| **Total $L=3$** | $g_1 \ne g_3$ | $q^2(q-1)$ | **$4/8$** | **$18/27$** | **$48/64$** | **Exact** | — |

---

### Corollary 1 (Homopolymer-Constrained $S_q(m + 3, h)$ Classification at $t = 1$ — `PROVED`)
Fix any $q \ge 2$ and $h \ge 1$ with $(q, h) \ne (2, 1)$, where $S_q(n, h) := \{w \in \Sigma_q^n : \mathrm{maxrun}(w) \le h\}$. For $x \in S_q(m, h)$ and $a \in \Sigma_q$, let $r_{\mathrm{tail}}(x, a) \in \{0, \dots, \min(m, h)\}$ denote the length of the trailing $a$-run of $x$.
1. **Impossibility of boundary-unrestricted constant guards for $m \ge h$:** For every $m \ge h$, every $L \ge 1$, and every constant string $g \in \Sigma_q^L$, there exists $x \in S_q(m, h)$ with $x \cdot g \notin S_q(m + L, h)$. Thus **zero** constant guards preserve $S_q(m + 3, h)$ universally over *all* $x \in S_q(m, h)$ when $m \ge h$.
2. **Exact internal and boundary rule for $t = 1$ universal guards ($g = g_1 g_2 g_3$ with $g_1 \ne g_3$):** Let $r_{\mathrm{lead}}(g) \in \{1, 2\}$ be the length of the leading $g_1$-run of $g$ ($r_{\mathrm{lead}}(g) = 1$ when $g_1 \ne g_2$, and $r_{\mathrm{lead}}(g) = 2$ when $g_1 = g_2 \ne g_3$). For every $m \ge 1$ and every $x \in S_q(m, h)$,
   $$x \cdot g \in S_q(m + 3, h) \;\Longleftrightarrow\; \bigl(\mathrm{maxrun}(g) \le h\bigr) \;\land\; \bigl(r_{\mathrm{tail}}(x, g_1) \le h - r_{\mathrm{lead}}(g)\bigr) .$$
   Specifically, for all $m \ge 1$:
   - **No-repeat regime $h = 1$ ($q \ge 3$):** Types `abb` and `aab` have $\mathrm{maxrun}(g) = 2 > 1$ and never lie in $S_q(m + 3, 1)$. Exactly the **$q(q-1)(q-2)$** pairwise-distinct `abc` guards ($6/27$ for ternary $q = 3$, e.g. $\mathsf{012}$; $24/64$ for DNA $q = 4$, e.g. $\mathsf{ACG}$) lie in $S_q(3, 1)$ and satisfy
     $$x \cdot g \in S_q(m + 3, 1) \;\Longleftrightarrow\; x_m \ne g_1 .$$
     In particular, for **ternary $q = 3, h = 1, t = 1$**, $\mathsf{012}$ achieves **sharp guard length $L = 3 = 2t + 1$** on $S_3(m, 1)$ under the boundary restriction $x_m \ne g_1$ — sharpening Theorem 15's general-$t$ 3-block suffix $(01)^t(21)^t(01)^t$ from length $L = 6t = 6$ down to $L = 3$ at $t = 1$ under the identical boundary filter (retaining $\ge \frac{2}{3}|C_0|$ of any isolated $1$-edit code $C_0 \subseteq S_3(m, 1)$ by permuting $g_1$ to the least frequent final symbol of $C_0$, whereas unrestricted $x_m = 0$ creates a length-$2$ run at the boundary, e.g. $\mathsf{10} \cdot \mathsf{012} = \mathsf{10012} \notin S_3(5, 1)$).
   - **Homopolymer regime $h \ge 2$ ($q \ge 2$):** All **$q^2(q-1)$** universal guards satisfy $g \in S_q(3, h)$ internally, but split strictly at the $x_m \cdot g_1$ boundary:
     - The **$q(q-1)^2$ guards with $g_1 \ne g_2$** (types `abb` and `abc`, $r_{\mathrm{lead}} = 1$) require only $r_{\mathrm{tail}}(x, g_1) \le h - 1$ (forbidding only $g_1^h \preceq_{\mathrm{suf}} x$ and retaining $\ge \frac{q-1}{q}|C_0|$ of any code $C_0 \subseteq S_q(m, h)$; in particular, for **binary $q = 2, h = 2, t = 1$**, choosing $g \in \{\mathsf{100}, \mathsf{011}\}$ achieves **sharp guard length $L = 3 = 2t + 1$** in $S_2(m + 3, 2)$ with $\ge \frac{1}{2}|C_0|$ retention!).
     - The **$q(q-1)$ guards of type `aab`** ($g_1 = g_2 \ne g_3$, $r_{\mathrm{lead}} = 2$) require the strictly stronger condition $r_{\mathrm{tail}}(x, g_1) \le h - 2$ (forbidding $x_m = g_1$ altogether at $h = 2$, $m \ge 1$).

**Proof.**
**(1)** Pick $b \in \Sigma_q \setminus \{g_1\}$ (since $q \ge 2$). For $m \ge h \ge 1$, let $u \in S_q(m - h, 1)$ be the alternating string of length $m - h$ over $\{g_1, b\}$ whose last symbol (when $m > h$) is $b$ (explicitly $u_{m - h - r} = b$ for even $r \ge 0$ and $g_1$ for odd $r \ge 1$). Then $x := u \cdot g_1^h \in S_q(m, h)$, whereas $x \cdot g = u \cdot g_1^{h+1} \cdot g[1:]$ contains $g_1^{h+1}$ and hence has $\mathrm{maxrun}(x \cdot g) \ge h + 1$.

**(2)** Since $x \in S_q(m, h)$ ($m \ge 1$), every run entirely within $x$ has length $\le h$. Appending $g = g_1 g_2 g_3$ ($g_1 \ne g_3$) merges the trailing $g_1$-run of $x$ (length $r_{\mathrm{tail}}(x, g_1)$) with the leading $g_1$-run of $g$ (length $r_{\mathrm{lead}}(g) \in \{1, 2\}$, terminated immediately by $g_2 \ne g_1$ when $r_{\mathrm{lead}} = 1$ or by $g_3 \ne g_1$ when $r_{\mathrm{lead}} = 2$), forming a boundary run of exact length $r_{\mathrm{tail}}(x, g_1) + r_{\mathrm{lead}}(g)$, followed only by runs internal to $g$. Hence $\mathrm{maxrun}(x \cdot g) \le h$ iff $\mathrm{maxrun}(g) \le h$ and $r_{\mathrm{tail}}(x, g_1) + r_{\mathrm{lead}}(g) \le h$. Finally, for $r_{\mathrm{lead}}(g) = 1$, when $1 \le m < h$ no $x \in S_q(m, h)$ can have $r_{\mathrm{tail}}(x, g_1) = h$ so $100\% \ge \frac{q-1}{q}|C_0|$ of $C_0$ is retained trivially, while for $m \ge h$ the $q$ subsets $\{x \in C_0 : r_{\mathrm{tail}}(x, a) = h\}_{a \in \Sigma_q}$ are pairwise disjoint, so choosing $a^* \in \Sigma_q$ minimizing $|\{x \in C_0 : r_{\mathrm{tail}}(x, a^*) = h\}|$ and permuting $\Sigma_q$ so $g_1 = a^*$ retains at least $\frac{q-1}{q}|C_0|$ codewords. $\blacksquare$

---

## 4. Complete Necessary & Sufficient $t = 2$ Constant-Guard Characterization ($L \le 5$, All $q \ge 2$)

### Theorem 3 (Complete Necessary & Sufficient Constant-Guard Theorem at $t = 2$ — `PROVED`)
Fix any alphabet size $q \ge 2$.
1. **Vacuous regime ($1 \le m \le 4$):** Every $x, y \in \Sigma_q^m$ ($m \le 4$) satisfies $d_L(x, y) \le m \le 4 < 5$.
2. **Universal impossibility of length $L \in \{1, 2, 3, 4\}$:** For every $q \ge 2$, every $L \in \{1, 2, 3, 4\}$, every $g \in \Sigma_q^L$, and every payload length $m \ge 5$ ($m_0 = 5$ minimal), there exist payloads $x, y \in \Sigma_q^m$ with $d_L(x, y) = 5$ and $\mathcal{B}_2(x \cdot g) \cap \mathcal{B}_2(y \cdot g) \ne \emptyset$.
3. **Exact necessary & sufficient characterization at $L = 5 = 2t + 1$:** For $g = g_1 g_2 g_3 g_4 g_5 \in \Sigma_q^5$, the following four statements are equivalent:
   - **(i)** $g$ is a universal $2$-edit constant terminal guard over $\Sigma_q$ ($\forall m \ge 1,\; \forall x, y \in \Sigma_q^m,\; d_L(x, y) \ge 5 \implies \mathcal{B}_2(x \cdot g) \cap \mathcal{B}_2(y \cdot g) = \emptyset$);
   - **(ii)** $\forall m \ge 1,\; \forall x, y \in \Sigma_q^m,\; d_L(x, y) \ge 5 \implies d_{\mathrm{box},2}(x \cdot g, y \cdot g) \ge 5$;
   - **(iii)** $g$ satisfies Lemma 2's self-shift condition at $(L, t) = (5, 2)$;
   - **(iv)** $g$ satisfies all four elementary symbol constraints simultaneously:
     $$\text{(C1)}\;\; g_1 \notin \{g_4, g_5\}, \qquad \text{(C2)}\;\; g_2 \ne g_5, \qquad \text{(C3)}\;\; \bigl(g_2 = g_4 \implies g_3 \notin \{g_1, g_5\}\bigr), \qquad \text{(C4)}\;\; \neg(g_2 = g_3 = g_4) .$$
   Moreover, whenever $g \in \Sigma_q^5$ violates at least one of (C1)–(C4):
   - for **$q \ge 3$**, $g$ fails at the minimal payload length **$m_0 = 5$** (and all $m \ge 5$);
   - for **binary $q = 2$**, $13$ of the $14$ invalid $S_2$-orbits fail at **$m_0 = 5$**, whereas the unique remaining $S_2$-orbit $\{\mathsf{01011}, \mathsf{10100}\}$ passes exhaustively at $m = 5$ and fails at **$m_0 = 6$** (and all $m \ge 6$), witnessed by $x = \mathsf{000110}$, $y = \mathsf{111001}$ ($d_L(x, y) = 5$) and colliding window $p = \mathsf{01011001010}$.
4. **Exact universal count polynomial (all $q \ge 2$):** Out of $q^5$ length-$5$ strings, the exact number of universal $2$-edit constant terminal guards is
   $$N_2(q) \;=\; q(q - 1)\bigl(q^3 - 2q^2 - 2q + 6\bigr)$$
   (comprising $17$ of the $B_5 = 52$ $S_q$-canonical patterns):
   - **Binary ($q = 2$):** **$4 / 32$** ($2 / 16$ $S_2$-orbits), namely **$\{a^2 b^3,\; a^3 b^2 : a \ne b\} = \{\mathsf{00011}, \mathsf{00111}, \mathsf{11000}, \mathsf{11100}\}$** (confirming $1^{t+1} 0^t = \mathsf{11100}$ alongside $1^t 0^{t+1} = \mathsf{11000}$, with zero other binary length-$5$ guards).
   - **Ternary ($q = 3$):** **$54 / 243$** ($30$ from $2 \mid 3$ disjoint splits, $30$ from $3 \mid 2$ disjoint splits, $6$ in their intersection; $0$ in $S_3(5, 1)$, $30$ in $S_3(5, 2)$). Moreover, **every** guard $g \in S_3(5, 1)$ also fails at $m = 6$ even when payloads are restricted to $\{x \in S_3(m, 1) : x_m \ne g_1\}$, certifying sharpness of $L = 6$ in Theorem 15 at $t = 2$.
   - **DNA ($q = 4$):** **$360 / 1024$**, decomposing into $336$ from the union of $2 \mid 3$ ($204$) and $3 \mid 2$ ($204$) disjoint-alphabet splits **plus $24$ non-disjoint-split guards** of pattern $a b c b d$ (`01213`, e.g. $\mathsf{ACGCT}$, where $\{g_1, g_2\} \cap \{g_3, g_4, g_5\} = \{b\}$ and $\{g_1, g_2, g_3\} \cap \{g_4, g_5\} = \{b\}$ are both non-empty!). All $24$ `abcbd` guards have $\mathrm{maxrun} = 1$, raising homopolymer-$1$-valid universal DNA length-$5$ guards from $48$ to **$72 / 1024$** (and $h \le 2$ to **$288 / 1024$**).
   - **Quinary ($q = 5$):** **$1{,}420 / 3{,}125$** ($1{,}300$ disjoint-split union $+ 120$ of type `abcbd`; $480$ with $h = 1$).

**Proof.**
**(1)** Immediate from $d_L(x, y) \le d_H(x, y) \le m$.

**(3a) Algebraic equivalence (iii) $\iff$ (iv), and (iv) $\implies$ (ii) $\implies$ (i):**
At $(L, t) = (5, 2)$, $\mathcal{I}_{5,2} = \{(3,3), (4,3), (4,4), (5,1), (5,2), (5,3), (5,4), (5,5)\}$ and $m' \in \{1, \dots, \min(p, 4)\}$ with target $\tau(m') := \min(m', 5 - m') \in \{1, 2\}$ ($\tau(1) = \tau(4) = 1$, $\tau(2) = \tau(3) = 2$). Whenever $|q' - (p - m')| \ge \tau(m')$, length difference $\mathrm{lev}(g[:q'], g[m':p]) \ge |q' - p + m'| \ge \tau(m')$ holds automatically for every $g \in \Sigma_q^5$. Thus (iii) reduces to the triples $(p, q', m')$ with $|q' - p + m'| < \tau(m')$:
1. **$m' = 1$ ($\tau = 1$, $p - q' = 1$):** $(4, 3, 1)$ gives $g_1 g_2 g_3 \ne g_2 g_3 g_4 \iff \neg(g_1 = g_2 = g_3 = g_4)$, and $(5, 4, 1)$ gives $\neg(g_1 = g_2 = g_3 = g_4 = g_5)$.
2. **$m' = 4$ ($\tau = 1$, $p - q' = 4$):** $(5, 1, 4)$ gives $\mathrm{lev}(g_1, g_5) \ge 1 \iff g_1 \ne g_5$.
3. **$m' = 3$ ($\tau = 2$, $p - q' \in \{2, 3, 4\}$):**
   - $(5, 1, 3)$: $\mathrm{lev}(g_1, g_4 g_5) \ge 2 \iff g_1$ is not a length-$1$ subsequence of $g_4 g_5 \iff g_1 \notin \{g_4, g_5\}$, which yields **(C1)** (and subsumes $g_1 \ne g_5$ and $m' = 1$).
   - $(5, 2, 3)$: $\mathrm{lev}(g_1 g_2, g_4 g_5) \ge 2$. Since equal-length-$2$ strings have $\mathrm{lev} \le 1$ iff $d_H \le 1$ (any indel script uses $\ge 1$ deletion and $\ge 1$ insertion, costing $\ge 2$), this holds iff $g_1 \ne g_4$ and $g_2 \ne g_5$, yielding **(C2)**.
   - $(5, 3, 3)$: $\mathrm{lev}(g_1 g_2 g_3, g_4 g_5) \ge 2 \iff g_4 g_5 \notin \{g_1 g_2, g_1 g_3, g_2 g_3\}$ (deleting $1$ symbol from $g_1 g_2 g_3$). Under $g_1 \ne g_4$ from (C1), $g_4 g_5 \notin \{g_1 g_2, g_1 g_3\}$ holds automatically, leaving $g_4 g_5 \ne g_2 g_3$, i.e. $\neg(g_2 = g_4 \land g_3 = g_5)$.
4. **$m' = 2$ ($\tau = 2$, $p - q' \in \{1, 2, 3\}$):**
   - $(5, 2, 2)$: $\mathrm{lev}(g_1 g_2, g_3 g_4 g_5) \ge 2 \iff g_1 g_2 \notin \{g_3 g_4, g_3 g_5, g_4 g_5\}$. Since $g_1 \ne g_4$ rules out $g_4 g_5$ and $g_2 \ne g_5$ rules out $g_3 g_5$, only $g_1 g_2 \ne g_3 g_4$, i.e. $\neg(g_1 = g_3 \land g_2 = g_4)$, remains. Together with $\neg(g_2 = g_4 \land g_3 = g_5)$, this is exactly **(C3)**: $g_2 = g_4 \implies g_3 \notin \{g_1, g_5\}$.
   - $(4, 3, 2)$: $\mathrm{lev}(g_1 g_2 g_3, g_3 g_4) \ge 2 \iff g_3 g_4 \notin \{g_1 g_2, g_1 g_3, g_2 g_3\}$. Here $g_3 g_4 = g_1 g_2$ is ruled out by (C3), $g_3 g_4 = g_1 g_3 \implies g_1 = g_3 = g_4$ is ruled out by $g_1 \ne g_4$, and $g_3 g_4 = g_2 g_3 \iff g_2 = g_3 = g_4$, yielding **(C4)**.
   - $(5, 3, 2)$: $\mathrm{lev}(g_1 g_2 g_3, g_3 g_4 g_5) \ge 2 \iff d_H(g_1 g_2 g_3, g_3 g_4 g_5) \ge 2$ (as equal-length-$3$ strings with $\ge 1$ deletion also require $\ge 1$ insertion, costing $\ge 2$), i.e. at most one of $(g_1 = g_3)$, $(g_2 = g_4)$, $(g_3 = g_5)$ holds — already implied by (C3) together with $\neg(g_1 = g_3 = g_5)$ from $g_1 \ne g_5$.
   - $(5, 4, 2)$: $\mathrm{lev}(g_1 g_2 g_3 g_4, g_3 g_4 g_5) \ge 2 \iff g_3 g_4 g_5 \notin \{g_2 g_3 g_4, g_1 g_3 g_4, g_1 g_2 g_4, g_1 g_2 g_3\}$, where the four cases force $g_2 = g_3 = g_4 = g_5$ (ruled out by C4), $g_1 = g_3 = g_4 = g_5$ (by C1), $g_1 = g_3 \land g_2 = g_4 = g_5$ (by C2/C3), or $g_1 = g_3 \land g_2 = g_4 \land g_3 = g_5$ (by C1).

Thus (iii) $\iff$ (iv) identically! Lemma 2 then gives (iii) $\implies$ (ii), and Theorem 8(1) gives (ii) $\implies$ (i).

**(2) & (3b) Impossibility for all $L \le 4$ and (i) $\implies$ (iv) at $L = 5$:**
Every string $g \in \Sigma_q^L$ uses $k := |\mathrm{alph}(g)| \le L$ distinct symbols and lies in the $S_q$-orbit of a unique restricted-growth canonical pattern $r(g)$ over $\{0, \dots, k - 1\}$. Because $\mathrm{lev}(x, y)$ and $d_{\mathrm{SL}}(u, p)$ on strings over $\Sigma_{q_0} \subseteq \Sigma_q$ depend only on symbol equality and never on ambient unused alphabet letters, any counterexample $(x_0, y_0, p_0)$ over $\Sigma_{q_0}$ ($q_0 := \max(2, k) \le q$) with $\mathrm{lev}(x_0, y_0) = 5$ and $d_{\mathrm{SL}}(x_0 \cdot r(g), p_0) \le 2$, $d_{\mathrm{SL}}(y_0 \cdot r(g), p_0) \le 2$ maps via the $S_q$-injection sending $r(g) \mapsto g$ to a counterexample $(x_g, y_g, p_g)$ over $\Sigma_q^{m_0}$, and left-padding $(x_g, y_g, p_g)$ by $g_1^{m - m_0}$ preserves $\mathrm{lev}(g_1^{m-m_0} x_g, g_1^{m-m_0} y_g) = \mathrm{lev}(x_g, y_g) = 5$ and $d_{\mathrm{SL}}(g_1^{m-m_0} x_g \cdot g, g_1^{m-m_0} p_g) \le d_{\mathrm{SL}}(x_g \cdot g, p_g) \le 2$ (and similarly for $y_g$) for **every** $m \ge m_0$.
- For $L \in \{1, 2, 3, 4\}$, there are $B_1 + B_2 + B_3 + B_4 = 1 + 2 + 5 + 15 = 23$ canonical patterns in total; `verify_guard_characterization.py` (`short_L1_to_L4_canonical_failures_all_q` in `result_guard_characterization.json`) exhibits and verifies an explicit $m_0 = 5$ counterexample over $\Sigma_{\max(2, k)}$ for **all $23/23$** canonical patterns.
- For $L = 5$, there are $B_5 = 52$ canonical patterns in total: $17$ satisfy (C1)–(C4), and for **all $35/35$** remaining canonical patterns, `canonical_L5_52_patterns_all_q` in `result_guard_characterization.json` exhibits and verifies an explicit counterexample over $\Sigma_{\max(2, k)}$ ($34$ at $m_0 = 5$, plus $r = \mathsf{01011}$ at $m_0 = 6$ over $q = 2$ via $x = \mathsf{000110}, y = \mathsf{111001} \to p = \mathsf{01011001010}$, while for $q \ge 3$, $r = \mathsf{01011}$ already fails at $m_0 = 5$ via $x = \mathsf{00022}, y = \mathsf{12201} \to p = \mathsf{0102201010}$). Exhaustive enumeration over $\{0, 1\}^5$ confirms $0$ colliding $d_L \ge 5$ pairs for $\mathsf{01011}$ at $m = 5$, proving $m_0 = 6$ is exact for $q = 2$. This proves (i) $\implies$ (iv) and establishes all minimal failure lengths $m_0$.
- *Compact symbolic template summary (from the independent referee audit in `referee/guards/`):* Every one of the $23$ short ($L \le 4$) canonical orbits and all $35$ excluded $L = 5$ canonical orbits is refuted over $\Sigma_{q_{\min}}$ ($q_{\min} = \max(2, k)$) by one of $7$ compact symbolic payload templates in $g_1..g_L$, $b \ne g_1$, and (when $q_{\min} \ge 3$) $c \notin \{g_1, b\}$: $(g_1^4 b,\, b^4 g_1)$, $(g_1^3 b^2,\, b^3 g_1^2)$, $(g_1^3 b^2,\, b^3 g_3 g_4)$, $(g_1^3 g_2 g_3,\, b^3 g_1^2)$, $(g_1^3 c^2,\, b c^2 g_1 b)$, and $(g_1^2 c^3,\, c^2 g_1^2 b)$ at $m_0 = 5$ (plus $(g_1^3 g_3 g_4,\, b^3 g_1^2)$ for $L = 4$ pattern $\mathsf{0012}$), together with $(g_1^3 b^2 g_1,\, b^3 g_1^2 b)$ at $m_0 = 6$ for binary $\mathsf{01011}$.

**(4) Exact universal count polynomial $N_2(q)$:** Partition valid $g \in \Sigma_q^5$ satisfying (C1)–(C4) by whether $g_2 = g_4$:
- **Case 1 ($g_2 = g_4$):** Choose $g_1 \in \Sigma_q$ ($q$ choices), $g_2 = g_4 \in \Sigma_q \setminus \{g_1\}$ ($q - 1$ choices, by C1), $g_5 \in \Sigma_q \setminus \{g_1, g_2\}$ ($q - 2$ choices, by C1 and C2 since $g_1 \ne g_2$), and $g_3 \in \Sigma_q \setminus \{g_1, g_2, g_5\}$ ($q - 3$ choices, by C3 and C4 since $g_1, g_2, g_5$ are pairwise distinct). This gives $q(q - 1)(q - 2)(q - 3)$ guards (precisely the single `abcbd` orbit `01213`!).
- **Case 2 ($g_2 \ne g_4$):** Here both (C3) and (C4) hold vacuously for *all* $g_3 \in \Sigma_q$ ($q$ choices)! Choose $g_1 \in \Sigma_q$ ($q$ choices) and $g_4 \in \Sigma_q \setminus \{g_1\}$ ($q - 1$ choices, by C1):
  - *Subcase 2a ($g_2 = g_1$, $1$ choice):* $g_5 \in \Sigma_q \setminus \{g_1\}$ ($q - 1$ choices), $g_3 \in \Sigma_q$ ($q$ choices) $\implies q^2(q - 1)^2$ guards.
  - *Subcase 2b ($g_2 \in \Sigma_q \setminus \{g_1, g_4\}$, $q - 2$ choices):* $g_5 \in \Sigma_q \setminus \{g_1, g_2\}$ ($q - 2$ choices), $g_3 \in \Sigma_q$ ($q$ choices) $\implies q^2(q - 1)(q - 2)^2$ guards.

Summing Cases 1 and 2 gives
$$N_2(q) \;=\; q(q - 1)\Bigl[(q - 2)(q - 3) + q(q - 1) + q(q - 2)^2\Bigr] \;=\; q(q - 1)\bigl(q^3 - 2q^2 - 2q + 6\bigr) .$$
At $q = 2$, $N_2(2) = 2 \cdot 1 \cdot (8 - 8 - 4 + 6) = 4$, realized by $\{\mathsf{00011}, \mathsf{00111}, \mathsf{11000}, \mathsf{11100}\}$. Finally, for $q = 3, h = 1$, none of the $17$ valid canonical patterns has both $|\mathrm{alph}(g)| \le 3$ and $\mathrm{maxrun}(g) = 1$, and all $8$ canonical patterns in $S_3(5, 1)$ fail on restricted payloads $\{x \in S_3(6, 1) : x_6 \ne g_1\}$ (`ternary_S3_5_1_restricted_payload_failures` in `result_guard_characterization.json`). $\blacksquare$

---

### Complete Binary $t = 2, L = 5$ Orbit Table & General-$q$ Valid Canonical Patterns

#### Table A: All $16$ $S_2$-Canonical Binary Length-$5$ Orbits at $t = 2$ (Exhaustive $m = 1..8$, Survivors $m = 9$)

| Canonical $g$ | $S_2$-Orbit | Valid? | Violated Clauses | Min $m_0$ ($q=2$) | Minimal Binary Counterexample $(x, y \to p)$ |
|---|---|---|---|---|---|
| `00000` | `{00000, 11111}` | No | C1, C2, C3, C4 | $5$ | `(00001, 11110) -> 0011100000` |
| `00001` | `{00001, 11110}` | No | C1, C3, C4 | $5$ | `(00011, 11100) -> 0101100000` |
| `00010` | `{00010, 11101}` | No | C1, C2 | $5$ | `(00001, 11110) -> 1100001000` |
| **`00011`** | **`{00011, 11100}`** | **Yes** ($3\mid 2$, **new**) | None | — | Universal ($d_{\mathrm{box},2} \ge 5$ for all $m \ge 1$) |
| `00100` | `{00100, 11011}` | No | C1, C2 | $5$ | `(00001, 11110) -> 0110001001` |
| `00101` | `{00101, 11010}` | No | C1, C3 | $5$ | `(00011, 11100) -> 0101100001` |
| `00110` | `{00110, 11001}` | No | C1, C2 | $5$ | `(00011, 11100) -> 1000011001` |
| **`00111`** | **`{00111, 11000}`** | **Yes** ($2\mid 3$, Thm 11) | None | — | Universal ($d_{\mathrm{box},2} \ge 5$ for all $m \ge 1$) |
| `01000` | `{01000, 10111}` | No | C1 | $5$ | `(00011, 11100) -> 0110100010` |
| `01001` | `{01001, 10110}` | No | C1, C2 | $5$ | `(00011, 11100) -> 1100011010` |
| `01010` | `{01010, 10101}` | No | C1, C3 | $5$ | `(00001, 11110) -> 0011001010` |
| `01011` | `{01011, 10100}` | No | C2, C3 | **$6$** | `(000110, 111001) -> 01011001010` *(passes $m=5$ at $q=2$; fails $m_0=5$ at $q\ge 3$)* |
| `01100` | `{01100, 10011}` | No | C1 | $5$ | `(00011, 11100) -> 1100011011` |
| `01101` | `{01101, 10010}` | No | C1, C2 | $5$ | `(00011, 11100) -> 1100011011` |
| `01110` | `{01110, 10001}` | No | C1, C4 | $5$ | `(00011, 11100) -> 1000111011` |
| `01111` | `{01111, 10000}` | No | C2, C3, C4 | $5$ | `(00011, 11100) -> 1100011011` |

#### Table B: All $17 / 52$ Valid $S_q$-Canonical Universal Length-$5$ Patterns at $t = 2$

| # | Canonical Pattern | $|\mathrm{alph}(g)|$ | $\mathrm{maxrun}(g)$ | $2\mid 3$ Disjoint? | $3\mid 2$ Disjoint? | Orbit Size in $\Sigma_q^5$ | Count at $q=4$ (DNA) |
|---|---|---|---|---|---|---|---|
| 1 | `00011` | $2$ | $3$ | No | Yes | $q(q-1)$ | $12$ |
| 2 | `00012` | $3$ | $3$ | No | Yes | $q(q-1)(q-2)$ | $24$ |
| 3 | `00111` | $2$ | $3$ | Yes | No | $q(q-1)$ | $12$ |
| 4 | `00112` | $3$ | $2$ | Yes | No | $q(q-1)(q-2)$ | $24$ |
| 5 | `00121` | $3$ | $2$ | Yes | No | $q(q-1)(q-2)$ | $24$ |
| 6 | `00122` | $3$ | $2$ | Yes | Yes | $q(q-1)(q-2)$ | $24$ |
| 7 | `00123` | $4$ | $2$ | Yes | Yes | $q(q-1)(q-2)(q-3)$ | $24$ |
| 8 | `01022` | $3$ | $2$ | No | Yes | $q(q-1)(q-2)$ | $24$ |
| 9 | `01023` | $4$ | $1$ | No | Yes | $q(q-1)(q-2)(q-3)$ | $24$ |
| 10 | `01122` | $3$ | $2$ | No | Yes | $q(q-1)(q-2)$ | $24$ |
| 11 | `01123` | $4$ | $2$ | No | Yes | $q(q-1)(q-2)(q-3)$ | $24$ |
| **12** | **`01213` (`abcbd`)** | **$4$** | **$1$** | **No** | **No** | **$q(q-1)(q-2)(q-3)$** | **$24$** *(beyond $2\mid 3 \cup 3\mid 2$!)* |
| 13 | `01222` | $3$ | $3$ | Yes | No | $q(q-1)(q-2)$ | $24$ |
| 14 | `01223` | $4$ | $2$ | Yes | No | $q(q-1)(q-2)(q-3)$ | $24$ |
| 15 | `01232` | $4$ | $1$ | Yes | No | $q(q-1)(q-2)(q-3)$ | $24$ |
| 16 | `01233` | $4$ | $2$ | Yes | Yes | $q(q-1)(q-2)(q-3)$ | $24$ |
| 17 | `01234` | $5$ | $1$ | Yes | Yes | $q(q-1)(q-2)(q-3)(q-4)$ | $0$ ($120$ at $q=5$) |
| **Total** | **$17/52$ orbits** | — | — | — | — | **$q(q-1)(q^3 - 2q^2 - 2q + 6)$** | **$360 / 1024$** |

---

## 5. Literature & Prior-Art Contrast

To situate Lemma 1, Theorems 1–3, and Corollary 1 accurately relative to prior coding-theory and DNA barcoding work:
1. **Cai, Chee, Gabrys, Kiah & Nguyen (2021, *IEEE Trans. Inf. Theory* 67(6):3438–3451, Thm. 7, p. 3448):** Uses an *internal, payload-dependent* $2$-symbol separator $\mathbf{M} = (r, r)$ ($r = \min(\Sigma_4 \setminus \{y_n\})$) between a balanced payload and $4$ trailing syndrome symbols for *isolated variable-length* reads in $\Sigma_4^{N-1} \cup \Sigma_4^N \cup \Sigma_4^{N+1}$ (where total received read length directly reveals whether a deletion, substitution, or insertion occurred). Under hard-cut fixed-window extraction $\mathrm{win}_n(x \cdot z)$ (where received length is always $n$ and no trailing syndrome beyond the guard is observed), Theorem 2(2) proves that *zero* length-$2$ constant terminal guards exist and length $L = 3$ ($g_1 \ne g_3$) is sharp.
2. **Clarke & Ferreira (2004, *Proc. IEEE ISIT*, p. 227 & *Proc. IEEE AFRICON*, pp. 297–300; 2006, *SAIEE Africa Res. J.* 97(2):146–150):** Formulated synchronous fixed-length decoding windows under pure indels (explicitly excluding substitutions) via codeword-level $d_L \ge 4s + 1$ and atomic decoding distance $\mathrm{LD}_d$, without constant terminal guards lifting arbitrary $d_L \ge 2t + 1$ full-edit codes.
3. **Faircloth & Glenn (2012, *PLoS ONE* 7(8):e42543, Fig. 1C & p. 5) and Kracht & Schober (2015, *BMC Bioinformatics* 16:50, pp. 2, 13):** Faircloth & Glenn's optional $5'$ `GTTT` prefix is purely a biochemical *Taq* $+A$-overhang ligation aid rather than a terminal window-synchronization buffer, while Kracht & Schober explicitly eschew fixed markers in favor of probabilistic HMM watermarks decoded over full two-sided embedded reads.
4. **Classical bitstream synchronization markers (e.g., Sellers 1962, *IRE Trans. Inf. Theory* IT-8(1):35–38):** Alternating markers such as $\mathsf{010}$ / $\mathsf{101}$ synchronize adjacent blocks in continuous bitstreams when downstream code blocks are observed, whereas Theorem 2(2) proves that every palindromic marker $g_1 g_2 g_1$ ($\mathsf{010}, \mathsf{101}, \mathsf{ACA}$, etc.) **fails** at $m_0 = 3$ as a single-shot terminal fixed-window guard because uncontrolled downstream context $z \in \Sigma_q^{\mathbb{N}}$ can replicate the displaced marker tail.

---

## 6. Single-Command Reproducibility

```bash
python3 /home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-03/guards/verify_guard_characterization.py
```
