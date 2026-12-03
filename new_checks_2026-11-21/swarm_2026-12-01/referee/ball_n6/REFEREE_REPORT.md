# Independent Referee Report: `ball_n6` ($q=4, n=6, t=1$, Fixed-Window Read Ball)

**Date:** 2026-12-02  
**Referee scope:** Independent verification of codebooks, Schrijver $\vartheta'$ SDP upper-bound certificates, and conditional-$\vartheta$ run logs for DNA length-6 single-edit fixed-window codes ($q=4, n=6, t=1$), both unconstrained and $h \le 2$.  
**Independence:** Zero code shared with `ball_n6/` (`common.py`, `check_theta_certificate.py`, `theta_sdp.py`, `theta_cond.py`). All channel primitives were rebuilt from the fixed-window definition and cross-checked against `new_checks_2026-11-21/slcode.py` and `src/slcodes_lib.py`.

---

## 1. Executive Verdict Table

| Regime ($q=4, n=6, t=1$) | Prior Bounds | Refereed Bounds | LB Codebook | LB Tag | UB Certificate | UB Exact Value | UB Tag | Overall Interval Status |
|---|---:|---:|---:|---|---|---:|---|---|
| **Unconstrained** ($N = 4096$) | $[44, 67]$ | **$[44, 62]$** | `code_lb_unc.json` (`44`) | `BEST-FOUND` (codebook `CERTIFIED`) | `theta_runs/cert_thetap_unc.json` | $1 + \frac{1035283860}{16777216} = \frac{263015269}{4194304} \approx 62.70772672$ | **`CERTIFIED`** | **`BEST-FOUND` LB / `CERTIFIED` UB** |
| **$h \le 2$** ($N = 3276$) | $[36, 59]$ | **$[37, 54]$** | `runs/code_h2_37.json` (`37`) | `BEST-FOUND` (codebook `CERTIFIED`, $+1$ over prior `36`) | `theta_runs/cert_thetap_h2.json` | $1 + \frac{900059378}{16777216} = \frac{458418297}{8388608} \approx 54.64771950$ | **`CERTIFIED`** | **`BEST-FOUND` LB / `CERTIFIED` UB** |

- **All claimed bounds are ACCEPTED:** both Schrijver $\vartheta'$ upper bounds (`62` unconstrained, `54` for $h \le 2$) are **independently `CERTIFIED`** with exact integer arithmetic in plain Python 3.12 stdlib **and** independently cross-checked on the full dense $N \times N$ matrices with zero symmetry reduction.
- **Both lower-bound codebooks are ACCEPTED:** `code_lb_unc.json` (`44` words) and `runs/code_h2_37.json` (`37` words, $\max\text{run} = 2$) are **independently verified valid** (0 collisions, disjoint read balls); they carry the `BEST-FOUND` optimality tag because exact $\alpha_{\text{ball}}(4,6,1)$ remains open in $[44, 62]$ (unconstrained) and $[37, 54]$ ($h \le 2$).
- **Conditional-$\vartheta$ logs (`thetac_unc_M62.log`, `thetac_h2_M54.log`):** Neither achieved a tighter bound (details in §5).

---

## 2. Channel Primitives & Symmetry Audit

Executed in [`verify_ball_n6_theta.py`](file:///home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-01/referee/ball_n6/verify_ball_n6_theta.py) under plain `python3`:

- **From-scratch read ball $B_1(w)$ cross-check:** Checked on all $4^6 = 4096$ words against both [`slcode.py`](file:///home/farzaneh/projects/slcodes/new_checks_2026-11-21/slcode.py) and [`slcodes_lib.py`](file:///home/farzaneh/projects/slcodes/src/slcodes_lib.py):
  - `mismatches_vs_slcode = 0`
  - `mismatches_vs_slcodes_lib = 0`
  - `mismatches_max_run = 0`
- **Graph sizes:**
  - Unconstrained: $N = 4096$ vertices, $187$ $S_4$-orbits, $1{,}246{,}734$ undirected conflict edges, $7{,}139{,}826$ undirected non-edges.
  - $h \le 2$: $N = 3276$ vertices, $143$ $S_4$-orbits, $939{,}006$ undirected conflict edges, $4{,}425{,}444$ undirected non-edges.
- **$S_4$ automorphism check:** All **24/24** letter permutations $g \in S_4$ satisfy $B_1(g \cdot w) = g \cdot B_1(w)$ and $\operatorname{maxrun}(g \cdot w) = \operatorname{maxrun}(w)$ across all 4096 words.
- **String-reversal guardrail:** Confirmed **not** an automorphism of the conflict graph. Concrete witness: `u = AAAAAC`, `v = AAAGGA` collide ($B_1(u) \cap B_1(v) \neq \emptyset$), while their reversals `CAAAAA` and `AGGAAA` do **not** collide.

---

## 3. Independent Codebook Verification

| File | Constraint | Claimed | Verified Size | Distinct & Length-6 ACGT | Observed Max Run | Pairs Checked | Collisions | $\sum |B_1(w)| = |\bigcup B_1(w)|$ | `slcodes_lib.validate_code` | Verdict |
|---|---|---:|---:|:---:|---:|---:|---:|---:|:---:|---|
| [`code_lb_unc.json`](file:///home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-01/ball_n6/code_lb_unc.json) | Unconstrained | 44 | **44** | Yes | 6 | 946 | **0** | $1832 = 1832$ | `True` | Codebook `CERTIFIED`, LB `BEST-FOUND` |
| [`runs/code_h2_37.json`](file:///home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-01/ball_n6/runs/code_h2_37.json) | $h \le 2$ | 37 | **37** | Yes | 2 | 666 | **0** | $1674 = 1674$ | `True` | Codebook `CERTIFIED`, LB `BEST-FOUND` |
| [`code_lb_h2.json`](file:///home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-01/ball_n6/code_lb_h2.json) *(prior)* | $h \le 2$ | 36 | **36** | Yes | 2 | 630 | **0** | $1620 = 1620$ | `True` | Valid (superseded by 37) |

**Recommendation for Lead:** Promote `ball_n6/runs/code_h2_37.json` to `ball_n6/code_lb_h2.json` when integrating.

---

## 4. Independent Verification of Schrijver $\vartheta'$ Certificates

### 4.1 Mathematical Theorem & Proof Obligations
Each certificate provides positive integer $S = \text{scale} = 2^{24} = 16{,}777{,}216$, integer $D$, and a list of integer entries $[i, j, z]$ ($i \ne j$), defining a symmetric integer matrix $M \in \mathbb{Z}^{N \times N}$ by
$$M_{xx} = D, \qquad M_{xy} = -S + \operatorname{off}(x, y) \quad (x \ne y),$$
where $\operatorname{off}$ is the unique $S_4$- and transpose-invariant extension of the listed entries (and $0$ on unlisted pairs).

**Elementary proof (equivalent to Schrijver 1979, Theorem 2 with $A = S^{-1}((D+S)I - M)$):**  
If (i) $\operatorname{off}$ is well-defined and symmetric, (ii) $\operatorname{off}(x,y) \le 0$ for every non-edge $\{x, y\} \notin E$ (equivalently $M_{xy} \le -S \iff A_{xy} \ge 1$), and (iii) $M \succeq 0$, then for any independent set $I \subseteq V$ of size $k = |I| \ge 1$ with indicator vector $c \in \{0,1\}^N$:
$$0 \le c^\top M c = D k + \sum_{\substack{x, y \in I \\ x \ne y}} M_{xy} \le D k - S k (k - 1) \implies k \le 1 + \frac{D}{S} \implies \alpha(G) \le 1 + \left\lfloor \frac{D}{S} \right\rfloor.$$
(Neither `cert_thetap_unc.json` nor `cert_thetap_h2.json` uses `cond_terms` or `row_terms`; both are pure Schrijver $\vartheta'$ certificates.)

### 4.2 Layer 1 — Pure Python 3.12 Stdlib Exact Integer Certification (`verify_ball_n6_theta.py`)

To remain completely independent of `ball_n6/check_theta_certificate.py` (which uses Young symmetrizers and two-sided ideal spanning), our checker constructs **explicit rational $W_\lambda$-orthogonal irreducible representations** $\rho_\lambda: S_4 \to \mathrm{GL}(d_\lambda, \mathbb{Q})$ for all five irreps (`triv`, `sign`, `two`, `std`, `std_sign` — using the Hadamard zero-sum integer orthogonal basis for `std`/`std_sign` and the $\operatorname{diag}(2,6)$-orthogonal pairing basis for `two`) and verifies in exact `Fraction` arithmetic:
1. Homomorphism $\rho_\lambda(gh) = \rho_\lambda(g)\rho_\lambda(h)$ and $W_\lambda$-orthogonality $\rho_\lambda(g)^\top W_\lambda \rho_\lambda(g) = W_\lambda$ for all $g, h \in S_4$.
2. Exact multiplication table for all $24 \times 24 = 576$ pairs of Wedderburn matrix units $e^{(\lambda)}_{ab} = \frac{d_\lambda}{24} \sum_{g \in S_4} \rho_\lambda(g^{-1})_{ba}\, g$ in $\mathbb{Q}[S_4]$, plus exact partition of unity $\sum_{\lambda, a} e^{(\lambda)}_{aa} = 1_{S_4}$.
3. Since $\Pi^{(\lambda)}_{aa}$ are mutually orthogonal symmetric projectors summing to $I_N$ and commuting with $M$, and $\Pi^{(\lambda)}_{1a}$ conjugates $M|_{\operatorname{Im}(\Pi^{(\lambda)}_{aa})}$ to $M|_{\operatorname{Im}(\Pi^{(\lambda)}_{11})}$ up to positive ratio $W_{\lambda,11}/W_{\lambda,aa} > 0$, we have $M \succeq 0$ iff every exact integer Gram block $G_\lambda = \frac{1}{24} U_\lambda^\top M U_\lambda$ on $\operatorname{Im}(\Pi^{(\lambda)}_{11})$ is PSD (verified $\sum_\lambda d_\lambda m_\lambda = N$).
4. For each block $G_\lambda$, a float64 Cholesky factor of $G_\lambda - \delta I$ is rounded to integer matrix $L_{\text{int}} \approx 2^{32} L$, and the exact integer residual $R = 4^{32}(G_\lambda - \delta I) - L_{\text{int}} L_{\text{int}}^\top$ is checked against $\|R\|_F^2 < (4^{32} \delta)^2$. By Weyl's theorem, $\lambda_{\min}(G_\lambda) \ge \delta - \|R\|_F / 4^{32} > 0$, and dividing by the exact Gershgorin upper bound on $\lambda_{\max}(\frac{1}{24} U_\lambda^\top U_\lambda)$ yields an exact lower bound on $\lambda_{\min}(M)$ itself.

**Exact stdlib results (`7.04 s` total for everything):**

#### Unconstrained (`cert_thetap_unc.json`, $N = 4096$, $S = 2^{24}$, $D = 1{,}035{,}283{,}860$)
- Consistency & symmetry: `inconsistent_orbit_entries = 0`, `symmetry_violations = 0`.
- Non-edge inequalities: all `765,765` representative pairs checked (covering all `7,139,826` undirected non-edges, zero skipped), `nonedge_violations = 0`, $\max_{\{x,y\}\notin E} \operatorname{off}(x,y) = 0 \implies \min_{\{x,y\}\notin E} A_{xy} = 1/1 \ge 1$.
- Dimension check: $1\cdot 187 + 1\cdot 155 + 2\cdot 341 + 3\cdot 528 + 3\cdot 496 = 4096$.
- Exact integer PSD blocks ($k = 32$ bits):

| Irrep | Block size $m_\lambda$ | Mult. $d_\lambda$ | $\delta$ | Exact $\|R\|_F / 4^{32}$ | Safety $\delta / (\|R\|_F / 4^{32})$ | $\|N_\lambda\|_\infty$ | Certified $\lambda_{\min}(M|_{\lambda})$ LB |
|---|---:|---:|---:|---:|---:|---:|---:|
| `triv` | 187 | 1 | 16384 | $7.43 \times 10^{-4}$ | $2.21 \times 10^7$ | 6 | $2730.67$ |
| `sign` | 155 | 1 | 16384 | $3.44 \times 10^{-4}$ | $4.76 \times 10^7$ | 1 | $16384.00$ |
| `two` | 341 | 2 | 16384 | $1.43 \times 10^{-3}$ | $1.14 \times 10^7$ | 3 | $5461.33$ |
| `std` | 528 | 3 | 32768 | $2.91 \times 10^{-3}$ | $1.12 \times 10^7$ | 6 | $5461.33$ |
| `std_sign` | 496 | 3 | 32768 | $2.25 \times 10^{-3}$ | $1.46 \times 10^7$ | 3 | $10922.67$ |

- **Exact certified bound:** $\alpha_{\text{ball}}(4,6,1) \le 1 + \frac{1035283860}{16777216} = \frac{263015269}{4194304} \approx 62.70772672 \implies \mathbf{62}$, with exact certified $\lambda_{\min}(M) \ge 2730.67 > 0$ (integer units of $1/S$).

#### $h \le 2$ (`cert_thetap_h2.json`, $N = 3276$, $S = 2^{24}$, $D = 900{,}059{,}378$)
- Consistency & symmetry: `inconsistent_orbit_entries = 0`, `symmetry_violations = 0`.
- Non-edge inequalities: all `468,325` representative pairs checked (covering all `4,425,444` undirected non-edges, zero skipped), `nonedge_violations = 0`, $\max_{\{x,y\}\notin E} \operatorname{off}(x,y) = 0 \implies \min_{\{x,y\}\notin E} A_{xy} = 1/1 \ge 1$.
- Dimension check: $1\cdot 143 + 1\cdot 130 + 2\cdot 273 + 3\cdot 416 + 3\cdot 403 = 3276$.
- Exact integer PSD blocks ($k = 32$ bits):

| Irrep | Block size $m_\lambda$ | Mult. $d_\lambda$ | $\delta$ | Exact $\|R\|_F / 4^{32}$ | Safety $\delta / (\|R\|_F / 4^{32})$ | $\|N_\lambda\|_\infty$ | Certified $\lambda_{\min}(M|_{\lambda})$ LB |
|---|---:|---:|---:|---:|---:|---:|---:|
| `triv` | 143 | 1 | 16384 | $4.20 \times 10^{-4}$ | $3.90 \times 10^7$ | 2 | $8192.00$ |
| `sign` | 130 | 1 | 16384 | $2.74 \times 10^{-4}$ | $5.98 \times 10^7$ | 1 | $16384.00$ |
| `two` | 273 | 2 | 16384 | $1.07 \times 10^{-3}$ | $1.52 \times 10^7$ | 3 | $5461.33$ |
| `std` | 416 | 3 | 32768 | $2.07 \times 10^{-3}$ | $1.58 \times 10^7$ | 6 | $5461.33$ |
| `std_sign` | 403 | 3 | 32768 | $1.74 \times 10^{-3}$ | $1.89 \times 10^7$ | 3 | $10922.67$ |

- **Exact certified bound:** $\alpha_{\text{ball}}(4,6,1; h\le 2) \le 1 + \frac{900059378}{16777216} = \frac{458418297}{8388608} \approx 54.64771950 \implies \mathbf{54}$, with exact certified $\lambda_{\min}(M) \ge 5461.33 > 0$ (integer units of $1/S$).

#### Negative Controls on Layer-1 Verifier
1. Shifting $D \mapsto D - 20{,}000$ in `cert_thetap_h2.json` (forcing $\lambda_{\min}(M) \approx -3222 < 0$): **REJECTED** (`all_blocks_psd_exact = False`).
2. Flipping a single negative non-edge entry to $+1$: **REJECTED** (`AssertionError: Non-edge inequality violated 3 times!`).

### 4.3 Layer 2 — Direct Full-Matrix Cross-Check (`verify_full_matrix.py`, ZERO Symmetry Reduction)

As an additional independent check under `.venv/bin/python`, [`verify_full_matrix.py`](file:///home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-01/referee/ball_n6/verify_full_matrix.py) constructs the explicit full $4096 \times 4096$ and $3276 \times 3276$ integer matrices $M$ (every entry has $|M_{ij}| < 2^{53}$, so exact in IEEE-754 float64), verifies every single one of the $N^2$ entries directly against the rebuilt conflict graph, runs dense $N \times N$ Cholesky on $M - 16000 I$, and computes a rigorous Higham upper bound on $\|(M - 16000 I) - LL^\top\|_F$ incorporating worst-case IEEE-754 rounding ($\gamma_N |L||L|^\top + u(|M - 16000 I| + |\widehat{P}|)$, $u = 2^{-53}$):

| Case | Matrix Size | Entries Checked | Non-Edge Viol. | Shift $\delta$ | Empirical $\|R\|_F$ | Rigorous Higham UB | Rigorous $\lambda_{\min}(M)$ LB | `eigvalsh` $\lambda_{\min}(M)$ | `eigvalsh` $\lambda_{\max}(M)$ | Safety $\delta / \text{UB}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Unconstrained** | $4096 \times 4096$ | 16,777,216 | **0** | 16000 | $3.30 \times 10^{-5}$ | $0.5276$ | **$15999.472$** | $16778.160$ | $5.413 \times 10^{10}$ | $3.03 \times 10^4$ |
| **$h \le 2$** | $3276 \times 3276$ | 10,732,176 | **0** | 16000 | $2.13 \times 10^{-5}$ | $0.3392$ | **$15999.661$** | $16778.180$ | $4.036 \times 10^{10}$ | $4.72 \times 10^4$ |

Both full-matrix `eigvalsh` minimum eigenvalues match `theta_sdp.py`'s logs (`16778.160` and `16778.180`) to 8+ significant digits and corroborate the Layer-1 pure-stdlib exact integer certification with zero symmetry reduction.

---

## 5. Audit of Conditional-$\vartheta$ Tightening Logs

- [`theta_runs/thetac_h2_M54.log`](file:///home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-01/ball_n6/theta_runs/thetac_h2_M54.log): Attempted to exclude $|I| = 54$ (which would have tightened UB to 53) via 142 fixed-cardinality row-sum equalities plus 5 rounds of conditional window/general-clique cuts (3804 total constraints, 527.0 s). Final dual bound settled at $1 + D/S = 54.50949305 > 54$ (`success=False -> upper_bound=None`). **Did not improve past 54.**
- [`theta_runs/thetac_unc_M62.log`](file:///home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-01/ball_n6/theta_runs/thetac_unc_M62.log): Attempted to exclude $|I| = 62$ (which would have tightened UB to 61) via 186 row-sum equalities plus 5 rounds of cuts (7686 total constraints). Reached `[r5] it=500` with `-y0 = 62.454425`, `<J,X> = 62.459746`, `valid_bound = 62.723724 > 62` before terminating without writing a certificate. **Did not improve past 62.**

---

## 6. Referee Files Produced

All files written strictly inside `new_checks_2026-11-21/swarm_2026-12-01/referee/ball_n6/`:
1. [`verify_ball_n6_theta.py`](file:///home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-01/referee/ball_n6/verify_ball_n6_theta.py) — Primary pure-Python 3.12 stdlib independent verifier (`python3 verify_ball_n6_theta.py`, `ALL_OK = True`, 7.04 s).
2. [`stdlib_verification_output.json`](file:///home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-01/referee/ball_n6/stdlib_verification_output.json) — Complete exact stdlib verification record (all 10 blocks, residuals, safety margins, codebooks, symmetries).
3. [`verify_full_matrix.py`](file:///home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-01/referee/ball_n6/verify_full_matrix.py) — Layer-2 direct full $N \times N$ matrix cross-check (`.venv/bin/python verify_full_matrix.py`, `ALL_OK = True`, 44.87 s).
4. [`full_matrix_cross_check_output.json`](file:///home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-01/referee/ball_n6/full_matrix_cross_check_output.json) — Full-matrix Higham residual bounds and `eigvalsh` extremal eigenvalues.
5. [`result_referee_ball_n6.json`](file:///home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-01/referee/ball_n6/result_referee_ball_n6.json) — Machine-readable referee summary and verdicts.
6. [`REFEREE_REPORT.md`](file:///home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-01/referee/ball_n6/REFEREE_REPORT.md) — This report.
