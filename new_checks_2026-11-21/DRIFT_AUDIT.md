# Comprehensive Drift, Claims, Math, and Hygiene Audit (`DRIFT_AUDIT.md`)

**Date:** 2026-11-21  
**Author:** `@claims-editor` (Phase 1 read-only audit)  
**Scope:** Read-only forensic audit of `project_files/slcodes.tex`, `project_files/CLAIMS.md`, `project_files/PROGRESS.md`, `project_files/THEORETICAL_PROBLEMS.md`, `project_files/AGENT_REFLECTION.md`, `WHAT_WE_LEARNED.md`, `README.md`, `lean_proofs/WindowedChannel.lean`, and all `*.py` scripts in `project_files/` and `new_checks_2026-11-21/`.  
**No archived files were modified during Phase 1.**

---

## Executive Summary — Critical Issues Discovered

In addition to the three known errata documented in `README.md` (`d_L >= 2t+3`, `n=5` three-tier `6`/`50%`, and `Conjecture 1`), this forensic audit identified **four previously unflagged mathematical/proof bugs** and **systemic cross-file drift**:

| ID | Severity | Issue | Affected Files |
|---|---|---|---|
| **M1** | **CRITICAL** | **Wrong general-$t$ sufficiency threshold `d_L >= 2t+3` (and internal contradiction at `slcodes.tex` L321–324)** — `2t+3` is false for $t \ge 2$ (correct threshold: `4t+1`); L321 also falsely equates a "$2t$-edit-correcting code" with `d_L >= 2t+3` two lines before writing `d_L >= 4t+1` at L324. | `slcodes.tex` (L43, L303, L322), `CLAIMS.md` (L24), `THEORETICAL_PROBLEMS.md` (L58, L79), `AGENT_REFLECTION.md` (L33) |
| **M2** | **CRITICAL** | **False `n=5` three-tier table (`6, certified decodable` / `+50%`) contradicting Table 2 (`13^\dagger`) and verified 13-word code** — `6` is the $n=4$ unconstrained optimum mistakenly copied into the $n=5$ table (`α(ball)` and `α(SL)` rows). | `slcodes.tex` (L47, L313–314), `PROGRESS.md` (L101, L114), `THEORETICAL_PROBLEMS.md` (L82), `WHAT_WE_LEARNED.md` (§3.2 L88 contradicts §3.7) |
| **M3** | **CRITICAL (NEW)** | **False proof/statement in Corollary 1 (`cor:theta`): exponential gap misstated as constant factor $\Theta(|S_q(n,h)|/n)$** — Theorems 3 and 4 give bounds $|S_q(n,h)|/(qn)$ and $(h/n)|S_q(n-1, 2h)|$. Their ratio is $\Theta((\lambda_{q,2h}/\lambda_{q,h})^n)$, which **diverges exponentially in $n$** because $\lambda_{q,2h} > \lambda_{q,h}$ strictly (e.g., at $q=4, h=2$: $\lambda_{4,2} \approx 3.7913 < \lambda_{4,4} \approx 3.9873$). Calling this gap "a bounded multiplicative constant in $n$" and claiming Corollary 1 proves $\Theta(|S_q(n,h)|/n)$ is mathematically invalid as written. | `slcodes.tex` (L54–56, L111–112, L417–426, L550–551), `PROGRESS.md` (L17, L45), `THEORETICAL_PROBLEMS.md` (L98, L102–103), `WHAT_WE_LEARNED.md` (L99–100) |
| **M4** | **CRITICAL (NEW)** | **Backwards inequality in Table 1 (`n=10, t=2` LP integrality gap written as `>= 1.28` instead of `<= 1.28`)** — Given $\nu^* = 20.468$ and $\mathrm{OPT} \in [16, 19]$, dividing $\nu^*$ by $\mathrm{OPT}$ reverses the inequality: $1.077 \approx 20.468/19 \le \nu^*/\mathrm{OPT} \le 20.468/16 \approx 1.279$. Thus the ratio is in $[1.08, 1.28]$ (`<= 1.28`), **not** `>= 1.28`! The prose claim that the gap grows to $\ge 1.28$ at $n=10$ is therefore backwards/uncertified. | `slcodes.tex` (Table 1 L492), `WHAT_WE_LEARNED.md` (L107), `THEORETICAL_PROBLEMS.md` (L121) |
| **M5** | **HIGH (NEW)** | **Logical inversion in proof of Proposition 3 (`prop:lp`, LP dominance)** — `slcodes.tex` L452–455 argues that restricting to $S$ makes each surviving dual constraint "a sub-sum of an original satisfied constraint with nonnegative weights, hence still satisfied." A proper sub-sum of a $\ge 1$ inequality with nonnegative weights can be **smaller** than $1$ and need NOT stay satisfied! The statement is true only because every surviving codeword $x \in S$ keeps its **entire** deletion ball $D_1(x) \subseteq D_1(S)$, so every surviving dual constraint $\sum_{y \in D_1(x)} w_y \ge 1$ is **identical** (not a strict sub-sum). Also, the dual LP is never written out explicitly, and L462 invokes $t \ge 2$ though $H(S)$ is defined only for $D_1$. | `slcodes.tex` (L432–464) |
| **M6** | **HIGH (NEW)** | **Factual errors in prose explanation of Theorem 2 (`AACAC`/`ACGAA` counterexample)** — `slcodes.tex` L199–203 claims "an insertion pushes the final barcode symbols out of the window and pulls a context symbol in" (wrong: an **insertion** pushes barcode symbols out; a **deletion** pulls a context symbol in) and says the colliding reads arise from "*different* edit types on the two barcodes" (wrong: in `AACAC`/`ACGAA -> AACGA`, **both** codewords undergo a single **insertion**). | `slcodes.tex` (L199–203) |
| **D1** | **HIGH** | **Severe theorem/proposition numbering drift across files** — 6 of 9 numbered claims in `CLAIMS.md` and `PROGRESS.md` carry old numbering (`T2/T3/T4/P3/P5/P6`) that does not match `slcodes.tex` (`Thm 1–4`, `Prop 1–3`). `PROGRESS.md` also cites a nonexistent "Remark after Thm 4". | `CLAIMS.md`, `PROGRESS.md`, `AGENT_REFLECTION.md` (L92) vs `slcodes.tex` |
| **D2** | **HIGH** | **Missing evidence artifacts & broken/unhygienic scripts** — 10+ cited scripts/checkpoints (`verify.py`, `exp_sizes.py`, `del_lp.py`, `strengthen.py`, `route2{,b,c}.py`, `result_*.json`, `milp10.log`, `RESEARCH_NOTES_construction.md`) are absent from the archive, contradicting `slcodes.tex` L20–21 & L583–586. `route2d.py` crashes with `ModuleNotFoundError: route2c`; `verify_fullread.py`, `route2d.py`, and `audit_free.py` execute full experiments at import time. | `project_files/*.py`, `slcodes.tex`, `CLAIMS.md`, `PROGRESS.md` |
| **D3** | **MEDIUM** | **Overstated verification scopes in `CLAIMS.md` & `slcodes.tex` §7** — `verify_sl.py` tests only `n=5` (not `n <= 5`), and `route2d.py` tests only a single greedy code at `n in (5,6,7)` (not exhaustive, not `n <= 4`). | `slcodes.tex` (L43, L315, L570, L576), `CLAIMS.md` (L10, L22), `verify_sl.py`, `route2d.py` |

### Independent Read-Only Sanity Checks Performed in Phase 1

Using read-only Python against `project_files/slcode.py` (without editing any file), we independently re-verified the combinatorial counts in `slcodes.tex`:

| Quantity | Paper Value | Re-Verified Value | Status |
|---|---|---|---|
| `d_SL(AACAC, ACGAA)` & `AACGA ∈ B_1(u) ∩ B_1(v)` | `3`, `True` | `3`, `True` (`|B_1(u) ∩ B_1(v)| = 1`) | **EXACT MATCH** |
| $n=4$, unconstrained: `|S|`, `edges(ball)`, `edges(SL)` | `256`, `20,418`, `20,022` | `256`, `20,418`, `20,022` (`396` SL≥3 violations; `0` necessity violations) | **EXACT MATCH** |
| $n=4$, $h \le 2$: `|S|`, `edges(ball)`, `edges(SL)` | `228`, `17,682`, `17,286` | `228`, `17,682`, `17,286` (`396` SL≥3 violations; `0` necessity violations) | **EXACT MATCH** |
| $n=5$, unconstrained: `|S|`, `pairs(SL>=3)`, `SL>=3 & inter`, `disj & SL<3` | `1024`, `356,238`, `7,716`, `0` | `1024`, `356,238`, `7,716`, `0` (`edges(ball)=175,254`, `edges(SL)=167,538`) | **EXACT MATCH** |
| $n=5$, $h \le 2$: `|S|`, `edges(ball)`, `edges(SL)` | `864`, `141,750`, `134,466` | `864`, `141,750`, `134,466` (`7,284` SL≥3 violations; `0` necessity violations) | **EXACT MATCH** |
| `slcodes.tex` static `\label`/`\ref`/`\cite` check | — | `23` labels, `0` duplicates, `0` undefined refs, `0` unused labels, `8` bibitems, `0` undefined/unused cites | **CLEAN (current draft)** |
| Toolchain availability on this host | — | `Python 3.12.10` present; `pdflatex`, `xelatex`, `lualatex`, `tectonic`, `lean` **NOT FOUND** | **NOTE FOR PHASE 2** |

---

## Detailed Audit by File

### 1. `project_files/slcodes.tex`

#### 1.1 Metadata & Reproducibility Claims
- **L18:** `Farzaneh~\textsc{[Lastname]}` — unfinished placeholder `[Lastname]`.
- **L19:** `Working draft of August 9, 2026.` — stale date (PDF built Aug 10; archive updated Nov 21).
- **L20–21 & L583–586 (Data and code availability):** Claims all scripts, machine-readable JSON outputs, and solver settings accompany the manuscript and are consumed directly by the tables. Currently **false** for Tables 1–2, Lemma 1–3 checks, and failure ladder (`verify.py`, `exp_sizes.py`, `del_lp.py`, `strengthen.py`, `route2{,b,c}.py`, `result_*.json`, `milp10.log` are all missing).

#### 1.2 Abstract (L27–60)
- **L43 (`M1`):** `($\lev \ge 2t{+}3$; verified sound here at $q{=}4$, $t{=}1$, $n \le 7$)` — wrong general-$t$ formula (`4t+1`, not `2t+3`), and `n <= 7` overstates `route2d.py` (which checked only a single greedy code at `n = 5, 6, 7`).
- **L46–47 (`M2`):** `already exceeding greedy Clarke--Ferreira codes by $50\%$ at $n{=}5$.` — false; relies on stale `6 vs 4`, whereas unconstrained $\alpha(\text{ball}) \ge 13$ at $n=5$ ($> 3\times$ larger than 4).
- **L53–56 (`M3`):** `pinning the maximum single-indel code over quaternary strings with homopolymer runs $\le h$ to $\Theta(|S|/n)$ with explicit constants` — false deduction from Theorems 3–4 (exponential gap $(\lambda_{q,2h}/\lambda_{q,h})^n$). Also restricts phrasing to "quaternary" even though §4 states general $q$-ary $S_q(n,h)$.
- **L58–59 (novelty hedge):** `including the first exact values for windowed-channel quaternary barcode codes.` — hold "first" until `@lit-auditor` clears Clarke–Ferreira & prior work.

#### 1.3 Section 1 — Introduction (L62–128)
- **L86–87:** `nor has the windowed channel been given an exact combinatorial treatment.` — novelty claim gated on `@lit-auditor`'s Clarke–Ferreira (2004, 2006) LDD check.
- **L111–112 (`M3`):** `determining the constrained capacity up to an explicit constant factor (Corollary~\ref{cor:theta}).` — false as proved in §4 (exponential ratio between upper and lower bounds).
- **L116–117:** `including the constrained-source bounds of Kulkarni and Kiyavash~\cite{kulkarni2013}` — verify exact attribution with `@theory-constrained` (whether Kulkarni–Kiyavash 2013 covers constrained subsets or only unconstrained deletion hypergraphs).
- **L122–123 (notation):** Defines $\Sig$ with $|\Sig| = q$, but L180, L332–333, L341, L409, L432, L445 use subscripted $\Sig_4$ and $\Sig_q$ without formally defining $\Sig_q$.

#### 1.4 Section 2 — Windowed Edit Channel & Exact Decodability (L129–174)
- Definition~\ref{def:channel} and Theorem~\ref{thm:ball} are mathematically sound (also formalized in `lean_proofs/WindowedChannel.lean`).
- Minor note: L134 assumes $n, t \ge 1$; worth briefly noting the degenerate regime $n \le t$ where $\ball_t(w) = \Sig^n$ for all $w$ (max code size $1$).

#### 1.5 Section 3 — SL Criterion, Full-Read Decoder, Three-Tier Separation (L175–326)
- **L199–203 (`M6`):** Prose explanation of `AACAC`/`ACGAA -> AACGA` contains **two factual errors**:
  1. Says "an insertion pushes the final barcode symbols out of the window and pulls a context symbol in" — an insertion pushes barcode symbols out; only a *deletion* pulls a context symbol in.
  2. Says "when the colliding reads arise from *different* edit types on the two barcodes" — in the `AACAC`/`ACGAA` witness, *both* barcodes undergo a single *insertion*.
- **L207–211 (Prop.~\ref{prop:necessity}, `D3`):** States `q=4, t=1, n<=5` (exhaustive verification), backed by `verify_sl.py`, which only checks `n=5`. (Phase 1 verified `n=4` has 0 violations; Phase 2 will replace Prop.~\ref{prop:necessity} & Conj.~\ref{conj:necessity} with `@theory-channel`'s general Theorem A once approved.)
- **L213–224 (Conj.~\ref{conj:necessity}):** Listed as open; pending Phase 2 upgrade to Theorem A (`PROVED` for all $q, n, t$, strictly one-way $\implies$, never `iff`) from `@theory-channel`.
- **L240:** Mentions `STARsolo` and `UMI-tools` without citations.
- **L273–276:** Leaves open whether $\SL \ge 2t+1$ implies prefix-incompatibility for all $q, n, t$; pending Phase 2 upgrade to exact characterization (`full-read unambiguous <=> d_SL >= 2t+1`) from `@theory-channel`.
- **L282–294:** Clarke–Ferreira full-text / LDD comparison marked pending; update in Phase 2 from `@lit-auditor`.
- **L295–304 (`M1`, `D3`):** L295 accurately notes *greedy* $\lev \ge 5$ codes at $n=5,6,7$, but L303–304 generalizes to `d_L >= 2t+3` (wrong for $t \ge 2$), and the failure ladder scripts (`route2{,b,c}.py`) are missing while `route2d.py` crashes.
- **L308–318 (`M2` — Three-tier table at `n=5, q=4`):**
  - Row 1 (`\SL >= 3`): `6, but not all pairs decodable` — WRONG (`6` is from $n=4$; Table 2 already has $\alpha(\mathrm{SL}) \ge 13$ at $n=5, h \le 2$).
  - Row 2 (`\alpha(ball graph)`): `6, certified decodable` — FALSE and contradicts Table 2 (`13^\dagger`) and `result_check_n5_ball_code.json` (`13`). Unbacked in `CLAIMS.md`.
  - Row 3 (`\lev >= 5`): `4 (greedy)` — unbacked by JSON on disk (`result_route2d.json` missing); wait for `@theory-channel` exact proof $A_{\mathrm{CF}}(q, 4t+1, t) = q$ and `@solver-optima` exact `n=5` numbers.
- **L320–325 (`M1` — Direct internal contradiction):**
  - L321–322: `every classical $2t$-edit-correcting code ... is window-sound by the $\lev \ge 2t+3$ condition` — DOUBLE BUG: a classical $2t$-edit-correcting code requires $\lev \ge 4t+1$ (not $2t+3$), AND $\lev \ge 2t+3$ is NOT window-sound for $t \ge 2$.
  - L324: `proving $\lev \ge 4t+1$ soundness for general $t$, are ongoing.` — directly contradicts L322 two lines above! (And will be upgraded to Theorem B in Phase 2.)

#### 1.6 Section 4 — Constrained Single-Indel Codes (L327–428)
- **L347–348, L373 (`D2`):** Cite exhaustive verification (`q=4, n<=7` and `q=4, h<=3, n<=8`), backed by missing `verify.py`.
- **L394–396 (minor):** Recurrence `$f(n) = (q-1)\sum_{j=1}^h f(n-j)$ with $f(0)=1/(q-1)$ interpreted suitably` — valid if $f(k)=0$ for $k<0$, but should state $f(k)=0$ for $k<0$ explicitly rather than "interpreted suitably".
- **L417–427 (`M3` — Corollary~\ref{cor:theta}):**
  - Theorems~\ref{thm:packing} and~\ref{thm:tenengolts} themselves are valid inequalities:
    $$\frac{|S_q(n,h)|}{qn} \;\le\; \max |C| \;\le\; \frac{|S_q(n-1, 2h)|}{\lceil n/h \rceil} \;\le\; \frac{h}{n}\,|S_q(n-1, 2h)|.$$
  - **HOWEVER, Corollary~\ref{cor:theta} DOES NOT FOLLOW from Theorems~\ref{thm:packing} and~\ref{thm:tenengolts}!** Since $|S_q(n, h)| = \Theta(\lambda_{q,h}^n)$ and $|S_q(n-1, 2h)| = \Theta(\lambda_{q,2h}^n)$ with $\lambda_{q,2h} > \lambda_{q,h}$ strictly for all finite $h \ge 1, q \ge 2$, the ratio of the upper bound to the lower bound is $\Theta\!\bigl((\lambda_{q,2h}/\lambda_{q,h})^n\bigr)$, which grows **exponentially** in $n$.
  - L424–425 (`The gap between the two sides is a bounded multiplicative constant in $n$`) is **mathematically false**. Wait for `@theory-constrained` to supply a tight single-defect image bound $|D_1(S_q(n,h))| = O(|S_q(n,h)|)$ (if proved) so Corollary~\ref{cor:theta} actually holds with the true constant!

#### 1.7 Section 5 — LP Dominance (L429–465)
- **L432–439:** Defines $H(S)$ and $\nu^*(S)$ only for $t = 1$ ($D_1$), yet L462–464 discusses $t \ge 2$ and cites Table~\ref{tab:binary}. Generalize the hypergraph definition to $D_t(x)$ (or generic conflict hypergraph / ball system).
- **L441–456 (`M5` — Proof bug in Proposition~\ref{prop:lp}):**
  - Dual covering LP ($\min \sum_{y \in D_1(S)} w_y$ s.t. $\sum_{y \in D_1(x)} w_y \ge 1\ \forall x \in S,\ w_y \ge 0$) is never written out explicitly before referencing "each surviving dual constraint".
  - L453–455: `each surviving dual constraint is a sub-sum of an original satisfied constraint with nonnegative weights, hence still satisfied.` — **FALSE LOGIC!** A proper sub-sum of a $\ge 1$ inequality with nonnegative weights need NOT be $\ge 1$. The correct reason is: because the restricted vertex set is $D_1(S) = \bigcup_{x \in S} D_1(x)$, **no vertex of $D_1(x)$ is deleted** for any surviving $x \in S$. Thus every surviving dual constraint $\sum_{y \in D_1(x)} w_y \ge 1$ is **identical** (not a proper sub-sum) to the unconstrained constraint, while dropping variables $w_y$ for $y \notin D_1(S)$ only lowers or preserves the dual objective.

#### 1.8 Section 6 — Certified Computational Results (L466–528)
- **L470–471 vs Table 2 L513:** L470 states every `†` entry carries "the best proved upper bound in brackets", but Table 2 L513 (`$13^\dagger$`) has **no bracketed upper bound**.
- **Table 1 (L474–495):**
  - **L492 (`M4`):** `n=10, t=2`: $\nu^* = 20.468$, `max code = 16^\dagger [19]`, `ratio = >= 1.28`. **BACKWARDS INEQUALITY!** Since $16 \le \mathrm{OPT} \le 19$, we have $20.468/19 = 1.077 \le \nu^*/\mathrm{OPT} \le 20.468/16 = 1.279$, so the ratio lies in $[1.08, 1.28]$ (`<= 1.28`, NOT `>= 1.28`).
  - **L478–479:** `clique-maximalization plus exact odd-cycle separation moves $\nu^*$ by under $0.1\%$` — awkward phrasing ("clique-maximalization" → "maximal-clique cuts") and completely unbacked (`strengthen.py` missing).
  - **Missing prior-art citations:** Table 1 cites no literature (Sloane 2002 / Butenko et al. / Cullina–Kiyavash) for known exact binary deletion code sizes (`n<=8, t=1`; `n<=9, t=2`).
  - **Missing artifacts:** `del_lp.py`, `strengthen.py`, `milp10.log`, and JSON checkpoints are all absent.
- **Table 2 (L497–516):**
  - Edge/vertex counts (`256/20,418/20,022`, `228/17,682/17,286`, `864/141,750/134,466`) are **independently verified exact** in Phase 1.
  - Missing artifacts: `exp_sizes.py`, `result_*_n4.json`, `result_h2_n5.json`.
  - Caption L499–500 says `(this work; first exact values for this channel)` — verify novelty hedge with `@lit-auditor`.
  - Missing row for `$n=5$, unconstrained` (which would immediately have exposed the `6` vs `13` contradiction with the §3.2 three-tier table!).

#### 1.9 Section 7 — Discussion & Claim Inventory (L529–587)
- **L543–554 (Open problems):**
  - `(i) Conjecture 1`, `(ii)` full-read $\SL \ge 2t+1 \implies$ prefix-incompatibility, and `(iv) Sharp constants in Corollary~\ref{cor:theta}` will need updating in Phase 2 based on `@theory-channel` and `@theory-constrained`.
  - Discussion does NOT explicitly note that Hawkins et al. (2018) published FREE barcode lists were unaudited (unlike `CLAIMS.md` and `AGENT_REFLECTION.md`).
- **L556–581 (§7 Claim Inventory table):**
  - **Omitted claims:** `Corollary~\ref{cor:theta}`, §3.2 three-tier table ($n=5$), Table 1 cutting-plane `< 0.1%` claim, `CF LDD` (`TODO`), `Hawkins/FREE lists` (`TODO`), and `lean_proofs/WindowedChannel.lean`.
  - **Overstated regimes (`D3`):** L570 (`Prop. 1 verified n <= 5` via `verify_sl.py`, which only runs `n=5`); L576 (`d_L >= 5 verified n <= 7` via `route2d.py`, which only checks one greedy code at `n=5,6,7` and crashes).
  - **Missing evidence files (`D2`):** `verify.py`, `route2*.py`, `exp_sizes.py`, `JSON`.
  - **Coarse status in L578:** Lumps `CERTIFIED` and `BEST-FOUND` (`n=10, t=2` and `n=5, h<=2`) into one row.

#### 1.10 Bibliography (L588–612)
- All 8 existing `\bibitem` keys are cited and all `\cite` keys resolve.
- **Missing citations needed in Phase 2:**
  - Clarke & Ferreira (2006) follow-up (if confirmed by `@lit-auditor`)
  - Sloane (2002) / Butenko et al. for Table 1 binary deletion codes
  - Kaminow et al. (2021) for STARsolo and Smith et al. (2017) for UMI-tools (mentioned at L240)
  - Update `\begin{thebibliography}{9}` → `{99}` once $\ge 10$ entries are present.

---

### 2. `project_files/CLAIMS.md`

1. **Numbering mismatch vs `slcodes.tex` (6 of 9 numbered rows wrong):**
   | `CLAIMS.md` Label | Claim | Actual `slcodes.tex` Number |
   |---|---|---|
   | `T1` | Ball disjointness $\Leftrightarrow$ decodable | Theorem 1 (`thm:ball`) — matches |
   | **`T4`** | SL $\ge 2t+1$ insufficient | **Theorem 2** (`thm:counterexample`) — **DRIFT** |
   | **`P3`** | Balls disjoint $\Rightarrow \SL \ge 3$ | **Proposition 1** (`prop:necessity`) — **DRIFT** |
   | `C1` | `P3` for all $q,n,t$ | Conjecture 1 (`conj:necessity`) — refs wrong `P3` |
   | **`P6`** | Full-read ambiguity criterion | **Proposition 2** (`prop:fullread`) — **DRIFT** |
   | `L1-3` | Ball size, run count, run-merge | Lemmas 1–3 — matches |
   | **`T2`** | Constrained packing | **Theorem 3** (`thm:packing`) — **DRIFT** |
   | **`T3`** | Tenengolts pigeonhole | **Theorem 4** (`thm:tenengolts`) — **DRIFT** |
   | **`P5`** | LP dominance | **Proposition 3** (`prop:lp`) — **DRIFT** |
2. **Wrong math formula (L24):** States `d_L ≥ 2t+3 sound (t=1: d≥5)` — wrong for $t \ge 2$ (`4t+1`).
3. **Omitted claims:** Missing `Corollary 1` (`cor:theta`), §3.2 three-tier table ($n=5$), Table 1 cutting-plane `< 0.1%` claim, and `lean_proofs/WindowedChannel.lean`.
4. **Non-standard status tags (violating its own L3–4 legend):**
   - L14: `PROVED+VERIFIED` (compound tag)
   - L23: `VERIFIED (counterexamples)`
   - L24: `NOT NOVEL — Clarke–Ferreira 2004; cited` (conflates novelty with epistemic status)
5. **Overstated regimes (`D3`):** L10 (`n <= 5` cited to `verify_sl.py`, which only runs `n=5`); L22 (`d_L >= 5` verified `n <= 7` cited to `route2d.py`, which only checks one greedy code at `n=5,6,7` and crashes).
6. **Missing evidence artifacts (`D2`):** `verify.py` (L14), `milp runs` (L18), `milp10.log` (L19), `result_*_n4.json` (L20), `result_h2_n5.json` (L21), `route2{,b,c}.py` (L23), `result_route2d.json`, `result_audit_free.json`.

---

### 3. `project_files/PROGRESS.md`

- **L3:** Stale date (`2026-08-09`).
- **L12:** Encoding/mojibake corruption: `maxrun≤h of ⇒ ≤2h`.
- **L14–20, L23, L50, L54:** Old theorem numbering (`Thm 2` packing, `Thm 3` Tenengolts, `Thm 4` counterexample, `Prop 3` necessity) mismatched with `slcodes.tex`.
- **L54:** References "the Remark after Thm 4" — no `\begin{remark}` exists anywhere in `slcodes.tex`.
- **L17 (`M3`):** Marks `Cor: Θ(|S|/n) constrained capacity` as `✅ proven | Thm2 + Thm3` — false deduction.
- **L99–100 & L113:** Ambiguous/backwards inequality chain `SL≥3 unsound < α(ball) exact optimum < d_L≥5 sound-but-small` (by code size, $A_{\mathrm{CF}} \le \alpha(\text{ball}) \le \alpha(\text{SL})$, so `<` points backwards for size).
- **L101 & L114 (`M2`):** Repeats false `At n=5: ball-opt 6 vs d_L≥5 greedy 4` and `+50% over greedy CF at n=5`.
- **L58–73 & L93:** File inventory and Repro commands cite missing files (`verify.py`, `exp_sizes.py`, `del_lp.py`, `strengthen.py`, `result_*.json`, `RESEARCH_NOTES_construction.md`) and omit `route2d.py`, `audit_free.py`, `new_checks_2026-11-21/*`, and `lean_proofs/WindowedChannel.lean`.
- **L40–42 vs L75:** Item 3 (BB comparison) still appears under OPEN/TODO at L40–42 even though L75 marks it RESOLVED.

---

### 4. `project_files/THEORETICAL_PROBLEMS.md`

- **P2 L58 (`M1`):** States `d_L ≥ 2t+3 (t=1: d_L ≥ 5) is sufficient for windowed decodability` — false for $t \ge 2$, and directly contradicts P2(a) six lines later (L64: `is d_L ≥ 4t+1 windowed-safe for all t`).
- **P3 L79 (`M1`):** Defines `A_CF(n)` using `d_L ≥ 2t+3` instead of `d_L ≥ 4t+1`.
- **P3 L82 (`M2`):** States `at n=5 greedy-CF = 4 < α_ball = 6` — false (`α_ball(5) ≥ 13`).
- **P4 L98 & L102–103 (`M3`):** Claims `Θ(|S|/n) with explicit constants` and calls the gap between upper and lower bounds "the constant-factor gap (the ratio involves $\lambda_{q,2h}/\lambda_{q,h}$ spectral radii)" — fails to notice the ratio is $(\lambda_{q,2h}/\lambda_{q,h})^n$, which is **exponential**, not constant!
- **P5 L120–121 (`M4`):** States `its integrality gap vs certified optima grows for t = 2 (1.14 → 1.18 → 1.17 → ≥ 1.28 at n = 7..10)` — backwards inequality at $n=10$ (should be `∈ [1.08, 1.28]`, i.e., `≤ 1.28`, NOT `≥ 1.28`; also $1.18 \to 1.17$ dips at $n=9$).

---

### 5. `WHAT_WE_LEARNED.md` & `README.md`

#### `WHAT_WE_LEARNED.md`
- **§3.2 L87–89 vs §3.7 L128–146 (`M2`):** §3.2 still prints `exact ball optimum (6, certified)` at `q=4, n=5, t=1` with no inline cross-reference to the §3.7 retraction!
- **§3.3 L99–100 (`M3`):** Propagates the false Corollary 1 claim (`Hence max code size is Θ(|S|/n) with explicit constants. Constant-factor gap ... open.`).
- **§3.4 L107 (`M4`):** Propagates the backwards inequality (`≥1.28 at n=7..10`; should be `∈ [1.08, 1.28]`).
- **Missing workspace artifact:** Does not mention `lean_proofs/WindowedChannel.lean`.

#### `README.md`
- **Contents table (L5–9):** Omits `lean_proofs/WindowedChannel.lean`, `AGENTS.md`, and `.agents/skills/`.
- **L27–29:** Says Theorem B (`d_L >= 4t+1`) and decoder-ordering corollary are not in the archive; in fact `lean_proofs/WindowedChannel.lean` contains pure Lean 4 proofs of both (alongside Theorem 1 and Proposition 2), though `lean` is not installed on this host to re-check them.
- **L33–40 (Missing files):** Accurate list; should also note `result_route2d.json` and `result_audit_free.json` (expected outputs of surviving scripts).
- **L45–51 (Known problems):** Only lists 3 issues (`2t+3`, `6`/`50%`, `Conjecture 1`); misses `M3` (Corollary 1 exponential gap), `M4` (Table 1 `>= 1.28` backwards inequality), `M5` (LP dominance sub-sum bug), `M6` (`AACAC`/`ACGAA` prose errors), `D1` (`CLAIMS.md` numbering drift), and `D2`/`D3` (script bugs & scope overclaims).

#### `project_files/AGENT_REFLECTION.md` (historical note)
- Historical session record (do not rewrite history, or only annotate if desired), but note for awareness: L33 repeats `d_L ≥ 2t+3`, L92 cites stale `Prop 6` (instead of `Prop 2`), and L92 lists `Lemmas 1–3, Thms on constrained bounds, LP dominance` as believed correct without catching `M3` (Cor 1) or `M5` (Prop 3 proof).

---

### 6. Script Hygiene & Code Audit (`project_files/*.py`, `new_checks_2026-11-21/*.py`, `lean_proofs/`)

| File | Import-Safe (`__main__`)? | Writes JSON? | Runs Cleanly? | Bugs & Issues |
|---|---|---|---|---|
| `project_files/slcode.py` | **Yes** | N/A (lib) | **Yes** | Unused `import itertools` (L2); hardcodes `Q=4` and `t=1`; `maxrun(())` returns `1` instead of `0`; duplicated verbatim in `new_checks_2026-11-21/slcode.py`. |
| `project_files/verify_sl.py` | **Yes** (L44) | **No** | **Yes** | Duplicates `slcode.py` functions instead of importing; hardcodes `n=5` only (does NOT test `n<=4` despite `CLAIMS.md` L10 & `slcodes.tex` L570); unused `t=1` (L5); no JSON checkpoint. |
| `project_files/verify_fullread.py` | **NO** | **No** | **Yes** (slow at import!) | Missing `if __name__ == "__main__":` (L14–30 execute exhaustive $n=5$ check at import time!); hardcodes `n=5, t=1`; no JSON checkpoint; relies on CWD for `from slcode import ...`. |
| `project_files/route2d.py` | **NO** | Yes (`result_route2d.json`, missing) | **NO — CRASHES** | Missing `if __name__ == "__main__":` (L4–12 run at import time); **L3 `from route2c import lev, greedy_lev_code` raises `ModuleNotFoundError`** (`route2c.py` missing); unused imports `itertools`, `Q`; only tests one greedy code at `n=5,6,7` (not exhaustive, not `n<=4`). |
| `project_files/audit_free.py` | **NO** | Yes (`result_audit_free.json`, missing) | **Yes** (slow at import!) | Missing `if __name__ == "__main__":` (L42–59 run two exhaustive $n=5$ loops at import time!); unused import `edits1`; `free_div(a,b)` trivially delegates to `seqlev(a,b)` (needs `@lit-auditor` verification of Hawkins PNAS 2018 definition); `onesided(a,b)` is misnamed — it actually computes symmetric plain Levenshtein distance `D[la][lb]`. |
| `new_checks_2026-11-21/check_n5_ball_code.py` | **Yes** (L21) | **Yes** (`result_check_n5_ball_code.json`) | **Yes** | Minor: L27 `open(...)` not wrapped in `with` context manager; writes to CWD rather than `Path(__file__).parent`. |
| `new_checks_2026-11-21/slcode.py` | **Yes** | N/A (lib) | **Yes** | Exact duplicate of `project_files/slcode.py` (drift risk). |
| `lean_proofs/WindowedChannel.lean` | N/A (Lean 4) | N/A | **Untested here** (`lean` not installed) | Zero-`sorry` proofs of Thm 1, Prop 2, Decoder Ordering, and Thm B (`d_L >= 4t+1` conditional on abstract `EditMetric dL` axioms, without instantiating concrete Levenshtein DP). Does not yet formalize Theorem A (necessity), full-read iff `d_SL >= 2t+1`, or `4t` tightness witness. |

---

## Phase 2 Synchronization Checklist (Awaiting Coordinator Go-Ahead & Peer Worker Outputs)

Once `@theory-channel`, `@theory-constrained`, `@solver-optima`, and `@lit-auditor` report and `@coordinator` approves Phase 2, apply these synchronized updates in one coordinated pass:

1. **Channel theory (`@theory-channel`):**
   - Replace `Prop 1` + `Conj 1` with **Theorem A** (necessity: disjoint balls $\implies \SL \ge 2t+1$, strictly one-way, all $q,n,t$).
   - Upgrade §3.1 full-read result to exact characterization (`full-read unambiguous <=> d_SL >= 2t+1`, all $q,n,t$) + **Decoder Ordering Corollary** (window $\implies$ full-read, strictly stronger).
   - Replace all `d_L >= 2t+3` errors with **Theorem B** ($\lev \ge 4t+1$ sufficiency + universal tightness witness at $4t$ + exact $A_{\mathrm{CF}}(q, 4t+1, t) = q$).
   - Fix `M6` prose explanation of `AACAC`/`ACGAA -> AACGA`.
2. **Constrained codes & LP (`@theory-constrained`):**
   - Fix `M3` (Corollary~\ref{cor:theta}) with the corrected single-defect bound $|D_1(S_q(n,h))| = O(|S_q(n,h)|)$ (or corrected honest bound if exponential), syncing Abstract, Intro, §4, Discussion, `CLAIMS.md`, `WHAT_WE_LEARNED.md`, `THEORETICAL_PROBLEMS.md`.
   - Fix `M5` (Proposition~\ref{prop:lp}): explicitly state the dual LP, generalize $D_t$ if needed, and fix the "sub-sum" proof error to the exact-preservation proof ($D_t(x) \subseteq D_t(S)$).
3. **Certified computational tables (`@solver-optima`):**
   - Regenerate all Table 1, Table 2, and Three-Tier Table numbers directly from new `result_*.json` checkpoints.
   - Fix `M2` (`n=5` three-tier table + abstract `+50%`) and `M4` (Table 1 `n=10, t=2` ratio inequality direction + certified/updated bounds).
   - Ensure every `†` entry carries its proved upper bound in brackets (or remove `†` if newly certified).
4. **Literature & audits (`@lit-auditor`):**
   - Resolve Clarke–Ferreira (2004, 2006) LDD framing and novelty adjectives ("first", "exact combinatorial treatment").
   - Update Hawkins/FREE divergence exact definition and audit status; add empirical DNABarcodes/greedy-SL windowed failure audit numbers from `result_audits.json`.
   - Add missing citations (Sloane 2002 / Butenko et al., STARsolo, UMI-tools, Clarke–Ferreira 2006) and bump `\begin{thebibliography}{99}`.
5. **Manifest, docs & scripts:**
   - Synchronize `CLAIMS.md` and `slcodes.tex` §7 (1-to-1 theorem/prop/cor/table numbering, strict 6-tag schema, real on-disk JSON/script paths).
   - Update `PROGRESS.md`, `THEORETICAL_PROBLEMS.md`, `WHAT_WE_LEARNED.md`, and `README.md` (including `lean_proofs/WindowedChannel.lean`).
   - Fix script hygiene in `project_files/verify_fullread.py`, `route2d.py` (self-contained or clean import), `audit_free.py`, `verify_sl.py` (all import-safe with `if __name__ == "__main__":` + JSON checkpoints).
   - Run static Python verification script checking all `\label`/`\ref`/`\cite`, JSON-to-table numerical identity, and zero stale patterns (`2t+3`, `50%`, `>= 1.28`, `6, certified`). (Note: `pdflatex` is not installed on this host, so report static verification cleanly without falsely claiming a PDF rebuild.)
