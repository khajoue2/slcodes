# What we have learned — Error Correction / slcodes project

_Updated 2026-11-22. Reflects the reconciled manuscript (`project_files/slcodes.tex`), claims manifest (`project_files/CLAIMS.md`), machine-checked Lean 4 proof suite (`lean_proofs/*.lean`), pure-Python verification/certification/construction suite (`src/*.py`), JSON checkpoints (`results/*.json`), and citation-backed literature audit._

Status tags used below:

- **[LEAN4]** — machine-checked in pure Lean 4.36.0 Core (`lean_proofs/*.lean`, zero `sorry`, zero custom axioms, zero external dependencies) and proved in `project_files/slcodes.tex`.
- **[PROVED]** — complete pen-and-paper proof in `project_files/slcodes.tex` (not yet formalized in Lean 4).
- **[VERIFIED / JSON]** — backed by runnable scripts in `src/` (or `project_files/`) and machine-readable JSON checkpoints in `results/`.
- **[LIT]** — verified via web-search literature audit (with paywalled full texts explicitly flagged `TODO`).

---

## 1. The project in one paragraph

DNA barcodes are decoded in production sequencing pipelines by hard-cutting a fixed $n$-base window from the start of each read. An indel inside the barcode shifts the window boundary—pulling uncontrolled context bases in or pushing barcode bases out—so the operative channel is a *windowed* edit channel rather than the classical Levenshtein channel on isolated strings. Building on the metric-free read-ball disjointness foundation (cf. Hawkins et al. 2018 `DecodeSphere` packing), we prove that the widely deployed sequence-Levenshtein ($d_{\mathrm{SL}} \ge 2t+1$, `DNABarcodes`) rule is universally necessary yet unsound under fixed-window extraction, resolve the apparent tension with Buschmann–Bystrykh (2013) as a full-read versus fixed-window decoder mismatch, establish the exact general-$t$ Levenshtein sufficiency threshold $d_L \ge 4t+1$ with a universal $2t$-shift tightness family, machine-check all core theorems in pure Lean 4 Core, quantify silent window collisions across deployed lengths ($n = 6\text{--}12$), and provide certified/verified codebooks and homopolymer-constrained bounds.

---

## 2. Timeline

| When | What happened | Backing Artifacts |
|---|---|---|
| Aug 9, 2026 (sessions 1–5) | Classical binary deletion LP/MILP baseline; pivot to windowed DNA barcodes; SL counterexample (`AACAC`/`ACGAA` $\to$ `AACGA`); BB decoder-mismatch resolution; falsification ladder to $d_L \ge 5$; `AGENT_REFLECTION.md` and `THEORETICAL_PROBLEMS.md`. | `project_files/` (original Aug snapshot) |
| Aug 10 – Oct 3, 2026 | Early notes recording Theorem A (necessity), Theorem B ($4t+1$ sufficiency/tightness), $2t+3$ correction, decoder ordering, and `framecodes` design (artifacts were missing from the archive). | Archive notes (now fully superseded below) |
| Nov 21, 2026 | Archive sanity check (`new_checks_2026-11-21/check_n5_ball_code.py`) caught the stale $n=5$ "6 / 50%" bug in the Aug draft (found 13-word ball-disjoint code). | `new_checks_2026-11-21/` |
| Nov 22, 2026 | Full rebuild & formal verification: 5 zero-`sorry` Lean 4 Core proof modules (`lean_proofs/*.lean`), 5 import-safe Python scripts (`src/*.py`) + 4 verified JSON checkpoints (`results/*.json`), 4-gate citation-backed literature audit (Clarke–Ferreira, Hawkins/FREE, burst-deletion, Sloane/OEIS), errata fixes (including Corollary 2 exponential-gap fix and Proposition 2 dual-proof fix), and full sync of `slcodes.tex`, `CLAIMS.md`, and `WHAT_WE_LEARNED.md`. | `lean_proofs/`, `src/`, `results/`, `project_files/slcodes.tex`, `project_files/CLAIMS.md` |

---

## 3. Consolidated Results

### 3.1 Windowed channel & decoder hierarchy [LEAN4]

All results below are formally machine-checked in pure Lean 4.36.0 Core (`lean_proofs/*.lean`, zero `sorry`, standard axioms only):

- **Theorem 1 — Exact decodability (`WindowedChannel.lean`, `SlCodes.thm_exact_decodability`).** A codebook $C \subseteq \Sigma^n$ admits a zero-error fixed-window decoder iff the read balls $\mathcal{B}_t(w)$, $w \in C$, are pairwise disjoint. Uses no metric axioms (cf. Hawkins et al. 2018 `DecodeSphere` packing).
- **Theorem 2 — SL rule is insufficient (`CounterexampleAndTightness.lean`, `SlCodes.thm_sl_insufficient`, `cor_sl_not_window_decodable`).** `AACAC` and `ACGAA` have $d_{\mathrm{SL}} = 3 = 2t+1$ ($t=1$), yet one insertion into each yields the identical 5-base window `AACGA`. Exhaustively, $7{,}716$ unordered pairs at $q=4, n=5, t=1$ have $d_{\mathrm{SL}} \ge 3$ and intersecting read balls (`results/exact_optima.json`: `356,238 - 348,522 = 7,716`).
- **Theorem 3 / Theorem A — Necessity for all $q, n, t$ (`Necessity.lean`, `SlCodes.thm_necessity`, `thm_fullread_necessity`).** For all $q, n, t \ge 1$, disjoint read balls (and indeed full-read decodability) **strictly imply** $d_{\mathrm{SL}}(u, v) \ge 2t+1$. Proved via edit-script midpoint splitting (`lev_split`) + right-invariance of Levenshtein distance (`lev_right_invariance`). **Strictly one-way ($\Rightarrow$), never `iff`.** Resolves former Conjecture 1 completely.
- **Proposition 1 — Full-read criterion (`WindowedChannel.lean`, `SlCodes.prop_fullread_decodability`).** Under the Buschmann–Bystrykh full-read decoder, $u \ne v$ are ambiguous iff some corruptions $x_u, x_v$ within $t$ edits are prefix-compatible.
- **Corollary 1 — Decoder ordering (`WindowedChannel.lean`, `SlCodes.cor_window_implies_fullread`).** Fixed-window decodability strictly implies full-read decodability, which implies $d_{\mathrm{SL}} \ge 2t+1$.
- **Theorem 4 / Theorem B — Sufficiency and universal tightness of $d_L \ge 4t+1$ (`EditDistance.lean`, `SlCodes.thm_4t1_sufficient_concrete`; `CounterexampleAndTightness.lean`, `SlCodes.thm_4t_tight_universal`).**
  - *(a) Metric sandwich:* Every $p \in \mathcal{B}_t(w)$ satisfies $d_L(w, p) \le 2t$, so $d_L(u, v) \ge 4t+1 \implies \mathcal{B}_t(u) \cap \mathcal{B}_t(v) = \emptyset$ for all $q, n, t \ge 1$.
  - *(b) Universal tightness:* For every alphabet with $a \ne b$ ($q \ge 2$), every $t \ge 1$, and every $n \ge 4t$, $u = a^{n-2t} b^{2t}$ and $v = a^{n-4t} b^{2t} a^{2t}$ satisfy $d_L(u, v) = 4t$ and share $p = a^{n-4t} b^t a^{2t} b^t \in \mathcal{B}_t(u) \cap \mathcal{B}_t(v)$.
  - **Erratum fixed:** Every occurrence of the false general "$d_L \ge 2t+3$" threshold from the August draft has been removed ($2t+3$ agrees with $4t+1$ only at $t=1$ and fails at every $t \ge 2$, as also directly witnessed in `results/verify_t2.json`).

### 3.2 Full-read soundness & `t = 2` verification [VERIFIED / JSON]

- **$t = 1$ full-read check (`project_files/verify_fullread.py`):** 0/356,238 pairs with $d_{\mathrm{SL}} \ge 3$ at $q=4, n=5, t=1$ are prefix-compatible.
- **$t = 2$ verification (`src/verify_t2.py` $\to$ `results/verify_t2.json`):**
  - Exhaustive $q=2, n=4..8$ (43,400 pairs) and $S_4$-exhaustive $q=4, n=4..5$ (556,416 pairs): **0 violations** of necessity, $4t+1 = 9$ sufficiency, decoder ordering, or full-read soundness (0/1,328 binary + 0/3,666 quaternary pairs with $d_{\mathrm{SL}} \ge 5$; plus 0/40 sampled pairs at $q=4, n=6..8$).
  - Falsifies $d_L = 2t+3 = 7$: 2/7 colliding pairs at $q=2, n=7$ (`0000111`/`1111000` $\to$ `0011100`), 34/127 at $q=2, n=8$, and `AAACCCC`/`CCCAAAA` $\to$ `CCAAACC` at $q=4, n=7$.
  - Tightness at $d_L = 4t = 8$: attained at $q=2, n=8$ (`00001111`/`11110000` $\to$ `00111100`) and $q=4, n=8, 9, 10$.
  - Explicit $t=2$ SL window-collision witnesses at $q=4$ (both full-read safe): `ACTAAAT`/`CTCCGAC` $\to$ `ACTACGA` ($n=7, d_{\mathrm{SL}}=5$) and `GTCCCTTC`/`TGTGCTGG` $\to$ `TGTCCCTG` ($n=8, d_{\mathrm{SL}}=5$).

### 3.3 Exact certifications, three-tier separation, whitelists, and empirical audit [VERIFIED / JSON]

- **Exact & bounded three-tier table (`src/certify_exact.py` $\to$ `results/exact_optima.json`):**
  - $q=4, t=1, n=4$ unconstrained (256): $A_{\mathrm{CF}} = 1$, $\alpha(\text{ball}) = 6$, $\alpha(\text{SL}) = 6$ (all `CERTIFIED`).
  - $q=4, t=1, n=4, h \le 2$ (228): $A_{\mathrm{CF}} = 1$, $\alpha(\text{ball}) = 5$, $\alpha(\text{SL}) = 5$ (all `CERTIFIED`; optimal SL code has 1 window collision: `ATTG`/`TCTA` $\to$ `ATCT`).
  - $q=4, t=1, n=5, h \le 2$ (864): $A_{\mathrm{CF}} = 4$ (`CERTIFIED`, `CCGCC, GGAGG, AATAA, TTCTT`); $\alpha(\text{ball}) \in [13, 25]$ (`BEST-FOUND` + integer-certified LP dual UB); $\alpha(\text{SL}) \in [14, 44]$ (6 window collisions).
  - $q=4, t=1, n=5$ unconstrained (1,024): $A_{\mathrm{CF}} = 4$ (`CERTIFIED`, `AAAAA, CCCCC, GGGGG, TTTTT`); $\alpha(\text{ball}) \in [15, 29]$ (`BEST-FOUND` + LP dual UB) — **3.75×** (`+275%`) over exact $A_{\mathrm{CF}} = 4$ (completely resolving the stale Aug draft "6 / 50%" erratum!); $\alpha(\text{SL}) \in [16, 49]$ (8 window collisions).
- **Practical windowed-safe whitelists at $n = 6, 8, 10, 12$ (`src/generate_whitelists.py` $\to$ `results/whitelists_n6_n12.json`):**
  All 16 codebooks ($t=1$, GC $0.4\text{--}0.6$, $h \le 2$ and $h \le 3$) independently verified `valid: true`. Exact ball-disjoint designs outperform $d_L \ge 5$ codes by **3.67×–9.94×** over identical candidate pools:
  - $n=6$: 22 vs 6 ($h \le 2$, 3.67×), 25 vs 6 ($h \le 3$, 4.17×) [exhaustive pools]
  - $n=8$: 178 vs 24 ($h \le 2$, 7.42×), 199 vs 26 ($h \le 3$, 7.65×) [exhaustive pools]
  - $n=10$: 835 vs 84 ($h \le 2$, 9.94×), 928 vs 96 ($h \le 3$, 9.67×) [5,000-word random pools]
  - $n=12$: 2,162 vs 334 ($h \le 2$, 6.47×), 2,388 vs 392 ($h \le 3$, 6.09×) [3,500-word random pools]
- **Empirical silent-failure audit of `DNABarcodes`-style greedy $d_{\mathrm{SL}} \ge 3$ codebooks (`src/audit_deployed.py` $\to$ `results/audit_sl_n8_n12.json`):**
  Across all 8 audited codebooks ($n = 6, 8, 10, 12$; $h \le 3$, GC $0.4\text{--}0.6$; Conway lex & randomized greedy), every pair satisfies $d_{\mathrm{SL}} \ge 3$ and experiences **0 full-read collisions**, while silent fixed-window collisions affect **2.6%–58.9%** of barcodes:
  - $n=6$: 6/325 pairs (10/26 = 38.5% barcodes, Conway) and 3/190 (6/20 = 30.0%, rand)
  - $n=8$: 93/22,791 (126/214 = 58.9%, Conway) and 47/13,861 (77/167 = 46.1%, rand)
  - $n=10$: 67/73,536 (114/384 = 29.7%, Conway) and 31/73,536 (57/384 = 14.8%, rand)
  - $n=12$: 9/73,536 (18/384 = 4.7%, Conway) and 5/73,536 (10/384 = 2.6%, rand)

### 3.4 Constrained single-indel codes & LP dominance [LEAN4 + PROVED]

Over $S_q(n, h)$ (homopolymer runs $\le h$, classical non-windowed single-indel channel):
- **Lemmas 1–3 [LEAN4]** (`ConstrainedIndels.lean`): $|D_1(x)| = r(x)$, $r(x) \ge \lceil n/h \rceil$, and $D_1(S_q(n,h)) \subseteq S_q(n-1, 2h)$ tight at $a^h b a^h$.
- **Theorems 5–6 & Corollary 2 [PROVED]:** Explicit non-asymptotic sandwich $|S_q(n,h)|/(qn) \le M_q(n,h) \le |S_q(n-1, 2h)|/\lceil n/h \rceil \le (h/n)|S_q(n-1, 2h)|$.
  - **Erratum fixed (2026-11-22):** The August draft falsely claimed the upper/lower ratio was a bounded multiplicative constant in $n$ ("$\Theta(|S|/n)$ with explicit constants"). Because $\lambda_{q,2h} > \lambda_{q,h}$ strictly (e.g., $\lambda_{4,4}/\lambda_{4,2} \approx 3.988/3.791 \approx 1.052$), the ratio actually grows as $\Theta((\lambda_{q,2h}/\lambda_{q,h})^n)$ (modest at $n \le 12$, diverging asymptotically). Corollary 2 in `slcodes.tex` has been corrected.
- **Proposition 2 (LP dominance) [PROVED]:** Fractional-matching LP $\nu^*(S)$ dominates all dual-feasible sphere-packing bounds, and any unconstrained dual-feasible weighting restricts validly to $D_t(S)$.
  - **Erratum fixed (2026-11-22):** Fixed the dual-restriction proof in `slcodes.tex` (surviving dual constraints are *identical* to the unconstrained ones, not sub-sums).
- **Binary baseline (Table 1) [LIT]:** All Table 1 binary deletion-code optima reproduce known published results: $t=1$: $16\,(n=7), 30\,(n=8)$ (Sloane 2002, Applegate, OEIS `A000016`); $t=2$: $4, 5, 7, 11\,(n=6..9)$ and $16\,(n=10)$ (already proved exact by J. B. Shearer, Sept. 2003, OEIS `A057591`; Sloane `A265032`; Butenko et al. 2009; Kulkarni–Kiyavash 2013). The LP integrality gap grows at $t=2$ and clique/odd-cycle cuts move $\nu^*$ by $< 0.1\%$.

### 3.5 Literature & novelty audit findings [LIT]

1. **Clarke & Ferreira (ISIT 2004, AFRICON 2004, SAIEE 2006):** Confirmed they studied binary fixed-length decoding windows, proved $d_L \ge 5$ sufficiency at $t=1$, noted plain Levenshtein suboptimality, and introduced "Levenshtein decoding distance" (LDD). All three papers are now cited in `slcodes.tex`. Full texts remain paywalled, so exact LDD-vs-ball equivalence and whether $4t+1$ appears in full text remain explicitly tagged `TODO`.
2. **Hawkins et al. (PNAS 2018, `hawkjo/freebarcodes`):** **Major framing correction.** FREE = *Filled/Truncated Right End Edit* already models fixed-length window decoding! Hawkins et al. proved both $d_{\mathrm{SL}}$ and FREE divergence are non-metric and constructed FREE codes by packing disjoint fixed-window `DecodeSphere` balls (NOT by thresholding $d_{\mathrm{SL}} \ge 2t+1$). Archived `project_files/audit_free.py` had a false model assumption (`free_div == seqlev`) and must NOT be cited. Never claim Hawkins's published lists fail.
3. **Burst-deletion / `frame+edit` channel:** Classical burst-deletion and mixed burst+edit literature (Levenshtein 1970, Schoeny et al. 2017, Lenz & Polyanskii 2020, Song et al. 2022/2023) studies *isolated* codewords with bursts at *arbitrary interior positions*. Our `src/slcodes_lib.py` now includes unified `frame+edit-isolated` and `frame+edit-windowed` semantics (known boundary frame deletion + $s$ edits), kept cleanly out of main novelty claims in `slcodes.tex` as companion/future work.
4. **Sloane / OEIS binary tables:** All Table 1 binary optima (including $n=10, t=2 \to 16$, Shearer 2003) are known and properly attributed.

---

## 4. What is still open

1. **Clarke–Ferreira paywalled full texts (`TODO`):** Obtain ISIT 2004 / AFRICON 2004 / SAIEE 2006 full texts to check exact LDD definition vs. read-ball disjointness and whether $4t+1$ appears for general $t$.
2. **Hawkins et al. `freebarcodes` bit-for-bit check (`TODO`):** Download published `.txt` lists from `hawkjo/freebarcodes` and test against our exact $\mathcal{B}_t(w)$ definition (checking any sequential vs. simultaneous fill/truncation edge cases).
3. **Exact certification at $n = 5$ and certified separation $\alpha(\text{ball}) < \alpha(\text{SL})$:** At $n=5$, best-found SL exceeds best-found ball by $+1$ (`16` vs `15` unconstrained; `14` vs `13` for $h \le 2$), but the proved intervals `[15, 29]` vs `[16, 49]` and `[13, 25]` vs `[14, 44]` still overlap.
4. **General full-read soundness of $d_{\mathrm{SL}} \ge 2t+1$:** Verified at $q=4, n=5, t=1$ and $t=2$ small regimes ($q=2, n=4..8$; $q=4, n=4..5$); general proof for all $(q, n, t)$ remains open.
5. **Tightening constrained single-indel bounds:** Closing the $\lambda_{q,2h}/\lambda_{q,h}$ exponent gap in Corollary 2 and extending Theorem 5 to $t \ge 2$.
6. **Companion `frame+edit` study:** Benchmark isolated vs. windowed boundary-frame + edit capacities using `src/slcodes_lib.py` and compare against burst-deletion baselines.
7. **Classical $n^t$ vs $n^{2t}$ asymptotic gap:** Out of scope for this paper; cheap undone diagnostic is Lovász $\vartheta$ at $n = 9, 10, t = 2$.

---

## 5. Method lessons (reinforced)

- **Decoder-first framing:** Ask what the extraction operator observes and when observations collide, not which distance threshold looks plausible.
- **Verify before proving, and machine-check in Lean 4:** Pure Lean 4 Core formalization (`lean_proofs/*.lean`) eliminated every ambiguity in the edit-script splitting, right-invariance, metric sandwich, and $2t$-shift tightness arguments, while referee-reading Section 4 & Section 5 caught two subtle pen-and-paper errors from the August draft (`\Theta(|S|/n)` vs $\lambda_{q,2h}/\lambda_{q,h}$, and dual sub-sum wording).
- **Never extrapolate from $t = 1$:** $2t+3$ and $4t+1$ agree only at $t=1$.
- **Audit literature before claiming novelty:** Web-search verification corrected the Hawkins/FREE framing and properly attributed every Table 1 binary optimum (including Shearer's 2003 proof of $n=10, t=2 \to 16$).
- **Consume tables strictly from JSON checkpoints:** Never copy numbers from old prose (`results/*.json` is single source of truth).
- **Script hygiene:** Every script in `src/` is `if __name__ == "__main__":` guarded with zero import-time side effects.

---

## 6. Epistemic caveats

- Theorems 1–4, Proposition 1, Corollary 1, and Lemmas 1–3 are machine-checked in Lean 4.36.0 Core (`lean_proofs/*.lean`), verifying logical validity from Lean's standard axioms; independent human review of definitions (confirming our Lean definitions faithfully match the biological/coding-theory prose) remains good practice.
- Theorems 5–6, Corollary 2, and Proposition 2 are pen-and-paper proofs and have not yet been formalized in Lean 4.
- Computational claims hold only in their stated regimes and are backed by JSON checkpoints in `results/`.
