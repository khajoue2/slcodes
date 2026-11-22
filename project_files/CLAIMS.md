# Claim Manifest

_Last updated: 2026-11-22 (synced with `project_files/slcodes.tex`, `lean_proofs/*.lean`, `src/*.py`, and `results/*.json`)._

Every claim in the paper, its epistemic status, its exact scope/regime, and its backing evidence artifact.

**Status tags:**
- `FORMALLY VERIFIED (Lean 4)` — machine-checked in pure Lean 4.36.0 Core (zero `sorry`, zero `admit`, zero custom axioms, zero Mathlib/external dependencies; standard Lean axioms only) AND proved in `slcodes.tex`
- `PROVED` — complete pen-and-paper proof in `slcodes.tex` (not yet machine-checked in Lean 4; awaits human referee review)
- `VERIFIED(<regime>)` — exhaustively or systematically checked by script on stated parameters, with JSON checkpoint
- `CERTIFIED` — exact optimum proved with zero gap by branch-and-bound / MILP, verified against JSON checkpoint
- `BEST-FOUND` — independently verified valid code (lower bound) plus proved upper bound (solver hit time limit)
- `HEURISTIC (verified valid)` — valid code found by randomized greedy + local search, independently verified pairwise disjoint
- `REPRODUCED / CERTIFIED` — baseline reproducing known published optima (cited)
- `OPEN` / `CONJECTURE` — unproved general claim; non-load-bearing
- `TODO` — pending external full-text check or empirical audit

---

## Core Theoretical Claims (`project_files/slcodes.tex`)

| Paper Ref | Claim | Status | Regime | Evidence Artifact |
|---|---|---|---|---|
| **Thm. 1** (`thm:ball`) | Zero-error fixed-window decodability $\iff$ pairwise disjoint read balls $\mathcal{B}_t(w)$ (metric-free; cf. Hawkins et al. 2018 `DecodeSphere` packing) | `FORMALLY VERIFIED (Lean 4)` | All $q, n, t$ | `lean_proofs/WindowedChannel.lean` (`SlCodes.thm_exact_decodability`); `slcodes.tex` §2 |
| **Thm. 2** (`thm:counterexample`) | $d_{\mathrm{SL}} \ge 2t+1$ is **insufficient** for fixed-window decoding (`AACAC`, `ACGAA` have $d_{\mathrm{SL}}=3$ and share window `AACGA`; 7,716 violating pairs at $q=4, n=5, t=1$) | `FORMALLY VERIFIED (Lean 4)` + `VERIFIED(q=4,n=5,t=1)` | Witness at $q=4,n=5,t=1$; pair count exhaustive at $q=4,n=5,t=1$ | `lean_proofs/CounterexampleAndTightness.lean` (`SlCodes.thm_sl_insufficient`, `SlCodes.cor_sl_not_window_decodable`); `project_files/verify_sl.py`; `results/exact_optima.json` (`356,238 - 348,522 = 7,716`) |
| **Thm. 3 / Thm. A** (`thm:necessity`) | **Necessity (strictly one-way $\Rightarrow$):** $\mathcal{B}_t(u) \cap \mathcal{B}_t(v) = \emptyset \implies d_{\mathrm{SL}}(u,v) \ge 2t+1$ (resolves former Conjecture 1 via edit-script splitting + right-invariance; never `iff`) | `FORMALLY VERIFIED (Lean 4)` | All $q \ge 1, n \ge 1, t \ge 1$ | `lean_proofs/Necessity.lean` (`SlCodes.lev_split`, `SlCodes.thm_fullread_necessity`, `SlCodes.thm_necessity`, `SlCodes.cor_window_decodable_imp_seqlev`); `slcodes.tex` §3 |
| **Prop. 1** (`prop:fullread`) | Full-read ambiguity $\iff$ prefix-compatible $t$-edit corruptions $x_u, x_v$ | `FORMALLY VERIFIED (Lean 4)` | All $q, n, t$ | `lean_proofs/WindowedChannel.lean` (`SlCodes.prop_fullread_decodability`); `slcodes.tex` §3.1 |
| **Cor. 1** (`cor:decoder_ordering`) | **Decoder ordering:** fixed-window decodability strictly $\implies$ full-read decodability $\implies d_{\mathrm{SL}} \ge 2t+1$ | `FORMALLY VERIFIED (Lean 4)` | All $q \ge 1, n \ge 1, t \ge 1$ (strictness witnessed at $q=4,n=5,t=1$) | `lean_proofs/WindowedChannel.lean` (`SlCodes.cor_window_implies_fullread`); `lean_proofs/Necessity.lean` (`SlCodes.thm_fullread_necessity`); `lean_proofs/CounterexampleAndTightness.lean`; `slcodes.tex` §3.1 |
| **Thm. 4(a) / Thm. B** (`thm:4t1`) | **Metric sandwich & sufficiency:** $p \in \mathcal{B}_t(w) \implies d_L(w,p) \le 2t$, hence $d_L(u,v) \ge 4t+1 \implies \mathcal{B}_t(u) \cap \mathcal{B}_t(v) = \emptyset$ (recovers Clarke–Ferreira $d_L \ge 5$ at $t=1$; replaces erroneous $2t+3$ for $t \ge 2$) | `FORMALLY VERIFIED (Lean 4)` | All $q \ge 1, n \ge 1, t \ge 1$ | `lean_proofs/WindowedChannel.lean` (`SlCodes.thm_4t1_sufficient`); `lean_proofs/EditDistance.lean` (`SlCodes.lev_le_iff_editsWithin`, `SlCodes.lev_is_editMetric`, `SlCodes.thm_4t1_sufficient_concrete`); `slcodes.tex` §3.2 |
| **Thm. 4(b) / Thm. B tightness** (`thm:4t1`) | **Universal tightness at $d_L = 4t$:** $u = a^{n-2t} b^{2t}$, $v = a^{n-4t} b^{2t} a^{2t}$, $p = a^{n-4t} b^t a^{2t} b^t$ satisfy $d_L(u,v) = 4t$ and $p \in \mathcal{B}_t(u) \cap \mathcal{B}_t(v)$ | `FORMALLY VERIFIED (Lean 4)` | All $q \ge 2$ ($a \ne b$), $t \ge 1$, $n \ge 4t$ | `lean_proofs/CounterexampleAndTightness.lean` (`SlCodes.thm_4t_tight_universal`, `tight_dna_t1`..`tight_dna_t3`); `slcodes.tex` §3.2 |
| **Lem. 1–3** (`lem:ballsize`–`lem:merge`) | Single-deletion ball size $|D_1(x)| = r(x)$; $r(x) \ge \lceil n/h \rceil$ on $S_q(n,h)$; deletion run-merge $D_1(S_q(n,h)) \subseteq S_q(n-1, 2h)$, tight at $a^h b a^h$ | `FORMALLY VERIFIED (Lean 4)` | All $q, n, h$ (tightness for $q \ge 2, n \ge 2h+1$) | `lean_proofs/ConstrainedIndels.lean` (`SlCodes.lem_del1_ball_size`, `SlCodes.lem_runs_mul_ge_length`, `SlCodes.lem_runs_ge_ceil`, `SlCodes.lem_run_merge`, `SlCodes.lem_run_merge_tight`); `slcodes.tex` §4 |
| **Thm. 5, Thm. 6, Cor. 2** (`thm:packing`, `thm:tenengolts`, `cor:theta`) | Constrained single-indel sandwich: $|S_q(n,h)|/(qn) \le M_q(n,h) \le |S_q(n-1, 2h)|/\lceil n/h \rceil \le (h/n)|S_q(n-1, 2h)|$ (note: upper/lower ratio grows as $\Theta((\lambda_{q,2h}/\lambda_{q,h})^n)$) | `PROVED` | All $q, n, h$, $t = 1$ | `slcodes.tex` §4 |
| **Prop. 2** (`prop:lp`) | Fractional-matching LP $\nu^*(S)$ dominates all dual-feasible sphere-packing bounds (Levenshtein, Kulkarni–Kiyavash, Fazeli–Vardy–Yaakobi), and unconstrained dual-feasible weights restrict validly to $D_t(S)$ | `PROVED` | All $q, n, t$, any $S \subseteq \Sigma_q^n$ | `slcodes.tex` §5 (dual-restriction proof corrected from Aug 2026 draft) |

---

## Computational Certifications, Empirical Audits, and Verification Regimes

| Paper Ref | Claim | Status | Regime | Evidence Artifact |
|---|---|---|---|---|
| **§3.1** | Full-read soundness of $d_{\mathrm{SL}} \ge 2t+1$ (zero prefix-compatible pairs) | `VERIFIED(q=4,n=5,t=1; q=2,n=4..8,t=2; q=4,n=4..5,t=2)` | 0/356,238 ($q=4,n=5,t=1$); 0/1,328 ($q=2,n=4..8,t=2$); 0/3,666 ($q=4,n=4..5,t=2$); 0/40 sampled ($q=4,n=6..8,t=2$); 0 across 8 audited $n=6..12$ sets | `project_files/verify_fullread.py`; `src/verify_t2.py` $\to$ `results/verify_t2.json`; `results/audit_sl_n8_n12.json` |
| **§3.2** | $t=2$ exhaustive checks (0 violations of necessity, $4t+1$ sufficiency, decoder ordering), falsification of $d_L \ge 2t+3 = 7$ (2/7 at $q=2,n=7$; 34/127 at $q=2,n=8$; `AAACCCC`/`CCCAAAA` at $q=4,n=7$), $d_L=8$ tightness, and $q=4$ SL window-collision witnesses (`ACTAAAT`/`CTCCGAC` at $n=7$, `GTCCCTTC`/`TGTGCTGG` at $n=8$) | `VERIFIED(t=2)` | Exhaustive $q=2,n=4..8$ (43,400 pairs) & $S_4$-exhaustive $q=4,n=4..5$ (556,416 pairs) + targeted $q=4,n=6..10$ | `src/verify_t2.py` $\to$ `results/verify_t2.json` |
| **Table 1** (`tab:binary`) | Binary $t$-deletion baseline: $t=1$: $16\,(n=7), 30\,(n=8)$; $t=2$: $4,5,7,11\,(n=6..9)$, $16^\dagger\,[19]\,(n=10)$ vs. exact $\nu^*$ | `REPRODUCED / CERTIFIED` | Classical binary non-windowed ($t=1, n=7..8$; $t=2, n=6..10$) | Archived HiGHS MILP/LP runs; reproduces Sloane (2002), Butenko et al. (2009), OEIS `A000016` (Applegate), OEIS `A057591` (Shearer 2003 exact 16 at $n=10$), Kulkarni–Kiyavash (2013) |
| **Table 2** (`tab:quaternary`) | Quaternary windowed exact optima at $n=4, t=1$: unconstrained $A_{\mathrm{CF}}=1, \alpha(\text{ball})=6, \alpha(\text{SL})=6$; $h\le 2$: $A_{\mathrm{CF}}=1, \alpha(\text{ball})=5, \alpha(\text{SL})=5$ (optimal SL code has 1 collision: `ATTG`/`TCTA` $\to$ `ATCT`) | `CERTIFIED` | $q=4, t=1, n=4$ (unconstrained & $h \le 2$) | `src/certify_exact.py` $\to$ `results/exact_optima.json` |
| **Table 2** (`tab:quaternary`) | Quaternary $A_{\mathrm{CF}}$ ($d_L \ge 5$) exact optimum at $n=5, t=1$: $A_{\mathrm{CF}} = 4$ (both unconstrained and $h \le 2$) | `CERTIFIED` | $q=4, t=1, n=5$ (unconstrained & $h \le 2$) | `src/certify_exact.py` $\to$ `results/exact_optima.json` |
| **Table 2 & §3.2** | Quaternary $n=5, t=1$ read-ball & SL bounds: $h\le 2$: $\alpha(\text{ball}) \in [13, 25]$, $\alpha(\text{SL}) \in [14, 44]$ (6 collisions); unconstrained: $\alpha(\text{ball}) \in [15, 29]$ ($3.75\times$ exact $A_{\mathrm{CF}}=4$), $\alpha(\text{SL}) \in [16, 49]$ (8 collisions) | `BEST-FOUND` (+ integer-certified LP dual UB) | $q=4, t=1, n=5$ (unconstrained & $h \le 2$) | `src/certify_exact.py` $\to$ `results/exact_optima.json` (supersedes stale Aug 2026 "6 / 50%" erratum) |
| **Table 3** (`tab:whitelists`) | Practical windowed-safe DNA whitelists at $n=6,8,10,12$ ($t=1$, GC $0.4\text{--}0.6$, $h\le 2, 3$): ball-disjoint sizes 22–2,388 vs. $d_L \ge 5$ sizes 6–392 ($3.67\times\text{--}9.94\times$) | `HEURISTIC (verified valid)` | $q=4, t=1, n \in \{6,8,10,12\}$, $h \in \{2,3\}$, GC $0.4\text{--}0.6$ | `src/generate_whitelists.py` $\to$ `results/whitelists_n6_n12.json` (all 16 sets `valid: true`) |
| **Table 4** (`tab:audit`) | Empirical silent-failure audit of `DNABarcodes`-style greedy $d_{\mathrm{SL}} \ge 3$ sets at $n=6,8,10,12$ ($h\le 3$, GC $0.4\text{--}0.6$): **0** full-read collisions across all 8 codebooks vs. **3–93** silent window-colliding pairs (**2.6%–58.9%** of barcodes affected) | `VERIFIED(audit)` | $q=4, t=1, n \in \{6,8,10,12\}$ (Conway lex & randomized greedy) | `src/audit_deployed.py` $\to$ `results/audit_sl_n8_n12.json` |

---

## Open Problems & Pending Literature / Empirical Gates

| Item | Claim / Question | Status | Blocker / Next Action |
|---|---|---|---|
| **Open 1** | Does $d_{\mathrm{SL}} \ge 2t+1 \implies$ prefix-incompatibility (full-read soundness) hold for all $q, n, t$? | `OPEN` | Verified at $t=1, n=5$ and $t=2$ small regimes; general proof open. |
| **Open 2** | Certified separation $\alpha(\text{ball}) < \alpha(\text{SL})$ at some finite $(q, n, t)$? | `OPEN` | Coincide at $n=4$ ($6=6$, $5=5$); at $n=5$ best-found SL beats best-found ball by $+1$ ($16$ vs $15$, $14$ vs $13$), but intervals `[15,29]` vs `[16,49]` and `[13,25]` vs `[14,44]` overlap. |
| **Gate 1 (CF)** | Exact definition of Clarke–Ferreira's "Levenshtein decoding distance" (LDD) vs. exact read-ball disjointness, and whether $4t+1$ appears in full text | `TODO` | Full texts of Clarke–Ferreira (ISIT 2004, AFRICON 2004, SAIEE 2006) are paywalled. All three papers cited and accurately hedged in `slcodes.tex`. |
| **Gate 2 (FREE)** | Bit-for-bit check of Hawkins et al. (PNAS 2018) public `hawkjo/freebarcodes` `.txt` lists against our exact $\mathcal{B}_t(w)$ definition | `TODO` | Hawkins et al. already model fixed-window right-end filled/truncated decoding via `DecodeSphere` packing (NOT $d_{\mathrm{SL}} \ge 2t+1$). Archived `project_files/audit_free.py` had a false model assumption and is NOT cited. Never claim their lists fail. |

---

## Errata Corrected Since the August 9–10, 2026 Draft

1. **Removed erroneous $d_L \ge 2t+3$ general threshold:** Replaced everywhere with Theorem 4 (Theorem B: $d_L \ge 4t+1$ sufficient and tight at $4t$, formally verified in Lean 4; $2t+3$ fails at every $t \ge 2$).
2. **Removed stale $n=5$ "`6, certified` / `50%`" bug:** Replaced with verified `results/exact_optima.json` values ($A_{\mathrm{CF}} = 4$ certified; $\alpha(\text{ball}) \in [15, 29]$ unconstrained [$3.75\times$], $[13, 25]$ for $h \le 2$).
3. **Corrected Corollary 2 (`cor:theta`) asymptotic claim:** Removed the false claim that $|S_q(n-1, 2h)| / |S_q(n, h)|$ is a bounded multiplicative constant in $n$ (it grows as $\Theta((\lambda_{q,2h}/\lambda_{q,h})^n)$ since $\lambda_{q,2h} > \lambda_{q,h}$); restated honestly as a non-asymptotic sandwich.
4. **Corrected Proposition 2 (`prop:lp`) dual-restriction proof wording:** Fixed the erroneous "sub-sum" phrasing to note that each surviving dual constraint ($x \in S$) is identical to its unconstrained counterpart.
5. **Corrected Hawkins et al. (2018) framing and Table 1 attributions:** Credited Hawkins et al. for fixed-window `DecodeSphere` packing and non-metricity of both $d_{\mathrm{SL}}$ and FREE divergence; attributed all Table 1 binary deletion-code optima to Sloane (2002), Applegate, Shearer (2003), Butenko et al. (2009), and OEIS `A000016`/`A057591`.
