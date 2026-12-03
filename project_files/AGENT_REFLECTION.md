> _Two-part process reflection:_
> - _**Part I (below):** Original August 9, 2026 reflection preserved verbatim for provenance._
> - _**Part II (appended at bottom):** Candid November 21–30, 2026 postmortem covering Phases 1–4, the `whitelist_audit` toolkit, the complete referee-grade proof rewrite, subtle proof bugs caught and fixed, the 7-module zero-`sorry` Lean 4.36.0 suite, and handoff guidance for a new machine._

# AGENT_REFLECTION.md
## A candid record of how this research session actually unfolded

_Written by Claude (Anthropic), August 9, 2026, at the user's request. This is a
process document: what was tried, what failed, what I got wrong, and what a
human or AI collaborator picking up this project should know about how the
results were produced. It is deliberately unflattering where warranted._

---

## 1. Arc of the session

The session began with a general question — upper bounds on codebook size for
binary codes at Levenshtein distance s — and ended with a working paper draft
on a different, more specific problem that emerged along the way. The pivot
chain was:

1. **Survey** of classical bounds (Levenshtein packing, Kulkarni–Kiyavash,
   Cullina–Kiyavash, Yasunaga) → identified the open nᵗ vs n²ᵗ asymptotic gap.
2. **Computation**: exact fractional-matching LP + certified MILP optima at
   small n → found the LP family is empirically exhausted (cutting planes move
   it <0.1%) and its integrality gap grows for t=2.
3. **Domain grounding**: connected to DNA barcodes/UMIs → identified the
   fixed-window extraction channel as the operationally correct model.
4. **Verification-first theory**: exhaustively tested the load-bearing lemmas
   before proving anything → the SL soundness test unexpectedly produced the
   session's headline counterexample.
5. **Literature audits (late)**: BB clause-by-clause comparison resolved the
   counterexample as a decoder mismatch; CF novelty check reassigned one
   "theorem target" to prior work (2004) and surfaced a remaining unknown
   (their "Levenshtein decoding distance").
6. **Construction program**: a four-step falsification ladder located the
   sufficient slack for windowed safety at d_L ≥ 2t+3, rediscovering CF's
   condition from first principles.

The final artifact set: a 9-page LaTeX draft, verified/certified results with
JSON checkpoints, a claims manifest, and prioritized open problems.

## 2. What worked and should be repeated

- **Verify before proving.** Every combinatorial lemma was exhaustively
  enumerated at small parameters before a proof was written around it. This
  discipline did not merely prevent errors — it *generated* the main result:
  the counterexample fell out of a soundness check I expected to pass.
- **Falsification ladders.** When a construction failed, the specific violating
  pair was extracted and diagnosed before the next attempt. Each of the four
  rungs (Tenengolts → single-edit → d_L≥4 → d_L≥5) taught one mechanism
  (substitution blindness; shift + boundary wildcard; double boundary
  discount). The ladder is itself paper content.
- **Checkpointing to JSON.** After early timeouts destroyed work, every
  experiment was made to write machine-readable output immediately. The
  paper's tables are consumed from these files, not retyped.
- **Claims manifest.** Labeling every claim PROVED / VERIFIED(regime) /
  CERTIFIED / BEST-FOUND / CONJECTURE / TODO, with an evidence artifact,
  prevented at least two overclaims from reaching the draft.
- **Negative results kept.** The LP-ceiling finding (all sphere-packing-family
  bounds are dominated by one LP whose integrality gap grows) is a negative
  result that now correctly scopes what any future asymptotic attack must do.

## 3. What went wrong — errors I actually made

- **Wrote the paper before auditing the literature.** The draft existed before
  the BB comparison and before the CF check. Both audits changed the framing
  materially (refutation → decoder mismatch; novel theorem → citation). I was
  lucky the changes were favorable. Correct order: model audit → novelty
  audit → theorems → draft.
- **Module side-effect bug, twice.** `verify_sl.py` ran a full 8-minute
  experiment at import time; importing it from two later scripts caused two
  separate tool timeouts before I diagnosed it. Basic hygiene
  (`if __name__ == "__main__"`) was applied only in the professionalization
  pass. Cost: ~20 minutes of compute and two confusing failures.
- **Presented known values as potentially new.** My first "certified optimal"
  binary t=2 values (n≤9) almost certainly reproduce values long available via
  Sloane's challenge graphs. I corrected this when the user pushed toward
  publication, but the initial framing ("first exact…") was ahead of the
  evidence. The published-first check must precede the novelty adjective.
- **Rediscovered a 2004 theorem with 2026 compute.** The falsification ladder
  converged on exactly Clarke–Ferreira's d_L≥5 condition — cited in the very
  BB paper we had already read. A closer first reading of BB's related-work
  paragraph would have saved the ladder's conclusion (though not its
  diagnostic value).
- **A hedge that survived one revision too long.** The paper carried a
  "compare with BB before submission" hedge for a full revision cycle in which
  I could simply have fetched BB and done it. Deferred diligence accumulates.
- **Scope accretion.** The binary/asymptotic material (session 1) is only
  loosely coupled to the final paper and had to be demoted to baseline
  framing late. Earlier scope discipline would have produced a tighter draft
  sooner.

## 4. Epistemic status of my contributions — read this before trusting the draft

- The **pen-and-paper proofs** (Thm 1, Prop 6, Lemmas 1–3, Thms on constrained
  bounds, LP dominance) are short and I believe them correct, but they have
  not been reviewed by a human mathematician. Referee-grade checking is owed.
- The **verified** claims hold exactly in the enumerated regimes and are
  stated with those regimes; generalizations beyond them are conjectures and
  are labeled as such. The most load-bearing unproven claim is necessity
  (balls disjoint ⇒ SL ≥ 2t+1, tested only at q=4, t=1, n≤5).
- The **counterexample** (AACAC/ACGAA → AACGA) is checkable by hand in under a
  minute and is the most robust artifact in the project.
- The **framing vs. Hawkins et al. (PNAS 2018)** is incomplete: their FREE
  divergence and published lists were not fully audited. Nothing in the draft
  claims their codes are broken; keep it that way until the audit is done.
- I cannot rule out that Clarke–Ferreira's "Levenshtein decoding distance"
  anticipates the exact ball criterion. The paper states this openly.

## 5. Division of labor (honest accounting)

The user supplied direction, domain judgment, and every escalation decision
(publish? construct? reframe? audit?). I supplied literature retrieval,
formalization, proofs, all code, all computation, and drafting. The
counterexample was found by my verification script, but the *decision* to
target the barcode setting — where the counterexample matters — was the
user's. A reader assessing intellectual contribution should weigh that the
problem selection and the standard of honesty enforced on the claims were
human choices; the execution loop was mine.

## 6. Handoff advice for the next session (human or AI)

1. Read `CLAIMS.md` first; it is the ground truth on what is actually proven.
2. Blockers, in order: CF 2004/2006 full text (novelty of the exact
   criterion); Hawkins list audit; certify the two † entries.
3. Trust the JSON checkpoints over any prose numbers, including mine.
4. Rerun `verify.py` and `verify_sl.py` before extending theory — cheap
   insurance against environment drift.
5. Do not let the necessity conjecture become load-bearing; the paper is
   structured so nothing collapses if it is false. Preserve that structure.


---

# Part II — Phases 1–4, Assay Whitelist Toolkit, and Complete Proof & Lean 4 Overhaul (November 21–30, 2026)

_Written November 30, 2026, prior to transferring the workspace to a new computer. Like Part I, this section is a candid accounting of what was built, what subtle bugs were caught (both in the archived August draft and in intermediate November proof notes), what is machine-checked vs. pen-and-paper, and what to watch out for next._

---

## 7. Arc of the November 2026 campaigns

Starting from the August 9–10 archive snapshot, five focused passes transformed the project from a 9-page preliminary draft with open `TODO` gates into a complete, self-contained 22-theorem manuscript (`project_files/slcodes.tex`, author Farzaneh Khajouei), a production commercial barcode audit/repair CLI (`src/whitelist_cli.py`), ten reproducible JSON verification/solver checkpoints (`new_checks_2026-11-21/result_*.json`), and seven zero-`sorry` Lean 4.36.0 Core modules (`lean_proofs/`):

1. **Forensic Drift Audit (Phase 1, Nov 21):** Cross-checked every line of the August `slcodes.tex` against disk artifacts (`DRIFT_AUDIT.md`). Caught five concrete archive bugs beyond the known $2t+3$ extrapolation: the stale $n=5$ three-tier entry (`6` / `+50%` carried over from $n=4$), the exponential spectral gap $\lambda_{q,2h} > \lambda_{q,h}$ and $(q,h)=(2,1)$ degeneracy in naive run-merge packing, an inverted `>= 1.28` inequality in Table 2 at $n=10$, a sub-sum inversion in `prop:lp`, and import-time execution in three legacy scripts.
2. **Core Proofs, Literature Closure, & Exact Solvers (Phases 2–3, Nov 21–22):**
   - Proved the metric-free 3-way full-read equivalence ($\mathcal{F}_t(u)\cap\mathcal{F}_t(v)=\emptyset \iff \text{prefix-incompatibility} \iff d_{\mathrm{SL}}(u,v) \ge 2t+1$) for all $(q,t)$ and unequal lengths, the exact read-ball identity $\mathcal{B}_t(w) = \{p : d_{\mathrm{SL}}(w,p) \le t\}$ ($\mathrm{FreeDiv} = d_{\mathrm{SL}}$), universal necessity (Theorem A), tight $4t+1$ / $3t+1$ / DP-box / $O(nt^3)$ collision criteria, prefix-padding ($1 \le \alpha_{\mathrm{SL}}/\alpha_{\mathrm{ball}} \le q^t$), and $L=2t+1$ constant-suffix lifting.
   - Closed **all** external literature `TODO`s: retrieved open-access Clarke & Ferreira (2006) verbatim and proved $\mathrm{LD}_d$ is exact for pure indels at $s=1$ yet strictly conservative for $s \ge 2$; audited all 42 official published Hawkins `freebarcodes` lists (`0` collisions across $1.78 \times 10^9$ exact pairs); and audited Nguyen–Cai–Siegel (2024) D-VT cosets.
   - Built an orbit-reduced branch-and-bound solver paired with an independent zero-recoloring verifier, double-certifying nine strict optimal separations $\alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$ across $q \in \{2, 3, 4\}$ (refuting unconstrained binary coincidence at $q=2, n=12, t=2$: $7 < 8$; certifying exact DNA $q=4, n=5, t=1$ optima $4 < 16 < [17,23]$ unconstrained, $4 < 13 < 15$ at $h\le 2$, $4 < 12 < 13$ at $h\le 2$, GC $40\text{--}60\%$).
3. **Windowed Sphere-Packing Limits, General-$t$ Constrained Capacity, & Cholesky SDPs (Phase 4, Nov 22):**
   - Derived the exact closed-form $|\mathcal{B}_1(w)|$, exact windowed LP limits $1/(3(q-1))$ ($3\times$ tighter than isolated 1-edit, proving $\limsup \alpha_{\mathrm{ball}}(2,n,1)/A_1^{\mathrm{edit}}(2,n) \le 2/3 < 1$) and $1/c_t(q)$, adaptive 2-bit suffix VT codes ($2\times$ sharper, zero boundary loss in $S_2(n,h)$), the exact general-$t$ constrained $t$-deletion LP limit $t!(C^*_{q,h})^t = t!/(q-1-p_h)^t$ via distance-3 safe deletions, constrained GV/Shearer $\Omega(\ln n)$ bounds, and full-$N\times N$ Cholesky-certified Lovász $\vartheta$ / Schrijver $\vartheta'$ SDPs through $n=10$ ($\lfloor\vartheta\rfloor = \mathrm{OPT}$ for $n=6..9$, yet $\vartheta(G_2(\{0,1\}^{10})) \ge 17.112 > 16$).
4. **Commercial Assay Whitelist Toolkit (`src/whitelist_audit/`):** Built a pure-stdlib CLI (`src/whitelist_cli.py`) auditing 22 public single-cell/spatial barcode presets (10x v2/v3/v4, BD Rhapsody, SPLiT-seq, inDrop, Quartz-Seq2, PIP-seq) across all four channel tiers simultaneously and synthesizing verified minimal-churn drop-in replacements.
5. **Referee-Grade Proof Overhaul & Lean 4 Expansion (Nov 29–30):** Replaced every `[Proof sketch]`, outsourced reference, and missing proof in `slcodes.tex` with 30 complete self-contained proofs, upgraded empirical claims to universal proofs, caught and repaired two genuine proof bugs in intermediate Phase 4 notes, and expanded `lean_proofs/` from 5 to 7 compiled zero-`sorry` modules (4,743 lines, 190 `theorem`/`lemma` declarations).

---

## 8. Errors caught during adversarial proof refereeing (lessons for future work)

Even with strong computational hygiene in Phases 2–4, doing a line-by-line referee rewrite of every proof in November 29–30 uncovered **two genuine mathematical bugs** in the Phase 4 companion notes that small-$t$ end-to-end suffix tests (`t = 1..3`) had not exposed:

1. **Alignment column-offset sign inversion & failure of fixed-$M$ equal-length periodic suffixes (Theorem 15 / Theorem W.5):**
   - *What went wrong:* Earlier `THEORY_WINDOWED_BOUNDS.md` §5 swapped the column-offset sign of deletions from $u$ ($\Delta\phi = -1$) and insertions into $v$ ($\Delta\phi = +1$), writing block-balance inequalities ($e_{2r} \ge \frac{3}{2}\Delta_{2r-1} - \Delta_{2r}$ for $q=3, h=1$; $3e_{2r} \ge 4x - 3y$ for $q=2, h=2$) that fail on 4–6 symbol blocks (`212121` vs. `1210`; `001001` vs. `0011`). Worse, testing larger $t$ revealed that *any* fixed-$M$ equal-length periodic suffix $(A\cdot B)^M\cdot A \in S_2(\cdot, 2)$ fails self-shift `(C2)` at $m = 3\cdot 4^{M-1}, g = 3$ (e.g., $M=2, t=12 \implies d_L(s[:L-3], s[12:]) = 11 < 12$), because small-$t$ brute-force checks ($t \le 3 < 12$) stopped below the first refutation threshold!
   - *How it was fixed:* First proved right-shift `(C1)` holds automatically by length difference whenever $p \ge q'$. For $q=3, h=1$, replaced the $18(t+1)$ construction with a $3\times$-shorter 3-block suffix $s = (01)^t(21)^t(01)^t \in S_3(6t, 1)$ ($L=6t$) proved via disjoint symbol counts. For $q=2, h \ge 2$, replaced equal-length periodic blocks with an explicit **dyadic halving-block suffix** $\bigl(\prod_{r=0}^{S-1}(A_{\ell_r} B_{\ell_r})^4\bigr)\cdot A_1 \cdot B_{t+1} \in S_2(L(t), 2)$ ($L(t) \le 67t + O(\log t) = O(t)$) satisfying the true verified block inequality $3e_r \ge 2\Delta_{r-1} - \Delta_r - 1 \iff 4e_r + E_{r-1} \ge 2U_{r-1} - U_r \ge U_r$ ($U_r := \Delta_r + E_r - 1$; `4,008` direct `lev_dist` block checks, `0` violations).
   - *Lesson:* **Test intermediate proof lemmas directly on ground-truth `lev_dist`**, not only the top-level theorem at $t \le 3$! An erroneous intermediate lemma can hide behind slack in the top-level construction until $t = 12$.
2. **Asymmetric interval centering in local-sparsity Shearer bounds (Theorems 14 & 20 / Lemma H.2):**
   - *What went wrong:* Centering the forbidden-repeat interval $J_p^{(v)}$ around $\tau_p(v)$ with half-width $L'$ worked when $p$ came from an edit in $v$, but when $p \in P(\sigma_w)$ came from an edit in $w$, the coordinate shift $\tau^* = \delta_w(p) - \delta_v(p) - s \in [-3r, 3r]$ could drift up to $3r$ away from $\tau_p(v)$, leaving fewer than $L'$ unedited symbols on one side.
   - *How it was fixed:* Widened $J_p^{(v)}$ symmetrically to half-width $L' + 3r$ ($M := L' + 5r$, or $L' + 10t$ at $r = 2t$), guaranteeing $\ge L'$ unedited coordinates on both sides of $\tau^*$ for $P(\sigma_v) \cup P(\sigma_w)$ at only a constant-factor change in $|B(x)| = O_{q,r,L'}(n^r)$.
3. **Minor boundary-case hygiene caught by Lean 4 formalization:**
   - Formalizing Theorem 1 in Lean immediately surfaced that $C \ne \emptyset$ is required if one states $(\exists u \in C)\,[p \in \mathcal{B}_t(u)]$ when `BB` returns $\bot$ (since on $C = \emptyset$ every decoder trivially succeeds on $w \in C$). Similarly, Lean caught the $|S_q(0,h)| := 1$ convention at $k = t$ in Theorem 10 and forced explicit $|x_u|, |x_v| > n$ verification on the unsound branch of Lemma 1.

---

## 9. Updated epistemic ledger (what to trust, and why)

| Layer | Coverage | Trust Level |
|---|---|---|
| **Lean 4.36.0 Core (`lean_proofs/*.lean`, 7 files, 4,743 lines, 190 `theorem`/`lemma`s)** | Thms 1, 2, 3, 4, 5, 6, 7 (sufficiency + ternary tightness), 8, 9(2), 10, 11 / 15(1) ($L=2t+1$ disjoint-alphabet suffix lift), 17 ($r_{\mathrm{safe}} \ge \lceil n/(h+2)\rceil$), Cor 1, Lemmas 1, 2–4 | **Machine-verified (`zero sorry`, standard Lean axioms only)** — highest certainty; re-checkable in minutes with `lean` |
| **JSON Checkpoints + Double-Certifiers (`new_checks_2026-11-21/result_*.json`, `check_workspace_consistency.py`)** | All finite-regime claims, all 9 strict optimal separations $\alpha_{\mathrm{ball}} < \alpha_{\mathrm{SL}}$, Table 2 LPs + $\mathrm{OPT}(10,2)=16$ + full-$N\times N$ Cholesky SDPs, Hawkins 42-list audit, 52 greedy plate audits, 7 commercial assay audits, 184 LaTeX-table parity checks | **Independently double-certified / exhaustively verified on disk** (`ALL_OK = True`) |
| **Pen-and-paper analytic/asymptotic proofs (`slcodes.tex` Thms 7 binary tightness, 9(1), 12–16, 18–21, Props 1–4, Lem 5–6)** | Closed-form $|\mathcal{B}_1(w)|$, windowed LP limits $1/(3(q-1))$ & $1/c_t(q)$, dyadic $q=2,h\ge 2$ & $L=6t$ $q=3,h=1$ suffix lifts, adaptive 2-bit VT codes, Parry/Cramér tilting for $C^*_{q,h}$ and $t!(C^*_{q,h})^t$, local-sparsity Shearer bounds | **Complete self-contained proofs + finite-regime script checks**, **NOT yet reviewed by a human mathematician referee** |

---

## 10. Handoff checklist for the new computer

1. **Run the 5-second master sanity check first:**
   `python3 new_checks_2026-11-21/check_workspace_consistency.py` (requires only Python 3.12 stdlib; confirms `ALL_OK = True` across all 205 JSON-to-table checks, 54 LaTeX labels, 37 bibitems, 38 `CLAIMS.md` rows, and 18 Python modules) and `python3 src/test_whitelist_audit.py`.
2. **Rebuild `project_files/slcodes.pdf`:**
   On the previous Windows machine, `slcodes.pdf` was locked by an open PDF viewer during the final author-name update (`Farzaneh Khajouei` is saved in `slcodes.tex` line 21). On the new machine, delete any leftover `project_files/slcodes_new.*` files, run `pdflatex -interaction=nonstopmode slcodes.tex` **twice** inside `project_files/`, and verify zero `undefined`/`multiply`/`!` lines in `slcodes.log`.
3. **Optional Lean 4 check:**
   Install `elan` (`leanprover/lean4:v4.36.0` is pinned in `lean_proofs/lean-toolchain`) and run `lean` on each of the 7 `.lean` files in `lean_proofs/` (no Mathlib download required).
4. **Initialize Git before further edits:**
   Run `git init && git add . && git commit -m "Initial snapshot (Nov 30, 2026)"` using the root `.gitignore` so future edits and multi-agent branches have clean rollback points.
5. **Remaining mathematical frontiers (genuinely open, non-blocking for submission):**
   - Closing `[27, 43]` for unconstrained $\alpha_{\mathrm{SL}}(2,10,1)$ and tightening `[44, 62]` / `[37, 54]` for $\alpha_{\mathrm{ball}}(4,6,1)$ (both $\alpha_{\mathrm{SL}}(4,5,1) = 17$ and unconstrained binary $t=1$ separation $\alpha_{\mathrm{ball}}(2,10,1) = 26 < 27 \le \alpha_{\mathrm{SL}}(2,10,1)$ were certified in the Dec 1–3 swarm & referee campaigns).
   - Determining exact minimal constrained suffix length $L^*(2, 2, t)$ (currently proved $O(t)$ with $L(t) \le 67t + O(\log t)$; $L^*=7$ at $t=2$).
   - Classical open $1/q$ vs. $1/(q-1)$ constant gap for $q \ge 3$ single-indel codes (small-$n$ optima $A_3(2..5)=3,5,11,24$, $A_4(2..4)=4,8,24$, sum-class barrier, and chromatic separation $12 \le \chi(G_3(5)) \le 15$ now integrated in `slcodes.tex` Remark~\ref{rem:qary-gap}).
