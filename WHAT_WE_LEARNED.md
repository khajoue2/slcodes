# What we have learned — Error Correction / slcodes project

_Compiled 2026-11-21. Sources: the 11 project files (state as of 2026-08-09/10)
and the project's saved session notes (last updated 2026-10-03). Read
`README.md` first for what this archive does and does not contain._

Status tags used below:

- **[FILES]** — supported by a file in `project_files/`; you can check it there.
- **[NOTES]** — recorded in the saved session notes from later chats, but the
  proof, script, or manuscript text is NOT in this archive. Treat as a pointer
  to work that must be re-located or re-derived, not as an established result.

---

## 1. The project in one paragraph

DNA barcodes are decoded in production pipelines by hard-cutting a fixed
n-base window from the start of the read. An indel inside the barcode shifts
the boundary and pulls uncontrolled context bases into the window, so the real
channel is a *windowed* edit channel, not the classical Levenshtein channel on
isolated strings. The project characterizes exactly when a barcode set is
decodable on that channel, shows that the widely used sequence-Levenshtein
(SL) design rule does not guarantee it, locates the distance thresholds that
do, and computes certified optimal code sizes at small parameters.

## 2. Timeline

| When | What happened | Source |
|---|---|---|
| Aug 9, session 1 | Survey of classical bounds for binary Levenshtein codes; LP + MILP computation; LP family found empirically exhausted | FILES |
| Aug 9, session 2 | Pivot to DNA barcodes and the fixed-window channel; verification-first lemma checks; SL counterexample found; first draft; Buschmann–Bystrykh (BB) comparison resolved as decoder mismatch | FILES |
| Aug 9, session 3 | Construction program: four-rung falsification ladder ending at d_L ≥ 5; partial Hawkins/FREE audit | FILES |
| Aug 9, session 4 | Clarke–Ferreira (CF) novelty check: d_L ≥ 5 sufficiency is theirs (2004); abstract rewritten around three-tier separation | FILES |
| Aug 9, session 5 | AGENT_REFLECTION.md and THEORETICAL_PROBLEMS.md written | FILES |
| Between Aug 10 and Oct 3 | Necessity proved for all parameters (Theorem A); 4t+1 sufficiency with tightness (Theorem B); 2t+3 claim corrected; decoder-ordering corollary; manuscript renumbered; `framecodes` package v0.1.0 built | NOTES |

## 3. Results

### 3.1 Windowed channel — foundations [FILES]

- **Exact decodability (Thm 1, proved).** A set C ⊆ Σ^n has a zero-error
  window decoder iff the read balls B_t(w), w ∈ C, are pairwise disjoint. No
  metric axioms are used, so the non-metricity of d_SL (Hawkins et al. 2018)
  does not matter.
- **SL rule is insufficient (Thm 2, proved by witness).** AACAC and ACGAA have
  d_SL = 3, yet one insertion into each gives the identical 5-base window
  AACGA. 7,716 unordered pairs at q=4, n=5 have d_SL ≥ 3 and intersecting
  balls. The witness was re-checked with `slcode.py` while building this
  archive (d_SL = 3; AACGA lies in both balls).
- **Full-read criterion (Prop 2, proved).** For a decoder that sees the entire
  read (the BB decoder), u ≠ v are ambiguous iff some corruptions x_u, x_v
  within t edits are prefix-compatible.
- **BB is not refuted — it is a decoder mismatch.** At q=4, n=5, t=1, zero of
  356,238 pairs with d_SL ≥ 3 are prefix-compatible. BB's rule is sound for
  BB's full-read decoder in the tested regime; the guarantee is lost when the
  same codes are consumed by fixed-window extractors. BB's metric-based
  *proof* still does not stand as written.

### 3.2 Distance thresholds

- **Necessity, verified regime [FILES].** At q=4, t=1, n ≤ 5: disjoint balls
  ⇒ d_SL ≥ 3. Stated as Conjecture 1 for general parameters in the Aug draft.
- **Theorem A — necessity, all parameters [NOTES].** Disjoint read balls ⇒
  d_SL ≥ 2t+1 for all q, n, t, resolving Conjecture 1. Recorded key tool:
  *right-invariance* — re-attach the discarded suffix rather than truncate, so
  constructed strings stay within edit distance t of the target.
  - ⚠ The saved note words this as "disjoint **iff** d_SL ≥ 2t+1". That cannot
    be the intended statement: the AACAC/ACGAA witness has d_SL = 3 with
    intersecting balls, so the converse is false at t=1. The consistent
    reading, matching the "Necessity" label, is the one-directional
    implication above. Check the actual theorem text when the newer
    manuscript is recovered.
- **d_L ≥ 5 sufficient at t=1 [FILES].** Verified q=4, n ≤ 7 on greedy codes
  (`route2d.py`). Not novel: Clarke–Ferreira 2004.
- **Theorem B — d_L ≥ 4t+1 sufficient, all parameters, tight [NOTES].**
  Recorded proof idea is a *metric sandwich*: a windowed read ball sits
  between the plain-Levenshtein balls of radius t and 2t, so two codewords
  sharing a window are within d_L ≤ 4t. Tightness at d_L = 4t is recorded as
  certified by explicit 2t-shift witnesses for all tested t.
- **Correction [NOTES].** The general pattern "d_L ≥ 2t+3" that appears in the
  August draft (abstract, §3.2, CLAIMS.md, THEORETICAL_PROBLEMS.md P2) is
  wrong for t ≥ 2. It holds only at t=1, where 2t+3 = 4t+1 = 5. **The
  `slcodes.tex`/`.pdf` in this archive still carry the uncorrected claim.**
- **Decoder ordering [NOTES].** Window decodability strictly implies full-read
  decodability.
- **Three-tier picture at q=4, n=5, t=1 [FILES].** d_SL ≥ 3 (unsound for
  windows) / exact ball optimum (6, certified) / d_L ≥ 5 (sound, greedy
  size 4).

### 3.3 Constrained single-indel codes (classical, non-windowed) [FILES]

Over S_q(n,h), strings with homopolymer runs ≤ h:

- Lemmas: |D_1(x)| = number of runs; runs ≥ ⌈n/h⌉; one deletion maps S(n,h)
  into S(n−1,2h), tight at a^h b a^h.
- Packing upper bound: |C| ≤ |S_q(n−1,2h)| / ⌈n/h⌉.
- Tenengolts pigeonhole lower bound: |C| ≥ |S_q(n,h)| / (qn).
- Hence max code size is Θ(|S|/n) with explicit constants. Constant-factor
  gap and t ≥ 2 are open.

### 3.4 LP ceiling [FILES]

- The exact fractional-matching LP dominates every sphere-packing-family
  bound (Levenshtein, Kulkarni–Kiyavash, generalized sphere packing), also
  under constraints.
- Binary t=2: integrality gap grows (1.14, 1.18, 1.17, ≥1.28 at n=7..10);
  clique and odd-cycle cuts move the LP by under 0.1%. Scoping conclusion:
  the open n^t vs n^{2t} gap cannot be closed by any ball-weighting argument.

### 3.5 Certified numbers [FILES]

- Binary: t=1 max code 16 (n=7), 30 (n=8); t=2 max code 4, 5, 7, 11 at
  n=6..9; n=10 in [16, 19] (not certified). These binary values very likely
  reproduce known ones — do not call them new.
- Quaternary windowed, t=1: n=4 unconstrained α(ball) = α(SL) = 6; n=4, h≤2:
  5 = 5; n=5, h≤2: 13 for both, **best-found at time limit, not certified**.

### 3.6 framecodes package [NOTES]

v0.1.0, Python 3.12 standard library only. Formalizes a channel with s edits
plus deletion of one contiguous frame at the codeword boundary, under two
semantics (isolated, windowed). Modules: model, distance, balls, filters,
construct, validate, exact, io_utils, cli. Recorded lesson: the two modes give
substantially different codebook sizes, so the mode must be surfaced
prominently to users. **The package is not in this archive.**

### 3.7 Inconsistency found while compiling this archive (2026-11-21)

The August draft's three-tier table and abstract say the exact ball optimum at
q=4, n=5, t=1 is **6 (certified)**, "exceeding greedy Clarke–Ferreira codes by
50%". That cannot be right:

- The draft's own Table 2 reports a 13-word ball-independent code at n=5 with
  h ≤ 2, and a constrained code is also an unconstrained code.
- A fresh randomized-greedy run (`new_checks_2026-11-21/check_n5_ball_code.py`,
  result in the JSON beside it) finds 13 pairwise ball-disjoint words at n=5
  unconstrained, re-verified pair by pair.

So α(ball) ≥ 13 at n=5. The "6" matches the certified n=4 unconstrained value
and was probably carried into the n=5 row. CLAIMS.md has no entry backing a
certified n=5 unconstrained optimum. The three-tier row, the abstract's "50%",
PROGRESS.md ("ball-opt 6") and THEORETICAL_PROBLEMS.md P3 ("α_ball = 6") all
need correcting; the true gap over d_L ≥ 5 (size 4) is at least 13 vs 4. The
SL row's "6" in the same table is suspect for the same reason. It is possible
later sessions already fixed this; the files in hand do not show it.

## 4. What is still open

Ordered queue as last recorded (Oct 3):

1. Get the Clarke–Ferreira 2004/2006 full text. This is the novelty gate: if
   their "Levenshtein decoding distance" is already the exact ball criterion,
   Theorem 1 is a rediscovery and the framing must change.
2. DNABarcodes audit at deployed parameters (n = 8–12, d_SL = 3 and 5): count
   pairs that are silently undecodable under window semantics. This is the
   applied impact number.
3. Certify the † table entries (binary n=10 t=2; quaternary n=5 h≤2).
4. n=6 MILP with the new pruning bounds.
5. Audit the frame+edit criterion against the burst-deletion literature
   (Levenshtein bursts, Schoeny et al.) before claiming anything.
6. Decide whether the windowed-frame channel is a companion section/paper.

Also open:

- Is α(ball) = α(SL) always, or is there a certified separation at some n?
- Does d_SL ≥ 2t+1 imply prefix-incompatibility (full-read soundness) for all
  parameters? Only verified at q=4, n=5, t=1.
- Hawkins et al. FREE-divergence published lists: not audited. Nothing here
  claims their codes are broken.
- Constrained packing for t ≥ 2; sharp constants in Θ(|S|/n).
- Unexplored: effect of complementary sequences, reversal, and concatenation
  on the boundaries; whether FFT-based techniques help.
- Classical n^t vs n^{2t} asymptotic gap: out of scope; cheap undone
  experiment is Lovász ϑ at n = 9, 10, t = 2.

## 5. Method lessons

- **Decoder-first framing.** Ask what the extraction operator observes and
  when observations collide, not which distance threshold is safe. This
  reframe produced both the counterexample and the exact 4t+1 result.
- **Verify before proving.** Exhaustive enumeration at small parameters before
  writing a proof. The headline counterexample came out of a soundness check
  that was expected to pass.
- **Falsification ladders.** Extract and diagnose the specific violating pair
  before the next attempt. The rungs taught: substitution blindness
  (Tenengolts), shift + boundary wildcard (single-edit), double boundary
  discount (d_L ≥ 4).
- **Audit before draft.** Model audit → novelty audit → theorems → draft. The
  first draft was written before the BB and CF audits, and both changed the
  framing.
- **Published-first check before the word "first" or "new".**
- **Claims manifest.** Every claim tagged PROVED / VERIFIED(regime) /
  CERTIFIED / BEST-FOUND / CONJECTURE / TODO with an evidence artifact.
- **Checkpoint everything.** Write scripts, JSON results and notes to disk
  before moving on; consume tables from JSON; trust JSON over prose numbers.
- **Script hygiene.** `if __name__ == "__main__"` guards; an import-time
  experiment in `verify_sl.py` cost two timeouts. (`verify_fullread.py`,
  `route2d.py` and `audit_free.py` in this archive still run at import.)
- **Extrapolating from t=1 is dangerous.** 2t+3 and 4t+1 agree at t=1 and
  nowhere else; the wrong general pattern survived in the draft until t ≥ 2
  was examined.
- **LaTeX check.** Run pdflatex twice, then grep the second log for
  `undefined`, `multiply`, `error`.

## 6. Epistemic caveats

- All proofs are pen-and-paper and have not been refereed by a human
  mathematician. Computation corroborates; it does not replace review.
- Verified claims hold only in their stated regimes.
- Everything tagged [NOTES] in this document rests on short session notes,
  not on artifacts in hand.
