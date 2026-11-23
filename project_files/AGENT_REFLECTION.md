> _Historical record (August 9, 2026): preserved verbatim below. Subsequent November 21, 2026 revisions resolved its open mathematical errata and blockers — see `CLAIMS.md`, `WHAT_WE_LEARNED.md`, and `new_checks_2026-11-21/DRIFT_AUDIT.md`._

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
