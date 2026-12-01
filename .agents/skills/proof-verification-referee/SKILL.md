---
name: proof-verification-referee
description: >-
  Use this skill when formulating, testing, proving, or refereeing mathematical
  theorems, lemmas, conjectures, or counterexamples—especially in coding theory,
  combinatorics, or discrete channel models. Enforces verify-before-proving,
  falsification ladders, and adversarial referee checks.
---

# Proof Verification & Adversarial Referee

## 1. Verify Before Proving
Before writing a proof of any combinatorial or distance-threshold claim:
1. **Enumerate small regimes first.** Write a standalone script (with `if __name__ == "__main__":`) to test the exact statement exhaustively at small `(q, n, t)` and constraint values `h`.
2. **Never extrapolate from `t = 1` alone.** Always test at least `t = 2` (and `q = 2, 3, 4` where relevant) before proposing a general formula in `t`.
3. **Check both directions separately.** Test necessity (`A ⇒ B`) and sufficiency (`B ⇒ A`) independently; never upgrade an implication to `⇔` without checking or proving both directions.

## 2. Falsification Ladder (When a Claim Fails)
If a test fails:
1. Extract a **minimal counterexample** (smallest `n`, `t`, `q`) and save it to JSON.
2. Diagnose the exact failure mechanism (e.g., boundary shift, wildcard pull-in, substitution blindness, double boundary discount).
3. Verify the witness by hand and with an independent checker before revising the conjecture.

## 3. Adversarial Referee Pass (Line-by-Line Audit)
Audit every pen-and-paper proof as a skeptical journal referee:
- **Definitions & quantifiers:** Are edge cases (`t = 0`, `C = ∅`, `n ≤ 2t`, empty strings `|S_q(0,h)| := 1`, degenerate `(q,h) = (2,1)`, homopolymer boundaries, context suffixes) handled without hidden assumptions?
- **Intermediate lemma testing (not just top-level `t ≤ 3`):** Test every intermediate block-balance inequality directly on ground-truth `lev_dist` (watch deletion `Δφ = -1` vs. insertion `Δφ = +1` column-offset signs, and check large-`t` periodic refutations such as `m = 3·4^{M-1}`!).
- **Symmetric edit-isolation intervals:** In local-sparsity / Shearer proofs, check that forbidden-repeat intervals cover shifts coming from *both* endpoints (`P(σ_v) ∪ P(σ_w)`, requiring half-width `L' + 3r`).
- **No hidden metric axioms:** For non-metric quantities (such as sequence-Levenshtein `d_SL` or `FreeDiv`), flag any implicit use of triangle inequality.
- **Channel / decoder semantics:** Confirm every step matches the stated extraction model (e.g., fixed-window vs. full-read vs. isolated edit channel).
- **Tightness claims:** Require an explicit witness construction (and script verification) for every stated tightness bound.
- **Unrecovered notes:** Treat results tagged `[NOTES]` in `WHAT_WE_LEARNED.md` as unverified hypotheses until a complete proof and script check exist on disk.

## 4. Validation & Recording
1. Re-run all verification scripts for the claimed regime and confirm exit code `0`.
2. Record the result in `project_files/CLAIMS.md` with its exact epistemic status:
   - `PROVED` (complete, audited pen-and-paper proof)
   - `VERIFIED(<exact regime>)` (exhaustive computation, regime explicitly stated)
   - `CONJECTURE` (unproved beyond tested regime)
   - `TODO` (blocked or unverified)
3. Explicitly note in the summary that pen-and-paper proofs still require human mathematician review.
