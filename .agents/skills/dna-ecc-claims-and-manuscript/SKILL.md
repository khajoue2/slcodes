---
name: dna-ecc-claims-and-manuscript
description: >-
  Use this skill when updating CLAIMS.md, syncing numerical tables from JSON
  checkpoints, fixing inconsistencies in slcodes.tex, or checking LaTeX builds
  and epistemic status tags for the DNA error-correcting codes manuscript.
---

# Claims Manifest, Reproducibility & Manuscript Hygiene

This skill prevents prose/table drift, stale numbers, and overstated claims in the `slcodes` paper and companion documents.

## 1. Epistemic Status Tags (`CLAIMS.md`)

Every mathematical or empirical claim must carry one explicit tag and an evidence artifact:

| Tag | Meaning | Required Evidence |
|---|---|---|
| `PROVED` | Complete pen-and-paper proof (note: still awaits human referee review) | Exact theorem/section pointer in `slcodes.tex` |
| `VERIFIED(regime)` | Exhaustively checked by script on stated `(q, n, t, h)` | Script path + JSON checkpoint |
| `CERTIFIED` | Exact integer-programming / branch-and-bound optimum with zero optimality gap | Solver log + JSON checkpoint |
| `BEST-FOUND` | Valid code found before solver time limit or via heuristic (lower bound only) | Validated JSON codebook |
| `CONJECTURE` | Unproved general claim | Explicit scope; keep non-load-bearing |
| `TODO` | Pending literature gate or audit | Named blocker & next action |

## 2. Reproducibility & Anti-Drift Rules

1. **Trust JSON over prose.** Never copy numbers from old prose, abstracts, or chat notes into tables. Generate or verify every table entry directly from saved `result_*.json` checkpoints.
2. **Watch for known archive bugs before citing the Aug 2026 draft:**
   - Replace `d_L ≥ 2t + 3` with `d_L ≥ 4t + 1` (tight for all `t`; `2t + 3` is false for `t ≥ 2`).
   - Replace the stale `n = 5` three-tier entry (`6, certified` / `50%`) with the verified lower bound `≥ 13` (contradicts the old `6` row, which was accidentally carried over from `n = 4`).
   - Re-derive or locate the full proof of Theorem A (necessity `B_t(u) ∩ B_t(v) = ∅ ⇒ d_SL ≥ 2t + 1`) before changing Conjecture 1 to `PROVED`, and ensure it is written one-way (`⇒`), never `iff`.
3. **Script hygiene:** Keep every verification and solver script import-safe (`if __name__ == "__main__":`) and write machine-readable JSON checkpoints immediately on completion.
4. **LaTeX build check:** Follow the build and log-inspection checklist in [claims_and_latex_checklist.md](./references/claims_and_latex_checklist.md).
