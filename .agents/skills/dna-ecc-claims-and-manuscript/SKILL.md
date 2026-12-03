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

1. **Always run the automated consistency gatekeeper** after editing `slcodes.tex` or `CLAIMS.md`:
   ```bash
   python3 new_checks_2026-11-21/check_workspace_consistency.py
   ```
   Confirm `ALL_OK = True` (checks static LaTeX balance, 54 labels, 37 bibitems, 205 JSON-to-table parity checks across all 10 `result_*.json` + refereed `swarm_2026-12-01/` + `results/` checkpoints, banned stale-claim regexes, 38 `CLAIMS.md` rows with `0` `TODO`s, and import-safety of all 18 Python scripts).
2. **Trust JSON over prose.** Never copy numbers from old prose, abstracts, or chat notes into tables. Generate or verify every table entry directly from saved `result_*.json` checkpoints.
3. **Never re-introduce historical archive bugs (fixed in `slcodes.tex`):**
   - Keep `d_L ≥ 4t + 1` (tight for all `t`, Theorem 6; `2t + 3` is false for `t ≥ 2`).
   - Keep certified `q=4, n=5, t=1` values (`4 < 16 < [17,23]` unconstrained, `4 < 13 < 15` for `h ≤ 2`, `4 < 12 < 13` for `h ≤ 2`, GC `40–60%`), never the stale `6` / `+50%` row.
   - Keep necessity strictly one-way (`B_t(u) ∩ B_t(v) = ∅ ⇒ d_SL ≥ 2t + 1`, Theorem 4), never `iff`.
   - Keep safe-deletion bounds (`C*_{q,h} = (q - 1 - p_h)^{-1}`, Theorems 17–20), never naive `S_q(n-1, 2h)` run-merge capacity.
4. **Script & proof hygiene:** Keep every verification and solver script import-safe (`if __name__ == "__main__":`), and keep all proofs in `slcodes.tex` complete inside `\begin{proof}...\end{proof}` (`0` `[Proof sketch]` blocks).
5. **LaTeX build check:** Follow the build and log-inspection checklist in [claims_and_latex_checklist.md](./references/claims_and_latex_checklist.md).
