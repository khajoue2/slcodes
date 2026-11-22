# AGENTS.md — `slcodes` Math Research Workspace

This file provides workspace-level instructions automatically loaded by agents and agent swarms operating in this project.

## Orientation (Read First)
1. `README.md` — archive contents, missing files, and known errors in the August 9–10 draft.
2. `project_files/CLAIMS.md` — ground truth manifest of claims, epistemic statuses, and evidence artifacts.
3. `WHAT_WE_LEARNED.md` — consolidated results (`[FILES]` vs `[NOTES]`), open problem queue, and method lessons.
4. `project_files/AGENT_REFLECTION.md` — process postmortem and pitfalls to avoid.

## Known Errata in Archived Draft (`project_files/slcodes.tex`)
- Do **not** propagate the uncorrected `d_L ≥ 2t+3` generalization for `t ≥ 2` (later notes record `4t+1`, tight; `2t+3` only matches at `t=1`).
- Do **not** cite `α(ball) = 6` at `q=4, n=5, t=1` or the abstract's "50%" claim — `new_checks_2026-11-21/check_n5_ball_code.py` found a verified 13-word ball-disjoint code at `n=5`.
- Anything tagged `[NOTES]` in `WHAT_WE_LEARNED.md` (Theorem A, Theorem B, `framecodes` v0.1.0, etc.) is **not** backed by artifacts in this folder and must be re-derived or re-verified before treating as established.

## Research & Swarm Discipline
- **Verify before proving:** Exhaustively test combinatorial lemmas and conjectures at small parameters before drafting proofs. Always test `t ≥ 2` before generalizing from `t = 1`.
- **Epistemic tagging:** Tag every claim with `PROVED`, `VERIFIED(<regime>)`, `CERTIFIED`, `BEST-FOUND`, `CONJECTURE`, or `TODO` alongside its backing artifact, and update `CLAIMS.md` accordingly.
- **Checkpoint to JSON:** Save all experimental and solver outputs to machine-readable JSON files in disk checkpoints; consume table numbers from JSON, never retype from prose.
- **Script hygiene:** Put runnable code behind `if __name__ == "__main__":` guards. Note that `project_files/verify_fullread.py`, `route2d.py`, and `audit_free.py` currently execute at import time, and `route2d.py` imports a missing `route2c.py`.
- **Audit before drafting / claiming novelty:** Perform literature and model audits before labeling results "first" or "new".
- **LaTeX builds:** Run `pdflatex` twice and check the second log for `undefined`, `multiply`, or `error`.

## Swarm Coordination Tips
- Divide work cleanly by ownership (e.g., literature audit, formal proof derivation/refereeing, computational verification/MILP, and manuscript updates).
- If editing files concurrently across swarm workers, initialize a Git repository in this workspace first so workers can use isolated `share`/`branch` workspaces without file conflicts.
