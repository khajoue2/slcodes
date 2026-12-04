# AGENTS.md — `slcodes` Math Research Workspace

This file provides workspace-level instructions automatically loaded by agents and agent swarms operating in this project.

## Orientation (Read First)
1. `README.md` — workspace map, `safeMux` (`src/safemux.py`) CLI quickstart, Phase 1–4 + Dec 2026 swarm integration summary, `docs/` GitHub Pages report/summary, and cross-platform setup & verification instructions.
2. `project_files/CLAIMS.md` — ground-truth manifest of all 40 manuscript claims (`0` open `TODO` rows), Lean 4 modules, and backing JSON checkpoints.
3. `WHAT_WE_LEARNED.md` — consolidated results (`[VERIFIED ON DISK]` vs. `[NOTES ONLY]`), remaining open research problems, and method lessons.
4. `project_files/AGENT_REFLECTION.md` — candid process postmortem (Part I: Aug 9, 2026 initial draft; Part II: Nov 21–30, 2026 Phases 1–4, whitelist toolkit, proof & Lean 4 overhaul, and Dec 1–3 swarm updates).

## Current Manuscript & Three-Layer Verification Stack
- **Manuscript (`project_files/slcodes.tex`):** Author `Farzaneh Khajouei`; contains 24 theorems, 6 lemmas, 4 propositions, 2 corollaries, 4 tables, and 32 complete self-contained `\begin{proof}...\end{proof}` environments (`0` `[Proof sketch]` blocks).
  - *PDF rebuild note:* Close any PDF viewer holding a file lock on `project_files/slcodes.pdf`, remove any temporary `project_files/slcodes_new.*` artifacts, and run `pdflatex -interaction=nonstopmode slcodes.tex` **twice**, checking the second `slcodes.log` for zero `undefined`, `multiply`, or `!` errors.
- **Python 3.12 verification, solvers, & consistency gatekeeper (zero third-party `pip` dependencies):**
  - Always run `python3 new_checks_2026-11-21/check_workspace_consistency.py` after editing `slcodes.tex` or `CLAIMS.md` (`ALL_OK = True` checks static LaTeX balance, 57 labels, 43 bibitems, 223 JSON-to-table parity checks across all 10 `result_*.json` + refereed `swarm_2026-12-01/` + `swarm_2026-12-03/` + `results/` checkpoints, stale-claim regexes, 40 `CLAIMS.md` rows, and import-safety of all 18 top-level Python scripts).
  - Production `safeMux` commercial barcode whitelist auditor & minimal-churn repair CLI: `src/safemux.py` (backward-compatible alias `src/whitelist_cli.py`) and `src/whitelist_audit/` (self-test: `python src/test_whitelist_audit.py`), plus static GitHub Pages report & summary in `docs/`.
- **Lean 4 formalization (`lean_proofs/`):**
  - Eight standalone zero-`sorry` pure Lean 4.36.0 Core modules (`WindowedChannel.lean`, `EditDistance.lean`, `CounterexampleAndTightness.lean`, `Necessity.lean`, `ConstrainedIndels.lean`, `ChannelCriteria.lean`, `LiftingAndSafeDel.lean`, `GuardsAndBarriers.lean` — 7,517 lines, 330 `theorem`/`lemma` declarations, zero Mathlib download needed). Toolchain pinned in `lean_proofs/lean-toolchain` (`leanprover/lean4:v4.36.0`).

## Historical Errata Guardrails (Fixed in `slcodes.tex` — Never Re-Introduce)
- Do **not** propagate `d_L ≥ 2t+3` for `t ≥ 2` (true tight threshold is `4t+1`, Theorem 6; `2t+3` matches only at `t = 1`).
- Do **not** cite `α(ball) = 6` or `+50%` at `q=4, n=5, t=1` (certified exact DNA optima are `A_CF = 4 < α_ball = 16 < α_SL = 17` unconstrained [`4.00×`], `4 < 13 < 15` for `h ≤ 2`, and `4 < 12 < 13` for `h ≤ 2`, GC `40–60%`).
- Do **not** derive constrained capacity from naive run-merge packing `|S_q(n-1, 2h)| / ⌈n/h⌉` (exponential spectral gap `λ_{q,2h} > λ_{q,h}`, Proposition 2, plus `(q, h) = (2, 1)` degeneracy); use safe deletions `D_t(x) ∩ S_q(n-t, h)` and Parry constant `C*_{q,h} = (q - 1 - p_h)^{-1}` (Theorems 17–19).
- Do **not** use fixed-`M` equal-length periodic suffixes `(A·B)^M·A` for binary `h = 2` constant-suffix lifting at large `t` (fails self-shift at `m = 3·4^{M-1}, g = 3`; use the dyadic halving-block suffix of Theorem 15).
- Anything tagged `[NOTES ONLY]` in `WHAT_WE_LEARNED.md` (`framecodes` v0.1.0) is **not** in this archive and must be derived and verified from scratch before citing.

## Research & Swarm Discipline
- **Verify before proving:** Exhaustively test combinatorial lemmas, block-balance inequalities (especially deletion vs. insertion column-offset signs `Δφ`), and symmetric interval widths on concrete strings and `t ≥ 2` before writing proofs.
- **Zero metric axioms on non-metrics & valid symmetries only:** Never assume triangle inequality on `d_SL` or `FreeDiv`. String reversal is **not** a symmetry of `B_t` or `d_SL`; use only verified alphabet permutations `S_q` (and verify every generator programmatically on the graph adjacency bitset).
- **Epistemic tagging & JSON authority:** Tag every claim with `PROVED`, `VERIFIED(<regime>)`, `CERTIFIED`, `BEST-FOUND`, `CONJECTURE`, or `TODO` in `CLAIMS.md`. Consume all manuscript numbers from saved JSON checkpoints, never retype from prose.
- **Script hygiene:** Keep all runnable Python code behind `if __name__ == "__main__":` guards using pure Python 3.12 stdlib where possible.
- **Audit before claiming novelty:** Complete clause-by-clause model and literature checks before using "first" or "new".
- **Swarm & Git workflow:** Divide tasks cleanly by ownership (theory/Lean, computational/SDP/BnB, audits, manuscript). Initialize Git (`git init`, using root `.gitignore`) before launching concurrent multi-agent `share`/`branch` edits.
