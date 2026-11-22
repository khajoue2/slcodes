---
name: dna-ecc-theory-proofs
description: >-
  Use this skill when developing, checking, or extending theoretical proofs,
  combinatorial lemmas, impossibility/tightness witnesses, or asymptotic bounds
  for DNA error-correcting codes under windowed edit, full-read, classical
  Levenshtein, constrained homopolymer, or frame+edit channels.
---

# DNA Error-Correcting Codes: Theoretical Proofs & Verification

This skill enforces a **verification-first mathematical workflow** tailored to edit, indel, and fixed-window DNA barcode channels.

## Core Principles

1. **Decoder-first framing.** Define the exact channel output and decoder observation operator (`win_n(x·z)` vs full read `x·z` vs isolated `x`) and characterize decodability via ball disjointness *before* invoking any distance function. Never rely on metric axioms for non-metric distances such as sequence–Levenshtein (`d_SL`).
2. **Verify before proving.** Exhaustively test every candidate lemma, necessity/sufficiency implication, and tightness witness at small `(q, n, t)` before drafting a pen-and-paper proof.
3. **Never extrapolate from `t = 1`.** Always test `t = 2` (at least on binary `q = 2` or targeted witnesses) before stating a general-`t` formula. Example trap: `2t + 3` and `4t + 1` agree at `t = 1` (`5`) and diverge for all `t ≥ 2`.
4. **Use falsification ladders.** When a sufficient condition fails, extract a minimal violating pair `(u, v)` plus the exact colliding output `p`, diagnose the failure mechanism (e.g., substitution blindness, shift + boundary wildcard, double boundary discount), and record the rung before tightening the condition.
5. **Keep unproven claims isolated.** Structure theorem dependencies so conjectures (or unrefereed leaps) are never load-bearing for independent results.

## Standard Proof Workflow

1. **Formalize the claim** with explicit quantifiers over `(q, n, t)` and exact channel/decoder semantics. Check existing definitions and known pitfalls in [proof_patterns_and_open_problems.md](./references/proof_patterns_and_open_problems.md).
2. **Run exhaustive small-parameter verification** using [verify_theorems.py](./scripts/verify_theorems.py):
   ```powershell
   python .agents/skills/dna-ecc-theory-proofs/scripts/verify_theorems.py --mode all --q 2 --n 5 --t 1
   python .agents/skills/dna-ecc-theory-proofs/scripts/verify_theorems.py --mode witness-4t --q 4 --n 9 --t 2
   ```
3. **Inspect witnesses and counterexamples.**
   - If a candidate implication fails, extract the smallest `(q, n, t)` counterexample and verify it by hand.
   - If testing a tight threshold (such as `d_L ≥ 4t + 1`), explicitly verify a matching lower-bound witness at `d_L = 4t` (e.g., `2t`-shift witnesses).
4. **Select the matching proof technique** (details in [proof_patterns_and_open_problems.md](./references/proof_patterns_and_open_problems.md)):
   - **Ball-disjointness iff decodability:** direct set-theoretic argument; zero metric axioms.
   - **Windowed necessity (`B_t(u) ∩ B_t(v) = ∅ ⇒ d_SL(u,v) ≥ 2t + 1`):** right-invariance / suffix re-attachment along an optimal SL alignment (Theorem A pattern).
   - **Windowed sufficiency (`d_L(u,v) ≥ 4t + 1 ⇒ B_t(u) ∩ B_t(v) = ∅`):** metric sandwich bounding `B_t(w)` between plain Levenshtein balls of radius `t` and `2t`, plus triangle inequality on `d_L` (Theorem B pattern).
   - **Decoder ordering (`window-decodable ⇒ full-read-decodable`):** show prefix-compatible corruptions `x_u, x_v` force a shared length-`n` window under matching adversarial suffixes.
   - **Constrained single-indel capacity (`S_q(n, h)`):** ball size `|D_1(x)| = r(x) ≥ ⌈n/h⌉`, run-merge `D_1(S_q(n,h)) ⊆ S_q(n-1, 2h)` (tight at `a^h b a^h`), transfer-matrix spectral radius `λ_{q,h}`, and Tenengolts pigeonhole lower bound.
   - **Packing/LP ceilings:** dual-feasibility in the fractional-matching LP on the conflict hypergraph; remember the integrality gap grows for `t ≥ 2`, so ball-weighting cannot close the classical `n^t` vs `n^{2t}` asymptotic gap.
5. **Cross-check boundary cases and quantifiers:** check `n ≤ t`, `t = 1` vs `t ≥ 2`, `q = 2` vs `q = 4`, homopolymer constraints `h = 1, 2, 3`, and both directions (`⇒` vs `⇔`) carefully—never accidentally write `iff` when only one direction holds.
6. **Record verification scope & epistemic status** in `CLAIMS.md` (`PROVED` only for complete proofs; `VERIFIED(regime)` for exhaustive finite checks; `CONJECTURE` for unproved generalizations).

## Validation Checklist Before Accepting a Proof

- [ ] Does the statement specify `(q, n, t)`, channel model, and decoder model unambiguously?
- [ ] Were zero metric axioms used on non-metric distances (`d_SL`, FREE divergence)?
- [ ] Was the claim tested at both `t = 1` and `t = 2` (or explicitly scoped to `t = 1`)?
- [ ] If tightness is claimed, is there an explicit verified witness family?
- [ ] Are all computational checks saved to JSON and reproducible with a single command?
