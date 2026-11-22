---
name: dna-barcode-code-design
description: >-
  Use this skill when designing, generating, filtering, validating, or
  optimizing DNA error-correcting barcode sets under windowed edit, full-read,
  isolated Levenshtein, homopolymer/GC-constrained, or frame+edit channel models.
---

# DNA Barcode & Frame-Code Design

This skill guides practical construction, biological filtering, validation, and certification of DNA error-correcting codes.

## Channel Semantics (Always Surface Explicitly)

Codebook sizes change dramatically depending on the channel model. Always state and record the exact mode in every script run and JSON output:

| Mode | Observation / Channel | Exact Decodability Criterion | Safe Distance Shortcut |
|---|---|---|---|
| `windowed` | Fixed length-`n` prefix of `x·z` (`d_L(w,x) ≤ t`, adversarial `z`) | Pairwise disjoint read balls `B_t(w)` | `d_L ≥ 4t + 1` (tight, suboptimal size) |
| `full-read` | Entire read `x·z` (`d_L(w,x) ≤ t`) | No prefix-compatible `(x_u, x_v)` in `E_t(u) × E_t(v)` | `d_SL ≥ 2t + 1` (verified at `q=4,n=5,t=1`) |
| `isolated` | Classical isolated string `x` (`d_L(w,x) ≤ t`) | Pairwise disjoint edit balls `E_t(w)` | `d_L ≥ 2t + 1` (exact) |
| `frame+edit` | `s` edits + deletion of 1 contiguous frame at boundary (`isolated` vs `windowed`) | Disjoint combined channel balls | Must specify isolated vs windowed mode |

For full formulas, biological constraint math, and symmetry-breaking notes, see [channel_models_and_bounds.md](./references/channel_models_and_bounds.md).

## Standard Code-Generation Workflow

1. **Lock parameters and biological filters:**
   - Length `n`, edit radius `t`, alphabet size `q = 4` (`A,C,G,T`).
   - Biological constraints: max homopolymer run `h` (e.g., `h ≤ 2` or `h ≤ 3`), GC-content range `[gc_min, gc_max]` (e.g., `0.4–0.6`), optional forbidden motifs / adapter-prefix checks / reverse-complement exclusion.
2. **Choose construction tier:**
   - **Exact ball-disjoint codes (recommended for maximum size):** Build or optimize an independent set of the read-ball conflict graph (`u ~ v ⇔ B_t(u) ∩ B_t(v) ≠ ∅`).
     - Small `n` (`n ≤ 6`): exact branch-and-bound / MILP with **alphabet-permutation symmetry breaking only** (`S_4`, order 24). *Warning: string reversal is NOT a symmetry of the windowed channel.*
     - Medium/large `n` (`n = 7–16`): randomized greedy + local search (swap/1-for-2 improvements) using on-the-fly ball intersection or prefix-indexed pruning.
   - **Systematic algebraic / metric codes (fast fallback):** `d_L ≥ 4t + 1` codes guarantee windowed safety for all `(q, n, t)` (with smaller codebook sizes than exact ball optima). For isolated single-indel codes, Tenengolts/VT cosets intersected with `S_q(n, h)` provide fast algebraic baselines.
3. **Run construction & independent verification** via [barcode_toolkit.py](./scripts/barcode_toolkit.py):
   ```powershell
   # Generate a windowed-safe DNA code (n=5, t=1, homopolymer<=2) and checkpoint to JSON
   python .agents/skills/dna-barcode-code-design/scripts/barcode_toolkit.py generate --mode windowed --n 5 --t 1 --max-run 2 --tries 200 --out code_n5_t1_h2.json

   # Independently validate any saved JSON/text barcode list
   python .agents/skills/dna-barcode-code-design/scripts/barcode_toolkit.py validate --mode windowed --t 1 --input code_n5_t1_h2.json
   ```
4. **Always checkpoint to JSON before summarizing.** Record `mode`, `q`, `n`, `t`, filter parameters, `code`, `size`, `status` (`CERTIFIED` vs `BEST-FOUND` vs `HEURISTIC`), and `verified_pairwise_disjoint: true`.
5. **Respect script hygiene:** Every script must have an `if __name__ == "__main__":` guard and zero side effects on import.

## Validation Checklist

- [ ] Is the channel mode (`windowed` vs `full-read` vs `isolated` vs `frame+edit`) explicitly recorded in the output JSON?
- [ ] Was the final codebook independently re-checked pairwise for zero collisions under the target channel?
- [ ] Do all codewords satisfy every biological filter (`max_run ≤ h`, GC bounds, no duplicates)?
- [ ] Is the optimality label honest (`CERTIFIED` only with zero-gap solver proof; otherwise `BEST-FOUND` / `HEURISTIC`)?
