---
name: lp-milp-code-bounds
description: >-
  Use this skill when computing exact code sizes, upper/lower bounds, LP
  relaxations, MILP certifications, Lovasz theta / SDP bounds, or greedy /
  randomized constructions for error-correcting or DNA barcode codes.
---

# LP / MILP & Code-Bound Computation

## 1. Script Hygiene
- Guard all executable code with `if __name__ == "__main__":` so helper modules can be imported safely without triggering long computations.
- Set explicit random seeds for randomized/greedy heuristics and record them in the output.
- Include explicit solver time limits, thread counts, and tolerance settings.

## 2. Reproducible Formulation & Checkpointing
For every LP, MILP, SDP, or search experiment:
1. **Checkpoint immediately to JSON** (e.g., `results/result_<task>_<params>.json`) before post-processing or summarizing.
2. Include these fields in every JSON checkpoint:
   - `problem`: channel model, alphabet `q`, length `n`, edit budget `t`, constraints (e.g., `h`), and mode (`windowed` vs. `fullread` vs. `isolated`).
   - `method`: solver name/version, formulation type (`LP`, `MILP`, `SDP`, `greedy`), time limit, seed.
   - `status`: `"CERTIFIED"` (proven zero gap) or `"BEST-FOUND"` (time-limited / heuristic).
   - `lower_bound`, `upper_bound`, `gap`, `elapsed_seconds`.
   - `codebook`: explicit list of codewords for any lower bound / optimal code found.
3. **Never confuse `BEST-FOUND` with `CERTIFIED`.** Only mark `CERTIFIED` when the solver proves optimality (zero integrality/duality gap, verified status code) and constraints match the exact mathematical definition.

## 3. Mandatory Independent Witness Verification
Before trusting or reporting any codebook returned by a solver or heuristic:
1. Run an **independent pairwise checker** (using the raw channel definition, e.g., `sl_ball` disjointness or exact edit distance, not the solver's constraint matrix) on the saved JSON `codebook`.
2. Verify all auxiliary constraints (alphabet membership, length `n`, max homopolymer run `h`, GC content, etc.).
3. Check monotonicity sanity bounds (e.g., an unconstrained optimum must be `≥` any constrained code size at the same `(q, n, t)`).

## 4. Validation
- Confirm the JSON checkpoint parses cleanly and passes the independent witness verifier.
- Update `project_files/CLAIMS.md` pointing directly to the script and JSON artifact.
- Consume all paper/report table entries programmatically from JSON rather than retyping numbers by hand.
