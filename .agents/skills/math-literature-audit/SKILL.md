---
name: math-literature-audit
description: >-
  Use this skill when checking novelty, comparing channel or decoder definitions
  against prior papers, auditing published codebooks, or verifying whether
  computed bounds reproduce known tables before drafting claims.
---

# Math Literature & Novelty Audit

## 1. Correct Research Order
Follow **model audit → novelty audit → theorems → draft**. Never add novelty claims ("first", "new", "refutes") until the prior-work check is complete.

## 2. Clause-by-Clause Model Comparison
When comparing against a prior paper (e.g., Buschmann–Bystrykh, Clarke–Ferreira, Hawkins et al. FREE, Schoeny et al. burst-deletion codes):
1. Extract the paper's **exact formal definitions**: alphabet, error model (substitutions, insertions, deletions, bursts, boundary frames), distance/divergence function, and **decoder observation model** (full read vs. fixed window vs. isolated codeword).
2. Separate three distinct findings:
   - **Genuine counterexample** to the prior paper's stated theorem under its own model.
   - **Decoder / model mismatch** (prior rule holds for its own decoder, fails under a different operational extractor).
   - **Proof gap** (statement holds in tested regimes, but the published proof relies on an invalid step such as a metric axiom).
3. Never claim a published barcode list or theorem is broken unless directly verified under the stated model; mark partial or paywalled checks explicitly as `TODO`.

## 3. Published-First Check for Exact Numbers
Before claiming any exact optimal code size or bound is new:
1. Check standard coding-theory references and tables (e.g., Sloane's challenge graphs, Levenshtein/indel code tables, OEIS, and cited benchmark papers).
2. Label reproduced benchmark values explicitly as **baseline / verification checks**, not new discoveries.

## 4. Recording Audit Outcomes
Record every completed or blocked literature check in `project_files/CLAIMS.md` and `WHAT_WE_LEARNED.md` with:
- Exact citation (authors, year, venue/DOI/URL)
- Definition compared and verdict (`NOVEL`, `PRIOR-WORK`, `DECODER-MISMATCH`, `REPRODUCED`, or `TODO (paywalled/pending)`)
- Impact on manuscript framing.
