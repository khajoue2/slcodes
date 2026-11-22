---
name: lean4-formal-proofs
description: >-
  Use this skill when formalizing, compiling, type-checking, or debugging
  mathematical proofs in Lean 4 (with Lake and optionally Mathlib), especially
  for DNA error-correcting codes, edit distance, windowed channel theorems,
  and zero-sorry verification.
---

# Lean 4 Formal Proofs & Verification

This skill guides writing, building, and checking machine-verified Lean 4 proofs for the DNA error-correcting codes project.

## Environment & Toolchain

- Toolchain manager: `elan` (installed in `%USERPROFILE%\.elan\bin`).
- If `lean` or `lake` is not on the default shell `PATH`, prepend `%USERPROFILE%\.elan\bin`:
  ```powershell
  $env:PATH = "$env:USERPROFILE\.elan\bin;$env:PATH"
  lean --version
  lake --version
  ```
- Single-file check (no project needed): `lean MyProof.lean`
- Project build (inside a Lake project directory): `lake build`

## Formalization Workflow for DNA ECC Theorems

1. **Start pure-Core (zero external dependencies) whenever possible.**
   - Definitions of fixed-window channels, read balls (`Set`/`Prop` predicates), ball-disjointness iff decodability (Theorem 1), full-read prefix compatibility, decoder ordering, and metric-sandwich bounds (`d_L ≥ 4t + 1` given abstract metric axioms on `d_L`) compile in **seconds** using only Lean 4's standard library (`Init`/`Std`)—no multi-gigabyte Mathlib download required.
2. **Add Mathlib only when needed** (e.g., transfer-matrix spectral radii, asymptotic `Θ(|S|/n)`, finite cardinality sums via `Finset`, LP duality). When using Mathlib, always fetch precompiled oleans with `lake exe cache get` before `lake build` so you never compile Mathlib from source.
3. **Zero-`sorry` verification rule.**
   - A Lean proof is only `FORMALLY VERIFIED (Lean 4)` once `lake build` (or `lean <file>`) exits with code `0`, zero `sorry`s, and `#print axioms <theorem_name>` shows only standard Lean axioms (`propext`, `Classical.choice`, `Quot.sound`)—never `sorryAx`.
4. **Match definitions bit-for-bit to `slcodes.tex`.**
   - Always check [lean4_ecc_patterns.md](./references/lean4_ecc_patterns.md) for the canonical Lean 4 encodings of:
     - Windowed edit channel (`win_n`, `ReadBall`)
     - Metric-free decodability (`WindowDecodable ↔ PairwiseDisjoint`)
     - Abstract Levenshtein metric sandwich (`d_L ≥ 4t + 1 ⇒ ReadBall disjoint`)
     - Concrete counterexample verification via `decide` (e.g., `AACAC` vs `ACGAA` → `AACGA`)

## Verification Commands

```powershell
# Compile and type-check a single Lean file
$env:PATH = "$env:USERPROFILE\.elan\bin;$env:PATH"
lean path/to/File.lean

# Build a Lake project and check for any sorry warnings
lake build 2>&1 | Select-String -Pattern "sorry|error|warning"
```

## Validation Checklist

- [ ] Does `lean` / `lake build` exit with code `0`?
- [ ] Are there zero occurrences of `sorry`, `admit`, or custom `axiom`s?
- [ ] Does `#print axioms <thm>` list only standard axioms (`propext`, `Classical.choice`, `Quot.sound`)?
- [ ] Are the Lean definitions faithful to the mathematical definitions in `slcodes.tex` (no vacuous hypotheses)?
