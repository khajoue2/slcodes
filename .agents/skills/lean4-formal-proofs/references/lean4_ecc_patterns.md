# Lean 4 Formalization Patterns for DNA Error-Correcting Codes

## 1. Pure-Lean Core Encodings (Zero Mathlib Required)

### Channel & Read Ball
Model strings over an alphabet `α` as `List α`, infinite context as `Nat → α` (or trailing `List α`), and fixed-window extraction as:
```lean
def win (n : Nat) (x : List α) (z : List α) : List α :=
  (x ++ z).take n
```
Given an edit-distance relation `EditsWithin t w x : Prop` (or `dL w x ≤ t`):
```lean
def ReadBall (n t : Nat) (dL : List α → List α → Nat) (w : List α) (p : List α) : Prop :=
  p.length = n ∧ ∃ x z : List α, dL w x ≤ t ∧ win n x z = p
```

### Theorem 1: Exact Window Decodability (Metric-Free)
```lean
def WindowDecodable (C : List α → Prop) (B : List α → List α → Prop) : Prop :=
  ∃ D : List α → Option (List α), ∀ w p, C w → B w p → D p = some w

def PairwiseDisjoint (C : List α → Prop) (B : List α → List α → Prop) : Prop :=
  ∀ u v p, C u → C v → B u p → B v p → u = v
```
- **Forward (`WindowDecodable → PairwiseDisjoint`):** If `p ∈ B u ∩ B v`, then `some u = D p = some v`, so `u = v`. Constructive (doesn't even need `Classical.choice`!).
- **Converse (`PairwiseDisjoint → WindowDecodable`):** Define `D p` using `Classical.dec` / `Classical.choose`: if `∃ w, C w ∧ B w p`, return `some (Classical.choose h)`, else `none`. Uses `PairwiseDisjoint` to prove uniqueness.

### Theorem B: Metric Sandwich (`d_L ≥ 4t + 1 → PairwiseDisjoint`)
Abstract over any function `dL : List α → List α → Nat` satisfying:
1. Symmetry: `dL x y = dL y x`
2. Triangle inequality: `dL x z ≤ dL x y + dL y z`
3. Length bound: `dL x y ≤ t → x.length ≤ y.length + t ∧ y.length ≤ x.length + t`
4. Truncation/extension bound:
   - If `x.length ≥ n`, `dL x (x.take n) ≤ x.length - n`
   - If `x.length ≤ n` and `z.length = n - x.length`, `dL x (x ++ z) ≤ n - x.length`

Then `ReadBall n t dL w p → dL w p ≤ 2 * t` follows in ~10 lines via `omega`, and `p ∈ B_t(u) ∩ B_t(v) → dL u v ≤ 4 * t` follows immediately from symmetry + triangle inequality!

### Decoder Ordering (`WindowDecodable → FullReadDecodable`)
If `x_u` is a prefix of `x_v` (`x_v = x_u ++ r`), pick context `z_u = r ++ z` and `z_v = z` with `z` long enough that `(x_v ++ z).length ≥ n`; then `win n x_u z_u = win n x_v z_v`, showing full-read ambiguity implies windowed ball intersection.

### Finite Decidable Witnesses (`decide`)
For concrete DNA counterexamples (such as `AACAC` and `ACGAA` both mapping to `AACGA` at `t = 1` with `d_SL = 3`) or `d_L = 4t` tightness checks at fixed `t`, implement computable `lev` and `seqlev` over `List (Fin 4)` and discharge equality goals with `by decide`!

## 2. Roadmap of Theorems to Formalize in Lean 4

1. **Tier 1 (Pure Lean 4, minutes):**
   - Theorem 1: Exact decodability ⇔ pairwise disjoint read balls
   - Proposition 2: Full-read decodability ⇔ no prefix-compatible corruptions
   - Corollary: Window decodability ⇒ full-read decodability
   - Theorem B (abstract + concrete): `d_L ≥ 4t + 1` sufficiency + universal `d_L = 4t` tightness family
   - Theorem 2: Concrete SL counterexample (`AACAC` / `ACGAA` → `AACGA`, `d_SL = 3`) by `decide`
2. **Tier 2 (Pure Lean 4, moderate effort):**
   - Theorem A: Necessity (`B_t(u) ∩ B_t(v) = ∅ ⇒ d_SL(u, v) ≥ 2t + 1`) via right-invariance / edit-script splitting
   - Lemmas 1–3: Single-deletion ball size (`|D_1(x)| = runs(x)`), `runs(x) ≥ ⌈n/h⌉`, and run-merge (`D_1(S(n, h)) ⊆ S(n-1, 2h)`)
3. **Tier 3 (Mathlib):**
   - Theorem 2/3 (Constrained packing upper bound & Tenengolts pigeonhole lower bound using `Finset.card`)
   - LP dominance (`FractionalMatchingLP` duality)
