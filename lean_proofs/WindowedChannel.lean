/-
  WindowedChannel.lean
  Machine-checked core theorems for fixed-window DNA barcode error-correcting codes
  (zero external dependencies; pure Lean 4 Core).

  Proved here with zero `sorry`:
    1. Theorem 1 (thm_exact_decodability):
         Window decodability <-> pairwise disjoint read balls (metric-free).
    2. Proposition 2 (prop_fullread_decodability):
         Full-read decodability <-> no prefix-compatible corruptions.
    3. Corollary (cor_window_implies_fullread):
         Window decodability -> full-read decodability.
    4. Theorem B (thm_4t1_sufficient):
         Metric sandwich: d_L(u, v) >= 4t + 1 -> disjoint read balls (all q, n, t).
-/

namespace SlCodes

/-- Fixed length-`n` window extracted from `x ++ z`. -/
def win {α : Type} (n : Nat) (x z : List α) : List α :=
  (x ++ z).take n

/-- Read ball `B_t(w)`: all length-`n` windows reachable from `w` via <= `t` edits
    and an arbitrary context `z` long enough to fill the window. -/
def ReadBall {α : Type} (n t : Nat) (dL : List α → List α → Nat)
    (w p : List α) : Prop :=
  p.length = n ∧ ∃ x z : List α, dL w x ≤ t ∧ win n x z = p

/-- A codebook `C` is zero-error window-decodable iff there exists a decoder `D`
    recovering every codeword `w ∈ C` from every observation `p ∈ B_t(w)`. -/
def WindowDecodable {α : Type} (C : List α → Prop)
    (B : List α → List α → Prop) : Prop :=
  ∃ D : List α → Option (List α), ∀ w p, C w → B w p → D p = some w

/-- Read balls of distinct codewords in `C` are pairwise disjoint. -/
def PairwiseDisjoint {α : Type} (C : List α → Prop)
    (B : List α → List α → Prop) : Prop :=
  ∀ u v p, C u → C v → B u p → B v p → u = v

/-- **Theorem 1 (Exact decodability, metric-free).**
    A codebook admits a zero-error decoder iff its read balls are pairwise disjoint. -/
theorem thm_exact_decodability {α : Type}
    (C : List α → Prop) (B : List α → List α → Prop) :
    WindowDecodable C B ↔ PairwiseDisjoint C B := by
  constructor
  · rintro ⟨D, hD⟩ u v p hu hv hbu hbv
    have h1 : D p = some u := hD u p hu hbu
    have h2 : D p = some v := hD v p hv hbv
    rw [h1] at h2
    exact Option.some.inj h2
  · intro hDisj
    classical
    refine ⟨fun p =>
      if h : ∃ w, C w ∧ B w p then some (Classical.choose h) else none, ?_⟩
    intro w p hw hbw
    have hex : ∃ w', C w' ∧ B w' p := ⟨w, hw, hbw⟩
    simp only [hex, ↓reduceDIte]
    have hspec := Classical.choose_spec hex
    exact congrArg some (hDisj (Classical.choose hex) w p hspec.1 hw hspec.2 hbw)

/-- Prefix relation on lists: `a` is a prefix of `b`. -/
def IsPrefixOf {α : Type} (a b : List α) : Prop :=
  ∃ r : List α, a ++ r = b

/-- Full-read ambiguity between `u` and `v`: there exist corruptions within `t` edits
    and adversarial contexts producing the identical read `x_u ++ z_u = x_v ++ z_v`. -/
def FullReadAmbiguous {α : Type} (t : Nat) (dL : List α → List α → Nat)
    (u v : List α) : Prop :=
  ∃ x_u x_v z_u z_v : List α,
    dL u x_u ≤ t ∧ dL v x_v ≤ t ∧ x_u ++ z_u = x_v ++ z_v

/-- Prefix compatibility of two `t`-edit balls. -/
def PrefixCompatible {α : Type} (t : Nat) (dL : List α → List α → Nat)
    (u v : List α) : Prop :=
  ∃ x_u x_v : List α,
    dL u x_u ≤ t ∧ dL v x_v ≤ t ∧ (IsPrefixOf x_u x_v ∨ IsPrefixOf x_v x_u)

private theorem append_eq_prefix_or {α : Type} :
    ∀ (a b c d : List α), a ++ c = b ++ d → IsPrefixOf a b ∨ IsPrefixOf b a
  | [], b, _, _, _ => Or.inl ⟨b, rfl⟩
  | a, [], _, _, _ => Or.inr ⟨a, rfl⟩
  | x :: xs, y :: ys, c, d, h => by
      simp only [List.cons_append, List.cons.injEq] at h
      rcases h with ⟨rfl, htail⟩
      rcases append_eq_prefix_or xs ys c d htail with ⟨r, hr⟩ | ⟨r, hr⟩
      · exact Or.inl ⟨r, by simp [hr]⟩
      · exact Or.inr ⟨r, by simp [hr]⟩

/-- **Proposition 2 (Full-read ambiguity criterion).**
    Two codewords are full-read ambiguous iff their `t`-edit balls contain a
    prefix-compatible pair. -/
theorem prop_fullread_decodability {α : Type} (t : Nat)
    (dL : List α → List α → Nat) (u v : List α) :
    FullReadAmbiguous t dL u v ↔ PrefixCompatible t dL u v := by
  constructor
  · rintro ⟨xu, xv, zu, zv, hdu, hdv, heq⟩
    exact ⟨xu, xv, hdu, hdv, append_eq_prefix_or xu xv zu zv heq⟩
  · rintro ⟨xu, xv, hdu, hdv, ⟨r, hr⟩ | ⟨r, hr⟩⟩
    · refine ⟨xu, xv, r, [], hdu, hdv, ?_⟩
      simp [hr]
    · refine ⟨xu, xv, [], r, hdu, hdv, ?_⟩
      simp [hr]

/-- **Decoder Ordering Corollary.**
    Assuming the alphabet is inhabited (`a₀ : α`), full-read ambiguity implies
    intersecting fixed-window read balls. Contrapositively, window decodability
    implies full-read decodability. -/
theorem cor_window_implies_fullread {α : Type} (a₀ : α) (n t : Nat)
    (dL : List α → List α → Nat) (u v : List α)
    (hDisj : ∀ p, ReadBall n t dL u p → ReadBall n t dL v p → u = v)
    (hAmb : FullReadAmbiguous t dL u v) : u = v := by
  rcases hAmb with ⟨xu, xv, zu, zv, hdu, hdv, heq⟩
  let pad : List α := List.replicate n a₀
  let p : List α := win n xu (zu ++ pad)
  have hlen : p.length = n := by
    dsimp [p, win, pad]
    rw [List.length_take]
    have hge : n ≤ (xu ++ (zu ++ List.replicate n a₀)).length := by
      simp [List.length_append, List.length_replicate]
      omega
    omega
  have hbu : ReadBall n t dL u p := ⟨hlen, xu, zu ++ pad, hdu, rfl⟩
  have hbv : ReadBall n t dL v p := by
    refine ⟨hlen, xv, zv ++ pad, hdv, ?_⟩
    dsimp [p, win]
    rw [← List.append_assoc, ← List.append_assoc, heq]
  exact hDisj p hbu hbv

/-- Abstract axioms of plain Levenshtein distance needed for the metric sandwich. -/
structure EditMetric {α : Type} (dL : List α → List α → Nat) : Prop where
  symm : ∀ x y, dL x y = dL y x
  triangle : ∀ x y z, dL x z ≤ dL x y + dL y z
  len_diff_le : ∀ x y, x.length ≤ y.length + dL x y ∧ y.length ≤ x.length + dL x y
  take_dist : ∀ (x : List α) (n : Nat), n ≤ x.length → dL x (x.take n) ≤ x.length - n
  append_dist : ∀ (x y : List α), dL x (x ++ y) ≤ y.length

/-- **Metric Sandwich Lemma:** Every window `p ∈ B_t(w)` (with `|w| = n`) lies within
    plain Levenshtein distance `2t` of `w`. -/
theorem readball_within_2t {α : Type} {dL : List α → List α → Nat}
    (hM : EditMetric dL) (n t : Nat) (w p : List α)
    (hw : w.length = n) (hp : ReadBall n t dL w p) :
    dL w p ≤ 2 * t := by
  rcases hp with ⟨hplen, x, z, hwx, hwin⟩
  have hlen := hM.len_diff_le w x
  have hxp : dL x p ≤ t := by
    by_cases hge : n ≤ x.length
    · have htake : p = x.take n := by
        rw [← hwin]
        dsimp [win]
        rw [List.take_append_of_le_length hge]
      rw [htake]
      have h1 := hM.take_dist x n hge
      omega
    · have hlt : x.length ≤ n := by omega
      have hcat : p = x ++ z.take (n - x.length) := by
        rw [← hwin]
        dsimp [win]
        rw [List.take_append]
        have hxa : x.take n = x := List.take_of_length_le hlt
        rw [hxa]
      rw [hcat]
      have h1 := hM.append_dist x (z.take (n - x.length))
      have h2 : (z.take (n - x.length)).length ≤ n - x.length := by
        rw [List.length_take]
        omega
      omega
  have htri := hM.triangle w x p
  omega

/-- **Theorem B (Sufficiency of `d_L ≥ 4t + 1`, all `q, n, t`).**
    If `|u| = |v| = n` and `d_L(u, v) ≥ 4t + 1`, their windowed read balls are disjoint. -/
theorem thm_4t1_sufficient {α : Type} {dL : List α → List α → Nat}
    (hM : EditMetric dL) (n t : Nat) (u v : List α)
    (hu : u.length = n) (hv : v.length = n)
    (hdist : dL u v ≥ 4 * t + 1) :
    ∀ p, ReadBall n t dL u p → ReadBall n t dL v p → False := by
  intro p hbu hbv
  have h1 : dL u p ≤ 2 * t := readball_within_2t hM n t u p hu hbu
  have h2 : dL v p ≤ 2 * t := readball_within_2t hM n t v p hv hbv
  have h2' : dL p v ≤ 2 * t := by rw [hM.symm]; exact h2
  have htri : dL u v ≤ dL u p + dL p v := hM.triangle u p v
  omega

#print axioms thm_exact_decodability
#print axioms prop_fullread_decodability
#print axioms cor_window_implies_fullread
#print axioms thm_4t1_sufficient

end SlCodes
