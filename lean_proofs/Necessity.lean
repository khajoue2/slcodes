/-
  Necessity.lean
  Machine-checked proof of Theorem A (Necessity of d_SL >= 2t + 1 for ALL q, n, t)
  via edit-script splitting and right-invariance, in pure Lean 4 Core
  (zero external dependencies, zero `sorry`).

  Proved here:
    1. `lev_split`: If `lev x z ≤ a + b`, there exists an intermediate string `m`
         with `lev x m ≤ a` and `lev m z ≤ b`.
    2. `thm_fullread_necessity`: For ALL alphabets α and ALL t, u, v,
         no full-read ambiguity implies `seqlev u v ≥ 2 * t + 1`.
    3. `thm_necessity` (**Theorem A**, strictly one-way `→`):
         For ALL alphabets α, lengths n, edit budgets t, and u, v with `u.length = n`,
         disjoint windowed read balls (`∀ p, ReadBall n t lev u p → ReadBall n t lev v p → False`)
         implies `seqlev u v ≥ 2 * t + 1`.
    4. `cor_window_decodable_imp_seqlev`:
         Any window-decodable codebook C of length-n codewords satisfies
         `seqlev u v ≥ 2 * t + 1` for all distinct u, v ∈ C.
-/

namespace SlCodes

/-! ### 1. Core definitions (matching `WindowedChannel.lean` and `EditDistance.lean`) -/

def win {α : Type} (n : Nat) (x z : List α) : List α :=
  (x ++ z).take n

def ReadBall {α : Type} (n t : Nat) (dL : List α → List α → Nat)
    (w p : List α) : Prop :=
  p.length = n ∧ ∃ x z : List α, dL w x ≤ t ∧ win n x z = p

def WindowDecodable {α : Type} (C : List α → Prop)
    (B : List α → List α → Prop) : Prop :=
  ∃ D : List α → Option (List α), ∀ w p, C w → B w p → D p = some w

def FullReadAmbiguous {α : Type} (t : Nat) (dL : List α → List α → Nat)
    (u v : List α) : Prop :=
  ∃ x_u x_v z_u z_v : List α,
    dL u x_u ≤ t ∧ dL v x_v ≤ t ∧ x_u ++ z_u = x_v ++ z_v

def levStep {α : Type} [DecidableEq α] (a : α) (xs : List α)
    (prev : List α → Nat) : List α → Nat
  | [] => xs.length + 1
  | b :: ys =>
    let cost := if a = b then 0 else 1
    min (min (prev (b :: ys) + 1) (levStep a xs prev ys + 1)) (prev ys + cost)

def lev {α : Type} [DecidableEq α] : List α → List α → Nat
  | [], y => y.length
  | a :: xs, y => levStep a xs (lev xs) y

@[simp] theorem lev_nil_left {α : Type} [DecidableEq α] (y : List α) :
    lev [] y = y.length := rfl

@[simp] theorem lev_nil_right {α : Type} [DecidableEq α] (x : List α) :
    lev x [] = x.length := by
  cases x <;> rfl

theorem lev_cons_cons {α : Type} [DecidableEq α] (a b : α) (xs ys : List α) :
    lev (a :: xs) (b :: ys) =
      min (min (lev xs (b :: ys) + 1) (lev (a :: xs) ys + 1))
          (lev xs ys + if a = b then 0 else 1) := rfl

theorem lev_self {α : Type} [DecidableEq α] : ∀ (x : List α), lev x x = 0
  | [] => by simp
  | a :: xs => by
    rw [lev_cons_cons]
    have ih := lev_self xs
    simp [ih]

theorem lev_symm {α : Type} [DecidableEq α] :
    ∀ (x y : List α), lev x y = lev y x
  | [], y => by simp
  | x, [] => by simp
  | a :: xs, b :: ys => by
    rw [lev_cons_cons, lev_cons_cons]
    have h1 := lev_symm xs (b :: ys)
    have h2 := lev_symm (a :: xs) ys
    have h3 := lev_symm xs ys
    rw [h1, h2, h3]
    by_cases hab : a = b
    · subst hab; simp; omega
    · have hba : b ≠ a := fun h => hab h.symm
      simp [hab, hba]; omega
termination_by x y => x.length + y.length

theorem lev_len_diff_le {α : Type} [DecidableEq α] :
    ∀ (x y : List α), x.length ≤ y.length + lev x y ∧ y.length ≤ x.length + lev x y
  | [], y => by simp
  | x, [] => by simp
  | a :: xs, b :: ys => by
    rw [lev_cons_cons]
    have h1 := lev_len_diff_le xs (b :: ys)
    have h2 := lev_len_diff_le (a :: xs) ys
    have h3 := lev_len_diff_le xs ys
    simp only [List.length_cons] at h1 h2 ⊢
    split <;> omega
termination_by x y => x.length + y.length

theorem lev_le_sum_len {α : Type} [DecidableEq α] :
    ∀ (x y : List α), lev x y ≤ x.length + y.length
  | [], y => by simp
  | x, [] => by simp
  | a :: xs, b :: ys => by
    rw [lev_cons_cons]
    have h1 := lev_le_sum_len xs (b :: ys)
    simp only [List.length_cons] at h1 ⊢
    omega
termination_by x y => x.length + y.length

theorem lev_triangle {α : Type} [DecidableEq α] :
    ∀ (x y z : List α), lev x z ≤ lev x y + lev y z
  | [], y, z => by
    simp only [lev_nil_left]
    exact (lev_len_diff_le y z).2
  | x, [], z => by
    simp only [lev_nil_right, lev_nil_left]
    exact lev_le_sum_len x z
  | x, y, [] => by
    simp only [lev_nil_right]
    have h := (lev_len_diff_le x y).1
    omega
  | a :: xs, b :: ys, c :: zs => by
    have hxz_del : lev (a :: xs) (c :: zs) ≤ lev xs (c :: zs) + 1 := by
      rw [lev_cons_cons]; omega
    have hxz_ins : lev (a :: xs) (c :: zs) ≤ lev (a :: xs) zs + 1 := by
      rw [lev_cons_cons]; omega
    have hxz_sub : lev (a :: xs) (c :: zs) ≤ lev xs zs + (if a = c then 0 else 1) := by
      rw [lev_cons_cons]; omega
    have hxy := lev_cons_cons a b xs ys
    have hyz := lev_cons_cons b c ys zs
    have ih_d1 := lev_triangle xs (b :: ys) (c :: zs)
    have ih_i2 := lev_triangle (a :: xs) (b :: ys) zs
    have ih_id := lev_triangle (a :: xs) ys (c :: zs)
    have ih_is := lev_triangle (a :: xs) ys zs
    have ih_sd := lev_triangle xs ys (c :: zs)
    have ih_ss := lev_triangle xs ys zs
    have hcost : (if a = c then 0 else 1) ≤
        (if a = b then 0 else 1) + (if b = c then 0 else 1) := by
      split
      · omega
      · split <;> split <;> simp_all
    omega
termination_by x y z => x.length + y.length + z.length

theorem lev_append_compat {α : Type} [DecidableEq α] :
    ∀ (u₁ v₁ u₂ v₂ : List α), lev (u₁ ++ u₂) (v₁ ++ v₂) ≤ lev u₁ v₁ + lev u₂ v₂
  | [], [], u₂, v₂ => by simp
  | [], b :: vs, u₂, v₂ => by
    simp only [List.nil_append, List.cons_append, lev_nil_left, List.length_cons]
    have hstep : lev u₂ (b :: (vs ++ v₂)) ≤ lev u₂ (vs ++ v₂) + 1 := by
      cases u₂ with
      | nil => simp
      | cons x xs => rw [lev_cons_cons]; omega
    have ih := lev_append_compat [] vs u₂ v₂
    simp only [List.nil_append, lev_nil_left] at ih
    omega
  | a :: us, [], u₂, v₂ => by
    simp only [List.nil_append, List.cons_append, lev_nil_right, List.length_cons]
    have hstep : lev (a :: (us ++ u₂)) v₂ ≤ lev (us ++ u₂) v₂ + 1 := by
      cases v₂ with
      | nil => simp
      | cons y ys => rw [lev_cons_cons]; omega
    have ih := lev_append_compat us [] u₂ v₂
    simp only [List.nil_append, lev_nil_right] at ih
    omega
  | a :: us, b :: vs, u₂, v₂ => by
    simp only [List.cons_append]
    rw [lev_cons_cons a b (us ++ u₂) (vs ++ v₂), lev_cons_cons a b us vs]
    have ih1 := lev_append_compat us (b :: vs) u₂ v₂
    have ih2 := lev_append_compat (a :: us) vs u₂ v₂
    have ih3 := lev_append_compat us vs u₂ v₂
    simp only [List.cons_append] at ih1 ih2
    by_cases hab : a = b
    · simp only [hab, ↓reduceIte] at *; omega
    · simp only [hab, ↓reduceIte] at *; omega
termination_by u₁ v₁ _ _ => u₁.length + v₁.length

/-- Right-invariance: appending the same suffix `s` cannot increase edit distance. -/
theorem lev_right_invariance {α : Type} [DecidableEq α] (u v s : List α) :
    lev (u ++ s) (v ++ s) ≤ lev u v := by
  have h := lev_append_compat u v s s
  rw [lev_self] at h
  omega

theorem lev_cons_same {α : Type} [DecidableEq α] (a : α) (xs ys : List α) :
    lev (a :: xs) (a :: ys) = lev xs ys := by
  rw [lev_cons_cons]
  simp only [↓reduceIte, Nat.add_zero]
  have h1 : lev xs ys ≤ lev xs (a :: ys) + 1 := by
    have ht := lev_triangle xs (a :: ys) ys
    have hs : lev (a :: ys) ys ≤ 1 := by
      have h := lev_append_compat [a] [] ys ys
      simp [lev_self] at h
      exact h
    omega
  have h2 : lev xs ys ≤ lev (a :: xs) ys + 1 := by
    have ht := lev_triangle xs (a :: xs) ys
    have hs : lev xs (a :: xs) ≤ 1 := by
      have h := lev_append_compat [] [a] xs xs
      simp [lev_self] at h
      exact h
    omega
  omega

/-! ### 2. Edit-script splitting lemma -/

inductive OneEdit {α : Type} : List α → List α → Prop
  | del (a : α) (xs : List α) : OneEdit (a :: xs) xs
  | ins (a : α) (xs : List α) : OneEdit xs (a :: xs)
  | sub (a b : α) (xs : List α) : OneEdit (a :: xs) (b :: xs)
  | cons (c : α) {xs ys : List α} : OneEdit xs ys → OneEdit (c :: xs) (c :: ys)

inductive EditsWithin {α : Type} : Nat → List α → List α → Prop
  | refl (k : Nat) (x : List α) : EditsWithin k x x
  | step {k : Nat} {x y z : List α} : OneEdit x y → EditsWithin k y z → EditsWithin (k + 1) x z

theorem editsWithin_cons {α : Type} (c : α) {k : Nat} {x y : List α}
    (h : EditsWithin k x y) : EditsWithin k (c :: x) (c :: y) := by
  induction h with
  | refl k x => exact EditsWithin.refl k (c :: x)
  | step h1 _ ih => exact EditsWithin.step (OneEdit.cons c h1) ih

theorem oneEdit_lev_le_one {α : Type} [DecidableEq α] {x y : List α}
    (h : OneEdit x y) : lev x y ≤ 1 := by
  induction h with
  | del a xs =>
    have h1 := lev_append_compat [a] [] xs xs
    simp [lev_self] at h1
    exact h1
  | ins a xs =>
    have h1 := lev_append_compat [] [a] xs xs
    simp [lev_self] at h1
    exact h1
  | sub a b xs =>
    rw [lev_cons_cons, lev_self]
    split <;> omega
  | cons c _ ih =>
    rw [lev_cons_same]
    exact ih

theorem editsWithin_imp_lev_le {α : Type} [DecidableEq α] {k : Nat} {x y : List α}
    (h : EditsWithin k x y) : lev x y ≤ k := by
  induction h with
  | refl k x => rw [lev_self]; omega
  | @step _ x y z h1 _ ih =>
    have hle := oneEdit_lev_le_one h1
    have htri := lev_triangle x y z
    omega

theorem lev_le_imp_editsWithin {α : Type} [DecidableEq α] :
    ∀ (x y : List α) (k : Nat), lev x y ≤ k → EditsWithin k x y
  | [], [], k, _ => EditsWithin.refl k []
  | [], b :: ys, k, h => by
    simp only [lev_nil_left, List.length_cons] at h
    cases k with
    | zero => omega
    | succ m =>
      have ih := lev_le_imp_editsWithin [] ys m (by simp; omega)
      exact EditsWithin.step (OneEdit.ins b []) (editsWithin_cons b ih)
  | a :: xs, [], k, h => by
    simp only [lev_nil_right, List.length_cons] at h
    cases k with
    | zero => omega
    | succ m =>
      have ih := lev_le_imp_editsWithin xs [] m (by simp; omega)
      exact EditsWithin.step (OneEdit.del a xs) ih
  | a :: xs, b :: ys, k, h => by
    rw [lev_cons_cons] at h
    by_cases h1 : lev xs (b :: ys) + 1 ≤ k
    · cases k with
      | zero => omega
      | succ m =>
        have ih := lev_le_imp_editsWithin xs (b :: ys) m (by omega)
        exact EditsWithin.step (OneEdit.del a xs) ih
    · by_cases h2 : lev (a :: xs) ys + 1 ≤ k
      · cases k with
        | zero => omega
        | succ m =>
          have ih := lev_le_imp_editsWithin (a :: xs) ys m (by omega)
          exact EditsWithin.step (OneEdit.ins b (a :: xs)) (editsWithin_cons b ih)
      · have h3 : lev xs ys + (if a = b then 0 else 1) ≤ k := by omega
        by_cases hab : a = b
        · subst hab
          simp only [↓reduceIte, Nat.add_zero] at h3
          exact editsWithin_cons a (lev_le_imp_editsWithin xs ys k h3)
        · simp only [hab, ↓reduceIte] at h3
          cases k with
          | zero => omega
          | succ m =>
            have ih := lev_le_imp_editsWithin xs ys m (by omega)
            exact EditsWithin.step (OneEdit.sub a b xs) (editsWithin_cons b ih)
termination_by x y _ _ => x.length + y.length

/-- Any edit script of length `≤ a + b` splits at a midpoint `m`. -/
theorem editsWithin_split {α : Type} :
    ∀ (a b : Nat) {x z : List α},
      EditsWithin (a + b) x z → ∃ m, EditsWithin a x m ∧ EditsWithin b m z
  | 0, b, x, z, h => by
    simp only [Nat.zero_add] at h
    exact ⟨x, EditsWithin.refl 0 x, h⟩
  | a + 1, b, x, z, h => by
    have h' : EditsWithin ((a + b) + 1) x z := by
      have heq : a + 1 + b = (a + b) + 1 := by omega
      rwa [← heq]
    cases h' with
    | refl _ _ => exact ⟨x, EditsWithin.refl (a + 1) x, EditsWithin.refl b x⟩
    | step hxy hyz =>
      rcases editsWithin_split a b hyz with ⟨m, h1, h2⟩
      exact ⟨m, EditsWithin.step hxy h1, h2⟩

/-- Midpoint splitting for concrete `lev`: `lev x z ≤ a + b → ∃ m, lev x m ≤ a ∧ lev m z ≤ b`. -/
theorem lev_split {α : Type} [DecidableEq α] (a b : Nat) {x z : List α}
    (h : lev x z ≤ a + b) : ∃ m, lev x m ≤ a ∧ lev m z ≤ b := by
  have hew := lev_le_imp_editsWithin x z (a + b) h
  rcases editsWithin_split a b hew with ⟨m, h1, h2⟩
  exact ⟨m, editsWithin_imp_lev_le h1, editsWithin_imp_lev_le h2⟩

/-! ### 3. Sequence-Levenshtein distance `seqlev` -/

def minTakeRight {α : Type} [DecidableEq α] (a b : List α) : Nat → Nat
  | 0 => lev a []
  | j + 1 => min (lev a (b.take (j + 1))) (minTakeRight a b j)

def minTakeLeft {α : Type} [DecidableEq α] (a b : List α) : Nat → Nat
  | 0 => lev [] b
  | i + 1 => min (lev (a.take (i + 1)) b) (minTakeLeft a b i)

def seqlev {α : Type} [DecidableEq α] (a b : List α) : Nat :=
  min (minTakeRight a b b.length) (minTakeLeft a b a.length)

theorem minTakeRight_eq_minTakeLeft {α : Type} [DecidableEq α] (a b : List α) :
    ∀ k, minTakeRight a b k = minTakeLeft b a k
  | 0 => lev_symm a []
  | k + 1 => by
    simp only [minTakeRight, minTakeLeft]
    rw [lev_symm, minTakeRight_eq_minTakeLeft a b k]

theorem minTakeRight_le_iff {α : Type} [DecidableEq α] (a b : List α) (bound : Nat) :
    ∀ k, minTakeRight a b k ≤ bound ↔ ∃ j, j ≤ k ∧ lev a (b.take j) ≤ bound
  | 0 => by
    constructor
    · intro h; exact ⟨0, Nat.le_refl 0, by simpa [minTakeRight] using h⟩
    · rintro ⟨j, hj, hlev⟩
      have hj0 : j = 0 := by omega
      subst hj0
      simpa [minTakeRight] using hlev
  | k + 1 => by
    simp only [minTakeRight]
    constructor
    · intro h
      by_cases h1 : lev a (b.take (k + 1)) ≤ bound
      · exact ⟨k + 1, Nat.le_refl _, h1⟩
      · have h2 : minTakeRight a b k ≤ bound := by omega
        rcases (minTakeRight_le_iff a b bound k).mp h2 with ⟨j, hj, hlev⟩
        exact ⟨j, by omega, hlev⟩
    · rintro ⟨j, hj, hlev⟩
      by_cases hjk : j = k + 1
      · subst hjk; omega
      · have h2 : minTakeRight a b k ≤ bound :=
          (minTakeRight_le_iff a b bound k).mpr ⟨j, by omega, hlev⟩
        omega

theorem seqlev_le_iff {α : Type} [DecidableEq α] (a b : List α) (bound : Nat) :
    seqlev a b ≤ bound ↔
      (∃ j, j ≤ b.length ∧ lev a (b.take j) ≤ bound) ∨
      (∃ i, i ≤ a.length ∧ lev (a.take i) b ≤ bound) := by
  dsimp [seqlev]
  rw [← minTakeRight_eq_minTakeLeft b a a.length]
  constructor
  · intro h
    by_cases h1 : minTakeRight a b b.length ≤ bound
    · exact Or.inl ((minTakeRight_le_iff a b bound b.length).mp h1)
    · have h2 : minTakeRight b a a.length ≤ bound := by omega
      rcases (minTakeRight_le_iff b a bound a.length).mp h2 with ⟨i, hi, hlev⟩
      rw [lev_symm] at hlev
      exact Or.inr ⟨i, hi, hlev⟩
  · rintro (⟨j, hj, hlev⟩ | ⟨i, hi, hlev⟩)
    · have h1 := (minTakeRight_le_iff a b bound b.length).mpr ⟨j, hj, hlev⟩
      omega
    · rw [lev_symm] at hlev
      have h2 := (minTakeRight_le_iff b a bound a.length).mpr ⟨i, hi, hlev⟩
      omega

/-! ### 4. Theorem A: Necessity of `d_SL ≥ 2t + 1` (all `q, n, t`) -/

/-- Contrapositive core: `seqlev u v ≤ 2 * t` produces a full-read ambiguity
    via edit-script splitting and right-invariance (re-attaching the discarded suffix). -/
theorem seqlev_le_2t_imp_fullread_ambiguous {α : Type} [DecidableEq α]
    (t : Nat) (u v : List α) (hsl : seqlev u v ≤ 2 * t) :
    FullReadAmbiguous t lev u v := by
  rcases (seqlev_le_iff u v (2 * t)).mp hsl with ⟨j, _, hlev⟩ | ⟨i, _, hlev⟩
  · -- Case 1: `lev u (v.take j) ≤ 2 * t`
    have hsum : lev u (v.take j) ≤ t + t := by omega
    rcases lev_split t t hsum with ⟨m, hum, hmv1⟩
    refine ⟨m, m ++ v.drop j, v.drop j, [], hum, ?_, ?_⟩
    · have hri := lev_right_invariance (v.take j) m (v.drop j)
      rw [List.take_append_drop] at hri
      rw [lev_symm] at hmv1
      omega
    · simp
  · -- Case 2: `lev (u.take i) v ≤ 2 * t`
    have hsum : lev (u.take i) v ≤ t + t := by omega
    rcases lev_split t t hsum with ⟨m, hu1m, hmv⟩
    refine ⟨m ++ u.drop i, m, [], u.drop i, ?_, ?_, ?_⟩
    · have hri := lev_right_invariance (u.take i) m (u.drop i)
      rw [List.take_append_drop] at hri
      omega
    · rw [lev_symm]; exact hmv
    · simp

/-- Full-read necessity: no full-read ambiguity implies `d_SL(u, v) ≥ 2t + 1`. -/
theorem thm_fullread_necessity {α : Type} [DecidableEq α]
    (t : Nat) (u v : List α) (hUnamb : ¬ FullReadAmbiguous t lev u v) :
    seqlev u v ≥ 2 * t + 1 := by
  by_cases h : seqlev u v ≥ 2 * t + 1
  · exact h
  · exfalso
    exact hUnamb (seqlev_le_2t_imp_fullread_ambiguous t u v (by omega))

/-- Full-read ambiguity implies intersecting windowed read balls whenever a padding
    list of length `n` exists (in particular whenever `u.length = n`). -/
theorem fullread_ambiguous_imp_balls_intersect {α : Type} [DecidableEq α]
    (n t : Nat) (u v : List α) (hu : u.length = n)
    (hAmb : FullReadAmbiguous t lev u v) :
    ∃ p, ReadBall n t lev u p ∧ ReadBall n t lev v p := by
  rcases hAmb with ⟨xu, xv, zu, zv, hdu, hdv, heq⟩
  -- Use `u` itself as a length-`n` padding string (no extra `[Inhabited α]` assumption needed!)
  let p : List α := win n xu (zu ++ u)
  have hplen : p.length = n := by
    dsimp [p, win]
    rw [List.length_take]
    have hge : n ≤ (xu ++ (zu ++ u)).length := by
      simp [List.length_append, hu]; omega
    omega
  refine ⟨p, ⟨hplen, xu, zu ++ u, hdu, rfl⟩, ⟨hplen, xv, zv ++ u, hdv, ?_⟩⟩
  dsimp [p, win]
  rw [← List.append_assoc, ← List.append_assoc, heq]

/-- **Theorem A (Necessity of `d_SL ≥ 2t + 1` for all `q, n, t`, strictly one-way).**
    If `|u| = n` and the windowed read balls `B_t(u)` and `B_t(v)` are disjoint,
    then `d_SL(u, v) ≥ 2t + 1`.
    (Strictly one-way `→`: the converse fails at `q = 4, n = 5, t = 1` by Theorem 2.) -/
theorem thm_necessity {α : Type} [DecidableEq α]
    (n t : Nat) (u v : List α) (hu : u.length = n)
    (hDisj : ∀ p, ReadBall n t lev u p → ReadBall n t lev v p → False) :
    seqlev u v ≥ 2 * t + 1 := by
  apply thm_fullread_necessity t u v
  intro hAmb
  rcases fullread_ambiguous_imp_balls_intersect n t u v hu hAmb with ⟨p, hbu, hbv⟩
  exact hDisj p hbu hbv

/-- Corollary: Every window-decodable codebook of length-`n` codewords has
    minimum sequence-Levenshtein distance at least `2t + 1`. -/
theorem cor_window_decodable_imp_seqlev {α : Type} [DecidableEq α]
    (n t : Nat) (C : List α → Prop)
    (hLen : ∀ w, C w → w.length = n)
    (hDec : WindowDecodable C (ReadBall n t lev)) :
    ∀ u v, C u → C v → u ≠ v → seqlev u v ≥ 2 * t + 1 := by
  rcases hDec with ⟨D, hD⟩
  intro u v hu hv hne
  apply thm_necessity n t u v (hLen u hu)
  intro p hbu hbv
  have h1 := hD u p hu hbu
  have h2 := hD v p hv hbv
  rw [h1] at h2
  exact hne (Option.some.inj h2)

#print axioms lev_split
#print axioms thm_fullread_necessity
#print axioms thm_necessity
#print axioms cor_window_decodable_imp_seqlev

end SlCodes
