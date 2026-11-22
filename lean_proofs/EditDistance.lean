/-
  EditDistance.lean
  Concrete Levenshtein distance (`lev`), operational edit relation (`EditsWithin`),
  and sequence-Levenshtein distance (`seqlev`) in pure Lean 4 Core (zero dependencies).

  Proved here with zero `sorry`:
    1. Equivalence of computable DP `lev` and operational edit relation `EditsWithin`:
         `lev_le_iff_editsWithin : lev x y ≤ k ↔ EditsWithin k x y`.
    2. All 5 axioms of `SlCodes.EditMetric` for concrete `lev`:
         `lev_is_editMetric : EditMetric (lev (α := α))`.
    3. Concrete instantiation of Theorem B (`thm_4t1_sufficient_concrete`):
         `lev u v ≥ 4 * t + 1 → disjoint ReadBall n t lev` with zero abstract hypotheses.
    4. Exact prefix-minimization characterization and symmetry of `seqlev`.
-/

namespace SlCodes

/-! ### 1. Channel definitions (matching `WindowedChannel.lean`) -/

/-- Fixed length-`n` window extracted from `x ++ z`. -/
def win {α : Type} (n : Nat) (x z : List α) : List α :=
  (x ++ z).take n

/-- Read ball `B_t(w)` under distance `dL`. -/
def ReadBall {α : Type} (n t : Nat) (dL : List α → List α → Nat)
    (w p : List α) : Prop :=
  p.length = n ∧ ∃ x z : List α, dL w x ≤ t ∧ win n x z = p

/-- Abstract axioms of plain Levenshtein distance (identical to `WindowedChannel.lean`). -/
structure EditMetric {α : Type} (dL : List α → List α → Nat) : Prop where
  symm : ∀ x y, dL x y = dL y x
  triangle : ∀ x y z, dL x z ≤ dL x y + dL y z
  len_diff_le : ∀ x y, x.length ≤ y.length + dL x y ∧ y.length ≤ x.length + dL x y
  take_dist : ∀ (x : List α) (n : Nat), n ≤ x.length → dL x (x.take n) ≤ x.length - n
  append_dist : ∀ (x y : List α), dL x (x ++ y) ≤ y.length

/-- Metric Sandwich Lemma (as in `WindowedChannel.lean`). -/
theorem readball_within_2t {α : Type} {dL : List α → List α → Nat}
    (hM : EditMetric dL) (n t : Nat) (w p : List α)
    (hw : w.length = n) (hp : ReadBall n t dL w p) :
    dL w p ≤ 2 * t := by
  rcases hp with ⟨_, x, z, hwx, hwin⟩
  have hlen := hM.len_diff_le w x
  have hxp : dL x p ≤ t := by
    by_cases hge : n ≤ x.length
    · have htake : p = x.take n := by
        rw [← hwin]; dsimp [win]; rw [List.take_append_of_le_length hge]
      rw [htake]
      have h1 := hM.take_dist x n hge
      omega
    · have hlt : x.length ≤ n := by omega
      have hcat : p = x ++ z.take (n - x.length) := by
        rw [← hwin]; dsimp [win]; rw [List.take_append]
        have hxa : x.take n = x := List.take_of_length_le hlt
        rw [hxa]
      rw [hcat]
      have h1 := hM.append_dist x (z.take (n - x.length))
      have h2 : (z.take (n - x.length)).length ≤ n - x.length := by
        rw [List.length_take]; omega
      omega
  have htri := hM.triangle w x p
  omega

/-- Abstract Theorem B (as in `WindowedChannel.lean`). -/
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

/-! ### 2. Concrete Levenshtein distance `lev` -/

/-- Structural inner step for Levenshtein distance (enables kernel reduction via `decide`). -/
def levStep {α : Type} [DecidableEq α] (a : α) (xs : List α)
    (prev : List α → Nat) : List α → Nat
  | [] => xs.length + 1
  | b :: ys =>
    let cost := if a = b then 0 else 1
    min (min (prev (b :: ys) + 1) (levStep a xs prev ys + 1)) (prev ys + cost)

/-- Exact Levenshtein (edit) distance on `List α` (pure structural recursion, kernel-reducible). -/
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

/-- Axiom 1: Symmetry of `lev`. -/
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

/-- Axiom 3: Length difference is bounded by `lev`. -/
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

/-- Axiom 2: Triangle inequality for `lev`. -/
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

/-- Axiom 5: Appending `y` costs at most `y.length` edits. -/
theorem lev_append_dist {α : Type} [DecidableEq α] :
    ∀ (x y : List α), lev x (x ++ y) ≤ y.length
  | [], y => by simp
  | a :: xs, y => by
    simp only [List.cons_append]
    rw [lev_cons_cons]
    have ih := lev_append_dist xs y
    simp only [↓reduceIte, Nat.add_zero]
    omega

/-- Axiom 4: Truncating `x` to length `n ≤ x.length` costs at most `x.length - n` edits. -/
theorem lev_take_dist {α : Type} [DecidableEq α] (x : List α) (n : Nat) (_h : n ≤ x.length) :
    lev x (x.take n) ≤ x.length - n := by
  have hsplit : x.take n ++ x.drop n = x := List.take_append_drop n x
  have h1 : lev (x.take n) (x.take n ++ x.drop n) ≤ (x.drop n).length :=
    lev_append_dist (x.take n) (x.drop n)
  rw [hsplit, lev_symm, List.length_drop] at h1
  exact h1

/-- **Concrete `EditMetric` instance for `lev`.** -/
theorem lev_is_editMetric {α : Type} [DecidableEq α] :
    EditMetric (lev (α := α)) where
  symm := lev_symm
  triangle := lev_triangle
  len_diff_le := lev_len_diff_le
  take_dist := lev_take_dist
  append_dist := lev_append_dist

/-- **Concrete Theorem B (Sufficiency of `d_L ≥ 4t + 1`, zero abstract hypotheses).** -/
theorem thm_4t1_sufficient_concrete {α : Type} [DecidableEq α]
    (n t : Nat) (u v : List α)
    (hu : u.length = n) (hv : v.length = n)
    (hdist : lev u v ≥ 4 * t + 1) :
    ∀ p, ReadBall n t lev u p → ReadBall n t lev v p → False :=
  thm_4t1_sufficient lev_is_editMetric n t u v hu hv hdist

/-- Subadditivity of `lev` under list concatenation. -/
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

theorem lev_append_left_cancel {α : Type} [DecidableEq α] :
    ∀ (w x y : List α), lev (w ++ x) (w ++ y) = lev x y
  | [], x, y => by simp
  | a :: ws, x, y => by
    simp only [List.cons_append]
    rw [lev_cons_same, lev_append_left_cancel ws x y]

/-! ### 3. Operational edit relation `OneEdit` / `EditsWithin` and equivalence with `lev` -/

/-- A single edit operation (deletion, insertion, or substitution) at any position. -/
inductive OneEdit {α : Type} : List α → List α → Prop
  | del (a : α) (xs : List α) : OneEdit (a :: xs) xs
  | ins (a : α) (xs : List α) : OneEdit xs (a :: xs)
  | sub (a b : α) (xs : List α) : OneEdit (a :: xs) (b :: xs)
  | cons (c : α) {xs ys : List α} : OneEdit xs ys → OneEdit (c :: xs) (c :: ys)

/-- Reachability within at most `k` single-edit operations. -/
inductive EditsWithin {α : Type} : Nat → List α → List α → Prop
  | refl (k : Nat) (x : List α) : EditsWithin k x x
  | step {k : Nat} {x y z : List α} : OneEdit x y → EditsWithin k y z → EditsWithin (k + 1) x z

theorem editsWithin_mono {α : Type} {k₁ k₂ : Nat} {x y : List α}
    (h : EditsWithin k₁ x y) (hle : k₁ ≤ k₂) : EditsWithin k₂ x y := by
  induction h generalizing k₂ with
  | refl _ x => exact EditsWithin.refl k₂ x
  | step h1 _ ih =>
    cases k₂ with
    | zero => omega
    | succ m => exact EditsWithin.step h1 (ih (by omega))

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

/-- **Exact equivalence between computable `lev` and operational `EditsWithin`.** -/
theorem lev_le_iff_editsWithin {α : Type} [DecidableEq α] (k : Nat) (x y : List α) :
    lev x y ≤ k ↔ EditsWithin k x y :=
  ⟨lev_le_imp_editsWithin x y k, editsWithin_imp_lev_le⟩

/-! ### 4. Sequence-Levenshtein distance `seqlev` -/

/-- Minimum of `lev a (b.take j)` for `0 ≤ j ≤ jMax`. -/
def minTakeRight {α : Type} [DecidableEq α] (a b : List α) : Nat → Nat
  | 0 => lev a []
  | j + 1 => min (lev a (b.take (j + 1))) (minTakeRight a b j)

/-- Minimum of `lev (a.take i) b` for `0 ≤ i ≤ iMax`. -/
def minTakeLeft {α : Type} [DecidableEq α] (a b : List α) : Nat → Nat
  | 0 => lev [] b
  | i + 1 => min (lev (a.take (i + 1)) b) (minTakeLeft a b i)

/-- Sequence-Levenshtein distance `d_SL(a, b)` of Buschmann & Bystrykh (2013):
    the minimum of the final row and final column of the Levenshtein DP table. -/
def seqlev {α : Type} [DecidableEq α] (a b : List α) : Nat :=
  min (minTakeRight a b b.length) (minTakeLeft a b a.length)

theorem minTakeRight_eq_minTakeLeft {α : Type} [DecidableEq α] (a b : List α) :
    ∀ k, minTakeRight a b k = minTakeLeft b a k
  | 0 => lev_symm a []
  | k + 1 => by
    simp only [minTakeRight, minTakeLeft]
    rw [lev_symm, minTakeRight_eq_minTakeLeft a b k]

theorem seqlev_symm {α : Type} [DecidableEq α] (a b : List α) :
    seqlev a b = seqlev b a := by
  dsimp [seqlev]
  rw [minTakeRight_eq_minTakeLeft a b b.length, minTakeRight_eq_minTakeLeft b a a.length]
  omega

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

#print axioms lev_le_iff_editsWithin
#print axioms lev_is_editMetric
#print axioms thm_4t1_sufficient_concrete
#print axioms seqlev_symm
#print axioms seqlev_le_iff

end SlCodes
