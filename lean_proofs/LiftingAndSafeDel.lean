/-
  LiftingAndSafeDel.lean
  Machine-checked proofs of Disjoint-Alphabet Constant-Suffix Lifting
  (Theorem 11 / Theorem G and Theorem 15(1) / Lemma W.5.1 of `slcodes.tex`)
  and the Elementary Non-Asymptotic Safe-Deletion Bound
  (Theorem 17 / Theorem 2A: `r_safe(x) ≥ ⌈n / (h + 2)⌉` for all `h ≥ 2`)
  in pure Lean 4 Core (zero external dependencies, zero `sorry`).

  Proved here with zero `sorry`:
    1. `lev_reverse_eq` & `lev_append_right_cancel` (Foundational Lemma G.0):
         `lev x.reverse y.reverse = lev x y` and `lev (x ++ c) (y ++ c) = lev x y`.
    2. `lev_split_row` (Edit-Grid Row-Splitting Lemma):
         `∃ js ≤ v.length, lev u₁ (v.take js) + lev u₂ (v.drop js) ≤ lev (u₁ ++ u₂) v`.
    3. `thm_disjoint_alphabet_suffix_lift` (**Theorem 11 & Theorem 15(1)**):
         For ANY predicate `P : α → Bool` separating `B₁` (`P = true`, `|B₁| = t`) and
         `B₂` (`P = false`, `|B₂| = t + 1`), and any `x, y` of length `k` with `lev x y ≥ 2*t + 1`,
         `dbox t ((x ++ B₁) ++ B₂) ((y ++ B₁) ++ B₂) ≥ 2 * t + 1` and
         `ReadBall (k + 2*t + 1) t lev ((x ++ B₁) ++ B₂)` and
         `ReadBall (k + 2*t + 1) t lev ((y ++ B₁) ++ B₂)` are disjoint!
    4. `cor_unconstrained_suffix_lift_1t_0t1` (**Theorem 11 / Theorem G**):
         Specialization to `s_t = a^t ++ b^(t+1)` for any `a ≠ b`.
    5. `thm_safe_runs_mul_ge_length` & `thm_safe_runs_ge_ceil` (**Theorem 17 / Theorem 2A**):
         For every `h ≥ 2` and every `x : List α` with `maxrun x ≤ h`, the duplicate-free
         safe single-deletion ball `safeDel1Unique h x = {y ∈ D_1(x) : maxrun y ≤ h}` satisfies
         `x.length ≤ (safeDel1Unique h x).length * (h + 2)` and
         `⌈x.length / (h + 2)⌉ = (x.length + h + 1) / (h + 2) ≤ (safeDel1Unique h x).length`.
-/

namespace SlCodes

/-! ### 1. Core channel, edit-distance, `seqlev`, and `dbox` definitions -/

def win {α : Type} (n : Nat) (x z : List α) : List α :=
  (x ++ z).take n

def ReadBall {α : Type} (n t : Nat) (dL : List α → List α → Nat)
    (w p : List α) : Prop :=
  p.length = n ∧ ∃ x z : List α, dL w x ≤ t ∧ win n x z = p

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
  | a :: xs => by rw [lev_cons_cons, lev_self xs]; simp

theorem lev_symm {α : Type} [DecidableEq α] :
    ∀ (x y : List α), lev x y = lev y x
  | [], y => by simp
  | x, [] => by simp
  | a :: xs, b :: ys => by
    rw [lev_cons_cons, lev_cons_cons, lev_symm xs (b :: ys), lev_symm (a :: xs) ys, lev_symm xs ys]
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
    simp only [List.length_cons] at h1 ⊢; omega
termination_by x y => x.length + y.length

theorem lev_triangle {α : Type} [DecidableEq α] :
    ∀ (x y z : List α), lev x z ≤ lev x y + lev y z
  | [], y, z => by simp only [lev_nil_left]; exact (lev_len_diff_le y z).2
  | x, [], z => by simp only [lev_nil_right, lev_nil_left]; exact lev_le_sum_len x z
  | x, y, [] => by simp only [lev_nil_right]; have h := (lev_len_diff_le x y).1; omega
  | a :: xs, b :: ys, c :: zs => by
    have hxz_del : lev (a :: xs) (c :: zs) ≤ lev xs (c :: zs) + 1 := by rw [lev_cons_cons]; omega
    have hxz_ins : lev (a :: xs) (c :: zs) ≤ lev (a :: xs) zs + 1 := by rw [lev_cons_cons]; omega
    have hxz_sub : lev (a :: xs) (c :: zs) ≤ lev xs zs + (if a = c then 0 else 1) := by rw [lev_cons_cons]; omega
    have hxy := lev_cons_cons a b xs ys
    have hyz := lev_cons_cons b c ys zs
    have ih_d1 := lev_triangle xs (b :: ys) (c :: zs)
    have ih_i2 := lev_triangle (a :: xs) (b :: ys) zs
    have ih_id := lev_triangle (a :: xs) ys (c :: zs)
    have ih_is := lev_triangle (a :: xs) ys zs
    have ih_sd := lev_triangle xs ys (c :: zs)
    have ih_ss := lev_triangle xs ys zs
    have hcost : (if a = c then 0 else 1) ≤ (if a = b then 0 else 1) + (if b = c then 0 else 1) := by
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
    simp only [List.nil_append, lev_nil_left] at ih; omega
  | a :: us, [], u₂, v₂ => by
    simp only [List.nil_append, List.cons_append, lev_nil_right, List.length_cons]
    have hstep : lev (a :: (us ++ u₂)) v₂ ≤ lev (us ++ u₂) v₂ + 1 := by
      cases v₂ with
      | nil => simp
      | cons y ys => rw [lev_cons_cons]; omega
    have ih := lev_append_compat us [] u₂ v₂
    simp only [List.nil_append, lev_nil_right] at ih; omega
  | a :: us, b :: vs, u₂, v₂ => by
    simp only [List.cons_append]
    rw [lev_cons_cons a b (us ++ u₂) (vs ++ v₂), lev_cons_cons a b us vs]
    have ih1 := lev_append_compat us (b :: vs) u₂ v₂
    have ih2 := lev_append_compat (a :: us) vs u₂ v₂
    have ih3 := lev_append_compat us vs u₂ v₂
    simp only [List.cons_append] at ih1 ih2
    by_cases hab : a = b <;> simp only [hab, ↓reduceIte] at * <;> omega
termination_by u₁ v₁ _ _ => u₁.length + v₁.length

theorem lev_append_dist {α : Type} [DecidableEq α] (x y : List α) :
    lev x (x ++ y) ≤ y.length := by
  have h := lev_append_compat x x [] y
  simp [lev_self] at h; exact h

theorem lev_cons_same {α : Type} [DecidableEq α] (a : α) (xs ys : List α) :
    lev (a :: xs) (a :: ys) = lev xs ys := by
  rw [lev_cons_cons]
  simp only [↓reduceIte, Nat.add_zero]
  have h1 : lev xs ys ≤ lev xs (a :: ys) + 1 := by
    have ht := lev_triangle xs (a :: ys) ys
    have hs : lev (a :: ys) ys ≤ 1 := by
      have h := lev_append_compat [a] [] ys ys; simp [lev_self] at h; exact h
    omega
  have h2 : lev xs ys ≤ lev (a :: xs) ys + 1 := by
    have ht := lev_triangle xs (a :: xs) ys
    have hs : lev xs (a :: xs) ≤ 1 := by
      have h := lev_append_compat [] [a] xs xs; simp [lev_self] at h; exact h
    omega
  omega

theorem lev_append_left_cancel {α : Type} [DecidableEq α] :
    ∀ (w x y : List α), lev (w ++ x) (w ++ y) = lev x y
  | [], x, y => by simp
  | a :: ws, x, y => by
    simp only [List.cons_append, lev_cons_same]
    exact lev_append_left_cancel ws x y

theorem lev_cons_left_le {α : Type} [DecidableEq α] (a : α) (xs y : List α) :
    lev (a :: xs) y ≤ lev xs y + 1 := by
  have ht := lev_triangle (a :: xs) xs y
  have hs : lev (a :: xs) xs ≤ 1 := by
    have h := lev_append_compat [a] [] xs xs; simp [lev_self] at h; exact h
  omega

theorem lev_cons_right_le {α : Type} [DecidableEq α] (w : List α) (b : α) (zs : List α) :
    lev w (b :: zs) ≤ lev w zs + 1 := by
  rw [lev_symm, lev_symm w zs]
  exact lev_cons_left_le b zs w

theorem lev_prefix_restriction {α : Type} [DecidableEq α] :
    ∀ (a b : List α) (k : Nat), ∃ i, i ≤ a.length ∧ lev (a.take i) (b.take k) ≤ lev a b
  | _, _, 0 => ⟨0, Nat.zero_le _, by simp⟩
  | [], b, k + 1 => ⟨0, Nat.zero_le _, by simp [List.length_take]; omega⟩
  | x :: xs, [], k + 1 => ⟨0, Nat.zero_le _, by simp⟩
  | x :: xs, y :: ys, k + 1 => by
    rw [lev_cons_cons]
    by_cases h1 : lev xs (y :: ys) + 1 ≤
        min (min (lev xs (y :: ys) + 1) (lev (x :: xs) ys + 1))
            (lev xs ys + if x = y then 0 else 1)
    · rcases lev_prefix_restriction xs (y :: ys) (k + 1) with ⟨i, hi, hlev⟩
      refine ⟨i + 1, by simp; omega, ?_⟩
      simp only [List.take_succ_cons] at hlev ⊢
      rw [lev_cons_cons]
      omega
    · by_cases h2 : lev (x :: xs) ys + 1 ≤
          min (min (lev xs (y :: ys) + 1) (lev (x :: xs) ys + 1))
              (lev xs ys + if x = y then 0 else 1)
      · rcases lev_prefix_restriction (x :: xs) ys k with ⟨i, hi, hlev⟩
        refine ⟨i, hi, ?_⟩
        simp only [List.take_succ_cons]
        have hstep := lev_cons_right_le ((x :: xs).take i) y (ys.take k)
        omega
      · rcases lev_prefix_restriction xs ys k with ⟨i, hi, hlev⟩
        refine ⟨i + 1, by simp; omega, ?_⟩
        simp only [List.take_succ_cons]
        rw [lev_cons_cons]
        have hmin :
            min (min (lev (xs.take i) (y :: ys.take k) + 1) (lev (x :: xs.take i) (ys.take k) + 1))
                (lev (xs.take i) (ys.take k) + if x = y then 0 else 1) ≤
            lev (xs.take i) (ys.take k) + if x = y then 0 else 1 := Nat.min_le_right _ _
        omega
termination_by a b _ => a.length + b.length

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
  | k + 1 => by simp only [minTakeRight, minTakeLeft]; rw [lev_symm, minTakeRight_eq_minTakeLeft a b k]

theorem minTakeRight_le_iff {α : Type} [DecidableEq α] (a b : List α) (bound : Nat) :
    ∀ k, minTakeRight a b k ≤ bound ↔ ∃ j, j ≤ k ∧ lev a (b.take j) ≤ bound
  | 0 => by
    constructor
    · intro h; exact ⟨0, Nat.le_refl 0, by simpa [minTakeRight] using h⟩
    · rintro ⟨j, hj, hlev⟩
      have hj0 : j = 0 := by omega
      rw [hj0] at hlev
      simpa [minTakeRight] using hlev
  | k + 1 => by
    simp only [minTakeRight]
    constructor
    · intro h
      by_cases h1 : lev a (b.take (k + 1)) ≤ bound
      · exact ⟨k + 1, Nat.le_refl _, h1⟩
      · rcases (minTakeRight_le_iff a b bound k).mp (by omega) with ⟨j, hj, hlev⟩
        exact ⟨j, by omega, hlev⟩
    · rintro ⟨j, hj, hlev⟩
      by_cases hjk : j = k + 1
      · subst hjk; omega
      · have h2 := (minTakeRight_le_iff a b bound k).mpr ⟨j, by omega, hlev⟩; omega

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
    · rcases (minTakeRight_le_iff b a bound a.length).mp (by omega) with ⟨i, hi, hlev⟩
      rw [lev_symm] at hlev; exact Or.inr ⟨i, hi, hlev⟩
  · rintro (⟨j, hj, hlev⟩ | ⟨i, hi, hlev⟩)
    · have h1 := (minTakeRight_le_iff a b bound b.length).mpr ⟨j, hj, hlev⟩; omega
    · rw [lev_symm] at hlev
      have h2 := (minTakeRight_le_iff b a bound a.length).mpr ⟨i, hi, hlev⟩; omega

def minBoxRow {α : Type} [DecidableEq α] (ui v : List α) (lo : Nat) : Nat → Nat
  | 0 => lev ui (v.take lo)
  | k + 1 => min (lev ui (v.take (lo + k + 1))) (minBoxRow ui v lo k)

def minBox {α : Type} [DecidableEq α] (u v : List α) (lo : Nat) : Nat → Nat
  | 0 => minBoxRow (u.take lo) v lo (v.length - lo)
  | k + 1 => min (minBoxRow (u.take (lo + k + 1)) v lo (v.length - lo)) (minBox u v lo k)

def dbox {α : Type} [DecidableEq α] (t : Nat) (u v : List α) : Nat :=
  let lo := u.length - t
  min (seqlev u v) (minBox u v lo (u.length - lo))

theorem minBoxRow_le_iff {α : Type} [DecidableEq α] (ui v : List α) (lo bound : Nat) :
    ∀ k, minBoxRow ui v lo k ≤ bound ↔ ∃ j, lo ≤ j ∧ j ≤ lo + k ∧ lev ui (v.take j) ≤ bound
  | 0 => by
    simp only [minBoxRow, Nat.add_zero]
    constructor
    · intro h; exact ⟨lo, Nat.le_refl _, Nat.le_refl _, h⟩
    · rintro ⟨j, h1, h2, hlev⟩
      have hj : j = lo := by omega
      rw [hj] at hlev
      exact hlev
  | k + 1 => by
    simp only [minBoxRow]
    constructor
    · intro h
      by_cases h1 : lev ui (v.take (lo + k + 1)) ≤ bound
      · exact ⟨lo + k + 1, by omega, by omega, h1⟩
      · rcases (minBoxRow_le_iff ui v lo bound k).mp (by omega) with ⟨j, hj1, hj2, hlev⟩
        exact ⟨j, hj1, by omega, hlev⟩
    · rintro ⟨j, hj1, hj2, hlev⟩
      by_cases hjk : j = lo + k + 1
      · subst hjk; omega
      · have h2 := (minBoxRow_le_iff ui v lo bound k).mpr ⟨j, hj1, by omega, hlev⟩; omega

theorem minBox_le_iff {α : Type} [DecidableEq α] (u v : List α) (lo bound : Nat) (hlo_v : lo ≤ v.length) :
    ∀ k, minBox u v lo k ≤ bound ↔
      ∃ i j, lo ≤ i ∧ i ≤ lo + k ∧ lo ≤ j ∧ j ≤ v.length ∧ lev (u.take i) (v.take j) ≤ bound
  | 0 => by
    simp only [minBox, Nat.add_zero]
    rw [minBoxRow_le_iff]
    have hv : lo + (v.length - lo) = v.length := by omega
    rw [hv]
    constructor
    · rintro ⟨j, hj1, hj2, hlev⟩; exact ⟨lo, j, Nat.le_refl _, Nat.le_refl _, hj1, hj2, hlev⟩
    · rintro ⟨i, j, hi1, hi2, hj1, hj2, hlev⟩
      have hi : i = lo := by omega
      rw [hi] at hlev
      exact ⟨j, hj1, hj2, hlev⟩
  | k + 1 => by
    simp only [minBox]
    have hv : lo + (v.length - lo) = v.length := by omega
    constructor
    · intro h
      by_cases h1 : minBoxRow (u.take (lo + k + 1)) v lo (v.length - lo) ≤ bound
      · rcases (minBoxRow_le_iff (u.take (lo + k + 1)) v lo bound (v.length - lo)).mp h1 with ⟨j, hj1, hj2, hlev⟩
        exact ⟨lo + k + 1, j, by omega, by omega, hj1, by omega, hlev⟩
      · rcases (minBox_le_iff u v lo bound hlo_v k).mp (by omega) with ⟨i, j, hi1, hi2, hj1, hj2, hlev⟩
        exact ⟨i, j, hi1, by omega, hj1, hj2, hlev⟩
    · rintro ⟨i, j, hi1, hi2, hj1, hj2, hlev⟩
      by_cases hik : i = lo + k + 1
      · subst hik
        have h1 := (minBoxRow_le_iff (u.take (lo + k + 1)) v lo bound (v.length - lo)).mpr
          ⟨j, hj1, by omega, hlev⟩
        omega
      · have h2 := (minBox_le_iff u v lo bound hlo_v k).mpr ⟨i, j, hi1, by omega, hj1, hj2, hlev⟩
        omega

theorem dbox_le_iff {α : Type} [DecidableEq α]
    (n t bound : Nat) (u v : List α) (hu : u.length = n) (hv : v.length = n) :
    dbox t u v ≤ bound ↔
      seqlev u v ≤ bound ∨
      ∃ i j, n - t ≤ i ∧ i ≤ n ∧ n - t ≤ j ∧ j ≤ n ∧ lev (u.take i) (v.take j) ≤ bound := by
  dsimp [dbox]
  rw [hu]
  have hlo_v : n - t ≤ v.length := by omega
  constructor
  · intro h
    by_cases h1 : seqlev u v ≤ bound
    · exact Or.inl h1
    · have h2 : minBox u v (n - t) (n - (n - t)) ≤ bound := by omega
      rcases (minBox_le_iff u v (n - t) bound hlo_v (n - (n - t))).mp h2 with ⟨i, j, hi1, hi2, hj1, hj2, hlev⟩
      exact Or.inr ⟨i, j, hi1, by omega, hj1, by omega, hlev⟩
  · rintro (h1 | ⟨i, j, hi1, hi2, hj1, hj2, hlev⟩)
    · omega
    · have h2 := (minBox_le_iff u v (n - t) bound hlo_v (n - (n - t))).mpr
        ⟨i, j, hi1, by omega, hj1, by omega, hlev⟩
      omega

private theorem dbox_sufficient_aux {α : Type} [DecidableEq α]
    (n t : Nat) (u v : List α) (hu : u.length = n) (hv : v.length = n)
    (hbox : dbox t u v ≥ 2 * t + 1) :
    ∀ p, ReadBall n t lev u p → ReadBall n t lev v p → False := by
  intro p ⟨hp, xu, zu, hxu, hwin_u⟩ ⟨_, xv, zv, hxv, hwin_v⟩
  by_cases hle_u : xu.length ≤ n
  · have htake_u : p.take xu.length = xu := by
      rw [← hwin_u]; dsimp [win]
      rw [List.take_take, Nat.min_eq_left hle_u,
          List.take_append_of_le_length (Nat.le_refl _),
          List.take_of_length_le (Nat.le_refl _)]
    by_cases hle_v : xv.length ≤ n
    · have htake_v : p.take xv.length = xv := by
        rw [← hwin_v]; dsimp [win]
        rw [List.take_take, Nat.min_eq_left hle_v,
            List.take_append_of_le_length (Nat.le_refl _),
            List.take_of_length_le (Nat.le_refl _)]
      by_cases huv_len : xu.length ≤ xv.length
      · rcases lev_prefix_restriction v xv xu.length with ⟨j, hj, hsub⟩
        have hxv_xu : xv.take xu.length = xu := by
          rw [← htake_v, List.take_take, Nat.min_eq_left huv_len, htake_u]
        rw [hxv_xu, lev_symm] at hsub
        have ht := lev_triangle u xu (v.take j)
        have hsl := (seqlev_le_iff u v (2 * t)).mpr (Or.inl ⟨j, hj, by omega⟩)
        have hdb := (dbox_le_iff n t (2 * t) u v hu hv).mpr (Or.inl hsl)
        omega
      · rcases lev_prefix_restriction u xu xv.length with ⟨i, hi, hsub⟩
        have hxu_xv : xu.take xv.length = xv := by
          rw [← htake_u, List.take_take, Nat.min_eq_left (by omega), htake_v]
        rw [hxu_xv] at hsub
        rw [lev_symm v xv] at hxv
        have ht := lev_triangle (u.take i) xv v
        have hsl := (seqlev_le_iff u v (2 * t)).mpr (Or.inr ⟨i, hi, by omega⟩)
        have hdb := (dbox_le_iff n t (2 * t) u v hu hv).mpr (Or.inl hsl)
        omega
    · have hpxv : p = xv.take n := by
        rw [← hwin_v]; dsimp [win]; rw [List.take_append_of_le_length (by omega)]
      have hxu_xv : xu = xv.take xu.length := by
        calc xu = p.take xu.length := htake_u.symm
          _ = (xv.take n).take xu.length := by rw [hpxv]
          _ = xv.take xu.length := by rw [List.take_take, Nat.min_eq_left hle_u]
      rcases lev_prefix_restriction v xv xu.length with ⟨j, hj, hsub⟩
      rw [← hxu_xv, lev_symm] at hsub
      have ht := lev_triangle u xu (v.take j)
      have hsl := (seqlev_le_iff u v (2 * t)).mpr (Or.inl ⟨j, hj, by omega⟩)
      have hdb := (dbox_le_iff n t (2 * t) u v hu hv).mpr (Or.inl hsl)
      omega
  · have hpxu : p = xu.take n := by
      rw [← hwin_u]; dsimp [win]; rw [List.take_append_of_le_length (by omega)]
    by_cases hle_v : xv.length ≤ n
    · have htake_v : p.take xv.length = xv := by
        rw [← hwin_v]; dsimp [win]
        rw [List.take_take, Nat.min_eq_left hle_v,
            List.take_append_of_le_length (Nat.le_refl _),
            List.take_of_length_le (Nat.le_refl _)]
      have hxv_xu : xv = xu.take xv.length := by
        calc xv = p.take xv.length := htake_v.symm
          _ = (xu.take n).take xv.length := by rw [hpxu]
          _ = xu.take xv.length := by rw [List.take_take, Nat.min_eq_left hle_v]
      rcases lev_prefix_restriction u xu xv.length with ⟨i, hi, hsub⟩
      rw [← hxv_xu] at hsub
      rw [lev_symm v xv] at hxv
      have ht := lev_triangle (u.take i) xv v
      have hsl := (seqlev_le_iff u v (2 * t)).mpr (Or.inr ⟨i, hi, by omega⟩)
      have hdb := (dbox_le_iff n t (2 * t) u v hu hv).mpr (Or.inl hsl)
      omega
    · have hpxv : p = xv.take n := by
        rw [← hwin_v]; dsimp [win]; rw [List.take_append_of_le_length (by omega)]
      rcases lev_prefix_restriction u xu n with ⟨i, hi, hiu⟩
      rcases lev_prefix_restriction v xv n with ⟨j, hj, hjv⟩
      rw [← hpxu] at hiu
      rw [← hpxv] at hjv
      have hlen_u := (lev_len_diff_le (u.take i) p).2
      have hlen_v := (lev_len_diff_le (v.take j) p).2
      rw [List.length_take, Nat.min_eq_left hi, hp] at hlen_u
      rw [List.length_take, Nat.min_eq_left hj, hp] at hlen_v
      have hi_lo : n - t ≤ i := by omega
      have hj_lo : n - t ≤ j := by omega
      rw [lev_symm] at hjv
      have ht := lev_triangle (u.take i) p (v.take j)
      have hdb := (dbox_le_iff n t (2 * t) u v hu hv).mpr
        (Or.inr ⟨i, j, hi_lo, by omega, hj_lo, by omega, by omega⟩)
      omega

/-! ### 2. Reversal Invariance & Exact Right-Cancellation (`Lemma G.0`) -/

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

theorem lev_le_imp_editsWithin {α : Type} [DecidableEq α] :
    ∀ (x y : List α) (k : Nat), lev x y ≤ k → EditsWithin k x y
  | [], [], k, _ => EditsWithin.refl k []
  | [], b :: ys, k, h => by
    simp only [lev_nil_left, List.length_cons] at h
    cases k with
    | zero => omega
    | succ m =>
      exact EditsWithin.step (OneEdit.ins b [])
        (editsWithin_cons b (lev_le_imp_editsWithin [] ys m (by simp; omega)))
  | a :: xs, [], k, h => by
    simp only [lev_nil_right, List.length_cons] at h
    cases k with
    | zero => omega
    | succ m =>
      exact EditsWithin.step (OneEdit.del a xs) (lev_le_imp_editsWithin xs [] m (by simp; omega))
  | a :: xs, b :: ys, k, h => by
    rw [lev_cons_cons] at h
    by_cases h1 : lev xs (b :: ys) + 1 ≤ k
    · cases k with
      | zero => omega
      | succ m => exact EditsWithin.step (OneEdit.del a xs) (lev_le_imp_editsWithin xs (b :: ys) m (by omega))
    · by_cases h2 : lev (a :: xs) ys + 1 ≤ k
      · cases k with
        | zero => omega
        | succ m =>
          exact EditsWithin.step (OneEdit.ins b (a :: xs))
            (editsWithin_cons b (lev_le_imp_editsWithin (a :: xs) ys m (by omega)))
      · have h3 : lev xs ys + (if a = b then 0 else 1) ≤ k := by omega
        by_cases hab : a = b
        · subst hab; simp only [↓reduceIte, Nat.add_zero] at h3
          exact editsWithin_cons a (lev_le_imp_editsWithin xs ys k h3)
        · simp only [hab, ↓reduceIte] at h3
          cases k with
          | zero => omega
          | succ m =>
            exact EditsWithin.step (OneEdit.sub a b xs)
              (editsWithin_cons b (lev_le_imp_editsWithin xs ys m (by omega)))
termination_by x y _ _ => x.length + y.length

theorem oneEdit_reverse_lev_le_one {α : Type} [DecidableEq α] {x y : List α}
    (h : OneEdit x y) : lev x.reverse y.reverse ≤ 1 := by
  induction h with
  | del a xs =>
    simp only [List.reverse_cons]
    have h1 := lev_append_compat xs.reverse xs.reverse [a] []
    simp [lev_self] at h1; exact h1
  | ins a xs =>
    simp only [List.reverse_cons]
    have h1 := lev_append_compat xs.reverse xs.reverse [] [a]
    simp [lev_self] at h1; exact h1
  | sub a b xs =>
    simp only [List.reverse_cons]
    have h1 := lev_append_compat xs.reverse xs.reverse [a] [b]
    have h2 : lev [a] [b] ≤ 1 := by rw [lev_cons_cons]; simp; split <;> omega
    rw [lev_self] at h1; omega
  | @cons c xs ys _ ih =>
    simp only [List.reverse_cons]
    have h1 := lev_append_compat xs.reverse ys.reverse [c] [c]
    rw [lev_self] at h1; omega

theorem editsWithin_reverse_lev_le {α : Type} [DecidableEq α] {k : Nat} {x y : List α}
    (h : EditsWithin k x y) : lev x.reverse y.reverse ≤ k := by
  induction h with
  | refl k x => rw [lev_self]; omega
  | @step _ x y z h1 _ ih =>
    have hle := oneEdit_reverse_lev_le_one h1
    have htri := lev_triangle x.reverse y.reverse z.reverse
    omega

theorem lev_reverse_eq {α : Type} [DecidableEq α] (x y : List α) :
    lev x.reverse y.reverse = lev x y := by
  apply Nat.le_antisymm
  · exact editsWithin_reverse_lev_le (lev_le_imp_editsWithin x y (lev x y) (Nat.le_refl _))
  · have h := editsWithin_reverse_lev_le
      (lev_le_imp_editsWithin x.reverse y.reverse (lev x.reverse y.reverse) (Nat.le_refl _))
    simpa [List.reverse_reverse] using h

/-- **Exact Right-Cancellation for `lev` (`Lemma G.0`):** `lev (x ++ c) (y ++ c) = lev x y`. -/
theorem lev_append_right_cancel {α : Type} [DecidableEq α] (x y c : List α) :
    lev (x ++ c) (y ++ c) = lev x y := by
  rw [← lev_reverse_eq (x ++ c) (y ++ c), List.reverse_append, List.reverse_append,
      lev_append_left_cancel, lev_reverse_eq]

/-! ### 3. Edit-Grid Row-Splitting Lemma & Predicate-Count Difference -/

/-- **Edit-Grid Row-Splitting Lemma (`lev_split_row`):**
    Any optimal alignment of `(u₁ ++ u₂, v)` crosses row `|u₁|` at some column `js ≤ |v|`. -/
theorem lev_split_row {α : Type} [DecidableEq α] :
    ∀ (u₁ u₂ v : List α), ∃ js, js ≤ v.length ∧ lev u₁ (v.take js) + lev u₂ (v.drop js) ≤ lev (u₁ ++ u₂) v
  | [], u₂, v => ⟨0, Nat.zero_le _, by simp⟩
  | a :: us, u₂, [] => ⟨0, Nat.zero_le _, by simp [List.length_append]; omega⟩
  | a :: us, u₂, b :: vs => by
    simp only [List.cons_append]
    rw [lev_cons_cons]
    by_cases h1 : lev (us ++ u₂) (b :: vs) + 1 ≤
        min (min (lev (us ++ u₂) (b :: vs) + 1) (lev (a :: (us ++ u₂)) vs + 1))
            (lev (us ++ u₂) vs + if a = b then 0 else 1)
    · rcases lev_split_row us u₂ (b :: vs) with ⟨js, hjs, hlev⟩
      refine ⟨js, hjs, ?_⟩
      have hstep := lev_cons_left_le a us ((b :: vs).take js)
      omega
    · by_cases h2 : lev (a :: (us ++ u₂)) vs + 1 ≤
          min (min (lev (us ++ u₂) (b :: vs) + 1) (lev (a :: (us ++ u₂)) vs + 1))
              (lev (us ++ u₂) vs + if a = b then 0 else 1)
      · rcases lev_split_row (a :: us) u₂ vs with ⟨js, hjs, hlev⟩
        refine ⟨js + 1, by simp; omega, ?_⟩
        simp only [List.cons_append] at hlev
        simp only [List.take_succ_cons, List.drop_succ_cons]
        have hstep := lev_cons_right_le (a :: us) b (vs.take js)
        omega
      · rcases lev_split_row us u₂ vs with ⟨js, hjs, hlev⟩
        refine ⟨js + 1, by simp; omega, ?_⟩
        simp only [List.take_succ_cons, List.drop_succ_cons]
        have hmin : lev (a :: us) (b :: vs.take js) ≤ lev us (vs.take js) + (if a = b then 0 else 1) := by
          rw [lev_cons_cons]
          exact Nat.min_le_right _ _
        omega
termination_by u₁ _ v => u₁.length + v.length

def countPred {α : Type} (P : α → Bool) : List α → Nat
  | [] => 0
  | x :: xs => (if P x then 1 else 0) + countPred P xs

theorem countPred_le_length {α : Type} (P : α → Bool) :
    ∀ (x : List α), countPred P x ≤ x.length
  | [] => by simp [countPred]
  | a :: xs => by
    simp only [countPred, List.length_cons]
    have ih := countPred_le_length P xs
    split <;> omega

theorem countPred_append {α : Type} (P : α → Bool) :
    ∀ (x y : List α), countPred P (x ++ y) = countPred P x + countPred P y
  | [], y => by simp [countPred]
  | a :: xs, y => by simp only [List.cons_append, countPred, countPred_append P xs y]; omega

theorem countPred_eq_length {α : Type} (P : α → Bool) :
    ∀ (x : List α), (∀ c ∈ x, P c = true) → countPred P x = x.length
  | [], _ => rfl
  | a :: xs, hall => by
    simp only [countPred, List.length_cons]
    have ha : P a = true := hall a (by simp)
    have hxs := countPred_eq_length P xs (fun c hc => hall c (by simp [hc]))
    rw [ha, hxs]; simp; omega

theorem countPred_eq_zero {α : Type} (P : α → Bool) :
    ∀ (x : List α), (∀ c ∈ x, P c = false) → countPred P x = 0
  | [], _ => rfl
  | a :: xs, hall => by
    simp only [countPred]
    have ha : P a = false := hall a (by simp)
    have hxs := countPred_eq_zero P xs (fun c hc => hall c (by simp [hc]))
    simp [ha, hxs]

theorem countPred_take_of_true {α : Type} (P : α → Bool) {x : List α}
    (hall : ∀ c ∈ x, P c = true) (k : Nat) : countPred P (x.take k) = (x.take k).length :=
  countPred_eq_length P _ (fun c hc => hall c (List.mem_of_mem_take hc))

theorem countPred_take_of_false {α : Type} (P : α → Bool) {x : List α}
    (hall : ∀ c ∈ x, P c = false) (k : Nat) : countPred P (x.take k) = 0 :=
  countPred_eq_zero P _ (fun c hc => hall c (List.mem_of_mem_take hc))

theorem countPred_diff_le_lev {α : Type} [DecidableEq α] (P : α → Bool) :
    ∀ (x y : List α), countPred P x ≤ countPred P y + lev x y
  | [], y => by simp [countPred]
  | x, [] => by simp only [countPred, lev_nil_right, Nat.zero_add]; exact countPred_le_length P x
  | a :: xs, b :: ys => by
    have hc1 := lev_cons_cons a b xs ys
    have h1 := countPred_diff_le_lev P xs (b :: ys)
    have h2 := countPred_diff_le_lev P (a :: xs) ys
    have h3 := countPred_diff_le_lev P xs ys
    simp only [countPred] at h1 h2 ⊢
    by_cases hab : a = b
    · subst hab
      simp only [↓reduceIte, Nat.add_zero] at hc1
      cases hpa : P a <;> simp only [hpa, Bool.false_eq_true, ↓reduceIte] at h1 h2 ⊢ <;> omega
    · simp only [hab, ↓reduceIte] at hc1
      cases hpa : P a <;> cases hpb : P b <;>
        simp only [hpa, hpb, Bool.false_eq_true, ↓reduceIte] at h1 h2 ⊢ <;> omega
termination_by x y => x.length + y.length

/-! ### 4. Theorem 11 & Theorem 15(1): Universal Disjoint-Alphabet Constant-Suffix Lifting -/

theorem lev_disjoint_suffix_prefix_ge {α : Type} [DecidableEq α]
    (P : α → Bool) (k t : Nat) (x y B₁ B₂ : List α)
    (hx : x.length = k) (hy : y.length = k)
    (hB₁ : B₁.length = t) (hB₂ : B₂.length = t + 1)
    (hP₁ : ∀ c ∈ B₁, P c = true) (hP₂ : ∀ c ∈ B₂, P c = false)
    (hdist : lev x y ≥ 2 * t + 1)
    (a j : Nat) (ha : a ≤ t + 1) (hj : j ≤ k + 2 * t + 1)
    (hmode : a = t + 1 ∨ (k + t ≤ j ∧ j ≤ k + t + a)) :
    lev ((x ++ B₁) ++ B₂.take a) (((y ++ B₁) ++ B₂).take j) ≥ 2 * t + 1 := by
  let V := ((y ++ B₁) ++ B₂).take j
  change lev ((x ++ B₁) ++ B₂.take a) V ≥ 2 * t + 1
  have hV_len : V.length = j := by
    dsimp [V]; rw [List.length_take, List.length_append, List.length_append, hy, hB₁, hB₂]
    omega
  by_cases hjk : j ≤ k
  · rcases hmode with rfl | ⟨hkj, _⟩
    · have hlen := (lev_len_diff_le ((x ++ B₁) ++ B₂.take (t + 1)) V).1
      rw [List.length_append, List.length_append, hx, hB₁, List.length_take, hB₂,
          Nat.min_self, hV_len] at hlen
      omega
    · have ht0 : t = 0 := by omega
      subst ht0
      have hj_eq : j = k := by omega
      subst hj_eq
      have hB1_nil : B₁ = [] := List.eq_nil_of_length_eq_zero hB₁
      subst hB1_nil
      have hV_eq : V = y := by
        dsimp [V]
        rw [List.append_nil, List.take_append_of_le_length (by omega),
            List.take_of_length_le (by omega)]
      rw [hV_eq, List.append_nil]
      rcases lev_split_row x (B₂.take a) y with ⟨js, hjs, hsp⟩
      by_cases hjsk : js = j
      · subst hjsk
        rw [List.take_of_length_le (by omega), List.drop_eq_nil_of_le (by omega)] at hsp
        omega
      · have hlen1 := (lev_len_diff_le x (y.take js)).1
        rw [hx, List.length_take, Nat.min_eq_left hjs] at hlen1
        omega
  · rcases lev_split_row (x ++ B₁) (B₂.take a) V with ⟨js, hjs_V, hsp⟩
    rw [hV_len] at hjs_V
    have hV_take : V.take js = ((y ++ B₁) ++ B₂).take js := by
      dsimp [V]; rw [List.take_take, Nat.min_eq_left hjs_V]
    have hV_split : V.take js ++ V.drop js = V := List.take_append_drop js V
    by_cases hjs_kt : k + t ≤ js
    · -- Subcase 1: `k + t ≤ js ≤ j`
      have hV_js : V.take js = (y ++ B₁) ++ B₂.take (js - (k + t)) := by
        rw [hV_take, List.take_append]
        have hlen_yb1 : (y ++ B₁).length = k + t := by rw [List.length_append, hy, hB₁]
        rw [hlen_yb1, List.take_of_length_le (by omega)]
      have hpref_cost : lev (x ++ B₁) (V.take js) + (js - (k + t)) ≥ lev x y := by
        rw [hV_js]
        have ht := lev_triangle (x ++ B₁) ((y ++ B₁) ++ B₂.take (js - (k + t))) (y ++ B₁)
        have happ := lev_append_dist (y ++ B₁) (B₂.take (js - (k + t)))
        rw [lev_symm (y ++ B₁) _] at happ
        have hlen_tk : (B₂.take (js - (k + t))).length ≤ js - (k + t) := List.length_take_le _ _
        rw [lev_append_right_cancel x y B₁] at ht
        omega
      have ha_len : (B₂.take a).length = a := by rw [List.length_take, hB₂, Nat.min_eq_left ha]
      have hdrop_len : (V.drop js).length = j - js := by rw [List.length_drop, hV_len]
      have hsuf_len := (lev_len_diff_le (B₂.take a) (V.drop js)).1
      rw [ha_len, hdrop_len] at hsuf_len
      rcases hmode with rfl | ⟨_, hja⟩
      · omega
      · omega
    · by_cases hjs_k : k ≤ js
      · -- Subcase 2: `k ≤ js < k + t`
        have hV_js : V.take js = y ++ B₁.take (js - k) := by
          rw [hV_take, List.take_append_of_le_length (by rw [List.length_append, hy, hB₁]; omega),
              List.take_append, hy, List.take_of_length_le (by omega)]
        have hpref_cost : lev (x ++ B₁) (V.take js) + (k + t - js) ≥ lev x y := by
          rw [hV_js]
          have hB1_split : y ++ B₁ = (y ++ B₁.take (js - k)) ++ B₁.drop (js - k) := by
            rw [List.append_assoc, List.take_append_drop]
          have ht := lev_triangle (x ++ B₁) (y ++ B₁.take (js - k)) (y ++ B₁)
          have happ := lev_append_dist (y ++ B₁.take (js - k)) (B₁.drop (js - k))
          rw [← hB1_split] at happ
          have hdrop_b1 : (B₁.drop (js - k)).length = k + t - js := by
            rw [List.length_drop, hB₁]; omega
          rw [lev_append_right_cancel x y B₁] at ht
          omega
        by_cases hj_kt : k + t ≤ j
        · -- Sub-branch 2a: `k + t ≤ j` (`countPred P` conservation)
          have hV_eq : V = (y ++ B₁) ++ B₂.take (j - (k + t)) := by
            dsimp [V]; rw [List.take_append]
            have hlen_yb1 : (y ++ B₁).length = k + t := by rw [List.length_append, hy, hB₁]
            rw [hlen_yb1, List.take_of_length_le (by omega)]
          have hcV : countPred P V = countPred P y + t := by
            rw [hV_eq, countPred_append, countPred_append, countPred_eq_length P B₁ hP₁, hB₁,
                countPred_take_of_false P hP₂]
            omega
          have hcV_take : countPred P (V.take js) = countPred P y + (js - k) := by
            rw [hV_js, countPred_append, countPred_take_of_true P hP₁, List.length_take, hB₁,
                Nat.min_eq_left (by omega)]
          have hc_sum := countPred_append P (V.take js) (V.drop js)
          rw [hV_split, hcV, hcV_take] at hc_sum
          have hcB2 : countPred P (B₂.take a) = 0 := countPred_take_of_false P hP₂ a
          have hcdiff := countPred_diff_le_lev P (V.drop js) (B₂.take a)
          rw [hcB2, lev_symm] at hcdiff
          omega
        · -- Sub-branch 2b: `j < k + t` (`a = t + 1`, `countPred (!P ·)` conservation)
          rcases hmode with rfl | ⟨hkj, _⟩
          · let Q : α → Bool := fun c => !P c
            have hQ₁ : ∀ c ∈ B₁, Q c = false := by
              intro c hc; dsimp [Q]; rw [hP₁ c hc]; rfl
            have hQ₂ : ∀ c ∈ B₂, Q c = true := by
              intro c hc; dsimp [Q]; rw [hP₂ c hc]; rfl
            have hV_eq : V = y ++ B₁.take (j - k) := by
              dsimp [V]
              rw [List.take_append_of_le_length (by rw [List.length_append, hy, hB₁]; omega),
                  List.take_append, hy, List.take_of_length_le (by omega)]
            have hcV : countPred Q V = countPred Q y := by
              rw [hV_eq, countPred_append, countPred_take_of_false Q hQ₁]; omega
            have hcV_take : countPred Q (V.take js) = countPred Q y := by
              rw [hV_js, countPred_append, countPred_take_of_false Q hQ₁]; omega
            have hc_sum := countPred_append Q (V.take js) (V.drop js)
            rw [hV_split, hcV, hcV_take] at hc_sum
            have hcB2 : countPred Q (B₂.take (t + 1)) = t + 1 := by
              rw [countPred_take_of_true Q hQ₂, List.length_take, hB₂, Nat.min_self]
            have hcdiff := countPred_diff_le_lev Q (B₂.take (t + 1)) (V.drop js)
            rw [hcB2] at hcdiff
            omega
          · omega
      · -- Subcase 3: `js < k`
        have hV_js : V.take js = y.take js := by
          rw [hV_take, List.take_append_of_le_length (by rw [List.length_append, hy, hB₁]; omega),
              List.take_append_of_le_length (by rw [hy]; omega)]
        rw [hV_js] at hsp
        have hpref_len := (lev_len_diff_le (x ++ B₁) (y.take js)).1
        rw [List.length_append, hx, hB₁, List.length_take, hy,
            Nat.min_eq_left (by omega)] at hpref_len
        by_cases hj_kt : k + t ≤ j
        · -- Sub-branch 3a: `k + t ≤ j` (`countPred P` conservation)
          have hV_eq : V = (y ++ B₁) ++ B₂.take (j - (k + t)) := by
            dsimp [V]; rw [List.take_append]
            have hlen_yb1 : (y ++ B₁).length = k + t := by rw [List.length_append, hy, hB₁]
            rw [hlen_yb1, List.take_of_length_le (by omega)]
          have hcV : countPred P V = countPred P y + t := by
            rw [hV_eq, countPred_append, countPred_append, countPred_eq_length P B₁ hP₁, hB₁,
                countPred_take_of_false P hP₂]
            omega
          have hy_split : y.take js ++ y.drop js = y := List.take_append_drop js y
          have hcy_sum := countPred_append P (y.take js) (y.drop js)
          rw [hy_split] at hcy_sum
          have hc_sum := countPred_append P (V.take js) (V.drop js)
          rw [hV_split, hcV, hV_js] at hc_sum
          have hcB2 : countPred P (B₂.take a) = 0 := countPred_take_of_false P hP₂ a
          have hcdiff := countPred_diff_le_lev P (V.drop js) (B₂.take a)
          rw [hcB2, lev_symm] at hcdiff
          omega
        · -- Sub-branch 3b: `j < k + t` (`a = t + 1`, `countPred (!P ·)` conservation)
          rcases hmode with rfl | ⟨hkj, _⟩
          · let Q : α → Bool := fun c => !P c
            have hQ₁ : ∀ c ∈ B₁, Q c = false := by
              intro c hc; dsimp [Q]; rw [hP₁ c hc]; rfl
            have hQ₂ : ∀ c ∈ B₂, Q c = true := by
              intro c hc; dsimp [Q]; rw [hP₂ c hc]; rfl
            have hV_eq : V = y ++ B₁.take (j - k) := by
              dsimp [V]
              rw [List.take_append_of_le_length (by rw [List.length_append, hy, hB₁]; omega),
                  List.take_append, hy, List.take_of_length_le (by omega)]
            have hcV : countPred Q V = countPred Q y := by
              rw [hV_eq, countPred_append, countPred_take_of_false Q hQ₁]; omega
            have hy_split : y.take js ++ y.drop js = y := List.take_append_drop js y
            have hcy_sum := countPred_append Q (y.take js) (y.drop js)
            rw [hy_split] at hcy_sum
            have hcy_drop : countPred Q (y.drop js) ≤ k - js := by
              have hle := countPred_le_length Q (y.drop js)
              rw [List.length_drop, hy] at hle; exact hle
            have hc_sum := countPred_append Q (V.take js) (V.drop js)
            rw [hV_split, hcV, hV_js] at hc_sum
            have hcB2 : countPred Q (B₂.take (t + 1)) = t + 1 := by
              rw [countPred_take_of_true Q hQ₂, List.length_take, hB₂, Nat.min_self]
            have hcdiff := countPred_diff_le_lev Q (B₂.take (t + 1)) (V.drop js)
            rw [hcB2] at hcdiff
            omega
          · omega

/-- **Theorem 11 & Theorem 15(1) (Universal Disjoint-Alphabet Constant-Suffix Lifting):**
    For ANY predicate `P : α → Bool` separating `B₁` (`|B₁| = t`, `P = true`) and
    `B₂` (`|B₂| = t + 1`, `P = false`), appending `s_t = B₁ ++ B₂` of length `2t + 1`
    lifts ANY pair `x, y` of length `k` with `lev x y ≥ 2t + 1` to
    `dbox t ((x ++ B₁) ++ B₂) ((y ++ B₁) ++ B₂) ≥ 2t + 1`, hence disjoint `ReadBall`s. -/
theorem thm_disjoint_alphabet_suffix_lift {α : Type} [DecidableEq α]
    (P : α → Bool) (k t : Nat) (x y B₁ B₂ : List α)
    (hx : x.length = k) (hy : y.length = k)
    (hB₁ : B₁.length = t) (hB₂ : B₂.length = t + 1)
    (hP₁ : ∀ c ∈ B₁, P c = true) (hP₂ : ∀ c ∈ B₂, P c = false)
    (hdist : lev x y ≥ 2 * t + 1) :
    let u := (x ++ B₁) ++ B₂
    let v := (y ++ B₁) ++ B₂
    let n := k + 2 * t + 1
    dbox t u v ≥ 2 * t + 1 ∧
    (∀ p, ReadBall n t lev u p → ReadBall n t lev v p → False) := by
  intro u v n
  have hu : u.length = n := by dsimp [u, n]; rw [List.length_append, List.length_append, hx, hB₁, hB₂]; omega
  have hv : v.length = n := by dsimp [v, n]; rw [List.length_append, List.length_append, hy, hB₁, hB₂]; omega
  have hdist_yx : lev y x ≥ 2 * t + 1 := by rw [lev_symm]; exact hdist
  have hB2_full : B₂.take (t + 1) = B₂ := by rw [← hB₂, List.take_of_length_le (Nat.le_refl _)]
  have hdbox : dbox t u v ≥ 2 * t + 1 := by
    by_cases hge : dbox t u v ≥ 2 * t + 1
    · exact hge
    · exfalso
      rcases (dbox_le_iff n t (2 * t) u v hu hv).mp (by omega) with
        hsl | ⟨i, j, hi1, hi2, hj1, hj2, hlev⟩
      · rcases (seqlev_le_iff u v (2 * t)).mp hsl with ⟨j, hj, hlev⟩ | ⟨i, hi, hlev⟩
        · rw [hv] at hj
          have hcore := lev_disjoint_suffix_prefix_ge P k t x y B₁ B₂ hx hy hB₁ hB₂ hP₁ hP₂ hdist
            (t + 1) j (Nat.le_refl _) hj (Or.inl rfl)
          rw [hB2_full] at hcore
          dsimp [u, v] at hlev
          omega
        · rw [hu] at hi
          rw [lev_symm] at hlev
          have hcore := lev_disjoint_suffix_prefix_ge P k t y x B₁ B₂ hy hx hB₁ hB₂ hP₁ hP₂ hdist_yx
            (t + 1) i (Nat.le_refl _) hi (Or.inl rfl)
          rw [hB2_full] at hcore
          dsimp [u, v] at hlev
          omega
      · by_cases hji : j ≤ i
        · have hu_i : u.take i = (x ++ B₁) ++ B₂.take (i - (k + t)) := by
            dsimp [u]; rw [List.take_append]
            have hlen_xb1 : (x ++ B₁).length = k + t := by rw [List.length_append, hx, hB₁]
            rw [hlen_xb1, List.take_of_length_le (by omega)]
          have hcore := lev_disjoint_suffix_prefix_ge P k t x y B₁ B₂ hx hy hB₁ hB₂ hP₁ hP₂ hdist
            (i - (k + t)) j (by omega) (by omega) (Or.inr ⟨by omega, by omega⟩)
          rw [hu_i] at hlev
          dsimp [v] at hlev
          omega
        · rw [lev_symm] at hlev
          have hv_j : v.take j = (y ++ B₁) ++ B₂.take (j - (k + t)) := by
            dsimp [v]; rw [List.take_append]
            have hlen_yb1 : (y ++ B₁).length = k + t := by rw [List.length_append, hy, hB₁]
            rw [hlen_yb1, List.take_of_length_le (by omega)]
          have hcore := lev_disjoint_suffix_prefix_ge P k t y x B₁ B₂ hy hx hB₁ hB₂ hP₁ hP₂ hdist_yx
            (j - (k + t)) i (by omega) (by omega) (Or.inr ⟨by omega, by omega⟩)
          rw [hv_j] at hlev
          dsimp [u] at hlev
          omega
  exact ⟨hdbox, dbox_sufficient_aux n t u v hu hv hdbox⟩

/-- **Corollary (`thm:suffix-lift` / Theorem 11):**
    For any two distinct symbols `a ≠ b`, the universal suffix `s_t = a^t ++ b^(t+1)`
    lifts any classical Levenshtein code of distance `≥ 2t + 1` to a windowed edit code. -/
theorem cor_unconstrained_suffix_lift_1t_0t1 {α : Type} [DecidableEq α]
    (a b : α) (hab : a ≠ b) (k t : Nat) (x y : List α)
    (hx : x.length = k) (hy : y.length = k)
    (hdist : lev x y ≥ 2 * t + 1) :
    let B₁ := List.replicate t a
    let B₂ := List.replicate (t + 1) b
    dbox t ((x ++ B₁) ++ B₂) ((y ++ B₁) ++ B₂) ≥ 2 * t + 1 ∧
    (∀ p, ReadBall (k + 2 * t + 1) t lev ((x ++ B₁) ++ B₂) p →
          ReadBall (k + 2 * t + 1) t lev ((y ++ B₁) ++ B₂) p → False) := by
  refine thm_disjoint_alphabet_suffix_lift (fun c => decide (c = a)) k t x y
    (List.replicate t a) (List.replicate (t + 1) b) hx hy
    List.length_replicate List.length_replicate ?_ ?_ hdist
  · intro c hc
    have hca : c = a := List.eq_of_mem_replicate hc
    simp [hca]
  · intro c hc
    have hcb : c = b := List.eq_of_mem_replicate hc
    subst hcb
    simp [hab.symm]

/-! ### 5. Theorem 17 (`thm:safe-elem` / Theorem 2A): `r_safe(x) ≥ ⌈n / (h + 2)⌉` for `h ≥ 2` -/

def headRun {α : Type} [DecidableEq α] (a : α) : List α → Nat
  | [] => 0
  | b :: xs => if a = b then headRun a xs + 1 else 0

def maxrun {α : Type} [DecidableEq α] : List α → Nat
  | [] => 0
  | a :: xs => max (headRun a xs + 1) (maxrun xs)

inductive Del1 {α : Type} : List α → List α → Prop
  | here (a : α) (xs : List α) : Del1 (a :: xs) xs
  | there (a : α) {xs ys : List α} : Del1 xs ys → Del1 (a :: xs) (a :: ys)

def del1Unique {α : Type} [DecidableEq α] : List α → List (List α)
  | [] => []
  | [_] => [[]]
  | a :: b :: xs =>
    if a = b then
      (del1Unique (b :: xs)).map (a :: ·)
    else
      (b :: xs) :: (del1Unique (b :: xs)).map (a :: ·)

/-- Duplicate-free safe single-deletion ball `D_1^(h)(x) = {y ∈ D_1(x) : maxrun y ≤ h}`. -/
def safeDel1Unique {α : Type} [DecidableEq α] (h : Nat) (x : List α) : List (List α) :=
  (del1Unique x).filter (fun y => decide (maxrun y ≤ h))

inductive NoDup {α : Type} : List α → Prop
  | nil : NoDup []
  | cons {a : α} {xs : List α} : a ∉ xs → NoDup xs → NoDup (a :: xs)

theorem mem_del1Unique_iff {α : Type} [DecidableEq α] :
    ∀ (x y : List α), y ∈ del1Unique x ↔ Del1 x y
  | [], y => by
    simp only [del1Unique, List.not_mem_nil, false_iff]
    intro h; cases h
  | [a], y => by
    simp only [del1Unique, List.mem_singleton]
    constructor
    · rintro rfl; exact Del1.here a []
    · intro h
      cases h with
      | here _ _ => rfl
      | there _ h' => cases h'
  | a :: b :: xs, y => by
    simp only [del1Unique]
    by_cases hab : a = b
    · subst hab
      simp only [↓reduceIte, List.mem_map]
      constructor
      · rintro ⟨ys, hys, rfl⟩
        exact Del1.there a ((mem_del1Unique_iff (a :: xs) ys).mp hys)
      · intro h
        cases h with
        | here _ _ =>
          refine ⟨xs, (mem_del1Unique_iff (a :: xs) xs).mpr (Del1.here a xs), rfl⟩
        | there _ h' =>
          exact ⟨_, (mem_del1Unique_iff (a :: xs) _).mpr h', rfl⟩
    · simp only [hab, ↓reduceIte, List.mem_cons, List.mem_map]
      constructor
      · rintro (rfl | ⟨ys, hys, rfl⟩)
        · exact Del1.here a (b :: xs)
        · exact Del1.there a ((mem_del1Unique_iff (b :: xs) ys).mp hys)
      · intro h
        cases h with
        | here _ _ => exact Or.inl rfl
        | there _ h' =>
          exact Or.inr ⟨_, (mem_del1Unique_iff (b :: xs) _).mpr h', rfl⟩

theorem noDup_map_cons {α : Type} (a : α) {L : List (List α)} (h : NoDup L) :
    NoDup (L.map (a :: ·)) := by
  induction h with
  | nil => exact NoDup.nil
  | @cons x xs hnot _ ih =>
    apply NoDup.cons
    · intro hmem
      rcases List.mem_map.mp hmem with ⟨y, hy, heq⟩
      have hxy : y = x := (List.cons.inj heq).2
      subst hxy
      exact hnot hy
    · exact ih

theorem del1Unique_noDup {α : Type} [DecidableEq α] :
    ∀ (x : List α), NoDup (del1Unique x)
  | [] => NoDup.nil
  | [_] => NoDup.cons (by simp) NoDup.nil
  | a :: b :: xs => by
    simp only [del1Unique]
    by_cases hab : a = b
    · simp only [hab, ↓reduceIte]
      exact noDup_map_cons b (del1Unique_noDup (b :: xs))
    · simp only [hab, ↓reduceIte]
      apply NoDup.cons
      · intro hmem
        rcases List.mem_map.mp hmem with ⟨y, _, heq⟩
        exact hab (List.cons.inj heq).1
      · exact noDup_map_cons a (del1Unique_noDup (b :: xs))

theorem noDup_filter {α : Type} (p : α → Bool) :
    ∀ {L : List α}, NoDup L → NoDup (L.filter p)
  | [], _ => NoDup.nil
  | a :: xs, NoDup.cons hnot hxs => by
    simp only [List.filter]
    cases p a with
    | false => exact noDup_filter p hxs
    | true =>
      apply NoDup.cons
      · intro hmem
        exact hnot (List.mem_filter.mp hmem).1
      · exact noDup_filter p hxs

theorem safeDel1Unique_spec {α : Type} [DecidableEq α] (h : Nat) (x : List α) :
    NoDup (safeDel1Unique h x) ∧
    ∀ y, y ∈ safeDel1Unique h x ↔ Del1 x y ∧ maxrun y ≤ h := by
  refine ⟨noDup_filter _ (del1Unique_noDup x), ?_⟩
  intro y
  dsimp [safeDel1Unique]
  rw [List.mem_filter, mem_del1Unique_iff]
  simp

private def removeOne {α : Type} [DecidableEq α] (a : α) : List α → List α
  | [] => []
  | b :: bs => if a = b then bs else b :: removeOne a bs

private theorem removeOne_length {α : Type} [DecidableEq α] (a : α) :
    ∀ {B : List α}, a ∈ B → (removeOne a B).length + 1 = B.length
  | [], h => by cases h
  | b :: bs, h => by
    simp only [removeOne]
    by_cases hab : a = b
    · simp [hab]
    · simp only [hab, ↓reduceIte, List.length_cons]
      rcases List.mem_cons.mp h with rfl | hbs
      · exact absurd rfl hab
      · have ih := removeOne_length a hbs
        omega

private theorem mem_removeOne_of_ne {α : Type} [DecidableEq α] {a x : α} :
    ∀ {B : List α}, x ∈ B → x ≠ a → x ∈ removeOne a B
  | [], h, _ => by cases h
  | b :: bs, h, hne => by
    simp only [removeOne]
    by_cases hab : a = b
    · subst hab
      simp only [↓reduceIte]
      rcases List.mem_cons.mp h with rfl | hbs
      · exact absurd rfl hne
      · exact hbs
    · simp only [hab, ↓reduceIte, List.mem_cons]
      rcases List.mem_cons.mp h with rfl | hbs
      · exact Or.inl rfl
      · exact Or.inr (mem_removeOne_of_ne hbs hne)

private theorem noDup_length_le_of_subset {α : Type} [DecidableEq α] :
    ∀ {A B : List α}, NoDup A → (∀ x ∈ A, x ∈ B) → A.length ≤ B.length
  | [], _, _, _ => Nat.zero_le _
  | a :: xs, B, NoDup.cons hnot hxs, hsub => by
    have haB : a ∈ B := hsub a (by simp)
    have hlen := removeOne_length a haB
    have ih := noDup_length_le_of_subset hxs (B := removeOne a B) (fun x hx =>
      mem_removeOne_of_ne (hsub x (by simp [hx])) (fun hxa => by subst hxa; exact hnot hx))
    simp only [List.length_cons]
    omega

/-! #### Run-length encoding (`rle`), good-run charging, and safe-deletion construction -/

def rle {α : Type} [DecidableEq α] : List α → List (α × Nat)
  | [] => []
  | a :: xs =>
    match rle xs with
    | [] => [(a, 1)]
    | (b, k) :: rest => if a = b then (a, k + 1) :: rest else (a, 1) :: (b, k) :: rest

def expand {α : Type} : List (α × Nat) → List α
  | [] => []
  | (a, k) :: rest => List.replicate k a ++ expand rest

def sumLen {α : Type} : List (α × Nat) → Nat
  | [] => 0
  | (_, k) :: rest => k + sumLen rest

def NotHeadSym {α : Type} (a : α) : List α → Prop
  | [] => True
  | b :: _ => a ≠ b

inductive ValidRLE {α : Type} (h : Nat) : List (α × Nat) → Prop
  | nil : ValidRLE h []
  | cons (a : α) (k : Nat) (rest : List (α × Nat)) :
      1 ≤ k → k ≤ h →
      (∀ b m rest', rest = (b, m) :: rest' → a ≠ b) →
      ValidRLE h rest →
      ValidRLE h ((a, k) :: rest)

private theorem expand_length {α : Type} :
    ∀ (rs : List (α × Nat)), (expand rs).length = sumLen rs
  | [] => rfl
  | (a, k) :: rest => by
    simp [expand, sumLen, List.length_append, List.length_replicate, expand_length rest]

private theorem expand_rle {α : Type} [DecidableEq α] :
    ∀ (x : List α), expand (rle x) = x
  | [] => rfl
  | a :: xs => by
    have ih := expand_rle xs
    simp only [rle]
    cases hr : rle xs with
    | nil =>
      rw [hr] at ih
      simp [expand] at ih ⊢
      exact ih
    | cons bk rest =>
      rcases bk with ⟨b, k⟩
      rw [hr] at ih
      by_cases hab : a = b
      · subst hab
        simp only [↓reduceIte, expand, List.replicate_succ, List.cons_append]
        rw [← ih]; rfl
      · simp only [hab, ↓reduceIte, expand, List.replicate_succ, List.replicate_zero,
                   List.nil_append, List.cons_append]
        rw [← ih]; rfl

private theorem headRun_replicate_append {α : Type} [DecidableEq α] (a : α) {rest : List α}
    (hnot : NotHeadSym a rest) :
    ∀ k, headRun a (List.replicate k a ++ rest) = k
  | 0 => by
    simp only [List.replicate_zero, List.nil_append]
    cases rest with
    | nil => rfl
    | cons b bs =>
      have hab : a ≠ b := hnot
      simp [headRun, hab]
  | k + 1 => by
    simp only [List.replicate_succ, List.cons_append, headRun, ↓reduceIte]
    rw [headRun_replicate_append a hnot k]

private theorem maxrun_replicate_append {α : Type} [DecidableEq α] (a : α) {rest : List α}
    (hnot : NotHeadSym a rest) :
    ∀ k, maxrun (List.replicate k a ++ rest) = max k (maxrun rest)
  | 0 => by simp
  | k + 1 => by
    simp only [List.replicate_succ, List.cons_append, maxrun]
    rw [headRun_replicate_append a hnot k, maxrun_replicate_append a hnot k]
    omega

private theorem validRLE_notHeadSym_expand {α : Type} {h : Nat} {a : α} {rest : List (α × Nat)}
    (hv : ValidRLE h rest) (hne : ∀ b m rest', rest = (b, m) :: rest' → a ≠ b) :
    NotHeadSym a (expand rest) := by
  cases hv with
  | nil => trivial
  | cons b m rest' hm1 _ _ _ =>
    cases m with
    | zero => omega
    | succ m' =>
      simp only [expand, List.replicate_succ, List.cons_append, NotHeadSym]
      exact hne b (m' + 1) rest' rfl

private theorem validRLE_maxrun_le {α : Type} [DecidableEq α] {h : Nat} :
    ∀ {rs : List (α × Nat)}, ValidRLE h rs → maxrun (expand rs) ≤ h
  | [], ValidRLE.nil => by simp [expand, maxrun]
  | (a, k) :: rest, ValidRLE.cons _ _ _ _ hkh hne hv => by
    simp only [expand]
    have hnot := validRLE_notHeadSym_expand hv hne
    rw [maxrun_replicate_append a hnot k]
    have ih := validRLE_maxrun_le hv
    omega

private theorem rle_valid {α : Type} [DecidableEq α] (h : Nat) :
    ∀ (x : List α), maxrun x ≤ h → ValidRLE h (rle x)
  | [], _ => ValidRLE.nil
  | a :: xs, hmax => by
    simp only [maxrun] at hmax
    have hxs_max : maxrun xs ≤ h := by omega
    have hhead_le : headRun a xs + 1 ≤ h := by omega
    have ih := rle_valid h xs hxs_max
    simp only [rle]
    cases hr : rle xs with
    | nil =>
      exact ValidRLE.cons a 1 [] (by omega) (by omega) (by intro _ _ _ h'; cases h') ValidRLE.nil
    | cons bm rest =>
      rcases bm with ⟨b, m⟩
      rw [hr] at ih
      cases ih with
      | cons _ _ _ hm1 hmh hne hv_rest =>
        by_cases hab : a = b
        · subst hab
          simp only [↓reduceIte]
          have hxs_eq : xs = List.replicate m a ++ expand rest := by
            have hex := expand_rle xs
            rw [hr] at hex
            simpa [expand] using hex.symm
          have hnot := validRLE_notHeadSym_expand hv_rest hne
          rw [hxs_eq, headRun_replicate_append a hnot m] at hhead_le
          exact ValidRLE.cons a (m + 1) rest (by omega) hhead_le hne hv_rest
        · simp only [hab, ↓reduceIte]
          refine ValidRLE.cons a 1 ((b, m) :: rest) (by omega) (by omega) ?_
            (ValidRLE.cons b m rest hm1 hmh hne hv_rest)
          intro c r rest' heq
          injection heq with hpair _
          injection hpair with hbc _
          subst hbc
          exact hab

/-- A run at the head of `rs` is bad iff its length is `1`, it has a left neighbor `(a, k)`
    and a right neighbor `(c, r)` with `a = c`, and `k + r > h`. -/
def isBadHead {α : Type} [DecidableEq α] (h : Nat) :
    Option (α × Nat) → List (α × Nat) → Bool
  | none, _ => false
  | some _, [] => false
  | some _, [_] => false
  | some (a, k), (_, m) :: (c, r) :: _ => decide (m = 1 ∧ a = c ∧ h < k + r)

def goodCountAux {α : Type} [DecidableEq α] (h : Nat) :
    Option (α × Nat) → List (α × Nat) → Nat
  | _, [] => 0
  | prev, x :: rest =>
    (if isBadHead h prev (x :: rest) then 0 else 1) + goodCountAux h (some x) rest

def goodDels {α : Type} [DecidableEq α] (h : Nat) :
    Option (α × Nat) → List (α × Nat) → List (List α)
  | _, [] => []
  | prev, (b, m) :: rest =>
    let tailDels := (goodDels h (some (b, m)) rest).map (List.replicate m b ++ ·)
    if isBadHead h prev ((b, m) :: rest) then
      tailDels
    else
      (List.replicate (m - 1) b ++ expand rest) :: tailDels

private theorem goodDels_length {α : Type} [DecidableEq α] (h : Nat) :
    ∀ (prev : Option (α × Nat)) (rs : List (α × Nat)),
      (goodDels h prev rs).length = goodCountAux h prev rs
  | _, [] => rfl
  | prev, (b, m) :: rest => by
    simp only [goodDels, goodCountAux]
    cases isBadHead h prev ((b, m) :: rest) <;>
      simp [List.length_map, goodDels_length h (some (b, m)) rest] <;> omega

private theorem noDup_map_append {α : Type} (p : List α) {L : List (List α)} (h : NoDup L) :
    NoDup (L.map (p ++ ·)) := by
  induction h with
  | nil => exact NoDup.nil
  | @cons x xs hnot _ ih =>
    apply NoDup.cons
    · intro hmem
      rcases List.mem_map.mp hmem with ⟨y, hy, heq⟩
      have hxy : y = x := List.append_cancel_left heq
      subst hxy
      exact hnot hy
    · exact ih

private theorem replicate_eq_append_cons {α : Type} (b : α) :
    ∀ {m : Nat} (_hm : 1 ≤ m) (z : List α),
      List.replicate m b ++ z = List.replicate (m - 1) b ++ (b :: z)
  | 0, hm, _ => by omega
  | 1, _, z => by simp
  | k + 2, _, z => by
    have ih := replicate_eq_append_cons b (m := k + 1) (by omega) z
    simpa [List.replicate_succ, List.cons_append] using congrArg (b :: ·) ih

private theorem goodDels_noDup {α : Type} [DecidableEq α] (h : Nat) :
    ∀ {rs : List (α × Nat)}, ValidRLE h rs → ∀ prev, NoDup (goodDels h prev rs)
  | [], _, _ => NoDup.nil
  | (b, m) :: rest, ValidRLE.cons _ _ _ hm1 _ hne hv, prev => by
    simp only [goodDels]
    have ih := noDup_map_append (List.replicate m b) (goodDels_noDup h hv (some (b, m)))
    cases isBadHead h prev ((b, m) :: rest) with
    | true => exact ih
    | false =>
      apply NoDup.cons _ ih
      intro hmem
      rcases List.mem_map.mp hmem with ⟨z, _, heq⟩
      rw [replicate_eq_append_cons b hm1 z] at heq
      have hexp : b :: z = expand rest := List.append_cancel_left heq
      have hnot := validRLE_notHeadSym_expand hv hne
      rw [← hexp] at hnot
      exact hnot rfl

private theorem del1_append_left {α : Type} :
    ∀ (p : List α) {u v : List α}, Del1 u v → Del1 (p ++ u) (p ++ v)
  | [], _, _, h => h
  | a :: ps, _, _, h => Del1.there a (del1_append_left ps h)

private theorem goodDels_del1 {α : Type} [DecidableEq α] (h : Nat) :
    ∀ {rs : List (α × Nat)}, ValidRLE h rs →
      ∀ prev y, y ∈ goodDels h prev rs → Del1 (expand rs) y
  | [], _, _, _, hy => by cases hy
  | (b, m) :: rest, ValidRLE.cons _ _ _ hm1 _ _ hv, prev, y, hy => by
    simp only [goodDels, expand] at hy ⊢
    cases hbad : isBadHead h prev ((b, m) :: rest) <;> rw [hbad] at hy
    · simp only [Bool.false_eq_true, ↓reduceIte, List.mem_cons, List.mem_map] at hy
      rcases hy with rfl | ⟨z, hz, rfl⟩
      · rw [replicate_eq_append_cons b hm1 (expand rest)]
        exact del1_append_left (List.replicate (m - 1) b) (Del1.here b (expand rest))
      · exact del1_append_left (List.replicate m b) (goodDels_del1 h hv (some (b, m)) z hz)
    · simp only [↓reduceIte, List.mem_map] at hy
      rcases hy with ⟨z, hz, rfl⟩
      exact del1_append_left (List.replicate m b) (goodDels_del1 h hv (some (b, m)) z hz)

private def prevExpand {α : Type} : Option (α × Nat) → List α
  | none => []
  | some (a, k) => List.replicate k a

private def PrevCompat {α : Type} (h : Nat) : Option (α × Nat) → List (α × Nat) → Prop
  | none, _ => True
  | some (a, k), rs => k ≤ h ∧ ∀ b m rest, rs = (b, m) :: rest → a ≠ b

private theorem replicate_add_eq {α : Type} (a : α) :
    ∀ (k r : Nat), List.replicate (k + r) a = List.replicate k a ++ List.replicate r a
  | 0, r => by simp
  | k + 1, r => by
    rw [Nat.succ_add, List.replicate_succ, List.replicate_succ, List.cons_append, replicate_add_eq a k r]

private theorem bool_eq_true_of_not_false {b : Bool} (h : ¬ b = false) : b = true := by
  cases b
  · exact absurd rfl h
  · rfl

private theorem goodDels_maxrun_le {α : Type} [DecidableEq α] (h : Nat) :
    ∀ {rs : List (α × Nat)}, ValidRLE h rs →
      ∀ prev, PrevCompat h prev rs →
        ∀ y ∈ goodDels h prev rs, maxrun (prevExpand prev ++ y) ≤ h
  | [], _, _, _, _, hy => by cases hy
  | (b, m) :: rest, ValidRLE.cons _ _ _ hm1 hmh hne hv, prev, hcompat, y, hy => by
    have hcompat_next : PrevCompat h (some (b, m)) rest := ⟨hmh, hne⟩
    have ih := goodDels_maxrun_le h hv (some (b, m)) hcompat_next
    simp only [goodDels] at hy
    cases hbad : isBadHead h prev ((b, m) :: rest) <;> rw [hbad] at hy
    · simp only [Bool.false_eq_true, ↓reduceIte, List.mem_cons, List.mem_map] at hy
      rcases hy with rfl | ⟨z, hz, rfl⟩
      · -- Head deletion: `y = List.replicate (m - 1) b ++ expand rest`
        have hnot_b := validRLE_notHeadSym_expand hv hne
        have hmax_rest := validRLE_maxrun_le hv
        cases prev with
        | none =>
          simp only [prevExpand, List.nil_append]
          rw [maxrun_replicate_append b hnot_b (m - 1)]
          omega
        | some ak =>
          rcases ak with ⟨a, k⟩
          rcases hcompat with ⟨hkh, hne_ab⟩
          have hab : a ≠ b := hne_ab b m rest rfl
          simp only [prevExpand]
          by_cases hm2 : 2 ≤ m
          · have hnot_a : NotHeadSym a (List.replicate (m - 1) b ++ expand rest) := by
              cases m with
              | zero => omega
              | succ m' =>
                cases m' with
                | zero => omega
                | succ m'' => simp [List.replicate_succ, NotHeadSym, hab]
            rw [maxrun_replicate_append a hnot_a k, maxrun_replicate_append b hnot_b (m - 1)]
            omega
          · have hm_eq : m = 1 := by omega
            subst hm_eq
            simp only [Nat.sub_self, List.replicate_zero, List.nil_append]
            cases hv with
            | nil =>
              simp only [expand, List.append_nil]
              have hnot_nil : NotHeadSym a [] := trivial
              have hm0 : maxrun ([] : List α) = 0 := rfl
              have hrep := maxrun_replicate_append a hnot_nil k
              simp only [List.append_nil, hm0] at hrep
              omega
            | cons c r rest' hr1 hrh hne_c hv_c =>
              simp only [isBadHead, decide_eq_false_iff_not] at hbad
              by_cases hac : a = c
              · subst hac
                have hkr : k + r ≤ h := by simp at hbad; omega
                simp only [expand, ← List.append_assoc, ← replicate_add_eq a k r]
                have hnot_c := validRLE_notHeadSym_expand hv_c hne_c
                have hmax_c := validRLE_maxrun_le hv_c
                rw [maxrun_replicate_append a hnot_c (k + r)]
                omega
              · have hnot_ac : NotHeadSym a (expand ((c, r) :: rest')) := by
                  cases r with
                  | zero => omega
                  | succ r' => simp [expand, List.replicate_succ, NotHeadSym, hac]
                rw [maxrun_replicate_append a hnot_ac k]
                omega
      · -- Tail deletion: `y = List.replicate m b ++ z` where `z ∈ goodDels h (some (b, m)) rest`
        have hy_max : maxrun (List.replicate m b ++ z) ≤ h := ih z hz
        cases prev with
        | none => simpa [prevExpand] using hy_max
        | some ak =>
          rcases ak with ⟨a, k⟩
          rcases hcompat with ⟨hkh, hne_ab⟩
          have hab : a ≠ b := hne_ab b m rest rfl
          have hnot_a : NotHeadSym a (List.replicate m b ++ z) := by
            cases m with
            | zero => omega
            | succ m' => simp [List.replicate_succ, NotHeadSym, hab]
          simp only [prevExpand]
          rw [maxrun_replicate_append a hnot_a k]
          omega
    · simp only [↓reduceIte, List.mem_map] at hy
      rcases hy with ⟨z, hz, rfl⟩
      have hy_max : maxrun (List.replicate m b ++ z) ≤ h := ih z hz
      cases prev with
      | none => simpa [prevExpand] using hy_max
      | some ak =>
        rcases ak with ⟨a, k⟩
        rcases hcompat with ⟨hkh, hne_ab⟩
        have hab : a ≠ b := hne_ab b m rest rfl
        have hnot_a : NotHeadSym a (List.replicate m b ++ z) := by
          cases m with
          | zero => omega
          | succ m' => simp [List.replicate_succ, NotHeadSym, hab]
        simp only [prevExpand]
        rw [maxrun_replicate_append a hnot_a k]
        omega

/-- Core integer-charging inequality on `ValidRLE`:
    Assuming `2 ≤ h` and `(isBadHead h prev rs = false ∨ ∃ a, prev = some (a, 1))`,
    `sumLen rs ≤ goodCountAux h prev rs * (h + 2)`. -/
private theorem charging_bound_rle {α : Type} [DecidableEq α] (h : Nat) (hh : 2 ≤ h) :
    ∀ (rs : List (α × Nat)) (prev : Option (α × Nat)),
      ValidRLE h rs →
      (isBadHead h prev rs = false ∨ ∃ a, prev = some (a, 1)) →
      sumLen rs ≤ goodCountAux h prev rs * (h + 2)
  | [], _, _, _ => by simp [sumLen, goodCountAux]
  | (b, m) :: rest, prev, ValidRLE.cons _ _ _ hm1 hmh _ hv_rest, hinv => by
    by_cases hbad1 : isBadHead h prev ((b, m) :: rest) = false
    · -- `(b, m)` is GOOD (`+1`)
      by_cases hbad2 : isBadHead h (some (b, m)) rest = false
      · have ih := charging_bound_rle h hh rest (some (b, m)) hv_rest (Or.inl hbad2)
        simp only [sumLen, goodCountAux, hbad1, Bool.false_eq_true, ↓reduceIte, Nat.add_mul, Nat.one_mul]
        omega
      · have hbad2_t : isBadHead h (some (b, m)) rest = true :=
          bool_eq_true_of_not_false hbad2
        cases hv_rest with
        | nil => simp [isBadHead] at hbad2_t
        | cons d md rest₂ _ _ _ hv₂ =>
          have hmd1 : md = 1 := by
            cases rest₂ with
            | nil => simp [isBadHead] at hbad2_t
            | cons cr _ =>
              rcases cr with ⟨c, r⟩
              simp only [isBadHead, decide_eq_true_eq] at hbad2_t
              exact hbad2_t.1
          subst hmd1
          have ih := charging_bound_rle h hh rest₂ (some (d, 1)) hv₂ (Or.inr ⟨d, rfl⟩)
          simp only [sumLen, goodCountAux, hbad1, hbad2_t, Bool.false_eq_true, ↓reduceIte,
                     Nat.zero_add, Nat.add_mul, Nat.one_mul]
          omega
    · -- `(b, m)` is BAD (`+0`), so by invariant `prev = some (a, 1)`!
      have hbad1_t : isBadHead h prev ((b, m) :: rest) = true :=
        bool_eq_true_of_not_false hbad1
      rcases hinv with hbf | ⟨a, rfl⟩
      · rw [hbf] at hbad1_t; cases hbad1_t
      · cases hv_rest with
        | nil => simp [isBadHead] at hbad1_t
        | cons c r rest₂ hr1 hrh _ hv₂ =>
          have hbad_facts : m = 1 ∧ a = c ∧ h < 1 + r := by
            simpa [isBadHead] using hbad1_t
          rcases hbad_facts with ⟨rfl, _, hhr⟩
          have hr_ge2 : 2 ≤ r := by omega
          have hgood_c : isBadHead h (some (b, 1)) ((c, r) :: rest₂) = false := by
            cases rest₂ with
            | nil => rfl
            | cons ds _ =>
              rcases ds with ⟨d, s⟩
              simp only [isBadHead, decide_eq_false_iff_not]
              omega
          by_cases hbad3 : isBadHead h (some (c, r)) rest₂ = false
          · have ih := charging_bound_rle h hh rest₂ (some (c, r)) hv₂ (Or.inl hbad3)
            simp only [sumLen, goodCountAux, hbad1_t, hgood_c, Bool.false_eq_true, ↓reduceIte,
                       Nat.zero_add, Nat.add_mul, Nat.one_mul]
            omega
          · have hbad3_t : isBadHead h (some (c, r)) rest₂ = true :=
              bool_eq_true_of_not_false hbad3
            cases hv₂ with
            | nil => simp [isBadHead] at hbad3_t
            | cons d md rest₃ _ _ _ hv₃ =>
              have hmd1 : md = 1 := by
                cases rest₃ with
                | nil => simp [isBadHead] at hbad3_t
                | cons es _ =>
                  rcases es with ⟨e, s⟩
                  simp only [isBadHead, decide_eq_true_eq] at hbad3_t
                  exact hbad3_t.1
              subst hmd1
              have ih := charging_bound_rle h hh rest₃ (some (d, 1)) hv₃ (Or.inr ⟨d, rfl⟩)
              simp only [sumLen, goodCountAux, hbad1_t, hgood_c, hbad3_t, Bool.false_eq_true,
                         ↓reduceIte, Nat.zero_add, Nat.add_mul, Nat.one_mul]
              omega
termination_by rs _ _ _ => rs.length

/-- **Theorem 17 (`thm:safe-elem` / Theorem 2A — Multiplicative Form):**
    For every `h ≥ 2` and every `x : List α` with `maxrun x ≤ h`,
    `x.length ≤ (safeDel1Unique h x).length * (h + 2)`. -/
theorem thm_safe_runs_mul_ge_length {α : Type} [DecidableEq α]
    {h : Nat} (hh : 2 ≤ h) (x : List α) (hmax : maxrun x ≤ h) :
    x.length ≤ (safeDel1Unique h x).length * (h + 2) := by
  have hv : ValidRLE h (rle x) := rle_valid h x hmax
  have hexp : expand (rle x) = x := expand_rle x
  have hcharge := charging_bound_rle h hh (rle x) none hv (Or.inl (by cases rle x <;> rfl))
  have hlen : x.length = sumLen (rle x) := by
    calc x.length = (expand (rle x)).length := by rw [hexp]
      _ = sumLen (rle x) := expand_length (rle x)
  have hnodup : NoDup (goodDels h none (rle x)) := goodDels_noDup h hv none
  have hsub : ∀ y ∈ goodDels h none (rle x), y ∈ safeDel1Unique h x := by
    intro y hy
    have hdel : Del1 x y := by rw [← hexp]; exact goodDels_del1 h hv none y hy
    have hm : maxrun y ≤ h := by
      have hm' := goodDels_maxrun_le h hv none trivial y hy
      simpa [prevExpand] using hm'
    exact ((safeDel1Unique_spec h x).2 y).mpr ⟨hdel, hm⟩
  have hcard : goodCountAux h none (rle x) ≤ (safeDel1Unique h x).length := by
    rw [← goodDels_length h none (rle x)]
    exact noDup_length_le_of_subset hnodup hsub
  have hmul : goodCountAux h none (rle x) * (h + 2) ≤ (safeDel1Unique h x).length * (h + 2) :=
    Nat.mul_le_mul_right (h + 2) hcard
  omega

/-- **Theorem 17 (`thm:safe-elem` / Theorem 2A — Ceiling Form):**
    For every `h ≥ 2` and every `x : List α` with `maxrun x ≤ h`,
    `⌈x.length / (h + 2)⌉ = (x.length + h + 1) / (h + 2) ≤ (safeDel1Unique h x).length`. -/
theorem thm_safe_runs_ge_ceil {α : Type} [DecidableEq α]
    {h : Nat} (hh : 2 ≤ h) (x : List α) (hmax : maxrun x ≤ h) :
    (x.length + h + 1) / (h + 2) ≤ (safeDel1Unique h x).length := by
  have hmul := thm_safe_runs_mul_ge_length hh x hmax
  have hpos : 0 < h + 2 := by omega
  have h1 : x.length + h + 1 ≤ ((safeDel1Unique h x).length + 1) * (h + 2) - 1 := by
    rw [Nat.add_mul, Nat.one_mul]; omega
  have hdiv := Nat.div_le_div_right (c := h + 2) h1
  have hrhs : (((safeDel1Unique h x).length + 1) * (h + 2) - 1) / (h + 2) =
      (safeDel1Unique h x).length := by
    have heq : ((safeDel1Unique h x).length + 1) * (h + 2) - 1 =
        (h + 1) + (safeDel1Unique h x).length * (h + 2) := by
      rw [Nat.add_mul, Nat.one_mul]; omega
    rw [heq, Nat.add_mul_div_right _ _ hpos]
    have hlt : (h + 1) / (h + 2) = 0 := Nat.div_eq_of_lt (by omega)
    omega
  omega

#print axioms lev_reverse_eq
#print axioms lev_append_right_cancel
#print axioms lev_split_row
#print axioms thm_disjoint_alphabet_suffix_lift
#print axioms cor_unconstrained_suffix_lift_1t_0t1
#print axioms safeDel1Unique_spec
#print axioms thm_safe_runs_mul_ge_length
#print axioms thm_safe_runs_ge_ceil

end SlCodes
