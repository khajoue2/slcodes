/-
  CounterexampleAndTightness.lean
  Machine-verified counterexample to Sequence-Levenshtein sufficiency (Theorem 2)
  and universal tightness of the d_L >= 4t + 1 threshold (Theorem B tightness)
  in pure Lean 4 Core (zero external dependencies, zero `sorry`).

  Proved here:
    1. Theorem 2 (`thm_sl_insufficient`, `cor_sl_not_window_decodable`):
         Over DNA (`Fin 4`), u = AACAC = [0,0,1,0,1] and v = ACGAA = [0,1,2,0,0]
         satisfy seqlev u v = 3 (= 2*1 + 1), yet p = AACGA = [0,0,1,2,0] lies in
         ReadBall 5 1 lev u ∩ ReadBall 5 1 lev v.
    2. Theorem B Tightness (`thm_4t_tight_universal`):
         For EVERY alphabet α with two distinct symbols a ≠ b, EVERY t ≥ 1, and
         EVERY n ≥ 4*t, the universal 2t-shift family
           u = a^(n - 2t) ++ b^(2t)
           v = a^(n - 4t) ++ b^(2t) ++ a^(2t)
           p = a^(n - 4t) ++ b^t ++ a^(2t) ++ b^t
         satisfies |u| = |v| = |p| = n, u ≠ v, lev u v = 4 * t, and
         p ∈ ReadBall n t lev u ∩ ReadBall n t lev v.
    3. Concrete DNA (`Fin 4`) tightness corollaries at t = 1, 2, 3.
-/

namespace SlCodes

/-! ### 1. Core channel and edit-distance definitions -/

def win {α : Type} (n : Nat) (x z : List α) : List α :=
  (x ++ z).take n

def ReadBall {α : Type} (n t : Nat) (dL : List α → List α → Nat)
    (w p : List α) : Prop :=
  p.length = n ∧ ∃ x z : List α, dL w x ≤ t ∧ win n x z = p

def WindowDecodable {α : Type} (C : List α → Prop)
    (B : List α → List α → Prop) : Prop :=
  ∃ D : List α → Option (List α), ∀ w p, C w → B w p → D p = some w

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

def minTakeRight {α : Type} [DecidableEq α] (a b : List α) : Nat → Nat
  | 0 => lev a []
  | j + 1 => min (lev a (b.take (j + 1))) (minTakeRight a b j)

def minTakeLeft {α : Type} [DecidableEq α] (a b : List α) : Nat → Nat
  | 0 => lev [] b
  | i + 1 => min (lev (a.take (i + 1)) b) (minTakeLeft a b i)

def seqlev {α : Type} [DecidableEq α] (a b : List α) : Nat :=
  min (minTakeRight a b b.length) (minTakeLeft a b a.length)

/-! ### 2. Theorem 2: Counterexample to Sequence-Levenshtein Sufficiency -/

/-- `AACAC` over `Fin 4` (`A=0, C=1, G=2, T=3`). -/
def u_AACAC : List (Fin 4) := [0, 0, 1, 0, 1]

/-- `ACGAA` over `Fin 4` (`A=0, C=1, G=2, T=3`). -/
def v_ACGAA : List (Fin 4) := [0, 1, 2, 0, 0]

/-- Shared colliding 5-base window `AACGA`. -/
def p_AACGA : List (Fin 4) := [0, 0, 1, 2, 0]

/-- Single-insertion corruption of `u_AACAC`: `AACGAC`. -/
def xu_AACGAC : List (Fin 4) := [0, 0, 1, 2, 0, 1]

/-- Single-insertion corruption of `v_ACGAA`: `AACGAA`. -/
def xv_AACGAA : List (Fin 4) := [0, 0, 1, 2, 0, 0]

theorem counterexample_seqlev : seqlev u_AACAC v_ACGAA = 3 := by decide

theorem counterexample_in_ball_u : ReadBall 5 1 lev u_AACAC p_AACGA := by
  refine ⟨rfl, xu_AACGAC, [], ?_, rfl⟩
  decide

theorem counterexample_in_ball_v : ReadBall 5 1 lev v_ACGAA p_AACGA := by
  refine ⟨rfl, xv_AACGAA, [], ?_, rfl⟩
  decide

/-- **Theorem 2 (SL Insufficiency).**
    There exist distinct DNA 5-mers `u = AACAC` and `v = ACGAA` with
    `d_SL(u, v) = 3 = 2*1 + 1` whose windowed `t = 1` read balls intersect
    at `p = AACGA`. -/
theorem thm_sl_insufficient :
    ∃ u v p : List (Fin 4),
      u.length = 5 ∧ v.length = 5 ∧ u ≠ v ∧
      seqlev u v = 3 ∧
      ReadBall 5 1 lev u p ∧ ReadBall 5 1 lev v p :=
  ⟨u_AACAC, v_ACGAA, p_AACGA, rfl, rfl, by decide,
   counterexample_seqlev, counterexample_in_ball_u, counterexample_in_ball_v⟩

/-- Consequently, the 2-word codebook `{AACAC, ACGAA}` has minimum `d_SL = 3`
    yet admits no zero-error window decoder. -/
theorem cor_sl_not_window_decodable :
    ¬ WindowDecodable (fun w => w = u_AACAC ∨ w = v_ACGAA) (ReadBall 5 1 lev) := by
  rintro ⟨D, hD⟩
  have h1 : D p_AACGA = some u_AACAC :=
    hD u_AACAC p_AACGA (Or.inl rfl) counterexample_in_ball_u
  have h2 : D p_AACGA = some v_ACGAA :=
    hD v_ACGAA p_AACGA (Or.inr rfl) counterexample_in_ball_v
  rw [h1] at h2
  have heq : u_AACAC = v_ACGAA := Option.some.inj h2
  exact (by decide : u_AACAC ≠ v_ACGAA) heq

/-! ### 3. Theorem B Tightness: Universal `d_L = 4t` Intersecting-Ball Family -/

/-- Character occurrence count in a list. -/
def countChar {α : Type} [DecidableEq α] (c : α) : List α → Nat
  | [] => 0
  | x :: xs => (if x = c then 1 else 0) + countChar c xs

theorem countChar_le_length {α : Type} [DecidableEq α] (c : α) :
    ∀ (x : List α), countChar c x ≤ x.length
  | [] => by simp [countChar]
  | a :: xs => by
    simp only [countChar, List.length_cons]
    have ih := countChar_le_length c xs
    split <;> omega

theorem countChar_append {α : Type} [DecidableEq α] (c : α) :
    ∀ (x y : List α), countChar c (x ++ y) = countChar c x + countChar c y
  | [], y => by simp [countChar]
  | a :: xs, y => by
    simp only [List.cons_append, countChar]
    rw [countChar_append c xs y]
    omega

theorem countChar_replicate_same {α : Type} [DecidableEq α] (c : α) :
    ∀ k, countChar c (List.replicate k c) = k
  | 0 => by simp [countChar]
  | k + 1 => by
    simp only [List.replicate_succ, countChar, ↓reduceIte]
    rw [countChar_replicate_same c k]
    omega

theorem countChar_replicate_ne {α : Type} [DecidableEq α] {a c : α} (h : a ≠ c) :
    ∀ k, countChar c (List.replicate k a) = 0
  | 0 => by simp [countChar]
  | k + 1 => by
    simp only [List.replicate_succ, countChar, h, ↓reduceIte, Nat.zero_add]
    exact countChar_replicate_ne h k

/-- Each edit changes the count of any symbol `c` by at most 1. -/
theorem countChar_diff_le_lev {α : Type} [DecidableEq α] (c : α) :
    ∀ (x y : List α), countChar c x ≤ countChar c y + lev x y
  | [], y => by simp [countChar]
  | x, [] => by
    simp only [countChar, lev_nil_right, Nat.zero_add]
    exact countChar_le_length c x
  | a :: xs, b :: ys => by
    rw [lev_cons_cons]
    have h1 := countChar_diff_le_lev c xs (b :: ys)
    have h2 := countChar_diff_le_lev c (a :: xs) ys
    have h3 := countChar_diff_le_lev c xs ys
    simp only [countChar] at h1 h2 ⊢
    by_cases hab : a = b
    · subst hab
      simp only [↓reduceIte, Nat.add_zero]
      by_cases hac : a = c
      · simp only [hac, ↓reduceIte] at h1 h2 ⊢; omega
      · simp only [hac, ↓reduceIte] at h1 h2 ⊢; omega
    · simp only [hab, ↓reduceIte]
      by_cases hac : a = c <;> by_cases hbc : b = c
      · exact absurd (hac.trans hbc.symm) hab
      · simp only [hac, hbc, ↓reduceIte] at h1 h2 ⊢; omega
      · simp only [hac, hbc, ↓reduceIte] at h1 h2 ⊢; omega
      · simp only [hac, hbc, ↓reduceIte] at h1 h2 ⊢; omega
termination_by x y => x.length + y.length

/-- Key potential-function lower bound: for `a ≠ b`,
    `lev (a^i ++ b^j) (b^r ++ a^s) ≥ min (i + s) (r + j)`. -/
theorem lev_ab_ba_ge {α : Type} [DecidableEq α] {a b : α} (hab : a ≠ b) :
    ∀ (i j r s : Nat),
      min (i + s) (r + j) ≤
        lev (List.replicate i a ++ List.replicate j b)
            (List.replicate r b ++ List.replicate s a)
  | 0, j, r, s => by
    have hc := countChar_diff_le_lev a (List.replicate r b ++ List.replicate s a)
      (List.replicate 0 a ++ List.replicate j b)
    rw [countChar_append, countChar_replicate_ne hab.symm, countChar_replicate_same,
        countChar_append, countChar_replicate_same, countChar_replicate_ne hab.symm,
        lev_symm] at hc
    omega
  | i + 1, j, 0, s => by
    have hc := countChar_diff_le_lev b (List.replicate (i + 1) a ++ List.replicate j b)
      (List.replicate 0 b ++ List.replicate s a)
    rw [countChar_append, countChar_replicate_ne hab, countChar_replicate_same,
        countChar_append, countChar_replicate_same, countChar_replicate_ne hab] at hc
    omega
  | i + 1, j, r + 1, s => by
    simp only [List.replicate_succ, List.cons_append]
    rw [lev_cons_cons]
    simp only [hab, ↓reduceIte]
    have h1 := lev_ab_ba_ge hab i j (r + 1) s
    have h2 := lev_ab_ba_ge hab (i + 1) j r s
    have h3 := lev_ab_ba_ge hab i j r s
    simp only [List.replicate_succ, List.cons_append] at h1 h2
    omega
termination_by i _ r _ => i + r

/-- Universal `2t`-shift witness codeword `u = a^(n - 2t) ++ b^(2t)`. -/
def tightU {α : Type} (a b : α) (n t : Nat) : List α :=
  List.replicate (n - 2 * t) a ++ List.replicate (2 * t) b

/-- Universal `2t`-shift witness codeword `v = a^(n - 4t) ++ b^(2t) ++ a^(2t)`. -/
def tightV {α : Type} (a b : α) (n t : Nat) : List α :=
  List.replicate (n - 4 * t) a ++ List.replicate (2 * t) b ++ List.replicate (2 * t) a

/-- Shared colliding window `p = a^(n - 4t) ++ b^t ++ a^(2t) ++ b^t`. -/
def tightP {α : Type} (a b : α) (n t : Nat) : List α :=
  List.replicate (n - 4 * t) a ++ List.replicate t b ++
    List.replicate (2 * t) a ++ List.replicate t b

theorem replicate_add {α : Type} (c : α) :
    ∀ k m, List.replicate (k + m) c = List.replicate k c ++ List.replicate m c
  | 0, m => by simp
  | k + 1, m => by
    have h : k + 1 + m = (k + m) + 1 := by omega
    rw [h, List.replicate_succ, List.replicate_succ, List.cons_append, replicate_add c k m]

theorem tightU_in_ball {α : Type} [DecidableEq α] (a b : α) (n t : Nat) (hn : 4 * t ≤ n) :
    ReadBall n t lev (tightU a b n t) (tightP a b n t) := by
  have hplen : (tightP a b n t).length = n := by
    simp [tightP, List.length_append, List.length_replicate]; omega
  refine ⟨hplen, List.replicate (n - 4 * t) a ++ List.replicate t b ++
                 List.replicate (2 * t) a ++ List.replicate (2 * t) b, [], ?_, ?_⟩
  · -- Distance from u to x_u is at most t (insert b^t after a^(n - 4t))
    have hsplit : n - 2 * t = (n - 4 * t) + 2 * t := by omega
    dsimp [tightU]
    rw [hsplit, replicate_add a (n - 4 * t) (2 * t)]
    have h1 := lev_append_compat
      (List.replicate (n - 4 * t) a)
      (List.replicate (n - 4 * t) a ++ List.replicate t b)
      (List.replicate (2 * t) a ++ List.replicate (2 * t) b)
      (List.replicate (2 * t) a ++ List.replicate (2 * t) b)
    have h2 : lev (List.replicate (n - 4 * t) a)
                  (List.replicate (n - 4 * t) a ++ List.replicate t b) ≤ t := by
      have h0 := lev_append_compat
        (List.replicate (n - 4 * t) a) (List.replicate (n - 4 * t) a)
        [] (List.replicate t b)
      simp [lev_self, List.length_replicate] at h0
      exact h0
    simp only [lev_self, Nat.add_zero, List.append_assoc] at h1 ⊢
    omega
  · -- First n symbols of x_u ++ [] equal tightP
    dsimp [win, tightP]
    have h2t : 2 * t = t + t := by omega
    rw [List.append_nil, h2t, replicate_add b t t]
    have hassoc :
        List.replicate (n - 4 * t) a ++ List.replicate t b ++
          List.replicate (t + t) a ++ (List.replicate t b ++ List.replicate t b) =
        (List.replicate (n - 4 * t) a ++ List.replicate t b ++
          List.replicate (t + t) a ++ List.replicate t b) ++ List.replicate t b := by
      simp [List.append_assoc]
    rw [hassoc, List.take_append_of_le_length]
    · apply List.take_of_length_le
      simp [List.length_append, List.length_replicate]; omega
    · simp [List.length_append, List.length_replicate]; omega

theorem tightV_in_ball {α : Type} [DecidableEq α] (a b : α) (n t : Nat) (hn : 4 * t ≤ n) :
    ReadBall n t lev (tightV a b n t) (tightP a b n t) := by
  have hplen : (tightP a b n t).length = n := by
    simp [tightP, List.length_append, List.length_replicate]; omega
  refine ⟨hplen, List.replicate (n - 4 * t) a ++ List.replicate t b ++
                 List.replicate (2 * t) a, List.replicate t b, ?_, ?_⟩
  · -- Distance from v to x_v is at most t (delete b^t from b^(2t))
    dsimp [tightV]
    have h2t : 2 * t = t + t := by omega
    have hb : List.replicate (2 * t) b = List.replicate t b ++ List.replicate t b := by
      rw [h2t, replicate_add b t t]
    have hv :
        List.replicate (n - 4 * t) a ++ List.replicate (2 * t) b ++ List.replicate (2 * t) a =
        (List.replicate (n - 4 * t) a ++ List.replicate t b) ++
        (List.replicate t b ++ List.replicate (2 * t) a) := by
      rw [hb, List.append_assoc, List.append_assoc, List.append_assoc]
    rw [hv]
    have h1 := lev_append_compat
      (List.replicate (n - 4 * t) a ++ List.replicate t b)
      (List.replicate (n - 4 * t) a ++ List.replicate t b)
      (List.replicate t b ++ List.replicate (2 * t) a)
      (List.replicate (2 * t) a)
    have h2 := lev_append_compat
      (List.replicate t b) []
      (List.replicate (2 * t) a) (List.replicate (2 * t) a)
    simp only [lev_self, lev_nil_right, List.nil_append, List.length_replicate,
               Nat.zero_add, Nat.add_zero] at h1 h2
    simp only [List.append_assoc] at h1 ⊢
    omega
  · -- x_v ++ z_v = tightP, of length n
    dsimp [win, tightP]
    apply List.take_of_length_le
    simp [List.length_append, List.length_replicate]; omega

/-- Direct upper bound `lev (a^k ++ b^k) (b^k ++ a^k) ≤ 2 * k`:
    delete `a^k` from the front (`k` edits) and insert `a^k` at the back (`k` edits). -/
theorem lev_ab_ba_le {α : Type} [DecidableEq α] (a b : α) (k : Nat) :
    lev (List.replicate k a ++ List.replicate k b)
        (List.replicate k b ++ List.replicate k a) ≤ 2 * k := by
  have h1 : lev (List.replicate k a ++ List.replicate k b) (List.replicate k b) ≤ k := by
    have h := lev_append_compat (List.replicate k a) [] (List.replicate k b) (List.replicate k b)
    simp [lev_self, List.length_replicate] at h
    exact h
  have h2 : lev (List.replicate k b) (List.replicate k b ++ List.replicate k a) ≤ k := by
    have h := lev_append_compat (List.replicate k b) (List.replicate k b) [] (List.replicate k a)
    simp [lev_self, List.length_replicate] at h
    exact h
  have htri := lev_triangle
    (List.replicate k a ++ List.replicate k b)
    (List.replicate k b)
    (List.replicate k b ++ List.replicate k a)
  omega

/-- Exact edit distance `lev (tightU a b n t) (tightV a b n t) = 4 * t`
    for ALL `a ≠ b`, ALL `t : Nat`, and ALL `n ≥ 4 * t`. -/
theorem thm_4t_tight_dist {α : Type} [DecidableEq α] {a b : α} (hab : a ≠ b)
    (n t : Nat) (hn : 4 * t ≤ n) :
    lev (tightU a b n t) (tightV a b n t) = 4 * t := by
  have hsplit : n - 2 * t = (n - 4 * t) + 2 * t := by omega
  have hu : tightU a b n t =
      List.replicate (n - 4 * t) a ++ (List.replicate (2 * t) a ++ List.replicate (2 * t) b) := by
    dsimp [tightU]
    rw [hsplit, replicate_add a (n - 4 * t) (2 * t), List.append_assoc]
  have hv : tightV a b n t =
      List.replicate (n - 4 * t) a ++ (List.replicate (2 * t) b ++ List.replicate (2 * t) a) := by
    dsimp [tightV]; rw [List.append_assoc]
  rw [hu, hv, lev_append_left_cancel]
  have hge := lev_ab_ba_ge hab (2 * t) (2 * t) (2 * t) (2 * t)
  have hle := lev_ab_ba_le a b (2 * t)
  omega

/-- **Theorem B Tightness (Universal, all `q ≥ 2`, `t ≥ 1`, `n ≥ 4t`).**
    At `d_L = 4t`, the windowed read balls can intersect, so the threshold
    `d_L ≥ 4t + 1` of Theorem B is sharp for every parameter regime. -/
theorem thm_4t_tight_universal {α : Type} [DecidableEq α] {a b : α} (hab : a ≠ b)
    (n t : Nat) (ht : 1 ≤ t) (hn : 4 * t ≤ n) :
    let u := tightU a b n t
    let v := tightV a b n t
    let p := tightP a b n t
    u.length = n ∧ v.length = n ∧ u ≠ v ∧
    lev u v = 4 * t ∧
    ReadBall n t lev u p ∧ ReadBall n t lev v p := by
  have hdist := thm_4t_tight_dist hab n t hn
  have hne : tightU a b n t ≠ tightV a b n t := by
    intro heq
    rw [heq, lev_self] at hdist
    omega
  refine ⟨?_, ?_, hne, hdist, tightU_in_ball a b n t hn, tightV_in_ball a b n t hn⟩
  · simp [tightU, List.length_append, List.length_replicate]; omega
  · simp [tightV, List.length_append, List.length_replicate]; omega

/-- Concrete DNA (`Fin 4`) tightness witnesses at `t = 1, 2, 3`. -/
theorem tight_dna_t1 :
    lev (tightU (0 : Fin 4) 1 4 1) (tightV (0 : Fin 4) 1 4 1) = 4 ∧
    ReadBall 4 1 lev (tightU (0 : Fin 4) 1 4 1) (tightP (0 : Fin 4) 1 4 1) ∧
    ReadBall 4 1 lev (tightV (0 : Fin 4) 1 4 1) (tightP (0 : Fin 4) 1 4 1) := by
  have h := thm_4t_tight_universal (a := (0 : Fin 4)) (b := 1) (by decide) 4 1 (by omega) (by omega)
  exact ⟨h.2.2.2.1, h.2.2.2.2.1, h.2.2.2.2.2⟩

theorem tight_dna_t2 :
    lev (tightU (0 : Fin 4) 1 8 2) (tightV (0 : Fin 4) 1 8 2) = 8 ∧
    ReadBall 8 2 lev (tightU (0 : Fin 4) 1 8 2) (tightP (0 : Fin 4) 1 8 2) ∧
    ReadBall 8 2 lev (tightV (0 : Fin 4) 1 8 2) (tightP (0 : Fin 4) 1 8 2) := by
  have h := thm_4t_tight_universal (a := (0 : Fin 4)) (b := 1) (by decide) 8 2 (by omega) (by omega)
  exact ⟨h.2.2.2.1, h.2.2.2.2.1, h.2.2.2.2.2⟩

theorem tight_dna_t3 :
    lev (tightU (0 : Fin 4) 1 12 3) (tightV (0 : Fin 4) 1 12 3) = 12 ∧
    ReadBall 12 3 lev (tightU (0 : Fin 4) 1 12 3) (tightP (0 : Fin 4) 1 12 3) ∧
    ReadBall 12 3 lev (tightV (0 : Fin 4) 1 12 3) (tightP (0 : Fin 4) 1 12 3) := by
  have h := thm_4t_tight_universal (a := (0 : Fin 4)) (b := 1) (by decide) 12 3 (by omega) (by omega)
  exact ⟨h.2.2.2.1, h.2.2.2.2.1, h.2.2.2.2.2⟩

#print axioms thm_sl_insufficient
#print axioms cor_sl_not_window_decodable
#print axioms thm_4t_tight_universal
#print axioms tight_dna_t1
#print axioms tight_dna_t2
#print axioms tight_dna_t3

end SlCodes
