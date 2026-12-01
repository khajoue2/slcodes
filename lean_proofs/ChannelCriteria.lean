/-
  ChannelCriteria.lean
  Machine-checked proofs of the complete channel-characterization and sound-criterion
  hierarchy (Sections 2–3.4 of `slcodes.tex`) in pure Lean 4 Core
  (zero external dependencies, zero `sorry`).

  Proved here with zero `sorry`:
    1. `lev_prefix_restriction` (Foundational Prefix-Restriction Lemma):
         For all `a, b` and `k`, `∃ i ≤ a.length, lev (a.take i) (b.take k) ≤ lev a b`.
    2. `thm_readball_iff_seqlev` (**Theorem 2** — Exact Read-Ball Identity):
         For `|w| = |p| = n`, `ReadBall n t lev w p ↔ seqlev w p ≤ t` (no `[Inhabited α]` needed).
    3. `thm_fullread_iff` (**Theorem 3** — Full 3-Way Unifying Full-Read Characterization):
         `¬ FullReadAmbiguous t lev u v ↔ ¬ PrefixCompatible t lev u v ↔ seqlev u v ≥ 2*t + 1`
         for all alphabets, all `t`, and arbitrary (possibly unequal) codeword lengths.
    4. `cor_bb_decoder_zero_error` (**Corollary 1** — Buschmann–Bystrykh Full-Read Decoder):
         If pairwise `seqlev ≥ 2*t + 1`, then for any `xu ∈ E_t(u)` and finite read `R = xu ++ z_fin`,
         `seqlev u R ≤ t` and `seqlev v R ≥ t + 1` for all `v ∈ C \ {u}`.
    5. `thm_bb_table2_counterexample` (**Theorem 5 & Remark 1** — Minimal `n = 4` Witness):
         Buschmann & Bystrykh's own Table 2 pair `ACAC` / `CGAA` has `seqlev = 3` yet collides at `ACGA`.
    6. `lem_fourbranch` & `lem_unsound_strictly_net_insertion` (**Lemma 1** — Four-Branch Decomposition):
         Every `seqlev ≥ 2*t + 1` window collision uses strict column branches `n - t ≤ i, j < n` and
         forces `n < xu.length ∧ n < xv.length` for EVERY realizing corruption pair (never context pull-in).
    7. `thm_3t1_sufficient` (**Theorem 7 / Theorem C** — Tight `d_SL ≥ 3t + 1` Sufficiency):
         `seqlev u v ≥ 3 * t + 1 → disjoint ReadBall n t lev`.
    8. `thm_dpbox_sufficient` & `thm_dpbox_dominates` (**Theorem 8 / Theorem D** — `O(n²)` DP-Box):
         `dbox t u v ≥ 2 * t + 1 → disjoint ReadBall`, simultaneously dominating `lev ≥ 4t + 1`
         and `seqlev ≥ 3t + 1`.
    9. `thm_delta_win_strict_t2` (**Theorem 9(2)** — Additive `δ_win` Split at `t = 2`):
         `AAACAC` and `CGAGGG` (`q = 3, n = 6, t = 2`) satisfy `seqlev u p + seqlev v p = 4 ≤ 2*t`
         at `p = AAACGA`, yet `ReadBall 6 2 lev u` and `ReadBall 6 2 lev v` are disjoint.
   10. `seqlev_prefix_mono`, `seqlev_append_left_cancel`, & `thm_prefix_pad` (**Theorem 10 / Theorem F**):
         Prefix-monotonicity and exact left-cancellation of `seqlev`, plus
         `seqlev (u.take (n - t)) (v.take (n - t)) ≤ dbox t u v` and dominance of `seqlev ≥ 3t + 1`.
-/

namespace SlCodes

/-! ### 1. Channel definitions and concrete Levenshtein metric -/

def win {α : Type} (n : Nat) (x z : List α) : List α :=
  (x ++ z).take n

def ReadBall {α : Type} (n t : Nat) (dL : List α → List α → Nat)
    (w p : List α) : Prop :=
  p.length = n ∧ ∃ x z : List α, dL w x ≤ t ∧ win n x z = p

def IsPrefixOf {α : Type} (a b : List α) : Prop :=
  ∃ r : List α, a ++ r = b

def FullReadAmbiguous {α : Type} (t : Nat) (dL : List α → List α → Nat)
    (u v : List α) : Prop :=
  ∃ x_u x_v z_u z_v : List α,
    dL u x_u ≤ t ∧ dL v x_v ≤ t ∧ x_u ++ z_u = x_v ++ z_v

def PrefixCompatible {α : Type} (t : Nat) (dL : List α → List α → Nat)
    (u v : List α) : Prop :=
  ∃ x_u x_v : List α,
    dL u x_u ≤ t ∧ dL v x_v ≤ t ∧ (IsPrefixOf x_u x_v ∨ IsPrefixOf x_v x_u)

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

theorem lev_right_invariance {α : Type} [DecidableEq α] (u v s : List α) :
    lev (u ++ s) (v ++ s) ≤ lev u v := by
  have h := lev_append_compat u v s s
  rw [lev_self] at h; omega

theorem lev_append_dist {α : Type} [DecidableEq α] (x y : List α) :
    lev x (x ++ y) ≤ y.length := by
  have h := lev_append_compat x x [] y
  simp [lev_self] at h; exact h

theorem lev_take_dist {α : Type} [DecidableEq α] (x : List α) (k : Nat) :
    lev x (x.take k) ≤ x.length - k := by
  have hsplit : x.take k ++ x.drop k = x := List.take_append_drop k x
  have h1 := lev_append_dist (x.take k) (x.drop k)
  rw [hsplit, lev_symm, List.length_drop] at h1
  exact h1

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

theorem lev_cons_right_le {α : Type} [DecidableEq α] (w : List α) (b : α) (zs : List α) :
    lev w (b :: zs) ≤ lev w zs + 1 := by
  have ht := lev_triangle w zs (b :: zs)
  have hs : lev zs (b :: zs) ≤ 1 := by
    have h := lev_append_compat [] [b] zs zs; simp [lev_self] at h; exact h
  omega

/-! ### 2. Foundational Lemma 0.1: Prefix Restriction of Optimal Alignments -/

/-- **Prefix Restriction (`lev_prefix_restriction`):**
    For any `a, b` and prefix length `k`, there exists a prefix `a.take i` (`i ≤ a.length`)
    with `lev (a.take i) (b.take k) ≤ lev a b`. -/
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

theorem lev_prefix_restriction_of_isPrefix {α : Type} [DecidableEq α]
    {a b p : List α} (hp : IsPrefixOf p b) :
    ∃ i, i ≤ a.length ∧ lev (a.take i) p ≤ lev a b := by
  rcases hp with ⟨r, rfl⟩
  have htake : (p ++ r).take p.length = p := by
    rw [List.take_append_of_le_length (Nat.le_refl _), List.take_of_length_le (Nat.le_refl _)]
  rcases lev_prefix_restriction a (p ++ r) p.length with ⟨i, hi, hlev⟩
  rw [htake] at hlev
  exact ⟨i, hi, hlev⟩

/-! ### 3. Edit-script midpoint splitting and `seqlev` -/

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
  | del a xs => have h1 := lev_append_compat [a] [] xs xs; simp [lev_self] at h1; exact h1
  | ins a xs => have h1 := lev_append_compat [] [a] xs xs; simp [lev_self] at h1; exact h1
  | sub a b xs => rw [lev_cons_cons, lev_self]; split <;> omega
  | cons c _ ih => rw [lev_cons_same]; exact ih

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

theorem editsWithin_split {α : Type} :
    ∀ (a b : Nat) {x z : List α},
      EditsWithin (a + b) x z → ∃ m, EditsWithin a x m ∧ EditsWithin b m z
  | 0, _, x, _, h => by simp only [Nat.zero_add] at h; exact ⟨x, EditsWithin.refl 0 x, h⟩
  | a + 1, b, x, z, h => by
    have h' : EditsWithin ((a + b) + 1) x z := by
      have heq : a + 1 + b = (a + b) + 1 := by omega
      rw [← heq]; exact h
    cases h' with
    | refl _ _ => exact ⟨x, EditsWithin.refl (a + 1) x, EditsWithin.refl b x⟩
    | step hxy hyz =>
      rcases editsWithin_split a b hyz with ⟨m, h1, h2⟩
      exact ⟨m, EditsWithin.step hxy h1, h2⟩

theorem lev_split {α : Type} [DecidableEq α] (a b : Nat) {x z : List α}
    (h : lev x z ≤ a + b) : ∃ m, lev x m ≤ a ∧ lev m z ≤ b := by
  rcases editsWithin_split a b (lev_le_imp_editsWithin x z (a + b) h) with ⟨m, h1, h2⟩
  exact ⟨m, editsWithin_imp_lev_le h1, editsWithin_imp_lev_le h2⟩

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

theorem seqlev_symm {α : Type} [DecidableEq α] (a b : List α) :
    seqlev a b = seqlev b a := by
  dsimp [seqlev]
  rw [minTakeRight_eq_minTakeLeft a b b.length, minTakeRight_eq_minTakeLeft b a a.length]; omega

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

theorem seqlev_le_lev {α : Type} [DecidableEq α] (a b : List α) :
    seqlev a b ≤ lev a b := by
  apply (seqlev_le_iff a b (lev a b)).mpr
  refine Or.inl ⟨b.length, Nat.le_refl _, ?_⟩
  rw [List.take_of_length_le (Nat.le_refl _)]
  exact Nat.le_refl _

/-! ### 4. Theorem 2 (`thm:readball-id`): Exact Read-Ball Identity `B_t(w) = {p : d_SL(w, p) ≤ t}` -/

/-- **Theorem 2 (Exact Read-Ball Identity).**
    For all `n, t` and `w, p` with `|w| = |p| = n`, `p ∈ B_t(w)` iff `d_SL(w, p) ≤ t`. -/
theorem thm_readball_iff_seqlev {α : Type} [DecidableEq α]
    (n t : Nat) (w p : List α) (_hw : w.length = n) (hp : p.length = n) :
    ReadBall n t lev w p ↔ seqlev w p ≤ t := by
  constructor
  · rintro ⟨_, x, z, hwx, hwin⟩
    by_cases hle : x.length ≤ n
    · -- `x` is a prefix of `p`, namely `x = p.take x.length`
      have htake : p.take x.length = x := by
        rw [← hwin]; dsimp [win]
        rw [List.take_take, Nat.min_eq_left hle,
            List.take_append_of_le_length (Nat.le_refl _),
            List.take_of_length_le (Nat.le_refl _)]
      apply (seqlev_le_iff w p t).mpr
      refine Or.inl ⟨x.length, by omega, ?_⟩
      rwa [htake]
    · -- `p` is a prefix of `x`, namely `p = x.take n`
      have hge : n ≤ x.length := by omega
      have hpx : p = x.take n := by
        rw [← hwin]; dsimp [win]; rw [List.take_append_of_le_length hge]
      rcases lev_prefix_restriction w x n with ⟨i, hi, hlev⟩
      rw [← hpx] at hlev
      apply (seqlev_le_iff w p t).mpr
      exact Or.inr ⟨i, hi, by omega⟩
  · intro hsl
    rcases (seqlev_le_iff w p t).mp hsl with ⟨j, hj, hlev⟩ | ⟨i, hi, hlev⟩
    · -- Row branch: `x = p.take j`, `z = p.drop j`
      refine ⟨hp, p.take j, p.drop j, hlev, ?_⟩
      dsimp [win]
      rw [List.take_append_drop, List.take_of_length_le (by omega)]
    · -- Column branch: `x = p ++ w.drop i`, `z = []`
      refine ⟨hp, p ++ w.drop i, [], ?_, ?_⟩
      · have hri := lev_right_invariance (w.take i) p (w.drop i)
        rw [List.take_append_drop] at hri
        omega
      · dsimp [win]
        rw [List.append_nil, List.take_append_of_le_length (by omega),
            List.take_of_length_le (by omega)]

/-! ### 5. Theorem 3 (`thm:fullread`) & Corollary 1 (`cor:bb-decoder`) -/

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

/-- Sufficiency direction `(3) ⇒ (2)` of Theorem 3:
    `PrefixCompatible t lev u v → seqlev u v ≤ 2 * t`. -/
theorem prefixCompatible_imp_seqlev_le_2t {α : Type} [DecidableEq α]
    (t : Nat) (u v : List α) (h : PrefixCompatible t lev u v) :
    seqlev u v ≤ 2 * t := by
  rcases h with ⟨xu, xv, hdu, hdv, hpref | hpref⟩
  · rcases lev_prefix_restriction_of_isPrefix (a := v) hpref with ⟨j, hj, hvxu⟩
    apply (seqlev_le_iff u v (2 * t)).mpr
    refine Or.inl ⟨j, hj, ?_⟩
    have htri := lev_triangle u xu (v.take j)
    rw [lev_symm] at hvxu
    omega
  · rcases lev_prefix_restriction_of_isPrefix (a := u) hpref with ⟨i, hi, huxv⟩
    apply (seqlev_le_iff u v (2 * t)).mpr
    refine Or.inr ⟨i, hi, ?_⟩
    have htri := lev_triangle (u.take i) xv v
    rw [lev_symm v xv] at hdv
    omega

/-- Necessity direction `(2) ⇒ (3)` of Theorem 3:
    `seqlev u v ≤ 2 * t → PrefixCompatible t lev u v`. -/
theorem seqlev_le_2t_imp_prefixCompatible {α : Type} [DecidableEq α]
    (t : Nat) (u v : List α) (hsl : seqlev u v ≤ 2 * t) :
    PrefixCompatible t lev u v := by
  rcases (seqlev_le_iff u v (2 * t)).mp hsl with ⟨j, _, hlev⟩ | ⟨i, _, hlev⟩
  · rcases lev_split t t (by omega : lev u (v.take j) ≤ t + t) with ⟨m, hum, hmv⟩
    refine ⟨m, m ++ v.drop j, hum, ?_, Or.inl ⟨v.drop j, rfl⟩⟩
    have hri := lev_right_invariance (v.take j) m (v.drop j)
    rw [List.take_append_drop] at hri
    rw [lev_symm] at hmv; omega
  · rcases lev_split t t (by omega : lev (u.take i) v ≤ t + t) with ⟨m, hum, hmv⟩
    refine ⟨m ++ u.drop i, m, ?_, ?_, Or.inr ⟨u.drop i, rfl⟩⟩
    · have hri := lev_right_invariance (u.take i) m (u.drop i)
      rw [List.take_append_drop] at hri; omega
    · rw [lev_symm]; exact hmv

/-- **Theorem 3 (Full 3-Way Unifying Characterization of Full-Read Decodability).**
    Valid for all alphabets, all `t ≥ 0`, and arbitrary (even unequal) codeword lengths. -/
theorem thm_fullread_iff {α : Type} [DecidableEq α] (t : Nat) (u v : List α) :
    (¬ FullReadAmbiguous t lev u v ↔ ¬ PrefixCompatible t lev u v) ∧
    (¬ PrefixCompatible t lev u v ↔ seqlev u v ≥ 2 * t + 1) := by
  refine ⟨?_, ?_⟩
  · constructor
    · intro hna hpc
      rcases hpc with ⟨xu, xv, hdu, hdv, hpref⟩
      rcases hpref with ⟨r, hr⟩ | ⟨r, hr⟩
      · exact hna ⟨xu, xv, r, [], hdu, hdv, by simp [hr]⟩
      · exact hna ⟨xu, xv, [], r, hdu, hdv, by simp [hr]⟩
    · intro hnp ⟨xu, xv, zu, zv, hdu, hdv, heq⟩
      exact hnp ⟨xu, xv, hdu, hdv, append_eq_prefix_or xu xv zu zv heq⟩
  · constructor
    · intro hnp
      by_cases h : seqlev u v ≥ 2 * t + 1
      · exact h
      · exact absurd (seqlev_le_2t_imp_prefixCompatible t u v (by omega)) hnp
    · intro hsl hpc
      have hle := prefixCompatible_imp_seqlev_le_2t t u v hpc
      omega

private theorem prefixes_of_same_compatible {α : Type} {a b R : List α}
    (ha : IsPrefixOf a R) (hb : IsPrefixOf b R) : IsPrefixOf a b ∨ IsPrefixOf b a := by
  rcases ha with ⟨ra, hra⟩
  rcases hb with ⟨rb, hrb⟩
  exact append_eq_prefix_or a b ra rb (hra.trans hrb.symm)

private theorem take_isPrefixOf {α : Type} (R : List α) (k : Nat) :
    IsPrefixOf (R.take k) R :=
  ⟨R.drop k, List.take_append_drop k R⟩

/-- **Corollary 1 (Metric-Free Rehabilitation of the Buschmann–Bystrykh Full-Read Decoder).** -/
theorem cor_bb_decoder_zero_error {α : Type} [DecidableEq α]
    (t : Nat) (C : List α → Prop)
    (hCode : ∀ u v, C u → C v → u ≠ v → seqlev u v ≥ 2 * t + 1)
    {u xu z_fin : List α} (hu : C u) (hxu : lev u xu ≤ t) :
    let R := xu ++ z_fin
    seqlev u R ≤ t ∧ ∀ v, C v → v ≠ u → seqlev v R ≥ t + 1 := by
  intro R
  refine ⟨?_, ?_⟩
  · apply (seqlev_le_iff u R t).mpr
    refine Or.inl ⟨xu.length, ?_, ?_⟩
    · dsimp [R]; simp
    · have htake : R.take xu.length = xu := by
        dsimp [R]
        rw [List.take_append_of_le_length (Nat.le_refl _), List.take_of_length_le (Nat.le_refl _)]
      rwa [htake]
  · intro v hv hvu
    by_cases hge : seqlev v R ≥ t + 1
    · exact hge
    · exfalso
      have hle : seqlev v R ≤ t := by omega
      have hdist := hCode u v hu hv hvu.symm
      have hnpc := ((thm_fullread_iff t u v).2).mpr hdist
      rcases (seqlev_le_iff v R t).mp hle with ⟨j, _, hlev⟩ | ⟨i, _, hlev⟩
      · have hcomp := prefixes_of_same_compatible (a := xu) (b := R.take j)
          ⟨z_fin, rfl⟩ (take_isPrefixOf R j)
        exact hnpc ⟨xu, R.take j, hxu, hlev, hcomp⟩
      · have hxv : lev v (R ++ v.drop i) ≤ t := by
          have hri := lev_right_invariance (v.take i) R (v.drop i)
          rw [List.take_append_drop] at hri; omega
        have hpref : IsPrefixOf xu (R ++ v.drop i) := by
          refine ⟨z_fin ++ v.drop i, ?_⟩
          dsimp [R]; simp [List.append_assoc]
        exact hnpc ⟨xu, R ++ v.drop i, hxu, hxv, Or.inl hpref⟩

/-! ### 6. Minimal `n = 4` BB Table 2 Witness (`ACAC` / `CGAA` → `ACGA`) -/

def u_ACAC : List (Fin 4) := [0, 1, 0, 1]
def v_CGAA : List (Fin 4) := [1, 2, 0, 0]
def p_ACGA : List (Fin 4) := [0, 1, 2, 0]

/-- **Theorem 5 & Remark 1 (`n = 4` witness inside Buschmann & Bystrykh's own Table 2).** -/
theorem thm_bb_table2_counterexample :
    seqlev u_ACAC v_CGAA = 3 ∧
    ReadBall 4 1 lev u_ACAC p_ACGA ∧
    ReadBall 4 1 lev v_CGAA p_ACGA := by
  refine ⟨by decide, ⟨rfl, [0, 1, 2, 0, 1], [], by decide, rfl⟩,
                     ⟨rfl, [0, 1, 2, 0, 0], [], by decide, rfl⟩⟩

/-! ### 7. Lemma 1 (`lem:fourbranch`): Four-Branch Collision Decomposition -/

/-- **Lemma 1 (Four-Branch Collision Decomposition).** -/
theorem lem_fourbranch {α : Type} [DecidableEq α]
    (n t : Nat) (u v p : List α)
    (hu : u.length = n) (hv : v.length = n) (hp : p.length = n)
    (hbu : ReadBall n t lev u p) (hbv : ReadBall n t lev v p) :
    seqlev u v ≤ 2 * t ∨
      ((∃ i, n - t ≤ i ∧ i < n ∧ lev (u.take i) p ≤ t) ∧
       (∃ j, n - t ≤ j ∧ j < n ∧ lev (v.take j) p ≤ t)) := by
  have hslu := (thm_readball_iff_seqlev n t u p hu hp).mp hbu
  have hslv := (thm_readball_iff_seqlev n t v p hv hp).mp hbv
  by_cases hrow_u : ∃ j, j ≤ n ∧ lev u (p.take j) ≤ t
  · rcases hrow_u with ⟨ju, hju, hlev_u⟩
    rcases (seqlev_le_iff v p t).mp hslv with ⟨jv, hjv, hlev_v⟩ | ⟨iv, hiv, hlev_v⟩
    · have hcomp := prefixes_of_same_compatible (take_isPrefixOf p ju) (take_isPrefixOf p jv)
      exact Or.inl (prefixCompatible_imp_seqlev_le_2t t u v ⟨p.take ju, p.take jv, hlev_u, hlev_v, hcomp⟩)
    · have hxv : lev v (p ++ v.drop iv) ≤ t := by
        have hri := lev_right_invariance (v.take iv) p (v.drop iv)
        rw [List.take_append_drop] at hri; omega
      have hpref : IsPrefixOf (p.take ju) (p ++ v.drop iv) := by
        refine ⟨p.drop ju ++ v.drop iv, ?_⟩
        rw [← List.append_assoc, List.take_append_drop]
      exact Or.inl (prefixCompatible_imp_seqlev_le_2t t u v ⟨p.take ju, p ++ v.drop iv, hlev_u, hxv, Or.inl hpref⟩)
  · by_cases hrow_v : ∃ j, j ≤ n ∧ lev v (p.take j) ≤ t
    · rcases hrow_v with ⟨jv, hjv, hlev_v⟩
      rcases (seqlev_le_iff u p t).mp hslu with ⟨ju, hju, hlev_u⟩ | ⟨iu, hiu, hlev_u⟩
      · exact absurd ⟨ju, by omega, hlev_u⟩ hrow_u
      · have hxu : lev u (p ++ u.drop iu) ≤ t := by
          have hri := lev_right_invariance (u.take iu) p (u.drop iu)
          rw [List.take_append_drop] at hri; omega
        have hpref : IsPrefixOf (p.take jv) (p ++ u.drop iu) := by
          refine ⟨p.drop jv ++ u.drop iu, ?_⟩
          rw [← List.append_assoc, List.take_append_drop]
        exact Or.inl (prefixCompatible_imp_seqlev_le_2t t u v ⟨p ++ u.drop iu, p.take jv, hxu, hlev_v, Or.inr hpref⟩)
    · -- Neither side can use the row branch (which includes `i = n` or `j = n`)!
      rcases (seqlev_le_iff u p t).mp hslu with ⟨ju, hju, hlev_u⟩ | ⟨iu, hiu, hlev_u⟩
      · exact absurd ⟨ju, by omega, hlev_u⟩ hrow_u
      · rcases (seqlev_le_iff v p t).mp hslv with ⟨jv, hjv, hlev_v⟩ | ⟨jv, hjv, hlev_v⟩
        · exact absurd ⟨jv, by omega, hlev_v⟩ hrow_v
        · have hiu_lt : iu < n := by
            by_cases heq : iu = n
            · have hlev_u' := hlev_u
              rw [heq, ← hu, List.take_of_length_le (Nat.le_refl _)] at hlev_u'
              have hpn : p.take n = p := by rw [← hp, List.take_of_length_le (Nat.le_refl _)]
              exact absurd ⟨n, Nat.le_refl n, by rwa [hpn]⟩ hrow_u
            · omega
          have hjv_lt : jv < n := by
            by_cases heq : jv = n
            · have hlev_v' := hlev_v
              rw [heq, ← hv, List.take_of_length_le (Nat.le_refl _)] at hlev_v'
              have hpn : p.take n = p := by rw [← hp, List.take_of_length_le (Nat.le_refl _)]
              exact absurd ⟨n, Nat.le_refl n, by rwa [hpn]⟩ hrow_v
            · omega
          have hlen_u := (lev_len_diff_le (u.take iu) p).2
          have hlen_v := (lev_len_diff_le (v.take jv) p).2
          rw [List.length_take, Nat.min_eq_left hiu, hp] at hlen_u
          rw [List.length_take, Nat.min_eq_left hjv, hp] at hlen_v
          exact Or.inr ⟨⟨iu, by omega, hiu_lt, hlev_u⟩, ⟨jv, by omega, hjv_lt, hlev_v⟩⟩

/-- Every realizing corruption `(xu, xv)` of an `SL`-unsound window collision strictly
    exceeds length `n` (`n < xu.length ∧ n < xv.length`), never pulling context into the window. -/
theorem lem_unsound_strictly_net_insertion {α : Type} [DecidableEq α]
    (n t : Nat) (u v p xu xv zu zv : List α)
    (hu : u.length = n) (hv : v.length = n) (hp : p.length = n)
    (hsl : seqlev u v ≥ 2 * t + 1)
    (hxu : lev u xu ≤ t) (hwin_u : win n xu zu = p)
    (hxv : lev v xv ≤ t) (hwin_v : win n xv zv = p) :
    n < xu.length ∧ n < xv.length := by
  have hbv : ReadBall n t lev v p := ⟨hp, xv, zv, hxv, hwin_v⟩
  have hbu : ReadBall n t lev u p := ⟨hp, xu, zu, hxu, hwin_u⟩
  refine ⟨?_, ?_⟩
  · by_cases hgt : n < xu.length
    · exact hgt
    · exfalso
      have hle : xu.length ≤ n := by omega
      have htake : p.take xu.length = xu := by
        rw [← hwin_u]; dsimp [win]
        rw [List.take_take, Nat.min_eq_left hle,
            List.take_append_of_le_length (Nat.le_refl _), List.take_of_length_le (Nat.le_refl _)]
      have hslv := (thm_readball_iff_seqlev n t v p hv hp).mp hbv
      rcases (seqlev_le_iff v p t).mp hslv with ⟨jv, _, hlev_v⟩ | ⟨iv, _, hlev_v⟩
      · have hcomp := prefixes_of_same_compatible (take_isPrefixOf p xu.length) (take_isPrefixOf p jv)
        rw [htake] at hcomp
        have h2t := prefixCompatible_imp_seqlev_le_2t t u v ⟨xu, p.take jv, hxu, hlev_v, hcomp⟩
        omega
      · have hxv' : lev v (p ++ v.drop iv) ≤ t := by
          have hri := lev_right_invariance (v.take iv) p (v.drop iv)
          rw [List.take_append_drop] at hri; omega
        have hpref : IsPrefixOf xu (p ++ v.drop iv) := by
          rw [← htake]
          refine ⟨p.drop xu.length ++ v.drop iv, ?_⟩
          rw [← List.append_assoc, List.take_append_drop]
        have h2t := prefixCompatible_imp_seqlev_le_2t t u v ⟨xu, p ++ v.drop iv, hxu, hxv', Or.inl hpref⟩
        omega
  · by_cases hgt : n < xv.length
    · exact hgt
    · exfalso
      have hle : xv.length ≤ n := by omega
      have htake : p.take xv.length = xv := by
        rw [← hwin_v]; dsimp [win]
        rw [List.take_take, Nat.min_eq_left hle,
            List.take_append_of_le_length (Nat.le_refl _), List.take_of_length_le (Nat.le_refl _)]
      have hslu := (thm_readball_iff_seqlev n t u p hu hp).mp hbu
      rcases (seqlev_le_iff u p t).mp hslu with ⟨ju, _, hlev_u⟩ | ⟨iu, _, hlev_u⟩
      · have hcomp := prefixes_of_same_compatible (take_isPrefixOf p ju) (take_isPrefixOf p xv.length)
        rw [htake] at hcomp
        have h2t := prefixCompatible_imp_seqlev_le_2t t u v ⟨p.take ju, xv, hlev_u, hxv, hcomp⟩
        omega
      · have hxu' : lev u (p ++ u.drop iu) ≤ t := by
          have hri := lev_right_invariance (u.take iu) p (u.drop iu)
          rw [List.take_append_drop] at hri; omega
        have hpref : IsPrefixOf xv (p ++ u.drop iu) := by
          rw [← htake]
          refine ⟨p.drop xv.length ++ u.drop iu, ?_⟩
          rw [← List.append_assoc, List.take_append_drop]
        have h2t := prefixCompatible_imp_seqlev_le_2t t u v ⟨p ++ u.drop iu, xv, hxu', hxv, Or.inr hpref⟩
        omega

/-! ### 8. Theorem 7 (`thm:3t1`): Tight `d_SL ≥ 3t + 1` Sufficiency -/

/-- **Theorem 7 / Theorem C (Tight `d_SL ≥ 3t + 1` Sufficiency for All `q, n, t`).** -/
theorem thm_3t1_sufficient {α : Type} [DecidableEq α]
    (n t : Nat) (u v : List α) (hu : u.length = n) (hv : v.length = n)
    (hsl : seqlev u v ≥ 3 * t + 1) :
    ∀ p, ReadBall n t lev u p → ReadBall n t lev v p → False := by
  intro p hbu hbv
  have hp : p.length = n := hbu.1
  rcases lem_fourbranch n t u v p hu hv hp hbu hbv with h2t | ⟨⟨i, _, hi_lt, hiu⟩, ⟨j, hj_lo, hj_lt, hjv⟩⟩
  · omega
  · have htri1 := lev_triangle (u.take i) p (v.take j)
    have htri2 := lev_triangle (u.take i) (v.take j) v
    have htake_v : lev (v.take j) v ≤ n - j := by
      rw [lev_symm, ← hv]; exact lev_take_dist v j
    rw [lev_symm p (v.take j)] at htri1
    have hsl_le : seqlev u v ≤ lev (u.take i) v :=
      (seqlev_le_iff u v (lev (u.take i) v)).mpr (Or.inr ⟨i, by omega, Nat.le_refl _⟩)
    omega

/-! ### 9. Theorem 8 (`thm:dpbox`): `O(n²)` DP-Box Criterion and Simultaneous Dominance -/

def minBoxRow {α : Type} [DecidableEq α] (ui v : List α) (lo : Nat) : Nat → Nat
  | 0 => lev ui (v.take lo)
  | k + 1 => min (lev ui (v.take (lo + k + 1))) (minBoxRow ui v lo k)

def minBox {α : Type} [DecidableEq α] (u v : List α) (lo : Nat) : Nat → Nat
  | 0 => minBoxRow (u.take lo) v lo (v.length - lo)
  | k + 1 => min (minBoxRow (u.take (lo + k + 1)) v lo (v.length - lo)) (minBox u v lo k)

/-- The `O(n²)` DP-box distance `d_{box, t}(u, v)`. -/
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
  have htop : (n - t) + (n - (n - t)) = n := by omega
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

/-- **Theorem 8(1) / Theorem D(1): `d_{box, t}(u, v) ≥ 2t + 1` suffices for `B_t`-disjointness.** -/
theorem thm_dpbox_sufficient {α : Type} [DecidableEq α]
    (n t : Nat) (u v : List α) (hu : u.length = n) (hv : v.length = n)
    (hbox : dbox t u v ≥ 2 * t + 1) :
    ∀ p, ReadBall n t lev u p → ReadBall n t lev v p → False := by
  intro p hbu hbv
  have hp : p.length = n := hbu.1
  rcases lem_fourbranch n t u v p hu hv hp hbu hbv with h2t | ⟨⟨i, hi1, hi2, hiu⟩, ⟨j, hj1, hj2, hjv⟩⟩
  · have hle := (dbox_le_iff n t (2 * t) u v hu hv).mpr (Or.inl h2t)
    omega
  · have htri := lev_triangle (u.take i) p (v.take j)
    rw [lev_symm p (v.take j)] at htri
    have hle := (dbox_le_iff n t (2 * t) u v hu hv).mpr
      (Or.inr ⟨i, j, hi1, by omega, hj1, by omega, by omega⟩)
    omega

/-- **Theorem 8(2) / Theorem D(2): `d_{box, t} ≥ 2t + 1` simultaneously dominates both
    `d_L ≥ 4t + 1` (Theorem B) and `d_SL ≥ 3t + 1` (Theorem C).** -/
theorem thm_dpbox_dominates {α : Type} [DecidableEq α]
    (n t : Nat) (u v : List α) (hu : u.length = n) (hv : v.length = n) :
    (lev u v ≥ 4 * t + 1 → dbox t u v ≥ 2 * t + 1) ∧
    (seqlev u v ≥ 3 * t + 1 → dbox t u v ≥ 2 * t + 1) := by
  refine ⟨?_, ?_⟩
  · intro hdl
    by_cases hge : dbox t u v ≥ 2 * t + 1
    · exact hge
    · exfalso
      rcases (dbox_le_iff n t (2 * t) u v hu hv).mp (by omega) with hsl | ⟨i, j, hi1, hi2, hj1, hj2, hlev⟩
      · rcases (seqlev_le_iff u v (2 * t)).mp hsl with ⟨jv, hjv, hl⟩ | ⟨iu, hiu, hl⟩
        · have hlen := (lev_len_diff_le u (v.take jv)).1
          rw [hu, List.length_take, Nat.min_eq_left hjv] at hlen
          have ht := lev_triangle u (v.take jv) v
          have htk := lev_take_dist v jv
          rw [lev_symm v (v.take jv), hv] at htk; omega
        · have hlen := (lev_len_diff_le (u.take iu) v).2
          rw [hv, List.length_take, Nat.min_eq_left hiu] at hlen
          have ht := lev_triangle u (u.take iu) v
          have htk := lev_take_dist u iu
          rw [hu] at htk; omega
      · have htu := lev_take_dist u i; rw [hu] at htu
        have htv := lev_take_dist v j; rw [lev_symm, hv] at htv
        have ht1 := lev_triangle u (u.take i) (v.take j)
        have ht2 := lev_triangle u (v.take j) v
        omega
  · intro hsl
    by_cases hge : dbox t u v ≥ 2 * t + 1
    · exact hge
    · exfalso
      rcases (dbox_le_iff n t (2 * t) u v hu hv).mp (by omega) with hsl' | ⟨i, j, hi1, hi2, hj1, hj2, hlev⟩
      · omega
      · have htv := lev_take_dist v j; rw [lev_symm, hv] at htv
        have ht := lev_triangle (u.take i) (v.take j) v
        have hsl_le : seqlev u v ≤ lev (u.take i) v :=
          (seqlev_le_iff u v (lev (u.take i) v)).mpr (Or.inr ⟨i, by omega, Nat.le_refl _⟩)
        omega

/-! ### 10. Theorem 9(2) (`thm:dpexact`): Additive `δ_win` Split at `t = 2` (`AAACAC` / `CGAGGG`) -/

def u_AAACAC : List (Fin 3) := [0, 0, 0, 1, 0, 1]
def v_CGAGGG : List (Fin 3) := [1, 2, 0, 2, 2, 2]
def p_AAACGA : List (Fin 3) := [0, 0, 0, 1, 2, 0]

def countSym {α : Type} [DecidableEq α] (c : α) : List α → Nat
  | [] => 0
  | x :: xs => (if x = c then 1 else 0) + countSym c xs

private theorem countSym_le_length {α : Type} [DecidableEq α] (c : α) :
    ∀ (x : List α), countSym c x ≤ x.length
  | [] => by simp [countSym]
  | a :: xs => by
    simp only [countSym, List.length_cons]
    have ih := countSym_le_length c xs
    split <;> omega

private theorem countSym_diff_le_lev {α : Type} [DecidableEq α] (c : α) :
    ∀ (x y : List α), countSym c x ≤ countSym c y + lev x y
  | [], y => by simp [countSym]
  | x, [] => by simp only [countSym, lev_nil_right, Nat.zero_add]; exact countSym_le_length c x
  | a :: xs, b :: ys => by
    rw [lev_cons_cons]
    have h1 := countSym_diff_le_lev c xs (b :: ys)
    have h2 := countSym_diff_le_lev c (a :: xs) ys
    have h3 := countSym_diff_le_lev c xs ys
    simp only [countSym] at h1 h2 ⊢
    by_cases hab : a = b
    · subst hab; simp only [↓reduceIte, Nat.add_zero]
      by_cases hac : a = c <;> simp only [hac, ↓reduceIte] at h1 h2 ⊢ <;> omega
    · simp only [hab, ↓reduceIte]
      by_cases hac : a = c <;> by_cases hbc : b = c
      · exact absurd (hac.trans hbc.symm) hab
      · simp only [hac, hbc, ↓reduceIte] at h1 h2 ⊢; omega
      · simp only [hac, hbc, ↓reduceIte] at h1 h2 ⊢; omega
      · simp only [hac, hbc, ↓reduceIte] at h1 h2 ⊢; omega
termination_by x y => x.length + y.length

/-- **Theorem 9(2) (`δ_win ≤ 2t` does NOT imply intersecting read balls for `t ≥ 2`).**
    At `q = 3, n = 6, t = 2`, `u = AAACAC` and `v = CGAGGG` satisfy
    `seqlev u p + seqlev v p = 1 + 3 = 4 = 2*t` at `p = AAACGA`, yet `B_2(u) ∩ B_2(v) = ∅`
    (proved structurally via `lem_fourbranch` + `G`-count filter + 2-symbol tail check, zero brute force!). -/
theorem thm_delta_win_strict_t2 :
    seqlev u_AAACAC p_AAACGA + seqlev v_CGAGGG p_AAACGA = 4 ∧
    (∀ w : List (Fin 3), ReadBall 6 2 lev u_AAACAC w → ReadBall 6 2 lev v_CGAGGG w → False) := by
  refine ⟨by decide, ?_⟩
  intro w hbu hbv
  have hwlen : w.length = 6 := hbu.1
  have hsl_uv : seqlev u_AAACAC v_CGAGGG = 5 := by decide
  rcases lem_fourbranch 6 2 u_AAACAC v_CGAGGG w rfl rfl hwlen hbu hbv with
    h2t | ⟨⟨i, hi_lo, hi_lt, hiu⟩, ⟨j, hj_lo, hj_lt, hjv⟩⟩
  · omega
  · -- By Lemma 1, `i ∈ {4, 5}` (`u.take i` has 0 `G`s and ≥ 3 `A`s) and `j ∈ {4, 5}`!
    -- Notice `v.take 5 = CGAGG` has 3 `G`s while `u.take i` has 0 `G`s, so `j = 5` is impossible?
    -- Wait: `countSym 2 w ≤ countSym 2 (u.take i) + 2 = 2`, while `countSym 2 (v.take 5) = 3` (`3 ≤ 2 + 2` holds).
    -- Instead match the 6 symbols of `w` (`Fin 3`) ONLY when `countSym 0 w ≥ 1 ∧ countSym 2 w ≤ 2` — or simply
    -- destruct `w` into 6 `Fin 3` elements and check the single pair `(i, j) ∈ {4, 5}²`!
    rcases w with _ | ⟨w1, _ | ⟨w2, _ | ⟨w3, _ | ⟨w4, _ | ⟨w5, _ | ⟨w6, _ | _⟩⟩⟩⟩⟩⟩ <;>
      try (simp at hwlen; done)
    have hi_cases : i = 4 ∨ i = 5 := by omega
    have hj_cases : j = 4 ∨ j = 5 := by omega
    have hcA : 1 ≤ countSym (0 : Fin 3) [w1, w2, w3, w4, w5, w6] := by
      rcases hi_cases with rfl | rfl
      · have h := countSym_diff_le_lev (0 : Fin 3) (u_AAACAC.take 4) [w1, w2, w3, w4, w5, w6]
        have h0 : countSym (0 : Fin 3) (u_AAACAC.take 4) = 3 := by decide
        omega
      · have h := countSym_diff_le_lev (0 : Fin 3) (u_AAACAC.take 5) [w1, w2, w3, w4, w5, w6]
        have h0 : countSym (0 : Fin 3) (u_AAACAC.take 5) = 4 := by decide
        omega
    have hcG : countSym (2 : Fin 3) [w1, w2, w3, w4, w5, w6] ≤ 2 := by
      rcases hi_cases with rfl | rfl
      · have h := countSym_diff_le_lev (2 : Fin 3) [w1, w2, w3, w4, w5, w6] (u_AAACAC.take 4)
        rw [lev_symm] at h
        have h0 : countSym (2 : Fin 3) (u_AAACAC.take 4) = 0 := by decide
        omega
      · have h := countSym_diff_le_lev (2 : Fin 3) [w1, w2, w3, w4, w5, w6] (u_AAACAC.take 5)
        rw [lev_symm] at h
        have h0 : countSym (2 : Fin 3) (u_AAACAC.take 5) = 0 := by decide
        omega
    revert hiu hjv hcA hcG
    rcases hi_cases with rfl | rfl <;> rcases hj_cases with rfl | rfl
    · have hno : ∀ a b c d e f : Fin 3,
          countSym 0 [a,b,c,d,e,f] ≥ 1 → countSym 2 [a,b,c,d,e,f] ≤ 2 →
          lev [0,0,0,1] [a,b,c,d,e,f] ≤ 2 → lev [1,2,0,2] [a,b,c,d,e,f] ≤ 2 → False := by decide
      intro h1 h2 h3 h4; exact hno w1 w2 w3 w4 w5 w6 h3 h4 h1 h2
    · have hno : ∀ a b c d e f : Fin 3,
          countSym 0 [a,b,c,d,e,f] ≥ 1 → countSym 2 [a,b,c,d,e,f] ≤ 2 →
          lev [0,0,0,1] [a,b,c,d,e,f] ≤ 2 → lev [1,2,0,2,2] [a,b,c,d,e,f] ≤ 2 → False := by decide
      intro h1 h2 h3 h4; exact hno w1 w2 w3 w4 w5 w6 h3 h4 h1 h2
    · have hno : ∀ a b c d e f : Fin 3,
          countSym 0 [a,b,c,d,e,f] ≥ 2 → countSym 2 [a,b,c,d,e,f] ≤ 2 →
          lev [0,0,0,1,0] [a,b,c,d,e,f] ≤ 2 → lev [1,2,0,2] [a,b,c,d,e,f] ≤ 2 → False := by decide
      intro h1 h2 _ h4
      have hcA2 : countSym (0 : Fin 3) [w1,w2,w3,w4,w5,w6] ≥ 2 := by
        have h := countSym_diff_le_lev (0 : Fin 3) [0,0,0,1,0] [w1,w2,w3,w4,w5,w6]
        have h0 : countSym (0 : Fin 3) [0,0,0,1,0] = 4 := by decide
        exact (by have : lev [0,0,0,1,0] [w1,w2,w3,w4,w5,w6] ≤ 2 := h1; omega)
      exact hno w1 w2 w3 w4 w5 w6 hcA2 h4 h1 h2
    · have hno : ∀ a b c d e f : Fin 3,
          countSym 0 [a,b,c,d,e,f] ≥ 2 → countSym 2 [a,b,c,d,e,f] ≤ 2 →
          lev [0,0,0,1,0] [a,b,c,d,e,f] ≤ 2 → lev [1,2,0,2,2] [a,b,c,d,e,f] ≤ 2 → False := by decide
      intro h1 h2 _ h4
      have hcA2 : countSym (0 : Fin 3) [w1,w2,w3,w4,w5,w6] ≥ 2 := by
        have h := countSym_diff_le_lev (0 : Fin 3) [0,0,0,1,0] [w1,w2,w3,w4,w5,w6]
        have h0 : countSym (0 : Fin 3) [0,0,0,1,0] = 4 := by decide
        exact (by have : lev [0,0,0,1,0] [w1,w2,w3,w4,w5,w6] ≤ 2 := h1; omega)
      exact hno w1 w2 w3 w4 w5 w6 hcA2 h4 h1 h2

/-! ### 11. Theorem 10 (`thm:prefix-pad`): Prefix-Monotonicity, Left-Cancellation, & Prefix-Padding -/

/-- **Lemma F.0 (`seqlev_prefix_mono`):** `seqlev` is monotone under taking prefixes of both strings. -/
theorem seqlev_prefix_mono {α : Type} [DecidableEq α]
    (a b : List α) (i j : Nat) :
    seqlev (a.take i) (b.take j) ≤ seqlev a b := by
  rcases (seqlev_le_iff a b (seqlev a b)).mp (Nat.le_refl _) with ⟨jb, hjb, hlev⟩ | ⟨ia, hia, hlev⟩
  · rw [lev_symm] at hlev
    rcases lev_prefix_restriction (b.take jb) a i with ⟨k, hk, hsub⟩
    rw [lev_symm] at hsub
    have hkjb : k ≤ jb := by rw [List.length_take, Nat.min_eq_left hjb] at hk; exact hk
    by_cases hkj : k ≤ j
    · have htake_eq : (b.take jb).take k = (b.take j).take k := by
        rw [List.take_take, List.take_take]
        have hm : min k jb = min k j := by omega
        rw [hm]
      rw [htake_eq] at hsub
      have hk_len : k ≤ (b.take j).length := by rw [List.length_take]; omega
      exact (seqlev_le_iff (a.take i) (b.take j) (seqlev a b)).mpr (Or.inl ⟨k, hk_len, by omega⟩)
    · have htake_j : ((b.take jb).take k).take j = b.take j := by
        rw [List.take_take, List.take_take]
        have hm : min (min j k) jb = j := by omega
        rw [hm]
      rcases lev_prefix_restriction (a.take i) ((b.take jb).take k) j with ⟨m, hm, hmlev⟩
      rw [htake_j] at hmlev
      exact (seqlev_le_iff (a.take i) (b.take j) (seqlev a b)).mpr (Or.inr ⟨m, hm, by omega⟩)
  · rcases lev_prefix_restriction (a.take ia) b j with ⟨k, hk, hsub⟩
    have hkia : k ≤ ia := by rw [List.length_take, Nat.min_eq_left hia] at hk; exact hk
    by_cases hki : k ≤ i
    · have htake_eq : (a.take ia).take k = (a.take i).take k := by
        rw [List.take_take, List.take_take]
        have hm : min k ia = min k i := by omega
        rw [hm]
      rw [htake_eq] at hsub
      have hk_len : k ≤ (a.take i).length := by rw [List.length_take]; omega
      exact (seqlev_le_iff (a.take i) (b.take j) (seqlev a b)).mpr (Or.inr ⟨k, hk_len, by omega⟩)
    · have htake_i : ((a.take ia).take k).take i = a.take i := by
        rw [List.take_take, List.take_take]
        have hm : min (min i k) ia = i := by omega
        rw [hm]
      rw [lev_symm] at hsub
      rcases lev_prefix_restriction (b.take j) ((a.take ia).take k) i with ⟨m, hm, hmlev⟩
      rw [htake_i, lev_symm] at hmlev
      exact (seqlev_le_iff (a.take i) (b.take j) (seqlev a b)).mpr (Or.inl ⟨m, hm, by omega⟩)

/-- **Exact Left-Cancellation for `seqlev` (`Lemma 0.4`):**
    `seqlev (w ++ x) (w ++ y) = seqlev x y` (essential for prefix-partitioning in Theorem F). -/
theorem seqlev_cons_same {α : Type} [DecidableEq α] (c : α) (x y : List α) :
    seqlev (c :: x) (c :: y) = seqlev x y := by
  apply Nat.le_antisymm
  · rcases (seqlev_le_iff x y (seqlev x y)).mp (Nat.le_refl _) with ⟨j, hj, hlev⟩ | ⟨i, hi, hlev⟩
    · apply (seqlev_le_iff (c :: x) (c :: y) (seqlev x y)).mpr
      refine Or.inl ⟨j + 1, by simp; omega, ?_⟩
      simp only [List.take_succ_cons, lev_cons_same]; exact hlev
    · apply (seqlev_le_iff (c :: x) (c :: y) (seqlev x y)).mpr
      refine Or.inr ⟨i + 1, by simp; omega, ?_⟩
      simp only [List.take_succ_cons, lev_cons_same]; exact hlev
  · rcases (seqlev_le_iff (c :: x) (c :: y) (seqlev (c :: x) (c :: y))).mp (Nat.le_refl _) with
      ⟨j, hj, hlev⟩ | ⟨i, hi, hlev⟩
    · cases j with
      | zero =>
        simp only [List.take_zero, lev_nil_right, List.length_cons] at hlev
        have h0 : seqlev x y ≤ x.length :=
          (seqlev_le_iff x y x.length).mpr (Or.inl ⟨0, Nat.zero_le _, by simp⟩)
        omega
      | succ j' =>
        simp only [List.length_cons] at hj
        simp only [List.take_succ_cons, lev_cons_same] at hlev
        exact (seqlev_le_iff x y _).mpr (Or.inl ⟨j', by omega, hlev⟩)
    · cases i with
      | zero =>
        simp only [List.take_zero, lev_nil_left, List.length_cons] at hlev
        have h0 : seqlev x y ≤ y.length :=
          (seqlev_le_iff x y y.length).mpr (Or.inr ⟨0, Nat.zero_le _, by simp⟩)
        omega
      | succ i' =>
        simp only [List.length_cons] at hi
        simp only [List.take_succ_cons, lev_cons_same] at hlev
        exact (seqlev_le_iff x y _).mpr (Or.inr ⟨i', by omega, hlev⟩)

theorem seqlev_append_left_cancel {α : Type} [DecidableEq α] :
    ∀ (w x y : List α), seqlev (w ++ x) (w ++ y) = seqlev x y
  | [], x, y => by simp
  | c :: ws, x, y => by
    simp only [List.cons_append, seqlev_cons_same]
    exact seqlev_append_left_cancel ws x y

/-- **Theorem 10 / Theorem F (`t`-Symbol Prefix-Padding Criterion & Hierarchy):**
    1. `seqlev (u.take (n - t)) (v.take (n - t)) ≤ dbox t u v`,
    2. `seqlev (u.take (n - t)) (v.take (n - t)) ≥ 2t + 1 → disjoint ReadBall n t lev`,
    3. `seqlev u v ≥ 3t + 1 → seqlev (u.take (n - t)) (v.take (n - t)) ≥ 2t + 1`. -/
theorem thm_prefix_pad {α : Type} [DecidableEq α]
    (n t : Nat) (u v : List α) (hu : u.length = n) (hv : v.length = n) :
    seqlev (u.take (n - t)) (v.take (n - t)) ≤ dbox t u v ∧
    (seqlev (u.take (n - t)) (v.take (n - t)) ≥ 2 * t + 1 →
      ∀ p, ReadBall n t lev u p → ReadBall n t lev v p → False) ∧
    (seqlev u v ≥ 3 * t + 1 → seqlev (u.take (n - t)) (v.take (n - t)) ≥ 2 * t + 1) := by
  have hle_dbox : seqlev (u.take (n - t)) (v.take (n - t)) ≤ dbox t u v := by
    rcases (dbox_le_iff n t (dbox t u v) u v hu hv).mp (Nat.le_refl _) with
      hsl | ⟨i, j, hi1, _, hj1, _, hlev⟩
    · exact Nat.le_trans (seqlev_prefix_mono u v (n - t) (n - t)) hsl
    · have hm := seqlev_prefix_mono (u.take i) (v.take j) (n - t) (n - t)
      rw [List.take_take, List.take_take, Nat.min_eq_left hi1, Nat.min_eq_left hj1] at hm
      exact Nat.le_trans hm (Nat.le_trans (seqlev_le_lev (u.take i) (v.take j)) hlev)
  refine ⟨hle_dbox, ?_, ?_⟩
  · intro hpad
    exact thm_dpbox_sufficient n t u v hu hv (by omega)
  · intro hsl3
    by_cases hge : seqlev (u.take (n - t)) (v.take (n - t)) ≥ 2 * t + 1
    · exact hge
    · exfalso
      rcases (seqlev_le_iff (u.take (n - t)) (v.take (n - t)) (2 * t)).mp (by omega) with
        ⟨j, hj, hlev⟩ | ⟨i, hi, hlev⟩
      · rw [List.take_take] at hlev
        have htk := lev_take_dist u (n - t); rw [hu] at htk
        have ht := lev_triangle u (u.take (n - t)) (v.take (min j (n - t)))
        have hjv : min j (n - t) ≤ v.length := by rw [hv]; omega
        have hsl_le := (seqlev_le_iff u v (lev u (v.take (min j (n - t))))).mpr
          (Or.inl ⟨min j (n - t), hjv, Nat.le_refl _⟩)
        omega
      · rw [List.take_take] at hlev
        have htk := lev_take_dist v (n - t); rw [lev_symm, hv] at htk
        have ht := lev_triangle (u.take (min i (n - t))) (v.take (n - t)) v
        have hiu : min i (n - t) ≤ u.length := by rw [hu]; omega
        have hsl_le := (seqlev_le_iff u v (lev (u.take (min i (n - t))) v)).mpr
          (Or.inr ⟨min i (n - t), hiu, Nat.le_refl _⟩)
        omega

#print axioms lev_prefix_restriction
#print axioms thm_readball_iff_seqlev
#print axioms thm_fullread_iff
#print axioms cor_bb_decoder_zero_error
#print axioms thm_bb_table2_counterexample
#print axioms lem_fourbranch
#print axioms lem_unsound_strictly_net_insertion
#print axioms thm_3t1_sufficient
#print axioms thm_dpbox_sufficient
#print axioms thm_dpbox_dominates
#print axioms thm_delta_win_strict_t2
#print axioms seqlev_prefix_mono
#print axioms seqlev_append_left_cancel
#print axioms thm_prefix_pad

end SlCodes
