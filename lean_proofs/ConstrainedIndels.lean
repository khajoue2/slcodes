/-
  ConstrainedIndels.lean
  Machine-checked proofs of the three core combinatorial lemmas for homopolymer-constrained
  single-indel codes (Section 4 of `slcodes.tex`) in pure Lean 4 Core
  (zero external dependencies, zero `sorry`).

  Proved here:
    1. Lemma 1 (`lem_del1_ball_size`):
         The single-deletion ball `D_1(x)` (represented as a duplicate-free list `del1Unique x`
         characterizing `Del1 x y`) has cardinality exactly `runs x`.
    2. Lemma 2 (`lem_runs_mul_ge_length`, `lem_runs_ge_ceil`):
         Every string `x` with `maxrun x ≤ h` satisfies `x.length ≤ runs x * h`,
         and for `h > 0`, `runs x ≥ ⌈x.length / h⌉ = (x.length + h - 1) / h`.
    3. Lemma 3 (`lem_run_merge`, `lem_run_merge_tight`):
         If `maxrun x ≤ h` and `y ∈ D_1(x)` (`Del1 x y`), then `maxrun y ≤ 2 * h`.
         Tightness: for any `a ≠ b` and `h ≥ 1`, `x = a^h ++ [b] ++ a^h` satisfies
         `x.length = 2 * h + 1`, `maxrun x ≤ h`, `Del1 x (a^(2*h))`, and
         `maxrun (a^(2*h)) = 2 * h`.
-/

namespace SlCodes

/-! ### 1. Homopolymer runs, max run length, and single-deletion relation -/

/-- Length of the leading run of symbol `a` in `x`. -/
def headRun {α : Type} [DecidableEq α] (a : α) : List α → Nat
  | [] => 0
  | b :: xs => if a = b then headRun a xs + 1 else 0

/-- Drop the entire leading run of symbol `a` from `x`. -/
def dropRun {α : Type} [DecidableEq α] (a : α) : List α → List α
  | [] => []
  | b :: xs => if a = b then dropRun a xs else b :: xs

/-- Maximal homopolymer run length in `x` (`0` for the empty string). -/
def maxrun {α : Type} [DecidableEq α] : List α → Nat
  | [] => 0
  | a :: xs => max (headRun a xs + 1) (maxrun xs)

/-- Number of maximal homopolymer runs in `x`. -/
def runs {α : Type} [DecidableEq α] : List α → Nat
  | [] => 0
  | [_] => 1
  | a :: b :: xs => (if a = b then 0 else 1) + runs (b :: xs)

/-- Single-deletion relation: `Del1 x y` means `y ∈ D_1(x)` (`y` is obtained by
    deleting one symbol from `x`). -/
inductive Del1 {α : Type} : List α → List α → Prop
  | here (a : α) (xs : List α) : Del1 (a :: xs) xs
  | there (a : α) {xs ys : List α} : Del1 xs ys → Del1 (a :: xs) (a :: ys)

/-- Duplicate-free enumeration of the single-deletion ball `D_1(x)` (one deletion per run). -/
def del1Unique {α : Type} [DecidableEq α] : List α → List (List α)
  | [] => []
  | [_] => [[]]
  | a :: b :: xs =>
    if a = b then
      (del1Unique (b :: xs)).map (a :: ·)
    else
      (b :: xs) :: (del1Unique (b :: xs)).map (a :: ·)

/-! ### 2. Lemma 1: Single-deletion ball size `|D_1(x)| = runs(x)` -/

theorem del1Unique_length {α : Type} [DecidableEq α] :
    ∀ (x : List α), (del1Unique x).length = runs x
  | [] => rfl
  | [_] => rfl
  | a :: b :: xs => by
    simp only [del1Unique, runs]
    split
    · simp [List.length_map, del1Unique_length (b :: xs)]
    · simp [List.length_map, del1Unique_length (b :: xs)]
      omega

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

/-- Duplicate-free predicate on lists. -/
inductive NoDup {α : Type} : List α → Prop
  | nil : NoDup []
  | cons {a : α} {xs : List α} : a ∉ xs → NoDup xs → NoDup (a :: xs)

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

/-- **Lemma 1 (Single-deletion ball size; Levenshtein).**
    `del1Unique x` is a duplicate-free enumeration of `D_1(x)` of size `runs x`. -/
theorem lem_del1_ball_size {α : Type} [DecidableEq α] (x : List α) :
    NoDup (del1Unique x) ∧
    (∀ y, y ∈ del1Unique x ↔ Del1 x y) ∧
    (del1Unique x).length = runs x :=
  ⟨del1Unique_noDup x, mem_del1Unique_iff x, del1Unique_length x⟩

/-! ### 3. Lemma 2: Run count lower bound `runs(x) ≥ ⌈n / h⌉` -/

theorem headRun_le_maxrun {α : Type} [DecidableEq α] (c : α) :
    ∀ (x : List α), headRun c x ≤ maxrun x
  | [] => by simp [headRun, maxrun]
  | a :: xs => by
    simp only [headRun, maxrun]
    by_cases hca : c = a
    · subst hca; simp only [↓reduceIte]; omega
    · simp only [hca, ↓reduceIte]; omega

theorem headRun_add_dropRun_length {α : Type} [DecidableEq α] (a : α) :
    ∀ (x : List α), headRun a x + (dropRun a x).length = x.length
  | [] => by simp [headRun, dropRun]
  | b :: xs => by
    simp only [headRun, dropRun, List.length_cons]
    by_cases hab : a = b
    · simp only [hab, ↓reduceIte]
      have ih := headRun_add_dropRun_length b xs
      omega
    · simp only [hab, ↓reduceIte, List.length_cons]; omega

theorem maxrun_dropRun_le {α : Type} [DecidableEq α] (a : α) :
    ∀ (x : List α), maxrun (dropRun a x) ≤ maxrun x
  | [] => by simp [dropRun, maxrun]
  | b :: xs => by
    simp only [dropRun]
    by_cases hab : a = b
    · simp only [hab, ↓reduceIte]
      have ih := maxrun_dropRun_le b xs
      simp only [maxrun]
      omega
    · simp only [hab, ↓reduceIte]; exact Nat.le_refl _

theorem runs_cons_eq {α : Type} [DecidableEq α] (a : α) :
    ∀ (xs : List α), runs (a :: xs) = 1 + runs (dropRun a xs)
  | [] => by simp [runs, dropRun]
  | b :: ys => by
    simp only [runs, dropRun]
    by_cases hab : a = b
    · subst hab
      simp only [↓reduceIte, Nat.zero_add]
      exact runs_cons_eq a ys
    · simp only [hab, ↓reduceIte]

/-- **Lemma 2a (Run-count product bound):** If `maxrun x ≤ h`, then `|x| ≤ runs(x) * h`. -/
theorem lem_runs_mul_ge_length {α : Type} [DecidableEq α] (h : Nat) :
    ∀ (x : List α), maxrun x ≤ h → x.length ≤ runs x * h
  | [], _ => by simp [runs]
  | a :: xs, hmax => by
    have hlen := headRun_add_dropRun_length a xs
    have hdrop_len : (dropRun a xs).length < (a :: xs).length := by
      simp only [List.length_cons]; omega
    have hdrop_max : maxrun (dropRun a xs) ≤ h := by
      have h1 := maxrun_dropRun_le a xs
      simp only [maxrun] at hmax
      omega
    have ih := lem_runs_mul_ge_length h (dropRun a xs) hdrop_max
    have hhead : headRun a xs + 1 ≤ h := by
      simp only [maxrun] at hmax; omega
    have hruns : runs (a :: xs) = 1 + runs (dropRun a xs) := runs_cons_eq a xs
    rw [hruns, Nat.add_mul, Nat.one_mul]
    simp only [List.length_cons]
    omega
termination_by x _ => x.length

/-- **Lemma 2b (Ceiling form):** For `h > 0`, `maxrun x ≤ h → ⌈|x| / h⌉ ≤ runs(x)`. -/
theorem lem_runs_ge_ceil {α : Type} [DecidableEq α] {h : Nat} (hh : 0 < h)
    {x : List α} (hmax : maxrun x ≤ h) :
    (x.length + h - 1) / h ≤ runs x := by
  have hmul : x.length ≤ runs x * h := lem_runs_mul_ge_length h x hmax
  have hlt : x.length + h - 1 < h * (runs x + 1) := by
    rw [Nat.mul_comm, Nat.add_mul, Nat.one_mul]; omega
  have hdiv : (x.length + h - 1) / h < runs x + 1 := Nat.div_lt_of_lt_mul hlt
  omega

/-! ### 4. Lemma 3: Run-Merge Lemma (`maxrun y ≤ 2h`) and Tightness (`a^h b a^h`) -/

/-- Strengthened inductive invariant for single deletion on leading runs:
    deleting one symbol increases any leading run by at most `h`. -/
theorem headRun_del1_le {α : Type} [DecidableEq α] {h : Nat} (c : α) {x y : List α}
    (hx : maxrun x ≤ h) (hdel : Del1 x y) :
    headRun c y ≤ headRun c x + h := by
  induction hdel with
  | here a xs =>
    have h1 := headRun_le_maxrun c xs
    simp only [maxrun] at hx
    omega
  | @there a xs ys _ ih =>
    have hxs : maxrun xs ≤ h := by simp only [maxrun] at hx; omega
    have hih := ih hxs
    simp only [headRun]
    by_cases hca : c = a
    · subst hca; simp only [↓reduceIte]; omega
    · simp only [hca, ↓reduceIte]; omega

/-- **Lemma 3 (Run-Merge Lemma).**
    If `maxrun x ≤ h` and `y ∈ D_1(x)` (`Del1 x y`), then `maxrun y ≤ 2 * h`. -/
theorem lem_run_merge {α : Type} [DecidableEq α] {h : Nat} {x y : List α}
    (hx : maxrun x ≤ h) (hdel : Del1 x y) :
    maxrun y ≤ 2 * h := by
  induction hdel with
  | here a xs =>
    simp only [maxrun] at hx
    omega
  | @there a xs ys hdel' ih =>
    have hxs : maxrun xs ≤ h := by simp only [maxrun] at hx; omega
    have hih := ih hxs
    have hhr := headRun_del1_le a hxs hdel'
    have hxa : headRun a xs + 1 ≤ h := by simp only [maxrun] at hx; omega
    simp only [maxrun]
    omega

/-! ### 5. Tightness witness `a^h b a^h → a^(2h)` -/

theorem headRun_replicate {α : Type} [DecidableEq α] (c a : α) :
    ∀ k, headRun c (List.replicate k a) = if c = a then k else 0
  | 0 => by simp [headRun]
  | k + 1 => by
    simp only [List.replicate_succ, headRun]
    rw [headRun_replicate c a k]
    split <;> simp

theorem maxrun_replicate {α : Type} [DecidableEq α] (a : α) :
    ∀ k, maxrun (List.replicate k a) = k
  | 0 => by simp [maxrun]
  | k + 1 => by
    simp only [List.replicate_succ, maxrun]
    rw [headRun_replicate, maxrun_replicate a k]
    simp

theorem headRun_replicate_append_ne {α : Type} [DecidableEq α] {a b : α} (hab : a ≠ b)
    (ys : List α) :
    ∀ k, headRun a (List.replicate k a ++ b :: ys) = k
  | 0 => by simp [headRun, hab]
  | k + 1 => by
    simp only [List.replicate_succ, List.cons_append, headRun, ↓reduceIte]
    rw [headRun_replicate_append_ne hab ys k]

theorem maxrun_replicate_append_ne {α : Type} [DecidableEq α] {a b : α} (hab : a ≠ b)
    (ys : List α) :
    ∀ k, maxrun (List.replicate k a ++ b :: ys) ≤ max k (maxrun (b :: ys))
  | 0 => by simp
  | k + 1 => by
    simp only [List.replicate_succ, List.cons_append]
    change max (headRun a (List.replicate k a ++ b :: ys) + 1)
               (maxrun (List.replicate k a ++ b :: ys)) ≤
           max (k + 1) (maxrun (b :: ys))
    rw [headRun_replicate_append_ne hab ys k]
    have ih := maxrun_replicate_append_ne hab ys k
    omega

theorem del1_append_left {α : Type} {xs ys : List α} (h : Del1 xs ys) :
    ∀ (w : List α), Del1 (w ++ xs) (w ++ ys)
  | [] => h
  | a :: ws => Del1.there a (del1_append_left h ws)

theorem replicate_add_len {α : Type} (c : α) :
    ∀ k m, List.replicate (k + m) c = List.replicate k c ++ List.replicate m c
  | 0, m => by simp
  | k + 1, m => by
    have h : k + 1 + m = (k + m) + 1 := by omega
    rw [h, List.replicate_succ, List.replicate_succ, List.cons_append, replicate_add_len c k m]

/-- **Tightness of the Run-Merge Lemma (`a^h b a^h`).**
    For any `a ≠ b` and `h ≥ 1`, `x = a^h ++ [b] ++ a^h` has length `2h + 1` and
    `maxrun x ≤ h`, while deleting the middle `b` yields `y = a^(2h)` with
    `Del1 x y` and `maxrun y = 2 * h`. -/
theorem lem_run_merge_tight {α : Type} [DecidableEq α] {a b : α} (hab : a ≠ b)
    (h : Nat) (hh : 1 ≤ h) :
    let x := List.replicate h a ++ [b] ++ List.replicate h a
    let y := List.replicate (2 * h) a
    x.length = 2 * h + 1 ∧ maxrun x ≤ h ∧ Del1 x y ∧ maxrun y = 2 * h := by
  have hx_eq : List.replicate h a ++ [b] ++ List.replicate h a =
      List.replicate h a ++ (b :: List.replicate h a) := by
    simp [List.append_assoc]
  have hy_eq : List.replicate (2 * h) a = List.replicate h a ++ List.replicate h a := by
    have h2 : 2 * h = h + h := by omega
    rw [h2, replicate_add_len]
  refine ⟨?_, ?_, ?_, maxrun_replicate a (2 * h)⟩
  · simp [List.length_append, List.length_replicate]; omega
  · rw [hx_eq]
    have h1 := maxrun_replicate_append_ne hab (List.replicate h a) h
    have h2 : maxrun (b :: List.replicate h a) ≤ h := by
      simp only [maxrun]
      rw [headRun_replicate, maxrun_replicate]
      have hba : b ≠ a := hab.symm
      simp only [hba, ↓reduceIte]
      omega
    omega
  · rw [hx_eq, hy_eq]
    exact del1_append_left (Del1.here b (List.replicate h a)) (List.replicate h a)

#print axioms lem_del1_ball_size
#print axioms lem_runs_mul_ge_length
#print axioms lem_runs_ge_ceil
#print axioms lem_run_merge
#print axioms lem_run_merge_tight

end SlCodes
