/-
  GuardsAndBarriers.lean
  Machine-checked proofs of q-ary single-deletion insertion cliques & the sum-class
  partition barrier (Remark 3 / `rem:qary-gap`, Lemmas A & B), adaptive 2-bit & DNA
  complement-suffix homopolymer preservation, bit-channel lifting, & sharpness witnesses
  (Theorem 16 / `thm:adapt-vt`), and constant-guard impossibility + `aab` (`1^2 0^1`)
  lifting + complete length-3 guard characterization (Section 3.4 of `slcodes.tex`)
  in pure Lean 4 Core (zero external dependencies, zero `sorry`).

  Proved here with zero `sorry`:
    1. **Positional & Relational Single-Deletion / Insertion Calculus (`insAt`, `delAt`, `Del1`)**:
         `delAt_insAt_cancel`, `del1_iff_exists_delAt`, `insAt_inj_of_not_mem`, and
         constructive finite pigeonhole (`fin_pigeonhole`).
    2. **Lemma A (`lem_A_insertion_star`, `thm_lemma_A_syndrome_barrier`, `thm_g3_2_six_clique`)**:
         Duplicate-free insertion star `ins1Unique (finEnum q) y` of exact size `(q - 1) * n + 1`,
         general `(q - 1) * n + 1` chromatic/syndrome lower bound, and kernel-verified
         6-clique in `G_3(2)` (`ω(G_3(2)) ≥ 6 > 5`).
    3. **Lemma B & Remark 3(i) (`thm_sum_class_clique`, `thm_sum_class_coloring_ge_n`,
         `thm_sum_class_cover_ge_n`, `thm_sum_refining_syndrome_ge_qn`,
         `thm_sum_refining_cover_ge_qn`, `thm_lemma_b_q2_boundary_sharp`)**:
         For all `q ≥ 3, n ≥ 2` and every residue `a : Fin q`, explicit length-`(n - 1)` witness
         producing `n` pairwise distinct length-`n` words in sum-class `A_a` sharing a common
         single-deletion word, forcing `≥ n` codes per sum class and `≥ q * n` classes for any
         `sumMod`-refining single-deletion partition (e.g., Tenengolts and Differential VT),
         plus sharpness at `q = 2, n = 2` (`3 < 4` classes).
    4. **Theorem 16 (`thm_adapt_suffix_maxrun_iff`, `thm_adaptSuffixBool_maxrun_iff`,
         `thm_adaptSuffixFin_even_maxrun_iff`, `cor_adaptSuffixDNA_maxrun_iff`,
         `thm_dna_adapt_bitchannel_safe`, concrete `n = 5, 6, 7, 9` & DNA codes, and all 3
         sharpness obstructions of Theorem 16(3))**:
         Exact boundary run-separation `maxrun (x ++ c :: ys) = max (maxrun x) (maxrun (c :: ys))`
         for `c ≠ x.getLast hx`, zero-loss homopolymer preservation `maxrun (x ++ [c, c]) ≤ h ↔
         maxrun x ≤ h` for all `h ≥ 2`, functorial `ReadBall` bit-channel projection for DNA
         `q = 4` (`c ↦ 3 - c`), kernel-verified `ReadBall` safety across all `n = 5, 6` cosets,
         the `n = 7` size-4 code, the certified optimal `n = 9, h ≤ 2` size-6 code, and the
         three sharpness witnesses (`mod 2k - 1`, all constant 2-bit suffixes, adaptive 1-bit).
    5. **Section 3.4 Constant Guards (`thm_guard_len1_impossible`, `thm_all_len2_guards_impossible`,
         `thm_all_palindromic_len3_guards_impossible`, `thm_disjoint_alphabet_suffix_lift_rev`,
         `thm_guard_aab_lift`, `thm_len3_constant_guard_iff`, `thm_dna_48_of_64_len3_guards`)**:
         Universal impossibility for `m ≥ 3` of all length-1, all length-2, and all palindromic
         length-3 (`g₁ = g₃`) constant guards; universal `(t + 1, t)` disjoint-alphabet lifting
         (`1^{t+1} 0^t`, yielding `aab` lifting `dbox 1 ≥ 3` at `t = 1`); and the complete
         4-way equivalence proving `[g₁, g₂, g₃]` is a valid `t = 1` constant guard iff `g₁ ≠ g₃`
         (`48/64` in DNA, `24/64` with `h = 1`).
-/

namespace SlCodes

/-! ============================================================================
    SECTION 1. q-ary Single-Deletion Cliques & Sum-Class Partition Barrier
               (Remark 3 / `rem:qary-gap`, Lemmas A & B)
    ============================================================================ -/

/-- Relational single-deletion predicate: `Del1 x y` means `y ∈ D_1(x)`. -/
inductive Del1 {α : Type} : List α → List α → Prop
  | here (a : α) (xs : List α) : Del1 (a :: xs) xs
  | there (a : α) {xs ys : List α} : Del1 xs ys → Del1 (a :: xs) (a :: ys)

/-- Positional single insertion: insert `c` at position `i` (`0 ≤ i ≤ y.length`). -/
def insAt {α : Type} : List α → Nat → α → List α
  | y, 0, c => c :: y
  | [], _ + 1, c => [c]
  | x :: xs, i + 1, c => x :: insAt xs i c

/-- Positional single deletion: delete index `i` (`0 ≤ i < x.length`). -/
def delAt {α : Type} : List α → Nat → List α
  | [], _ => []
  | _ :: xs, 0 => xs
  | x :: xs, i + 1 => x :: delAt xs i

theorem insAt_length {α : Type} :
    ∀ (y : List α) (i : Nat) (c : α), (insAt y i c).length = y.length + 1
  | y, 0, _ => by cases y <;> rfl
  | [], _ + 1, _ => rfl
  | x :: xs, i + 1, c => by
    simp only [insAt, List.length_cons, insAt_length xs i c]

/-- Exact positional left-inverse: deleting position `i` from `insAt y i c` recovers `y`. -/
theorem delAt_insAt_cancel {α : Type} :
    ∀ (y : List α) (i : Nat) (c : α), i ≤ y.length → delAt (insAt y i c) i = y
  | y, 0, _, _ => by cases y <;> rfl
  | [], _ + 1, _, hi => by simp at hi
  | x :: xs, i + 1, c, hi => by
    simp only [insAt, delAt]
    exact congrArg (x :: ·) (delAt_insAt_cancel xs i c (by simpa using hi))

theorem del1_of_delAt {α : Type} :
    ∀ (x : List α) (i : Nat), i < x.length → Del1 x (delAt x i)
  | [], _, hi => by simp at hi
  | a :: xs, 0, _ => Del1.here a xs
  | a :: xs, i + 1, hi => Del1.there a (del1_of_delAt xs i (by simpa using hi))

theorem del1_iff_exists_delAt {α : Type} :
    ∀ (x y : List α), Del1 x y ↔ ∃ i, i < x.length ∧ delAt x i = y
  | x, y => by
    constructor
    · intro h
      induction h with
      | here a xs => exact ⟨0, by simp, rfl⟩
      | @there a xs ys _ ih =>
        rcases ih with ⟨i, hi, rfl⟩
        exact ⟨i + 1, by simp; omega, rfl⟩
    · rintro ⟨i, hi, rfl⟩
      exact del1_of_delAt x i hi

theorem del1_insAt {α : Type} (y : List α) (i : Nat) (c : α) (hi : i ≤ y.length) :
    Del1 (insAt y i c) y := by
  have hlen : i < (insAt y i c).length := by rw [insAt_length]; omega
  have hdel := del1_of_delAt (insAt y i c) i hlen
  rw [delAt_insAt_cancel y i c hi] at hdel
  exact hdel

/-- Inserting a symbol `c ∉ y` at distinct positions `0 ≤ i, j ≤ y.length` yields distinct words. -/
theorem insAt_inj_of_not_mem {α : Type} :
    ∀ (y : List α) {c : α} (_hc : c ∉ y) {i j : Nat},
      i ≤ y.length → j ≤ y.length → insAt y i c = insAt y j c → i = j
  | _, _, _, 0, 0, _, _, _ => rfl
  | [], _, _, 0, _ + 1, _, hj, _ => by simp at hj
  | [], _, _, _ + 1, _, hi, _, _ => by simp at hi
  | x :: xs, c, hc, 0, j + 1, _, _, heq => by
    simp only [insAt] at heq
    have hcx : c = x := (List.cons.inj heq).1
    subst hcx
    exact absurd (by simp) hc
  | x :: xs, c, hc, i + 1, 0, _, _, heq => by
    simp only [insAt] at heq
    have hxc : x = c := (List.cons.inj heq).1
    subst hxc
    exact absurd (by simp) hc
  | x :: xs, c, hc, i + 1, j + 1, hi, hj, heq => by
    simp only [insAt] at heq
    have hc_xs : c ∉ xs := fun hm => hc (List.mem_cons_of_mem x hm)
    have hij := insAt_inj_of_not_mem xs hc_xs (by simpa using hi) (by simpa using hj)
      (List.cons.inj heq).2
    omega

/-- Two words are confusable in the single-deletion graph `G_q(n)` iff `D_1(x₁) ∩ D_1(x₂) ≠ ∅`. -/
def Del1Confusable {α : Type} (x₁ x₂ : List α) : Prop :=
  ∃ y, Del1 x₁ y ∧ Del1 x₂ y

/-- A predicate `C` on words defines a single-deletion-correcting code iff distinct codewords
    have disjoint single-deletion balls. -/
def IsSingleDelCode {α : Type} (C : List α → Prop) : Prop :=
  ∀ x₁ x₂, C x₁ → C x₂ → Del1Confusable x₁ x₂ → x₁ = x₂

/-- Duplicate-free list predicate. -/
inductive NoDup {α : Type} : List α → Prop
  | nil : NoDup []
  | cons {a : α} {xs : List α} : a ∉ xs → NoDup xs → NoDup (a :: xs)

theorem noDup_map_inj {α β : Type} (f : α → β) (hf : ∀ x y, f x = f y → x = y) :
    ∀ {L : List α}, NoDup L → NoDup (L.map f)
  | [], _ => NoDup.nil
  | a :: xs, NoDup.cons hnot hxs => by
    apply NoDup.cons
    · intro hmem
      rcases List.mem_map.mp hmem with ⟨y, hy, heq⟩
      have hya : y = a := hf y a heq
      subst hya
      exact hnot hy
    · exact noDup_map_inj f hf hxs

theorem noDup_filter {α : Type} (p : α → Bool) :
    ∀ {L : List α}, NoDup L → NoDup (L.filter p)
  | [], _ => NoDup.nil
  | a :: xs, NoDup.cons hnot hxs => by
    simp only [List.filter]
    cases p a with
    | false => exact noDup_filter p hxs
    | true =>
      exact NoDup.cons (fun hm => hnot (List.mem_filter.mp hm).1) (noDup_filter p hxs)

theorem noDup_append {α : Type} :
    ∀ {A B : List α}, NoDup A → NoDup B → (∀ x, x ∈ A → x ∈ B → False) → NoDup (A ++ B)
  | [], _, _, hB, _ => hB
  | a :: xs, B, NoDup.cons hnot hxs, hB, hdisj => by
    simp only [List.cons_append]
    apply NoDup.cons
    · intro hmem
      rcases List.mem_append.mp hmem with hA | hBm
      · exact hnot hA
      · exact hdisj a (by simp) hBm
    · exact noDup_append hxs hB (fun x hx hBm => hdisj x (by simp [hx]) hBm)

/-- Constructive finite pigeonhole principle in pure Lean 4 Core (`Init` only). -/
theorem fin_pigeonhole :
    ∀ {n K : Nat} (g : Fin n → Fin K), (∀ i j, g i = g j → i = j) → n ≤ K
  | 0, _, _, _ => Nat.zero_le _
  | n + 1, 0, g, _ => Fin.elim0 (g ⟨0, Nat.zero_lt_succ n⟩)
  | n + 1, K + 1, g, hinj => by
    let last : Fin (n + 1) := ⟨n, Nat.lt_succ_self n⟩
    let top : Fin (K + 1) := g last
    let emb : Fin n → Fin (n + 1) := fun i => ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩
    have hemb_ne : ∀ i : Fin n, (g (emb i)).val ≠ top.val := by
      intro i heq
      have hge : g (emb i) = top := Fin.ext heq
      have hi_last : emb i = last := hinj (emb i) last hge
      have hval := congrArg Fin.val hi_last
      dsimp [emb, last] at hval
      omega
    let g' : Fin n → Fin K := fun i =>
      ⟨if (g (emb i)).val = K then top.val else (g (emb i)).val, by
        have hne := hemb_ne i
        have h1 := (g (emb i)).isLt
        have h2 := top.isLt
        split <;> omega⟩
    have hinj' : ∀ i j : Fin n, g' i = g' j → i = j := by
      intro i j hij
      have hv := congrArg Fin.val hij
      dsimp [g'] at hv
      have hne_i := hemb_ne i
      have hne_j := hemb_ne j
      by_cases hiK : (g (emb i)).val = K <;> by_cases hjK : (g (emb j)).val = K
      · have hge : g (emb i) = g (emb j) := Fin.ext (by omega)
        have he := hinj (emb i) (emb j) hge
        have hv' := congrArg Fin.val he
        dsimp [emb] at hv'
        exact Fin.ext hv'
      · simp only [hiK, hjK, ↓reduceIte] at hv
        exact absurd hv.symm hne_j
      · simp only [hiK, hjK, ↓reduceIte] at hv
        exact absurd hv hne_i
      · simp only [hiK, hjK, ↓reduceIte] at hv
        have hge : g (emb i) = g (emb j) := Fin.ext hv
        have he := hinj (emb i) (emb j) hge
        have hv' := congrArg Fin.val he
        dsimp [emb] at hv'
        exact Fin.ext hv'
    have ih := fin_pigeonhole g' hinj'
    omega

theorem getElem_noDup_inj {α : Type} :
    ∀ {L : List α}, NoDup L → ∀ (i j : Fin L.length), L[i.val] = L[j.val] → i = j
  | [], _, i, _, _ => Fin.elim0 i
  | _ :: _, NoDup.cons _ _, ⟨0, _⟩, ⟨0, _⟩, _ => rfl
  | a :: xs, NoDup.cons hnot _, ⟨0, _⟩, ⟨j + 1, hj⟩, heq => by
    simp only [List.getElem_cons_zero, List.getElem_cons_succ] at heq
    rw [heq] at hnot
    exact absurd (List.getElem_mem (by simpa using hj)) hnot
  | a :: xs, NoDup.cons hnot _, ⟨i + 1, hi⟩, ⟨0, _⟩, heq => by
    simp only [List.getElem_cons_zero, List.getElem_cons_succ] at heq
    rw [← heq] at hnot
    exact absurd (List.getElem_mem (by simpa using hi)) hnot
  | a :: xs, NoDup.cons _ hxs, ⟨i + 1, hi⟩, ⟨j + 1, hj⟩, heq => by
    simp only [List.getElem_cons_succ] at heq
    have hij := getElem_noDup_inj hxs ⟨i, by simpa using hi⟩ ⟨j, by simpa using hj⟩ heq
    have hv : i = j := congrArg Fin.val hij
    exact Fin.ext (by dsimp; omega)

/-! ### 1.1 Lemma A: Exact Insertion-Star Clique `I_1(y)` of Size `(q - 1) * n + 1` -/

/-- Canonical duplicate-free enumeration `[0, 1, ..., q - 1]` of `Fin q`. -/
def finEnum : (q : Nat) → List (Fin q)
  | 0 => []
  | q + 1 => ⟨0, Nat.zero_lt_succ q⟩ :: (finEnum q).map Fin.succ

theorem finEnum_length : ∀ (q : Nat), (finEnum q).length = q
  | 0 => rfl
  | q + 1 => by simp [finEnum, List.length_map, finEnum_length q]

theorem mem_finEnum : ∀ {q : Nat} (c : Fin q), c ∈ finEnum q
  | 0, c => Fin.elim0 c
  | q + 1, ⟨0, _⟩ => by simp [finEnum]
  | q + 1, ⟨m + 1, hm⟩ => by
    simp only [finEnum, List.mem_cons, List.mem_map]
    exact Or.inr ⟨⟨m, by omega⟩, mem_finEnum ⟨m, by omega⟩, rfl⟩

theorem finEnum_noDup : ∀ (q : Nat), NoDup (finEnum q)
  | 0 => NoDup.nil
  | q + 1 => by
    simp only [finEnum]
    apply NoDup.cons
    · intro hmem
      rcases List.mem_map.mp hmem with ⟨x, _, heq⟩
      have hv := congrArg Fin.val heq
      simp [Fin.succ] at hv
    · exact noDup_map_inj Fin.succ
        (fun x y h => Fin.ext (by have hv := congrArg Fin.val h; simpa [Fin.succ] using hv))
        (finEnum_noDup q)

private theorem filter_all_true {α : Type} (p : α → Bool) :
    ∀ {L : List α}, (∀ x ∈ L, p x = true) → L.filter p = L
  | [], _ => rfl
  | a :: xs, hall => by
    simp only [List.filter, hall a (by simp)]
    exact congrArg (a :: ·) (filter_all_true p (fun x hx => hall x (by simp [hx])))

private theorem filter_ne_length {α : Type} [DecidableEq α] (a : α) :
    ∀ {L : List α}, NoDup L → a ∈ L → (L.filter (fun c => decide (c ≠ a))).length + 1 = L.length
  | [], _, ha => by cases ha
  | x :: xs, NoDup.cons hnot hxs, ha => by
    by_cases hxa : x = a
    · subst hxa
      have hfx : decide (x ≠ x) = false := decide_eq_false (fun h => h rfl)
      simp only [List.filter, hfx]
      have hsame : xs.filter (fun c => decide (c ≠ x)) = xs := by
        apply filter_all_true
        intro c hc
        have hcx : c ≠ x := fun heq => by subst heq; exact hnot hc
        exact decide_eq_true hcx
      rw [hsame]
      simp
    · have htx : decide (x ≠ a) = true := decide_eq_true hxa
      simp only [List.filter, htx, List.length_cons]
      rcases List.mem_cons.mp ha with rfl | hmem
      · exact absurd rfl hxa
      · have ih := filter_ne_length a hxs hmem
        omega

/-- Duplicate-free enumeration of the single-insertion ball `I_1(y) = {x : Del1 x y}` over `alph`. -/
def ins1Unique {α : Type} [DecidableEq α] (alph : List α) : List α → List (List α)
  | [] => alph.map (fun c => [c])
  | a :: ys =>
    ((alph.filter (fun c => decide (c ≠ a))).map (fun c => c :: a :: ys)) ++
      (ins1Unique alph ys).map (a :: ·)

theorem ins1Unique_noDup {α : Type} [DecidableEq α] {alph : List α} (halph : NoDup alph) :
    ∀ (y : List α), NoDup (ins1Unique alph y)
  | [] => noDup_map_inj (fun c => [c]) (fun _ _ h => (List.cons.inj h).1) halph
  | a :: ys => by
    simp only [ins1Unique]
    have hA : NoDup ((alph.filter (fun c => decide (c ≠ a))).map (fun c => c :: a :: ys)) :=
      noDup_map_inj (fun c => c :: a :: ys) (fun _ _ h => (List.cons.inj h).1)
        (noDup_filter _ halph)
    have hB : NoDup ((ins1Unique alph ys).map (a :: ·)) :=
      noDup_map_inj (a :: ·) (fun _ _ h => (List.cons.inj h).2) (ins1Unique_noDup halph ys)
    refine noDup_append hA hB ?_
    intro w hwA hwB
    rcases List.mem_map.mp hwA with ⟨c, hc_filt, rfl⟩
    rcases List.mem_map.mp hwB with ⟨z, _, heq⟩
    have hac : a = c := (List.cons.inj heq).1
    have hne : c ≠ a := by simpa using (List.mem_filter.mp hc_filt).2
    exact hne hac.symm

theorem mem_ins1Unique_iff {q : Nat} :
    ∀ (y x : List (Fin q)), x ∈ ins1Unique (finEnum q) y ↔ Del1 x y
  | [], x => by
    simp only [ins1Unique, List.mem_map]
    constructor
    · rintro ⟨c, _, rfl⟩; exact Del1.here c []
    · intro h
      cases h with
      | here c _ => exact ⟨c, mem_finEnum c, rfl⟩
  | a :: ys, x => by
    simp only [ins1Unique, List.mem_append, List.mem_map, List.mem_filter]
    constructor
    · rintro (⟨c, _, rfl⟩ | ⟨z, hz, rfl⟩)
      · exact Del1.here c (a :: ys)
      · exact Del1.there a ((mem_ins1Unique_iff ys z).mp hz)
    · intro h
      cases h with
      | here c _ =>
        by_cases hca : c = a
        · subst hca
          exact Or.inr ⟨c :: ys, (mem_ins1Unique_iff ys (c :: ys)).mpr (Del1.here c ys), rfl⟩
        · exact Or.inl ⟨c, ⟨mem_finEnum c, by simp [hca]⟩, rfl⟩
      | there _ h' =>
        exact Or.inr ⟨_, (mem_ins1Unique_iff ys _).mpr h', rfl⟩

theorem ins1Unique_length_fin {q : Nat} (hq : 1 ≤ q) :
    ∀ (y : List (Fin q)), (ins1Unique (finEnum q) y).length = (q - 1) * (y.length + 1) + 1
  | [] => by
    simp only [ins1Unique, List.length_map, finEnum_length, List.length_nil]
    omega
  | a :: ys => by
    simp only [ins1Unique, List.length_append, List.length_map, List.length_cons]
    have hfilt := filter_ne_length a (finEnum_noDup q) (mem_finEnum a)
    rw [finEnum_length] at hfilt
    rw [ins1Unique_length_fin hq ys]
    have hmul : (q - 1) * (ys.length + 1 + 1) = (q - 1) * (ys.length + 1) + (q - 1) :=
      Nat.mul_succ (q - 1) (ys.length + 1)
    omega

theorem del1_length {α : Type} {x y : List α} (h : Del1 x y) : x.length = y.length + 1 := by
  induction h with
  | here _ _ => rfl
  | there _ _ ih => simp [ih]

/-- **Lemma A (`lem_A_insertion_star` — Natural Insertion-Star Clique in `G_q(n)`):**
    For every `q ≥ 1`, `n ≥ 1`, and `y ∈ Σ_q^{n-1}`, `ins1Unique (finEnum q) y` is a
    duplicate-free list of exact size `(q - 1) * n + 1` enumerating `I_1(y) = {x : Del1 x y}`;
    every word in `I_1(y)` has length `n`, and any two words in `I_1(y)` collide in `G_q(n)`
    (sharing `y ∈ D_1`). -/
theorem lem_A_insertion_star {q n : Nat} (hq : 1 ≤ q) (hn : 1 ≤ n)
    (y : List (Fin q)) (hy : y.length = n - 1) :
    let star := ins1Unique (finEnum q) y
    NoDup star ∧
    star.length = (q - 1) * n + 1 ∧
    (∀ x, x ∈ star ↔ Del1 x y) ∧
    (∀ x ∈ star, x.length = n) ∧
    (∀ x₁ ∈ star, ∀ x₂ ∈ star, Del1Confusable x₁ x₂) := by
  intro star
  have hn_eq : y.length + 1 = n := by omega
  refine ⟨ins1Unique_noDup (finEnum_noDup q) y, ?_, mem_ins1Unique_iff y, ?_, ?_⟩
  · dsimp [star]
    rw [ins1Unique_length_fin hq y, hn_eq]
  · intro x hx
    have hdel := (mem_ins1Unique_iff y x).mp hx
    have hlen := del1_length hdel
    omega
  · intro x₁ hx₁ x₂ hx₂
    exact ⟨y, (mem_ins1Unique_iff y x₁).mp hx₁, (mem_ins1Unique_iff y x₂).mp hx₂⟩

/-- **Lemma A Partition / Chromatic Barrier (`thm_lemma_A_syndrome_barrier`):**
    For all `q ≥ 1` and `n ≥ 1`, any coloring / syndrome `f : List (Fin q) → Fin K` whose
    color classes on `Σ_q^n` are single-deletion codes requires `(q - 1) * n + 1 ≤ K`. -/
theorem thm_lemma_A_syndrome_barrier {q n K : Nat} (hq : 1 ≤ q) (hn : 1 ≤ n)
    (f : List (Fin q) → Fin K)
    (hcode : ∀ x₁ x₂, x₁.length = n → x₂.length = n →
      f x₁ = f x₂ → Del1Confusable x₁ x₂ → x₁ = x₂) :
    (q - 1) * n + 1 ≤ K := by
  let y : List (Fin q) := List.replicate (n - 1) ⟨0, by omega⟩
  have hy : y.length = n - 1 := List.length_replicate
  rcases lem_A_insertion_star hq hn y hy with ⟨hnodup, hlen_star, _, hlen_mem, hconf⟩
  let star := ins1Unique (finEnum q) y
  let g : Fin star.length → Fin K := fun i => f star[i.val]
  have hinj : ∀ i j : Fin star.length, g i = g j → i = j := by
    intro i j hij
    have hmem_i : star[i.val] ∈ star := List.getElem_mem i.isLt
    have hmem_j : star[j.val] ∈ star := List.getElem_mem j.isLt
    have heq_w : star[i.val] = star[j.val] :=
      hcode star[i.val] star[j.val] (hlen_mem _ hmem_i) (hlen_mem _ hmem_j)
        hij (hconf _ hmem_i _ hmem_j)
    exact getElem_noDup_inj hnodup i j heq_w
  have hpig := fin_pigeonhole g hinj
  dsimp [star] at hpig
  omega

/-- Computable duplicate-free `D_1(x)` (as in `ConstrainedIndels.lean`) for concrete `decide` checks. -/
def del1Unique {α : Type} [DecidableEq α] : List α → List (List α)
  | [] => []
  | [_] => [[]]
  | a :: b :: xs =>
    if a = b then
      (del1Unique (b :: xs)).map (a :: ·)
    else
      (b :: xs) :: (del1Unique (b :: xs)).map (a :: ·)

theorem mem_del1Unique_iff {α : Type} [DecidableEq α] :
    ∀ (x y : List α), y ∈ del1Unique x ↔ Del1 x y
  | [], y => by
    simp only [del1Unique, List.not_mem_nil, false_iff]
    intro h; cases h
  | [a], y => by
    simp only [del1Unique, List.mem_singleton]
    constructor
    · rintro rfl; exact Del1.here a []
    · intro h; cases h with | here _ _ => rfl | there _ h' => cases h'
  | a :: b :: xs, y => by
    simp only [del1Unique]
    by_cases hab : a = b
    · subst hab; simp only [↓reduceIte, List.mem_map]
      constructor
      · rintro ⟨ys, hys, rfl⟩; exact Del1.there a ((mem_del1Unique_iff (a :: xs) ys).mp hys)
      · intro h
        cases h with
        | here _ _ => exact ⟨xs, (mem_del1Unique_iff (a :: xs) xs).mpr (Del1.here a xs), rfl⟩
        | there _ h' => exact ⟨_, (mem_del1Unique_iff (a :: xs) _).mpr h', rfl⟩
    · simp only [hab, ↓reduceIte, List.mem_cons, List.mem_map]
      constructor
      · rintro (rfl | ⟨ys, hys, rfl⟩)
        · exact Del1.here a (b :: xs)
        · exact Del1.there a ((mem_del1Unique_iff (b :: xs) ys).mp hys)
      · intro h
        cases h with
        | here _ _ => exact Or.inl rfl
        | there _ h' => exact Or.inr ⟨_, (mem_del1Unique_iff (b :: xs) _).mpr h', rfl⟩

def del1ConfusableBool {α : Type} [DecidableEq α] (x₁ x₂ : List α) : Bool :=
  (del1Unique x₁).any (fun y => decide (y ∈ del1Unique x₂))

theorem del1ConfusableBool_iff {α : Type} [DecidableEq α] (x₁ x₂ : List α) :
    del1ConfusableBool x₁ x₂ = true ↔ Del1Confusable x₁ x₂ := by
  simp only [del1ConfusableBool, List.any_eq_true, decide_eq_true_eq,
             mem_del1Unique_iff, Del1Confusable]

def noDupBool {α : Type} [DecidableEq α] : List α → Bool
  | [] => true
  | a :: xs => (!decide (a ∈ xs)) && noDupBool xs

theorem noDupBool_imp_noDup {α : Type} [DecidableEq α] :
    ∀ {L : List α}, noDupBool L = true → NoDup L
  | [], _ => NoDup.nil
  | a :: xs, h => by
    simp only [noDupBool, Bool.and_eq_true, Bool.not_eq_true', decide_eq_false_iff_not] at h
    exact NoDup.cons h.1 (noDupBool_imp_noDup h.2)

/-- **Concrete `decide` Check (`thm_g3_2_six_clique` — `ω(G_3(2)) = 6 > 5`):**
    At `q = 3, n = 2`, the 6 non-constant words `{01, 10, 02, 20, 12, 21}` form a `K_6`
    clique in `G_3(2)`, strictly larger than every natural insertion star `I_1(y)` of size
    `(3 - 1) * 2 + 1 = 5` (Remark 3(iii) & Referee Report §3.4). -/
def g3_2_sixClique : List (List (Fin 3)) :=
  [[0, 1], [1, 0], [0, 2], [2, 0], [1, 2], [2, 1]]

theorem thm_g3_2_six_clique :
    NoDup g3_2_sixClique ∧
    g3_2_sixClique.length = 6 ∧
    (∀ x ∈ g3_2_sixClique, x.length = 2) ∧
    (∀ x₁ ∈ g3_2_sixClique, ∀ x₂ ∈ g3_2_sixClique, Del1Confusable x₁ x₂) := by
  refine ⟨noDupBool_imp_noDup (by decide), rfl, by decide, ?_⟩
  have hdec : (g3_2_sixClique.all (fun x₁ =>
      g3_2_sixClique.all (fun x₂ => del1ConfusableBool x₁ x₂))) = true := by decide
  intro x₁ hx₁ x₂ hx₂
  have h1 := List.all_eq_true.mp hdec x₁ hx₁
  have h2 := List.all_eq_true.mp h1 x₂ hx₂
  exact (del1ConfusableBool_iff x₁ x₂).mp h2

/-! ### 1.2 Lemma B: Sum-Class Clique Theorem & `q * n` Partition Barrier (`rem:qary-gap`) -/

/-- Integer sum of symbol values in `x : List (Fin q)`. -/
def wordSum {q : Nat} : List (Fin q) → Nat
  | [] => 0
  | c :: cs => c.val + wordSum cs

/-- Modular residue `(∑ x_i) mod q` as an element of `Fin q`. -/
def sumMod {q : Nat} (hq : 0 < q) (x : List (Fin q)) : Fin q :=
  ⟨wordSum x % q, Nat.mod_lt _ hq⟩

/-- Membership in the mod-`q` sum class `A_a = {x ∈ Σ_q^n : (∑ x_i) mod q = a}`. -/
def InSumClass {q : Nat} (hq : 0 < q) (n : Nat) (a : Fin q) (x : List (Fin q)) : Prop :=
  x.length = n ∧ sumMod hq x = a

theorem wordSum_insAt {q : Nat} :
    ∀ (y : List (Fin q)) (i : Nat) (c : Fin q), wordSum (insAt y i c) = c.val + wordSum y
  | y, 0, _ => by cases y <;> rfl
  | [], _ + 1, c => by simp [insAt, wordSum]
  | x :: xs, i + 1, c => by
    simp only [insAt, wordSum, wordSum_insAt xs i c]
    omega

private theorem wordSum_replicate_zero {q : Nat} (hq : 0 < q) :
    ∀ (k : Nat), wordSum (List.replicate k (⟨0, hq⟩ : Fin q)) = 0
  | 0 => rfl
  | k + 1 => by simp [List.replicate_succ, wordSum, wordSum_replicate_zero hq k]

/-- Explicit length-`(n - 1)` base word `y_a` for Lemma B (`q ≥ 3, n ≥ 2`):
    `1 :: 0^{n-2}` when `a = 0`, and `0^{n-1}` when `a ≠ 0`. -/
def sumCliqueBase {q : Nat} (hq : 3 ≤ q) (n : Nat) (a : Fin q) : List (Fin q) :=
  if a.val = 0 then
    ⟨1, by omega⟩ :: List.replicate (n - 2) ⟨0, by omega⟩
  else
    List.replicate (n - 1) ⟨0, by omega⟩

/-- Forced inserted symbol `c_a ≡ a - ∑ y_a (mod q)` avoiding all symbols in `sumCliqueBase`:
    `q - 1` when `a = 0` (since `q - 1 ≥ 2 ∉ {0, 1}`), and `a` when `a ≠ 0` (`a ∉ {0}`). -/
def sumCliqueSym {q : Nat} (hq : 3 ≤ q) (a : Fin q) : Fin q :=
  if a.val = 0 then ⟨q - 1, by omega⟩ else a

/-- `i`-th clique word in `A_a`, obtained by inserting `sumCliqueSym` at index `i : Fin n`. -/
def sumCliqueWord {q : Nat} (hq : 3 ≤ q) (n : Nat) (a : Fin q) (i : Fin n) : List (Fin q) :=
  insAt (sumCliqueBase hq n a) i.val (sumCliqueSym hq a)

theorem sumCliqueBase_length {q : Nat} (hq : 3 ≤ q) {n : Nat} (hn : 2 ≤ n) (a : Fin q) :
    (sumCliqueBase hq n a).length = n - 1 := by
  dsimp [sumCliqueBase]
  split
  · simp [List.length_replicate]; omega
  · simp [List.length_replicate]

theorem sumCliqueSym_not_mem {q : Nat} (hq : 3 ≤ q) (n : Nat) (a : Fin q) :
    sumCliqueSym hq a ∉ sumCliqueBase hq n a := by
  dsimp [sumCliqueSym, sumCliqueBase]
  by_cases ha : a.val = 0
  · simp only [ha, ↓reduceIte, List.mem_cons]
    rintro (h1 | hrep)
    · have hv := congrArg Fin.val h1; dsimp at hv; omega
    · have h0 := List.eq_of_mem_replicate hrep
      have hv := congrArg Fin.val h0; dsimp at hv; omega
  · simp only [ha, ↓reduceIte]
    intro hrep
    have h0 := List.eq_of_mem_replicate hrep
    have hv := congrArg Fin.val h0; dsimp at hv
    exact ha hv

/-- **Sum-Class Clique Theorem (`thm_sum_class_clique` — Remark 3(i) / Lemma B):**
    For all `q ≥ 3`, `n ≥ 2`, and every target residue `a : Fin q`:
    1. `sumCliqueBase hq n a` has length `n - 1`,
    2. For every `i : Fin n`, `sumCliqueWord hq n a i` lies in `InSumClass _ n a` and has
       `Del1 (sumCliqueWord hq n a i) (sumCliqueBase hq n a)` (so all `n` words share a
       common single-deletion output and pairwise collide in `G_q(n)`), and
    3. `sumCliqueWord hq n a : Fin n → List (Fin q)` is injective (`n` pairwise distinct words). -/
theorem thm_sum_class_clique {q n : Nat} (hq : 3 ≤ q) (hn : 2 ≤ n) (a : Fin q) :
    let hq0 : 0 < q := by omega
    (sumCliqueBase hq n a).length = n - 1 ∧
    (∀ i : Fin n,
      InSumClass hq0 n a (sumCliqueWord hq n a i) ∧
      Del1 (sumCliqueWord hq n a i) (sumCliqueBase hq n a)) ∧
    (∀ i j : Fin n, sumCliqueWord hq n a i = sumCliqueWord hq n a j → i = j) := by
  intro hq0
  have hbase_len := sumCliqueBase_length hq hn a
  refine ⟨hbase_len, ?_, ?_⟩
  · intro i
    have hi_le : i.val ≤ (sumCliqueBase hq n a).length := by rw [hbase_len]; omega
    refine ⟨⟨?_, ?_⟩, del1_insAt (sumCliqueBase hq n a) i.val (sumCliqueSym hq a) hi_le⟩
    · dsimp [sumCliqueWord]
      rw [insAt_length, hbase_len]; omega
    · apply Fin.ext
      dsimp [sumMod, sumCliqueWord]
      rw [wordSum_insAt]
      dsimp [sumCliqueSym, sumCliqueBase]
      by_cases ha : a.val = 0
      · simp only [ha, ↓reduceIte, wordSum, wordSum_replicate_zero hq0]
        have hsum : q - 1 + (1 + 0) = q := by omega
        rw [hsum, Nat.mod_self]
      · simp only [ha, ↓reduceIte, wordSum_replicate_zero hq0, Nat.add_zero]
        exact Nat.mod_eq_of_lt a.isLt
  · intro i j heq
    have hi_le : i.val ≤ (sumCliqueBase hq n a).length := by rw [hbase_len]; omega
    have hj_le : j.val ≤ (sumCliqueBase hq n a).length := by rw [hbase_len]; omega
    have hval := insAt_inj_of_not_mem (sumCliqueBase hq n a) (sumCliqueSym_not_mem hq n a)
      hi_le hj_le heq
    exact Fin.ext hval

/-- **Sum-Class Coloring Lower Bound (`thm_sum_class_coloring_ge_n`):**
    For all `q ≥ 3, n ≥ 2`, and `a : Fin q`, any coloring `f : List (Fin q) → Fin K` whose
    color classes inside `A_a` are single-deletion codes satisfies `n ≤ K`. -/
theorem thm_sum_class_coloring_ge_n {q n K : Nat} (hq : 3 ≤ q) (hn : 2 ≤ n) (a : Fin q)
    (f : List (Fin q) → Fin K)
    (hcode : ∀ x₁ x₂, InSumClass (by omega) n a x₁ → InSumClass (by omega) n a x₂ →
      f x₁ = f x₂ → Del1Confusable x₁ x₂ → x₁ = x₂) :
    n ≤ K := by
  rcases thm_sum_class_clique hq hn a with ⟨_, hmem, hinj_w⟩
  refine fin_pigeonhole (fun i : Fin n => f (sumCliqueWord hq n a i)) ?_
  intro i j hij
  have hw := hcode _ _ (hmem i).1 (hmem j).1 hij ⟨sumCliqueBase hq n a, (hmem i).2, (hmem j).2⟩
  exact hinj_w i j hw

private theorem mem_list_index {α : Type} :
    ∀ {L : List α} {x : α}, x ∈ L → ∃ k : Fin L.length, L[k.val] = x
  | [], _, h => by cases h
  | a :: xs, x, h => by
    rcases List.mem_cons.mp h with rfl | hxs
    · exact ⟨⟨0, Nat.zero_lt_succ _⟩, rfl⟩
    · rcases mem_list_index hxs with ⟨k, hk⟩
      exact ⟨⟨k.val + 1, Nat.succ_lt_succ k.isLt⟩, by simpa using hk⟩

private def classAt {α : Type} (classes : List (List α → Prop)) (k : Fin classes.length) :
    List α → Prop :=
  classes[k.val]

private theorem classAt_mem {α : Type} (classes : List (List α → Prop)) (k : Fin classes.length) :
    classAt classes k ∈ classes :=
  List.getElem_mem k.isLt

/-- **Sum-Class Code-Cover Lower Bound (`thm_sum_class_cover_ge_n` — Lemma B):**
    For all `q ≥ 3, n ≥ 2`, and `a : Fin q`, any finite family `classes` of single-deletion
    codes covering sum-class `A_a` has cardinality `n ≤ classes.length`. -/
theorem thm_sum_class_cover_ge_n {q n : Nat} (hq : 3 ≤ q) (hn : 2 ≤ n) (a : Fin q)
    (classes : List (List (Fin q) → Prop))
    (hcodes : ∀ C ∈ classes, IsSingleDelCode C)
    (hcover : ∀ x, InSumClass (by omega) n a x → ∃ C ∈ classes, C x) :
    n ≤ classes.length := by
  rcases thm_sum_class_clique hq hn a with ⟨_, hmem, hinj_w⟩
  have hex : ∀ i : Fin n, ∃ k : Fin classes.length, classAt classes k (sumCliqueWord hq n a i) := by
    intro i
    rcases hcover (sumCliqueWord hq n a i) (hmem i).1 with ⟨C, hC_mem, hCw⟩
    rcases mem_list_index hC_mem with ⟨k, rfl⟩
    exact ⟨k, hCw⟩
  let pick : Fin n → Fin classes.length := fun i => Classical.choose (hex i)
  have hpick : ∀ i : Fin n, classAt classes (pick i) (sumCliqueWord hq n a i) :=
    fun i => Classical.choose_spec (hex i)
  refine fin_pigeonhole pick ?_
  intro i j hij
  have hC_code : IsSingleDelCode (classAt classes (pick i)) :=
    hcodes _ (classAt_mem classes (pick i))
  have hj_mem : classAt classes (pick i) (sumCliqueWord hq n a j) := by
    rw [hij]; exact hpick j
  have hw := hC_code _ _ (hpick i) hj_mem ⟨sumCliqueBase hq n a, (hmem i).2, (hmem j).2⟩
  exact hinj_w i j hw

/-- **Global `q * n` Sum-Class Partition Barrier (`thm_sum_refining_syndrome_ge_qn` — Remark 3(i)):**
    For all `q ≥ 3` and `n ≥ 2`, ANY single-deletion syndrome `f : List (Fin q) → Fin K` on
    `Σ_q^n` that determines (refines) `sumMod` (`f x₁ = f x₂ → sumMod _ x₁ = sumMod _ x₂`,
    which includes both Tenengolts and Nguyen–Cai–Siegel Differential VT codes) requires at
    least `q * n` syndrome classes: `q * n ≤ K`. -/
theorem thm_sum_refining_syndrome_ge_qn {q n K : Nat} (hq : 3 ≤ q) (hn : 2 ≤ n)
    (f : List (Fin q) → Fin K)
    (hcode : ∀ x₁ x₂, x₁.length = n → x₂.length = n →
      f x₁ = f x₂ → Del1Confusable x₁ x₂ → x₁ = x₂)
    (hrefine : ∀ x₁ x₂, x₁.length = n → x₂.length = n →
      f x₁ = f x₂ → sumMod (by omega) x₁ = sumMod (by omega) x₂) :
    q * n ≤ K := by
  have hq0 : 0 < q := by omega
  have hn0 : 0 < n := by omega
  let aOf : Fin (q * n) → Fin q := fun idx =>
    ⟨idx.val / n, Nat.div_lt_of_lt_mul (Nat.lt_of_lt_of_eq idx.isLt (Nat.mul_comm q n))⟩
  let iOf : Fin (q * n) → Fin n := fun idx =>
    ⟨idx.val % n, Nat.mod_lt idx.val hn0⟩
  let G : Fin (q * n) → Fin K := fun idx =>
    f (sumCliqueWord hq n (aOf idx) (iOf idx))
  refine fin_pigeonhole G ?_
  intro u v huv
  dsimp [G] at huv
  rcases thm_sum_class_clique hq hn (aOf u) with ⟨_, hmem_u, hinj_u⟩
  rcases thm_sum_class_clique hq hn (aOf v) with ⟨_, hmem_v, _⟩
  have hlen_u : (sumCliqueWord hq n (aOf u) (iOf u)).length = n := (hmem_u (iOf u)).1.1
  have hlen_v : (sumCliqueWord hq n (aOf v) (iOf v)).length = n := (hmem_v (iOf v)).1.1
  have hsum_eq : sumMod hq0 (sumCliqueWord hq n (aOf u) (iOf u)) =
      sumMod hq0 (sumCliqueWord hq n (aOf v) (iOf v)) :=
    hrefine _ _ hlen_u hlen_v huv
  rw [(hmem_u (iOf u)).1.2, (hmem_v (iOf v)).1.2] at hsum_eq
  have ha_val : u.val / n = v.val / n := congrArg Fin.val hsum_eq
  have hv_as_u : sumCliqueWord hq n (aOf v) (iOf v) = sumCliqueWord hq n (aOf u) (iOf v) := by
    rw [hsum_eq]
  rw [hv_as_u] at huv
  have hw_eq : sumCliqueWord hq n (aOf u) (iOf u) = sumCliqueWord hq n (aOf u) (iOf v) :=
    hcode _ _ hlen_u (hmem_u (iOf v)).1.1 huv
      ⟨sumCliqueBase hq n (aOf u), (hmem_u (iOf u)).2, (hmem_u (iOf v)).2⟩
  have hi_eq : iOf u = iOf v := hinj_u (iOf u) (iOf v) hw_eq
  have hi_val : u.val % n = v.val % n := congrArg Fin.val hi_eq
  have hdiv_u := Nat.div_add_mod u.val n
  have hdiv_v := Nat.div_add_mod v.val n
  rw [ha_val, hi_val] at hdiv_u
  exact Fin.ext (hdiv_u.symm.trans hdiv_v)

/-- **Global `q * n` Code-Cover Barrier (`thm_sum_refining_cover_ge_qn`):**
    Any finite list `classes` of single-deletion codes covering `Σ_q^n` (`q ≥ 3, n ≥ 2`) in which
    each code lies within a single mod-`q` sum class has cardinality `q * n ≤ classes.length`. -/
theorem thm_sum_refining_cover_ge_qn {q n : Nat} (hq : 3 ≤ q) (hn : 2 ≤ n)
    (classes : List (List (Fin q) → Prop))
    (hcodes : ∀ C ∈ classes, IsSingleDelCode C)
    (hrefine : ∀ C ∈ classes, ∀ x₁ x₂, x₁.length = n → x₂.length = n →
      C x₁ → C x₂ → sumMod (by omega) x₁ = sumMod (by omega) x₂)
    (hcover : ∀ x : List (Fin q), x.length = n → ∃ C ∈ classes, C x) :
    q * n ≤ classes.length := by
  have hex : ∀ x : List (Fin q), x.length = n → ∃ k : Fin classes.length, classAt classes k x := by
    intro x hx
    rcases hcover x hx with ⟨C, hCm, hCx⟩
    rcases mem_list_index hCm with ⟨k, rfl⟩
    exact ⟨k, hCx⟩
  have h0_len : (List.replicate n (⟨0, by omega⟩ : Fin q)).length = n := List.length_replicate
  rcases hex _ h0_len with ⟨k₀, _⟩
  let f : List (Fin q) → Fin classes.length := fun x =>
    if hx : x.length = n then Classical.choose (hex x hx) else k₀
  have hf_mem : ∀ x : List (Fin q), x.length = n → classAt classes (f x) x := by
    intro x hx
    have hfx : f x = Classical.choose (hex x hx) := by
      dsimp [f]; split
      · rfl
      · next hnot => exact absurd hx hnot
    rw [hfx]
    exact Classical.choose_spec (hex x hx)
  refine thm_sum_refining_syndrome_ge_qn hq hn f ?_ ?_
  · intro x₁ x₂ hx₁ hx₂ hfeq hconf
    have h1 := hf_mem x₁ hx₁
    have h2 := hf_mem x₂ hx₂
    rw [← hfeq] at h2
    exact hcodes _ (classAt_mem classes (f x₁)) x₁ x₂ h1 h2 hconf
  · intro x₁ x₂ hx₁ hx₂ hfeq
    have h1 := hf_mem x₁ hx₁
    have h2 := hf_mem x₂ hx₂
    rw [← hfeq] at h2
    exact hrefine _ (classAt_mem classes (f x₁)) x₁ x₂ hx₁ hx₂ h1 h2

/-- **Concrete `decide` Check (`thm_lemma_b_q2_boundary_sharp` — Sharpness of `q ≥ 3`):**
    At `q = 2, n = 2`, the even-parity sum class `A_0 = {[0, 0], [1, 1]}` is ALREADY a single
    single-deletion code (`del1ConfusableBool [0, 0] [1, 1] = false`), so `Σ_2^2` partitions
    into `3 < 4 = q * n` `sumMod`-refining single-deletion codes (`{[0,0],[1,1]}, {[0,1]}, {[1,0]}`). -/
theorem thm_lemma_b_q2_boundary_sharp :
    let u : List (Fin 2) := [0, 0]
    let v : List (Fin 2) := [1, 1]
    u ≠ v ∧
    InSumClass (by decide) 2 0 u ∧
    InSumClass (by decide) 2 0 v ∧
    ¬ Del1Confusable u v := by
  intro u v
  refine ⟨by decide, ⟨rfl, by decide⟩, ⟨rfl, by decide⟩, ?_⟩
  intro hconf
  have hb : del1ConfusableBool u v = true := (del1ConfusableBool_iff u v).mpr hconf
  revert hb
  decide

/-! ============================================================================
    SECTION 2A. Core Windowed Edit Channel, Computable `lev` / `dbox`,
                `O(m·n)` Kernel DP Accelerator, & Functorial Projections
    ============================================================================ -/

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
      rw [lev_cons_cons]; omega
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
      rw [hj0] at hlev; simpa [minTakeRight] using hlev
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
      rw [hj] at hlev; exact hlev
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

theorem minBox_le_iff {α : Type} [DecidableEq α] (u v : List α) (lo bound : Nat)
    (hlo_v : lo ≤ v.length) :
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
      rw [hi] at hlev; exact ⟨j, hj1, hj2, hlev⟩
  | k + 1 => by
    simp only [minBox]
    have hv : lo + (v.length - lo) = v.length := by omega
    constructor
    · intro h
      by_cases h1 : minBoxRow (u.take (lo + k + 1)) v lo (v.length - lo) ≤ bound
      · rcases (minBoxRow_le_iff (u.take (lo + k + 1)) v lo bound (v.length - lo)).mp h1 with
          ⟨j, hj1, hj2, hlev⟩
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
      rcases (minBox_le_iff u v (n - t) bound hlo_v (n - (n - t))).mp h2 with
        ⟨i, j, hi1, hi2, hj1, hj2, hlev⟩
      exact Or.inr ⟨i, j, hi1, by omega, hj1, by omega, hlev⟩
  · rintro (h1 | ⟨i, j, hi1, hi2, hj1, hj2, hlev⟩)
    · omega
    · have h2 := (minBox_le_iff u v (n - t) bound hlo_v (n - (n - t))).mpr
        ⟨i, j, hi1, by omega, hj1, by omega, hlev⟩
      omega

theorem dbox_sufficient_aux {α : Type} [DecidableEq α]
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

/-! ### `O(m · n)` Memoized Suffix-Row DP (`levFast`, `dboxFast`) for Instant Kernel `decide` -/

private def headNat : List Nat → Nat
  | [] => 0
  | x :: _ => x

private def tailNat : List Nat → List Nat
  | [] => []
  | _ :: xs => xs

private def suffixes {α : Type} : List α → List (List α)
  | [] => [[]]
  | b :: ys => (b :: ys) :: suffixes ys

private def initRow {α : Type} : List α → List Nat
  | [] => [0]
  | b :: ys => (b :: ys).length :: initRow ys

private def stepRow {α : Type} [DecidableEq α] (a : α) (xsLen : Nat) :
    List α → List Nat → Nat × List Nat
  | [], _ => (xsLen + 1, [xsLen + 1])
  | b :: ys, prev =>
    let pCurr := headNat prev
    let pRest := tailNat prev
    let pDiag := headNat pRest
    let res := stepRow a xsLen ys pRest
    let cost := if a = b then 0 else 1
    let cur := min (min (pCurr + 1) (res.1 + 1)) (pDiag + cost)
    (cur, cur :: res.2)

def dpRow {α : Type} [DecidableEq α] : List α → List α → List Nat
  | [], y => initRow y
  | a :: xs, y => (stepRow a xs.length y (dpRow xs y)).2

def levFast {α : Type} [DecidableEq α] (x y : List α) : Nat :=
  headNat (dpRow x y)

private theorem initRow_eq {α : Type} [DecidableEq α] :
    ∀ (y : List α), initRow y = (suffixes y).map (lev [])
  | [] => rfl
  | b :: ys => by simp [initRow, suffixes, initRow_eq ys]

private theorem stepRow_eq {α : Type} [DecidableEq α] (a : α) (xs : List α) :
    ∀ (y : List α),
      stepRow a xs.length y ((suffixes y).map (lev xs)) =
        (lev (a :: xs) y, (suffixes y).map (lev (a :: xs)))
  | [] => rfl
  | b :: ys => by
    have ih := stepRow_eq a xs ys
    simp only [suffixes, List.map_cons, stepRow, tailNat]
    rw [ih]
    cases ys <;> rfl

theorem dpRow_eq {α : Type} [DecidableEq α] :
    ∀ (x y : List α), dpRow x y = (suffixes y).map (lev x)
  | [], y => initRow_eq y
  | a :: xs, y => by simp [dpRow, dpRow_eq xs y, stepRow_eq]

theorem levFast_eq_lev {α : Type} [DecidableEq α] (x y : List α) :
    levFast x y = lev x y := by
  dsimp [levFast]
  rw [dpRow_eq]
  cases y <;> rfl

def minTakeRightFast {α : Type} [DecidableEq α] (a b : List α) : Nat → Nat
  | 0 => levFast a []
  | j + 1 => min (levFast a (b.take (j + 1))) (minTakeRightFast a b j)

def minTakeLeftFast {α : Type} [DecidableEq α] (a b : List α) : Nat → Nat
  | 0 => levFast [] b
  | i + 1 => min (levFast (a.take (i + 1)) b) (minTakeLeftFast a b i)

def seqlevFast {α : Type} [DecidableEq α] (a b : List α) : Nat :=
  min (minTakeRightFast a b b.length) (minTakeLeftFast a b a.length)

def minBoxRowFast {α : Type} [DecidableEq α] (ui v : List α) (lo : Nat) : Nat → Nat
  | 0 => levFast ui (v.take lo)
  | k + 1 => min (levFast ui (v.take (lo + k + 1))) (minBoxRowFast ui v lo k)

def minBoxFast {α : Type} [DecidableEq α] (u v : List α) (lo : Nat) : Nat → Nat
  | 0 => minBoxRowFast (u.take lo) v lo (v.length - lo)
  | k + 1 => min (minBoxRowFast (u.take (lo + k + 1)) v lo (v.length - lo)) (minBoxFast u v lo k)

def dboxFast {α : Type} [DecidableEq α] (t : Nat) (u v : List α) : Nat :=
  let lo := u.length - t
  min (seqlevFast u v) (minBoxFast u v lo (u.length - lo))

private theorem minTakeRightFast_eq {α : Type} [DecidableEq α] (a b : List α) :
    ∀ k, minTakeRightFast a b k = minTakeRight a b k
  | 0 => levFast_eq_lev a []
  | k + 1 => by simp [minTakeRightFast, minTakeRight, levFast_eq_lev, minTakeRightFast_eq a b k]

private theorem minTakeLeftFast_eq {α : Type} [DecidableEq α] (a b : List α) :
    ∀ k, minTakeLeftFast a b k = minTakeLeft a b k
  | 0 => levFast_eq_lev [] b
  | k + 1 => by simp [minTakeLeftFast, minTakeLeft, levFast_eq_lev, minTakeLeftFast_eq a b k]

private theorem minBoxRowFast_eq {α : Type} [DecidableEq α] (ui v : List α) (lo : Nat) :
    ∀ k, minBoxRowFast ui v lo k = minBoxRow ui v lo k
  | 0 => levFast_eq_lev ui (v.take lo)
  | k + 1 => by simp [minBoxRowFast, minBoxRow, levFast_eq_lev, minBoxRowFast_eq ui v lo k]

private theorem minBoxFast_eq {α : Type} [DecidableEq α] (u v : List α) (lo : Nat) :
    ∀ k, minBoxFast u v lo k = minBox u v lo k
  | 0 => minBoxRowFast_eq (u.take lo) v lo (v.length - lo)
  | k + 1 => by simp [minBoxFast, minBox, minBoxRowFast_eq, minBoxFast_eq u v lo k]

theorem dboxFast_eq_dbox {α : Type} [DecidableEq α] (t : Nat) (u v : List α) :
    dboxFast t u v = dbox t u v := by
  dsimp [dboxFast, dbox, seqlevFast, seqlev]
  rw [minTakeRightFast_eq, minTakeLeftFast_eq, minBoxFast_eq]

/-! ### Functoriality of `lev` and `ReadBall` under Alphabet Projections & Left-Padding -/

/-- Any symbol map `f : α → β` is 1-Lipschitz with respect to `lev`. -/
theorem lev_map_le {α β : Type} [DecidableEq α] [DecidableEq β] (f : α → β) :
    ∀ (x y : List α), lev (x.map f) (y.map f) ≤ lev x y
  | [], y => by simp
  | x, [] => by simp
  | a :: xs, b :: ys => by
    simp only [List.map_cons]
    rw [lev_cons_cons (f a) (f b) (xs.map f) (ys.map f), lev_cons_cons a b xs ys]
    have ih1 := lev_map_le f xs (b :: ys)
    have ih2 := lev_map_le f (a :: xs) ys
    have ih3 := lev_map_le f xs ys
    simp only [List.map_cons] at ih1 ih2
    have hcost : (if f a = f b then 0 else 1) ≤ (if a = b then 0 else 1) := by
      by_cases hab : a = b
      · subst hab; simp
      · simp only [hab, ↓reduceIte]; split <;> omega
    omega
termination_by x y => x.length + y.length

/-- Any symbol map `f : α → β` maps `ReadBall n t lev w` into `ReadBall n t lev (w.map f)`. -/
theorem readBall_map {α β : Type} [DecidableEq α] [DecidableEq β] (f : α → β)
    {n t : Nat} {w p : List α} (h : ReadBall n t lev w p) :
    ReadBall n t lev (w.map f) (p.map f) := by
  rcases h with ⟨hp, x, z, hlev, hwin⟩
  refine ⟨by simp [hp], x.map f, z.map f, ?_, ?_⟩
  · exact Nat.le_trans (lev_map_le f w x) hlev
  · dsimp [win] at hwin ⊢
    rw [← List.map_append, ← List.map_take, hwin]

/-- Prepending any common prefix `pref` preserves `ReadBall` membership at window `pref.length + n`. -/
theorem readBall_append_left {α : Type} [DecidableEq α] (pref : List α)
    {n t : Nat} {w p : List α} (h : ReadBall n t lev w p) :
    ReadBall (pref.length + n) t lev (pref ++ w) (pref ++ p) := by
  rcases h with ⟨hp, x, z, hlev, hwin⟩
  refine ⟨by simp [hp], pref ++ x, z, ?_, ?_⟩
  · rw [lev_append_left_cancel]; exact hlev
  · dsimp [win] at hwin ⊢
    rw [List.append_assoc, List.take_append,
        List.take_of_length_le (by omega),
        show pref.length + n - pref.length = n by omega, hwin]

/-! ============================================================================
    SECTION 2B. Adaptive 2-Bit Suffix Homopolymer Preservation, DNA Bit-Channel
                Lifting, & Kernel-Verified Witnesses (Theorem 16 / `thm:adapt-vt`)
    ============================================================================ -/

def headRun {α : Type} [DecidableEq α] (a : α) : List α → Nat
  | [] => 0
  | b :: xs => if a = b then headRun a xs + 1 else 0

def maxrun {α : Type} [DecidableEq α] : List α → Nat
  | [] => 0
  | a :: xs => max (headRun a xs + 1) (maxrun xs)

/-- Boundary Run-Separation for `headRun`: when `c ≠ x.getLast hx`, appending `c :: ys`
    does not extend the leading run of `x` for any symbol `a`. -/
theorem headRun_append_of_ne_getLast {α : Type} [DecidableEq α] (a : α) :
    ∀ (x : List α) (hx : x ≠ []) (c : α) (ys : List α),
      c ≠ x.getLast hx → headRun a (x ++ c :: ys) = headRun a x
  | [], hx, _, _, _ => absurd rfl hx
  | [d], hx, c, ys, hc => by
    have hcd : c ≠ d := hc
    simp only [List.singleton_append, headRun]
    by_cases had : a = d
    · subst had
      have hac : a ≠ c := fun h => hcd h.symm
      simp [hac]
    · simp [had]
  | d :: e :: es, hx, c, ys, hc => by
    have hc' : c ≠ (e :: es).getLast (List.cons_ne_nil e es) := hc
    have ih := headRun_append_of_ne_getLast a (e :: es) (List.cons_ne_nil e es) c ys hc'
    change headRun a (d :: ((e :: es) ++ c :: ys)) = headRun a (d :: e :: es)
    simp only [headRun, ih]

/-- **Exact Boundary Run-Separation (`maxrun_append_of_ne_getLast`):**
    For every non-empty `x` and `c ≠ x.getLast hx`, no run crosses the `x | (c :: ys)` boundary,
    so `maxrun (x ++ c :: ys) = max (maxrun x) (maxrun (c :: ys))`. -/
theorem maxrun_append_of_ne_getLast {α : Type} [DecidableEq α] :
    ∀ (x : List α) (hx : x ≠ []) (c : α) (ys : List α),
      c ≠ x.getLast hx → maxrun (x ++ c :: ys) = max (maxrun x) (maxrun (c :: ys))
  | [], hx, _, _, _ => absurd rfl hx
  | [d], hx, c, ys, hc => by
    have hdc : d ≠ c := fun h => hc h.symm
    simp only [List.singleton_append, maxrun, headRun, hdc, ↓reduceIte]
    omega
  | d :: e :: es, hx, c, ys, hc => by
    have hc' : c ≠ (e :: es).getLast (List.cons_ne_nil e es) := hc
    have hhr := headRun_append_of_ne_getLast d (e :: es) (List.cons_ne_nil e es) c ys hc'
    have ih := maxrun_append_of_ne_getLast (e :: es) (List.cons_ne_nil e es) c ys hc'
    change maxrun (d :: ((e :: es) ++ c :: ys)) = max (maxrun (d :: e :: es)) (maxrun (c :: ys))
    simp only [maxrun, hhr, ih]
    omega

theorem maxrun_pair_same {α : Type} [DecidableEq α] (c : α) :
    maxrun [c, c] = 2 := by
  simp [maxrun, headRun]

/-- **Theorem 16(2) (`thm_adapt_suffix_maxrun_iff` — Universal Zero-Boundary-Loss Homopolymer Preservation):**
    For all `h ≥ 2`, every non-empty word `x : List α`, and every symbol `c ≠ x.getLast hx`,
    `maxrun (x ++ [c, c]) ≤ h ↔ maxrun x ≤ h`. -/
theorem thm_adapt_suffix_maxrun_iff {α : Type} [DecidableEq α]
    {h : Nat} (hh : 2 ≤ h) (x : List α) (hx : x ≠ []) (c : α) (hc : c ≠ x.getLast hx) :
    maxrun (x ++ [c, c]) ≤ h ↔ maxrun x ≤ h := by
  rw [maxrun_append_of_ne_getLast x hx c [c] hc, maxrun_pair_same]
  omega

/-- General adaptive 2-symbol suffix `x ↦ x ++ [comp x_last, comp x_last]`. -/
def adaptSuffix {α : Type} (comp : α → α) : List α → List α
  | [] => []
  | a :: as =>
    let last := (a :: as).getLast (List.cons_ne_nil a as)
    (a :: as) ++ [comp last, comp last]

theorem adaptSuffix_eq_append {α : Type} (comp : α → α) (x : List α) (hx : x ≠ []) :
    adaptSuffix comp x = x ++ [comp (x.getLast hx), comp (x.getLast hx)] := by
  cases x with
  | nil => exact absurd rfl hx
  | cons a as => rfl

theorem adaptSuffix_length {α : Type} (comp : α → α) (x : List α) (hx : x ≠ []) :
    (adaptSuffix comp x).length = x.length + 2 := by
  rw [adaptSuffix_eq_append comp x hx, List.length_append]; rfl

theorem thm_adaptSuffix_maxrun_iff {α : Type} [DecidableEq α]
    (comp : α → α) (hfp_free : ∀ a : α, comp a ≠ a)
    {h : Nat} (hh : 2 ≤ h) (x : List α) (hx : x ≠ []) :
    maxrun (adaptSuffix comp x) ≤ h ↔ maxrun x ≤ h := by
  rw [adaptSuffix_eq_append comp x hx]
  exact thm_adapt_suffix_maxrun_iff hh x hx (comp (x.getLast hx)) (hfp_free (x.getLast hx))

/-- Binary adaptive 2-bit complement suffix `x ↦ x ++ [!x_k, !x_k]` (`Theorem 16(1)-(2)`). -/
def adaptSuffixBool : List Bool → List Bool :=
  adaptSuffix (!·)

theorem thm_adaptSuffixBool_maxrun_iff {h : Nat} (hh : 2 ≤ h) (x : List Bool) (hx : x ≠ []) :
    maxrun (adaptSuffixBool x) ≤ h ↔ maxrun x ≤ h :=
  thm_adaptSuffix_maxrun_iff (!·) (by intro b; cases b <;> decide) hh x hx

/-- Order-reversing involution `c ↦ q - 1 - c` on `Fin q` (for DNA `q = 4`, `c ↦ 3 - c`). -/
def finComp {q : Nat} (c : Fin q) : Fin q :=
  ⟨q - 1 - c.val, by have hc := c.isLt; omega⟩

theorem finComp_involutive {q : Nat} (c : Fin q) : finComp (finComp c) = c := by
  apply Fin.ext; dsimp [finComp]; have hc := c.isLt; omega

theorem finComp_ne_self_of_even {q : Nat} (heven : q % 2 = 0) (c : Fin q) :
    finComp c ≠ c := by
  intro heq
  have hv := congrArg Fin.val heq
  dsimp [finComp] at hv
  have hc := c.isLt
  omega

/-- Even-alphabet adaptive 2-symbol suffix `x ↦ x ++ [q - 1 - x_k, q - 1 - x_k]`. -/
def adaptSuffixFin {q : Nat} : List (Fin q) → List (Fin q) :=
  adaptSuffix finComp

/-- **Theorem 16(2) & (4) (`thm_adaptSuffixFin_even_maxrun_iff`):**
    For every even alphabet size `q` (`q % 2 = 0`, including binary `q = 2` and DNA `q = 4`)
    and every `h ≥ 2`, `adaptSuffixFin` preserves `S_q(·, h)` with zero boundary loss. -/
theorem thm_adaptSuffixFin_even_maxrun_iff {q h : Nat} (heven : q % 2 = 0) (hh : 2 ≤ h)
    (x : List (Fin q)) (hx : x ≠ []) :
    maxrun (adaptSuffixFin x) ≤ h ↔ maxrun x ≤ h :=
  thm_adaptSuffix_maxrun_iff finComp (finComp_ne_self_of_even heven) hh x hx

/-- Explicit DNA (`q = 4`, `c ↦ 3 - c`) zero-loss homopolymer preservation (`Theorem 16(4)`). -/
theorem cor_adaptSuffixDNA_maxrun_iff {h : Nat} (hh : 2 ≤ h)
    (x : List (Fin 4)) (hx : x ≠ []) :
    maxrun (adaptSuffixFin x) ≤ h ↔ maxrun x ≤ h :=
  thm_adaptSuffixFin_even_maxrun_iff (by decide) hh x hx

/-! ### DNA `q = 4` Bit-Channel Projection Theorem (`Theorem 16(4)`) -/

/-- High bit `⌊c / 2⌋` and low bit `c mod 2` of `c : Fin 4` (`c ↔ (dnaHi c, dnaLo c)`). -/
def dnaHi (c : Fin 4) : Bool := decide (2 ≤ c.val)
def dnaLo (c : Fin 4) : Bool := decide (c.val % 2 = 1)

theorem dnaHi_lo_inj (c₁ c₂ : Fin 4) (h1 : dnaHi c₁ = dnaHi c₂) (h2 : dnaLo c₁ = dnaLo c₂) :
    c₁ = c₂ := by
  revert c₁ c₂ h1 h2; decide

theorem list_dnaHi_lo_inj :
    ∀ (u v : List (Fin 4)), u.map dnaHi = v.map dnaHi → u.map dnaLo = v.map dnaLo → u = v
  | [], [], _, _ => rfl
  | [], _ :: _, h, _ => by simp at h
  | _ :: _, [], h, _ => by simp at h
  | a :: us, b :: vs, h1, h2 => by
    simp only [List.map_cons] at h1 h2
    rw [dnaHi_lo_inj a b (List.cons.inj h1).1 (List.cons.inj h2).1,
        list_dnaHi_lo_inj us vs (List.cons.inj h1).2 (List.cons.inj h2).2]

theorem dnaHi_finComp (c : Fin 4) : dnaHi (finComp c) = !dnaHi c := by revert c; decide
theorem dnaLo_finComp (c : Fin 4) : dnaLo (finComp c) = !dnaLo c := by revert c; decide

private theorem getLast_map_eq {α β : Type} (f : α → β) :
    ∀ (x : List α) (hx : x ≠ []), (x.map f).getLast (by intro h; exact hx (List.map_eq_nil_iff.mp h)) =
      f (x.getLast hx)
  | [], hx => absurd rfl hx
  | [_], _ => rfl
  | _ :: b :: bs, _ => getLast_map_eq f (b :: bs) (List.cons_ne_nil b bs)

theorem adaptSuffixFin_map_dnaHi (x : List (Fin 4)) :
    (adaptSuffixFin x).map dnaHi = adaptSuffixBool (x.map dnaHi) := by
  cases x with
  | nil => rfl
  | cons a as =>
    have hx : a :: as ≠ [] := List.cons_ne_nil a as
    have hmx : (a :: as).map dnaHi ≠ [] := List.cons_ne_nil _ _
    have hlast : ((a :: as).map dnaHi).getLast hmx = dnaHi ((a :: as).getLast hx) :=
      getLast_map_eq dnaHi (a :: as) hx
    rw [adaptSuffixFin, adaptSuffix_eq_append finComp (a :: as) hx,
        adaptSuffixBool, adaptSuffix_eq_append (!·) ((a :: as).map dnaHi) hmx,
        List.map_append]
    apply congrArg ((a :: as).map dnaHi ++ ·)
    rw [hlast]
    simp only [List.map_cons, List.map_nil, dnaHi_finComp]

theorem adaptSuffixFin_map_dnaLo (x : List (Fin 4)) :
    (adaptSuffixFin x).map dnaLo = adaptSuffixBool (x.map dnaLo) := by
  cases x with
  | nil => rfl
  | cons a as =>
    have hx : a :: as ≠ [] := List.cons_ne_nil a as
    have hmx : (a :: as).map dnaLo ≠ [] := List.cons_ne_nil _ _
    have hlast : ((a :: as).map dnaLo).getLast hmx = dnaLo ((a :: as).getLast hx) :=
      getLast_map_eq dnaLo (a :: as) hx
    rw [adaptSuffixFin, adaptSuffix_eq_append finComp (a :: as) hx,
        adaptSuffixBool, adaptSuffix_eq_append (!·) ((a :: as).map dnaLo) hmx,
        List.map_append]
    apply congrArg ((a :: as).map dnaLo ++ ·)
    rw [hlast]
    simp only [List.map_cons, List.map_nil, dnaLo_finComp]

/-- **Theorem 16(4) (`thm_dna_adapt_bitchannel_safe` — DNA Bit-Channel `ReadBall` Lifting):**
    For any window `n` and edit budget `t`, if `C_hi` and `C_lo` are `ReadBall n t lev`-disjoint
    binary codes, then `{w : List (Fin 4) | C_hi (w.map dnaHi) ∧ C_lo (w.map dnaLo)}` is
    `ReadBall n t lev`-disjoint over DNA (`Fin 4`). -/
theorem thm_dna_adapt_bitchannel_safe (n t : Nat) (C_hi C_lo : List Bool → Prop)
    (h_hi : ∀ u₁ u₂, C_hi u₁ → C_hi u₂ → u₁ ≠ u₂ →
      ∀ p, ReadBall n t lev u₁ p → ReadBall n t lev u₂ p → False)
    (h_lo : ∀ v₁ v₂, C_lo v₁ → C_lo v₂ → v₁ ≠ v₂ →
      ∀ p, ReadBall n t lev v₁ p → ReadBall n t lev v₂ p → False) :
    ∀ w₁ w₂ : List (Fin 4),
      (C_hi (w₁.map dnaHi) ∧ C_lo (w₁.map dnaLo)) →
      (C_hi (w₂.map dnaHi) ∧ C_lo (w₂.map dnaLo)) →
      w₁ ≠ w₂ →
      ∀ p, ReadBall n t lev w₁ p → ReadBall n t lev w₂ p → False := by
  intro w₁ w₂ ⟨h1_hi, h1_lo⟩ ⟨h2_hi, h2_lo⟩ hne p hp1 hp2
  by_cases heq_hi : w₁.map dnaHi = w₂.map dnaHi
  · have hne_lo : w₁.map dnaLo ≠ w₂.map dnaLo :=
      fun heq_lo => hne (list_dnaHi_lo_inj w₁ w₂ heq_hi heq_lo)
    exact h_lo (w₁.map dnaLo) (w₂.map dnaLo) h1_lo h2_lo hne_lo (p.map dnaLo)
      (readBall_map dnaLo hp1) (readBall_map dnaLo hp2)
  · exact h_hi (w₁.map dnaHi) (w₂.map dnaHi) h1_hi h2_hi heq_hi (p.map dnaHi)
      (readBall_map dnaHi hp1) (readBall_map dnaHi hp2)

theorem seqlev_symm {α : Type} [DecidableEq α] (a b : List α) :
    seqlev a b = seqlev b a := by
  dsimp [seqlev]
  rw [minTakeRight_eq_minTakeLeft a b b.length, minTakeRight_eq_minTakeLeft b a a.length]
  omega

theorem dbox_symm {α : Type} [DecidableEq α] (n t : Nat) (u v : List α)
    (hu : u.length = n) (hv : v.length = n) :
    dbox t u v = dbox t v u := by
  have haux : ∀ (x y : List α), x.length = n → y.length = n → dbox t x y ≤ dbox t y x := by
    intro x y hx hy
    rcases (dbox_le_iff n t (dbox t y x) y x hy hx).mp (Nat.le_refl _) with
      hsl | ⟨i, j, hi1, hi2, hj1, hj2, hlev⟩
    · rw [seqlev_symm] at hsl
      exact (dbox_le_iff n t (dbox t y x) x y hx hy).mpr (Or.inl hsl)
    · rw [lev_symm] at hlev
      exact (dbox_le_iff n t (dbox t y x) x y hx hy).mpr
        (Or.inr ⟨j, i, hj1, hj2, hi1, hi2, hlev⟩)
  exact Nat.le_antisymm (haux u v hu hv) (haux v u hv hu)

/-! ### Concrete Kernel-`decide` Adaptive-VT Verifications & Sharpness Obstructions -/

/-- 1-indexed Varshamov–Tenengolts sum `S(x) = ∑_{i=1}^k i · x_i` on `List Bool`. -/
def vtSumAux : Nat → List Bool → Nat
  | _, [] => 0
  | idx, b :: bs => (if b then idx else 0) + vtSumAux (idx + 1) bs

def vtSum (x : List Bool) : Nat :=
  vtSumAux 1 x

def hammingWeight : List Bool → Nat
  | [] => 0
  | b :: bs => (if b then 1 else 0) + hammingWeight bs

def allBoolWords : Nat → List (List Bool)
  | 0 => [[]]
  | k + 1 => (allBoolWords k).map (false :: ·) ++ (allBoolWords k).map (true :: ·)

/-- Computable enumeration of `C^{\mathrm{adapt}}_{k+2, a} = {adaptSuffixBool x : x ∈ VT_a(k; 2k)}`. -/
def adaptVTCoset (k a : Nat) : List (List Bool) :=
  ((allBoolWords k).filter (fun x => decide (vtSum x % (2 * k) = a))).map adaptSuffixBool

def pairwiseDboxFastCheck {α : Type} [DecidableEq α] (t bound : Nat) : List (List α) → Bool
  | [] => true
  | u :: us => (us.all (fun v => decide (bound ≤ dboxFast t u v))) && pairwiseDboxFastCheck t bound us

theorem pairwiseDboxFastCheck_sound {α : Type} [DecidableEq α] (n t : Nat) :
    ∀ {C : List (List α)},
      (∀ w ∈ C, w.length = n) →
      pairwiseDboxFastCheck t (2 * t + 1) C = true →
      ∀ u ∈ C, ∀ v ∈ C, u ≠ v →
        dbox t u v ≥ 2 * t + 1 ∧
        (∀ p, ReadBall n t lev u p → ReadBall n t lev v p → False)
  | [], _, _, _, hu, _, _, _ => by cases hu
  | w :: ws, hlen, hchk, u, hu, v, hv, hne => by
    simp only [pairwiseDboxFastCheck, Bool.and_eq_true] at hchk
    rcases List.mem_cons.mp hu with rfl | hu_ws
    · rcases List.mem_cons.mp hv with rfl | hv_ws
      · exact absurd rfl hne
      · have hdbf : 2 * t + 1 ≤ dboxFast t u v := by
          simpa using List.all_eq_true.mp hchk.1 v hv_ws
        rw [dboxFast_eq_dbox] at hdbf
        exact ⟨hdbf, dbox_sufficient_aux n t u v (hlen u (by simp)) (hlen v (by simp [hv_ws])) hdbf⟩
    · rcases List.mem_cons.mp hv with rfl | hv_ws
      · have hdbf : 2 * t + 1 ≤ dboxFast t v u := by
          simpa using List.all_eq_true.mp hchk.1 u hu_ws
        have hv_len := hlen v (by simp)
        have hu_len := hlen u (by simp [hu_ws])
        rw [dboxFast_eq_dbox, dbox_symm n t v u hv_len hu_len] at hdbf
        exact ⟨hdbf, dbox_sufficient_aux n t u v hu_len hv_len hdbf⟩
      · exact pairwiseDboxFastCheck_sound n t (fun z hz => hlen z (by simp [hz])) hchk.2
          u hu_ws v hv_ws hne

/-- **Kernel `decide` Check (`thm_adapt_vt_n5_all_cosets_safe` — Theorem 16(1) at `n = 5`):**
    Across ALL 6 cosets `a ∈ Fin 6` (`k = 3`), `C^{\mathrm{adapt}}_{5, a}` is duplicate-free
    and every distinct pair has `dbox 1 u v ≥ 3` and disjoint `ReadBall 5 1 lev`. -/
theorem thm_adapt_vt_n5_all_cosets_safe (a : Fin 6) :
    let C := adaptVTCoset 3 a.val
    NoDup C ∧
    (∀ w ∈ C, w.length = 5) ∧
    (∀ u ∈ C, ∀ v ∈ C, u ≠ v →
      dbox 1 u v ≥ 3 ∧ (∀ p, ReadBall 5 1 lev u p → ReadBall 5 1 lev v p → False)) := by
  intro C
  have hnd : noDupBool C = true := by revert a; decide
  have hlen : ∀ w ∈ C, w.length = 5 := by revert a; decide
  have hchk : pairwiseDboxFastCheck 1 3 C = true := by revert a; decide
  exact ⟨noDupBool_imp_noDup hnd, hlen, pairwiseDboxFastCheck_sound 5 1 hlen hchk⟩

/-- **Kernel `decide` Check (`thm_adapt_vt_n6_all_cosets_safe` — Theorem 16(1) at `n = 6`):**
    Across ALL 8 cosets `a ∈ Fin 8` (`k = 4`), `C^{\mathrm{adapt}}_{6, a}` is duplicate-free
    and every distinct pair has `dbox 1 u v ≥ 3` and disjoint `ReadBall 6 1 lev`. -/
theorem thm_adapt_vt_n6_all_cosets_safe (a : Fin 8) :
    let C := adaptVTCoset 4 a.val
    NoDup C ∧
    (∀ w ∈ C, w.length = 6) ∧
    (∀ u ∈ C, ∀ v ∈ C, u ≠ v →
      dbox 1 u v ≥ 3 ∧ (∀ p, ReadBall 6 1 lev u p → ReadBall 6 1 lev v p → False)) := by
  intro C
  have hnd : noDupBool C = true := by revert a; decide
  have hlen : ∀ w ∈ C, w.length = 6 := by revert a; decide
  have hchk : pairwiseDboxFastCheck 1 3 C = true := by revert a; decide
  exact ⟨noDupBool_imp_noDup hnd, hlen, pairwiseDboxFastCheck_sound 6 1 hlen hchk⟩

/-- **Kernel `decide` Check (`thm_adapt_vt_n7_coset0_size4` — Theorem 16(1) `n = 7` Witness):**
    `C^{\mathrm{adapt}}_{7, 0}` has exact size `4` (strictly beating `A_CF(2, 7, 1) = 2` by `2×`)
    and is zero-error fixed-window `1`-edit decodable. -/
theorem thm_adapt_vt_n7_coset0_size4 :
    let C := adaptVTCoset 5 0
    NoDup C ∧
    C.length = 4 ∧
    (∀ w ∈ C, w.length = 7) ∧
    (∀ u ∈ C, ∀ v ∈ C, u ≠ v →
      dbox 1 u v ≥ 3 ∧ (∀ p, ReadBall 7 1 lev u p → ReadBall 7 1 lev v p → False)) := by
  intro C
  have hlen : ∀ w ∈ C, w.length = 7 := by decide
  exact ⟨noDupBool_imp_noDup (by decide), rfl, hlen,
    pairwiseDboxFastCheck_sound 7 1 hlen (by decide)⟩

/-- Explicit size-6 subcode `C^{\mathrm{adapt}}_{9, 0} ∩ S_2(9, 2)`, attaining the certified
    global optimum `α_ball(S_2(9, 2), 1) = 6` (`slcodes.tex` Theorem 16(2)). -/
def adaptVT9_h2 : List (List Bool) :=
  [ [false, false, true, false, true, true, false, true, true]   -- 001011011
  , [false, false, true, true, false, false, true, false, false] -- 001100100
  , [false, true, false, false, true, false, true, false, false] -- 010010100
  , [true, false, true, true, false, true, false, true, true]    -- 101101011
  , [true, true, false, false, true, true, false, true, true]    -- 110011011
  , [true, true, false, true, false, false, true, false, false]  -- 110100100
  ]

/-- **Kernel `decide` Check (`thm_adapt_vt_n9_h2_opt_size6` — Theorem 16(2) Optimal `S_2(9, 2)` Code):**
    `adaptVT9_h2` has 6 distinct binary codewords of length 9, every codeword satisfies
    `maxrun w ≤ 2`, `vtSum (w.take 7) % 14 = 0`, and `w = adaptSuffixBool (w.take 7)`, and
    every distinct pair satisfies `dbox 1 u v ≥ 3` and has disjoint `ReadBall 9 1 lev`. -/
theorem thm_adapt_vt_n9_h2_opt_size6 :
    NoDup adaptVT9_h2 ∧
    adaptVT9_h2.length = 6 ∧
    (∀ w ∈ adaptVT9_h2,
      w.length = 9 ∧ maxrun w ≤ 2 ∧ vtSum (w.take 7) % 14 = 0 ∧ w = adaptSuffixBool (w.take 7)) ∧
    (∀ u ∈ adaptVT9_h2, ∀ v ∈ adaptVT9_h2, u ≠ v →
      dbox 1 u v ≥ 3 ∧ (∀ p, ReadBall 9 1 lev u p → ReadBall 9 1 lev v p → False)) := by
  have hlen : ∀ w ∈ adaptVT9_h2, w.length = 9 := by decide
  exact ⟨noDupBool_imp_noDup (by decide), rfl, by decide,
    pairwiseDboxFastCheck_sound 9 1 hlen (by decide)⟩

/-- Explicit size-4 homopolymer-2-safe DNA (`Fin 4`) bit-channel adaptive-VT code
    `C^{\mathrm{DNA}}_{5, 3, 3} ⊆ S_4(5, 2)` (`Theorem 16(4)`). -/
def dnaAdaptVT5_33 : List (List (Fin 4)) :=
  [ [0, 0, 3, 0, 0]
  , [1, 1, 2, 1, 1]
  , [2, 2, 1, 2, 2]
  , [3, 3, 0, 3, 3]
  ]

theorem thm_dna_adapt_vt_n5_coset33_safe :
    NoDup dnaAdaptVT5_33 ∧
    dnaAdaptVT5_33.length = 4 ∧
    (∀ w ∈ dnaAdaptVT5_33,
      w.length = 5 ∧ maxrun w ≤ 2 ∧ w = adaptSuffixFin (w.take 3) ∧
      w.map dnaHi ∈ adaptVTCoset 3 3 ∧ w.map dnaLo ∈ adaptVTCoset 3 3) ∧
    (∀ w₁ ∈ dnaAdaptVT5_33, ∀ w₂ ∈ dnaAdaptVT5_33, w₁ ≠ w₂ →
      ∀ p, ReadBall 5 1 lev w₁ p → ReadBall 5 1 lev w₂ p → False) := by
  refine ⟨noDupBool_imp_noDup (by decide), rfl, by decide, ?_⟩
  have hbin := (thm_adapt_vt_n5_all_cosets_safe ⟨3, by decide⟩).2.2
  have hproj := thm_dna_adapt_bitchannel_safe 5 1
    (fun u => u ∈ adaptVTCoset 3 3) (fun u => u ∈ adaptVTCoset 3 3)
    (fun u₁ u₂ hu₁ hu₂ hne => (hbin u₁ hu₁ u₂ hu₂ hne).2)
    (fun v₁ v₂ hv₁ hv₂ hne => (hbin v₁ hv₁ v₂ hv₂ hne).2)
  have hmem : ∀ w ∈ dnaAdaptVT5_33,
      w.map dnaHi ∈ adaptVTCoset 3 3 ∧ w.map dnaLo ∈ adaptVTCoset 3 3 := by decide
  intro w₁ hw₁ w₂ hw₂ hne
  exact hproj w₁ w₂ (hmem w₁ hw₁) (hmem w₂ hw₂) hne

private theorem readBall_of_fast {α : Type} [DecidableEq α]
    (n t : Nat) (w p x z : List α)
    (hp : p.length = n) (hl : levFast w x ≤ t) (hw : win n x z = p) :
    ReadBall n t lev w p :=
  ⟨hp, x, z, by rw [← levFast_eq_lev]; exact hl, hw⟩

/-- **Theorem 16(3a) (`thm_adapt_vt_sharpness_mod_2k_sub_1` — Modulus `2k - 1` Sharpness):**
    At `k = 4`, reducing the modulus from `2k = 8` to `2k - 1 = 7` admits `x = 0000` and
    `y = 0011` (`vtSum x % 7 = vtSum y % 7 = 0`), whose adaptive-suffix codewords `000011`
    and `001100` collide at window `000110`. -/
theorem thm_adapt_vt_sharpness_mod_2k_sub_1 :
    let x := [false, false, false, false]
    let y := [false, false, true, true]
    let u := adaptSuffixBool x
    let v := adaptSuffixBool y
    let p := [false, false, false, true, true, false]
    x.length = 4 ∧ y.length = 4 ∧ x ≠ y ∧
    vtSum x % 7 = 0 ∧ vtSum y % 7 = 0 ∧
    ReadBall 6 1 lev u p ∧ ReadBall 6 1 lev v p := by
  refine ⟨rfl, rfl, by decide, by decide, by decide, ?_, ?_⟩
  · exact readBall_of_fast 6 1 _ _ [false, false, false, true, true] [false] rfl (by decide) rfl
  · exact readBall_of_fast 6 1 _ _ [false, false, false, true, true, false, false] [] rfl (by decide) rfl

/-- **Theorem 16(3b) (`thm_adapt_vt_sharpness_const_2bit` — All Constant 2-Bit Suffixes Fail):**
    `x = 0110` and `y = 1001` have identical integer VT sum `vtSum x = vtSum y = 5`,
    identical Hamming weight `2`, and `lev x y = 3`, yet for EVERY constant 2-bit suffix
    `[s₁, s₂]`, `ReadBall 6 1 lev (x ++ [s₁, s₂])` and `ReadBall 6 1 lev (y ++ [s₁, s₂])` collide! -/
theorem thm_adapt_vt_sharpness_const_2bit :
    let x := [false, true, true, false]
    let y := [true, false, false, true]
    vtSum x = 5 ∧ vtSum y = 5 ∧
    hammingWeight x = 2 ∧ hammingWeight y = 2 ∧
    lev x y = 3 ∧
    ∀ s₁ s₂ : Bool, ∃ p,
      ReadBall 6 1 lev (x ++ [s₁, s₂]) p ∧ ReadBall 6 1 lev (y ++ [s₁, s₂]) p := by
  refine ⟨by decide, by decide, by decide, by decide, ?_, ?_⟩
  · rw [← levFast_eq_lev]; decide
  · intro s₁ s₂
    cases s₁ <;> cases s₂
    · -- suffix `00` -> `001000`
      refine ⟨[false, false, true, false, false, false], ?_, ?_⟩
      · exact readBall_of_fast 6 1 _ _ [false, false, true, false, false, false] [] rfl (by decide) rfl
      · exact readBall_of_fast 6 1 _ _ [false, false, true, false, false] [false] rfl (by decide) rfl
    · -- suffix `01` -> `010010`
      refine ⟨[false, true, false, false, true, false], ?_, ?_⟩
      · exact readBall_of_fast 6 1 _ _ [false, true, false, false, true] [false] rfl (by decide) rfl
      · exact readBall_of_fast 6 1 _ _ [false, true, false, false, true, false, true] [] rfl (by decide) rfl
    · -- suffix `10` -> `001101`
      refine ⟨[false, false, true, true, false, true], ?_, ?_⟩
      · exact readBall_of_fast 6 1 _ _ [false, false, true, true, false, true, false] [] rfl (by decide) rfl
      · exact readBall_of_fast 6 1 _ _ [false, false, true, true, false] [true] rfl (by decide) rfl
    · -- suffix `11` -> `010011`
      refine ⟨[false, true, false, false, true, true], ?_, ?_⟩
      · exact readBall_of_fast 6 1 _ _ [false, true, false, false, true, true] [] rfl (by decide) rfl
      · exact readBall_of_fast 6 1 _ _ [false, true, false, false, true, true, true] [] rfl (by decide) rfl

/-- **Theorem 16(3c) (`thm_adapt_vt_sharpness_adapt_1bit` — Adaptive 1-Bit Suffix Fails):**
    `x = 0010` and `y = 1100` have identical integer VT sum `vtSum x = vtSum y = 3` and
    `lev x y = 3`, yet appending the 1-bit adaptive suffix `[!x_last]` yields `00101` and
    `11001`, which collide at window `10010`. -/
theorem thm_adapt_vt_sharpness_adapt_1bit :
    let x := [false, false, true, false]
    let y := [true, true, false, false]
    let u := x ++ [!x.getLast (by decide)]
    let v := y ++ [!y.getLast (by decide)]
    let p := [true, false, false, true, false]
    vtSum x = 3 ∧ vtSum y = 3 ∧ lev x y = 3 ∧
    ReadBall 5 1 lev u p ∧ ReadBall 5 1 lev v p := by
  refine ⟨by decide, by decide, ?_, ?_, ?_⟩
  · rw [← levFast_eq_lev]; decide
  · exact readBall_of_fast 5 1 _ _ [true, false, false, true, false, true] [] rfl (by decide) rfl
  · exact readBall_of_fast 5 1 _ _ [true, false, false, true] [false] rfl (by decide) rfl

/-! ============================================================================
    SECTION 3. Constant-Guard Impossibility, Universal `(t+1, t)` & `aab` Lifting,
               & Complete `t = 1` Length-3 Guard Characterization (`§3.4`)
    ============================================================================ -/

/-! ### 3.1 Reversal, Right-Cancellation, Row-Splitting, & Predicate Counting -/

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
      | succ m =>
        exact EditsWithin.step (OneEdit.del a xs) (lev_le_imp_editsWithin xs (b :: ys) m (by omega))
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

theorem lev_append_right_cancel {α : Type} [DecidableEq α] (x y c : List α) :
    lev (x ++ c) (y ++ c) = lev x y := by
  rw [← lev_reverse_eq (x ++ c) (y ++ c), List.reverse_append, List.reverse_append,
      lev_append_left_cancel, lev_reverse_eq]

theorem lev_split_row {α : Type} [DecidableEq α] :
    ∀ (u₁ u₂ v : List α),
      ∃ js, js ≤ v.length ∧ lev u₁ (v.take js) + lev u₂ (v.drop js) ≤ lev (u₁ ++ u₂) v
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
        have hmin : lev (a :: us) (b :: vs.take js) ≤
            lev us (vs.take js) + (if a = b then 0 else 1) := by
          rw [lev_cons_cons]; exact Nat.min_le_right _ _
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

/-! ### 3.2 Universal Constant-Guard Impossibility (`q ≥ 2`, `m ≥ 3`) -/

private theorem lev_del_head {α : Type} [DecidableEq α] (c : α) (ws : List α) :
    lev (c :: ws) ws ≤ 1 := by
  have h := lev_cons_left_le c ws ws
  rw [lev_self] at h; exact h

private theorem lev_ins_head {α : Type} [DecidableEq α] (c : α) (ws : List α) :
    lev ws (c :: ws) ≤ 1 := by
  have h := lev_cons_right_le ws c ws
  rw [lev_self] at h; exact h

private theorem lev_sub_head {α : Type} [DecidableEq α] (c d : α) (ws : List α) :
    lev (c :: ws) (d :: ws) ≤ 1 := by
  rw [lev_cons_cons, lev_self]; split <;> omega

/-- Universal payload pair `[a, a, b]` vs. `[b, b, a]` has exact Levenshtein distance `3`. -/
theorem lev_aab_bba {α : Type} [DecidableEq α] {a b : α} (hab : a ≠ b) :
    lev [a, a, b] [b, b, a] = 3 := by
  have hba : b ≠ a := fun h => hab h.symm
  simp [lev, levStep, hab, hba]

private theorem pick_other_sym {α : Type} [DecidableEq α]
    {a₀ b₀ : α} (hne : a₀ ≠ b₀) (a : α) : ∃ b : α, a ≠ b := by
  by_cases ha : a = a₀
  · subst ha; exact ⟨b₀, hne⟩
  · exact ⟨a₀, ha⟩

/-- **Universal Length-1 Constant-Guard Impossibility (`thm_guard_len1_impossible`):**
    For any `a ≠ b` and EVERY payload length `m ≥ 3`, appending `[a]` fails to separate
    payloads `x, y` of length `m` with `lev x y = 3` under `ReadBall (m + 1) 1 lev`. -/
theorem thm_guard_len1_impossible {α : Type} [DecidableEq α]
    {a b : α} (hab : a ≠ b) {m : Nat} (hm : 3 ≤ m) :
    ∃ x y p : List α,
      x.length = m ∧ y.length = m ∧ lev x y = 3 ∧
      ReadBall (m + 1) 1 lev (x ++ [a]) p ∧
      ReadBall (m + 1) 1 lev (y ++ [a]) p := by
  let pref := List.replicate (m - 3) a
  have hpref : pref.length = m - 3 := List.length_replicate
  have hbu3 : ReadBall 4 1 lev [a, a, b, a] [a, b, a, a] :=
    ⟨rfl, [a, b, a], [a], lev_del_head a [a, b, a], rfl⟩
  have hbv3 : ReadBall 4 1 lev [b, b, a, a] [a, b, a, a] :=
    ⟨rfl, [a, b, a, a], [], lev_sub_head b a [b, a, a], rfl⟩
  refine ⟨pref ++ [a, a, b], pref ++ [b, b, a], pref ++ [a, b, a, a], ?_, ?_, ?_, ?_, ?_⟩
  · simp [hpref]; omega
  · simp [hpref]; omega
  · rw [lev_append_left_cancel]; exact lev_aab_bba hab
  · have h := readBall_append_left pref hbu3
    rw [hpref, show m - 3 + 4 = m + 1 by omega] at h
    simpa [List.append_assoc] using h
  · have h := readBall_append_left pref hbv3
    rw [hpref, show m - 3 + 4 = m + 1 by omega] at h
    simpa [List.append_assoc] using h

/-- **Universal Length-2 `[a, a]` Constant-Guard Impossibility (`thm_guard_len2_aa_impossible`):** -/
theorem thm_guard_len2_aa_impossible {α : Type} [DecidableEq α]
    {a b : α} (hab : a ≠ b) {m : Nat} (hm : 3 ≤ m) :
    ∃ x y p : List α,
      x.length = m ∧ y.length = m ∧ lev x y = 3 ∧
      ReadBall (m + 2) 1 lev (x ++ [a, a]) p ∧
      ReadBall (m + 2) 1 lev (y ++ [a, a]) p := by
  let pref := List.replicate (m - 3) a
  have hpref : pref.length = m - 3 := List.length_replicate
  have hbu3 : ReadBall 5 1 lev [a, a, b, a, a] [a, b, a, a, a] :=
    ⟨rfl, [a, b, a, a], [a], lev_del_head a [a, b, a, a], rfl⟩
  have hbv3 : ReadBall 5 1 lev [b, b, a, a, a] [a, b, a, a, a] :=
    ⟨rfl, [a, b, a, a, a], [], lev_sub_head b a [b, a, a, a], rfl⟩
  refine ⟨pref ++ [a, a, b], pref ++ [b, b, a], pref ++ [a, b, a, a, a], ?_, ?_, ?_, ?_, ?_⟩
  · simp [hpref]; omega
  · simp [hpref]; omega
  · rw [lev_append_left_cancel]; exact lev_aab_bba hab
  · have h := readBall_append_left pref hbu3
    rw [hpref, show m - 3 + 5 = m + 2 by omega] at h
    simpa [List.append_assoc] using h
  · have h := readBall_append_left pref hbv3
    rw [hpref, show m - 3 + 5 = m + 2 by omega] at h
    simpa [List.append_assoc] using h

/-- **Universal Length-2 `[a, b]` (`a ≠ b`) Constant-Guard Impossibility (`thm_guard_len2_ab_impossible`):** -/
theorem thm_guard_len2_ab_impossible {α : Type} [DecidableEq α]
    {a b : α} (hab : a ≠ b) {m : Nat} (hm : 3 ≤ m) :
    ∃ x y p : List α,
      x.length = m ∧ y.length = m ∧ lev x y = 3 ∧
      ReadBall (m + 2) 1 lev (x ++ [a, b]) p ∧
      ReadBall (m + 2) 1 lev (y ++ [a, b]) p := by
  let pref := List.replicate (m - 3) a
  have hpref : pref.length = m - 3 := List.length_replicate
  have hbu3 : ReadBall 5 1 lev [a, a, b, a, b] [b, a, a, b, a] :=
    ⟨rfl, [b, a, a, b, a, b], [], lev_ins_head b [a, a, b, a, b], rfl⟩
  have hbv3 : ReadBall 5 1 lev [b, b, a, a, b] [b, a, a, b, a] :=
    ⟨rfl, [b, a, a, b], [a], lev_del_head b [b, a, a, b], rfl⟩
  refine ⟨pref ++ [a, a, b], pref ++ [b, b, a], pref ++ [b, a, a, b, a], ?_, ?_, ?_, ?_, ?_⟩
  · simp [hpref]; omega
  · simp [hpref]; omega
  · rw [lev_append_left_cancel]; exact lev_aab_bba hab
  · have h := readBall_append_left pref hbu3
    rw [hpref, show m - 3 + 5 = m + 2 by omega] at h
    simpa [List.append_assoc] using h
  · have h := readBall_append_left pref hbv3
    rw [hpref, show m - 3 + 5 = m + 2 by omega] at h
    simpa [List.append_assoc] using h

/-- **Universal Impossibility of ALL Length-2 Constant Guards (`thm_all_len2_guards_impossible`):**
    Over any alphabet with `a₀ ≠ b₀`, EVERY length-2 constant guard `[g₁, g₂]` (`0 / q²` valid,
    e.g., `0 / 16` in DNA) fails for every payload length `m ≥ 3`. -/
theorem thm_all_len2_guards_impossible {α : Type} [DecidableEq α]
    {a₀ b₀ : α} (hne : a₀ ≠ b₀) (g₁ g₂ : α) {m : Nat} (hm : 3 ≤ m) :
    ∃ x y p : List α,
      x.length = m ∧ y.length = m ∧ lev x y = 3 ∧
      ReadBall (m + 2) 1 lev (x ++ [g₁, g₂]) p ∧
      ReadBall (m + 2) 1 lev (y ++ [g₁, g₂]) p := by
  by_cases hg : g₁ = g₂
  · subst hg
    rcases pick_other_sym hne g₁ with ⟨b, hgb⟩
    exact thm_guard_len2_aa_impossible hgb hm
  · exact thm_guard_len2_ab_impossible hg hm

/-- **Universal Palindromic Length-3 `[a, a, a]` Guard Impossibility (`thm_guard_len3_aaa_impossible`):** -/
theorem thm_guard_len3_aaa_impossible {α : Type} [DecidableEq α]
    {a b : α} (hab : a ≠ b) {m : Nat} (hm : 3 ≤ m) :
    ∃ x y p : List α,
      x.length = m ∧ y.length = m ∧ lev x y = 3 ∧
      ReadBall (m + 3) 1 lev (x ++ [a, a, a]) p ∧
      ReadBall (m + 3) 1 lev (y ++ [a, a, a]) p := by
  let pref := List.replicate (m - 3) a
  have hpref : pref.length = m - 3 := List.length_replicate
  have hbu3 : ReadBall 6 1 lev [a, a, b, a, a, a] [a, b, a, a, a, a] :=
    ⟨rfl, [a, b, a, a, a], [a], lev_del_head a [a, b, a, a, a], rfl⟩
  have hbv3 : ReadBall 6 1 lev [b, b, a, a, a, a] [a, b, a, a, a, a] :=
    ⟨rfl, [a, b, a, a, a, a], [], lev_sub_head b a [b, a, a, a, a], rfl⟩
  refine ⟨pref ++ [a, a, b], pref ++ [b, b, a], pref ++ [a, b, a, a, a, a], ?_, ?_, ?_, ?_, ?_⟩
  · simp [hpref]; omega
  · simp [hpref]; omega
  · rw [lev_append_left_cancel]; exact lev_aab_bba hab
  · have h := readBall_append_left pref hbu3
    rw [hpref, show m - 3 + 6 = m + 3 by omega] at h
    simpa [List.append_assoc] using h
  · have h := readBall_append_left pref hbv3
    rw [hpref, show m - 3 + 6 = m + 3 by omega] at h
    simpa [List.append_assoc] using h

/-- **Universal Palindromic Length-3 `[a, b, a]` (`a ≠ b`) Guard Impossibility (`thm_guard_len3_aba_impossible`):** -/
theorem thm_guard_len3_aba_impossible {α : Type} [DecidableEq α]
    {a b : α} (hab : a ≠ b) {m : Nat} (hm : 3 ≤ m) :
    ∃ x y p : List α,
      x.length = m ∧ y.length = m ∧ lev x y = 3 ∧
      ReadBall (m + 3) 1 lev (x ++ [a, b, a]) p ∧
      ReadBall (m + 3) 1 lev (y ++ [a, b, a]) p := by
  let pref := List.replicate (m - 3) a
  have hpref : pref.length = m - 3 := List.length_replicate
  have hbu3 : ReadBall 6 1 lev [a, a, b, a, b, a] [b, a, a, b, a, b] :=
    ⟨rfl, [b, a, a, b, a, b, a], [], lev_ins_head b [a, a, b, a, b, a], rfl⟩
  have hbv3 : ReadBall 6 1 lev [b, b, a, a, b, a] [b, a, a, b, a, b] :=
    ⟨rfl, [b, a, a, b, a], [b], lev_del_head b [b, a, a, b, a], rfl⟩
  refine ⟨pref ++ [a, a, b], pref ++ [b, b, a], pref ++ [b, a, a, b, a, b], ?_, ?_, ?_, ?_, ?_⟩
  · simp [hpref]; omega
  · simp [hpref]; omega
  · rw [lev_append_left_cancel]; exact lev_aab_bba hab
  · have h := readBall_append_left pref hbu3
    rw [hpref, show m - 3 + 6 = m + 3 by omega] at h
    simpa [List.append_assoc] using h
  · have h := readBall_append_left pref hbv3
    rw [hpref, show m - 3 + 6 = m + 3 by omega] at h
    simpa [List.append_assoc] using h

/-- **Universal Impossibility of ALL Palindromic (`g₁ = g₃`) Length-3 Guards (`thm_all_palindromic_len3_guards_impossible`):**
    Over any alphabet with `a₀ ≠ b₀`, EVERY length-3 guard `[g₁, g₂, g₁]` fails for all `m ≥ 3`. -/
theorem thm_all_palindromic_len3_guards_impossible {α : Type} [DecidableEq α]
    {a₀ b₀ : α} (hne : a₀ ≠ b₀) (g₁ g₂ : α) {m : Nat} (hm : 3 ≤ m) :
    ∃ x y p : List α,
      x.length = m ∧ y.length = m ∧ lev x y = 3 ∧
      ReadBall (m + 3) 1 lev (x ++ [g₁, g₂, g₁]) p ∧
      ReadBall (m + 3) 1 lev (y ++ [g₁, g₂, g₁]) p := by
  by_cases hg : g₁ = g₂
  · subst hg
    rcases pick_other_sym hne g₁ with ⟨b, hgb⟩
    exact thm_guard_len3_aaa_impossible hgb hm
  · exact thm_guard_len3_aba_impossible hg hm

/-! ### 3.3 Universal `(t + 1, t)` & `(t, t + 1)` Disjoint-Alphabet Lifting & `aab` Guard Lifting -/

/-- Core prefix-alignment inequality for `(t + 1, t)` disjoint-alphabet suffixes (`|B₁| = t + 1`, `|B₂| = t`). -/
theorem lev_disjoint_suffix_prefix_ge_rev {α : Type} [DecidableEq α]
    (P : α → Bool) (k t : Nat) (x y B₁ B₂ : List α)
    (hx : x.length = k) (hy : y.length = k)
    (hB₁ : B₁.length = t + 1) (hB₂ : B₂.length = t)
    (hP₁ : ∀ c ∈ B₁, P c = true) (hP₂ : ∀ c ∈ B₂, P c = false)
    (hdist : lev x y ≥ 2 * t + 1)
    (a j : Nat) (ha : a ≤ t) (hj : j ≤ k + 2 * t + 1)
    (hmode : a = t ∨ (k + t + 1 ≤ j ∧ j ≤ k + t + 1 + a)) :
    lev ((x ++ B₁) ++ B₂.take a) (((y ++ B₁) ++ B₂).take j) ≥ 2 * t + 1 := by
  generalize hV_def : ((y ++ B₁) ++ B₂).take j = V
  have hV_len : V.length = j := by
    rw [← hV_def, List.length_take, List.length_append, List.length_append, hy, hB₁, hB₂]
    omega
  by_cases hjk : j ≤ k
  · rcases hmode with hat | ⟨hkj, _⟩
    · subst hat
      have hlen := (lev_len_diff_le ((x ++ B₁) ++ B₂.take a) V).1
      rw [List.length_append, List.length_append, hx, hB₁, List.length_take, hB₂,
          Nat.min_self, hV_len] at hlen
      omega
    · omega
  · rcases lev_split_row (x ++ B₁) (B₂.take a) V with ⟨js, hjs_V, hsp⟩
    rw [hV_len] at hjs_V
    have hV_take : V.take js = ((y ++ B₁) ++ B₂).take js := by
      rw [← hV_def, List.take_take, Nat.min_eq_left hjs_V]
    have hV_split : V.take js ++ V.drop js = V := List.take_append_drop js V
    by_cases hjs_kt : k + t + 1 ≤ js
    · -- Subcase 1: `k + t + 1 ≤ js ≤ j`
      have hV_js : V.take js = (y ++ B₁) ++ B₂.take (js - (k + t + 1)) := by
        rw [hV_take, List.take_append]
        have hlen_yb1 : (y ++ B₁).length = k + t + 1 := by rw [List.length_append, hy, hB₁]; omega
        rw [hlen_yb1, List.take_of_length_le (by omega)]
      have hpref_cost : lev (x ++ B₁) (V.take js) + (js - (k + t + 1)) ≥ lev x y := by
        rw [hV_js]
        have ht := lev_triangle (x ++ B₁) ((y ++ B₁) ++ B₂.take (js - (k + t + 1))) (y ++ B₁)
        have happ := lev_append_dist (y ++ B₁) (B₂.take (js - (k + t + 1)))
        rw [lev_symm (y ++ B₁) _] at happ
        have hlen_tk : (B₂.take (js - (k + t + 1))).length ≤ js - (k + t + 1) :=
          List.length_take_le _ _
        rw [lev_append_right_cancel x y B₁] at ht
        omega
      have ha_len : (B₂.take a).length = a := by rw [List.length_take, hB₂, Nat.min_eq_left ha]
      have hdrop_len : (V.drop js).length = j - js := by rw [List.length_drop, hV_len]
      have hsuf_len := (lev_len_diff_le (B₂.take a) (V.drop js)).1
      rw [ha_len, hdrop_len] at hsuf_len
      rcases hmode with hat | ⟨_, hja⟩ <;> omega
    · by_cases hjs_k : k ≤ js
      · -- Subcase 2: `k ≤ js < k + t + 1`
        have hV_js : V.take js = y ++ B₁.take (js - k) := by
          rw [hV_take, List.take_append_of_le_length (by rw [List.length_append, hy, hB₁]; omega),
              List.take_append, hy, List.take_of_length_le (by omega)]
        have hpref_cost : lev (x ++ B₁) (V.take js) + (k + t + 1 - js) ≥ lev x y := by
          rw [hV_js]
          have hB1_split : y ++ B₁ = (y ++ B₁.take (js - k)) ++ B₁.drop (js - k) := by
            rw [List.append_assoc, List.take_append_drop]
          have ht := lev_triangle (x ++ B₁) (y ++ B₁.take (js - k)) (y ++ B₁)
          have happ := lev_append_dist (y ++ B₁.take (js - k)) (B₁.drop (js - k))
          rw [← hB1_split] at happ
          have hdrop_b1 : (B₁.drop (js - k)).length = k + t + 1 - js := by
            rw [List.length_drop, hB₁]; omega
          rw [lev_append_right_cancel x y B₁] at ht
          omega
        -- Critical length-difference bound handling `js = k` (`d = t + 1`):
        have hpref_len : k + t + 1 ≤ js + lev (x ++ B₁) (V.take js) := by
          have hl := (lev_len_diff_le (x ++ B₁) (V.take js)).1
          rw [List.length_append, hx, hB₁, List.length_take, hV_len, Nat.min_eq_left hjs_V] at hl
          omega
        by_cases hj_kt : k + t + 1 ≤ j
        · -- Sub-branch 2a: `k + t + 1 ≤ j` (`countPred P` conservation)
          have hV_eq : V = (y ++ B₁) ++ B₂.take (j - (k + t + 1)) := by
            rw [← hV_def, List.take_append]
            have hlen_yb1 : (y ++ B₁).length = k + t + 1 := by rw [List.length_append, hy, hB₁]; omega
            rw [hlen_yb1, List.take_of_length_le (by omega)]
          have hcV : countPred P V = countPred P y + (t + 1) := by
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
        · -- Sub-branch 2b: `j < k + t + 1` (`a = t`, `countPred (!P ·)` + `hpref_len`)
          rcases hmode with hat | ⟨hkj, _⟩
          · subst hat
            let Q : α → Bool := fun c => !P c
            have hQ₁ : ∀ c ∈ B₁, Q c = false := by intro c hc; dsimp [Q]; rw [hP₁ c hc]; rfl
            have hQ₂ : ∀ c ∈ B₂, Q c = true := by intro c hc; dsimp [Q]; rw [hP₂ c hc]; rfl
            have hV_eq : V = y ++ B₁.take (j - k) := by
              rw [← hV_def,
                  List.take_append_of_le_length (by rw [List.length_append, hy, hB₁]; omega),
                  List.take_append, hy, List.take_of_length_le (by omega)]
            have hcV : countPred Q V = countPred Q y := by
              rw [hV_eq, countPred_append, countPred_take_of_false Q hQ₁]; omega
            have hcV_take : countPred Q (V.take js) = countPred Q y := by
              rw [hV_js, countPred_append, countPred_take_of_false Q hQ₁]; omega
            have hc_sum := countPred_append Q (V.take js) (V.drop js)
            rw [hV_split, hcV, hcV_take] at hc_sum
            have hcB2 : countPred Q (B₂.take a) = a := by
              rw [countPred_take_of_true Q hQ₂, List.length_take, hB₂, Nat.min_self]
            have hcdiff := countPred_diff_le_lev Q (B₂.take a) (V.drop js)
            rw [hcB2] at hcdiff
            omega
          · omega
      · -- Subcase 3: `js < k`
        have hV_js : V.take js = y.take js := by
          rw [hV_take, List.take_append_of_le_length (by rw [List.length_append, hy, hB₁]; omega),
              List.take_append_of_le_length (by rw [hy]; omega)]
        rw [hV_js] at hsp
        have hpref_len : k + t + 1 ≤ js + lev (x ++ B₁) (y.take js) := by
          have hl := (lev_len_diff_le (x ++ B₁) (y.take js)).1
          rw [List.length_append, hx, hB₁, List.length_take, hy,
              Nat.min_eq_left (by omega)] at hl
          omega
        by_cases hj_kt : k + t + 1 ≤ j
        · -- Sub-branch 3a: `k + t + 1 ≤ j` (`countPred P` conservation)
          have hV_eq : V = (y ++ B₁) ++ B₂.take (j - (k + t + 1)) := by
            rw [← hV_def, List.take_append]
            have hlen_yb1 : (y ++ B₁).length = k + t + 1 := by rw [List.length_append, hy, hB₁]; omega
            rw [hlen_yb1, List.take_of_length_le (by omega)]
          have hcV : countPred P V = countPred P y + (t + 1) := by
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
        · -- Sub-branch 3b: `j < k + t + 1` (`a = t`, `countPred (!P ·)` conservation)
          rcases hmode with hat | ⟨hkj, _⟩
          · subst hat
            let Q : α → Bool := fun c => !P c
            have hQ₁ : ∀ c ∈ B₁, Q c = false := by intro c hc; dsimp [Q]; rw [hP₁ c hc]; rfl
            have hQ₂ : ∀ c ∈ B₂, Q c = true := by intro c hc; dsimp [Q]; rw [hP₂ c hc]; rfl
            have hV_eq : V = y ++ B₁.take (j - k) := by
              rw [← hV_def,
                  List.take_append_of_le_length (by rw [List.length_append, hy, hB₁]; omega),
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
            have hcB2 : countPred Q (B₂.take a) = a := by
              rw [countPred_take_of_true Q hQ₂, List.length_take, hB₂, Nat.min_self]
            have hcdiff := countPred_diff_le_lev Q (B₂.take a) (V.drop js)
            rw [hcB2] at hcdiff
            omega
          · omega

/-- **Universal `(t + 1, t)` Disjoint-Alphabet Constant-Suffix Lifting (`thm_disjoint_alphabet_suffix_lift_rev`):**
    For ANY predicate `P : α → Bool` separating `B₁` (`|B₁| = t + 1`, `P = true`) and
    `B₂` (`|B₂| = t`, `P = false`), appending `s'_t = B₁ ++ B₂` of length `2t + 1` lifts
    ANY equal-length pair `x, y` with `lev x y ≥ 2t + 1` to `dbox t ((x ++ B₁) ++ B₂)
    ((y ++ B₁) ++ B₂) ≥ 2t + 1` and disjoint `ReadBall`s! -/
theorem thm_disjoint_alphabet_suffix_lift_rev {α : Type} [DecidableEq α]
    (P : α → Bool) (k t : Nat) (x y B₁ B₂ : List α)
    (hx : x.length = k) (hy : y.length = k)
    (hB₁ : B₁.length = t + 1) (hB₂ : B₂.length = t)
    (hP₁ : ∀ c ∈ B₁, P c = true) (hP₂ : ∀ c ∈ B₂, P c = false)
    (hdist : lev x y ≥ 2 * t + 1) :
    let u := (x ++ B₁) ++ B₂
    let v := (y ++ B₁) ++ B₂
    let n := k + 2 * t + 1
    dbox t u v ≥ 2 * t + 1 ∧
    (∀ p, ReadBall n t lev u p → ReadBall n t lev v p → False) := by
  intro u v n
  have hu : u.length = n := by
    dsimp [u, n]; rw [List.length_append, List.length_append, hx, hB₁, hB₂]; omega
  have hv : v.length = n := by
    dsimp [v, n]; rw [List.length_append, List.length_append, hy, hB₁, hB₂]; omega
  have hdist_yx : lev y x ≥ 2 * t + 1 := by rw [lev_symm]; exact hdist
  have hB2_full : B₂.take t = B₂ := by rw [← hB₂, List.take_of_length_le (Nat.le_refl _)]
  have hdbox : dbox t u v ≥ 2 * t + 1 := by
    by_cases hge : dbox t u v ≥ 2 * t + 1
    · exact hge
    · exfalso
      rcases (dbox_le_iff n t (2 * t) u v hu hv).mp (by omega) with
        hsl | ⟨i, j, hi1, hi2, hj1, hj2, hlev⟩
      · rcases (seqlev_le_iff u v (2 * t)).mp hsl with ⟨j, hj, hlev⟩ | ⟨i, hi, hlev⟩
        · rw [hv] at hj
          have hcore := lev_disjoint_suffix_prefix_ge_rev P k t x y B₁ B₂ hx hy hB₁ hB₂
            hP₁ hP₂ hdist t j (Nat.le_refl _) hj (Or.inl rfl)
          rw [hB2_full] at hcore; dsimp [u, v] at hlev; omega
        · rw [hu] at hi; rw [lev_symm] at hlev
          have hcore := lev_disjoint_suffix_prefix_ge_rev P k t y x B₁ B₂ hy hx hB₁ hB₂
            hP₁ hP₂ hdist_yx t i (Nat.le_refl _) hi (Or.inl rfl)
          rw [hB2_full] at hcore; dsimp [u, v] at hlev; omega
      · by_cases hji : j ≤ i
        · have hu_i : u.take i = (x ++ B₁) ++ B₂.take (i - (k + t + 1)) := by
            dsimp [u]; rw [List.take_append]
            have hlen_xb1 : (x ++ B₁).length = k + t + 1 := by rw [List.length_append, hx, hB₁]; omega
            rw [hlen_xb1, List.take_of_length_le (by omega)]
          have hcore := lev_disjoint_suffix_prefix_ge_rev P k t x y B₁ B₂ hx hy hB₁ hB₂
            hP₁ hP₂ hdist (i - (k + t + 1)) j (by omega) (by omega)
            (Or.inr ⟨by omega, by omega⟩)
          rw [hu_i] at hlev; dsimp [v] at hlev; omega
        · rw [lev_symm] at hlev
          have hv_j : v.take j = (y ++ B₁) ++ B₂.take (j - (k + t + 1)) := by
            dsimp [v]; rw [List.take_append]
            have hlen_yb1 : (y ++ B₁).length = k + t + 1 := by rw [List.length_append, hy, hB₁]; omega
            rw [hlen_yb1, List.take_of_length_le (by omega)]
          have hcore := lev_disjoint_suffix_prefix_ge_rev P k t y x B₁ B₂ hy hx hB₁ hB₂
            hP₁ hP₂ hdist_yx (j - (k + t + 1)) i (by omega) (by omega)
            (Or.inr ⟨by omega, by omega⟩)
          rw [hv_j] at hlev; dsimp [u] at hlev; omega
  exact ⟨hdbox, dbox_sufficient_aux n t u v hu hv hdbox⟩

/-- **Corollary (`cor_unconstrained_suffix_lift_1t1_0t` — `a^{t+1} ++ b^t` Lifting for All `t`):** -/
theorem cor_unconstrained_suffix_lift_1t1_0t {α : Type} [DecidableEq α]
    (a b : α) (hab : a ≠ b) (k t : Nat) (x y : List α)
    (hx : x.length = k) (hy : y.length = k)
    (hdist : lev x y ≥ 2 * t + 1) :
    let B₁ := List.replicate (t + 1) a
    let B₂ := List.replicate t b
    dbox t ((x ++ B₁) ++ B₂) ((y ++ B₁) ++ B₂) ≥ 2 * t + 1 ∧
    (∀ p, ReadBall (k + 2 * t + 1) t lev ((x ++ B₁) ++ B₂) p →
          ReadBall (k + 2 * t + 1) t lev ((y ++ B₁) ++ B₂) p → False) := by
  refine thm_disjoint_alphabet_suffix_lift_rev (fun c => decide (c = a)) k t x y
    (List.replicate (t + 1) a) (List.replicate t b) hx hy
    List.length_replicate List.length_replicate ?_ ?_ hdist
  · intro c hc; simp [List.eq_of_mem_replicate hc]
  · intro c hc
    have hcb := List.eq_of_mem_replicate hc
    subst hcb
    simp [hab.symm]

/-- **Universal `aab` (`g₁ = g₂ ≠ g₃`) `t = 1` Constant-Guard Lifting (`thm_guard_aab_lift`):**
    For ANY distinct symbols `a ≠ b`, ANY payload length `k`, and ANY `x, y : List α` of
    length `k` with `lev x y ≥ 3`, `dbox 1 (x ++ [a, a, b]) (y ++ [a, a, b]) ≥ 3` and
    `ReadBall (k + 3) 1 lev (x ++ [a, a, b])` and `ReadBall (k + 3) 1 lev (y ++ [a, a, b])`
    are disjoint! -/
theorem thm_guard_aab_lift {α : Type} [DecidableEq α]
    (a b : α) (hab : a ≠ b) (k : Nat) (x y : List α)
    (hx : x.length = k) (hy : y.length = k) (hdist : lev x y ≥ 3) :
    dbox 1 (x ++ [a, a, b]) (y ++ [a, a, b]) ≥ 3 ∧
    (∀ p, ReadBall (k + 3) 1 lev (x ++ [a, a, b]) p →
          ReadBall (k + 3) 1 lev (y ++ [a, a, b]) p → False) := by
  have h := cor_unconstrained_suffix_lift_1t1_0t a b hab k 1 x y hx hy hdist
  simpa [List.replicate_succ, List.replicate_zero, List.append_assoc] using h

/-- Companion `(t, t + 1)` prefix-alignment inequality (as in `LiftingAndSafeDel.lean`) so that
    `GuardsAndBarriers.lean` self-containedly establishes the full `g₁ ≠ g₃` classification. -/
private theorem lev_disjoint_suffix_prefix_ge_std {α : Type} [DecidableEq α]
    (P : α → Bool) (k t : Nat) (x y B₁ B₂ : List α)
    (hx : x.length = k) (hy : y.length = k)
    (hB₁ : B₁.length = t) (hB₂ : B₂.length = t + 1)
    (hP₁ : ∀ c ∈ B₁, P c = true) (hP₂ : ∀ c ∈ B₂, P c = false)
    (hdist : lev x y ≥ 2 * t + 1)
    (a j : Nat) (ha : a ≤ t + 1) (hj : j ≤ k + 2 * t + 1)
    (hmode : a = t + 1 ∨ (k + t ≤ j ∧ j ≤ k + t + a)) :
    lev ((x ++ B₁) ++ B₂.take a) (((y ++ B₁) ++ B₂).take j) ≥ 2 * t + 1 := by
  generalize hV_def : ((y ++ B₁) ++ B₂).take j = V
  have hV_len : V.length = j := by
    rw [← hV_def, List.length_take, List.length_append, List.length_append, hy, hB₁, hB₂]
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
        rw [← hV_def, List.append_nil, List.take_append_of_le_length (by omega),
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
      rw [← hV_def, List.take_take, Nat.min_eq_left hjs_V]
    have hV_split : V.take js ++ V.drop js = V := List.take_append_drop js V
    by_cases hjs_kt : k + t ≤ js
    · have hV_js : V.take js = (y ++ B₁) ++ B₂.take (js - (k + t)) := by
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
      rcases hmode with rfl | ⟨_, hja⟩ <;> omega
    · by_cases hjs_k : k ≤ js
      · have hV_js : V.take js = y ++ B₁.take (js - k) := by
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
        · have hV_eq : V = (y ++ B₁) ++ B₂.take (j - (k + t)) := by
            rw [← hV_def, List.take_append]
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
        · rcases hmode with rfl | ⟨hkj, _⟩
          · let Q : α → Bool := fun c => !P c
            have hQ₁ : ∀ c ∈ B₁, Q c = false := by intro c hc; dsimp [Q]; rw [hP₁ c hc]; rfl
            have hQ₂ : ∀ c ∈ B₂, Q c = true := by intro c hc; dsimp [Q]; rw [hP₂ c hc]; rfl
            have hV_eq : V = y ++ B₁.take (j - k) := by
              rw [← hV_def,
                  List.take_append_of_le_length (by rw [List.length_append, hy, hB₁]; omega),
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
      · have hV_js : V.take js = y.take js := by
          rw [hV_take, List.take_append_of_le_length (by rw [List.length_append, hy, hB₁]; omega),
              List.take_append_of_le_length (by rw [hy]; omega)]
        rw [hV_js] at hsp
        have hpref_len := (lev_len_diff_le (x ++ B₁) (y.take js)).1
        rw [List.length_append, hx, hB₁, List.length_take, hy,
            Nat.min_eq_left (by omega)] at hpref_len
        by_cases hj_kt : k + t ≤ j
        · have hV_eq : V = (y ++ B₁) ++ B₂.take (j - (k + t)) := by
            rw [← hV_def, List.take_append]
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
        · rcases hmode with rfl | ⟨hkj, _⟩
          · let Q : α → Bool := fun c => !P c
            have hQ₁ : ∀ c ∈ B₁, Q c = false := by intro c hc; dsimp [Q]; rw [hP₁ c hc]; rfl
            have hQ₂ : ∀ c ∈ B₂, Q c = true := by intro c hc; dsimp [Q]; rw [hP₂ c hc]; rfl
            have hV_eq : V = y ++ B₁.take (j - k) := by
              rw [← hV_def,
                  List.take_append_of_le_length (by rw [List.length_append, hy, hB₁]; omega),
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

/-- Companion `[g₁, g₂, g₃]` (`g₁ ≠ g₂ ∧ g₁ ≠ g₃`) `t = 1` constant-guard lifting (`abb` & `abc`). -/
theorem thm_guard_abb_abc_lift {α : Type} [DecidableEq α]
    (g₁ g₂ g₃ : α) (hg₁₂ : g₁ ≠ g₂) (hg₁₃ : g₁ ≠ g₃) (k : Nat) (x y : List α)
    (hx : x.length = k) (hy : y.length = k) (hdist : lev x y ≥ 3) :
    dbox 1 (x ++ [g₁, g₂, g₃]) (y ++ [g₁, g₂, g₃]) ≥ 3 ∧
    (∀ p, ReadBall (k + 3) 1 lev (x ++ [g₁, g₂, g₃]) p →
          ReadBall (k + 3) 1 lev (y ++ [g₁, g₂, g₃]) p → False) := by
  let B₁ := [g₁]
  let B₂ := [g₂, g₃]
  let P : α → Bool := fun c => decide (c = g₁)
  have hP₁ : ∀ c ∈ B₁, P c = true := by intro c hc; simp [B₁] at hc; simp [P, hc]
  have hP₂ : ∀ c ∈ B₂, P c = false := by
    intro c hc
    rcases List.mem_cons.mp hc with rfl | hc'
    · simp [P, hg₁₂.symm]
    · have hcg₃ : c = g₃ := by simpa using hc'
      subst hcg₃; simp [P, hg₁₃.symm]
  let u := (x ++ B₁) ++ B₂
  let v := (y ++ B₁) ++ B₂
  have hu : u.length = k + 3 := by dsimp [u, B₁, B₂]; simp [hx]
  have hv : v.length = k + 3 := by dsimp [v, B₁, B₂]; simp [hy]
  have hdist_yx : lev y x ≥ 3 := by rw [lev_symm]; exact hdist
  have hdbox : dbox 1 u v ≥ 3 := by
    by_cases hge : dbox 1 u v ≥ 3
    · exact hge
    · exfalso
      rcases (dbox_le_iff (k + 3) 1 2 u v hu hv).mp (by omega) with
        hsl | ⟨i, j, hi1, hi2, hj1, hj2, hlev⟩
      · rcases (seqlev_le_iff u v 2).mp hsl with ⟨j, hj, hlev⟩ | ⟨i, hi, hlev⟩
        · rw [hv] at hj
          have hcore := lev_disjoint_suffix_prefix_ge_std P k 1 x y B₁ B₂ hx hy rfl rfl
            hP₁ hP₂ hdist 2 j (Nat.le_refl _) hj (Or.inl rfl)
          dsimp [u, v, B₁, B₂] at hcore hlev; omega
        · rw [hu] at hi; rw [lev_symm] at hlev
          have hcore := lev_disjoint_suffix_prefix_ge_std P k 1 y x B₁ B₂ hy hx rfl rfl
            hP₁ hP₂ hdist_yx 2 i (Nat.le_refl _) hi (Or.inl rfl)
          dsimp [u, v, B₁, B₂] at hcore hlev; omega
      · by_cases hji : j ≤ i
        · have hu_i : u.take i = (x ++ B₁) ++ B₂.take (i - (k + 1)) := by
            dsimp [u]; rw [List.take_append]
            have hlen_xb1 : (x ++ B₁).length = k + 1 := by dsimp [B₁]; simp [hx]
            rw [hlen_xb1, List.take_of_length_le (by omega)]
          have hcore := lev_disjoint_suffix_prefix_ge_std P k 1 x y B₁ B₂ hx hy rfl rfl
            hP₁ hP₂ hdist (i - (k + 1)) j (by omega) (by omega)
            (Or.inr ⟨by omega, by omega⟩)
          rw [hu_i] at hlev; dsimp [v] at hlev; omega
        · rw [lev_symm] at hlev
          have hv_j : v.take j = (y ++ B₁) ++ B₂.take (j - (k + 1)) := by
            dsimp [v]; rw [List.take_append]
            have hlen_yb1 : (y ++ B₁).length = k + 1 := by dsimp [B₁]; simp [hy]
            rw [hlen_yb1, List.take_of_length_le (by omega)]
          have hcore := lev_disjoint_suffix_prefix_ge_std P k 1 y x B₁ B₂ hy hx rfl rfl
            hP₁ hP₂ hdist_yx (j - (k + 1)) i (by omega) (by omega)
            (Or.inr ⟨by omega, by omega⟩)
          rw [hv_j] at hlev; dsimp [u] at hlev; omega
  have hres : dbox 1 u v ≥ 3 ∧
      (∀ p, ReadBall (k + 3) 1 lev u p → ReadBall (k + 3) 1 lev v p → False) :=
    ⟨hdbox, dbox_sufficient_aux (k + 3) 1 u v hu hv hdbox⟩
  simpa [u, v, B₁, B₂, List.append_assoc] using hres

/-- **Universal `[g₁, g₂, g₃]` (`g₁ ≠ g₃`) `t = 1` Constant-Guard Lifting (`thm_len3_guard_lift_of_ne`):**
    Combining `aab` (`g₁ = g₂ ≠ g₃`) and `abb`/`abc` (`g₁ ≠ g₂, g₁ ≠ g₃`), EVERY length-3
    guard with `g₁ ≠ g₃` lifts `lev x y ≥ 3` to `dbox 1 ≥ 3` and disjoint `ReadBall`s! -/
theorem thm_len3_guard_lift_of_ne {α : Type} [DecidableEq α]
    (g₁ g₂ g₃ : α) (hne13 : g₁ ≠ g₃) (k : Nat) (x y : List α)
    (hx : x.length = k) (hy : y.length = k) (hdist : lev x y ≥ 3) :
    dbox 1 (x ++ [g₁, g₂, g₃]) (y ++ [g₁, g₂, g₃]) ≥ 3 ∧
    (∀ p, ReadBall (k + 3) 1 lev (x ++ [g₁, g₂, g₃]) p →
          ReadBall (k + 3) 1 lev (y ++ [g₁, g₂, g₃]) p → False) := by
  by_cases hg12 : g₁ = g₂
  · subst hg12
    exact thm_guard_aab_lift g₁ g₃ hne13 k x y hx hy hdist
  · exact thm_guard_abb_abc_lift g₁ g₂ g₃ hg12 hne13 k x y hx hy hdist

/-- **Complete 4-Way Length-3 Constant-Guard Classification (`thm_len3_constant_guard_iff` — `§3.4`):**
    Over ANY alphabet `α` containing two distinct symbols `a₀ ≠ b₀`, and for ANY payload
    length `m ≥ 3` and ANY triple `g₁, g₂, g₃ : α`, the following are equivalent:
    1. `g₁ ≠ g₃` (`q²(q - 1)` guards, i.e., `48 / 64` in DNA),
    2. Universal DP-box lifting: `∀ k x y, |x| = |y| = k → lev x y ≥ 3 → dbox 1 (x ++ g) (y ++ g) ≥ 3`,
    3. Universal `ReadBall` lifting across all `k`,
    4. `ReadBall` safety at the single payload length `m`! -/
theorem thm_len3_constant_guard_iff {α : Type} [DecidableEq α]
    {a₀ b₀ : α} (hne : a₀ ≠ b₀) (g₁ g₂ g₃ : α) {m : Nat} (hm : 3 ≤ m) :
    let g := [g₁, g₂, g₃]
    (g₁ ≠ g₃ ↔
      ∀ k (x y : List α), x.length = k → y.length = k → lev x y ≥ 3 →
        dbox 1 (x ++ g) (y ++ g) ≥ 3) ∧
    (g₁ ≠ g₃ ↔
      ∀ k (x y : List α), x.length = k → y.length = k → lev x y ≥ 3 →
        ∀ p, ReadBall (k + 3) 1 lev (x ++ g) p → ReadBall (k + 3) 1 lev (y ++ g) p → False) ∧
    (g₁ ≠ g₃ ↔
      ∀ x y : List α, x.length = m → y.length = m → lev x y ≥ 3 →
        ∀ p, ReadBall (m + 3) 1 lev (x ++ g) p → ReadBall (m + 3) 1 lev (y ++ g) p → False) := by
  intro g
  have h14 : (∀ x y : List α, x.length = m → y.length = m → lev x y ≥ 3 →
      ∀ p, ReadBall (m + 3) 1 lev (x ++ g) p → ReadBall (m + 3) 1 lev (y ++ g) p → False) →
      g₁ ≠ g₃ := by
    intro hsafe heq
    subst heq
    rcases thm_all_palindromic_len3_guards_impossible hne g₁ g₂ hm with
      ⟨x, y, p, hx, hy, hlev, hbu, hbv⟩
    exact hsafe x y hx hy (by omega) p hbu hbv
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨?_, h14⟩⟩
  · intro h13 k x y hx hy hdist
    exact (thm_len3_guard_lift_of_ne g₁ g₂ g₃ h13 k x y hx hy hdist).1
  · intro hdbox
    apply h14
    intro x y hx hy hdist
    have hd := hdbox m x y hx hy hdist
    exact dbox_sufficient_aux (m + 3) 1 (x ++ g) (y ++ g)
      (by dsimp [g]; simp [hx]) (by dsimp [g]; simp [hy]) hd
  · intro h13 k x y hx hy hdist
    exact (thm_len3_guard_lift_of_ne g₁ g₂ g₃ h13 k x y hx hy hdist).2
  · intro hall
    exact h14 (hall m)
  · intro h13 x y hx hy hdist
    exact (thm_len3_guard_lift_of_ne g₁ g₂ g₃ h13 m x y hx hy hdist).2

/-- **Same-Last-Symbol Case of Adaptive 2-Symbol Lifting (`thm_adapt_same_last_lift` — Theorem 16(1)):**
    Whenever `x = x' ++ [a]` and `y = y' ++ [a]` end with the same symbol `a` (`|x'| = |y'| = k'`),
    `lev x y ≥ 3` implies `dbox 1 (x ++ [b, b]) (y ++ [b, b]) ≥ 3` and disjoint `ReadBall`s
    for any `b ≠ a`. -/
theorem thm_adapt_same_last_lift {α : Type} [DecidableEq α]
    {a b : α} (hab : a ≠ b) (k' : Nat) (x' y' : List α)
    (hx' : x'.length = k') (hy' : y'.length = k')
    (hdist : lev (x' ++ [a]) (y' ++ [a]) ≥ 3) :
    dbox 1 ((x' ++ [a]) ++ [b, b]) ((y' ++ [a]) ++ [b, b]) ≥ 3 ∧
    (∀ p, ReadBall (k' + 3) 1 lev ((x' ++ [a]) ++ [b, b]) p →
          ReadBall (k' + 3) 1 lev ((y' ++ [a]) ++ [b, b]) p → False) := by
  rw [lev_append_right_cancel] at hdist
  have h := thm_guard_abb_abc_lift a b b hab hab k' x' y' hx' hy' hdist
  simpa [List.append_assoc] using h

/-- All 64 DNA length-3 guards enumerated over `Fin 4`. -/
def allDNALen3Guards : List (List (Fin 4)) :=
  (finEnum 4).flatMap (fun g₁ =>
    (finEnum 4).flatMap (fun g₂ =>
      (finEnum 4).map (fun g₃ => [g₁, g₂, g₃])))

/-- **Kernel `decide` Check (`thm_dna_48_of_64_len3_guards` — `slcodes.tex` §3.4):**
    Among all 64 DNA length-3 constant guards, exactly `48` satisfy `g₁ ≠ g₃` (hence are
    universally window-safe by `thm_len3_constant_guard_iff`), and `24` additionally satisfy
    `maxrun g ≤ 1` (`h = 1` homopolymer-free). -/
theorem thm_dna_48_of_64_len3_guards :
    allDNALen3Guards.length = 64 ∧
    (allDNALen3Guards.filter (fun g =>
      match g with
      | [g₁, _, g₃] => decide (g₁ ≠ g₃)
      | _ => false)).length = 48 ∧
    (allDNALen3Guards.filter (fun g =>
      match g with
      | [g₁, _, g₃] => decide (g₁ ≠ g₃ ∧ maxrun g ≤ 1)
      | _ => false)).length = 24 := by
  decide

end SlCodes
