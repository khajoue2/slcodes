# Lean 4 Formalization Report — `lean_proofs/GuardsAndBarriers.lean`

**Date:** 2026-12-03
**Toolchain:** `leanprover/lean4:v4.36.0` (Standalone Lean 4 Core — `Init`/`Std` only, zero Mathlib, zero sibling imports)
**Module Path:** `/home/farzaneh/projects/slcodes/lean_proofs/GuardsAndBarriers.lean`

---

## 1. Module Summary & Verification Metrics

| Metric | Value |
|---|---|
| Total lines | `2,774` |
| Total declarations (`def` / `inductive` / `theorem`) | `202` |
| `theorem` / `lemma` declarations | `140` |
| `sorry` / `admit` / custom `axiom` count | `0` |
| `native_decide` count | `0` (all finite checks use kernel `decide` via `O(m·n)` `levFast`/`dboxFast`) |
| Axioms used across all theorems | Subset of `{propext, Classical.choice, Quot.sound}` only |
| Type-check command | `/home/farzaneh/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean /home/farzaneh/projects/slcodes/lean_proofs/GuardsAndBarriers.lean` |
| Type-check wall-clock time | **`~17s`** (exit code `0`, zero stdout/stderr output, zero warnings) |

---

## 2. Formalized Manuscript Pillars & Key Theorems

### Pillar 1 — $q$-ary Single-Deletion Cliques, Lemma A, & Sum-Class Partition Barrier (`Remark 3` / `rem:qary-gap`)

1. **Positional & Relational Single-Indel Calculus (`insAt`, `delAt`, `Del1`) & Finite Pigeonhole:**
   - `delAt_insAt_cancel`: `i ≤ y.length → delAt (insAt y i c) i = y`.
   - `del1_iff_exists_delAt`: `Del1 x y ↔ ∃ i, i < x.length ∧ delAt x i = y`.
   - `del1_insAt`: `i ≤ y.length → Del1 (insAt y i c) y`.
   - `insAt_inj_of_not_mem`: `c ∉ y → i ≤ y.length → j ≤ y.length → insAt y i c = insAt y j c → i = j`.
   - `fin_pigeonhole`: constructive proof in pure `Init` that `Function.Injective (g : Fin n → Fin K) → n ≤ K`.

2. **Lemma A — Exact Insertion-Star Clique `I_1(y)` & Chromatic / Syndrome Lower Bound:**
   - `lem_A_insertion_star`: for all `q ≥ 1`, `n ≥ 1`, and `y ∈ Σ_q^{n-1}`, `ins1Unique (finEnum q) y` is duplicate-free (`NoDup`), has exact cardinality `(q - 1) * n + 1`, characterizes `{x : Del1 x y}`, and forms a clique in `G_q(n)` (`Del1Confusable`).
   - `thm_lemma_A_syndrome_barrier`: every single-deletion coloring / syndrome `f : List (Fin q) → Fin K` on `Σ_q^n` satisfies `(q - 1) * n + 1 ≤ K`.
   - `thm_g3_2_six_clique` (kernel `decide`): the 6 non-constant words `[[0,1],[1,0],[0,2],[2,0],[1,2],[2,1]]` over `Fin 3` form a `K_6` in `G_3(2)`, verifying `ω(G_3(2)) ≥ 6 > 5 = (3 - 1) * 2 + 1`.

3. **Lemma B — Sum-Class Clique Theorem & Global `q * n` Sum-Class Partition Barrier (`Remark 3(i)`):**
   - `thm_sum_class_clique`: for all `q ≥ 3`, `n ≥ 2`, and every target residue `a : Fin q`, constructs the explicit length-`(n - 1)` witness `sumCliqueBase hq n a` (`1 :: 0^{n-2}` when `a.val = 0`, `0^{n-1}` when `a.val ≠ 0`) and forced symbol `sumCliqueSym hq a` (`q - 1` when `a = 0`, `a` when `a ≠ 0`), proving that `sumCliqueWord hq n a : Fin n → List (Fin q)` produces `n` pairwise distinct words in `InSumClass _ n a` that all satisfy `Del1 (sumCliqueWord hq n a i) (sumCliqueBase hq n a)`.
   - `thm_sum_class_coloring_ge_n` & `thm_sum_class_cover_ge_n`: every coloring or finite cover of sum-class `A_a` by single-deletion codes requires `≥ n` classes.
   - `thm_sum_refining_syndrome_ge_qn` & `thm_sum_refining_cover_ge_qn`: every single-deletion syndrome `f : List (Fin q) → Fin K` (or finite code cover) on `Σ_q^n` (`q ≥ 3, n ≥ 2`) refining `(∑ x_i) mod q` (including Tenengolts and Nguyen–Cai–Siegel Differential VT codes) requires **`q * n ≤ K`** classes.
   - `thm_lemma_b_q2_boundary_sharp` (kernel `decide`): sharpness of `q ≥ 3` at `q = 2, n = 2`, where `A_0 = {[0,0], [1,1]}` is already a single single-deletion code (`1 < n = 2`, giving a 3-class `sumMod`-refining partition `< 4 = q * n`).

---

### Pillar 2 — Adaptive 2-Bit & DNA Suffix Homopolymer Preservation, Bit-Channel Lifting, & Witnesses (`Theorem 16` / `thm:adapt-vt`)

1. **Exact Boundary Run-Separation & Zero-Boundary-Loss Homopolymer Preservation (`Theorem 16(2)` & `(4)`):**
   - `headRun_append_of_ne_getLast` & `maxrun_append_of_ne_getLast`: for any non-empty `x` and `c ≠ x.getLast hx`, `maxrun (x ++ c :: ys) = max (maxrun x) (maxrun (c :: ys))`.
   - `thm_adapt_suffix_maxrun_iff`: for all `h ≥ 2`, non-empty `x`, and `c ≠ x.getLast hx`, `maxrun (x ++ [c, c]) ≤ h ↔ maxrun x ≤ h`.
   - `thm_adaptSuffix_maxrun_iff`, `thm_adaptSuffixBool_maxrun_iff`, `thm_adaptSuffixFin_even_maxrun_iff`, & `cor_adaptSuffixDNA_maxrun_iff`: zero-loss `S_q(·, h)` preservation for `h ≥ 2` under binary `x ↦ x ++ [!x_k, !x_k]` and even-`q` `x ↦ x ++ [q - 1 - x_k, q - 1 - x_k]` (including DNA `q = 4`, `c ↦ 3 - c`).

2. **Functorial `ReadBall` Projection & DNA `q = 4` Bit-Channel Lifting (`Theorem 16(4)`):**
   - `lev_map_le` & `readBall_map`: any symbol map `f : α → β` is 1-Lipschitz under `lev` and maps `ReadBall n t lev w p` to `ReadBall n t lev (w.map f) (p.map f)`.
   - `adaptSuffixFin_map_dnaHi`, `adaptSuffixFin_map_dnaLo`, & `thm_dna_adapt_bitchannel_safe`: bit projections `(dnaHi, dnaLo)` commute with `adaptSuffixFin`/`adaptSuffixBool` and lift any pair of `ReadBall`-disjoint binary codes to a zero-error `ReadBall`-disjoint DNA code over `Fin 4`.
   - `thm_adapt_same_last_lift`: universal proof of the same-last-symbol branch of `Theorem 16(1)` (`lev (x' ++ [a]) (y' ++ [a]) ≥ 3 → dbox 1 ((x' ++ [a]) ++ [b, b]) ((y' ++ [a]) ++ [b, b]) ≥ 3` and disjoint `ReadBall`s for `a ≠ b`).

3. **`O(m·n)` Suffix-Row DP Accelerator (`levFast`, `dboxFast`) & Concrete Kernel-`decide` Witnesses:**
   - `levFast_eq_lev` & `dboxFast_eq_dbox`: proves equivalence of memoized `O(m·n)` DP with structural `lev` and `dbox`, enabling instant kernel `decide` without `native_decide`.
   - `thm_adapt_vt_n5_all_cosets_safe` & `thm_adapt_vt_n6_all_cosets_safe`: verifies `dbox 1 ≥ 3` and `ReadBall` disjointness across all 6 cosets at `n = 5` and all 8 cosets at `n = 6`.
   - `thm_adapt_vt_n7_coset0_size4`: verifies the size-4 `n = 7` code `C^{\mathrm{adapt}}_{7, 0}` (`4 > 2 = A_CF(2, 7, 1)`).
   - `thm_adapt_vt_n9_h2_opt_size6`: verifies the exact certified global optimum of size `6` in `S_2(9, 2)` (`maxrun ≤ 2`, `vtSum % 14 = 0`, `dbox 1 ≥ 3`, pairwise disjoint `ReadBall 9 1 lev` across all infinite contexts).
   - `thm_dna_adapt_vt_n5_coset33_safe`: verifies the size-4 homopolymer-2-safe DNA code `C^{\mathrm{DNA}}_{5, 3, 3} ⊆ S_4(5, 2)`.
   - `thm_adapt_vt_sharpness_mod_2k_sub_1`, `thm_adapt_vt_sharpness_const_2bit`, & `thm_adapt_vt_sharpness_adapt_1bit`: machine-checks all three sharpness obstructions of `Theorem 16(3)` (`mod 2k - 1 = 7`, all four constant 2-bit suffixes under identical integer `vtSum = 5` and weight `2`, and the adaptive 1-bit suffix under identical `vtSum = 3`).

---

### Pillar 3 — Constant-Guard Impossibility, Universal `(t+1, t)` & `aab` Lifting, & Complete Length-3 Dichotomy (`§3.4`)

1. **Universal Constant-Guard Impossibility (`q ≥ 2`, all payload lengths `m ≥ 3`):**
   - `readBall_append_left` & `lev_aab_bba`: left-padding `[a, a, b]` vs. `[b, b, a]` (`lev = 3`) by `a^{m-3}` lifts `m = 3` collisions to all `m ≥ 3`.
   - `thm_guard_len1_impossible`: every length-1 constant guard `[a]` fails for all `m ≥ 3`.
   - `thm_guard_len2_aa_impossible`, `thm_guard_len2_ab_impossible`, & `thm_all_len2_guards_impossible`: every length-2 constant guard `[g₁, g₂]` (`0 / q²`, e.g., `0 / 16` in DNA) fails for all `m ≥ 3`.
   - `thm_guard_len3_aaa_impossible`, `thm_guard_len3_aba_impossible`, & `thm_all_palindromic_len3_guards_impossible`: every palindromic length-3 constant guard `[g₁, g₂, g₁]` (`g₁ = g₃`) fails for all `m ≥ 3`.

2. **Universal `(t + 1, t)` Disjoint-Alphabet Lifting & `aab` (`1^2 0^1`) Guard Lifting:**
   - `lev_disjoint_suffix_prefix_ge_rev` & `thm_disjoint_alphabet_suffix_lift_rev`: for ANY predicate `P : α → Bool` separating `B₁` (`|B₁| = t + 1`, `P = true`) and `B₂` (`|B₂| = t`, `P = false`), `lev x y ≥ 2 * t + 1` implies `dbox t ((x ++ B₁) ++ B₂) ((y ++ B₁) ++ B₂) ≥ 2 * t + 1` and disjoint `ReadBall (k + 2 * t + 1) t lev`s for all `t` and `k`.
   - `cor_unconstrained_suffix_lift_1t1_0t`: universal `a^{t+1} ++ b^t` constant-suffix lifting for all `t` and `a ≠ b`.
   - `thm_guard_aab_lift`: at `t = 1`, `lev x y ≥ 3 → dbox 1 (x ++ [a, a, b]) (y ++ [a, a, b]) ≥ 3` and disjoint `ReadBall (k + 3) 1 lev`s whenever `a ≠ b`.

3. **Complete 4-Way `t = 1` Length-3 Constant-Guard Classification (`48 / 64` in DNA):**
   - `thm_guard_abb_abc_lift` & `thm_len3_guard_lift_of_ne`: combines `aab` (`g₁ = g₂ ≠ g₃`) with `abb`/`abc` (`g₁ ≠ g₂, g₁ ≠ g₃`) to prove `dbox 1 ≥ 3` and `ReadBall` disjointness for ALL `q²(q - 1)` guards satisfying `g₁ ≠ g₃`.
   - `thm_len3_constant_guard_iff`: proves over any alphabet with `a₀ ≠ b₀` and any `m ≥ 3` that `g = [g₁, g₂, g₃]` satisfies `g₁ ≠ g₃` **iff** it lifts `lev ≥ 3` to `dbox 1 ≥ 3` for all `k` **iff** it is `ReadBall`-safe for all `k` **iff** it is `ReadBall`-safe at the single length `m`.
   - `thm_dna_48_of_64_len3_guards` (kernel `decide`): confirms `48 / 64` valid DNA length-3 constant guards and `24 / 64` `h = 1` homopolymer-free guards.

---

## 3. Axiom Audit (`#print axioms` Verification)

Verified prior to removing `#print axioms` commands for silent compilation:

| Theorem | Axioms Used |
|---|---|
| `lem_A_insertion_star` | `[propext, Quot.sound]` |
| `thm_lemma_A_syndrome_barrier` | `[propext, Quot.sound]` |
| `thm_g3_2_six_clique` | `[propext, Quot.sound]` |
| `thm_sum_class_clique` | `[propext, Quot.sound]` |
| `thm_sum_class_coloring_ge_n` | `[propext, Quot.sound]` |
| `thm_sum_class_cover_ge_n` | `[propext, Classical.choice, Quot.sound]` |
| `thm_sum_refining_syndrome_ge_qn` | `[propext, Classical.choice, Quot.sound]` |
| `thm_sum_refining_cover_ge_qn` | `[propext, Classical.choice, Quot.sound]` |
| `thm_lemma_b_q2_boundary_sharp` | `[propext, Quot.sound]` |
| `thm_adapt_suffix_maxrun_iff` | `[propext, Classical.choice, Quot.sound]` |
| `thm_adaptSuffixBool_maxrun_iff` | `[propext, Classical.choice, Quot.sound]` |
| `thm_adaptSuffixFin_even_maxrun_iff` | `[propext, Classical.choice, Quot.sound]` |
| `cor_adaptSuffixDNA_maxrun_iff` | `[propext, Classical.choice, Quot.sound]` |
| `thm_dna_adapt_bitchannel_safe` | `[propext, Quot.sound]` |
| `thm_adapt_vt_n5_all_cosets_safe` | `[propext, Classical.choice, Quot.sound]` |
| `thm_adapt_vt_n6_all_cosets_safe` | `[propext, Classical.choice, Quot.sound]` |
| `thm_adapt_vt_n7_coset0_size4` | `[propext, Classical.choice, Quot.sound]` |
| `thm_adapt_vt_n9_h2_opt_size6` | `[propext, Classical.choice, Quot.sound]` |
| `thm_dna_adapt_vt_n5_coset33_safe` | `[propext, Classical.choice, Quot.sound]` |
| `thm_adapt_vt_sharpness_mod_2k_sub_1` | `[propext, Quot.sound]` |
| `thm_adapt_vt_sharpness_const_2bit` | `[propext, Quot.sound]` |
| `thm_adapt_vt_sharpness_adapt_1bit` | `[propext, Quot.sound]` |
| `thm_guard_len1_impossible` | `[propext, Classical.choice, Quot.sound]` |
| `thm_all_len2_guards_impossible` | `[propext, Classical.choice, Quot.sound]` |
| `thm_all_palindromic_len3_guards_impossible` | `[propext, Classical.choice, Quot.sound]` |
| `thm_disjoint_alphabet_suffix_lift_rev` | `[propext, Classical.choice, Quot.sound]` |
| `thm_guard_aab_lift` | `[propext, Classical.choice, Quot.sound]` |
| `thm_len3_constant_guard_iff` | `[propext, Classical.choice, Quot.sound]` |
| `thm_adapt_same_last_lift` | `[propext, Classical.choice, Quot.sound]` |
| `thm_dna_48_of_64_len3_guards` | `[propext]` |
