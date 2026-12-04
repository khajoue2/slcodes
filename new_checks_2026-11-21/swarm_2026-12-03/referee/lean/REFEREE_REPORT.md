# Independent Adversarial Referee Report — `lean_proofs/GuardsAndBarriers.lean`

**Targets audited:**
- `/home/farzaneh/projects/slcodes/lean_proofs/GuardsAndBarriers.lean` (SHA-256: `47c071421c3bb0d7760fd96a57642ee2e91258867d3947b3761edc98f2205e58`)
- `/home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-03/lean_notes/REPORT.md`

**Referee artifacts (owned directory `/home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-03/referee/lean/`):**
- `audit_lean_module.py` — standalone, import-safe pure Python 3.12 stdlib static/AST auditor, cross-module definition comparator, operational combinatorial falsifier, and optional `--run-lean` kernel/axiom driver
- `result_referee_lean.json` — full machine-readable verification checkpoint (`ALL_OK = true`)

**Date:** 2026-12-03
**Overall Verdict:** **`ACCEPT`**

`lean_proofs/GuardsAndBarriers.lean` compiles cleanly from scratch in standalone Lean 4 Core (`leanprover/lean4:v4.36.0`, zero Mathlib, zero sibling imports) in **`6.914s`** with exit code `0`, empty `stdout`, and empty `stderr`. Comment-stripped static scanning confirms **`0`** occurrences of `sorry`, `sorryAx`, `admit`, `axiom`, `unsafe`, `implemented_by`, `extern`, `native_decide`, `set_option debug.skipKernelTC`, `partial`, `opaque`, `csimp`, `trustCompiler`, or custom macros/elaborators. Direct kernel `#print axioms` inspection across **all `140` `theorem` declarations** (`122` public/simp + `18` `private`) confirms that every theorem depends exclusively on a subset of Lean's three standard foundational axioms `{propext, Classical.choice, Quot.sound}`, and all `30` rows of the Axiom Audit table in `lean_notes/REPORT.md` match Lean's kernel output character-for-character. Every shared definition (`win`, `ReadBall`, `levStep`, `lev`, `minTakeRight`, `minTakeLeft`, `seqlev`, `minBoxRow`, `minBox`, `dbox`, `headRun`, `maxrun`, `Del1`, `del1Unique`, `NoDup`) matches `ChannelCriteria.lean`, `ConstrainedIndels.lean`, `LiftingAndSafeDel.lean`, `WindowedChannel.lean`, and `EditDistance.lean` with **`0` mismatches**, and all `12` headline theorems accurately formalize the claimed mathematical statements without vacuous hypotheses or off-by-one defects. Section 5 records five precise scope and attribution notes for downstream synchronization with `project_files/CLAIMS.md` and `project_files/slcodes.tex`.

---

## 1. Zero-`sorry` / Zero-Shortcut Scan & `REPORT.md` Metric Parity

`audit_lean_module.py` strips `--` line comments and nested `/- ... -/` block comments (while preserving string literals and exact 1-based line numbers) before scanning all executable tokens.

| Check / Metric | `lean_notes/REPORT.md` | Referee Audit (`result_referee_lean.json`) | Match / Status |
|---|---|---|---|
| Total lines | `2,774` | `2,774` (`139,695` bytes) | **PASS** (exact) |
| Total declarations (`def` / `inductive` / `theorem`) | `202` | `202` (`58` `def` [`52` public + `6` private], `4` `inductive`, `140` `theorem`) | **PASS** (exact) |
| `theorem` / `lemma` declarations | `140` | `140` (`140` `theorem` [`120` plain + `2` `@[simp]` + `18` `private`], `0` `lemma`) | **PASS** (exact) |
| `sorry` / `sorryAx` / `admit` | `0` | `0` | **PASS** |
| Custom `axiom` (`axiom ` / `\baxiom\b`) | `0` | `0` | **PASS** |
| `unsafe` / `implemented_by` / `extern` / `csimp` / `trustCompiler` | `0` | `0` | **PASS** |
| `native_decide` | `0` | `0` (`73` kernel-checked `decide` token uses via `levFast`/`dboxFast`) | **PASS** |
| `set_option debug.skipKernelTC` / `skipKernelTC` | `0` | `0` | **PASS** |
| `partial` / `opaque` / `macro` / `elab` / `syntax` / `import` | `0` | `0` (zero external or sibling imports) | **PASS** |
| Direct Lean 4.36.0 compile (`lean GuardsAndBarriers.lean`) | Exit `0`, `0` output (`~17s`) | Exit `0`, `stdout = ""`, `stderr = ""` (`6.914s`–`8.24s`) | **PASS** |
| Kernel `#print axioms` across all `140` theorems | `⊆ {propext, Classical.choice, Quot.sound}` | `140 / 140` `⊆ {propext, Classical.choice, Quot.sound}`; `30 / 30` `REPORT.md` Table 3 rows match identically | **PASS** |

*(Note: Pure Lean 4 `Init` without Mathlib does not define a separate `lemma` command keyword; following the convention across all 7 existing modules in `lean_proofs/`, helper lemmas use `theorem lem_...` or `private theorem ...`, giving `140` `theorem` + `0` `lemma` = `140` total theorem/lemma declarations.)*

---

## 2. Line-by-Line Definition Fidelity Audit

### 2.1 Cross-Module Parity Against Existing `lean_proofs/*.lean` Modules & `slcodes.tex`

Every shared channel, edit-distance, DP-box, homopolymer, and single-deletion definition in `GuardsAndBarriers.lean` was extracted and normalized-compared against all five relevant sibling Lean modules and `project_files/slcodes.tex`:

| Construct | `GuardsAndBarriers.lean` | Sibling Lean Modules (Exact Line Spans) | `slcodes.tex` Reference | Fidelity Verdict |
|---|---|---|---|---|
| `Del1` | `L54–56` | `ConstrainedIndels.lean` `L48–50`; `LiftingAndSafeDel.lean` `L933–935` | §4 `L1913–1917` ($D_1(x)$) | **Exact match** (`del1_iff_exists_delAt` `L92–103` also proves positional equivalence with `delAt`) |
| `del1Unique` | `L429–436` | `ConstrainedIndels.lean` `L53–60`; `LiftingAndSafeDel.lean` `L937–944` | Lemma 2 (`lem:ballsize`, `L1919–1922`) | **Exact match** (`mem_del1Unique_iff` `L438–466` proves membership `↔ Del1`) |
| `NoDup` | `L146–148` | `ConstrainedIndels.lean` `L114–116`; `LiftingAndSafeDel.lean` `L950–952` | Duplicate-free list cardinality | **Exact match** |
| `win` | `L777–778` | `ChannelCriteria.lean` `L40–41`; `LiftingAndSafeDel.lean` `L33–34`; `WindowedChannel.lean` `L20–21`; `EditDistance.lean` `L21–22` | Def. 1 (`def:channel`, `L329`: $\mathrm{win}_n(x \cdot z)$) | **Exact match** (`(x ++ z).take n`) |
| `ReadBall` | `L780–782` | `ChannelCriteria.lean` `L43–45`; `LiftingAndSafeDel.lean` `L36–38`; `WindowedChannel.lean` `L25–27`; `EditDistance.lean` `L25–27` | Def. 1 (`def:channel`, `L331–335`: $\mathcal{B}_t(w)$) | **Exact match** (`p.length = n ∧ ∃ x z, dL w x ≤ t ∧ win n x z = p`; forces `|x ++ z| ≥ n`, matching $z \in \Sigma_q^{\mathbb{N}}$ for all $q \ge 1$) |
| `levStep`, `lev` | `L784–793` | `ChannelCriteria.lean` `L60–69`; `LiftingAndSafeDel.lean` `L40–49`; `EditDistance.lean` `L80–90` | Notation `L298–301` ($\mathrm{lev}(u,v)$) | **Exact match** (`levFast_eq_lev` `L1258–1262` proves `levFast x y = lev x y` for all `x, y`) |
| `minTakeRight`, `minTakeLeft`, `seqlev` | `L972–981` | `ChannelCriteria.lean` `L365–374`; `LiftingAndSafeDel.lean` `L229–238` | Notation `L303–309` ($d_{\mathrm{SL}}(u,v)$) | **Exact match** (`seqlev_le_iff` `L1009–1024` covers prefixes `0 ≤ j ≤ |b|` and `0 ≤ i ≤ |a|`) |
| `minBoxRow`, `minBox`, `dbox` | `L1026–1036` | `ChannelCriteria.lean` `L746–757`; `LiftingAndSafeDel.lean` `L284–294` | Thm. 8 (`thm:dpbox`, `L848–851`: $d_{\mathrm{box},t}(u,v)$) | **Exact match** (`lo := u.length - t` equals $\max(0, n - t)$ in `Nat`; `dboxFast_eq_dbox` `L1307–1310` proves DP equivalence) |
| `headRun`, `maxrun` | `L1360–1366` | `ConstrainedIndels.lean` `L26–38`; `LiftingAndSafeDel.lean` `L925–931` | §4 `L1912–1914` ($S_q(n,h)$) | **Exact match** (`maxrun [] = 0`, `maxrun [a] = 1`, `maxrun [c, c] = 2`) |

### 2.2 New Module-Specific Definitions Checked Against `slcodes.tex`

| Definition | Lines | Formal Encoding & Anti-Bug Verification |
|---|---|---|
| `insAt`, `delAt` | `L59–68` | Positional insertion (`0 ≤ i ≤ y.length`) and deletion (`0 ≤ i < x.length`); verified via `delAt_insAt_cancel` (`L78–84`) and `del1_iff_exists_delAt` (`L92–103`). |
| `Del1Confusable`, `IsSingleDelCode` | `L137–143` | `Del1Confusable x₁ x₂ := ∃ y, Del1 x₁ y ∧ Del1 x₂ y` ($D_1(x_1) \cap D_1(x_2) \ne \emptyset$); `IsSingleDelCode C := ∀ x₁ x₂, C x₁ → C x₂ → Del1Confusable x₁ x₂ → x₁ = x₂`. |
| `wordSum`, `sumMod`, `InSumClass` | `L510–520` | `InSumClass hq n a x := x.length = n ∧ sumMod hq x = a` where `sumMod hq x = ⟨wordSum x % q, _⟩`. Matches $A_a = \{x \in \Sigma_q^n : \sum_i x_i \equiv a \pmod q\}$ in `slcodes.tex` Remark 3(i) (`L2193–2194`). |
| `adaptSuffix`, `adaptSuffixBool`, `finComp`, `adaptSuffixFin` | `L1421–1469` | Appends `[comp last, comp last]` to any non-empty word; `adaptSuffixBool` uses `(!·)` on `Bool`, and `adaptSuffixFin` uses `finComp c = q - 1 - c.val` (`c ↦ 3 - c` on `Fin 4`). Matches `slcodes.tex` Theorem 16 (`L1820–1848`). |
| `dnaHi`, `dnaLo` | `L1488–1489` | `dnaHi c := decide (2 ≤ c.val)` ($\lfloor c / 2 \rfloor$) and `dnaLo c := decide (c.val % 2 = 1)` ($c \bmod 2$); bijectivity proved in `dnaHi_lo_inj` (`L1491–1493`) and complementation equivariance in `dnaHi_finComp` / `dnaLo_finComp` (`L1505–1506`). |
| `vtSumAux`, `vtSum`, `adaptVTCoset` | `L1593–1610` | **1-indexed check:** `vtSum x := vtSumAux 1 x` computes $\sum_{i=1}^k i \cdot x_i$ (not 0-indexed!), confirmed on `0110` (`vtSum = 5`, `L1772`) and `0010`/`1100` (`vtSum = 3`, `L1808`), matching `slcodes.tex` `L1822` & `L1889–1894`. |

---

## 3. Statement, Quantifier, & Kernel Axiom Audit of All 12 Headline Theorems

All 12 required headline theorems were audited line-by-line for quantifier coverage, non-vacuity, alignment with `slcodes.tex`, and kernel `#print axioms` footprint:

| # | Theorem (`GuardsAndBarriers.lean`) | Lines | Quantifiers & Mathematical Fidelity | Kernel `#print axioms` | Verdict |
|---|---|---|---|---|---|
| 1 | `thm_lemma_A_syndrome_barrier` | `L406–426` | `∀ q ≥ 1, n ≥ 1, K`, if `f : List (Fin q) → Fin K` has single-deletion-code level sets on `Σ_q^n`, then `(q - 1) * n + 1 ≤ K`. Backed by `lem_A_insertion_star` (`L383–401`) proving `|I_1(y)| = (q - 1)n + 1` for every `y ∈ Σ_q^{n-1}`. | `[propext, Quot.sound]` | **PASS** |
| 2 | `thm_sum_class_clique` | `L581–611` | `∀ q ≥ 3, n ≥ 2, a : Fin q`, constructs `y = sumCliqueBase hq n a` (`|y| = n - 1`) and injective `sumCliqueWord hq n a : Fin n → List (Fin q)` whose `n` distinct images all lie in `InSumClass hq0 n a` and satisfy `Del1 (·) y`. Sharpness of `q ≥ 3` proved in `thm_lemma_b_q2_boundary_sharp` (`L758–770`). | `[propext, Quot.sound]` | **PASS** |
| 3 | `thm_sum_refining_syndrome_ge_qn` | `L675–713` | `∀ q ≥ 3, n ≥ 2, K`, any single-deletion syndrome `f : List (Fin q) → Fin K` on `Σ_q^n` refining `sumMod` (`f x₁ = f x₂ → sumMod x₁ = sumMod x₂`) satisfies `q * n ≤ K` (paired with finite cover form `thm_sum_refining_cover_ge_qn`, `L718–752`, matching `slcodes.tex` Remark 3(i) `L2192–2203`). | `[propext, Classical.choice, Quot.sound]` | **PASS** |
| 4 | `thm_adapt_suffix_maxrun_iff` | `L1414–1418` | `∀ h ≥ 2`, non-empty `x : List α`, and `c ≠ x.getLast hx`: `maxrun (x ++ [c, c]) ≤ h ↔ maxrun x ≤ h` (two-way `↔`, strengthening Theorem 16(2)'s `⇒`). | `[propext, Classical.choice, Quot.sound]` | **PASS** |
| 5 | `thm_adaptSuffixBool_maxrun_iff` | `L1448–1450` | `∀ h ≥ 2`, non-empty `x : List Bool`: `maxrun (adaptSuffixBool x) ≤ h ↔ maxrun x ≤ h`. Companion even-`q` & DNA `q = 4` theorems at `L1474–1483`. | `[propext, Classical.choice, Quot.sound]` | **PASS** |
| 6 | `thm_dna_adapt_bitchannel_safe` | `L1551–1568` | `∀ n, t : Nat` and binary codes `C_hi, C_lo` that are `ReadBall n t lev`-disjoint, `{w : List (Fin 4) | C_hi (w.map dnaHi) ∧ C_lo (w.map dnaLo)}` is `ReadBall n t lev`-disjoint; paired with equivariance lemmas `adaptSuffixFin_map_dnaHi`/`Lo` (`L1515–1545`) and `thm_dna_adapt_vt_n5_coset33_safe` (`L1723–1740`). | `[propext, Quot.sound]` | **PASS** |
| 7 | `thm_adapt_vt_n9_h2_opt_size6` | `L1703–1712` | Certifies `adaptVT9_h2` has `6` distinct binary words of length `9`, all with `maxrun w ≤ 2`, `vtSum (w.take 7) % 14 = 0`, `w = adaptSuffixBool (w.take 7)`, pairwise `dbox 1 u v ≥ 3`, and pairwise disjoint `ReadBall 9 1 lev`. | `[propext, Classical.choice, Quot.sound]` | **PASS** |
| 8 | `thm_disjoint_alphabet_suffix_lift_rev` | `L2368–2419` | `∀ k, t : Nat`, predicate `P : α → Bool`, `|x| = |y| = k`, `|B₁| = t + 1` (`P = true`), `|B₂| = t` (`P = false`), `lev x y ≥ 2t + 1`: proves `dbox t ((x ++ B₁) ++ B₂) ((y ++ B₁) ++ B₂) ≥ 2t + 1` and disjoint `ReadBall (k + 2t + 1) t lev`s (specializing to `a^{t+1} b^t` in `L2422–2438` and `aab` in `L2445–2452`). | `[propext, Classical.choice, Quot.sound]` | **PASS** |
| 9 | `thm_all_len2_guards_impossible` | `L2122–2132` | Over any alphabet `α` with `a₀ ≠ b₀` (`q ≥ 2`), `∀ g₁, g₂ : α` and `∀ m ≥ 3`, constructively exhibits `x, y, p` with `|x| = |y| = m`, `lev x y = 3`, and `p ∈ ReadBall (m + 2) 1 lev (x ++ [g₁, g₂]) ∩ ReadBall (m + 2) 1 lev (y ++ [g₁, g₂])`. | `[propext, Classical.choice, Quot.sound]` | **PASS** |
| 10 | `thm_all_palindromic_len3_guards_impossible` | `L2184–2194` | Over any alphabet `α` with `a₀ ≠ b₀` (`q ≥ 2`), `∀ g₁, g₂ : α` and `∀ m ≥ 3`, constructively exhibits `x, y, p` with `|x| = |y| = m`, `lev x y = 3`, and colliding `ReadBall (m + 3) 1 lev` balls under `[g₁, g₂, g₁]`. | `[propext, Classical.choice, Quot.sound]` | **PASS** |
| 11 | `thm_len3_constant_guard_iff` | `L2700–2735` | Over any `α` with `a₀ ≠ b₀` and `∀ m ≥ 3`, proves the 4-way equivalence for `g = [g₁, g₂, g₃]`: `(1) g₁ ≠ g₃ ↔ (2) ∀ k, lev ≥ 3 ⇒ dbox 1 ≥ 3 ↔ (3) ∀ k, lev ≥ 3 ⇒ ReadBall (k+3) 1 disjoint ↔ (4) ReadBall (m+3) 1 disjoint at single payload length m`. | `[propext, Classical.choice, Quot.sound]` | **PASS** |
| 12 | `thm_dna_48_of_64_len3_guards` | `L2762–2772` | Over `allDNALen3Guards` (`64` duplicate-free triples over `Fin 4` via `finEnum_noDup`, `L267`), confirms `48 / 64` have `g₁ ≠ g₃` and `24 / 64` have `g₁ ≠ g₃ ∧ maxrun g ≤ 1`. | `[propext]` | **PASS** |

---

## 4. Independent Python 3.12 Combinatorial Falsification Suite (`audit_lean_module.py`)

Rather than relying solely on syntax checking, `audit_lean_module.py` implements physical `win_n(x · z)` read-ball enumeration (`py_operational_read_ball` via multi-step edit BFS + adversarial right-context padding, cross-checked with `0` mismatches across all `256` words at `q = 4, n = 4, t = 1` against `project_files/slcode.py`) and attempts to falsify every theorem and boundary condition:

1. **Pillar 1 (`q = 1..5, n = 1..6`):** Verified `|I_1(y)| = (q - 1)n + 1` across `144` `(q, n, y)` instances, confirmed the non-star `K_6` clique in `G_3(2)` (`ω(G_3(2)) = 6 > 5`), verified all `60` `(q, n, a)` `sumCliqueWord` cliques for `q ∈ {3, 4, 5}, n ∈ {2..6}`, and confirmed boundary sharpness at `q = 2, n = 2` (`D_1(00) ∩ D_1(11) = ∅`).
2. **Pillar 2 (`n = 3..9, q ∈ {2, 3, 4}, h ∈ {1, 2, 3}`):** Verified `740` instances of `maxrun (adaptSuffix x) ≤ h ↔ maxrun x ≤ h` for `h ∈ {2, 3}`, confirmed boundary failures at `h = 1` (`0 → 011`, `maxrun = 2 > 1`) and odd `q = 3` (`finComp(1) = 1`, `11 → 1111`), operationally verified `ReadBall` disjointness and `dbox 1 ≥ 3` across all `30` binary `adaptVTCoset` cosets for `n = 3..7` (confirming `|C^{\mathrm{adapt}}_{7,0}| = 4`), operationally verified all `6` words of `adaptVT9_h2` (`n = 9, h ≤ 2`) and all `4` words of `dnaAdaptVT5_33` (`q = 4, n = 5, h ≤ 2`), and confirmed all `3` sharpness collisions of Theorem 16(3).
3. **Pillar 3 (`t ∈ {0, 1, 2}`, `q ∈ {2, 3, 4}`, `m ∈ {1, 2, 3, 4}`):** Verified `901` payload pairs under `(t + 1, t)` suffix lifting (`1^{t+1} 0^t`) across `t ∈ {0, 1, 2}`, confirmed at boundary `m ∈ {1, 2}` that `max_{x,y ∈ Σ_q^m} lev(x, y) = m < 3` (proving `3 ≤ m` in `thm_len3_constant_guard_iff` is exact and unavoidable), and exhaustively confirmed `0 / q` length-1, `0 / q²` length-2, and `q²(q - 1) / q³` length-3 safe constant guards (`4/8` at `q = 2, m ∈ {3, 4}`, `18/27` at `q = 3, m = 3`, and `48/64` [`24/64` with `h = 1`] at `q = 4, m = 3`).

---

## 5. Referee Scope & Attribution Notes for Downstream Integration

Zero changes are required to `GuardsAndBarriers.lean` or `lean_notes/REPORT.md` (which already states each scope accurately). When integrating `GuardsAndBarriers.lean` into `project_files/CLAIMS.md`, `slcodes.tex`, or `README.md`, observe the following five guardrails:

1. **Exact formalization boundary on Theorem 16(1) (`thm:adapt-vt`):** `GuardsAndBarriers.lean` universally formalizes Theorem 16(2) (`thm_adapt_suffix_maxrun_iff`, `thm_adaptSuffixBool_maxrun_iff`, `thm_adaptSuffixFin_even_maxrun_iff`), Theorem 16(3) (all three sharpness obstructions, `L1752–1813`), Theorem 16(4) (`thm_dna_adapt_bitchannel_safe`, `cor_adaptSuffixDNA_maxrun_iff`), and the **same-last-symbol branch** (`x_k = y_k`) of Theorem 16(1) (`thm_adapt_same_last_lift`, `L2741–2750`) for all lengths. The **opposite-last-symbol VT modular arithmetic branch** (`x_k ≠ y_k` with `vtSum x ≡ vtSum y (mod 2k)`) of Theorem 16(1) is kernel-checked at finite lengths `n = 5` (all 6 cosets), `n = 6` (all 8 cosets), `n = 7` (coset `0`), and `n = 9` (`S_2(9, 2)` coset `0`), while the general-`k` opposite-last-symbol case remains pen-and-paper proved in `slcodes.tex` (`L1860–1880`). Do not describe the general-`k` opposite-last-symbol VT step as Lean-formalized unless added later.
2. **Primal vs. dual scope of `thm_adapt_vt_n9_h2_opt_size6` (`L1703–1712`):** Lean certifies the **primal lower bound** (`6` distinct codewords in `S_2(9, 2)` inside `VT_0(7; 14)` with `dbox 1 ≥ 3` and pairwise disjoint `ReadBall 9 1 lev`). The matching upper bound `α_ball(S_2(9, 2), 1) ≤ 6` certifying global optimality comes from `result_windowed_bounds.json`, not from `GuardsAndBarriers.lean`.
3. **Finite-list `ReadBall` vs. infinite right context $z \in \Sigma_q^{\mathbb{N}}$:** `ReadBall` (`L780–782`) quantifies over finite `z : List α` paired with `p.length = n`. Because `((x ++ z).take n).length = n` forces `(x ++ z).length ≥ n`, this predicate is extensionally identical to Definition 1 of `slcodes.tex` for every nonempty alphabet (`q ≥ 1`).
4. **Equal-length precondition on `dbox` (`L1034–1036`):** `dbox t u v` sets `lo := u.length - t` and is symmetric when `u.length = v.length` (`dbox_symm`, `L1576–1588`). Every theorem invoking `dbox` in `GuardsAndBarriers.lean` explicitly enforces equal codeword lengths.
5. **Literature attributions:** Keep Lemma A (`|I_1(y)| = (q - 1)n + 1`) attributed to Levenshtein (1966; 2001) with binary chromatic precursor Cullina–Kulkarni–Kiyavash (2012), Lemma B paired with Tenengolts (1984) and Nguyen–Cai–Siegel (2024, Lemma 2), and Section 3.4 constant-guard characterization framed specifically for the fixed-window edit channel `win_n(x · z)` (contrasted with isolated variable-length separators in Cai et al. 2021, Theorem 7, as already done in `slcodes.tex` `L1224–1227`).
