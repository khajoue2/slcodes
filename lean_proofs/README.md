# Lean 4 Formalization (`lean_proofs/`)

This directory contains **eight standalone Lean 4.36.0 Core modules** (7,517 lines, 330 `theorem`/`lemma` declarations) that machine-check the core channel hierarchy, read-ball and full-read equivalences, counterexamples, tightness witnesses, universal necessity, constant-suffix & dual $(t+1,t)$ lifting, complete $t=1$ constant-guard characterization, adaptive VT homopolymer preservation & DNA bit-channel lifting, $q$-ary sum-class partition barriers, and homopolymer-constrained safe-deletion bounds from [`project_files/slcodes.tex`](../project_files/slcodes.tex).

- **Zero `sorry`, zero `admit`, zero custom axioms:** every proof depends only on Lean's standard axioms (`propext`, `Classical.choice`, `Quot.sound`).
- **Zero Mathlib dependency:** built purely on Lean 4's standard library (`Init`/`Std`), so you can type-check every file directly without downloading Mathlib or building a Lake cache.
- **Pinned toolchain:** [`lean-toolchain`](lean-toolchain) pins `leanprover/lean4:v4.36.0`.

---

## Module Overview

| Module | Lines | Theorems / Lemmas | What Is Machine-Checked (Manuscript Reference) | Typical Time |
|---|---:|---:|---|---|
| [`WindowedChannel.lean`](WindowedChannel.lean) | 189 | 5 | Zero-error window decodability $\iff$ pairwise disjoint read balls (Thm. 1), window $\implies$ full-read ordering, abstract $d_L \ge 4t+1$ metric sandwich | `< 2s` |
| [`EditDistance.lean`](EditDistance.lean) | 474 | 25 | Computable Levenshtein DP `lev`, metric axioms (reflexivity, symmetry, triangle inequality), and concrete $d_L \ge 4t+1$ sufficiency (Thm. 6) | `< 3s` |
| [`CounterexampleAndTightness.lean`](CounterexampleAndTightness.lean) | 541 | 29 | Concrete `AACAC`/`ACGAA` $\to$ `ACGA` witness, universal $d_L = 4t$ tightness (Thm. 6(2)), universal ternary $d_{\mathrm{SL}} = 3t$ tightness (Thm. 7(2)), and minimal binary $n=6$ witness | `< 4s` |
| [`Necessity.lean`](Necessity.lean) | 474 | 23 | Universal necessity: disjoint fixed-window read balls $\implies d_{\mathrm{SL}}(u,v) \ge 2t+1$ for all $(q, n, t)$ (Thm. 4) | `< 4s` |
| [`ConstrainedIndels.lean`](ConstrainedIndels.lean) | 354 | 20 | Homopolymer-constrained run lemmas: $|D_1(x)| = r(x)$, $r(x) \ge \lceil n/h \rceil$, $D_1(S_q(n,h)) \subseteq S_q(n-1, 2h)$, and $a^h b a^h$ tightness (Lemmas 2–4) | `< 3s` |
| [`ChannelCriteria.lean`](ChannelCriteria.lean) | 1,145 | 45 | Exact read-ball identity (Thm. 2), full-read 3-way equivalence & Buschmann–Bystrykh decoder soundness (Thm. 3, Cor. 1), `ACAC`/`CGAA` counterexample (Thm. 5), four-branch decomposition (Lem. 1), $d_{\mathrm{SL}} \ge 3t+1$ & DP-box sufficiency (Thms. 7–8), $t=2$ $\delta_{\mathrm{win}}$ strictness (Thm. 9(2)), and prefix-padding (Thm. 10) | `~20s` |
| [`LiftingAndSafeDel.lean`](LiftingAndSafeDel.lean) | 1,566 | 43 | Reversal & cancellation lemmas for `lev`, sharp length-$(2t+1)$ constant-suffix lifting (Thms. 11 & 15(1)), and elementary safe-deletion lower bound $r_{\mathrm{safe}}(x) \ge \lceil n/(h+2)\rceil$ for all $h \ge 2$ (Thm. 17) | `~5m` |
| [`GuardsAndBarriers.lean`](GuardsAndBarriers.lean) | 2,774 | 140 | $q$-ary insertion-star clique & $\ge qn$ sum-class partition barrier (Rem. 3(i)), adaptive 2-symbol suffix zero-loss homopolymer preservation, DNA bit-channel lifting, sharpness & optimal $S_2(9,2)$ size-6 witnesses (Thm. 16), universal dual $(t+1,t)$ disjoint-alphabet lifting, $L \le 2$ & palindromic $g_1=g_3$ guard impossibility, and complete $g_1 \ne g_3$ ($48/64$ DNA) $t=1$ guard equivalence (Thm. 23(1)–(2)) | `~17s` |

---

## Verifying Locally

### 1. Install `elan` (the Lean version manager)

- **macOS / Linux:**
  ```bash
  curl https://elan.lean-lang.org/elan-init.sh -sSf | sh -s -- -y --default-toolchain none
  export PATH="$HOME/.elan/bin:$PATH"
  ```
- **Windows (PowerShell):**
  ```powershell
  curl.exe -O https://elan.lean-lang.org/elan-init.ps1
  powershell -ExecutionPolicy Bypass -File .\elan-init.ps1 -NoPrompt 1 --default-toolchain none
  Remove-Item .\elan-init.ps1
  $env:PATH = "$env:USERPROFILE\.elan\bin;$env:PATH"
  ```

### 2. Type-Check All 8 Modules

On first run, `elan` automatically reads [`lean-toolchain`](lean-toolchain) and fetches `leanprover/lean4:v4.36.0`. Total verification time is ~6 minutes (`LiftingAndSafeDel.lean` accounts for ~5 minutes; the other seven modules finish in under a minute).

- **macOS / Linux:**
  ```bash
  cd lean_proofs
  for f in WindowedChannel.lean EditDistance.lean CounterexampleAndTightness.lean Necessity.lean ConstrainedIndels.lean ChannelCriteria.lean LiftingAndSafeDel.lean GuardsAndBarriers.lean; do
    echo "Checking $f..." && lean "$f"
  done
  ```
- **Windows (PowerShell):**
  ```powershell
  Set-Location lean_proofs
  foreach ($f in @("WindowedChannel.lean","EditDistance.lean","CounterexampleAndTightness.lean","Necessity.lean","ConstrainedIndels.lean","ChannelCriteria.lean","LiftingAndSafeDel.lean","GuardsAndBarriers.lean")) {
    Write-Host "Checking $f..."
    lean $f
    if ($LASTEXITCODE -ne 0) { throw "Failed on $f" }
  }
  ```
