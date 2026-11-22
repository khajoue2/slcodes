# SL Barcode Codes — Progress Log

_Last updated: 2026-08-09_

## Status: complete first draft (`slcodes.tex` → `slcodes.pdf`), theorem core proven for t=1.

## What is DONE and VERIFIED

| Claim | Status | Evidence |
|---|---|---|
| Lemma: \|D₁(x)\| = #runs (q=4) | ✅ verified | exhaustive, n≤7 (`verify.py`) |
| Lemma: run-merge, maxrun≤h �of ⇒ ≤2h, tight | ✅ verified | exhaustive, h≤3, n≤8 |
| Lemma: runs ≥ ⌈n/h⌉ | ✅ verified | exhaustive |
| Thm 1: ball-disjointness ⇔ decodable | ✅ proven | clean proof, no metric needed |
| Thm 2: constrained packing bound | ✅ proven | follows from lemmas |
| Thm 3: Tenengolts pigeonhole LB | ✅ proven | standard partition ∩ S |
| Cor: Θ(\|S\|/n) constrained capacity | ✅ proven | Thm2 + Thm3 |
| Prop: LP dominance (constrained) | ✅ proven | LP duality + restriction |
| **Thm 4 (counterexample): SL criterion NOT sufficient** | ✅ **proven + witnessed** | AACAC vs ACGAA, both → read AACGA; 7716 violating pairs at n=5 |
| Necessity (balls disjoint ⇒ SL≥3) | ⚠️ verified n≤5 only | Prop 3; general case = Conjecture 1 |

### Headline result
The counterexample (Thm 4) is the strongest contribution: the widely-used
minimum-sequence-Levenshtein-distance ≥ 2t+1 design rule does **not** guarantee
t-edit correction under the adversarial windowed channel. Concrete witness:
`AACAC` and `ACGAA` are at SL-distance 3, but one insertion into each yields the
identical 5-base read `AACGA`. This is publishable on its own.

## Certified computational results
- Binary t=1,2 LP vs exact (Table 1): confirms LP≈OPT for t=1, gap grows for t=2.
- Quaternary windowed t=1 (Table 2): first exact values. n=4 optima coincide
  (ball vs SL); n=5 h≤2 both hit 13 at time limit (not yet certified optimal).

## OPEN / TODO before submission
1. **Conjecture 1** (necessity, general q,n,t) — needs a splitting argument along
   an optimal SL alignment. All other results independent of it.
2. **Certified separation** α(ball) < α(SL) at some finite instance — would prove
   the criterion fails at the *optimum*, not just for greedy codes. Currently
   optima coincide at every solved instance. Run larger n with symmetry breaking.
3. **Compare channel model clause-by-clause** with Buschmann–Bystrykh 2013 — if
   their correction theorem restricts the adversary, both papers stand. MUST DO;
   determines framing (refutation vs refinement).
4. **t≥2 constrained packing** — deletion balls of constrained strings lack a run
   formula. Open.
5. **Sharp constants** in Θ(|S|/n).
6. Verify Lemma ball-size / run-merge at q=4 for a couple larger n as belt-and-suspenders.
7. Fill author name; pick venue (Bioinformatics vs IEEE Trans IT vs ISIT short).

## Honest risk assessment
- Thm 4 is solid — direct computation, independently checkable by hand.
- The *positioning* risk is item 3: if BB's original theorem already assumes
  interior-only edits, the honest framing is "we characterize the stronger
  adversarial model," not "we refute BB." Draft already hedges this in §Discussion
  and the Remark after Thm 4. Do not oversell.
- Necessity conjecture is the one unproven mathematical claim; paper is structured
  so it is not load-bearing.

## File inventory
- `slcodes.tex` / `slcodes.pdf` — the paper
- `slcode.py` — clean library (SL ball, seqlev, constrained strings), no side effects
- `verify.py` — exhaustive lemma verification (ball size, run-merge, run count)
- `verify_sl.py` — SL soundness/completeness enumeration + counterexample
- `exp_sizes.py` — certified code-size MILP, writes result_*.json checkpoints
- `del_lp.py`, `strengthen.py` — binary LP / cutting-plane bounds (Table 1)
- `result_*.json` — checkpointed computational outputs

## Repro
```
python3 verify.py          # lemmas
python3 verify_sl.py       # counterexample + necessity check
python3 exp_sizes.py 4 all # quaternary exact sizes (checkpoints to json)
cd . && pdflatex slcodes.tex && pdflatex slcodes.tex
```

## UPDATE 2026-08-09 (later): BB channel-model comparison — RESOLVED (was item 3)
- Fetched BB 2013 full text. Their CHANNEL = ours (adversarial context, their own
  "worst case" wording). Their DECODER ≠ ours: they match barcodes against the
  ENTIRE read with free truncation; modern pipelines hard-cut a fixed n-window.
- New Prop (full-read decodability): ambiguity ⟺ prefix-compatible corrupted
  barcodes. Proven; exact criterion for their decoder.
- Verified n=5,t=1,q=4: 0 of 356,238 SL≥3 pairs are prefix-compatible → BB's
  criterion IS sound for THEIR decoder in tested regime (their Simulation 2
  agrees); their metric-based PROOF remains broken (Hawkins 2018).
- Final framing (now in paper §3.1 + Discussion): not a refutation of BB —
  a decoder-mismatch result. Codes valid under BB full-read semantics silently
  lose the guarantee when consumed by fixed-window extractors (STARsolo/
  umi_tools style). This is the practically important and publishable claim.
- Remaining open: does SL≥2t+1 ⇒ prefix-incompatibility for ALL q,n,t? Reduced
  to finite check per parameter set; verify larger n before submission.
- New file: verify_fullread.py

## UPDATE 2026-08-09 (session 3): Construction program launched
- See RESEARCH_NOTES_construction.md for full detail. Summary:
  - Hawkins/FREE audit: SL-family distances inherit the counterexample at design
    time; Hawkins' actual published lists NOT yet audited (do not overclaim).
  - Falsification ladder (all exhaustive, t=1 q=4): Tenengolts+sacrificial FAILS
    (no substitution protection) → single-edit prefix code FAILS (shift + boundary
    wildcard) → d_L≥4 prefix ALMOST (two simultaneous boundary discounts) →
    d_L≥5 SAFE (= Clarke–Ferreira 2004 condition, rediscovered from first principles).
  - Three-tier result: SL≥3 unsound < α(ball) exact optimum < d_L≥5 sound-but-small.
    At n=5: ball-opt 6 vs d_L≥5 greedy 4.
  - Theorem targets A/B/C defined; MUST read Clarke–Ferreira 2004 before claiming
    Thm A as new.

## UPDATE 2026-08-09 (session 4): CF novelty check DONE; abstract rewritten
- CF 2004/2006 confirmed: d_L≥5 sufficiency is THEIRS (Thm A not novel — now cited,
  novelty claim dropped). They ALSO showed d_L-codes suboptimal for fixed windows
  and proposed a modified "Levenshtein decoding distance" (LDD) with rate analysis.
- NEW DUE-DILIGENCE ITEM: obtain full CF text; compare LDD vs our ball criterion.
  Until then paper states the relationship as pending, claims only: exact iff
  characterization, metric-free formulation, SL refutation (SL postdates CF),
  certified optima, quaternary constrained setting.
- Abstract rewritten around the three-tier separation (SL unsound < ball-opt
  certified < CF sound-but-small; +50% over greedy CF at n=5).

## UPDATE 2026-08-09 (session 5): reflection + problem statement docs added
- AGENT_REFLECTION.md: candid process record (what worked, actual errors made,
  epistemic status of each contribution, division of labor, handoff advice).
- THEORETICAL_PROBLEMS.md: all six problem clusters (P0 solved framing; P1
  necessity conjecture; P2 CF-novelty-critical sufficiency; P3 three-tier gap;
  P4 constrained constants; P5 classical asymptotic gap w/ LP-ceiling scoping;
  P6 audits) stated self-contained with attack surfaces and dependency map.
