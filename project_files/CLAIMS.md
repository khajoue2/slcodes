# Claim Manifest
Every claim in the paper, its epistemic status, and its evidence artifact.
Statuses: PROVED (pen-and-paper), VERIFIED (exhaustive, regime stated),
CERTIFIED (MILP zero-gap), BEST-FOUND (solver time limit), CONJECTURE, TODO.

| # | Claim | Status | Regime | Evidence |
|---|---|---|---|---|
| T1 | Ball disjointness ⇔ zero-error window decodability | PROVED | all | paper §2 |
| T4 | SL ≥ 2t+1 insufficient for window decoding | PROVED | witness q=4,n=5,t=1 | verify_sl.py; AACAC/ACGAA→AACGA |
| P3 | Balls disjoint ⇒ SL ≥ 3 | VERIFIED | q=4,t=1,n≤5 | verify_sl.py |
| C1 | P3 for all q,n,t | CONJECTURE | — | — |
| P6 | Full-read ambiguity ⇔ prefix-compatible corruptions | PROVED | all | paper §3.1 |
| — | SL ≥ 3 sound for full-read decoder | VERIFIED | q=4,t=1,n=5 (0/356,238) | verify_fullread.py |
| L1-3 | Ball size=runs; runs≥⌈n/h⌉; run-merge ≤2h tight | PROVED+VERIFIED | checks q=4,h≤3,n≤8 | verify.py |
| T2 | Constrained packing ≤ (h/n)·|S(n-1,2h)| | PROVED | t=1 | paper §4 |
| T3 | Tenengolts pigeonhole ≥ |S|/(qn) | PROVED | t=1 | paper §4 |
| P5 | LP dominates sphere-packing family, constrained | PROVED | all | paper §5 |
| — | Binary exact optima (Table 1) | CERTIFIED | t=1 n≤8; t=2 n≤9 | milp runs |
| — | Binary n=10,t=2 ∈ [16,19] | BEST-FOUND | time limit | milp10.log |
| — | Quaternary window optima n=4 | CERTIFIED | ball & SL both | result_*_n4.json |
| — | Quaternary n=5 h≤2 = 13 | BEST-FOUND | time limit | result_h2_n5.json |
| — | d_L ≥ 5 window-sound | VERIFIED | q=4,t=1,n≤7 | route2d.py |
| — | Ladder failures (Tenengolts/edit/dL4 + sacrificial) | VERIFIED (counterexamples) | q=4,t=1,n≤7 | route2{,b,c}.py |
| — | d_L ≥ 2t+3 sound (t=1: d≥5) | NOT NOVEL — Clarke–Ferreira 2004; cited | binary orig.; our q=4 verify n≤7 | route2d.py + CF04 |
| — | CF 'Levenshtein decoding distance' vs ball criterion | TODO | need full CF text (paywalled) | — |
| — | Hawkins/FREE published lists window-safe? | TODO | — | audit_free.py partial |
