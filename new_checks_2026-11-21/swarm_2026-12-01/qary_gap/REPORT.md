# q-ary single-deletion codes: the 1/q vs 1/(q-1) constant — small-n certified data and two barrier lemmas

Scope: open problem 3 of `WHAT_WE_LEARNED.md` §4 / P4 of `THEORETICAL_PROBLEMS.md`, unconstrained (h = infinity), t = 1.
The asymptotic constant is NOT resolved here. No literature check was done; nothing below is claimed as new
(exact small-n optima and chromatic numbers of this graph in particular may well be tabulated elsewhere).

Notation. `G_q(n)`: vertices `Sigma_q^n`, `x ~ x'` iff `D_1(x) ∩ D_1(x') != {}`. `A_q(n) = alpha(G_q(n))`.
`nu*` = exact fractional matching number of the deletion hypergraph (LP upper bound). `maxT`, `maxDVT` =
largest Tenengolts / differential-VT coset (each family has `qn` cosets, average `q^n/(qn)`).

## 1. Data (all numbers from `result_qary_gap.json` / `result_qary_gap_slow.json`)

| q | n | A_q(n) | status | floor(nu*) (nu*) | maxT | maxDVT | q^n/(qn) | A/maxT | n·A/q^n | 1/q | 1/(q-1) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 2 | 3 | CERTIFIED | 3 (3) | 2 | 2 | 1.5 | 1.50 | 0.667 | 0.333 | 0.5 |
| 3 | 3 | 5 | CERTIFIED | 5 (5) | 5 | 3 | 3 | 1.00 | 0.556 | | |
| 3 | 4 | 11 | CERTIFIED | 12 (12) | 8 | 8 | 6.75 | 1.375 | 0.543 | | |
| 3 | 5 | 24 | CERTIFIED | 24 (174/7) | 17 | 17 | 16.2 | 1.412 | 0.494 | | |
| 3 | 6 | 56..62 | LB BEST-FOUND, UB CERTIFIED | 62 (18048/287 ≈ 62.885) | 46 | 42 | 40.5 | >= 1.217 | 0.461..0.510 | | |
| 3 | 7 | 132..153 | LB BEST-FOUND, UB CERTIFIED | 153 (≈ 153.598) | 105 | 105 | 104.14 | >= 1.257 | 0.4225..0.490 | | |
| 4 | 2 | 4 | CERTIFIED | 4 (4) | 3 | 2 | 2 | 1.33 | 0.500 | 0.25 | 0.333 |
| 4 | 3 | 8 | CERTIFIED | 8 (8) | 6 | 6 | 5.33 | 1.33 | 0.375 | | |
| 4 | 4 | 24 | CERTIFIED | 25 (25) | 20 | 16 | 16 | 1.20 | 0.375 | | |
| 4 | 5 | 64..69 | LB BEST-FOUND, UB CERTIFIED | 69 (2852/41 ≈ 69.561) | 52 | 52 | 51.2 | >= 1.231 | 0.3125..0.337 | | |
| 4 | 6 | 202..231 | LB BEST-FOUND, UB CERTIFIED | 231 (≈ 231.998) | 178 | 172 | 170.67 | >= 1.135 | 0.296..0.338 | | |

How each entry is certified:
- Exact `A`: bitset branch-and-bound (greedy clique-cover bound), run twice (once to find the optimum, once with a
  fake incumbent of size `A` to re-prove no code of size `A+1`). The optimal code is re-checked by a naive
  pairwise subsequence test. For (3,2),(3,3),(3,5),(4,2),(4,3) the upper bound is ALSO certified independently
  by the exact rational LP dual (`floor(nu*) = A`). For (3,4) (11 < 12) and (4,4) (24 < 25) the upper bound
  rests on B&B exhaustiveness alone (one implementation; two vertex orders at (3,4), same order at (4,4)).
- `nu*`: orbit-reduced exact `Fraction` simplex; the dual solution is expanded to all `y in Sigma_q^{n-1}` and
  `sum_{y in D_1(x)} w(y) >= 1` is checked for every `x` without using symmetry; primal value = dual value exactly.
  Sanity: binary `nu*(7) = 343/20`, `nu*(8) ≈ 30.323`, and exact binary optima 2,4,6,10,16 (n = 3..7) are reproduced.
- Best-found codes: iterated local search, stored in `ls_code_q*_n*.json`, re-verified (pairwise-disjoint deletion
  balls, plus naive pairwise test). The local search is weak: it never found the optimum 24 at (3,5) (stalls at 23),
  so the n >= 6 lower bounds are probably not optimal.
- Deletion/insertion equivalence: the confusability graph built from shared single-INSERTION outputs equals the one
  built from shared single-deletion outputs, checked for every case with exact data (q=2 n<=7, q=3 n<=5, q=4 n<=4).
  Alphabet permutations and reversal are verified automorphisms of `G_q(n)` there (plain deletion channel only;
  this says nothing about `B_t`/`d_SL`). Every Tenengolts and D-VT coset is verified to be a code in the same cases.

Answers to the brief's direction 1:
- VERIFIED(q=3, n=4..7; q=4, n=2..6): the true optimum is already strictly above the largest Tenengolts and D-VT
  coset — by a factor 1.375 and 1.412 at (3,4),(3,5) (exact), 1.20 at (4,4) (exact), and at least 1.22, 1.26,
  1.23, 1.13 at (3,6),(3,7),(4,5),(4,6). Only (3,3) has `A = maxT`.
- The optimum is NOT a coset-type object at these sizes: at (3,4),(3,5) `A` even exceeds `q^n/((q-1)n+1)` (9 and
  22.1), the best average any partition into codes could give (Lemma A). Optimal codes are skewed towards few-run
  words (all constant words; run histogram at (3,5): 3,6,3,6,6 for r = 1..5 versus 3,24,72,96,48 overall).
  (4,4) optimum is a perfect code (covers all 64 words of length 3).
- Trend: `n·A/q^n` is above `1/(q-1)` for n <= 4, about `1/(q-1)` at n = 5 (0.494) and inside
  [0.4225, 0.490] at (3,7); `n·maxT/q^n` is 0.350, 0.379, 0.336 at n = 5,6,7 (-> 1/3). Small-n effects dominate
  (the same normalisation gives 0.94, 0.94, 0.875 for binary n = 5,6,7 where the limit 1 is known), so the data
  do not determine the limit. They do show the 1/q codes are far from optimal for n <= 7.
- Coset trend (enumeration, q=3 n<=10, q=4 n<=8): `maxT/avg` = 1.049, 1.136, 1.008, 1.017, 1.011, 1.005 for
  q=3, n=5..10, consistent with the existing audit (§3 of `THEORY_LEVENSHTEIN_EXTENSIONS.md`).

## 2. Statements with proofs

**Lemma A (clique bound; PROVED, elementary/standard).** For `y in Sigma_q^{n-1}`, `|I_1(y)| = (q-1)n+1` and
`I_1(y)` is a clique of `G_q(n)`. Hence every partition of `Sigma_q^n` into single-deletion codes (every "syndrome"
`f` all of whose level sets are codes) has at least `(q-1)n+1` classes, with equality iff every class is a perfect
code (each `y` lies in exactly one `D_1(c)`).
Proof. Supersequences of `y`: for each symbol `c` there are `n - m_c(y)` distinct strings obtained by inserting
`c` (`m_c` = number of occurrences; inserting `c` just before or just after an existing `c` gives the same
string), and different `c` give different strings (different composition). Sum over `c`: `qn - (n-1)`. Any two
share `y`. A class meets a clique at most once; with exactly `|I_1(y)|` classes each class meets every `I_1(y)`
exactly once. ∎
Checked: `max_natural_clique == (q-1)n+1` in all 12 exact cases.

**Lemma B (sum-class barrier; PROVED).** Let `q >= 3`, `n >= 2`, `A_a = {x : sum x_i ≡ a mod q}`. Every
partition of `A_a` into single-deletion codes has at least `n` classes. Consequently any syndrome of the form
`f(x) = (sum x_i mod q, g(x))` whose level sets are codes has at least `qn` level sets (average size at most
`q^n/(qn)`), and Tenengolts' `qn` is exactly optimal within this family.
Proof. For `y in Sigma_q^{n-1}` the supersequences of `y` in `A_a` are exactly the insertions of the single symbol
`c = a - sum(y) mod q`; there are `n - m_c(y)` of them and they pairwise share `y`. Take `y = 0^{n-1}` if
`a != 0` (`c = a != 0`, so `m_c = 0`), and `y = 1 0^{n-2}` if `a = 0` (`c = q-1 ∉ {0,1}` as `q >= 3`). This gives
a clique of size `n` inside `A_a`. ∎
VERIFIED(q=3, n=3..6; q=4, n=3..5): supersequence count formula `n - m_c(y)` holds for every `(y, a)` and the
maximum is exactly `n` in every sum class.
What Lemma B does NOT say: it bounds the number of classes (average size), not the size of an individual code
inside `A_a`. CERTIFIED: at (3,5) the largest code inside one sum class has 19 words > maxT = 17 > 81/5; at
(3,4) it is 8 = maxT, at (4,4) it is 20 = maxT (class 0), at (4,3) 6 = maxT. Heuristically the sum-class
hypergraph is nearly regular with both degrees about `(q-1)n/q`, so the LP bound inside one class is still about
`q^n/((q-1)n)`; the factor `q/(q-1)` is lost because the partition must pay for atypical cliques of size `n`
(those `y` that avoid the forced symbol) while a typical clique has size about `(q-1)n/q`.

**Proposition C (n = 2; PROVED, toy case).** `chi(G_q(2)) = 2q` for odd `q` and `2q-1` for even `q`.
Proof. `ab ~ cd` iff `{a,b} ∩ {c,d} != {}`; a code is a set of words with pairwise disjoint supports. Odd `q`: a
code holds at most `(q-1)/2` of the `q(q-1)` non-constant words, so at least `2q` classes; conversely take the `q`
near-perfect matchings `M_i` of `K_q` (missing vertex `i`) and use the classes `{ab : {a,b} in M_i, a<b} ∪ {ii}`
and `{ba : {a,b} in M_i, a<b}`. Even `q`: `>= 2q-1` by Lemma A; a 1-factorisation of `K_q` in both orientations
gives `2(q-1)` classes and the constant words form one more. ∎
VERIFIED(q = 3,4,5,6) by exhaustive DSATUR: 6, 7, 10, 11.
So for `n = 2` and odd `q` Tenengolts' count `qn` is the chromatic number; for larger `n` it is not (next item).

**Chromatic numbers (CERTIFIED, exhaustive DSATUR with one pre-coloured maximum clique).**

| q | n | (q-1)n+1 | chi | qn (Tenengolts) |
|---|---|---|---|---|
| 3 | 2 | 5 | 6 | 6 |
| 3 | 3 | 7 | 7 | 9 |
| 3 | 4 | 9 | 10 | 12 |
| 4 | 2 | 7 | 7 | 8 |
| 4 | 3 | 10 | 11 | 12 |

(3,5): `11 <= chi <= 15`, undecided (k = 12,13,14 timed out at 30 s each; a 15-colouring was found; not stored in
the JSON). So partitions of `Sigma_q^n` into strictly fewer than `qn` codes exist at (3,3),(3,4),(4,2),(4,3); a
partition into perfect codes exists at (3,3) and (4,2) and provably does not exist at (3,2),(3,4),(4,3). By
Lemma B none of these better partitions can have the sum mod q as a coordinate of its syndrome.

## 3. Conjectures (CONJECTURE; evidence = the table above, n <= 7 only)

- C1 (weak): for every fixed `q >= 3`, `liminf n·A_q(n)/q^n > 1/q`.
- C2 (strong): `chi(G_q(n)) = (1+o(1))(q-1)n`, which would give `A_q(n) >= (1-o(1)) q^n/((q-1)n)`, i.e. the
  constant `1/(q-1)`. Evidence: `chi - ((q-1)n+1) ∈ {0,1}` in the five decided cases above. This is thin evidence.
Both need a literature check before being stated anywhere as open; I did not do one.

## 4. Not done / could not verify

- No infinite-family construction beating the largest Tenengolts coset (not even additively) was proved.
- `A_3(6)`, `A_3(7)`, `A_4(5)`, `A_4(6)` are not determined; B&B at (3,6)/(4,5) did not terminate in 110 s for
  any target between the bounds.
- `chi(G_3(5))` undecided.
- No proof that every individual Tenengolts coset is at most `(1+o(1)) q^n/(qn)` was written (numerical only).
- Constrained (`h < infinity`) versions were not touched.
- Nothing here is in the manuscript or `CLAIMS.md`; no Lean.

## 5. Reproduce

```
cd new_checks_2026-11-21/swarm_2026-12-01/qary_gap
python3 run_qgap.py            # ~25 s  -> result_qary_gap.json      (log: run_fast.log)
python3 run_qgap.py --slow     # ~4.5 min -> result_qary_gap_slow.json (adds (3,7) LP and chi(G_4(3)) = 11; log: run_slow.log)
python3 qgap_ls.py 3 6 200 32 resume   # local search; only overwrites ls_code_q3_n6.json if strictly larger
python3 qgap_color.py 3 5 30 12        # chromatic attempts for (3,5), k = 12.. with 30 s per k
```
Files: `qgap_core.py` (graph, syndromes, B&B, local search), `qgap_lp.py` (exact LP + dual certificate),
`qgap_color.py` (exact k-colourability), `qgap_ls.py`, `run_qgap.py`, `ls_code_q{3,4}_n*.json`.
Note: the `q = 2` rows in the JSON use the q-ary Tenengolts definition (2n cosets), not VT; they are sanity rows only.
