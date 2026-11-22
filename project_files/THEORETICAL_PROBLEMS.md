# THEORETICAL_PROBLEMS.md
## The theoretical problems of this session, stated precisely

_Companion to `slcodes.tex`. Each problem is stated self-contained with status,
what is known, and the concrete attack surface. Notation: Σ_q alphabet of size
q (q=4 for DNA); d_L = Levenshtein (edit) distance; d_SL = sequence-Levenshtein
distance (edit distance with free truncation at either string's end,
Buschmann–Bystrykh 2013); E_t(w) = {x : d_L(w,x) ≤ t}._

---

## P0. The framing problem (solved this session, t=1 regime)

**The windowed edit channel.** A barcode w ∈ Σ_q^n is transmitted as the prefix
of w·z with adversarial infinite context z. The channel applies ≤ t edits to
the barcode portion, producing x; the decoder observes only the first n symbols
of x·z. The read ball is
    B_t(w) = { win_n(x·z) : d_L(w,x) ≤ t, z ∈ Σ^ℕ } ⊆ Σ^n.

**Theorem (exact decodability; proved).** C ⊆ Σ^n admits a zero-error decoder
iff the read balls {B_t(w)}_{w∈C} are pairwise disjoint. No metric axioms used.

**Theorem (SL insufficiency; proved by witness).** d_SL ≥ 2t+1 does NOT imply
ball disjointness. Witness (q=4, n=5, t=1): AACAC and ACGAA have d_SL = 3, yet
one insertion into each yields the identical window AACGA. 7,716 violating
pairs at n=5.

**Proposition (full-read criterion; proved).** For the decoder that sees the
entire read, codewords u ≠ v are ambiguous iff ∃ x_u ∈ E_t(u), x_v ∈ E_t(v)
with one a prefix of the other. Verified: at q=4, t=1, n=5, zero of the
356,238 pairs with d_SL ≥ 3 are prefix-compatible, so the BB rule is sound for
the BB decoder in that regime. The failure of the SL rule is a decoder
mismatch, not an error in BB's simulations.

---

## P1. Necessity conjecture (OPEN — the paper's one unproven load-bearing-adjacent claim)

**Conjecture.** For all q, n, t: B_t(u) ∩ B_t(v) = ∅ ⇒ d_SL(u,v) ≥ 2t+1.
Equivalently, the ball-intersection graph contains the d_SL ≤ 2t graph.

Status: verified exhaustively at q=4, t=1, n ≤ 5 (zero violations). The paper
is structured so nothing depends on it, but proving it would make the ball
criterion a strict refinement of SL in general.

Attack: from d_SL(u,v) ≤ 2t, take an optimal SL alignment; split its ≤ 2t
operations into ≤ t on each side meeting at an intermediate string; show the
truncation discount of d_SL can be realized by the window's truncation/context
semantics on both sides. The subtlety is that the free truncation in d_SL is
one-shot and end-anchored while the window's truncation depends on the length
of the corrupted barcode. A careful case split on the intermediate string's
length vs n should close it. Verify at n = 6, 7 and t = 2 computationally
before investing in the proof.

## P2. Exact windowed sufficiency vs Clarke–Ferreira (OPEN, novelty-critical)

**Known (Clarke–Ferreira 2004; verified here at q=4, t=1, n ≤ 7):**
d_L ≥ 2t+3 (t=1: d_L ≥ 5) is sufficient for windowed decodability; the
falsification ladder shows both slack units are necessary against the
sufficient-condition family we tested (single-edit prefix codes and d_L ≥ 4
both fail).

**Open questions:**
(a) General-t sufficiency: is d_L ≥ 4t+1 windowed-safe for all t (CF assert
    the pattern; verify t=2 computationally, then prove)? The proof shape from
    the ladder: ≤ t edits per side + 1 context wildcard per side + truncation
    discount per side ⇒ total distance budget ≤ 2t+2 per... (formalize; the
    double-counting of the two boundary discounts is the crux).
(b) NOVELTY CHECK REQUIRED: does CF's "Levenshtein decoding distance" (their
    modified distance for fixed windows, full text paywalled) coincide with,
    or merely lower-bound, the exact ball criterion? If it is exact, our
    Theorem 1 is a rediscovery in a general-alphabet, metric-free form and the
    paper's novelty rests on the SL refutation + certified optima + constrained
    results (still sufficient, but the framing must change).

## P3. The three-tier gap (OPEN, quantitative)

Let α_ball(n) = max windowed-decodable code, α_SL(n) = max code with pairwise
d_SL ≥ 2t+1, A_CF(n) = max code with pairwise d_L ≥ 2t+3.

Known at q=4, t=1: A_CF ≤ α_ball ≤ α_SL; at n=4 α_ball = α_SL (5 constrained /
6 unconstrained, certified); at n=5 greedy-CF = 4 < α_ball = 6.

**Open:** (a) Is α_ball = α_SL for all parameters (i.e., does the SL rule fail
only for particular codes, never at the optimum)? A certified separation at
some finite n, or a proof of coincidence, would be a satisfying theorem either
way. (b) Asymptotics of α_ball/A_CF and α_SL/α_ball as n → ∞. (c) Exact
α_ball at n = 6–16, q = 4, with GC/homopolymer constraints — the practical
whitelist table; needs MILP with symmetry breaking (automorphisms: reversal
does NOT act on the windowed channel — position asymmetry — so only alphabet
permutations, order 4! = 24, are available).

## P4. Constrained capacity constants (OPEN, t=1 partially solved)

**Solved (this session):** for single-indel codes over S_q(n,h) (max
homopolymer run ≤ h):
    |S_q(n,h)|/(qn)  ≤  max|C|  ≤  (h/n)·|S_q(n−1, 2h)|,
i.e., Θ(|S|/n) with explicit constants (Tenengolts pigeonhole below; packing
via ball-size = runs ≥ ⌈n/h⌉ and the run-merge lemma D_1(S(n,h)) ⊆ S(n−1,2h)
above; run-merge tight at a^h b a^h).

**Open:** (a) close the constant-factor gap (the ratio involves
λ_{q,2h}/λ_{q,h} spectral radii of the run transfer matrices); (b) t ≥ 2:
constrained deletion balls have no run formula — find the correct combinatorial
statistic replacing r(x) (candidate: number of distinct t-run-interval
selections, needs its own merge lemma); (c) GC-content windows: same program,
composition-shift lemma replaces run-merge.

## P5. The classical asymptotic gap (OPEN, decades-old; scoped, not attempted)

For binary t-deletion codes, upper bounds give redundancy ≥ t·log₂n − O(1)
(size ≲ 2ⁿ/nᵗ), best constructions give ~2t·log₂n (size ~2ⁿ/n²ᵗ up to logs).
Which exponent is right is open even for t = 2.

**This session's contribution is a scoping result:** all analytic bounds in
the sphere-packing family (Levenshtein, Kulkarni–Kiyavash, Cullina–Kiyavash,
Fazeli–Vardy–Yaakobi generalized sphere packing) are dual-feasible points of
one fractional-matching LP; we computed that LP exactly and showed (i)
maximal-clique + exact odd-cycle strengthening moves it < 0.1%, and (ii) its
integrality gap vs certified optima grows for t = 2 (1.14 → 1.18 → 1.17 →
≥ 1.28 at n = 7..10) while staying ~1.0 for t = 1. **Conclusion: the missing
nᵗ factor cannot come from any ball-weighting/packing argument.** Candidate
fundamentally different tools, in decreasing plausibility: hypergraph
containers / supersaturation on pairs sharing supersequences (second-moment
information the LP cannot express); SOS/Lovász-theta level with a valid
symmetrized relaxation (obstacle: the conflict graph's automorphism group is
tiny, order 4, so no Delsarte collapse); a coherent-configuration refinement
of the deletion graph (a Delsarte theory for the edit metric — open program).
Decisive cheap experiment not yet run: compute ϑ at n = 9, 10 for t = 2; if
ϑ ≈ OPT the SDP hierarchy is the right tool, if ϑ ≈ LP even SOS is stuck.

## P6. Audit problems (empirical, publication-blocking)

(a) Hawkins et al. (PNAS 2018) FREE-divergence lists: are their published
    barcode sets ball-disjoint at their window lengths? (Their decode may be
    full-read-like and sound; do not prejudge.)
(b) DNABarcodes-generated SL sets at standard parameters (n = 8–12, d_SL = 3
    and 5): count silently-undecodable pairs under window semantics. This
    number is the impact statement of the applied paper.

---

## Dependency map

P1 independent. P2(b) gates the *framing* of everything. P3(c) is the applied
deliverable and needs only engineering. P4(b) is the hardest theory here short
of P5. P5 is a separate research program; do not couple the paper to it.
