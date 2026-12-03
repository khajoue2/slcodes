"""Independent pure-Python 3.12 stdlib referee verifier for ball_n6 (q=4, n=6, t=1).

Zero code shared with ball_n6/ (does not import ball_n6/common.py or check_theta_certificate.py).
Rebuilds the fixed-window read ball B_1(w) from the channel definition, cross-checks against
both new_checks_2026-11-21/slcode.py and src/slcodes_lib.py, verifies S_4 equivariance and
non-automorphism of string reversal, verifies the unconstrained (44) and h<=2 (37) codebooks,
and independently certifies both Schrijver theta' SDP upper-bound certificates (62 and 54).

Mathematical method for PSD certification (independent of Young symmetrizers):
- Constructs explicit rational W_lambda-orthogonal irreducible representations rho_lambda of S_4
  for all 5 irreps (triv, sign, two, std, std_sign) — in particular, signed-permutation integer
  orthogonal matrices (Hadamard basis of zero-sum Q^4) for std and std_sign, and rational
  diag(2,6)-orthogonal matrices on pairings for two.
- Verifies in exact Fraction arithmetic:
    (1) rho_lambda is a group homomorphism,
    (2) rho_lambda(g)^T W_lambda rho_lambda(g) = W_lambda for all g in S_4,
    (3) the 24 matrix units e^(lambda)_{ab} = (d_lambda/24) sum_g rho_lambda(g^-1)_{ba} g
        satisfy e^(lambda)_{ab} e^(mu)_{cd} = delta_{lambda,mu} delta_{b,c} e^(lambda)_{ad}
        and sum_{lambda, a} e^(lambda)_{aa} = 1_{S_4} in Q[S_4].
- Consequently, the symmetric orthogonal projectors Pi^(lambda)_{aa} decompose R^N orthogonally
  into M-invariant subspaces, with all d_lambda copies of each irrep congruent (up to positive
  scalar W_{lambda,11}/W_{lambda,aa}) via Pi^(lambda)_{1a}. Thus M >= 0 iff M >= 0 on
  Im(Pi^(lambda)_{11}) for each of the 5 irreps.
- Selects an exact basis U_lambda of Im(Pi^(lambda)_{11}) via exact Fraction elimination
  (verifying sum_lambda d_lambda * dim(U_lambda) == N), forms the exact integer Gram matrix
  G_lambda = (1/24) U_lambda^T M U_lambda and exact norm matrix N_lambda = (1/24) U_lambda^T U_lambda,
  and certifies G_lambda - delta I >= 0 in exact integer arithmetic via rounded Cholesky L_int
  and exact Frobenius norm residual bound ||4^k (G_lambda - delta I) - L_int L_int^T||_F <= 4^k delta.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from fractions import Fraction
from operator import mul

HERE = os.path.dirname(os.path.abspath(__file__))
SWARM_DIR = os.path.dirname(os.path.dirname(HERE))
CHECKS_DIR = os.path.dirname(SWARM_DIR)
REPO_ROOT = os.path.dirname(CHECKS_DIR)
BALL_N6_DIR = os.path.join(SWARM_DIR, "ball_n6")

ALPHABET = "ACGT"
CHAR_TO_INT = {c: i for i, c in enumerate(ALPHABET)}


# ---------------------------------------------------------------------------
# 1. Channel primitives built from scratch + cross-check
# ---------------------------------------------------------------------------

def window_ball_t1(w: tuple[int, ...], q: int = 4) -> frozenset[tuple[int, ...]]:
    """Fixed-window read ball B_1(w): length-n prefix of x.z for d_L(w, x) <= 1, any z."""
    n = len(w)
    out = {w}
    # Substitutions (length stays n)
    for i in range(n):
        wi = w[i]
        pref = w[:i]
        suff = w[i + 1:]
        for a in range(q):
            if a != wi:
                out.add(pref + (a,) + suff)
    # Deletions (length n-1, pull in 1 arbitrary trailing symbol)
    for i in range(n):
        short = w[:i] + w[i + 1:]
        for a in range(q):
            out.add(short + (a,))
    # Insertions (length n+1, truncate last symbol to length n)
    for i in range(n + 1):
        pref = w[:i]
        suff = w[i:]
        for a in range(q):
            out.add((pref + (a,) + suff)[:n])
    return frozenset(out)


def max_homopolymer(w: tuple[int, ...]) -> int:
    if not w:
        return 0
    best = cur = 1
    for i in range(1, len(w)):
        if w[i] == w[i - 1]:
            cur += 1
            if cur > best:
                best = cur
        else:
            cur = 1
    return best


def cross_check_primitives(n: int = 6, q: int = 4) -> dict:
    """Cross-check from-scratch B_1 and max_run on all q^n words against slcode.py & slcodes_lib.py."""
    sys.path.insert(0, CHECKS_DIR)
    sys.path.insert(0, os.path.join(REPO_ROOT, "src"))
    import slcode
    import slcodes_lib

    mismatches_slcode = 0
    mismatches_lib = 0
    mismatches_run = 0
    all_words = list(itertools.product(range(q), repeat=n))
    for w in all_words:
        b0 = window_ball_t1(w, q)
        b1 = slcode.sl_ball(w, n)
        b2 = slcodes_lib.window_ball(w, 1, q)
        if b0 != b1:
            mismatches_slcode += 1
        if b0 != b2:
            mismatches_lib += 1
        r0 = max_homopolymer(w)
        if r0 != slcode.maxrun(w) or r0 != slcodes_lib.max_homopolymer_run(w):
            mismatches_run += 1

    ok = (mismatches_slcode == 0 and mismatches_lib == 0 and mismatches_run == 0)
    return {
        "words_checked": len(all_words),
        "mismatches_vs_slcode": mismatches_slcode,
        "mismatches_vs_slcodes_lib": mismatches_lib,
        "mismatches_max_run": mismatches_run,
        "ok": ok,
    }


# ---------------------------------------------------------------------------
# 2. Group S_4 & explicit rational W-orthogonal irreps
# ---------------------------------------------------------------------------

PERMS = list(itertools.permutations(range(4)))
PIDX = {p: i for i, p in enumerate(PERMS)}
NG = 24
MUL = [[PIDX[tuple(g[h[a]] for a in range(4))] for h in PERMS] for g in PERMS]
INV = [PIDX[tuple(sorted(range(4), key=lambda a: g[a]))] for g in PERMS]


def perm_sign(p: tuple[int, ...]) -> int:
    s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


def mat_mul_frac(A, B):
    m = len(A)
    k = len(B)
    n = len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)] for i in range(m)]


def mat_trans(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def build_and_verify_s4_irreps():
    """Construct 5 rational W-orthogonal irreps of S_4 and verify all Wedderburn identities in Q[S_4]."""
    # Hadamard basis of zero-sum Q^4: H^T H = 4 I_3
    H = [
        [1, 1, 1],
        [1, -1, -1],
        [-1, 1, -1],
        [-1, -1, 1],
    ]

    # Pairings of {0,1,2,3} for 2D irrep via S_4 -> S_3
    pairings = [
        frozenset({frozenset({0, 1}), frozenset({2, 3})}),
        frozenset({frozenset({0, 2}), frozenset({1, 3})}),
        frozenset({frozenset({0, 3}), frozenset({1, 2})}),
    ]
    # Orthogonal basis of zero-sum Q^3: B2^T B2 = diag(2, 6)
    B2 = [
        [1, 1],
        [-1, 1],
        [0, -2],
    ]
    W2_diag = [2, 6]

    irreps = {}
    weights = {
        "triv": [1],
        "sign": [1],
        "two": [2, 6],
        "std": [1, 1, 1],
        "std_sign": [1, 1, 1],
    }

    triv_mats, sign_mats, two_mats, std_mats, std_sign_mats = [], [], [], [], []
    for p in PERMS:
        s = perm_sign(p)
        triv_mats.append([[Fraction(1)]])
        sign_mats.append([[Fraction(s)]])

        # 3D standard: rho_std(p)[a][b] = (1/4) sum_i H[p[i]][a] * H[i][b]
        #Wait: P_p e_i = e_{p[i]}, so (P_p H)_{r, b} = H[p^-1(r)][b], thus (H^T P_p H)_{a, b} = sum_i H[p[i]][a] * H[i][b]
        M3 = []
        for a in range(3):
            row = []
            for b in range(3):
                val = sum(H[p[i]][a] * H[i][b] for i in range(4))
                assert val % 4 == 0
                row.append(Fraction(val // 4))
            M3.append(row)
        std_mats.append(M3)
        std_sign_mats.append([[Fraction(s) * x for x in row] for row in M3])

        # 2D irrep via pairings
        img = [pairings.index(frozenset(frozenset(p[x] for x in blk) for blk in pr)) for pr in pairings]
        M2 = []
        for a in range(2):
            row = []
            for b in range(2):
                val = sum(B2[img[i]][a] * B2[i][b] for i in range(3))
                row.append(Fraction(val, W2_diag[a]))
            M2.append(row)
        two_mats.append(M2)

    irreps = {
        "triv": triv_mats,
        "sign": sign_mats,
        "two": two_mats,
        "std": std_mats,
        "std_sign": std_sign_mats,
    }

    # Verify (1) homomorphism, (2) W-orthogonality
    for nm, mats in irreps.items():
        d = len(weights[nm])
        W = [[Fraction(weights[nm][i]) if i == j else Fraction(0) for j in range(d)] for i in range(d)]
        for g in range(NG):
            Dg = mats[g]
            if mat_mul_frac(mat_mul_frac(mat_trans(Dg), W), Dg) != W:
                raise AssertionError(f"W-orthogonality failed for {nm} at g={g}")
            for h in range(NG):
                if mat_mul_frac(Dg, mats[h]) != mats[MUL[g][h]]:
                    raise AssertionError(f"Homomorphism failed for {nm} at ({g}, {h})")

    # Build all 24 matrix units e^(lambda)_{ab} in Q[S_4]:
    #   e^(lambda)_{ab} = (d_lambda / 24) * sum_g rho_lambda(g^-1)_{ba} * g
    # Verify exact multiplication table and partition of unity sum_{lambda, a} e^(lambda)_{aa} = 1_G.
    units = {}
    for nm, mats in irreps.items():
        d = len(weights[nm])
        for a in range(d):
            for b in range(d):
                vec = [Fraction(d, NG) * mats[INV[g]][b][a] for g in range(NG)]
                units[(nm, a, b)] = vec

    def alg_mul(u, v):
        out = [Fraction(0)] * NG
        for g in range(NG):
            ug = u[g]
            if ug:
                mg = MUL[g]
                for h in range(NG):
                    vh = v[h]
                    if vh:
                        out[mg[h]] += ug * vh
        return out

    unit_keys = list(units.keys())
    assert len(unit_keys) == NG
    for k1 in unit_keys:
        nm1, a, b = k1
        u1 = units[k1]
        for k2 in unit_keys:
            nm2, c, d_idx = k2
            prod = alg_mul(u1, units[k2])
            if nm1 == nm2 and b == c:
                expected = units[(nm1, a, d_idx)]
            else:
                expected = [Fraction(0)] * NG
            if prod != expected:
                raise AssertionError(f"Matrix unit multiplication failed for {k1} * {k2}")

    # Partition of unity
    id_sum = [Fraction(0)] * NG
    for nm, Wd in weights.items():
        for a in range(len(Wd)):
            u = units[(nm, a, a)]
            for g in range(NG):
                id_sum[g] += u[g]
    expected_id = [Fraction(1) if g == 0 else Fraction(0) for g in range(NG)]
    if id_sum != expected_id:
        raise AssertionError("Matrix units do not sum to 1_G")

    # Extract integer coefficients c_lambda[g] = 24 * (e^(lambda)_{00})[g] = d_lambda * rho_lambda(g)[0][0]
    proj_coeffs = {}
    for nm, Wd in weights.items():
        u00 = units[(nm, 0, 0)]
        c_int = []
        for g in range(NG):
            val = u00[g] * NG
            assert val.denominator == 1, f"Non-integer 24*e_00 for {nm}"
            c_int.append(int(val.numerator))
        # Also verify symmetry c_int[g] == c_int[g^-1]
        for g in range(NG):
            assert c_int[g] == c_int[INV[g]]
        proj_coeffs[nm] = (len(Wd), c_int)

    return proj_coeffs


# ---------------------------------------------------------------------------
# 3. Graph symmetry & codebook checks
# ---------------------------------------------------------------------------

def verify_symmetries(n: int = 6, q: int = 4) -> dict:
    """Verify all 24 permutations in S_4 are automorphisms of B_1 and max_run; reversal is not."""
    words = list(itertools.product(range(q), repeat=n))
    idx = {w: i for i, w in enumerate(words)}
    balls = [window_ball_t1(w, q) for w in words]

    # Verify all 24 S_4 permutations satisfy B_1(g w) = g B_1(w) and max_run(g w) = max_run(w)
    s4_aut_count = 0
    for p in PERMS:
        ok = True
        for i, w in enumerate(words):
            gw = tuple(p[a] for a in w)
            img_ball = frozenset(tuple(p[a] for a in y) for y in balls[i])
            if img_ball != balls[idx[gw]] or max_homopolymer(gw) != max_homopolymer(w):
                ok = False
                break
        if ok:
            s4_aut_count += 1

    # Verify reversal is NOT an automorphism (find explicit counterexample witness)
    rev_witness = None
    for i, w in enumerate(words):
        rw = w[::-1]
        rev_ball = frozenset(y[::-1] for y in balls[i])
        if rev_ball != balls[idx[rw]]:
            # Find a pair (u, v) whose conflict status flips under reversal
            for j, v in enumerate(words):
                if j <= i:
                    continue
                c1 = not balls[i].isdisjoint(balls[j])
                c2 = not balls[idx[rw]].isdisjoint(balls[idx[v[::-1]]])
                if c1 != c2:
                    rev_witness = {
                        "u": "".join(ALPHABET[a] for a in w),
                        "v": "".join(ALPHABET[a] for a in v),
                        "conflict_uv": c1,
                        "conflict_rev_uv": c2,
                    }
                    break
        if rev_witness is not None:
            break

    return {
        "s4_automorphisms_verified": s4_aut_count,
        "s4_total": NG,
        "all_s4_valid": s4_aut_count == NG,
        "reversal_is_automorphism": rev_witness is None,
        "reversal_non_automorphism_witness": rev_witness,
    }


def verify_codebook(path: str, max_h: int | None) -> dict:
    """Independently verify a DNA length-6 t=1 codebook against from-scratch B_1."""
    with open(path) as f:
        data = json.load(f)
    cb = data["codebook"]
    claimed = data.get("lower_bound")
    n = 6

    valid_chars = all(isinstance(s, str) and len(s) == n and all(c in CHAR_TO_INT for c in s) for s in cb)
    distinct = (len(set(cb)) == len(cb))
    words = [tuple(CHAR_TO_INT[c] for c in s) for s in cb] if valid_chars else []
    runs = [max_homopolymer(w) for w in words]
    max_run_obs = max(runs) if runs else 0
    run_ok = (max_h is None) or (max_run_obs <= max_h)

    balls = [window_ball_t1(w, 4) for w in words]
    collisions = 0
    pair_checks = 0
    for i in range(len(words)):
        bi = balls[i]
        for j in range(i + 1, len(words)):
            pair_checks += 1
            if not bi.isdisjoint(balls[j]):
                collisions += 1

    sum_ball_sizes = sum(len(b) for b in balls)
    union_ball_size = len(set().union(*balls)) if balls else 0
    disjoint_by_union = (sum_ball_sizes == union_ball_size)

    # Also cross-check via src/slcodes_lib.validate_code
    sys.path.insert(0, os.path.join(REPO_ROOT, "src"))
    import slcodes_lib
    val = slcodes_lib.validate_code(cb, t=1, q=4, mode="windowed", max_run=max_h)

    ok = (
        valid_chars
        and distinct
        and run_ok
        and collisions == 0
        and disjoint_by_union
        and (claimed is None or len(cb) == claimed)
        and bool(val.get("valid"))
    )
    return {
        "file": os.path.relpath(path, SWARM_DIR),
        "max_h": max_h,
        "claimed_size": claimed,
        "verified_size": len(cb),
        "all_length_6_ACGT": valid_chars,
        "all_distinct": distinct,
        "max_run_observed": max_run_obs,
        "run_constraint_ok": run_ok,
        "pairs_checked": pair_checks,
        "collisions": collisions,
        "sum_ball_sizes": sum_ball_sizes,
        "union_ball_size": union_ball_size,
        "disjoint_by_union_identity": disjoint_by_union,
        "slcodes_lib_valid": bool(val.get("valid")),
        "ok": ok,
    }


# ---------------------------------------------------------------------------
# 4. Independent Schrijver theta' certificate verification
# ---------------------------------------------------------------------------

def select_projector_basis(c_int: list[int], stab: tuple[int, ...]) -> list[int]:
    """Select indices h in S_4 so vectors (24 Pi_00) delta_{h r} form a Q-basis of Pi_00 Q[orbit]."""
    stab_set = set(stab)
    coset = [min(MUL[k][s] for s in stab_set) for k in range(NG)]
    pts = sorted(set(coset))
    pos = {p: i for i, p in enumerate(pts)}
    ncols = len(pts)

    pivots: dict[int, list[Fraction]] = {}
    chosen: list[int] = []
    for h in range(NG):
        v = [Fraction(0)] * ncols
        for g in range(NG):
            cg = c_int[g]
            if cg:
                v[pos[coset[MUL[g][h]]]] += cg
        for col in range(ncols):
            vc = v[col]
            if vc == 0:
                continue
            if col in pivots:
                brow = pivots[col]
                v = [x - vc * y for x, y in zip(v, brow)]
            else:
                pivots[col] = [x / vc for x in v]
                chosen.append(h)
                break
    return chosen


def certify_gram_block_exact(G: list[list[int]], kbits: int = 32) -> dict:
    """Certify G is strictly positive definite in exact integer arithmetic.

    Given symmetric integer matrix G (stored as lower-triangular rows G[i][0..i]),
    pick shift delta = 2^db > 0, compute a float64 Cholesky guess L for G - delta*I,
    round L_int = round(2^kbits * L), and compute the EXACT integer residual:
        R = 4^kbits * (G - delta * I) - L_int L_int^T.
    By Weyl's inequality, if ||R||_F < 4^kbits * delta, then:
        lambda_min(G) >= delta - ||R||_F / 4^kbits > 0.
    """
    m = len(G)
    if m == 0:
        return {"ok": True, "size": 0, "delta": 0, "lam_min_lower_bound": 0.0}

    # Try decreasing delta_bits starting from large margin down to 0 so we get a strong certified lower bound
    # First estimate min diagonal to bound sensible delta range
    min_diag = min(G[i][i] for i in range(m))
    # Try descending powers of 2 to maximize certified margin while staying well within float Cholesky stability
    candidates = [db for db in (20, 18, 16, 15, 14, 13, 12, 10, 8, 6, 4, 2, 0) if (1 << db) < min_diag]
    if not candidates:
        candidates = [0]

    for db in candidates:
        delta = 1 << db
        L: list[list[float]] = []
        ok_chol = True
        for i in range(m):
            Gi = G[i]
            Li: list[float] = []
            for j in range(i):
                Lj = L[j]
                Li.append((Gi[j] - math.sumprod(Li, Lj[:j])) / Lj[j])
            s = Gi[i] - delta - math.sumprod(Li, Li)
            if not (s > 0.0):
                ok_chol = False
                break
            Li.append(math.sqrt(s))
            L.append(Li)
        if not ok_chol:
            continue

        sc = float(1 << kbits)
        Lint = [[int(round(x * sc)) for x in row] for row in L]
        four_k = 1 << (2 * kbits)
        fro2 = 0
        for i in range(m):
            Gi = G[i]
            Li = Lint[i]
            for j in range(i):
                r = Gi[j] * four_k - sum(map(mul, Li, Lint[j]))
                fro2 += 2 * r * r
            r = (Gi[i] - delta) * four_k - sum(map(mul, Li, Li))
            fro2 += r * r

        rhs = delta * four_k
        if fro2 < rhs * rhs:
            fro_norm_scaled = math.isqrt(fro2) + 1  # strict integer upper bound on ||R||_F
            res_float = math.sqrt(fro2) / four_k
            lam_lb = delta - res_float
            safety = (rhs / math.sqrt(fro2)) if fro2 > 0 else float("inf")
            return {
                "ok": True,
                "size": m,
                "kbits": kbits,
                "delta_bits": db,
                "delta": delta,
                "residual_fro2_exact_digits": len(str(fro2)),
                "residual_fro_over_4k": res_float,
                "residual_fro_strict_lt_delta": fro_norm_scaled < rhs,
                "safety_ratio_delta_over_res": safety,
                "gram_lam_min_certified_lb": lam_lb,
            }

    return {"ok": False, "size": m}


def verify_theta_certificate(path: str, proj_coeffs: dict) -> dict:
    """Independently verify a Schrijver theta' certificate JSON from scratch."""
    t0 = time.perf_counter()
    with open(path) as f:
        cert = json.load(f)

    prob = cert["problem"]
    q, n, t_err, max_h = prob["q"], prob["n"], prob["t"], prob["max_h"]
    assert (q, n, t_err) == (4, 6, 1), f"Unexpected problem params: {prob}"
    assert not cert.get("cond_terms"), "Unexpected cond_terms in pure theta' certificate"
    assert not cert.get("row_terms"), "Unexpected row_terms in pure theta' certificate"

    Sc = cert["scale"]
    D = cert["D"]
    assert isinstance(Sc, int) and Sc > 0
    assert isinstance(D, int)

    # Rebuild vertex set & balls from scratch
    words = [w for w in itertools.product(range(4), repeat=n) if max_h is None or max_homopolymer(w) <= max_h]
    N = len(words)
    assert prob.get("num_words") in (None, N), f"num_words mismatch: {prob.get('num_words')} vs {N}"
    widx = {w: i for i, w in enumerate(words)}
    balls = [window_ball_t1(w, 4) for w in words]

    # S_4 action and orbits
    gact = [[widx[tuple(p[a] for a in w)] for w in words] for p in PERMS]
    orb_of = [-1] * N
    reps: list[int] = []
    for i in range(N):
        if orb_of[i] < 0:
            oid = len(reps)
            reps.append(i)
            for g in range(NG):
                orb_of[gact[g][i]] = oid
    n_orb = len(reps)
    rep_pos = {r: o for o, r in enumerate(reps)}
    stabs = [tuple(g for g in range(NG) if gact[g][r] == r) for r in reps]

    # Build full conflict adjacency for representative rows directly via window buckets
    by_win: dict[tuple[int, ...], list[int]] = {}
    for i, b in enumerate(balls):
        for y in b:
            by_win.setdefault(y, []).append(i)
    rep_adj: list[set[int]] = [set() for _ in range(n_orb)]
    for lst in by_win.values():
        for u in lst:
            o = rep_pos.get(u)
            if o is not None:
                rep_adj[o].update(lst)
    for o, r in enumerate(reps):
        rep_adj[o].discard(r)

    # Expand listed entries under S_4 and transposition into representative rows
    # Store off_rep[o][y] = off(reps[o], y) for y != reps[o]
    off_rep: list[dict[int, int]] = [{} for _ in range(n_orb)]
    inconsistent_entries = 0
    n_pos_entries = 0
    n_neg_entries = 0
    n_zero_entries = 0
    for ent in cert["entries"]:
        i, j, z = ent
        if not (isinstance(i, int) and isinstance(j, int) and isinstance(z, int)):
            raise AssertionError(f"Non-integer entry {ent}")
        if not (0 <= i < N and 0 <= j < N and i != j):
            raise AssertionError(f"Out-of-range or diagonal entry {ent}")
        if z > 0:
            n_pos_entries += 1
        elif z < 0:
            n_neg_entries += 1
        else:
            n_zero_entries += 1

        for g in range(NG):
            x = gact[g][i]
            y = gact[g][j]
            ox = rep_pos.get(x)
            if ox is not None:
                prev = off_rep[ox].setdefault(y, z)
                if prev != z:
                    inconsistent_entries += 1
            oy = rep_pos.get(y)
            if oy is not None:
                prev = off_rep[oy].setdefault(x, z)
                if prev != z:
                    inconsistent_entries += 1

    assert inconsistent_entries == 0, f"Inconsistent orbit offsets: {inconsistent_entries}"

    # Check EVERY non-edge inequality explicitly on all representative rows (covers all N*(N-1) ordered pairs
    # by S_4 equivariance, with ZERO skipped pairs!) AND double-check symmetry M[r_o, g r_p] == M[r_p, g^-1 r_o].
    rep_pairs_total = 0
    rep_edges = 0
    rep_nonedges = 0
    nonedge_violations = 0
    max_off_on_nonedge = -10**30
    min_off_on_nonedge = 10**30
    max_off_on_edge = -10**30
    total_ordered_edges = 0
    total_ordered_nonedges = 0

    for o, r in enumerate(reps):
        orb_size = NG // len(stabs[o])
        adj_o = rep_adj[o]
        off_o = off_rep[o]
        for y in range(N):
            if y == r:
                continue
            rep_pairs_total += 1
            z = off_o.get(y, 0)
            if y in adj_o:
                rep_edges += 1
                total_ordered_edges += orb_size
                if z > max_off_on_edge:
                    max_off_on_edge = z
            else:
                rep_nonedges += 1
                total_ordered_nonedges += orb_size
                if z > max_off_on_nonedge:
                    max_off_on_nonedge = z
                if z < min_off_on_nonedge:
                    min_off_on_nonedge = z
                if z > 0:
                    nonedge_violations += 1

    assert nonedge_violations == 0, f"Non-edge inequality violated {nonedge_violations} times!"
    assert total_ordered_edges + total_ordered_nonedges == N * (N - 1)
    assert total_ordered_edges % 2 == 0

    # Build f[o][p][k] = M[rep_o, g_k(rep_p)] and verify exact symmetry f[o][p][k] == f[p][o][k^-1]
    f = []
    for o, ro in enumerate(reps):
        off_o = off_rep[o]
        row = []
        for p, rp in enumerate(reps):
            vals = []
            for k in range(NG):
                y = gact[k][rp]
                if y == ro:
                    vals.append(D)
                else:
                    vals.append(-Sc + off_o.get(y, 0))
            row.append(vals)
        f.append(row)

    sym_violations = 0
    for o in range(n_orb):
        for p in range(n_orb):
            for k in range(NG):
                if f[o][p][k] != f[p][o][INV[k]]:
                    sym_violations += 1
    assert sym_violations == 0, f"Matrix symmetry violations: {sym_violations}"

    t_expand = time.perf_counter()

    # Build exact integer Gram blocks G_lambda = (1/24) U_lambda^T M U_lambda and certify each PSD
    blocks_report = {}
    total_dim_check = 0
    all_blocks_ok = True
    global_M_lam_min_lb = float("inf")

    for nm, (d_irrep, c_int) in proj_coeffs.items():
        tb = time.perf_counter()
        # Choose basis (o, h) for Im(Pi^(lambda)_00)
        hsel_cache = {st: select_projector_basis(c_int, st) for st in set(stabs)}
        basis = [(o, h) for o in range(n_orb) for h in hsel_cache[stabs[o]]]
        m = len(basis)
        total_dim_check += d_irrep * m

        # Precompute exact non-zero support of c_int and transformed indices
        nz = [(k, c_int[k]) for k in range(NG) if c_int[k] != 0]

        # Build lower-triangular exact integer Gram matrix G[a][b] = sum_k c_int[k] f[oa][ob][ha^-1 k hb]
        # and exact norm matrix N_mat[a][b] (same formula with M = I_N) to bound lambda_max(N_mat)
        # Note: N_mat is block-diagonal across orbits (zero when oa != ob)!
        # Compute max row-sum of |N_mat| via Gershgorin to upper-bound lambda_max(N_mat)
        max_norm_row_sum = 0
        # Precompute index map idx_map[(ha, hb)] = list of (h_inv_k_h2, c_k)
        # Better: group by (ha, hb) pairs appearing in basis
        uniq_h = sorted({h for _, h in basis})
        pair_terms: dict[tuple[int, int], list[tuple[int, int]]] = {}
        for ha in uniq_h:
            ha_inv = INV[ha]
            for hb in uniq_h:
                # Aggregate duplicate k' = ha^-1 k hb if any (they are distinct since k varies over S_4)
                pair_terms[(ha, hb)] = [(MUL[MUL[ha_inv][k]][hb], ck) for k, ck in nz]

        # Compute exact Gershgorin upper bound on lambda_max(N_mat) per orbit
        for o in range(n_orb):
            hs = hsel_cache[stabs[o]]
            st_set = set(stabs[o])
            for ha in hs:
                rsum = 0
                for hb in hs:
                    val = 0
                    for idx_k, ck in pair_terms[(ha, hb)]:
                        if idx_k in st_set:
                            val += ck
                    rsum += abs(val)
                if rsum > max_norm_row_sum:
                    max_norm_row_sum = rsum

        G: list[list[int]] = []
        for a in range(m):
            oa, ha = basis[a]
            fa = f[oa]
            row_G = []
            for b in range(a + 1):
                ob, hb = basis[b]
                fab = fa[ob]
                s = 0
                for idx_k, ck in pair_terms[(ha, hb)]:
                    s += ck * fab[idx_k]
                row_G.append(s)
            G.append(row_G)

        res = certify_gram_block_exact(G, kbits=32)
        if not res["ok"]:
            all_blocks_ok = False
        else:
            # Since G = (1/24) U^T M U and N_mat = (1/24) U^T U with lambda_max(N_mat) <= max_norm_row_sum:
            # y^T M y / ||y||^2 = w^T G w / w^T N_mat w >= gram_lam_min_lb / max_norm_row_sum
            M_lb_block = res["gram_lam_min_certified_lb"] / max_norm_row_sum if max_norm_row_sum > 0 else 0.0
            res["norm_matrix_gershgorin_ub"] = max_norm_row_sum
            res["M_lam_min_certified_lb_block"] = M_lb_block
            if M_lb_block < global_M_lam_min_lb:
                global_M_lam_min_lb = M_lb_block
        res["irrep_dim"] = d_irrep
        res["seconds"] = round(time.perf_counter() - tb, 2)
        blocks_report[nm] = res

    dim_ok = (total_dim_check == N)
    exact_frac = Fraction(Sc + D, Sc)
    certified_ub = 1 + (D // Sc)
    claimed_ub = cert["upper_bound"]

    # Non-edge dual A_xy = -M_xy / S = 1 - off_xy / S >= 1
    min_A_on_nonedge = Fraction(Sc - max_off_on_nonedge, Sc)

    ok = (
        inconsistent_entries == 0
        and nonedge_violations == 0
        and sym_violations == 0
        and dim_ok
        and all_blocks_ok
        and certified_ub == claimed_ub
    )

    return {
        "file": os.path.relpath(path, SWARM_DIR),
        "max_h": max_h,
        "num_words": N,
        "num_orbits": n_orb,
        "undirected_edges": total_ordered_edges // 2,
        "undirected_nonedges": total_ordered_nonedges // 2,
        "entries_total": len(cert["entries"]),
        "entries_positive": n_pos_entries,
        "entries_negative": n_neg_entries,
        "entries_zero": n_zero_entries,
        "inconsistent_orbit_entries": inconsistent_entries,
        "symmetry_violations": sym_violations,
        "rep_pairs_checked": rep_pairs_total,
        "rep_edges": rep_edges,
        "rep_nonedges": rep_nonedges,
        "nonedge_violations": nonedge_violations,
        "max_off_on_nonedge": max_off_on_nonedge,
        "min_off_on_nonedge": min_off_on_nonedge,
        "max_off_on_edge": max_off_on_edge,
        "min_A_on_nonedge_exact": f"{min_A_on_nonedge.numerator}/{min_A_on_nonedge.denominator}",
        "min_A_on_nonedge_ge_1": min_A_on_nonedge >= 1,
        "scale": Sc,
        "D": D,
        "exact_bound_rational": f"{exact_frac.numerator}/{exact_frac.denominator}",
        "exact_bound_float": float(exact_frac),
        "certified_upper_bound": certified_ub,
        "claimed_upper_bound": claimed_ub,
        "total_irrep_dim_sum": total_dim_check,
        "dim_sum_equals_N": dim_ok,
        "all_blocks_psd_exact": all_blocks_ok,
        "M_lam_min_certified_lb_integer_units": global_M_lam_min_lb,
        "M_lam_min_certified_lb_over_scale": global_M_lam_min_lb / Sc,
        "blocks": blocks_report,
        "expand_seconds": round(t_expand - t0, 2),
        "total_seconds": round(time.perf_counter() - t0, 2),
        "ok": ok,
    }


def main():
    t_start = time.perf_counter()
    print("=== Independent Referee Verification: ball_n6 (pure Python 3.12 stdlib) ===")

    print("[1/5] Cross-checking from-scratch B_1 and max_run on all 4096 words...")
    prim = cross_check_primitives(6, 4)
    print(f"      words={prim['words_checked']} mismatches(slcode={prim['mismatches_vs_slcode']}, "
          f"slcodes_lib={prim['mismatches_vs_slcodes_lib']}, run={prim['mismatches_max_run']}) ok={prim['ok']}")
    assert prim["ok"]

    print("[2/5] Verifying S_4 automorphisms (all 24) and string-reversal non-automorphism...")
    sym = verify_symmetries(6, 4)
    print(f"      S_4 auts={sym['s4_automorphisms_verified']}/24 reversal_aut={sym['reversal_is_automorphism']} "
          f"witness={sym['reversal_non_automorphism_witness']}")
    assert sym["all_s4_valid"] and not sym["reversal_is_automorphism"]

    print("[3/5] Building & verifying S_4 rational W-orthogonal irreps and 24 Wedderburn matrix units in Q[S_4]...")
    proj_coeffs = build_and_verify_s4_irreps()
    print("      All 5 irreps, W-orthogonality, 576 matrix-unit products, and partition of unity VERIFIED exact.")

    print("[4/5] Verifying codebooks from scratch...")
    cb_unc = verify_codebook(os.path.join(BALL_N6_DIR, "code_lb_unc.json"), None)
    cb_h2_37 = verify_codebook(os.path.join(BALL_N6_DIR, "runs", "code_h2_37.json"), 2)
    cb_h2_36 = verify_codebook(os.path.join(BALL_N6_DIR, "code_lb_h2.json"), 2)
    for r in (cb_unc, cb_h2_37, cb_h2_36):
        print(f"      {r['file']}: size={r['verified_size']} max_run={r['max_run_observed']} "
              f"collisions={r['collisions']} union={r['union_ball_size']}/{r['sum_ball_sizes']} ok={r['ok']}")
        assert r["ok"]

    print("[5/5] Independently verifying Schrijver theta' SDP certificates...")
    cert_h2 = verify_theta_certificate(os.path.join(BALL_N6_DIR, "theta_runs", "cert_thetap_h2.json"), proj_coeffs)
    print(f"      h<=2: N={cert_h2['num_words']} edges={cert_h2['undirected_edges']} nonedges={cert_h2['undirected_nonedges']} "
          f"violations={cert_h2['nonedge_violations']} bound={cert_h2['exact_bound_float']:.8f} -> {cert_h2['certified_upper_bound']} "
          f"M_lam_min_lb={cert_h2['M_lam_min_certified_lb_integer_units']:.2f} ok={cert_h2['ok']} ({cert_h2['total_seconds']}s)")

    cert_unc = verify_theta_certificate(os.path.join(BALL_N6_DIR, "theta_runs", "cert_thetap_unc.json"), proj_coeffs)
    print(f"      unc : N={cert_unc['num_words']} edges={cert_unc['undirected_edges']} nonedges={cert_unc['undirected_nonedges']} "
          f"violations={cert_unc['nonedge_violations']} bound={cert_unc['exact_bound_float']:.8f} -> {cert_unc['certified_upper_bound']} "
          f"M_lam_min_lb={cert_unc['M_lam_min_certified_lb_integer_units']:.2f} ok={cert_unc['ok']} ({cert_unc['total_seconds']}s)")

    all_ok = (
        prim["ok"]
        and sym["all_s4_valid"]
        and (not sym["reversal_is_automorphism"])
        and cb_unc["ok"]
        and cb_h2_37["ok"]
        and cb_h2_36["ok"]
        and cert_h2["ok"]
        and cert_unc["ok"]
    )
    out = {
        "verifier": "referee/ball_n6/verify_ball_n6_theta.py (pure Python 3.12 stdlib, zero code shared with ball_n6/)",
        "primitives_cross_check": prim,
        "symmetries": sym,
        "s4_wedderburn_exact": {
            "irreps": {nm: {"dim": d, "projector_24e00_support_size": sum(1 for x in c if x != 0)}
                       for nm, (d, c) in proj_coeffs.items()},
            "homomorphism_and_W_orthogonality_verified": True,
            "matrix_unit_576_products_verified": True,
            "partition_of_unity_verified": True,
        },
        "codebooks": {
            "unconstrained_44": cb_unc,
            "h_le_2_37": cb_h2_37,
            "h_le_2_36_prior": cb_h2_36,
        },
        "theta_prime_certificates": {
            "unconstrained": cert_unc,
            "h_le_2": cert_h2,
        },
        "ALL_OK": all_ok,
        "total_elapsed_seconds": round(time.perf_counter() - t_start, 2),
    }

    out_path = os.path.join(HERE, "stdlib_verification_output.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL_OK = {all_ok}  total_elapsed = {out['total_elapsed_seconds']}s  wrote {out_path}")
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
