"""Complete verification & witness suite for constant terminal guards (t = 1 and t = 2).

Pure Python 3.12 stdlib (zero third-party dependencies, import-safe in <0.1s with zero stdout/stderr).
Reproduces all exhaustive checks, intermediate block-balance tests, closed-form counterexamples,
homopolymer boundary rules, and exact polynomial counts, saving machine-readable results to
`result_guard_characterization.json` in the same directory.
"""
from __future__ import annotations

import itertools
import json
import os
import random
import time
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

Word = Tuple[int, ...]
DNA_BASES = ("A", "C", "G", "T")


def word_to_str(w: Sequence[int], use_dna: bool = False) -> str:
    if use_dna:
        return "".join(DNA_BASES[c] for c in w)
    return "".join(str(c) for c in w)


def lev_int(a: Sequence[int], b: Sequence[int]) -> int:
    """Exact plain Levenshtein distance d_L(a, b) via Wagner-Fischer."""
    la, lb = len(a), len(b)
    prev = list(range(lb + 1))
    for i in range(1, la + 1):
        curr = [i] + [0] * lb
        ai = a[i - 1]
        for j in range(1, lb + 1):
            v = prev[j] + 1
            v2 = curr[j - 1] + 1
            if v2 < v:
                v = v2
            v3 = prev[j - 1] + (0 if ai == b[j - 1] else 1)
            if v3 < v:
                v = v3
            curr[j] = v
        prev = curr
    return prev[lb]


def dp_distances_int(a: Sequence[int], b: Sequence[int], t: int) -> Tuple[int, int, int]:
    """Compute (d_L(a, b), d_SL(a, b), d_box_t(a, b)) in a single Wagner-Fischer pass."""
    la, lb = len(a), len(b)
    i_lo = max(0, la - t)
    j_lo = max(0, lb - t)
    prev = list(range(lb + 1))
    min_last_col = prev[lb]
    min_box = min(prev[j_lo:]) if i_lo == 0 else la + lb

    for i in range(1, la + 1):
        curr = [i] + [0] * lb
        ai = a[i - 1]
        for j in range(1, lb + 1):
            v = prev[j] + 1
            v2 = curr[j - 1] + 1
            if v2 < v:
                v = v2
            v3 = prev[j - 1] + (0 if ai == b[j - 1] else 1)
            if v3 < v:
                v = v3
            curr[j] = v
        if curr[lb] < min_last_col:
            min_last_col = curr[lb]
        if i >= i_lo:
            rb = min(curr[j_lo:])
            if rb < min_box:
                min_box = rb
        prev = curr

    d_l = prev[lb]
    d_sl = min(min(prev), min_last_col)
    d_box = min(d_sl, min_box)
    return d_l, d_sl, d_box


def maxrun(w: Sequence[int]) -> int:
    """Maximum contiguous homopolymer run length in w."""
    if not w:
        return 0
    best = 1
    cur = 1
    for i in range(1, len(w)):
        if w[i] == w[i - 1]:
            cur += 1
            if cur > best:
                best = cur
        else:
            cur = 1
    return best


def trailing_run_of(w: Sequence[int], sym: int) -> int:
    """Length of the trailing run of `sym` at the right end of `w`."""
    cnt = 0
    idx = len(w) - 1
    while idx >= 0 and w[idx] == sym:
        cnt += 1
        idx -= 1
    return cnt


def canonical_form(w: Sequence[int]) -> Word:
    """S_q-canonical restricted-growth representative under alphabet permutations (NEVER reversal)."""
    mapping: Dict[int, int] = {}
    nxt = 0
    out: List[int] = []
    for c in w:
        if c not in mapping:
            mapping[c] = nxt
            nxt += 1
        out.append(mapping[c])
    return tuple(out)


def gen_rgs(length: int) -> List[Word]:
    """Generate all restricted-growth strings of `length` (Bell number B_length canonical S_q orbits)."""
    out: List[Word] = []

    def rec(prefix: Word, mx: int) -> None:
        if len(prefix) == length:
            out.append(prefix)
            return
        for c in range(mx + 2):
            rec(prefix + (c,), max(mx, c))

    rec((), -1)
    return out


def orbit_size_in_sigma_q(rgs: Word, q: int) -> int:
    """Number of strings in Sigma_q^L belonging to the S_q-orbit of canonical pattern `rgs`."""
    k = (max(rgs) + 1) if rgs else 0
    if k > q:
        return 0
    prod = 1
    for i in range(k):
        prod *= q - i
    return prod


def e1_ball_int(w: Word, q: int) -> Set[Word]:
    """Exact 1-edit ball E_1(w) in Sigma_q^*."""
    out: Set[Word] = {w}
    length = len(w)
    for i in range(length):
        out.add(w[:i] + w[i + 1:])
        for a in range(q):
            if a != w[i]:
                out.add(w[:i] + (a,) + w[i + 1:])
    for i in range(length + 1):
        for a in range(q):
            out.add(w[:i] + (a,) + w[i:])
    return out


def edit_ball_t(w: Word, q: int, t: int) -> Set[Word]:
    """Exact t-edit ball E_t(w) in Sigma_q^*."""
    cur: Set[Word] = {w}
    for _ in range(t):
        nxt: Set[Word] = set()
        for x in cur:
            nxt |= e1_ball_int(x, q)
        cur = nxt
    return cur


def brute_window_ball_t(w: Word, q: int, t: int) -> Set[Word]:
    """Physical fixed-window t-edit ball B_t(w) = {win_n(x . z) : x in E_t(w), z in Sigma_q^t}."""
    n = len(w)
    et = edit_ball_t(w, q, t)
    out: Set[Word] = set()
    for x in et:
        if len(x) >= n:
            out.add(x[:n])
        else:
            need = n - len(x)
            for z in itertools.product(range(q), repeat=need):
                out.add(x + z)
    return out


def window_ball_t1_q(w: Word, q: int) -> Set[Word]:
    """Direct O(q * n) physical read-ball B_1(w) over Sigma_q^n."""
    n = len(w)
    out: Set[Word] = {w}
    for i in range(n):
        for a in range(q):
            if a != w[i]:
                out.add(w[:i] + (a,) + w[i + 1:])
        base_del = w[:i] + w[i + 1:]
        for c in range(q):
            out.add(base_del + (c,))
        for a in range(q):
            out.add(w[:i] + (a,) + w[i : n - 1])
    return out


def window_overlap_dp_int(u: Sequence[int], v: Sequence[int], t: int) -> Tuple[bool, Optional[Word]]:
    """Exact O(n * t^3) alphabet-independent collision DP & witness reconstruction (Theorem E)."""
    n = len(u)
    assert len(v) == n
    if t == 0:
        return (True, tuple(u)) if tuple(u) == tuple(v) else (False, None)

    d_l, _, d_box = dp_distances_int(u, v, t)
    if d_l >= 4 * t + 1 or d_box >= 2 * t + 1:
        return False, None

    def relax_deletions(
        layer: Dict[Tuple[int, int, int], Tuple[int, Optional[Tuple[int, int, int, int]]]],
        r: int,
    ) -> Dict[Tuple[int, int, int], Tuple[int, Optional[Tuple[int, int, int, int]]]]:
        max_i = min(n, r + t)
        max_j = min(n, r + t)
        changed = True
        while changed:
            changed = False
            for (i, j, cu), (cv, _) in list(layer.items()):
                if i < max_i and cu + 1 <= t:
                    nk = (i + 1, j, cu + 1)
                    prev = layer.get(nk)
                    if prev is None or cv < prev[0]:
                        layer[nk] = (cv, (i, j, cu, -1))
                        changed = True
                if j < max_j and cv + 1 <= t:
                    nk = (i, j + 1, cu)
                    prev = layer.get(nk)
                    if prev is None or cv + 1 < prev[0]:
                        layer[nk] = (cv + 1, (i, j, cu, -1))
                        changed = True
        return layer

    layers: List[Dict[Tuple[int, int, int], Tuple[int, Optional[Tuple[int, int, int, int]]]]] = []
    cur_layer: Dict[Tuple[int, int, int], Tuple[int, Optional[Tuple[int, int, int, int]]]] = {
        (0, 0, 0): (0, None)
    }
    cur_layer = relax_deletions(cur_layer, 0)
    layers.append(cur_layer)

    for r in range(n):
        nxt_layer: Dict[Tuple[int, int, int], Tuple[int, Optional[Tuple[int, int, int, int]]]] = {}
        min_idx = max(0, r + 1 - t)
        max_idx = min(n, r + 1 + t)

        for (i, j, cu), (cv, _) in cur_layer.items():
            cands = [0]
            if i < n and u[i] not in cands:
                cands.append(u[i])
            if j < n and v[j] not in cands:
                cands.append(v[j])

            for ch in cands:
                u_moves: List[Tuple[int, int]] = []
                if i < n:
                    dc = 0 if u[i] == ch else 1
                    if cu + dc <= t and min_idx <= i + 1 <= max_idx:
                        u_moves.append((i + 1, cu + dc))
                    if cu + 1 <= t and min_idx <= i <= max_idx:
                        u_moves.append((i, cu + 1))
                else:
                    if min_idx <= n <= max_idx:
                        u_moves.append((n, cu))

                v_moves: List[Tuple[int, int]] = []
                if j < n:
                    dc = 0 if v[j] == ch else 1
                    if cv + dc <= t and min_idx <= j + 1 <= max_idx:
                        v_moves.append((j + 1, cv + dc))
                    if cv + 1 <= t and min_idx <= j <= max_idx:
                        v_moves.append((j, cv + 1))
                else:
                    if min_idx <= n <= max_idx:
                        v_moves.append((n, cv))

                for ni, ncu in u_moves:
                    for nj, ncv in v_moves:
                        nk = (ni, nj, ncu)
                        prev = nxt_layer.get(nk)
                        if prev is None or ncv < prev[0]:
                            nxt_layer[nk] = (ncv, (i, j, cu, ch))

        nxt_layer = relax_deletions(nxt_layer, r + 1)
        layers.append(nxt_layer)
        cur_layer = nxt_layer
        if not cur_layer:
            return False, None

    best_key = min(cur_layer.keys(), key=lambda k: (k[2] + cur_layer[k][0], k))
    chars: List[int] = []
    r = n
    key = best_key
    while r > 0 or key != (0, 0, 0):
        _, bp = layers[r][key]
        if bp is None:
            break
        pi, pj, pcu, ch = bp
        if ch >= 0:
            chars.append(ch)
            r -= 1
        key = (pi, pj, pcu)
    chars.reverse()
    return True, tuple(chars)


def self_shift_condition(g: Sequence[int], t: int) -> Tuple[bool, Optional[Tuple[int, int, int, int, int]]]:
    """Evaluate Lemma 2's row-m self-shift condition on guard `g` of length L >= 2t + 1."""
    length = len(g)
    if length < 2 * t + 1:
        return False, (length, 0, 2 * t, 0, 1)
    pairs = {(p, qp) for qp in range(length - t, length + 1) for p in range(qp, length + 1)}
    pairs |= {(length, qp) for qp in range(length - 2 * t, length + 1)}
    for p, qp in sorted(pairs):
        for sh in range(1, min(p, 2 * t) + 1):
            need = min(sh, 2 * t + 1 - sh)
            got = lev_int(g[:qp], g[sh:p])
            if got < need:
                return False, (p, qp, sh, got, need)
    return True, None


def is_valid_t1_L3_guard(g: Sequence[int]) -> bool:
    """Closed-form necessary & sufficient condition for L=3 universal guards at t=1: g_1 != g_3."""
    return len(g) == 3 and g[0] != g[2]


def is_valid_t2_L5_guard(g: Sequence[int]) -> bool:
    """Closed-form necessary & sufficient condition for L=5 universal guards at t=2 ((C1)-(C4))."""
    if len(g) != 5:
        return False
    g1, g2, g3, g4, g5 = g
    if g1 == g4 or g1 == g5:
        return False
    if g2 == g5:
        return False
    if g2 == g4 and (g3 == g1 or g3 == g5):
        return False
    if g2 == g3 == g4:
        return False
    return True


def closed_form_t1_counterexample(g: Word, q: int, m: int) -> Tuple[Word, Word, Word]:
    """Closed-form counterexample (x, y, p) for ANY invalid t=1 guard g (L in {1, 2} or L=3 with g_1=g_3)
    for ANY q >= 2 and ANY payload length m >= 3:
      - d_L(x, y) = 3, and
      - p in B_1(x . g) ∩ B_1(y . g).
    """
    assert m >= 3 and q >= 2
    length = len(g)
    assert length in (1, 2) or (length == 3 and g[0] == g[2])
    a = g[0]
    if length >= 2 and g[1] != a:
        b = g[1]
    else:
        b = next(c for c in range(q) if c != a)

    pad = (a,) * (m - 3)
    x = pad + (a, a, b)
    y = pad + (b, b, a)
    if all(ch == a for ch in g):
        # g = a^L (L = 1, 2, 3): delete one a from x.g + context a; sub first b->a in y.g
        p = pad + (a, b) + (a,) * (length + 1)
    elif length == 2:
        # g = a b (a != b): insert b after pad in x.ab (truncate b); delete first b in y.ab + context a
        p = pad + (b, a, a, b, a)
    else:
        # g = a b a (a != b): insert b after pad in x.aba (truncate a); delete first b in y.aba + context b
        p = pad + (b, a, a, b, a, b)
    return x, y, p


def verify_witness_pair(x: Word, y: Word, g: Word, p: Word, t: int) -> None:
    """Assert rigorously that d_L(x, y) >= 2t + 1 and p in B_t(x . g) ∩ B_t(y . g)."""
    assert len(x) == len(y)
    assert len(p) == len(x) + len(g)
    dl_xy = lev_int(x, y)
    assert dl_xy >= 2 * t + 1, f"d_L(x,y)={dl_xy} < {2*t+1}"
    _, dsl_ug, _ = dp_distances_int(x + g, p, t)
    _, dsl_vg, _ = dp_distances_int(y + g, p, t)
    assert dsl_ug <= t, f"d_SL(x.g, p)={dsl_ug} > {t}"
    assert dsl_vg <= t, f"d_SL(y.g, p)={dsl_vg} > {t}"


def verify_sq_symmetry_and_no_reversal() -> Dict[str, Any]:
    """Programmatically verify S_q permutation invariance on B_t / d_box_t and confirm reversal is NOT a symmetry."""
    q, n = 3, 4
    words = list(itertools.product(range(q), repeat=n))
    balls_t1 = {w: window_ball_t1_q(w, q) for w in words}
    for perm in itertools.permutations(range(q)):
        for w in words[:30]:
            pw = tuple(perm[c] for c in w)
            mapped_ball = {tuple(perm[c] for c in p) for p in balls_t1[w]}
            assert mapped_ball == balls_t1[pw]
    # Explicit witness that string reversal does NOT preserve B_1 disjointness / d_SL:
    u = (0, 0, 0, 1)
    v = (0, 2, 2, 0)
    ov_fwd = bool(window_ball_t1_q(u, 3) & window_ball_t1_q(v, 3))
    ov_rev = bool(window_ball_t1_q(u[::-1], 3) & window_ball_t1_q(v[::-1], 3))
    assert ov_fwd is True and ov_rev is False
    return {
        "sq_permutations_verified": 6,
        "reversal_non_symmetry_witness": {
            "u": word_to_str(u),
            "v": word_to_str(v),
            "forward_B1_overlap": ov_fwd,
            "reversed_B1_overlap": ov_rev,
        },
    }


def verify_solvers_against_bruteforce() -> Dict[str, Any]:
    """Cross-validate window_overlap_dp_int (t=1, 2) and fast E_1 d_box_1 detector against brute force."""
    dp_pairs_checked = 0
    for t in (1, 2):
        for q, n in [(2, 4), (2, 5), (2, 6), (3, 4)]:
            words = list(itertools.product(range(q), repeat=n))
            balls = [brute_window_ball_t(w, q, t) for w in words]
            for i in range(len(words)):
                for j in range(i, len(words)):
                    dp_pairs_checked += 1
                    b_ov = bool(balls[i] & balls[j])
                    d_ov, wit = window_overlap_dp_int(words[i], words[j], t)
                    assert b_ov == d_ov
                    if d_ov:
                        assert wit is not None and wit in balls[i] and wit in balls[j]
    return {"dp_vs_bruteforce_pairs_checked": dp_pairs_checked, "mismatches": 0}


def has_dbox1_violation_fast(
    words: List[Word],
    close_pairs: Set[Tuple[int, int]],
    g: Word,
    q: int,
) -> Optional[Tuple[Word, Word, int]]:
    """Exact O(|W| * m * q) check for any pair with d_L(x, y) >= 3 and d_box_1(x.g, y.g) <= 2."""
    n = len(words[0]) + len(g)
    lifted = [w + g for w in words]

    inv_box: Dict[Word, List[int]] = {}
    for idx, u in enumerate(lifted):
        for z in e1_ball_int(u[: n - 1], q):
            inv_box.setdefault(z, []).append(idx)
    for lst in inv_box.values():
        if len(lst) > 1:
            for a_i in range(len(lst)):
                i1 = lst[a_i]
                for b_i in range(a_i + 1, len(lst)):
                    i2 = lst[b_i]
                    pair = (i1, i2) if i1 < i2 else (i2, i1)
                    if pair not in close_pairs:
                        _, _, dbox = dp_distances_int(lifted[pair[0]], lifted[pair[1]], 1)
                        return words[pair[0]], words[pair[1]], dbox

    inv_full: Dict[Word, List[int]] = {}
    for idx, u in enumerate(lifted):
        for z in e1_ball_int(u, q):
            inv_full.setdefault(z, []).append(idx)

    j_vals = sorted({max(0, n - 2), max(0, n - 1), n})
    for idx_v, v in enumerate(lifted):
        cand_z: Set[Word] = set()
        for j in j_vals:
            cand_z |= e1_ball_int(v[:j], q)
        for z in cand_z:
            hits = inv_full.get(z)
            if hits:
                for idx_u in hits:
                    if idx_u != idx_v:
                        pair = (idx_u, idx_v) if idx_u < idx_v else (idx_v, idx_u)
                        if pair not in close_pairs:
                            _, _, dbox = dp_distances_int(lifted[pair[0]], lifted[pair[1]], 1)
                            return words[pair[0]], words[pair[1]], dbox
    return None


def find_b1_violation_fast(
    words: List[Word],
    close_pairs: Set[Tuple[int, int]],
    g: Word,
    q: int,
) -> Optional[Tuple[Word, Word, Word]]:
    """Exact O(|W| * m * q) check for any pair with d_L(x, y) >= 3 and B_1(x.g) ∩ B_1(y.g) != empty."""
    inv_b1: Dict[Word, List[int]] = {}
    for idx, w in enumerate(words):
        for p in window_ball_t1_q(w + g, q):
            inv_b1.setdefault(p, []).append(idx)
    for p, lst in inv_b1.items():
        if len(lst) > 1:
            for a_i in range(len(lst)):
                i1 = lst[a_i]
                for b_i in range(a_i + 1, len(lst)):
                    i2 = lst[b_i]
                    pair = (i1, i2) if i1 < i2 else (i2, i1)
                    if pair not in close_pairs:
                        return words[pair[0]], words[pair[1]], p
    return None


def verify_intermediate_lemmas_m1_to_12() -> Dict[str, Any]:
    """Directly verify row-split prefix bounds (both Delta_phi = -m' and +d), column-split suffix bounds,
    and general-t dual disjoint-subalphabet self-shift inequalities across m = 1..12.
    """
    rng = random.Random(20261203)
    prefix_checks = 0
    suffix_checks = 0
    dbox_eq_dsl_t1_checks = 0

    for q in (2, 3, 4):
        for m in range(1, 13):
            if q**m <= 64:
                cands = list(itertools.product(range(q), repeat=m))
            else:
                cands = [
                    (0,) * (m - 1) + (1,),
                    (1,) * (m - 1) + (0,),
                    (0,) * (m // 2) + (1,) * (m - m // 2),
                    (1,) * (m // 2) + (0,) * (m - m // 2),
                    tuple(i % q for i in range(m)),
                    tuple((i + 1) % q for i in range(m)),
                ]
                for _ in range(36):
                    cands.append(tuple(rng.randrange(q) for _ in range(m)))
                cands = list(dict.fromkeys(cands))
            pairs = list(itertools.combinations(cands, 2))
            guards_sample = [(1, 1, 0), (1, 0, 0), (1, 1, 1, 0, 0), (1, 1, 0, 0, 0)]
            if q >= 4:
                guards_sample.append((0, 1, 2, 1, 3))

            for x, y in pairs:
                dxy = lev_int(x, y)
                # Deletion offset Delta_phi = -sh (j* = m - sh)
                for sh in range(1, min(m, 5) + 1):
                    assert lev_int(x, y[: m - sh]) >= max(sh, dxy - sh)
                    prefix_checks += 1
                # Insertion offset Delta_phi = +d (j* = m + d)
                for g in guards_sample:
                    for d in range(1, len(g) + 1):
                        assert lev_int(x, y + g[:d]) >= max(d, dxy - d)
                        prefix_checks += 1
                # Exact t=1 identity d_box_1(x.g, y.g) == d_SL(x.g, y.g) for L >= 1
                for g1 in [(0,), (0, 1), (1, 1, 0)]:
                    _, dsl, dbox = dp_distances_int(x + g1, y + g1, 1)
                    assert dbox == dsl
                    dbox_eq_dsl_t1_checks += 1

    for q in (2, 3, 4):
        for g in [r for r in gen_rgs(3) if max(r) < q and is_valid_t1_L3_guard(r)]:
            for p, qp in [(2, 2), (3, 1), (3, 2), (3, 3)]:
                for sh in (1, 2):
                    for w in itertools.product(range(q), repeat=sh):
                        assert lev_int(g[:qp], g[sh:p]) >= 1
                        assert lev_int(g[:p], w + g[:qp]) >= lev_int(g[:qp], g[sh:p])
                        suffix_checks += 1
        for g in [r for r in gen_rgs(5) if max(r) < q and is_valid_t2_L5_guard(r)]:
            pairs_pq = {(p, qp) for qp in range(3, 6) for p in range(qp, 6)} | {(5, qp) for qp in range(1, 6)}
            for p, qp in pairs_pq:
                for sh in range(1, 5):
                    for w in itertools.product(range(q), repeat=sh):
                        lhs = lev_int(g[:p], w + g[:qp])
                        if sh <= p:
                            rhs = lev_int(g[:qp], g[sh:p])
                            assert lhs >= rhs >= min(sh, 5 - sh)
                        else:
                            assert lhs >= sh + qp - p
                        suffix_checks += 1

    # General-t dual disjoint-subalphabet theorem verification for t = 1..9
    for t in range(1, 10):
        s_t_t1 = (1,) * t + (0,) * (t + 1)
        s_t1_t = (1,) * (t + 1) + (0,) * t
        assert self_shift_condition(s_t_t1, t)[0] is True
        assert self_shift_condition(s_t1_t, t)[0] is True

    return {
        "m_range_tested": [1, 12],
        "prefix_offset_inequalities_checked": prefix_checks,
        "suffix_column_split_inequalities_checked": suffix_checks,
        "t1_dbox_equals_dsl_identities_checked": dbox_eq_dsl_t1_checks,
        "dual_disjoint_subalphabet_verified_t_range": [1, 9],
        "violations": 0,
    }


def run_exhaustive_t1_suite() -> Dict[str, Any]:
    """Exhaustive & diagnostic t = 1 verification across q = 2 (m=1..10), q = 3 (m=1..7), q = 4 (m=1..6)."""
    regimes = [(2, 10), (3, 7), (4, 6)]
    pattern_names = {
        (0,): "a",
        (0, 0): "aa",
        (0, 1): "ab",
        (0, 0, 0): "aaa",
        (0, 1, 0): "aba",
        (0, 1, 1): "abb",
        (0, 0, 1): "aab",
        (0, 1, 2): "abc",
    }

    by_q: Dict[str, Any] = {}
    for q, max_m in regimes:
        t_start = time.time()
        close_by_m: Dict[int, Tuple[List[Word], Set[Tuple[int, int]]]] = {}
        for m in range(1, max_m + 1):
            words = list(itertools.product(range(q), repeat=m))
            inv: Dict[Word, List[int]] = {}
            for idx, w in enumerate(words):
                for z in e1_ball_int(w, q):
                    inv.setdefault(z, []).append(idx)
            close: Set[Tuple[int, int]] = set()
            for lst in inv.values():
                if len(lst) > 1:
                    for a_i in range(len(lst)):
                        for b_i in range(a_i + 1, len(lst)):
                            close.add((lst[a_i], lst[b_i]))
            close_by_m[m] = (words, close)

        canonical_results: List[Dict[str, Any]] = []
        valid_counts_by_L = {1: 0, 2: 0, 3: 0}
        thm11_count_L3 = 0

        for length in (1, 2, 3):
            for rgs in gen_rgs(length):
                orb = orbit_size_in_sigma_q(rgs, q)
                if orb == 0:
                    continue
                ss_ok, _ = self_shift_condition(rgs, 1)
                formula_ok = is_valid_t1_L3_guard(rgs)
                assert ss_ok == formula_ok

                first_dbox_fail: Optional[Dict[str, Any]] = None
                first_b1_fail: Optional[Dict[str, Any]] = None
                for m in range(1, max_m + 1):
                    words, close = close_by_m[m]
                    if m <= 2:
                        # Confirm vacuity: every pair at m <= 2 has d_L <= 2
                        assert len(close) == len(words) * (len(words) - 1) // 2
                    if first_dbox_fail is None:
                        dv = has_dbox1_violation_fast(words, close, rgs, q)
                        if dv is not None:
                            first_dbox_fail = {
                                "m": m,
                                "x": word_to_str(dv[0], q == 4),
                                "y": word_to_str(dv[1], q == 4),
                                "d_box_1": dv[2],
                            }
                    if first_b1_fail is None:
                        bv = find_b1_violation_fast(words, close, rgs, q)
                        if bv is not None:
                            first_b1_fail = {
                                "m": m,
                                "x": word_to_str(bv[0], q == 4),
                                "y": word_to_str(bv[1], q == 4),
                                "window": word_to_str(bv[2], q == 4),
                            }
                    if first_dbox_fail is not None and first_b1_fail is not None:
                        break

                if formula_ok:
                    assert first_dbox_fail is None and first_b1_fail is None
                    valid_counts_by_L[length] += orb
                    if rgs in ((0, 1, 1), (0, 1, 2)):
                        thm11_count_L3 += orb
                else:
                    assert first_dbox_fail is not None and first_dbox_fail["m"] == 3
                    assert first_b1_fail is not None and first_b1_fail["m"] == 3
                    # Also verify closed-form counterexample across ALL guards in this orbit for m = 3..10!
                    for g_inst in itertools.product(range(q), repeat=length):
                        if canonical_form(g_inst) == rgs:
                            for m_cf in range(3, 11):
                                x_cf, y_cf, p_cf = closed_form_t1_counterexample(g_inst, q, m_cf)
                                verify_witness_pair(x_cf, y_cf, g_inst, p_cf, 1)

                canonical_results.append(
                    {
                        "L": length,
                        "pattern_type": pattern_names[rgs],
                        "canonical_guard": word_to_str(rgs, q == 4),
                        "orbit_size": orb,
                        "valid_universal": formula_ok,
                        "covered_by_thm11_1_2_split": bool(length == 3 and rgs[0] not in (rgs[1], rgs[2])),
                        "covered_by_2_1_split": bool(length == 3 and rgs[2] not in (rgs[0], rgs[1])),
                        "d_box_1_ge_3_all_tested_m": first_dbox_fail is None,
                        "B_1_disjoint_all_tested_m": first_b1_fail is None,
                        "minimal_failure_m0": None if first_b1_fail is None else first_b1_fail["m"],
                        "first_dbox_failure": first_dbox_fail,
                        "first_B1_failure": first_b1_fail,
                    }
                )

        assert valid_counts_by_L[1] == 0
        assert valid_counts_by_L[2] == 0
        assert valid_counts_by_L[3] == q * q * (q - 1)
        assert thm11_count_L3 == q * (q - 1) * (q - 1)

        by_q[str(q)] = {
            "q": q,
            "m_tested_range": [1, max_m],
            "total_words_at_max_m": q**max_m,
            "valid_counts_by_L": {str(k): v for k, v in valid_counts_by_L.items()},
            "total_guards_by_L": {"1": q, "2": q**2, "3": q**3},
            "L3_thm11_count_q_qminus1_sq": thm11_count_L3,
            "L3_new_aab_count_q_qminus1": q * (q - 1),
            "L3_exact_universal_count_q2_qminus1": valid_counts_by_L[3],
            "L3_invalid_palindromic_count_q2": q**2,
            "canonical_orbits": canonical_results,
            "elapsed_sec": round(time.time() - t_start, 3),
        }

    # Diagnostic comparison of abb, aab, abc at q = 4, m = 4
    w4 = list(itertools.product(range(4), repeat=4))
    diag_q4_m4: Dict[str, Any] = {}
    for label, g_rep in [("abb_ACC", (0, 1, 1)), ("aab_AAC", (0, 0, 1)), ("abc_ACG", (0, 1, 2))]:
        dsl_hist: Dict[str, int] = {}
        dbox_hist: Dict[str, int] = {}
        pairs_ge3 = 0
        for i in range(len(w4)):
            for j in range(i + 1, len(w4)):
                if lev_int(w4[i], w4[j]) >= 3:
                    pairs_ge3 += 1
                    _, dsl, dbox = dp_distances_int(w4[i] + g_rep, w4[j] + g_rep, 1)
                    assert dbox == dsl >= 3
                    dsl_hist[str(dsl)] = dsl_hist.get(str(dsl), 0) + 1
                    dbox_hist[str(dbox)] = dbox_hist.get(str(dbox), 0) + 1
        diag_q4_m4[label] = {
            "guard": word_to_str(g_rep, True),
            "pairs_dL_ge_3": pairs_ge3,
            "d_SL_histogram": dict(sorted(dsl_hist.items())),
            "d_box_1_histogram": dict(sorted(dbox_hist.items())),
            "pairs_with_dbox1_eq_2_yet_B1_disjoint": 0,
        }

    return {"by_alphabet_q": by_q, "aab_diagnostic_q4_m4": diag_q4_m4}


def verify_t1_homopolymer_corollary() -> Dict[str, Any]:
    """Verify exact homopolymer preservation S_q(m + 3, h) at t = 1 across (q, h) != (2, 1)."""
    rows: List[Dict[str, Any]] = []
    for q in (2, 3, 4):
        for h in (1, 2, 3):
            if (q, h) == (2, 1):
                continue
            m = 4
            s_m = [w for w in itertools.product(range(q), repeat=m) if maxrun(w) <= h]
            valid_g = [g for g in itertools.product(range(q), repeat=3) if is_valid_t1_L3_guard(g)]
            unrestricted_pres = [g for g in valid_g if all(maxrun(x + g) <= h for x in s_m)]
            assert len(unrestricted_pres) == 0

            internally_valid = [g for g in valid_g if maxrun(g) <= h]
            lead1_guards = [g for g in internally_valid if g[0] != g[1]]
            lead2_guards = [g for g in internally_valid if g[0] == g[1]]

            for g in internally_valid:
                r_lead = 2 if g[0] == g[1] else 1
                for x in s_m:
                    rt = trailing_run_of(x, g[0])
                    assert (maxrun(x + g) <= h) == (rt + r_lead <= h)

            rows.append(
                {
                    "q": q,
                    "h": h,
                    "m_checked": m,
                    "total_universal_t1_guards": len(valid_g),
                    "unrestricted_Sq_preserving_guards": len(unrestricted_pres),
                    "internally_Sq_3_h_valid_guards": len(internally_valid),
                    "lead_run_1_guards_rtail_le_h_minus_1": len(lead1_guards),
                    "lead_run_2_aab_guards_rtail_le_h_minus_2": len(lead2_guards),
                }
            )

    # Explicit check of ternary q=3, h=1 with g = 012 across m = 3..6
    g_012 = (0, 1, 2)
    s3_h1_lifting_verified = []
    for m in range(3, 7):
        s3_restricted = [w for w in itertools.product(range(3), repeat=m) if maxrun(w) <= 1 and w[-1] != 0]
        for w in s3_restricted:
            assert maxrun(w + g_012) <= 1
        # Check B_1 disjointness on all d_L >= 3 pairs in s3_restricted
        inv_e1: Dict[Word, List[int]] = {}
        for idx, w in enumerate(s3_restricted):
            for z in e1_ball_int(w, 3):
                inv_e1.setdefault(z, []).append(idx)
        close: Set[Tuple[int, int]] = set()
        for lst in inv_e1.values():
            for a_i in range(len(lst)):
                for b_i in range(a_i + 1, len(lst)):
                    close.add((lst[a_i], lst[b_i]))
        assert find_b1_violation_fast(s3_restricted, close, g_012, 3) is None
        s3_h1_lifting_verified.append({"m": m, "restricted_S3_m_1_size": len(s3_restricted), "violations": 0})

    return {
        "regime_classification": rows,
        "ternary_h1_012_sharp_L3_check": {
            "guard": "012",
            "boundary_violation_witness_when_xm_eq_0": "10 + 012 = 10012 (run 00 of length 2 > 1)",
            "restricted_xm_ne_0_verified": s3_h1_lifting_verified,
        },
    }


def run_exhaustive_t2_suite() -> Dict[str, Any]:
    """Exhaustive binary t = 2 verification (L=4 across m=1..8, L=5 across m=1..8 and m=9 on survivors)
    plus complete general-q canonical pattern classification (L=1..4 and all B_5 = 52 patterns at L=5).
    """
    t0 = time.time()

    # Precompute binary words and close_le4 pairs for m = 1..9 using E_2 inverted index
    bin_words_by_m: Dict[int, List[Word]] = {}
    bin_close_by_m: Dict[int, Set[Tuple[int, int]]] = {}
    e2_cache: Dict[Word, Set[Word]] = {}

    def e2_bin(w: Word) -> Set[Word]:
        cached = e2_cache.get(w)
        if cached is not None:
            return cached
        s1 = e1_ball_int(w, 2)
        s2: Set[Word] = set()
        for z in s1:
            s2 |= e1_ball_int(z, 2)
        e2_cache[w] = s2
        return s2

    for m in range(1, 10):
        words = list(itertools.product(range(2), repeat=m))
        bin_words_by_m[m] = words
        inv_e2: Dict[Word, List[int]] = {}
        for idx, w in enumerate(words):
            for z in e2_bin(w):
                inv_e2.setdefault(z, []).append(idx)
        close_le4: Set[Tuple[int, int]] = set()
        for lst in inv_e2.values():
            if len(lst) > 1:
                for a_i in range(len(lst)):
                    for b_i in range(a_i + 1, len(lst)):
                        close_le4.add((lst[a_i], lst[b_i]))
        bin_close_by_m[m] = close_le4
        if m <= 4:
            assert len(close_le4) == len(words) * (len(words) - 1) // 2

    def check_binary_dbox2_ge5_fast(m: int, g: Word) -> bool:
        words = bin_words_by_m[m]
        close_le4 = bin_close_by_m[m]
        n = m + len(g)
        lifted = [w + g for w in words]

        inv_u: Dict[Word, List[int]] = {}
        for idx, u in enumerate(lifted):
            for z in e2_bin(u):
                inv_u.setdefault(z, []).append(idx)
        for idx_v, v in enumerate(lifted):
            cand: Set[Word] = set()
            for j in range(max(0, n - 4), n + 1):
                cand |= e2_bin(v[:j])
            for z in cand:
                hits = inv_u.get(z)
                if hits:
                    for idx_u in hits:
                        if idx_u != idx_v:
                            pair = (idx_u, idx_v) if idx_u < idx_v else (idx_v, idx_u)
                            if pair not in close_le4:
                                return False

        for i_cut, j_cut in [(n - 2, n - 2), (n - 1, n - 2), (n - 1, n - 1)]:
            inv_i: Dict[Word, List[int]] = {}
            for idx, u in enumerate(lifted):
                for z in e2_bin(u[:i_cut]):
                    inv_i.setdefault(z, []).append(idx)
            for idx_v, v in enumerate(lifted):
                for z in e2_bin(v[:j_cut]):
                    hits = inv_i.get(z)
                    if hits:
                        for idx_u in hits:
                            if idx_u != idx_v:
                                pair = (idx_u, idx_v) if idx_u < idx_v else (idx_v, idx_u)
                                if pair not in close_le4:
                                    return False
        return True

    def find_binary_b2_failure(max_m: int, g: Word) -> Optional[Dict[str, Any]]:
        for m in range(5, max_m + 1):
            if check_binary_dbox2_ge5_fast(m, g):
                continue
            words = bin_words_by_m[m]
            close_le4 = bin_close_by_m[m]
            for i1 in range(len(words)):
                for i2 in range(i1 + 1, len(words)):
                    if (i1, i2) not in close_le4:
                        ov, wit = window_overlap_dp_int(words[i1] + g, words[i2] + g, 2)
                        if ov and wit is not None:
                            verify_witness_pair(words[i1], words[i2], g, wit, 2)
                            return {
                                "m0": m,
                                "x": word_to_str(words[i1]),
                                "y": word_to_str(words[i2]),
                                "window": word_to_str(wit),
                            }
        return None

    binary_L4_orbits: List[Dict[str, Any]] = []
    for rgs in gen_rgs(4):
        if max(rgs) >= 2:
            continue
        fail = find_binary_b2_failure(8, rgs)
        assert fail is not None and fail["m0"] == 5
        binary_L4_orbits.append(
            {
                "canonical_guard": word_to_str(rgs),
                "orbit_strings": [word_to_str(rgs), word_to_str(tuple(1 - c for c in rgs))],
                "valid": False,
                "minimal_failure": fail,
            }
        )
    assert len(binary_L4_orbits) == 8

    binary_L5_orbits: List[Dict[str, Any]] = []
    surviving_binary_L5: List[str] = []
    for rgs in gen_rgs(5):
        if max(rgs) >= 2:
            continue
        ss_ok, _ = self_shift_condition(rgs, 2)
        fm_ok = is_valid_t2_L5_guard(rgs)
        assert ss_ok == fm_ok
        max_m_check = 9 if fm_ok else 8
        fail = find_binary_b2_failure(max_m_check, rgs)
        if fm_ok:
            assert fail is None
            for ch in (rgs, tuple(1 - c for c in rgs)):
                surviving_binary_L5.append(word_to_str(ch))
        else:
            assert fail is not None
        binary_L5_orbits.append(
            {
                "canonical_guard": word_to_str(rgs),
                "orbit_strings": [word_to_str(rgs), word_to_str(tuple(1 - c for c in rgs))],
                "m_tested_up_to": max_m_check,
                "self_shift_and_formula_valid": fm_ok,
                "d_box_2_ge_5_and_B2_disjoint": fail is None,
                "minimal_failure": fail,
            }
        )
    assert len(binary_L5_orbits) == 16
    assert sorted(surviving_binary_L5) == ["00011", "00111", "11000", "11100"]

    # Complete general-q canonical classification for L = 1..4 (23 patterns) and L = 5 (52 patterns)
    short_L_failures: List[Dict[str, Any]] = []
    for length in (1, 2, 3, 4):
        for rgs in gen_rgs(length):
            q_min = max(2, max(rgs) + 1)
            w5 = list(itertools.product(range(q_min), repeat=5))
            wit_rec = None
            for i1 in range(len(w5)):
                for i2 in range(i1 + 1, len(w5)):
                    if lev_int(w5[i1], w5[i2]) >= 5:
                        ov, wit = window_overlap_dp_int(w5[i1] + rgs, w5[i2] + rgs, 2)
                        if ov and wit is not None:
                            verify_witness_pair(w5[i1], w5[i2], rgs, wit, 2)
                            wit_rec = {
                                "L": length,
                                "canonical_guard": word_to_str(rgs),
                                "q_min": q_min,
                                "m0": 5,
                                "x": word_to_str(w5[i1]),
                                "y": word_to_str(w5[i2]),
                                "window": word_to_str(wit),
                            }
                            break
                if wit_rec is not None:
                    break
            assert wit_rec is not None
            short_L_failures.append(wit_rec)
    assert len(short_L_failures) == 23

    canonical_L5_all_q: List[Dict[str, Any]] = []
    valid_L5_patterns = 0
    for rgs in gen_rgs(5):
        ss_ok, ss_fail = self_shift_condition(rgs, 2)
        fm_ok = is_valid_t2_L5_guard(rgs)
        assert ss_ok == fm_ok
        disj_2_3 = len(set(rgs[:2]) & set(rgs[2:])) == 0
        disj_3_2 = len(set(rgs[:3]) & set(rgs[3:])) == 0

        if fm_ok:
            valid_L5_patterns += 1
            canonical_L5_all_q.append(
                {
                    "canonical_guard": word_to_str(rgs),
                    "alphabet_size_used": max(rgs) + 1,
                    "maxrun": maxrun(rgs),
                    "valid_universal": True,
                    "disjoint_2_3_split": disj_2_3,
                    "disjoint_3_2_split": disj_3_2,
                    "neither_disjoint_split": (not disj_2_3 and not disj_3_2),
                }
            )
        else:
            q_min = max(2, max(rgs) + 1)
            found_min = None
            for m_try in (5, 6):
                w_pool = list(itertools.product(range(q_min), repeat=m_try))
                for i1 in range(len(w_pool)):
                    for i2 in range(i1 + 1, len(w_pool)):
                        if lev_int(w_pool[i1], w_pool[i2]) >= 5:
                            ov, wit = window_overlap_dp_int(w_pool[i1] + rgs, w_pool[i2] + rgs, 2)
                            if ov and wit is not None:
                                verify_witness_pair(w_pool[i1], w_pool[i2], rgs, wit, 2)
                                found_min = {
                                    "q_min": q_min,
                                    "m0": m_try,
                                    "x": word_to_str(w_pool[i1]),
                                    "y": word_to_str(w_pool[i2]),
                                    "window": word_to_str(wit),
                                }
                                break
                    if found_min is not None:
                        break
                if found_min is not None:
                    break
            assert found_min is not None
            canonical_L5_all_q.append(
                {
                    "canonical_guard": word_to_str(rgs),
                    "alphabet_size_used": max(rgs) + 1,
                    "valid_universal": False,
                    "self_shift_failure_tuple": list(ss_fail) if ss_fail else None,
                    "minimal_counterexample": found_min,
                }
            )
    assert valid_L5_patterns == 17

    # Also verify m0 = 5 witness at q = 3 for the unique binary m0 = 6 guard (0, 1, 0, 1, 1)
    g_01011 = (0, 1, 0, 1, 1)
    x_q3 = (0, 0, 0, 2, 2)
    y_q3 = (1, 2, 2, 0, 1)
    p_q3 = (0, 1, 0, 2, 2, 0, 1, 0, 1, 0)
    verify_witness_pair(x_q3, y_q3, g_01011, p_q3, 2)

    # Verify strict separation d_box_2(x.g, y.g) = 4 < d_SL(x.g, y.g) = 5 with B_2 collision at t = 2
    g_sep = (0, 0, 0, 0, 1)
    x_sep = (0, 0, 0, 1, 1)
    y_sep = (1, 1, 1, 0, 2)
    p_sep = (0, 1, 0, 1, 1, 0, 2, 0, 0, 0)
    verify_witness_pair(x_sep, y_sep, g_sep, p_sep, 2)
    dl_sep, dsl_sep, dbox_sep = dp_distances_int(x_sep + g_sep, y_sep + g_sep, 2)
    assert dl_sep == 5 and dsl_sep == 5 and dbox_sep == 4

    # Verify exact polynomial N_2(q) = q(q-1)(q^3 - 2q^2 - 2q + 6) for q = 2, 3, 4, 5
    counts_by_q: Dict[str, Any] = {}
    for q in (2, 3, 4, 5):
        all_g5 = list(itertools.product(range(q), repeat=5))
        valid_g5 = [g for g in all_g5 if is_valid_t2_L5_guard(g)]
        poly_val = q * (q - 1) * (q**3 - 2 * q**2 - 2 * q + 6)
        assert len(valid_g5) == poly_val
        c_2_3 = sum(1 for g in all_g5 if len(set(g[:2]) & set(g[2:])) == 0)
        c_3_2 = sum(1 for g in all_g5 if len(set(g[:3]) & set(g[3:])) == 0)
        c_union = sum(1 for g in all_g5 if len(set(g[:2]) & set(g[2:])) == 0 or len(set(g[:3]) & set(g[3:])) == 0)
        c_neither = len(valid_g5) - c_union
        assert c_neither == (q * (q - 1) * (q - 2) * (q - 3) if q >= 4 else 0)
        counts_by_q[str(q)] = {
            "q": q,
            "total_L5_guards": q**5,
            "exact_universal_L5_guards": len(valid_g5),
            "polynomial_formula_value": poly_val,
            "thm11_2_3_disjoint_count": c_2_3,
            "dual_3_2_disjoint_count": c_3_2,
            "union_2_3_and_3_2_disjoint_count": c_union,
            "extra_abcbd_non_disjoint_count": c_neither,
            "h_le_1_valid_count": sum(1 for g in valid_g5 if maxrun(g) <= 1),
            "h_le_2_valid_count": sum(1 for g in valid_g5 if maxrun(g) <= 2),
        }

    # Verify S_3(5, 1) impossibility at t = 2 even on boundary-restricted S_3(m, 1) payloads (x_m, y_m != g_1)
    s3_h1_t2_failures: List[Dict[str, Any]] = []
    for rgs in [r for r in gen_rgs(5) if max(r) <= 2 and maxrun(r) <= 1]:
        s3_6 = [w for w in itertools.product(range(3), repeat=6) if maxrun(w) <= 1 and w[-1] != rgs[0]]
        wit_s3 = None
        for i1 in range(len(s3_6)):
            for i2 in range(i1 + 1, len(s3_6)):
                if lev_int(s3_6[i1], s3_6[i2]) >= 5:
                    ov, wit = window_overlap_dp_int(s3_6[i1] + rgs, s3_6[i2] + rgs, 2)
                    if ov and wit is not None:
                        verify_witness_pair(s3_6[i1], s3_6[i2], rgs, wit, 2)
                        wit_s3 = {
                            "canonical_guard": word_to_str(rgs),
                            "m": 6,
                            "x": word_to_str(s3_6[i1]),
                            "y": word_to_str(s3_6[i2]),
                            "window": word_to_str(wit),
                        }
                        break
            if wit_s3 is not None:
                break
        assert wit_s3 is not None
        s3_h1_t2_failures.append(wit_s3)
    assert len(s3_h1_t2_failures) == 8

    return {
        "binary_L4_exhaustive_m1_to_8": binary_L4_orbits,
        "binary_L5_exhaustive_m1_to_8_and_m9_survivors": binary_L5_orbits,
        "surviving_binary_L5_guards": sorted(surviving_binary_L5),
        "short_L1_to_L4_canonical_failures_all_q": short_L_failures,
        "canonical_L5_52_patterns_all_q": canonical_L5_all_q,
        "unique_binary_m6_orbit_01011_q3_m5_witness": {
            "guard": "01011",
            "x_q3_m5": word_to_str(x_q3),
            "y_q3_m5": word_to_str(y_q3),
            "window": word_to_str(p_q3),
        },
        "t2_dbox_lt_dsl_collision_witness": {
            "guard": word_to_str(g_sep),
            "x": word_to_str(x_sep),
            "y": word_to_str(y_sep),
            "d_L_xy": dl_sep,
            "d_SL_lifted": dsl_sep,
            "d_box_2_lifted": dbox_sep,
            "window": word_to_str(p_sep),
        },
        "exact_L5_counts_by_q": counts_by_q,
        "ternary_S3_5_1_restricted_payload_failures": s3_h1_t2_failures,
        "elapsed_sec": round(time.time() - t0, 3),
    }


def run_all() -> Dict[str, Any]:
    t_total = time.time()
    sym_res = verify_sq_symmetry_and_no_reversal()
    solver_res = verify_solvers_against_bruteforce()
    lemma_res = verify_intermediate_lemmas_m1_to_12()
    t1_res = run_exhaustive_t1_suite()
    homo_res = verify_t1_homopolymer_corollary()
    t2_res = run_exhaustive_t2_suite()

    result: Dict[str, Any] = {
        "script": "verify_guard_characterization.py",
        "epistemic_status": {
            "t1_complete_characterization_all_q": "PROVED",
            "t1_dbox_equals_dsl_identity": "PROVED",
            "t1_homopolymer_boundary_corollary": "PROVED",
            "general_t_dual_disjoint_subalphabet_lifting_1_t1_0_t": "PROVED",
            "t2_complete_characterization_all_q_L_le_5": "PROVED",
            "t1_exhaustive_finite_checks": "VERIFIED(q=2,m=1..10; q=3,m=1..7; q=4,m=1..6)",
            "t2_binary_exhaustive_finite_checks": "VERIFIED(q=2,L=4..5,m=1..8 and survivors m=9)",
        },
        "symmetry_and_solver_validation": {
            "symmetry": sym_res,
            "solvers": solver_res,
        },
        "intermediate_block_balance_checks": lemma_res,
        "t1_characterization": t1_res,
        "t1_homopolymer_corollary": homo_res,
        "t2_characterization": t2_res,
        "total_elapsed_sec": round(time.time() - t_total, 3),
        "ALL_OK": True,
    }
    return result


def main() -> None:
    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(out_dir, "result_guard_characterization.json")
    res = run_all()
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=2)

    print("=== Constant Terminal Guard Characterization Suite ===")
    print(f"1. Solvers & S_q symmetry verified: {res['symmetry_and_solver_validation']['solvers']}")
    print(f"2. Intermediate block-balance checks (m=1..12): {res['intermediate_block_balance_checks']}")
    for q_str, q_info in res["t1_characterization"]["by_alphabet_q"].items():
        print(
            f"3. t=1, q={q_str} (m=1..{q_info['m_tested_range'][1]}): "
            f"L=1 valid {q_info['valid_counts_by_L']['1']}/{q_info['total_guards_by_L']['1']}, "
            f"L=2 valid {q_info['valid_counts_by_L']['2']}/{q_info['total_guards_by_L']['2']}, "
            f"L=3 valid {q_info['valid_counts_by_L']['3']}/{q_info['total_guards_by_L']['3']} "
            f"(Thm11={q_info['L3_thm11_count_q_qminus1_sq']} + new aab={q_info['L3_new_aab_count_q_qminus1']})"
        )
    print(f"4. t=2 surviving binary L=5 guards: {res['t2_characterization']['surviving_binary_L5_guards']}")
    for q_str, c_info in res["t2_characterization"]["exact_L5_counts_by_q"].items():
        print(
            f"5. t=2, q={q_str} L=5 universal guards: {c_info['exact_universal_L5_guards']}/{c_info['total_L5_guards']} "
            f"(2|3={c_info['thm11_2_3_disjoint_count']}, 3|2={c_info['dual_3_2_disjoint_count']}, "
            f"union={c_info['union_2_3_and_3_2_disjoint_count']}, extra abcbd={c_info['extra_abcbd_non_disjoint_count']}, "
            f"h<=1={c_info['h_le_1_valid_count']})"
        )
    print(f"Saved JSON checkpoint to: {out_path}")
    print(f"ALL_OK = {res['ALL_OK']} in {res['total_elapsed_sec']}s")


if __name__ == "__main__":
    main()
