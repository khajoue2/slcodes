"""Exhaustive verification and witness checking for channel-theory theorems (slcodes).

Pure Python 3.12 standard library only. Import-safe (all execution behind __main__).

Verifies:
1. Unifying Full-Read Exact Characterization Theorem:
   prefix_compatible(E_t(u), E_t(v))  <=>  d_SL(u, v) <= 2t
   across equal-length and unequal-length pairs, boundary cases (n <= t, n <= 2t,
   empty words, t = 0..3), plus exact correctness of the Buschmann-Bystrykh
   min-SL decoder on full reads R = x_u * z_fin.
2. Decoder Ordering & Theorem A (Necessity for all q, n, t):
   B_t(u) cap B_t(v) = empty  =>  full-read unambiguous  <=>  d_SL(u, v) >= 2t + 1,
   plus exact minimal (q, n, t) for strict separation between window and full-read,
   and universal general-t binary witness family for SL-insufficiency.
3. Metric Sandwich, Theorem B (d_L >= 4t + 1), Universal Tightness at min(n, 4t),
   and exact A_CF(q, 4t+1, t) unconstrained and homopolymer-constrained (h <= 2).
4. Exact Windowed Read-Ball Characterization & New Improvements:
   - Exact identity B_t(w) = {p in Sigma^n : d_SL(w, p) <= t}.
   - Exact O(n * t^3) alphabet-independent 3-way banded DP for B_t(u) cap B_t(v) != empty
     with witness reconstruction.
   - Sharp O(n^2) DP-box sufficient criterion d_box_t(u, v) >= 2t + 1 sitting strictly
     between d_SL >= 2t + 1 and d_L >= 4t + 1.
   - Testing additive delta_win(u, v) = min_p (d_SL(u, p) + d_SL(v, p)) at t = 1 and t = 2
     (checking whether delta_win <= 2t <=> B_t(u) cap B_t(v) != empty holds or fails at t >= 2).
"""
from __future__ import annotations

import argparse
import itertools
import json
import time
from typing import Dict, List, Optional, Sequence, Set, Tuple

Word = Tuple[int, ...]


def format_word(w: Word, q: int) -> str:
    """Format a tuple of symbols cleanly."""
    if not w:
        return "eps"
    if q == 2:
        return "".join(str(c) for c in w)
    if q <= 4:
        return "".join("ACGT"[c] for c in w)
    return "".join(str(c) for c in w)


def lev(a: Sequence[int], b: Sequence[int]) -> int:
    """Plain Levenshtein (edit) distance."""
    la, lb = len(a), len(b)
    prev = list(range(lb + 1))
    for i in range(1, la + 1):
        curr = [i] + [0] * lb
        ai = a[i - 1]
        for j in range(1, lb + 1):
            cost = 0 if ai == b[j - 1] else 1
            v = prev[j] + 1
            v2 = curr[j - 1] + 1
            if v2 < v:
                v = v2
            v3 = prev[j - 1] + cost
            if v3 < v:
                v = v3
            curr[j] = v
        prev = curr
    return prev[lb]


def dp_distances(a: Sequence[int], b: Sequence[int], t: int) -> Tuple[int, int, int]:
    """Compute (d_L(a, b), d_SL(a, b), d_box_t(a, b)) in a single Wagner-Fischer pass.

    d_box_t(a, b) = min(d_SL(a, b), min_{max(0, la-t) <= i <= la, max(0, lb-t) <= j <= lb} D[i][j]).
    """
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
            row_box_min = min(curr[j_lo:])
            if row_box_min < min_box:
                min_box = row_box_min
        prev = curr

    d_l = prev[lb]
    d_sl = min(min(prev), min_last_col)
    d_box = min(d_sl, min_box)
    return d_l, d_sl, d_box


def seqlev(a: Sequence[int], b: Sequence[int]) -> int:
    """Buschmann-Bystrykh sequence-Levenshtein distance."""
    _, d_sl, _ = dp_distances(a, b, 0)
    return d_sl


def edits_one(w: Word, q: int) -> Set[Word]:
    """All strings within 1 edit (ins/del/sub) of w."""
    out: Set[Word] = {w}
    n = len(w)
    for i in range(n):
        out.add(w[:i] + w[i + 1 :])
        wi = w[i]
        for a in range(q):
            out.add(w[:i] + (a,) + w[i:])
            if a != wi:
                out.add(w[:i] + (a,) + w[i + 1 :])
    for a in range(q):
        out.add(w + (a,))
    return out


def edit_ball(w: Word, q: int, t: int) -> Set[Word]:
    """E_t(w): all strings at Levenshtein distance <= t from w."""
    frontier: Set[Word] = {w}
    seen: Set[Word] = {w}
    for _ in range(t):
        nxt: Set[Word] = set()
        for x in frontier:
            for y in edits_one(x, q):
                if y not in seen:
                    seen.add(y)
                    nxt.add(y)
        frontier = nxt
    return seen


def window_ball(w: Word, q: int, t: int, eball: Optional[Set[Word]] = None) -> Set[Word]:
    """B_t(w): all length-n fixed-window reads reachable from w with <= t edits."""
    n = len(w)
    eb = eball if eball is not None else edit_ball(w, q, t)
    out: Set[Word] = set()
    for x in eb:
        lx = len(x)
        if lx >= n:
            out.add(x[:n])
        else:
            pad_len = n - lx
            for tail in itertools.product(range(q), repeat=pad_len):
                out.add(x + tail)
    return out


def window_overlap_dp(
    u: Sequence[int], v: Sequence[int], t: int, reconstruct: bool = False
) -> Tuple[bool, Optional[Word]]:
    """Exact O(n * t^3) alphabet-independent 3-way banded DP deciding B_t(u) cap B_t(v) != empty.

    Valid for any equal-length words u, v of length n over any alphabet (q >= 1) and any t >= 0.
    Uses symbol 0 for unconstrained wildcards when reconstructing a colliding window p.
    """
    n = len(u)
    assert len(v) == n
    if t < 0:
        return False, None
    if t >= n:
        return True, (tuple(0 for _ in range(n)) if reconstruct else None)

    inf = t + 1
    # State at layer ell: dict mapping (a, b, cu) -> cv (keeping only cv <= t)
    # Using flat dicts over the tiny band |(a, b)| <= (2t+1)^2.
    parent: List[Dict[Tuple[int, int, int], Tuple[Tuple[int, int, int], Optional[int], bool]]] = []

    def relax_deletions(
        ell: int,
        layer: Dict[Tuple[int, int, int], int],
        par: Optional[Dict[Tuple[int, int, int], Tuple[Tuple[int, int, int], Optional[int], bool]]],
    ) -> None:
        a_lo = max(0, ell - t)
        a_hi = min(n, ell + t)
        b_lo = max(0, ell - t)
        b_hi = min(n, ell + t)
        for a in range(a_lo, a_hi + 1):
            for b in range(b_lo, b_hi + 1):
                for cu in range(t + 1):
                    cv = layer.get((a, b, cu), inf)
                    if cv > t:
                        continue
                    # Delete u[a]
                    if a < n and a + 1 <= a_hi and cu + 1 <= t:
                        nk = (a + 1, b, cu + 1)
                        if cv < layer.get(nk, inf):
                            layer[nk] = cv
                            if par is not None:
                                par[nk] = ((a, b, cu), None, False)
                    # Delete v[b]
                    if b < n and b + 1 <= b_hi and cv + 1 <= t:
                        nk = (a, b + 1, cu)
                        if cv + 1 < layer.get(nk, inf):
                            layer[nk] = cv + 1
                            if par is not None:
                                par[nk] = ((a, b, cu), None, False)

    layer: Dict[Tuple[int, int, int], int] = {(0, 0, 0): 0}
    par0: Optional[Dict[Tuple[int, int, int], Tuple[Tuple[int, int, int], Optional[int], bool]]] = (
        {} if reconstruct else None
    )
    relax_deletions(0, layer, par0)
    if reconstruct:
        assert par0 is not None
        parent.append(par0)

    for ell in range(n):
        nxt: Dict[Tuple[int, int, int], int] = {}
        par_next: Optional[
            Dict[Tuple[int, int, int], Tuple[Tuple[int, int, int], Optional[int], bool]]
        ] = ({} if reconstruct else None)
        next_lo = max(0, ell + 1 - t)
        next_hi = min(n, ell + 1 + t)

        def push(
            src: Tuple[int, int, int],
            na: int,
            nb: int,
            ncu: int,
            ncv: int,
            sym: int,
        ) -> None:
            if ncu > t or ncv > t:
                return
            if na < next_lo or na > next_hi or nb < next_lo or nb > next_hi:
                return
            nk = (na, nb, ncu)
            if ncv < nxt.get(nk, inf):
                nxt[nk] = ncv
                if par_next is not None:
                    par_next[nk] = (src, sym, True)

        for (a, b, cu), cv in layer.items():
            if cv > t:
                continue
            src = (a, b, cu)
            if a < n and b < n:
                ua = u[a]
                vb = v[b]
                if ua == vb:
                    push(src, a + 1, b + 1, cu, cv, ua)
                else:
                    # Emit ua (sub in v) or vb (sub in u)
                    push(src, a + 1, b + 1, cu, cv + 1, ua)
                    push(src, a + 1, b + 1, cu + 1, cv, vb)
                # Match u[a], insert into v
                push(src, a + 1, b, cu, cv + 1, ua)
                # Insert into u, match v[b]
                push(src, a, b + 1, cu + 1, cv, vb)
                # Insert into both
                push(src, a, b, cu + 1, cv + 1, 0)
            elif a == n and b < n:
                # u already finished: context symbol is free for u!
                vb = v[b]
                # Emit vb (free for u, match v[b])
                push(src, n, b + 1, cu, cv, vb)
                # Emit wild (free for u, insert into v)
                push(src, n, b, cu, cv + 1, 0)
            elif b == n and a < n:
                # v already finished: context symbol is free for v!
                ua = u[a]
                # Emit ua (match u[a], free for v)
                push(src, a + 1, n, cu, cv, ua)
                # Emit wild (insert into u, free for v)
                push(src, a, n, cu + 1, cv, 0)
            else:
                # Both u and v finished: free context for both!
                push(src, n, n, cu, cv, 0)

        relax_deletions(ell + 1, nxt, par_next)
        layer = nxt
        if reconstruct:
            assert par_next is not None
            parent.append(par_next)
        if not layer:
            return False, None

    if not layer:
        return False, None

    if not reconstruct:
        return True, None

    # Reconstruct witness p of length n
    end_key = next(iter(layer.keys()))
    syms: List[int] = []
    cur_ell = n
    cur_key = end_key
    while cur_ell > 0 or cur_key != (0, 0, 0):
        prev_key, sym, stepped = parent[cur_ell][cur_key]
        if stepped:
            assert sym is not None
            syms.append(sym)
            cur_ell -= 1
        cur_key = prev_key
    syms.reverse()
    return True, tuple(syms)


def verify_exhaustive_regime(
    q: int, n: int, t: int, check_delta_win: bool = False
) -> Dict[str, object]:
    """Exhaustively verify all channel theorems over Sigma_q^n at error budget t."""
    t0 = time.perf_counter()
    words = list(itertools.product(range(q), repeat=n))
    num_words = len(words)
    word_to_id = {w: idx for idx, w in enumerate(words)}

    eballs: List[Set[Word]] = []
    pref_eballs: List[Set[Word]] = []
    wball_masks: List[int] = []

    # Check Metric Sandwich and Ball = SL-ball identity
    sandwich_left_viol = 0
    sandwich_right_viol = 0
    ball_eq_sl_ball_viol = 0

    for w in words:
        eb = edit_ball(w, q, t)
        eballs.append(eb)
        pref_set: Set[Word] = set()
        for x in eb:
            for k in range(len(x) + 1):
                pref_set.add(x[:k])
        pref_eballs.append(pref_set)

        wb = window_ball(w, q, t, eb)
        mask = 0
        for p in wb:
            mask |= 1 << word_to_id[p]
        wball_masks.append(mask)

        # Left sandwich: E_t(w) cap Sigma^n <= B_t(w)
        for x in eb:
            if len(x) == n and x not in wb:
                sandwich_left_viol += 1
        # Right sandwich: B_t(w) <= E_{2t}(w) cap Sigma^n
        for p in wb:
            dl_wp, dsl_wp, _ = dp_distances(w, p, t)
            if dl_wp > 2 * t:
                sandwich_right_viol += 1
            if dsl_wp > t:
                ball_eq_sl_ball_viol += 1

    # Complete check of Ball = SL-ball identity (reverse direction: d_SL(w, p) <= t => p in B_t(w))
    # Also optionally cache d_SL matrix for delta_win / mu_win check.
    dsl_matrix: Optional[List[List[int]]] = (
        [[0] * num_words for _ in range(num_words)] if check_delta_win else None
    )

    total_pairs = num_words * (num_words - 1) // 2
    fullread_iff_viol = 0
    fullread_iff_ex = None
    decoder_order_viol = 0
    necessity_viol = 0
    suff_4t1_viol = 0
    dp_box_viol = 0
    dp_box_ex = None
    dp_exact_viol = 0
    dp_exact_ex = None

    sl_ge_2t1_pairs = 0
    sl_ge_3t1_pairs = 0
    suff_3t1_sl_viol = 0
    dom_viol = 0
    sl_window_unsound_pairs = 0
    sl_window_unsound_ex = None
    ball_disjoint_pairs = 0
    dp_box_ge_2t1_pairs = 0
    dl_ge_4t1_pairs = 0

    max_dl_colliding = -1
    max_dl_colliding_ex = None
    max_dsl_colliding = -1
    max_dsl_colliding_ex = None

    for i in range(num_words):
        u = words[i]
        mu = wball_masks[i]
        eu = eballs[i]
        pu = pref_eballs[i]
        for j in range(i + 1, num_words):
            v = words[j]
            mv = wball_masks[j]
            inter = bool(mu & mv)
            dl, dsl, dbox = dp_distances(u, v, t)

            if dsl_matrix is not None:
                dsl_matrix[i][j] = dsl
                dsl_matrix[j][i] = dsl

            # Reverse check of B_t(w) == {p : d_SL(w, p) <= t} using symmetry of d_SL
            if dsl <= t:
                if not ((mu >> j) & 1):
                    ball_eq_sl_ball_viol += 1
                if not ((mv >> i) & 1):
                    ball_eq_sl_ball_viol += 1

            # Full-read ambiguity
            pcomp = (not eu.isdisjoint(pref_eballs[j])) or (not eballs[j].isdisjoint(pu))

            # Theorem 1: pcomp <=> dsl <= 2t
            if pcomp != (dsl <= 2 * t):
                fullread_iff_viol += 1
                if fullread_iff_ex is None:
                    fullread_iff_ex = (format_word(u, q), format_word(v, q), dsl, pcomp)

            # Decoder ordering: not inter => not pcomp
            if (not inter) and pcomp:
                decoder_order_viol += 1

            # Theorem A: not inter => dsl >= 2t + 1
            if (not inter) and dsl <= 2 * t:
                necessity_viol += 1

            # Theorem B: dl >= 4t + 1 => not inter (and dominates => dbox >= 2t + 1)
            if dl >= 4 * t + 1:
                dl_ge_4t1_pairs += 1
                if inter:
                    suff_4t1_viol += 1
                if dbox < 2 * t + 1:
                    dom_viol += 1

            # Theorem C: dsl >= 3t + 1 => not inter (and dominates => dbox >= 2t + 1)
            if dsl >= 3 * t + 1:
                sl_ge_3t1_pairs += 1
                if inter:
                    suff_3t1_sl_viol += 1
                if dbox < 2 * t + 1:
                    dom_viol += 1

            # Track max d_L and max d_SL among colliding pairs
            if inter and dl > max_dl_colliding:
                max_dl_colliding = dl
                common_bits = mu & mv
                p_idx = (common_bits & -common_bits).bit_length() - 1
                max_dl_colliding_ex = (
                    format_word(u, q),
                    format_word(v, q),
                    format_word(words[p_idx], q),
                    dl,
                )
            if inter and dsl > max_dsl_colliding:
                max_dsl_colliding = dsl
                common_bits = mu & mv
                p_idx = (common_bits & -common_bits).bit_length() - 1
                max_dsl_colliding_ex = (
                    format_word(u, q),
                    format_word(v, q),
                    format_word(words[p_idx], q),
                    dsl,
                )

            # SL vs Ball counts
            if not inter:
                ball_disjoint_pairs += 1
            if dsl >= 2 * t + 1:
                sl_ge_2t1_pairs += 1
                if inter:
                    sl_window_unsound_pairs += 1
                    if sl_window_unsound_ex is None:
                        common_bits = mu & mv
                        p_idx = (common_bits & -common_bits).bit_length() - 1
                        sl_window_unsound_ex = (
                            format_word(u, q),
                            format_word(v, q),
                            format_word(words[p_idx], q),
                            dsl,
                            dl,
                        )

            # DP-box sufficient criterion: dbox >= 2t + 1 => not inter
            if dbox >= 2 * t + 1:
                dp_box_ge_2t1_pairs += 1
                if inter:
                    dp_box_viol += 1
                    if dp_box_ex is None:
                        dp_box_ex = (format_word(u, q), format_word(v, q), dbox)

            # Exact O(n * t^3) 3-way banded DP vs brute-force intersection
            # Run on every pair for small/medium spaces, or all pairs here (fast!).
            if num_words <= 300 or (dsl >= 2 * t + 1 and inter) or (j - i <= 25):
                dp_hit, _ = window_overlap_dp(u, v, t, reconstruct=False)
                if dp_hit != inter:
                    dp_exact_viol += 1
                    if dp_exact_ex is None:
                        dp_exact_ex = (format_word(u, q), format_word(v, q), inter, dp_hit)

    # Also verify exact DP with witness reconstruction on a thorough sample if num_words > 300
    dp_full_checked = num_words <= 300
    if not dp_full_checked and sl_window_unsound_ex is not None:
        # Already tested all SL-unsound pairs above; also test 2000 deterministic pairs across all buckets
        step = max(1, total_pairs // 2000)
        idx = 0
        for i in range(num_words):
            u = words[i]
            mu = wball_masks[i]
            for j in range(i + 1, num_words):
                if idx % step == 0:
                    v = words[j]
                    inter = bool(mu & wball_masks[j])
                    dp_hit, witness_p = window_overlap_dp(u, v, t, reconstruct=inter)
                    if dp_hit != inter:
                        dp_exact_viol += 1
                    elif inter:
                        assert witness_p is not None
                        if seqlev(u, witness_p) > t or seqlev(v, witness_p) > t:
                            dp_exact_viol += 1
                idx += 1

    # Optional delta_win vs mu_win check
    delta_win_info: Optional[Dict[str, object]] = None
    if check_delta_win and dsl_matrix is not None:
        delta_mismatch = 0
        delta_mismatch_ex = None
        for i in range(num_words):
            row_i = dsl_matrix[i]
            mu = wball_masks[i]
            for j in range(i + 1, num_words):
                row_j = dsl_matrix[j]
                inter = bool(mu & wball_masks[j])
                best_sum = 2 * n + 1
                best_p = -1
                for p in range(num_words):
                    s = row_i[p] + row_j[p]
                    if s < best_sum:
                        best_sum = s
                        best_p = p
                # Check if (best_sum <= 2t) != inter
                if (best_sum <= 2 * t) != inter:
                    delta_mismatch += 1
                    if delta_mismatch_ex is None:
                        delta_mismatch_ex = {
                            "u": format_word(words[i], q),
                            "v": format_word(words[j], q),
                            "p": format_word(words[best_p], q),
                            "d_SL_u_p": row_i[best_p],
                            "d_SL_v_p": row_j[best_p],
                            "delta_win": best_sum,
                            "balls_intersect": inter,
                        }
        delta_win_info = {
            "delta_le_2t_iff_overlap_mismatches": delta_mismatch,
            "mismatch_example": delta_mismatch_ex,
        }

    elapsed = round(time.perf_counter() - t0, 3)
    return {
        "q": q,
        "n": n,
        "t": t,
        "total_words": num_words,
        "total_pairs": total_pairs,
        "fullread_iff_violations": fullread_iff_viol,
        "fullread_iff_example": fullread_iff_ex,
        "decoder_order_violations": decoder_order_viol,
        "necessity_violations": necessity_viol,
        "suff_4t1_violations": suff_4t1_viol,
        "suff_3t1_sl_violations": suff_3t1_sl_viol,
        "dp_box_domination_violations": dom_viol,
        "sandwich_left_violations": sandwich_left_viol,
        "sandwich_right_violations": sandwich_right_viol,
        "ball_eq_sl_ball_violations": ball_eq_sl_ball_viol,
        "dp_box_violations": dp_box_viol,
        "dp_box_example": dp_box_ex,
        "dp_exact_violations": dp_exact_viol,
        "dp_exact_example": dp_exact_ex,
        "dp_exact_exhaustive": dp_full_checked,
        "sl_ge_2t1_pairs": sl_ge_2t1_pairs,
        "ball_disjoint_pairs": ball_disjoint_pairs,
        "dp_box_ge_2t1_pairs": dp_box_ge_2t1_pairs,
        "sl_ge_3t1_pairs": sl_ge_3t1_pairs,
        "dl_ge_4t1_pairs": dl_ge_4t1_pairs,
        "sl_window_unsound_pairs": sl_window_unsound_pairs,
        "sl_window_unsound_example": sl_window_unsound_ex,
        "max_dl_colliding": max_dl_colliding,
        "expected_max_dl_colliding": min(n, 4 * t),
        "max_dl_colliding_matches_min_n_4t": (max_dl_colliding == min(n, 4 * t)),
        "max_dl_colliding_example": max_dl_colliding_ex,
        "max_dsl_colliding": max_dsl_colliding,
        "max_dsl_colliding_example": max_dsl_colliding_ex,
        "delta_win_check": delta_win_info,
        "elapsed_sec": elapsed,
    }


def verify_unequal_lengths_fullread(
    q: int, max_len: int, t_values: Sequence[int]
) -> Dict[str, object]:
    """Exhaustively test Theorem 1 (full-read iff d_SL >= 2t+1) for ALL pairs (u, v)
    with 0 <= |u|, |v| <= max_len (including empty strings and unequal lengths) and all t in t_values.
    """
    words: List[Word] = []
    for length in range(max_len + 1):
        words.extend(itertools.product(range(q), repeat=length))

    results = {}
    for t in t_values:
        eballs = [edit_ball(w, q, t) for w in words]
        prefs = []
        for eb in eballs:
            ps: Set[Word] = set()
            for x in eb:
                for k in range(len(x) + 1):
                    ps.add(x[:k])
            prefs.append(ps)

        checked = 0
        viol = 0
        ex = None
        for i in range(len(words)):
            u = words[i]
            eu = eballs[i]
            pu = prefs[i]
            for j in range(i, len(words)):
                v = words[j]
                checked += 1
                dsl = seqlev(u, v)
                pcomp = (not eu.isdisjoint(prefs[j])) or (not eballs[j].isdisjoint(pu))
                if pcomp != (dsl <= 2 * t):
                    viol += 1
                    if ex is None:
                        ex = (format_word(u, q), format_word(v, q), dsl, pcomp)
        results[f"t={t}"] = {
            "pairs_checked": checked,
            "violations": viol,
            "example": ex,
        }
    return {"q": q, "max_len": max_len, "num_words": len(words), "by_t": results}


def verify_bb_min_sl_decoder(q: int, n: int, t: int, max_suffix_len: int = 2) -> Dict[str, object]:
    """Exhaustively verify that whenever d_SL(u, v) >= 2t + 1, for EVERY x_u in E_t(u) and
    EVERY finite suffix z_fin of length 0..max_suffix_len, R = x_u * z_fin satisfies
    d_SL(u, R) <= t and d_SL(v, R) >= t + 1 (so Buschmann-Bystrykh min-SL decoding is zero-error).
    """
    words = list(itertools.product(range(q), repeat=n))
    eballs = [edit_ball(w, q, t) for w in words]
    suffixes: List[Word] = []
    for slen in range(max_suffix_len + 1):
        suffixes.extend(itertools.product(range(q), repeat=slen))

    # Build all full reads R_u = {x_u * z_fin} per word u
    reads_by_u: List[Set[Word]] = []
    for eb in eballs:
        rs: Set[Word] = set()
        for x in eb:
            for z in suffixes:
                rs.add(x + z)
        reads_by_u.append(rs)

    pairs_tested = 0
    reads_tested = 0
    true_codeword_viol = 0
    rival_codeword_viol = 0
    ex = None

    for i in range(len(words)):
        u = words[i]
        # Check true codeword always has d_SL(u, R) <= t
        for R in reads_by_u[i]:
            if seqlev(u, R) > t:
                true_codeword_viol += 1
        for j in range(len(words)):
            if i == j:
                continue
            v = words[j]
            if seqlev(u, v) < 2 * t + 1:
                continue
            pairs_tested += 1
            for R in reads_by_u[i]:
                reads_tested += 1
                if seqlev(v, R) <= t:
                    rival_codeword_viol += 1
                    if ex is None:
                        ex = (format_word(u, q), format_word(v, q), format_word(R, q))
    return {
        "q": q,
        "n": n,
        "t": t,
        "max_suffix_len": max_suffix_len,
        "ordered_pairs_with_dSL_ge_2t1": pairs_tested,
        "total_reads_checked": reads_tested,
        "true_codeword_dSL_gt_t_violations": true_codeword_viol,
        "rival_codeword_dSL_le_t_violations": rival_codeword_viol,
        "example": ex,
    }


def check_tightness_witnesses(t_max: int = 5) -> Dict[str, object]:
    """Verify explicit tightness witnesses for t = 1..t_max:
    1. Universal d_L = 4t witness for n >= 4t: u = 0^{n-2t}1^{2t}, v = 0^{n-4t}1^{2t}0^{2t}.
    2. Universal d_L = n witness for 2t <= n < 4t: u = 0^b 1^a, v = 1^b 0^a (b=ceil(n/2), a=floor(n/2)).
    3. Universal SL-insufficiency witness (d_SL >= 2t+1 yet B_t(u) cap B_t(v) != empty) for ALL t >= 1.
    """
    witnesses_4t = []
    for t in range(1, t_max + 1):
        for n in (4 * t, 4 * t + 1, 4 * t + 3):
            u = (0,) * (n - 2 * t) + (1,) * (2 * t)
            v = (0,) * (n - 4 * t) + (1,) * (2 * t) + (0,) * (2 * t)
            p = (0,) * (n - 4 * t) + (1,) * t + (0,) * (2 * t) + (1,) * t
            x_u = p + (1,) * t
            x_v = p[: n - t]
            dl_uv = lev(u, v)
            dsl_uv = seqlev(u, v)
            in_bu = lev(u, x_u) <= t and x_u[:n] == p
            in_bv = lev(v, x_v) <= t and x_v == p[: n - t]
            dp_hit, _ = window_overlap_dp(u, v, t, reconstruct=False)
            witnesses_4t.append(
                {
                    "t": t,
                    "n": n,
                    "d_L_uv": dl_uv,
                    "d_SL_uv": dsl_uv,
                    "hits_4t": dl_uv == 4 * t,
                    "p_in_B_t_u": in_bu,
                    "p_in_B_t_v": in_bv,
                    "dp_hit": dp_hit,
                    "certified": (dl_uv == 4 * t) and in_bu and in_bv and dp_hit,
                }
            )

    witnesses_small_n = []
    for t in range(1, t_max + 1):
        for n in range(2 * t, 4 * t):
            a = n // 2
            b = n - a
            u = (0,) * b + (1,) * a
            v = (1,) * b + (0,) * a
            p = (1,) * t + (0,) * b + (1,) * (a - t)
            x_u = (1,) * t + u
            x_v = (1,) * t + (0,) * a
            dl_uv = lev(u, v)
            in_bu = lev(u, x_u) <= t and x_u[:n] == p
            in_bv = lev(v, x_v) <= t and p[: len(x_v)] == x_v
            dp_hit, _ = window_overlap_dp(u, v, t, reconstruct=False)
            witnesses_small_n.append(
                {
                    "t": t,
                    "n": n,
                    "d_L_uv": dl_uv,
                    "hits_n": dl_uv == n,
                    "p_in_B_t_u": in_bu,
                    "p_in_B_t_v": in_bv,
                    "dp_hit": dp_hit,
                    "certified": (dl_uv == n) and in_bu and in_bv and dp_hit,
                }
            )

    # General-t SL-insufficiency witnesses (d_SL >= 2t + 1 yet B_t(u) cap B_t(v) != empty):
    # Family A (q >= 3, n = 4t): block-scaling of minimal q=3,n=4,t=1 witness ACAC / CGAA -> ACGA
    #   u = 0^t 1^t 0^t 1^t, v = 1^t 2^t 0^t 0^t, p = 0^t 1^t 2^t 0^t
    # Family B (q >= 2, n = 6t): block-scaling of minimal q=2,n=6,t=1 witness 001010 / 100011 -> 100101
    #   u = 0^{2t} 1^t 0^t 1^t 0^t, v = 1^t 0^{3t} 1^{2t}, p = 1^t 0^{2t} 1^t 0^t 1^t
    sl_insuff_q3_witnesses = []
    sl_insuff_binary_witnesses = []
    for t in range(1, t_max + 1):
        # Family A (q >= 3, n = 4t)
        n3 = 4 * t
        u3 = (0,) * t + (1,) * t + (0,) * t + (1,) * t
        v3 = (1,) * t + (2,) * t + (0,) * t + (0,) * t
        p3 = (0,) * t + (1,) * t + (2,) * t + (0,) * t
        xu3 = p3 + (1,) * t  # insert 2^t after 0^t 1^t in u3
        xv3 = p3 + (0,) * t  # insert 0^t at front of v3
        dl3, dsl3, dbox3 = dp_distances(u3, v3, t)
        in_bu3 = lev(u3, xu3) <= t and xu3[:n3] == p3
        in_bv3 = lev(v3, xv3) <= t and xv3[:n3] == p3
        dp3, _ = window_overlap_dp(u3, v3, t, reconstruct=False)
        sl_insuff_q3_witnesses.append(
            {
                "t": t,
                "n": n3,
                "u": format_word(u3, 3),
                "v": format_word(v3, 3),
                "p": format_word(p3, 3),
                "d_SL_uv": dsl3,
                "d_L_uv": dl3,
                "d_box_uv": dbox3,
                "target_2t1": 2 * t + 1,
                "p_in_B_t_u": in_bu3,
                "p_in_B_t_v": in_bv3,
                "dp_hit": dp3,
                "certified": (dsl3 >= 2 * t + 1) and in_bu3 and in_bv3 and dp3,
            }
        )

        # Family B (q >= 2, n = 6t)
        n2 = 6 * t
        u2 = (0,) * (2 * t) + (1,) * t + (0,) * t + (1,) * t + (0,) * t
        v2 = (1,) * t + (0,) * (3 * t) + (1,) * (2 * t)
        p2 = (1,) * t + (0,) * (2 * t) + (1,) * t + (0,) * t + (1,) * t
        xu2 = p2 + (0,) * t  # insert 1^t at front of u2
        xv2 = p2 + (1,) * t  # insert 1^t after 1^t 0^{2t} in v2
        dl2, dsl2, dbox2 = dp_distances(u2, v2, t)
        in_bu2 = lev(u2, xu2) <= t and xu2[:n2] == p2
        in_bv2 = lev(v2, xv2) <= t and xv2[:n2] == p2
        dp2, _ = window_overlap_dp(u2, v2, t, reconstruct=False)
        sl_insuff_binary_witnesses.append(
            {
                "t": t,
                "n": n2,
                "u": format_word(u2, 2),
                "v": format_word(v2, 2),
                "p": format_word(p2, 2),
                "d_SL_uv": dsl2,
                "d_L_uv": dl2,
                "d_box_uv": dbox2,
                "target_2t1": 2 * t + 1,
                "p_in_B_t_u": in_bu2,
                "p_in_B_t_v": in_bv2,
                "dp_hit": dp2,
                "certified": (dsl2 >= 2 * t + 1) and in_bu2 and in_bv2 and dp2,
            }
        )

    return {
        "witnesses_4t": witnesses_4t,
        "all_4t_certified": all(w["certified"] for w in witnesses_4t),
        "witnesses_small_n": witnesses_small_n,
        "all_small_n_certified": all(w["certified"] for w in witnesses_small_n),
        "sl_insuff_q3_witnesses": sl_insuff_q3_witnesses,
        "all_sl_insuff_q3_certified": all(w["certified"] for w in sl_insuff_q3_witnesses),
        "sl_insuff_binary_witnesses": sl_insuff_binary_witnesses,
        "all_sl_insuff_binary_certified": all(w["certified"] for w in sl_insuff_binary_witnesses),
    }


def check_t2_separation_and_delta_win() -> Dict[str, object]:
    """Check minimal n for SL-insufficiency at t=2 (q=2, q=3) and test whether
    delta_win(u,v) = min_p(d_SL(u,p)+d_SL(v,p)) <= 4 differs from B_2(u) cap B_2(v) != empty
    via exact bitmask test of (B_1(u) cap B_3(v) != empty) when B_2(u) cap B_2(v) == empty.
    """
    out: Dict[str, object] = {}

    # 1. Exact minimal n at t=2 via bitmask B_1/B_2/B_3 (using B_r(w)={p: d_SL(w,p)<=r}) + DP check
    for q, n_list in [(2, [9, 10]), (3, [5, 6]), (4, [5])]:
        per_n = []
        for n in n_list:
            t0 = time.perf_counter()
            words = list(itertools.product(range(q), repeat=n))
            m = len(words)
            word_to_id = {w: idx for idx, w in enumerate(words)}
            # Build B_1, B_2, B_3 bitmasks directly using B_r(w) = {p : d_SL(w, p) <= r}
            # Wait: for m <= 1024, computing d_SL(w, p) for all pairs gives B_1, B_2, B_3 masks in O(m^2)!
            b1 = [0] * m
            b2 = [0] * m
            b3 = [0] * m
            dsl_ge_5 = 0
            dsl_ge_7 = 0
            suff_3t1_sl_viol = 0
            sl_unsound = 0
            sl_unsound_ex = None
            dp_box_ge_5 = 0
            dp_box_viol = 0
            dl_ge_9 = 0
            suff_viol = 0
            dp_exact_viol = 0
            # First pass: compute d_SL for all pairs and populate b1, b2, b3 masks
            dsl_pairs: List[Tuple[int, int, int, int, int]] = []
            for i in range(m):
                b1[i] |= 1 << i
                b2[i] |= 1 << i
                b3[i] |= 1 << i
                ui = words[i]
                for j in range(i + 1, m):
                    vj = words[j]
                    dl, dsl, dbox = dp_distances(ui, vj, 2)
                    if dsl <= 3:
                        b3[i] |= 1 << j
                        b3[j] |= 1 << i
                        if dsl <= 2:
                            b2[i] |= 1 << j
                            b2[j] |= 1 << i
                            if dsl <= 1:
                                b1[i] |= 1 << j
                                b1[j] |= 1 << i
                    if dsl >= 5 or dl >= 9 or dbox >= 5:
                        dsl_pairs.append((i, j, dl, dsl, dbox))

            # Second pass: check B_2 overlap, delta_win (B_1 cap B_3), DP-box, and exact DP
            delta_mismatch = 0
            delta_mismatch_ex = None
            ball_disjoint = 0
            for i in range(m):
                b1i, b2i, b3i = b1[i], b2[i], b3[i]
                for j in range(i + 1, m):
                    if not (b2i & b2[j]):
                        ball_disjoint += 1
                        # B_2 disjoint! Check if B_1(u) cap B_3(v) or B_3(u) cap B_1(v) is nonempty!
                        hit13 = (b1i & b3[j]) | (b3i & b1[j])
                        if hit13:
                            delta_mismatch += 1
                            if delta_mismatch_ex is None:
                                p_idx = (hit13 & -hit13).bit_length() - 1
                                u_w, v_w, p_w = words[i], words[j], words[p_idx]
                                delta_mismatch_ex = {
                                    "u": format_word(u_w, q),
                                    "v": format_word(v_w, q),
                                    "p": format_word(p_w, q),
                                    "d_SL_u_p": seqlev(u_w, p_w),
                                    "d_SL_v_p": seqlev(v_w, p_w),
                                    "d_SL_u_v": seqlev(u_w, v_w),
                                    "d_L_u_v": lev(u_w, v_w),
                                }

            for i, j, dl, dsl, dbox in dsl_pairs:
                inter = bool(b2[i] & b2[j])
                if dsl >= 5:
                    dsl_ge_5 += 1
                    if inter:
                        sl_unsound += 1
                        dp_hit, _ = window_overlap_dp(words[i], words[j], 2, reconstruct=False)
                        if not dp_hit:
                            dp_exact_viol += 1
                        if sl_unsound_ex is None:
                            common = b2[i] & b2[j]
                            p_idx = (common & -common).bit_length() - 1
                            sl_unsound_ex = (
                                format_word(words[i], q),
                                format_word(words[j], q),
                                format_word(words[p_idx], q),
                                dsl,
                                dl,
                            )
                if dsl >= 7:
                    dsl_ge_7 += 1
                    if inter:
                        suff_3t1_sl_viol += 1
                if dbox >= 5:
                    dp_box_ge_5 += 1
                    if inter:
                        dp_box_viol += 1
                if dl >= 9:
                    dl_ge_9 += 1
                    if inter:
                        suff_viol += 1

            per_n.append(
                {
                    "q": q,
                    "n": n,
                    "t": 2,
                    "total_words": m,
                    "sl_ge_5_pairs": dsl_ge_5,
                    "ball_disjoint_pairs": ball_disjoint,
                    "dp_box_ge_5_pairs": dp_box_ge_5,
                    "sl_ge_7_pairs": dsl_ge_7,
                    "dl_ge_9_pairs": dl_ge_9,
                    "sl_window_unsound_pairs": sl_unsound,
                    "sl_window_unsound_example": sl_unsound_ex,
                    "dp_box_violations": dp_box_viol,
                    "suff_3t1_sl_violations": suff_3t1_sl_viol,
                    "suff_4t1_violations": suff_viol,
                    "dp_exact_violations_on_unsound": dp_exact_viol,
                    "delta_win_le_4_while_B2_disjoint_count": delta_mismatch,
                    "delta_win_mismatch_example": delta_mismatch_ex,
                    "elapsed_sec": round(time.perf_counter() - t0, 3),
                }
            )
        out[f"q={q},t=2"] = per_n

    return out


def max_run(w: Word) -> int:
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


def exact_max_clique_small(adj: List[int]) -> Tuple[int, List[int]]:
    """Exact maximum clique (Bron-Kerbosch with pivoting) on a graph with bitmask adjacency."""
    best: List[int] = []

    def bk(r: List[int], p: int, x: int) -> None:
        nonlocal best
        if p == 0 and x == 0:
            if len(r) > len(best):
                best = list(r)
            return
        if len(r) + p.bit_count() <= len(best):
            return
        # Pivot from p | x maximizing |p & adj[u]|
        px = p | x
        pivot = -1
        max_deg = -1
        tmp = px
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            deg = (p & adj[u]).bit_count()
            if deg > max_deg:
                max_deg = deg
                pivot = u
            tmp ^= lsb
        cand = p & ~adj[pivot]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            bk(r + [v], p & adj[v], x & adj[v])
            p ^= lsb
            x |= lsb
            cand ^= lsb

    n = len(adj)
    bk([], (1 << n) - 1, 0)
    return len(best), best


def compute_acf_constrained_n5() -> Dict[str, object]:
    """Compute exact A_CF(q, 5, 1) under h <= 2 (and unconstrained) for q = 2, 3, 4."""
    results = {}
    for q in (2, 3, 4):
        all_words = list(itertools.product(range(q), repeat=5))
        h2_words = [w for w in all_words if max_run(w) <= 2]
        # Build compatibility graph (edge iff d_L(u, v) >= 5) on h2_words
        m = len(h2_words)
        adj = [0] * m
        for i in range(m):
            wi = h2_words[i]
            for j in range(i + 1, m):
                if lev(wi, h2_words[j]) >= 5:
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
        opt_size, opt_idxs = exact_max_clique_small(adj)
        opt_code = [format_word(h2_words[k], q) for k in opt_idxs]
        # Double-check all pairwise distances of opt_code
        min_dl = min(
            (lev(h2_words[opt_idxs[a]], h2_words[opt_idxs[b]])
             for a in range(opt_size)
             for b in range(a + 1, opt_size)),
            default=None,
        )
        results[f"q={q}"] = {
            "q": q,
            "n": 5,
            "t": 1,
            "unconstrained_A_CF": q,
            "S_q_5_2_size": m,
            "constrained_h2_A_CF": opt_size,
            "witness_code": opt_code,
            "verified_min_dL": min_dl,
        }
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify channel-theory theorems for slcodes.")
    parser.add_argument(
        "--out",
        type=str,
        default="new_checks_2026-11-21/result_channel_theorems.json",
        help="Path to write JSON checkpoint.",
    )
    args = parser.parse_args()

    t_start = time.perf_counter()
    report: Dict[str, object] = {}

    # 1. Exhaustive equal-length regimes
    regimes: List[Tuple[int, int, int, bool]] = []
    # (q, n, t, check_delta_win)
    for n in range(1, 9):
        regimes.append((2, n, 1, n <= 7))
    for n in range(1, 9):
        regimes.append((2, n, 2, n <= 8))
    for n in range(1, 7):
        regimes.append((3, n, 1, n <= 5))
    for n in range(1, 6):
        regimes.append((4, n, 1, n <= 4))

    exhaustive_results = []
    for q, n, t, do_delta in regimes:
        res = verify_exhaustive_regime(q, n, t, check_delta_win=do_delta)
        exhaustive_results.append(res)
        print(
            f"[exhaustive] q={q} n={n} t={t}: words={res['total_words']} "
            f"FR_viol={res['fullread_iff_violations']} nec_viol={res['necessity_violations']} "
            f"4t1_viol={res['suff_4t1_violations']} box_viol={res['dp_box_violations']} "
            f"dp_viol={res['dp_exact_violations']} sl_unsound={res['sl_window_unsound_pairs']} "
            f"max_dl_col={res['max_dl_colliding']}/{res['expected_max_dl_colliding']} "
            f"({res['elapsed_sec']}s)"
        )
    report["exhaustive_regimes"] = exhaustive_results

    # 2. Unequal-length full-read characterization (including empty words and n <= 2t)
    unequal_q2 = verify_unequal_lengths_fullread(q=2, max_len=5, t_values=[0, 1, 2, 3])
    unequal_q3 = verify_unequal_lengths_fullread(q=3, max_len=3, t_values=[0, 1, 2])
    report["unequal_length_fullread"] = {"q2": unequal_q2, "q3": unequal_q3}
    print("[unequal-len] q=2:", unequal_q2["by_t"])
    print("[unequal-len] q=3:", unequal_q3["by_t"])

    # 3. Buschmann-Bystrykh min-SL decoder soundness on full reads
    bb_checks = [
        verify_bb_min_sl_decoder(q=2, n=5, t=1, max_suffix_len=2),
        verify_bb_min_sl_decoder(q=2, n=6, t=1, max_suffix_len=1),
        verify_bb_min_sl_decoder(q=2, n=6, t=2, max_suffix_len=1),
        verify_bb_min_sl_decoder(q=3, n=4, t=1, max_suffix_len=1),
    ]
    report["bb_min_sl_decoder_checks"] = bb_checks
    for bc in bb_checks:
        print(
            f"[bb-decoder] q={bc['q']} n={bc['n']} t={bc['t']}: "
            f"pairs={bc['ordered_pairs_with_dSL_ge_2t1']} reads={bc['total_reads_checked']} "
            f"true_viol={bc['true_codeword_dSL_gt_t_violations']} "
            f"rival_viol={bc['rival_codeword_dSL_le_t_violations']}"
        )

    # 4. Tightness and SL-insufficiency witness families for t = 1..5
    witnesses = check_tightness_witnesses(t_max=5)
    report["witness_families"] = witnesses
    print(
        f"[witnesses] 4t_ok={witnesses['all_4t_certified']} "
        f"small_n_ok={witnesses['all_small_n_certified']} "
        f"sl_insuff_q3_ok={witnesses['all_sl_insuff_q3_certified']} "
        f"sl_insuff_bin_ok={witnesses['all_sl_insuff_binary_certified']}"
    )

    # 5. Extended t=2 separation & delta_win (B_1 cap B_3 vs B_2 cap B_2) checks
    t2_extra = check_t2_separation_and_delta_win()
    report["t2_extended_and_delta_win"] = t2_extra
    for k, rows in t2_extra.items():
        for row in rows:
            print(
                f"[t2-ext] q={row['q']} n={row['n']} t=2: sl_ge5={row['sl_ge_5_pairs']} "
                f"ball_disj={row['ball_disjoint_pairs']} box_ge5={row['dp_box_ge_5_pairs']} "
                f"dl_ge9={row['dl_ge_9_pairs']} sl_unsound={row['sl_window_unsound_pairs']} "
                f"delta_mismatch={row['delta_win_le_4_while_B2_disjoint_count']} "
                f"({row['elapsed_sec']}s)"
            )

    # 6. Exact A_CF(q, 5, 1) under h <= 2
    acf_h2 = compute_acf_constrained_n5()
    report["acf_n5_h2"] = acf_h2
    print("[A_CF n=5 h<=2]", {k: (v["constrained_h2_A_CF"], v["witness_code"]) for k, v in acf_h2.items()})

    # 7. Summary of minimal strict separation (window vs full-read)
    all_sep_rows: List[Dict[str, object]] = list(exhaustive_results)
    for rows in t2_extra.values():
        all_sep_rows.extend(rows)
    minimal_sep: Dict[str, object] = {}
    for q_val, t_val in [(2, 1), (2, 2), (3, 1), (3, 2), (4, 1), (4, 2)]:
        hits = [
            r for r in all_sep_rows
            if r["q"] == q_val and r["t"] == t_val and r["sl_window_unsound_pairs"] > 0
        ]
        if hits:
            first = min(hits, key=lambda r: r["n"])
            sl_key = "sl_ge_2t1_pairs" if "sl_ge_2t1_pairs" in first else "sl_ge_5_pairs"
            minimal_sep[f"q={q_val},t={t_val}"] = {
                "minimal_n": first["n"],
                "sl_window_unsound_pairs": first["sl_window_unsound_pairs"],
                "sl_ge_2t1_pairs": first[sl_key],
                "example": first["sl_window_unsound_example"],
            }
        else:
            minimal_sep[f"q={q_val},t={t_val}"] = {"minimal_n": None}
    report["minimal_window_vs_fullread_separation"] = minimal_sep
    print("[minimal-sep]", minimal_sep)

    report["total_elapsed_sec"] = round(time.perf_counter() - t_start, 3)

    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")
    print(f"Wrote {args.out} in {report['total_elapsed_sec']}s")


if __name__ == "__main__":
    main()
