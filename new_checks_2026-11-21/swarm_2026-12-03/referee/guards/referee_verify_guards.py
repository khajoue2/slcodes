"""Independent adversarial referee verification suite for constant terminal guards (t=1, t=2, general-t).

Owned directory: new_checks_2026-11-21/swarm_2026-12-03/referee/guards/
Pure Python 3.12 stdlib, zero imports from the author's scripts, import-safe (<0.1s, zero side effects).
Builds all distance, edit-ball, and fixed-window read-ball primitives directly from raw definitions.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import random
import time
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

Word = Tuple[int, ...]
DNA_MAP = {"A": 0, "C": 1, "G": 2, "T": 3}
DNA_INV = ("A", "C", "G", "T")


def str_to_word(s: str) -> Word:
    if s and s[0] in DNA_MAP:
        return tuple(DNA_MAP[ch] for ch in s)
    return tuple(int(ch) for ch in s)


def word_to_str(w: Sequence[int]) -> str:
    return "".join(str(c) for c in w)


# ============================================================================
# 1. Independent Textbook Channel & Distance Primitives
# ============================================================================


def raw_wf_matrix(u: Sequence[int], v: Sequence[int]) -> List[List[int]]:
    """Full (|u|+1) x (|v|+1) textbook Wagner-Fischer DP matrix D[i][j] = lev(u[:i], v[:j])."""
    lu, lv = len(u), len(v)
    mat = [[0] * (lv + 1) for _ in range(lu + 1)]
    for i in range(lu + 1):
        mat[i][0] = i
    for j in range(lv + 1):
        mat[0][j] = j
    for i in range(1, lu + 1):
        ui = u[i - 1]
        row_prev = mat[i - 1]
        row_cur = mat[i]
        for j in range(1, lv + 1):
            cost_sub = 0 if ui == v[j - 1] else 1
            a = row_prev[j] + 1
            b = row_cur[j - 1] + 1
            c = row_prev[j - 1] + cost_sub
            row_cur[j] = a if (a <= b and a <= c) else (b if b <= c else c)
    return mat


def raw_lev(u: Sequence[int], v: Sequence[int]) -> int:
    """Plain Levenshtein distance d_L(u, v) from raw two-row Wagner-Fischer."""
    lu, lv = len(u), len(v)
    if abs(lu - lv) == 0 and u == v:
        return 0
    prev = list(range(lv + 1))
    for i in range(1, lu + 1):
        ui = u[i - 1]
        cur = [i] + [0] * lv
        for j in range(1, lv + 1):
            a = prev[j] + 1
            b = cur[j - 1] + 1
            c = prev[j - 1] + (0 if ui == v[j - 1] else 1)
            cur[j] = a if (a <= b and a <= c) else (b if b <= c else c)
        prev = cur
    return prev[lv]


def raw_seqlev_and_dbox(u: Sequence[int], v: Sequence[int], t: int) -> Tuple[int, int, int]:
    """Compute (d_L(u,v), d_SL(u,v), d_box_t(u,v)) directly from the full Wagner-Fischer matrix."""
    mat = raw_wf_matrix(u, v)
    lu, lv = len(u), len(v)
    dl = mat[lu][lv]
    dsl = min(
        min(mat[lu][j] for j in range(lv + 1)),
        min(mat[i][lv] for i in range(lu + 1)),
    )
    i0 = max(0, lu - t)
    j0 = max(0, lv - t)
    box_min = min(mat[i][j] for i in range(i0, lu + 1) for j in range(j0, lv + 1))
    return dl, dsl, min(dsl, box_min)


def raw_delta_win(u: Sequence[int], v: Sequence[int], q: int) -> int:
    """Exact delta_win(u, v) = min_{p in Sigma_q^n} (d_SL(u, p) + d_SL(v, p))."""
    assert len(u) == len(v)
    n = len(u)
    best = 2 * n + 1
    for p in itertools.product(range(q), repeat=n):
        _, dsl_u, _ = raw_seqlev_and_dbox(u, p, 0)
        _, dsl_v, _ = raw_seqlev_and_dbox(v, p, 0)
        s = dsl_u + dsl_v
        if s < best:
            best = s
    return best


def single_edits(w: Word, q: int) -> Set[Word]:
    """All words reachable from w in <= 1 single-symbol edit (del, sub, ins) over Sigma_q."""
    res: Set[Word] = {w}
    lw = len(w)
    for i in range(lw):
        res.add(w[:i] + w[i + 1:])
        wi = w[i]
        for c in range(q):
            if c != wi:
                res.add(w[:i] + (c,) + w[i + 1:])
    for i in range(lw + 1):
        for c in range(q):
            res.add(w[:i] + (c,) + w[i:])
    return res


def raw_edit_ball(w: Word, q: int, t: int) -> Set[Word]:
    """Exact t-edit ball E_t(w) in Sigma_q^*."""
    cur: Set[Word] = {w}
    for _ in range(t):
        nxt: Set[Word] = set()
        for x in cur:
            nxt.update(single_edits(x, q))
        cur = nxt
    return cur


def raw_phys_window_ball(w: Word, q: int, t: int) -> Set[Word]:
    """Physical fixed-window t-edit read ball B_t(w) = {win_n(x' . z) : x' in E_t(w), z in Sigma_q^t}."""
    n = len(w)
    et = raw_edit_ball(w, q, t)
    out: Set[Word] = set()
    for xp in et:
        if len(xp) >= n:
            out.add(xp[:n])
        else:
            pad_len = n - len(xp)
            for z in itertools.product(range(q), repeat=pad_len):
                out.add(xp + z)
    return out


def phys_window_member(w: Word, p: Word, q: int, t: int) -> bool:
    """Direct physical witness check that p in B_t^phys(w) via an explicit corruption x' in E_t(w)
    such that either |x'| >= n and x'[:n] == p, or |x'| < n and x' == p[:|x'|] (filled by context p[|x'|:] in Sigma_q^*).
    """
    n = len(w)
    if len(p) != n:
        return False
    if any(c < 0 or c >= q for c in p):
        return False
    for xp in raw_edit_ball(w, q, t):
        if len(xp) >= n:
            if xp[:n] == p:
                return True
        else:
            if xp == p[: len(xp)]:
                return True
    return False


def rgs_canonical(w: Sequence[int]) -> Word:
    mp: Dict[int, int] = {}
    out: List[int] = []
    for c in w:
        if c not in mp:
            mp[c] = len(mp)
        out.append(mp[c])
    return tuple(out)


def all_rgs(length: int) -> List[Word]:
    res: List[Word] = []

    def dfs(cur: Word, mx: int) -> None:
        if len(cur) == length:
            res.append(cur)
            return
        for c in range(mx + 2):
            dfs(cur + (c,), max(mx, c))

    dfs((), -1)
    return res


def max_homopolymer(w: Sequence[int]) -> int:
    if not w:
        return 0
    best = 1
    run = 1
    for i in range(1, len(w)):
        if w[i] == w[i - 1]:
            run += 1
            if run > best:
                best = run
        else:
            run = 1
    return best


def tail_run(w: Sequence[int], sym: int) -> int:
    k = 0
    i = len(w) - 1
    while i >= 0 and w[i] == sym:
        k += 1
        i -= 1
    return k


def independent_b2_collision_find(u: Word, v: Word, q: int, t: int) -> Optional[Word]:
    """Independent 3-way automaton BFS/DP over candidate alphabet {0} U alph(u) U alph(v)
    to find a colliding window p in B_t(u) ∩ B_t(v) if one exists, then physically verified!
    """
    n = len(u)
    assert len(v) == n
    _, _, dbox = raw_seqlev_and_dbox(u, v, t)
    if dbox >= 2 * t + 1:
        return None

    def close_eps(
        st: Dict[Tuple[int, int, int], Tuple[int, Optional[Tuple[int, int, int, int]]]],
        ell: int,
    ) -> None:
        hi = min(n, ell + t)
        changed = True
        while changed:
            changed = False
            for (a, b, cu), (cv, _) in list(st.items()):
                if a < hi and cu + 1 <= t:
                    nk = (a + 1, b, cu + 1)
                    old = st.get(nk)
                    if old is None or cv < old[0]:
                        st[nk] = (cv, (a, b, cu, -1))
                        changed = True
                if b < hi and cv + 1 <= t:
                    nk = (a, b + 1, cu)
                    old = st.get(nk)
                    if old is None or cv + 1 < old[0]:
                        st[nk] = (cv + 1, (a, b, cu, -1))
                        changed = True

    layers: List[Dict[Tuple[int, int, int], Tuple[int, Optional[Tuple[int, int, int, int]]]]] = []
    cur: Dict[Tuple[int, int, int], Tuple[int, Optional[Tuple[int, int, int, int]]]] = {(0, 0, 0): (0, None)}
    close_eps(cur, 0)
    layers.append(cur)

    for ell in range(n):
        nxt: Dict[Tuple[int, int, int], Tuple[int, Optional[Tuple[int, int, int, int]]]] = {}
        lo = max(0, ell + 1 - t)
        hi = min(n, ell + 1 + t)
        for (a, b, cu), (cv, _) in cur.items():
            syms = {0}
            if a < n:
                syms.add(u[a])
            if b < n:
                syms.add(v[b])
            for ch in syms:
                um: List[Tuple[int, int]] = []
                if a < n:
                    sc = cu + (0 if u[a] == ch else 1)
                    if sc <= t and lo <= a + 1 <= hi:
                        um.append((a + 1, sc))
                    if cu + 1 <= t and lo <= a <= hi:
                        um.append((a, cu + 1))
                elif lo <= n <= hi:
                    um.append((n, cu))

                vm: List[Tuple[int, int]] = []
                if b < n:
                    sc = cv + (0 if v[b] == ch else 1)
                    if sc <= t and lo <= b + 1 <= hi:
                        vm.append((b + 1, sc))
                    if cv + 1 <= t and lo <= b <= hi:
                        vm.append((b, cv + 1))
                elif lo <= n <= hi:
                    vm.append((n, cv))

                for na, ncu in um:
                    for nb, ncv in vm:
                        nk = (na, nb, ncu)
                        old = nxt.get(nk)
                        if old is None or ncv < old[0]:
                            nxt[nk] = (ncv, (a, b, cu, ch))
        close_eps(nxt, ell + 1)
        layers.append(nxt)
        cur = nxt
        if not cur:
            return None

    k_best = min(cur.keys(), key=lambda k: (k[2] + cur[k][0], k))
    out_chars: List[int] = []
    ell = n
    k_cur = k_best
    while ell > 0 or k_cur != (0, 0, 0):
        _, prev_ptr = layers[ell][k_cur]
        if prev_ptr is None:
            break
        pa, pb, pcu, ch = prev_ptr
        if ch >= 0:
            out_chars.append(ch)
            ell -= 1
        k_cur = (pa, pb, pcu)
    p = tuple(reversed(out_chars))
    assert phys_window_member(u, p, q, t) and phys_window_member(v, p, q, t)
    return p


# ============================================================================
# 2. Adversarial Audit Modules
# ============================================================================


def audit_primitives() -> Dict[str, Any]:
    """Verify physical read-ball identity B_t^phys(w) == {p : d_SL(w, p) <= t} across t=0,1,2 and q=1..4."""
    ball_id_checks = 0
    for t in (0, 1, 2):
        for q, n in [(1, 1), (1, 3), (2, 1), (2, 3), (2, 4), (3, 3), (4, 3)]:
            all_w = list(itertools.product(range(q), repeat=n))
            for w in all_w:
                b_phys = raw_phys_window_ball(w, q, t)
                b_sl = {p for p in all_w if raw_seqlev_and_dbox(w, p, t)[1] <= t}
                assert b_phys == b_sl
                ball_id_checks += 1

    # Cross-check independent_b2_collision_find against physical read-ball intersections
    dp_cross_checks = 0
    for t in (1, 2):
        for q, n in [(2, 4), (2, 5), (3, 4)]:
            all_w = list(itertools.product(range(q), repeat=n))
            balls = [raw_phys_window_ball(w, q, t) for w in all_w]
            for i in range(len(all_w)):
                for j in range(i, len(all_w)):
                    ov_true = bool(balls[i] & balls[j])
                    wit = independent_b2_collision_find(all_w[i], all_w[j], q, t)
                    assert ov_true == (wit is not None)
                    dp_cross_checks += 1

    # Verify reversal is NOT a symmetry of B_1
    u_rev_wit = (0, 0, 0, 1)
    v_rev_wit = (0, 2, 2, 0)
    fwd_inter = raw_phys_window_ball(u_rev_wit, 3, 1) & raw_phys_window_ball(v_rev_wit, 3, 1)
    rev_inter = raw_phys_window_ball(u_rev_wit[::-1], 3, 1) & raw_phys_window_ball(v_rev_wit[::-1], 3, 1)
    assert (0, 2, 0, 1) in fwd_inter and rev_inter == set()

    return {
        "physical_ball_equals_sl_ball_checks": ball_id_checks,
        "collision_finder_vs_phys_ball_pairs": dp_cross_checks,
        "reversal_non_symmetry_verified": True,
    }


def audit_lemma1() -> Dict[str, Any]:
    """Adversarial check of Lemma 1 across edge cases q=1..4, m=0..4, L=0..4, plus t=2 failure."""
    edge_identities_checked = 0
    four_way_equiv_checked = 0

    # Confirm L=0 (empty guard) FAILS d_box_1 == d_SL at t=1 (sharpness of L >= 1!)
    u_l0 = str_to_word("ACAC")
    v_l0 = str_to_word("CGAA")
    _, dsl_l0, dbox_l0 = raw_seqlev_and_dbox(u_l0, v_l0, 1)
    assert dsl_l0 == 3 and dbox_l0 == 2
    assert phys_window_member(u_l0, str_to_word("ACGA"), 4, 1)
    assert phys_window_member(v_l0, str_to_word("ACGA"), 4, 1)

    # Exhaustive edge cases: q=1..4, m=0..3, L=1..3
    for q in (1, 2, 3, 4):
        for m in range(0, 4):
            for length in (1, 2, 3):
                if q ** (m + length) > 256:
                    continue
                payloads = list(itertools.product(range(q), repeat=m))
                guards = [g for g in all_rgs(length) if max(g) < q]
                for g in guards:
                    balls = [raw_phys_window_ball(x + g, q, 1) for x in payloads]
                    for i in range(len(payloads)):
                        for j in range(i, len(payloads)):
                            u = payloads[i] + g
                            v = payloads[j] + g
                            _, dsl, dbox = raw_seqlev_and_dbox(u, v, 1)
                            assert dbox == dsl, f"Lemma 1 failed: u={u}, v={v}"
                            edge_identities_checked += 1

                            disj = not bool(balls[i] & balls[j])
                            assert disj == (dbox >= 3) == (dsl >= 3)
                            if q ** len(u) <= 64:
                                dw = raw_delta_win(u, v, q)
                                assert disj == (dw >= 3)
                                four_way_equiv_checked += 1

    # Reproduce exact q=4, m=4 diagnostic histograms for ACC, AAC, ACG
    w_q4_m4 = list(itertools.product(range(4), repeat=4))
    q4_m4_hist: Dict[str, Dict[str, int]] = {}
    for name, g in [("ACC", (0, 1, 1)), ("AAC", (0, 0, 1)), ("ACG", (0, 1, 2))]:
        hist: Dict[str, int] = {}
        for i in range(len(w_q4_m4)):
            for j in range(i + 1, len(w_q4_m4)):
                if raw_lev(w_q4_m4[i], w_q4_m4[j]) >= 3:
                    _, dsl, dbox = raw_seqlev_and_dbox(w_q4_m4[i] + g, w_q4_m4[j] + g, 1)
                    assert dbox == dsl >= 3
                    hist[str(dbox)] = hist.get(str(dbox), 0) + 1
                    edge_identities_checked += 1
        q4_m4_hist[name] = hist
    assert q4_m4_hist["ACC"] == {"3": 15651, "4": 7191}
    assert q4_m4_hist["AAC"] == {"3": 15670, "4": 7172}
    assert q4_m4_hist["ACG"] == {"3": 15648, "4": 7194}

    # Verify t=2 off-diagonal separation witness g=00001, x=00011, y=11102, p=0101102000
    g_t2 = (0, 0, 0, 0, 1)
    x_t2 = (0, 0, 0, 1, 1)
    y_t2 = (1, 1, 1, 0, 2)
    p_t2 = (0, 1, 0, 1, 1, 0, 2, 0, 0, 0)
    assert raw_lev(x_t2, y_t2) == 5
    mat_t2 = raw_wf_matrix(x_t2 + g_t2, y_t2 + g_t2)
    dl_t2, dsl_t2, dbox_t2 = raw_seqlev_and_dbox(x_t2 + g_t2, y_t2 + g_t2, 2)
    assert dl_t2 == 5 and dsl_t2 == 5 and dbox_t2 == 4 and mat_t2[9][8] == 4
    assert mat_t2[9][9] == 5 and mat_t2[8][8] == 5  # Diagonal entries still right-cancel!
    assert phys_window_member(x_t2 + g_t2, p_t2, 3, 2)
    assert phys_window_member(y_t2 + g_t2, p_t2, 3, 2)

    return {
        "L0_empty_guard_failure_verified": True,
        "t1_dbox_eq_dsl_identities_checked": edge_identities_checked,
        "t1_four_way_equivalences_with_deltawin_checked": four_way_equiv_checked,
        "q4_m4_histograms": q4_m4_hist,
        "t2_off_diagonal_witness_physically_verified": True,
    }


def lemma2_self_shift_ok(g: Sequence[int], t: int) -> bool:
    """Exact Lemma 2 row-m self-shift condition for L >= 2t + 1."""
    length = len(g)
    if length < 2 * t + 1:
        return False
    i_set = {(p, qp) for qp in range(length - t, length + 1) for p in range(qp, length + 1)}
    i_set |= {(length, qp) for qp in range(length - 2 * t, length + 1)}
    for p, qp in i_set:
        for mp in range(1, min(p, 2 * t) + 1):
            if raw_lev(g[:qp], g[mp:p]) < min(mp, 2 * t + 1 - mp):
                return False
    return True


def audit_lemma2_and_thm1() -> Dict[str, Any]:
    """Adversarially test every row-m and column-m' intermediate step of Lemma 2 and Theorem 1."""
    rng = random.Random(31415926)
    row_split_exact_checks = 0
    subcase_3b_checks = 0
    thm1_guard_checks = 0
    thm1_lifted_pair_checks = 0

    # 1. Exact row-m DP split identity & sign regimes (+d including d > 2t+1 when L > 2t+1, and -m')
    for q in (2, 3, 4):
        for t, g in [(1, (1, 1, 0)), (1, (1, 1, 0, 0, 1, 0)), (2, (1, 1, 1, 0, 0))]:
            assert lemma2_self_shift_ok(g, t)
            length = len(g)
            i_set = {(p, qp) for qp in range(length - t, length + 1) for p in range(qp, length + 1)}
            i_set |= {(length, qp) for qp in range(length - 2 * t, length + 1)}
            for m in (1, 2, 3, 5, 7):
                for _ in range(12):
                    x = tuple(rng.randrange(q) for _ in range(m))
                    y = tuple(rng.randrange(q) for _ in range(m))
                    dxy = raw_lev(x, y)
                    for p, qp in i_set:
                        u_sub = x + g[:p]
                        v_sub = y + g[:qp]
                        lhs = raw_lev(u_sub, v_sub)
                        best_split = min(
                            raw_lev(x, v_sub[:js]) + raw_lev(g[:p], v_sub[js:])
                            for js in range(len(v_sub) + 1)
                        )
                        assert lhs == best_split
                        row_split_exact_checks += 1
                        if dxy >= 2 * t + 1:
                            assert lhs >= 2 * t + 1

    # 2. Explicitly test Subcase 3b (p < m' <= 2t) at t=2, L=5: (p, q', m') = (3, 3, 4)
    for q in (2, 3, 4):
        g = (1, 1, 1, 0, 0)
        for w in itertools.product(range(q), repeat=4):
            e2 = raw_lev(g[:3], w + g[:3])
            assert e2 >= 4  # t + 2 = 4
            subcase_3b_checks += 1

    # 3. Test Theorem 1 for BOTH (t, t+1) and (t+1, t) across t = 1..10,
    # including heterogeneous multi-symbol disjoint blocks B1 in {0,1}^*, B2 in {2,3}^*!
    for t in range(1, 11):
        s1 = (1,) * t + (0,) * (t + 1)
        s2 = (1,) * (t + 1) + (0,) * t
        s1_alt = tuple(i % 2 for i in range(t)) + tuple(2 + (i % 2) for i in range(t + 1))
        s2_alt = tuple(i % 2 for i in range(t + 1)) + tuple(2 + (i % 2) for i in range(t))
        for s in (s1, s2, s1_alt, s2_alt):
            assert lemma2_self_shift_ok(s, t)
            thm1_guard_checks += 1

    # 4. Adversarial payload falsification attempt at t = 1, 2, 3, 4 across m = 2t+1 .. 2t+5
    for t in (1, 2, 3, 4):
        guards_t = [
            (1,) * t + (0,) * (t + 1),
            (1,) * (t + 1) + (0,) * t,
            tuple(i % 2 for i in range(t + 1)) + tuple(2 + (i % 2) for i in range(t)),
        ]
        for q in (2, 4):
            for m in range(2 * t + 1, 2 * t + 6):
                # Construct adversarial shift/boundary payloads + random payloads
                pool: List[Word] = [
                    (0,) * (m - t) + (1,) * t,
                    (1,) * (m - t) + (0,) * t,
                    (0,) * (m - t - 1) + (1,) * (t + 1),
                    (1,) * (m - t - 1) + (0,) * (t + 1),
                    tuple(i % q for i in range(m)),
                    tuple((i + 1) % q for i in range(m)),
                ]
                for _ in range(24):
                    pool.append(tuple(rng.randrange(q) for _ in range(m)))
                pool = list(dict.fromkeys(pool))
                for i in range(len(pool)):
                    for j in range(i + 1, len(pool)):
                        if raw_lev(pool[i], pool[j]) >= 2 * t + 1:
                            for g in guards_t:
                                if max(g) < q:
                                    _, _, dbox = raw_seqlev_and_dbox(pool[i] + g, pool[j] + g, t)
                                    assert dbox >= 2 * t + 1
                                    thm1_lifted_pair_checks += 1

    return {
        "row_split_dp_identities_checked": row_split_exact_checks,
        "subcase_3b_p_lt_mprime_checks": subcase_3b_checks,
        "thm1_self_shift_verified_t_1_to_10": thm1_guard_checks,
        "thm1_adversarial_lifted_pairs_t_1_to_4": thm1_lifted_pair_checks,
    }


def audit_thm2_and_cor1() -> Dict[str, Any]:
    """Independently verify Theorem 2 (closed-form counterexamples + exhaustive counts) and Corollary 1."""
    closed_form_verified = 0
    for q in (2, 3, 4):
        for length in (1, 2, 3):
            for g in itertools.product(range(q), repeat=length):
                is_valid = length == 3 and g[0] != g[2]
                if not is_valid:
                    a = g[0]
                    b = g[1] if (length >= 2 and g[1] != a) else next(c for c in range(q) if c != a)
                    for m in range(3, 11):
                        xm = (a,) * (m - 1) + (b,)
                        ym = (a,) * (m - 3) + (b, b, a)
                        assert len(xm) == m and len(ym) == m
                        assert raw_lev(xm, ym) == 3
                        if all(ch == a for ch in g):
                            pm = (a,) * (m - 2) + (b,) + (a,) * (length + 1)
                        elif length == 2:
                            pm = (a,) * (m - 3) + (b, a, a, b, a)
                        else:
                            pm = (a,) * (m - 3) + (b, a, a, b, a, b)
                        assert len(pm) == m + length
                        assert phys_window_member(xm + g, pm, q, 1)
                        assert phys_window_member(ym + g, pm, q, 1)
                        closed_form_verified += 1

    # Exhaustive check of all guards L=1,2,3 across (q=2, m=1..8), (q=3, m=1..6), (q=4, m=1..5)
    exhaustive_counts: Dict[str, Any] = {}
    for q, max_m in [(2, 8), (3, 6), (4, 5)]:
        valid_by_L = {1: 0, 2: 0, 3: 0}
        for length in (1, 2, 3):
            for rgs in all_rgs(length):
                if max(rgs) >= q:
                    continue
                orb_sz = 1
                for idx in range(max(rgs) + 1):
                    orb_sz *= q - idx

                failed_m0: Optional[int] = None
                for m in range(1, max_m + 1):
                    words = list(itertools.product(range(q), repeat=m))
                    # Build B_1 inverted index via physical balls
                    inv_b1: Dict[Word, List[int]] = {}
                    for wi, w in enumerate(words):
                        for p in raw_phys_window_ball(w + rgs, q, 1):
                            inv_b1.setdefault(p, []).append(wi)
                    for lst in inv_b1.values():
                        if len(lst) > 1:
                            for a_i in range(len(lst)):
                                for b_i in range(a_i + 1, len(lst)):
                                    w1, w2 = words[lst[a_i]], words[lst[b_i]]
                                    if raw_lev(w1, w2) >= 3:
                                        failed_m0 = m
                                        break
                                if failed_m0 is not None:
                                    break
                        if failed_m0 is not None:
                            break
                    if failed_m0 is not None:
                        break

                if length == 3 and rgs[0] != rgs[2]:
                    assert failed_m0 is None
                    valid_by_L[length] += orb_sz
                else:
                    assert failed_m0 == 3
        assert valid_by_L == {1: 0, 2: 0, 3: q * q * (q - 1)}
        exhaustive_counts[str(q)] = valid_by_L

    # Audit Corollary 1 homopolymer boundary rules (including m < h vs m >= h!)
    homo_checks = 0
    # Confirm m >= h hypothesis in Cor 1(1) is sharp: at q=2, h=2, m=1 < h, g=011 preserves S_2(4, 2) for ALL x!
    assert all(max_homopolymer((c,) + (0, 1, 1)) <= 2 for c in range(2))

    for q in (2, 3, 4):
        for h in (1, 2, 3):
            if (q, h) == (2, 1):
                continue
            valid_g = [g for g in itertools.product(range(q), repeat=3) if g[0] != g[2]]
            for m in range(1, 6):
                sm = [w for w in itertools.product(range(q), repeat=m) if max_homopolymer(w) <= h]
                if m >= h:
                    # Zero unrestricted S_q(m+3, h)-preserving constant guards for m >= h
                    assert not any(all(max_homopolymer(x + g) <= h for x in sm) for g in valid_g)
                for g in valid_g:
                    r_lead = 2 if g[0] == g[1] else 1
                    g_ok = max_homopolymer(g) <= h
                    for x in sm:
                        lhs = max_homopolymer(x + g) <= h
                        rhs = g_ok and (tail_run(x, g[0]) <= h - r_lead)
                        assert lhs == rhs
                        homo_checks += 1

    return {
        "closed_form_counterexamples_physically_verified": closed_form_verified,
        "exhaustive_valid_counts_by_q": exhaustive_counts,
        "homopolymer_boundary_equivalences_checked": homo_checks,
        "cor1_part1_m_ge_h_sharpness_verified": True,
    }


def c1_to_c4_formula(g: Sequence[int]) -> bool:
    assert len(g) == 5
    g1, g2, g3, g4, g5 = g
    return (
        (g1 not in (g4, g5))
        and (g2 != g5)
        and (not (g2 == g4 and g3 in (g1, g5)))
        and (not (g2 == g3 == g4))
    )


def audit_thm3() -> Dict[str, Any]:
    """Deep adversarial audit of Theorem 3:
    (a) (iii) <=> (iv) across all 52 Bell patterns and exact polynomial N_2(q) for q=2..6;
    (b) Exhaustive + adversarial + multi-length stress test of `01213` (`abcbd`);
    (c) Independent physical B_2 collision search & verification for ALL 23 short (L=1..4) patterns
        and ALL 35 excluded L=5 Bell patterns (never relying on failure of Lemma 2 alone!);
    (d) Exact diagnostic of binary `01011` at m=5 vs m=6;
    (e) Restricted S_3(m, 1) failure check at m=5 and m=6 for all 8 patterns in S_3(5, 1).
    """
    # (a) Verify (iii) <=> (iv) across all 52 canonical L=5 patterns and count polynomial for q=2..6
    rgs_52 = all_rgs(5)
    assert len(rgs_52) == 52
    valid_rgs_17: List[Word] = []
    invalid_rgs_35: List[Word] = []
    for r in rgs_52:
        ss = lemma2_self_shift_ok(r, 2)
        cf = c1_to_c4_formula(r)
        assert ss == cf
        if cf:
            valid_rgs_17.append(r)
        else:
            invalid_rgs_35.append(r)
    assert len(valid_rgs_17) == 17 and len(invalid_rgs_35) == 35

    poly_counts: Dict[str, int] = {}
    for q in range(2, 7):
        cnt = sum(
            0 if max(r) >= q else math.prod(q - i for i in range(max(r) + 1))
            for r in valid_rgs_17
        )
        poly_expected = q * (q - 1) * (q**3 - 2 * q**2 - 2 * q + 6)
        assert cnt == poly_expected
        poly_counts[str(q)] = cnt

    # (b) CRITICAL ADVERSARIAL STRESS TEST ON `01213` (`abcbd`)
    g_abcbd = (0, 1, 2, 1, 3)
    assert c1_to_c4_formula(g_abcbd) and lemma2_self_shift_ok(g_abcbd, 2)
    assert len(set(g_abcbd[:2]) & set(g_abcbd[2:])) == 1  # NOT 2|3 disjoint
    assert len(set(g_abcbd[:3]) & set(g_abcbd[3:])) == 1  # NOT 3|2 disjoint

    # b1. Exhaustive column-m' suffix check on 01213 over q=4 and q=5 for all w in Sigma_q^{m'}
    abcbd_suffix_checks = 0
    i_5_2 = {(p, qp) for qp in range(3, 6) for p in range(qp, 6)} | {(5, qp) for qp in range(1, 6)}
    for q in (4, 5):
        for p, qp in i_5_2:
            for mp in range(1, min(p, 4) + 1):
                for w in itertools.product(range(q), repeat=mp):
                    assert raw_lev(g_abcbd[:p], w + g_abcbd[:qp]) >= min(mp, 5 - mp)
                    abcbd_suffix_checks += 1

    # b2. EXHAUSTIVE payload pair check at q=4, m=5 (all C(1024, 2) = 523,776 pairs!)
    w_q4_m5 = list(itertools.product(range(4), repeat=5))
    e2_q4_inv: Dict[Word, List[int]] = {}
    for idx, w in enumerate(w_q4_m5):
        for z in raw_edit_ball(w, 4, 2):
            e2_q4_inv.setdefault(z, []).append(idx)
    close_q4_m5: Set[Tuple[int, int]] = set()
    for lst in e2_q4_inv.values():
        if len(lst) > 1:
            for a_i in range(len(lst)):
                i1 = lst[a_i]
                for b_i in range(a_i + 1, len(lst)):
                    i2 = lst[b_i]
                    close_q4_m5.add((i1, i2) if i1 < i2 else (i2, i1))

    abcbd_q4_m5_far_pairs = 0
    for i1 in range(len(w_q4_m5)):
        u_lift = w_q4_m5[i1] + g_abcbd
        for i2 in range(i1 + 1, len(w_q4_m5)):
            if (i1, i2) not in close_q4_m5:
                abcbd_q4_m5_far_pairs += 1
                _, _, dbox = raw_seqlev_and_dbox(u_lift, w_q4_m5[i2] + g_abcbd, 2)
                assert dbox >= 5

    # b3. Adversarial boundary + RGS-orbit + random stress test of `01213` at q=4,5 and m=5,6,7,8,9
    rng = random.Random(27182818)
    abcbd_larger_m_pairs = 0
    guard_frags: List[Word] = [
        (0,), (1,), (2,), (3,),
        (0, 1), (1, 2), (2, 1), (1, 3), (2, 3), (0, 2),
        (0, 1, 2), (1, 2, 1), (2, 1, 3), (0, 2, 1), (1, 1, 3),
        (0, 1, 2, 1), (1, 2, 1, 3),
    ]
    for q in (4, 5):
        for m in (6, 7, 8, 9):
            adv_words: Set[Word] = set()
            # Boundary-engineered payloads ending in guard fragments
            for frag in guard_frags:
                if len(frag) < m:
                    for fill in range(q):
                        adv_words.add((fill,) * (m - len(frag)) + frag)
                        adv_words.add(frag + (fill,) * (m - len(frag)))
            # Canonical RGS representatives (for m <= 6)
            if m <= 6:
                for r in all_rgs(m):
                    if max(r) < q:
                        adv_words.add(r)
            # Random words
            while len(adv_words) < 110:
                adv_words.add(tuple(rng.randrange(q) for _ in range(m)))
            adv_list = sorted(adv_words)
            for i1 in range(len(adv_list)):
                for i2 in range(i1 + 1, len(adv_list)):
                    if raw_lev(adv_list[i1], adv_list[i2]) >= 5:
                        _, _, dbox = raw_seqlev_and_dbox(
                            adv_list[i1] + g_abcbd, adv_list[i2] + g_abcbd, 2
                        )
                        assert dbox >= 5
                        abcbd_larger_m_pairs += 1

    # (c) INDEPENDENT PHYSICAL B_2 COLLISION SEARCH FOR ALL 23 SHORT PATTERNS (L=1..4)
    #     AND ALL 35 EXCLUDED L=5 PATTERNS!
    short_23_witnesses: List[Dict[str, Any]] = []
    for length in (1, 2, 3, 4):
        for r in all_rgs(length):
            q_min = max(2, max(r) + 1)
            pool5 = list(itertools.product(range(q_min), repeat=5))
            found = None
            for i1 in range(len(pool5)):
                for i2 in range(i1 + 1, len(pool5)):
                    if raw_lev(pool5[i1], pool5[i2]) >= 5:
                        p_col = independent_b2_collision_find(pool5[i1] + r, pool5[i2] + r, q_min, 2)
                        if p_col is not None:
                            # Also verify left-padding for m = 5..8!
                            for pad_k in range(0, 4):
                                pad = (r[0],) * pad_k
                                assert raw_lev(pad + pool5[i1], pad + pool5[i2]) == 5
                                assert phys_window_member(pad + pool5[i1] + r, pad + p_col, q_min, 2)
                                assert phys_window_member(pad + pool5[i2] + r, pad + p_col, q_min, 2)
                            found = {
                                "L": length,
                                "rgs": word_to_str(r),
                                "q_min": q_min,
                                "m0": 5,
                                "x": word_to_str(pool5[i1]),
                                "y": word_to_str(pool5[i2]),
                                "p": word_to_str(p_col),
                            }
                            break
                if found is not None:
                    break
            assert found is not None, f"Failed to find B_2 collision for short guard {r}"
            short_23_witnesses.append(found)
    assert len(short_23_witnesses) == 23

    invalid_35_witnesses: List[Dict[str, Any]] = []
    m0_eq_6_patterns: List[str] = []
    for r in invalid_rgs_35:
        q_min = max(2, max(r) + 1)
        found = None
        for m_try in (5, 6):
            pool = list(itertools.product(range(q_min), repeat=m_try))
            for i1 in range(len(pool)):
                for i2 in range(i1 + 1, len(pool)):
                    if raw_lev(pool[i1], pool[i2]) >= 5:
                        p_col = independent_b2_collision_find(pool[i1] + r, pool[i2] + r, q_min, 2)
                        if p_col is not None:
                            for pad_k in range(0, 3):
                                pad = (r[0],) * pad_k
                                assert raw_lev(pad + pool[i1], pad + pool[i2]) >= 5
                                assert phys_window_member(pad + pool[i1] + r, pad + p_col, q_min, 2)
                                assert phys_window_member(pad + pool[i2] + r, pad + p_col, q_min, 2)
                            found = {
                                "rgs": word_to_str(r),
                                "q_min": q_min,
                                "m0": m_try,
                                "x": word_to_str(pool[i1]),
                                "y": word_to_str(pool[i2]),
                                "p": word_to_str(p_col),
                            }
                            break
                if found is not None:
                    break
            if found is not None:
                break
        assert found is not None, f"CRITICAL: Excluded Bell pattern {r} did NOT collide!"
        if found["m0"] == 6:
            m0_eq_6_patterns.append(word_to_str(r))
        invalid_35_witnesses.append(found)

    assert len(invalid_35_witnesses) == 35
    assert m0_eq_6_patterns == ["01011"]

    # (d) Exact diagnostic of `01011` at q=2, m=5 (check BOTH d_box_2 and B_2!) and at q=3, m=5
    g_01011 = (0, 1, 0, 1, 1)
    bin_m5 = list(itertools.product(range(2), repeat=5))
    bin_m5_far_pairs = 0
    bin_m5_dbox_lt5 = 0
    bin_m5_b2_collisions = 0
    for i1 in range(len(bin_m5)):
        for i2 in range(i1 + 1, len(bin_m5)):
            if raw_lev(bin_m5[i1], bin_m5[i2]) >= 5:
                bin_m5_far_pairs += 1
                _, _, dbox = raw_seqlev_and_dbox(bin_m5[i1] + g_01011, bin_m5[i2] + g_01011, 2)
                if dbox < 5:
                    bin_m5_dbox_lt5 += 1
                if independent_b2_collision_find(bin_m5[i1] + g_01011, bin_m5[i2] + g_01011, 2, 2) is not None:
                    bin_m5_b2_collisions += 1
    assert bin_m5_b2_collisions == 0

    # Verify `01011` ALREADY fails at m0=5 over q=3
    ter_m5 = list(itertools.product(range(3), repeat=5))
    found_01011_q3_m5 = False
    for i1 in range(len(ter_m5)):
        for i2 in range(i1 + 1, len(ter_m5)):
            if raw_lev(ter_m5[i1], ter_m5[i2]) >= 5:
                p_col = independent_b2_collision_find(ter_m5[i1] + g_01011, ter_m5[i2] + g_01011, 3, 2)
                if p_col is not None:
                    found_01011_q3_m5 = True
                    break
        if found_01011_q3_m5:
            break
    assert found_01011_q3_m5

    # Also verify binary L=5 survivors exhaustively through m=7
    bin_L5_survivors_m7: List[str] = []
    for r in all_rgs(5):
        if max(r) >= 2:
            continue
        failed = False
        for m_try in (5, 6, 7):
            pool = list(itertools.product(range(2), repeat=m_try))
            # Use E_2 close filter
            e2_inv: Dict[Word, List[int]] = {}
            for wi, w in enumerate(pool):
                for z in raw_edit_ball(w, 2, 2):
                    e2_inv.setdefault(z, []).append(wi)
            close_pairs: Set[Tuple[int, int]] = set()
            for lst in e2_inv.values():
                for a_i in range(len(lst)):
                    for b_i in range(a_i + 1, len(lst)):
                        i1, i2 = lst[a_i], lst[b_i]
                        close_pairs.add((i1, i2) if i1 < i2 else (i2, i1))
            for i1 in range(len(pool)):
                for i2 in range(i1 + 1, len(pool)):
                    if (i1, i2) not in close_pairs:
                        if independent_b2_collision_find(pool[i1] + r, pool[i2] + r, 2, 2) is not None:
                            failed = True
                            break
                if failed:
                    break
            if failed:
                break
        if not failed:
            bin_L5_survivors_m7.append(word_to_str(r))
            bin_L5_survivors_m7.append(word_to_str(tuple(1 - c for c in r)))
    assert sorted(bin_L5_survivors_m7) == ["00011", "00111", "11000", "11100"]

    # (e) Check all 8 canonical patterns in S_3(5, 1) on restricted payloads {x in S_3(m, 1) : x_m != g_1}
    #     at BOTH m=5 and m=6!
    s3_5_1_patterns = [r for r in all_rgs(5) if max(r) <= 2 and max_homopolymer(r) <= 1]
    assert len(s3_5_1_patterns) == 8
    s3_5_1_min_fail: Dict[str, int] = {}
    for r in s3_5_1_patterns:
        f_m: Optional[int] = None
        for m_try in (5, 6):
            s_pool = [
                w
                for w in itertools.product(range(3), repeat=m_try)
                if max_homopolymer(w) <= 1 and w[-1] != r[0]
            ]
            for i1 in range(len(s_pool)):
                for i2 in range(i1 + 1, len(s_pool)):
                    if raw_lev(s_pool[i1], s_pool[i2]) >= 5:
                        p_col = independent_b2_collision_find(s_pool[i1] + r, s_pool[i2] + r, 3, 2)
                        if p_col is not None:
                            f_m = m_try
                            break
                if f_m is not None:
                    break
            if f_m is not None:
                break
        assert f_m is not None
        s3_5_1_min_fail[word_to_str(r)] = f_m

    # (f) Compact symbolic counterexample templates covering ALL 23 short (L=1..4)
    #     and ALL 35 excluded L=5 canonical patterns!
    symbolic_short_hits = 0
    for length in (1, 2, 3, 4):
        for r in all_rgs(length):
            qm = max(2, max(r) + 1)
            g1 = r[0]
            b = 1 if g1 == 0 else 0
            cands_s: List[Tuple[Word, Word]] = [
                ((g1, g1, g1, g1, b), (b, b, b, b, g1)),
                ((g1, g1, g1, b, b), (b, b, b, g1, g1)),
            ]
            if length >= 3:
                cands_s.append(((g1, g1, g1, r[1], r[2]), (b, b, b, g1, g1)))
            if length == 4:
                cands_s.append(((g1, g1, g1, b, b), (b, b, b, r[2], r[3])))
                cands_s.append(((g1, g1, g1, r[2], r[3]), (b, b, b, g1, g1)))
            assert any(
                raw_lev(x, y) >= 5
                and independent_b2_collision_find(x + r, y + r, qm, 2) is not None
                for x, y in cands_s
            )
            symbolic_short_hits += 1
    assert symbolic_short_hits == 23

    symbolic_L5_hits = 0
    for r in invalid_rgs_35:
        qm = max(2, max(r) + 1)
        g1, g2, g3, g4, g5 = r
        b = 1 if g1 == 0 else 0
        cands_5: List[Tuple[Word, Word]] = [
            ((g1, g1, g1, g1, b), (b, b, b, b, g1)),
            ((g1, g1, g1, b, b), (b, b, b, g1, g1)),
            ((g1, g1, g1, b, b), (b, b, b, g3, g4)),
            ((g1, g1, g1, g2, g3), (b, b, b, g1, g1)),
        ]
        if qm >= 3:
            c = next(z for z in range(qm) if z not in (g1, b))
            cands_5.extend(
                [
                    ((g1, g1, g1, c, c), (b, c, c, g1, b)),
                    ((g1, g1, c, c, c), (c, c, g1, g1, b)),
                ]
            )
        else:
            # Unique binary m0=6 template (g1^3 b^2 g1, b^3 g1^2 b) for 01011
            cands_5.append(((g1, g1, g1, b, b, g1), (b, b, b, g1, g1, b)))
        assert any(
            raw_lev(x, y) >= 5
            and independent_b2_collision_find(x + r, y + r, qm, 2) is not None
            for x, y in cands_5
        )
        symbolic_L5_hits += 1
    assert symbolic_L5_hits == 35

    # (g) Bonus diagnostic at t=3, L=7 on Lemma 2 self-shift (sufficiency check)
    rgs_7 = all_rgs(7)
    lemma2_valid_t3 = [r for r in rgs_7 if lemma2_self_shift_ok(r, 3)]
    bin_lemma2_t3 = [word_to_str(r) for r in lemma2_valid_t3 if max(r) < 2]
    assert bin_lemma2_t3 == ["0000111", "0001111"]

    return {
        "valid_bell_orbits_count": len(valid_rgs_17),
        "excluded_bell_orbits_count": len(invalid_rgs_35),
        "polynomial_N2_verified_q_2_to_6": poly_counts,
        "abcbd_01213_stress_test": {
            "suffix_column_split_checks_q4_q5": abcbd_suffix_checks,
            "exhaustive_q4_m5_dL_ge_5_pairs_verified": abcbd_q4_m5_far_pairs,
            "adversarial_and_random_q4_q5_m6_to_9_pairs_verified": abcbd_larger_m_pairs,
            "d_box_2_lt_5_violations": 0,
        },
        "short_L1_to_L4_all_23_physically_refuted": len(short_23_witnesses),
        "excluded_L5_all_35_physically_refuted": len(invalid_35_witnesses),
        "symbolic_template_coverage": {
            "short_L1_to_L4_covered": symbolic_short_hits,
            "excluded_L5_covered": symbolic_L5_hits,
        },
        "unique_m0_eq_6_canonical_pattern": m0_eq_6_patterns,
        "binary_01011_m5_diagnostic": {
            "binary_m5_pairs_with_dL_ge_5": bin_m5_far_pairs,
            "pairs_with_dbox2_lt_5": bin_m5_dbox_lt5,
            "pairs_with_B2_collision": bin_m5_b2_collisions,
            "fails_at_m5_for_q3": found_01011_q3_m5,
        },
        "binary_L5_survivors_through_m7": sorted(bin_L5_survivors_m7),
        "ternary_S3_5_1_restricted_minimal_failure_m": s3_5_1_min_fail,
        "bonus_t3_L7_lemma2_diagnostic": {
            "bell_B7_total": len(rgs_7),
            "lemma2_valid_orbits": len(lemma2_valid_t3),
            "binary_lemma2_canonical_orbits": bin_lemma2_t3,
        },
    }


def audit_author_json_checkpoint() -> Dict[str, Any]:
    """Independently audit every witness and numerical entry in guards/result_guard_characterization.json."""
    here = os.path.dirname(os.path.abspath(__file__))
    author_json_path = os.path.normpath(
        os.path.join(here, "..", "..", "guards", "result_guard_characterization.json")
    )
    with open(author_json_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)

    assert data["ALL_OK"] is True
    witnesses_physically_checked = 0

    # Check all t=1 first_B1_failure witnesses across q=2, 3, 4
    for q_str, q_block in data["t1_characterization"]["by_alphabet_q"].items():
        q = int(q_str)
        assert q_block["L3_exact_universal_count_q2_qminus1"] == q * q * (q - 1)
        for orb in q_block["canonical_orbits"]:
            if not orb["valid_universal"]:
                bf = orb["first_B1_failure"]
                g = str_to_word(orb["canonical_guard"])
                x = str_to_word(bf["x"])
                y = str_to_word(bf["y"])
                p = str_to_word(bf["window"])
                assert raw_lev(x, y) >= 3
                assert phys_window_member(x + g, p, q, 1)
                assert phys_window_member(y + g, p, q, 1)
                witnesses_physically_checked += 1

    # Check all t=2 witnesses in binary L=4, binary L=5, short L=1..4, canonical L=5, 01011 q=3, sep, and S_3(5,1)
    t2 = data["t2_characterization"]
    for rec in t2["binary_L4_exhaustive_m1_to_8"]:
        g = str_to_word(rec["canonical_guard"])
        mf = rec["minimal_failure"]
        x, y, p = str_to_word(mf["x"]), str_to_word(mf["y"]), str_to_word(mf["window"])
        assert raw_lev(x, y) >= 5
        assert phys_window_member(x + g, p, 2, 2) and phys_window_member(y + g, p, 2, 2)
        witnesses_physically_checked += 1

    for rec in t2["binary_L5_exhaustive_m1_to_8_and_m9_survivors"]:
        if not rec["self_shift_and_formula_valid"]:
            g = str_to_word(rec["canonical_guard"])
            mf = rec["minimal_failure"]
            x, y, p = str_to_word(mf["x"]), str_to_word(mf["y"]), str_to_word(mf["window"])
            assert raw_lev(x, y) >= 5
            assert phys_window_member(x + g, p, 2, 2) and phys_window_member(y + g, p, 2, 2)
            witnesses_physically_checked += 1

    for rec in t2["short_L1_to_L4_canonical_failures_all_q"]:
        g = str_to_word(rec["canonical_guard"])
        qm = int(rec["q_min"])
        x, y, p = str_to_word(rec["x"]), str_to_word(rec["y"]), str_to_word(rec["window"])
        assert raw_lev(x, y) >= 5
        assert phys_window_member(x + g, p, qm, 2) and phys_window_member(y + g, p, qm, 2)
        witnesses_physically_checked += 1

    for rec in t2["canonical_L5_52_patterns_all_q"]:
        if not rec["valid_universal"]:
            g = str_to_word(rec["canonical_guard"])
            mc = rec["minimal_counterexample"]
            qm = int(mc["q_min"])
            x, y, p = str_to_word(mc["x"]), str_to_word(mc["y"]), str_to_word(mc["window"])
            assert raw_lev(x, y) >= 5
            assert phys_window_member(x + g, p, qm, 2) and phys_window_member(y + g, p, qm, 2)
            witnesses_physically_checked += 1

    w_q3 = t2["unique_binary_m6_orbit_01011_q3_m5_witness"]
    g0, x0, y0, p0 = (
        str_to_word(w_q3["guard"]),
        str_to_word(w_q3["x_q3_m5"]),
        str_to_word(w_q3["y_q3_m5"]),
        str_to_word(w_q3["window"]),
    )
    assert raw_lev(x0, y0) == 5
    assert phys_window_member(x0 + g0, p0, 3, 2) and phys_window_member(y0 + g0, p0, 3, 2)
    witnesses_physically_checked += 1

    for rec in t2["ternary_S3_5_1_restricted_payload_failures"]:
        g = str_to_word(rec["canonical_guard"])
        x, y, p = str_to_word(rec["x"]), str_to_word(rec["y"]), str_to_word(rec["window"])
        assert max_homopolymer(x + g) == 1 and max_homopolymer(y + g) == 1
        assert raw_lev(x, y) >= 5
        assert phys_window_member(x + g, p, 3, 2) and phys_window_member(y + g, p, 3, 2)
        witnesses_physically_checked += 1

    return {
        "author_json_witnesses_physically_verified": witnesses_physically_checked,
        "discrepancies_found": 0,
    }


def run_referee_suite() -> Dict[str, Any]:
    t0 = time.time()
    prim = audit_primitives()
    lem1 = audit_lemma1()
    lem2_thm1 = audit_lemma2_and_thm1()
    thm2_cor1 = audit_thm2_and_cor1()
    thm3 = audit_thm3()
    json_audit = audit_author_json_checkpoint()
    elapsed = round(time.time() - t0, 3)

    return {
        "referee_script": "referee_verify_guards.py",
        "independent_from_author_code": True,
        "primitives_audit": prim,
        "lemma1_audit": lem1,
        "lemma2_and_thm1_audit": lem2_thm1,
        "thm2_and_cor1_audit": thm2_cor1,
        "thm3_audit": thm3,
        "author_checkpoint_audit": json_audit,
        "elapsed_sec": elapsed,
        "ALL_REFEREE_CHECKS_PASS": True,
    }


def main() -> None:
    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(out_dir, "result_referee_guards.json")
    res = run_referee_suite()
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=2)

    print("=== Independent Referee Suite: Constant Terminal Guards ===")
    print(f"1. Primitives & physical-ball equivalences: {res['primitives_audit']}")
    print(f"2. Lemma 1 edge cases & t=2 separation: {res['lemma1_audit']['t1_dbox_eq_dsl_identities_checked']} checks")
    print(f"3. Lemma 2 & Theorem 1 (t=1..10): {res['lemma2_and_thm1_audit']}")
    print(f"4. Theorem 2 & Corollary 1: {res['thm2_and_cor1_audit']}")
    print(f"5. Theorem 3 (`01213` stress test & 35/35 Bell refutations): {res['thm3_audit']}")
    print(f"6. Author JSON physical witness audit: {res['author_checkpoint_audit']}")
    print(f"Saved referee JSON to: {out_path}")
    print(f"ALL_REFEREE_CHECKS_PASS = {res['ALL_REFEREE_CHECKS_PASS']} in {res['elapsed_sec']}s")


if __name__ == "__main__":
    main()
