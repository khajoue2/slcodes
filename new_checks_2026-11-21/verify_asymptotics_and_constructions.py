"""Exhaustive verification for Theorem F (prefix-padding & sandwich),
Theorem G (constant-suffix isolated-to-windowed lifting),
Theorem H (P3(b) unbounded asymptotic separation alpha_ball / A_CF -> inf),
and P4 (constrained single-indel lower bounds via binary VT & non-binary Tenengolts).

Pure Python 3.12 standard library only. Import-safe (all execution behind __main__).
Saves all machine-readable outputs to `new_checks_2026-11-21/result_asymptotics.json`.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import random
import time
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

Word = Tuple[int, ...]


def format_word(w: Word, q: int) -> str:
    """Format a tuple of integer symbols cleanly."""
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


def dp_distances(a: Sequence[int], b: Sequence[int], t: int) -> Tuple[int, int, int]:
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


def window_ball(w: Word, q: int, t: int) -> Set[Word]:
    """Exact fixed-window read ball B_t(w) = {win_n(x * z) : d_L(w, x) <= t}."""
    n = len(w)
    cur: Set[Word] = {w}
    for _ in range(t):
        nxt: Set[Word] = set(cur)
        for x in cur:
            lx = len(x)
            for i in range(lx):
                nxt.add(x[:i] + x[i + 1 :])
                xi = x[i]
                for a in range(q):
                    if a != xi:
                        nxt.add(x[:i] + (a,) + x[i + 1 :])
            for i in range(lx + 1):
                for a in range(q):
                    nxt.add(x[:i] + (a,) + x[i:])
        cur = nxt

    ball: Set[Word] = set()
    for x in cur:
        lx = len(x)
        if lx >= n:
            ball.add(x[:n])
        else:
            for pad in itertools.product(range(q), repeat=n - lx):
                ball.add(x + pad)
    return ball


def window_overlap_dp(u: Sequence[int], v: Sequence[int], t: int) -> bool:
    """Exact O(n t^3) alphabet-independent decision procedure for B_t(u) cap B_t(v) != empty."""
    n = len(u)
    assert len(v) == n
    inf = t + 1
    # State at layer l: dict[(a, b, cu)] -> min cv
    layer: Dict[Tuple[int, int, int], int] = {(0, 0, 0): 0}

    def close_deletions(states: Dict[Tuple[int, int, int], int], ell: int) -> Dict[Tuple[int, int, int], int]:
        # Propagate intra-layer deletions in u and v in increasing order of (a, b)
        a_lo = max(0, ell - t)
        a_hi = min(n, ell + t)
        res = dict(states)
        for a in range(a_lo, a_hi + 1):
            for b in range(a_lo, a_hi + 1):
                for cu in range(t + 1):
                    cv = res.get((a, b, cu), inf)
                    if cv > t:
                        continue
                    # Delete u[a] (only if a < n and cu + 1 <= t)
                    if a < n and cu + 1 <= t and (a + 1) <= a_hi:
                        k1 = (a + 1, b, cu + 1)
                        if cv < res.get(k1, inf):
                            res[k1] = cv
                    # Delete v[b] (only if b < n and cv + 1 <= t)
                    if b < n and cv + 1 <= t and (b + 1) <= a_hi:
                        k2 = (a, b + 1, cu)
                        if cv + 1 < res.get(k2, inf):
                            res[k2] = cv + 1
        return res

    layer = close_deletions(layer, 0)
    for ell in range(n):
        nxt: Dict[Tuple[int, int, int], int] = {}
        n_lo = max(0, ell + 1 - t)
        n_hi = min(n, ell + 1 + t)

        def relax(a: int, b: int, cu: int, cv: int) -> None:
            if cu <= t and cv <= t and n_lo <= a <= n_hi and n_lo <= b <= n_hi:
                k = (a, b, cu)
                if cv < nxt.get(k, inf):
                    nxt[k] = cv

        for (a, b, cu), cv in layer.items():
            # Candidate emitted symbols p_ell: u[a] (if a < n), v[b] (if b < n), or dummy -1
            cands = set()
            if a < n:
                cands.add(u[a])
            if b < n:
                cands.add(v[b])
            if not cands:
                cands.add(-1)

            for sym in cands:
                # Options for u: (na, dcu)
                u_opts = []
                if a == n:
                    u_opts.append((n, 0))  # free context once all of u consumed
                else:
                    u_opts.append((a + 1, 0 if u[a] == sym else 1))  # match / sub
                    u_opts.append((a, 1))  # insert sym into u
                # Options for v: (nb, dcv)
                v_opts = []
                if b == n:
                    v_opts.append((n, 0))
                else:
                    v_opts.append((b + 1, 0 if v[b] == sym else 1))
                    v_opts.append((b, 1))

                for na, dcu in u_opts:
                    ncu = cu + dcu
                    if ncu > t:
                        continue
                    for nb, dcv in v_opts:
                        ncv = cv + dcv
                        if ncv <= t:
                            relax(na, nb, ncu, ncv)
        layer = close_deletions(nxt, ell + 1)
        if not layer:
            return False
    return bool(layer)


def max_run_length(w: Sequence[int]) -> int:
    """Maximum homopolymer run length of w."""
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


def run_count(w: Sequence[int]) -> int:
    """Number of maximal runs r(w)."""
    if not w:
        return 0
    return 1 + sum(1 for i in range(1, len(w)) if w[i] != w[i - 1])


def generate_constrained(q: int, n: int, h: int) -> List[Word]:
    """Generate all strings in S_q(n, h)."""
    out: List[Word] = []
    if n == 0:
        return [()]

    def dfs(prefix: List[int], last: int, rl: int) -> None:
        if len(prefix) == n:
            out.append(tuple(prefix))
            return
        for a in range(q):
            nrl = rl + 1 if a == last else 1
            if nrl <= h:
                prefix.append(a)
                dfs(prefix, a, nrl)
                prefix.pop()

    dfs([], -1, 0)
    return out


# =============================================================================
# 1. Theorem F (Prefix-Padding Criterion, Prefix-Monotonicity, & Sandwich)
# =============================================================================

def verify_lemma_f0_prefix_monotonicity() -> Dict:
    """Exhaustively test d_SL(a', b') <= d_SL(a, b) for all prefixes a' <= a, b' <= b."""
    results = []
    for q, n in [(2, 5), (3, 3)]:
        words = list(itertools.product(range(q), repeat=n))
        checks = 0
        violations = 0
        for i in range(len(words)):
            a = words[i]
            for j in range(i, len(words)):
                b = words[j]
                d_full = seqlev(a, b)
                for la in range(n + 1):
                    ap = a[:la]
                    for lb in range(n + 1):
                        bp = b[:lb]
                        checks += 1
                        if seqlev(ap, bp) > d_full:
                            violations += 1
        assert violations == 0
        results.append({"q": q, "n": n, "prefix_pair_checks": checks, "violations": violations})
    return {"lemma": "a' <= a, b' <= b => d_SL(a', b') <= d_SL(a, b)", "regimes": results}


def verify_theorem_f_regimes() -> Dict:
    """Exhaustively test Theorem F, its dominance position (C => F => D => Exact => SL),
    and B vs F comparison across q=2,3,4 and t=1,2."""
    regimes = [
        (2, 5, 1),
        (2, 6, 1),
        (2, 7, 1),
        (2, 8, 1),
        (2, 8, 2),
        (2, 9, 2),
        (3, 4, 1),
        (3, 5, 1),
        (3, 6, 2),
        (4, 4, 1),
        (4, 5, 1),
    ]
    rows = []
    for q, n, t in regimes:
        t0 = time.perf_counter()
        words = list(itertools.product(range(q), repeat=n))
        m = len(words)
        idx_map = {w: i for i, w in enumerate(words)}
        masks = [0] * m
        for i, w in enumerate(words):
            mk = 0
            for p in window_ball(w, q, t):
                mk |= 1 << idx_map[p]
            masks[i] = mk

        # Precompute prefix d_SL table on Sigma_q^{n-t}
        prefs = list(itertools.product(range(q), repeat=n - t))
        p_idx = {p: i for i, p in enumerate(prefs)}
        np = len(prefs)
        p_dsl = [[0] * np for _ in range(np)]
        for a in range(np):
            pa = prefs[a]
            for b in range(a + 1, np):
                d = seqlev(pa, prefs[b])
                p_dsl[a][b] = d
                p_dsl[b][a] = d
        w_p = [p_idx[w[: n - t]] for w in words]

        total_pairs = m * (m - 1) // 2
        cB = cC = cF = cD = cExact = cSL = 0
        f_viol = 0
        f_gt_dbox_viol = 0
        c_not_f = 0
        f_not_d = 0
        b_not_f = 0
        b_not_f_witness = None

        for i in range(m):
            u = words[i]
            mi = masks[i]
            p_row = p_dsl[w_p[i]]
            for j in range(i + 1, m):
                v = words[j]
                dl, dsl, dbox = dp_distances(u, v, t)
                df = p_row[w_p[j]]
                ok = (mi & masks[j]) == 0
                if df > dbox:
                    f_gt_dbox_viol += 1
                if dl >= 4 * t + 1:
                    cB += 1
                if dsl >= 3 * t + 1:
                    cC += 1
                if df >= 2 * t + 1:
                    cF += 1
                    if not ok:
                        f_viol += 1
                if dbox >= 2 * t + 1:
                    cD += 1
                if ok:
                    cExact += 1
                if dsl >= 2 * t + 1:
                    cSL += 1
                if (dsl >= 3 * t + 1) and not (df >= 2 * t + 1):
                    c_not_f += 1
                if (df >= 2 * t + 1) and not (dbox >= 2 * t + 1):
                    f_not_d += 1
                if (dl >= 4 * t + 1) and not (df >= 2 * t + 1):
                    b_not_f += 1
                    if b_not_f_witness is None:
                        b_not_f_witness = {
                            "u": format_word(u, q),
                            "v": format_word(v, q),
                            "d_L": dl,
                            "d_SL": dsl,
                            "d_SL_prefix": df,
                            "d_box_t": dbox,
                        }

        assert f_viol == 0, f"Theorem F violation in {(q, n, t)}"
        assert f_gt_dbox_viol == 0, f"d_SL_prefix > d_box_t violation in {(q, n, t)}"
        assert c_not_f == 0, f"C => F violation in {(q, n, t)}"
        assert f_not_d == 0, f"F => D violation in {(q, n, t)}"

        rows.append(
            {
                "q": q,
                "n": n,
                "t": t,
                "total_pairs": total_pairs,
                "thm_B_dL_4t1": cB,
                "thm_C_dSL_3t1": cC,
                "thm_F_prefix_dSL_2t1": cF,
                "thm_D_dbox_2t1": cD,
                "exact_Bt_disjoint": cExact,
                "fullread_dSL_2t1": cSL,
                "thm_F_violations": f_viol,
                "df_le_dbox_violations": f_gt_dbox_viol,
                "C_minus_F": c_not_f,
                "F_minus_D": f_not_d,
                "B_minus_F": b_not_f,
                "B_minus_F_witness": b_not_f_witness,
                "elapsed_sec": round(time.perf_counter() - t0, 3),
            }
        )
    return {"regimes": rows}


def verify_constrained_theorem_f() -> Dict:
    """Verify constrained prefix-extension S_q(n-t, h) -> S_q(n, h) via alternating suffix."""
    regimes = [
        (2, 6, 1, 2),
        (2, 7, 1, 2),
        (2, 8, 2, 2),
        (3, 5, 1, 1),
        (3, 5, 1, 2),
        (4, 5, 1, 1),
        (4, 5, 1, 2),
    ]
    rows = []
    for q, n, t, h in regimes:
        prefs = generate_constrained(q, n - t, h)
        ext_words = []
        for u_p in prefs:
            # Deterministic alternating suffix avoiding extending the last run
            cur = list(u_p)
            for _ in range(t):
                cur.append((cur[-1] + 1) % q)
            w = tuple(cur)
            assert max_run_length(w) <= h
            ext_words.append(w)

        safe_pairs = 0
        violations = 0
        for i in range(len(prefs)):
            for j in range(i + 1, len(prefs)):
                if seqlev(prefs[i], prefs[j]) >= 2 * t + 1:
                    safe_pairs += 1
                    if window_overlap_dp(ext_words[i], ext_words[j], t):
                        violations += 1
        assert violations == 0
        rows.append(
            {
                "q": q,
                "n": n,
                "t": t,
                "h": h,
                "prefix_space_size": len(prefs),
                "safe_prefix_pairs_checked": safe_pairs,
                "violations": violations,
            }
        )
    return {"regimes": rows}


def verify_suffix_truncation_counterexamples() -> Dict:
    """Explicit counterexamples showing d_SL(u's, v's) >= 2t+1 does NOT imply d_SL(u', v') >= 2t+1."""
    cases = [(2, 4, 1), (2, 5, 1), (2, 5, 2), (3, 3, 1), (4, 3, 1)]
    witnesses = []
    for q, n_prime, t in cases:
        words = list(itertools.product(range(q), repeat=n_prime))
        sufs = list(itertools.product(range(q), repeat=t))
        found = None
        for s in sufs:
            for i in range(len(words)):
                u0 = words[i]
                u = u0 + s
                for j in range(i + 1, len(words)):
                    v0 = words[j]
                    d0 = seqlev(u0, v0)
                    if d0 <= 2 * t:
                        v = v0 + s
                        d1 = seqlev(u, v)
                        if d1 >= 2 * t + 1:
                            found = {
                                "q": q,
                                "n_prime": n_prime,
                                "t": t,
                                "u_prime": format_word(u0, q),
                                "v_prime": format_word(v0, q),
                                "suffix": format_word(s, q),
                                "d_SL_prefix": d0,
                                "d_SL_extended": d1,
                            }
                            break
                if found:
                    break
            if found:
                break
        assert found is not None
        witnesses.append(found)
    return {
        "statement": "Suffix truncation can decrease d_SL below 2t+1; hence alpha_SL(q,n,t) <= q^t alpha_SL(q,n-t,t) requires prefix partitioning + Lemma 0.4 (exact left-cancellation).",
        "witnesses": witnesses,
    }


def verify_sandwich_against_certified_optima() -> Dict:
    """Cross-check Theorem F sandwich inequalities against all certified optima in result_optima.json."""
    opt_path = Path(__file__).with_name("result_optima.json")
    if not opt_path.exists():
        return {"loaded": False}
    data = json.loads(opt_path.read_text(encoding="utf-8"))
    grid = data.get("task1_certified_grid", [])
    by_key: Dict[Tuple[int, int, int, Optional[int], bool], Dict] = {}
    for row in grid:
        key = (row["q"], row["n"], row["t"], row["max_h"], row["use_gc"])
        by_key[key] = row

    checks = []
    for (q, n, t, max_h, use_gc), row in sorted(
        by_key.items(),
        key=lambda kv: (kv[0][0], kv[0][1], kv[0][2], -1 if kv[0][3] is None else kv[0][3], kv[0][4]),
    ):
        if use_gc:
            continue
        prev_key = (q, n - t, t, max_h, False)
        if prev_key not in by_key:
            continue
        prev = by_key[prev_key]
        if (
            row["alpha_ball"]["status"] == "CERTIFIED"
            and row["alpha_SL"]["status"] == "CERTIFIED"
            and prev["alpha_SL"]["status"] == "CERTIFIED"
        ):
            a_sl_prev = prev["alpha_SL"]["lb"]
            a_ball = row["alpha_ball"]["lb"]
            a_sl = row["alpha_SL"]["lb"]
            mult = q**t if max_h is None else len(generate_constrained(q, t, max_h))
            assert a_sl_prev <= a_ball <= a_sl <= mult * a_sl_prev
            checks.append(
                {
                    "q": q,
                    "n": n,
                    "t": t,
                    "max_h": max_h,
                    "alpha_SL_n_minus_t": a_sl_prev,
                    "alpha_ball_n": a_ball,
                    "alpha_SL_n": a_sl,
                    "upper_mult": mult,
                    "ratio_SL_over_SLprev": round(a_sl / a_sl_prev, 4),
                    "ratio_SL_over_ball": round(a_sl / a_ball, 4),
                }
            )
    return {"loaded": True, "certified_sandwich_checks": len(checks), "rows": checks}


# =============================================================================
# 2. Theorem G (Constant-Suffix Isolated-to-Windowed Lifting)
# =============================================================================

def verify_theorem_g_constant_suffix_lifting() -> Dict:
    """Exhaustively test d_L(x, y) >= 2t+1 => d_box_t(x*1^t0^{t+1}, y*1^t0^{t+1}) >= 2t+1
    (hence both d_SL >= 2t+1 AND B_t disjoint!) across t=1, 2, plus targeted t=3 sweep
    and sharpness counterexamples at length 2t (1^t 0^t)."""
    exhaustive_regimes = [
        (2, 4, 1),
        (2, 5, 1),
        (2, 6, 1),
        (2, 7, 1),
        (3, 3, 1),
        (3, 4, 1),
        (4, 3, 1),
        (2, 5, 2),
        (2, 6, 2),
        (2, 7, 2),
        (2, 8, 2),
        (3, 5, 2),
    ]
    rows = []
    for q, k, t in exhaustive_regimes:
        t0 = time.perf_counter()
        s = (1,) * t + (0,) * (t + 1)
        words = list(itertools.product(range(q), repeat=k))
        pairs_checked = 0
        viol_dsl = 0
        viol_dbox = 0
        viol_bt = 0
        for i in range(len(words)):
            x = words[i]
            u = x + s
            for j in range(i + 1, len(words)):
                y = words[j]
                if lev(x, y) >= 2 * t + 1:
                    pairs_checked += 1
                    v = y + s
                    _, dsl, dbox = dp_distances(u, v, t)
                    if dsl < 2 * t + 1:
                        viol_dsl += 1
                    if dbox < 2 * t + 1:
                        viol_dbox += 1
                    # Also directly check exact B_t-disjointness for smaller regimes
                    if pairs_checked <= 2000:
                        if window_overlap_dp(u, v, t):
                            viol_bt += 1
        assert viol_dsl == 0 and viol_dbox == 0 and viol_bt == 0
        rows.append(
            {
                "q": q,
                "k": k,
                "t": t,
                "suffix": format_word(s, q),
                "suffix_len": len(s),
                "pairs_with_dL_ge_2t1": pairs_checked,
                "viol_dSL": viol_dsl,
                "viol_dbox": viol_dbox,
                "viol_exact_Bt": viol_bt,
                "elapsed_sec": round(time.perf_counter() - t0, 3),
            }
        )

    # Targeted t=3 random sweep (q=2, k=10, t=3, s=1110000)
    rng = random.Random(20261123)
    t = 3
    q = 2
    k = 10
    s3 = (1,) * t + (0,) * (t + 1)
    sample = [tuple(rng.randrange(q) for _ in range(k)) for _ in range(250)]
    t3_pairs = 0
    t3_viol = 0
    for i in range(len(sample)):
        for j in range(i + 1, len(sample)):
            if lev(sample[i], sample[j]) >= 2 * t + 1:
                t3_pairs += 1
                _, dsl, dbox = dp_distances(sample[i] + s3, sample[j] + s3, t)
                if dsl < 2 * t + 1 or dbox < 2 * t + 1:
                    t3_viol += 1
    assert t3_viol == 0

    # Sharpness counterexamples: length 2t suffix 1^t 0^t fails at t=1 and t=2
    sharpness = []
    for q_s, k_s, t_s in [(2, 4, 1), (3, 3, 1), (2, 5, 2)]:
        s_short = (1,) * t_s + (0,) * t_s
        words = list(itertools.product(range(q_s), repeat=k_s))
        wit = None
        for i in range(len(words)):
            x = words[i]
            for j in range(i + 1, len(words)):
                y = words[j]
                if lev(x, y) >= 2 * t_s + 1:
                    u, v = x + s_short, y + s_short
                    dsl = seqlev(u, v)
                    if dsl <= 2 * t_s:
                        # Find exact colliding window p
                        inter = window_ball(u, q_s, t_s) & window_ball(v, q_s, t_s)
                        p = min(inter)
                        wit = {
                            "q": q_s,
                            "k": k_s,
                            "t": t_s,
                            "short_suffix": format_word(s_short, q_s),
                            "x": format_word(x, q_s),
                            "y": format_word(y, q_s),
                            "d_L_xy": lev(x, y),
                            "d_SL_ext": dsl,
                            "colliding_window_p": format_word(p, q_s),
                        }
                        break
            if wit:
                break
        assert wit is not None
        sharpness.append(wit)

    return {
        "exhaustive_regimes": rows,
        "targeted_t3_sweep": {
            "q": q,
            "k": k,
            "t": t,
            "suffix": format_word(s3, q),
            "pairs_with_dL_ge_7": t3_pairs,
            "violations": t3_viol,
        },
        "sharpness_length_2t_failures": sharpness,
    }


# =============================================================================
# 3. Theorem H (P3(b) Unbounded Asymptotic Separation)
# =============================================================================

def verify_deletion_ball_lower_bound() -> Dict:
    """Exhaustively verify |D_s(x)| >= C(r(x) - s + 1, s) for all q, n, s."""
    rows = []
    for q, n in [(2, 8), (2, 9), (3, 5)]:
        words = list(itertools.product(range(q), repeat=n))
        for s in range(1, 5):
            viol = 0
            for w in words:
                subseqs = {tuple(w[idx] for idx in idxs) for idxs in itertools.combinations(range(n), n - s)}
                r = run_count(w)
                lb = math.comb(r - s + 1, s) if r - s + 1 >= s else 0
                if len(subseqs) < lb:
                    viol += 1
            assert viol == 0
            rows.append({"q": q, "n": n, "s": s, "words_checked": len(words), "violations": viol})
    return {"lemma": "|D_s(x)| >= C(r(x) - s + 1, s)", "regimes": rows}


def verify_explicit_binary_windowed_vt_codes() -> Dict:
    """Construct explicit binary fixed-window 1-edit codes C_n = VT_{a*}(n-3; 2(n-3)) * 100
    for n=6..12, exhaustively verify 0 B_1-collisions, and compare against A_CF(2, n, 1)."""
    # Exact/greedy A_CF(2, n, 1) (d_L >= 5) for comparison
    # Load certified A_CF(2, n, 1) from result_optima.json where available (n <= 9)
    opt_path = Path(__file__).with_name("result_optima.json")
    certified_acf: Dict[int, int] = {}
    if opt_path.exists():
        data = json.loads(opt_path.read_text(encoding="utf-8"))
        for row in data.get("task1_certified_grid", []):
            if row["q"] == 2 and row["t"] == 1 and row["max_h"] is None and not row["use_gc"]:
                if row["A_CF"]["status"] == "CERTIFIED":
                    certified_acf[row["n"]] = row["A_CF"]["lb"]

    rows = []
    for n in range(6, 13):
        k = n - 3
        mod = 2 * k
        buckets: List[List[Word]] = [[] for _ in range(mod)]
        for w in itertools.product((0, 1), repeat=k):
            s = sum((i + 1) * w[i] for i in range(k)) % mod
            buckets[s].append(w)
        best_a = max(range(mod), key=lambda a: len(buckets[a]))
        code = [w + (1, 0, 0) for w in buckets[best_a]]

        # Independently verify ALL pairs have d_L(x,y) >= 3, d_SL >= 3, AND B_1 disjoint
        viol_dl = 0
        viol_bt = 0
        for i in range(len(code)):
            for j in range(i + 1, len(code)):
                if lev(code[i][:k], code[j][:k]) < 3:
                    viol_dl += 1
                if window_overlap_dp(code[i], code[j], 1):
                    viol_bt += 1
        assert viol_dl == 0 and viol_bt == 0
        lb_formula = (2**k) / (2 * k)
        rows.append(
            {
                "n": n,
                "k": k,
                "modulus": mod,
                "best_a": best_a,
                "code_size": len(code),
                "guaranteed_lb_2n_over_16k": round(lb_formula, 3),
                "certified_A_CF_2_n_1": certified_acf.get(n),
                "ratio_over_A_CF": round(len(code) / certified_acf[n], 3) if n in certified_acf else None,
                "dL_prefix_violations": viol_dl,
                "exact_B1_violations": viol_bt,
            }
        )
    return {
        "construction": "C_n = {x * 100 : x in VT_{a*}(n-3; 2(n-3))} <= {0,1}^n",
        "rows": rows,
    }


def verify_edit_graph_local_sparsity() -> Dict:
    """Compute exact max degree Delta, exact average triangles per vertex T_bar,
    and max codegree in G_2({0,1}^k) for k=4..8 to empirically corroborate
    T_bar / Delta^2 = O((ln k) / k) -> 0."""
    def e2_same_len(w: Word) -> Set[Word]:
        n = len(w)
        b1: Set[Word] = {w}
        for i in range(n):
            b1.add(w[:i] + w[i + 1 :])
            b1.add(w[:i] + (1 - w[i],) + w[i + 1 :])
        for i in range(n + 1):
            b1.add(w[:i] + (0,) + w[i:])
            b1.add(w[:i] + (1,) + w[i:])
        b2: Set[Word] = set()
        for x in b1:
            lx = len(x)
            if lx == n:
                b2.add(x)
                for i in range(n):
                    b2.add(x[:i] + (1 - x[i],) + x[i + 1 :])
            elif lx == n - 1:
                for i in range(lx + 1):
                    b2.add(x[:i] + (0,) + x[i:])
                    b2.add(x[:i] + (1,) + x[i:])
            elif lx == n + 1:
                for i in range(lx):
                    b2.add(x[:i] + x[i + 1 :])
        b2.discard(w)
        return b2

    rows = []
    for k in range(4, 9):
        words = list(itertools.product((0, 1), repeat=k))
        idx = {w: i for i, w in enumerate(words)}
        adj_mask = [0] * len(words)
        degs = [0] * len(words)
        for i, w in enumerate(words):
            nb = e2_same_len(w)
            degs[i] = len(nb)
            mk = 0
            for v in nb:
                mk |= 1 << idx[v]
            adj_mask[i] = mk

        max_deg = max(degs)
        avg_deg = sum(degs) / len(words)
        total_ordered_tri = 0
        max_codeg = 0
        for i in range(len(words)):
            mi = adj_mask[i]
            # iterate set bits j of mi
            tmp = mi
            while tmp:
                lsb = tmp & -tmp
                j = lsb.bit_length() - 1
                tmp ^= lsb
                c = (mi & adj_mask[j]).bit_count()
                total_ordered_tri += c
                if c > max_codeg:
                    max_codeg = c
        # Each ordered triangle (u, v, w) has v in N(u), w in N(u) cap N(v)
        avg_T_ordered = total_ordered_tri / len(words)
        avg_edges_in_N = avg_T_ordered / 2.0
        rows.append(
            {
                "k": k,
                "N": len(words),
                "max_deg_Delta": max_deg,
                "avg_deg": round(avg_deg, 3),
                "max_codeg": max_codeg,
                "avg_ordered_T": round(avg_T_ordered, 3),
                "avg_edges_in_N": round(avg_edges_in_N, 3),
                "ratio_avg_edges_over_Delta2": round(avg_edges_in_N / (max_deg * max_deg), 5),
                "ratio_max_codeg_over_Delta": round(max_codeg / max_deg, 4),
            }
        )
    return {"graph": "G_2({0,1}^k) (1 <= d_L(u,v) <= 2)", "rows": rows}


# =============================================================================
# 4. P4: Constrained Single-Indel Lower Bounds (Binary VT & q-ary Tenengolts)
# =============================================================================

def verify_p4_constrained_indel_bounds() -> Dict:
    """Verify binary VT_a(n) cap S_2(n, h) for h=2, 3 and n=3..18 (with exact
    D_1-disjointness check for n<=10), and non-binary Tenengolts coset distributions
    plus modulus-(n-1) failure witnesses."""
    # Exact binary VT DP counts for h=2, 3, n=3..18
    def vt_dp(n: int, h: int) -> List[int]:
        mod = n + 1
        dp: Counter = Counter({(0, 1, 0): 1, (1, 1, 1 % mod): 1})
        for pos in range(2, n + 1):
            ndp: Counter = Counter()
            for (lb, rl, r), cnt in dp.items():
                for b in (0, 1):
                    nrl = rl + 1 if b == lb else 1
                    if nrl <= h:
                        ndp[(b, nrl, (r + pos * b) % mod)] += cnt
            dp = ndp
        totals = [0] * mod
        for (_, _, r), cnt in dp.items():
            totals[r] += cnt
        return totals

    # Direct D_1-disjointness check for binary VT_a(n) cap S_2(n, h) on n=3..10
    vt_disjoint_checks = []
    for h in (2, 3):
        for n in range(3, 11):
            words = generate_constrained(2, n, h)
            mod = n + 1
            buckets: List[List[Word]] = [[] for _ in range(mod)]
            for w in words:
                s = sum((i + 1) * w[i] for i in range(n)) % mod
                buckets[s].append(w)
            # Verify EVERY coset is D_1-disjoint
            viol = 0
            for ws in buckets:
                seen: Set[Word] = set()
                for w in ws:
                    d1 = {w[:i] + w[i + 1 :] for i in range(n)}
                    if not seen.isdisjoint(d1):
                        viol += 1
                    seen |= d1
            assert viol == 0
            # Cross-check against DP
            dp_tot = vt_dp(n, h)
            assert [len(b) for b in buckets] == dp_tot
            vt_disjoint_checks.append({"h": h, "n": n, "cosets_checked": mod, "violations": viol})

    # Full table n=3..18 for h=2, 3
    binary_vt_tables: Dict[str, List[Dict]] = {}
    for h in (2, 3):
        rows = []
        for n in range(3, 19):
            tot = vt_dp(n, h)
            S = sum(tot)
            avg = S / (n + 1)
            mx = max(tot)
            mn = min(tot)
            best_a = [a for a, v in enumerate(tot) if v == mx]
            rows.append(
                {
                    "n": n,
                    "S_size": S,
                    "pigeonhole_avg_S_over_n1": round(avg, 4),
                    "VT_0_size": tot[0],
                    "max_VT_a_size": mx,
                    "min_VT_a_size": mn,
                    "best_a_list": best_a,
                    "VT_0_is_max": tot[0] == mx,
                    "max_over_avg": round(mx / avg, 5),
                    "VT_0_over_avg": round(tot[0] / avg, 5),
                }
            )
        binary_vt_tables[f"h={h}"] = rows

    # Exact Parry LP constants for q=2, h=2,3,4
    def perron_lambda(q: int, h: int) -> float:
        lo, hi = 1.0, float(q)
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            g = (q - 1) * sum(mid ** (-j) for j in range(1, h + 1))
            if g > 1.0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    binary_gap_table = []
    for h in (2, 3, 4, 5):
        lam = perron_lambda(2, h)
        p_h = 1.0 / sum(m * (lam ** (h - m)) for m in range(1, h + 1))
        c_star = 1.0 / (1.0 - p_h)
        binary_gap_table.append(
            {
                "q": 2,
                "h": h,
                "lambda_2_h": round(lam, 8),
                "p_h": round(p_h, 8),
                "C_star_LP_limit": round(c_star, 6),
                "old_tenengolts_ratio_2Cstar": round(2.0 * c_star, 6),
                "new_VT_ratio_Cstar": round(c_star, 6),
            }
        )

    # Non-binary Tenengolts DP counts on S_q(n, h) for q=3,4 and n=4..12
    def tenengolts_dp(n: int, q: int, h: int) -> List[int]:
        dp: Counter = Counter()
        for a in range(q):
            dp[(a, 1, 0, a % q)] += 1
        for pos in range(2, n + 1):
            i = pos - 1
            ndp: Counter = Counter()
            for (ls, rl, s1, s2), cnt in dp.items():
                for a in range(q):
                    nrl = rl + 1 if a == ls else 1
                    if nrl <= h:
                        ns1 = (s1 + (i if a >= ls else 0)) % n
                        ns2 = (s2 + a) % q
                        ndp[(a, nrl, ns1, ns2)] += cnt
            dp = ndp
        totals: Counter = Counter()
        for (_, _, s1, s2), cnt in dp.items():
            totals[(s1, s2)] += cnt
        return [totals[(s1, s2)] for s1 in range(n) for s2 in range(q)]

    nonbinary_tables: Dict[str, List[Dict]] = {}
    for q, h in [(3, 1), (3, 2), (4, 1), (4, 2), (4, 3)]:
        rows = []
        for n in range(4, 13):
            vals = tenengolts_dp(n, q, h)
            S = sum(vals)
            avg = S / (q * n)
            mx = max(vals)
            mn = min(vals)
            rows.append(
                {
                    "n": n,
                    "S_size": S,
                    "cosets_qn": q * n,
                    "avg": round(avg, 4),
                    "max_coset": mx,
                    "min_coset": mn,
                    "max_over_avg": round(mx / avg, 5),
                    "min_over_avg": round(mn / avg, 5),
                }
            )
        nonbinary_tables[f"q={q},h={h}"] = rows

    # Explicit collision witnesses for Tenengolts with reduced modulus n-1
    mod_n_minus_1_failures = []
    for q, h, n in [(3, 1, 4), (3, 2, 4), (4, 1, 4), (4, 2, 4)]:
        words = generate_constrained(q, n, h)
        buckets_m: Dict[Tuple[int, int], List[Word]] = {}
        for w in words:
            s1 = sum((i + 1) * (1 if w[i + 1] >= w[i] else 0) for i in range(n - 1)) % (n - 1)
            s2 = sum(w) % q
            buckets_m.setdefault((s1, s2), []).append(w)
        ex = None
        for key, ws in buckets_m.items():
            dmap: Dict[Word, Word] = {}
            for w in ws:
                for i in range(n):
                    d = w[:i] + w[i + 1 :]
                    if d in dmap and dmap[d] != w:
                        ex = {
                            "q": q,
                            "h": h,
                            "n": n,
                            "bad_modulus": n - 1,
                            "u": format_word(dmap[d], q),
                            "v": format_word(w, q),
                            "shared_deletion": format_word(d, q),
                            "syndrome": list(key),
                        }
                        break
                    dmap[d] = w
                if ex:
                    break
            if ex:
                break
        assert ex is not None
        mod_n_minus_1_failures.append(ex)

    return {
        "binary_vt_disjointness_checks": vt_disjoint_checks,
        "binary_vt_tables": binary_vt_tables,
        "binary_asymptotic_gap_table": binary_gap_table,
        "nonbinary_tenengolts_tables": nonbinary_tables,
        "tenengolts_mod_n_minus_1_failures": mod_n_minus_1_failures,
    }


def run_all(output_path: Optional[Path] = None) -> Dict:
    t_start = time.perf_counter()
    res = {
        "meta": {
            "script": "new_checks_2026-11-21/verify_asymptotics_and_constructions.py",
            "python_stdlib_only": True,
            "all_assertions_passed": False,
        },
        "lemma_f0_prefix_monotonicity": verify_lemma_f0_prefix_monotonicity(),
        "theorem_f_pair_comparison": verify_theorem_f_regimes(),
        "theorem_f_constrained_extension": verify_constrained_theorem_f(),
        "suffix_truncation_counterexamples": verify_suffix_truncation_counterexamples(),
        "theorem_f_certified_sandwich_checks": verify_sandwich_against_certified_optima(),
        "theorem_g_constant_suffix_lifting": verify_theorem_g_constant_suffix_lifting(),
        "theorem_h_deletion_ball_lb": verify_deletion_ball_lower_bound(),
        "theorem_h_explicit_binary_windowed_vt": verify_explicit_binary_windowed_vt_codes(),
        "theorem_h_edit_graph_local_sparsity": verify_edit_graph_local_sparsity(),
        "p4_constrained_indel_bounds": verify_p4_constrained_indel_bounds(),
    }
    res["meta"]["all_assertions_passed"] = True
    res["meta"]["total_elapsed_sec"] = round(time.perf_counter() - t_start, 3)

    if output_path is not None:
        output_path.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    return res


if __name__ == "__main__":
    out_file = Path(__file__).with_name("result_asymptotics.json")
    result = run_all(out_file)
    print(f"ALL CHECKS PASSED in {result['meta']['total_elapsed_sec']}s -> {out_file}")
