"""Verification-first toolkit for windowed edit, full-read, and constrained indel theorems.

Pure Python 3.12 standard library. No side effects on import.
"""
import argparse
import itertools
import json
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

Word = Tuple[int, ...]


def lev(a: Sequence[int], b: Sequence[int]) -> int:
    """Plain Levenshtein (edit) distance."""
    la, lb = len(a), len(b)
    prev = list(range(lb + 1))
    for i in range(1, la + 1):
        curr = [i] + [0] * lb
        ai = a[i - 1]
        for j in range(1, lb + 1):
            cost = 0 if ai == b[j - 1] else 1
            curr[j] = min(prev[j] + 1, curr[j - 1] + 1, prev[j - 1] + cost)
        prev = curr
    return prev[lb]


def seqlev(a: Sequence[int], b: Sequence[int]) -> int:
    """Buschmann-Bystrykh sequence-Levenshtein distance (free right truncation)."""
    la, lb = len(a), len(b)
    D = [[0] * (lb + 1) for _ in range(la + 1)]
    for i in range(la + 1):
        D[i][0] = i
    for j in range(lb + 1):
        D[0][j] = j
    for i in range(1, la + 1):
        ai = a[i - 1]
        for j in range(1, lb + 1):
            D[i][j] = min(
                D[i - 1][j] + 1,
                D[i][j - 1] + 1,
                D[i - 1][j - 1] + (0 if ai == b[j - 1] else 1),
            )
    return min(min(D[la][j] for j in range(lb + 1)), min(D[i][lb] for i in range(la + 1)))


def edits_one(w: Word, q: int) -> Set[Word]:
    """All strings within 1 edit of w."""
    out: Set[Word] = {w}
    n = len(w)
    for i in range(n):
        out.add(w[:i] + w[i + 1 :])
        for a in range(q):
            out.add(w[:i] + (a,) + w[i:])
            if a != w[i]:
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


def window_ball(w: Word, q: int, t: int) -> Set[Word]:
    """B_t(w): all length-n fixed-window reads reachable from w with <= t edits."""
    n = len(w)
    out: Set[Word] = set()
    for x in edit_ball(w, q, t):
        if len(x) >= n:
            out.add(x[:n])
        else:
            pad_len = n - len(x)
            for tail in itertools.product(range(q), repeat=pad_len):
                out.add(x + tail)
    return out


def prefix_compatible(Eu: Set[Word], Ev: Set[Word]) -> bool:
    """True iff some x_u in E_t(u) and x_v in E_t(v) are prefixes of one another."""
    for a in Eu:
        la = len(a)
        for b in Ev:
            lb = len(b)
            if la <= lb:
                if b[:la] == a:
                    return True
            else:
                if a[:lb] == b:
                    return True
    return False


def format_word(w: Word, q: int) -> str:
    if q <= 4:
        return "".join("ACGT"[c] for c in w)
    return "".join(str(c) for c in w)


def verify_exhaustive(q: int, n: int, t: int) -> Dict[str, object]:
    """Exhaustively check Theorem A (necessity), Theorem B (4t+1), SL soundness, and full-read."""
    words = list(itertools.product(range(q), repeat=n))
    eballs = {w: edit_ball(w, q, t) for w in words}
    wballs = {w: window_ball(w, q, t) for w in words}

    sl_unsound = 0
    sl_unsound_ex = None
    necessity_viol = 0
    necessity_ex = None
    suff_4t1_viol = 0
    suff_4t1_ex = None
    fullread_sl_viol = 0
    fullread_sl_ex = None
    decoder_order_viol = 0
    sl_ge_2t1_pairs = 0

    for i in range(len(words)):
        u = words[i]
        bu = wballs[u]
        eu = eballs[u]
        for j in range(i + 1, len(words)):
            v = words[j]
            bv = wballs[v]
            inter = not bu.isdisjoint(bv)
            dsl = seqlev(u, v)
            dl = lev(u, v)

            if dsl >= 2 * t + 1:
                sl_ge_2t1_pairs += 1
                if inter:
                    sl_unsound += 1
                    if sl_unsound_ex is None:
                        p = next(iter(bu & bv))
                        sl_unsound_ex = (format_word(u, q), format_word(v, q), format_word(p, q), dsl)
                if prefix_compatible(eu, eballs[v]):
                    fullread_sl_viol += 1
                    if fullread_sl_ex is None:
                        fullread_sl_ex = (format_word(u, q), format_word(v, q), dsl)

            if (not inter) and dsl < 2 * t + 1:
                necessity_viol += 1
                if necessity_ex is None:
                    necessity_ex = (format_word(u, q), format_word(v, q), dsl)

            if dl >= 4 * t + 1 and inter:
                suff_4t1_viol += 1
                if suff_4t1_ex is None:
                    p = next(iter(bu & bv))
                    suff_4t1_ex = (format_word(u, q), format_word(v, q), format_word(p, q), dl)

            if (not inter) and prefix_compatible(eu, eballs[v]):
                decoder_order_viol += 1

    return {
        "q": q,
        "n": n,
        "t": t,
        "total_words": len(words),
        "sl_ge_2t1_pairs": sl_ge_2t1_pairs,
        "sl_window_unsound_pairs": sl_unsound,
        "sl_window_unsound_example": sl_unsound_ex,
        "necessity_violations": necessity_viol,
        "necessity_example": necessity_ex,
        "suff_4t1_violations": suff_4t1_viol,
        "suff_4t1_example": suff_4t1_ex,
        "fullread_sl_violations": fullread_sl_viol,
        "fullread_sl_example": fullread_sl_ex,
        "decoder_order_violations": decoder_order_viol,
    }


def check_tightness_4t_witness(q: int, n: int, t: int) -> Dict[str, object]:
    """Verify explicit tightness at d_L = 4t for ANY q >= 2, t >= 1, n >= 4t.

    Universal 2t-shift witness family:
      u = 0^(n-2t) · 1^(2t)
      v = 0^(n-4t) · 1^(2t) · 0^(2t)
      p = 0^(n-4t) · 1^t · 0^(2t) · 1^t
    Here:
      - u -> x_u = p · 1^t by inserting 1^t after 0^(n-4t) (t edits); win_n(x_u) = p.
      - v -> x_v = p[:n-t] by deleting 1^t from 1^(2t) (t edits); context appends 1^t -> p.
      - d_L(u, v) = d_L(0^(2t) 1^(2t), 1^(2t) 0^(2t)) = 4t.
    """
    if q < 2 or n < 4 * t:
        return {"error": f"Requires q >= 2 and n >= 4t (got q={q}, n={n}, t={t})"}

    u = (0,) * (n - 2 * t) + (1,) * (2 * t)
    v = (0,) * (n - 4 * t) + (1,) * (2 * t) + (0,) * (2 * t)
    p = (0,) * (n - 4 * t) + (1,) * t + (0,) * (2 * t) + (1,) * t
    x_u = p + (1,) * t
    x_v = p[: n - t]

    d_uv = lev(u, v)
    in_bu = lev(u, x_u) <= t and x_u[:n] == p
    in_bv = lev(v, x_v) <= t and len(x_v) == n - t and x_v == p[: n - t]
    return {
        "q": q,
        "n": n,
        "t": t,
        "u": format_word(u, q),
        "v": format_word(v, q),
        "shared_window_p": format_word(p, q),
        "d_L_uv": d_uv,
        "target_4t": 4 * t,
        "hits_4t": d_uv == 4 * t,
        "p_in_B_t_u": in_bu,
        "p_in_B_t_v": in_bv,
        "tightness_certified": (d_uv == 4 * t) and in_bu and in_bv,
    }


def verify_run_merge(q: int, n: int, h: int) -> Dict[str, object]:
    """Exhaustively verify |D_1(x)| = runs(x), runs(x) >= ceil(n/h), and D_1(S(n,h)) <= 2h."""
    def runs(w: Word) -> int:
        return 1 + sum(1 for i in range(1, len(w)) if w[i] != w[i - 1])

    def maxrun(w: Word) -> int:
        best = cur = 1
        for i in range(1, len(w)):
            cur = cur + 1 if w[i] == w[i - 1] else 1
            if cur > best:
                best = cur
        return best

    min_runs_needed = (n + h - 1) // h
    checked = 0
    ball_size_viol = 0
    min_run_viol = 0
    merge_viol = 0
    max_observed_run = 0

    for w in itertools.product(range(q), repeat=n):
        if maxrun(w) > h:
            continue
        checked += 1
        r = runs(w)
        if r < min_runs_needed:
            min_run_viol += 1
        d1 = {w[:i] + w[i + 1 :] for i in range(n)}
        if len(d1) != r:
            ball_size_viol += 1
        for y in d1:
            mr = maxrun(y)
            if mr > max_observed_run:
                max_observed_run = mr
            if mr > 2 * h:
                merge_viol += 1

    return {
        "q": q,
        "n": n,
        "h": h,
        "constrained_words": checked,
        "ball_size_violations": ball_size_viol,
        "min_run_violations": min_run_viol,
        "run_merge_violations": merge_viol,
        "max_observed_deleted_run": max_observed_run,
        "bound_2h": 2 * h,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify DNA ECC theorems at small parameters.")
    parser.add_argument("--mode", choices=["exhaustive", "witness-4t", "run-merge", "all"], default="all")
    parser.add_argument("--q", type=int, default=2)
    parser.add_argument("--n", type=int, default=5)
    parser.add_argument("--t", type=int, default=1)
    parser.add_argument("--h", type=int, default=2)
    parser.add_argument("--out", type=str, default="")
    args = parser.parse_args()

    result: Dict[str, object] = {}
    if args.mode in ("exhaustive", "all"):
        result["exhaustive"] = verify_exhaustive(args.q, args.n, args.t)
    if args.mode in ("witness-4t", "all"):
        w_n = max(args.n, 4 * args.t)
        result["witness_4t"] = check_tightness_4t_witness(args.q, w_n, args.t)
    if args.mode in ("run-merge", "all"):
        result["run_merge"] = verify_run_merge(args.q, args.n, args.h)

    text = json.dumps(result, indent=2)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            f.write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
