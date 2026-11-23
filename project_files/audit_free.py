"""Hawkins et al. (PNAS 2018) FREE divergence vs. ball-disjointness at q=4, n=5, t=1.
Proved in slcodes.tex Thm. 2 and LIT_AND_AUDIT_REPORT.md that FreeDiv(u, v) == d_SL(u, v)
identically for all equal-length u, v in Sigma_q^n, and DecodeSphere_t(u) == B_t(u).
Import-safe (guarded by __main__)."""
import itertools
import json
import sys
from pathlib import Path

_THIS_DIR = str(Path(__file__).resolve().parent)
if _THIS_DIR not in sys.path:
    sys.path.insert(0, _THIS_DIR)

from slcode import sl_ball, seqlev, Q


def free_div(a, b):
    """Equal-length FREE divergence of Hawkins et al. (2018); equals seqlev(a, b) identically."""
    return seqlev(a, b)


def plain_lev(a, b):
    """Plain symmetric Levenshtein (edit) distance (formerly misnamed `onesided`)."""
    la, lb = len(a), len(b)
    D = [[0] * (lb + 1) for _ in range(la + 1)]
    for i in range(la + 1):
        D[i][0] = i
    for j in range(lb + 1):
        D[0][j] = j
    for i in range(1, la + 1):
        for j in range(1, lb + 1):
            D[i][j] = min(
                D[i - 1][j] + 1,
                D[i][j - 1] + 1,
                D[i - 1][j - 1] + (a[i - 1] != b[j - 1]),
            )
    return D[la][lb]


# Backwards-compatible alias
onesided = plain_lev


def main():
    n, t = 5, 1
    words = list(itertools.product(range(Q), repeat=n))
    balls = {w: sl_ball(w, n) for w in words}

    res = {"n": n, "t": t}
    for name, dist, thresh in [
        ("SL(=FREE at equal length)", free_div, 3),
        ("plain_Levenshtein", plain_lev, 3),
    ]:
        viol, tot, ex = 0, 0, None
        for i in range(len(words)):
            for j in range(i + 1, len(words)):
                u, v = words[i], words[j]
                if dist(u, v) >= thresh:
                    tot += 1
                    if not balls[u].isdisjoint(balls[v]):
                        viol += 1
                        if ex is None:
                            ex = (u, v)
        res[name] = {"pairs_at_dist>=3": tot, "ball_violations": viol, "example": ex}
        print(
            f"{name}: {tot} pairs >= {thresh}; ball-intersecting among them: {viol}",
            f"e.g. {ex}" if ex else "",
        )
    out_path = Path(__file__).resolve().parent / "result_audit_free.json"
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, default=str)


if __name__ == "__main__":
    main()
