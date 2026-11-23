"""Check greedy d_L >= 5 (Clarke-Ferreira t=1) codes for windowed ball-disjointness at q=4, n=5..7.
Self-contained and import-safe (replaces missing route2c dependency)."""
import itertools
import json
import sys
from pathlib import Path

_THIS_DIR = str(Path(__file__).resolve().parent)
if _THIS_DIR not in sys.path:
    sys.path.insert(0, _THIS_DIR)

from slcode import sl_ball, Q


def lev(a, b):
    """Standard Levenshtein (edit) distance."""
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


def greedy_lev_code(n, min_dist, q=Q):
    """Lexicographic greedy code in Sigma_q^n with pairwise d_L >= min_dist."""
    code = []
    for w in itertools.product(range(q), repeat=n):
        if all(lev(w, c) >= min_dist for c in code):
            code.append(w)
    return code


def main():
    out = {}
    for n in (5, 6, 7):
        C = greedy_lev_code(n, 5)  # full-length d_L >= 5 (Clarke-Ferreira t=1 condition)
        balls = [sl_ball(w, n) for w in C]
        bad = [
            (C[i], C[j])
            for i in range(len(C))
            for j in range(i + 1, len(C))
            if not balls[i].isdisjoint(balls[j])
        ]
        status = "WINDOWED-SAFE" if not bad else f"{len(bad)} violations {bad[:1]}"
        print(f"n={n}: dL>=5 greedy |C|={len(C)} -> {status}")
        out[f"n={n}"] = {"size": len(C), "violations": len(bad)}
    out_path = Path(__file__).resolve().parent / "result_route2d.json"
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, default=str)


if __name__ == "__main__":
    main()
