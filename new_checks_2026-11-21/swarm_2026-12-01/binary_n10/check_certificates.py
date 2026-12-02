"""Independent checker for the binary n=10, t=1 artefacts (no import of the solver code).

  python3 check_certificates.py code  ball|sl  CODE.json     # brute-force codebook check
  python3 check_certificates.py cert  ball|sl  CERT.json     # exact clique-weight dual check

Everything is recomputed from the raw definitions on tuples:
  * B_1(w): all strings within <= 1 insertion/deletion/substitution of w, truncated to
    n symbols, or (if shorter) padded with every possible symbol.
  * d_SL(u,v) = min( min_j lev(u, v[:j]), min_i lev(u[:i], v) ) by the full DP table.
'code': every pair of codewords is tested (ball intersection empty / d_SL >= 3).
'cert': every listed set K is verified to be a clique of the conflict graph (all pairs
conflict), weights are exact Fractions, and for every one of the 2^n words w the cover
c(w) = sum_{K ni w} y_K is computed.  Since a code meets each clique in <= 1 word,
|C| * min_w c(w) <= sum_{w in C} c(w) <= sum_K y_K, hence alpha <= floor(sum_K y_K / min c).
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from fractions import Fraction

Q = 2


def edits_le1(w):
    out = {w}
    L = len(w)
    for i in range(L):
        out.add(w[:i] + w[i + 1:])
        for a in range(Q):
            out.add(w[:i] + (a,) + w[i:])
            if a != w[i]:
                out.add(w[:i] + (a,) + w[i + 1:])
    for a in range(Q):
        out.add(w + (a,))
    return out


def read_ball(w):
    n = len(w)
    B = set()
    for x in edits_le1(w):
        if len(x) >= n:
            B.add(x[:n])
        else:
            for suf in itertools.product(range(Q), repeat=n - len(x)):
                B.add(x + suf)
    return B


def d_sl(a, b):
    la, lb = len(a), len(b)
    D = [[0] * (lb + 1) for _ in range(la + 1)]
    for i in range(la + 1):
        D[i][0] = i
    for j in range(lb + 1):
        D[0][j] = j
    for i in range(1, la + 1):
        for j in range(1, lb + 1):
            D[i][j] = min(D[i - 1][j] + 1, D[i][j - 1] + 1, D[i - 1][j - 1] + (0 if a[i - 1] == b[j - 1] else 1))
    return min(min(D[la][j] for j in range(lb + 1)), min(D[i][lb] for i in range(la + 1)))


def parse(s, n=10):
    assert isinstance(s, str) and len(s) == n and set(s) <= {"0", "1"}, s
    return tuple(int(c) for c in s)


class Conflict:
    def __init__(self, kind):
        self.kind = kind
        self.balls = {}
        self.cache = {}

    def __call__(self, u, v):
        key = (u, v) if u < v else (v, u)
        r = self.cache.get(key)
        if r is None:
            if self.kind == "ball":
                for w in key:
                    if w not in self.balls:
                        self.balls[w] = read_ball(w)
                r = not self.balls[key[0]].isdisjoint(self.balls[key[1]])
            else:
                r = d_sl(key[0], key[1]) <= 2
            self.cache[key] = r
        return r


def check_code(kind, path):
    data = json.load(open(path))
    code = [parse(s) for s in data["codebook"]]
    ok = len(set(code)) == len(code)
    conflict = Conflict(kind)
    bad = [(a, b) for a, b in itertools.combinations(code, 2) if conflict(a, b)]
    ok = ok and not bad
    extra = {}
    if kind == "sl":
        cb = Conflict("ball")
        extra["silent_ball_collisions_in_sl_code"] = sum(1 for a, b in itertools.combinations(code, 2) if cb(a, b))
    print(json.dumps({"check": "code", "criterion": kind, "file": path, "size": len(code),
                      "pairs_tested": len(code) * (len(code) - 1) // 2, "conflicting_pairs": len(bad),
                      "VALID": ok, **extra}))
    return ok


def check_cert(kind, path):
    t0 = time.time()
    data = json.load(open(path))
    assert data["graph"] == kind, "certificate is for a different graph"
    n = 10
    conflict = Conflict(kind)
    cover = {w: Fraction(0) for w in itertools.product(range(Q), repeat=n)}
    total = Fraction(0)
    npairs = 0
    for item in data["certificate"]["cliques"]:
        y = Fraction(item["weight"])
        assert y >= 0
        K = [parse(s) for s in item["words"]]
        assert len(set(K)) == len(K)
        for a, b in itertools.combinations(K, 2):
            npairs += 1
            if not conflict(a, b):
                print(json.dumps({"check": "cert", "VALID": False, "reason": "not a clique", "pair": [a, b]}))
                return False
        for w in K:
            cover[w] += y
        total += y
    mincov = min(cover.values())
    ok = mincov > 0
    bound = total / mincov if ok else None
    ub = bound.numerator // bound.denominator if ok else None
    print(json.dumps({"check": "cert", "criterion": kind, "file": path,
                      "num_cliques": len(data["certificate"]["cliques"]), "clique_pairs_tested": npairs,
                      "distinct_pairs_tested": len(conflict.cache),
                      "words_covered": len(cover), "sum_weights": float(total), "min_cover": float(mincov),
                      "exact_frac_upper_bound": float(bound) if ok else None,
                      "CERTIFIED_UPPER_BOUND": ub, "matches_file_upper_bound": ub == data.get("upper_bound"),
                      "VALID": ok, "seconds": round(time.time() - t0, 2)}))
    return ok


if __name__ == "__main__":
    mode, kind, path = sys.argv[1], sys.argv[2], sys.argv[3]
    assert kind in ("ball", "sl")
    good = check_code(kind, path) if mode == "code" else check_cert(kind, path)
    sys.exit(0 if good else 1)
