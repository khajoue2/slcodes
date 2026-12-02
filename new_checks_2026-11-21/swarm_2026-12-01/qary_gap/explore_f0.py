"""Exploration: minimal modulus M for purely additive position-linear syndromes
f(x) = sum_i i*w(x_i) mod M  (family F0) whose level sets are all single-deletion codes."""
import itertools, sys, time
from qgap_core import all_strings

def cliques(q, n):
    out = []
    for y in all_strings(q, n - 1):
        sup = set()
        for i in range(n):
            for c in range(q):
                sup.add(y[:i] + (c,) + y[i:])
        out.append(sorted(sup))
    return out

def valid(cl, w, M):
    for sup in cl:
        seen = set()
        for x in sup:
            f = 0
            for i, a in enumerate(x, 1):
                f += i * w[a]
            f %= M
            if f in seen:
                return False
            seen.add(f)
    return True

if __name__ == "__main__":
    q = int(sys.argv[1]); nmax = int(sys.argv[2]); Mcap = int(sys.argv[3])
    for n in range(2, nmax + 1):
        cl = cliques(q, n)
        omega = (q - 1) * n + 1
        t0 = time.time()
        found = None
        for M in range(omega, Mcap + 1):
            for w in itertools.product(range(M), repeat=q - 1):
                if w[0] == 0 or (q > 2 and len(set(w)) < q - 1):
                    continue
                if valid(cl, (0,) + w, M):
                    found = (M, (0,) + w)
                    break
            if found:
                break
        print(f"q={q} n={n} omega={omega} qn={q*n} min M (F0) = {found} t={time.time()-t0:.1f}", flush=True)
