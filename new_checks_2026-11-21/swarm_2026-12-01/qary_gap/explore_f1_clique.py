"""Exploration (pure stdlib): difference-clique lower bound for the first-order position-linear
family F1(G), any finite abelian group G.

f(x) = sum_i i*g(x_i,x_{i+1}) = <g, c(x)>, c(x) in Z^K the feature vector (K = q(q+1)).
Validity <=> <g, d> != 0 for every d in Delta_n = {c(x)-c(x') : x != x' share a deletion}.
If P = {p_0,...,p_m} in Z^K has all pairwise differences in +-Delta_n, then <g, .> is injective on P,
hence |G| >= |P|.  We search for a largest such P containing 0 (max clique in the Cayley graph).
"""
import sys, time
from qgap_core import all_strings, exact_mis, bits


def feature(x, q):
    n = len(x)
    c = [0] * (q * (q + 1))
    for i in range(n):
        b = x[i + 1] if i + 1 < n else q
        c[x[i] * (q + 1) + b] += i + 1
    return tuple(c)


def delta_set(q, n):
    out = {}
    for y in all_strings(q, n - 1):
        sup = set()
        for i in range(n):
            for c in range(q):
                sup.add(y[:i] + (c,) + y[i:])
        sup = sorted(sup)
        feats = [feature(x, q) for x in sup]
        for i in range(len(sup)):
            for j in range(len(sup)):
                if i != j:
                    d = tuple(a - b for a, b in zip(feats[i], feats[j]))
                    out.setdefault(d, (sup[i], sup[j]))
    return out


if __name__ == "__main__":
    q, n = int(sys.argv[1]), int(sys.argv[2])
    tl = float(sys.argv[3]) if len(sys.argv) > 3 else 120
    t0 = time.time()
    DS = delta_set(q, n)
    V = sorted(DS)
    N = len(V)
    print(f"q={q} n={n} |+-Delta|={N} qn={q*n} omega(G)={(q-1)*n+1}", flush=True)
    ix = {v: i for i, v in enumerate(V)}
    adj = [0] * N
    for i, u in enumerate(V):
        m = 0
        for d in V:                       # u - w = d  => w = u - d
            w = tuple(a - b for a, b in zip(u, d))
            j = ix.get(w)
            if j is not None:
                m |= 1 << j
        adj[i] = m & ~(1 << i)
    assert all((adj[j] >> i) & 1 for i in range(N) for j in bits(adj[i]))
    deg = [a.bit_count() for a in adj]
    print(f"  neighbourhood graph: {N} vertices, avg degree {sum(deg)/N:.1f}, build {time.time()-t0:.1f}s", flush=True)
    # max clique = max independent set in complement
    full = (1 << N) - 1
    cadj = [full & ~adj[i] & ~(1 << i) for i in range(N)]
    order = sorted(range(N), key=lambda v: (cadj[v].bit_count(), v))
    sol, proved, nodes = exact_mis(cadj, N, order=order, time_limit=tl)
    print(f"  max clique through 0: {len(sol)+1} (proved={proved}, nodes={nodes}) t={time.time()-t0:.1f}", flush=True)
    for v in sol[:40]:
        print("    ", V[v], "from", "".join(map(str, DS[V[v]][0])), "-", "".join(map(str, DS[V[v]][1])))
