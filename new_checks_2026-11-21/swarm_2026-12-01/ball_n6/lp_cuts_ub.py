"""Upper bound on alpha_ball(4,6,1) via the S_4-orbit clique LP with many rounds of clique cuts.

LP:  max sum_o |o| x_o   s.t.  sum_o |C ∩ o| x_o <= 1  for every conflict clique C in the pool, x >= 0.
A dual solution y >= 0 gives the fractional clique cover {(gC, y_C/24) : g in S_4}; its total weight
bounds alpha. The certificate (cliques + integer weights) is written to JSON and must be checked with
check_ub_certificate.py, which rebuilds everything from the reference sl_ball in exact integer arithmetic.
"""
import argparse
import json
import random
import time

import common

EPS = 1e-9


class Tableau:
    """Dictionary-form simplex: x_B = b - T x_N, z = z0 + c x_N (maximise). Vars: 0..n-1 structural, n+k slack k."""

    def __init__(self, cost):
        self.n = len(cost)
        self.c = list(map(float, cost))
        self.z0 = 0.0
        self.T, self.b, self.basis = [], [], []
        self.nonbasis = list(range(self.n))
        self.where = {j: ("N", j) for j in range(self.n)}
        self.nslack = 0
        self.pivots = 0

    def add_row(self, a):
        """Add constraint a.x <= 1; returns slack id."""
        n = self.n
        row = [0.0] * n
        rhs = 1.0
        for o, coef in enumerate(a):
            if not coef:
                continue
            kind, pos = self.where[o]
            if kind == "N":
                row[pos] += coef
            else:
                rhs -= coef * self.b[pos]
                Ti = self.T[pos]
                row = [r - coef * t for r, t in zip(row, Ti)]
        sid = n + self.nslack
        self.nslack += 1
        self.where[sid] = ("B", len(self.T))
        self.T.append(row)
        self.b.append(rhs)
        self.basis.append(sid)
        return sid

    def pivot(self, r, j):
        self.pivots += 1
        T, b, c = self.T, self.b, self.c
        p = T[r][j]
        prow = [v / p for v in T[r]]
        prow[j] = 1.0 / p
        br = b[r] / p
        for i in range(len(T)):
            if i == r:
                continue
            f = T[i][j]
            if f != 0.0:
                row = [x - f * y for x, y in zip(T[i], prow)]
                row[j] = -f / p
                T[i] = row
                b[i] -= f * br
        f = c[j]
        if f != 0.0:
            self.z0 += f * br
            nc = [x - f * y for x, y in zip(c, prow)]
            nc[j] = -f / p
            self.c = nc
        T[r] = prow
        b[r] = br
        ent, lea = self.nonbasis[j], self.basis[r]
        self.basis[r], self.nonbasis[j] = ent, lea
        self.where[ent] = ("B", r)
        self.where[lea] = ("N", j)

    def primal(self):
        stall = 0
        last = self.z0
        while True:
            c = self.c
            if stall > 50:  # Bland
                j = next((k for k in sorted(range(self.n), key=lambda k: self.nonbasis[k]) if c[k] > EPS), None)
            else:
                j = max(range(self.n), key=c.__getitem__)
                if c[j] <= EPS:
                    j = None
            if j is None:
                return
            best, r = None, None
            for i, Ti in enumerate(self.T):
                t = Ti[j]
                if t > EPS:
                    ratio = self.b[i] / t
                    if best is None or ratio < best - 1e-12 or (ratio < best + 1e-12 and self.basis[i] < self.basis[r]):
                        best, r = ratio, i
            if r is None:
                raise RuntimeError("unbounded")
            self.pivot(r, j)
            stall = stall + 1 if self.z0 <= last + 1e-12 else 0
            last = self.z0

    def dual(self):
        while True:
            r = min(range(len(self.b)), key=self.b.__getitem__)
            if self.b[r] >= -EPS:
                return
            Tr, c = self.T[r], self.c
            best, j = None, None
            for k in range(self.n):
                t = Tr[k]
                if t < -EPS:
                    ratio = c[k] / t
                    if best is None or ratio < best - 1e-12 or (ratio < best + 1e-12 and t < Tr[j]):
                        best, j = ratio, k
            if j is None:
                raise RuntimeError("dual unbounded / primal infeasible")
            self.pivot(r, j)

    def x(self):
        out = [0.0] * self.n
        for i, v in enumerate(self.basis):
            if v < self.n:
                out[v] = self.b[i]
        return out

    def duals(self):
        """slack id -> dual value (only nonbasic slacks can be nonzero)."""
        return {v: -self.c[k] for k, v in enumerate(self.nonbasis) if v >= self.n and -self.c[k] > 1e-11}

    def purge(self, keep_max, slack_tol=0.05):
        cand = [(self.b[i], i) for i, v in enumerate(self.basis) if v >= self.n and self.b[i] > slack_tol]
        excess = len(self.T) - keep_max
        if excess <= 0 or not cand:
            return []
        cand.sort(reverse=True)
        drop = {i for _, i in cand[:excess]}
        removed = [self.basis[i] for i in drop]
        for v in removed:
            del self.where[v]
        keep = [i for i in range(len(self.T)) if i not in drop]
        self.T = [self.T[i] for i in keep]
        self.b = [self.b[i] for i in keep]
        self.basis = [self.basis[i] for i in keep]
        for i, v in enumerate(self.basis):
            self.where[v] = ("B", i)
        return removed


def separate(adj, N, wv, reps, nbrs, rng, tries, ALL):
    """Randomised weight-ordered greedy for cliques of weight > 1; returns list of (weight, maximal clique)."""
    found = {}
    for r in reps:
        cand = [v for v in nbrs[r] if wv[v] > 1e-9]
        for t in range(tries):
            if t == 0:
                order = sorted(cand, key=lambda v: -wv[v])
            else:
                amp = (0.1, 0.3, 1.0, 3.0)[t % 4]
                order = sorted(cand, key=lambda v: -wv[v] * (1.0 + amp * rng.random()))
            rem = adj[r]
            cl = [r]
            wt = wv[r]
            for v in order:
                if (rem >> v) & 1:
                    cl.append(v)
                    wt += wv[v]
                    rem &= adj[v]
            if wt > 1.0 + 1e-6:
                # extend with zero-weight vertices to a maximal clique (lifting)
                while rem:
                    sh = rng.randrange(N)
                    hi = rem >> sh
                    l = (hi & -hi) << sh if hi else (rem & -rem)
                    v = l.bit_length() - 1
                    cl.append(v)
                    rem &= adj[v]
                key = tuple(sorted(cl))
                found[key] = wt
    return sorted(((w, list(k)) for k, w in found.items()), reverse=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=["unc", "h2"], required=True)
    ap.add_argument("--time", type=float, default=300.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--tries", type=int, default=12)
    ap.add_argument("--max-tries", type=int, default=800)
    ap.add_argument("--per-round", type=int, default=40)
    ap.add_argument("--max-rows", type=int, default=520)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    t0 = time.perf_counter()
    rng = random.Random(a.seed)
    max_h = 2 if a.case == "h2" else None
    words = common.build_words(max_h)
    N = len(words)
    ALL = (1 << N) - 1
    adj, balls, by_window = common.build_conflict_graph(words)
    gens = [(1, 0, 2, 3), (1, 2, 3, 0)]
    for g in gens:
        if not common.is_automorphism(adj, common.vertex_perm(words, g)):
            raise RuntimeError("non-automorphism generator")
    G = common.group_closure(gens)
    assert len(G) == 24
    oid, orbs = common.orbits_of(words, G)
    n = len(orbs)
    sizes = [len(o) for o in orbs]
    reps_all = [o[0] for o in orbs]
    nbrs = {r: common.bits(adj[r]) for r in reps_all}
    print("case=%s N=%d orbits=%d automorphisms verified (2 generators, |G|=24)" % (a.case, N, n), flush=True)

    tab = Tableau(sizes)
    cliques = {}   # slack id -> clique vertex list
    seen = {}      # row tuple -> slack id (live rows only)

    def add_clique(cl):
        row = [0] * n
        for v in cl:
            row[oid[v]] += 1
        key = tuple(row)
        if key in seen:
            return False
        sid = tab.add_row(row)
        seen[key] = sid
        cliques[sid] = cl
        return True

    for y, m in by_window.items():
        add_clique(common.bits(m))
    tab.primal()
    base = tab.z0
    print("base window LP nu* = %.8f rows=%d pivots=%d t=%.1fs" % (base, len(tab.T), tab.pivots, time.perf_counter() - t0), flush=True)
    history = [{"stage": "base_lp", "rows": len(tab.T), "lp": round(base, 8)}]

    def certificate():
        d = tab.duals()
        items = []
        for sid, yv in d.items():
            Y = int(round(yv * 10 ** 12))
            if Y > 0:
                items.append((cliques[sid], Y))
        cover = [0] * n  # scaled by 24 * 1e12 / ... : cover_o = sum_i Y_i * 24 * |C_i∩o| / |o|
        for cl, Y in items:
            cnt = {}
            for v in cl:
                cnt[oid[v]] = cnt.get(oid[v], 0) + 1
            for o, k in cnt.items():
                assert (24 * k) % sizes[o] == 0
                cover[o] += Y * (24 * k // sizes[o])
        mc = min(cover)
        tot = 24 * sum(Y for _, Y in items)
        return items, tot, mc

    def save(final=False):
        items, tot, mc = certificate()
        ub_floor = tot // mc
        res = {
            "problem": {"q": 4, "n": 6, "t": 1, "max_h": max_h, "mode": "windowed ball-disjoint (sl_ball)", "num_words": N},
            "method": {"name": "S_4-orbit clique LP, randomised greedy clique cuts, pure-Python tableau simplex",
                       "seed": a.seed, "time_limit": a.time, "tries": a.tries, "per_round": a.per_round},
            "status": "CERTIFIED upper bound (pending check_ub_certificate.py)",
            "base_window_lp": round(base, 8),
            "lp_value_float": round(tab.z0, 8),
            "certificate_semantics": "every image g(C), g in S_4 (24 letter permutations), is a conflict clique with weight Y/24; "
                                     "alpha <= floor(24*sum(Y) / min_v cover(v)) where cover(v) = sum_C Y_C * #{g : v in g(C)}",
            "sum_Y_times_24": str(tot),
            "min_cover": str(mc),
            "frac_upper_bound": tot / mc,
            "upper_bound": ub_floor,
            "num_cliques": len(items),
            "elapsed_seconds": round(time.perf_counter() - t0, 2),
            "time_limit_hit": final,
            "history": history,
            "cliques": [{"Y": str(Y), "words": [common.w2s(words[v]) for v in sorted(cl)]} for cl, Y in items],
        }
        with open(a.out, "w") as f:
            json.dump(res, f)
        return tot / mc

    rnd = 0
    tries = a.tries
    stop_reason = "time_limit"
    while time.perf_counter() - t0 < a.time:
        rnd += 1
        x = tab.x()
        wv = [x[oid[v]] for v in range(N)]
        reps = [r for r in reps_all if wv[r] > 1e-9]
        found = separate(adj, N, wv, reps, nbrs, rng, tries, ALL)
        if not found and tries < a.max_tries:
            tries = min(a.max_tries, tries * 4)
            print("  no violated clique; escalating tries to %d (t=%.1fs)" % (tries, time.perf_counter() - t0), flush=True)
            continue
        added = 0
        maxv = found[0][0] - 1.0 if found else 0.0
        for wt, cl in found:
            if add_clique(cl):
                added += 1
                if added >= a.per_round:
                    break
        if added == 0:
            stop_reason = "no_violated_clique_found"
            break
        tab.dual()
        for sid in tab.purge(a.max_rows):
            cl = cliques.pop(sid)
            row = [0] * n
            for v in cl:
                row[oid[v]] += 1
            seen.pop(tuple(row), None)
        cert = save()
        history.append({"stage": "round_%d" % rnd, "added": added, "max_viol": round(maxv, 6), "rows": len(tab.T),
                        "lp": round(tab.z0, 8), "cert": round(cert, 8), "t": round(time.perf_counter() - t0, 1)})
        print("round %d added=%d maxviol=%.4f rows=%d lp=%.6f cert=%.6f pivots=%d t=%.1fs" % (
            rnd, added, maxv, len(tab.T), tab.z0, cert, tab.pivots, time.perf_counter() - t0), flush=True)
    history.append({"stage": "stop", "reason": stop_reason})
    cert = save(final=(stop_reason == "time_limit"))
    print("DONE case=%s stop=%s frac_ub=%.8f int_ub=%d rounds=%d elapsed=%.1fs -> %s" % (
        a.case, stop_reason, cert, int(cert), rnd, time.perf_counter() - t0, a.out), flush=True)


if __name__ == "__main__":
    main()
