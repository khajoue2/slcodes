"""GPU (cupy) batched tabu search for a ball-disjoint code of a TARGET size (SEARCH CODE, not a certificate).

Run with the project venv:
    /home/farzaneh/projects/slcodes/.venv/bin/python gpu_tabu_lb.py --case unc --group none --k 45 --out x.json
A hit is written as a codebook JSON and must be verified with the pure-stdlib verify_codebook.py.

Formulation: B replicas, each a set of exactly k vertices of the (quotient) conflict graph. cost = number of
conflicting pairs inside the set. One move swaps a set vertex u (most conflicts, not tabu) for an outside vertex v
(fewest conflicts after removing u, not tabu). All replicas move simultaneously with dense tensor operations.
With --group the search runs on the quotient graph of codes invariant under that subgroup of letter permutations
(only orbits of full size are used, so the lifted code has k * |H| words).
"""
import argparse
import json
import os
import time

import numpy as np

import common
import search_lb


def bitset_to_matrix(qadj):
    M = len(qadj)
    nbytes = (M + 7) // 8
    A = np.zeros((M, M), dtype=np.uint8)
    for i, m in enumerate(qadj):
        A[i] = np.unpackbits(np.frombuffer(m.to_bytes(nbytes, "little"), dtype=np.uint8), bitorder="little")[:M]
    assert np.array_equal(A, A.T) and not A.diagonal().any()
    return A


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=["unc", "h2"], required=True)
    ap.add_argument("--group", default="none", choices=sorted(search_lb.GROUPS))
    ap.add_argument("--k", type=int, required=True, help="target number of (quotient) vertices")
    ap.add_argument("--batch", type=int, default=1024)
    ap.add_argument("--steps", type=int, default=200000)
    ap.add_argument("--time", type=float, default=300.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--tenure-in", type=int, default=12)
    ap.add_argument("--tenure-out", type=int, default=4)
    ap.add_argument("--init", default=None, help="codebook JSON; replicas start from its orbits plus random vertices")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    import cupy as cp

    t0 = time.perf_counter()
    max_h = 2 if a.case == "h2" else None
    words = common.build_words(max_h)
    adj, _, _ = common.build_conflict_graph(words)
    orbs, wts, qadj = search_lb.quotient(words, adj, search_lb.GROUPS[a.group])
    full = max(wts)
    keep = [i for i, w in enumerate(wts) if w == full]
    if len(keep) != len(orbs):
        sel = 0
        for i in keep:
            sel |= 1 << i
        remap = {v: j for j, v in enumerate(keep)}
        q2 = []
        for i in keep:
            m = qadj[i] & sel
            r = 0
            for b in common.bits(m):
                r |= 1 << remap[b]
            q2.append(r)
        orbs, qadj = [orbs[i] for i in keep], q2
    M = len(orbs)
    A_np = bitset_to_matrix(qadj)
    print("case=%s group=%s quotient_vertices=%d orbit_size=%d target k=%d (=%d words) batch=%d density=%.3f (setup %.1fs)" % (
        a.case, a.group, M, full, a.k, a.k * full, a.batch, A_np.mean(), time.perf_counter() - t0), flush=True)

    cp.random.seed(a.seed)
    rng = np.random.default_rng(a.seed)
    A = cp.asarray(A_np, dtype=cp.int16)
    Af = A.astype(cp.float32)
    B, k = a.batch, a.k
    ar = cp.arange(B)

    init_idx = None
    if a.init:
        cw = {common.s2w(s) for s in json.load(open(a.init))["codebook"]}
        init_idx = [j for j, o in enumerate(orbs) if all(words[v] in cw for v in o)]
        assert len(init_idx) * full == len(cw), "init code is not a union of full-size orbits of this group"
        assert len(init_idx) <= k
        print("warm start: %d quotient vertices from %s" % (len(init_idx), a.init), flush=True)

    def fresh(nrep):
        xs = np.zeros((nrep, M), dtype=bool)
        for r in range(nrep):
            if init_idx is not None and r % 2 == 0:
                base = list(init_idx)
                rest = np.setdiff1d(np.arange(M), base)
                extra = rng.choice(rest, size=k - len(base), replace=False)
                xs[r, base] = True
                xs[r, extra] = True
            else:
                xs[r, rng.choice(M, size=k, replace=False)] = True
        return xs

    x = cp.asarray(fresh(B))
    conf = (x.astype(cp.float32) @ Af).astype(cp.int16)
    tabu_in = cp.zeros((B, M), dtype=cp.int32)     # vertex may not ENTER before this step
    tabu_out = cp.zeros((B, M), dtype=cp.int32)    # vertex may not LEAVE before this step
    best_cost = cp.full(B, 10 ** 6, dtype=cp.int32)
    best_seen = 10 ** 6
    hit = None
    step = 0
    t_loop = time.perf_counter()
    noise = cp.random.random((B, M), dtype=cp.float32)
    last_log = t_loop
    while step < a.steps and time.perf_counter() - t0 < a.time:
        step += 1
        if step % 4 == 0:
            noise = cp.random.random((B, M), dtype=cp.float32)
        else:
            noise = cp.roll(noise, 977, axis=1)
        conf_f = conf.astype(cp.float32)
        su = cp.where(x & (tabu_out <= step), conf_f + noise, -1.0)
        u = su.argmax(axis=1)
        Au = A[u]
        sv = cp.where((~x) & (tabu_in <= step), conf_f - Au.astype(cp.float32) + noise, 1e9)
        v = sv.argmin(axis=1)
        x[ar, u] = False
        x[ar, v] = True
        conf += A[v] - Au
        tabu_in[ar, u] = step + a.tenure_in + cp.random.randint(0, a.tenure_in, size=B, dtype=cp.int32)
        tabu_out[ar, v] = step + a.tenure_out + cp.random.randint(0, a.tenure_out, size=B, dtype=cp.int32)
        cost = (conf * x).sum(axis=1, dtype=cp.int32) // 2
        best_cost = cp.minimum(best_cost, cost)
        cmin = int(cost.min())
        if cmin < best_seen:
            best_seen = cmin
            print("  step=%d best conflicts=%d (t=%.1fs)" % (step, best_seen, time.perf_counter() - t0), flush=True)
        if cmin == 0:
            r = int(cost.argmin())
            hit = cp.asnumpy(cp.nonzero(x[r])[0])
            break
        if time.perf_counter() - last_log > 30:
            last_log = time.perf_counter()
            bc = cp.asnumpy(best_cost)
            print("  step=%d %.0f steps/s  current cost min/median=%d/%d  best-ever per replica min/median=%d/%d" % (
                step, step / (time.perf_counter() - t_loop), cmin, int(cp.median(cost)), bc.min(), int(np.median(bc))), flush=True)
    rate = step / max(time.perf_counter() - t_loop, 1e-9)
    mem = cp.get_default_memory_pool().used_bytes() / 2 ** 20
    res = {
        "problem": {"q": 4, "n": 6, "t": 1, "max_h": max_h, "mode": "windowed ball-disjoint (sl_ball)"},
        "method": {"name": "GPU batched tabu search (cupy) for a target size", "group": a.group,
                   "group_generators": search_lb.GROUPS[a.group], "seed": a.seed, "batch": B, "steps": step,
                   "target_quotient_vertices": k, "steps_per_second": round(rate, 1), "replica_moves": step * B,
                   "warm_start": a.init, "gpu_pool_mb": round(mem, 1)},
        "status": "BEST-FOUND" if hit is not None else "NOT-FOUND",
        "elapsed_seconds": round(time.perf_counter() - t0, 2),
        "best_conflicts": best_seen,
    }
    if hit is not None:
        code = sorted(v for o in hit for v in orbs[int(o)])
        for i, p in enumerate(code):
            for q in code[i + 1:]:
                assert not (adj[p] >> q) & 1
        res["lower_bound"] = len(code)
        res["codebook"] = [common.w2s(words[v]) for v in code]
        with open(a.out, "w") as f:
            json.dump(res, f, indent=1)
    else:
        with open(os.path.splitext(a.out)[0] + ".notfound.json", "w") as f:
            json.dump(res, f, indent=1)
    print("DONE case=%s group=%s k=%d words=%d found=%s best_conflicts=%d steps=%d (%.0f steps/s, %d replicas, %.2e moves) gpu_pool=%.0fMB elapsed=%.1fs" % (
        a.case, a.group, k, k * full, hit is not None, best_seen, step, rate, B, step * B, mem, time.perf_counter() - t0), flush=True)


if __name__ == "__main__":
    main()
