"""GPU exhaustive search: is there a code of size T in the binary conflict graph?  (SEARCH code)

Needs the project venv (numpy + cupy).  It is NOT a checker; the pure-stdlib counterpart
that implements the same search rules is check_exhaustive.py.

  .venv/bin/python gpu_search.py --graph ball|sl --n 10 --T 27 --out result.json

Search rules (identical in check_exhaustive.py, so total node counts must agree exactly when
no code of size T exists):
  * words in lexicographic order; H0 = words starting with 0, H1 = words starting with 1;
  * the bit-complement is an automorphism swapping H0 and H1, so a T-code may be assumed to
    have |C & H0| >= need0 = ceil(T/2);
  * depth-first take/skip branching on the lowest remaining candidate j;
  * phase 1 (j in H0), with s0 words chosen:   r0 = min(s0 + c0[j], c0[0]);
        prune if r0 < need0;
        prune if r0 + ub1 < T,  ub1 = min_k ( sum_{blocks b<k} min(cap64[b], |A1 & block b|) + c1[64k] )
        where A1 = still-allowed words of H1;
  * phase 2 (no candidates left in H0):  need1 = T - s0;
        prune if s1 + c1[j] < need1 or s1 + |candidates| < need1;  success when s1 == need1.
c0, c1, cap64 are the exact Russian-doll tables from half_tables.py.
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np

import common

KERNEL_SRC = r'''
typedef unsigned long long u64;
#define HW (W/2)
#define HALF (HW*64)

extern "C" __global__ void dfs(
    const u64* comp, const int* c0, const int* c1, const int* cap64,
    const u64* rootP, const int* rootS, const short* rootPath, int R, int* next,
    u64* stk, int* stk_s, short* path, int* depth, u64* nodes, int* found, int* anyfound,
    int T, int need0, long long budget, int B)
{
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= B) return;
    u64* ms = stk + (size_t)tid * MAXD * W;
    int* mss = stk_s + (size_t)tid * MAXD * 2;
    short* mp = path + (size_t)tid * PL;
    int d = 0;
    long long cnt = 0;
    u64 P[W];
    const int cap0 = c0[0];
    while (cnt < budget) {
        if (d == 0) {
            if (*anyfound) break;
            int r = atomicAdd(next, 1);
            if (r >= R) break;
            for (int w = 0; w < W; w++) ms[w] = rootP[(size_t)r * W + w];
            mss[0] = rootS[2 * r]; mss[1] = rootS[2 * r + 1];
            int np = mss[0] + mss[1];
            for (int k = 0; k < np; k++) mp[k] = rootPath[(size_t)r * PL + k];
            d = 1;
        }
        d--;
        for (int w = 0; w < W; w++) P[w] = ms[(size_t)d * W + w];
        int s0 = mss[2 * d], s1 = mss[2 * d + 1];
        while (true) {
            cnt++;
            int w = 0;
            while (w < W && P[w] == 0ull) w++;
            if (w == W) break;
            int b = __ffsll((long long)P[w]) - 1;
            int j = w * 64 + b;
            if (w < HW) {
                int r0 = s0 + c0[j];
                if (r0 > cap0) r0 = cap0;
                if (r0 < need0) break;
                int acc = 0; int ub1 = c1[0];
                for (int w2 = HW; w2 < W; w2++) {
                    int pc = __popcll(P[w2]); int cw = cap64[w2 - HW];
                    acc += (pc < cw ? pc : cw);
                    int v = acc + c1[(w2 + 1 - HW) * 64];
                    if (v < ub1) ub1 = v;
                }
                if (r0 + ub1 < T) break;
                P[w] ^= (1ull << b);
                for (int w2 = 0; w2 < W; w2++) ms[(size_t)d * W + w2] = P[w2];
                mss[2 * d] = s0; mss[2 * d + 1] = s1; d++;
                const u64* cr = comp + (size_t)j * W;
                for (int w2 = w; w2 < W; w2++) P[w2] &= cr[w2];
                mp[s0 + s1] = (short)j; s0++;
            } else {
                int need1 = T - s0;
                if (s1 + c1[j - HALF] < need1) break;
                int pc = 0;
                for (int w2 = w; w2 < W; w2++) pc += __popcll(P[w2]);
                if (s1 + pc < need1) break;
                P[w] ^= (1ull << b);
                for (int w2 = 0; w2 < W; w2++) ms[(size_t)d * W + w2] = P[w2];
                mss[2 * d] = s0; mss[2 * d + 1] = s1; d++;
                const u64* cr = comp + (size_t)j * W;
                for (int w2 = w; w2 < W; w2++) P[w2] &= cr[w2];
                mp[s0 + s1] = (short)j; s1++;
                if (s1 >= need1) {
                    found[3 * tid] = 1; found[3 * tid + 1] = s0; found[3 * tid + 2] = s1;
                    *anyfound = 1;
                    depth[tid] = d; nodes[tid] = (u64)cnt;
                    return;
                }
            }
        }
    }
    depth[tid] = d; nodes[tid] = (u64)cnt;
}
'''


def int_to_words(x, W):
    return [(x >> (64 * w)) & 0xFFFFFFFFFFFFFFFF for w in range(W)]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--graph", choices=["ball", "sl"], required=True)
    ap.add_argument("--n", type=int, default=10)
    ap.add_argument("--T", type=int, required=True)
    ap.add_argument("--threads", type=int, default=32768)
    ap.add_argument("--budget", type=int, default=200000)
    ap.add_argument("--max-roots", type=int, default=400000)
    ap.add_argument("--seconds", type=float, default=1e9)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()
    import cupy as cp

    t0 = time.time()
    n = args.n
    N = 1 << n
    W = N // 64
    HALF = N // 2
    MAXD, PL = 40, 40
    T = args.T
    need0 = (T + 1) // 2
    tab = json.load(open("tables_%s_n%d.json" % (args.graph, n)))
    adj = common.build_graph(args.graph, n)
    full = (1 << N) - 1
    comp_np = np.array([int_to_words((~adj[j]) & full & ~((1 << (j + 1)) - 1), W) for j in range(N)], dtype=np.uint64)
    comp = cp.asarray(comp_np)
    c0 = cp.asarray(np.array(tab["c0"], dtype=np.int32))
    c1 = cp.asarray(np.array(tab["c1"], dtype=np.int32))
    cap64 = cp.asarray(np.array(tab["cap64"], dtype=np.int32))
    kern = cp.RawKernel(KERNEL_SRC, "dfs", options=("-DW=%d" % W, "-DMAXD=%d" % MAXD, "-DPL=%d" % PL))
    B = args.threads
    stk = cp.zeros((B, MAXD, W), dtype=cp.uint64)
    stk_s = cp.zeros((B, MAXD, 2), dtype=cp.int32)
    path = cp.zeros((B, PL), dtype=cp.int16)
    depth = cp.zeros(B, dtype=cp.int32)
    nodes = cp.zeros(B, dtype=cp.uint64)
    found = cp.zeros(3 * B, dtype=cp.int32)
    anyfound = cp.zeros(1, dtype=cp.int32)
    nxt = cp.zeros(1, dtype=cp.int32)
    ar = cp.arange(MAXD, dtype=cp.int32)[None, :]

    # pool of pending nodes (host side), LIFO by chunk
    pool_P = [np.array([int_to_words(full, W)], dtype=np.uint64)]
    pool_S = [np.zeros((1, 2), dtype=np.int32)]
    pool_path = [np.zeros((1, PL), dtype=np.int16)]
    pool_count = 1
    total_nodes = 0
    launches = 0
    solution = None
    budget = 64
    time_limit_hit = False
    while pool_count > 0:
        if time.time() - t0 > args.seconds:
            time_limit_hit = True
            break
        # take up to max_roots nodes from the end of the pool
        take_P, take_S, take_path, k = [], [], [], 0
        while pool_P and k < args.max_roots:
            cP, cS, cp_ = pool_P.pop(), pool_S.pop(), pool_path.pop()
            room = args.max_roots - k
            if len(cP) > room:
                pool_P.append(cP[:-room]); pool_S.append(cS[:-room]); pool_path.append(cp_[:-room])
                cP, cS, cp_ = cP[-room:], cS[-room:], cp_[-room:]
            take_P.append(cP); take_S.append(cS); take_path.append(cp_)
            k += len(cP)
        pool_count -= k
        rP = cp.asarray(np.concatenate(take_P)[::-1].copy())
        rS = cp.asarray(np.concatenate(take_S)[::-1].copy())
        rPath = cp.asarray(np.concatenate(take_path)[::-1].copy())
        nxt[0] = 0
        depth[:] = 0
        nodes[:] = 0
        kern(((B + 127) // 128,), (128,),
             (comp, c0, c1, cap64, rP, rS, rPath, np.int32(k), nxt,
              stk, stk_s, path, depth, nodes, found, anyfound,
              np.int32(T), np.int32(need0), np.int64(budget), np.int32(B)))
        launches += 1
        total_nodes += int(nodes.sum())
        if int(anyfound[0]):
            f = found.reshape(B, 3)
            tid = int(cp.nonzero(f[:, 0])[0][0])
            s0, s1 = int(f[tid, 1]), int(f[tid, 2])
            solution = [int(v) for v in cp.asnumpy(path[tid, : s0 + s1])]
            break
        consumed = min(int(nxt[0]), k)
        # unconsumed roots go back to the pool (keep order: they were reversed on upload)
        if consumed < k:
            pool_P.append(cp.asnumpy(rP[consumed:])[::-1].copy())
            pool_S.append(cp.asnumpy(rS[consumed:])[::-1].copy())
            pool_path.append(cp.asnumpy(rPath[consumed:])[::-1].copy())
            pool_count += k - consumed
        mask = ar < depth[:, None]
        ti, di = cp.nonzero(mask)
        if int(ti.size) > 0:
            pool_P.append(cp.asnumpy(stk[ti, di]))
            pool_S.append(cp.asnumpy(stk_s[ti, di]))
            pool_path.append(cp.asnumpy(path[ti]))
            pool_count += int(ti.size)
        if pool_count >= 4 * B:
            budget = args.budget
        elif pool_count < B:
            budget = min(budget, 4096) if launches > 3 else 64
        if launches % 20 == 0 or pool_count == 0:
            print("launch", launches, "pool", pool_count, "nodes", total_nodes, "sec", round(time.time() - t0, 1),
                  "rate_M/s", round(total_nodes / max(1e-9, time.time() - t0) / 1e6, 1), flush=True)
    res = {
        "graph": args.graph, "n": n, "T": T, "need0": need0,
        "exists_code_of_size_T": solution is not None if not time_limit_hit else None,
        "complete": (pool_count == 0 and solution is None) or solution is not None,
        "time_limit_hit": time_limit_hit, "total_nodes": total_nodes, "launches": launches,
        "pending_nodes_left": pool_count,
        "solution": [common.w2s(v, n) for v in solution] if solution else None,
        "device": "GPU (cupy RawKernel)", "threads": B, "elapsed_seconds": round(time.time() - t0, 2),
    }
    if solution:
        ok = all((adj[a] >> b) & 1 == 0 for a in solution for b in solution if a != b) and len(set(solution)) == len(solution)
        res["solution_valid_in_search_graph"] = ok
        res["solution_size"] = len(solution)
    print(json.dumps(res))
    if args.out:
        json.dump(res, open(args.out, "w"), indent=1)


if __name__ == "__main__":
    main()
