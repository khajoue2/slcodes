"""Fixed-size tabu search (min-conflicts) for binary n=10, t=1 codes.

  python3 search_codes.py --graph ball|sl --k 27 --seconds 300 --seed 1 --out FILE.json

Searches for k words with no conflict edge inside (conflict = read balls intersect for
'ball', d_SL <= 2 for 'sl').  On success it tries k+1, k+2, ... until the time limit.
Result is BEST-FOUND only (a lower bound); verify with check_certificates.py.
"""
from __future__ import annotations

import argparse
import json
import random
import time
from pathlib import Path

import common


def tabu_fixed_k(adj, nbrs, k, rng, deadline, init=None, restart_every=150000):
    N = len(adj)
    total_moves = 0
    while time.time() < deadline:
        if init is not None and rng.random() < 0.7:
            S = list(init)
            rest = [v for v in range(N) if v not in set(S)]
            rng.shuffle(rest)
            S += rest[: k - len(S)]
        else:
            S = rng.sample(range(N), k)
        inS = [False] * N
        cnt = [0] * N
        for u in S:
            inS[u] = True
        for u in S:
            for w in nbrs[u]:
                cnt[w] += 1
        f = sum(cnt[u] for u in S) // 2
        tabu = [0] * N
        it = 0
        best_f = f
        while f > 0 and it < restart_every:
            it += 1
            if (it & 1023) == 0 and time.time() > deadline:
                break
            confl = [u for u in S if cnt[u] > 0]
            u = rng.choice(confl)
            au = adj[u]
            cu = cnt[u]
            bestv = -1
            bestval = 10 ** 9
            ties = 0
            for v in range(N):
                if inS[v]:
                    continue
                val = cnt[v] - ((au >> v) & 1)
                if tabu[v] > it and f + val - cu >= best_f:
                    continue
                if val < bestval:
                    bestval = val
                    bestv = v
                    ties = 1
                elif val == bestval:
                    ties += 1
                    if rng.random() * ties < 1.0:
                        bestv = v
            if bestv < 0:
                continue
            v = bestv
            # swap u out, v in
            inS[u] = False
            inS[v] = True
            S[S.index(u)] = v
            for w in nbrs[u]:
                cnt[w] -= 1
            for w in nbrs[v]:
                cnt[w] += 1
            f += bestval - cu
            tabu[u] = it + 8 + rng.randrange(12)
            if f < best_f:
                best_f = f
        total_moves += it
        if f == 0:
            return sorted(S), total_moves
    return None, total_moves


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--graph", choices=["ball", "sl"], required=True)
    ap.add_argument("--k", type=int, default=27)
    ap.add_argument("--seconds", type=float, default=300.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--init", type=str, default=None, help="JSON file with key 'codebook' to seed from")
    ap.add_argument("--out", type=str, required=True)
    args = ap.parse_args()

    t0 = time.time()
    adj = common.build_graph(args.graph)
    nbrs = [common.bits(a) for a in adj]
    rng = random.Random(args.seed)
    deadline = t0 + args.seconds
    init = None
    if args.init:
        init = [int(s, 2) for s in json.loads(Path(args.init).read_text())["codebook"]]
    best = init if init and all((adj[a] >> b) & 1 == 0 for a in init for b in init if a != b) else None
    k = args.k
    log = []
    moves = 0
    while time.time() < deadline:
        code, mv = tabu_fixed_k(adj, nbrs, k, rng, deadline, init=best)
        moves += mv
        if code is None:
            break
        best = code
        log.append({"k": k, "found_at_seconds": round(time.time() - t0, 2)})
        out = {
            "problem": {"q": 2, "n": 10, "t": 1, "constraint": "none",
                        "criterion": "pairwise disjoint B_1 read balls" if args.graph == "ball" else "pairwise d_SL >= 3"},
            "method": {"name": "fixed-k min-conflicts tabu search", "seed": args.seed,
                       "time_limit_seconds": args.seconds, "start_k": args.k},
            "status": "BEST-FOUND",
            "lower_bound": len(best),
            "codebook": [common.w2s(i) for i in best],
            "log": log,
            "elapsed_seconds": round(time.time() - t0, 2),
            "time_limit_hit": False,
        }
        Path(args.out).write_text(json.dumps(out, indent=1))
        print("FOUND", k, "at", round(time.time() - t0, 1), "s", flush=True)
        k += 1
    final = {
        "graph": args.graph, "seed": args.seed, "best_size": len(best) if best else None,
        "failed_target_k": k, "moves": moves, "elapsed_seconds": round(time.time() - t0, 2),
        "time_limit_hit": time.time() >= deadline, "log": log,
    }
    Path(args.out + ".runlog.json").write_text(json.dumps(final, indent=1))
    print(json.dumps(final))


if __name__ == "__main__":
    main()
