"""Greedy generation of single-edit (t = 1) DNA barcode whitelists under biological filters.

Search / acceleration code: needs NumPy, and CuPy for --backend gpu (use .venv/bin/python).
It is NOT part of the stdlib verification path. Every whitelist it writes must be re-verified with the
pure-stdlib engine (src/whitelist_audit/engine.py::find_window_collisions_t1_exact); --verify does that.

Modes
  window   exact fixed-window safety: read balls B_1(w) pairwise disjoint (same ball as engine.window_ball_ints_t1)
  hamming  substitution-only safety:  Hamming distance >= 3 (radius-1 Hamming balls disjoint)

Method: every 2n-bit word is visited once in a pseudo-random (bijective hash) order. A word is accepted when
no window of its ball is already owned by an accepted word. Conflicts inside a batch are resolved by keeping
the lowest-priority-index owner of each shared window. Passes repeat until one adds nothing, so the result is
maximal: every filtered word is either in the list or conflicts with it. Greedy size is a lower bound only.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
import time


def _xp(backend):
    import numpy as np
    if backend == "gpu":
        import cupy as cp
        return cp, np
    return np, np


def _u64(xp, v):
    return xp.uint64(v)


def _popcount64(xp, v):
    m1 = _u64(xp, 0x5555555555555555)
    m2 = _u64(xp, 0x3333333333333333)
    m4 = _u64(xp, 0x0F0F0F0F0F0F0F0F)
    h01 = _u64(xp, 0x0101010101010101)
    v = v - ((v >> _u64(xp, 1)) & m1)
    v = (v & m2) + ((v >> _u64(xp, 2)) & m2)
    v = (v + (v >> _u64(xp, 4))) & m4
    return (v * h01) >> _u64(xp, 56)


def bio_ok(xp, w, n, max_run, gc_lo, gc_hi):
    """Vectorised filter: max homopolymer run <= max_run and gc_lo <= GC count <= gc_hi (A=0,C=1,G=2,T=3)."""
    even_n = _u64(xp, int("01" * n, 2))
    gc = _popcount64(xp, (w ^ (w >> _u64(xp, 1))) & even_n)
    ok = (gc >= _u64(xp, gc_lo)) & (gc <= _u64(xp, gc_hi))
    if max_run is not None and max_run < n:
        even_nm1 = _u64(xp, int("01" * (n - 1), 2)) if n > 1 else _u64(xp, 0)
        x = w ^ (w >> _u64(xp, 2))
        ne = (x | (x >> _u64(xp, 1))) & even_nm1
        eq = (~ne) & even_nm1                      # bit 2k set  <=>  base k == base k+1 (from the low end)
        r = eq
        for j in range(1, max_run):
            r = r & (eq >> _u64(xp, 2 * j))
        ok &= (r == _u64(xp, 0))                   # no max_run consecutive equalities = no run of max_run+1
    return ok


def ball_cols_pos(xp, w, n, i, mode):
    """Columns of the ball contributed by position i (0 = first base, stored in the highest 2 bits)."""
    shift = 2 * (n - 1 - i)
    s = _u64(xp, shift)
    s2 = _u64(xp, shift + 2)
    low = w & _u64(xp, (1 << shift) - 1)
    high = (w >> s2) << s2 if shift + 2 < 64 else xp.zeros_like(w)
    cur = (w >> s) & _u64(xp, 3)
    cols = []
    for d in (1, 2, 3):
        a = (cur + _u64(xp, d)) & _u64(xp, 3)
        cols.append(high | (a << s) | low)                       # substitution at i
    if mode == "window":
        del_base = high | (low << _u64(xp, 2))
        for c in range(4):
            cols.append(del_base | _u64(xp, c))                  # deletion at i + one pulled-in base
        tail_trunc = (w & _u64(xp, (1 << (shift + 2)) - 1)) >> _u64(xp, 2)
        ins_base = high | tail_trunc
        for c in range(4):
            cols.append(ins_base | (_u64(xp, c) << s))           # insertion before i + last base cut off
    return cols


def ball_matrix(xp, w, n, mode):
    cols = [w]
    for i in range(n):
        cols.extend(ball_cols_pos(xp, w, n, i, mode))
    return xp.stack(cols, axis=1)


class Occupancy:
    """Bit-packed set of owned windows over all 4^n windows."""

    def __init__(self, xp, n):
        self.xp = xp
        self.occ = xp.zeros(max(1, (1 << (2 * n)) >> 3), dtype=xp.uint8)

    def lookup(self, p):
        xp = self.xp
        b = self.occ[(p >> _u64(xp, 3)).astype(xp.int64)]
        return ((b >> (p & _u64(xp, 7)).astype(xp.uint8)) & xp.uint8(1)).astype(bool)

    def add(self, flat):
        xp = self.xp
        u = xp.unique(flat)
        byte = (u >> _u64(xp, 3)).astype(xp.int64)
        bit = (xp.uint8(1) << (u & _u64(xp, 7)).astype(xp.uint8)).astype(xp.float64)
        ub, inv = xp.unique(byte, return_inverse=True)
        vals = xp.bincount(inv, weights=bit, minlength=int(ub.size)).astype(xp.uint8)  # distinct bits: sum == OR
        self.occ[ub] = self.occ[ub] | vals

    def filter_free(self, w, n, mode):
        """Keep the words none of whose ball windows is owned (staged, so blocked words drop out early)."""
        if w.size == 0:
            return w
        w = w[~self.lookup(w)]
        for i in range(n):
            if w.size == 0:
                break
            cols = ball_cols_pos(self.xp, w, n, i, mode)
            hit = self.lookup(cols[0])
            for c in cols[1:]:
                hit |= self.lookup(c)
            w = w[~hit]
        return w


def resolve_batch(xp, T):
    """T: (m, K) ball matrix of m candidate words. Returns bool keep-mask: a pairwise ball-disjoint subset."""
    m, K = T.shape
    owner = xp.repeat(xp.arange(m, dtype=xp.uint64), K)
    key = xp.sort((T.ravel() << _u64(xp, 20)) | owner)
    win = key >> _u64(xp, 20)
    own = (key & _u64(xp, (1 << 20) - 1)).astype(xp.int64)
    start = xp.ones(key.size, dtype=bool)
    start[1:] = win[1:] != win[:-1]
    first = xp.nonzero(start)[0]
    gid = xp.cumsum(start) - 1
    min_own = own[first][gid]
    rejected = xp.zeros(m, dtype=bool)
    rejected[own[own != min_own]] = True
    return ~rejected


def permute(xp, i, n, salt):
    """Bijection on 2n-bit integers (odd multiply + xorshift), used as a pseudo-random visiting order."""
    mask = _u64(xp, (1 << (2 * n)) - 1)
    a1 = _u64(xp, 0x9E3779B97F4A7C15 | 1)
    a2 = _u64(xp, (0xD1B54A32D192ED03 + 2 * salt) | 1)
    w = (i * a1) & mask
    w = w ^ (w >> _u64(xp, n))
    w = (w * a2) & mask
    w = w ^ (w >> _u64(xp, n))
    return w


def generate(backend, n, mode, max_run, gc_min, gc_max, salt=0, raw_chunk=1 << 21, sub_batch=None,
             max_passes=6, log=print):
    xp, np = _xp(backend)
    if n > 16:
        raise ValueError("n <= 16 supported (window ints must fit 32 bits for the batch sort key)")
    N = 1 << (2 * n)
    gc_lo = int(-(-gc_min * n // 1))          # ceil
    gc_hi = int(gc_max * n // 1)              # floor
    if sub_batch is None:
        sub_batch = int(min(1 << 17, max(16, N >> 12)))
    occ = Occupancy(xp, n)
    accepted = []
    pool = 0
    t0 = time.time()
    history = []
    for p in range(max_passes):
        added = 0
        for start in range(0, N, raw_chunk):
            i = xp.arange(start, min(start + raw_chunk, N), dtype=xp.uint64)
            w = permute(xp, i, n, salt)
            w = w[bio_ok(xp, w, n, max_run, gc_lo, gc_hi)]
            if p == 0:
                pool += int(w.size)
            w = occ.filter_free(w, n, mode)
            for s in range(0, int(w.size), sub_batch):
                c = w[s:s + sub_batch]
                if s > 0:
                    c = occ.filter_free(c, n, mode)
                if c.size == 0:
                    continue
                T = ball_matrix(xp, c, n, mode)
                keep = resolve_batch(xp, T) if c.size > 1 else xp.ones(1, dtype=bool)
                occ.add(T[keep].ravel())
                accepted.append(c[keep])
                added += int(keep.sum())
            if backend == "gpu" and (start // raw_chunk) % 256 == 255:
                log(f"  pass {p} chunk {start // raw_chunk + 1}/{-(-N // raw_chunk)} "
                    f"size {sum(int(a.size) for a in accepted)} {time.time() - t0:.0f}s")
        total = sum(int(a.size) for a in accepted)
        history.append({"pass": p, "added": added, "size": total, "elapsed_sec": round(time.time() - t0, 1)})
        log(f"n={n} mode={mode} pass {p}: +{added} -> {total}  ({time.time() - t0:.1f}s)")
        if added == 0:
            break
    code = xp.concatenate(accepted) if accepted else xp.zeros(0, dtype=xp.uint64)
    if backend == "gpu":
        code = xp.asnumpy(code)
    code = np.sort(code)
    return code, {"pool_size": pool, "size": int(code.size), "maximal": history[-1]["added"] == 0,
                  "passes": history, "gc_count_range": [gc_lo, gc_hi], "sub_batch": sub_batch,
                  "elapsed_sec": round(time.time() - t0, 1)}


def int_to_dna(v, n):
    return "".join("ACGT"[(v >> (2 * (n - 1 - k))) & 3] for k in range(n))


def self_test(backend):
    """Ball generator and bio filter must match the stdlib engine exactly on random words."""
    import random
    xp, np = _xp(backend)
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from whitelist_audit.engine import window_ball_ints_t1
    from whitelist_audit.bio_qc import max_homopolymer_run, gc_fraction
    rng = random.Random(5)
    for n in (4, 7, 8, 12, 16):
        ws = [rng.randrange(1 << (2 * n)) for _ in range(300)] + [0, (1 << (2 * n)) - 1]
        arr = xp.asarray(np.array(ws, dtype=np.uint64))
        T = ball_matrix(xp, arr, n, "window")
        T = xp.asnumpy(T) if backend == "gpu" else T
        for k, wv in enumerate(ws):
            assert set(int(x) for x in T[k]) == window_ball_ints_t1(wv, n), (n, wv)
        gc_lo, gc_hi = int(-(-0.4 * n // 1)), int(0.6 * n // 1)
        ok = bio_ok(xp, arr, n, 2, gc_lo, gc_hi)
        ok = xp.asnumpy(ok) if backend == "gpu" else ok
        for k, wv in enumerate(ws):
            s = int_to_dna(wv, n)
            ref = max_homopolymer_run(s) <= 2 and gc_lo <= round(gc_fraction(s) * n) <= gc_hi
            assert bool(ok[k]) == ref, (n, s)
        perm = permute(xp, xp.arange(1 << (2 * min(n, 8)), dtype=xp.uint64), min(n, 8), 0)
        assert int(xp.unique(perm).size) == 1 << (2 * min(n, 8))
    print(f"self-test OK ({backend}): ball generator == engine.window_ball_ints_t1, bio filter, bijective order")


def verify_with_engine(code, n, mode, workers):
    """Independent re-check with the pure-stdlib engine (different code path)."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from whitelist_audit.engine import find_window_collisions_t1_exact, find_hamming_collisions_t1_exact
    seqs = [int_to_dna(int(v), n) for v in code]
    t0 = time.time()
    if mode == "window":
        pairs = find_window_collisions_t1_exact(seqs, workers=workers)
    else:
        pairs = find_hamming_collisions_t1_exact(seqs)
    return {"engine_colliding_pairs": len(pairs), "engine_elapsed_sec": round(time.time() - t0, 1),
            "distinct": len(set(seqs)) == len(seqs)}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n", type=int, nargs="+", required=True)
    ap.add_argument("--mode", choices=["window", "hamming"], default="window")
    ap.add_argument("--backend", choices=["numpy", "gpu"], default="numpy")
    ap.add_argument("--max-run", type=int, default=2)
    ap.add_argument("--gc-min", type=float, default=0.4)
    ap.add_argument("--gc-max", type=float, default=0.6)
    ap.add_argument("--salt", type=int, default=0)
    ap.add_argument("--verify", action="store_true", help="re-verify the result with the pure-stdlib engine")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        self_test(args.backend)
    results = []
    for n in args.n:
        code, info = generate(args.backend, n, args.mode, args.max_run, args.gc_min, args.gc_max, salt=args.salt)
        rec = {"q": 4, "n": n, "t": 1, "mode": args.mode, "backend": args.backend, "status": "HEURISTIC (greedy lower bound)",
               "filters": {"max_run": args.max_run, "gc_min": args.gc_min, "gc_max": args.gc_max}, "salt": args.salt, **info}
        if args.verify:
            rec["verification"] = verify_with_engine(code, n, args.mode, args.workers)
            print(f"  engine verification: {rec['verification']}")
        if args.out_dir:
            os.makedirs(args.out_dir, exist_ok=True)
            path = os.path.join(args.out_dir, f"whitelist_{args.mode}_n{n}_run{args.max_run}_t1.txt.gz")
            with gzip.open(path, "wt") as f:
                for v in code:
                    f.write(int_to_dna(int(v), n) + "\n")
            rec["whitelist_file"] = os.path.basename(path)
        results.append(rec)
    if args.out_dir:
        tag = "_".join(str(x) for x in args.n)
        with open(os.path.join(args.out_dir, f"summary_{args.mode}_n{tag}.json"), "w") as f:
            json.dump(results, f, indent=1)
    for r in results:
        print(json.dumps({k: r[k] for k in ("n", "mode", "pool_size", "size", "maximal", "elapsed_sec")}))


if __name__ == "__main__":
    main()
