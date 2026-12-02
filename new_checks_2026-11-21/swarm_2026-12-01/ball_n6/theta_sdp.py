"""Lovasz theta / Schrijver theta' upper bound on alpha_ball(q=4, n, t=1) via an S_4-symmetry-reduced SDP.

SEARCH CODE (numpy; optional cupy cross-check). Run with the project venv:
    /home/farzaneh/projects/slcodes/.venv/bin/python theta_sdp.py --case unc --nonneg --out cert_theta_unc.json
The output certificate must be verified with the pure-stdlib checker check_theta_certificate.py.

Model. G = conflict graph on words (edges = intersecting reference read balls). For any symmetric matrix
    M = D*I - S*(J - I) + Z,   Z_xy free on conflict pairs, Z_xy <= 0 on non-conflict pairs, Z_xx = 0,
M >= 0 (PSD) implies alpha(G) <= 1 + D/S (evaluate the quadratic form on the indicator of an independent set).
Z supported on conflict pairs only is the Lovasz theta dual; allowing Z <= 0 elsewhere is Schrijver's theta'.

Symmetry reduction. S_4 acts on words by letter permutations and preserves G (verified on the adjacency matrix),
so Z can be taken S_4-invariant. An invariant matrix is stored as F[o, p, k] = M[rep_o, g_k(rep_p)] and is
block-diagonalised by the group Fourier transform into 5 blocks (one per irrep; sizes 187/155/341/528/496 for
the unconstrained n=6 graph). The SDP is solved by ADMM (Wen-Goldfarb-Yin style, on the dual) with all PSD
projections done on the blocks.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "3")

import argparse  # noqa: E402
import itertools  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import slcode  # reference implementation  # noqa: E402

PERMS = list(itertools.permutations(range(4)))  # PERMS[0] is the identity
PIDX = {p: i for i, p in enumerate(PERMS)}
ALPH = "ACGT"


def compose(g, h):
    """(g o h)(a) = g[h[a]]"""
    return tuple(g[h[a]] for a in range(4))


def build_graph(n, max_h):
    words = [w for w in itertools.product(range(4), repeat=n) if max_h is None or slcode.maxrun(w) <= max_h]
    idx = {w: i for i, w in enumerate(words)}
    by_window = {}
    for i, w in enumerate(words):
        for y in slcode.sl_ball(w, n):
            by_window.setdefault(y, []).append(i)
    N = len(words)
    A = np.zeros((N, N), dtype=bool)
    for lst in by_window.values():
        a = np.array(lst)
        A[np.ix_(a, a)] = True
    np.fill_diagonal(A, False)
    return words, idx, A


def irreps():
    """Real orthogonal irreducible representations of S_4 as arrays (24, d, d); verified numerically."""
    def pmat(p, m):
        P = np.zeros((m, m))
        for a in range(m):
            P[p[a], a] = 1.0
        return P

    def zero_sum_basis(m):
        B = np.zeros((m, m - 1))
        for j in range(m - 1):
            B[: j + 1, j] = 1.0
            B[j + 1, j] = -(j + 1.0)
            B[:, j] /= np.linalg.norm(B[:, j])
        return B

    P4 = [pmat(p, 4) for p in PERMS]
    sgn = np.array([round(np.linalg.det(P)) for P in P4], dtype=float)
    B3 = zero_sum_basis(4)
    std = np.array([B3.T @ P @ B3 for P in P4])
    pairings = [frozenset({frozenset({0, 1}), frozenset({2, 3})}),
                frozenset({frozenset({0, 2}), frozenset({1, 3})}),
                frozenset({frozenset({0, 3}), frozenset({1, 2})})]
    B2 = zero_sum_basis(3)
    two = []
    for p in PERMS:
        img = [pairings.index(frozenset(frozenset(p[a] for a in blk) for blk in pr)) for pr in pairings]
        two.append(B2.T @ pmat(img, 3) @ B2)
    reps = {"triv": np.ones((24, 1, 1)), "sign": sgn.reshape(24, 1, 1), "two": np.array(two),
            "std": std, "std_sign": std * sgn.reshape(24, 1, 1)}
    # verification: homomorphism, orthogonality of matrices, character orthonormality
    names = list(reps)
    for nm in names:
        D = reps[nm]
        for gi, g in enumerate(PERMS):
            assert np.allclose(D[gi] @ D[gi].T, np.eye(D.shape[1]))
            for hi, h in enumerate(PERMS):
                assert np.allclose(D[PIDX[compose(g, h)]], D[gi] @ D[hi])
    chars = {nm: np.trace(reps[nm], axis1=1, axis2=2) for nm in names}
    for a in names:
        for b in names:
            assert abs(chars[a] @ chars[b] / 24.0 - (1.0 if a == b else 0.0)) < 1e-12
    assert sum(reps[nm].shape[1] ** 2 for nm in names) == 24
    return reps


class Sym:
    """S_4 orbit structure of the vertex set and the F-array <-> block transforms."""

    def __init__(self, words, idx, A):
        self.words, self.A = words, A
        N = self.N = len(words)
        self.vp = np.array([[idx[tuple(g[a] for a in w)] for w in words] for g in PERMS])
        for gi in range(24):
            v = self.vp[gi]
            if not np.array_equal(A[np.ix_(v, v)], A):
                raise RuntimeError("letter permutation %r is not a graph automorphism" % (PERMS[gi],))
        oid = -np.ones(N, dtype=int)
        reps = []
        for i in range(N):
            if oid[i] < 0:
                oid[self.vp[:, i]] = len(reps)
                reps.append(i)
        self.oid, self.reps = oid, np.array(reps)
        n_orb = self.n_orb = len(reps)
        self.stab = [np.nonzero(self.vp[:, r] == r)[0] for r in reps]
        self.hsize = np.array([len(s) for s in self.stab], dtype=float)
        self.osize = 24.0 / self.hsize
        assert abs(self.osize.sum() - N) < 1e-9
        self.tgt = self.vp[:, self.reps].T.copy()            # tgt[p, k] = g_k(rep_p)
        self.edge = A[self.reps][:, self.tgt]                # [o, p, k]
        self.diag = (self.reps[:, None, None] == self.tgt[None, :, :])
        self.nonedge = ~(self.edge | self.diag)
        self.wt = (24.0 / (self.hsize[:, None] * self.hsize[None, :]))[:, :, None]
        self.irr = irreps()
        self.names = list(self.irr)
        self.Qs, self.Qi, self.mult = {}, {}, {}
        for nm in self.names:
            D = self.irr[nm]
            d = D.shape[1]
            cols_s, cols_i = [], []
            for o in range(n_orb):
                Pi = D[self.stab[o]].mean(axis=0)
                lam, vec = np.linalg.eigh((Pi + Pi.T) / 2)
                for j in range(d):
                    if lam[j] > 0.5:
                        c = np.zeros(n_orb * d)
                        c[o * d:(o + 1) * d] = vec[:, j]
                        cols_s.append(c / np.sqrt(self.hsize[o]))
                        cols_i.append(c * np.sqrt(self.hsize[o]))
            self.Qs[nm] = np.array(cols_s).T
            self.Qi[nm] = np.array(cols_i).T
            self.mult[nm] = len(cols_s)
        assert sum(self.mult[nm] * self.irr[nm].shape[1] for nm in self.names) == N

    def forward(self, F):
        out = {}
        n_orb = self.n_orb
        for nm in self.names:
            D = self.irr[nm]
            d = D.shape[1]
            Fh = (F.reshape(n_orb * n_orb, 24) @ D.reshape(24, d * d)).reshape(n_orb, n_orb, d, d)
            Fh = Fh.transpose(0, 2, 1, 3).reshape(n_orb * d, n_orb * d)
            B = self.Qs[nm].T @ Fh @ self.Qs[nm]
            out[nm] = (B + B.T) / 2
        return out

    def inverse(self, blocks):
        n_orb = self.n_orb
        F = np.zeros((n_orb * n_orb, 24))
        for nm in self.names:
            D = self.irr[nm]
            d = D.shape[1]
            Fh = self.Qi[nm] @ blocks[nm] @ self.Qi[nm].T
            Fh = Fh.reshape(n_orb, d, n_orb, d).transpose(0, 2, 1, 3).reshape(n_orb * n_orb, d * d)
            F += (d / 24.0) * (Fh @ D.reshape(24, d * d).T)
        return F.reshape(n_orb, n_orb, 24)

    def full(self, F):
        """Expand an F-array into the dense N x N invariant matrix (testing / cross-checks only)."""
        M = np.zeros((self.N, self.N))
        for o in range(self.n_orb):
            for g in range(24):
                # M[g rep_o, g k rep_p] = F[o, p, k]
                rows = self.vp[g, self.reps[o]]
                cols = self.vp[g][self.tgt]          # [p, k]
                M[rows, cols] = F[o]
        return M

    def norm(self, F):
        return float(np.sqrt((self.wt * F * F).sum()))

    def trace(self, F):
        return float((F[np.arange(self.n_orb), np.arange(self.n_orb), 0] * self.osize).sum())

    def total(self, F):
        return float((self.wt * F).sum())


def psd_split(sym, V):
    """Return F-array of the PSD part of V and (min eigenvalue, max eigenvalue) over all blocks."""
    blocks = sym.forward(V)
    lo, hi = np.inf, -np.inf
    for nm in sym.names:
        lam, vec = np.linalg.eigh(blocks[nm])
        lo, hi = min(lo, lam[0]), max(hi, lam[-1])
        pos = lam > 0
        blocks[nm] = (vec[:, pos] * lam[pos]) @ vec[:, pos].T
    return sym.inverse(blocks), lo, hi


def lam_max(sym, F):
    blocks = sym.forward(F)
    return max(float(np.linalg.eigvalsh(blocks[nm])[-1]) for nm in sym.names)


def lam_min(sym, F):
    blocks = sym.forward(F)
    return min(float(np.linalg.eigvalsh(blocks[nm])[0]) for nm in sym.names)


def admm(sym, nonneg, max_iter, time_limit, tol, sig0, log_every=25, warm=None):
    """ADMM on  min <-J, X>  s.t. tr X = 1, X_e = 0 (edges), X >= 0 PSD (, X >= 0 entrywise if nonneg)."""
    N = sym.N
    t0 = time.perf_counter()
    C = -np.ones((sym.n_orb, sym.n_orb, 24))
    diag = sym.diag.astype(float)
    edge = sym.edge.astype(float)
    nonedge = sym.nonedge.astype(float)
    offdiag = 1.0 - diag
    if warm is None:
        X = diag / N
        S = np.zeros_like(C)
        W = np.zeros_like(C)
    else:
        X, S, W = warm
    sig = sig0
    best = (np.inf, None, None)
    hist = []
    it = 0
    streak_lo = streak_hi = 0
    while it < max_iter and time.perf_counter() - t0 < time_limit:
        it += 1
        T = S + W - C + sig * X
        y0 = (sig - sym.trace(T)) / N
        yE = -T * edge
        Ay = y0 * diag + yE
        if nonneg:
            W = np.maximum(0.0, C - Ay - S - sig * X) * nonedge
        V = C - Ay - W - sig * X
        S_new, _, _ = psd_split(sym, V)
        X_new = (S_new - V) / sig
        dinf = sig * sym.norm(X_new - X) / (1.0 + N)
        X, S = X_new, S_new
        pres2 = (sym.trace(X) - 1.0) ** 2 + sym.norm(X * edge) ** 2
        if nonneg:
            pres2 += sym.norm(np.minimum(X, 0.0) * nonedge) ** 2
        pinf = float(np.sqrt(pres2)) / 2.0
        if it % log_every == 0 or it == 1:
            # rigorous-in-exact-arithmetic bound from the current dual iterate (float evaluation here)
            R = offdiag * (1.0 + yE + W)
            bound = 1.0 + lam_max(sym, R)
            if bound < best[0]:
                best = (bound, yE.copy(), W.copy())
            pobj = sym.total(X)
            hist.append({"it": it, "t": round(time.perf_counter() - t0, 1), "dual_y0": -y0, "primal": pobj,
                         "valid_bound": bound, "pinf": pinf, "dinf": dinf, "sig": sig})
            print("  it=%5d t=%6.1fs  -y0=%.6f  <J,X>=%.6f  valid_bound=%.6f  pinf=%.2e dinf=%.2e sig=%.3g" % (
                it, time.perf_counter() - t0, -y0, pobj, bound, pinf, dinf, sig), flush=True)
            if max(pinf, dinf) < tol and abs(bound - pobj) < tol * max(1.0, bound) * 10:
                break
        # penalty balancing
        ratio = pinf / max(dinf, 1e-300)
        if ratio < 0.2:
            streak_lo += 1
            streak_hi = 0
        elif ratio > 5.0:
            streak_hi += 1
            streak_lo = 0
        else:
            streak_lo = streak_hi = 0
        if streak_lo >= 20:
            sig *= 0.6
            streak_lo = 0
        elif streak_hi >= 20:
            sig *= 1.6
            streak_hi = 0
    R = offdiag * (1.0 + yE + W)
    bound = 1.0 + lam_max(sym, R)
    if bound < best[0]:
        best = (bound, yE.copy(), W.copy())
    return {"bound": best[0], "yE": best[1], "W": best[2], "iters": it, "hist": hist,
            "elapsed": time.perf_counter() - t0, "state": (X, S, W), "sig": sig}


def make_certificate(sym, yE, W, scale_bits, margin, w_drop):
    """Round the dual to an integer matrix  M = D*I + sum_{x != y} (-Sc + off_xy) E_xy  and pick D with a margin."""
    Sc = 1 << scale_bits
    diag = sym.diag
    off = np.rint(-Sc * yE) * sym.edge
    Wk = np.where(W > w_drop, W, 0.0)
    off = off - np.rint(Sc * Wk) * sym.nonedge
    off = np.where(diag, 0.0, off)
    R = np.where(diag, 0.0, Sc - off)                 # minus the off-diagonal part of M
    lmax = lam_max(sym, R)
    D = int(np.ceil(lmax + margin * Sc))
    # canonical representative of each pair orbit (under S_4 and transposition)
    o_idx, p_idx, k_idx = np.nonzero(off)
    x = sym.reps[o_idx]
    y = sym.tgt[p_idx, k_idx]
    vals = off[o_idx, p_idx, k_idx].astype(np.int64)
    gx = sym.vp[:, x].astype(np.int64)
    gy = sym.vp[:, y].astype(np.int64)
    key = np.minimum(gx * sym.N + gy, gy * sym.N + gx).min(axis=0)
    uk, first = np.unique(key, return_index=True)
    # consistency: every member of a pair orbit must carry the same value
    order = np.argsort(key, kind="stable")
    ks, vs = key[order], vals[order]
    same = ks[1:] == ks[:-1]
    if np.any(vs[1:][same] != vs[:-1][same]):
        raise RuntimeError("non-invariant offsets (internal error)")
    entries = [[int(k // sym.N), int(k % sym.N), int(v)] for k, v in zip(uk, vals[first])]
    Mf = np.where(diag, float(D), -(Sc - off))
    return {"scale": Sc, "D": D, "entries": entries, "lam_min_blocks": lam_min(sym, Mf),
            "lmax_offdiag": lmax, "frac_bound": 1.0 + D / Sc, "upper_bound": 1 + D // Sc}, Mf


def gpu_full_check(sym, cert):
    """Independent float cross-check of the block reduction: full N x N eigvalsh of the certificate matrix."""
    N, Sc = sym.N, cert["scale"]
    M = np.full((N, N), -float(Sc))
    np.fill_diagonal(M, float(cert["D"]))
    e = np.array(cert["entries"], dtype=np.int64)
    gi, gj = sym.vp[:, e[:, 0]], sym.vp[:, e[:, 1]]
    M[gi, gj] += e[:, 2][None, :] - 0.0
    # each ordered pair may be hit by several group elements; rebuild exactly instead of accumulating
    M[gi, gj] = -float(Sc) + e[:, 2][None, :]
    M[gj, gi] = -float(Sc) + e[:, 2][None, :]
    assert np.array_equal(M, M.T)
    t = time.perf_counter()
    try:
        import cupy as cp
        w = cp.asnumpy(cp.linalg.eigvalsh(cp.asarray(M)))
        dev = "cupy/GPU"
        cp.get_default_memory_pool().free_all_blocks()
    except Exception as ex:  # pragma: no cover
        print("  (GPU check unavailable: %r; using numpy)" % (ex,))
        w = np.linalg.eigvalsh(M)
        dev = "numpy/CPU"
    return {"device": dev, "lam_min_full": float(w[0]), "lam_max_full": float(w[-1]), "seconds": round(time.perf_counter() - t, 2)}


def self_test(sym, rng):
    """Check the block transform against dense linear algebra on a random invariant symmetric matrix."""
    X = rng.standard_normal((sym.N, sym.N))
    X = X + X.T
    Xs = np.zeros_like(X)
    for g in range(24):
        v = sym.vp[g]
        Xs += X[np.ix_(v, v)]
    F = Xs[sym.reps][:, sym.tgt]
    assert np.allclose(sym.full(F), Xs)
    blocks = sym.forward(F)
    ev = np.sort(np.concatenate([np.repeat(np.linalg.eigvalsh(blocks[nm]), sym.irr[nm].shape[1]) for nm in sym.names]))
    ev_full = np.linalg.eigvalsh(Xs)
    err1 = float(np.abs(ev - ev_full).max())
    err2 = float(np.abs(sym.inverse(blocks) - F).max())
    err3 = abs(sym.norm(F) - np.linalg.norm(Xs)) + abs(sym.trace(F) - np.trace(Xs)) + abs(sym.total(F) - Xs.sum())
    return err1, err2, err3


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=["unc", "h2"], required=True)
    ap.add_argument("--n", type=int, default=6)
    ap.add_argument("--nonneg", action="store_true", help="Schrijver theta' (entrywise X >= 0) instead of theta")
    ap.add_argument("--max-iter", type=int, default=3000)
    ap.add_argument("--time", type=float, default=600.0)
    ap.add_argument("--tol", type=float, default=1e-6)
    ap.add_argument("--sig0", type=float, default=1.0)
    ap.add_argument("--scale-bits", type=int, default=24)
    ap.add_argument("--margin", type=float, default=1e-3)
    ap.add_argument("--w-drop", type=float, default=1e-7)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--gpu-check", action="store_true")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    t0 = time.perf_counter()
    max_h = 2 if a.case == "h2" else None
    words, idx, A = build_graph(a.n, max_h)
    sym = Sym(words, idx, A)
    print("n=%d case=%s N=%d edges=%d orbits=%d blocks=%s (setup %.1fs)" % (
        a.n, a.case, sym.N, int(A.sum()) // 2, sym.n_orb, {nm: sym.mult[nm] for nm in sym.names},
        time.perf_counter() - t0), flush=True)
    if a.self_test:
        print("self-test (eig, inverse, norms) errors:", self_test(sym, np.random.default_rng(1)), flush=True)
    res = admm(sym, a.nonneg, a.max_iter, a.time, a.tol, a.sig0)
    print("ADMM done: iters=%d elapsed=%.1fs best valid float bound=%.8f" % (res["iters"], res["elapsed"], res["bound"]), flush=True)
    cert, Mf = make_certificate(sym, res["yE"], res["W"], a.scale_bits, a.margin, a.w_drop)
    print("certificate: entries=%d scale=2^%d D=%d  bound = 1 + D/S = %.8f -> %d   block lam_min(M)=%.3f (units of 1/S)" % (
        len(cert["entries"]), a.scale_bits, cert["D"], cert["frac_bound"], cert["upper_bound"], cert["lam_min_blocks"]), flush=True)
    gpu = None
    if a.gpu_check:
        gpu = gpu_full_check(sym, cert)
        print("full-matrix cross-check:", gpu, flush=True)
    if a.out:
        out = {
            "problem": {"q": 4, "n": a.n, "t": 1, "max_h": max_h, "mode": "windowed ball-disjoint (sl_ball)", "num_words": sym.N},
            "method": {"name": "Schrijver theta' (S_4-reduced ADMM, numpy)" if a.nonneg else "Lovasz theta (S_4-reduced ADMM, numpy)",
                       "nonneg": a.nonneg, "iterations": res["iters"], "tol": a.tol, "sig0": a.sig0,
                       "libraries": "numpy %s" % np.__version__, "gpu_cross_check": gpu},
            "status": "CERTIFIED upper bound (pending check_theta_certificate.py)",
            "certificate_semantics": "M[x][x] = D; M[x][y] = -scale + off(x,y) for x != y, where off is the S_4- and "
                                     "transposition-invariant extension of the listed entries [i, j, off] (i, j = base-4 word "
                                     "indices in lexicographic order of the vertex list; unlisted pairs have off = 0). "
                                     "off > 0 only on conflict pairs. M PSD implies alpha <= 1 + D/scale.",
            "scale": cert["scale"], "D": cert["D"], "frac_upper_bound": cert["frac_bound"], "upper_bound": cert["upper_bound"],
            "float_valid_bound": res["bound"], "lam_min_blocks_float": cert["lam_min_blocks"],
            "elapsed_seconds": round(time.perf_counter() - t0, 2), "history": res["hist"][-40:],
            "entries": cert["entries"],
        }
        with open(a.out, "w") as f:
            json.dump(out, f)
        print("wrote", a.out, flush=True)
    print("DONE n=%d case=%s nonneg=%s frac_ub=%.8f int_ub=%d total_elapsed=%.1fs" % (
        a.n, a.case, a.nonneg, cert["frac_bound"], cert["upper_bound"], time.perf_counter() - t0), flush=True)


if __name__ == "__main__":
    main()
