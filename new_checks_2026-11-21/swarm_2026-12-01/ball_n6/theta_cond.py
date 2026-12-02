"""theta' strengthened by conditional window-clique cuts (SEARCH CODE: numpy + scipy.sparse, optional cupy check).

Run with the project venv, e.g.
    /home/farzaneh/projects/slcodes/.venv/bin/python theta_cond.py --case unc --out cert_thetac_unc.json
and verify the output with the pure-stdlib checker check_theta_certificate.py.

Extra valid inequalities (on top of theta_sdp.py's theta'): for a word i and a window y let
    Cset(i, y) = { j != i : y in B_1(j), balls of i and j disjoint }      (a conflict clique: all balls contain y).
For the indicator c of an independent set,  c_i * (sum_{j in Cset} c_j - 1) <= 0,  i.e.  c^T K_{i,y} c <= 0 with
    K_{i,y} = 1/2 sum_{j in Cset} (E_ij + E_ji) - E_ii.
Primal side: sum_{j in Cset} X_ij <= X_ii ("given i is a codeword, the rest of the code still packs window y").
Dual side: the certificate matrix becomes  M = D I - S (J - I) + Z + sum_c lam_c sum_{g in S_4} K_{g i_c, g y_c}.
The cuts are separated from the current primal iterate and handled inside the ADMM through a small dense
normal-equation system.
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
import scipy.linalg as sla  # noqa: E402
import scipy.sparse as sp  # noqa: E402

import theta_sdp as ts  # noqa: E402
import slcode  # noqa: E402  (path set up by theta_sdp)


class CondCuts:
    def __init__(self, sym, n):
        self.sym, self.n = sym, n
        N, n_orb = sym.N, sym.n_orb
        words = sym.words
        self.windows = list(itertools.product(range(4), repeat=n))
        widx = {w: i for i, w in enumerate(self.windows)}
        self.NW = len(self.windows)
        Inc = np.zeros((N, self.NW), dtype=np.float64)
        for i, w in enumerate(words):
            for y in slcode.sl_ball(w, n):
                Inc[i, widx[y]] = 1.0
        self.Inc = Inc
        self.wact = np.array([[widx[tuple(g[a] for a in w)] for w in self.windows] for g in ts.PERMS])
        # for every vertex j: orbit, first k with g_k rep = j
        self.orb = sym.oid
        kfirst = -np.ones(N, dtype=int)
        for p in range(n_orb):
            for k in range(23, -1, -1):
                kfirst[sym.tgt[p, k]] = k
        self.kfirst = kfirst
        self.klist = [[] for _ in range(N)]
        for p in range(n_orb):
            for k in range(24):
                self.klist[sym.tgt[p, k]].append(k)
        self.isrep = np.zeros(N, dtype=bool)
        self.isrep[sym.reps] = True
        self.nonadj = ~sym.A[sym.reps]                      # [o, j]
        self.nonadj[np.arange(n_orb), sym.reps] = False
        self.cuts = []                                      # ("ineq", o, clique tuple) | ("eq", o, ref)
        self.is_ineq = np.zeros(0)
        self.target_M = None
        self.cutset = set()
        self.P = n_orb * n_orb * 24
        self.Kmat = sp.csr_matrix((0, self.P))
        self.KT = sp.csc_matrix((self.P, 0))
        self.Hfac = None

    def flat(self, o, p, k):
        return (o * self.sym.n_orb + p) * 24 + k

    def separate(self, XF, max_new, rel_tol):
        """Most violated WINDOW cuts for the invariant primal iterate XF. Returns [(o, clique tuple)], stats."""
        sym = self.sym
        Xrows = XF[:, self.orb, self.kfirst] * self.nonadj          # [o, j] = X[rep_o, j] on non-neighbours
        diag = XF[np.arange(sym.n_orb), np.arange(sym.n_orb), 0]
        viol = Xrows @ self.Inc - diag[:, None]                       # [o, y]
        size = self.nonadj.astype(np.float64) @ self.Inc             # |Cset|
        score = viol / np.sqrt(size / 2.0 + 1.0) * np.sqrt(sym.osize)[:, None]
        ok = viol > rel_tol * np.maximum(diag[:, None], 1e-12)
        cand = np.argwhere(ok)
        order = np.argsort(-score[ok])
        out, seen = [], set()
        stats = (float(viol.max()), int(ok.sum()))
        for t in order:
            o, y = int(cand[t, 0]), int(cand[t, 1])
            cset = tuple(int(j) for j in np.nonzero((self.Inc[:, y] > 0) & self.nonadj[o])[0])
            key = self.canon(o, cset)
            if key in self.cutset or key in seen:
                continue
            seen.add(key)
            out.append((float(score[o, y]), o, cset))
            if len(out) >= max_new:
                break
        return out, stats

    def canon(self, o, cset):
        """Canonical form of the cut (rep_o, clique) under the stabiliser of rep_o."""
        best = None
        arr = np.array(cset)
        for g in self.sym.stab[o]:
            img = tuple(sorted(int(v) for v in self.sym.vp[g, arr]))
            if best is None or img < best:
                best = img
        return (o, best)

    def separate_general(self, XF, max_new, rel_tol, tries, rng):
        """Violated conditional cuts (i, C) with C an arbitrary conflict clique among the non-neighbours of i,
        found by randomised weight-ordered greedy on the row X[i, .]; lifted to a maximal such clique."""
        sym = self.sym
        A = sym.A
        Xrows = XF[:, self.orb, self.kfirst] * self.nonadj
        diag = XF[np.arange(sym.n_orb), np.arange(sym.n_orb), 0]
        found = []
        seen = set()
        nviol = 0
        for o in range(sym.n_orb):
            w = Xrows[o]
            d = diag[o]
            if d <= 1e-12:
                continue
            supp = np.nonzero(w > 1e-9 * d)[0]
            if len(supp) == 0 or w[supp].sum() <= d * (1 + rel_tol):
                continue
            Asub = A[np.ix_(supp, supp)]
            ws = w[supp]
            for t in range(tries):
                key_w = ws if t == 0 else ws * (1.0 + (0.3, 1.0, 3.0)[t % 3] * rng.random(len(supp)))
                order = np.argsort(-key_w)
                alive = np.ones(len(supp), dtype=bool)
                members = []
                tot = 0.0
                for q in order:
                    if alive[q]:
                        members.append(q)
                        tot += ws[q]
                        alive &= Asub[q]
                        if not alive.any():
                            break
                if tot > d * (1 + rel_tol):
                    cl = supp[members]
                    # lift: extend with zero-weight non-neighbours of i adjacent to all members
                    ext = self.nonadj[o].copy()
                    for j in cl:
                        ext &= A[j]
                    cl = list(int(j) for j in cl)
                    while ext.any():
                        cand_idx = np.nonzero(ext)[0]
                        j = int(cand_idx[rng.integers(len(cand_idx))])
                        cl.append(j)
                        ext &= A[j]
                    cset = tuple(sorted(cl))
                    key = self.canon(o, cset)
                    if key in self.cutset or key in seen:
                        continue
                    seen.add(key)
                    nviol += 1
                    sc = (tot - d) / np.sqrt(len(cset) / 2.0 + 1.0) * np.sqrt(sym.osize[o])
                    found.append((float(sc), o, cset))
        found.sort(key=lambda z: -z[0])
        return found[:max_new], nviol

    def add_rowsum(self, M):
        """Equalities valid for (averages of) codes of size exactly M:  rowsum_i(X) - M X_ii is the same for
        every word i (it equals 0 for an actual code). One equality per orbit o != ref."""
        sym = self.sym
        n_orb = sym.n_orb
        assert not self.cuts
        self.target_M = M
        ref = 0
        diag = sym.diag

        notedge = (~sym.edge).astype(float)   # row sums are taken over non-conflict pairs only (X vanishes on edges)

        def rowform(o):
            v = np.zeros((n_orb, n_orb, 24))
            v[o] = (1.0 / sym.hsize)[:, None]
            v *= notedge
            v[o, o, 0] -= M
            return v.ravel()

        def farray(o):
            v = np.zeros((n_orb, n_orb, 24))
            v[o, :, :] += 0.5 / sym.osize[o]
            v[:, o, :] += 0.5 / sym.osize[o]
            v *= notedge
            v[o, o, :] -= M * diag[o, o, :] / sym.osize[o]
            return v.ravel()

        r_ref, f_ref = rowform(ref), farray(ref)
        rows, cols = [], []
        for o in range(n_orb):
            if o == ref:
                continue
            rows.append(sp.csr_matrix(rowform(o) - r_ref))
            cols.append(sp.csc_matrix((farray(o) - f_ref).reshape(-1, 1)))
            self.cuts.append(("eq", o, ref))
        self.Kmat = sp.vstack(rows).tocsr()
        self.KT = sp.hstack(cols).tocsc()
        self.is_ineq = np.zeros(len(self.cuts))
        self.factor()

    def add(self, new):
        sym = self.sym
        n_orb = sym.n_orb
        r_rows, r_cols, r_data = [], [], []
        t_rows, t_cols, t_data = [], [], []
        m0 = len(self.cuts)
        for c, (o, cset_t) in enumerate(new, start=m0):
            i = int(sym.reps[o])
            cset = np.array(cset_t, dtype=int)
            assert len(cset) > 0 and i not in cset_t
            # row form: <Kbar, X> = 24 (sum_j X[i, j] - X[i, i])
            r_rows += [c - m0] * (len(cset) + 1)
            r_cols += [self.flat(o, int(self.orb[j]), int(self.kfirst[j])) for j in cset] + [self.flat(o, o, 0)]
            r_data += [24.0] * len(cset) + [-24.0]
            # F-array of Kbar = sum_g g.K
            ent = {}
            for g in range(24):
                a = int(sym.vp[g, i])
                gj = sym.vp[g, cset]
                if a == i:
                    ent[(i, i)] = ent.get((i, i), 0.0) - 1.0
                    for b in gj:
                        ent[(i, int(b))] = ent.get((i, int(b)), 0.0) + 0.5
                for b in gj[self.isrep[gj]]:
                    ent[(int(b), a)] = ent.get((int(b), a), 0.0) + 0.5
            for (x, z), v in ent.items():
                ox, oz = int(self.orb[x]), int(self.orb[z])
                for k in self.klist[z]:
                    t_rows.append(self.flat(ox, oz, k))
                    t_cols.append(c - m0)
                    t_data.append(v)
            self.cuts.append(("ineq", o, cset_t))
            self.cutset.add(self.canon(o, cset_t))
        mn = len(new)
        Knew = sp.csr_matrix((r_data, (r_rows, r_cols)), shape=(mn, self.P))
        KTnew = sp.csc_matrix((t_data, (t_rows, t_cols)), shape=(self.P, mn))
        self.Kmat = sp.vstack([self.Kmat, Knew]).tocsr()
        self.KT = sp.hstack([self.KT, KTnew]).tocsc()
        self.is_ineq = np.concatenate([self.is_ineq, np.ones(mn)])
        self.factor()

    def factor(self):
        m = len(self.cuts)
        Gk = (self.Kmat @ self.KT).toarray()
        asym = float(np.abs(Gk - Gk.T).max()) if m else 0.0
        if asym > 1e-8:
            raise RuntimeError("Gram matrix not symmetric: %g" % asym)
        H = np.zeros((m + 1, m + 1))
        H[0, 0] = self.sym.N
        H[0, 1:] = H[1:, 0] = -24.0 * self.is_ineq      # tr(Kbar_c) = -24 for cuts, 0 for row-sum equalities
        H[1:, 1:] = (Gk + Gk.T) / 2 + np.diag(self.is_ineq)
        self.Hfac = sla.cho_factor(H)

    def self_test(self, rng):
        """<Kbar_c, X>_F computed from the F-array equals the row form, for a random invariant symmetric X."""
        sym = self.sym
        R = rng.standard_normal((sym.n_orb, sym.n_orb, 24))
        Xf = sym.inverse(sym.forward(R))
        a = self.Kmat @ Xf.ravel()
        b = self.KT.T @ (sym.wt * Xf).ravel()
        tr = np.array([sym.trace(self.KT[:, c].toarray().reshape(sym.n_orb, sym.n_orb, 24)) for c in range(min(5, len(self.cuts)))])
        return float(np.abs(a - b).max()), tr


def admm_cond(sym, cc, state, iters, time_limit, tol, log_every=25, label=""):
    N = sym.N
    t0 = time.perf_counter()
    shape = (sym.n_orb, sym.n_orb, 24)
    C = -np.ones(shape)
    ones = np.ones(shape)
    diag = sym.diag.astype(float)
    edge = sym.edge.astype(float)
    nonedge = sym.nonedge.astype(float)
    X, S, W, s, t, sig = state["X"], state["S"], state["W"], state["s"], state["t"], state["sig"]
    m = len(cc.cuts)
    if len(s) < m:
        extra = m - len(s)
        ax = cc.Kmat[len(s):] @ X.ravel()
        s = np.concatenate([s, np.maximum(0.0, -ax) * cc.is_ineq[len(s):]])
        t = np.concatenate([t, np.zeros(extra)])
    best = (np.inf, None, None, None)
    hist = []
    streak_lo = streak_hi = 0
    it = 0
    yK = np.zeros(m)
    yE = np.zeros(shape)
    while it < iters and time.perf_counter() - t0 < time_limit:
        it += 1
        T = S + W - C + sig * X
        rhs = np.empty(m + 1)
        rhs[0] = sym.trace(T) - sig
        if m:
            rhs[1:] = cc.Kmat @ T.ravel() + t + sig * s
        sol = -sla.cho_solve(cc.Hfac, rhs) if m else np.array([-rhs[0] / N])
        y0, yK = sol[0], sol[1:]
        yE = -T * edge
        Ay = y0 * diag + yE
        if m:
            Ay = Ay + (cc.KT @ yK).reshape(shape)
        W = np.maximum(0.0, C - Ay - S - sig * X) * nonedge
        V = C - Ay - W - sig * X
        S_new, _, _ = ts.psd_split(sym, V)
        X_new = (S_new - V) / sig
        v = -yK - sig * s
        t = np.maximum(v, 0.0) * cc.is_ineq
        s_new = np.maximum(-v, 0.0) / sig * cc.is_ineq
        dinf = sig * float(np.sqrt(sym.norm(X_new - X) ** 2 + ((s_new - s) ** 2).sum())) / (1.0 + N)
        X, S, s = X_new, S_new, s_new
        pres2 = (sym.trace(X) - 1.0) ** 2 + sym.norm(X * edge) ** 2 + sym.norm(np.minimum(X, 0.0) * nonedge) ** 2
        if m:
            pres2 += float(((cc.Kmat @ X.ravel() + s) ** 2).sum())
        pinf = float(np.sqrt(pres2)) / 2.0
        if it % log_every == 0 or it == 1:
            lam = np.where(cc.is_ineq > 0, np.maximum(-yK, 0.0), -yK)   # equalities: free multipliers
            Q = ones + yE + W
            if m:
                Q = Q - (cc.KT @ lam).reshape(shape)
            bound = ts.lam_max(sym, Q)
            if bound < best[0]:
                best = (bound, yE.copy(), W.copy(), lam.copy())
            pobj = sym.total(X)
            hist.append({"it": it, "t": round(time.perf_counter() - t0, 1), "dual_y0": -y0, "primal": pobj,
                         "valid_bound": bound, "pinf": pinf, "dinf": dinf, "sig": sig, "cuts": m})
            print("  %s it=%5d t=%6.1fs  -y0=%.6f  <J,X>=%.6f  valid_bound=%.6f  pinf=%.2e dinf=%.2e sig=%.3g cuts=%d active=%d" % (
                label, it, time.perf_counter() - t0, -y0, pobj, bound, pinf, dinf, sig, m, int(((lam > 1e-9) & (cc.is_ineq > 0)).sum())), flush=True)
            if max(pinf, dinf) < tol:
                break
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
    state = {"X": X, "S": S, "W": W, "s": s, "t": t, "sig": sig}
    return state, {"bound": best[0], "yE": best[1], "W": best[2], "lam": best[3], "hist": hist, "iters": it}


def make_certificate(sym, cc, yE, W, lam, scale_bits, margin, w_drop, lam_drop):
    """Integer certificate matrix
         M = D I - Sc (J - I) + Z + sum_cuts lam_c Kbar_c + sum_orbits v_o R_o,
       R_o = 1_o 1^T + 1 1_o^T - 2 M_target diag(1_o)  (c^T R_o c = 0 for every 0/1 vector c with M_target ones)."""
    Sc = 1 << scale_bits
    shape = (sym.n_orb, sym.n_orb, 24)
    n_orb = sym.n_orb
    diag = sym.diag
    off = np.rint(-Sc * yE) * sym.edge
    Wk = np.where(W > w_drop, W, 0.0)
    off = off - np.rint(Sc * Wk) * sym.nonedge
    off = np.where(diag, 0.0, off)
    m = len(cc.cuts)
    ineq = cc.is_ineq > 0
    lam_int = np.zeros(m)
    lam_int[ineq] = 2 * np.rint(Sc * np.where(lam[ineq] > lam_drop, lam[ineq], 0.0) / 2.0)
    R = np.where(diag, 0.0, -Sc + off)
    if ineq.any():
        R = R + (cc.KT @ lam_int).reshape(shape)
    v = np.zeros(n_orb)
    if cc.target_M is not None:
        ref = cc.cuts[0][2]
        tot = 0.0
        for c, cut in enumerate(cc.cuts):
            if cut[0] == "eq":
                v[cut[1]] = np.rint(Sc * lam[c] / (2.0 * sym.osize[cut[1]]))
                tot += lam[c]
        v[ref] = -np.rint(Sc * tot / (2.0 * sym.osize[ref]))
        # the solver's equalities omit conflict pairs; the certificate uses the full R_o, so the difference
        # (supported on conflict pairs, where offsets are free) is moved into the edge offsets
        off = off - (v[:, None, None] + v[None, :, None]) * sym.edge
        R = np.where(diag, 0.0, -Sc + off)
        if ineq.any():
            R = R + (cc.KT @ lam_int).reshape(shape)
        R = R + v[:, None, None] + v[None, :, None]
        R = R - np.where(diag, 2.0 * cc.target_M * v[:, None, None], 0.0)
    lmax = ts.lam_max(sym, -R)
    D = int(np.ceil(lmax + margin * Sc))
    o_idx, p_idx, k_idx = np.nonzero(off)
    x = sym.reps[o_idx]
    y = sym.tgt[p_idx, k_idx]
    vals = off[o_idx, p_idx, k_idx].astype(np.int64)
    gx = sym.vp[:, x].astype(np.int64)
    gy = sym.vp[:, y].astype(np.int64)
    key = np.minimum(gx * sym.N + gy, gy * sym.N + gx).min(axis=0)
    uk, first = np.unique(key, return_index=True)
    entries = [[int(k // sym.N), int(k % sym.N), int(val)] for k, val in zip(uk, vals[first])]
    cond = [[int(sym.reps[cut[1]]), [int(j) for j in cut[2]], int(l)]
            for cut, l in zip(cc.cuts, lam_int) if cut[0] == "ineq" and l > 0]
    rowt = [[int(sym.reps[o]), int(v[o])] for o in range(n_orb) if v[o] != 0]
    Mf = R + np.where(diag, float(D), 0.0)
    cert = {"scale": Sc, "D": D, "entries": entries, "cond_terms": cond, "row_terms": rowt, "target_M": cc.target_M,
            "lam_min_blocks": ts.lam_min(sym, Mf)}
    if cc.target_M is None:
        cert["frac_bound"] = 1.0 + D / Sc
        cert["upper_bound"] = 1 + D // Sc
        cert["success"] = True
    else:
        cert["frac_bound"] = 1.0 + D / Sc          # must be < target_M for the certificate to prove anything
        cert["success"] = bool(D < Sc * (cc.target_M - 1))
        cert["upper_bound"] = cc.target_M - 1 if cert["success"] else None
    return cert, Mf


def gpu_full_check(sym, Mf):
    """Float cross-check of the block reduction: full N x N spectrum of the certificate matrix (cupy if available)."""
    M = sym.full(Mf)
    assert np.allclose(M, M.T)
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
    return {"device": dev, "lam_min_full": float(w[0]), "seconds": round(time.perf_counter() - t, 2)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=["unc", "h2"], required=True)
    ap.add_argument("--n", type=int, default=6)
    ap.add_argument("--base-iters", type=int, default=800)
    ap.add_argument("--rounds", type=int, default=6)
    ap.add_argument("--round-iters", type=int, default=400)
    ap.add_argument("--final-iters", type=int, default=1500)
    ap.add_argument("--cuts-per-round", type=int, default=1000)
    ap.add_argument("--rel-tol", type=float, default=0.02)
    ap.add_argument("--general-tries", type=int, default=6, help="greedy tries per orbit rep for general-clique cuts (0 = windows only)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--time", type=float, default=3000.0)
    ap.add_argument("--tol", type=float, default=1e-6)
    ap.add_argument("--sig0", type=float, default=None)
    ap.add_argument("--scale-bits", type=int, default=24)
    ap.add_argument("--margin", type=float, default=1e-3)
    ap.add_argument("--target-M", type=int, default=None,
                    help="try to prove that no code of size exactly M exists (adds row-sum equalities); bound becomes M-1")
    ap.add_argument("--gpu-check", action="store_true")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    t0 = time.perf_counter()
    max_h = 2 if a.case == "h2" else None
    words, idx, A = ts.build_graph(a.n, max_h)
    sym = ts.Sym(words, idx, A)
    cc = CondCuts(sym, a.n)
    shape = (sym.n_orb, sym.n_orb, 24)
    print("n=%d case=%s N=%d orbits=%d windows=%d (setup %.1fs)" % (a.n, a.case, sym.N, sym.n_orb, cc.NW, time.perf_counter() - t0), flush=True)
    state = {"X": sym.diag / sym.N, "S": np.zeros(shape), "W": np.zeros(shape), "s": np.zeros(0), "t": np.zeros(0),
             "sig": a.sig0 if a.sig0 else 2.5 * sym.N}
    history = []
    best = None
    rng = np.random.default_rng(a.seed)
    if a.target_M is not None:
        cc.add_rowsum(a.target_M)
        state["s"] = np.zeros(len(cc.cuts))
        state["t"] = np.zeros(len(cc.cuts))
        print("row-sum equalities for target M=%d: %d constraints; self-test (row form vs F-array): %.3e" % (
            a.target_M, len(cc.cuts), cc.self_test(np.random.default_rng(0))[0]), flush=True)

    def remaining():
        return a.time - (time.perf_counter() - t0)

    state, res = admm_cond(sym, cc, state, a.base_iters, remaining(), a.tol, log_every=100, label="[base]")
    best = res
    history.append({"stage": "theta_prime", "cuts": 0, "bound": res["bound"], "iters": res["iters"]})
    for r in range(1, a.rounds + 1):
        if remaining() < 30:
            break
        cand_w, stats = cc.separate(state["X"], a.cuts_per_round, a.rel_tol)
        cand_g, ngen = ([], 0)
        if a.general_tries > 0:
            cand_g, ngen = cc.separate_general(state["X"], a.cuts_per_round, a.rel_tol, a.general_tries, rng)
        allc = sorted(cand_w + cand_g, key=lambda z: -z[0])
        new, seen_keys = [], set()
        for sc, o, cset in allc:
            key = cc.canon(o, cset)
            if key in seen_keys:
                continue
            seen_keys.add(key)
            new.append((o, cset))
            if len(new) >= a.cuts_per_round:
                break
        print("round %d: window cuts: max violation %.3e, violated pairs %d; general-clique cuts found %d; adding %d (t=%.1fs)" % (
            r, stats[0], stats[1], ngen, len(new), time.perf_counter() - t0), flush=True)
        if not new:
            break
        tb = time.perf_counter()
        cc.add(new)
        if r == 1:
            print("  cut self-test (row form vs F-array, traces):", cc.self_test(np.random.default_rng(0)), flush=True)
        print("  built %d cuts total, factorised (%.1fs)" % (len(cc.cuts), time.perf_counter() - tb), flush=True)
        iters = a.final_iters if r == a.rounds else a.round_iters
        state, res = admm_cond(sym, cc, state, iters, remaining(), a.tol, log_every=100, label="[r%d]" % r)
        history.append({"stage": "round_%d" % r, "cuts": len(cc.cuts), "bound": res["bound"], "iters": res["iters"]})
        if res["bound"] < best["bound"]:
            best = res
            best["ncuts"] = len(cc.cuts)
    lam = best["lam"] if best["lam"] is not None else np.zeros(0)
    lam_full = np.zeros(len(cc.cuts))
    lam_full[:len(lam)] = lam
    cert, Mf = make_certificate(sym, cc, best["yE"], best["W"], lam_full, a.scale_bits, a.margin, 1e-7, 1e-9)
    print("certificate: entries=%d cond_terms=%d row_terms=%d target_M=%s D=%d  1 + D/S = %.8f  success=%s -> upper_bound=%s  block lam_min(M)=%.3f" % (
        len(cert["entries"]), len(cert["cond_terms"]), len(cert["row_terms"]), cert["target_M"], cert["D"], cert["frac_bound"],
        cert["success"], cert["upper_bound"], cert["lam_min_blocks"]), flush=True)
    gpu = None
    if a.gpu_check:
        gpu = gpu_full_check(sym, Mf)
        print("full-matrix cross-check:", gpu, flush=True)
    if a.out and cert["success"]:
        out = {
            "problem": {"q": 4, "n": a.n, "t": 1, "max_h": max_h, "mode": "windowed ball-disjoint (sl_ball)", "num_words": sym.N},
            "method": {"name": "Schrijver theta' + conditional window-clique cuts (S_4-reduced ADMM, numpy/scipy)",
                       "rounds": history, "libraries": "numpy %s, scipy.sparse/linalg" % np.__version__, "gpu_cross_check": gpu},
            "status": "CERTIFIED upper bound (pending check_theta_certificate.py)",
            "certificate_semantics": "M = D*I - scale*(J - I) + Z + sum_c lam_c * sum_{g in S_4} K_{g i_c, g C_c} + sum_o v_o R_o; "
                                     "'row_terms' [rep word index of orbit o, v_o] with R_o = 1_o 1^T + 1 1_o^T - 2*target_M*diag(1_o) "
                                     "(zero quadratic form on 0/1 vectors with exactly target_M ones); with row_terms the claim is: "
                                     "M PSD and D < scale*(target_M - 1) imply there is no code of size target_M, so alpha <= target_M - 1; "
                                     "Z from 'entries' [i, j, off] (S_4- and transposition-invariant extension, off > 0 only on "
                                     "conflict pairs); 'cond_terms' [i, [j1..jr], lam] with {j1..jr} a conflict clique not "
                                     "containing i and K_{i,C} = 1/2 sum_{j in C} (E_ij + E_ji) - E_ii (g acts on i and C by the "
                                     "letter permutation). M PSD implies alpha <= 1 + D/scale.",
            "scale": cert["scale"], "D": cert["D"], "frac_upper_bound": cert["frac_bound"], "upper_bound": cert["upper_bound"],
            "float_valid_bound": best["bound"], "lam_min_blocks_float": cert["lam_min_blocks"],
            "elapsed_seconds": round(time.perf_counter() - t0, 2),
            "target_M": cert["target_M"], "entries": cert["entries"], "cond_terms": cert["cond_terms"], "row_terms": cert["row_terms"],
        }
        with open(a.out, "w") as f:
            json.dump(out, f)
        print("wrote", a.out, flush=True)
    print("DONE n=%d case=%s target_M=%s value=%.8f success=%s int_ub=%s constraints=%d total_elapsed=%.1fs" % (
        a.n, a.case, a.target_M, cert["frac_bound"], cert["success"], cert["upper_bound"], len(cc.cuts), time.perf_counter() - t0), flush=True)


if __name__ == "__main__":
    main()
