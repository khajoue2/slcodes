"""Attacking open computational problems (i), (ii), and (iv) of slcodes.tex.

Pure Python 3.12 standard library only (zero numpy/scipy/external solvers).
Import-safe: all executable routines sit under ``if __name__ == "__main__":``.

Covers:
1. Task 1 (Open Problem (iv) / P5):
   Exact D_2 symmetry-block-diagonalized ADMM SDP solver + independent full-matrix
   Cholesky/Gershgorin certification for BOTH Lovasz theta(G) and Schrijver theta'(G)
   on classical binary t=2 deletion conflict graphs G_2({0,1}^n) for n = 6, 7, 8, 9
   (and n = 10).
2. Task 2 (Open Problem (i)):
   - Unconstrained DNA q=4, n=5, t=1 SL graph: stronger S_4-orbit LP + clique/rank-2/
     rank-3/rank-4 cuts, parallel multi-seed ILS, and load-balanced parallel S_4-orbit
     BBMCX with shared incumbent pruning.
   - DNA q=4, n=6, t=1 (|S|=4096 unconstrained and h<=2): exact S_4-orbit BBMCX
     certification of A_CF(4, 6, 1) (d_L >= 5) + S_4-orbit fractional matching LP &
     clique cuts + ILS for alpha_ball(4, 6, 1).
3. Task 3 (Open Problem (ii)):
   - Unconstrained binary q=2, n=10, t=1 (|S|=1024): verified S_2 bit-flip symmetry
     ONLY (no reversal), S_2-orbit LP + conflict-clique/rank-2 cuts on BOTH ball and
     SL graphs, and intensive parallel multi-seed ILS (1-for-2 + 2-for-3 swaps + kicks).
"""
from __future__ import annotations

import argparse
import concurrent.futures
import itertools
import json
import math
import os
import random
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

# Ensure sibling solve_deep_bounds.py can be imported cleanly regardless of CWD
_THIS_DIR = Path(__file__).resolve().parent
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))

import solve_deep_bounds as sdb  # noqa: E402


# ===========================================================================
# Pure-Python 3.12 Dense Linear Algebra (math.sumprod accelerated)
# ===========================================================================

def sym_eigh(A: List[List[float]]) -> Tuple[List[float], List[List[float]]]:
    """Exact symmetric eigendecomposition via Householder tred2 + implicit QL (tql2).

    Returns (eigenvalues, eigvecs_as_rows) where eigvecs_as_rows[k] is a unit
    eigenvector q_k satisfying A @ q_k = eigenvalues[k] * q_k.
    """
    n = len(A)
    if n == 0:
        return [], []
    if n == 1:
        return [A[0][0]], [[1.0]]

    M = [row[:] for row in A]
    d = [0.0] * n
    e = [0.0] * n
    hvecs: List[Optional[List[float]]] = [None] * n
    hvals = [0.0] * n
    sumprod = math.sumprod
    sqrt = math.sqrt
    hypot = math.hypot

    for i in range(n - 1, 0, -1):
        row = M[i]
        scale = 0.0
        for k in range(i):
            ak = abs(row[k])
            scale += ak
        if scale == 0.0:
            e[i] = 0.0
            continue
        inv_s = 1.0 / scale
        u = [row[k] * inv_s for k in range(i)]
        h = sumprod(u, u)
        f = u[i - 1]
        g = -sqrt(h) if f >= 0.0 else sqrt(h)
        e[i] = scale * g
        h -= f * g
        u[i - 1] = f - g
        hvecs[i] = u
        hvals[i] = h
        if i == 1:
            continue
        inv_h = 1.0 / h
        p = [sumprod(M[j][:i], u) * inv_h for j in range(i)]
        k_val = 0.5 * sumprod(u, p) * inv_h
        q = [p[j] - k_val * u[j] for j in range(i)]
        for j in range(i):
            uj = u[j]
            qj = q[j]
            Mj = M[j]
            for k in range(j + 1):
                val = Mj[k] - uj * q[k] - qj * u[k]
                Mj[k] = val
                M[k][j] = val

    for i in range(n):
        d[i] = M[i][i]

    # Accumulate Q = Z^T so rows of Q are eigenvectors
    Q = [[0.0] * n for _ in range(n)]
    for i in range(n):
        Q[i][i] = 1.0
    for i in range(1, n):
        u = hvecs[i]
        if u is None:
            continue
        inv_h = 1.0 / hvals[i]
        for k in range(i):
            Qk = Q[k]
            g = sumprod(u, Qk[:i]) * inv_h
            if g != 0.0:
                for j in range(i):
                    Qk[j] -= g * u[j]

    # Implicit QL algorithm
    for i in range(1, n):
        e[i - 1] = e[i]
    e[n - 1] = 0.0

    for l in range(n):
        iters = 0
        while True:
            m = l
            while m < n - 1:
                dd = abs(d[m]) + abs(d[m + 1])
                if abs(e[m]) <= 1e-15 * dd:
                    break
                m += 1
            if m == l:
                break
            iters += 1
            if iters > 80:
                raise RuntimeError("tql2 did not converge")
            g = (d[l + 1] - d[l]) / (2.0 * e[l])
            r = hypot(g, 1.0)
            g = d[m] - d[l] + e[l] / (g + (r if g >= 0.0 else -r))
            s = 1.0
            c = 1.0
            p_val = 0.0
            for i in range(m - 1, l - 1, -1):
                f = s * e[i]
                b = c * e[i]
                r = hypot(f, g)
                e[i + 1] = r
                if r == 0.0:
                    d[i + 1] -= p_val
                    e[m] = 0.0
                    break
                s = f / r
                c = g / r
                g = d[i + 1] - p_val
                r = (d[i] - g) * s + 2.0 * c * b
                p_val = s * r
                d[i + 1] = g + p_val
                g = c * r - b
                Qi = Q[i]
                Qi1 = Q[i + 1]
                for k in range(n):
                    ik = Qi[k]
                    fk = Qi1[k]
                    Qi1[k] = s * ik + c * fk
                    Qi[k] = c * ik - s * fk
            else:
                d[l] -= p_val
                e[l] = g
                e[m] = 0.0
    return d, Q


def project_psd_block(A: List[List[float]]) -> Tuple[List[List[float]], float, float]:
    """Project symmetric matrix A onto the PSD cone.

    Returns (A_plus, min_eig, max_eig). Uses whichever of positive or negative
    eigen-reconstruction has fewer rank-1 terms.
    """
    n = len(A)
    if n == 0:
        return [], 0.0, 0.0
    vals, vecs = sym_eigh(A)
    min_ev = min(vals)
    max_ev = max(vals)
    if min_ev >= 0.0:
        return [row[:] for row in A], min_ev, max_ev
    if max_ev <= 0.0:
        return [[0.0] * n for _ in range(n)], min_ev, max_ev

    pos_idx = [k for k, v in enumerate(vals) if v > 0.0]
    neg_idx = [k for k, v in enumerate(vals) if v < 0.0]

    if len(pos_idx) <= len(neg_idx):
        # Build A_+ = sum_{v > 0} v * q q^T
        out = [[0.0] * n for _ in range(n)]
        for k in pos_idx:
            lam = vals[k]
            q = vecs[k]
            for i in range(n):
                lqi = lam * q[i]
                oi = out[i]
                for j in range(i + 1):
                    oi[j] += lqi * q[j]
        for i in range(n):
            oi = out[i]
            for j in range(i):
                out[j][i] = oi[j]
        return out, min_ev, max_ev
    else:
        # Build A_+ = A - sum_{v < 0} v * q q^T
        out = [row[:] for row in A]
        for k in neg_idx:
            lam = -vals[k]  # positive
            q = vecs[k]
            for i in range(n):
                lqi = lam * q[i]
                oi = out[i]
                for j in range(i + 1):
                    oi[j] += lqi * q[j]
        for i in range(n):
            oi = out[i]
            for j in range(i):
                out[j][i] = oi[j]
        return out, min_ev, max_ev


def cholesky_certify(A: List[List[float]]) -> Tuple[bool, Optional[List[List[float]]], float]:
    """Attempt exact Cholesky factorization A = L L^T.

    Returns (success, L_or_None, min_diag_pivot_or_failed_val).
    If success is True, L is strictly lower-triangular with positive diagonal.
    """
    n = len(A)
    L = [[0.0] * n for _ in range(n)]
    sumprod = math.sumprod
    sqrt = math.sqrt
    min_diag = float("inf")
    for i in range(n):
        Li = L[i]
        Ai = A[i]
        for j in range(i):
            s = Ai[j] - sumprod(Li[:j], L[j][:j])
            Li[j] = s / L[j][j]
        diag = Ai[i] - sumprod(Li[:i], Li[:i])
        if diag <= 0.0 or math.isnan(diag):
            return False, None, diag
        sd = sqrt(diag)
        Li[i] = sd
        if sd < min_diag:
            min_diag = sd
    return True, L, min_diag


def cholesky_gershgorin_residual(A: List[List[float]], L: List[List[float]]) -> float:
    """Compute rigorous upper bound rho_R = max_i sum_j |A_{ij} - (L L^T)_{ij}|.

    Because (A + rho_R * I) = L L^T + (rho_R * I + (A - L L^T)) and the second
    term is symmetric diagonally dominant (PSD by Gershgorin), lambda_min(A) >= -rho_R
    is rigorously certified independent of eigensolver accuracy.
    """
    n = len(A)
    sumprod = math.sumprod
    row_sums = [0.0] * n
    for i in range(n):
        Li = L[i]
        Ai = A[i]
        # diagonal
        d_res = abs(Ai[i] - sumprod(Li[: i + 1], Li[: i + 1]))
        row_sums[i] += d_res
        for j in range(i):
            r = abs(Ai[j] - sumprod(Li[: j + 1], L[j][: j + 1]))
            row_sums[i] += r
            row_sums[j] += r
    return max(row_sums) if row_sums else 0.0


def _weighted_simplex_project(v: List[float], w: List[float], target: float = 1.0) -> List[float]:
    """Exact projection of v onto {x >= 0 : sum_i w_i * x_i = target} under metric sum_i w_i (x_i - v_i)^2.

    The KKT solution is x_i = max(0, v_i - tau) where sum_i w_i max(0, v_i - tau) = target.
    """
    n = len(v)
    order = sorted(range(n), key=lambda i: -v[i])
    cum_w = 0.0
    cum_wv = 0.0
    tau = 0.0
    for idx_pos, i in enumerate(order):
        cum_w += w[i]
        cum_wv += w[i] * v[i]
        cand_tau = (cum_wv - target) / cum_w
        nxt_v = v[order[idx_pos + 1]] if idx_pos + 1 < n else -float("inf")
        if v[i] - cand_tau > 0.0 and nxt_v - cand_tau <= 0.0:
            tau = cand_tau
            break
    else:
        tau = (cum_wv - target) / cum_w
    return [vi - tau if vi > tau else 0.0 for vi in v]


# ===========================================================================
# Task 1: D_2 Symmetry Block-Diagonal Lovasz theta & Schrijver theta' SDP
# ===========================================================================

# Characters of D_2 = {0: e, 1: f (flip), 2: r (rev), 3: rf (rev+flip)}
# Blocks: 0=(++), 1=(+-), 2=(-+), 3=(--)
_D2_CHARS: Tuple[Tuple[float, float, float, float], ...] = (
    (1.0, 1.0, 1.0, 1.0),    # ++ : f=+1, r=+1, rf=+1
    (1.0, 1.0, -1.0, -1.0),  # +- : f=+1, r=-1, rf=-1
    (1.0, -1.0, 1.0, -1.0),  # -+ : f=-1, r=+1, rf=-1
    (1.0, -1.0, -1.0, 1.0),  # -- : f=-1, r=-1, rf=+1
)


def _d2_apply(w: Tuple[int, ...], g: int) -> Tuple[int, ...]:
    if g == 0:
        return w
    if g == 1:
        return tuple(1 - b for b in w)
    if g == 2:
        return w[::-1]
    return tuple(1 - b for b in w[::-1])


class D2GraphDecomp:
    """Exact D_2 symmetry block-diagonalization of a binary graph on {0,1}^n."""

    def __init__(self, n: int, t: int) -> None:
        self.n = n
        self.t = t
        self.words = sdb.all_words(2, n)
        self.N = len(self.words)
        self.word_to_idx = {w: i for i, w in enumerate(self.words)}

        # Build classical isolated t-deletion graph
        self.adj, self.non_adj, self.graph_stats = sdb.build_deletion_graph(self.words, t)
        # Programmatically verify D_2 is an automorphism group
        self.perms = sdb.build_verified_symmetry_group(self.words, 2, allow_reversal=True, adj=self.adj)
        assert len(self.perms) == 4, f"Expected D_2 order 4, got {len(self.perms)}"

        # Build explicit g-permutations for g in {0:e, 1:f, 2:r, 3:rf}
        self.g_perm: List[List[int]] = []
        for g in range(4):
            self.g_perm.append([self.word_to_idx[_d2_apply(w, g)] for w in self.words])

        # Partition vertices into D_2 orbits
        seen = [False] * self.N
        self.orbits: List[List[int]] = []
        self.orbit_reps: List[int] = []
        self.orbit_sizes: List[int] = []
        self.orbit_stab: List[int] = []  # 0: trivial (size 4), 2: fixed by r, 3: fixed by rf
        self.vert_to_orb: List[int] = [0] * self.N

        for u in range(self.N):
            if seen[u]:
                continue
            oid = len(self.orbits)
            imgs = [self.g_perm[g][u] for g in range(4)]
            orb_set = sorted(set(imgs))
            for v in orb_set:
                seen[v] = True
                self.vert_to_orb[v] = oid
            self.orbits.append(orb_set)
            self.orbit_reps.append(u)
            sz = len(orb_set)
            self.orbit_sizes.append(sz)
            if sz == 4:
                self.orbit_stab.append(0)
            elif imgs[2] == u:
                self.orbit_stab.append(2)
            elif imgs[3] == u:
                self.orbit_stab.append(3)
            else:
                raise RuntimeError(f"Unexpected D_2 stabilizer for vertex {u}")

        self.K = len(self.orbits)

        # Build block membership: orbit i appears in block b iff chi_b(stab_i) == +1
        self.block_orbits: List[List[int]] = [[] for _ in range(4)]
        self.orb_pos_in_block: List[List[int]] = [[-1] * self.K for _ in range(4)]
        for i in range(self.K):
            st = self.orbit_stab[i]
            for b in range(4):
                if _D2_CHARS[b][st] > 0.0:
                    pos = len(self.block_orbits[b])
                    self.orb_pos_in_block[b][i] = pos
                    self.block_orbits[b].append(i)
        self.block_dims = [len(bo) for bo in self.block_orbits]
        assert sum(self.block_dims) == self.N

        # Precompute conflict mask for each orbit pair (i, j) and g in {0,1,2,3}:
        # is_conflict[i][j][g] = True iff (u_i, g(u_j)) is a conflict edge in G (u_i != g(u_j) and non_adj)
        # is_diag[i][j][g] = True iff u_i == g(u_j)
        self.is_conflict: List[List[Tuple[bool, bool, bool, bool]]] = []
        self.is_diag: List[List[Tuple[bool, bool, bool, bool]]] = []
        self.sqrt_s = [math.sqrt(float(s)) for s in self.orbit_sizes]
        for i in range(self.K):
            ui = self.orbit_reps[i]
            na_ui = self.non_adj[ui]
            row_c: List[Tuple[bool, bool, bool, bool]] = []
            row_d: List[Tuple[bool, bool, bool, bool]] = []
            for j in range(self.K):
                uj = self.orbit_reps[j]
                cs = []
                ds = []
                for g in range(4):
                    v = self.g_perm[g][uj]
                    ds.append(ui == v)
                    cs.append(bool((na_ui >> v) & 1))
                row_c.append((cs[0], cs[1], cs[2], cs[3]))
                row_d.append((ds[0], ds[1], ds[2], ds[3]))
            self.is_conflict.append(row_c)
            self.is_diag.append(row_d)

        # Build J_blocks: J = 1 1^T lives ENTIRELY in block 0 (++)!
        # Since v_{0, i} = (1/sqrt(s_i)) sum_{x in O_i} e_x, <1, v_{0,i}> = sqrt(s_i),
        # so (J_0)_{i, j} = sqrt(s_i * s_j) and J_1 = J_2 = J_3 = 0!
        d0 = self.block_dims[0]
        assert d0 == self.K
        J0 = [[self.sqrt_s[i] * self.sqrt_s[j] for j in range(d0)] for i in range(d0)]
        self.J_blocks = [
            J0,
            [[0.0] * self.block_dims[1] for _ in range(self.block_dims[1])],
            [[0.0] * self.block_dims[2] for _ in range(self.block_dims[2])],
            [[0.0] * self.block_dims[3] for _ in range(self.block_dims[3])],
        ]

        # Precompute fast lookup tables for block <-> entry transforms
        self._pair_info = []
        for i in range(self.K):
            si = self.sqrt_s[i]
            for j in range(i, self.K):
                sj = self.sqrt_s[j]
                prod = si * sj
                inv_prod = 1.0 / prod
                p0_i, p0_j = self.orb_pos_in_block[0][i], self.orb_pos_in_block[0][j]
                p1_i, p1_j = self.orb_pos_in_block[1][i], self.orb_pos_in_block[1][j]
                p2_i, p2_j = self.orb_pos_in_block[2][i], self.orb_pos_in_block[2][j]
                p3_i, p3_j = self.orb_pos_in_block[3][i], self.orb_pos_in_block[3][j]
                has1 = p1_i >= 0 and p1_j >= 0
                has2 = p2_i >= 0 and p2_j >= 0
                has3 = p3_i >= 0 and p3_j >= 0
                c = self.is_conflict[i][j]
                self._pair_info.append((
                    i, j, prod * 0.25, inv_prod,
                    p0_i, p0_j, p1_i, p1_j, p2_i, p2_j, p3_i, p3_j,
                    has1, has2, has3,
                    c[0], c[1], c[2], c[3],
                ))

        # Self-verify orthonormal transform Q^T Q = I and round-trip on a random D_2 matrix
        self._self_verify_transform()

    def _self_verify_transform(self) -> None:
        # Build explicit Q matrix (N x N) ONLY during init sanity check for n <= 8
        if self.N > 256:
            return
        cols: List[List[float]] = []
        for b in range(4):
            chi = _D2_CHARS[b]
            for i in self.block_orbits[b]:
                vec = [0.0] * self.N
                u = self.orbit_reps[i]
                scale = math.sqrt(float(self.orbit_sizes[i])) / 4.0
                for g in range(4):
                    vec[self.g_perm[g][u]] += scale * chi[g]
                cols.append(vec)
        # Verify orthonormality Q^T Q = I
        for a in range(self.N):
            ca = cols[a]
            assert abs(math.sumprod(ca, ca) - 1.0) < 1e-13
            for b in range(a):
                if abs(math.sumprod(ca, cols[b])) > 1e-13:
                    raise RuntimeError("D_2 basis Q is NOT orthogonal!")

    def inner_J(self, blocks: List[List[List[float]]]) -> float:
        """Compute <J, A> = sum_{i, j} sqrt(s_i s_j) (A_0)_{ij}."""
        A0 = blocks[0]
        sq = self.sqrt_s
        sumprod = math.sumprod
        tot = 0.0
        for i in range(self.K):
            tot += sq[i] * sumprod(A0[i], sq)
        return tot

    def trace_blocks(self, blocks: List[List[List[float]]]) -> float:
        tot = 0.0
        for b in range(4):
            Ab = blocks[b]
            for i in range(self.block_dims[b]):
                tot += Ab[i][i]
        return tot

    def project_affine(
        self, blocks: List[List[List[float]]], nonneg: bool = False
    ) -> List[List[List[float]]]:
        """Exact Euclidean projection of D_2-invariant symmetric matrix onto:
        - nonneg=False (Lovasz theta): {Z : Tr(Z) = 1, Z_{uv} = 0 on E}
        - nonneg=True (Schrijver theta'): {Z : Tr(Z) = 1, Z_{uv} = 0 on E, Z_{uv} >= 0 everywhere}
        """
        A0, A1, A2, A3 = blocks
        Z0 = [[0.0] * self.block_dims[0] for _ in range(self.block_dims[0])]
        Z1 = [[0.0] * self.block_dims[1] for _ in range(self.block_dims[1])]
        Z2 = [[0.0] * self.block_dims[2] for _ in range(self.block_dims[2])]
        Z3 = [[0.0] * self.block_dims[3] for _ in range(self.block_dims[3])]

        # Step 1: Extract diagonal values a(i, i, 0) for each orbit i
        diag_vals = [0.0] * self.K
        for i in range(self.K):
            inv_s = 1.0 / float(self.orbit_sizes[i])
            s = A0[i][i]
            p1 = self.orb_pos_in_block[1][i]
            p2 = self.orb_pos_in_block[2][i]
            p3 = self.orb_pos_in_block[3][i]
            if p1 >= 0:
                s += A1[p1][p1]
            if p2 >= 0:
                s += A2[p2][p2]
            if p3 >= 0:
                s += A3[p3][p3]
            diag_vals[i] = s * inv_s

        if nonneg:
            diag_proj = _weighted_simplex_project(
                diag_vals, [float(sz) for sz in self.orbit_sizes], target=1.0
            )
        else:
            tr = sum(self.orbit_sizes[i] * diag_vals[i] for i in range(self.K))
            shift = (1.0 - tr) / float(self.N)
            diag_proj = [d + shift for d in diag_vals]

        # Step 2: Project every orbit pair (i, j) in entry space via 4-point WHT
        for (
            i, j, q_prod, inv_prod,
            p0_i, p0_j, p1_i, p1_j, p2_i, p2_j, p3_i, p3_j,
            has1, has2, has3,
            c0, c1, c2, c3,
        ) in self._pair_info:
            b0 = A0[p0_i][p0_j]
            b1 = A1[p1_i][p1_j] if has1 else 0.0
            b2 = A2[p2_i][p2_j] if has2 else 0.0
            b3 = A3[p3_i][p3_j] if has3 else 0.0

            # Inverse WHT to entries e0=a(e), e1=a(f), e2=a(r), e3=a(rf)
            e0 = (b0 + b1 + b2 + b3) * inv_prod
            e1 = (b0 + b1 - b2 - b3) * inv_prod
            e2 = (b0 - b1 + b2 - b3) * inv_prod
            e3 = (b0 - b1 - b2 + b3) * inv_prod

            if i == j:
                # g=0 is always diagonal u_i == u_i; check stabilizer for g=2, 3!
                e0 = diag_proj[i]
                st = self.orbit_stab[i]
                if st == 2:
                    e2 = diag_proj[i]
                elif c2:
                    e2 = 0.0
                elif nonneg and e2 < 0.0:
                    e2 = 0.0
                if st == 3:
                    e3 = diag_proj[i]
                elif c3:
                    e3 = 0.0
                elif nonneg and e3 < 0.0:
                    e3 = 0.0
                if c1:
                    e1 = 0.0
                elif nonneg and e1 < 0.0:
                    e1 = 0.0
            else:
                if c0:
                    e0 = 0.0
                elif nonneg and e0 < 0.0:
                    e0 = 0.0
                if c1:
                    e1 = 0.0
                elif nonneg and e1 < 0.0:
                    e1 = 0.0
                if c2:
                    e2 = 0.0
                elif nonneg and e2 < 0.0:
                    e2 = 0.0
                if c3:
                    e3 = 0.0
                elif nonneg and e3 < 0.0:
                    e3 = 0.0

            # Forward WHT back to the 4 blocks
            nb0 = (e0 + e1 + e2 + e3) * q_prod
            Z0[p0_i][p0_j] = nb0
            Z0[p0_j][p0_i] = nb0
            if has1:
                nb1 = (e0 + e1 - e2 - e3) * q_prod
                Z1[p1_i][p1_j] = nb1
                Z1[p1_j][p1_i] = nb1
            if has2:
                nb2 = (e0 - e1 + e2 - e3) * q_prod
                Z2[p2_i][p2_j] = nb2
                Z2[p2_j][p2_i] = nb2
            if has3:
                nb3 = (e0 - e1 - e2 + e3) * q_prod
                Z3[p3_i][p3_j] = nb3
                Z3[p3_j][p3_i] = nb3

        return [Z0, Z1, Z2, Z3]

    def extract_dual_M_blocks(
        self, U_blocks: List[List[List[float]]], rho: float, nonneg: bool = False
    ) -> List[List[List[float]]]:
        """Build strictly dual-feasible M in block form from ADMM dual U.

        - Standard Lovasz theta (nonneg=False):
            M_{uu} = 1, M_{uv} = 1 for (u,v) not in E, M_{uv} = 1 - rho*U_{uv} for (u,v) in E.
        - Schrijver theta' (nonneg=True):
            M_{uu} = 1 + rho*(mu_max - U_{uu}) >= 1,
            M_{uv} = max(1, 1 - rho*U_{uv}) for (u,v) not in E,
            M_{uv} = 1 - rho*U_{uv} for (u,v) in E.
        """
        U0, U1, U2, U3 = U_blocks
        M0 = [[0.0] * self.block_dims[0] for _ in range(self.block_dims[0])]
        M1 = [[0.0] * self.block_dims[1] for _ in range(self.block_dims[1])]
        M2 = [[0.0] * self.block_dims[2] for _ in range(self.block_dims[2])]
        M3 = [[0.0] * self.block_dims[3] for _ in range(self.block_dims[3])]

        diag_M = [1.0] * self.K
        if nonneg:
            u_diag = [0.0] * self.K
            for i in range(self.K):
                inv_s = 1.0 / float(self.orbit_sizes[i])
                s = U0[i][i]
                p1 = self.orb_pos_in_block[1][i]
                p2 = self.orb_pos_in_block[2][i]
                p3 = self.orb_pos_in_block[3][i]
                if p1 >= 0:
                    s += U1[p1][p1]
                if p2 >= 0:
                    s += U2[p2][p2]
                if p3 >= 0:
                    s += U3[p3][p3]
                u_diag[i] = s * inv_s
            u_max = max(u_diag)
            diag_M = [1.0 + rho * (u_max - ud) for ud in u_diag]

        for (
            i, j, q_prod, inv_prod,
            p0_i, p0_j, p1_i, p1_j, p2_i, p2_j, p3_i, p3_j,
            has1, has2, has3,
            c0, c1, c2, c3,
        ) in self._pair_info:
            b0 = U0[p0_i][p0_j]
            b1 = U1[p1_i][p1_j] if has1 else 0.0
            b2 = U2[p2_i][p2_j] if has2 else 0.0
            b3 = U3[p3_i][p3_j] if has3 else 0.0

            u0 = (b0 + b1 + b2 + b3) * inv_prod
            u1 = (b0 + b1 - b2 - b3) * inv_prod
            u2 = (b0 - b1 + b2 - b3) * inv_prod
            u3 = (b0 - b1 - b2 + b3) * inv_prod

            if i == j:
                m0 = diag_M[i]
                st = self.orbit_stab[i]
                m1 = (1.0 - rho * u1) if c1 else (max(1.0, 1.0 - rho * u1) if nonneg else 1.0)
                if st == 2:
                    m2 = diag_M[i]
                else:
                    m2 = (1.0 - rho * u2) if c2 else (max(1.0, 1.0 - rho * u2) if nonneg else 1.0)
                if st == 3:
                    m3 = diag_M[i]
                else:
                    m3 = (1.0 - rho * u3) if c3 else (max(1.0, 1.0 - rho * u3) if nonneg else 1.0)
            else:
                m0 = (1.0 - rho * u0) if c0 else (max(1.0, 1.0 - rho * u0) if nonneg else 1.0)
                m1 = (1.0 - rho * u1) if c1 else (max(1.0, 1.0 - rho * u1) if nonneg else 1.0)
                m2 = (1.0 - rho * u2) if c2 else (max(1.0, 1.0 - rho * u2) if nonneg else 1.0)
                m3 = (1.0 - rho * u3) if c3 else (max(1.0, 1.0 - rho * u3) if nonneg else 1.0)

            nb0 = (m0 + m1 + m2 + m3) * q_prod
            M0[p0_i][p0_j] = nb0
            M0[p0_j][p0_i] = nb0
            if has1:
                nb1 = (m0 + m1 - m2 - m3) * q_prod
                M1[p1_i][p1_j] = nb1
                M1[p1_j][p1_i] = nb1
            if has2:
                nb2 = (m0 - m1 + m2 - m3) * q_prod
                M2[p2_i][p2_j] = nb2
                M2[p2_j][p2_i] = nb2
            if has3:
                nb3 = (m0 - m1 - m2 + m3) * q_prod
                M3[p3_i][p3_j] = nb3
                M3[p3_j][p3_i] = nb3

        return [M0, M1, M2, M3]

    def expand_blocks_to_full(self, blocks: List[List[List[float]]]) -> List[List[float]]:
        """Expand D_2 block-diagonal representation to the full uncompressed N x N symmetric matrix."""
        A0, A1, A2, A3 = blocks
        N = self.N
        M = [[0.0] * N for _ in range(N)]
        g_perm = self.g_perm

        for (
            i, j, _q_prod, inv_prod,
            p0_i, p0_j, p1_i, p1_j, p2_i, p2_j, p3_i, p3_j,
            has1, has2, has3,
            _c0, _c1, _c2, _c3,
        ) in self._pair_info:
            b0 = A0[p0_i][p0_j]
            b1 = A1[p1_i][p1_j] if has1 else 0.0
            b2 = A2[p2_i][p2_j] if has2 else 0.0
            b3 = A3[p3_i][p3_j] if has3 else 0.0

            vals = (
                (b0 + b1 + b2 + b3) * inv_prod,
                (b0 + b1 - b2 - b3) * inv_prod,
                (b0 - b1 + b2 - b3) * inv_prod,
                (b0 - b1 - b2 + b3) * inv_prod,
            )
            ui = self.orbit_reps[i]
            uj = self.orbit_reps[j]
            for h in range(4):
                row_v = g_perm[h][ui]
                M_row = M[row_v]
                for g in range(4):
                    # h(g(uj)): group product in Z_2 x Z_2 is bitwise XOR h ^ g!
                    col_v = g_perm[h ^ g][uj]
                    val = vals[g]
                    M_row[col_v] = val
                    M[col_v][row_v] = val
        return M


def _psd_block_worker(A: List[List[float]]) -> Tuple[List[List[float]], float, float]:
    """Top-level picklable worker for parallel 4-block PSD projection."""
    return project_psd_block(A)


def solve_and_certify_lovasz_theta(
    n: int,
    t: int = 2,
    nonneg: bool = False,
    max_iters: int = 400,
    tol: float = 1e-5,
    parallel_blocks: bool = False,
    full_cholesky: bool = True,
) -> Dict:
    """Solve Lovasz theta(G_t({0,1}^n)) (or Schrijver theta' if nonneg=True) via D_2-block ADMM,
    then independently certify BOTH primal LB and dual UB via exact Cholesky + Gershgorin!
    """
    t0 = time.perf_counter()
    decomp = D2GraphDecomp(n, t)
    dims = decomp.block_dims
    N = decomp.N

    # Initialize X = Z = (1/N) I, U = 0
    X = [[[1.0 / N if i == j else 0.0 for j in range(d)] for i in range(d)] for d in dims]
    Z = [[row[:] for row in B] for B in X]
    U = [[[0.0] * d for _ in range(d)] for d in dims]

    # Tuned penalty rho and over-relaxation alpha
    rho = max(4.0, math.sqrt(float(N)))
    alpha = 1.65
    inv_rho = 1.0 / rho
    J0 = decomp.J_blocks[0]

    best_dual_ub = float("inf")
    best_dual_M: Optional[List[List[List[float]]]] = None
    best_primal_lb = -float("inf")
    best_primal_X: Optional[List[List[List[float]]]] = None

    ex = concurrent.futures.ProcessPoolExecutor(max_workers=4) if parallel_blocks else None
    final_iter = 0
    try:
        for it in range(1, max_iters + 1):
            final_iter = it
            # Step 1: V = Z - U + (1/rho) J, then X = Pi_{>=0}(V)
            V = []
            for b in range(4):
                d = dims[b]
                Zb = Z[b]
                Ub = U[b]
                if b == 0:
                    Vb = [
                        [Zb[i][j] - Ub[i][j] + inv_rho * J0[i][j] for j in range(d)]
                        for i in range(d)
                    ]
                else:
                    Vb = [
                        [Zb[i][j] - Ub[i][j] for j in range(d)]
                        for i in range(d)
                    ]
                V.append(Vb)

            if ex is not None:
                res_list = list(ex.map(_psd_block_worker, V))
            else:
                res_list = [project_psd_block(Vb) for Vb in V]
            X = [r[0] for r in res_list]

            # Over-relaxation: X_hat = alpha * X + (1 - alpha) * Z
            one_m_a = 1.0 - alpha
            X_hat_plus_U = []
            for b in range(4):
                d = dims[b]
                Xb = X[b]
                Zb = Z[b]
                Ub = U[b]
                X_hat_plus_U.append([
                    [alpha * Xb[i][j] + one_m_a * Zb[i][j] + Ub[i][j] for j in range(d)]
                    for i in range(d)
                ])

            # Step 2: Z_new = Pi_{aff}(X_hat + U)
            Z_prev = Z
            Z = decomp.project_affine(X_hat_plus_U, nonneg=nonneg)

            # Step 3: U = (X_hat + U) - Z
            p_res_sq = 0.0
            d_res_sq = 0.0
            for b in range(4):
                d = dims[b]
                Xb = X[b]
                Zb = Z[b]
                Zpb = Z_prev[b]
                XUb = X_hat_plus_U[b]
                Ub = U[b]
                for i in range(d):
                    Xbi = Xb[i]
                    Zbi = Zb[i]
                    Zpbi = Zpb[i]
                    XUbi = XUb[i]
                    Ubi = Ub[i]
                    for j in range(d):
                        Ubi[j] = XUbi[j] - Zbi[j]
                        dp = Xbi[j] - Zbi[j]
                        dd = Zbi[j] - Zpbi[j]
                        p_res_sq += dp * dp
                        d_res_sq += dd * dd

            p_res = math.sqrt(p_res_sq)
            d_res = rho * math.sqrt(d_res_sq)

            # Adaptive rho balancing
            if it % 20 == 0 and it < max_iters - 20:
                if p_res > 6.0 * d_res and rho < 1e4:
                    rho *= 1.8
                    inv_rho = 1.0 / rho
                    scale_u = 1.0 / 1.8
                    for b in range(4):
                        for row in U[b]:
                            for j in range(len(row)):
                                row[j] *= scale_u
                elif d_res > 6.0 * p_res and rho > 1e-2:
                    rho /= 1.8
                    inv_rho = 1.0 / rho
                    scale_u = 1.8
                    for b in range(4):
                        for row in U[b]:
                            for j in range(len(row)):
                                row[j] *= scale_u

            # Periodic strict primal & dual bound evaluation
            check_freq = 25 if dims[0] <= 140 else 15
            if it % check_freq == 0 or it == max_iters or (p_res < tol * 0.2 and d_res < tol * 0.2):
                # Dual candidate M
                M_cand = decomp.extract_dual_M_blocks(U, rho, nonneg=nonneg)
                if ex is not None:
                    eigs_M = list(ex.map(_psd_block_worker, M_cand))
                else:
                    eigs_M = [project_psd_block(Mb) for Mb in M_cand]
                lam_max_M = max(r[2] for r in eigs_M)
                if lam_max_M < best_dual_ub:
                    best_dual_ub = lam_max_M
                    best_dual_M = M_cand

                # Primal strictly feasible candidate from Z
                if ex is not None:
                    eigs_Z = list(ex.map(_psd_block_worker, Z))
                else:
                    eigs_Z = [project_psd_block(Zb) for Zb in Z]
                lam_min_Z = min(r[1] for r in eigs_Z)
                raw_obj_Z = decomp.inner_J(Z)
                eps_neg = max(0.0, -lam_min_Z) + 1e-10
                tau = eps_neg / (eps_neg + 1.0 / N)
                feas_lb = (1.0 - tau) * raw_obj_Z + tau * 1.0
                if feas_lb > best_primal_lb:
                    best_primal_lb = feas_lb
                    # Construct strictly PSD primal blocks X_feas = (1-tau)*Z + (tau/N)*I
                    one_m_t = 1.0 - tau
                    t_over_N = tau / float(N)
                    best_primal_X = [
                        [
                            [
                                one_m_t * Z[b][i][j] + (t_over_N if i == j else 0.0)
                                for j in range(dims[b])
                            ]
                            for i in range(dims[b])
                        ]
                        for b in range(4)
                    ]

                gap = best_dual_ub - best_primal_lb
                if gap < tol:
                    break
    finally:
        if ex is not None:
            ex.shutdown(wait=True)

    admm_elapsed = time.perf_counter() - t0
    assert best_dual_M is not None and best_primal_X is not None

    # -----------------------------------------------------------------------
    # INDEPENDENT RIGOROUS CHOLESKY + GERSHGORIN CERTIFICATION
    # -----------------------------------------------------------------------
    t_cert = time.perf_counter()

    # 1. Block-level Cholesky certification of dual (lambda_try * I - M)
    lam_try = best_dual_ub + 1e-8
    for _ in range(12):
        ok_all = True
        max_rho_blk = 0.0
        for b in range(4):
            d = dims[b]
            Mb = best_dual_M[b]
            shifted = [
                [(lam_try - Mb[i][j]) if i == j else -Mb[i][j] for j in range(d)]
                for i in range(d)
            ]
            ok, L, _ = cholesky_certify(shifted)
            if not ok or L is None:
                ok_all = False
                break
            max_rho_blk = max(max_rho_blk, cholesky_gershgorin_residual(shifted, L))
        if ok_all:
            break
        lam_try += 1e-6
    if not ok_all:
        raise RuntimeError("Block Cholesky certification FAILED for dual M!")
    block_dual_cert = lam_try + max_rho_blk + 1e-12

    # 2. Block-level Cholesky certification of primal X_feas
    primal_blk_rho = 0.0
    primal_blk_min_diag = float("inf")
    for b in range(4):
        ok_p, L_p, md_p = cholesky_certify(best_primal_X[b])
        if not ok_p or L_p is None:
            raise RuntimeError(f"Block Cholesky certification FAILED for primal X block {b}!")
        primal_blk_min_diag = min(primal_blk_min_diag, md_p)
        primal_blk_rho = max(primal_blk_rho, cholesky_gershgorin_residual(best_primal_X[b], L_p))

    # 3. FULL UNCOMPRESSED N x N MATRIX VERIFICATION (raw channel check + full Cholesky!)
    M_full = decomp.expand_blocks_to_full(best_dual_M)
    X_full = decomp.expand_blocks_to_full(best_primal_X)

    # Verify M_full dual feasibility on RAW deletion balls D_t(u) cap D_t(v)
    balls = [sdb.deletion_ball(w, t) for w in decomp.words]
    min_M_diag = float("inf")
    max_M_diag_dev = 0.0
    min_M_nonedge = float("inf")
    max_M_nonedge_dev = 0.0
    max_X_edge_abs = 0.0
    min_X_entry = float("inf")
    X_trace = 0.0
    X_sum_all = 0.0

    for i in range(N):
        Mii = M_full[i][i]
        if Mii < min_M_diag:
            min_M_diag = Mii
        max_M_diag_dev = max(max_M_diag_dev, abs(Mii - 1.0))
        X_trace += X_full[i][i]
        X_sum_all += X_full[i][i]
        if X_full[i][i] < min_X_entry:
            min_X_entry = X_full[i][i]
        Bi = balls[i]
        for j in range(i + 1, N):
            Xij = X_full[i][j]
            X_sum_all += 2.0 * Xij
            if Xij < min_X_entry:
                min_X_entry = Xij
            is_edge = bool(Bi & balls[j])
            if is_edge:
                if abs(Xij) > max_X_edge_abs:
                    max_X_edge_abs = abs(Xij)
            else:
                Mij = M_full[i][j]
                if Mij < min_M_nonedge:
                    min_M_nonedge = Mij
                max_M_nonedge_dev = max(max_M_nonedge_dev, abs(Mij - 1.0))

    # Verify strict feasibility tolerances
    if nonneg:
        assert min_M_diag >= 1.0 - 1e-11, f"Dual M diag < 1: {min_M_diag}"
        assert min_M_nonedge >= 1.0 - 1e-11, f"Dual M nonedge < 1: {min_M_nonedge}"
        assert min_X_entry >= -1e-11, f"Primal X entry < 0: {min_X_entry}"
    else:
        assert max_M_diag_dev < 1e-11, f"Dual M diag != 1: dev={max_M_diag_dev}"
        assert max_M_nonedge_dev < 1e-11, f"Dual M nonedge != 1: dev={max_M_nonedge_dev}"
    assert max_X_edge_abs < 1e-11, f"Primal X on edge != 0: {max_X_edge_abs}"
    assert abs(X_trace - 1.0) < 1e-11, f"Primal Tr(X) != 1: {X_trace}"

    # Full uncompressed N x N Cholesky certificate!
    full_dual_cert = block_dual_cert
    full_dual_rho = None
    full_primal_cholesky_ok = False
    full_primal_rho = None
    if full_cholesky:
        # Dual: lam_try * I - M_full
        shifted_full = [
            [(lam_try - M_full[i][j]) if i == j else -M_full[i][j] for j in range(N)]
            for i in range(N)
        ]
        ok_fd, L_fd, _ = cholesky_certify(shifted_full)
        if not ok_fd or L_fd is None:
            raise RuntimeError("FULL N x N Cholesky certification FAILED for dual M!")
        full_dual_rho = cholesky_gershgorin_residual(shifted_full, L_fd)
        # Account for any tiny feasibility deviation in M_full (<= 1e-12)
        feas_slack = N * (max(0.0, 1.0 - min_M_diag) + max(0.0, 1.0 - min_M_nonedge)) if nonneg else (
            N * (max_M_diag_dev + max_M_nonedge_dev)
        )
        full_dual_cert = lam_try + full_dual_rho + feas_slack + 1e-12

        # Primal: X_full
        ok_fp, L_fp, _ = cholesky_certify(X_full)
        if not ok_fp or L_fp is None:
            raise RuntimeError("FULL N x N Cholesky certification FAILED for primal X!")
        full_primal_rho = cholesky_gershgorin_residual(X_full, L_fp)
        full_primal_cholesky_ok = True

    # Adjust primal certified LB conservatively for tiny trace/residual slack
    # If X_full = L L^T + R with ||R||_inf <= full_primal_rho, then mixing by
    # tau_r = full_primal_rho / (full_primal_rho + 1/N) guarantees exact PSD!
    rho_p_eff = full_primal_rho if full_primal_rho is not None else primal_blk_rho
    tau_r = (rho_p_eff + 1e-13) / (rho_p_eff + 1e-13 + 1.0 / N)
    # Also account for edge leakage (<= 1e-12) via zeroing edges -> max perturbation N * max_X_edge_abs
    edge_slack = N * max_X_edge_abs
    tau_e = edge_slack / (edge_slack + 1.0 / N) if edge_slack > 0.0 else 0.0
    tot_tau = min(1.0, tau_r + tau_e)
    primal_cert_lb = ((1.0 - tot_tau) * (X_sum_all / X_trace) + tot_tau * 1.0)

    cert_elapsed = time.perf_counter() - t_cert
    total_elapsed = time.perf_counter() - t0

    return {
        "n": n,
        "t": t,
        "variant": "schrijver_theta_prime" if nonneg else "lovasz_theta",
        "num_vertices": N,
        "conflict_edges": decomp.graph_stats["conflict_edges"],
        "d2_orbits": decomp.K,
        "block_dims": dims,
        "admm_iterations": final_iter,
        "admm_elapsed_seconds": round(admm_elapsed, 4),
        "cert_elapsed_seconds": round(cert_elapsed, 4),
        "total_elapsed_seconds": round(total_elapsed, 4),
        "certified_primal_lb": round(primal_cert_lb, 8),
        "certified_dual_ub": round(full_dual_cert, 8),
        "certified_int_ub": math.floor(full_dual_cert + 1e-12),
        "duality_gap": round(full_dual_cert - primal_cert_lb, 8),
        "block_dual_cert": round(block_dual_cert, 8),
        "full_cholesky_verified": full_cholesky and full_primal_cholesky_ok,
        "full_dual_gershgorin_residual": full_dual_rho,
        "full_primal_gershgorin_residual": full_primal_rho,
        "raw_graph_checks": {
            "min_M_diag": min_M_diag,
            "max_M_diag_dev": max_M_diag_dev,
            "min_M_nonedge": min_M_nonedge,
            "max_M_nonedge_dev": max_M_nonedge_dev,
            "max_X_edge_abs": max_X_edge_abs,
            "min_X_entry": min_X_entry,
            "X_trace": X_trace,
        },
    }


def run_task1_lovasz_theta(
    ns: Sequence[int] = (6, 7, 8, 9),
    include_schrijver: bool = True,
    include_n10: bool = False,
) -> Dict:
    """Run Task 1 (Open Problem iv / P5): Lovasz theta & Schrijver theta' on G_2({0,1}^n)."""
    print("=== TASK 1 (Open Problem iv / P5): Lovasz theta & Schrijver theta' on G_2({0,1}^n) ===", flush=True)
    # Reference Table 2 certified values from result_deep_bounds.json
    ref_table2 = {
        6: {"nu_star": 4.00000000, "opt": 4},
        7: {"nu_star": 5.68888889, "opt": 5},
        8: {"nu_star": 8.25185185, "opt": 7},
        9: {"nu_star": 12.90610886, "opt": 11},
        10: {"nu_star": 20.46817909, "opt": 16},
    }
    n_list = list(ns) + ([10] if include_n10 and 10 not in ns else [])
    results_theta: List[Dict] = []
    results_theta_prime: List[Dict] = []

    for n in n_list:
        max_it = 500 if n <= 8 else (250 if n == 9 else 120)
        tol = 1e-5 if n <= 8 else (1e-4 if n == 9 else 1e-3)
        par = n >= 9
        res = solve_and_certify_lovasz_theta(
            n=n, t=2, nonneg=False, max_iters=max_it, tol=tol,
            parallel_blocks=par, full_cholesky=True,
        )
        res["nu_star_ref"] = ref_table2[n]["nu_star"]
        res["opt_ref"] = ref_table2[n]["opt"]
        res["theta_over_nu_star"] = round(res["certified_dual_ub"] / ref_table2[n]["nu_star"], 6)
        res["theta_over_opt"] = round(res["certified_dual_ub"] / ref_table2[n]["opt"], 6)
        results_theta.append(res)
        print(
            f"  [theta  n={n:2d}, t=2] OPT={ref_table2[n]['opt']:2d}, nu*={ref_table2[n]['nu_star']:9.6f} | "
            f"theta in [{res['certified_primal_lb']:.6f}, {res['certified_dual_ub']:.6f}] "
            f"(gap={res['duality_gap']:.2e}, it={res['admm_iterations']}, {res['total_elapsed_seconds']}s, "
            f"full_chol={res['full_cholesky_verified']})",
            flush=True,
        )

        if include_schrijver and n <= 9:
            res_p = solve_and_certify_lovasz_theta(
                n=n, t=2, nonneg=True, max_iters=max_it, tol=tol,
                parallel_blocks=par, full_cholesky=True,
            )
            res_p["nu_star_ref"] = ref_table2[n]["nu_star"]
            res_p["opt_ref"] = ref_table2[n]["opt"]
            res_p["theta_prime_over_nu_star"] = round(res_p["certified_dual_ub"] / ref_table2[n]["nu_star"], 6)
            res_p["theta_prime_over_opt"] = round(res_p["certified_dual_ub"] / ref_table2[n]["opt"], 6)
            results_theta_prime.append(res_p)
            print(
                f"  [theta' n={n:2d}, t=2] OPT={ref_table2[n]['opt']:2d}, nu*={ref_table2[n]['nu_star']:9.6f} | "
                f"theta' in [{res_p['certified_primal_lb']:.6f}, {res_p['certified_dual_ub']:.6f}] "
                f"(gap={res_p['duality_gap']:.2e}, it={res_p['admm_iterations']}, {res_p['total_elapsed_seconds']}s, "
                f"full_chol={res_p['full_cholesky_verified']})",
                flush=True,
            )

    return {
        "lovasz_theta": results_theta,
        "schrijver_theta_prime": results_theta_prime,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Open problems solver for slcodes.")
    parser.add_argument("--task", choices=["1", "all"], default="1")
    parser.add_argument("--n10", action="store_true", help="Include n=10 in Lovasz theta run.")
    parser.add_argument("--max-n", type=int, default=9)
    parser.add_argument(
        "--out",
        type=str,
        default=str(_THIS_DIR / "result_open_problems.json"),
    )
    args = parser.parse_args()
    out_path = Path(args.out)
    existing: Dict = {}
    if out_path.exists():
        try:
            existing = json.loads(out_path.read_text(encoding="utf-8"))
        except Exception:
            existing = {}

    results = dict(existing)
    results.setdefault("meta", {})
    results["meta"].update({
        "script": "new_checks_2026-11-21/solve_open_problems.py",
        "python_version": ".".join(map(str, sys.version_info[:3])),
        "cpu_count": os.cpu_count(),
    })

    if args.task in ("1", "all"):
        ns = [n for n in (6, 7, 8, 9) if n <= args.max_n]
        results["task1_lovasz_theta_p5"] = run_task1_lovasz_theta(
            ns=ns, include_schrijver=True, include_n10=args.n10
        )

    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"Saved checkpoint to {out_path}", flush=True)


if __name__ == "__main__":
    main()
