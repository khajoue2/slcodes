/*
 * Independent CPU exact BBMC+MCS (Tomita bitset clique-cover with re-coloring)
 * certifier for binary n=10, t=1 fixed-window read-ball conflict graph.
 *
 * Completely independent of binary_n10/ (zero shared code, zero GPU/CuPy).
 * Features:
 *   1. Builds B_1(w) and conflict graph directly from first principles.
 *   2. Verifies bit-complement automorphism on all 1024x1024 pairs.
 *   3. Computes exact alpha(H0) and alpha(H1) from scratch via BBMC+MCS.
 *   4. Computes exact 16-vertex block independence tables alpha16[64][65536].
 *   5. Runs Tomita MCS (greedy clique cover + single-swap re-coloring) with
 *      <= 2 CPU threads to decide existence of a ball-disjoint code of size T.
 *   6. Optional --verify-cliques mode asserts every clique class produced by
 *      re-coloring is a genuine clique in the conflict graph G.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <time.h>

#define N_BITS 10
#define N_VERTS 1024
#define W 16
#define HW 8
#define HALF 512

typedef uint64_t u64;

static u64 orig_adj[N_VERTS][W];
static int perm_to_orig[N_VERTS];
static int orig_to_perm[N_VERTS];
static u64 adj[N_VERTS][W];
static u64 nonadj[N_VERTS][W];
static uint8_t alpha16_orig[64][65536];
static int perm_to_blk16[N_VERTS];
static int perm_to_bit16[N_VERTS];

static int g_verify_cliques = 0;
static int g_alpha_h0 = 16;
static int g_alpha_h1 = 16;

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static inline void set_bit(u64 *arr, int idx) {
    arr[idx >> 6] |= (1ULL << (idx & 63));
}

static inline int get_bit(const u64 *arr, int idx) {
    return (int)((arr[idx >> 6] >> (idx & 63)) & 1ULL);
}

static void build_ball_graph(void) {
    static u64 owners[N_VERTS][W];
    memset(owners, 0, sizeof(owners));
    memset(orig_adj, 0, sizeof(orig_adj));

    for (int u = 0; u < N_VERTS; u++) {
        set_bit(owners[u], u);
        for (int p = 0; p < N_BITS; p++) {
            set_bit(owners[u ^ (1 << p)], u);
        }
        for (int s = 0; s < N_BITS; s++) {
            int hi = (u >> (s + 1)) << (s + 1);
            int lo = u & ((1 << s) - 1);
            int base = hi | (lo << 1);
            set_bit(owners[base], u);
            set_bit(owners[base | 1], u);
        }
        for (int s = 0; s < N_BITS; s++) {
            int hi = (u >> (s + 1)) << (s + 1);
            int lo = (u & ((1 << (s + 1)) - 1)) >> 1;
            int base = hi | lo;
            set_bit(owners[base], u);
            set_bit(owners[base | (1 << s)], u);
        }
    }

    for (int y = 0; y < N_VERTS; y++) {
        int list[64], cnt = 0;
        for (int w = 0; w < W; w++) {
            u64 m = owners[y][w];
            while (m) {
                int b = __builtin_ctzll(m);
                list[cnt++] = (w << 6) | b;
                m &= m - 1;
            }
        }
        for (int a = 0; a < cnt; a++) {
            int u = list[a];
            for (int w = 0; w < W; w++) orig_adj[u][w] |= owners[y][w];
        }
    }
    for (int u = 0; u < N_VERTS; u++) {
        orig_adj[u][u >> 6] &= ~(1ULL << (u & 63));
    }
}

static u64 graph_fnv1a(int *edges_out) {
    u64 h = 14695981039346656037ULL;
    int e = 0;
    for (int i = 0; i < N_VERTS; i++) {
        for (int w = 0; w < W; w++) {
            e += __builtin_popcountll(orig_adj[i][w]);
            h ^= orig_adj[i][w];
            h *= 1099511628211ULL;
        }
    }
    *edges_out = e / 2;
    return h;
}

static int verify_complement_automorphism(void) {
    for (int i = 0; i < N_VERTS; i++) {
        int ci = i ^ (N_VERTS - 1);
        for (int j = 0; j < N_VERTS; j++) {
            int cj = j ^ (N_VERTS - 1);
            if (get_bit(orig_adj[i], j) != get_bit(orig_adj[ci], cj)) return 0;
        }
    }
    return 1;
}

static void build_ordered_graph(void) {
    for (int half = 0; half < 2; half++) {
        int base = half * HALF;
        int used[HALF];
        memset(used, 0, sizeof(used));
        int deg[HALF];
        for (int i = 0; i < HALF; i++) {
            int d = 0, u = base + i;
            for (int j = 0; j < HALF; j++) {
                if (get_bit(orig_adj[u], base + j)) d++;
            }
            deg[i] = d;
        }
        for (int pos = HALF - 1; pos >= 0; pos--) {
            int best = -1, best_d = -1;
            for (int i = 0; i < HALF; i++) {
                if (!used[i] && deg[i] > best_d) {
                    best_d = deg[i];
                    best = i;
                }
            }
            used[best] = 1;
            perm_to_orig[base + pos] = base + best;
            orig_to_perm[base + best] = base + pos;
            int u = base + best;
            for (int i = 0; i < HALF; i++) {
                if (!used[i] && get_bit(orig_adj[u], base + i)) deg[i]--;
            }
        }
    }

    memset(adj, 0, sizeof(adj));
    memset(nonadj, 0, sizeof(nonadj));
    for (int i = 0; i < N_VERTS; i++) {
        int oi = perm_to_orig[i];
        perm_to_blk16[i] = oi >> 4;
        perm_to_bit16[i] = oi & 15;
        for (int j = 0; j < N_VERTS; j++) {
            if (i == j) continue;
            int oj = perm_to_orig[j];
            if (get_bit(orig_adj[oi], oj)) set_bit(adj[i], j);
            else set_bit(nonadj[i], j);
        }
    }

    for (int blk = 0; blk < 64; blk++) {
        int base = blk * 16;
        uint16_t lcomp[16];
        for (int i = 0; i < 16; i++) {
            uint16_t mask = 0;
            for (int j = i + 1; j < 16; j++) {
                if (!get_bit(orig_adj[base + i], base + j)) mask |= (uint16_t)(1u << j);
            }
            lcomp[i] = mask;
        }
        alpha16_orig[blk][0] = 0;
        for (uint32_t m = 1; m < 65536; m++) {
            int v = __builtin_ctz(m);
            uint32_t m_wo = m ^ (1u << v);
            uint8_t a = alpha16_orig[blk][m_wo];
            uint8_t b = (uint8_t)(1 + alpha16_orig[blk][m_wo & lcomp[v]]);
            alpha16_orig[blk][m] = (b > a) ? b : a;
        }
    }
}

/* Verify every bitmask in Q[0..num_q-1] is a valid clique in conflict graph G */
static void assert_cliques_valid(u64 Q[][HW], int num_q, int w_lo) {
    for (int c = 0; c < num_q; c++) {
        int vs[128], n = 0;
        for (int w = 0; w < HW; w++) {
            u64 m = Q[c][w];
            while (m) {
                int b = __builtin_ctzll(m);
                vs[n++] = ((w_lo + w) << 6) | b;
                m &= m - 1;
            }
        }
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                if (!get_bit(adj[vs[i]], vs[j])) {
                    fprintf(stderr, "FATAL: invalid clique in re-coloring! %d and %d not adjacent\n", vs[i], vs[j]);
                    abort();
                }
            }
        }
    }
}

/* Tomita MCS clique cover with single-swap re-coloring on one half [w_lo, w_lo + HW).
 * `min_need` is the minimum independent set size needed in this half.
 * Any vertex placed into cliques 1 .. (min_need - 1) is NOT emitted into `verts`
 * (since those vertices sit at the bottom of the ordering and cannot initiate an
 * independent set of size >= min_need).
 * Emits only vertices with color >= min_need into `verts[0..cnt-1]` and `cols[0..cnt-1]`.
 * Returns total number of cliques k.
 */
static int color_half_mcs(const u64 *P_in, int w_lo, int min_need,
                          int *verts, int *cols, int *cnt_out) {
    int limit = min_need - 1;
    if (limit < 0) limit = 0;
    if (limit > 32) limit = 32;

    u64 rem[HW];
    int first_w = HW;
    for (int w = 0; w < HW; w++) {
        rem[w] = P_in[w_lo + w];
        if (rem[w] && first_w == HW) first_w = w;
    }
    if (first_w == HW) {
        *cnt_out = 0;
        return 0;
    }

    u64 Q[32][HW];
    int k = 0;

    /* Step 1: Build up to `limit` greedy cliques Q[0..limit-1] */
    while (k < limit && first_w < HW) {
        u64 *qc = Q[k];
        memset(qc, 0, HW * sizeof(u64));
        int b = __builtin_ctzll(rem[first_w]);
        int v = ((w_lo + first_w) << 6) | b;
        rem[first_w] ^= (1ULL << b);
        qc[first_w] |= (1ULL << b);

        u64 cand[HW];
        int has_cand = 0;
        for (int w = first_w; w < HW; w++) {
            cand[w] = rem[w] & adj[v][w_lo + w];
            if (cand[w]) has_cand = 1;
        }
        while (has_cand) {
            int cw = first_w;
            while (cw < HW && !cand[cw]) cw++;
            int cb = __builtin_ctzll(cand[cw]);
            int u = ((w_lo + cw) << 6) | cb;
            rem[cw] ^= (1ULL << cb);
            cand[cw] ^= (1ULL << cb);
            qc[cw] |= (1ULL << cb);
            has_cand = 0;
            for (int w = cw; w < HW; w++) {
                cand[w] &= adj[u][w_lo + w];
                if (cand[w]) has_cand = 1;
            }
        }
        k++;
        while (first_w < HW && !rem[first_w]) first_w++;
    }

    if (first_w == HW) {
        if (g_verify_cliques) assert_cliques_valid(Q, k, w_lo);
        *cnt_out = 0;
        return k; /* k <= limit < min_need => instant prune! */
    }

    /* Step 2: Tomita MCS re-coloring (single-swap) for remaining vertices in `rem` */
    if (limit >= 2) {
        for (int rw = first_w; rw < HW; rw++) {
            u64 m = rem[rw];
            while (m) {
                int rb = __builtin_ctzll(m);
                m ^= (1ULL << rb);
                int v = ((w_lo + rw) << 6) | rb;
                const u64 *nv = nonadj[v] + w_lo;
                int placed = 0;
                for (int c1 = 0; c1 < limit && !placed; c1++) {
                    /* Count non-neighbors of v in Q[c1] */
                    int bad_cnt = 0;
                    int bad_w = -1, bad_b = -1;
                    for (int w = 0; w < HW; w++) {
                        u64 inter = Q[c1][w] & nv[w];
                        if (inter) {
                            if (bad_cnt || (inter & (inter - 1))) {
                                bad_cnt = 2;
                                break;
                            }
                            bad_cnt = 1;
                            bad_w = w;
                            bad_b = __builtin_ctzll(inter);
                        }
                    }
                    if (bad_cnt == 0) {
                        /* v is adjacent to all of Q[c1] directly! */
                        Q[c1][rw] |= (1ULL << rb);
                        rem[rw] ^= (1ULL << rb);
                        placed = 1;
                    } else if (bad_cnt == 1) {
                        /* Single non-neighbor u in Q[c1]: can u move to some Q[c2]? */
                        int u = ((w_lo + bad_w) << 6) | bad_b;
                        const u64 *nu = nonadj[u] + w_lo;
                        for (int c2 = 0; c2 < limit; c2++) {
                            if (c2 == c1) continue;
                            u64 conflict = 0;
                            for (int w = 0; w < HW; w++) conflict |= (Q[c2][w] & nu[w]);
                            if (!conflict) {
                                /* Move u from Q[c1] to Q[c2], insert v into Q[c1] */
                                Q[c1][bad_w] ^= (1ULL << bad_b);
                                Q[c2][bad_w] |= (1ULL << bad_b);
                                Q[c1][rw] |= (1ULL << rb);
                                rem[rw] ^= (1ULL << rb);
                                placed = 1;
                                break;
                            }
                        }
                    }
                }
            }
        }
        while (first_w < HW && !rem[first_w]) first_w++;
    }

    if (g_verify_cliques) assert_cliques_valid(Q, k, w_lo);

    if (first_w == HW) {
        *cnt_out = 0;
        return k; /* All vertices absorbed into <= limit cliques => instant prune! */
    }

    /* Step 3: Greedily partition remaining vertices into cliques k+1, k+2, ... */
    int cnt = 0;
    while (first_w < HW) {
        k++;
        int b = __builtin_ctzll(rem[first_w]);
        int v = ((w_lo + first_w) << 6) | b;
        rem[first_w] ^= (1ULL << b);
        verts[cnt] = v;
        cols[cnt] = k;
        cnt++;

        u64 cand[HW];
        int has_cand = 0;
        for (int w = first_w; w < HW; w++) {
            cand[w] = rem[w] & adj[v][w_lo + w];
            if (cand[w]) has_cand = 1;
        }
        while (has_cand) {
            int cw = first_w;
            while (cw < HW && !cand[cw]) cw++;
            int cb = __builtin_ctzll(cand[cw]);
            int u = ((w_lo + cw) << 6) | cb;
            rem[cw] ^= (1ULL << cb);
            cand[cw] ^= (1ULL << cb);
            verts[cnt] = u;
            cols[cnt] = k;
            cnt++;
            has_cand = 0;
            for (int w = cw; w < HW; w++) {
                cand[w] &= adj[u][w_lo + w];
                if (cand[w]) has_cand = 1;
            }
        }
        while (first_w < HW && !rem[first_w]) first_w++;
    }

    *cnt_out = cnt;
    return k;
}

/* Early-stop clique-cover with re-coloring on one half [w_lo, w_lo + HW).
 * Returns exact clique count if <= max_cliques, else returns max_cliques + 1.
 * Used to bound alpha(G[P_in cap H1]) without doing unnecessary work beyond `max_cliques`.
 */
static int half_cc_ub(const u64 *P_in, int w_lo, int max_cliques) {
    if (max_cliques <= 0) {
        for (int w = 0; w < HW; w++) if (P_in[w_lo + w]) return 1;
        return 0;
    }
    int dummy_v[HALF], dummy_c[HALF], cnt = 0;
    /* Call color_half_mcs with min_need = max_cliques + 1?
     * Even faster: just stop after `max_cliques` cliques + re-coloring!
     */
    int limit = max_cliques;
    if (limit > 32) limit = 32;
    u64 rem[HW];
    int first_w = HW;
    for (int w = 0; w < HW; w++) {
        rem[w] = P_in[w_lo + w];
        if (rem[w] && first_w == HW) first_w = w;
    }
    if (first_w == HW) return 0;

    u64 Q[32][HW];
    int k = 0;
    while (k < limit && first_w < HW) {
        u64 *qc = Q[k];
        memset(qc, 0, HW * sizeof(u64));
        int b = __builtin_ctzll(rem[first_w]);
        int v = ((w_lo + first_w) << 6) | b;
        rem[first_w] ^= (1ULL << b);
        qc[first_w] |= (1ULL << b);
        u64 cand[HW];
        int has_cand = 0;
        for (int w = first_w; w < HW; w++) {
            cand[w] = rem[w] & adj[v][w_lo + w];
            if (cand[w]) has_cand = 1;
        }
        while (has_cand) {
            int cw = first_w;
            while (cw < HW && !cand[cw]) cw++;
            int cb = __builtin_ctzll(cand[cw]);
            int u = ((w_lo + cw) << 6) | cb;
            rem[cw] ^= (1ULL << cb);
            cand[cw] ^= (1ULL << cb);
            qc[cw] |= (1ULL << cb);
            has_cand = 0;
            for (int w = cw; w < HW; w++) {
                cand[w] &= adj[u][w_lo + w];
                if (cand[w]) has_cand = 1;
            }
        }
        k++;
        while (first_w < HW && !rem[first_w]) first_w++;
    }
    if (first_w == HW) {
        if (g_verify_cliques) assert_cliques_valid(Q, k, w_lo);
        return k;
    }
    /* Try re-coloring to absorb all remaining vertices into `limit` cliques */
    if (limit >= 2) {
        for (int rw = first_w; rw < HW; rw++) {
            u64 m = rem[rw];
            while (m) {
                int rb = __builtin_ctzll(m);
                m ^= (1ULL << rb);
                int v = ((w_lo + rw) << 6) | rb;
                const u64 *nv = nonadj[v] + w_lo;
                int placed = 0;
                for (int c1 = 0; c1 < limit && !placed; c1++) {
                    int bad_cnt = 0, bad_w = -1, bad_b = -1;
                    for (int w = 0; w < HW; w++) {
                        u64 inter = Q[c1][w] & nv[w];
                        if (inter) {
                            if (bad_cnt || (inter & (inter - 1))) { bad_cnt = 2; break; }
                            bad_cnt = 1; bad_w = w; bad_b = __builtin_ctzll(inter);
                        }
                    }
                    if (bad_cnt == 0) {
                        Q[c1][rw] |= (1ULL << rb);
                        rem[rw] ^= (1ULL << rb);
                        placed = 1;
                    } else if (bad_cnt == 1) {
                        int u = ((w_lo + bad_w) << 6) | bad_b;
                        const u64 *nu = nonadj[u] + w_lo;
                        for (int c2 = 0; c2 < limit; c2++) {
                            if (c2 == c1) continue;
                            u64 conflict = 0;
                            for (int w = 0; w < HW; w++) conflict |= (Q[c2][w] & nu[w]);
                            if (!conflict) {
                                Q[c1][bad_w] ^= (1ULL << bad_b);
                                Q[c2][bad_w] |= (1ULL << bad_b);
                                Q[c1][rw] |= (1ULL << rb);
                                rem[rw] ^= (1ULL << rb);
                                placed = 1;
                                break;
                            }
                        }
                    }
                }
                if (!placed) {
                    /* Cannot fit all of rem into `limit` cliques */
                    (void)dummy_v; (void)dummy_c; (void)cnt;
                    return max_cliques + 1;
                }
            }
        }
        if (g_verify_cliques) assert_cliques_valid(Q, k, w_lo);
        return k;
    }
    return max_cliques + 1;
}

/* Joint full-graph (H0 U H1) early-stop clique-cover check: returns 1 if alpha(G[P]) < limit */
static int full_cc_lt(const u64 *P_in, int limit) {
    if (limit <= 0) return 0;
    u64 rem[W];
    int first_w = W;
    for (int w = 0; w < W; w++) {
        rem[w] = P_in[w];
        if (rem[w] && first_w == W) first_w = w;
    }
    int k = 0;
    while (first_w < W) {
        k++;
        if (k >= limit) return 0;
        int b = __builtin_ctzll(rem[first_w]);
        int v = (first_w << 6) | b;
        rem[first_w] ^= (1ULL << b);
        u64 cand[W];
        int has_cand = 0;
        for (int w = first_w; w < W; w++) {
            cand[w] = rem[w] & adj[v][w];
            if (cand[w]) has_cand = 1;
        }
        while (has_cand) {
            int cw = first_w;
            while (cw < W && !cand[cw]) cw++;
            int cb = __builtin_ctzll(cand[cw]);
            int u = (cw << 6) | cb;
            rem[cw] ^= (1ULL << cb);
            cand[cw] ^= (1ULL << cb);
            has_cand = 0;
            for (int w = cw; w < W; w++) {
                cand[w] &= adj[u][w];
                if (cand[w]) has_cand = 1;
            }
        }
        while (first_w < W && !rem[first_w]) first_w++;
    }
    return 1;
}

static int g_T = 27;
static int g_need0 = 14;
static int g_found = 0;
static int g_sol[64];
static int g_sol_len = 0;

/* Single-half exact BBMC+MCS (for H0/H1 alpha proof and Phase 2) */
static int bbmc_single_half(const u64 *P_in, int w_lo, int need, int *cur_path, int cur_len, u64 *nodes) {
    (*nodes)++;
    if (need <= 0) {
        if (!__atomic_exchange_n(&g_found, 1, __ATOMIC_SEQ_CST)) {
            g_sol_len = cur_len;
            memcpy(g_sol, cur_path, (size_t)cur_len * sizeof(int));
        }
        return 1;
    }
    if (__atomic_load_n(&g_found, __ATOMIC_RELAXED)) return 0;

    int verts[HALF], cols[HALF], cnt = 0;
    int k = color_half_mcs(P_in, w_lo, need, verts, cols, &cnt);
    if (k < need) return 0;

    u64 P[W];
    for (int w = w_lo; w < w_lo + HW; w++) P[w] = P_in[w];

    for (int i = cnt - 1; i >= 0; i--) {
        if (cols[i] < need) return 0;
        int v = verts[i];
        P[v >> 6] ^= (1ULL << (v & 63));
        cur_path[cur_len] = v;
        if (need == 1) {
            if (!__atomic_exchange_n(&g_found, 1, __ATOMIC_SEQ_CST)) {
                g_sol_len = cur_len + 1;
                memcpy(g_sol, cur_path, (size_t)(cur_len + 1) * sizeof(int));
            }
            return 1;
        }
        u64 Pnext[W];
        int any = 0;
        for (int w = w_lo; w < w_lo + HW; w++) {
            Pnext[w] = P[w] & nonadj[v][w];
            if (Pnext[w]) any = 1;
        }
        if (any && bbmc_single_half(Pnext, w_lo, need - 1, cur_path, cur_len + 1, nodes)) return 1;
    }
    return 0;
}

/* Phase 1: exact BBMC+MCS on H0 with H1 pruning & Phase 2 transition */
static int bbmc_phase1(const u64 *P_in, int s0, int *cur_path, u64 *nodes) {
    (*nodes)++;
    if (__atomic_load_n(&g_found, __ATOMIC_RELAXED)) return 0;

    /* Case A: stop picking in H0 (valid iff s0 >= g_need0) */
    if (s0 >= g_need0) {
        if (bbmc_single_half(P_in, HW, g_T - s0, cur_path, s0, nodes)) return 1;
    }
    if (s0 >= g_alpha_h0) return 0;

    /* Upper bound on H1: we only care if alpha(P_in cap H1) < T - min(alpha_h0, ...) */
    int max_h0_total = g_alpha_h0;
    int ub1 = g_alpha_h1;
    if (s0 >= 3) {
        /* If ub1 < T - alpha_h0 => instant prune; tighter ub1 also raises min_take0 = T - s0 - ub1. */
        int probe = g_T - g_need0 - 1;
        if (probe > g_alpha_h1 - 1) probe = g_alpha_h1 - 1;
        if (probe >= 1) {
            int h1_cc = half_cc_ub(P_in, HW, probe);
            if (h1_cc <= probe) ub1 = h1_cc;
        }
    }
    if (max_h0_total + ub1 < g_T) return 0;

    /* Minimum number of ADDITIONAL vertices we must pick from P_in cap H0 (Case B: >= 1) */
    int min_take0 = g_need0 - s0;
    if (min_take0 < 1) min_take0 = 1;
    int need_from_t = g_T - s0 - ub1;
    if (need_from_t > min_take0) min_take0 = need_from_t;
    if (s0 + min_take0 > g_alpha_h0) return 0;

    int verts[HALF], cols[HALF], cnt = 0;
    int k0 = color_half_mcs(P_in, 0, min_take0, verts, cols, &cnt);
    if (k0 < min_take0) return 0;

    int r0 = s0 + k0;
    if (r0 > g_alpha_h0) r0 = g_alpha_h0;
    if (r0 + ub1 < g_T) return 0;

    /* Joint clique cover across H0 U H1 when close */
    if (s0 >= 4 && r0 + ub1 <= g_T + 2) {
        if (full_cc_lt(P_in, g_T - s0)) return 0;
    }

    u64 P[W];
    memcpy(P, P_in, sizeof(P));

    for (int i = cnt - 1; i >= 0; i--) {
        int c = cols[i];
        if (c < min_take0) return 0;
        int v = verts[i];
        P[v >> 6] ^= (1ULL << (v & 63));

        u64 Pnext[W];
        for (int w = 0; w < W; w++) Pnext[w] = P[w] & nonadj[v][w];
        cur_path[s0] = v;
        if (bbmc_phase1(Pnext, s0 + 1, cur_path, nodes)) return 1;
    }
    return 0;
}

typedef struct {
    u64 P[W];
    int s0;
    int path[4];
} Job;

typedef struct {
    Job *jobs;
    int njobs;
    int *next_idx;
    u64 nodes;
} WArg;

static void *wfn(void *arg) {
    WArg *wa = (WArg *)arg;
    u64 nodes = 0;
    int cur_path[64];
    while (1) {
        if (__atomic_load_n(&g_found, __ATOMIC_RELAXED)) break;
        int idx = __atomic_fetch_add(wa->next_idx, 1, __ATOMIC_SEQ_CST);
        if (idx >= wa->njobs) break;
        memcpy(cur_path, wa->jobs[idx].path, (size_t)wa->jobs[idx].s0 * sizeof(int));
        bbmc_phase1(wa->jobs[idx].P, wa->jobs[idx].s0, cur_path, &nodes);
    }
    wa->nodes = nodes;
    return NULL;
}

/* Dead-simple unpruned brute-force max independent set with |I cap H0| >= need0 on small subgraphs */
static int bf_best_with_need0(const int *vs, int n, int need0) {
    int best = 0;
    /* Recursive via explicit stack: n <= 32 */
    int adj_m[32];
    int is_h0[32];
    for (int i = 0; i < n; i++) {
        int m = 0;
        for (int j = 0; j < n; j++) {
            if (i != j && get_bit(adj[vs[i]], vs[j])) m |= (1 << j);
        }
        adj_m[i] = m;
        is_h0[i] = (vs[i] < HALF) ? 1 : 0;
    }
    int h0_mask = 0;
    for (int i = 0; i < n; i++) if (is_h0[i]) h0_mask |= (1 << i);
    /* DFS over subsets */
    int stk_idx[40], stk_cand[40], stk_s0[40], stk_tot[40];
    int sp = 0;
    stk_idx[0] = 0;
    stk_cand[0] = (n == 32) ? -1 : ((1 << n) - 1);
    stk_s0[0] = 0;
    stk_tot[0] = 0;
    sp = 1;
    while (sp > 0) {
        sp--;
        int idx = stk_idx[sp];
        int cand = stk_cand[sp];
        int s0 = stk_s0[sp];
        int tot = stk_tot[sp];
        if (s0 >= need0 && tot > best) best = tot;
        if (tot + __builtin_popcount((unsigned)cand) <= best) continue;
        if (s0 + __builtin_popcount((unsigned)(cand & h0_mask)) < need0) continue;
        while (cand) {
            int i = __builtin_ctz((unsigned)cand);
            cand ^= (1 << i);
            /* Branch take i */
            stk_idx[sp] = i + 1;
            stk_cand[sp] = cand & ~adj_m[i];
            stk_s0[sp] = s0 + is_h0[i];
            stk_tot[sp] = tot + 1;
            sp++;
            if (tot + __builtin_popcount((unsigned)cand) <= best) break;
            if (s0 + __builtin_popcount((unsigned)(cand & h0_mask)) < need0) break;
        }
        (void)idx;
    }
    return best;
}

static int run_positive_controls(void) {
    int saved_verify = g_verify_cliques;
    g_verify_cliques = 1; /* Always assert every clique is valid during controls! */

    /* 1. Fuzz 200 random induced subgraphs of size 24..30 against brute force */
    uint64_t rng = 0x20261202deadbeefULL;
    int fuzz_trials = 200;
    int fuzz_disagree = 0;
    for (int tr = 0; tr < fuzz_trials; tr++) {
        int m = 24 + (int)(rng % 7);
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        int vs[32];
        u64 subP[W];
        memset(subP, 0, sizeof(subP));
        int cnt = 0;
        while (cnt < m) {
            rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
            int v = (int)((rng >> 33) & 1023);
            if (!get_bit(subP, v)) {
                set_bit(subP, v);
                vs[cnt++] = v;
            }
        }
        int need0 = 2 + (tr % 4);
        int bf = bf_best_with_need0(vs, m, need0);
        if (bf < need0) continue;

        /* Test T = bf (must find!) */
        g_T = bf;
        g_need0 = need0;
        g_alpha_h0 = 16;
        g_alpha_h1 = 16;
        g_found = 0;
        int path[64];
        u64 nodes = 0;
        int r_yes = bbmc_phase1(subP, 0, path, &nodes);
        int sol_ok = (r_yes == 1 && g_found == 1 && g_sol_len == bf);
        if (sol_ok) {
            int c_h0 = 0;
            for (int a = 0; a < g_sol_len; a++) {
                if (g_sol[a] < HALF) c_h0++;
                if (!get_bit(subP, g_sol[a])) sol_ok = 0;
                for (int b = a + 1; b < g_sol_len; b++) {
                    if (g_sol[a] == g_sol[b] || get_bit(adj[g_sol[a]], g_sol[b])) sol_ok = 0;
                }
            }
            if (c_h0 < need0) sol_ok = 0;
        }
        /* Test T = bf + 1 (must reject!) */
        g_T = bf + 1;
        g_need0 = need0;
        g_found = 0;
        int r_no = bbmc_phase1(subP, 0, path, &nodes);
        if (!sol_ok || r_no != 0) fuzz_disagree++;
    }

    /* 2. Hidden seed_ball26 positive control inside 250-vertex subgraph of real n=10 ball graph */
    const char *seed26[26] = {
        "0000000000","0000000111","0000111010","0001100010","0001111111","0010001100",
        "0011010111","0011110000","0100001010","0100110110","0101001111","0101010000",
        "0111001001","0111111010","1000100100","1001011110","1001110011","1011001010",
        "1100000110","1100110000","1101010101","1110000000","1110001111","1111011100",
        "1111100010","1111111111"
    };
    u64 hiddenP[W];
    memset(hiddenP, 0, sizeof(hiddenP));
    int hcnt = 0;
    for (int i = 0; i < 26; i++) {
        int oi = 0;
        for (int b = 0; b < 10; b++) oi = (oi << 1) | (seed26[i][b] - '0');
        int pi = orig_to_perm[oi];
        set_bit(hiddenP, pi);
        hcnt++;
    }
    while (hcnt < 250) {
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        int v = (int)((rng >> 33) & 1023);
        if (!get_bit(hiddenP, v)) { set_bit(hiddenP, v); hcnt++; }
    }
    int path[64];
    u64 n26 = 0, n27 = 0;
    g_T = 26; g_need0 = 13; g_alpha_h0 = 16; g_alpha_h1 = 16; g_found = 0;
    int found26 = bbmc_phase1(hiddenP, 0, path, &n26);
    int sol26_ok = (found26 == 1 && g_sol_len == 26);
    if (sol26_ok) {
        for (int a = 0; a < 26; a++) {
            int oa = perm_to_orig[g_sol[a]];
            for (int b = a + 1; b < 26; b++) {
                int ob = perm_to_orig[g_sol[b]];
                if (oa == ob || get_bit(orig_adj[oa], ob)) sol26_ok = 0;
            }
        }
    }
    g_T = 27; g_need0 = 14; g_alpha_h0 = 16; g_alpha_h1 = 16; g_found = 0;
    int found27 = bbmc_phase1(hiddenP, 0, path, &n27);

    printf("{\n");
    printf("  \"fuzz_subgraphs_tested\": %d, \"fuzz_disagreements\": %d,\n", fuzz_trials, fuzz_disagree);
    printf("  \"hidden_seed26_in_250v_found_26\": %s, \"hidden_seed26_valid\": %s, \"nodes_26\": %llu,\n",
           found26 ? "true" : "false", sol26_ok ? "true" : "false", (unsigned long long)n26);
    printf("  \"hidden_seed26_in_250v_rejects_27\": %s, \"nodes_27\": %llu,\n",
           found27 ? "false" : "true", (unsigned long long)n27);
    printf("  \"verify_cliques_assertions\": true, \"ALL_CONTROLS_OK\": %s\n",
           (fuzz_disagree == 0 && sol26_ok && !found27) ? "true" : "false");
    printf("}\n");

    g_verify_cliques = saved_verify;
    return (fuzz_disagree == 0 && sol26_ok && !found27) ? 0 : 1;
}

int main(int argc, char **argv) {
    int nthreads = 2;
    int test_controls = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--T") && i + 1 < argc) g_T = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--verify-cliques")) g_verify_cliques = 1;
        else if (!strcmp(argv[i], "--test-controls")) test_controls = 1;
    }
    if (nthreads > 2) nthreads = 2;
    g_need0 = (g_T + 1) / 2;

    double t0 = now_sec();
    build_ball_graph();
    int edges = 0;
    u64 ghash = graph_fnv1a(&edges);
    int aut = verify_complement_automorphism();
    if (!aut) { fprintf(stderr, "complement automorphism failed\n"); return 2; }
    build_ordered_graph();
    double t1 = now_sec();

    if (test_controls) {
        return run_positive_controls();
    }

    /* Independently certify alpha(H0) and alpha(H1) from scratch */
    u64 P_h0[W], P_h1[W];
    memset(P_h0, 0, sizeof(P_h0));
    memset(P_h1, 0, sizeof(P_h1));
    for (int w = 0; w < HW; w++) { P_h0[w] = ~0ULL; P_h1[HW + w] = ~0ULL; }
    int tmp_path[64];
    u64 n_h0_16 = 0, n_h0_17 = 0, n_h1_17 = 0;
    g_found = 0;
    int has_h0_16 = bbmc_single_half(P_h0, 0, 16, tmp_path, 0, &n_h0_16);
    g_found = 0;
    int has_h0_17 = bbmc_single_half(P_h0, 0, 17, tmp_path, 0, &n_h0_17);
    g_found = 0;
    int has_h1_17 = bbmc_single_half(P_h1, HW, 17, tmp_path, 0, &n_h1_17);
    if (!has_h0_16 || has_h0_17 || has_h1_17) {
        fprintf(stderr, "Unexpected alpha(H0)/alpha(H1): %d %d %d\n", has_h0_16, has_h0_17, has_h1_17);
        return 3;
    }
    g_alpha_h0 = 16;
    g_alpha_h1 = 16;
    g_found = 0;
    double t2 = now_sec();

    /* Split at root (depth 1 in H0) into jobs for <= 2 threads */
    u64 rootP[W];
    for (int w = 0; w < W; w++) rootP[w] = ~0ULL;
    int verts[HALF], cols[HALF], cnt = 0;
    int min_root = g_need0;
    if (g_T - g_alpha_h1 > min_root) min_root = g_T - g_alpha_h1;
    color_half_mcs(rootP, 0, min_root, verts, cols, &cnt);

    Job *jobs = (Job *)malloc((size_t)HALF * sizeof(Job));
    int njobs = 0;
    u64 P[W];
    memcpy(P, rootP, sizeof(P));
    for (int i = cnt - 1; i >= 0; i--) {
        if (cols[i] < min_root) break;
        int v = verts[i];
        P[v >> 6] ^= (1ULL << (v & 63));
        for (int w = 0; w < W; w++) jobs[njobs].P[w] = P[w] & nonadj[v][w];
        jobs[njobs].s0 = 1;
        jobs[njobs].path[0] = v;
        njobs++;
    }

    int next_idx = 0;
    pthread_t th[2];
    WArg wa[2];
    for (int t = 0; t < nthreads; t++) {
        wa[t].jobs = jobs;
        wa[t].njobs = njobs;
        wa[t].next_idx = &next_idx;
        wa[t].nodes = 0;
        pthread_create(&th[t], NULL, wfn, &wa[t]);
    }
    u64 total_nodes = 1;
    for (int t = 0; t < nthreads; t++) {
        pthread_join(th[t], NULL);
        total_nodes += wa[t].nodes;
    }
    double t3 = now_sec();

    int sol_ok = 1;
    if (g_found) {
        if (g_sol_len != g_T) sol_ok = 0;
        for (int a = 0; a < g_sol_len; a++) {
            int oa = perm_to_orig[g_sol[a]];
            for (int b = a + 1; b < g_sol_len; b++) {
                int ob = perm_to_orig[g_sol[b]];
                if (oa == ob || get_bit(orig_adj[oa], ob)) sol_ok = 0;
            }
        }
    }

    printf("{\n");
    printf("  \"solver\": \"bbmc_certify_n10 (Tomita MCS clique-cover + re-coloring)\",\n");
    printf("  \"graph\": \"ball\", \"n\": 10, \"T\": %d, \"need0\": %d,\n", g_T, g_need0);
    printf("  \"conflict_edges\": %d, \"graph_fnv1a\": \"%016llx\", \"complement_automorphism\": true,\n",
           edges, (unsigned long long)ghash);
    printf("  \"alpha_H0_certified\": %d, \"alpha_H1_certified\": %d, \"nodes_H0_17\": %llu, \"nodes_H1_17\": %llu,\n",
           g_alpha_h0, g_alpha_h1, (unsigned long long)n_h0_17, (unsigned long long)n_h1_17);
    printf("  \"verify_cliques_assertions\": %s,\n", g_verify_cliques ? "true" : "false");
    printf("  \"root_jobs\": %d, \"exists_code_of_size_T\": %s, \"complete\": true,\n",
           njobs, g_found ? "true" : "false");
    printf("  \"certified_upper_bound\": %d,\n", g_found ? -1 : g_T - 1);
    printf("  \"solution_verified_in_orig_graph\": %s,\n", g_found ? (sol_ok ? "true" : "false") : "null");
    if (g_found) {
        printf("  \"solution\": [");
        for (int a = 0; a < g_sol_len; a++) {
            int oa = perm_to_orig[g_sol[a]];
            char buf[16];
            for (int bit = 0; bit < N_BITS; bit++) buf[bit] = ((oa >> (N_BITS - 1 - bit)) & 1) ? '1' : '0';
            buf[N_BITS] = '\0';
            printf("\"%s\"%s", buf, (a + 1 < g_sol_len) ? ", " : "");
        }
        printf("],\n");
    }
    printf("  \"total_nodes\": %llu, \"threads\": %d,\n", (unsigned long long)total_nodes, nthreads);
    printf("  \"sec_setup\": %.3f, \"sec_alpha_halves\": %.3f, \"sec_search\": %.3f, \"sec_total\": %.3f\n",
           t1 - t0, t2 - t1, t3 - t2, t3 - t0);
    printf("}\n");

    free(jobs);
    return 0;
}
