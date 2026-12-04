/*
 * referee_mcs_sl_n10.c — Independent minimal C99 Tomita MCS certifier for:
 *   1. Exact graph construction of G_CF(2,n,1) (d_L <= 4), G_ball(2,n,1) (B_1 overlap),
 *      and G_SL(2,n,1) (d_SL <= 2) from textbook Wagner-Fischer DP & explicit 1-edit windows.
 *   2. Zero-symmetry certification of A_CF(2,n,1) for n=6..10 (and h<=2,3 at n=10)
 *      and alpha_SL(2,n,1) for n=6..9.
 *   3. Pure Tomita MCS clique-cover + single-swap re-coloring + verified S_2 bit-complement
 *      half-split (|C cap H_0| >= ceil(T/2)) certification of T=28 on G_SL(2,10,1)
 *      (ZERO dyadic subcube tables, ZERO shared code with sl_n10_certify.c).
 */
#define _POSIX_C_SOURCE 200809L
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 1024
#define WORDS 16
#define HWORDS 8

typedef uint64_t u64;

static double mono_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static inline void bset(u64 *a, int i) { a[i >> 6] |= (1ULL << (i & 63)); }
static inline int bget(const u64 *a, int i) { return (int)((a[i >> 6] >> (i & 63)) & 1ULL); }

/* Textbook Wagner-Fischer DP for Levenshtein d_L(u,v) and directed prefix min
 * dir_sl(u,v) = min_{0<=j<=n} d_L(u, v[:j]); then d_SL(u,v) = min(dir_sl(u,v), dir_sl(v,u)). */
static void textbook_dp(int u, int v, int n, int *out_dl, int *out_dir_uv) {
    int su[12], sv[12], D[12][12];
    for (int k = 0; k < n; k++) {
        su[k] = (u >> (n - 1 - k)) & 1;
        sv[k] = (v >> (n - 1 - k)) & 1;
    }
    for (int i = 0; i <= n; i++) D[i][0] = i;
    for (int j = 0; j <= n; j++) D[0][j] = j;
    for (int i = 1; i <= n; i++) {
        for (int j = 1; j <= n; j++) {
            int c_sub = D[i - 1][j - 1] + (su[i - 1] != sv[j - 1]);
            int c_del = D[i - 1][j] + 1;
            int c_ins = D[i][j - 1] + 1;
            int m = (c_sub < c_del) ? c_sub : c_del;
            D[i][j] = (m < c_ins) ? m : c_ins;
        }
    }
    *out_dl = D[n][n];
    int best = D[n][0];
    for (int j = 1; j <= n; j++) {
        if (D[n][j] < best) best = D[n][j];
    }
    *out_dir_uv = best;
}

/* Explicit string-based B_1(w) generator on {0,1}^n (no bit-twiddling shortcuts). */
static void build_b1_mask(int w, int n, u64 *mask_out) {
    int nw = (1 << n) > 64 ? ((1 << n) >> 6) : 1;
    memset(mask_out, 0, (size_t)nw * sizeof(u64));
    int bits[12];
    for (int i = 0; i < n; i++) bits[i] = (w >> (n - 1 - i)) & 1;

    /* 0 edits */
    bset(mask_out, w);
    /* 1 substitution */
    for (int pos = 0; pos < n; pos++) {
        int val = 0;
        for (int i = 0; i < n; i++) val = (val << 1) | (i == pos ? (1 - bits[i]) : bits[i]);
        bset(mask_out, val);
    }
    /* 1 deletion at pos + 1 right-context bit c in {0, 1} */
    for (int pos = 0; pos < n; pos++) {
        int pref = 0;
        for (int i = 0; i < n; i++) {
            if (i != pos) pref = (pref << 1) | bits[i];
        }
        bset(mask_out, (pref << 1) | 0);
        bset(mask_out, (pref << 1) | 1);
    }
    /* 1 insertion of bit b in {0,1} before pos (0..n), truncated to first n bits */
    for (int pos = 0; pos <= n; pos++) {
        for (int ins_b = 0; ins_b <= 1; ins_b++) {
            int seq[13], k = 0;
            for (int i = 0; i < pos; i++) seq[k++] = bits[i];
            seq[k++] = ins_b;
            for (int i = pos; i < n; i++) seq[k++] = bits[i];
            int val = 0;
            for (int i = 0; i < n; i++) val = (val << 1) | seq[i];
            bset(mask_out, val);
        }
    }
}

static int build_conflict_graphs(int n, u64 g_cf[][WORDS], u64 g_ball[][WORDS], u64 g_sl[][WORDS]) {
    int N = 1 << n;
    int nw = (N + 63) >> 6;
    for (int i = 0; i < N; i++) {
        memset(g_cf[i], 0, (size_t)nw * sizeof(u64));
        memset(g_ball[i], 0, (size_t)nw * sizeof(u64));
        memset(g_sl[i], 0, (size_t)nw * sizeof(u64));
    }
    static u64 b1[MAXN][WORDS];
    for (int i = 0; i < N; i++) build_b1_mask(i, n, b1[i]);

    for (int u = 0; u < N; u++) {
        for (int v = u + 1; v < N; v++) {
            int dl_uv, dir_uv, dl_vu, dir_vu;
            textbook_dp(u, v, n, &dl_uv, &dir_uv);
            textbook_dp(v, u, n, &dl_vu, &dir_vu);
            if (dl_uv != dl_vu) return -1; /* sanity: d_L symmetry */
            int dsl = (dir_uv < dir_vu) ? dir_uv : dir_vu;
            if (dl_uv <= 4) { bset(g_cf[u], v); bset(g_cf[v], u); }
            if (dsl <= 2) { bset(g_sl[u], v); bset(g_sl[v], u); }
            int overlap = 0;
            for (int w = 0; w < nw; w++) {
                if (b1[u][w] & b1[v][w]) { overlap = 1; break; }
            }
            if (overlap) { bset(g_ball[u], v); bset(g_ball[v], u); }
        }
    }
    return 0;
}

static u64 fnv1a_graph(const u64 g[][WORDS], int N, int *edges_out) {
    int nw = (N + 63) >> 6;
    u64 h = 14695981039346656037ULL;
    int deg_sum = 0;
    for (int i = 0; i < N; i++) {
        for (int w = 0; w < nw; w++) {
            deg_sum += __builtin_popcountll(g[i][w]);
            h = (h ^ g[i][w]) * 1099511628211ULL;
        }
    }
    *edges_out = deg_sum / 2;
    return h;
}

static int max_run_len(int u, int n) {
    int best = 1, cur = 1, prev = (u >> (n - 1)) & 1;
    for (int i = 1; i < n; i++) {
        int b = (u >> (n - 1 - i)) & 1;
        if (b == prev) { if (++cur > best) best = cur; }
        else { prev = b; cur = 1; }
    }
    return best;
}

/* Unified Tomita MCS clique-cover + single-swap re-coloring routine.
 * Given bitset U[0..nw-1] over words [w_off .. w_off + nw - 1] of graph (adj, nonadj):
 *   - Attempts to cover U with at most (min_need - 1) cliques (capped at 32).
 *   - If U is completely covered, returns 0 (proving alpha(G[U]) < min_need) and sets *out_k = cliques used.
 *   - Otherwise, if branch_v != NULL, colors remaining vertices into cliques k+1, k+2, ...
 *     and returns the count of branchable vertices (with *out_k = total cliques). */
static int g_assert_cliques = 0;

static void check_cliques(const u64 adj[][WORDS], u64 C[][WORDS], int k, int w_off, int nw) {
    for (int c = 0; c < k; c++) {
        int vs[128], m = 0;
        for (int w = 0; w < nw; w++) {
            u64 x = C[c][w];
            while (x) {
                int b = __builtin_ctzll(x);
                vs[m++] = ((w_off + w) << 6) | b;
                x &= x - 1;
            }
        }
        for (int i = 0; i < m; i++)
            for (int j = i + 1; j < m; j++)
                if (!bget(adj[vs[i]], vs[j])) {
                    fprintf(stderr, "REFEREE FATAL: invalid clique (%d, %d)\n", vs[i], vs[j]);
                    abort();
                }
    }
}

static int mcs_color(const u64 adj[][WORDS], const u64 nonadj[][WORDS],
                     const u64 *U, int w_off, int nw, int min_need,
                     int *branch_v, int *branch_col, int *out_k) {
    int cap = min_need - 1;
    if (cap < 0) cap = 0;
    if (cap > 32) cap = 32;

    u64 rem[WORDS];
    int fw = nw;
    for (int w = 0; w < nw; w++) {
        rem[w] = U[w];
        if (rem[w] && fw == nw) fw = w;
    }
    if (fw == nw) { if (out_k) *out_k = 0; return 0; }

    u64 C[32][WORDS];
    int k = 0;
    while (k < cap && fw < nw) {
        memset(C[k], 0, (size_t)nw * sizeof(u64));
        int b = __builtin_ctzll(rem[fw]);
        int v = ((w_off + fw) << 6) | b;
        rem[fw] ^= (1ULL << b);
        C[k][fw] |= (1ULL << b);

        u64 cand[WORDS];
        int any = 0;
        for (int w = fw; w < nw; w++) {
            cand[w] = rem[w] & adj[v][w_off + w];
            if (cand[w]) any = 1;
        }
        while (any) {
            int cw = fw;
            while (!cand[cw]) cw++;
            int cb = __builtin_ctzll(cand[cw]);
            int u = ((w_off + cw) << 6) | cb;
            rem[cw] ^= (1ULL << cb);
            cand[cw] ^= (1ULL << cb);
            C[k][cw] |= (1ULL << cb);
            any = 0;
            for (int w = cw; w < nw; w++) {
                cand[w] &= adj[u][w_off + w];
                if (cand[w]) any = 1;
            }
        }
        k++;
        while (fw < nw && !rem[fw]) fw++;
    }
    if (fw == nw) {
        if (g_assert_cliques) check_cliques(adj, C, k, w_off, nw);
        if (out_k) *out_k = k;
        return 0;
    }

    if (cap >= 2) {
        for (int rw = fw; rw < nw; rw++) {
            u64 mask = rem[rw];
            while (mask) {
                int rb = __builtin_ctzll(mask);
                mask ^= (1ULL << rb);
                int v = ((w_off + rw) << 6) | rb;
                const u64 *nv = nonadj[v] + w_off;
                int done = 0;
                for (int c1 = 0; c1 < cap && !done; c1++) {
                    int nbad = 0, uw = -1, ub = -1;
                    for (int w = 0; w < nw; w++) {
                        u64 bad = C[c1][w] & nv[w];
                        if (bad) {
                            if (nbad || (bad & (bad - 1))) { nbad = 2; break; }
                            nbad = 1; uw = w; ub = __builtin_ctzll(bad);
                        }
                    }
                    if (nbad == 0) {
                        C[c1][rw] |= (1ULL << rb);
                        rem[rw] ^= (1ULL << rb);
                        done = 1;
                    } else if (nbad == 1) {
                        int u = ((w_off + uw) << 6) | ub;
                        const u64 *nu = nonadj[u] + w_off;
                        for (int c2 = 0; c2 < cap; c2++) {
                            if (c2 == c1) continue;
                            u64 conf = 0;
                            for (int w = 0; w < nw; w++) conf |= (C[c2][w] & nu[w]);
                            if (!conf) {
                                C[c1][uw] ^= (1ULL << ub);
                                C[c2][uw] |= (1ULL << ub);
                                C[c1][rw] |= (1ULL << rb);
                                rem[rw] ^= (1ULL << rb);
                                done = 1;
                                break;
                            }
                        }
                    }
                }
                if (!done && branch_v == NULL) {
                    if (out_k) *out_k = cap + 1;
                    return 1;
                }
            }
        }
        while (fw < nw && !rem[fw]) fw++;
    }
    if (g_assert_cliques) check_cliques(adj, C, k, w_off, nw);
    if (fw == nw) { if (out_k) *out_k = k; return 0; }
    if (branch_v == NULL) { if (out_k) *out_k = cap + 1; return 1; }

    int cnt = 0;
    while (fw < nw) {
        k++;
        int b = __builtin_ctzll(rem[fw]);
        int v = ((w_off + fw) << 6) | b;
        rem[fw] ^= (1ULL << b);
        branch_v[cnt] = v; branch_col[cnt] = k; cnt++;

        u64 cand[WORDS];
        int any = 0;
        for (int w = fw; w < nw; w++) {
            cand[w] = rem[w] & adj[v][w_off + w];
            if (cand[w]) any = 1;
        }
        while (any) {
            int cw = fw;
            while (!cand[cw]) cw++;
            int cb = __builtin_ctzll(cand[cw]);
            int u = ((w_off + cw) << 6) | cb;
            rem[cw] ^= (1ULL << cb);
            cand[cw] ^= (1ULL << cb);
            branch_v[cnt] = u; branch_col[cnt] = k; cnt++;
            any = 0;
            for (int w = cw; w < nw; w++) {
                cand[w] &= adj[u][w_off + w];
                if (cand[w]) any = 1;
            }
        }
        while (fw < nw && !rem[fw]) fw++;
    }
    if (out_k) *out_k = k;
    return cnt;
}

/* Zero-symmetry exact MIS solver on an arbitrary induced subgraph. */
typedef struct {
    int m, nw;
    int p2o[MAXN];
    u64 adj[MAXN][WORDS];
    u64 nonadj[MAXN][WORDS];
    int best;
    int best_sol[64], cur_sol[64];
    u64 nodes;
} PlainMCS;

static void pmcs_dfs(PlainMCS *S, const u64 *P_in, int d) {
    S->nodes++;
    int need = S->best + 1 - d;
    if (need <= 0) {
        S->best = d;
        memcpy(S->best_sol, S->cur_sol, (size_t)d * sizeof(int));
        return;
    }
    int pop = 0;
    for (int w = 0; w < S->nw; w++) pop += __builtin_popcountll(P_in[w]);
    if (pop < need) return;

    int bv[MAXN], bc[MAXN], tot_k = 0;
    int cnt = mcs_color(S->adj, S->nonadj, P_in, 0, S->nw, need, bv, bc, &tot_k);
    if (cnt == 0) return;

    u64 P[WORDS];
    memcpy(P, P_in, (size_t)S->nw * sizeof(u64));
    for (int i = cnt - 1; i >= 0; i--) {
        if (d + bc[i] <= S->best) return;
        int v = bv[i];
        P[v >> 6] ^= (1ULL << (v & 63));
        S->cur_sol[d] = v;
        if (d + 1 > S->best) {
            S->best = d + 1;
            memcpy(S->best_sol, S->cur_sol, (size_t)(d + 1) * sizeof(int));
        }
        u64 Pnxt[WORDS];
        int any = 0;
        for (int w = 0; w < S->nw; w++) {
            Pnxt[w] = P[w] & S->nonadj[v][w];
            if (Pnxt[w]) any = 1;
        }
        if (any) pmcs_dfs(S, Pnxt, d + 1);
    }
}

static int solve_exact_mis(PlainMCS *S, const u64 orig_g[][WORDS], const int *verts, int m, int *sol_out) {
    S->m = m;
    S->nw = (m + 63) >> 6;
    int used[MAXN], deg[MAXN];
    memset(used, 0, (size_t)m * sizeof(int));
    for (int i = 0; i < m; i++) {
        int d = 0;
        for (int j = 0; j < m; j++) if (i != j && bget(orig_g[verts[i]], verts[j])) d++;
        deg[i] = d;
    }
    for (int pos = m - 1; pos >= 0; pos--) {
        int bi = -1, bd = -1;
        for (int i = 0; i < m; i++) if (!used[i] && deg[i] > bd) { bd = deg[i]; bi = i; }
        used[bi] = 1;
        S->p2o[pos] = verts[bi];
        for (int i = 0; i < m; i++) if (!used[i] && bget(orig_g[verts[bi]], verts[i])) deg[i]--;
    }
    for (int i = 0; i < m; i++) {
        memset(S->adj[i], 0, (size_t)S->nw * sizeof(u64));
        memset(S->nonadj[i], 0, (size_t)S->nw * sizeof(u64));
        int oi = S->p2o[i];
        for (int j = 0; j < m; j++) {
            if (i == j) continue;
            if (bget(orig_g[oi], S->p2o[j])) bset(S->adj[i], j);
            else bset(S->nonadj[i], j);
        }
    }
    S->best = 0;
    S->nodes = 0;
    u64 root[WORDS];
    memset(root, 0, sizeof(root));
    for (int i = 0; i < m; i++) bset(root, i);
    if (m > 0) pmcs_dfs(S, root, 0);
    if (sol_out) {
        for (int i = 0; i < S->best; i++) sol_out[i] = S->p2o[S->best_sol[i]];
    }
    return S->best;
}

/* -------------------------------------------------------------------------
 * Independent Pure-MCS Half-Split Decision Solver on G_SL(2,10,1)
 * ------------------------------------------------------------------------- */
static u64 g10_adj[MAXN][WORDS];
static u64 g10_nonadj[MAXN][WORDS];
static int g10_p2o[MAXN], g10_o2p[MAXN];
static int g_cap_h0 = 16, g_cap_h1 = 16;
static int g_hit = 0;
static int g_hit_sol[64], g_hit_len = 0;

static void prepare_n10_permuted(const u64 raw_sl[][WORDS]) {
    for (int half = 0; half < 2; half++) {
        int base = half * 512;
        int used[512], deg[512];
        memset(used, 0, sizeof(used));
        for (int i = 0; i < 512; i++) {
            int d = 0;
            for (int j = 0; j < 512; j++) if (i != j && bget(raw_sl[base + i], base + j)) d++;
            deg[i] = d;
        }
        for (int pos = 511; pos >= 0; pos--) {
            int bi = -1, bd = -1;
            for (int i = 0; i < 512; i++) if (!used[i] && deg[i] > bd) { bd = deg[i]; bi = i; }
            used[bi] = 1;
            g10_p2o[base + pos] = base + bi;
            g10_o2p[base + bi] = base + pos;
            for (int i = 0; i < 512; i++) if (!used[i] && bget(raw_sl[base + bi], base + i)) deg[i]--;
        }
    }
    memset(g10_adj, 0, sizeof(g10_adj));
    memset(g10_nonadj, 0, sizeof(g10_nonadj));
    for (int i = 0; i < MAXN; i++) {
        int oi = g10_p2o[i];
        for (int j = 0; j < MAXN; j++) {
            if (i == j) continue;
            if (bget(raw_sl[oi], g10_p2o[j])) bset(g10_adj[i], j);
            else bset(g10_nonadj[i], j);
        }
    }
}

static int search_h1_only(const u64 *U_h1, int need, int *path, int plen, u64 *nodes) {
    (*nodes)++;
    if (need <= 0) {
        if (!__atomic_exchange_n(&g_hit, 1, __ATOMIC_SEQ_CST)) {
            g_hit_len = plen;
            memcpy(g_hit_sol, path, (size_t)plen * sizeof(int));
        }
        return 1;
    }
    if (__atomic_load_n(&g_hit, __ATOMIC_RELAXED)) return 0;

    int pop = 0;
    for (int w = 0; w < HWORDS; w++) pop += __builtin_popcountll(U_h1[w]);
    if (pop < need) return 0;

    int bv[512], bc[512], tot_k = 0;
    int cnt = mcs_color(g10_adj, g10_nonadj, U_h1, HWORDS, HWORDS, need, bv, bc, &tot_k);
    if (cnt == 0) return 0;

    u64 P[HWORDS];
    memcpy(P, U_h1, sizeof(P));
    for (int i = cnt - 1; i >= 0; i--) {
        if (bc[i] < need) return 0;
        int v = bv[i];
        int rel = v - 512;
        P[rel >> 6] ^= (1ULL << (rel & 63));
        path[plen] = v;
        if (need == 1) {
            if (!__atomic_exchange_n(&g_hit, 1, __ATOMIC_SEQ_CST)) {
                g_hit_len = plen + 1;
                memcpy(g_hit_sol, path, (size_t)(plen + 1) * sizeof(int));
            }
            return 1;
        }
        u64 Pnxt[HWORDS];
        int any = 0;
        for (int w = 0; w < HWORDS; w++) {
            Pnxt[w] = P[w] & g10_nonadj[v][HWORDS + w];
            if (Pnxt[w]) any = 1;
        }
        if (any && search_h1_only(Pnxt, need - 1, path, plen + 1, nodes)) return 1;
    }
    return 0;
}

static int search_h0_split(const u64 *P_in, int s0, int T, int need0, int *path, u64 *nodes) {
    (*nodes)++;
    if (__atomic_load_n(&g_hit, __ATOMIC_RELAXED)) return 0;

    int pop1 = 0;
    for (int w = 0; w < HWORDS; w++) pop1 += __builtin_popcountll(P_in[HWORDS + w]);
    int ub1 = (pop1 < g_cap_h1) ? pop1 : g_cap_h1;

    /* Case A: stop adding vertices in H0 (valid iff s0 >= need0) */
    if (s0 >= need0 && s0 + ub1 >= T) {
        if (search_h1_only(P_in + HWORDS, T - s0, path, s0, nodes)) return 1;
    }

    /* Case B: pick >= 1 additional vertex from P_in cap H0 */
    if (s0 >= g_cap_h0 || g_cap_h0 + ub1 < T) return 0;

    int pop0 = 0;
    for (int w = 0; w < HWORDS; w++) pop0 += __builtin_popcountll(P_in[w]);
    int max_add0 = g_cap_h0 - s0;
    if (pop0 < max_add0) max_add0 = pop0;

    /* Probe H1 clique cover when s0 >= 2 */
    if (s0 >= 2) {
        int probe = T - need0 - 1;
        int alt = T - (s0 + max_add0) - 1;
        if (alt > probe) probe = alt;
        if (probe >= ub1) probe = ub1 - 1;
        if (probe >= 1) {
            int k1 = 0;
            if (mcs_color(g10_adj, g10_nonadj, P_in + HWORDS, HWORDS, HWORDS, probe + 1, NULL, NULL, &k1) == 0) {
                ub1 = k1;
            }
        }
    }
    if (g_cap_h0 + ub1 < T) return 0;

    int min_a0 = need0 - s0;
    if (min_a0 < 1) min_a0 = 1;
    if (T - s0 - ub1 > min_a0) min_a0 = T - s0 - ub1;
    if (max_add0 < min_a0) return 0;

    int bv[512], bc[512], k0 = 0;
    int cnt = mcs_color(g10_adj, g10_nonadj, P_in, 0, HWORDS, min_a0, bv, bc, &k0);
    if (cnt == 0) return 0;

    int r0 = s0 + k0;
    if (r0 > g_cap_h0) r0 = g_cap_h0;
    if (r0 + ub1 < T) return 0;

    if (s0 >= 2 && T - r0 - 1 >= 1 && T - r0 - 1 < ub1) {
        int p2 = T - r0 - 1, k1b = 0;
        if (mcs_color(g10_adj, g10_nonadj, P_in + HWORDS, HWORDS, HWORDS, p2 + 1, NULL, NULL, &k1b) == 0) {
            ub1 = k1b;
            if (r0 + ub1 < T) return 0;
            if (T - s0 - ub1 > min_a0) {
                min_a0 = T - s0 - ub1;
                if (k0 < min_a0) return 0;
            }
        }
    }

    /* Joint clique cover across H0 U H1 */
    if (s0 >= 3 && r0 + ub1 <= T + 3) {
        if (mcs_color(g10_adj, g10_nonadj, P_in, 0, WORDS, T - s0, NULL, NULL, NULL) == 0) return 0;
    }

    u64 P[WORDS];
    memcpy(P, P_in, sizeof(P));
    for (int i = cnt - 1; i >= 0; i--) {
        if (bc[i] < min_a0) return 0;
        int v = bv[i];
        P[v >> 6] ^= (1ULL << (v & 63));
        u64 Pnxt[WORDS];
        for (int w = 0; w < WORDS; w++) Pnxt[w] = P[w] & g10_nonadj[v][w];
        path[s0] = v;
        if (search_h0_split(Pnxt, s0 + 1, T, need0, path, nodes)) return 1;
    }
    return 0;
}

typedef struct {
    u64 P[WORDS];
    int s0;
    int path[2];
} SubJob;

typedef struct {
    SubJob *jobs;
    int njobs;
    int *cursor;
    int T, need0;
    u64 nodes;
} ThreadCtx;

static void *worker_entry(void *arg) {
    ThreadCtx *tc = (ThreadCtx *)arg;
    u64 local_nodes = 0;
    int path[64];
    for (;;) {
        if (__atomic_load_n(&g_hit, __ATOMIC_RELAXED)) break;
        int idx = __atomic_fetch_add(tc->cursor, 1, __ATOMIC_SEQ_CST);
        if (idx >= tc->njobs) break;
        path[0] = tc->jobs[idx].path[0];
        path[1] = tc->jobs[idx].path[1];
        search_h0_split(tc->jobs[idx].P, tc->jobs[idx].s0, tc->T, tc->need0, path, &local_nodes);
    }
    tc->nodes = local_nodes;
    return NULL;
}

/* Brute-force oracle on <= 30-vertex subgraphs for adversarial fuzz testing */
static int bf_oracle(const int *vs, int m, int need0) {
    uint32_t adj_m[30], h0_mask = 0;
    for (int i = 0; i < m; i++) {
        uint32_t row = 0;
        for (int j = 0; j < m; j++) if (i != j && bget(g10_adj[vs[i]], vs[j])) row |= (1U << j);
        adj_m[i] = row;
        if (vs[i] < 512) h0_mask |= (1U << i);
    }
    int best = 0;
    uint32_t st_c[32];
    int st_s0[32], st_sz[32], sp = 0;
    st_c[0] = (1U << m) - 1U; st_s0[0] = 0; st_sz[0] = 0; sp = 1;
    while (sp > 0) {
        sp--;
        uint32_t c = st_c[sp];
        int s0 = st_s0[sp], sz = st_sz[sp];
        if (s0 >= need0 && sz > best) best = sz;
        if (sz + __builtin_popcount(c) <= best) continue;
        if (s0 + __builtin_popcount(c & h0_mask) < need0) continue;
        while (c) {
            int i = __builtin_ctz(c);
            c ^= (1U << i);
            st_c[sp] = c & ~adj_m[i];
            st_s0[sp] = s0 + ((h0_mask >> i) & 1);
            st_sz[sp] = sz + 1;
            sp++;
            if (sz + __builtin_popcount(c) <= best) break;
            if (s0 + __builtin_popcount(c & h0_mask) < need0) break;
        }
    }
    return best;
}

static int run_controls_mode(void) {
    PlainMCS *S = (PlainMCS *)malloc(sizeof(PlainMCS));
    u64 g_cf[MAXN][WORDS], g_ball[MAXN][WORDS], g_sl[MAXN][WORDS];

    printf("{\n  \"small_n_and_task_A\": [\n");
    for (int n = 6; n <= 10; n++) {
        if (build_conflict_graphs(n, g_cf, g_ball, g_sl) != 0) return 2;
        int N = 1 << n, e_cf = 0, e_ball = 0, e_sl = 0;
        u64 h_cf = fnv1a_graph(g_cf, N, &e_cf);
        u64 h_ball = fnv1a_graph(g_ball, N, &e_ball);
        u64 h_sl = fnv1a_graph(g_sl, N, &e_sl);
        int all_v[MAXN];
        for (int i = 0; i < N; i++) all_v[i] = i;
        double t0 = mono_sec();
        int acf = solve_exact_mis(S, g_cf, all_v, N, NULL);
        u64 n_cf = S->nodes;
        double s_cf = mono_sec() - t0;

        int asl = -1;
        u64 n_sl = 0;
        double s_sl = 0.0;
        if (n <= 9) {
            double t1 = mono_sec();
            asl = solve_exact_mis(S, g_sl, all_v, N, NULL);
            n_sl = S->nodes;
            s_sl = mono_sec() - t1;
        }
        printf("    {\"n\": %d, \"cf_edges\": %d, \"cf_fnv1a\": \"%016llx\", "
               "\"ball_edges\": %d, \"ball_fnv1a\": \"%016llx\", "
               "\"sl_edges\": %d, \"sl_fnv1a\": \"%016llx\", "
               "\"A_CF\": %d, \"A_CF_nodes\": %llu, \"A_CF_sec\": %.4f",
               n, e_cf, (unsigned long long)h_cf, e_ball, (unsigned long long)h_ball,
               e_sl, (unsigned long long)h_sl, acf, (unsigned long long)n_cf, s_cf);
        if (n <= 9) {
            printf(", \"alpha_SL\": %d, \"alpha_SL_nodes\": %llu, \"alpha_SL_sec\": %.4f",
                   asl, (unsigned long long)n_sl, s_sl);
        }
        printf("}%s\n", (n < 10) ? "," : "");
    }
    printf("  ],\n  \"constrained_n10\": [\n");
    for (int h = 2; h <= 3; h++) {
        int hv[MAXN], nh = 0;
        for (int i = 0; i < 1024; i++) if (max_run_len(i, 10) <= h) hv[nh++] = i;
        int acf = solve_exact_mis(S, g_cf, hv, nh, NULL);
        u64 n_cf = S->nodes;
        printf("    {\"max_h\": %d, \"ambient\": %d, \"A_CF\": %d, \"nodes\": %llu}%s\n",
               h, nh, acf, (unsigned long long)n_cf, (h < 3) ? "," : "");
    }
    printf("  ],\n");

    /* Fuzz tests + hidden 27-word code control on n=10 */
    prepare_n10_permuted(g_sl);
    g_assert_cliques = 1;
    u64 rng = 0xfeedface20261203ULL;
    int fuzz_fail = 0;
    for (int t = 0; t < 250; t++) {
        int m = 22 + (int)(rng % 8);
        rng = rng * 6364136223846793005ULL + 1ULL;
        int vs[30], k = 0;
        u64 subP[WORDS];
        memset(subP, 0, sizeof(subP));
        while (k < m) {
            rng = rng * 6364136223846793005ULL + 1ULL;
            int v = (int)((rng >> 34) & 1023);
            if (!bget(subP, v)) { bset(subP, v); vs[k++] = v; }
        }
        int need0 = 1 + (t % 5);
        int opt = bf_oracle(vs, m, need0);
        if (opt < need0) continue;
        int path[64];
        u64 nd = 0;
        g_hit = 0;
        int ok1 = search_h0_split(subP, 0, opt, need0, path, &nd);
        g_hit = 0;
        int ok2 = search_h0_split(subP, 0, opt + 1, need0, path, &nd);
        if (ok1 != 1 || ok2 != 0) fuzz_fail++;
    }

    /* Planted 27-word code (complement of gpu_sl_T27 has 14 words in H0) inside 280 vertices */
    const int planted_c27[27] = {
        46, 48, 70, 127, 181, 200, 207, 249, 271, 313, 336, 388, 477,
        512, 570, 585, 650, 687, 758, 774, 823, 888, 920, 937, 960, 971, 1023
    };
    u64 hidP[WORDS];
    memset(hidP, 0, sizeof(hidP));
    int hsz = 0;
    for (int i = 0; i < 27; i++) {
        int pi = g10_o2p[planted_c27[i] ^ 1023];
        if (!bget(hidP, pi)) { bset(hidP, pi); hsz++; }
    }
    while (hsz < 280) {
        rng = rng * 6364136223846793005ULL + 1ULL;
        int pi = (int)((rng >> 34) & 1023);
        if (!bget(hidP, pi)) { bset(hidP, pi); hsz++; }
    }
    int path[64];
    u64 nd27 = 0, nd28 = 0;
    g_hit = 0;
    int hit27 = search_h0_split(hidP, 0, 27, 14, path, &nd27);
    g_hit = 0;
    int hit28 = search_h0_split(hidP, 0, 28, 14, path, &nd28);
    g_assert_cliques = 0;

    printf("  \"fuzz_250_failures\": %d,\n", fuzz_fail);
    printf("  \"planted_27_in_280v_hit27\": %s, \"nodes_27\": %llu,\n",
           hit27 ? "true" : "false", (unsigned long long)nd27);
    printf("  \"planted_27_in_280v_rejects28\": %s, \"nodes_28\": %llu,\n",
           hit28 ? "false" : "true", (unsigned long long)nd28);
    printf("  \"CONTROLS_OK\": %s\n}\n", (fuzz_fail == 0 && hit27 == 1 && hit28 == 0) ? "true" : "false");
    free(S);
    return (fuzz_fail == 0 && hit27 == 1 && hit28 == 0) ? 0 : 1;
}

int main(int argc, char **argv) {
    int T = 28;
    int nthreads = 8;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--controls")) return run_controls_mode();
        else if (!strcmp(argv[i], "--T") && i + 1 < argc) T = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--assert-cliques")) g_assert_cliques = 1;
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 16) nthreads = 16;

    double t0 = mono_sec();
    u64 raw_cf[MAXN][WORDS], raw_ball[MAXN][WORDS], raw_sl[MAXN][WORDS];
    if (build_conflict_graphs(10, raw_cf, raw_ball, raw_sl) != 0) return 2;

    int e_cf = 0, e_ball = 0, e_sl = 0;
    u64 h_cf = fnv1a_graph(raw_cf, 1024, &e_cf);
    u64 h_ball = fnv1a_graph(raw_ball, 1024, &e_ball);
    u64 h_sl = fnv1a_graph(raw_sl, 1024, &e_sl);

    /* Exhaustively verify S_2 bit-complement automorphism on raw_sl */
    for (int u = 0; u < 1024; u++) {
        for (int v = 0; v < 1024; v++) {
            if (bget(raw_sl[u], v) != bget(raw_sl[u ^ 1023], v ^ 1023)) {
                fprintf(stderr, "S_2 automorphism check failed!\n");
                return 3;
            }
        }
    }

    PlainMCS *S = (PlainMCS *)malloc(sizeof(PlainMCS));
    int v_h0[512], v_h1[512];
    for (int i = 0; i < 512; i++) { v_h0[i] = i; v_h1[i] = 512 + i; }
    double t1 = mono_sec();
    g_cap_h0 = solve_exact_mis(S, raw_sl, v_h0, 512, NULL);
    u64 nodes_h0 = S->nodes;
    g_cap_h1 = solve_exact_mis(S, raw_sl, v_h1, 512, NULL);
    u64 nodes_h1 = S->nodes;
    free(S);
    double t2 = mono_sec();

    prepare_n10_permuted(raw_sl);
    int need0 = (T + 1) / 2;
    g_hit = 0;

    /* Expand to depth 2 in H0 (checking Case A cleanly if need0 <= 1) */
    u64 rootP[WORDS];
    for (int w = 0; w < WORDS; w++) rootP[w] = ~0ULL;
    u64 total_nodes = 1;
    int path0[64];
    if (need0 == 0 && g_cap_h1 >= T) {
        search_h1_only(rootP + HWORDS, T, path0, 0, &total_nodes);
    }

    int min_r0 = (need0 > 1) ? need0 : 1;
    if (T - g_cap_h1 > min_r0) min_r0 = T - g_cap_h1;
    int bv1[512], bc1[512], cnt1 = 0;
    if (!g_hit && min_r0 <= g_cap_h0) {
        cnt1 = mcs_color(g10_adj, g10_nonadj, rootP, 0, HWORDS, min_r0, bv1, bc1, NULL);
    }

    size_t cap_jobs = 65536;
    SubJob *jobs = (SubJob *)malloc(cap_jobs * sizeof(SubJob));
    int njobs = 0;
    u64 P1[WORDS];
    memcpy(P1, rootP, sizeof(P1));

    for (int i = cnt1 - 1; i >= 0 && !g_hit; i--) {
        if (bc1[i] < min_r0) break;
        int v1 = bv1[i];
        P1[v1 >> 6] ^= (1ULL << (v1 & 63));
        u64 P2_in[WORDS];
        for (int w = 0; w < WORDS; w++) P2_in[w] = P1[w] & g10_nonadj[v1][w];

        total_nodes++;
        int pop1 = 0;
        for (int w = 0; w < HWORDS; w++) pop1 += __builtin_popcountll(P2_in[HWORDS + w]);
        int ub1 = (pop1 < g_cap_h1) ? pop1 : g_cap_h1;
        if (1 >= need0 && 1 + ub1 >= T) {
            path0[0] = v1;
            if (search_h1_only(P2_in + HWORDS, T - 1, path0, 1, &total_nodes)) break;
        }
        if (1 >= g_cap_h0 || g_cap_h0 + ub1 < T) continue;

        int min_r1 = (need0 - 1 > 1) ? (need0 - 1) : 1;
        if (T - 1 - ub1 > min_r1) min_r1 = T - 1 - ub1;
        int bv2[512], bc2[512], k2 = 0;
        int cnt2 = mcs_color(g10_adj, g10_nonadj, P2_in, 0, HWORDS, min_r1, bv2, bc2, &k2);
        if (cnt2 == 0) continue;
        int r0_2 = (1 + k2 < g_cap_h0) ? (1 + k2) : g_cap_h0;
        if (r0_2 + ub1 < T) continue;

        u64 P2[WORDS];
        memcpy(P2, P2_in, sizeof(P2));
        for (int j = cnt2 - 1; j >= 0; j--) {
            if (bc2[j] < min_r1) break;
            int v2 = bv2[j];
            P2[v2 >> 6] ^= (1ULL << (v2 & 63));
            if ((size_t)njobs >= cap_jobs) {
                cap_jobs *= 2;
                jobs = (SubJob *)realloc(jobs, cap_jobs * sizeof(SubJob));
            }
            for (int w = 0; w < WORDS; w++) jobs[njobs].P[w] = P2[w] & g10_nonadj[v2][w];
            jobs[njobs].s0 = 2;
            jobs[njobs].path[0] = v1;
            jobs[njobs].path[1] = v2;
            njobs++;
        }
    }

    int cursor = 0;
    pthread_t th[16];
    ThreadCtx tc[16];
    for (int t = 0; t < nthreads; t++) {
        tc[t].jobs = jobs;
        tc[t].njobs = njobs;
        tc[t].cursor = &cursor;
        tc[t].T = T;
        tc[t].need0 = need0;
        tc[t].nodes = 0;
        pthread_create(&th[t], NULL, worker_entry, &tc[t]);
    }
    for (int t = 0; t < nthreads; t++) {
        pthread_join(th[t], NULL);
        total_nodes += tc[t].nodes;
    }
    double t3 = mono_sec();

    int verified_sol = 1;
    if (g_hit) {
        if (g_hit_len != T) verified_sol = 0;
        for (int a = 0; a < g_hit_len; a++) {
            int oa = g10_p2o[g_hit_sol[a]];
            for (int b = a + 1; b < g_hit_len; b++) {
                int ob = g10_p2o[g_hit_sol[b]];
                if (oa == ob || bget(raw_sl[oa], ob)) verified_sol = 0;
            }
        }
    }

    printf("{\n");
    printf("  \"solver\": \"referee_mcs_sl_n10.c (Independent Pure Tomita MCS + S_2 Half-Split, Zero Dyadic Tables)\",\n");
    printf("  \"T\": %d, \"need0\": %d, \"threads\": %d,\n", T, need0, nthreads);
    printf("  \"graphs_n10\": {\n");
    printf("    \"cf_edges\": %d, \"cf_fnv1a\": \"%016llx\",\n", e_cf, (unsigned long long)h_cf);
    printf("    \"ball_edges\": %d, \"ball_fnv1a\": \"%016llx\",\n", e_ball, (unsigned long long)h_ball);
    printf("    \"sl_edges\": %d, \"sl_fnv1a\": \"%016llx\"\n", e_sl, (unsigned long long)h_sl);
    printf("  },\n");
    printf("  \"s2_complement_automorphism_verified\": true,\n");
    printf("  \"alpha_H0_exact\": %d, \"alpha_H0_nodes\": %llu,\n", g_cap_h0, (unsigned long long)nodes_h0);
    printf("  \"alpha_H1_exact\": %d, \"alpha_H1_nodes\": %llu,\n", g_cap_h1, (unsigned long long)nodes_h1);
    printf("  \"depth2_jobs\": %d,\n", njobs);
    printf("  \"exists_T\": %s,\n", g_hit ? "true" : "false");
    printf("  \"certified_upper_bound\": %d,\n", g_hit ? -1 : (T - 1));
    if (g_hit) printf("  \"solution_verified\": %s,\n", verified_sol ? "true" : "false");
    printf("  \"total_nodes\": %llu,\n", (unsigned long long)total_nodes);
    printf("  \"sec_graph_build\": %.3f, \"sec_halves\": %.3f, \"sec_search\": %.3f, \"sec_total\": %.3f\n",
           t1 - t0, t2 - t1, t3 - t2, t3 - t0);
    printf("}\n");

    free(jobs);
    return 0;
}
