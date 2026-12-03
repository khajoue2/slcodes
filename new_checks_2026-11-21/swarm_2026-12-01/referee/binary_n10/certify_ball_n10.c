/*
 * Independent CPU exact solver and verifier for binary n=10, t=1 fixed-window ball graph.
 *
 * Completely independent of binary_n10/ (no shared code, no GPU/CuPy).
 * Builds B_1(w) from first principles, verifies bit-complement automorphism,
 * computes exact Russian-doll tables (c0, c1, cap64) and exact 16-vertex block
 * independence tables alpha16[64][65536], and runs an exhaustive take/skip DFS
 * with <= 2 CPU threads.
 *
 * Modes:
 *   --mode match : Exact same search rules as gpu_search.py / check_exhaustive.py
 *                  (to cross-check node counts on T=31, 30, 29).
 *   --mode tight : Sound tighter pruning:
 *                  (a) enforces s0 >= need0 when transitioning to H1,
 *                  (b) applies exact alpha16 + cap64 + suffix RDS bounds to BOTH H0 and H1,
 *                  (c) optionally applies exact greedy-coloring upper bound when tight.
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
#define MAXD 40

typedef uint64_t u64;

static u64 adj[N_VERTS][W];
static u64 comp_gt[N_VERTS][W]; /* bits k > j that are non-adjacent to j */
static int c0[HALF + 1];
static int c1[HALF + 1];
static int cap64_0[HW];
static int cap64_1[HW];
static uint8_t alpha16[64][65536];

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

/* Build fixed-window read ball conflict graph B_1(u) cap B_1(v) != empty directly */
static void build_ball_graph(void) {
    static u64 owners[N_VERTS][W];
    memset(owners, 0, sizeof(owners));
    memset(adj, 0, sizeof(adj));

    for (int u = 0; u < N_VERTS; u++) {
        /* 0 edits */
        set_bit(owners[u], u);
        /* 1 substitution */
        for (int p = 0; p < N_BITS; p++) {
            set_bit(owners[u ^ (1 << p)], u);
        }
        /* 1 deletion at string index i (bit s = N_BITS - 1 - i) + pad bit at LSB */
        for (int s = 0; s < N_BITS; s++) {
            int hi = (u >> (s + 1)) << (s + 1);
            int lo = u & ((1 << s) - 1);
            int base = hi | (lo << 1);
            set_bit(owners[base], u);
            set_bit(owners[base | 1], u);
        }
        /* 1 insertion before string index i (bit s = N_BITS - 1 - i), truncated to n */
        for (int s = 0; s < N_BITS; s++) {
            int hi = (u >> (s + 1)) << (s + 1);
            int lo = (u & ((1 << (s + 1)) - 1)) >> 1;
            int base = hi | lo;
            set_bit(owners[base], u);
            set_bit(owners[base | (1 << s)], u);
        }
    }

    for (int y = 0; y < N_VERTS; y++) {
        int list[64];
        int cnt = 0;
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
            for (int w = 0; w < W; w++) adj[u][w] |= owners[y][w];
        }
    }
    for (int u = 0; u < N_VERTS; u++) {
        adj[u][u >> 6] &= ~(1ULL << (u & 63));
    }

    for (int j = 0; j < N_VERTS; j++) {
        for (int w = 0; w < W; w++) {
            u64 mask = ~adj[j][w];
            int lo = w * 64;
            if (lo + 63 <= j) {
                mask = 0ULL;
            } else if (lo <= j) {
                int shift = j - lo + 1;
                mask &= (shift >= 64) ? 0ULL : (~0ULL << shift);
            }
            comp_gt[j][w] = mask;
        }
    }
}

static int verify_complement_automorphism(void) {
    for (int i = 0; i < N_VERTS; i++) {
        int ci = i ^ (N_VERTS - 1);
        for (int j = 0; j < N_VERTS; j++) {
            int cj = j ^ (N_VERTS - 1);
            if (get_bit(adj[i], j) != get_bit(adj[ci], cj)) return 0;
        }
    }
    return 1;
}

static u64 graph_fnv1a_hash(int *edge_count_out) {
    u64 h = 14695981039346656037ULL;
    int edges = 0;
    for (int i = 0; i < N_VERTS; i++) {
        for (int w = 0; w < W; w++) {
            edges += __builtin_popcountll(adj[i][w]);
            h ^= adj[i][w];
            h *= 1099511628211ULL;
        }
    }
    *edge_count_out = edges / 2;
    return h;
}

/* Exact Russian-doll table on contiguous interval [lo, hi) with hi - lo <= 512 */
static void compute_rds_interval(int lo, int hi, int *c_out) {
    int m = hi - lo;
    int nw = (m + 63) / 64;
    u64 lcomp[512][8];
    memset(lcomp, 0, sizeof(lcomp));
    for (int a = 0; a < m; a++) {
        int u = lo + a;
        for (int b = a + 1; b < m; b++) {
            int v = lo + b;
            if (!get_bit(adj[u], v)) {
                lcomp[a][b >> 6] |= (1ULL << (b & 63));
            }
        }
    }
    c_out[m] = 0;
    u64 stkP[32][8];
    int stkS[32];
    for (int i = m - 1; i >= 0; i--) {
        int target = c_out[i + 1] + 1;
        int found = 0;
        int sp = 0;
        for (int w = 0; w < nw; w++) stkP[0][w] = lcomp[i][w];
        stkS[0] = 1;
        sp = 1;
        while (sp > 0 && !found) {
            sp--;
            u64 P[8];
            for (int w = 0; w < nw; w++) P[w] = stkP[sp][w];
            int s = stkS[sp];
            while (1) {
                if (s >= target) { found = 1; break; }
                int pc = 0;
                int fw = -1;
                for (int w = 0; w < nw; w++) {
                    if (P[w]) {
                        if (fw < 0) fw = w;
                        pc += __builtin_popcountll(P[w]);
                    }
                }
                if (fw < 0 || s + pc < target) break;
                int b = __builtin_ctzll(P[fw]);
                int j = (fw << 6) | b;
                if (s + c_out[j] < target) break;
                P[fw] ^= (1ULL << b);
                for (int w = 0; w < nw; w++) stkP[sp][w] = P[w];
                stkS[sp] = s;
                sp++;
                for (int w = fw; w < nw; w++) P[w] &= lcomp[j][w];
                s++;
            }
        }
        c_out[i] = found ? target : c_out[i + 1];
    }
}

/* Exact alpha for all 64 disjoint 16-vertex blocks and all 2^16 subsets */
static void compute_alpha16(void) {
    for (int blk = 0; blk < 64; blk++) {
        int base = blk * 16;
        uint16_t lcomp[16];
        for (int i = 0; i < 16; i++) {
            uint16_t mask = 0;
            for (int j = i + 1; j < 16; j++) {
                if (!get_bit(adj[base + i], base + j)) {
                    mask |= (uint16_t)(1u << j);
                }
            }
            lcomp[i] = mask;
        }
        alpha16[blk][0] = 0;
        for (uint32_t m = 1; m < 65536; m++) {
            int v = __builtin_ctz(m);
            uint32_t m_wo = m ^ (1u << v);
            uint8_t a = alpha16[blk][m_wo];
            uint8_t b = (uint8_t)(1 + alpha16[blk][m_wo & lcomp[v]]);
            alpha16[blk][m] = (b > a) ? b : a;
        }
    }
}

/* Sound upper bound on alpha(G[P cap block64(w)]) using exact 16-bit subblocks + cap64 */
static inline int ub_word_h0(int w, u64 pw) {
    if (!pw) return 0;
    int b0 = w * 4;
    int s = alpha16[b0][pw & 0xFFFFu]
          + alpha16[b0 + 1][(pw >> 16) & 0xFFFFu]
          + alpha16[b0 + 2][(pw >> 32) & 0xFFFFu]
          + alpha16[b0 + 3][(pw >> 48) & 0xFFFFu];
    int cap = cap64_0[w];
    return s < cap ? s : cap;
}

static inline int ub_word_h1(int w, u64 pw) {
    if (!pw) return 0;
    int b0 = w * 4;
    int s = alpha16[b0][pw & 0xFFFFu]
          + alpha16[b0 + 1][(pw >> 16) & 0xFFFFu]
          + alpha16[b0 + 2][(pw >> 32) & 0xFFFFu]
          + alpha16[b0 + 3][(pw >> 48) & 0xFFFFu];
    int cap = cap64_1[w - HW];
    return s < cap ? s : cap;
}

/* Greedy sequential bitset coloring upper bound on remaining vertices P[fw..end_w-1].
 * Any independent set has at most 1 vertex per clique; wait -- coloring of G[P]
 * requires independent sets as color classes, whereas a CLIQUE COVER bounds alpha!
 * In the conflict graph G, an independent set C is a CLIQUE in the complement graph Gbar.
 * So a proper COLORING of Gbar (partitioning P into cliques of G) upper-bounds alpha(G[P])!
 * To greedily extract cliques of G: iteratively pick a vertex v in rem, and intersect
 * rem with adj[v] (neighbors in G = non-neighbors in Gbar) to build a maximal clique!
 * Each extracted subset Q is a clique in G (all pairs adjacent in G), so |C cap Q| <= 1!
 * If we cover all of P with `cols` cliques (or stop once `cols >= limit`), then alpha(G[P]) <= cols!
 */
static inline int clique_cover_ub_lt(const u64 *P, int w_start, int w_end, int limit) {
    /* Returns 1 if alpha(G[P[w_start..w_end-1]]) < limit (strictly!), else 0. */
    u64 rem[W];
    int any = 0;
    for (int w = w_start; w < w_end; w++) {
        rem[w] = P[w];
        if (rem[w]) any = 1;
    }
    int cliques = 0;
    while (any) {
        cliques++;
        if (cliques >= limit) return 0;
        /* Pick first vertex v in rem, greedily grow a clique Q inside rem */
        u64 cand[W];
        int first_w = w_start;
        while (first_w < w_end && !rem[first_w]) first_w++;
        int b = __builtin_ctzll(rem[first_w]);
        int v = (first_w << 6) | b;
        rem[first_w] ^= (1ULL << b);
        int has_cand = 0;
        for (int w = first_w; w < w_end; w++) {
            cand[w] = rem[w] & adj[v][w];
            if (cand[w]) has_cand = 1;
        }
        while (has_cand) {
            int cw = first_w;
            while (cw < w_end && !cand[cw]) cw++;
            int cb = __builtin_ctzll(cand[cw]);
            int u = (cw << 6) | cb;
            rem[cw] ^= (1ULL << cb);
            cand[cw] ^= (1ULL << cb);
            has_cand = 0;
            for (int w = cw; w < w_end; w++) {
                cand[w] &= adj[u][w];
                if (cand[w]) has_cand = 1;
            }
        }
        any = 0;
        for (int w = first_w; w < w_end; w++) {
            if (rem[w]) { any = 1; break; }
        }
    }
    return 1; /* cliques < limit */
}

typedef struct {
    u64 P[W];
    int s0;
    int s1;
    short path[MAXD];
} Node;

static int g_T = 27;
static int g_need0 = 14;
static int g_mode = 1; /* 0 = match, 1 = tight, 2 = tight+cc */
static int g_found = 0;
static short g_sol[MAXD];
static int g_sol_len = 0;

/* Run DFS on a stack for at most `budget` node visits.
 * Returns number of nodes visited; sets *found_out=1 if solution found.
 */
static u64 run_dfs(Node *stk, int *sp_io, u64 budget, int *found_out) {
    int sp = *sp_io;
    u64 nodes = 0;
    const int T = g_T;
    const int need0 = g_need0;
    const int cap0 = c0[0];
    const int mode = g_mode;

    while (sp > 0 && nodes < budget) {
        if (__atomic_load_n(&g_found, __ATOMIC_RELAXED)) break;
        sp--;
        u64 P[W];
        memcpy(P, stk[sp].P, sizeof(P));
        int s0 = stk[sp].s0;
        int s1 = stk[sp].s1;
        short path[MAXD];
        memcpy(path, stk[sp].path, (size_t)(s0 + s1) * sizeof(short));

        while (1) {
            nodes++;
            int w = 0;
            while (w < W && P[w] == 0ULL) w++;
            if (w == W) break;
            int b = __builtin_ctzll(P[w]);
            int j = (w << 6) | b;

            if (w < HW) {
                int r0 = s0 + c0[j];
                if (r0 > cap0) r0 = cap0;
                if (r0 < need0) break;

                if (mode >= 1) {
                    /* Tight exact 16-bit block + cap64 + suffix RDS bound on H0 */
                    int acc0 = 0;
                    int ub0 = c0[j];
                    for (int w2 = w; w2 < HW; w2++) {
                        acc0 += ub_word_h0(w2, P[w2]);
                        int v0 = acc0 + c0[(w2 + 1) * 64];
                        if (v0 < ub0) ub0 = v0;
                        if (s0 + ub0 < need0) break;
                    }
                    if (s0 + ub0 < r0) r0 = s0 + ub0;
                    if (r0 < need0) break;
                }

                /* Upper bound on H1 */
                int acc1 = 0;
                int ub1 = c1[0];
                if (mode == 0) {
                    for (int w2 = HW; w2 < W; w2++) {
                        int pc = __builtin_popcountll(P[w2]);
                        int cw = cap64_1[w2 - HW];
                        acc1 += (pc < cw ? pc : cw);
                        int v1 = acc1 + c1[(w2 + 1 - HW) * 64];
                        if (v1 < ub1) ub1 = v1;
                    }
                } else {
                    for (int w2 = HW; w2 < W; w2++) {
                        acc1 += ub_word_h1(w2, P[w2]);
                        int v1 = acc1 + c1[(w2 + 1 - HW) * 64];
                        if (v1 < ub1) ub1 = v1;
                    }
                }
                if (r0 + ub1 < T) break;

                if (mode >= 2) {
                    /* Optional clique-cover check when close to threshold */
                    if (r0 == need0 && s0 + 1 < need0) {
                        if (clique_cover_ub_lt(P, w, HW, need0 - s0)) break;
                    }
                    if (r0 + ub1 <= T + 1) {
                        /* Check full remaining P[w..W-1] with clique cover */
                        if (clique_cover_ub_lt(P, w, W, T - s0)) break;
                    }
                }

                /* Push skip-j */
                P[w] ^= (1ULL << b);
                memcpy(stk[sp].P, P, sizeof(P));
                stk[sp].s0 = s0;
                stk[sp].s1 = s1;
                memcpy(stk[sp].path, path, (size_t)(s0 + s1) * sizeof(short));
                sp++;

                /* Take j */
                const u64 *cr = comp_gt[j];
                for (int w2 = w; w2 < W; w2++) P[w2] &= cr[w2];
                path[s0 + s1] = (short)j;
                s0++;
            } else {
                if (mode >= 1 && s0 < need0) break;
                int need1 = T - s0;
                if (s1 + c1[j - HALF] < need1) break;
                if (mode == 0) {
                    int pc = 0;
                    for (int w2 = w; w2 < W; w2++) pc += __builtin_popcountll(P[w2]);
                    if (s1 + pc < need1) break;
                } else {
                    int acc1 = 0;
                    int ub1 = c1[j - HALF];
                    for (int w2 = w; w2 < W; w2++) {
                        acc1 += ub_word_h1(w2, P[w2]);
                        int v1 = acc1 + c1[(w2 + 1 - HW) * 64];
                        if (v1 < ub1) ub1 = v1;
                    }
                    if (s1 + ub1 < need1) break;
                    if (mode >= 2 && s1 + ub1 <= need1 + 1) {
                        if (clique_cover_ub_lt(P, w, W, need1 - s1)) break;
                    }
                }

                /* Push skip-j */
                P[w] ^= (1ULL << b);
                memcpy(stk[sp].P, P, sizeof(P));
                stk[sp].s0 = s0;
                stk[sp].s1 = s1;
                memcpy(stk[sp].path, path, (size_t)(s0 + s1) * sizeof(short));
                sp++;

                /* Take j */
                const u64 *cr = comp_gt[j];
                for (int w2 = w; w2 < W; w2++) P[w2] &= cr[w2];
                path[s0 + s1] = (short)j;
                s1++;
                if (s1 >= need1) {
                    *found_out = 1;
                    if (!__atomic_exchange_n(&g_found, 1, __ATOMIC_SEQ_CST)) {
                        g_sol_len = s0 + s1;
                        memcpy(g_sol, path, (size_t)g_sol_len * sizeof(short));
                    }
                    *sp_io = sp;
                    return nodes;
                }
            }
        }
    }
    *sp_io = sp;
    return nodes;
}

typedef struct {
    Node *front;
    int n_front;
    int *next_idx;
    u64 nodes;
    int found;
} WorkerArg;

static void *worker_fn(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    Node stk[MAXD + 4];
    u64 total = 0;
    int found = 0;
    while (1) {
        if (__atomic_load_n(&g_found, __ATOMIC_RELAXED)) break;
        int idx = __atomic_fetch_add(wa->next_idx, 1, __ATOMIC_SEQ_CST);
        if (idx >= wa->n_front) break;
        stk[0] = wa->front[idx];
        int sp = 1;
        total += run_dfs(stk, &sp, (u64)1ULL << 62, &found);
        if (found) break;
    }
    wa->nodes = total;
    wa->found = found;
    return NULL;
}

int main(int argc, char **argv) {
    int nthreads = 2;
    int split_target = 4000;
    int dump_tables = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--T") && i + 1 < argc) g_T = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--mode") && i + 1 < argc) {
            const char *m = argv[++i];
            if (!strcmp(m, "match")) g_mode = 0;
            else if (!strcmp(m, "tight")) g_mode = 1;
            else if (!strcmp(m, "tight_cc")) g_mode = 2;
            else { fprintf(stderr, "unknown mode %s\n", m); return 1; }
        }
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--split") && i + 1 < argc) split_target = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--dump-tables")) dump_tables = 1;
    }
    if (nthreads > 2) nthreads = 2;
    if (nthreads < 1) nthreads = 1;
    g_need0 = (g_T + 1) / 2;

    double t0 = now_sec();
    build_ball_graph();
    int edges = 0;
    u64 ghash = graph_fnv1a_hash(&edges);
    int aut = verify_complement_automorphism();
    if (!aut) { fprintf(stderr, "complement automorphism failed!\n"); return 2; }
    double t1 = now_sec();

    compute_rds_interval(0, HALF, c0);
    compute_rds_interval(HALF, N_VERTS, c1);
    int tmp_cap[65];
    for (int k = 0; k < HW; k++) {
        compute_rds_interval(k * 64, (k + 1) * 64, tmp_cap);
        cap64_0[k] = tmp_cap[0];
        compute_rds_interval(HALF + k * 64, HALF + (k + 1) * 64, tmp_cap);
        cap64_1[k] = tmp_cap[0];
    }
    if (dump_tables) {
        printf("{\"c0\":[");
        for (int i = 0; i <= HALF; i++) printf("%d%s", c0[i], i < HALF ? "," : "");
        printf("],\"c1\":[");
        for (int i = 0; i <= HALF; i++) printf("%d%s", c1[i], i < HALF ? "," : "");
        printf("],\"cap64_0\":[");
        for (int i = 0; i < HW; i++) printf("%d%s", cap64_0[i], i < HW - 1 ? "," : "");
        printf("],\"cap64_1\":[");
        for (int i = 0; i < HW; i++) printf("%d%s", cap64_1[i], i < HW - 1 ? "," : "");
        printf("]}\n");
        return 0;
    }
    compute_alpha16();
    double t2 = now_sec();

    /* Build initial frontier */
    int cap_f = 65536;
    Node *front = (Node *)malloc((size_t)cap_f * sizeof(Node));
    Node *next_f = (Node *)malloc((size_t)cap_f * sizeof(Node));
    memset(&front[0], 0, sizeof(Node));
    for (int w = 0; w < W; w++) front[0].P[w] = ~0ULL;
    int n_front = 1;
    u64 total_nodes = 0;
    int found = 0;

    Node stk[MAXD + 4];
    while (n_front > 0 && n_front < split_target && !found) {
        int n_next = 0;
        for (int i = 0; i < n_front && !found; i++) {
            stk[0] = front[i];
            int sp = 1;
            total_nodes += run_dfs(stk, &sp, 2000, &found);
            if (n_next + sp > cap_f) {
                cap_f *= 2;
                next_f = (Node *)realloc(next_f, (size_t)cap_f * sizeof(Node));
                front = (Node *)realloc(front, (size_t)cap_f * sizeof(Node));
            }
            for (int k = 0; k < sp; k++) next_f[n_next++] = stk[k];
        }
        Node *tmp = front; front = next_f; next_f = tmp;
        n_front = n_next;
    }

    if (!found && n_front > 0) {
        int next_idx = 0;
        pthread_t th[2];
        WorkerArg wa[2];
        for (int t = 0; t < nthreads; t++) {
            wa[t].front = front;
            wa[t].n_front = n_front;
            wa[t].next_idx = &next_idx;
            wa[t].nodes = 0;
            wa[t].found = 0;
            pthread_create(&th[t], NULL, worker_fn, &wa[t]);
        }
        for (int t = 0; t < nthreads; t++) {
            pthread_join(th[t], NULL);
            total_nodes += wa[t].nodes;
            if (wa[t].found) found = 1;
        }
    }

    double t3 = now_sec();
    const char *mode_name = g_mode == 0 ? "match" : (g_mode == 1 ? "tight" : "tight_cc");
    printf("{\n");
    printf("  \"graph\": \"ball\", \"n\": 10, \"T\": %d, \"need0\": %d, \"mode\": \"%s\",\n",
           g_T, g_need0, mode_name);
    printf("  \"conflict_edges\": %d, \"graph_fnv1a\": \"%016llx\", \"complement_automorphism\": %s,\n",
           edges, (unsigned long long)ghash, aut ? "true" : "false");
    printf("  \"alpha_H0\": %d, \"alpha_H1\": %d,\n", c0[0], c1[0]);
    printf("  \"exists_code_of_size_T\": %s, \"complete\": true,\n", found ? "true" : "false");
    printf("  \"certified_upper_bound\": %d,\n", found ? -1 : g_T - 1);
    printf("  \"frontier_size\": %d, \"total_nodes\": %llu,\n", n_front, (unsigned long long)total_nodes);
    printf("  \"threads\": %d, \"sec_graph\": %.3f, \"sec_tables\": %.3f, \"sec_search\": %.3f, \"sec_total\": %.3f\n",
           nthreads, t1 - t0, t2 - t1, t3 - t2, t3 - t0);
    printf("}\n");

    free(front);
    free(next_f);
    return 0;
}
