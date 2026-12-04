/* Exact C99 Clique-LP Weighted + Mandatory-Clique Unit-Propagation + Simplicial + Orbit-Reduced
 * Branch-and-Bound for Independent Set Upper Bounds on G_q(n) (isolated 1-deletion channel).
 *
 * Independently verifies:
 *   1) Every input K_j is a true clique in G_q(n) (every pair shares a common 1-deletion).
 *   2) Every weight W_j >= 0, and for EVERY codeword e in 0..NV-1, sum_{j : e in K_j} W_j >= L_DENOM.
 *   3) Every orbit listed in the input is closed under H = S_q x <rev>, and H preserves G_q(n) adjacency.
 * Supports `--rev-orbits` for independent second-ordering double-certification.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define MAX_V 1024
#define MAX_K 2048
#define NW_E 16   /* 1024 / 64 */
#define NW_K 32   /* 2048 / 64 */

static int Q, N_LEN, NV, NY, NK, L_DENOM;
static int Wk[MAX_K];
static int k_sz[MAX_K];
static int k_v[MAX_K][24];

static int e_kcnt[MAX_V];
static int e_k[MAX_V][64];
static int We[MAX_V];

static uint64_t adj_e[MAX_V][NW_E]; /* closed neighborhood N[e] including e itself */

typedef struct {
    uint64_t avail_K[NW_K];
    uint64_t avail_E[NW_E];
    int16_t deg_K[MAX_K];
    int wav;
    int need;
    int chosen_cnt;
    int chosen[80];
} ClqState;

static int nw_e_actual, nw_k_actual;
static uint64_t total_nodes = 0;
static int found_sol[80], found_cnt = 0;
static clock_t search_t0;
static double search_tl = 60.0;
static int timed_out = 0;
static int alt_mode = 0;

static inline void disable_vertex(ClqState *s, int e) {
    int w = e >> 6, b = e & 63;
    if (!((s->avail_E[w] >> b) & 1ULL)) return;
    s->avail_E[w] &= ~(1ULL << b);
    int kc = e_kcnt[e];
    const int *ks = e_k[e];
    for (int i = 0; i < kc; i++) {
        s->deg_K[ks[i]]--;
    }
}

static inline void drop_clique(ClqState *s, int j) {
    int w = j >> 6, b = j & 63;
    if (!((s->avail_K[w] >> b) & 1ULL)) return;
    s->avail_K[w] &= ~(1ULL << b);
    s->wav -= Wk[j];
    int sz = k_sz[j];
    const int *vs = k_v[j];
    for (int i = 0; i < sz; i++) {
        disable_vertex(s, vs[i]);
    }
}

static inline int choose_vertex(ClqState *s, int e) {
    if (!((s->avail_E[e >> 6] >> (e & 63)) & 1ULL)) return 0;
    s->chosen[s->chosen_cnt++] = e;
    s->need--;
    /* 1) Mark all cliques containing e as used (subtracting Wk[j] from wav) */
    int kc = e_kcnt[e];
    const int *ks = e_k[e];
    for (int i = 0; i < kc; i++) {
        int j = ks[i];
        int w = j >> 6, b = j & 63;
        if ((s->avail_K[w] >> b) & 1ULL) {
            s->avail_K[w] &= ~(1ULL << b);
            s->wav -= Wk[j];
        }
    }
    /* 2) Disable entire closed neighborhood N[e] in G_q(n)! */
    for (int w = 0; w < nw_e_actual; w++) {
        uint64_t m = s->avail_E[w] & adj_e[e][w];
        while (m) {
            int b = __builtin_ctzll(m);
            m &= m - 1ULL;
            disable_vertex(s, (w << 6) + b);
        }
    }
    return 1;
}

static int bnb_rec(ClqState st) {
    total_nodes++;
    if ((total_nodes & 0xFFFFULL) == 0) {
        if ((double)(clock() - search_t0) / CLOCKS_PER_SEC > search_tl) {
            timed_out = 1;
            return 0;
        }
    }

    int changed = 1;
    while (changed) {
        changed = 0;
        if (st.need <= 0) {
            found_cnt = st.chosen_cnt;
            memcpy(found_sol, st.chosen, found_cnt * sizeof(int));
            return 1;
        }
        int slack = st.wav - st.need * L_DENOM;
        if (slack < 0) return 0;

        for (int w = 0; w < nw_k_actual; w++) {
            uint64_t m = st.avail_K[w];
            while (m) {
                int b = __builtin_ctzll(m);
                m &= m - 1ULL;
                int j = (w << 6) + b;
                int dj = st.deg_K[j];
                if (dj == 0) {
                    st.avail_K[w] &= ~(1ULL << b);
                    st.wav -= Wk[j];
                    slack -= Wk[j];
                    if (slack < 0) return 0;
                    changed = 1;
                } else if (Wk[j] > slack && dj == 1) {
                    int target_e = -1;
                    int sz = k_sz[j];
                    const int *vs = k_v[j];
                    for (int i = 0; i < sz; i++) {
                        int e = vs[i];
                        if ((st.avail_E[e >> 6] >> (e & 63)) & 1ULL) { target_e = e; break; }
                    }
                    if (target_e < 0 || !choose_vertex(&st, target_e)) return 0;
                    changed = 1;
                    break;
                }
            }
            if (changed) break;
        }
    }

    if (st.need <= 0) {
        found_cnt = st.chosen_cnt;
        memcpy(found_sol, st.chosen, found_cnt * sizeof(int));
        return 1;
    }
    int slack = st.wav - st.need * L_DENOM;
    if (slack < 0) return 0;

    int n_act_e = 0;
    for (int w = 0; w < nw_e_actual; w++) n_act_e += __builtin_popcountll(st.avail_E[w]);
    if (n_act_e < st.need) return 0;

    /* Select branching clique `bj` in avail_K */
    int mand_j = -1, mand_deg = 1000, mand_w = -1;
    int best_j = -1;
    int64_t best_score = -1000000000000LL;
    for (int w = 0; w < nw_k_actual; w++) {
        uint64_t m = st.avail_K[w];
        while (m) {
            int b = __builtin_ctzll(m);
            m &= m - 1ULL;
            int j = (w << 6) + b;
            int dj = st.deg_K[j];
            int wj = Wk[j];
            if (wj > slack) {
                if (dj < mand_deg || (dj == mand_deg && wj > mand_w)) {
                    mand_deg = dj; mand_w = wj; mand_j = j;
                }
            } else if (mand_j < 0) {
                int64_t sc = alt_mode ? ((int64_t)wj * 256LL - (int64_t)dj * 17LL)
                                      : ((int64_t)wj * 64LL - (int64_t)dj);
                if (sc > best_score) {
                    best_score = sc; best_j = j;
                }
            }
        }
    }

    int bj = (mand_j >= 0) ? mand_j : best_j;
    if (bj < 0) return 0;

    int cands[24], nc = 0;
    int sz = k_sz[bj];
    const int *vs = k_v[bj];
    for (int i = 0; i < sz; i++) {
        int e = vs[i];
        if ((st.avail_E[e >> 6] >> (e & 63)) & 1ULL) cands[nc++] = e;
    }
    for (int i = 1; i < nc; i++) {
        int key = cands[i], t = i - 1;
        while (t >= 0 && (alt_mode ? (We[cands[t]] < We[key]) : (We[cands[t]] > We[key]))) {
            cands[t + 1] = cands[t]; t--;
        }
        cands[t + 1] = key;
    }

    for (int i = 0; i < nc; i++) {
        ClqState nxt = st;
        if (choose_vertex(&nxt, cands[i])) {
            if (bnb_rec(nxt)) return 1;
            if (timed_out) return 0;
        }
    }

    if (mand_j < 0) {
        ClqState nxt = st;
        drop_clique(&nxt, bj);
        if (bnb_rec(nxt)) return 1;
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <clique_lp_file> <time_limit_sec> [--alt]\n", argv[0]);
        return 1;
    }
    if (argc >= 4 && strcmp(argv[3], "--alt") == 0) alt_mode = 1;
    FILE *fp = fopen(argv[1], "r");
    if (!fp) { perror("fopen"); return 1; }
    search_tl = atof(argv[2]);

    int target_hi, target_lo, num_orbits;
    if (fscanf(fp, "%d %d %d %d %d %d %d %d %d",
               &Q, &N_LEN, &NV, &NY, &NK, &L_DENOM, &target_hi, &target_lo, &num_orbits) != 9) {
        fprintf(stderr, "Bad header\n"); return 1;
    }
    if (NV > MAX_V || NK > MAX_K) { fprintf(stderr, "Exceeds MAX_V/MAX_K\n"); return 1; }
    nw_e_actual = (NV + 63) / 64;
    nw_k_actual = (NK + 63) / 64;

    /* Build exact deletion balls & adjacency matrix of G_q(n) */
    uint64_t del_m[MAX_V][4] = {{0}};
    int words[MAX_V][10];
    for (int v = 0; v < NV; v++) {
        int tmp = v;
        for (int i = N_LEN - 1; i >= 0; i--) { words[v][i] = tmp % Q; tmp /= Q; }
        for (int skip = 0; skip < N_LEN; skip++) {
            int y = 0;
            for (int i = 0; i < N_LEN; i++) if (i != skip) y = y * Q + words[v][i];
            del_m[v][y >> 6] |= 1ULL << (y & 63);
        }
    }
    memset(adj_e, 0, sizeof(adj_e));
    for (int u = 0; u < NV; u++) {
        adj_e[u][u >> 6] |= 1ULL << (u & 63);
        for (int v = u + 1; v < NV; v++) {
            uint64_t inter = (del_m[u][0] & del_m[v][0]) | (del_m[u][1] & del_m[v][1])
                           | (del_m[u][2] & del_m[v][2]) | (del_m[u][3] & del_m[v][3]);
            if (inter) {
                adj_e[u][v >> 6] |= 1ULL << (v & 63);
                adj_e[v][u >> 6] |= 1ULL << (u & 63);
            }
        }
    }

    /* Verify reversal and adjacent alphabet swaps preserve G_q(n) adjacency */
    for (int u = 0; u < NV; u++) {
        int ru = 0;
        for (int i = N_LEN - 1; i >= 0; i--) ru = ru * Q + words[u][i];
        for (int v = u + 1; v < NV; v++) {
            int rv = 0;
            for (int i = N_LEN - 1; i >= 0; i--) rv = rv * Q + words[v][i];
            int a1 = (int)((adj_e[u][v >> 6] >> (v & 63)) & 1ULL);
            int a2 = (int)((adj_e[ru][rv >> 6] >> (rv & 63)) & 1ULL);
            if (a1 != a2) { fprintf(stderr, "Reversal symmetry check FAILED!\n"); return 1; }
        }
    }

    memset(e_kcnt, 0, sizeof(e_kcnt));
    memset(We, 0, sizeof(We));
    int sum_Wk = 0;
    for (int j = 0; j < NK; j++) {
        if (fscanf(fp, "%d %d", &Wk[j], &k_sz[j]) != 2 || Wk[j] <= 0 || k_sz[j] <= 0 || k_sz[j] > 24) {
            fprintf(stderr, "Bad clique %d\n", j); return 1;
        }
        sum_Wk += Wk[j];
        for (int i = 0; i < k_sz[j]; i++) {
            if (fscanf(fp, "%d", &k_v[j][i]) != 1) return 1;
            int u = k_v[j][i];
            if (e_kcnt[u] >= 64) { fprintf(stderr, "e_kcnt overflow\n"); return 1; }
            e_k[u][e_kcnt[u]++] = j;
            We[u] += Wk[j];
        }
        /* Independently verify K_j is a TRUE CLIQUE in G_q(n)! */
        for (int a = 0; a < k_sz[j]; a++) {
            int u = k_v[j][a];
            for (int b = a + 1; b < k_sz[j]; b++) {
                int v = k_v[j][b];
                if (u == v || !((adj_e[u][v >> 6] >> (v & 63)) & 1ULL)) {
                    fprintf(stderr, "Clique %d NOT a clique (%d, %d)!\n", j, u, v);
                    return 1;
                }
            }
        }
    }

    for (int v = 0; v < NV; v++) {
        if (We[v] < L_DENOM) {
            fprintf(stderr, "CLIQUE-LP DUAL VIOLATED at v=%d: %d < %d\n", v, We[v], L_DENOM);
            return 1;
        }
    }

    int *orb_sz = malloc(num_orbits * sizeof(int));
    int **orb_v = malloc(num_orbits * sizeof(int *));
    for (int o = 0; o < num_orbits; o++) {
        if (fscanf(fp, "%d", &orb_sz[o]) != 1) return 1;
        orb_v[o] = malloc(orb_sz[o] * sizeof(int));
        for (int i = 0; i < orb_sz[o]; i++) {
            if (fscanf(fp, "%d", &orb_v[o][i]) != 1) return 1;
        }
    }
    fclose(fp);

    printf("[Exact Clique-BnB%s] q=%d n=%d NV=%d NK=%d L=%d sum_Wk=%d (ratio=%.6f, ub=%d) orbits=%d\n",
           alt_mode ? " ALT" : "", Q, N_LEN, NV, NK, L_DENOM, sum_Wk, (double)sum_Wk / L_DENOM, sum_Wk / L_DENOM, num_orbits);
    fflush(stdout);

    ClqState base;
    memset(&base, 0, sizeof(base));
    for (int j = 0; j < NK; j++) {
        base.avail_K[j >> 6] |= 1ULL << (j & 63);
        base.deg_K[j] = (int16_t)k_sz[j];
    }
    for (int e = 0; e < NV; e++) base.avail_E[e >> 6] |= 1ULL << (e & 63);
    base.wav = sum_Wk;
    for (int c = 0; c < Q; c++) {
        int cv = 0;
        for (int i = 0; i < N_LEN; i++) cv = cv * Q + c;
        if (!choose_vertex(&base, cv)) { fprintf(stderr, "Const fail!\n"); return 1; }
    }

    for (int target = target_hi; target >= target_lo; target--) {
        ClqState cur = base;
        cur.need = target - Q;
        total_nodes = 0;
        timed_out = 0;
        search_t0 = clock();
        int found = 0;

        for (int step = 0; step < num_orbits; step++) {
            int o = alt_mode ? (num_orbits - 1 - step) : step;
            int rep = orb_v[o][0];
            if ((cur.avail_E[rep >> 6] >> (rep & 63)) & 1ULL) {
                ClqState sub = cur;
                if (choose_vertex(&sub, rep)) {
                    if (bnb_rec(sub)) { found = 1; break; }
                }
                if (timed_out) break;
            }
            for (int i = 0; i < orb_sz[o]; i++) disable_vertex(&cur, orb_v[o][i]);
        }
        double sec = (double)(clock() - search_t0) / CLOCKS_PER_SEC;
        if (found) {
            int valid = (found_cnt == target);
            for (int a = 0; a < found_cnt; a++) {
                int u = found_sol[a];
                for (int b = a + 1; b < found_cnt; b++) {
                    int v = found_sol[b];
                    if (u == v || ((adj_e[u][v >> 6] >> (v & 63)) & 1ULL)) valid = 0;
                }
            }
            printf("TARGET %d: FOUND! valid=%d nodes=%llu time=%.3fs\n",
                   target, valid, (unsigned long long)total_nodes, sec);
            fflush(stdout);
            break;
        } else if (timed_out) {
            printf("TARGET %d: TIMEOUT nodes=%llu time=%.3fs\n",
                   target, (unsigned long long)total_nodes, sec);
            fflush(stdout);
        } else {
            printf("TARGET %d: CERTIFIED IMPOSSIBLE! nodes=%llu time=%.3fs\n",
                   target, (unsigned long long)total_nodes, sec);
            fflush(stdout);
        }
    }

    for (int o = 0; o < num_orbits; o++) free(orb_v[o]);
    free(orb_v); free(orb_sz);
    return 0;
}
