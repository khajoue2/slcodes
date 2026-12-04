/* Exact C99 LP-Weighted + Mandatory-Point Unit-Propagation + Simplicial + Orbit-Reduced
 * Hyperedge-Packing Branch-and-Bound for A_3(6) and A_4(5).
 *
 * Reads verified integer LP dual weights (L, Wy[0..NY-1]) and verified H-orbits from stdin/file,
 * re-verifies sum_{y in D_1(e)} Wy[y] >= L for EVERY codeword e in 0..NV-1,
 * fixes the q simplicial constant words c^n, and exhaustively tests target T.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define MAX_V 1024
#define MAX_Y 256
#define NW_E 16  /* 1024 / 64 */
#define NW_Y 4   /* 256 / 64 */

static int Q, N_LEN, NV, NY, L_DENOM;
static int Wy[MAX_Y];
static int e_r[MAX_V];
static int e_y[MAX_V][8];
static int We[MAX_V];
static uint64_t e_ymask[MAX_V][NW_Y];

static int y_inc_cnt[MAX_Y];
static int y_inc[MAX_Y][20];
static uint64_t y_emask[MAX_Y][NW_E];

typedef struct {
    uint64_t avail_Y[NW_Y];
    uint64_t avail_E[NW_E];
    int16_t deg_Y[MAX_Y];
    int wav;
    int need;
    int chosen_cnt;
    int chosen[80];
} PackState;

static uint64_t total_nodes = 0;
static int found_sol[80], found_cnt = 0;
static clock_t search_t0;
static double search_tl = 120.0;
static int timed_out = 0;

/* Disable codeword e in state s, decrementing deg_Y for its points */
static inline void disable_edge(PackState *s, int e) {
    int w = e >> 6, b = e & 63;
    if (!((s->avail_E[w] >> b) & 1ULL)) return;
    s->avail_E[w] &= ~(1ULL << b);
    int r = e_r[e];
    const int *ys = e_y[e];
    for (int i = 0; i < r; i++) {
        s->deg_Y[ys[i]]--;
    }
}

/* Remove point y from avail_Y (subtracting Wy[y] from wav) and disable all edges containing y */
static inline void drop_point(PackState *s, int y) {
    int w = y >> 6, b = y & 63;
    if (!((s->avail_Y[w] >> b) & 1ULL)) return;
    s->avail_Y[w] &= ~(1ULL << b);
    s->wav -= Wy[y];
    int cnt = y_inc_cnt[y];
    const int *inc = y_inc[y];
    for (int i = 0; i < cnt; i++) {
        disable_edge(s, inc[i]);
    }
}

/* Choose codeword e into packing: remove all y in D_1(e) (which disables e and all conflicting edges!) */
static inline int choose_edge(PackState *s, int e) {
    if (!((s->avail_E[e >> 6] >> (e & 63)) & 1ULL)) return 0;
    s->chosen[s->chosen_cnt++] = e;
    s->need--;
    int r = e_r[e];
    const int *ys = e_y[e];
    for (int i = 0; i < r; i++) {
        drop_point(s, ys[i]);
    }
    return 1;
}

static int pack_rec(PackState st) {
    total_nodes++;
    if ((total_nodes & 0xFFFFULL) == 0) {
        if ((double)(clock() - search_t0) / CLOCKS_PER_SEC > search_tl) {
            timed_out = 1;
            return 0;
        }
    }

    /* Iterative propagation:
     * 1) Check LP weight bound: slack = wav - need * L >= 0
     * 2) Auto-drop any y in avail_Y with deg_Y[y] == 0!
     * 3) Mandatory unit propagation: any y in avail_Y with Wy[y] > slack AND deg_Y[y] == 1 MUST pick its unique edge!
     */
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

        for (int w = 0; w < NW_Y; w++) {
            uint64_t m = st.avail_Y[w];
            while (m) {
                int b = __builtin_ctzll(m);
                m &= m - 1ULL;
                int y = (w << 6) + b;
                int dy = st.deg_Y[y];
                if (dy == 0) {
                    /* Point y has NO surviving codewords! Drop it immediately! */
                    st.avail_Y[w] &= ~(1ULL << b);
                    st.wav -= Wy[y];
                    slack -= Wy[y];
                    if (slack < 0) return 0;
                    changed = 1;
                } else if (Wy[y] > slack && dy == 1) {
                    /* Mandatory point with unique surviving codeword -> unit propagation! */
                    int target_e = -1;
                    int cnt = y_inc_cnt[y];
                    const int *inc = y_inc[y];
                    for (int i = 0; i < cnt; i++) {
                        int e = inc[i];
                        if ((st.avail_E[e >> 6] >> (e & 63)) & 1ULL) { target_e = e; break; }
                    }
                    if (target_e < 0 || !choose_edge(&st, target_e)) return 0;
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

    /* Count remaining active edges; also check minimum surplus! */
    int n_act_e = 0;
    for (int w = 0; w < NW_E; w++) n_act_e += __builtin_popcountll(st.avail_E[w]);
    if (n_act_e < st.need) return 0;

    /* Select branching point `by` in avail_Y:
     * Priority 1: Mandatory point (Wy[y] > slack) with MINIMUM deg_Y[y] (tie-break largest Wy[y]).
     * Priority 2: Non-mandatory point maximizing (Wy[y] * 64 - deg_Y[y]). */
    int mand_y = -1, mand_deg = 1000, mand_w = -1;
    int best_y = -1, best_score = -1000000;
    for (int w = 0; w < NW_Y; w++) {
        uint64_t m = st.avail_Y[w];
        while (m) {
            int b = __builtin_ctzll(m);
            m &= m - 1ULL;
            int y = (w << 6) + b;
            int dy = st.deg_Y[y];
            int wy = Wy[y];
            if (wy > slack) {
                if (dy < mand_deg || (dy == mand_deg && wy > mand_w)) {
                    mand_deg = dy; mand_w = wy; mand_y = y;
                }
            } else if (mand_y < 0) {
                int sc = wy * 64 - dy;
                if (sc > best_score) {
                    best_score = sc; best_y = y;
                }
            }
        }
    }

    int by = (mand_y >= 0) ? mand_y : best_y;
    if (by < 0) return 0;

    /* Collect active edges through `by`, sorted by smallest We[e] (least LP surplus lost first) */
    int cands[20], nc = 0;
    int cnt = y_inc_cnt[by];
    const int *inc = y_inc[by];
    for (int i = 0; i < cnt; i++) {
        int e = inc[i];
        if ((st.avail_E[e >> 6] >> (e & 63)) & 1ULL) cands[nc++] = e;
    }
    for (int i = 1; i < nc; i++) {
        int key = cands[i], j = i - 1;
        while (j >= 0 && We[cands[j]] > We[key]) { cands[j + 1] = cands[j]; j--; }
        cands[j + 1] = key;
    }

    for (int i = 0; i < nc; i++) {
        PackState nxt = st;
        if (choose_edge(&nxt, cands[i])) {
            if (pack_rec(nxt)) return 1;
            if (timed_out) return 0;
        }
    }

    /* If `by` is NOT mandatory (Wy[by] <= slack), also try leaving `by` uncovered */
    if (mand_y < 0) {
        PackState nxt = st;
        drop_point(&nxt, by);
        if (pack_rec(nxt)) return 1;
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <input_file> <time_limit_sec>\n", argv[0]);
        return 1;
    }
    FILE *fp = fopen(argv[1], "r");
    if (!fp) { perror("fopen"); return 1; }
    search_tl = atof(argv[2]);

    int target_hi, target_lo, num_orbits;
    if (fscanf(fp, "%d %d %d %d %d %d %d %d",
               &Q, &N_LEN, &NV, &NY, &L_DENOM, &target_hi, &target_lo, &num_orbits) != 8) {
        fprintf(stderr, "Bad header\n"); return 1;
    }
    int sum_Wy = 0;
    for (int y = 0; y < NY; y++) {
        if (fscanf(fp, "%d", &Wy[y]) != 1 || Wy[y] < 0) { fprintf(stderr, "Bad Wy\n"); return 1; }
        sum_Wy += Wy[y];
    }

    memset(y_inc_cnt, 0, sizeof(y_inc_cnt));
    memset(e_ymask, 0, sizeof(e_ymask));
    memset(y_emask, 0, sizeof(y_emask));

    for (int v = 0; v < NV; v++) {
        int tmp = v, w[10];
        for (int i = N_LEN - 1; i >= 0; i--) { w[i] = tmp % Q; tmp /= Q; }
        e_r[v] = 0;
        for (int skip = 0; skip < N_LEN; skip++) {
            int y = 0;
            for (int i = 0; i < N_LEN; i++) if (i != skip) y = y * Q + w[i];
            int dup = 0;
            for (int j = 0; j < e_r[v]; j++) if (e_y[v][j] == y) { dup = 1; break; }
            if (!dup) {
                e_y[v][e_r[v]++] = y;
                e_ymask[v][y >> 6] |= 1ULL << (y & 63);
                y_inc[y][y_inc_cnt[y]++] = v;
                y_emask[y][v >> 6] |= 1ULL << (v & 63);
            }
        }
        int s = 0;
        for (int j = 0; j < e_r[v]; j++) s += Wy[e_y[v][j]];
        if (s < L_DENOM) {
            fprintf(stderr, "LP DUAL CERTIFICATE VIOLATED at v=%d: %d < %d\n", v, s, L_DENOM);
            return 1;
        }
        We[v] = s;
    }

    int *orb_sz = malloc(num_orbits * sizeof(int));
    int **orb_v = malloc(num_orbits * sizeof(int *));
    for (int o = 0; o < num_orbits; o++) {
        if (fscanf(fp, "%d", &orb_sz[o]) != 1) return 1;
        orb_v[o] = malloc(orb_sz[o] * sizeof(int));
        for (int j = 0; j < orb_sz[o]; j++) {
            if (fscanf(fp, "%d", &orb_v[o][j]) != 1) return 1;
        }
    }
    fclose(fp);

    printf("[Exact Packing] q=%d n=%d NV=%d NY=%d L=%d sum_Wy=%d (ub=%d) orbits=%d\n",
           Q, N_LEN, NV, NY, L_DENOM, sum_Wy, sum_Wy / L_DENOM, num_orbits);
    fflush(stdout);

    /* Base state after fixing the q simplicial constant words c^n */
    PackState base;
    memset(&base, 0, sizeof(base));
    for (int y = 0; y < NY; y++) {
        base.avail_Y[y >> 6] |= 1ULL << (y & 63);
        base.deg_Y[y] = (int16_t)y_inc_cnt[y];
    }
    for (int e = 0; e < NV; e++) {
        base.avail_E[e >> 6] |= 1ULL << (e & 63);
    }
    base.wav = sum_Wy;
    base.need = 0;
    for (int c = 0; c < Q; c++) {
        int cv = 0;
        for (int i = 0; i < N_LEN; i++) cv = cv * Q + c;
        if (!choose_edge(&base, cv)) { fprintf(stderr, "Const word fail!\n"); return 1; }
    }

    for (int target = target_hi; target >= target_lo; target--) {
        PackState cur = base;
        cur.need = target - Q;
        total_nodes = 0;
        timed_out = 0;
        search_t0 = clock();
        int found = 0;

        /* Symmetry-reduced orbit loop over H = S_q x <rev>:
         * Either packing contains orb_v[o][0] (with orb 0..o-1 excluded), or contains none of orb o! */
        for (int o = 0; o < num_orbits; o++) {
            int rep = orb_v[o][0];
            if ((cur.avail_E[rep >> 6] >> (rep & 63)) & 1ULL) {
                PackState sub = cur;
                if (choose_edge(&sub, rep)) {
                    if (pack_rec(sub)) {
                        found = 1;
                        break;
                    }
                }
                if (timed_out) break;
            }
            /* Exclude entire orbit o from future subproblems */
            for (int j = 0; j < orb_sz[o]; j++) {
                disable_edge(&cur, orb_v[o][j]);
            }
        }
        double sec = (double)(clock() - search_t0) / CLOCKS_PER_SEC;
        if (found) {
            /* Independently verify found_sol! */
            uint64_t seen_y[NW_Y] = {0};
            int valid = (found_cnt == target);
            for (int i = 0; i < found_cnt; i++) {
                int e = found_sol[i];
                for (int j = 0; j < e_r[e]; j++) {
                    int y = e_y[e][j];
                    if ((seen_y[y >> 6] >> (y & 63)) & 1ULL) valid = 0;
                    seen_y[y >> 6] |= 1ULL << (y & 63);
                }
            }
            printf("TARGET %d: FOUND! valid=%d nodes=%llu time=%.3fs\nCODE_%d_%d_%d=",
                   target, valid, (unsigned long long)total_nodes, sec, Q, N_LEN, target);
            for (int i = 0; i < found_cnt; i++) {
                if (i) printf(",");
                int tmp = found_sol[i], w[10];
                for (int k = N_LEN - 1; k >= 0; k--) { w[k] = tmp % Q; tmp /= Q; }
                for (int k = 0; k < N_LEN; k++) printf("%d", w[k]);
            }
            printf("\n");
            fflush(stdout);
            break;
        } else if (timed_out) {
            printf("TARGET %d: TIMEOUT nodes=%llu time=%.3fs\n",
                   target, (unsigned long long)total_nodes, sec);
            fflush(stdout);
            /* Continue to next lower target? No, if UB timed out we can still try finding larger code! */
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
