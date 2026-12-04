/* Ultra-fast C99 cyclic M_min(4, 5) solver (and verification of M = 192..364)
 * using level-(n-2) hoisting of d[n-2]==0 constraints for level n-1!
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define MAX_N 7
#define MAX_DIFFS 8192
#define MAX_M 512
#define WORDS ((MAX_M + 63) / 64)

typedef struct {
    int nz_cnt;
    int idx[MAX_N];
    int val[MAX_N];
    int dk;
    int uses_prev; /* 1 if uses index k-1 */
} Diff;

static Diff lvl_diffs[MAX_N][MAX_DIFFS];
static int lvl_cnt[MAX_N];
static Diff last_no_prev[MAX_DIFFS], last_with_prev[MAX_DIFFS];
static int n_last_no_prev, n_last_with_prev;

static int gcd_int(int a, int b) {
    while (b) { int t = a % b; a = b; b = t; }
    return a < 0 ? -a : a;
}

static int cmp_diff(const void *a, const void *b) {
    const Diff *da = (const Diff *)a, *db = (const Diff *)b;
    if (da->dk != db->dk) return da->dk - db->dk;
    return da->nz_cnt - db->nz_cnt;
}

static int gen_diffs_t1(int q, int n) {
    for (int k = 0; k < n; k++) lvl_cnt[k] = 0;
    int cap = 8192, nseen = 0;
    int (*seen)[MAX_N] = calloc(cap, sizeof(*seen));
    int *seen_len = calloc(cap, sizeof(int));
    int num_y = 1;
    for (int i = 0; i < n - 1; i++) num_y *= q;
    int y[MAX_N], ins[64][MAX_N];
    for (int yi = 0; yi < num_y; yi++) {
        int tmp = yi;
        for (int i = n - 2; i >= 0; i--) { y[i] = tmp % q; tmp /= q; }
        int m = 0;
        for (int pos = 0; pos < n; pos++) {
            for (int c = 0; c < q; c++) {
                int w[MAX_N];
                for (int i = 0; i < pos; i++) w[i] = y[i];
                w[pos] = c;
                for (int i = pos; i < n - 1; i++) w[i + 1] = y[i];
                int dup = 0;
                for (int j = 0; j < m; j++) if (memcmp(ins[j], w, n * sizeof(int)) == 0) { dup = 1; break; }
                if (!dup) memcpy(ins[m++], w, n * sizeof(int));
            }
        }
        for (int i = 0; i < m; i++) {
            for (int j = i + 1; j < m; j++) {
                int last = n - 1;
                while (last >= 0 && ins[i][last] == ins[j][last]) last--;
                if (last < 0) continue;
                int d[MAX_N], sgn = (ins[i][last] > ins[j][last]) ? 1 : -1;
                for (int r = 0; r <= last; r++) d[r] = sgn * (ins[i][r] - ins[j][r]);
                int len = last + 1, ex = 0;
                for (int s = 0; s < nseen; s++) {
                    if (seen_len[s] == len && memcmp(seen[s], d, len * sizeof(int)) == 0) { ex = 1; break; }
                }
                if (!ex) {
                    if (nseen >= cap) {
                        cap *= 2;
                        seen = realloc(seen, cap * sizeof(*seen));
                        seen_len = realloc(seen_len, cap * sizeof(int));
                    }
                    memcpy(seen[nseen], d, len * sizeof(int));
                    seen_len[nseen++] = len;
                    Diff *df = &lvl_diffs[last][lvl_cnt[last]++];
                    df->nz_cnt = 0;
                    df->uses_prev = (last >= 1 && d[last - 1] != 0) ? 1 : 0;
                    for (int r = 0; r < last; r++) {
                        if (d[r] != 0) { df->idx[df->nz_cnt] = r; df->val[df->nz_cnt] = d[r]; df->nz_cnt++; }
                    }
                    df->dk = d[last];
                }
            }
        }
    }
    for (int k = 0; k < n; k++) qsort(lvl_diffs[k], lvl_cnt[k], sizeof(Diff), cmp_diff);
    n_last_no_prev = n_last_with_prev = 0;
    for (int i = 0; i < lvl_cnt[n - 1]; i++) {
        if (lvl_diffs[n - 1][i].uses_prev) last_with_prev[n_last_with_prev++] = lvl_diffs[n - 1][i];
        else                               last_no_prev[n_last_no_prev++] = lvl_diffs[n - 1][i];
    }
    free(seen); free(seen_len);
    return nseen;
}

static int cur_M, cur_n;
static uint64_t valid_single[WORDS];
static uint64_t clear_mask[8][MAX_M][WORDS];
static int chosen[MAX_N], sol_w[MAX_N];
/* Pre-evaluated partial sums for last_with_prev up to k = n - 3! */
static int part_sum_with_prev[MAX_DIFFS];
static int d_prev_val[MAX_DIFFS];

static int rec_cyc(int k) {
    int nw = (cur_M + 63) / 64;
    int M = cur_M;
    uint64_t allowed[WORDS];
    for (int w = 0; w < nw; w++) allowed[w] = valid_single[w];

    int cnt = lvl_cnt[k];
    const Diff *dfs = lvl_diffs[k];
    for (int c = 0; c < cnt; c++) {
        const Diff *df = &dfs[c];
        int s = 0;
        for (int j = 0; j < df->nz_cnt; j++) s += df->val[j] * chosen[df->idx[j]];
        s %= M; if (s < 0) s += M;
        const uint64_t *cm = clear_mask[df->dk][s];
        uint64_t any = 0;
        for (int w = 0; w < nw; w++) { allowed[w] &= cm[w]; any |= allowed[w]; }
        if (!any) return 0;
    }

    if (k == cur_n - 2) {
        /* Hoist all last_no_prev constraints ONCE for (w_0..w_{n-3})! */
        uint64_t base_last[WORDS];
        for (int w = 0; w < nw; w++) base_last[w] = valid_single[w];
        for (int c = 0; c < n_last_no_prev; c++) {
            const Diff *df = &last_no_prev[c];
            int s = 0;
            for (int j = 0; j < df->nz_cnt; j++) s += df->val[j] * chosen[df->idx[j]];
            s %= M; if (s < 0) s += M;
            const uint64_t *cm = clear_mask[df->dk][s];
            uint64_t any = 0;
            for (int w = 0; w < nw; w++) { base_last[w] &= cm[w]; any |= base_last[w]; }
            if (!any) return 0;
        }
        /* Also precompute prefix sums of indices < n-2 for last_with_prev! */
        for (int c = 0; c < n_last_with_prev; c++) {
            const Diff *df = &last_with_prev[c];
            int s = 0, dp = 0;
            for (int j = 0; j < df->nz_cnt; j++) {
                if (df->idx[j] == k) dp = df->val[j];
                else                 s += df->val[j] * chosen[df->idx[j]];
            }
            s %= M; if (s < 0) s += M;
            part_sum_with_prev[c] = s;
            d_prev_val[c] = dp;
        }
        /* Now scan candidate w_{n-2} in `allowed` and check `last_with_prev` against `base_last`! */
        for (int w = 0; w < nw; w++) {
            uint64_t mask = allowed[w];
            while (mask) {
                int bit = __builtin_ctzll(mask);
                mask &= mask - 1ULL;
                int gk = (w << 6) + bit;
                uint64_t a_last[WORDS];
                for (int u = 0; u < nw; u++) a_last[u] = base_last[u];
                int ok = 1;
                for (int c = 0; c < n_last_with_prev; c++) {
                    int s = (part_sum_with_prev[c] + d_prev_val[c] * gk) % M;
                    if (s < 0) s += M;
                    const uint64_t *cm = clear_mask[last_with_prev[c].dk][s];
                    uint64_t any = 0;
                    for (int u = 0; u < nw; u++) { a_last[u] &= cm[u]; any |= a_last[u]; }
                    if (!any) { ok = 0; break; }
                }
                if (ok) {
                    chosen[k] = gk;
                    for (int u = 0; u < nw; u++) {
                        if (a_last[u]) {
                            chosen[k + 1] = (u << 6) + __builtin_ctzll(a_last[u]);
                            memcpy(sol_w, chosen, cur_n * sizeof(int));
                            return 1;
                        }
                    }
                }
            }
        }
        return 0;
    }

    for (int w = 0; w < nw; w++) {
        uint64_t mask = allowed[w];
        while (mask) {
            int bit = __builtin_ctzll(mask);
            mask &= mask - 1ULL;
            chosen[k] = (w << 6) + bit;
            if (rec_cyc(k + 1)) return 1;
        }
    }
    return 0;
}

static int check_cyclic(int q, int n, int M) {
    cur_M = M; cur_n = n;
    int nw = (M + 63) / 64;
    memset(valid_single, 0, sizeof(valid_single));
    for (int g = 1; g < M; g++) {
        int ok = 1;
        for (int c = 1; c < q; c++) if ((c * g) % M == 0) { ok = 0; break; }
        if (ok) valid_single[g >> 6] |= 1ULL << (g & 63);
    }
    for (int dk = 1; dk < q; dk++) {
        for (int s = 0; s < M; s++) for (int w = 0; w < nw; w++) clear_mask[dk][s][w] = ~0ULL;
        for (int g = 0; g < M; g++) {
            int bad_s = (M - (dk * g) % M) % M;
            clear_mask[dk][bad_s][g >> 6] &= ~(1ULL << (g & 63));
        }
    }
    for (int g0 = 1; g0 < M; g0++) {
        if (gcd_int(g0, M) != g0) continue;
        if (!((valid_single[g0 >> 6] >> (g0 & 63)) & 1ULL)) continue;
        chosen[0] = g0;
        if (rec_cyc(1)) return 1;
    }
    return 0;
}

int main(void) {
    /* Sanity check (4,4) = 100 and (3,6) = 127, then solve (4,5) starting from proved |G|_min(4,5) = 192! */
    struct { int q, n, m_start; } jobs[] = {
        {4, 4, 80},
        {3, 6, 125},
        {4, 5, 192}
    };
    for (int j = 0; j < 3; j++) {
        int q = jobs[j].q, n = jobs[j].n, ms = jobs[j].m_start;
        clock_t t0 = clock();
        int nd = gen_diffs_t1(q, n);
        printf("[start] q=%d n=%d diffs=%d (last_no_prev=%d, last_with_prev=%d) from M=%d\n",
               q, n, nd, n_last_no_prev, n_last_with_prev, ms);
        fflush(stdout);
        for (int M = ms; M < MAX_M; M++) {
            if (check_cyclic(q, n, M)) {
                printf("FOUND q=%d n=%d: M_min(Z_M)=%d w=[", q, n, M);
                for (int i = 0; i < n; i++) printf("%d%s", sol_w[i], i + 1 < n ? "," : "");
                printf("] (%.3fs)\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
                fflush(stdout);
                break;
            }
            if ((M - ms + 1) % 20 == 0) {
                printf("  ... refuted up to M=%d (%.2fs)\n", M, (double)(clock() - t0) / CLOCKS_PER_SEC);
                fflush(stdout);
            }
        }
    }
    return 0;
}
