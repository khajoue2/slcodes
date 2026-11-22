# TASK 1: Hawkins et al. (PNAS 2018) "FREE divergence" vs our ball-disjointness.
# FREE divergence: edit distance where deletions/insertions at the RIGHT END are free
# (sequences padded/truncated at right). Operationally: min edits to transform u -> v
# where trailing-end length mismatches cost nothing. We implement it as the
# Levenshtein DP with free trailing gaps on BOTH sequences (their "filled/truncated ends").
# Design rule used by Hawkins et al.: min pairwise FREE divergence >= 2t+1.
# Question: does FREE >= 2t+1 imply ball-disjointness (sound), or do violations exist?
import itertools, json
from slcode import sl_ball, seqlev, edits1, Q

def free_div(a, b):
    """Edit distance with free gaps at the right end of BOTH sequences:
    min over (i,j) of D[i][j] + 0 where suffixes a[i:], b[j:] are discarded free?
    No - discarding both suffixes free would trivialize. Hawkins: sequences are
    compared after truncating/filling the ends; equivalent to min over the last
    row and last column of the DP (same as seqlev) BUT with substitution-only
    fill semantics. We implement the standard published form: min_{j} D[|a|][j]
    and min_{i} D[i][|b|] --- for barcode-vs-barcode of EQUAL length this equals
    seqlev; the distinction arises decode-time. For design-time equal-length
    comparison we therefore test BOTH free_div==seqlev and a one-sided variant."""
    return seqlev(a, b)

def onesided(a, b):
    """One-sided truncation distance: free truncation of the RIGHT END ONLY,
    i.e., min over last row AND last column is replaced by:
    d1 = min_j D[|a|][j] (truncate b's tail), d1' = min_i D[i][|b|] (truncate a's tail),
    one-sided(a,b) = max is wrong; the symmetric one-sided design distance is
    min(d_trunc_b, d_trunc_a)? That's seqlev again. TRUE one-sided for the window:
    both reads have length exactly n; codeword never truncated; only the READ's
    unknown tail is free. Design-time surrogate: standard Levenshtein on full
    codewords (no truncation) -- candidates between L and SL. We test whether
    plain Levenshtein >= 2t+1 implies ball-disjointness."""
    la, lb = len(a), len(b)
    D = [[0]*(lb+1) for _ in range(la+1)]
    for i in range(la+1): D[i][0] = i
    for j in range(lb+1): D[0][j] = j
    for i in range(1, la+1):
        for j in range(1, lb+1):
            D[i][j] = min(D[i-1][j]+1, D[i][j-1]+1, D[i-1][j-1]+(a[i-1]!=b[j-1]))
    return D[la][lb]  # plain Levenshtein

n, t = 5, 1
words = list(itertools.product(range(Q), repeat=n))
balls = {w: sl_ball(w, n) for w in words}

res = {"n": n, "t": t}
for name, dist, thresh in [("SL(=FREE at equal length)", seqlev, 3), ("plain_Levenshtein", onesided, 3)]:
    viol, tot, ex = 0, 0, None
    for i in range(len(words)):
        for j in range(i+1, len(words)):
            u, v = words[i], words[j]
            if dist(u, v) >= thresh:
                tot += 1
                if not balls[u].isdisjoint(balls[v]):
                    viol += 1
                    if ex is None: ex = (u, v)
    res[name] = {"pairs_at_dist>=3": tot, "ball_violations": viol, "example": ex}
    print(f"{name}: {tot} pairs >= {thresh}; ball-intersecting among them: {viol}", f"e.g. {ex}" if ex else "")
with open("result_audit_free.json", "w") as f: json.dump(res, f, default=str)
