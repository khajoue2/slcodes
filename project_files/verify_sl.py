# Verify Theorem 1 machinery for the sequence-Levenshtein (windowed) channel, t=1, q=4.
# SL ball of barcode w (length n): all length-n read-prefixes after <=1 edit to w followed by arbitrary context.
import itertools

Q, t = 4, 1

def edits1(w):
    """all strings at Levenshtein distance <=1 from w"""
    out = {w}
    n = len(w)
    for i in range(n):
        out.add(w[:i] + w[i+1:])                       # deletion
        for a in range(Q):
            out.add(w[:i] + (a,) + w[i:])              # insertion
            if a != w[i]: out.add(w[:i] + (a,) + w[i+1:])  # substitution
    for a in range(Q):
        out.add(w + (a,))                              # insertion at end
    return out

def sl_ball(w, n):
    """length-n window reads: truncate if len>=n, extend with every context symbol if len<n"""
    B = set()
    for x in edits1(w):
        if len(x) >= n:
            B.add(x[:n])
        else:  # len = n-1 (t=1): one context symbol enters the window
            for a in range(Q):
                B.add(x + (a,))
    return B

def seqlev(a, b):
    """Buschmann-Bystrykh sequence-Levenshtein distance"""
    la, lb = len(a), len(b)
    D = [[0]*(lb+1) for _ in range(la+1)]
    for i in range(la+1): D[i][0] = i
    for j in range(lb+1): D[0][j] = j
    for i in range(1, la+1):
        for j in range(1, lb+1):
            D[i][j] = min(D[i-1][j]+1, D[i][j-1]+1, D[i-1][j-1] + (a[i-1]!=b[j-1]))
    # free truncation at ends: min over last row and last column
    return min(min(D[la][j] for j in range(lb+1)), min(D[i][lb] for i in range(la+1)))


if __name__ == "__main__":
    n = 5
    words = list(itertools.product(range(Q), repeat=n))
    balls = {w: sl_ball(w, n) for w in words}

    # (1) does SL distance >= 2t+1 = 3  =>  balls disjoint?  (soundness of the BB criterion)
    # (2) does balls disjoint  =>  SL distance >= 3?  (or is disjointness strictly weaker/finer?)
    viol1 = viol2 = 0
    ex1 = ex2 = None
    for i in range(len(words)):
        for j in range(i+1, len(words)):
            w1, w2 = words[i], words[j]
            d = seqlev(w1, w2)
            inter = not balls[w1].isdisjoint(balls[w2])
            if d >= 3 and inter:
                viol1 += 1; ex1 = ex1 or (w1, w2, d)
            if not inter and d < 3:
                viol2 += 1; ex2 = ex2 or (w1, w2, d)
    print(f"n={n} t=1 q=4:")
    print(f"  SL>=3 but balls intersect: {viol1} pairs", f"e.g. {ex1}" if ex1 else "")
    print(f"  balls disjoint but SL<3:   {viol2} pairs", f"e.g. {ex2}" if ex2 else "")
