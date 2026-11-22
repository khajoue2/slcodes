"""Standalone library: SL balls, seqlev distance, constrained strings. No side effects."""
import itertools
Q = 4

def edits1(w):
    out = {w}; n = len(w)
    for i in range(n):
        out.add(w[:i] + w[i+1:])
        for a in range(Q):
            out.add(w[:i] + (a,) + w[i:])
            if a != w[i]: out.add(w[:i] + (a,) + w[i+1:])
    for a in range(Q): out.add(w + (a,))
    return out

def sl_ball(w, n):
    B = set()
    for x in edits1(w):
        if len(x) >= n: B.add(x[:n])
        else:
            for a in range(Q): B.add(x + (a,))
    return B

def seqlev(a, b):
    la, lb = len(a), len(b)
    D = [[0]*(lb+1) for _ in range(la+1)]
    for i in range(la+1): D[i][0] = i
    for j in range(lb+1): D[0][j] = j
    for i in range(1, la+1):
        for j in range(1, lb+1):
            D[i][j] = min(D[i-1][j]+1, D[i][j-1]+1, D[i-1][j-1]+(a[i-1]!=b[j-1]))
    return min(min(D[la][j] for j in range(lb+1)), min(D[i][lb] for i in range(la+1)))

def maxrun(w):
    m=c=1
    for i in range(1,len(w)):
        c = c+1 if w[i]==w[i-1] else 1
        m = max(m,c)
    return m
