# Full-read (BB-style) decodability: ambiguity iff exist x_u in E_t(u), x_v in E_t(v)
# with x_u a prefix of x_v (or vice versa) -- then adversarial contexts align the rest.
import itertools
from slcode import edits1, seqlev, Q

def prefix_compatible(u, v):
    Eu, Ev = edits1(u), edits1(v)
    for a in Eu:
        for b in Ev:
            if a == b[:len(a)] or b == a[:len(b)]:
                return True
    return False

n = 5
words = list(itertools.product(range(Q), repeat=n))
viol = 0; ex = None
checked = 0
for i in range(len(words)):
    for j in range(i+1, len(words)):
        u, v = words[i], words[j]
        if seqlev(u, v) >= 3:
            checked += 1
            if prefix_compatible(u, v):
                viol += 1
                if ex is None: ex = (u, v)
print(f"n={n} t=1: pairs with d_SL>=3: {checked}")
print(f"  full-read-ambiguous among them: {viol}", f"e.g. {ex}" if ex else "(NONE -> BB full-read decoding survives)")
# Sanity: the fixed-window counterexample pair should be full-read distinguishable
u, v = (0,0,1,0,1), (0,1,2,0,0)
print(f"counterexample pair full-read ambiguous? {prefix_compatible(u, v)}")
