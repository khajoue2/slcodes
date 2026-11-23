"""Full-read (BB-style) decodability check: ambiguity iff exist x_u in E_t(u), x_v in E_t(v)
with x_u a prefix of x_v (or vice versa). Import-safe (guarded by __main__)."""
import itertools
import json
import sys
from pathlib import Path

_THIS_DIR = str(Path(__file__).resolve().parent)
if _THIS_DIR not in sys.path:
    sys.path.insert(0, _THIS_DIR)

from slcode import edits1, seqlev, Q


def prefix_compatible(u, v):
    Eu, Ev = edits1(u), edits1(v)
    for a in Eu:
        la = len(a)
        for b in Ev:
            lb = len(b)
            if (la <= lb and a == b[:la]) or (lb < la and b == a[:lb]):
                return True
    return False


def main():
    n = 5
    words = list(itertools.product(range(Q), repeat=n))
    viol = 0
    ex = None
    checked = 0
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            u, v = words[i], words[j]
            if seqlev(u, v) >= 3:
                checked += 1
                if prefix_compatible(u, v):
                    viol += 1
                    if ex is None:
                        ex = (u, v)
    print(f"n={n} t=1: pairs with d_SL>=3: {checked}")
    print(
        f"  full-read-ambiguous among them: {viol}",
        f"e.g. {ex}" if ex else "(NONE -> BB full-read decoding survives)",
    )
    # Sanity: the fixed-window counterexample pair should be full-read distinguishable
    u, v = (0, 0, 1, 0, 1), (0, 1, 2, 0, 0)
    ce_amb = prefix_compatible(u, v)
    print(f"counterexample pair full-read ambiguous? {ce_amb}")
    out = {
        "n": n,
        "q": Q,
        "t": 1,
        "pairs_d_SL_ge_3": checked,
        "fullread_ambiguous_among_them": viol,
        "counterexample_fullread_ambiguous": ce_amb,
    }
    out_path = Path(__file__).resolve().parent / "result_verify_fullread.json"
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
