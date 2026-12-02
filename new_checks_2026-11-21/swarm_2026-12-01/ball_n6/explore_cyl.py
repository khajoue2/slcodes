import itertools, sys, time
import common, mis
if __name__ == "__main__":
    case = sys.argv[1]; k = int(sys.argv[2]); tl = float(sys.argv[3])
    words = common.build_words(2 if case == "h2" else None)
    adj, _, _ = common.build_conflict_graph(words)
    for I in itertools.combinations(range(6), k):
        seen = set()
        for vals in itertools.product(range(4), repeat=k):
            # canonical pattern under S_4
            m = {}; pat = tuple(m.setdefault(a, len(m)) for a in vals)
            if pat in seen or pat != vals: continue
            seen.add(pat)
            P = sum(1 << i for i, w in enumerate(words) if all(w[p] == a for p, a in zip(I, vals)))
            t = time.time(); a, wit, nodes, comp = mis.mis_exact(adj, P, 0, tl)
            print(I, vals, "size", P.bit_count(), "alpha", a, "complete", comp, "nodes", nodes, round(time.time() - t, 2), flush=True)
