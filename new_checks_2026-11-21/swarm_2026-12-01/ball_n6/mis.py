"""Exact maximum independent set on a bitset conflict graph (clique-cover bound branch and bound). Pure stdlib."""
import sys
import time


def mis_exact(adj, P, start_best=0, time_limit=None):
    """Return (alpha_or_best, witness_list, nodes, complete).

    Searches for independent sets of size > start_best inside vertex mask P. If none is found and the search
    completes, the result (start_best, [], nodes, True) proves alpha(G[P]) <= start_best.
    """
    sys.setrecursionlimit(10000)
    state = {"best": start_best, "wit": [], "nodes": 0, "t0": time.perf_counter(), "abort": False}

    def rec(P, cur):
        state["nodes"] += 1
        if time_limit is not None and (state["nodes"] & 1023) == 0 and time.perf_counter() - state["t0"] > time_limit:
            state["abort"] = True
        if state["abort"]:
            return
        order, bnd = [], []
        Q = P
        k = 0
        while Q:
            k += 1
            l = Q & -Q
            v = l.bit_length() - 1
            Q ^= l
            order.append(v)
            bnd.append(k)
            cand = Q & adj[v]
            while cand:
                l2 = cand & -cand
                u = l2.bit_length() - 1
                Q ^= l2
                cand = cand & adj[u] & ~l2
                order.append(u)
                bnd.append(k)
        size = len(cur)
        for i in range(len(order) - 1, -1, -1):
            if size + bnd[i] <= state["best"]:
                return
            v = order[i]
            bit = 1 << v
            newP = P & ~adj[v] & ~bit
            if newP:
                rec(newP, cur + [v])
                if state["abort"]:
                    return
            elif size + 1 > state["best"]:
                state["best"] = size + 1
                state["wit"] = cur + [v]
            P &= ~bit

    rec(P, [])
    return state["best"], state["wit"], state["nodes"], not state["abort"]
