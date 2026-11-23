"""Compare Clarke-Ferreira (2004/2006) step-by-step Levenshtein Decoding Distance (LD_d)
against exact simultaneous fixed-window read balls (B_t^indel and B_t^edit = Hawkins DecodeSphere).

Pure Python 3.12 standard library. No side effects on import.
"""
import itertools
import json
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

Word = Tuple[int, ...]


def cf_step_indels(w: Word, q: int) -> Set[Word]:
    """Single Clarke-Ferreira decoding insertion (I_d) or decoding deletion (D_d).

    Definition (Clarke & Ferreira, AFRICON 2004 p. 3 / SAIEE 2006 p. 148):
      - I_d: insert symbol at positions 1..n, immediately delete original symbol at position n.
      - D_d: delete symbol at positions 1..n, immediately insert random symbol at position n.
    """
    n = len(w)
    out: Set[Word] = set()
    for i in range(n):
        for a in range(q):
            out.add((w[:i] + (a,) + w[i:])[:n])
    for i in range(n):
        base = w[:i] + w[i + 1 :]
        for a in range(q):
            out.add(base + (a,))
    return out


def cf_step_edits(w: Word, q: int) -> Set[Word]:
    """Step-by-step CF operations extended with single substitutions."""
    n = len(w)
    out = cf_step_indels(w, q)
    for i in range(n):
        for a in range(q):
            if a != w[i]:
                out.add(w[:i] + (a,) + w[i + 1 :])
    return out


def bfs_ball(w: Word, t: int, step_fn, q: int) -> Set[Word]:
    seen: Set[Word] = {w}
    frontier: Set[Word] = {w}
    for _ in range(t):
        nxt: Set[Word] = set()
        for x in frontier:
            for y in step_fn(x, q):
                if y not in seen:
                    seen.add(y)
                    nxt.add(y)
        frontier = nxt
    return seen


def indel_edits1(w: Word, q: int) -> Set[Word]:
    out: Set[Word] = {w}
    n = len(w)
    for i in range(n):
        out.add(w[:i] + w[i + 1 :])
        for a in range(q):
            out.add(w[:i] + (a,) + w[i:])
    for a in range(q):
        out.add(w + (a,))
    return out


def full_edits1(w: Word, q: int) -> Set[Word]:
    out = indel_edits1(w, q)
    n = len(w)
    for i in range(n):
        for a in range(q):
            if a != w[i]:
                out.add(w[:i] + (a,) + w[i + 1 :])
    return out


def sim_window_ball(w: Word, t: int, edits1_fn, q: int) -> Set[Word]:
    """Exact simultaneous fixed-window read ball: apply <= t edits first, then win_n(x·z) once."""
    n = len(w)
    eb = bfs_ball(w, t, edits1_fn, q)
    out: Set[Word] = set()
    for x in eb:
        if len(x) >= n:
            out.add(x[:n])
        else:
            for tail in itertools.product(range(q), repeat=n - len(x)):
                out.add(x + tail)
    return out


def fmt(w: Word) -> str:
    return "".join(str(c) for c in w)


def run_comparison() -> Dict[str, object]:
    regimes: List[Dict[str, object]] = []
    for q, n, t in [(2, 5, 1), (2, 5, 2), (2, 6, 2), (2, 7, 2)]:
        words = list(itertools.product(range(q), repeat=n))
        cf_ind = {w: bfs_ball(w, t, cf_step_indels, q) for w in words}
        sim_ind = {w: sim_window_ball(w, t, indel_edits1, q) for w in words}
        cf_ed = {w: bfs_ball(w, t, cf_step_edits, q) for w in words}
        sim_ed = {w: sim_window_ball(w, t, full_edits1, q) for w in words}

        w_cf_ind_gt = 0
        w_sim_ind_gt = 0
        ex_w_ind: Optional[Tuple[str, str]] = None
        w_cf_ed_gt = 0
        w_sim_ed_gt = 0
        ex_w_ed: Optional[Tuple[str, str]] = None
        for w in words:
            d1 = cf_ind[w] - sim_ind[w]
            d2 = sim_ind[w] - cf_ind[w]
            if d1:
                w_cf_ind_gt += 1
                if ex_w_ind is None:
                    ex_w_ind = (fmt(w), fmt(min(d1)))
            if d2:
                w_sim_ind_gt += 1
            e1 = cf_ed[w] - sim_ed[w]
            e2 = sim_ed[w] - cf_ed[w]
            if e1:
                w_cf_ed_gt += 1
                if ex_w_ed is None:
                    ex_w_ed = (fmt(w), fmt(min(e1)))
            if e2:
                w_sim_ed_gt += 1

        p_cf_ind_gt = 0
        p_sim_ind_gt = 0
        ex_p_ind: Optional[Dict[str, str]] = None
        p_full_not_cf_ind = 0
        ex_p_sub_miss: Optional[Dict[str, str]] = None
        for i in range(len(words)):
            u = words[i]
            for j in range(i + 1, len(words)):
                v = words[j]
                c_cf = not cf_ind[u].isdisjoint(cf_ind[v])
                c_sim = not sim_ind[u].isdisjoint(sim_ind[v])
                c_full = not sim_ed[u].isdisjoint(sim_ed[v])
                if c_cf and not c_sim:
                    p_cf_ind_gt += 1
                    if ex_p_ind is None:
                        mid = min(cf_ind[u] & cf_ind[v])
                        ex_p_ind = {"u": fmt(u), "v": fmt(v), "cf_shared_midpoint": fmt(mid)}
                if c_sim and not c_cf:
                    p_sim_ind_gt += 1
                if c_full and not c_cf:
                    p_full_not_cf_ind += 1
                    if ex_p_sub_miss is None:
                        mid = min(sim_ed[u] & sim_ed[v])
                        ex_p_sub_miss = {"u": fmt(u), "v": fmt(v), "full_edit_shared_window": fmt(mid)}

        regimes.append({
            "q": q,
            "n": n,
            "t": t,
            "total_words": len(words),
            "indel_words_cf_ball_strictly_larger": w_cf_ind_gt,
            "indel_words_sim_ball_strictly_larger": w_sim_ind_gt,
            "indel_word_example": ex_w_ind,
            "indel_pairs_cf_conflict_not_sim": p_cf_ind_gt,
            "indel_pairs_sim_conflict_not_cf": p_sim_ind_gt,
            "indel_pair_example": ex_p_ind,
            "full_edit_pairs_missed_by_cf_indel": p_full_not_cf_ind,
            "full_edit_miss_example": ex_p_sub_miss,
            "edit_ext_words_cf_ball_strictly_larger": w_cf_ed_gt,
            "edit_ext_words_sim_ball_strictly_larger": w_sim_ed_gt,
            "edit_ext_word_example": ex_w_ed,
        })

    return {
        "description": "Comparison of Clarke-Ferreira (2004/2006) step-by-step LD_d vs exact simultaneous fixed-window read balls",
        "regimes": regimes,
    }


if __name__ == "__main__":
    res = run_comparison()
    out_path = Path("results") / "verify_cf_ldd.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(res, indent=2))
