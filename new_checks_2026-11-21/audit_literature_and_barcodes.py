"""Literature-gate checks (Hawkins FREE divergence vs SL vs read-ball disjointness)
and empirical DNA barcode-design audits (DNABarcodes-style greedy d_SL >= 2t+1).

Pure Python 3.12 standard library only. Safe to import (no execution at import time).
Outputs machine-readable JSON to result_audits.json when executed as __main__.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import random
import time
from collections import defaultdict
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

ALPHABET = "ACGT"
CHAR_TO_INT = {c: i for i, c in enumerate(ALPHABET)}
Word = Tuple[int, ...]


def str_to_word(s: str) -> Word:
    return tuple(CHAR_TO_INT[c] for c in s.strip().upper())


def word_to_str(w: Sequence[int]) -> str:
    return "".join(ALPHABET[c] for c in w)


def word_to_int(w: Sequence[int]) -> int:
    val = 0
    for c in w:
        val = (val << 2) | c
    return val


def int_to_str(val: int, n: int) -> str:
    chars = [""] * n
    for i in range(n - 1, -1, -1):
        chars[i] = ALPHABET[val & 3]
        val >>= 2
    return "".join(chars)


def max_homopolymer_run(w: Sequence[int]) -> int:
    if not w:
        return 0
    best = cur = 1
    prev = w[0]
    for c in w[1:]:
        if c == prev:
            cur += 1
            if cur > best:
                best = cur
        else:
            prev = c
            cur = 1
    return best


def gc_ok(w: Sequence[int], min_frac: float = 0.40, max_frac: float = 0.60) -> bool:
    # C = 1, G = 2 in ACGT
    gc = sum(1 for c in w if c == 1 or c == 2)
    n = len(w)
    lo = math.ceil(min_frac * n - 1e-12)
    hi = math.floor(max_frac * n + 1e-12)
    return lo <= gc <= hi


def bio_filter_ok(w: Sequence[int], max_h: int = 2) -> bool:
    return max_homopolymer_run(w) <= max_h and gc_ok(w, 0.40, 0.60)


def lev(a: Sequence[int], b: Sequence[int]) -> int:
    la, lb = len(a), len(b)
    prev = list(range(lb + 1))
    for i in range(1, la + 1):
        curr = [i] + [0] * lb
        ai = a[i - 1]
        for j in range(1, lb + 1):
            cost = 0 if ai == b[j - 1] else 1
            d1 = prev[j] + 1
            d2 = curr[j - 1] + 1
            d3 = prev[j - 1] + cost
            curr[j] = d1 if d1 <= d2 and d1 <= d3 else (d2 if d2 <= d3 else d3)
        prev = curr
    return prev[lb]


def seqlev(a: Sequence[int], b: Sequence[int]) -> int:
    """Exact sequence-Levenshtein distance of Buschmann & Bystrykh (2013)."""
    la, lb = len(a), len(b)
    prev = list(range(lb + 1))
    best = prev[lb]
    for i in range(1, la + 1):
        curr = [i] + [0] * lb
        ai = a[i - 1]
        for j in range(1, lb + 1):
            cost = 0 if ai == b[j - 1] else 1
            d1 = prev[j] + 1
            d2 = curr[j - 1] + 1
            d3 = prev[j - 1] + cost
            curr[j] = d1 if d1 <= d2 and d1 <= d3 else (d2 if d2 <= d3 else d3)
        if curr[lb] < best:
            best = curr[lb]
        prev = curr
    row_min = min(prev)
    return row_min if row_min < best else best


def seqlev_ge(a: Sequence[int], b: Sequence[int], thresh: int) -> bool:
    """Exact fast check for seqlev(a, b) >= thresh using early row-min abort."""
    # Note: in DP table D, row minimum is non-decreasing with i? No, deletions can drop?
    # Wait: D[i][j] >= |i - j|? No, we can still abort if min(curr) >= thresh AND
    # remaining rows cannot reduce min below thresh? No, matching future chars preserves D[i][j],
    # so min_j D[i][j] is non-decreasing in i!
    # Proof: every transition from row i-1 to row i is:
    #   D[i][j] = min(D[i-1][j]+1, D[i][j-1]+1, D[i-1][j-1]+cost).
    # By induction on j, D[i][j] >= min_k D[i-1][k] for all j!
    # Therefore min_j D[i][j] is monotonically non-decreasing in i!
    # Wait: what about D[i][lb] for earlier rows? We already checked curr[lb] < thresh!
    # If at some row i, min(curr) >= thresh, then for ALL i' >= i and ALL j, D[i'][j] >= thresh,
    # so neither D[i'][lb] nor D[la][j] can EVER be < thresh! Exact early abort!
    la, lb = len(a), len(b)
    prev = list(range(lb + 1))
    if prev[lb] < thresh:
        return False
    for i in range(1, la + 1):
        curr = [i] + [0] * lb
        ai = a[i - 1]
        row_min = i
        for j in range(1, lb + 1):
            cost = 0 if ai == b[j - 1] else 1
            d1 = prev[j] + 1
            d2 = curr[j - 1] + 1
            d3 = prev[j - 1] + cost
            v = d1 if d1 <= d2 and d1 <= d3 else (d2 if d2 <= d3 else d3)
            curr[j] = v
            if v < row_min:
                row_min = v
        if curr[lb] < thresh:
            return False
        if row_min >= thresh:
            return True
        prev = curr
    return min(prev) >= thresh


def edits_one(w: Word, q: int = 4) -> Set[Word]:
    out: Set[Word] = {w}
    n = len(w)
    for i in range(n):
        out.add(w[:i] + w[i + 1 :])
        wi = w[i]
        for a in range(q):
            out.add(w[:i] + (a,) + w[i:])
            if a != wi:
                out.add(w[:i] + (a,) + w[i + 1 :])
    for a in range(q):
        out.add(w + (a,))
    return out


def edit_ball(w: Word, t: int, q: int = 4) -> Set[Word]:
    seen: Set[Word] = {w}
    frontier: Set[Word] = {w}
    for _ in range(t):
        nxt: Set[Word] = set()
        for x in frontier:
            for y in edits_one(x, q):
                if y not in seen:
                    seen.add(y)
                    nxt.add(y)
        frontier = nxt
    return seen


def window_ball_words(w: Word, t: int, q: int = 4) -> Set[Word]:
    """Exact read ball B_t(w) as a set of length-n tuples over {0..q-1}."""
    n = len(w)
    eb = edit_ball(w, t, q)
    out: Set[Word] = set()
    for x in eb:
        lx = len(x)
        if lx >= n:
            out.add(x[:n])
        else:
            for tail in itertools.product(range(q), repeat=n - lx):
                out.add(x + tail)
    return out


def window_ball_ints_q4(w: Word, t: int) -> Set[int]:
    """Exact read ball B_t(w) for q=4 encoded as 2n-bit integers."""
    n = len(w)
    eb = edit_ball(w, t, 4)
    out: Set[int] = set()
    for x in eb:
        lx = len(x)
        if lx >= n:
            val = 0
            for c in x[:n]:
                val = (val << 2) | c
            out.add(val)
        else:
            base = 0
            for c in x:
                base = (base << 2) | c
            diff = n - lx
            shift = 2 * diff
            prefix = base << shift
            for tail in range(1 << shift):
                out.add(prefix | tail)
    return out


def find_prefix_collision(eu: Set[Word], ev: Set[Word]) -> Optional[Tuple[Word, Word]]:
    """Return (x_u, x_v) in eu x ev where one is a prefix of the other, or None."""
    # Group ev by length for faster lookup
    by_len_v: Dict[int, Set[Word]] = defaultdict(set)
    for b in ev:
        by_len_v[len(b)].add(b)
    v_lens = sorted(by_len_v.keys())
    for a in eu:
        la = len(a)
        # Check if any b in ev is a prefix of a (len(b) <= la)
        for lb in v_lens:
            if lb > la:
                break
            pref = a[:lb]
            if pref in by_len_v[lb]:
                return (a, pref)
    # Check if any a in eu is a strict prefix of b in ev
    by_len_u: Dict[int, Set[Word]] = defaultdict(set)
    for a in eu:
        by_len_u[len(a)].add(a)
    u_lens = sorted(by_len_u.keys())
    for b in ev:
        lb = len(b)
        for la in u_lens:
            if la >= lb:
                break
            pref = b[:la]
            if pref in by_len_u[la]:
                return (pref, b)
    return None


def explain_window_path(w: Word, target: Word, t: int, q: int = 4) -> Optional[Dict[str, object]]:
    """Find an explicit shortest edit sequence of <= t edits from w to x whose
    length-n window (padded/truncated on the right) equals target.
    """
    n = len(w)
    # BFS over edit states keeping path of edits
    # State: word -> (steps, edit_descriptions)
    visited: Dict[Word, List[str]] = {w: []}
    frontier: List[Word] = [w]

    def matches_window(x: Word) -> Optional[str]:
        if len(x) >= n and x[:n] == target:
            if len(x) == n:
                return f"exact length-{n} word {word_to_str(x)}"
            return f"truncate {word_to_str(x)} to first {n} bases -> {word_to_str(target)}"
        if len(x) < n and target[: len(x)] == x:
            pad = word_to_str(target[len(x) :])
            return f"pad {word_to_str(x)} on right with context '{pad}' -> {word_to_str(target)}"
        return None

    m0 = matches_window(w)
    if m0 is not None:
        return {"edits": [], "intermediate": word_to_str(w), "window_step": m0}

    for step in range(1, t + 1):
        nxt: List[Word] = []
        for x in frontier:
            path = visited[x]
            lx = len(x)
            # Generate 1-edit neighbors with human-readable descriptions
            # Deletions
            for i in range(lx):
                y = x[:i] + x[i + 1 :]
                if y not in visited:
                    desc = f"del pos {i + 1} ({ALPHABET[x[i]]})"
                    new_path = path + [desc]
                    m = matches_window(y)
                    if m is not None:
                        return {
                            "num_edits": step,
                            "edits": new_path,
                            "intermediate": word_to_str(y),
                            "window_step": m,
                        }
                    visited[y] = new_path
                    nxt.append(y)
            # Substitutions
            for i in range(lx):
                for a in range(q):
                    if a != x[i]:
                        y = x[:i] + (a,) + x[i + 1 :]
                        if y not in visited:
                            desc = f"sub pos {i + 1} ({ALPHABET[x[i]]}->{ALPHABET[a]})"
                            new_path = path + [desc]
                            m = matches_window(y)
                            if m is not None:
                                return {
                                    "num_edits": step,
                                    "edits": new_path,
                                    "intermediate": word_to_str(y),
                                    "window_step": m,
                                }
                            visited[y] = new_path
                            nxt.append(y)
            # Insertions
            for i in range(lx + 1):
                for a in range(q):
                    y = x[:i] + (a,) + x[i:]
                    if y not in visited:
                        desc = f"ins {ALPHABET[a]} before pos {i + 1}" if i < lx else f"ins {ALPHABET[a]} at end"
                        new_path = path + [desc]
                        m = matches_window(y)
                        if m is not None:
                            return {
                                "num_edits": step,
                                "edits": new_path,
                                "intermediate": word_to_str(y),
                                "window_step": m,
                            }
                        visited[y] = new_path
                        nxt.append(y)
        frontier = nxt
    return None


# =============================================================================
# PART 1: EXACT HAWKINS ET AL. (PNAS 2018) FREE DIVERGENCE VS SL VS BALL AUDIT
# =============================================================================

def audit_free_divergence_semantics(q: int, n: int, t: int = 1) -> Dict[str, object]:
    """Exhaustively compare:
      - seqlev(u, v) (Buschmann & Bystrykh 2013, falsely equated to FreeDiv in old audit_free.py)
      - free_div_single(u, v) = min {m : v in B_m(u)} (Hawkins et al. PNAS 2018 FRE m-edit)
      - B_t(u) ∩ B_t(v) == ∅ (exact zero-error fixed-window decodability / disjoint DecodeSpheres)
    Specifically tests:
      1. Whether free_div_single == seqlev at equal length (refutes audit_free.py!)
      2. Whether free_div_single is symmetric
      3. Whether free_div_single violates the triangle inequality
      4. Whether EncodeSphere criterion (free_div_single(u, v) >= 2t + 1) equals
         or is strictly weaker/stronger than B_t(u) ∩ B_t(v) == ∅!
      5. Whether B_{2t}(u) equals the 2-hop composition {w : B_t(u) ∩ B_t(w) != ∅}.
    """
    words = list(itertools.product(range(q), repeat=n))
    m_words = len(words)
    idx_of = {w: i for i, w in enumerate(words)}

    # Build B_t(w) and B_{2t}(w) as sets of word indices
    bt_sets: List[Set[int]] = []
    b2t_sets: List[Set[int]] = []
    for w in words:
        bt = {idx_of[y] for y in window_ball_words(w, t, q)}
        b2t = {idx_of[y] for y in window_ball_words(w, 2 * t, q)}
        bt_sets.append(bt)
        b2t_sets.append(b2t)

    # Check symmetry of B_t and B_{2t} (i.e. FreeDiv <= t and FreeDiv <= 2t)
    bt_asymm = 0
    b2t_asymm = 0
    for i in range(m_words):
        for j in bt_sets[i]:
            if i not in bt_sets[j]:
                bt_asymm += 1
        for j in b2t_sets[i]:
            if i not in b2t_sets[j]:
                b2t_asymm += 1

    # Compare all unordered pairs (i, j)
    total_pairs = m_words * (m_words - 1) // 2
    sl_ge_2t1 = 0
    sl_ge_2t1_ball_coll = 0
    freediv_ge_2t1 = 0
    freediv_ge_2t1_ball_coll = 0
    freediv_le_2t_ball_disj = 0
    sl_vs_freediv_threshold_diffs = 0
    sl_le_2t_freediv_gt_2t = 0
    sl_gt_2t_freediv_le_2t = 0

    ex_freediv_ne_sl_a = None  # SL >= 2t+1 but FreeDiv <= 2t
    ex_freediv_ne_sl_b = None  # SL <= 2t but FreeDiv >= 2t+1
    ex_freediv_encode_fail = None  # FreeDiv >= 2t+1 yet B_t(u) & B_t(v) != empty
    ex_freediv_encode_conservative = None  # FreeDiv <= 2t yet B_t(u) & B_t(v) == empty

    # Precompute bitmasks for blazing-fast intersection checks
    bt_masks = [0] * m_words
    for i in range(m_words):
        mask = 0
        for j in bt_sets[i]:
            mask |= 1 << j
        bt_masks[i] = mask

    for i in range(m_words):
        u = words[i]
        mi = bt_masks[i]
        b2i = b2t_sets[i]
        for j in range(i + 1, m_words):
            v = words[j]
            sl = seqlev(u, v)
            sl_ok = sl >= 2 * t + 1
            fd_ok = j not in b2i  # exact FreeDiv(u, v) >= 2t + 1
            ball_inter = (mi & bt_masks[j]) != 0

            if sl_ok:
                sl_ge_2t1 += 1
                if ball_inter:
                    sl_ge_2t1_ball_coll += 1
            if fd_ok:
                freediv_ge_2t1 += 1
                if ball_inter:
                    freediv_ge_2t1_ball_coll += 1
                    if ex_freediv_encode_fail is None:
                        common_idx = (mi & bt_masks[j]).bit_length() - 1
                        ex_freediv_encode_fail = {
                            "u": word_to_str(u),
                            "v": word_to_str(v),
                            "d_L": lev(u, v),
                            "d_SL": sl,
                            "colliding_window": word_to_str(words[common_idx]),
                            "note": f"FreeDiv(u,v) >= {2*t+1} (v not in B_{2*t}(u)), yet colliding_window in B_{t}(u) & B_{t}(v)!",
                        }
            else:
                if not ball_inter:
                    freediv_le_2t_ball_disj += 1
                    if ex_freediv_encode_conservative is None:
                        ex_freediv_encode_conservative = {
                            "u": word_to_str(u),
                            "v": word_to_str(v),
                            "d_L": lev(u, v),
                            "d_SL": sl,
                            "note": f"FreeDiv(u,v) <= {2*t} (v in B_{2*t}(u)), yet B_{t}(u) & B_{t}(v) == empty!",
                        }

            if sl_ok != fd_ok:
                sl_vs_freediv_threshold_diffs += 1
                if sl_ok and not fd_ok:
                    sl_gt_2t_freediv_le_2t += 1
                    if ex_freediv_ne_sl_a is None:
                        ex_freediv_ne_sl_a = {
                            "u": word_to_str(u),
                            "v": word_to_str(v),
                            "d_L": lev(u, v),
                            "d_SL": sl,
                            "FreeDiv_le_2t": True,
                            "balls_intersect": ball_inter,
                        }
                else:
                    sl_le_2t_freediv_gt_2t += 1
                    if ex_freediv_ne_sl_b is None:
                        ex_freediv_ne_sl_b = {
                            "u": word_to_str(u),
                            "v": word_to_str(v),
                            "d_L": lev(u, v),
                            "d_SL": sl,
                            "FreeDiv_le_2t": False,
                            "balls_intersect": ball_inter,
                        }

    # Explicit check on our headline pair AACAC / ACGAA when q=4, n=5, t=1
    headline_check = None
    if q == 4 and n == 5 and t == 1:
        iu = idx_of[str_to_word("AACAC")]
        iv = idx_of[str_to_word("ACGAA")]
        ip = idx_of[str_to_word("AACGA")]
        headline_check = {
            "u": "AACAC",
            "v": "ACGAA",
            "p": "AACGA",
            "d_L_u_v": lev(words[iu], words[iv]),
            "d_SL_u_v": seqlev(words[iu], words[iv]),
            "p_in_B1_u": ip in bt_sets[iu],
            "p_in_B1_v": ip in bt_sets[iv],
            "v_in_B1_u": iv in bt_sets[iu],
            "v_in_B2_u": iv in b2t_sets[iu],
            "FreeDiv_u_v_gt_2": iv not in b2t_sets[iu],
            "triangle_ineq_violation": (ip in bt_sets[iu]) and (iv in bt_sets[ip]) and (iv not in b2t_sets[iu]),
        }

    return {
        "q": q,
        "n": n,
        "t": t,
        "num_words": m_words,
        "total_pairs": total_pairs,
        "B_t_asymmetric_pairs": bt_asymm,
        "B_2t_asymmetric_pairs": b2t_asymm,
        "pairs_SL_ge_2t1": sl_ge_2t1,
        "pairs_SL_ge_2t1_with_ball_collision": sl_ge_2t1_ball_coll,
        "pairs_FreeDiv_ge_2t1": freediv_ge_2t1,
        "pairs_FreeDiv_ge_2t1_with_ball_collision": freediv_ge_2t1_ball_coll,
        "pairs_FreeDiv_le_2t_with_disjoint_balls": freediv_le_2t_ball_disj,
        "pairs_where_SL_and_FreeDiv_disagree_on_2t1_threshold": sl_vs_freediv_threshold_diffs,
        "pairs_SL_ge_2t1_but_FreeDiv_le_2t": sl_gt_2t_freediv_le_2t,
        "pairs_SL_le_2t_but_FreeDiv_ge_2t1": sl_le_2t_freediv_gt_2t,
        "witness_FreeDiv_encode_sphere_failure": ex_freediv_encode_fail,
        "witness_FreeDiv_encode_sphere_conservative": ex_freediv_encode_conservative,
        "witness_SL_ge_2t1_but_FreeDiv_le_2t": ex_freediv_ne_sl_a,
        "witness_SL_le_2t_but_FreeDiv_ge_2t1": ex_freediv_ne_sl_b,
        "headline_AACAC_ACGAA": headline_check,
    }


# =============================================================================
# PART 2: GREEDY DNABARCODES-STYLE GENERATION & DUAL-DECODER AUDIT
# =============================================================================

def generate_candidate_pool(
    n: int,
    filtered: bool,
    max_pool: Optional[int],
    order: str,
    seed: int,
) -> Tuple[List[Word], bool, int]:
    """Return (candidates, is_full_space, total_space_or_filtered_size)."""
    rng = random.Random(seed)
    total_raw = 4 ** n

    # Full enumeration when 4^n <= 65536 (n <= 8)
    if n <= 8:
        if filtered:
            pool = [w for w in itertools.product(range(4), repeat=n) if bio_filter_ok(w)]
        else:
            pool = list(itertools.product(range(4), repeat=n))
        full_size = len(pool)
        if max_pool is not None and len(pool) > max_pool:
            if order == "lex":
                # Deterministic evenly strided subsample preserving lexicographic order
                step = len(pool) / max_pool
                pool = [pool[int(i * step)] for i in range(max_pool)]
            else:
                pool = rng.sample(pool, max_pool)
            return pool, False, full_size
        if order == "rand":
            rng.shuffle(pool)
        return pool, True, full_size

    # For n = 9, 10: sample unique candidates without replacement
    assert max_pool is not None
    seen: Set[int] = set()
    pool_words: List[Word] = []
    # For lex order on sampled pool, sample deterministically then sort lexicographically
    while len(pool_words) < max_pool:
        val = rng.randrange(total_raw)
        if val in seen:
            continue
        seen.add(val)
        w = tuple((val >> (2 * (n - 1 - k))) & 3 for k in range(n))
        if (not filtered) or bio_filter_ok(w):
            pool_words.append(w)
    if order == "lex":
        pool_words.sort()
    return pool_words, False, total_raw


def greedy_sl_code(
    candidates: Sequence[Word],
    min_sl: int,
    target_size: Optional[int] = None,
) -> List[Word]:
    """Mimic DNABarcodes greedy codebook construction enforcing pairwise d_SL >= min_sl."""
    code: List[Word] = []
    for cand in candidates:
        ok = True
        for w in code:
            if not seqlev_ge(cand, w, min_sl):
                ok = False
                break
        if ok:
            code.append(cand)
            if target_size is not None and len(code) >= target_size:
                break
    return code


def greedy_ball_code(
    candidates: Sequence[Word],
    t: int,
    target_size: Optional[int] = None,
) -> List[Word]:
    """Greedy codebook construction enforcing exact pairwise window-ball disjointness."""
    code: List[Word] = []
    used: Set[int] = set()
    for cand in candidates:
        b = window_ball_ints_q4(cand, t)
        if used.isdisjoint(b):
            code.append(cand)
            used |= b
            if target_size is not None and len(code) >= target_size:
                break
    return code


def greedy_dl_code(
    candidates: Sequence[Word],
    min_dl: int,
    target_size: Optional[int] = None,
) -> List[Word]:
    """Greedy codebook construction enforcing Clarke-Ferreira / Theorem B d_L >= min_dl."""
    code: List[Word] = []
    for cand in candidates:
        ok = True
        for w in code:
            if lev(cand, w) < min_dl:
                ok = False
                break
        if ok:
            code.append(cand)
            if target_size is not None and len(code) >= target_size:
                break
    return code


def audit_codebook_dual(
    code: Sequence[Word],
    t: int,
    max_witnesses: int = 5,
    verify_all_pairs_sl: bool = True,
) -> Dict[str, object]:
    """Audit a quaternary barcode set under BOTH:
      - fixed-window extraction (B_t(u) ∩ B_t(v) != ∅) via exact inverted index
      - full-read decoding (prefix_compatible(E_t(u), E_t(v)))
    """
    m = len(code)
    n = len(code[0]) if m else 0
    total_pairs = m * (m - 1) // 2

    # 1. Exact fixed-window collision detection via inverted index over 2n-bit window ints
    inv: Dict[int, List[int]] = defaultdict(list)
    for idx, w in enumerate(code):
        for win_int in window_ball_ints_q4(w, t):
            inv[win_int].append(idx)

    colliding_pairs: Dict[Tuple[int, int], int] = {}
    for win_int, members in inv.items():
        if len(members) > 1:
            lm = len(members)
            for a_i in range(lm):
                u_i = members[a_i]
                for b_i in range(a_i + 1, lm):
                    v_i = members[b_i]
                    pair = (u_i, v_i) if u_i < v_i else (v_i, u_i)
                    if pair not in colliding_pairs:
                        colliding_pairs[pair] = win_int

    affected_barcodes: Set[int] = set()
    for i, j in colliding_pairs:
        affected_barcodes.add(i)
        affected_barcodes.add(j)

    # 2. Verify d_SL >= 2t+1 and compute min_d_L / min_d_SL (exact for <= 500 words; exact on colliding + sampled or full)
    min_dl: Optional[int] = None
    min_dsl: Optional[int] = None
    sl_violations = 0
    if verify_all_pairs_sl and m <= 600:
        for i in range(m):
            u = code[i]
            for j in range(i + 1, m):
                v = code[j]
                dsl = seqlev(u, v)
                if dsl < 2 * t + 1:
                    sl_violations += 1
                if min_dsl is None or dsl < min_dsl:
                    min_dsl = dsl
                dl = lev(u, v)
                if min_dl is None or dl < min_dl:
                    min_dl = dl
    else:
        # Always check all colliding pairs + certify SL >= 2t+1 on all pairs with fast seqlev_ge
        for i in range(m):
            u = code[i]
            for j in range(i + 1, m):
                if not seqlev_ge(u, code[j], 2 * t + 1):
                    sl_violations += 1
        for i, j in colliding_pairs:
            dl = lev(code[i], code[j])
            dsl = seqlev(code[i], code[j])
            if min_dl is None or dl < min_dl:
                min_dl = dl
            if min_dsl is None or dsl < min_dsl:
                min_dsl = dsl

    # 3. Exact full-read check on EVERY window-colliding pair
    # (Mathematically guaranteed complete: full-read ambiguity => window collision!)
    eb_cache: Dict[int, Set[Word]] = {}
    fullread_collisions = 0
    fullread_witnesses: List[Dict[str, object]] = []
    window_witnesses: List[Dict[str, object]] = []

    sorted_pairs = sorted(colliding_pairs.keys())
    for i, j in sorted_pairs:
        if i not in eb_cache:
            eb_cache[i] = edit_ball(code[i], t, 4)
        if j not in eb_cache:
            eb_cache[j] = edit_ball(code[j], t, 4)
        fr = find_prefix_collision(eb_cache[i], eb_cache[j])
        if fr is not None:
            fullread_collisions += 1
            if len(fullread_witnesses) < max_witnesses:
                fullread_witnesses.append({
                    "u": word_to_str(code[i]),
                    "v": word_to_str(code[j]),
                    "d_L": lev(code[i], code[j]),
                    "d_SL": seqlev(code[i], code[j]),
                    "prefix_compatible_pair": [word_to_str(fr[0]), word_to_str(fr[1])],
                })

        if len(window_witnesses) < max_witnesses:
            u = code[i]
            v = code[j]
            p_str = int_to_str(colliding_pairs[(i, j)], n)
            p_word = str_to_word(p_str)
            window_witnesses.append({
                "u": word_to_str(u),
                "v": word_to_str(v),
                "d_L": lev(u, v),
                "d_SL": seqlev(u, v),
                "colliding_window": p_str,
                "u_to_window": explain_window_path(u, p_word, t, 4),
                "v_to_window": explain_window_path(v, p_word, t, 4),
            })

    n_win_coll = len(colliding_pairs)
    return {
        "n": n,
        "t": t,
        "codebook_size": m,
        "total_pairs": total_pairs,
        "min_d_L": min_dl,
        "min_d_SL": min_dsl,
        "sl_rule_violations": sl_violations,
        "window_colliding_pairs": n_win_coll,
        "window_collision_pair_pct": round(100.0 * n_win_coll / total_pairs, 4) if total_pairs else 0.0,
        "affected_barcodes_window": len(affected_barcodes),
        "affected_barcode_pct": round(100.0 * len(affected_barcodes) / m, 2) if m else 0.0,
        "fullread_colliding_pairs": fullread_collisions,
        "window_safe": n_win_coll == 0,
        "fullread_safe": fullread_collisions == 0,
        "window_witnesses": window_witnesses,
        "fullread_witnesses": fullread_witnesses,
    }


def run_all_audits() -> Dict[str, object]:
    t0 = time.time()
    results: Dict[str, object] = {
        "meta": {
            "script": "new_checks_2026-11-21/audit_literature_and_barcodes.py",
            "alphabet": ALPHABET,
            "bio_filter": "max homopolymer run h <= 2 and GC in [40%, 60%]",
            "generated_at_epoch": int(t0),
        },
        "part1_hawkins_freediv_audit": [],
        "part2_dnabarcodes_greedy_audits": [],
        "part3_deployed_plate_benchmarks": [],
        "part4_three_tier_greedy_comparison": [],
    }

    # -------------------------------------------------------------------------
    # Part 1: Hawkins et al. (PNAS 2018) FREE divergence vs SL vs Read-Ball
    # -------------------------------------------------------------------------
    print("=== Part 1: Exhaustive Hawkins FreeDiv vs SL vs Read-Ball Audit ===")
    for q, n, t in [(2, 5, 1), (2, 6, 1), (2, 6, 2), (4, 4, 1), (4, 5, 1)]:
        res = audit_free_divergence_semantics(q=q, n=n, t=t)
        results["part1_hawkins_freediv_audit"].append(res)
        print(
            f"  q={q}, n={n}, t={t}: SL_ge_2t1_coll={res['pairs_SL_ge_2t1_with_ball_collision']}, "
            f"FreeDiv_ge_2t1_coll={res['pairs_FreeDiv_ge_2t1_with_ball_collision']}, "
            f"FreeDiv_le_2t_disj={res['pairs_FreeDiv_le_2t_with_disjoint_balls']}, "
            f"SL!=FreeDiv_on_2t1={res['pairs_where_SL_and_FreeDiv_disagree_on_2t1_threshold']}"
        )

    # -------------------------------------------------------------------------
    # Part 2: Greedy d_SL >= 2t+1 DNA Barcode Audits (n = 5..10, t = 1, 2)
    # -------------------------------------------------------------------------
    print("\n=== Part 2: Empirical Greedy d_SL >= 2t+1 Barcode Audits ===")
    # Pool size schedule: full space for n=5..7 (all) and n=8 (bio_filtered or t=2);
    # large reproducible pools for n=8..10 where full space is huge.
    configs = [
        # (n, t, filtered, max_pool, target_size)
        (5, 1, False, None, None),
        (5, 1, True, None, None),
        (6, 1, False, None, None),
        (6, 1, True, None, None),
        (7, 1, False, None, None),
        (7, 1, True, None, None),
        (8, 1, False, 15000, None),
        (8, 1, True, None, None),     # full bio_filtered space at n=8 (~18k words)
        (9, 1, False, 15000, 384),    # realistic large pool capped at 384-plex
        (9, 1, True, 15000, 384),
        (10, 1, False, 15000, 384),
        (10, 1, True, 15000, 384),
        # t = 2 (d_SL >= 5)
        (5, 2, False, None, None),
        (6, 2, False, None, None),
        (6, 2, True, None, None),
        (7, 2, False, None, None),
        (7, 2, True, None, None),
        (8, 2, False, None, None),    # full space at n=8, t=2 (code size small!)
        (8, 2, True, None, None),
        (9, 2, False, 20000, None),
        (9, 2, True, 20000, None),
        (10, 2, False, 20000, 96),
        (10, 2, True, 20000, 96),
    ]

    for n, t, filtered, max_pool, target_size in configs:
        filter_label = "h<=2_GC40-60" if filtered else "unconstrained"
        for order, seed in [("lex", 42), ("rand", 101)]:
            cands, is_full, space_size = generate_candidate_pool(
                n=n, filtered=filtered, max_pool=max_pool, order=order, seed=seed
            )
            code = greedy_sl_code(cands, min_sl=2 * t + 1, target_size=target_size)
            audit = audit_codebook_dual(code, t=t, max_witnesses=3)
            entry = {
                "n": n,
                "t": t,
                "min_d_SL_rule": 2 * t + 1,
                "filter": filter_label,
                "method": f"{order}_greedy",
                "seed": seed,
                "candidate_pool_size": len(cands),
                "full_space": is_full,
                "ambient_space_size": space_size,
                "target_cap": target_size,
                **audit,
            }
            results["part2_dnabarcodes_greedy_audits"].append(entry)
            print(
                f"  n={n:2d} t={t} {filter_label:13s} {order:4s}: |C|={audit['codebook_size']:3d}, "
                f"win_coll={audit['window_colliding_pairs']:5d}/{audit['total_pairs']:6d} "
                f"({audit['window_collision_pair_pct']:5.2f}%), "
                f"affected={audit['affected_barcodes_window']:3d}/{audit['codebook_size']:3d} "
                f"({audit['affected_barcode_pct']:5.1f}%), fr_coll={audit['fullread_colliding_pairs']}"
            )

    # -------------------------------------------------------------------------
    # Part 3: Standard Deployed Plate Sizes (96-plex & 384-plex, n=8,9,10, t=1)
    # -------------------------------------------------------------------------
    print("\n=== Part 3: Standard 96-plex / 384-plex Bio-Filtered Plate Audits (t=1) ===")
    for n in [8, 9, 10]:
        for plate_size in [96, 384]:
            if n == 8 and plate_size == 384:
                # Check if bio-filtered n=8 even reaches 384; if not, skip cap
                pass
            cands, is_full, space_size = generate_candidate_pool(
                n=n, filtered=True, max_pool=25000 if n >= 9 else None, order="rand", seed=2026 + n
            )
            code = greedy_sl_code(cands, min_sl=3, target_size=plate_size)
            audit = audit_codebook_dual(code, t=1, max_witnesses=3)
            entry = {
                "n": n,
                "t": 1,
                "target_plate_size": plate_size,
                "filter": "h<=2_GC40-60",
                "method": "rand_greedy",
                "candidate_pool_size": len(cands),
                "full_space": is_full,
                **audit,
            }
            results["part3_deployed_plate_benchmarks"].append(entry)
            print(
                f"  n={n:2d} plate={plate_size:3d} (got {audit['codebook_size']:3d}): "
                f"win_coll={audit['window_colliding_pairs']:4d}, "
                f"affected={audit['affected_barcodes_window']:3d}/{audit['codebook_size']:3d} "
                f"({audit['affected_barcode_pct']:5.1f}%), fr_coll={audit['fullread_colliding_pairs']}"
            )

    # -------------------------------------------------------------------------
    # Part 4: Same-Pool Three-Tier Size vs Safety Comparison (SL vs Ball vs CF)
    # -------------------------------------------------------------------------
    print("\n=== Part 4: Same-Pool Three-Tier Comparison (d_SL>=2t+1 vs Ball vs d_L>=4t+1) ===")
    for n, t, filtered in [
        (5, 1, False),
        (5, 1, True),
        (6, 1, False),
        (6, 1, True),
        (7, 1, True),
        (8, 2, True),
    ]:
        filter_label = "h<=2_GC40-60" if filtered else "unconstrained"
        cands, is_full, _ = generate_candidate_pool(n=n, filtered=filtered, max_pool=None, order="rand", seed=77)
        c_sl = greedy_sl_code(cands, min_sl=2 * t + 1)
        c_ball = greedy_ball_code(cands, t=t)
        c_cf = greedy_dl_code(cands, min_dl=4 * t + 1)

        a_sl = audit_codebook_dual(c_sl, t=t, max_witnesses=1)
        a_ball = audit_codebook_dual(c_ball, t=t, max_witnesses=1)
        a_cf = audit_codebook_dual(c_cf, t=t, max_witnesses=1)

        row = {
            "n": n,
            "t": t,
            "filter": filter_label,
            "full_space": is_full,
            "sl_greedy_size": len(c_sl),
            "sl_window_colliding_pairs": a_sl["window_colliding_pairs"],
            "sl_affected_barcode_pct": a_sl["affected_barcode_pct"],
            "ball_greedy_size": len(c_ball),
            "ball_window_safe": a_ball["window_safe"],
            "cf_dl_4t1_greedy_size": len(c_cf),
            "cf_window_safe": a_cf["window_safe"],
        }
        results["part4_three_tier_greedy_comparison"].append(row)
        print(
            f"  n={n} t={t} {filter_label:13s}: SL={len(c_sl):3d} (coll={a_sl['window_colliding_pairs']:4d}, "
            f"aff={a_sl['affected_barcode_pct']:5.1f}%), Ball={len(c_ball):3d} (safe={a_ball['window_safe']}), "
            f"CF(d_L>={4*t+1})={len(c_cf):3d} (safe={a_cf['window_safe']})"
        )

    results["meta"]["elapsed_seconds"] = round(time.time() - t0, 2)
    return results


if __name__ == "__main__":
    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(out_dir, "result_audits.json")
    data = run_all_audits()
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2)
    print(f"\nSaved audit results to {out_path} in {data['meta']['elapsed_seconds']}s.")
