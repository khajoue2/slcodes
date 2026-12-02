"""Exact multi-tier DNA barcode collision engine (Hamming, isolated Levenshtein,
full-read sequence-Levenshtein, and fixed-window read-ball channels).

Key mathematical foundations (verified in slcodes):
1. Universal channel hierarchy (for all q, n, t and equal-length u, v):
       d_H(u,v) <= 2t  =>  d_L(u,v) <= 2t  =>  d_SL(u,v) <= 2t  =>  B_t(u) ∩ B_t(v) != empty.
   Therefore, finding the exact fixed-window collision graph E_win automatically captures
   100% of collisions across ALL four decoders simultaneously, and each discovered pair
   is classified into all four tiers + flagged if `silent_window_only` (d_SL >= 2t+1 yet
   B_t(u) ∩ B_t(v) != empty).
2. Prefix-partitioned exact B_1(w) hashing for t = 1, q = 4:
   Partitions the length-n window space by its k-base prefix (4^k buckets, e.g. k=4 -> 256
   or k=5 -> 1024). Every barcode emits only the exact windows landing in bucket b (zero
   redundant ball work, O(1/4^k) peak RAM, cleanly parallelizable across CPU cores).
   Scales cleanly from 96-plex plates to multi-million 10x Genomics whitelists in pure Python 3.12.
3. Exact O(n * t^3) 3-way banded DP (Theorem E) + DP-box (Theorem D) + d_L >= 4t+1 (Theorem B)
   for general t >= 2.
4. Human-readable edit-path witness explainer showing exact single-base edits u -> p and v -> p.
"""
from __future__ import annotations

from array import array
from concurrent.futures import ProcessPoolExecutor
import functools
import gc
import itertools
import time
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

ALPHABET = "ACGT"
BASE_TO_INT: Dict[str, int] = {"A": 0, "C": 1, "G": 2, "T": 3}
INT_TO_BASE: Tuple[str, ...] = ("A", "C", "G", "T")
Word = Tuple[int, ...]

CHANNELS = ("windowed", "full-read", "isolated", "hamming")


def _gc_paused(func):
    """Run `func` with the cyclic garbage collector paused (restored afterwards).

    The scans build millions of long-lived ints, tuples and dict entries and no reference cycles;
    generational GC passes over them cost about half the single-process scan time at 500K barcodes
    (measured 41 s -> 20 s) without freeing anything. Reference counting still frees temporaries.
    """

    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        was_enabled = gc.isenabled()
        gc.disable()
        try:
            return func(*args, **kwargs)
        finally:
            if was_enabled:
                gc.enable()

    return wrapper


# ---------------------------------------------------------------------------
# Fast 2-bit DNA encoding & exact distances
# ---------------------------------------------------------------------------

def dna_to_int(seq: str) -> int:
    v = 0
    for c in seq:
        v = (v << 2) | BASE_TO_INT[c]
    return v


def int_to_dna(val: int, n: int) -> str:
    out = [""] * n
    for i in range(n - 1, -1, -1):
        out[i] = INT_TO_BASE[val & 3]
        val >>= 2
    return "".join(out)


def dna_to_word(seq: str) -> Word:
    return tuple(BASE_TO_INT[c] for c in seq)


def word_to_dna(w: Sequence[int]) -> str:
    return "".join(INT_TO_BASE[c] for c in w)


def hamming_str(a: str, b: str) -> int:
    return sum(1 for x, y in zip(a, b) if x != y) + abs(len(a) - len(b))


def dp_distances(a: Sequence[int] | str, b: Sequence[int] | str, t: int = 1) -> Tuple[int, int, int]:
    """Compute (d_L(a, b), d_SL(a, b), d_box_t(a, b)) in one Wagner-Fischer pass."""
    la, lb = len(a), len(b)
    i_lo = max(0, la - t)
    j_lo = max(0, lb - t)
    prev = list(range(lb + 1))
    min_last_col = prev[lb]
    min_box = min(prev[j_lo:]) if i_lo == 0 else la + lb

    for i in range(1, la + 1):
        curr = [i] + [0] * lb
        ai = a[i - 1]
        for j in range(1, lb + 1):
            v = prev[j] + 1
            v2 = curr[j - 1] + 1
            if v2 < v:
                v = v2
            v3 = prev[j - 1] + (0 if ai == b[j - 1] else 1)
            if v3 < v:
                v = v3
            curr[j] = v
        if curr[lb] < min_last_col:
            min_last_col = curr[lb]
        if i >= i_lo:
            rb = min(curr[j_lo:])
            if rb < min_box:
                min_box = rb
        prev = curr

    d_l = prev[lb]
    d_sl = min(min(prev), min_last_col)
    d_box = min(d_sl, min_box)
    return d_l, d_sl, d_box


def window_ball_ints_t1(w_int: int, n: int) -> Set[int]:
    """Exact packed-int B_1(w) over Sigma_4^n (zero-edit + sub + del+pad + ins+trunc)."""
    out: Set[int] = {w_int}
    for i in range(n):
        shift = 2 * (n - 1 - i)
        low_mask = (1 << shift) - 1
        high_part = (w_int >> (shift + 2)) << (shift + 2)
        low_part = w_int & low_mask
        cur = (w_int >> shift) & 3

        # 1) Substitutions at position i
        for a in range(4):
            if a != cur:
                out.add(high_part | (a << shift) | low_part)

        # 2) Deletion at position i + right-pad c in {0..3}
        del_base = high_part | (low_part << 2)
        out.add(del_base)
        out.add(del_base | 1)
        out.add(del_base | 2)
        out.add(del_base | 3)

        # 3) Insertion before position i + right-truncate last base
        tail_trunc = (w_int & ((1 << (shift + 2)) - 1)) >> 2
        ins_base = high_part | tail_trunc
        out.add(ins_base)
        out.add(ins_base | (1 << shift))
        out.add(ins_base | (2 << shift))
        out.add(ins_base | (3 << shift))

    return out


def hamming_ball_ints_t1(w_int: int, n: int) -> List[int]:
    """Exact radius-1 Hamming ball H_1(w) as packed 2n-bit ints (size 1 + 3n)."""
    out = [w_int]
    for i in range(n):
        shift = 2 * (n - 1 - i)
        cur = (w_int >> shift) & 3
        cleared = w_int & ~(3 << shift)
        for a in range(4):
            if a != cur:
                out.append(cleared | (a << shift))
    return out


def hamming_ball_ints_t2(w_int: int, n: int) -> Set[int]:
    """Exact radius-2 Hamming ball H_2(w) as packed 2n-bit ints (size 1 + 3n + 9*n*(n-1)/2)."""
    out: Set[int] = {w_int}
    shifts = [2 * (n - 1 - i) for i in range(n)]
    orig = [(w_int >> sh) & 3 for sh in shifts]
    for i in range(n):
        shi = shifts[i]
        oi = orig[i]
        base_i = w_int & ~(3 << shi)
        for ai in range(4):
            if ai == oi:
                continue
            w1 = base_i | (ai << shi)
            out.add(w1)
            for j in range(i + 1, n):
                shj = shifts[j]
                oj = orig[j]
                base_ij = w1 & ~(3 << shj)
                for aj in range(4):
                    if aj != oj:
                        out.add(base_ij | (aj << shj))
    return out


def window_two_hop_ball_ints_t1(w_int: int, n: int) -> Set[int]:
    """Return B_1(B_1(w)) = {v in Sigma_4^n : B_1(w) ∩ B_1(v) != empty}.

    Exact by symmetry of d_SL: p in B_1(v) <=> d_SL(v, p) <= 1 <=> d_SL(p, v) <= 1 <=> v in B_1(p).
    Enables O(1)-memory exact collision testing of a candidate replacement against a
    multi-million-barcode whitelist set in ~1-2 ms.
    """
    b1 = window_ball_ints_t1(w_int, n)
    b2: Set[int] = set(b1)
    for p in b1:
        b2 |= window_ball_ints_t1(p, n)
    return b2


def explain_window_edit_t1(src: str, win: str) -> str:
    """Return a concise human-readable explanation of how `src` produces window `win` in <=1 edit."""
    n = len(src)
    if src == win:
        return "exact (0 edits)"
    # Check 1 substitution
    diffs = [i for i in range(n) if src[i] != win[i]]
    if len(diffs) == 1:
        i = diffs[0]
        return f"sub@{i}:{src[i]}->{win[i]}"
    # Check 1 deletion at pos i + right-pad win[-1]
    for i in range(n):
        if src[:i] + src[i + 1 :] == win[:-1]:
            return f"del@{i}({src[i]})+pad({win[-1]})"
    # Check 1 insertion of win[i] before pos i + right-trunc src[-1]
    for i in range(n):
        if src[:i] + win[i] + src[i : n - 1] == win:
            return f"ins@{i}({win[i]})+trunc({src[-1]})"
    return "multi-edit(>1)"


# ---------------------------------------------------------------------------
# Exact O(n * t^3) 3-way banded DP for general t >= 1 (Theorem E)
# ---------------------------------------------------------------------------

def window_overlap_dp(u: str, v: str, t: int) -> Tuple[bool, Optional[str]]:
    """Exact O(n * t^3) decision & witness reconstruction for B_t(u) ∩ B_t(v) != empty."""
    n = len(u)
    assert len(v) == n
    if t == 0:
        return (True, u) if u == v else (False, None)

    d_l, d_sl, d_box = dp_distances(u, v, t)
    if d_l >= 4 * t + 1 or d_box >= 2 * t + 1:
        return False, None

    # Banded DP over window position r = 0..n:
    # state = (i, j) with |i - r| <= t, |j - r| <= t, 0 <= i, j <= n
    # value = (cost_u, cost_v) Pareto frontier or exact min cost_v for each (i, j, cost_u <= t).
    # Using exact map: (i, j, cu) -> (min_cv, backpointer)
    # Transitions advance r -> r + 1 by emitting one window base `a` in {u[i], v[j], other}
    # (alphabet-independent: at most 3 choices for `a`: u[i] if i<n, v[j] if j<n, plus fresh symbol).
    # First handle epsilon-moves (deletions from u or v without consuming r):
    def relax_deletions(
        layer: Dict[Tuple[int, int, int], Tuple[int, Optional[Tuple[int, int, int, str]]]],
        r: int,
    ) -> Dict[Tuple[int, int, int], Tuple[int, Optional[Tuple[int, int, int, str]]]]:
        # Propagate deletions in increasing (i + j) order
        max_i = min(n, r + t)
        max_j = min(n, r + t)
        min_i = max(0, r - t)
        min_j = max(0, r - t)
        changed = True
        while changed:
            changed = False
            for (i, j, cu), (cv, _) in list(layer.items()):
                # Delete u[i]
                if i < max_i and cu + 1 <= t:
                    nk = (i + 1, j, cu + 1)
                    prev = layer.get(nk)
                    if prev is None or cv < prev[0]:
                        layer[nk] = (cv, (i, j, cu, ""))
                        changed = True
                # Delete v[j]
                if j < max_j and cv + 1 <= t:
                    nk = (i, j + 1, cu)
                    prev = layer.get(nk)
                    if prev is None or cv + 1 < prev[0]:
                        layer[nk] = (cv + 1, (i, j, cu, ""))
                        changed = True
        return layer

    layers: List[Dict[Tuple[int, int, int], Tuple[int, Optional[Tuple[int, int, int, str]]]]] = []
    cur_layer: Dict[Tuple[int, int, int], Tuple[int, Optional[Tuple[int, int, int, str]]]] = {
        (0, 0, 0): (0, None)
    }
    cur_layer = relax_deletions(cur_layer, 0)
    layers.append(cur_layer)

    for r in range(n):
        nxt_layer: Dict[Tuple[int, int, int], Tuple[int, Optional[Tuple[int, int, int, str]]]] = {}
        min_idx = max(0, r + 1 - t)
        max_idx = min(n, r + 1 + t)

        for (i, j, cu), (cv, _) in cur_layer.items():
            # Candidate emitted window symbols `ch`:
            cands: List[str] = []
            if i < n:
                cands.append(u[i])
            if j < n and (not cands or v[j] != cands[0]):
                cands.append(v[j])
            if not cands:
                cands.append("A")

            for ch in cands:
                # Options for u:
                # - match/sub u[i] (if i < n): i' = i+1, cost += (0 if u[i]==ch else 1)
                # - insert ch into u (if i < n): i' = i, cost += 1
                # - right-pad after end of u (if i == n): i' = n, cost += 0!
                u_moves: List[Tuple[int, int]] = []
                if i < n:
                    dc = 0 if u[i] == ch else 1
                    if cu + dc <= t and min_idx <= i + 1 <= max_idx:
                        u_moves.append((i + 1, cu + dc))
                    if cu + 1 <= t and min_idx <= i <= max_idx:
                        u_moves.append((i, cu + 1))
                else:
                    if min_idx <= n <= max_idx:
                        u_moves.append((n, cu))

                v_moves: List[Tuple[int, int]] = []
                if j < n:
                    dc = 0 if v[j] == ch else 1
                    if cv + dc <= t and min_idx <= j + 1 <= max_idx:
                        v_moves.append((j + 1, cv + dc))
                    if cv + 1 <= t and min_idx <= j <= max_idx:
                        v_moves.append((j, cv + 1))
                else:
                    if min_idx <= n <= max_idx:
                        v_moves.append((n, cv))

                for ni, ncu in u_moves:
                    for nj, ncv in v_moves:
                        nk = (ni, nj, ncu)
                        prev = nxt_layer.get(nk)
                        if prev is None or ncv < prev[0]:
                            nxt_layer[nk] = (ncv, (i, j, cu, ch))

        nxt_layer = relax_deletions(nxt_layer, r + 1)
        layers.append(nxt_layer)
        cur_layer = nxt_layer
        if not cur_layer:
            return False, None

    # Any surviving state at r = n has emitted a length-n window p with d_SL(u, p) <= t and d_SL(v, p) <= t!
    # Wait: verify trailing truncation cost! Because we can truncate any remaining suffix of u[i:] or v[j:]
    # for FREE once r == n, ANY state in layers[n] with cu <= t and cv <= t is ALREADY valid!
    # Wait: let's double check! If u has remaining bases u[i:n], since r == n, u's corrupted string has length
    # >= n (the prefix of length n matched p), so the remaining bases u[i:n] sit AFTER position n and get
    # truncated at zero extra edit cost!
    best_key = min(cur_layer.keys(), key=lambda k: (k[2] + cur_layer[k][0], k))
    chars: List[str] = []
    r = n
    key = best_key
    while r > 0 or key != (0, 0, 0):
        _, bp = layers[r][key]
        if bp is None:
            break
        pi, pj, pcu, ch = bp
        if ch:
            chars.append(ch)
            r -= 1
        key = (pi, pj, pcu)
    chars.reverse()
    return True, "".join(chars)


# ---------------------------------------------------------------------------
# Prefix-partitioned exact B_1(w) collision engine (scales to 7M+ barcodes!)
# ---------------------------------------------------------------------------

def _precompute_head_transitions(k: int, b: int) -> Tuple[List[int], List[int], List[int]]:
    """For target k-mer bucket `b`, return exact source prefixes reaching `b` via 1 head edit:
    - sub_k:   k-mers `w[0:k]` at Hamming distance 1 from `b` (size 3k)
    - ins_km1: (k-1)-mers `w[0:k-1]` obtained by deleting 1 pos in 0..k-1 from `b` (size <= k)
    - del_kp1: (k+1)-mers `w[0:k+1]` obtained by inserting 1 base at pos 0..k-1 into `b` (size <= 4k)
    """
    sub_k: List[int] = []
    for i in range(k):
        sh = 2 * (k - 1 - i)
        cur = (b >> sh) & 3
        cleared = b & ~(3 << sh)
        for a in range(4):
            if a != cur:
                sub_k.append(cleared | (a << sh))

    ins_km1_set: Set[int] = set()
    for i in range(k):
        sh = 2 * (k - 1 - i)
        high = (b >> (sh + 2)) << sh
        low = b & ((1 << sh) - 1)
        ins_km1_set.add(high | low)

    del_kp1_set: Set[int] = set()
    for i in range(k):
        # Insert base `a` before position i of `b` (length k -> k+1)
        sh = 2 * (k - i)  # shift of inserted base in (k+1)-mer
        low_mask = (1 << sh) - 1
        high = (b >> sh) << (sh + 2)
        low = b & low_mask
        for a in range(4):
            del_kp1_set.add(high | (a << sh) | low)

    return sub_k, sorted(ins_km1_set), sorted(del_kp1_set)


@_gc_paused
def _process_bucket_batch(
    args: Tuple[
        List[int],
        int,
        int,
        "array[int]",
        Dict[int, "array[int]"],
        Dict[int, "array[int]"],
        Dict[int, "array[int]"],
    ]
) -> Dict[Tuple[int, int], int]:
    """Worker processing a batch of k-mer buckets for exact B_1 collision detection."""
    buckets, n, k, packed_words, by_k, by_km1, by_kp1 = args
    tail_len = n - k
    tail_bits = 2 * tail_len
    tail_mask = (1 << tail_bits) - 1
    batch_pairs: Dict[Tuple[int, int], int] = {}

    # Precompute bit shifts for tail edits (positions 0..tail_len-1 within the tail)
    tail_shifts = [2 * (tail_len - 1 - i) for i in range(tail_len)]
    tail_low_masks = [(1 << sh) - 1 for sh in tail_shifts]
    tail_ins_masks = [(1 << (sh + 2)) - 1 for sh in tail_shifts]

    for b in buckets:
        prefix_shifted = b << tail_bits
        # Fast owner map: tail -> first barcode idx (>=0), or -(multi_list_idx + 1) (<0)
        owner: Dict[int, int] = {}
        multi: List[List[int]] = []

        owner_setdefault = owner.setdefault

        def emit(tail_val: int, idx: int) -> None:
            # One dict operation covers both common cases: unseen window, or same barcode again.
            o = owner_setdefault(tail_val, idx)
            if o == idx:
                return
            if o >= 0:
                pair = (o, idx) if o < idx else (idx, o)
                if pair not in batch_pairs:
                    batch_pairs[pair] = prefix_shifted | tail_val
                owner[tail_val] = -(len(multi) + 1)
                multi.append([o, idx])
            else:
                lst = multi[-o - 1]
                for prev in lst:
                    if prev == idx:
                        return
                for prev in lst:
                    pair = (prev, idx) if prev < idx else (idx, prev)
                    if pair not in batch_pairs:
                        batch_pairs[pair] = prefix_shifted | tail_val
                lst.append(idx)

        # Case 1 & 2: Exact prefix w[0:k] == b (0-edit + all tail edits at i >= k)
        idxs_same = by_k.get(b)
        if idxs_same:
            for idx in idxs_same:
                wt = packed_words[idx] & tail_mask
                # 0-edit
                emit(wt, idx)
                # Tail edits
                for ti in range(tail_len):
                    sh = tail_shifts[ti]
                    high = (wt >> (sh + 2)) << (sh + 2)
                    low = wt & tail_low_masks[ti]
                    cur = (wt >> sh) & 3
                    # Sub
                    for a in range(4):
                        if a != cur:
                            emit(high | (a << sh) | low, idx)
                    # Del + right-pad
                    db = high | (low << 2)
                    emit(db, idx)
                    emit(db | 1, idx)
                    emit(db | 2, idx)
                    emit(db | 3, idx)
                    # Ins + right-trunc
                    ib = high | ((wt & tail_ins_masks[ti]) >> 2)
                    emit(ib, idx)
                    emit(ib | (1 << sh), idx)
                    emit(ib | (2 << sh), idx)
                    emit(ib | (3 << sh), idx)

        sub_k, ins_km1, del_kp1 = _precompute_head_transitions(k, b)

        # Case 3: Head substitution (w[0:k] in sub_k) -> tail = w & tail_mask
        for sk in sub_k:
            idxs = by_k.get(sk)
            if idxs:
                for idx in idxs:
                    emit(packed_words[idx] & tail_mask, idx)

        # Case 4: Head insertion (w[0:k-1] in ins_km1) -> tail = (w >> 2) & tail_mask
        for skm1 in ins_km1:
            idxs = by_km1.get(skm1)
            if idxs:
                for idx in idxs:
                    emit((packed_words[idx] >> 2) & tail_mask, idx)

        # Case 5: Head deletion (w[0:k+1] in del_kp1) -> tail = ((w << 2) & tail_mask) | c
        for skp1 in del_kp1:
            idxs = by_kp1.get(skp1)
            if idxs:
                for idx in idxs:
                    db = (packed_words[idx] << 2) & tail_mask
                    emit(db, idx)
                    emit(db | 1, idx)
                    emit(db | 2, idx)
                    emit(db | 3, idx)

    return batch_pairs


@_gc_paused
def find_window_collisions_t1_exact(
    barcodes: Sequence[str],
    workers: int = 1,
    prefix_k: Optional[int] = None,
) -> Dict[Tuple[int, int], int]:
    """Find 100% exact B_1(u) ∩ B_1(v) != empty colliding pairs on uniform-length ACGT barcodes.

    Returns dict mapping `(i, j)` (with `i < j`, indices into `barcodes`) -> packed colliding window int.
    """
    m = len(barcodes)
    if m < 2:
        return {}
    n = len(barcodes[0])
    if n <= 3 or m <= 40_000:
        # Direct exact in-memory B_1 index (extremely fast for <=40K barcodes)
        owner: Dict[int, int] = {}
        multi: List[List[int]] = []
        pairs: Dict[Tuple[int, int], int] = {}
        for idx, seq in enumerate(barcodes):
            wi = dna_to_int(seq)
            for p in window_ball_ints_t1(wi, n):
                o = owner.get(p)
                if o is None:
                    owner[p] = idx
                elif o >= 0:
                    if o == idx:
                        continue
                    pair = (o, idx) if o < idx else (idx, o)
                    if pair not in pairs:
                        pairs[pair] = p
                    owner[p] = -(len(multi) + 1)
                    multi.append([o, idx])
                else:
                    lst = multi[-o - 1]
                    if idx not in lst:
                        for prev in lst:
                            pair = (prev, idx) if prev < idx else (idx, prev)
                            if pair not in pairs:
                                pairs[pair] = p
                        lst.append(idx)
        return pairs

    # Prefix-partitioned exact B_1 engine for large & million-scale whitelists!
    if prefix_k is None:
        if m >= 2_000_000 and n >= 7:
            k = 5  # 1024 buckets (~900K windows/bucket for 6.8M)
        elif n >= 6:
            k = 4  # 256 buckets (~400K windows/bucket for 737K)
        else:
            k = max(1, n - 2)
    else:
        k = max(1, min(prefix_k, n - 2))

    # Pack into compact unsigned 64-bit array ('Q' handles up to n=32bp cleanly!)
    packed_words = array("Q", (dna_to_int(s) for s in barcodes))
    shift_k = 2 * (n - k)
    shift_km1 = 2 * (n - (k - 1))
    shift_kp1 = 2 * (n - (k + 1))

    by_k_lists: Dict[int, array] = {}
    by_km1_lists: Dict[int, array] = {}
    by_kp1_lists: Dict[int, array] = {}

    for idx, w in enumerate(packed_words):
        pk = w >> shift_k
        arr = by_k_lists.get(pk)
        if arr is None:
            by_k_lists[pk] = array("I", [idx])
        else:
            arr.append(idx)

        pkm1 = w >> shift_km1
        arr = by_km1_lists.get(pkm1)
        if arr is None:
            by_km1_lists[pkm1] = array("I", [idx])
        else:
            arr.append(idx)

        pkp1 = w >> shift_kp1
        arr = by_kp1_lists.get(pkp1)
        if arr is None:
            by_kp1_lists[pkp1] = array("I", [idx])
        else:
            arr.append(idx)

    num_buckets = 1 << (2 * k)
    all_buckets = list(range(num_buckets))

    if workers <= 1:
        return _process_bucket_batch((all_buckets, n, k, packed_words, by_k_lists, by_km1_lists, by_kp1_lists))

    # Split buckets into balanced chunks across worker processes
    n_workers = min(workers, num_buckets)
    chunk_count = n_workers * 4
    chunks = [all_buckets[i::chunk_count] for i in range(chunk_count) if all_buckets[i::chunk_count]]
    tasks = []
    for ch in chunks:
        # Send only the prefix slices needed by this chunk to minimize IPC overhead!
        need_k: Set[int] = set(ch)
        need_km1: Set[int] = set()
        need_kp1: Set[int] = set()
        for b in ch:
            sk, skm1, skp1 = _precompute_head_transitions(k, b)
            need_k.update(sk)
            need_km1.update(skm1)
            need_kp1.update(skp1)
        sub_by_k = {key: by_k_lists[key] for key in need_k if key in by_k_lists}
        sub_by_km1 = {key: by_km1_lists[key] for key in need_km1 if key in by_km1_lists}
        sub_by_kp1 = {key: by_kp1_lists[key] for key in need_kp1 if key in by_kp1_lists}
        tasks.append((ch, n, k, packed_words, sub_by_k, sub_by_km1, sub_by_kp1))

    merged: Dict[Tuple[int, int], int] = {}
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        for part in pool.map(_process_bucket_batch, tasks):
            for pair, win in part.items():
                if pair not in merged:
                    merged[pair] = win
    return merged


@_gc_paused
def find_hamming_collisions_t1_exact(barcodes: Sequence[str]) -> Dict[Tuple[int, int], int]:
    """Fast exact d_H(u, v) <= 2 collision detector via 1-substitution ball hashing."""
    m = len(barcodes)
    if m < 2:
        return {}
    n = len(barcodes[0])
    # Partition by first 2 bases if large to keep peak RAM tiny
    if m <= 100_000:
        owner: Dict[int, int] = {}
        multi: List[List[int]] = []
        pairs: Dict[Tuple[int, int], int] = {}
        for idx, seq in enumerate(barcodes):
            wi = dna_to_int(seq)
            for p in hamming_ball_ints_t1(wi, n):
                o = owner.get(p)
                if o is None:
                    owner[p] = idx
                elif o >= 0:
                    if o == idx:
                        continue
                    pair = (o, idx) if o < idx else (idx, o)
                    if pair not in pairs:
                        pairs[pair] = p
                    owner[p] = -(len(multi) + 1)
                    multi.append([o, idx])
                else:
                    lst = multi[-o - 1]
                    if idx not in lst:
                        for prev in lst:
                            pair = (prev, idx) if prev < idx else (idx, prev)
                            if pair not in pairs:
                                pairs[pair] = p
                        lst.append(idx)
        return pairs

    # Partition by top k=4 bases (256 buckets) for huge whitelists
    k = min(4, max(1, n - 2))
    tail_len = n - k
    tail_bits = 2 * tail_len
    tail_mask = (1 << tail_bits) - 1
    packed = array("Q", (dna_to_int(s) for s in barcodes))
    by_k: Dict[int, array] = {}
    for idx, w in enumerate(packed):
        pk = w >> tail_bits
        arr = by_k.get(pk)
        if arr is None:
            by_k[pk] = array("I", [idx])
        else:
            arr.append(idx)

    pairs: Dict[Tuple[int, int], int] = {}
    tail_shifts = [2 * (tail_len - 1 - i) for i in range(tail_len)]
    for b in range(1 << (2 * k)):
        pref = b << tail_bits
        owner: Dict[int, int] = {}
        multi: List[List[int]] = []

        def emit(tv: int, idx: int) -> None:
            o = owner.get(tv)
            if o is None:
                owner[tv] = idx
            elif o >= 0:
                if o == idx:
                    return
                pair = (o, idx) if o < idx else (idx, o)
                if pair not in pairs:
                    pairs[pair] = pref | tv
                owner[tv] = -(len(multi) + 1)
                multi.append([o, idx])
            else:
                lst = multi[-o - 1]
                if idx not in lst:
                    for prev in lst:
                        pair = (prev, idx) if prev < idx else (idx, prev)
                        if pair not in pairs:
                            pairs[pair] = pref | tv
                    lst.append(idx)

        idxs_same = by_k.get(b)
        if idxs_same:
            for idx in idxs_same:
                wt = packed[idx] & tail_mask
                emit(wt, idx)
                for sh in tail_shifts:
                    cur = (wt >> sh) & 3
                    cl = wt & ~(3 << sh)
                    for a in range(4):
                        if a != cur:
                            emit(cl | (a << sh), idx)
        # Head substitutions
        for i in range(k):
            sh = 2 * (k - 1 - i)
            cur = (b >> sh) & 3
            cl = b & ~(3 << sh)
            for a in range(4):
                if a != cur:
                    idxs = by_k.get(cl | (a << sh))
                    if idxs:
                        for idx in idxs:
                            emit(packed[idx] & tail_mask, idx)
    return pairs


def find_window_collisions_general_t(
    barcodes: Sequence[str],
    t: int,
) -> Dict[Tuple[int, int], str]:
    """Exact all-pairs B_t(u) ∩ B_t(v) != empty detection for t >= 2 using Theorem B/D/E."""
    m = len(barcodes)
    pairs: Dict[Tuple[int, int], str] = {}
    for i in range(m):
        ui = barcodes[i]
        for j in range(i + 1, m):
            vj = barcodes[j]
            hit, wit = window_overlap_dp(ui, vj, t)
            if hit and wit is not None:
                pairs[(i, j)] = wit
    return pairs


# ---------------------------------------------------------------------------
# Unified multi-tier audit entry point
# ---------------------------------------------------------------------------

def classify_pair(u: str, v: str, t: int, window_witness: Optional[str]) -> Dict[str, object]:
    """Classify a pair (u, v) across all 4 channel tiers + edit path explanations."""
    dh = hamming_str(u, v)
    dl, dsl, dbox = dp_distances(u, v, t)
    thresh = 2 * t + 1
    fails_hamming = dh < thresh
    fails_isolated = dl < thresh
    fails_fullread = dsl < thresh
    fails_windowed = window_witness is not None

    tiers: List[str] = []
    if fails_hamming:
        tiers.append("hamming")
    if fails_isolated:
        tiers.append("isolated")
    if fails_fullread:
        tiers.append("full-read")
    if fails_windowed:
        tiers.append("windowed")

    silent_window_only = fails_windowed and not fails_fullread
    rec: Dict[str, object] = {
        "u": u,
        "v": v,
        "d_H": dh,
        "d_L": dl,
        "d_SL": dsl,
        "d_box": dbox,
        "fails_hamming": fails_hamming,
        "fails_isolated": fails_isolated,
        "fails_fullread": fails_fullread,
        "fails_windowed": fails_windowed,
        "silent_window_only": silent_window_only,
        "tiers": tiers,
        "colliding_window": window_witness,
    }
    if t == 1 and window_witness is not None:
        rec["edit_u_to_window"] = explain_window_edit_t1(u, window_witness)
        rec["edit_v_to_window"] = explain_window_edit_t1(v, window_witness)
    return rec


@_gc_paused
def run_channel_audit(
    barcodes: Sequence[str],
    t: int = 1,
    target_channel: str = "windowed",
    workers: int = 1,
    hamming_only_fast: bool = False,
    max_witnesses_in_json: int = 50,
    backend: str = "cpu",
) -> Dict[str, object]:
    """Run exact multi-tier collision audit on a clean, uniform-length, deduplicated barcode list.

    Args:
        barcodes: Sequence of uppercase ACGT strings of identical length n.
        t: Edit error-correction radius (default 1).
        target_channel: Which tier defines conflict edges for repair ('windowed', 'full-read',
                        'isolated', or 'hamming'). All four tiers are still reported unless
                        `hamming_only_fast=True`.
        workers: Number of parallel processes for large t=1 whitelists.
        hamming_only_fast: If True (and target_channel=='hamming', t==1), only runs fast Hamming
                           collision detection instead of full B_1 windowed scan.
        backend: 'cpu' (default, pure stdlib) or an already-resolved array backend 'numpy' / 'gpu'
                 (see `accel.resolve_backend`). Array backends apply to the t=1 windowed scan and
                 pair distances only; they return the same pair set and tier counts, with the
                 smallest shared window as witness and pairs ordered by (i, j).
    """
    if backend not in ("cpu", "numpy", "gpu"):
        raise ValueError(f"Unsupported backend={backend!r}; resolve 'auto' with accel.resolve_backend first.")
    if target_channel not in CHANNELS:
        raise ValueError(f"Unsupported target_channel={target_channel!r}; expected one of {CHANNELS}")

    t0 = time.perf_counter()
    m = len(barcodes)
    n = len(barcodes[0]) if m else 0
    total_pairs = m * (m - 1) // 2

    raw_pairs: Dict[Tuple[int, int], str] = {}
    scan_mode = ""
    # Per-pair (d_H, d_L, d_SL, d_box) rows aligned with raw_pairs, filled by array backends only.
    pre_dist: Optional[List[Tuple[int, int, int, int]]] = None

    if m >= 2:
        if hamming_only_fast and target_channel == "hamming" and t == 1:
            scan_mode = "exact_hamming_t1_fast"
            int_pairs = find_hamming_collisions_t1_exact(barcodes)
            raw_pairs = {k: int_to_dna(v, n) for k, v in int_pairs.items()}
        elif t == 1 and backend != "cpu":
            from . import accel  # lazy: keeps numpy/cupy out of the default import path

            scan_mode = f"exact_B1_sorted_windows(backend={backend})"
            i_arr, j_arr, win, dh_a, dl_a, dsl_a, dbox_a = accel.scan_and_classify_t1(barcodes, backend)
            raw_pairs = dict(zip(zip(i_arr.tolist(), j_arr.tolist()), accel.unpack_to_strings(win, n)))
            pre_dist = list(zip(dh_a.tolist(), dl_a.tolist(), dsl_a.tolist(), dbox_a.tolist()))
        elif t == 1:
            scan_mode = "exact_B1_direct" if m <= 40_000 else f"exact_B1_prefix_partitioned(workers={workers})"
            int_pairs = find_window_collisions_t1_exact(barcodes, workers=workers)
            raw_pairs = {k: int_to_dna(v, n) for k, v in int_pairs.items()}
        else:
            scan_mode = f"exact_all_pairs_dp_t{t}"
            raw_pairs = find_window_collisions_general_t(barcodes, t=t)
    else:
        scan_mode = "trivial"

    t_scan = time.perf_counter() - t0

    # Classify every discovered colliding pair across all 4 channel tiers
    thresh = 2 * t + 1
    hamming_pairs = 0
    isolated_pairs = 0
    fullread_pairs = 0
    windowed_pairs = 0
    silent_window_only_pairs = 0

    affected_hamming: Set[int] = set()
    affected_isolated: Set[int] = set()
    affected_fullread: Set[int] = set()
    affected_windowed: Set[int] = set()
    affected_silent_window: Set[int] = set()

    target_edges: List[Tuple[int, int]] = []
    pair_records: List[Dict[str, object]] = []

    min_dh_coll: Optional[int] = None
    min_dl_coll: Optional[int] = None
    min_dsl_coll: Optional[int] = None

    for pair_pos, ((i, j), wit) in enumerate(raw_pairs.items()):
        u, v = barcodes[i], barcodes[j]
        if pre_dist is not None:
            dh, dl, dsl, dbox = pre_dist[pair_pos]
            f_ham = dh < thresh
            f_iso = dl < thresh
            f_fr = dsl < thresh
            f_win = True
            silent_win = not f_fr
        elif hamming_only_fast and target_channel == "hamming":
            dh = hamming_str(u, v)
            dl = dh
            dsl = dh
            dbox = dh
            f_ham = dh < thresh
            f_iso = f_ham
            f_fr = f_ham
            f_win = f_ham
            silent_win = False
        else:
            dh = hamming_str(u, v)
            dl, dsl, dbox = dp_distances(u, v, t)
            f_ham = dh < thresh
            f_iso = dl < thresh
            f_fr = dsl < thresh
            f_win = True
            silent_win = f_win and not f_fr

        if min_dh_coll is None or dh < min_dh_coll:
            min_dh_coll = dh
        if min_dl_coll is None or dl < min_dl_coll:
            min_dl_coll = dl
        if min_dsl_coll is None or dsl < min_dsl_coll:
            min_dsl_coll = dsl

        if f_ham:
            hamming_pairs += 1
            affected_hamming.add(i)
            affected_hamming.add(j)
        if f_iso:
            isolated_pairs += 1
            affected_isolated.add(i)
            affected_isolated.add(j)
        if f_fr:
            fullread_pairs += 1
            affected_fullread.add(i)
            affected_fullread.add(j)
        if f_win:
            windowed_pairs += 1
            affected_windowed.add(i)
            affected_windowed.add(j)
        if silent_win:
            silent_window_only_pairs += 1
            affected_silent_window.add(i)
            affected_silent_window.add(j)

        in_target = (
            (target_channel == "windowed" and f_win)
            or (target_channel == "full-read" and f_fr)
            or (target_channel == "isolated" and f_iso)
            or (target_channel == "hamming" and f_ham)
        )
        if in_target:
            target_edges.append((i, j))

        tiers = []
        if f_ham:
            tiers.append("hamming")
        if f_iso:
            tiers.append("isolated")
        if f_fr:
            tiers.append("full-read")
        if f_win:
            tiers.append("windowed")

        rec: Dict[str, object] = {
            "i": i,
            "j": j,
            "u": u,
            "v": v,
            "d_H": dh,
            "d_L": dl,
            "d_SL": dsl,
            "d_box": dbox,
            "tiers": tiers,
            "silent_window_only": silent_win,
            "colliding_window": wit,
        }
        if t == 1:
            rec["edit_u_to_window"] = explain_window_edit_t1(u, wit)
            rec["edit_v_to_window"] = explain_window_edit_t1(v, wit)
        pair_records.append(rec)

    # Sort representative witnesses cleanly: prioritize silent_window_only + severe hamming examples
    sample_witnesses: List[Dict[str, object]] = []
    if pair_records:
        # Take a balanced sample: up to half silent_window_only, rest sorted by severity (d_H, d_SL)
        silent_recs = [r for r in pair_records if r["silent_window_only"]]
        other_recs = [r for r in pair_records if not r["silent_window_only"]]
        other_recs.sort(key=lambda r: (int(r["d_H"]), int(r["d_SL"]), str(r["u"])))
        half = max_witnesses_in_json // 2
        chosen = other_recs[:half] + silent_recs[: max_witnesses_in_json - min(len(other_recs), half)]
        if len(chosen) < max_witnesses_in_json:
            rem = max_witnesses_in_json - len(chosen)
            chosen.extend(other_recs[half : half + rem])
        sample_witnesses = chosen[:max_witnesses_in_json]

    elapsed = time.perf_counter() - t0
    return {
        "n": n,
        "t": t,
        "barcode_count": m,
        "total_unordered_pairs": total_pairs,
        "scan_mode": scan_mode,
        "backend": backend,
        "target_channel": target_channel,
        "hamming_only_fast": hamming_only_fast,
        "scan_elapsed_sec": round(t_scan, 3),
        "total_elapsed_sec": round(elapsed, 3),
        "tier_summary": {
            "hamming": {
                "colliding_pairs": hamming_pairs,
                "affected_barcodes": len(affected_hamming),
                "affected_pct": round(100.0 * len(affected_hamming) / m, 4) if m else 0.0,
                "safe": hamming_pairs == 0,
            },
            "isolated": {
                "colliding_pairs": isolated_pairs,
                "affected_barcodes": len(affected_isolated),
                "affected_pct": round(100.0 * len(affected_isolated) / m, 4) if m else 0.0,
                "safe": isolated_pairs == 0,
            },
            "full-read": {
                "colliding_pairs": fullread_pairs,
                "affected_barcodes": len(affected_fullread),
                "affected_pct": round(100.0 * len(affected_fullread) / m, 4) if m else 0.0,
                "safe": fullread_pairs == 0,
            },
            "windowed": {
                "colliding_pairs": windowed_pairs,
                "affected_barcodes": len(affected_windowed),
                "affected_pct": round(100.0 * len(affected_windowed) / m, 4) if m else 0.0,
                "safe": windowed_pairs == 0,
            },
            "silent_window_only": {
                "description": "Pairs passing d_SL >= 2t+1 (full-read safe) yet silently colliding under fixed-window extraction.",
                "colliding_pairs": silent_window_only_pairs,
                "affected_barcodes": len(affected_silent_window),
                "affected_pct": round(100.0 * len(affected_silent_window) / m, 4) if m else 0.0,
            },
        },
        "min_observed_among_collisions": {
            "d_H": min_dh_coll,
            "d_L": min_dl_coll,
            "d_SL": min_dsl_coll,
        },
        "target_channel_colliding_pairs": len(target_edges),
        "target_edges": target_edges,
        "pair_records": pair_records,
        "sample_witnesses": sample_witnesses,
    }
