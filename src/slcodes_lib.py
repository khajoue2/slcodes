"""Unified pure-Python 3.12 library for DNA error-correcting barcode channels.

Supports:
- Channel modes:
  * 'windowed': fixed length-n prefix of x·z where d_L(w, x) <= t, adversarial z.
  * 'full-read': full read x·z where d_L(w, x) <= t (ambiguity iff prefix-compatible).
  * 'isolated': classical isolated Levenshtein channel (d_L(u, v) >= 2t + 1).
  * 'frame+edit-isolated' / 'frame+edit-windowed': deletion of up to one contiguous
    boundary frame of length `frame_len` plus up to `s` edits, under isolated or
    fixed-window extraction semantics.
- Distances: plain Levenshtein `lev` (d_L) and sequence-Levenshtein `seqlev` (d_SL),
  plus Theorem B fast-path pruning (`d_L >= 4t + 1` guarantees disjoint read balls).
- Biological filters: max homopolymer run `h`, GC-content range `[gc_min, gc_max]`,
  and optional trailing adapter prefix check.
- Valid symmetries: alphabet permutations S_q (order q!). String reversal is NOT a
  symmetry of the windowed channel and is deliberately excluded.

Zero external dependencies; zero side effects on import.
"""
from __future__ import annotations

import itertools
from typing import Dict, FrozenSet, Iterable, List, Optional, Sequence, Set, Tuple

ALPHABET = "ACGT"
CHAR_TO_INT = {c: i for i, c in enumerate(ALPHABET)}
Word = Tuple[int, ...]


def str_to_word(s: str) -> Word:
    """Convert an ACGT string (or '01' binary string) to an integer tuple."""
    s = s.strip().upper()
    if all(c in CHAR_TO_INT for c in s):
        return tuple(CHAR_TO_INT[c] for c in s)
    return tuple(int(c) for c in s)


def word_to_str(w: Sequence[int], q: int = 4) -> str:
    """Convert an integer tuple to a string ('ACGT' for q=4, digits otherwise)."""
    if q == 4:
        return "".join(ALPHABET[c] for c in w)
    return "".join(str(c) for c in w)


def word_to_int(w: Sequence[int], q: int = 4) -> int:
    """Pack a word over {0..q-1} into a single non-negative integer."""
    x = 0
    if q == 4:
        for c in w:
            x = (x << 2) | c
    elif q == 2:
        for c in w:
            x = (x << 1) | c
    else:
        for c in w:
            x = x * q + c
    return x


def int_to_word(x: int, n: int, q: int = 4) -> Word:
    """Unpack an integer into a length-n word over {0..q-1}."""
    out = [0] * n
    if q == 4:
        for i in range(n - 1, -1, -1):
            out[i] = x & 3
            x >>= 2
    elif q == 2:
        for i in range(n - 1, -1, -1):
            out[i] = x & 1
            x >>= 1
    else:
        for i in range(n - 1, -1, -1):
            x, out[i] = divmod(x, q)
    return tuple(out)


# ---------------------------------------------------------------------------
# Biological filters
# ---------------------------------------------------------------------------

def max_homopolymer_run(w: Sequence[int]) -> int:
    """Return the maximum consecutive identical symbol run length in `w`."""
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


def gc_fraction(w: Sequence[int]) -> float:
    """Return the fraction of C (1) and G (2) symbols in `w`."""
    if not w:
        return 0.0
    gc = 0
    for c in w:
        if c == 1 or c == 2:
            gc += 1
    return gc / len(w)


def passes_bio_filters(
    w: Sequence[int],
    max_run: Optional[int] = None,
    gc_min: float = 0.0,
    gc_max: float = 1.0,
    adapter_prefix: Optional[Sequence[int]] = None,
) -> bool:
    """Check homopolymer run limit, GC-content range, and optional boundary adapter run."""
    if max_run is not None:
        if max_homopolymer_run(w) > max_run:
            return False
        if adapter_prefix:
            if max_homopolymer_run(tuple(w) + tuple(adapter_prefix)) > max_run:
                return False
    if gc_min > 0.0 or gc_max < 1.0:
        gc = gc_fraction(w)
        if gc < gc_min - 1e-12 or gc > gc_max + 1e-12:
            return False
    return True


def filter_candidates(
    n: int,
    q: int = 4,
    max_run: Optional[int] = None,
    gc_min: float = 0.0,
    gc_max: float = 1.0,
    adapter_prefix: Optional[Sequence[int]] = None,
) -> List[Word]:
    """Enumerate all words in {0..q-1}^n passing the given biological filters."""
    out: List[Word] = []
    for w in itertools.product(range(q), repeat=n):
        if passes_bio_filters(w, max_run=max_run, gc_min=gc_min, gc_max=gc_max, adapter_prefix=adapter_prefix):
            out.append(w)
    return out


# ---------------------------------------------------------------------------
# Distances: plain Levenshtein (d_L) and sequence-Levenshtein (d_SL)
# ---------------------------------------------------------------------------

def lev(a: Sequence[int], b: Sequence[int]) -> int:
    """Exact Levenshtein edit distance d_L(a, b)."""
    la, lb = len(a), len(b)
    if la == 0:
        return lb
    if lb == 0:
        return la
    prev = list(range(lb + 1))
    for i in range(1, la + 1):
        curr = [i] + [0] * lb
        ai = a[i - 1]
        for j in range(1, lb + 1):
            cost = 0 if ai == b[j - 1] else 1
            v = prev[j] + 1
            v2 = curr[j - 1] + 1
            if v2 < v:
                v = v2
            v3 = prev[j - 1] + cost
            if v3 < v:
                v = v3
            curr[j] = v
        prev = curr
    return prev[lb]


def lev_at_least(a: Sequence[int], b: Sequence[int], threshold: int) -> bool:
    """Return True iff d_L(a, b) >= threshold, using fast exact early-exit pruning."""
    la, lb = len(a), len(b)
    if abs(la - lb) >= threshold:
        return True
    if threshold <= 0:
        return True
    # Banded Levenshtein: only distances < threshold matter, so |i - j| <= threshold - 1.
    band = threshold - 1
    inf = threshold + 1
    prev = [j if j <= band else inf for j in range(lb + 1)]
    for i in range(1, la + 1):
        j_lo = max(1, i - band)
        j_hi = min(lb, i + band)
        curr = [inf] * (lb + 1)
        if i <= band:
            curr[0] = i
        ai = a[i - 1]
        row_min = curr[0]
        for j in range(j_lo, j_hi + 1):
            cost = 0 if ai == b[j - 1] else 1
            v = prev[j] + 1
            v2 = curr[j - 1] + 1
            if v2 < v:
                v = v2
            v3 = prev[j - 1] + cost
            if v3 < v:
                v = v3
            curr[j] = v
            if v < row_min:
                row_min = v
        if row_min >= threshold:
            return True
        prev = curr
    return prev[lb] >= threshold


def seqlev(a: Sequence[int], b: Sequence[int]) -> int:
    """Buschmann-Bystrykh sequence-Levenshtein distance d_SL(a, b)."""
    la, lb = len(a), len(b)
    prev = list(range(lb + 1))
    best = prev[lb]
    for i in range(1, la + 1):
        curr = [i] + [0] * lb
        ai = a[i - 1]
        for j in range(1, lb + 1):
            cost = 0 if ai == b[j - 1] else 1
            v = prev[j] + 1
            v2 = curr[j - 1] + 1
            if v2 < v:
                v = v2
            v3 = prev[j - 1] + cost
            if v3 < v:
                v = v3
            curr[j] = v
        if curr[lb] < best:
            best = curr[lb]
        prev = curr
    last_row_min = min(prev)
    return last_row_min if last_row_min < best else best


# ---------------------------------------------------------------------------
# Channel balls
# ---------------------------------------------------------------------------

def edits_one(w: Word, q: int = 4) -> Set[Word]:
    """Return all strings within Levenshtein distance <= 1 of `w`."""
    out: Set[Word] = {w}
    n = len(w)
    for i in range(n):
        out.add(w[:i] + w[i + 1 :])
        wi = w[i]
        pref = w[:i]
        suf_ins = w[i:]
        suf_sub = w[i + 1 :]
        for a in range(q):
            out.add(pref + (a,) + suf_ins)
            if a != wi:
                out.add(pref + (a,) + suf_sub)
    for a in range(q):
        out.add(w + (a,))
    return out


def edit_ball(w: Word, t: int, q: int = 4) -> FrozenSet[Word]:
    """Return the classical Levenshtein edit ball E_t(w) = {x : d_L(w, x) <= t}."""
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
    return frozenset(seen)


def project_to_windows(strings: Iterable[Word], n: int, q: int = 4) -> FrozenSet[Word]:
    """Project corrupted strings to length-n fixed windows (truncate or pad with all suffixes)."""
    out: Set[Word] = set()
    pad_cache: Dict[int, List[Word]] = {}
    for x in strings:
        lx = len(x)
        if lx >= n:
            out.add(x[:n])
        else:
            pad_len = n - lx
            tails = pad_cache.get(pad_len)
            if tails is None:
                tails = list(itertools.product(range(q), repeat=pad_len))
                pad_cache[pad_len] = tails
            for tail in tails:
                out.add(x + tail)
    return frozenset(out)


def window_ball(w: Word, t: int, q: int = 4) -> FrozenSet[Word]:
    """Return the fixed-window read ball B_t(w) ⊆ Σ^n."""
    return project_to_windows(edit_ball(w, t, q), len(w), q)


def window_ball_ints_t1_q4(w_int: int, n: int) -> Set[int]:
    """Fast bit-level generator of B_1(w) as packed 2n-bit integers for q=4, t=1.

    Identical to {word_to_int(p, 4) for p in window_ball(int_to_word(w_int, n, 4), 1, 4)}.
    """
    out: Set[int] = {w_int}
    # Positions i = 0 (most significant 2 bits) .. n-1 (least significant 2 bits)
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

        # 2) Deletion at position i + 1 context base at the right end
        # Remaining prefix before i is (w_int >> (shift + 2)), shifted left by (shift + 2) -> wait:
        # Removing 2 bits at `shift` shifts bits above `shift` right by 2, then padding 2 bits on right
        # shifts everything left by 2! So high bits stay at `high_part`, and `low_part` shifts left by 2.
        del_base = high_part | (low_part << 2)
        out.add(del_base)
        out.add(del_base | 1)
        out.add(del_base | 2)
        out.add(del_base | 3)

        # 3) Insertion before position i, truncated to length n (drops the last base)
        # Bits above `shift` stay at `high_part`; inserted symbol goes at `shift`;
        # bits from `i` to `n-2` are ((w_int & ((1 << (shift + 2)) - 1)) >> 2).
        tail_trunc = (w_int & ((1 << (shift + 2)) - 1)) >> 2
        ins_base = high_part | tail_trunc
        out.add(ins_base)
        out.add(ins_base | (1 << shift))
        out.add(ins_base | (2 << shift))
        out.add(ins_base | (3 << shift))

    # Insertion after position n-1 truncates back to w_int, already in `out`.
    return out


def frame_edit_ball(
    w: Word,
    s: int,
    frame_len: int,
    mode: str = "windowed",
    boundary: str = "right",
    q: int = 4,
    allow_no_frame_del: bool = True,
) -> FrozenSet[Word]:
    """Return channel output ball for deletion of <=1 contiguous boundary frame + <=s edits.

    Args:
        w: Codeword of length n.
        s: Maximum number of single-symbol edits (substitutions/insertions/deletions).
        frame_len: Length of the deleted contiguous frame at the boundary (0..len(w)).
        mode: 'isolated' (full corrupted string observed) or 'windowed' (fixed length-n window).
        boundary: 'right' (suffix frame), 'left' (prefix frame), or 'either'.
        q: Alphabet size.
        allow_no_frame_del: If True, also include the zero-frame-deletion path (just <=s edits).
    """
    n = len(w)
    if boundary not in ("left", "right", "either"):
        raise ValueError(f"Unsupported boundary={boundary!r}; expected 'left', 'right', or 'either'")
    if mode not in ("isolated", "windowed"):
        raise ValueError(f"Unsupported frame+edit mode={mode!r}; expected 'isolated' or 'windowed'")

    seeds: Set[Word] = set()
    if allow_no_frame_del or frame_len == 0:
        seeds.add(w)
    if 0 < frame_len <= n:
        if boundary in ("left", "either"):
            seeds.add(w[frame_len:])
        if boundary in ("right", "either"):
            seeds.add(w[: n - frame_len])

    corrupted: Set[Word] = set()
    for seed in seeds:
        corrupted |= edit_ball(seed, s, q)

    if mode == "isolated":
        return frozenset(corrupted)
    return project_to_windows(corrupted, n, q)


# ---------------------------------------------------------------------------
# Pairwise collision checkers
# ---------------------------------------------------------------------------

def pair_window_collision(
    u: Word,
    v: Word,
    t: int,
    q: int = 4,
    fast_path: bool = True,
) -> Optional[Word]:
    """Return a colliding window p in B_t(u) ∩ B_t(v), or None if disjoint."""
    if fast_path and lev_at_least(u, v, 4 * t + 1):
        return None
    bu = window_ball(u, t, q)
    bv = window_ball(v, t, q)
    inter = bu & bv
    if not inter:
        return None
    return min(inter)


def find_prefix_collision(eu: Iterable[Word], ev: Iterable[Word]) -> Optional[Tuple[Word, Word]]:
    """Return a prefix-compatible pair (a, b) in eu x ev, or None if none exists."""
    ev_set = set(ev)
    for a in eu:
        if a in ev_set:
            return (a, a)
    # Check proper prefixes in both directions via hash lookup
    eu_set = set(eu)
    for a in eu_set:
        for k in range(len(a)):
            pref = a[:k]
            if pref in ev_set:
                return (a, pref)
    for b in ev_set:
        for k in range(len(b)):
            pref = b[:k]
            if pref in eu_set:
                return (pref, b)
    return None


def pair_fullread_collision(
    u: Word,
    v: Word,
    t: int,
    q: int = 4,
    fast_path: bool = True,
) -> Optional[Tuple[Word, Word]]:
    """Return prefix-compatible (x_u, x_v) in E_t(u) x E_t(v), or None if full-read safe."""
    if fast_path and lev_at_least(u, v, 4 * t + 1):
        return None
    eu = edit_ball(u, t, q)
    ev = edit_ball(v, t, q)
    return find_prefix_collision(eu, ev)


def pair_isolated_collision(u: Word, v: Word, t: int, q: int = 4) -> Optional[Word]:
    """Return a witness x in E_t(u) ∩ E_t(v), or None if d_L(u, v) >= 2t + 1."""
    if lev_at_least(u, v, 2 * t + 1):
        return None
    inter = edit_ball(u, t, q) & edit_ball(v, t, q)
    return min(inter) if inter else None


def pair_frame_edit_collision(
    u: Word,
    v: Word,
    s: int,
    frame_len: int,
    mode: str = "windowed",
    boundary: str = "right",
    q: int = 4,
    allow_no_frame_del: bool = True,
) -> Optional[Word]:
    """Return a colliding output in the frame+edit channel ball intersection, or None."""
    bu = frame_edit_ball(u, s, frame_len, mode=mode, boundary=boundary, q=q, allow_no_frame_del=allow_no_frame_del)
    bv = frame_edit_ball(v, s, frame_len, mode=mode, boundary=boundary, q=q, allow_no_frame_del=allow_no_frame_del)
    inter = bu & bv
    return min(inter) if inter else None


# ---------------------------------------------------------------------------
# S_q symmetry breaking (alphabet permutations ONLY — NEVER reversal!)
# ---------------------------------------------------------------------------

def canonicalize_sq(w: Sequence[int]) -> Word:
    """Canonical representative of `w` under alphabet permutations S_q.

    Relabels distinct symbols in order of first appearance: 0, 1, 2, ...
    Alphabet permutations preserve d_L, d_SL, E_t, B_t, homopolymer run lengths,
    and (when restricted to AT/CG swaps or unconstrained) exact code sizes.
    NOTE: Does NOT preserve GC content for arbitrary S_4 permutations! Only use
    full S_4 symmetry breaking when GC filters are absent (or restrict to the
    8-element GC-preserving subgroup S_2(AT) x S_2(CG) x Z_2? Actually only
    S_2(AT) x S_2(CG) of order 4 preserves GC content if gc_min != 1 - gc_max).
    """
    mapping: Dict[int, int] = {}
    nxt = 0
    out: List[int] = []
    for c in w:
        m = mapping.get(c)
        if m is None:
            m = nxt
            mapping[c] = m
            nxt += 1
        out.append(m)
    return tuple(out)


def sq_orbits(words: Sequence[Word]) -> Dict[Word, List[Word]]:
    """Group `words` into S_q orbits keyed by their canonical representative."""
    orbits: Dict[Word, List[Word]] = {}
    for w in words:
        rep = canonicalize_sq(w)
        orbits.setdefault(rep, []).append(w)
    return orbits


# ---------------------------------------------------------------------------
# Independent codebook validation (exact, fast for both small and large codes)
# ---------------------------------------------------------------------------

def validate_code(
    barcodes: Sequence[str],
    mode: str,
    t: int = 1,
    q: int = 4,
    max_run: Optional[int] = None,
    gc_min: float = 0.0,
    gc_max: float = 1.0,
    frame_len: int = 0,
    boundary: str = "right",
    max_witnesses: int = 10,
    compute_min_distances: bool = True,
) -> Dict[str, object]:
    """Independently verify a barcode list under the specified channel and bio filters."""
    words = [str_to_word(b) for b in barcodes]
    lengths = sorted({len(w) for w in words})
    duplicates = len(words) - len(set(words))
    bio_failures: List[str] = []
    for w in words:
        if not passes_bio_filters(w, max_run=max_run, gc_min=gc_min, gc_max=gc_max):
            bio_failures.append(word_to_str(w, q))

    n = lengths[0] if len(lengths) == 1 else 0
    violations: List[Dict[str, object]] = []

    if len(lengths) == 1 and duplicates == 0:
        if mode == "windowed":
            if q == 4 and t == 1:
                # Exact O(|C| * |B_1|) inverted-index collision detection
                win_owner: Dict[int, List[int]] = {}
                seen_pairs: Set[Tuple[int, int]] = set()
                for idx, w in enumerate(words):
                    w_int = word_to_int(w, 4)
                    for p in window_ball_ints_t1_q4(w_int, n):
                        owners = win_owner.get(p)
                        if owners is None:
                            win_owner[p] = [idx]
                        else:
                            for prev_idx in owners:
                                pair = (prev_idx, idx)
                                if pair not in seen_pairs:
                                    seen_pairs.add(pair)
                                    if len(violations) < max_witnesses:
                                        u, v = words[prev_idx], words[idx]
                                        violations.append({
                                            "u": word_to_str(u, q),
                                            "v": word_to_str(v, q),
                                            "d_L": lev(u, v),
                                            "d_SL": seqlev(u, v),
                                            "colliding_window": word_to_str(int_to_word(p, n, 4), 4),
                                        })
                            owners.append(idx)
                total_violations = len(seen_pairs)
            else:
                win_owner_w: Dict[Word, List[int]] = {}
                seen_pairs = set()
                for idx, w in enumerate(words):
                    for p in window_ball(w, t, q):
                        owners = win_owner_w.get(p)
                        if owners is None:
                            win_owner_w[p] = [idx]
                        else:
                            for prev_idx in owners:
                                pair = (prev_idx, idx)
                                if pair not in seen_pairs:
                                    seen_pairs.add(pair)
                                    if len(violations) < max_witnesses:
                                        u, v = words[prev_idx], words[idx]
                                        violations.append({
                                            "u": word_to_str(u, q),
                                            "v": word_to_str(v, q),
                                            "d_L": lev(u, v),
                                            "d_SL": seqlev(u, v),
                                            "colliding_window": word_to_str(p, q),
                                        })
                            owners.append(idx)
                total_violations = len(seen_pairs)

        elif mode == "full-read":
            # Exact prefix-index collision detection over E_t(w)
            eballs = [edit_ball(w, t, q) for w in words]
            exact_owner: Dict[Word, List[int]] = {}
            for idx, eb in enumerate(eballs):
                for s in eb:
                    exact_owner.setdefault(s, []).append(idx)
            seen_pairs = set()
            for idx, eb in enumerate(eballs):
                for s in eb:
                    for k in range(len(s) + 1):
                        pref = s[:k]
                        owners = exact_owner.get(pref)
                        if owners:
                            for o in owners:
                                if o == idx:
                                    continue
                                pair = (o, idx) if o < idx else (idx, o)
                                if pair not in seen_pairs:
                                    seen_pairs.add(pair)
                                    if len(violations) < max_witnesses:
                                        u, v = words[pair[0]], words[pair[1]]
                                        violations.append({
                                            "u": word_to_str(u, q),
                                            "v": word_to_str(v, q),
                                            "d_L": lev(u, v),
                                            "d_SL": seqlev(u, v),
                                            "prefix_compatible_pair": [word_to_str(pref, q), word_to_str(s, q)],
                                        })
            total_violations = len(seen_pairs)

        elif mode == "isolated":
            total_violations = 0
            for i in range(len(words)):
                for j in range(i + 1, len(words)):
                    if not lev_at_least(words[i], words[j], 2 * t + 1):
                        total_violations += 1
                        if len(violations) < max_witnesses:
                            u, v = words[i], words[j]
                            violations.append({
                                "u": word_to_str(u, q),
                                "v": word_to_str(v, q),
                                "d_L": lev(u, v),
                                "d_SL": seqlev(u, v),
                            })

        elif mode in ("frame+edit-isolated", "frame+edit-windowed"):
            sub_mode = "isolated" if mode == "frame+edit-isolated" else "windowed"
            ball_owner: Dict[Word, List[int]] = {}
            seen_pairs = set()
            for idx, w in enumerate(words):
                for p in frame_edit_ball(w, t, frame_len, mode=sub_mode, boundary=boundary, q=q):
                    owners = ball_owner.get(p)
                    if owners is None:
                        ball_owner[p] = [idx]
                    else:
                        for prev_idx in owners:
                            pair = (prev_idx, idx)
                            if pair not in seen_pairs:
                                seen_pairs.add(pair)
                                if len(violations) < max_witnesses:
                                    u, v = words[prev_idx], words[idx]
                                    violations.append({
                                        "u": word_to_str(u, q),
                                        "v": word_to_str(v, q),
                                        "colliding_output": word_to_str(p, q),
                                    })
                        owners.append(idx)
            total_violations = len(seen_pairs)
        else:
            raise ValueError(f"Unsupported mode: {mode}")
    else:
        total_violations = -1

    min_dl: Optional[int] = None
    min_dsl: Optional[int] = None
    if compute_min_distances and len(words) <= 600:
        for i in range(len(words)):
            u = words[i]
            for j in range(i + 1, len(words)):
                v = words[j]
                dl = lev(u, v)
                dsl = seqlev(u, v)
                if min_dl is None or dl < min_dl:
                    min_dl = dl
                if min_dsl is None or dsl < min_dsl:
                    min_dsl = dsl

    return {
        "mode": mode,
        "q": q,
        "n": n,
        "t": t,
        "count": len(words),
        "lengths": lengths,
        "duplicates": duplicates,
        "bio_filter_failures": len(bio_failures),
        "min_d_L": min_dl,
        "min_d_SL": min_dsl,
        "max_homopolymer_run": max((max_homopolymer_run(w) for w in words), default=0),
        "gc_min_observed": round(min((gc_fraction(w) for w in words), default=0.0), 4),
        "gc_max_observed": round(max((gc_fraction(w) for w in words), default=0.0), 4),
        "valid": duplicates == 0 and len(lengths) <= 1 and len(bio_failures) == 0 and total_violations == 0,
        "violation_count": total_violations,
        "first_violations": violations,
    }


def _self_test() -> None:
    """Quick built-in consistency self-test."""
    # 1. Verify window_ball_ints_t1_q4 == window_ball exhaustively at n=4
    for w in itertools.product(range(4), repeat=4):
        b_ref = {word_to_int(p, 4) for p in window_ball(w, 1, 4)}
        b_fast = window_ball_ints_t1_q4(word_to_int(w, 4), 4)
        assert b_ref == b_fast, f"Mismatch at {w}: diff={b_ref ^ b_fast}"
    # 2. Verify canonical AACAC / ACGAA counterexample
    u, v = str_to_word("AACAC"), str_to_word("ACGAA")
    assert seqlev(u, v) == 3
    wit = pair_window_collision(u, v, 1, 4)
    assert wit is not None and word_to_str(wit, 4) == "AACGA"
    assert pair_fullread_collision(u, v, 1, 4) is None
    # 3. Verify frame+edit isolated vs windowed modes differ
    u2, v2 = str_to_word("ACGTAC"), str_to_word("ACGTCA")
    b_iso = frame_edit_ball(u2, s=0, frame_len=2, mode="isolated", boundary="right", q=4)
    b_win = frame_edit_ball(u2, s=0, frame_len=2, mode="windowed", boundary="right", q=4)
    assert len(b_iso) == 2 and len(b_win) == 16  # 4^2 suffixes overwrite the deleted 2-base right frame
    assert pair_frame_edit_collision(u2, v2, s=0, frame_len=2, mode="windowed", boundary="right", q=4) is not None
    # 4. Verify lev_at_least agrees with lev on n=5 sample
    for a in itertools.product(range(4), repeat=4):
        b = (0, 1, 2, 3)
        d = lev(a, b)
        for k in range(6):
            assert lev_at_least(a, b, k) == (d >= k)
    print("slcodes_lib self-test PASSED.")


if __name__ == "__main__":
    _self_test()
