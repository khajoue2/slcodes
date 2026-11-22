"""Pure Python 3.12 toolkit for generating and validating DNA error-correcting barcode sets.

Supports windowed, full-read, and isolated edit channels, biological filters
(homopolymer run limit, GC-content range), greedy/randomized construction,
and independent pairwise verification. Zero external dependencies; no import side effects.
"""
import argparse
import itertools
import json
import random
from typing import Dict, FrozenSet, List, Optional, Sequence, Set, Tuple

ALPHABET = "ACGT"
CHAR_TO_INT = {c: i for i, c in enumerate(ALPHABET)}
Word = Tuple[int, ...]


def str_to_word(s: str) -> Word:
    s = s.strip().upper()
    return tuple(CHAR_TO_INT[c] for c in s)


def word_to_str(w: Word) -> str:
    return "".join(ALPHABET[c] for c in w)


def max_homopolymer_run(w: Word) -> int:
    if not w:
        return 0
    best = cur = 1
    for i in range(1, len(w)):
        cur = cur + 1 if w[i] == w[i - 1] else 1
        if cur > best:
            best = cur
    return best


def gc_fraction(w: Word) -> float:
    if not w:
        return 0.0
    gc = sum(1 for c in w if c in (1, 2))  # C=1, G=2
    return gc / len(w)


def lev(a: Sequence[int], b: Sequence[int]) -> int:
    la, lb = len(a), len(b)
    prev = list(range(lb + 1))
    for i in range(1, la + 1):
        curr = [i] + [0] * lb
        ai = a[i - 1]
        for j in range(1, lb + 1):
            curr[j] = min(prev[j] + 1, curr[j - 1] + 1, prev[j - 1] + (0 if ai == b[j - 1] else 1))
        prev = curr
    return prev[lb]


def seqlev(a: Sequence[int], b: Sequence[int]) -> int:
    la, lb = len(a), len(b)
    D = [[0] * (lb + 1) for _ in range(la + 1)]
    for i in range(la + 1):
        D[i][0] = i
    for j in range(lb + 1):
        D[0][j] = j
    for i in range(1, la + 1):
        ai = a[i - 1]
        for j in range(1, lb + 1):
            D[i][j] = min(
                D[i - 1][j] + 1,
                D[i][j - 1] + 1,
                D[i - 1][j - 1] + (0 if ai == b[j - 1] else 1),
            )
    return min(min(D[la][j] for j in range(lb + 1)), min(D[i][lb] for i in range(la + 1)))


def edits_one(w: Word, q: int = 4) -> Set[Word]:
    out: Set[Word] = {w}
    n = len(w)
    for i in range(n):
        out.add(w[:i] + w[i + 1 :])
        for a in range(q):
            out.add(w[:i] + (a,) + w[i:])
            if a != w[i]:
                out.add(w[:i] + (a,) + w[i + 1 :])
    for a in range(q):
        out.add(w + (a,))
    return out


def edit_ball(w: Word, t: int, q: int = 4) -> FrozenSet[Word]:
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


def window_ball(w: Word, t: int, q: int = 4) -> FrozenSet[Word]:
    n = len(w)
    out: Set[Word] = set()
    for x in edit_ball(w, t, q):
        if len(x) >= n:
            out.add(x[:n])
        else:
            pad_len = n - len(x)
            for tail in itertools.product(range(q), repeat=pad_len):
                out.add(x + tail)
    return frozenset(out)


def pair_window_collision(u: Word, v: Word, t: int, q: int = 4) -> Optional[Word]:
    """Return a colliding length-n window in B_t(u) ∩ B_t(v), or None if disjoint.

    Uses necessity (d_SL <= 2t) and sufficiency (d_L >= 4t+1) fast-path pruning before
    materializing balls, so it scales cleanly to longer barcodes (n = 8..12) at t = 1.
    """
    if lev(u, v) >= 4 * t + 1:
        return None
    bu = window_ball(u, t, q)
    bv = window_ball(v, t, q)
    inter = bu & bv
    return next(iter(inter)) if inter else None


def pair_fullread_collision(u: Word, v: Word, t: int, q: int = 4) -> Optional[Tuple[Word, Word]]:
    """Return prefix-compatible (x_u, x_v) in E_t(u) x E_t(v), or None if full-read safe."""
    if lev(u, v) >= 4 * t + 1:
        return None
    eu = edit_ball(u, t, q)
    ev = edit_ball(v, t, q)
    for a in eu:
        la = len(a)
        for b in ev:
            lb = len(b)
            if la <= lb and b[:la] == a:
                return (a, b)
            if lb < la and a[:lb] == b:
                return (a, b)
    return None


def filter_candidates(
    n: int,
    max_run: Optional[int] = None,
    gc_min: float = 0.0,
    gc_max: float = 1.0,
    q: int = 4,
) -> List[Word]:
    out: List[Word] = []
    for w in itertools.product(range(q), repeat=n):
        if max_run is not None and max_homopolymer_run(w) > max_run:
            continue
        gc = gc_fraction(w)
        if gc < gc_min - 1e-12 or gc > gc_max + 1e-12:
            continue
        out.append(w)
    return out


def generate_greedy(
    mode: str,
    n: int,
    t: int,
    max_run: Optional[int] = None,
    gc_min: float = 0.0,
    gc_max: float = 1.0,
    tries: int = 50,
    seed: int = 0,
    q: int = 4,
) -> Dict[str, object]:
    """Generate a valid DNA barcode set by randomized greedy packing."""
    candidates = filter_candidates(n, max_run=max_run, gc_min=gc_min, gc_max=gc_max, q=q)
    rng = random.Random(seed)
    best: List[Word] = []

    if mode == "windowed":
        balls = {w: window_ball(w, t, q) for w in candidates}
        for _ in range(tries):
            order = candidates[:]
            rng.shuffle(order)
            code: List[Word] = []
            used: Set[Word] = set()
            for w in order:
                bw = balls[w]
                if used.isdisjoint(bw):
                    code.append(w)
                    used |= bw
            if len(code) > len(best):
                best = code
    elif mode == "isolated":
        min_dl = 2 * t + 1
        for _ in range(tries):
            order = candidates[:]
            rng.shuffle(order)
            code = []
            for w in order:
                if all(lev(w, c) >= min_dl for c in code):
                    code.append(w)
            if len(code) > len(best):
                best = code
    elif mode == "cf-4t1":
        min_dl = 4 * t + 1
        for _ in range(tries):
            order = candidates[:]
            rng.shuffle(order)
            code = []
            for w in order:
                if all(lev(w, c) >= min_dl for c in code):
                    code.append(w)
            if len(code) > len(best):
                best = code
    elif mode == "full-read":
        eballs = {w: edit_ball(w, t, q) for w in candidates}
        for _ in range(tries):
            order = candidates[:]
            rng.shuffle(order)
            code = []
            for w in order:
                ew = eballs[w]
                ok = True
                for c in code:
                    ec = eballs[c]
                    for a in ew:
                        la = len(a)
                        for b in ec:
                            lb = len(b)
                            if (la <= lb and b[:la] == a) or (lb < la and a[:lb] == b):
                                ok = False
                                break
                        if not ok:
                            break
                    if not ok:
                        break
                if ok:
                    code.append(w)
            if len(code) > len(best):
                best = code
    else:
        raise ValueError(f"Unsupported mode: {mode}")

    val_mode = "windowed" if mode == "cf-4t1" else mode
    validation = validate_code([word_to_str(w) for w in best], mode=val_mode, t=t, q=q)
    return {
        "mode": mode,
        "q": q,
        "n": n,
        "t": t,
        "filters": {"max_run": max_run, "gc_min": gc_min, "gc_max": gc_max},
        "candidate_pool_size": len(candidates),
        "tries": tries,
        "seed": seed,
        "status": "HEURISTIC",
        "size": len(best),
        "code": [word_to_str(w) for w in best],
        "validation": validation,
    }


def validate_code(barcodes: Sequence[str], mode: str, t: int, q: int = 4) -> Dict[str, object]:
    """Independently verify a DNA barcode list under the specified channel mode."""
    words = [str_to_word(b) for b in barcodes]
    lengths = sorted({len(w) for w in words})
    duplicates = len(words) - len(set(words))
    violations: List[Dict[str, object]] = []
    min_dl = None
    min_dsl = None

    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            u, v = words[i], words[j]
            dl = lev(u, v)
            dsl = seqlev(u, v)
            min_dl = dl if min_dl is None else min(min_dl, dl)
            min_dsl = dsl if min_dsl is None else min(min_dsl, dsl)
            if mode == "windowed":
                wit = pair_window_collision(u, v, t, q)
                if wit is not None:
                    violations.append({
                        "u": word_to_str(u),
                        "v": word_to_str(v),
                        "d_L": dl,
                        "d_SL": dsl,
                        "colliding_window": word_to_str(wit),
                    })
            elif mode == "full-read":
                wit = pair_fullread_collision(u, v, t, q)
                if wit is not None:
                    violations.append({
                        "u": word_to_str(u),
                        "v": word_to_str(v),
                        "d_L": dl,
                        "d_SL": dsl,
                        "prefix_compatible_pair": [word_to_str(wit[0]), word_to_str(wit[1])],
                    })
            elif mode == "isolated":
                if dl < 2 * t + 1:
                    violations.append({
                        "u": word_to_str(u),
                        "v": word_to_str(v),
                        "d_L": dl,
                        "d_SL": dsl,
                    })
            else:
                raise ValueError(f"Unsupported validation mode: {mode}")

    return {
        "mode": mode,
        "t": t,
        "count": len(words),
        "lengths": lengths,
        "duplicates": duplicates,
        "min_d_L": min_dl,
        "min_d_SL": min_dsl,
        "max_homopolymer_run": max((max_homopolymer_run(w) for w in words), default=0),
        "valid": duplicates == 0 and len(violations) == 0,
        "violation_count": len(violations),
        "first_violations": violations[:10],
    }


def _load_barcodes(path: str) -> List[str]:
    with open(path, "r", encoding="utf-8") as f:
        raw = f.read().strip()
    if raw.startswith("{") or raw.startswith("["):
        data = json.loads(raw)
        if isinstance(data, list):
            return [str(x) for x in data]
        if isinstance(data, dict) and "code" in data:
            return [str(x) for x in data["code"]]
        raise ValueError("JSON input must be a list of strings or an object with a 'code' field.")
    return [line.strip() for line in raw.splitlines() if line.strip() and not line.strip().startswith("#")]


def main() -> None:
    parser = argparse.ArgumentParser(description="DNA error-correcting barcode toolkit.")
    sub = parser.add_subparsers(dest="cmd", required=True)

    g = sub.add_parser("generate", help="Generate a barcode set via randomized greedy packing.")
    g.add_argument("--mode", choices=["windowed", "full-read", "isolated", "cf-4t1"], default="windowed")
    g.add_argument("--n", type=int, required=True)
    g.add_argument("--t", type=int, default=1)
    g.add_argument("--max-run", type=int, default=None)
    g.add_argument("--gc-min", type=float, default=0.0)
    g.add_argument("--gc-max", type=float, default=1.0)
    g.add_argument("--tries", type=int, default=50)
    g.add_argument("--seed", type=int, default=0)
    g.add_argument("--out", type=str, default="")

    v = sub.add_parser("validate", help="Validate an existing barcode list.")
    v.add_argument("--mode", choices=["windowed", "full-read", "isolated"], default="windowed")
    v.add_argument("--t", type=int, default=1)
    v.add_argument("--input", type=str, required=True)
    v.add_argument("--out", type=str, default="")

    args = parser.parse_args()
    if args.cmd == "generate":
        res = generate_greedy(
            mode=args.mode,
            n=args.n,
            t=args.t,
            max_run=args.max_run,
            gc_min=args.gc_min,
            gc_max=args.gc_max,
            tries=args.tries,
            seed=args.seed,
        )
    else:
        barcodes = _load_barcodes(args.input)
        res = validate_code(barcodes, mode=args.mode, t=args.t)

    text = json.dumps(res, indent=2)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            f.write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
