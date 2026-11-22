"""Audit a DNA barcode set under both fixed-window and full-read edit decoders.

Pure Python 3.12 standard library. Uses fast-path pruning (d_L >= 4t+1 -> disjoint)
so it scales to deployed barcode sets (n = 8..12, t = 1). No side effects on import.
"""
import argparse
import itertools
import json
from typing import Dict, List, Optional, Sequence, Set, Tuple

ALPHABET = "ACGT"
CHAR_TO_INT = {c: i for i, c in enumerate(ALPHABET)}
Word = Tuple[int, ...]


def str_to_word(s: str) -> Word:
    return tuple(CHAR_TO_INT[c] for c in s.strip().upper())


def word_to_str(w: Word) -> str:
    return "".join(ALPHABET[c] for c in w)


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


def window_ball_from_edits(eb: Set[Word], n: int, q: int = 4) -> Set[Word]:
    out: Set[Word] = set()
    for x in eb:
        if len(x) >= n:
            out.add(x[:n])
        else:
            for tail in itertools.product(range(q), repeat=n - len(x)):
                out.add(x + tail)
    return out


def find_prefix_collision(eu: Set[Word], ev: Set[Word]) -> Optional[Tuple[Word, Word]]:
    for a in eu:
        la = len(a)
        for b in ev:
            lb = len(b)
            if la <= lb and b[:la] == a:
                return (a, b)
            if lb < la and a[:lb] == b:
                return (a, b)
    return None


def audit_barcodes(barcodes: Sequence[str], t: int = 1, max_witnesses: int = 25) -> Dict[str, object]:
    """Audit pairwise windowed and full-read decodability on a DNA barcode list."""
    words = [str_to_word(b) for b in barcodes]
    lengths = sorted({len(w) for w in words})
    if len(lengths) > 1:
        raise ValueError(f"Expected uniform barcode length, got lengths={lengths}")
    n = lengths[0] if lengths else 0

    eb_cache: Dict[Word, Set[Word]] = {}
    wb_cache: Dict[Word, Set[Word]] = {}

    def get_eb(w: Word) -> Set[Word]:
        if w not in eb_cache:
            eb_cache[w] = edit_ball(w, t, 4)
        return eb_cache[w]

    def get_wb(w: Word) -> Set[Word]:
        if w not in wb_cache:
            wb_cache[w] = window_ball_from_edits(get_eb(w), n, 4)
        return wb_cache[w]

    total_pairs = 0
    sl_valid_pairs = 0
    window_collisions = 0
    silent_sl_window_collisions = 0
    fullread_collisions = 0
    affected_window_barcodes: Set[int] = set()
    window_witnesses: List[Dict[str, object]] = []
    fullread_witnesses: List[Dict[str, object]] = []
    min_dl: Optional[int] = None
    min_dsl: Optional[int] = None

    for i in range(len(words)):
        u = words[i]
        for j in range(i + 1, len(words)):
            v = words[j]
            total_pairs += 1
            dl = lev(u, v)
            dsl = seqlev(u, v)
            min_dl = dl if min_dl is None else min(min_dl, dl)
            min_dsl = dsl if min_dsl is None else min(min_dsl, dsl)
            sl_ok = dsl >= 2 * t + 1
            if sl_ok:
                sl_valid_pairs += 1

            # Theorem B fast path: d_L >= 4t+1 guarantees both windowed and full-read safety
            if dl >= 4 * t + 1:
                continue

            inter = get_wb(u) & get_wb(v)
            if inter:
                window_collisions += 1
                affected_window_barcodes.add(i)
                affected_window_barcodes.add(j)
                if sl_ok:
                    silent_sl_window_collisions += 1
                if len(window_witnesses) < max_witnesses:
                    p = next(iter(inter))
                    window_witnesses.append({
                        "u": word_to_str(u),
                        "v": word_to_str(v),
                        "d_L": dl,
                        "d_SL": dsl,
                        "passes_SL_rule": sl_ok,
                        "colliding_window": word_to_str(p),
                    })

                fr = find_prefix_collision(get_eb(u), get_eb(v))
                if fr is not None:
                    fullread_collisions += 1
                    if len(fullread_witnesses) < max_witnesses:
                        fullread_witnesses.append({
                            "u": word_to_str(u),
                            "v": word_to_str(v),
                            "d_L": dl,
                            "d_SL": dsl,
                            "prefix_compatible_pair": [word_to_str(fr[0]), word_to_str(fr[1])],
                        })

    return {
        "n": n,
        "t": t,
        "barcode_count": len(words),
        "total_pairs": total_pairs,
        "min_d_L": min_dl,
        "min_d_SL": min_dsl,
        "pairs_passing_SL_ge_2t1": sl_valid_pairs,
        "window_colliding_pairs": window_collisions,
        "silent_window_failures_despite_SL": silent_sl_window_collisions,
        "affected_barcodes_window": len(affected_window_barcodes),
        "fullread_colliding_pairs": fullread_collisions,
        "window_safe": window_collisions == 0,
        "fullread_safe": fullread_collisions == 0,
        "window_witnesses": window_witnesses,
        "fullread_witnesses": fullread_witnesses,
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
        raise ValueError("JSON input must be a list or an object containing 'code'.")
    return [line.strip() for line in raw.splitlines() if line.strip() and not line.strip().startswith("#")]


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit DNA barcodes under windowed and full-read decoders.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--input", type=str, help="Path to text file (1 barcode/line) or JSON.")
    group.add_argument("--barcodes", nargs="+", help="Inline DNA barcodes to audit.")
    parser.add_argument("--t", type=int, default=1, help="Edit error radius.")
    parser.add_argument("--out", type=str, default="", help="Optional JSON output path.")
    args = parser.parse_args()

    barcodes = _load_barcodes(args.input) if args.input else args.barcodes
    report = audit_barcodes(barcodes, t=args.t)
    text = json.dumps(report, indent=2)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            f.write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
