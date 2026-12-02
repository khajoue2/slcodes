"""Independent brute-force verifier for a ball-disjoint codebook JSON (uses only the reference slcode.sl_ball).

Usage: python3 verify_codebook.py <codebook.json> [--expect-size K]
Checks: alphabet/length, distinctness, optional max homopolymer run (problem.max_h), and that the reference
fixed-window read balls of every pair of codewords are disjoint. Exit code 0 iff everything passes.
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import slcode  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("path")
    ap.add_argument("--expect-size", type=int, default=None)
    a = ap.parse_args()
    d = json.load(open(a.path))
    n, q, max_h = d["problem"]["n"], d["problem"]["q"], d["problem"]["max_h"]
    assert (q, n, d["problem"]["t"]) == (4, 6, 1) and slcode.Q == 4
    code = d["codebook"]
    ok = True
    ws = []
    for s in code:
        if len(s) != n or any(c not in "ACGT" for c in s):
            print("BAD WORD", s)
            ok = False
            continue
        ws.append(tuple("ACGT".index(c) for c in s))
    if len(set(ws)) != len(code):
        print("DUPLICATES or bad words")
        ok = False
    if max_h is not None:
        for w in ws:
            if slcode.maxrun(w) > max_h:
                print("RUN VIOLATION", w)
                ok = False
    balls = [slcode.sl_ball(w, n) for w in ws]
    pairs = bad = 0
    for i in range(len(ws)):
        for j in range(i + 1, len(ws)):
            pairs += 1
            if balls[i] & balls[j]:
                bad += 1
                print("BALL COLLISION", code[i], code[j])
    ok = ok and bad == 0
    if d.get("lower_bound") != len(code):
        print("lower_bound field != codebook size")
        ok = False
    if a.expect_size is not None and len(code) != a.expect_size:
        print("size mismatch: expected", a.expect_size)
        ok = False
    print("file=%s max_h=%s size=%d pairs_checked=%d collisions=%d union_of_balls=%d VERIFIED=%s" % (
        os.path.basename(a.path), max_h, len(code), pairs, bad, len(set().union(*balls)) if balls else 0, ok))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
