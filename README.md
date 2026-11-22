# slcodes / Error Correction project archive — 2026-11-21

## Contents

| Path | What it is |
|---|---|
| `WHAT_WE_LEARNED.md` | Consolidated results, open problems, method lessons, caveats |
| `project_files/` | All 11 files attached to the project, unmodified |
| `new_checks_2026-11-21/` | One sanity script + JSON written while compiling this archive (see WHAT_WE_LEARNED §3.7), plus the copy of `slcode.py` it imports |

`project_files/`: AGENT_REFLECTION.md, CLAIMS.md, PROGRESS.md,
THEORETICAL_PROBLEMS.md, slcodes.tex, slcodes.pdf, slcode.py, verify_sl.py,
verify_fullread.py, route2d.py, audit_free.py.

## Important: what this archive is NOT

**It does not contain the chat transcripts.** Past conversations in this
project were not readable from the session that built this archive. The
summary was assembled from the project files and from short saved session
notes (last updated 2026-10-03). Anything said in chats but captured in
neither place is absent.

**The project files are the August 9–10 snapshot.** `slcodes.pdf` was built
2026-08-10 and `slcodes.tex` matches it. Later work recorded in the notes is
not in these files:

- Updated `slcodes.tex` with Theorem A (necessity, all parameters), Theorem B
  (d_L ≥ 4t+1 sufficiency, tight), the 2t+3 correction, the decoder-ordering
  corollary, and the new numbering
- `verify_necessity.py`, `verify_4t1.py`
- The `framecodes` package (v0.1.0)

Files referenced by the project documents or scripts but never attached to
the project:

- `route2c.py` (imported by `route2d.py`, so `route2d.py` will not run as is),
  `route2.py`, `route2b.py`
- `verify.py`, `exp_sizes.py`, `del_lp.py`, `strengthen.py`
- `result_*.json` checkpoints, `milp10.log`
- `RESEARCH_NOTES_construction.md`

If these exist in downloads from earlier chats, add them to the project so the
next archive is complete.

## Known problems in the archived draft

1. General "d_L ≥ 2t+3" claim is wrong for t ≥ 2 (correct threshold recorded
   later: 4t+1). Still present in this `slcodes.tex`.
2. "α(ball) = 6 at n=5" and the abstract's "50%" are contradicted by a
   13-word ball-disjoint code (WHAT_WE_LEARNED §3.7).
3. Conjecture 1 is listed as open here; notes record it as proved later.
