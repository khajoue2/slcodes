"""Optional array backends (NumPy on CPU, CuPy on GPU) for the exact t = 1 window-collision scan.

This module is never imported by the package `__init__`; NumPy / CuPy are imported lazily, only
when an accelerated backend is actually requested. The stdlib engine in `engine.py` stays the
default and the reference.

Algorithm (exact, same collision graph as `engine.find_window_collisions_t1_exact`):
1. Pack every barcode into a 2-bit-per-base uint64.
2. Generate each barcode's full B_1 window ball as a (chunk, 12n) matrix: for every position
   4 substitutions (the identity substitution reproduces the 0-edit window), 4 deletion +
   right-pad windows, 4 insertion + right-truncate windows. Duplicates are removed by the sort.
3. Partition windows by their leading bases so that one partition fits the memory budget, sort
   the (window, barcode_idx) records of a partition, drop repeated records, and emit every
   barcode pair inside each run of equal windows.
4. De-duplicate pairs across windows/partitions, keeping the smallest shared window as the
   witness (deterministic and identical for the numpy and gpu backends; the stdlib engine keeps
   the first window it happens to enumerate, so witnesses may differ while both are valid).

Pair classification (d_H, d_L, d_SL, d_box) is vectorised across pairs and mirrors
`engine.hamming_str` / `engine.dp_distances` cell for cell.
"""
from __future__ import annotations

import time
from typing import Dict, List, Optional, Sequence, Tuple

BACKENDS = ("auto", "cpu", "numpy", "gpu")

# Sort-size budgets (number of (window, idx) records per partition, before skew margin).
_NUMPY_SORT_BUDGET = 1 << 27
_GPU_SORT_BUDGET = 1 << 25
_GPU_POOL_LIMIT_BYTES = 3 * 1024 ** 3
_MAX_PAIR_CANDIDATES = 400_000_000


class BackendUnavailable(RuntimeError):
    """Raised when an explicitly requested array backend cannot be loaded."""


def _load_numpy():
    try:
        import numpy  # noqa: PLC0415
    except Exception as exc:  # pragma: no cover - depends on the interpreter
        raise BackendUnavailable(f"NumPy is not importable ({exc.__class__.__name__}: {exc})") from exc
    return numpy


def _load_cupy():
    try:
        import cupy  # noqa: PLC0415

        if cupy.cuda.runtime.getDeviceCount() < 1:
            raise RuntimeError("no CUDA device visible")
    except Exception as exc:  # pragma: no cover - depends on the machine
        raise BackendUnavailable(f"CuPy/CUDA is not usable ({exc.__class__.__name__}: {exc})") from exc
    pool = cupy.get_default_memory_pool()
    if pool.get_limit() == 0:
        pool.set_limit(size=_GPU_POOL_LIMIT_BYTES)
    return cupy


def backend_available(name: str) -> bool:
    """True if `name` ('cpu' | 'numpy' | 'gpu') can run in this interpreter."""
    if name == "cpu":
        return True
    try:
        if name == "numpy":
            _load_numpy()
        elif name == "gpu":
            _load_cupy()
        else:
            return False
    except BackendUnavailable:
        return False
    return True


def resolve_backend(name: str) -> Tuple[str, Optional[str]]:
    """Map a requested backend to one that can run here.

    Returns `(effective_backend, message)`. `message` is None unless an explicitly requested
    backend was unavailable and the stdlib engine is used instead.
    """
    if name not in BACKENDS:
        raise ValueError(f"Unsupported backend={name!r}; expected one of {BACKENDS}")
    if name == "cpu":
        return "cpu", None
    if name == "auto":
        for cand in ("gpu", "numpy"):
            if backend_available(cand):
                return cand, None
        return "cpu", None
    try:
        _xp(name)
    except BackendUnavailable as exc:
        return "cpu", f"backend '{name}' unavailable: {exc}; falling back to the stdlib 'cpu' engine."
    return name, None


def _xp(backend: str):
    if backend == "numpy":
        return _load_numpy()
    if backend == "gpu":
        return _load_cupy()
    raise ValueError(f"Not an array backend: {backend!r}")


def _to_host(xp, arr):
    return xp.asnumpy(arr) if hasattr(xp, "asnumpy") else arr


# ---------------------------------------------------------------------------
# Packing and ball generation
# ---------------------------------------------------------------------------

def pack_barcodes(barcodes: Sequence[str]):
    """Pack uniform-length uppercase ACGT barcodes into a host uint64 array (2 bits/base, A=0..T=3)."""
    np = _load_numpy()
    m = len(barcodes)
    n = len(barcodes[0]) if m else 0
    if n > 32:
        raise ValueError("Array backends support barcode length n <= 32.")
    raw = np.frombuffer("".join(barcodes).encode("ascii"), dtype=np.uint8)
    if raw.size != m * n:
        raise ValueError("Array backends require uniform-length barcodes.")
    lut = np.full(256, 255, dtype=np.uint8)
    for ch, val in (("A", 0), ("C", 1), ("G", 2), ("T", 3)):
        lut[ord(ch)] = val
    codes = lut[raw].reshape(m, n)
    if m and int(codes.max()) > 3:
        raise ValueError("Array backends require uppercase ACGT barcodes.")
    packed = np.zeros(m, dtype=np.uint64)
    for i in range(n):
        packed = (packed << np.uint64(2)) | codes[:, i].astype(np.uint64)
    return packed


def unpack_to_strings(packed, n: int) -> List[str]:
    """Inverse of `pack_barcodes` for a host uint64 array (vectorised `engine.int_to_dna`)."""
    np = _load_numpy()
    if len(packed) == 0:
        return []
    shifts = np.array([2 * (n - 1 - i) for i in range(n)], dtype=np.uint64)
    codes = ((packed[:, None] >> shifts[None, :]) & np.uint64(3)).astype(np.intp)
    text = np.frombuffer(b"ACGT", dtype=np.uint8)[codes].tobytes().decode("ascii")
    return [text[k : k + n] for k in range(0, len(text), n)]


def ball_windows_t1(xp, w, n: int):
    """Return the (len(w), 12n) uint64 matrix whose row r lists B_1(w[r]) (with repeats)."""
    np = _load_numpy()
    u64 = np.uint64
    out = xp.empty((w.shape[0], 12 * n), dtype=xp.uint64)
    full = (1 << (2 * n)) - 1
    col = 0
    for i in range(n):
        shift = 2 * (n - 1 - i)
        ins_mask = (1 << (shift + 2)) - 1
        high = w & u64(full & ~ins_mask)
        low = w & u64((1 << shift) - 1)
        sub_base = high | low
        del_base = high | (low << u64(2))
        ins_base = high | ((w & u64(ins_mask)) >> u64(2))
        for a in range(4):
            out[:, col] = sub_base | u64(a << shift)
            out[:, col + 4] = del_base | u64(a)
            out[:, col + 8] = ins_base | u64(a << shift)
            col += 1
        col += 8
    return out


# ---------------------------------------------------------------------------
# Sorted-window collision scan
# ---------------------------------------------------------------------------

def _pairs_from_sorted(xp, win, idx):
    """Given records sorted by (win, idx) with no repeats, return per-pair (pair_key, window).

    pair_key = (smaller_idx << 32) | larger_idx; one row per (pair, shared window).
    """
    np = _load_numpy()
    size = int(win.shape[0])
    empty = (xp.empty(0, dtype=xp.uint64), xp.empty(0, dtype=xp.uint64))
    if size < 2:
        return empty
    same_prev = xp.zeros(size, dtype=bool)
    same_prev[1:] = win[1:] == win[:-1]
    in_group = same_prev.copy()
    in_group[:-1] |= same_prev[1:]
    win = win[in_group]
    idx = idx[in_group]
    same_prev = same_prev[in_group]
    size = int(win.shape[0])
    if size < 2:
        return empty
    is_start = ~same_prev
    starts = xp.flatnonzero(is_start)
    group_id = xp.cumsum(is_start.astype(xp.int64)) - 1
    rank = xp.arange(size, dtype=xp.int64) - starts[group_id]  # earlier records in the same run
    offsets = xp.cumsum(rank)
    total = int(offsets[-1])
    if total > _MAX_PAIR_CANDIDATES:
        raise MemoryError(
            f"{total:,} colliding (pair, window) records in one partition exceed the array-backend "
            f"limit ({_MAX_PAIR_CANDIDATES:,}); use the stdlib backend with --sample."
        )
    q = xp.arange(total, dtype=xp.int64)
    later = xp.searchsorted(offsets, q, side="right")
    earlier = later - 1 - (q - (offsets[later] - rank[later]))
    # Records are sorted by idx inside a run, so idx[earlier] < idx[later].
    pair_key = (idx[earlier] << np.uint64(32)) | idx[later]
    return pair_key, win[later]


def _first_window_per_pair(xp, pair_key, win):
    """Collapse (pair_key, win) rows to one row per pair, keeping the smallest window."""
    if int(pair_key.shape[0]) == 0:
        return pair_key, win
    order = xp.lexsort(xp.stack((win, pair_key)))
    pair_key = pair_key[order]
    win = win[order]
    keep = xp.ones(pair_key.shape[0], dtype=bool)
    keep[1:] = pair_key[1:] != pair_key[:-1]
    return pair_key[keep], win[keep]


def find_window_collisions_t1_arrays(
    barcodes: Sequence[str],
    backend: str = "numpy",
    sort_budget: Optional[int] = None,
    chunk: int = 1 << 16,
    stats: Optional[Dict[str, float]] = None,
    packed=None,
):
    """Exact B_1(u) ∩ B_1(v) != empty pairs as host arrays `(i, j, window)` sorted by (i, j), i < j.

    `window` is the smallest packed window shared by the pair. `stats`, if given, receives
    wall-clock seconds for packing, generation+sort+pairing, and the final host merge.
    """
    np = _load_numpy()
    xp = _xp(backend)
    t0 = time.perf_counter()
    m = len(barcodes)
    empty = (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64), np.empty(0, dtype=np.uint64))
    if m < 2:
        return empty
    n = len(barcodes[0])
    if packed is None:
        packed = pack_barcodes(barcodes)
    t_pack = time.perf_counter()

    idx_bits = max(1, (m - 1).bit_length())
    packed_key = 2 * n + idx_bits <= 64
    if sort_budget is None:
        sort_budget = _GPU_SORT_BUDGET if backend == "gpu" else _NUMPY_SORT_BUDGET
    total = 12 * n * m
    part_bases = 0
    while part_bases < n and total / (4 ** part_bases) > sort_budget / 2:
        part_bases += 1
    num_parts = 4 ** part_bases
    part_shift = np.uint64(2 * (n - part_bases))
    u64 = np.uint64

    w_dev = xp.asarray(packed)
    idx_dev = xp.arange(m, dtype=xp.uint64)
    host_keys: List[object] = []
    host_wins: List[object] = []

    for part in range(num_parts):
        wins_acc = []
        idxs_acc = []
        for lo in range(0, m, chunk):
            hi = min(m, lo + chunk)
            mat = ball_windows_t1(xp, w_dev[lo:hi], n)
            if packed_key:
                # One uint64 sort key per record: window in the high bits, barcode idx below.
                mat = (mat << u64(idx_bits)) | idx_dev[lo:hi, None]
                if num_parts > 1:
                    mat = mat[(mat >> (part_shift + u64(idx_bits))) == u64(part)]
                wins_acc.append(mat.ravel())
            else:
                idx_mat = xp.broadcast_to(idx_dev[lo:hi, None], mat.shape)
                if num_parts > 1:
                    sel = (mat >> part_shift) == u64(part)
                    wins_acc.append(mat[sel])
                    idxs_acc.append(idx_mat[sel])
                else:
                    wins_acc.append(mat.ravel())
                    idxs_acc.append(idx_mat.ravel())
            del mat
        if packed_key:
            keys = xp.concatenate(wins_acc)
            del wins_acc
            keys.sort()
            keep = xp.ones(keys.shape[0], dtype=bool)
            keep[1:] = keys[1:] != keys[:-1]
            keys = keys[keep]
            win = keys >> u64(idx_bits)
            idx = keys & u64((1 << idx_bits) - 1)
            del keys, keep
        else:
            win = xp.concatenate(wins_acc)
            idx = xp.concatenate(idxs_acc)
            del wins_acc, idxs_acc
            order = xp.lexsort(xp.stack((idx, win)))
            win = win[order]
            idx = idx[order]
            keep = xp.ones(win.shape[0], dtype=bool)
            keep[1:] = (win[1:] != win[:-1]) | (idx[1:] != idx[:-1])
            win = win[keep]
            idx = idx[keep]
            del order, keep
        pair_key, pair_win = _pairs_from_sorted(xp, win, idx)
        del win, idx
        pair_key, pair_win = _first_window_per_pair(xp, pair_key, pair_win)
        if int(pair_key.shape[0]):
            host_keys.append(_to_host(xp, pair_key))
            host_wins.append(_to_host(xp, pair_win))
        del pair_key, pair_win
    t_scan = time.perf_counter()

    if not host_keys:
        result = empty
    else:
        pair_key, pair_win = _first_window_per_pair(np, np.concatenate(host_keys), np.concatenate(host_wins))
        result = (
            (pair_key >> np.uint64(32)).astype(np.int64),
            (pair_key & np.uint64(0xFFFFFFFF)).astype(np.int64),
            pair_win,
        )
    if stats is not None:
        stats["pack_sec"] = t_pack - t0
        stats["scan_sec"] = t_scan - t_pack
        stats["merge_sec"] = time.perf_counter() - t_scan
        stats["partitions"] = num_parts
        stats["packed_sort_key"] = packed_key
    return result


def find_window_collisions_t1(
    barcodes: Sequence[str],
    backend: str = "numpy",
    sort_budget: Optional[int] = None,
) -> Dict[Tuple[int, int], int]:
    """Dict form matching `engine.find_window_collisions_t1_exact`: (i, j) -> packed window int."""
    i_arr, j_arr, win = find_window_collisions_t1_arrays(barcodes, backend=backend, sort_budget=sort_budget)
    return dict(zip(zip(i_arr.tolist(), j_arr.tolist()), win.tolist()))


# ---------------------------------------------------------------------------
# Vectorised pair classification
# ---------------------------------------------------------------------------

_GPU_DP_KERNEL = None

_GPU_DP_SOURCE = """
int prev[33];
int curr[33];
int i_lo = n - t; if (i_lo < 0) i_lo = 0;
int j_lo = i_lo;
for (int j = 0; j <= n; ++j) prev[j] = j;
int min_last_col = prev[n];
int min_box = 2 * n;
if (i_lo == 0) { for (int j = j_lo; j <= n; ++j) if (prev[j] < min_box) min_box = prev[j]; }
for (int i = 1; i <= n; ++i) {
    int ai = (int)((u >> (2 * (n - i))) & 3);
    curr[0] = i;
    for (int j = 1; j <= n; ++j) {
        int bj = (int)((v >> (2 * (n - j))) & 3);
        int best = prev[j] + 1;
        int c2 = curr[j - 1] + 1;
        if (c2 < best) best = c2;
        int c3 = prev[j - 1] + (ai == bj ? 0 : 1);
        if (c3 < best) best = c3;
        curr[j] = best;
    }
    if (curr[n] < min_last_col) min_last_col = curr[n];
    if (i >= i_lo) { for (int j = j_lo; j <= n; ++j) if (curr[j] < min_box) min_box = curr[j]; }
    for (int j = 0; j <= n; ++j) prev[j] = curr[j];
}
int row_min = prev[0];
for (int j = 1; j <= n; ++j) if (prev[j] < row_min) row_min = prev[j];
int sl = row_min < min_last_col ? row_min : min_last_col;
dl = prev[n];
dsl = sl;
dbox = sl < min_box ? sl : min_box;
"""


def _hamming_packed(xp, u, v):
    np = _load_numpy()
    u64 = np.uint64
    x = u ^ v
    x = (x | (x >> u64(1))) & u64(0x5555555555555555)
    x = (x & u64(0x3333333333333333)) + ((x >> u64(2)) & u64(0x3333333333333333))
    x = (x + (x >> u64(4))) & u64(0x0F0F0F0F0F0F0F0F)
    return ((x * u64(0x0101010101010101)) >> u64(56)).astype(xp.uint8)


def _dp_generic(xp, u, v, n: int, t: int):
    """Wagner-Fischer over all pairs at once (vector per DP cell); mirrors engine.dp_distances."""
    np = _load_numpy()
    count = int(u.shape[0])
    a = [((u >> np.uint64(2 * (n - 1 - i))) & np.uint64(3)).astype(xp.uint8) for i in range(n)]
    b = [((v >> np.uint64(2 * (n - 1 - j))) & np.uint64(3)).astype(xp.uint8) for j in range(n)]
    lo = max(0, n - t)
    prev = [xp.full(count, j, dtype=xp.uint8) for j in range(n + 1)]
    min_last_col = prev[n].copy()
    min_box = xp.full(count, 2 * n, dtype=xp.uint8)
    if lo == 0:
        for j in range(lo, n + 1):
            min_box = xp.minimum(min_box, prev[j])
    for i in range(1, n + 1):
        curr = [xp.full(count, i, dtype=xp.uint8)]
        ai = a[i - 1]
        for j in range(1, n + 1):
            best = xp.minimum(prev[j], curr[j - 1]) + 1
            best = xp.minimum(best, prev[j - 1] + (ai != b[j - 1]))
            curr.append(best.astype(xp.uint8))
        min_last_col = xp.minimum(min_last_col, curr[n])
        if i >= lo:
            for j in range(lo, n + 1):
                min_box = xp.minimum(min_box, curr[j])
        prev = curr
    row_min = prev[0]
    for j in range(1, n + 1):
        row_min = xp.minimum(row_min, prev[j])
    dsl = xp.minimum(row_min, min_last_col)
    return prev[n], dsl, xp.minimum(dsl, min_box)


def pair_distances(packed, n: int, i_arr, j_arr, t: int = 1, backend: str = "numpy", chunk: int = 1 << 18):
    """Host uint8 arrays (d_H, d_L, d_SL, d_box_t) for barcode index pairs (i_arr[k], j_arr[k])."""
    global _GPU_DP_KERNEL
    np = _load_numpy()
    xp = _xp(backend)
    count = int(len(i_arr))
    out = [np.empty(count, dtype=np.uint8) for _ in range(4)]
    if backend == "gpu":
        chunk = max(chunk, 1 << 22)
        if _GPU_DP_KERNEL is None:
            _GPU_DP_KERNEL = xp.ElementwiseKernel(
                "uint64 u, uint64 v, int32 n, int32 t",
                "uint8 dl, uint8 dsl, uint8 dbox",
                _GPU_DP_SOURCE,
                "whitelist_audit_dp_distances",
            )
    for lo in range(0, count, chunk):
        hi = min(count, lo + chunk)
        u = xp.asarray(packed[i_arr[lo:hi]])
        v = xp.asarray(packed[j_arr[lo:hi]])
        dh = _hamming_packed(xp, u, v)
        if backend == "gpu":
            dl, dsl, dbox = _GPU_DP_KERNEL(u, v, np.int32(n), np.int32(t))
        else:
            dl, dsl, dbox = _dp_generic(xp, u, v, n, t)
        for dst, src in zip(out, (dh, dl, dsl, dbox)):
            dst[lo:hi] = _to_host(xp, src)
    return tuple(out)


# ---------------------------------------------------------------------------
# Entry points used by engine.run_channel_audit and the `summary` CLI command
# ---------------------------------------------------------------------------

def scan_and_classify_t1(barcodes: Sequence[str], backend: str, stats: Optional[Dict[str, float]] = None):
    """Return host arrays (i, j, window, d_H, d_L, d_SL, d_box) for every B_1-colliding pair."""
    n = len(barcodes[0]) if len(barcodes) else 0
    t_pack = time.perf_counter()
    packed = pack_barcodes(barcodes) if len(barcodes) else None
    t_pack = time.perf_counter() - t_pack
    i_arr, j_arr, win = find_window_collisions_t1_arrays(barcodes, backend=backend, stats=stats, packed=packed)
    t0 = time.perf_counter()
    if len(i_arr):
        dh, dl, dsl, dbox = pair_distances(packed, n, i_arr, j_arr, t=1, backend=backend)
    else:
        np = _load_numpy()
        dh = dl = dsl = dbox = np.empty(0, dtype=np.uint8)
    if stats is not None:
        stats["pack_sec"] = t_pack
        stats["classify_sec"] = time.perf_counter() - t0
    return i_arr, j_arr, win, dh, dl, dsl, dbox


def tier_summary_from_arrays(m: int, i_arr, j_arr, dh, dl, dsl, t: int = 1) -> Dict[str, object]:
    """Tier counts in the exact shape of `run_channel_audit(...)["tier_summary"]` (+ min distances)."""
    np = _load_numpy()
    thresh = 2 * t + 1
    count = int(len(i_arr))

    def tier(mask) -> Dict[str, object]:
        pairs = int(mask.sum())
        touched = np.zeros(m, dtype=bool)
        touched[i_arr[mask]] = True
        touched[j_arr[mask]] = True
        affected = int(touched.sum())
        return {
            "colliding_pairs": pairs,
            "affected_barcodes": affected,
            "affected_pct": round(100.0 * affected / m, 4) if m else 0.0,
        }

    everything = np.ones(count, dtype=bool)
    summary: Dict[str, object] = {}
    for name, mask in (
        ("hamming", dh < thresh),
        ("isolated", dl < thresh),
        ("full-read", dsl < thresh),
        ("windowed", everything),
    ):
        entry = tier(mask)
        entry["safe"] = entry["colliding_pairs"] == 0
        summary[name] = entry
    silent = tier(dsl >= thresh)
    summary["silent_window_only"] = {
        "description": "Pairs passing d_SL >= 2t+1 (full-read safe) yet silently colliding under fixed-window extraction.",
        **silent,
    }
    return {
        "tier_summary": summary,
        "min_observed_among_collisions": {
            "d_H": int(dh.min()) if count else None,
            "d_L": int(dl.min()) if count else None,
            "d_SL": int(dsl.min()) if count else None,
        },
    }


def run_channel_summary(barcodes: Sequence[str], backend: str = "numpy") -> Dict[str, object]:
    """Counts-only t = 1 audit that never builds per-pair Python records (for multi-million scans).

    `barcodes` must be clean (unique, uniform length, uppercase ACGT), as for `run_channel_audit`.
    """
    stats: Dict[str, float] = {}
    t0 = time.perf_counter()
    m = len(barcodes)
    n = len(barcodes[0]) if m else 0
    i_arr, j_arr, _win, dh, dl, dsl, _dbox = scan_and_classify_t1(barcodes, backend, stats=stats)
    out = tier_summary_from_arrays(m, i_arr, j_arr, dh, dl, dsl, t=1)
    out.update({
        "n": n,
        "t": 1,
        "barcode_count": m,
        "total_unordered_pairs": m * (m - 1) // 2,
        "scan_mode": f"exact_B1_sorted_windows(backend={backend})",
        "backend_timings_sec": {k: (round(v, 3) if isinstance(v, float) else v) for k, v in stats.items()},
        "total_elapsed_sec": round(time.perf_counter() - t0, 3),
    })
    return out
