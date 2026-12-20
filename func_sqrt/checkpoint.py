"""Resumable checkpoints and optional chunked coefficient output.

A checkpoint is a pickle of plain Python types (ints, tuples, dicts, strings)
so it stays compact and easy to inspect.  Writes go to a temporary file in the
same directory and are installed with ``os.replace``, so an interruption never
leaves a half-written ``checkpoint.pkl``.
"""

from __future__ import annotations

import datetime
import os
import pickle
import sys
from typing import Callable, List, Optional, Sequence

import sympy as sp

from .errors import FuncSqrtError
from .series import Series, clean, iterate, to_series

__all__ = [
    "CHECKPOINT_VERSION",
    "DEFAULT_BLOCK_SIZE",
    "DEFAULT_CHUNK_SIZE",
    "atomic_write_bytes",
    "encode_coeff",
    "decode_coeff",
    "save_checkpoint",
    "load_checkpoint",
    "validate_checkpoint",
    "write_completed_chunks",
    "run_functional_root",
    "run_fractional_iterate",
]

CHECKPOINT_VERSION = 1
DEFAULT_BLOCK_SIZE = 1000
DEFAULT_CHUNK_SIZE = 1000

OneshotRoot = Callable[..., Series]


def _now() -> str:
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")


def _allow_long_ints() -> None:
    setter = getattr(sys, "set_int_max_str_digits", None)
    if setter is not None:
        setter(0)


def atomic_write_bytes(path: str, data: bytes) -> None:
    """Write ``data`` to ``path`` atomically (temp file in the same directory)."""
    directory = os.path.dirname(os.path.abspath(path)) or "."
    os.makedirs(directory, exist_ok=True)
    tmp = os.path.join(directory, os.path.basename(path) + ".tmp")
    try:
        with open(tmp, "wb") as fh:
            fh.write(data)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, path)
    except BaseException:
        try:
            os.remove(tmp)
        except FileNotFoundError:
            pass
        raise


def encode_coeff(value) -> object:
    """Encode a coefficient as a plain pickle-friendly value."""
    value = sp.sympify(value)
    if value.is_Rational:
        r = sp.Rational(value)
        return (int(r.p), int(r.q))
    return ("expr", str(value))


def decode_coeff(value):
    """Decode a coefficient stored by :func:`encode_coeff`."""
    if isinstance(value, tuple) and len(value) == 2 and value[0] == "expr":
        return clean(sp.sympify(value[1]))
    if isinstance(value, tuple) and len(value) == 2:
        return sp.Rational(int(value[0]), int(value[1]))
    if isinstance(value, int):
        return sp.Integer(value)
    raise FuncSqrtError(
        "checkpoint_corrupt",
        f"checkpoint coefficient is not a recognised encoding: {value!r}",
    )


def _encode_list(coeffs: Sequence) -> list:
    return [encode_coeff(c) for c in coeffs]


def _decode_list(values: Sequence) -> Series:
    return [decode_coeff(v) for v in values]


def _coeffs_equal(left: Sequence, right: Sequence) -> bool:
    if len(left) != len(right):
        return False
    for a, b in zip(left, right):
        if sp.sympify(a) != sp.sympify(b) and sp.simplify(sp.sympify(a) - sp.sympify(b)) != 0:
            return False
    return True


def save_checkpoint(
    path: str,
    *,
    f: Sequence,
    g: Sequence,
    n: Optional[int] = None,
    kind: str = "root",
    order: Optional[int] = 2,
    iterate: Optional[str] = None,
    multiplier=None,
    b1=None,
    engine: Optional[str] = None,
) -> dict:
    """Atomically save computed coefficients and compatibility metadata."""
    g = to_series(g)
    f = to_series(f)
    if n is None:
        n = len(g) - 1
    n = int(n)
    if n < 0 or len(g) < n + 1:
        raise FuncSqrtError("checkpoint_corrupt", "checkpoint degree does not match coefficients")
    payload = {
        "version": CHECKPOINT_VERSION,
        "n": n,
        "kind": str(kind),
        "order": None if order is None else int(order),
        "iterate": None if iterate is None else str(iterate),
        "multiplier": None if multiplier is None else encode_coeff(multiplier),
        "b1": None if b1 is None else encode_coeff(b1),
        "engine": None if engine is None else str(engine),
        "f": _encode_list(f[: n + 1] if len(f) > n + 1 else f),
        "g": _encode_list(g[: n + 1]),
        "saved_at": _now(),
        "format": "f/g coefficients: (numerator, denominator) or ('expr', string)",
    }
    atomic_write_bytes(path, pickle.dumps(payload, protocol=4))
    return payload


def load_checkpoint(path: str) -> dict:
    """Load a checkpoint and decode coefficients to sympy values.

    The returned dict keeps the original metadata and adds decoded ``f`` / ``g``
    lists.  ``raw`` holds the on-disk payload.
    """
    try:
        with open(path, "rb") as fh:
            raw = pickle.load(fh)
    except FileNotFoundError:
        raise
    except Exception as exc:
        raise FuncSqrtError(
            "checkpoint_corrupt",
            f"could not read checkpoint {path}: {exc}",
            path=path,
        ) from exc
    if not isinstance(raw, dict):
        raise FuncSqrtError("checkpoint_corrupt", "checkpoint is not a dict", path=path)
    if raw.get("version") != CHECKPOINT_VERSION:
        raise FuncSqrtError(
            "checkpoint_corrupt",
            f"unsupported checkpoint version {raw.get('version')!r}",
            path=path,
        )
    try:
        n = int(raw["n"])
        f = _decode_list(raw["f"])
        g = _decode_list(raw["g"])
    except (KeyError, TypeError, ValueError) as exc:
        raise FuncSqrtError(
            "checkpoint_corrupt",
            f"checkpoint is missing required fields: {exc}",
            path=path,
        ) from exc
    if n < 0 or len(g) != n + 1:
        raise FuncSqrtError(
            "checkpoint_corrupt",
            f"checkpoint n={n} does not match {len(g)} stored coefficients",
            path=path,
        )
    out = dict(raw)
    out["n"] = n
    out["f"] = f
    out["g"] = g
    out["b1"] = None if raw.get("b1") is None else decode_coeff(raw["b1"])
    out["multiplier"] = None if raw.get("multiplier") is None else decode_coeff(raw["multiplier"])
    out["raw"] = raw
    out["path"] = path
    return out


def validate_checkpoint(
    ckpt: dict,
    *,
    f: Sequence,
    kind: str,
    order: Optional[int],
    iterate: Optional[str],
    b1,
) -> None:
    """Raise if ``ckpt`` does not describe the requested problem."""
    if ckpt.get("kind") != kind:
        raise FuncSqrtError(
            "checkpoint_mismatch",
            f"checkpoint kind {ckpt.get('kind')!r} does not match requested {kind!r}",
        )
    if kind == "root" and ckpt.get("order") != order:
        raise FuncSqrtError(
            "checkpoint_mismatch",
            f"checkpoint order {ckpt.get('order')!r} does not match requested {order!r}",
        )
    if kind == "iterate" and str(ckpt.get("iterate")) != str(iterate):
        raise FuncSqrtError(
            "checkpoint_mismatch",
            f"checkpoint iterate {ckpt.get('iterate')!r} does not match requested {iterate!r}",
        )
    saved_b1 = ckpt.get("b1")
    if saved_b1 is not None and not _coeffs_equal([saved_b1], [b1]):
        raise FuncSqrtError(
            "checkpoint_mismatch",
            f"checkpoint g'(0) = {saved_b1} does not match requested {b1}",
        )
    f = to_series(f)
    saved_f = ckpt["f"]
    overlap = min(len(saved_f), len(f))
    if overlap == 0 or not _coeffs_equal(saved_f[:overlap], f[:overlap]):
        raise FuncSqrtError(
            "checkpoint_mismatch",
            "checkpoint input coefficients do not match the requested function",
        )


def _chunk_name(start: int, end: int) -> str:
    return "g_%06d_%06d.txt" % (start, end)


def _chunk_body(coeffs: Sequence) -> bytes:
    _allow_long_ints()
    return ("\n".join(str(c) for c in coeffs) + "\n").encode()


def _chunk_complete(path: str, expected_lines: int) -> bool:
    if not os.path.isfile(path):
        return False
    try:
        with open(path, "r", encoding="utf-8") as fh:
            lines = [ln for ln in fh.read().splitlines() if ln.strip()]
        return len(lines) == expected_lines
    except OSError:
        return False


def write_completed_chunks(
    chunk_dir: str,
    g: Sequence,
    n: int,
    chunk_size: int,
    *,
    final: bool = False,
) -> List[str]:
    """Write finished fixed-size chunks; skip files that are already complete.

    Degrees are 1-based, matching ``1..C``, ``C+1..2C``, ….  A trailing partial
    range is written only when ``final`` is true.  Obsolete partial files from
    an earlier shorter run are removed once a longer chunk covers them.
    """
    if chunk_size < 1:
        raise FuncSqrtError("invalid_chunk_size", "chunk_size must be at least 1")
    os.makedirs(chunk_dir, exist_ok=True)
    written: List[str] = []
    start = 1
    while start <= n:
        end = min(n, start + chunk_size - 1)
        complete = (end - start + 1) == chunk_size
        if not complete and not final:
            break
        path = os.path.join(chunk_dir, _chunk_name(start, end))
        expected = end - start + 1
        if not _chunk_complete(path, expected):
            atomic_write_bytes(path, _chunk_body(g[start : end + 1]))
            written.append(path)
        # Drop a shorter partial left by a previous run of the same start index.
        if complete or final:
            for name in os.listdir(chunk_dir):
                if not name.startswith("g_%06d_" % start) or not name.endswith(".txt"):
                    continue
                other = os.path.join(chunk_dir, name)
                if os.path.abspath(other) != os.path.abspath(path):
                    try:
                        os.remove(other)
                    except OSError:
                        pass
        start = end + 1
        if not complete:
            break
    return written


def _wants_incremental(checkpoint, block_size, chunk_dir) -> bool:
    return checkpoint is not None or block_size is not None or chunk_dir is not None


def _effective_block_size(block_size: Optional[int], checkpoint, chunk_dir) -> Optional[int]:
    if block_size is not None:
        if int(block_size) < 1:
            raise FuncSqrtError("invalid_block_size", "block_size must be at least 1")
        return int(block_size)
    if checkpoint is not None or chunk_dir is not None:
        return DEFAULT_BLOCK_SIZE
    return None


def _continue_sympy_root(a: Series, g: Series, N: int, m: int, b1) -> Series:
    """Extend known sympy coefficients with the generic term-by-term loop."""
    from .core import FunctionalRootError, _is_zero, _linear_factor

    b = list(g) + [sp.Integer(0)] * (N + 1 - len(g))
    M = len(g) - 1
    for n in range(max(M + 1, 2), N + 1):
        lam = _linear_factor(b1, n, m)
        if _is_zero(lam):
            raise FunctionalRootError(
                "not_unique",
                f"λ_{n} = 0 at n={n}, so b_{n} is not determined uniquely (g'(0) = {b1})",
                n=n, b1=b1,
            )
        h = iterate(b[: n + 1], m, n)
        b[n] = clean((a[n] - h[n]) / lam)
    return b[: N + 1]


def _all_rational(coeffs: Sequence) -> bool:
    try:
        return all(sp.sympify(c).is_Rational for c in coeffs)
    except Exception:
        return False


def run_functional_root(
    a: Sequence,
    m: int,
    b1,
    *,
    multiplier=None,
    engine: str = "auto",
    spill_dir: Optional[str] = None,
    checkpoint: Optional[str] = None,
    block_size: Optional[int] = None,
    chunk_dir: Optional[str] = None,
    chunk_size: Optional[int] = None,
    chosen_engine: str,
    oneshot: OneshotRoot,
) -> Series:
    """Compute a functional root, optionally checkpointing and writing chunks."""
    a = to_series(a)
    N = len(a) - 1
    if chunk_dir is not None:
        chunk_size = DEFAULT_CHUNK_SIZE if chunk_size is None else int(chunk_size)
        if chunk_size < 1:
            raise FuncSqrtError("invalid_chunk_size", "chunk_size must be at least 1")
    elif chunk_size is not None:
        raise FuncSqrtError("chunk_dir_required", "chunk_size requires chunk_dir")

    block = _effective_block_size(block_size, checkpoint, chunk_dir)
    g: Series
    M: int
    loaded = None
    if checkpoint and os.path.exists(checkpoint):
        loaded = load_checkpoint(checkpoint)
        validate_checkpoint(loaded, f=a, kind="root", order=m, iterate=None, b1=b1)
        M = int(loaded["n"])
        g = list(loaded["g"])
        if chunk_dir is not None:
            write_completed_chunks(chunk_dir, g, min(M, N), chunk_size, final=(M >= N))
        if M >= N:
            prefix = g[: N + 1]
            if chunk_dir is not None:
                write_completed_chunks(chunk_dir, prefix, N, chunk_size, final=True)
            return prefix
        if len(a) < M + 1:
            raise FuncSqrtError(
                "checkpoint_mismatch",
                "requested series is shorter than the saved checkpoint prefix of f",
            )
    else:
        if N < 1:
            g = [sp.Integer(0)]
            M = 0
        else:
            g = [sp.Integer(0), sp.sympify(b1)]
            M = 1

    def persist(coeffs: Series, degree: int, *, final: bool = False) -> None:
        if checkpoint:
            save_checkpoint(
                checkpoint,
                f=a,
                g=coeffs,
                n=degree,
                kind="root",
                order=m,
                multiplier=multiplier,
                b1=b1,
                engine=chosen_engine,
            )
        if chunk_dir is not None:
            write_completed_chunks(chunk_dir, coeffs, degree, chunk_size, final=final)

    if N >= 1 and M < 1:
        persist(g, M)

    if chosen_engine in ("flint", "flint_crt") and N >= 1:
        def on_block(coeffs, degree):
            persist(coeffs, degree, final=(degree >= N))

        from .engines import compute_flint_sqrt

        g = compute_flint_sqrt(
            a,
            chosen_engine,
            spill_dir=spill_dir,
            initial=g if M >= 1 else None,
            block_size=block,
            on_block=on_block,
        )
        persist(g, N, final=True)
        return g[: N + 1]

    # sympy (and any non-FLINT case): extend in blocks and checkpoint each one.
    if M >= N:
        persist(g[: N + 1], N, final=True)
        return g[: N + 1]

    if M <= 1 and (block is None or N <= (block or N)):
        g = oneshot(a)
        persist(g, N, final=True)
        return g

    step = N if block is None else block
    while M < N:
        target = min(N, M + step)
        if M <= 1:
            g = oneshot(a[: target + 1])
        elif _all_rational(a) and _all_rational(g):
            g = _continue_sympy_root(a[: target + 1], g, target, m, b1)
        else:
            g = oneshot(a[: target + 1])
        M = target
        persist(g, M, final=(M >= N))
    return g[: N + 1]


def run_fractional_iterate(
    a: Sequence,
    t,
    *,
    multiplier=None,
    engine: str = "auto",
    spill_dir: Optional[str] = None,
    checkpoint: Optional[str] = None,
    block_size: Optional[int] = None,
    chunk_dir: Optional[str] = None,
    chunk_size: Optional[int] = None,
    oneshot_iterate: Callable[..., Series],
    b1=None,
) -> Series:
    """Checkpoint wrapper for fractional iterates that are not half-iterates."""
    a = to_series(a)
    N = len(a) - 1
    t = sp.Rational(t)
    if chunk_dir is not None:
        chunk_size = DEFAULT_CHUNK_SIZE if chunk_size is None else int(chunk_size)
    elif chunk_size is not None:
        raise FuncSqrtError("chunk_dir_required", "chunk_size requires chunk_dir")

    if checkpoint and os.path.exists(checkpoint):
        loaded = load_checkpoint(checkpoint)
        validate_checkpoint(
            loaded, f=a, kind="iterate", order=None, iterate=str(t), b1=b1
        )
        if int(loaded["n"]) >= N:
            prefix = list(loaded["g"][: N + 1])
            if chunk_dir is not None:
                write_completed_chunks(chunk_dir, prefix, N, chunk_size, final=True)
            return prefix

    g = oneshot_iterate(a)
    if checkpoint:
        save_checkpoint(
            checkpoint,
            f=a,
            g=g,
            n=N,
            kind="iterate",
            order=None,
            iterate=str(t),
            multiplier=multiplier,
            b1=b1,
            engine=engine,
        )
    if chunk_dir is not None:
        write_completed_chunks(chunk_dir, g, N, chunk_size, final=True)
    return g
