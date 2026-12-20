"""Engine selection for functional square roots.

``sympy`` is the original general engine (algebraic coefficients, m-th roots,
fractional iterates).  ``flint`` and ``flint_crt`` are optional high-performance
backends for rational series with f'(0) = 1 and g'(0) = 1.  ``auto`` picks a
FLINT backend when it is installed and applicable, otherwise falls back to
sympy.
"""

from __future__ import annotations

from typing import Optional, Sequence

import sympy as sp

from .errors import FuncSqrtError
from .flint_support import flint_available, flint_crt_available

__all__ = [
    "ENGINES",
    "flint_available",
    "flint_crt_available",
    "applicable_flint_sqrt",
    "resolve_engine",
    "compute_flint_sqrt",
]

ENGINES = ("auto", "sympy", "flint", "flint_crt")

# Below this degree the original sympy path is already cheap; keep auto on
# sympy so small default CLI / web computations stay on the historical engine.
_AUTO_FLINT_MIN_DEGREE = 32
# Above this degree, prefer the low-RAM CRT solver when libflint is usable.
# At moderate orders fmpq_series is faster; CRT wins on RAM (and eventually
# time) once coefficients become thousands of bits.
_AUTO_CRT_MIN_DEGREE = 2000


def _all_rational(a: Sequence) -> bool:
    try:
        return all(sp.sympify(c).is_Rational for c in a)
    except Exception:
        return False


def applicable_flint_sqrt(a: Sequence, m: int, b1, multiplier=None) -> bool:
    """True when the FLINT square-root backends can be used."""
    if m != 2:
        return False
    if len(a) < 2:
        return False
    if not _all_rational(a):
        return False
    a0 = sp.sympify(a[0])
    a1 = sp.sympify(a[1])
    if a0 != 0 or a1 != 1:
        return False
    b1 = sp.sympify(b1)
    if b1 != 1:
        return False
    if multiplier is not None and sp.sympify(multiplier) != 1:
        return False
    return True


def resolve_engine(
    engine: Optional[str],
    a: Sequence,
    m: int,
    b1,
    *,
    multiplier=None,
    explicit: bool = False,
) -> str:
    """Return the engine that will actually run: sympy, flint, or flint_crt."""
    name = "auto" if engine is None else str(engine).strip().lower()
    if name not in ENGINES:
        raise FuncSqrtError(
            "unknown_engine",
            f"unknown engine {engine!r}; choose one of {', '.join(ENGINES)}",
            engine=engine,
        )
    N = len(a) - 1
    applicable = applicable_flint_sqrt(a, m, b1, multiplier=multiplier)

    if name == "sympy":
        return "sympy"

    if name == "flint":
        if not flint_available():
            if explicit:
                raise FuncSqrtError(
                    "flint_unavailable",
                    "engine='flint' requires python-flint (pip install python-flint)",
                )
            return "sympy"
        if not applicable:
            raise FuncSqrtError(
                "flint_not_applicable",
                "engine='flint' applies only to rational series with f'(0) = 1, "
                "order 2 and g'(0) = 1",
            )
        return "flint"

    if name == "flint_crt":
        if not flint_crt_available():
            if explicit:
                raise FuncSqrtError(
                    "flint_crt_unavailable",
                    "engine='flint_crt' requires python-flint with a usable libflint "
                    "(pip install python-flint)",
                )
            return "sympy"
        if not applicable:
            raise FuncSqrtError(
                "flint_crt_not_applicable",
                "engine='flint_crt' applies only to rational series with f'(0) = 1, "
                "order 2 and g'(0) = 1",
            )
        return "flint_crt"

    # auto
    if not applicable:
        return "sympy"
    if N >= _AUTO_CRT_MIN_DEGREE and flint_crt_available():
        return "flint_crt"
    if N >= _AUTO_FLINT_MIN_DEGREE and flint_available():
        return "flint"
    return "sympy"


def compute_flint_sqrt(
    a: Sequence,
    engine: str,
    *,
    spill_dir: Optional[str] = None,
    initial: Optional[Sequence] = None,
    block_size: Optional[int] = None,
    on_block=None,
):
    if engine == "flint":
        from .flint_series import functional_sqrt_flint

        return functional_sqrt_flint(
            a, initial=initial, block_size=block_size, on_block=on_block
        )
    if engine == "flint_crt":
        from .flint_crt import functional_sqrt_crt

        return functional_sqrt_crt(
            a,
            spill_dir=spill_dir,
            initial=initial,
            block_size=block_size,
            on_block=on_block,
        )
    raise FuncSqrtError("unknown_engine", f"not a FLINT engine: {engine!r}", engine=engine)
