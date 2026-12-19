"""Optional python-flint / libflint support for the high-performance backends.

The rest of the library never imports flint at module load time, so a plain
sympy install keeps working.  Callers that need FLINT go through
:func:`flint_available` / :func:`require_flint`.
"""

from __future__ import annotations

import ctypes
import glob
import math
import os
import sys
from typing import Optional, Tuple

__all__ = [
    "flint_available",
    "flint_crt_available",
    "require_flint",
    "require_libflint",
    "configure_flint",
    "next_prime",
    "rational_mod",
    "rational_reconstruct",
]


_FLINT = None
_FLINT_ERROR: Optional[str] = None
_LIBFLINT = None
_LIBFLINT_ERROR: Optional[str] = None


def _import_flint():
    global _FLINT, _FLINT_ERROR
    if _FLINT is not None:
        return _FLINT
    if _FLINT_ERROR is not None:
        raise ImportError(_FLINT_ERROR)
    try:
        import flint  # type: ignore
        from flint import ctx as flint_ctx  # type: ignore
    except Exception as exc:  # ImportError or a broken binary wheel
        _FLINT_ERROR = "python-flint is not available: %s" % exc
        raise ImportError(_FLINT_ERROR) from exc
    _FLINT = (flint, flint_ctx)
    return _FLINT


def flint_available() -> bool:
    """True when python-flint can be imported."""
    try:
        _import_flint()
        return True
    except ImportError:
        return False


def configure_flint(cap: int = 10**7) -> None:
    """Pin FLINT to one thread and raise the series cap (default is 10)."""
    _, flint_ctx = _import_flint()
    flint_ctx.threads = 1
    flint_ctx.cap = max(int(cap), int(getattr(flint_ctx, "cap", 10) or 10), 10**7)


def require_flint():
    """Import python-flint or raise ImportError with a clear message."""
    flint, flint_ctx = _import_flint()
    configure_flint()
    return flint, flint_ctx


def _libflint_candidates(flint_mod) -> list[str]:
    flint_dir = os.path.dirname(os.path.abspath(flint_mod.__file__))
    parent = os.path.dirname(flint_dir)
    patterns = [
        os.path.join(parent, "python_flint.libs", "libflint*.so*"),
        os.path.join(parent, "python_flint.libs", "libflint*.dylib"),
        os.path.join(parent, "flint", ".dylibs", "libflint*.dylib"),
        os.path.join(sys.prefix, "lib", "libflint*.so*"),
        os.path.join(sys.prefix, "lib", "libflint*.dylib"),
        os.path.join(flint_dir, "**", "libflint*.so*"),
        os.path.join(flint_dir, "**", "libflint*.dylib"),
    ]
    found: list[str] = []
    for pat in patterns:
        found.extend(glob.glob(pat, recursive=True))
    # Prefer the fully versioned shared object shipped next to the wheel.
    found.sort(key=lambda p: (0 if "python_flint.libs" in p else 1, -len(p), p))
    # Unique, preserve order
    out = []
    seen = set()
    for path in found:
        if path not in seen and os.path.isfile(path):
            seen.add(path)
            out.append(path)
    return out


def _load_libflint():
    global _LIBFLINT, _LIBFLINT_ERROR
    if _LIBFLINT is not None:
        return _LIBFLINT
    if _LIBFLINT_ERROR is not None:
        raise RuntimeError(_LIBFLINT_ERROR)
    if ctypes.sizeof(ctypes.c_ulong) < 8:
        _LIBFLINT_ERROR = "flint_crt needs 64-bit unsigned long (nmod_poly limbs)"
        raise RuntimeError(_LIBFLINT_ERROR)
    flint, _ = require_flint()
    cands = _libflint_candidates(flint)
    if not cands:
        _LIBFLINT_ERROR = "libflint shared library not found near %s" % flint.__file__
        raise RuntimeError(_LIBFLINT_ERROR)
    last_err = None
    for path in cands:
        try:
            lib = ctypes.CDLL(path)
            _bind_nmod_poly(lib)
            _LIBFLINT = (lib, _nmod_poly_t, path)
            _nmod_self_check(lib, _nmod_poly_t)
            return _LIBFLINT
        except Exception as exc:
            last_err = exc
            continue
    _LIBFLINT_ERROR = "could not bind nmod_poly from libflint (%s)" % last_err
    raise RuntimeError(_LIBFLINT_ERROR)


class _nmod_t(ctypes.Structure):
    _fields_ = [("n", ctypes.c_ulong), ("ninv", ctypes.c_ulong), ("norm", ctypes.c_ulong)]


class _nmod_poly_struct(ctypes.Structure):
    _fields_ = [
        ("coeffs", ctypes.POINTER(ctypes.c_ulong)),
        ("alloc", ctypes.c_long),
        ("length", ctypes.c_long),
        ("mod", _nmod_t),
    ]


_nmod_poly_t = _nmod_poly_struct * 1


def _bind_nmod_poly(lib) -> None:
    nmod_poly_t = _nmod_poly_t
    for name, args in [
        ("nmod_poly_init", [nmod_poly_t, ctypes.c_ulong]),
        ("nmod_poly_clear", [nmod_poly_t]),
        ("nmod_poly_set", [nmod_poly_t, nmod_poly_t]),
        ("nmod_poly_truncate", [nmod_poly_t, ctypes.c_long]),
        ("nmod_poly_set_coeff_ui", [nmod_poly_t, ctypes.c_long, ctypes.c_ulong]),
        ("nmod_poly_compose_series", [nmod_poly_t, nmod_poly_t, nmod_poly_t, ctypes.c_long]),
        ("nmod_poly_mullow", [nmod_poly_t, nmod_poly_t, nmod_poly_t, ctypes.c_long]),
        ("nmod_poly_derivative", [nmod_poly_t, nmod_poly_t]),
        ("nmod_poly_pow_trunc", [nmod_poly_t, nmod_poly_t, ctypes.c_ulong, ctypes.c_long]),
        ("nmod_poly_sub", [nmod_poly_t, nmod_poly_t, nmod_poly_t]),
        ("nmod_poly_add", [nmod_poly_t, nmod_poly_t, nmod_poly_t]),
        ("nmod_poly_shift_right", [nmod_poly_t, nmod_poly_t, ctypes.c_long]),
        ("nmod_poly_shift_left", [nmod_poly_t, nmod_poly_t, ctypes.c_long]),
    ]:
        fn = getattr(lib, name)
        fn.argtypes = args
    lib.nmod_poly_get_coeff_ui.argtypes = [nmod_poly_t, ctypes.c_long]
    lib.nmod_poly_get_coeff_ui.restype = ctypes.c_ulong


def _nmod_self_check(lib, nmod_poly_t) -> None:
    """Sanity-check the ctypes ABI against a tiny composition."""
    p = 1000003
    g = nmod_poly_t()
    gg = nmod_poly_t()
    lib.nmod_poly_init(g, p)
    lib.nmod_poly_init(gg, p)
    try:
        lib.nmod_poly_set_coeff_ui(g, 1, 1)
        lib.nmod_poly_set_coeff_ui(g, 2, 3)
        if lib.nmod_poly_get_coeff_ui(g, 1) != 1 or lib.nmod_poly_get_coeff_ui(g, 2) != 3:
            raise RuntimeError("nmod_poly coefficient round-trip failed")
        lib.nmod_poly_compose_series(gg, g, g, 5)
        got = [int(lib.nmod_poly_get_coeff_ui(gg, i)) for i in range(5)]
        # (x + 3x^2) composed with itself = x + 6x^2 + 18x^3 + 27x^4
        if got != [0, 1, 6, 18, 27]:
            raise RuntimeError("nmod_poly_compose_series ABI check failed: %s" % got)
    finally:
        lib.nmod_poly_clear(g)
        lib.nmod_poly_clear(gg)


def flint_crt_available() -> bool:
    """True when libflint nmod_poly can be used through ctypes."""
    try:
        _load_libflint()
        return True
    except Exception:
        return False


def require_libflint() -> Tuple:
    """Return ``(lib, nmod_poly_t)`` for the bundled libflint."""
    lib, nmod_poly_t, _path = _load_libflint()
    return lib, nmod_poly_t


def next_prime(n: int) -> int:
    """Smallest prime strictly greater than n."""
    import sympy as sp

    return int(sp.nextprime(int(n)))


def rational_mod(num: int, den: int, p: int) -> int:
    """Return ``(num/den) mod p``.  ``p`` must not divide ``den``."""
    den_m = den % p
    if den_m == 0:
        raise ZeroDivisionError("prime %d divides a coefficient denominator" % p)
    return (num % p) * pow(den_m, p - 2, p) % p


def rational_reconstruct(residue: int, modulus: int) -> Optional[Tuple[int, int]]:
    """Recover n/d from ``residue ≡ n * d^{-1} (mod modulus)``.

    Uses the standard bound ``|n|, d <= floor(sqrt(modulus/2))``.  Returns
    ``None`` when no such fraction exists.
    """
    if modulus <= 1:
        return None
    u = residue % modulus
    if u == 0:
        return 0, 1
    bound = math.isqrt(modulus // 2)
    r0, r1 = modulus, u
    t0, t1 = 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    num, den = r1, t1
    if den < 0:
        num, den = -num, -den
    if den == 0 or den > bound or abs(num) > bound:
        return None
    if (num - u * den) % modulus != 0:
        return None
    g = math.gcd(abs(num), den)
    if g > 1:
        num //= g
        den //= g
    return int(num), int(den)
