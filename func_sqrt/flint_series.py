"""Exact functional square root via python-flint ``fmpq_series``.

Used for rational series with ``f'(0) = 1`` and ``g'(0) = 1``.  Newton
doubling plus a divide-and-conquer triangular solve; every coefficient is an
exact rational.  Peak RAM grows with the coefficient size, so very high
orders should use :mod:`func_sqrt.flint_crt` instead.
"""

from __future__ import annotations

from typing import Callable, List, Optional, Sequence, Tuple

import sympy as sp

from .flint_support import configure_flint, require_flint

__all__ = ["functional_sqrt_flint", "extend_flint"]

OnBlock = Optional[Callable[[List[sp.Expr], int], None]]


def _as_fmpq_pair(c) -> Tuple[int, int]:
    r = sp.Rational(c)
    return int(r.p), int(r.q)


def _to_fmpq_list(coeffs: Sequence) -> list:
    from flint import fmpq  # type: ignore

    out = []
    for c in coeffs:
        p, q = _as_fmpq_pair(c)
        out.append(fmpq(p, q))
    return out


def _from_fmpq_list(coeffs: Sequence) -> List[sp.Rational]:
    return [sp.Rational(int(c.p), int(c.q)) for c in coeffs]


def _fs(c, prec):
    from flint import fmpq_series  # type: ignore

    return fmpq_series(list(c), prec=prec)


def _cl(s, n):
    from flint import fmpq  # type: ignore

    c = list(s.coeffs())
    if len(c) < n:
        c += [fmpq(0)] * (n - len(c))
    return c[:n]


def _dc_solve(A, P, R, q, m, base=32):
    """Solve A*u + P*u(g0) = R mod x^m for u (deg < m); q = g0(x)/x."""
    from flint import fmpq  # type: ignore

    if m <= 0:
        return []
    if m <= base:
        u = [fmpq(0)] * m
        pw = list(P[:m]) + [fmpq(0)] * max(0, m - len(P))
        half = fmpq(1, 2)
        known = list(R[:m]) + [fmpq(0)] * max(0, m - len(R))
        for i in range(m):
            ui = known[i] * half
            u[i] = ui
            if i + 1 < m:
                for j in range(i + 1, m):
                    t = j - i
                    c = (A[t] if t < len(A) else 0) + (pw[t] if t < len(pw) else 0)
                    if c != 0:
                        known[j] = known[j] - ui * c
                pw = _cl(_fs(pw, m) * _fs(q, m), m)
        return u
    m1 = m // 2
    m2 = m - m1
    u1 = _dc_solve(A, P, R, q, m1, base)
    u1s = _fs(u1, m)
    g0m = _fs([fmpq(0)] + list(q[: m - 1]), m)
    rem = _fs(R, m) - _fs(A, m) * u1s - _fs(P, m) * u1s(g0m)
    rc = _cl(rem, m)
    if any(rc[k] != 0 for k in range(m1)):
        raise RuntimeError("divide-and-conquer residual nonzero")
    P2 = _cl(_fs(P, m2) * (_fs(q, m2) ** m1), m2)
    u2 = _dc_solve(A[:m2], P2, rc[m1:m], q[:m2], m2, base)
    return u1 + u2


def extend_flint(f_coeffs, b, M, B):
    """Extend ordinary coefficients ``b[0..M]`` by ``B`` terms so g∘g = f.

    ``f_coeffs`` and ``b`` are lists of ``fmpq``.  Requires ``1 <= B <= M``.
    """
    from flint import fmpq, fmpq_series  # type: ignore

    if not (1 <= B <= M):
        raise ValueError("need 1 <= B <= M (M=%d, B=%d)" % (M, B))
    N = M + B
    configure_flint(cap=N + 1)
    f_pad = list(f_coeffs[: N + 1]) + [fmpq(0)] * max(0, N + 1 - len(f_coeffs))
    g0 = fmpq_series(list(b[: M + 1]), prec=N + 1)
    fser = fmpq_series(f_pad, prec=N + 1)
    rc = _cl(fser - g0(g0), N + 1)
    if any(rc[k] != 0 for k in range(0, M + 1)):
        raise RuntimeError("residual nonzero at or below degree M")
    A = _cl(g0.derivative()(g0), B)
    q = list(b[1 : M + 1])
    if len(q) < B:
        q = q + [fmpq(0)] * (B - len(q))
    P = _cl(fmpq_series(q, prec=B) ** (M + 1), B)
    u = _dc_solve(A, P, rc[M + 1 : N + 1], q[:B], B)
    return list(b[: M + 1]) + u


def _block_width(M: int, remaining: int, block_size: Optional[int]) -> int:
    cap = M if block_size is None else min(M, int(block_size))
    return min(cap, remaining)


def functional_sqrt_flint(
    a: Sequence,
    *,
    initial: Optional[Sequence] = None,
    block_size: Optional[int] = None,
    on_block: OnBlock = None,
) -> List[sp.Expr]:
    """Functional square root of a rational series with f(0)=0, f'(0)=1.

    ``initial`` may supply already-known coefficients ``[b_0, ..., b_M]`` so the
    Newton iteration continues from degree ``M``.  ``block_size`` caps each
    extension (still at most the current degree).  ``on_block(g, M)`` is called
    after every completed block.
    """
    from flint import fmpq  # type: ignore

    require_flint()
    a = [sp.Rational(c) for c in a]
    N = len(a) - 1
    if N < 0:
        return []
    if a[0] != 0:
        raise ValueError("f(0) is not 0")
    if a[1] != 1:
        raise ValueError("flint engine requires f'(0) = 1")
    if block_size is not None and int(block_size) < 1:
        raise ValueError("block_size must be at least 1")
    configure_flint(cap=max(N + 1, 16))
    if N == 0:
        return [sp.Integer(0)]
    f_coeffs = _to_fmpq_list(a)
    if initial is None:
        b = [fmpq(0), fmpq(1)]
        M = 1
    else:
        init = [sp.Rational(c) for c in initial]
        if len(init) < 2:
            raise ValueError("initial coefficients must include degree 1")
        if init[0] != 0 or init[1] != 1:
            raise ValueError("flint engine requires g(0) = 0 and g'(0) = 1")
        M = min(len(init) - 1, N)
        b = _to_fmpq_list(init[: M + 1])
        if M >= N:
            out = _from_fmpq_list(b[: N + 1])
            return [sp.Integer(0)] + out[1:]
    while M < N:
        B = _block_width(M, N - M, block_size)
        b = extend_flint(f_coeffs, b, M, B)
        M += B
        if on_block is not None:
            out = _from_fmpq_list(b[: M + 1])
            on_block([sp.Integer(0)] + out[1:], M)
    out = _from_fmpq_list(b[: N + 1])
    if len(out) < N + 1:
        out.extend([sp.Integer(0)] * (N + 1 - len(out)))
    return [sp.Integer(0)] + out[1:]
