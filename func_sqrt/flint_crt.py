"""Low-RAM multi-modular FLINT CRT solver for functional square roots.

Computes g with g∘g = f for a rational series f with f(0) = 0, f'(0) = 1
and the branch g'(0) = 1.

Each Newton block is solved modulo many 63-bit primes with libflint
``nmod_poly`` (series composition and a divide-and-conquer triangular
solve).  Intermediate residues are spilled to disk in prime batches so
peak RAM stays small.  Coefficients are recovered by product-tree CRT
plus rational reconstruction, with a 256-bit safety margin; extra primes
are added automatically if reconstruction is tight.  An independent set
of primes checks g(g(x)) ≡ f(x).
"""

from __future__ import annotations

import array
import math
import os
import struct
import tempfile
from typing import Callable, List, Optional, Sequence, Tuple

import sympy as sp

from .flint_support import next_prime, rational_reconstruct, require_libflint

__all__ = [
    "functional_sqrt_crt",
    "extend_flint_crt",
    "flint_crt_verify",
]

LogFn = Optional[Callable[[str], None]]

# CRT primes live in ((1<<63) - (1<<30), 1<<63); verification primes sit
# strictly below that window so the two sets never overlap.
_CRT_PRIME_START = (1 << 63) - (1 << 30)
_VERIFY_PRIME_START = (1 << 63) - (1 << 31)


def _as_nd(c) -> Tuple[int, int]:
    r = sp.Rational(c)
    return int(r.p), int(r.q)


def _crt_build_prod_tree(primes):
    tree = [[int(p) for p in primes]]
    while len(tree[-1]) > 1:
        cur = tree[-1]
        nxt = [cur[i] * cur[i + 1] if i + 1 < len(cur) else cur[i] for i in range(0, len(cur), 2)]
        tree.append(nxt)
    return tree


def _crt_rem_tree(x, tree):
    rems = [x % tree[-1][0]]
    for lvl in range(len(tree) - 2, -1, -1):
        nodes = tree[lvl]
        nrems = []
        for i, r in enumerate(rems):
            j = 2 * i
            nrems.append(r % nodes[j])
            if j + 1 < len(nodes):
                nrems.append(r % nodes[j + 1])
        rems = nrems
    return [int(r) for r in rems]


def _crt_precompute(primes):
    tree = _crt_build_prod_tree(primes)
    P = tree[-1][0]
    mods = [1]
    for lvl in range(len(tree) - 2, -1, -1):
        nodes = tree[lvl]
        nmods = []
        for i, m in enumerate(mods):
            j = 2 * i
            if j + 1 < len(nodes):
                L, R = nodes[j], nodes[j + 1]
                nmods.append((m * R) % L)
                nmods.append((m * L) % R)
            else:
                nmods.append(m)
        mods = nmods
    weights = [pow(mods[j], -1, primes[j]) for j in range(len(primes))]
    return tree, P, weights


def _crt_reconstruct_residue(residues, primes, tree, P, weights):
    vals = [((r % p) * w) % p for r, w, p in zip(residues, weights, primes)]
    for lvl in range(len(tree) - 1):
        nodes = tree[lvl]
        nvals = []
        for i in range(0, len(vals), 2):
            if i + 1 < len(vals):
                nvals.append(vals[i] * nodes[i + 1] + vals[i + 1] * nodes[i])
            else:
                nvals.append(vals[i])
        vals = nvals
    return vals[0] % P


def _dc_solve_nmod(lib, nmod_poly_t, A, P_poly, R, q, m, p, half_p, base=32):
    if m <= base:
        Ac = [lib.nmod_poly_get_coeff_ui(A, i) for i in range(m)]
        Pc = [lib.nmod_poly_get_coeff_ui(P_poly, i) for i in range(m)]
        qc = [lib.nmod_poly_get_coeff_ui(q, i) for i in range(m)]
        known = [lib.nmod_poly_get_coeff_ui(R, i) for i in range(m)]
        u = [0] * m
        pw = Pc
        for i in range(m):
            ui = (known[i] * half_p) % p
            u[i] = ui
            if i + 1 < m:
                if ui:
                    for j in range(i + 1, m):
                        t = j - i
                        c = (Ac[t] + pw[t]) % p
                        if c:
                            known[j] = (known[j] - ui * c) % p
                npw = [0] * m
                for a_i in range(m):
                    va = pw[a_i]
                    if va:
                        for b_i in range(m - a_i):
                            npw[a_i + b_i] = (npw[a_i + b_i] + va * qc[b_i]) % p
                pw = npw
        up = nmod_poly_t()
        lib.nmod_poly_init(up, p)
        for i, v in enumerate(u):
            if v:
                lib.nmod_poly_set_coeff_ui(up, i, v)
        return up
    m1 = m // 2
    m2 = m - m1
    u1 = _dc_solve_nmod(lib, nmod_poly_t, A, P_poly, R, q, m1, p, half_p, base)
    t1 = nmod_poly_t()
    t2 = nmod_poly_t()
    g0m = nmod_poly_t()
    rem = nmod_poly_t()
    for poly in (t1, t2, g0m, rem):
        lib.nmod_poly_init(poly, p)
    lib.nmod_poly_mullow(t1, A, u1, m)
    lib.nmod_poly_shift_left(g0m, q, 1)
    lib.nmod_poly_truncate(g0m, m)
    lib.nmod_poly_compose_series(t2, u1, g0m, m)
    lib.nmod_poly_mullow(t2, P_poly, t2, m)
    lib.nmod_poly_sub(rem, R, t1)
    lib.nmod_poly_sub(rem, rem, t2)
    lib.nmod_poly_truncate(rem, m)
    R2 = nmod_poly_t()
    P2 = nmod_poly_t()
    qm1 = nmod_poly_t()
    for poly in (R2, P2, qm1):
        lib.nmod_poly_init(poly, p)
    lib.nmod_poly_shift_right(R2, rem, m1)
    lib.nmod_poly_pow_trunc(qm1, q, m1, m2)
    lib.nmod_poly_mullow(P2, P_poly, qm1, m2)
    u2 = _dc_solve_nmod(lib, nmod_poly_t, A, P2, R2, q, m2, p, half_p, base)
    lib.nmod_poly_shift_left(t1, u2, m1)
    lib.nmod_poly_add(u1, u1, t1)
    for poly in (t1, t2, g0m, rem, R2, P2, qm1, u2):
        lib.nmod_poly_clear(poly)
    return u1


def _set_poly_from_mod(lib, poly, coeffs, p):
    for k, v in enumerate(coeffs):
        if v:
            lib.nmod_poly_set_coeff_ui(poly, k, int(v) % p)


def _extend_one_prime(lib, nmod_poly_t, f_mod, g_mod, M, B, p):
    """Extend g0 (deg M) by B ordinary coefficients modulo prime p."""
    N = M + B
    inv2 = (p + 1) // 2
    g = nmod_poly_t()
    f = nmod_poly_t()
    gg = nmod_poly_t()
    r = nmod_poly_t()
    R = nmod_poly_t()
    dg = nmod_poly_t()
    A = nmod_poly_t()
    q = nmod_poly_t()
    Pp = nmod_poly_t()
    for poly in (g, f, gg, r, R, dg, A, q, Pp):
        lib.nmod_poly_init(poly, p)
    try:
        _set_poly_from_mod(lib, f, f_mod[: N + 1], p)
        _set_poly_from_mod(lib, g, g_mod[: M + 1], p)
        lib.nmod_poly_compose_series(gg, g, g, N + 1)
        lib.nmod_poly_sub(r, f, gg)
        if any(lib.nmod_poly_get_coeff_ui(r, k) for k in range(M + 1)):
            raise RuntimeError("residual nonzero at or below degree M modulo %d" % p)
        lib.nmod_poly_shift_right(R, r, M + 1)
        lib.nmod_poly_derivative(dg, g)
        lib.nmod_poly_compose_series(A, dg, g, B)
        lib.nmod_poly_shift_right(q, g, 1)
        lib.nmod_poly_truncate(q, B)
        lib.nmod_poly_pow_trunc(Pp, q, M + 1, B)
        u = _dc_solve_nmod(lib, nmod_poly_t, A, Pp, R, q, B, p, inv2)
        out = [int(lib.nmod_poly_get_coeff_ui(u, j)) for j in range(B)]
        lib.nmod_poly_clear(u)
        return out
    finally:
        for poly in (g, f, gg, r, R, dg, A, q, Pp):
            lib.nmod_poly_clear(poly)


def _next_primes(start, count):
    out = []
    cur = start
    for _ in range(count):
        cur = next_prime(cur)
        out.append(cur)
    return out


def _usable_prime(p, denoms) -> bool:
    return all(d % p != 0 for d in denoms)


def _collect_denoms(pairs: Sequence[Tuple[int, int]]) -> List[int]:
    dens = []
    seen = set()
    for _n, d in pairs:
        if d not in seen and d != 1:
            seen.add(d)
            dens.append(d)
    return dens


def _reduce_pairs(pairs: Sequence[Tuple[int, int]], primes, tree) -> List[array.array]:
    """Return per-prime arrays of residues for the rational coefficients."""
    nb = len(primes)
    m = len(pairs)
    out = [array.array("Q", [0]) * m for _ in range(nb)]
    inv_cache = [{} for _ in range(nb)]
    for k, (num, den) in enumerate(pairs):
        if num == 0:
            continue
        if den == 1:
            if num < 0:
                for j, p in enumerate(primes):
                    out[j][k] = num % p
            else:
                rs_num = _crt_rem_tree(num, tree)
                for j in range(nb):
                    out[j][k] = rs_num[j]
            continue
        # Remainder trees need a non-negative representative.
        rs_num = _crt_rem_tree(num % tree[-1][0] if num < 0 else num, tree)
        rs_den = _crt_rem_tree(den, tree)
        for j, p in enumerate(primes):
            d = rs_den[j]
            if d == 0:
                raise ZeroDivisionError("prime %d divides a coefficient denominator" % p)
            inv = inv_cache[j].get(d)
            if inv is None:
                inv = pow(d, p - 2, p)
                inv_cache[j][d] = inv
            out[j][k] = (rs_num[j] * inv) % p
    return out


def _estimate_bits(f_pairs, b_pairs, N) -> int:
    in_bits = 1
    for num, den in list(f_pairs) + list(b_pairs):
        in_bits = max(in_bits, abs(num).bit_length() + den.bit_length())
    # Functional-sqrt coefficients of exp(x)-1 grow like ~ N log N bits in the
    # numerator and denominator together; keep a generous envelope and rely on
    # reconstruction failure / verification to add primes if needed.
    grow = int(2.6 * N * math.log2(N + 2) + 4 * in_bits + 512)
    return 2 * grow  # rational reconstruction needs ~ 2*(|n|bits + dbits)


def _reconstruct_block(spill_path, B, primes, guard_bits):
    n_primes = len(primes)
    tree, P, weights = _crt_precompute(primes)
    bound_ok = True
    new_coeffs = []
    col_chunk = 64
    with open(spill_path, "rb") as sf:
        row_bytes = B * 8
        for c0 in range(0, B, col_chunk):
            c1 = min(B, c0 + col_chunk)
            width = c1 - c0
            cols = [[0] * n_primes for _ in range(width)]
            fmt = "<%dQ" % width
            byte_off = c0 * 8
            nbytes = width * 8
            for j in range(n_primes):
                sf.seek(j * row_bytes + byte_off)
                vals = struct.unpack(fmt, sf.read(nbytes))
                for w_i in range(width):
                    cols[w_i][j] = vals[w_i]
            for w_i in range(width):
                X = _crt_reconstruct_residue(cols[w_i], primes, tree, P, weights)
                rr = rational_reconstruct(X, P)
                if rr is None:
                    bound_ok = False
                    break
                num, den = rr
                # Guard: reconstructed height should sit well below P.
                if (abs(num).bit_length() + den.bit_length() + guard_bits) >= P.bit_length():
                    bound_ok = False
                    break
                new_coeffs.append(sp.Rational(num, den))
            if not bound_ok:
                break
    return bound_ok, new_coeffs, P


def extend_flint_crt(
    f_coeffs: Sequence,
    b_coeffs: Sequence,
    M: int,
    B: int,
    *,
    spill_dir: Optional[str] = None,
    batch_size: int = 128,
    guard_bits: int = 256,
    log_fn: LogFn = None,
) -> List[sp.Rational]:
    """One Newton block: known g[0..M] -> B new ordinary coefficients."""
    if not (1 <= B <= M):
        raise ValueError("need 1 <= B <= M (M=%d, B=%d)" % (M, B))
    lib, nmod_poly_t = require_libflint()
    N = M + B
    f_pairs = [_as_nd(c) for c in list(f_coeffs[: N + 1]) + [0] * max(0, N + 1 - len(f_coeffs))]
    b_pairs = [_as_nd(c) for c in b_coeffs[: M + 1]]
    denoms = _collect_denoms(f_pairs + b_pairs)

    est_bits = _estimate_bits(f_pairs, b_pairs, N)
    K = max(8, math.ceil((est_bits + guard_bits + 2) / 62.99))

    own_tmp = None
    if spill_dir is None:
        own_tmp = tempfile.TemporaryDirectory(prefix="func_sqrt_spill_")
        spill_dir = own_tmp.name
    os.makedirs(spill_dir, exist_ok=True)
    spill_path = os.path.join(spill_dir, "residues_%d_%d_%d.bin" % (os.getpid(), M, N))
    primes: List[int] = []
    prime_cursor = _CRT_PRIME_START

    def run_batches(n_new_primes, spill_file):
        nonlocal prime_cursor
        new_ps = []
        while len(new_ps) < n_new_primes:
            cand = _next_primes(prime_cursor, n_new_primes - len(new_ps) + 4)
            prime_cursor = cand[-1]
            for p in cand:
                if _usable_prime(p, denoms):
                    new_ps.append(p)
                    if len(new_ps) >= n_new_primes:
                        break
        for off in range(0, len(new_ps), batch_size):
            bp = new_ps[off : off + batch_size]
            nb = len(bp)
            btree = _crt_build_prod_tree(bp)
            f_rems = _reduce_pairs(f_pairs, bp, btree)
            g_rems = _reduce_pairs(b_pairs, bp, btree)
            del btree
            for j, p in enumerate(bp):
                res_j = _extend_one_prime(lib, nmod_poly_t, f_rems[j], g_rems[j], M, B, p)
                spill_file.write(array.array("Q", res_j).tobytes())
                f_rems[j] = None
                g_rems[j] = None
            del f_rems, g_rems
            primes.extend(bp)

    try:
        if log_fn:
            log_fn(
                "flint_crt block %d->%d: initial K=%d primes (batch=%d, spill=%s)"
                % (M, N, K, batch_size, spill_path)
            )
        with open(spill_path, "wb") as sf:
            run_batches(K, sf)
            sf.flush()

        while True:
            ok, new_coeffs, _P = _reconstruct_block(spill_path, B, primes, guard_bits)
            if ok and len(new_coeffs) == B:
                trial = list(b_coeffs[: M + 1]) + new_coeffs
                if flint_crt_verify(f_coeffs, trial, N, n_verify_primes=2):
                    return new_coeffs
            extra_p = max(8, len(primes) // 5)
            if log_fn:
                log_fn(
                    "flint_crt block %d->%d: reconstruction/guard requested more primes; adding %d"
                    % (M, N, extra_p)
                )
            with open(spill_path, "ab") as sf:
                run_batches(extra_p, sf)
                sf.flush()
            if len(primes) > K + 4096:
                raise RuntimeError("flint_crt failed to reconstruct block %d->%d" % (M, N))
    finally:
        try:
            if os.path.exists(spill_path):
                os.remove(spill_path)
        except OSError:
            pass
        if own_tmp is not None:
            own_tmp.cleanup()


def flint_crt_verify(f_coeffs: Sequence, g_coeffs: Sequence, N: int, n_verify_primes: int = 4) -> bool:
    """Independent check: g(g(x)) ≡ f(x) (mod q_r, x^{N+1}) for fresh primes."""
    lib, nmod_poly_t = require_libflint()
    f_pairs = [_as_nd(c) for c in list(f_coeffs[: N + 1]) + [0] * max(0, N + 1 - len(f_coeffs))]
    g_pairs = [_as_nd(c) for c in list(g_coeffs[: N + 1]) + [0] * max(0, N + 1 - len(g_coeffs))]
    denoms = _collect_denoms(f_pairs + g_pairs)
    q_primes = []
    cursor = _VERIFY_PRIME_START
    while len(q_primes) < n_verify_primes:
        cursor = next_prime(cursor)
        if cursor >= _CRT_PRIME_START:
            raise RuntimeError("verification prime window exhausted")
        if _usable_prime(cursor, denoms):
            q_primes.append(cursor)
    qtree = _crt_build_prod_tree(q_primes)
    f_rems = _reduce_pairs(f_pairs, q_primes, qtree)
    g_rems = _reduce_pairs(g_pairs, q_primes, qtree)
    del qtree
    for j, q in enumerate(q_primes):
        f = nmod_poly_t()
        g = nmod_poly_t()
        gg = nmod_poly_t()
        r = nmod_poly_t()
        for poly in (f, g, gg, r):
            lib.nmod_poly_init(poly, q)
        try:
            _set_poly_from_mod(lib, f, f_rems[j], q)
            _set_poly_from_mod(lib, g, g_rems[j], q)
            lib.nmod_poly_compose_series(gg, g, g, N + 1)
            lib.nmod_poly_sub(r, f, gg)
            ok = all(lib.nmod_poly_get_coeff_ui(r, k) == 0 for k in range(N + 1))
        finally:
            for poly in (f, g, gg, r):
                lib.nmod_poly_clear(poly)
        if not ok:
            return False
    return True


def _block_width(M: int, remaining: int, block_size: Optional[int]) -> int:
    cap = M if block_size is None else min(M, int(block_size))
    return min(cap, remaining)


def functional_sqrt_crt(
    a: Sequence,
    *,
    spill_dir: Optional[str] = None,
    batch_size: int = 128,
    guard_bits: int = 256,
    log_fn: LogFn = None,
    initial: Optional[Sequence] = None,
    block_size: Optional[int] = None,
    on_block: Optional[Callable[[List[sp.Expr], int], None]] = None,
) -> List[sp.Expr]:
    """Functional square root via multi-modular CRT + disk spilling.

    ``initial`` may supply already-known coefficients so the solver continues
    from that degree.  ``block_size`` caps each Newton block.  ``on_block(g, M)``
    is called after every completed block.
    """
    require_libflint()
    a = [sp.Rational(c) for c in a]
    N = len(a) - 1
    if N < 0:
        return []
    if a[0] != 0:
        raise ValueError("f(0) is not 0")
    if a[1] != 1:
        raise ValueError("flint_crt engine requires f'(0) = 1")
    if block_size is not None and int(block_size) < 1:
        raise ValueError("block_size must be at least 1")
    if N == 0:
        return [sp.Integer(0)]
    if initial is None:
        b: List[sp.Expr] = [sp.Integer(0), sp.Integer(1)]
        M = 1
    else:
        b = [sp.Rational(c) for c in initial]
        if len(b) < 2:
            raise ValueError("initial coefficients must include degree 1")
        if b[0] != 0 or b[1] != 1:
            raise ValueError("flint_crt engine requires g(0) = 0 and g'(0) = 1")
        M = min(len(b) - 1, N)
        b = b[: M + 1]
        if M >= N:
            return b[: N + 1]
    own_tmp = None
    if spill_dir is None:
        own_tmp = tempfile.TemporaryDirectory(prefix="func_sqrt_spill_")
        spill_dir = own_tmp.name
    try:
        while M < N:
            B = _block_width(M, N - M, block_size)
            new = extend_flint_crt(
                a,
                b,
                M,
                B,
                spill_dir=spill_dir,
                batch_size=batch_size,
                guard_bits=guard_bits,
                log_fn=log_fn,
            )
            b.extend(new)
            M += B
            if on_block is not None:
                on_block(list(b), M)
        if len(b) < N + 1:
            b.extend([sp.Integer(0)] * (N + 1 - len(b)))
        return b[: N + 1]
    finally:
        if own_tmp is not None:
            own_tmp.cleanup()
