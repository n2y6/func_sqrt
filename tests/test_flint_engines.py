"""Exactness tests for the optional FLINT backends."""

from __future__ import annotations

import pytest
import sympy as sp
from sympy import Rational as R

from func_sqrt import from_expr, functional_root, functional_sqrt, verify
from func_sqrt.engines import applicable_flint_sqrt, resolve_engine
from func_sqrt.errors import FuncSqrtError
from func_sqrt.flint_support import flint_available, flint_crt_available, rational_reconstruct

flint = pytest.importorskip("flint")


EXPM1_HALF = [0, 1, R(1, 4), R(1, 48), 0, R(1, 3840), R(-7, 92160)]


def _exact(expr, n):
    a = from_expr(expr, n)
    return a, functional_sqrt(a, engine="sympy")


@pytest.mark.parametrize("engine", ["flint", "flint_crt"])
@pytest.mark.parametrize("expr", ["exp(x)-1", "sinh(x)", "x + x**2", "log(1+x)"])
def test_flint_matches_sympy_bit_for_bit(engine, expr):
    if engine == "flint_crt" and not flint_crt_available():
        pytest.skip("libflint nmod_poly is not available")
    a, exact = _exact(expr, 16)
    got = functional_sqrt(a, engine=engine)
    assert got == exact
    assert all(c == 0 for c in verify(a, got))


def test_expm1_known_coefficients_flint():
    a = from_expr("exp(x)-1", 6)
    assert functional_sqrt(a, engine="flint") == EXPM1_HALF
    if flint_crt_available():
        assert functional_sqrt(a, engine="flint_crt") == EXPM1_HALF


@pytest.mark.parametrize("engine", ["flint", "flint_crt"])
def test_higher_order_expm1(engine):
    if engine == "flint_crt" and not flint_crt_available():
        pytest.skip("libflint nmod_poly is not available")
    a, exact = _exact("exp(x)-1", 40)
    got = functional_sqrt(a, engine=engine)
    assert got == exact


def test_auto_uses_sympy_for_small_degree():
    a = from_expr("sinh(x)", 11)
    assert resolve_engine("auto", a, 2, 1) == "sympy"
    assert functional_sqrt(a) == functional_sqrt(a, engine="sympy")


def test_auto_selects_flint_when_degree_is_large_enough():
    a = from_expr("exp(x)-1", 32)
    chosen = resolve_engine("auto", a, 2, 1)
    if flint_available():
        assert chosen in ("flint", "flint_crt")
        assert functional_sqrt(a) == functional_sqrt(a, engine="sympy")
    else:
        assert chosen == "sympy"


def test_auto_falls_back_for_non_applicable_functions():
    a = from_expr("2*x + x**2", 8)
    assert not applicable_flint_sqrt(a, 2, sp.sqrt(2))
    assert resolve_engine("auto", a, 2, sp.sqrt(2)) == "sympy"
    b = functional_sqrt(a)  # default auto
    assert b[1] == sp.sqrt(2)
    assert all(sp.simplify(c) == 0 for c in verify(a, b))


def test_explicit_flint_rejects_mth_root():
    a = from_expr("exp(x)-1", 6)
    with pytest.raises(FuncSqrtError, match="order 2"):
        functional_root(a, 3, engine="flint")


def test_explicit_flint_rejects_non_unit_derivative():
    a = from_expr("2*x + x**2", 5)
    with pytest.raises(FuncSqrtError):
        functional_sqrt(a, engine="flint")


def test_unknown_engine():
    a = from_expr("sinh(x)", 4)
    with pytest.raises(FuncSqrtError, match="unknown engine"):
        functional_sqrt(a, engine="nope")


def test_spill_dir_cleanup(tmp_path):
    if not flint_crt_available():
        pytest.skip("libflint nmod_poly is not available")
    spill = tmp_path / "crt_spill"
    spill.mkdir()
    a, exact = _exact("exp(x)-1", 20)
    got = functional_sqrt(a, engine="flint_crt", spill_dir=str(spill))
    assert got == exact
    leftovers = [p.name for p in spill.iterdir()]
    assert leftovers == []


def test_spill_cleanup_on_error(tmp_path, monkeypatch):
    if not flint_crt_available():
        pytest.skip("libflint nmod_poly is not available")
    from func_sqrt import flint_crt as crt

    spill = tmp_path / "crt_spill_err"
    spill.mkdir()

    def boom(*_a, **_k):
        raise RuntimeError("forced failure")

    monkeypatch.setattr(crt, "_extend_one_prime", boom)
    a = from_expr("exp(x)-1", 8)
    with pytest.raises(RuntimeError, match="forced failure"):
        functional_sqrt(a, engine="flint_crt", spill_dir=str(spill))
    leftovers = [p.name for p in spill.iterdir()]
    assert leftovers == []


def test_crt_independent_verification():
    if not flint_crt_available():
        pytest.skip("libflint nmod_poly is not available")
    from func_sqrt.flint_crt import flint_crt_verify

    a, exact = _exact("sinh(x)", 18)
    got = functional_sqrt(a, engine="flint_crt")
    assert got == exact
    assert flint_crt_verify(a, got, 18)
    bad = list(got)
    bad[-1] = bad[-1] + 1
    assert not flint_crt_verify(a, bad, 18)


def test_rational_reconstruct_roundtrip():
    samples = [(0, 1), (1, 1), (-7, 128), (22, 7), (-1, 3840)]
    modulus = (1 << 63) - 25
    for num, den in samples:
        residue = (num * pow(den, -1, modulus)) % modulus
        got = rational_reconstruct(residue, modulus)
        assert got == (num, den) or (
            got is not None and sp.Rational(*got) == sp.Rational(num, den)
        )


def test_fallback_when_flint_missing(monkeypatch):
    import func_sqrt.engines as engines

    monkeypatch.setattr(engines, "flint_available", lambda: False)
    monkeypatch.setattr(engines, "flint_crt_available", lambda: False)
    a = from_expr("exp(x)-1", 40)
    assert engines.resolve_engine("auto", a, 2, 1) == "sympy"
    with pytest.raises(FuncSqrtError, match="python-flint"):
        engines.resolve_engine("flint", a, 2, 1, explicit=True)
    # Public API default remains usable.
    b = functional_sqrt(a, engine="sympy")
    assert b[2] == R(1, 4)
