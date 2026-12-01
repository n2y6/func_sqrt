"""Web API 用のリクエスト処理 (フレームワーク非依存)。

:func:`handle` にクエリパラメータの辞書を渡すと ``(HTTP ステータス, JSON 用 dict)``
を返す。CGI などの薄いラッパーから呼び出して使う (``deploy/cgi/`` 参照)。

外部からの入力を扱うため、式は許可した記号・関数名だけからなる場合に限り
パースする (sympy の ``sympify`` は内部で ``eval`` を使うので直接渡さない)。
"""

from __future__ import annotations

import re
from typing import Mapping

import sympy as sp
from sympy.parsing.sympy_parser import (
    implicit_multiplication,
    parse_expr,
    standard_transformations,
)

from . import __version__
from .errors import FuncSqrtError
from .core import FunctionalRootError, fractional_iterate, functional_root, principal_root, progress_stage
from .desmos import DesmosError, build_state, create_link
from .formatting import format_series
from .series import from_derivatives, from_expr, iterate, to_derivatives

__all__ = ["ApiError", "LIMITS", "safe_parse", "handle", "usage"]

LIMITS = {
    "max_degree": 30,
    "max_order": 6,
    "max_iterate_part": 6,
    "max_input_length": 300,
    "max_list_items": 31,
}

X = sp.Symbol("x")

_FUNCTIONS = {
    name: getattr(sp, name)
    for name in (
        "sin cos tan sinh cosh tanh asin acos atan asinh acosh atanh "
        "exp log sqrt"
    ).split()
}
_CONSTANTS = {"pi": sp.pi, "E": sp.E, "e": sp.E, "I": sp.I}
_ALIASES = {
    "ln": sp.log,
    "arcsin": sp.asin, "arccos": sp.acos, "arctan": sp.atan,
    "arcsinh": sp.asinh, "arccosh": sp.acosh, "arctanh": sp.atanh,
}
_NORMALIZE = str.maketrans({"−": "-", "–": "-", "×": "*", "÷": "/", "・": "*"})

_ALLOWED_CHARS = re.compile(r"[0-9A-Za-z+\-*/^().\s]*")
_IDENT = re.compile(r"[A-Za-z_][A-Za-z_0-9]*")


def _ordinal(n: int) -> str:
    """2 → "2nd", 3 → "3rd", 11 → "11th" のような英語の序数。"""
    n = int(n)
    if 10 <= n % 100 <= 20:
        return f"{n}th"
    return f"{n}" + {1: "st", 2: "nd", 3: "rd"}.get(n % 10, "th")


class ApiError(FuncSqrtError):
    """クライアント側の入力に問題がある (HTTP 400)。"""


def safe_parse(text: str, *, allow_x: bool = True) -> sp.Expr:
    """許可された関数・定数・変数 x だけからなる式を sympy の式に変換する。"""
    if text is None:
        raise ApiError("missing_value", "no value given")
    text = text.translate(_NORMALIZE).strip()
    if not text:
        raise ApiError("empty_expression", "empty expression")
    if len(text) > LIMITS["max_input_length"]:
        raise ApiError("expression_too_long", f"expression too long (max {LIMITS['max_input_length']} characters)", max=LIMITS["max_input_length"])
    if not _ALLOWED_CHARS.fullmatch(text):
        raise ApiError("invalid_characters", "contains characters that are not allowed")
    allowed = dict(_FUNCTIONS)
    allowed.update(_ALIASES)
    allowed.update(_CONSTANTS)
    if allow_x:
        allowed["x"] = X
    for name in _IDENT.findall(text):
        if name not in allowed:
            raise ApiError("unknown_name", f"unknown name: {name}", name=name)
    global_dict = {
        "__builtins__": {},
        "Integer": sp.Integer,
        "Float": sp.Float,
        "Rational": sp.Rational,
        "Symbol": sp.Symbol,
    }
    global_dict.update(allowed)
    try:
        expr = parse_expr(
            text.replace("^", "**"),
            local_dict=allowed,
            global_dict=global_dict,
            # 2x, 3sin(x) のような掛け算の省略も受け付ける
            transformations=standard_transformations + (implicit_multiplication,),
        )
    except Exception as exc:  # 構文エラーなど
        raise ApiError("invalid_expression", f"cannot parse the expression: {text}", text=text) from exc
    if not isinstance(expr, sp.Basic):
        raise ApiError("invalid_expression", f"cannot parse the expression: {text}", text=text)
    if expr.free_symbols - {X}:
        raise ApiError("other_variable", "only the variable x can be used")
    return expr


def _number(text: str) -> sp.Expr:
    value = safe_parse(text, allow_x=False)
    if isinstance(value, sp.Float):
        value = sp.nsimplify(value, rational=True)
    return value


def _number_list(text: str) -> list[sp.Expr]:
    items = text.split(",")
    if len(items) > LIMITS["max_list_items"]:
        raise ApiError("too_many_values", f"too many values (max {LIMITS['max_list_items']})", max=LIMITS["max_list_items"])
    return [_number(s) for s in items]


def _int_param(params: Mapping[str, str], name: str, default: int, lo: int, hi: int) -> int:
    raw = params.get(name)
    if raw is None or raw == "":
        return default
    try:
        value = int(raw)
    except ValueError as exc:
        raise ApiError("not_integer", f"{name} must be an integer", name=name) from exc
    if not lo <= value <= hi:
        raise ApiError("out_of_range", f"{name} must be between {lo} and {hi}", name=name, lo=lo, hi=hi)
    return value


def _branch_multiplier(params: Mapping[str, str], a, q: int, multiplier):
    """branch=-1 なら主値の m 乗根の符号を反転したものを g'(0) に使う。"""
    if multiplier is not None or params.get("branch", "") not in ("-1", "neg"):
        return multiplier
    if len(a) < 2 or a[1] == 0:
        return None
    if q % 2 == 1:
        raise ApiError("no_negative_branch", f"the real {_ordinal(q)} root is unique, so the negative branch of g'(0) cannot be chosen", q=q)
    return -principal_root(a[1], q)


def _floats(coeffs) -> list | None:
    try:
        return [float(sp.N(c)) for c in coeffs]
    except TypeError:  # 虚数を含む
        return None


SAMPLE_RANGE = (-5.0, 5.0, 801)


def _samples(expr) -> dict | None:
    """グラフ用に f(x) を等間隔の点で数値計算する (定義されない点は null)。"""
    import math

    lo, hi, count = SAMPLE_RANGE
    try:
        fn = sp.lambdify(X, expr, modules="math")
    except Exception:
        return None
    dx = (hi - lo) / (count - 1)
    ys = []
    for i in range(count):
        try:
            y = float(fn(lo + i * dx))
            ys.append(round(y, 8) if math.isfinite(y) and abs(y) < 1e9 else None)
        except (ValueError, ZeroDivisionError, OverflowError, TypeError):
            ys.append(None)
    return {"x0": lo, "dx": dx, "y": ys}


def usage() -> dict:
    """API の説明 (/func_sqrt にパラメータなしでアクセスしたときに返す)。"""
    return {
        "name": "func_sqrt API",
        "version": __version__,
        "description": "Exact Taylor series of g with g(g(x)) = f(x) (functional square root), functional m-th roots and fractional iterates.",
        "endpoint": "/func_sqrt",
        "parameters": {
            "f": "expression for f(x), e.g. sinh(x), exp(x)-1, 2*x+x^2",
            "derivs": "f^(0)(0),...,f^(N)(0), comma-separated (instead of f)",
            "coeffs": "Taylor coefficients a_0,...,a_N, comma-separated (instead of f)",
            "n": f"degree N (with f; default 10, max {LIMITS['max_degree']})",
            "order": f"m for the functional m-th root (default 2, max {LIMITS['max_order']})",
            "iterate": "fractional iterate p/q (instead of order), e.g. 1/2, 3/2, -1",
            "multiplier": "value of g'(0) (default: principal root)",
            "branch": "-1 to use the principal root with its sign flipped as g'(0) (when multiplier is omitted)",
            "samples": "1 to return values of f(x) for x = -5..5 in f_samples (for plotting)",
            "desmos": "1 to return a link to a Desmos graph of f and g in desmos",
        },
        "functions": sorted(_FUNCTIONS) + sorted(_ALIASES) + sorted(_CONSTANTS),
        "example": "/func_sqrt?f=sinh(x)&n=11",
        "source": "https://github.com/n2y6/func_sqrt",
    }


def handle(params: Mapping[str, str], *, desmos_link=create_link) -> tuple[int, dict]:
    """クエリパラメータを受け取り、(HTTP ステータス, レスポンス dict) を返す。

    desmos_link は Desmos のリンクを作る関数 (テスト時に差し替えられる)。
    """
    try:
        return 200, _compute(params, desmos_link)
    except (ApiError, FunctionalRootError, ValueError, ZeroDivisionError) as exc:
        if isinstance(exc, ZeroDivisionError):
            code, params = "division_by_zero", {}
        else:
            code, params = getattr(exc, "code", "invalid_input"), getattr(exc, "params", {})
        return 400, {"ok": False, "error": str(exc), "code": code, "params": params}


def _compute(params: Mapping[str, str], desmos_link=create_link) -> dict:
    sources = [k for k in ("f", "derivs", "coeffs") if params.get(k)]
    if len(sources) != 1:
        raise ApiError("one_source", "give exactly one of f, derivs, coeffs")
    source = sources[0]
    max_n = LIMITS["max_degree"]

    f_expr = None
    if source == "f":
        n = _int_param(params, "n", 10, 1, max_n)
        f_expr = safe_parse(params["f"])
        progress_stage("Expanding f(x) as a Taylor series", 0.0, 0.0)
        a = from_expr(f_expr, n, X)
    else:
        values = _number_list(params[source])
        if len(values) < 2:
            raise ApiError("too_few_values", "at least 2 values are needed")
        a = from_derivatives(values) if source == "derivs" else values

    multiplier = _number(params["multiplier"]) if params.get("multiplier") else None

    result: dict = {"ok": True, "input": {source: params[source]}}
    if params.get("iterate"):
        if params.get("order"):
            raise ApiError("order_and_iterate", "order and iterate cannot be used together")
        t = _number(params["iterate"])
        if not t.is_Rational:
            raise ApiError("iterate_not_rational", "iterate must be a rational number p/q")
        t = sp.Rational(t)
        lim = LIMITS["max_iterate_part"]
        if abs(t.p) > lim or t.q > lim:
            raise ApiError("iterate_too_large", f"the numerator and denominator of iterate must be at most {lim} in absolute value", max=lim)
        q = int(t.q)
        multiplier = _branch_multiplier(params, a, q, multiplier)
        # 進み具合: 反復を前半、検算用の q 乗根を後半に割り当てる (q = 1 なら反復だけ)
        progress_stage(f"Computing f^[{t}]", 0.0, 1.0 if q == 1 else 0.5)
        b = fractional_iterate(a, t, multiplier=multiplier)
        if q > 1:
            progress_stage(f"Computing the functional {_ordinal(q)} root for the check", 0.5, 1.0)
        root = a if q == 1 else functional_root(a, q, multiplier=multiplier)
        result["iterate"] = str(t)
    else:
        q = _int_param(params, "order", 2, 1, LIMITS["max_order"])
        multiplier = _branch_multiplier(params, a, q, multiplier)
        progress_stage(f"Computing the functional {_ordinal(q)} root")
        root = b = functional_root(a, q, multiplier=multiplier)
        result["order"] = q

    progress_stage("Formatting the result", 0.0, 0.0)
    result.update(
        {
            "f_series": format_series(a),
            "input_coefficients": [str(c) for c in a],
            "input_derivatives": [str(d) for d in to_derivatives(a)],
            "series": format_series(b),
            "latex": format_series(b, style="latex"),
            "coefficients": [str(c) for c in b],
            "derivatives": [str(d) for d in to_derivatives(b)],
            # グラフ・表示用の近似値 (虚数を含むときは null)
            "numeric": {
                "f": _floats(a),
                "result": _floats(b),
                # 検算用: q 乗根 (これを q 回合成すると f に戻る)
                "root": _floats(root),
                "root_order": q,
            },
        }
    )
    if f_expr is not None and params.get("samples", "").lower() in ("1", "true", "yes", "on"):
        result["f_samples"] = _samples(f_expr)

    if params.get("desmos", "").lower() in ("1", "true", "yes", "on"):
        try:
            state = build_state(
                a, b, f_expr=f_expr,
                order=result.get("order"), iterate=result.get("iterate"),
            )
            result["desmos"] = desmos_link(state)
        except DesmosError as exc:
            # 計算自体は成功しているので、リンク作成の失敗はエラー扱いにしない
            result["desmos"] = None
            result["desmos_error"] = str(exc)
            result["desmos_error_code"] = exc.code
    return result
