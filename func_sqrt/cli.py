"""コマンドラインインターフェース。

使い方の例::

    python -m func_sqrt "sinh(x)" -n 11
    python -m func_sqrt --derivs 0,1,0,1,0,1 --format latex
    python -m func_sqrt "exp(x)-1" -n 8 --order 3
    python -m func_sqrt "2*x + x**2" -n 6 --iterate 3/2
    python -m func_sqrt            # 対話モード
"""

from __future__ import annotations

import argparse
import sys
from typing import Callable, Sequence

import sympy as sp

from . import __version__
from .core import FunctionalRootError, fractional_iterate, functional_root, verify
from .desmos import DesmosError, build_state, create_link
from .formatting import format_json, format_series, format_table
from .series import Series, from_derivatives, from_expr, parse_number

DEFAULT_DEGREE = 10

FORMATS = ("text", "series", "latex", "table", "json", "none")


def _parse_list(text: str) -> list[sp.Expr]:
    items = [s for s in text.replace(";", ",").split(",")]
    if any(not s.strip() for s in items):
        raise ValueError(f"empty item in list: {text!r}")
    return [parse_number(s) for s in items]


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="func-sqrt",
        description=(
            "Exact Taylor series of the functional square root g∘g = f "
            "(and functional m-th roots and fractional iterates) for f with f(0)=0, f'(0)≠0."
        ),
        epilog=(
            "examples: func-sqrt \"sinh(x)\" -n 11 / "
            "func-sqrt --derivs 0,1,0,1,0,1 / "
            "func-sqrt \"exp(x)-1\" -n 8 --order 3"
        ),
    )
    src = p.add_argument_group("input (choose one; interactive mode if none is given)")
    src.add_argument(
        "expr",
        nargs="?",
        help='expression for f(x) (sympy syntax), e.g. "sinh(x)", "exp(x)-1", "2*x + x**2"',
    )
    src.add_argument(
        "-d", "--derivs",
        metavar="LIST",
        help="f^(0)(0), f^(1)(0), ..., f^(N)(0), comma-separated (e.g. 0,1,0,1)",
    )
    src.add_argument(
        "-c", "--coeffs",
        metavar="LIST",
        help="Taylor coefficients a_0, a_1, ..., a_N, comma-separated (e.g. 0,1,0,1/6)",
    )
    src.add_argument("-i", "--interactive", action="store_true", help="enter the input interactively")

    calc = p.add_argument_group("computation")
    calc.add_argument(
        "-n", "--degree",
        type=int,
        default=None,
        help=f"maximum degree N of the expansion (for expression input; default: {DEFAULT_DEGREE})",
    )
    mode = calc.add_mutually_exclusive_group()
    mode.add_argument(
        "-m", "--order",
        type=int,
        default=2,
        help="compute the functional m-th root g^[m] = f (default: 2 = functional square root)",
    )
    mode.add_argument(
        "-t", "--iterate",
        metavar="P/Q",
        help="compute the fractional iterate f^[P/Q] (e.g. 1/2, 3/2, -1)",
    )
    calc.add_argument(
        "--multiplier",
        metavar="VALUE",
        help="value of g'(0) (default: principal m-th root of f'(0)), e.g. -1",
    )
    calc.add_argument("--var", default="x", help="variable name (default: x)")
    calc.add_argument(
        "--engine",
        choices=("auto", "sympy", "flint", "flint_crt"),
        default="auto",
        help=(
            "computation backend (default: auto). "
            "flint / flint_crt need python-flint and apply to rational f with f'(0)=1; "
            "auto falls back to sympy when FLINT is unavailable or the case is not applicable"
        ),
    )
    calc.add_argument(
        "--spill-dir",
        default=None,
        metavar="DIR",
        help="directory for flint_crt disk-spilled CRT residues (default: a temporary directory)",
    )
    calc.add_argument(
        "--checkpoint",
        default=None,
        metavar="PATH",
        help="save/resume a pickle checkpoint (e.g. checkpoint.pkl); existing files are loaded and extended",
    )
    calc.add_argument(
        "--block-size",
        type=int,
        default=None,
        metavar="B",
        help="save a checkpoint every B terms (default: 1000 when --checkpoint or --chunk-dir is used)",
    )
    calc.add_argument(
        "--chunk-dir",
        default=None,
        metavar="DIR",
        help="write completed coefficient ranges as .txt chunks into DIR",
    )
    calc.add_argument(
        "--chunk-size",
        type=int,
        default=None,
        metavar="C",
        help="terms per chunk file (default: 1000; requires --chunk-dir)",
    )

    out = p.add_argument_group("output")
    out.add_argument(
        "-f", "--format",
        choices=FORMATS,
        default="text",
        help="output format (default: text = table + series; none = no series on stdout)",
    )
    out.add_argument(
        "--digits",
        type=int,
        metavar="K",
        help="add K-digit numerical approximations to the table",
    )
    out.add_argument(
        "--desmos",
        action="store_true",
        help="create a shareable Desmos graph of f and g (needs an internet connection)",
    )
    out.add_argument(
        "--check",
        action="store_true",
        help="verify that composing the result m times gives f",
    )
    p.add_argument("-V", "--version", action="version", version=f"%(prog)s {__version__}")
    return p


# ---------------------------------------------------------------------------
# 入力
# ---------------------------------------------------------------------------

def _ask(prompt: str, convert: Callable, input_fn: Callable[[str], str]):
    while True:
        raw = input_fn(prompt)
        try:
            return convert(raw)
        except (ValueError, TypeError, sp.SympifyError) as exc:
            print(f"    invalid input ({exc}); please try again.")


def _interactive_input(var: str, input_fn: Callable[[str], str] = input) -> Series:
    print("=== Functional square root calculator (exact) ===")
    print("Finds g(x) with g(g(x)) = f(x) as a Taylor series at x = 0.")
    print("(requires f(0)=0, f'(0)≠0)\n")

    text = input_fn(f"f({var}) = (e.g. sinh({var}); press Enter to give derivatives instead): ")
    text = text.strip()

    def to_degree(s: str) -> int:
        n = int(s)
        if n < 1:
            raise ValueError("N must be at least 1")
        return n

    if text:
        N = _ask("maximum degree N: ", to_degree, input_fn)
        return from_expr(text, N, var)

    N = _ask("maximum degree N (derivatives of order 0 to N are used): ", to_degree, input_fn)
    print(f"\nEnter f^(0)(0) through f^({N})(0) in order.")
    print("Integers, decimals, fractions (e.g. -1/2) and radicals (e.g. sqrt(2)) are accepted.\n")
    derivs = [_ask(f"  f^({n})(0) = ", parse_number, input_fn) for n in range(N + 1)]
    return from_derivatives(derivs)


def read_input(args: argparse.Namespace, input_fn: Callable[[str], str] = input) -> Series:
    """入力を読んでテイラー係数を返す。式で入力されたときは args.f_expr にその式を入れる。"""
    args.f_expr = None
    given = [x for x in (args.expr, args.derivs, args.coeffs) if x is not None]
    if len(given) > 1 or (given and args.interactive):
        raise ValueError("give only one of: expression / --derivs / --coeffs / --interactive")
    if args.derivs is not None:
        return from_derivatives(_parse_list(args.derivs))
    if args.coeffs is not None:
        return _parse_list(args.coeffs)
    if args.expr is not None:
        N = DEFAULT_DEGREE if args.degree is None else args.degree
        if N < 1:
            raise ValueError("--degree must be at least 1")
        args.f_expr = sp.sympify(args.expr, locals={args.var: sp.Symbol(args.var)})
        return from_expr(args.f_expr, N, args.var)
    return _interactive_input(args.var, input_fn)


# ---------------------------------------------------------------------------
# 本体
# ---------------------------------------------------------------------------

def _describe(args: argparse.Namespace) -> str:
    v = args.var
    if args.iterate is not None:
        return f"f^[{args.iterate}]({v})"
    if args.order == 2:
        return f"g({v})  (g∘g = f)"
    return f"g({v})  (g^[{args.order}] = f)"


def run(args: argparse.Namespace, input_fn: Callable[[str], str] = input) -> int:
    a = read_input(args, input_fn)
    multiplier = None if args.multiplier is None else parse_number(args.multiplier)

    incr = dict(
        checkpoint=args.checkpoint,
        block_size=args.block_size,
        chunk_dir=args.chunk_dir,
        chunk_size=args.chunk_size,
    )
    if args.iterate is not None:
        t = parse_number(args.iterate)
        if not t.is_Rational:
            raise ValueError(f"--iterate must be a rational number: {args.iterate}")
        b = fractional_iterate(
            a, t, multiplier=multiplier, engine=args.engine, spill_dir=args.spill_dir, **incr
        )
        meta = {"iterate": str(t)}
    else:
        b = functional_root(
            a, args.order, multiplier=multiplier, engine=args.engine, spill_dir=args.spill_dir, **incr
        )
        meta = {"order": args.order}

    fmt = args.format
    if fmt == "none":
        n = len(b) - 1
        extra = []
        if args.checkpoint:
            extra.append(f"checkpoint={args.checkpoint}")
        if args.chunk_dir:
            extra.append(f"chunk_dir={args.chunk_dir}")
        suffix = (" " + " ".join(extra)) if extra else ""
        print(f"n={n}{suffix}", file=sys.stderr)
    elif fmt == "json":
        meta["input_coefficients"] = [str(c) for c in a]
        print(format_json(b, **meta))
    elif fmt == "series":
        print(format_series(b, args.var))
    elif fmt == "latex":
        print(format_series(b, args.var, style="latex"))
    elif fmt == "table":
        print(format_table(b, digits=args.digits))
    else:
        print(f"\nf({args.var}) ~ {format_series(a, args.var)}")
        print(f"\n--- result: {_describe(args)} ---")
        print(format_table(b, digits=args.digits))
        print(f"\ng({args.var}) ~ {format_series(b, args.var)}")

    if args.desmos:
        try:
            state = build_state(
                a, b, f_expr=getattr(args, "f_expr", None),
                order=None if args.iterate is not None else args.order,
                iterate=args.iterate,
            )
            print(f"\nDesmos: {create_link(state)}")
        except DesmosError as exc:
            print(f"\nDesmos: could not create a link ({exc})", file=sys.stderr)

    if args.check:
        if args.iterate is not None:
            t = sp.Rational(parse_number(args.iterate))
            ok = t.p == 1 and all(c == 0 for c in verify(a, b, int(t.q)))
            if t.p != 1:
                print("\ncheck: with --iterate, only P = 1 (a functional Q-th root) can be checked", file=sys.stderr)
                return 0
        else:
            ok = all(c == 0 for c in verify(a, b, args.order))
        print("\ncheck: " + ("OK (composing gives f)" if ok else "FAILED (does not give f)"))
        return 0 if ok else 1
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return run(args)
    except (FunctionalRootError, ValueError, ZeroDivisionError, sp.SympifyError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except (KeyboardInterrupt, EOFError):
        print("\ninterrupted", file=sys.stderr)
        return 130


if __name__ == "__main__":
    sys.exit(main())
