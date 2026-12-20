# func_sqrt

English | [日本語](README.ja.md)

Exact Taylor series of the functional square root `g(g(x)) = f(x)`, with fractions and radicals kept exact.

[naisu.moe/func_sqrt](https://naisu.moe/func_sqrt/) (the web version can also compute in your browser with no degree limit)

```text
$ python -m func_sqrt "sinh(x)" -n 11 -f series
x + (1/12)x^3 - (1/160)x^5 + (53/40320)x^7 - (23/71680)x^9 + (92713/1277337600)x^11 + O(x^12)
```

| | Equation | Option |
| --- | --- | --- |
| Functional square root | `g∘g = f` | |
| Functional m-th root | `g^[m] = f` | `--order m` |
| Fractional iterate | `f^[p/q]` | `--iterate p/q` |

Works for functions with `f(0) = 0` and `f'(0) ≠ 0`.

## Installation

Requires Python 3.9+ and [sympy](https://www.sympy.org/).

```bash
pip install git+https://github.com/n2y6/func_sqrt.git
pip install "func-sqrt[flint] @ git+https://github.com/n2y6/func_sqrt.git"  # optional: high-performance FLINT backends
```

### From a local clone

```bash
git clone https://github.com/n2y6/func_sqrt.git
cd func_sqrt
pip install -e .                   # install as the func-sqrt command
pip install -e ".[flint]"          # optional: high-performance FLINT backends
pip install -r requirements.txt    # dependencies only
```

### Using sympy only

`python-flint` is optional. The base install above (without `[flint]`) uses sympy only. The default `engine="auto"` then uses sympy automatically.

When `python-flint` is installed, force sympy with CLI `--engine sympy` or Python `engine="sympy"`:

```bash
python -m func_sqrt "exp(x)-1" -n 80 --engine sympy
```

```python
from func_sqrt import from_expr, functional_sqrt

a = from_expr("exp(x)-1", 80)
functional_sqrt(a, engine="sympy")
```

Benefits of sympy-only mode:

- Lightweight, pure-Python install with no native C library wheel required (works in restricted environments, older or unusual architectures, and browser-based Python such as Pyodide)
- Full mathematical generality: algebraic coefficients such as `√2`, functional m-th roots (`--order m`), fractional iterates (`--iterate p/q`), and general `f'(0) ≠ 1`
- An independent exact reference for cross-checking high-order FLINT results

## Command line

```bash
python -m func_sqrt "sinh(x)" -n 11            # from an expression
python -m func_sqrt --derivs 0,1,0,1,0,1        # from derivatives f^(n)(0)
python -m func_sqrt --coeffs 0,1,0,1/6          # from Taylor coefficients a_n
python -m func_sqrt                             # interactive mode
```

```text
f(x) ~ x + (1/6)x^3 + (1/120)x^5 + (1/5040)x^7 + (1/362880)x^9 + (1/39916800)x^11 + O(x^12)

--- result: g(x)  (g∘g = f) ---
 n               b_n  g^(n)(0)
--  ----------------  --------
 1                 1         1
 2                 0         0
 3              1/12       1/2
 ...
11  92713/1277337600  92713/32

g(x) ~ x + (1/12)x^3 - (1/160)x^5 + (53/40320)x^7 - (23/71680)x^9 + (92713/1277337600)x^11 + O(x^12)
```

```bash
python -m func_sqrt "exp(x)-1" -n 6 --order 3          # cube root
python -m func_sqrt "x + x**2" -n 6 --iterate 3/2      # f^[3/2]
python -m func_sqrt "x + x**2" -n 6 --iterate -1       # inverse function
python -m func_sqrt "4*x + x**2" -n 5 --multiplier -2  # branch with g'(0) = -2
```

`python -m func_sqrt` and `func-sqrt` are equivalent. Give one of: an expression, `--derivs`, `--coeffs`, or interactive mode (`-i`, or no input). If the expression starts with `-`, put it after `--` (`python -m func_sqrt -- "-8*x + x**2"`). Errors print `error: …` and exit with status `2`.

| Flag | Default | Meaning |
| --- | --- | --- |
| `expr` | — | sympy expression for `f(x)` |
| `-d`, `--derivs LIST` | — | `f^(0)(0) … f^(N)(0)`, comma-separated |
| `-c`, `--coeffs LIST` | — | Taylor coefficients `a_0 … a_N` |
| `-i`, `--interactive` | off | prompt for input |
| `-n`, `--degree N` | `10` (expression input) | maximum degree; must be `≥ 1` |
| `-m`, `--order m` | `2` | functional `m`-th root; exclusive with `--iterate` |
| `-t`, `--iterate P/Q` | — | fractional iterate; must be rational |
| `--multiplier VALUE` | principal root | `g'(0)` |
| `--var NAME` | `x` | variable name |
| `--engine {auto,sympy,flint,flint_crt}` | `auto` | computation backend |
| `--spill-dir DIR` | temporary directory | `flint_crt` residue spill |
| `--checkpoint PATH` | — | save/resume a pickle checkpoint |
| `--block-size B` | `1000` if `--checkpoint` or `--chunk-dir` | terms per checkpoint block |
| `--chunk-dir DIR` | — | write coefficient chunks |
| `--chunk-size C` | `1000` | terms per chunk; requires `--chunk-dir` |
| `-f`, `--format` | `text` | `text`, `series`, `latex`, `table`, `json`, `none` |
| `--digits K` | — | numeric column on the table |
| `--desmos` | off | shareable Desmos graph (needs a network connection) |
| `--check` | off | compose back to `f`; exit `1` on failure |
| `-V`, `--version` | — | print version |
| `-h`, `--help` | — | help |

`-f text` prints the input series, a table, and `g`. `-f none` prints nothing on stdout and writes `n=N` (plus checkpoint and chunk paths, if any) on stderr. `--check` with `--iterate` verifies only `P = 1`.

### Resuming long runs

For thousands of terms, pass `--checkpoint checkpoint.pkl`. Each completed block is written atomically (a temporary file in the same directory, then `os.replace`), so `Ctrl-C` or a crash keeps the last finished degree. Re-running the same command loads the file, checks that the function and parameters match, and continues from the saved degree. If the checkpoint already covers `-n N`, the saved prefix is returned immediately. A later higher `-n` extends the same file.

```bash
python -m func_sqrt "exp(x)-1" -n 2000 --engine flint_crt \
    --checkpoint checkpoint.pkl --block-size 1000 \
    --chunk-dir chunks --chunk-size 1000 -f none
# interrupt, then run the same command again to resume
python -m func_sqrt "exp(x)-1" -n 4000 --engine flint_crt \
    --checkpoint checkpoint.pkl --chunk-dir chunks -f none
```

`--chunk-dir` writes one coefficient per line for degrees `1..C`, `C+1..2C`, …. Files are named `g_000001_001000.txt`. Complete chunks already on disk are skipped. A trailing partial range is written only when the run finishes. Without `--checkpoint`, `--block-size`, or `--chunk-dir`, CLI behaviour stays one-shot. Passing `--chunk-size` alone is ignored.

A mismatch in `f`, `--order`, `--iterate`, or `g'(0)` raises `checkpoint_mismatch`.

```python
from func_sqrt import from_expr, functional_sqrt, load_checkpoint

a = from_expr("exp(x)-1", 2000)
g = functional_sqrt(
    a, engine="flint_crt", checkpoint="checkpoint.pkl",
    block_size=1000, chunk_dir="chunks", chunk_size=1000,
)
print(load_checkpoint("checkpoint.pkl")["n"])
```

## Python

```python
from func_sqrt import from_expr, functional_sqrt, functional_root, fractional_iterate, format_series

a = from_expr("sinh(x)", 11)
print(format_series(functional_sqrt(a)))   # x + (1/12)x^3 - ...

functional_root(a, 3)
fractional_iterate(a, "3/2")

# High-order half-iterate of e^x-1 (needs python-flint)
a = from_expr("exp(x)-1", 80)
functional_sqrt(a, engine="flint")       # exact fmpq_series Newton solver
functional_sqrt(a, engine="flint_crt")   # multi-modular CRT, optional disk spill
functional_sqrt(a, engine="flint_crt", checkpoint="checkpoint.pkl")
```

Series operations (`compose`, `iterate`, `inverse`, and others) live in `func_sqrt.series`. `compose`, `iterate`, and `inverse` are also imported from `func_sqrt`.

### API reference

A series is a `list` of sympy values `[a_0, a_1, …, a_N]` for `a_0 + a_1 x + … + a_N x^N + O(x^{N+1})`. Public errors are `FuncSqrtError` and `FunctionalRootError` (`ValueError` subclasses) with `.code` and `.params`. `FunctionalRootError` is exported from `func_sqrt`; `FuncSqrtError` is in `func_sqrt.errors`.

#### Input

```python
from_expr(expr, N: int, var: sympy.Symbol | str = "x") -> Series
from_derivatives(derivs: Sequence) -> Series          # a_n = f^(n)(0) / n!
to_derivatives(coeffs: Sequence) -> Series             # f^(n)(0) = n! a_n
parse_number(text: str) -> sympy.Expr                  # "1", "-1/2", "0.5", "sqrt(2)"
```

- `from_expr`: Taylor-expands a sympy expression or string at `0`. Extra symbols raise `unknown_symbol`. A function that is not analytic at `0` (`sqrt(x)`, `x**x`, …) raises `not_analytic`.
- `parse_number`: empty input raises `empty_number`; an unreadable value raises `invalid_number`; free symbols raise `number_has_variable`.

#### Roots and iterates

```python
functional_sqrt(
    a: Sequence, *,
    multiplier=None, engine: str = "auto", spill_dir: str | None = None,
    checkpoint: str | None = None, block_size: int | None = None,
    chunk_dir: str | None = None, chunk_size: int | None = None,
) -> Series

functional_root(
    a: Sequence, m: int = 2, *,
    multiplier=None, engine: str = "auto", spill_dir: str | None = None,
    checkpoint: str | None = None, block_size: int | None = None,
    chunk_dir: str | None = None, chunk_size: int | None = None,
) -> Series

fractional_iterate(
    a: Sequence, t, *,
    multiplier=None, engine: str = "auto", spill_dir: str | None = None,
    checkpoint: str | None = None, block_size: int | None = None,
    chunk_dir: str | None = None, chunk_size: int | None = None,
) -> Series

principal_root(value, m: int) -> sympy.Expr
verify(a: Sequence, b: Sequence, m: int = 2) -> Series   # coefficients of g^[m] - f
```

Each root or iterate returns `[0, b_1, …, b_N]`. `functional_sqrt(a)` is `functional_root(a, 2)`. `t` may be `1/2`, `"3/2"`, `-1`, and similar rationals. `multiplier` sets `g'(0)` and must satisfy `multiplier**m == f'(0)` (for iterates, `multiplier**q == f'(0)`). The default `g'(0)` is `principal_root(f'(0), m)`: the positive real root if `value > 0`; the negative real root if `value < 0` and `m` is odd; otherwise sympy’s principal root (which may be complex).

| Parameter | Default | Notes |
| --- | --- | --- |
| `engine` | `"auto"` | `"auto"`, `"sympy"`, `"flint"`, `"flint_crt"` |
| `spill_dir` | `None` | `flint_crt` residue directory; `None` uses a temporary directory |
| `checkpoint` | `None` | pickle path; load and extend if the file exists |
| `block_size` | `None` | `≥ 1`; with a checkpoint or `chunk_dir`, the default is `1000` |
| `chunk_dir` | `None` | write `g_XXXXXX_XXXXXX.txt` chunks |
| `chunk_size` | `None` | terms per chunk; default `1000` when `chunk_dir` is set; requires `chunk_dir` once incremental mode is on |

FLINT backends apply only to **rational** coefficients, **order 2**, **`f'(0) = 1`**, and **`g'(0) = 1`**. `engine="auto"` (or `None`) falls back to sympy when FLINT is missing or the case is inapplicable. Explicit `"flint"` / `"flint_crt"` raises if FLINT is missing (`flint_unavailable` / `flint_crt_unavailable`) or the series is inapplicable (`flint_not_applicable` / `flint_crt_not_applicable`). Unknown names raise `unknown_engine`.

Half-iterates `t = 1/2` reuse the square-root path, including FLINT and incremental resume. Other iterates use the sympy method; a checkpoint then stores the finished result.

#### Errors

| Condition | Code |
| --- | --- |
| `f(0) ≠ 0` | `nonzero_constant` |
| `f'(0) = 0` | `zero_derivative` |
| `m` is not an integer `≥ 1` | `invalid_order` |
| empty coefficient list | `no_coefficients` |
| `multiplier**m ≠ f'(0)` | `bad_multiplier` |
| `λ_n = 0` (for example `f'(0) = 1` and `g'(0) = -1`) | `not_unique` |
| checkpoint kind, order, iterate, `g'(0)`, or input prefix mismatch, or a request shorter than the saved `f` | `checkpoint_mismatch` |
| unreadable checkpoint, wrong version, or missing fields | `checkpoint_corrupt` |
| `block_size < 1` / `chunk_size < 1` | `invalid_block_size` / `invalid_chunk_size` |
| `chunk_size` set while checkpointing, without `chunk_dir` | `chunk_dir_required` |

`chunk_size` alone (no checkpoint, `block_size`, or `chunk_dir`) is ignored, and the one-shot path runs.

#### Checkpoints and engines

```python
load_checkpoint(path: str) -> dict
save_checkpoint(
    path: str, *, f: Sequence, g: Sequence, n: int | None = None,
    kind: str = "root", order: int | None = 2, iterate: str | None = None,
    multiplier=None, b1=None, engine: str | None = None,
) -> dict
flint_available() -> bool          # python-flint importable
flint_crt_available() -> bool      # libflint nmod_poly usable via ctypes
```

`load_checkpoint` returns metadata plus decoded sympy lists `f` and `g`, and `n`, `kind`, `order`, `iterate`, `multiplier`, `b1`, `engine`, `saved_at`, `version`, `raw`, and `path`. A missing file raises `FileNotFoundError`. The checkpoint version is `1`. Writes go to a same-directory `.tmp` file, then `os.replace`.

#### Series helpers (`func_sqrt.series`)

```python
compose(outer, inner, N: int | None = None) -> Series   # inner(0) must be 0
iterate(a, k: int, N: int | None = None) -> Series      # k=0 identity; k<0 inverse
inverse(a, N: int | None = None) -> Series              # needs f(0)=0, f'(0)≠0
mul(a, b, N: int) -> Series
truncate(a, N: int) -> Series
identity(N: int) -> Series
to_series(coeffs) -> Series
clean(value) -> sympy.Expr
```

`N=None` uses `min(len)-1` or `len(a)-1`.

#### Formatting

```python
format_series(coeffs, var: str = "x", *, style: str = "plain", big_o: bool = True) -> str
format_table(coeffs, *, digits: int | None = None, var: str = "g") -> str
format_json(coeffs, **meta) -> str
```

`style` is `"plain"` or `"latex"` (`unknown_style` otherwise). JSON values are sympy strings: `coefficients`, `derivatives`, `series`, `latex`, plus any `meta` keys.

## Engines

The original sympy engine is the general path: algebraic coefficients, functional m-th roots, fractional iterates, and every environment without extra packages. Use `sympy` whenever the coefficients are algebraic, `m ≠ 2`, or `f'(0) ≠ 1`. Use `flint` for a high-order functional square root of a rational series with `f'(0) = 1` and `g'(0) = 1` (for example `exp(x)-1`, `sinh(x)`, `log(1+x)`, `x+x^2`) when speed matters and the coefficients still fit in RAM. Use `flint_crt` for very high order, or when RAM is tight: it solves modulo many primes and can spill residues to disk.

When [python-flint](https://github.com/flintlib/python-flint) is installed, those two optional backends compute the same square root exactly:

| Engine | Method | When to use |
| --- | --- | --- |
| `sympy` | Original exact engine | Always usable; required for algebraic coefficients and `m ≠ 2` |
| `flint` | FLINT `fmpq_series` Newton doubling | Moderate and high order; exact rationals, low overhead |
| `flint_crt` | 63-bit `nmod_poly` solves, product-tree CRT, optional disk spill | Very high order, tight RAM |
| `auto` (default) | Chooses among the above | sympy below degree 32 or if inapplicable; `flint` from degree 32; `flint_crt` from degree 2000 when libflint is usable |

`auto` falls back to sympy when python-flint is not installed. An explicit `--engine flint` or `--engine flint_crt` raises an error if FLINT is missing or the series is not applicable.

`flint_crt` solves each Newton block modulo many 63-bit primes with libflint `nmod_poly` (via ctypes against the library bundled with python-flint). Residues are processed in batches and spilled to `--spill-dir` (a temporary directory by default); the spill file is removed after each block. Coefficients are recovered by product-tree CRT with a 256-bit safety margin, adding primes automatically if reconstruction is tight. An independent set of primes checks `g(g(x)) ≡ f(x)`.

### Benchmarks

On this library, exact agreement with the sympy engine was checked coefficient-by-coefficient. Representative wall times for `g(g(x)) = e^x - 1`:

| Degree | sympy | flint (`fmpq_series`) | flint_crt |
| --- | --- | --- | --- |
| 80 | 0.25 s | 0.014 s | 0.89 s |
| 160 | 4.6 s | 0.095 s | 5.0 s |

At these moderate degrees `flint` is the fastest exact backend. `flint_crt` spends extra work on many modular solves and is aimed at much higher order, where rational coefficients no longer fit comfortably in RAM.

The CRT + disk-spill worker that this backend is based on was verified through degree 6000 (`0 / 6000` mismatches against exact rational arithmetic). In that run, extending `n = 5000 → 6000` peaked at about **91.8 MB** RSS, versus more than **6,069 MB** for `fmpq_series` (about 1/66 the RAM) and about **4.25×** faster than `fmpq_series`, and about **350×** faster than a pure gmpy2 implementation.

## How it works

Write `g(x) = b_1 x + b_2 x^2 + …` and compare the coefficients of `g^[m]` and `f` from low to high degree.

`b_1` is an m-th root of `f'(0)`, and for `n ≥ 2` the coefficient of `x^n` is linear in `b_n`:

```
λ_n b_n + (terms determined by b_1, …, b_{n-1}),   λ_n = Σ_{j=0}^{m-1} b_1^j b_1^{n(m-1-j)}
```

so `b_n` is determined uniquely.

It is not determined when `λ_n = 0` (for example `f'(0) = 1` with `g'(0) = -1`).

In practice, the series is computed directly without rebuilding `g^[m]` each time (roughly N³ operations):

- When `f'(0) = 1`: with `M_{n,k} = [x^n] f^k`, `f^[t] = Σ_l binom(t, l) (M - I)^l x`, which is a finite sum because `M - I` is nilpotent
- When `f'(0) = -1`: apply the method above to `h = f∘f` and take `f^[t] = f∘h^[(t-1)/2]`
- Otherwise (when `f'(0)` is not a root of unity): determine, from low to high degree, the series that commutes with `f` (`g∘f = f∘g`) and has `g'(0) = f'(0)^t`

Fractional iterates `f^[p/q]` are also computed directly, without composing the q-th root p times.

When the coefficients contain algebraic numbers such as `√2`, the computation is done in the algebraic number field containing them.

## Web API

```bash
curl "https://api.naisu.moe/func_sqrt?f=sinh(x)&n=11"
```

```json
{
  "ok": true,
  "series": "x + (1/12)x^3 - (1/160)x^5 + ...",
  "latex": "x + \\frac{1}{12} x^{3} - ...",
  "coefficients": ["0", "1", "0", "1/12", ...],
  "derivatives": ["0", "1", "0", "1/2", ...]
}
```

| Parameter | |
| --- | --- |
| `f` | Expression (or `derivs` / `coeffs`) |
| `n` | Degree (default 10, max 30) |
| `order` | `m` for the `m`-th root (max 6) |
| `iterate` | `p/q` (`\|p\|` and `q` at most 6) |
| `multiplier` | `g'(0)` |
| `branch` | `-1` to flip the principal root’s sign |
| `desmos` | `1` to include a Desmos link |
| `samples` | `1` to include `f(x)` samples on `[-5, 5]` |

Allowed names include `sin cos tan sinh cosh tanh asin acos atan asinh acosh atanh exp log sqrt`, aliases `ln arcsin …`, and constants `pi E e I`. Opening `https://api.naisu.moe/func_sqrt` without parameters returns usage information.

## License

MIT
