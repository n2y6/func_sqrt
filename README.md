# func_sqrt

English | [日本語](README.ja.md)

Exact Taylor series of the functional square root `g(g(x)) = f(x)`, with fractions and radicals kept exact. Works for `f(0) = 0` and `f'(0) ≠ 0`.

[naisu.moe/func_sqrt](https://naisu.moe/func_sqrt/) (browser compute, no degree limit)

```text
$ python -m func_sqrt "sinh(x)" -n 11 -f series
x + (1/12)x^3 - (1/160)x^5 + (53/40320)x^7 - (23/71680)x^9 + (92713/1277337600)x^11 + O(x^12)
```

## Install

Python 3.9+ and [sympy](https://www.sympy.org/). Optional FLINT backends need [python-flint](https://github.com/flintlib/python-flint).

```bash
pip install git+https://github.com/n2y6/func_sqrt.git
pip install "func-sqrt[flint] @ git+https://github.com/n2y6/func_sqrt.git"
```

## Choose by goal

| Goal | Install | Command |
| --- | --- | --- |
| Quick / sympy only / algebraic coefficients | standard | `python -m func_sqrt "sinh(x)" -n 11 --engine sympy` |
| Fast exact high-order (`f'(0)=1`, rational, square root) | `[flint]` | `python -m func_sqrt "exp(x)-1" -n 80 --engine flint` |
| Low RAM, ultra-high order, resumable | `[flint]` | `python -m func_sqrt "exp(x)-1" -n 2000 --engine flint_crt --spill-dir spill --checkpoint checkpoint.pkl --chunk-dir chunks -f none` |

Default `--engine auto` uses sympy for small degree and non-FLINT cases, `flint` from degree 32, and `flint_crt` from degree 2000 when those backends are available. Re-run the same resumable command to continue after `Ctrl-C`.

Also: `--order m` for `g^[m] = f`, `--iterate p/q` for `f^[p/q]`. Details below.

<details>
<summary><strong>API reference (humans &amp; LLMs)</strong></summary>

Series type: `list` of sympy values `[a_0, a_1, …, a_N]` for `a_0 + a_1 x + … + a_N x^N + O(x^{N+1})`. Public errors are `FuncSqrtError` / `FunctionalRootError` (`ValueError` subclasses) with `.code` and `.params`.

### Input

```python
from_expr(expr, N: int, var: sympy.Symbol | str = "x") -> Series
from_derivatives(derivs: Sequence) -> Series          # a_n = f^(n)(0) / n!
to_derivatives(coeffs: Sequence) -> Series             # f^(n)(0) = n! a_n
parse_number(text: str) -> sympy.Expr                  # "1", "-1/2", "0.5", "sqrt(2)"
```

- `from_expr`: Taylor-expands a sympy expression or string at `0`. Extra symbols → `unknown_symbol`. Non-analytic at `0` (`sqrt(x)`, `x**x`, …) → `not_analytic`.
- `parse_number`: empty → `empty_number`; unreadable → `invalid_number`; free symbols → `number_has_variable`.

### Roots and iterates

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

Returns `[0, b_1, …, b_N]`. `functional_sqrt(a)` is `functional_root(a, 2)`. `t` may be `1/2`, `"3/2"`, `-1`, …. `multiplier` sets `g'(0)` and must satisfy `multiplier**m == f'(0)` (for iterates, `multiplier**q == f'(0)`). Default `g'(0)` is `principal_root(f'(0), m)`: positive real root if `value > 0`; negative real root if `value < 0` and `m` odd; otherwise sympy’s principal root (may be complex).

| Parameter | Default | Notes |
| --- | --- | --- |
| `engine` | `"auto"` | `"auto"`, `"sympy"`, `"flint"`, `"flint_crt"` |
| `spill_dir` | `None` | `flint_crt` residue directory; `None` uses a temporary directory |
| `checkpoint` | `None` | pickle path; load/extend if the file exists |
| `block_size` | `None` | `≥ 1`; with checkpoint or `chunk_dir`, default `1000` |
| `chunk_dir` | `None` | write `g_XXXXXX_XXXXXX.txt` chunks |
| `chunk_size` | `None` | terms per chunk; default `1000` when `chunk_dir` is set; requires `chunk_dir` once incremental mode is on |

FLINT backends apply only to **rational** coefficients, **order 2**, **`f'(0) = 1`**, **`g'(0) = 1`**. `engine="auto"` (or `None`) falls back to sympy when FLINT is missing or the case is inapplicable. Explicit `"flint"` / `"flint_crt"` raises if FLINT is missing (`flint_unavailable` / `flint_crt_unavailable`) or the series is inapplicable (`flint_not_applicable` / `flint_crt_not_applicable`). Unknown names raise `unknown_engine`.

Half-iterates `t = 1/2` reuse the square-root path, including FLINT and incremental resume. Other iterates use the sympy method; a checkpoint then stores the finished result.

### Errors and edge cases

| Condition | Code / behaviour |
| --- | --- |
| `f(0) ≠ 0` | `nonzero_constant` |
| `f'(0) = 0` | `zero_derivative` |
| `m` not an integer `≥ 1` | `invalid_order` |
| empty coefficient list | `no_coefficients` |
| `multiplier**m ≠ f'(0)` | `bad_multiplier` |
| `λ_n = 0` (e.g. `f'(0)=1`, `g'(0)=-1`) | `not_unique` |
| checkpoint kind/order/iterate/`g'(0)`/input prefix mismatch, or request shorter than saved `f` | `checkpoint_mismatch` |
| unreadable / wrong version / bad fields | `checkpoint_corrupt` |
| `block_size < 1` / `chunk_size < 1` | `invalid_block_size` / `invalid_chunk_size` |
| `chunk_size` set while checkpointing, without `chunk_dir` | `chunk_dir_required` |

`chunk_size` alone (no checkpoint, `block_size`, or `chunk_dir`) is ignored and the one-shot path runs.

### Checkpoints and engines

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

`load_checkpoint` returns metadata plus decoded sympy lists `f` and `g`, and `n`, `kind`, `order`, `iterate`, `multiplier`, `b1`, `engine`, `saved_at`, `version`, `raw`, `path`. Missing file raises `FileNotFoundError`. Version is `1`. Writes use a same-directory `.tmp` file then `os.replace`.

### Series helpers (`func_sqrt.series`)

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

`compose` / `iterate` / `inverse` are also imported from `func_sqrt`. `N=None` uses `min(len)-1` or `len(a)-1`.

### Formatting

```python
format_series(coeffs, var: str = "x", *, style: str = "plain", big_o: bool = True) -> str
format_table(coeffs, *, digits: int | None = None, var: str = "g") -> str
format_json(coeffs, **meta) -> str
```

`style` is `"plain"` or `"latex"` (`unknown_style` otherwise). JSON values are sympy strings: `coefficients`, `derivatives`, `series`, `latex`, plus `meta`.

```python
from func_sqrt import from_expr, functional_sqrt, format_series
a = from_expr("sinh(x)", 11)
print(format_series(functional_sqrt(a)))
```

</details>

<details>
<summary><strong>CLI options</strong></summary>

`python -m func_sqrt` or `func-sqrt`. Give one of: expression, `--derivs`, `--coeffs`, or interactive (`-i` / no input).

| Flag | Default | Meaning |
| --- | --- | --- |
| `expr` | — | sympy expression for `f(x)` |
| `-d`, `--derivs LIST` | — | `f^(0)(0) … f^(N)(0)`, comma-separated |
| `-c`, `--coeffs LIST` | — | Taylor coefficients `a_0 … a_N` |
| `-i`, `--interactive` | off | prompt for input |
| `-n`, `--degree N` | `10` (expression input) | max degree; must be `≥ 1` |
| `-m`, `--order m` | `2` | functional `m`-th root; exclusive with `--iterate` |
| `-t`, `--iterate P/Q` | — | fractional iterate; must be rational |
| `--multiplier VALUE` | principal root | `g'(0)` |
| `--var NAME` | `x` | variable name |
| `--engine {auto,sympy,flint,flint_crt}` | `auto` | backend |
| `--spill-dir DIR` | temp dir | `flint_crt` residue spill |
| `--checkpoint PATH` | — | save/resume pickle |
| `--block-size B` | `1000` if checkpoint or `--chunk-dir` | terms per checkpoint block |
| `--chunk-dir DIR` | — | write coefficient chunks |
| `--chunk-size C` | `1000` | terms per chunk; use with `--chunk-dir` |
| `-f`, `--format` | `text` | `text`, `series`, `latex`, `table`, `json`, `none` |
| `--digits K` | — | numeric column on the table |
| `--desmos` | off | shareable Desmos graph (needs network) |
| `--check` | off | compose back to `f`; exit `1` on failure |
| `-V`, `--version` | — | print version |
| `-h`, `--help` | — | help |

`-f text` prints the input series, a table, and `g`. `-f none` prints nothing on stdout and `n=N` (plus checkpoint/chunk paths) on stderr. `--check` with `--iterate` verifies only `P = 1`. If the expression starts with `-`, put it after `--`: `python -m func_sqrt -- "-8*x + x**2"`. CLI errors print `error: …` and exit `2`.

```bash
python -m func_sqrt "sinh(x)" -n 11
python -m func_sqrt --derivs 0,1,0,1,0,1
python -m func_sqrt --coeffs 0,1,0,1/6
python -m func_sqrt "exp(x)-1" -n 6 --order 3
python -m func_sqrt "x + x**2" -n 6 --iterate 3/2
python -m func_sqrt "4*x + x**2" -n 5 --multiplier -2
```

</details>

<details>
<summary><strong>Checkpoint, resume, and chunks</strong></summary>

Pass `--checkpoint checkpoint.pkl` for long runs. Each finished block is written atomically, so `Ctrl-C` keeps the last completed degree. Re-running the same command loads the file, checks that the function and parameters match, and continues. If the checkpoint already covers `-n N`, the saved prefix is returned immediately. A later higher `-n` extends the same file.

```bash
python -m func_sqrt "exp(x)-1" -n 2000 --engine flint_crt \
    --spill-dir spill --checkpoint checkpoint.pkl --block-size 1000 \
    --chunk-dir chunks --chunk-size 1000 -f none
python -m func_sqrt "exp(x)-1" -n 4000 --engine flint_crt \
    --spill-dir spill --checkpoint checkpoint.pkl --chunk-dir chunks -f none
```

`--chunk-dir` writes one coefficient per line for degrees `1..C`, `C+1..2C`, …. Files are named `g_000001_001000.txt`. Complete chunks already on disk are skipped. A trailing partial range is written only when the run finishes. Without `--checkpoint`, `--block-size`, or `--chunk-dir`, CLI behaviour stays one-shot.

```python
from func_sqrt import from_expr, functional_sqrt, load_checkpoint

a = from_expr("exp(x)-1", 2000)
g = functional_sqrt(
    a, engine="flint_crt", spill_dir="spill",
    checkpoint="checkpoint.pkl", block_size=1000,
    chunk_dir="chunks", chunk_size=1000,
)
print(load_checkpoint("checkpoint.pkl")["n"])
```

Mismatch examples: different `f`, `--order`, `--iterate`, or `g'(0)`. Those raise `checkpoint_mismatch`.

</details>

<details>
<summary><strong>Local clone install</strong></summary>

```bash
git clone https://github.com/n2y6/func_sqrt.git
cd func_sqrt
pip install -e .
pip install -e ".[flint]"
pip install -r requirements.txt   # sympy only
```

`python-flint` is optional. A base install uses sympy. Force sympy with `--engine sympy` or `engine="sympy"` even when FLINT is present.

Sympy-only mode: pure-Python install (restricted hosts, unusual architectures, Pyodide); algebraic coefficients such as `√2`; `m`-th roots and fractional iterates; independent exact check of FLINT output.

</details>

<details>
<summary><strong>Engines and mathematics</strong></summary>

Write `g(x) = b_1 x + b_2 x^2 + …` and match coefficients of `g^[m]` and `f` from low to high degree. `b_1` is an `m`-th root of `f'(0)`. For `n ≥ 2`, the `x^n` coefficient is linear in `b_n`:

```
λ_n b_n + (terms fixed by b_1, …, b_{n-1}),   λ_n = Σ_{j=0}^{m-1} b_1^j b_1^{n(m-1-j)}
```

so `b_n` is unique when `λ_n ≠ 0`. The sympy engine usually avoids rebuilding `g^[m]` (about `N³` work):

- `f'(0) = 1`: iteration matrix `M_{n,k} = [x^n] f^k`, `f^[t] = Σ_l binom(t, l) (M - I)^l x` (finite because `M - I` is nilpotent)
- `f'(0) = -1`: apply that method to `h = f∘f` and take `f^[t] = f∘h^[(t-1)/2]`
- otherwise, when `f'(0)` is not a root of unity: the unique series that commutes with `f` and has `g'(0) = f'(0)^t`

Fractional iterates `f^[p/q]` are computed directly. Algebraic coefficients such as `√2` stay in the containing number field.

| Engine | Method | Use |
| --- | --- | --- |
| `sympy` | original exact engine | always available; algebraic coefficients; `m ≠ 2`; `f'(0) ≠ 1` |
| `flint` | FLINT `fmpq_series` Newton doubling | moderate/high order; exact rationals; low overhead |
| `flint_crt` | 63-bit `nmod_poly`, product-tree CRT, disk spill | very high order, tight RAM |
| `auto` | chooses among the above | sympy below degree 32 or if inapplicable; `flint` from 32; `flint_crt` from 2000 when libflint works |

`flint_crt` solves each Newton block modulo many 63-bit primes, spills residues to `--spill-dir`, reconstructs by CRT with a 256-bit margin, adds primes if needed, and checks `g(g(x)) ≡ f(x)` on independent primes. Spill files are removed after each block.

Representative wall times for `g(g(x)) = e^x - 1` (exact match with sympy):

| Degree | sympy | flint | flint_crt |
| --- | --- | --- | --- |
| 80 | 0.25 s | 0.014 s | 0.89 s |
| 160 | 4.6 s | 0.095 s | 5.0 s |

At these degrees `flint` is fastest. The CRT + disk-spill worker this backend is based on was checked through degree 6000 (`0 / 6000` mismatches). Extending `n = 5000 → 6000` peaked near **91.8 MB** RSS versus more than **6,069 MB** for `fmpq_series`.

</details>

<details>
<summary><strong>Web API</strong></summary>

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
| `f` | expression (or `derivs` / `coeffs`) |
| `n` | degree (default 10, max 30) |
| `order` | `m` for the `m`-th root (max 6) |
| `iterate` | `p/q` (`\|p\|` and `q` at most 6) |
| `multiplier` | `g'(0)` |
| `branch` | `-1` to flip the principal root’s sign |
| `desmos` | `1` to include a Desmos link |
| `samples` | `1` to include `f(x)` samples on `[-5, 5]` |

Allowed names include `sin cos tan sinh cosh tanh asin acos atan asinh acosh atanh exp log sqrt`, aliases `ln arcsin …`, and constants `pi E e I`. Opening `https://api.naisu.moe/func_sqrt` with no parameters returns usage.

</details>

## License

MIT
