# func_sqrt

English | [日本語](README.ja.md)

Exact Taylor series of the functional square root `g(g(x)) = f(x)`, with fractions and radicals kept exact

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

Works for functions with `f(0) = 0` and `f'(0) ≠ 0`

## Installation

Requires Python 3.9+ and [sympy](https://www.sympy.org/)

```bash
pip install git+https://github.com/n2y6/func_sqrt.git
pip install "func-sqrt[flint] @ git+https://github.com/n2y6/func_sqrt.git"   # optional: high-performance FLINT backends
```

From a local clone:

```bash
git clone https://github.com/n2y6/func_sqrt.git
cd func_sqrt
pip install -e .                   # install as the func-sqrt command
pip install -e ".[flint]"          # optional: high-performance FLINT backends
pip install -r requirements.txt   # dependencies only
```

### Using sympy only

`python-flint` is optional. The base install above (without `[flint]`) uses sympy only.

The default `engine="auto"` then uses sympy automatically.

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
python -m func_sqrt "exp(x)-1" -n 6 --order 3        # cube root
python -m func_sqrt "x + x**2" -n 6 --iterate 3/2    # f^[3/2]
python -m func_sqrt "x + x**2" -n 6 --iterate -1     # inverse function
python -m func_sqrt "4*x + x**2" -n 5 --multiplier -2  # branch with g'(0) = -2
```

| Option | |
| --- | --- |
| `-f series` / `latex` / `table` / `json` | Output format |
| `--digits K` | Also show numerical approximations |
| `--check` | Verify by composing back to f |
| `--desmos` | Create a Desmos graph |
| `--engine auto\|sympy\|flint\|flint_crt` | Computation backend (default: `auto`) |
| `--spill-dir DIR` | Directory for `flint_crt` disk-spilled residues |
| `--checkpoint PATH` | Save/resume a pickle checkpoint (for example `checkpoint.pkl`) |
| `--block-size B` | Checkpoint every `B` terms (default: 1000 when checkpointing) |
| `--chunk-dir DIR` | Write completed ranges as `.txt` chunks (`1..C`, `C+1..2C`, …) |
| `--chunk-size C` | Terms per chunk file (default: 1000) |
| `-f none` | No series on stdout (status on stderr); useful for huge degrees |

If the expression starts with `-`, put it after `--` (`python -m func_sqrt -- "-8*x + x**2"`)

### Resumable high-order runs

For thousands of terms, pass `--checkpoint checkpoint.pkl`. Each completed block is written atomically (temporary file in the same directory, then `os.replace`), so `Ctrl-C` or a crash keeps the last finished degree. Re-running the same command loads the file, checks that the function and parameters match, and continues from the saved degree. If the checkpoint is already at or past `-n N`, the saved prefix is returned immediately.

```bash
python -m func_sqrt "exp(x)-1" -n 2000 --engine flint_crt \
    --checkpoint checkpoint.pkl --block-size 1000 \
    --chunk-dir chunks --chunk-size 1000 -f none
# interrupt, then run the same command again to resume
python -m func_sqrt "exp(x)-1" -n 4000 --engine flint_crt \
    --checkpoint checkpoint.pkl --chunk-dir chunks -f none
```

`--chunk-dir` writes one coefficient per line. Complete chunk files already on disk are skipped on resume. Without `--checkpoint`, CLI behaviour is unchanged.

Python:

```python
from func_sqrt import from_expr, functional_sqrt, load_checkpoint

a = from_expr("exp(x)-1", 2000)
g = functional_sqrt(a, engine="flint_crt", checkpoint="checkpoint.pkl",
                    block_size=1000, chunk_dir="chunks", chunk_size=1000)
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

Series operations (`compose`, `iterate`, `inverse`, etc.) are in `func_sqrt.series`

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
| `n` | Degree (max 30) |
| `order` | m for the m-th root (max 6) |
| `iterate` | `p/q` |
| `multiplier` | g'(0) |
| `desmos` | `1` to include a Desmos link |

Opening `https://api.naisu.moe/func_sqrt` without parameters returns usage information

## How it works

Write `g(x) = b_1 x + b_2 x^2 + …` and compare the coefficients of `g^[m]` and `f` from low to high degree

`b_1` is an m-th root of `f'(0)`, and for `n ≥ 2` the coefficient of `x^n` is linear in `b_n`:

```
λ_n b_n + (terms determined by b_1, …, b_{n-1}),   λ_n = Σ_{j=0}^{m-1} b_1^j b_1^{n(m-1-j)}
```

so `b_n` is determined uniquely

It is not determined when `λ_n = 0` (for example `f'(0) = 1` with `g'(0) = -1`)

In practice, the series is computed directly without rebuilding `g^[m]` each time (roughly N³ operations):

- When `f'(0) = 1`: with `M_{n,k} = [x^n] f^k`, `f^[t] = Σ_l binom(t, l) (M - I)^l x`, which is a finite sum because `M - I` is nilpotent
- When `f'(0) = -1`: apply the method above to `h = f∘f` and take `f^[t] = f∘h^[(t-1)/2]`
- Otherwise (when `f'(0)` is not a root of unity): determine, from low to high degree, the series that commutes with `f` (`g∘f = f∘g`) and has `g'(0) = f'(0)^t`

Fractional iterates `f^[p/q]` are also computed directly, without composing the q-th root p times

When the coefficients contain algebraic numbers such as `√2`, the computation is done in the algebraic number field containing them

## High-performance FLINT backends

The original sympy engine remains the general path: algebraic coefficients, functional m-th roots, fractional iterates, and every environment without extra packages.

When [python-flint](https://github.com/flintlib/python-flint) is installed, two optional backends can compute the functional square root of a **rational** series with `f'(0) = 1` and `g'(0) = 1` (for example `exp(x)-1`, `sinh(x)`, `log(1+x)`, `x+x^2`):

| Engine | Method | When to use |
| --- | --- | --- |
| `sympy` | Original exact engine | Always available; required for algebraic coefficients and m ≠ 2 |
| `flint` | FLINT `fmpq_series` Newton doubling | Moderate and high order; exact rationals, low overhead |
| `flint_crt` | 63-bit `nmod_poly` solves, product-tree CRT, optional disk spill | Very high order, tight RAM |
| `auto` (default) | Chooses among the above | sympy for small degree / non-applicable cases; `flint` from degree 32; `flint_crt` from degree 2000 when libflint is usable |

`auto` falls back to sympy when python-flint is not installed. An explicit `--engine flint` or `--engine flint_crt` raises an error if FLINT is missing or the series is not applicable.

`flint_crt` solves each Newton block modulo many 63-bit primes with libflint `nmod_poly` (via ctypes against the library bundled with python-flint). Residues are processed in batches and spilled to `--spill-dir` (a temporary directory by default); the spill file is removed after each block. Coefficients are recovered by product-tree CRT with a 256-bit safety margin, adding primes automatically if reconstruction is tight. An independent set of primes checks `g(g(x)) ≡ f(x)`.

### Benchmark notes

On this library, exact agreement with the sympy engine was checked coefficient-by-coefficient. Representative wall times for `g(g(x)) = e^x - 1`:

| Degree | sympy | flint (`fmpq_series`) | flint_crt |
| --- | --- | --- | --- |
| 80 | 0.25 s | 0.014 s | 0.89 s |
| 160 | 4.6 s | 0.095 s | 5.0 s |

At these moderate degrees `flint` is the fastest exact backend; `flint_crt` spends extra work on many modular solves and is aimed at much higher order, where rational coefficients no longer fit comfortably in RAM.

The CRT + disk-spill worker that this backend is based on was verified through degree 6000 (`0 / 6000` mismatches against exact rational arithmetic). In that run, extending `n = 5000 → 6000` peaked at about **91.8 MB** RSS, versus more than **6,069 MB** for `fmpq_series` (about 1/66 the RAM) and about **4.25×** faster than `fmpq_series`, and about **350×** faster than a pure gmpy2 implementation.

## License

MIT
