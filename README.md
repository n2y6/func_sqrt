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
pip install -r requirements.txt   # dependencies only
pip install -e .                   # install as the func-sqrt command
```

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

If the expression starts with `-`, put it after `--` (`python -m func_sqrt -- "-8*x + x**2"`)

## Python

```python
from func_sqrt import from_expr, functional_sqrt, functional_root, fractional_iterate, format_series

a = from_expr("sinh(x)", 11)
print(format_series(functional_sqrt(a)))   # x + (1/12)x^3 - ...

functional_root(a, 3)
fractional_iterate(a, "3/2")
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

## License

MIT
