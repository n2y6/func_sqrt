# func_sqrt

[English](README.md) | 日本語

関数的平方根 `g(g(x)) = f(x)` のテイラー展開を、分数と根号のまま厳密に求めます。

[naisu.moe/func_sqrt](https://naisu.moe/func_sqrt/)（ブラウザの中で、次数の制限なしに計算することもできます）

```text
$ python -m func_sqrt "sinh(x)" -n 11 -f series
x + (1/12)x^3 - (1/160)x^5 + (53/40320)x^7 - (23/71680)x^9 + (92713/1277337600)x^11 + O(x^12)
```

| | 式 | オプション |
| --- | --- | --- |
| 関数的平方根 | `g∘g = f` | |
| 関数的 m 乗根 | `g^[m] = f` | `--order m` |
| 分数回反復 | `f^[p/q]` | `--iterate p/q` |

`f(0) = 0` かつ `f'(0) ≠ 0` の関数に対応しています。

## インストール

Python 3.9+ と [sympy](https://www.sympy.org/) が必要です。

```bash
pip install git+https://github.com/n2y6/func_sqrt.git
pip install "func-sqrt[flint] @ git+https://github.com/n2y6/func_sqrt.git"  # 任意: 高速な FLINT バックエンド
```

### ローカルのクローンから

```bash
git clone https://github.com/n2y6/func_sqrt.git
cd func_sqrt
pip install -e .                   # func-sqrt コマンドとして入れる
pip install -e ".[flint]"          # 任意: 高速な FLINT バックエンド
pip install -r requirements.txt    # 依存だけ入れる
```

### sympy だけで使う

`python-flint` は任意です。上の基本インストール（`[flint]` なし）では sympy だけを使います。このとき、既定の `engine="auto"` は自動的に sympy を使います。

`python-flint` が入っているときは、CLI の `--engine sympy` または Python の `engine="sympy"` で sympy を明示します。

```bash
python -m func_sqrt "exp(x)-1" -n 80 --engine sympy
```

```python
from func_sqrt import from_expr, functional_sqrt

a = from_expr("exp(x)-1", 80)
functional_sqrt(a, engine="sympy")
```

`sympy` だけで使う利点:

- ネイティブの C ライブラリ wheel が不要な、軽量な純 Python のインストールです（制限のある環境、古いまたは特殊なアーキテクチャ、Pyodide のようなブラウザ上の Python でも動きます）
- 数学的に一般です。`√2` のような代数的係数、関数的 m 乗根（`--order m`）、分数回反復（`--iterate p/q`）、一般の `f'(0) ≠ 1` に対応します
- 高次の FLINT 結果を照合する、独立した厳密な参照になります

## コマンドライン

```bash
python -m func_sqrt "sinh(x)" -n 11            # 式で
python -m func_sqrt --derivs 0,1,0,1,0,1        # 微分係数 f^(n)(0) で
python -m func_sqrt --coeffs 0,1,0,1/6          # テイラー係数 a_n で
python -m func_sqrt                             # 対話モード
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
python -m func_sqrt "exp(x)-1" -n 6 --order 3          # 3 乗根
python -m func_sqrt "x + x**2" -n 6 --iterate 3/2      # f^[3/2]
python -m func_sqrt "x + x**2" -n 6 --iterate -1       # 逆関数
python -m func_sqrt "4*x + x**2" -n 5 --multiplier -2  # g'(0) = -2 の枝
```

`python -m func_sqrt` と `func-sqrt` は同じです。入力は式、`--derivs`、`--coeffs`、対話（`-i`、または入力なし）のいずれか一つです。式が `-` で始まるときは `--` の後に置いてください（`python -m func_sqrt -- "-8*x + x**2"`）。エラーは `error: …` を出して終了コード `2` になります。

| フラグ | 既定 | 意味 |
| --- | --- | --- |
| `expr` | — | `f(x)` の sympy 式 |
| `-d`, `--derivs LIST` | — | `f^(0)(0) … f^(N)(0)` をカンマ区切り |
| `-c`, `--coeffs LIST` | — | テイラー係数 `a_0 … a_N` |
| `-i`, `--interactive` | オフ | 対話入力 |
| `-n`, `--degree N` | 式入力では `10` | 最大次数。`≥ 1` |
| `-m`, `--order m` | `2` | 関数的 `m` 乗根。`--iterate` とは同時に使えない |
| `-t`, `--iterate P/Q` | — | 分数回反復。有理数であること |
| `--multiplier VALUE` | 主値の根 | `g'(0)` |
| `--var NAME` | `x` | 変数名 |
| `--engine {auto,sympy,flint,flint_crt}` | `auto` | 計算エンジン |
| `--spill-dir DIR` | 一時ディレクトリ | `flint_crt` の剰余退避 |
| `--checkpoint PATH` | — | pickle の保存と再開 |
| `--block-size B` | `--checkpoint` または `--chunk-dir` があるとき `1000` | チェックポイントする項数 |
| `--chunk-dir DIR` | — | 係数チャンクを書き出す |
| `--chunk-size C` | `1000` | チャンクあたりの項数。`--chunk-dir` が必要 |
| `-f`, `--format` | `text` | `text`, `series`, `latex`, `table`, `json`, `none` |
| `--digits K` | — | 表に数値列を足す |
| `--desmos` | オフ | 共有できる Desmos グラフ（ネット接続が必要） |
| `--check` | オフ | 合成して `f` に戻るか検算。失敗時は終了コード `1` |
| `-V`, `--version` | — | 版を表示 |
| `-h`, `--help` | — | ヘルプ |

`-f text` は入力の級数、表、`g` を出します。`-f none` は標準出力に何も出さず、標準エラーに `n=N`（チェックポイントやチャンクのパスがあればそれも）を出します。`--iterate` 付きの `--check` は `P = 1` のときだけ検算します。

### 長い計算の再開

数千項を求めるときは `--checkpoint checkpoint.pkl` を付けます。各ブロックのあと、同じディレクトリの一時ファイルへ書いてから `os.replace` するので、`Ctrl-C` やクラッシュでも直前まで完了した次数が残ります。同じコマンドを再実行するとファイルを読み、関数とパラメータが一致することを確かめて、保存済みの次数から続けます。チェックポイントがすでに `-n N` を覆っていれば、保存済みの先頭をすぐに返します。あとからより大きい `-n` を指定すると、同じファイルを延長します。

```bash
python -m func_sqrt "exp(x)-1" -n 2000 --engine flint_crt \
    --checkpoint checkpoint.pkl --block-size 1000 \
    --chunk-dir chunks --chunk-size 1000 -f none
# 中断したあと、同じコマンドで再開できる
python -m func_sqrt "exp(x)-1" -n 4000 --engine flint_crt \
    --checkpoint checkpoint.pkl --chunk-dir chunks -f none
```

`--chunk-dir` は次数 `1..C`、`C+1..2C`、… の係数を 1 行に 1 個書きます。ファイル名は `g_000001_001000.txt` です。すでに揃っているチャンクは飛ばします。末尾の半端な範囲は、計算が終わったときに書きます。`--checkpoint` も `--block-size` も `--chunk-dir` も無いときの CLI は、これまでどおり一括計算です。`--chunk-size` だけを渡したときは無視されます。

`f`、`--order`、`--iterate`、`g'(0)` が一致しないときは `checkpoint_mismatch` になります。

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

# e^x-1 の高次の半反復（python-flint が必要）
a = from_expr("exp(x)-1", 80)
functional_sqrt(a, engine="flint")       # 厳密な fmpq_series ニュートン法
functional_sqrt(a, engine="flint_crt")   # 多モジュラ CRT。任意でディスク退避
functional_sqrt(a, engine="flint_crt", checkpoint="checkpoint.pkl")
```

級数の演算（`compose`、`iterate`、`inverse` など）は `func_sqrt.series` にあります。`compose`、`iterate`、`inverse` は `func_sqrt` からも import できます。

### API リファレンス

級数の型は sympy の値の `list` `[a_0, a_1, …, a_N]` で、`a_0 + a_1 x + … + a_N x^N + O(x^{N+1})` を表します。公開エラーは `FuncSqrtError` / `FunctionalRootError`（`ValueError` の派生）で、`.code` と `.params` を持ちます。`FunctionalRootError` は `func_sqrt` から、`FuncSqrtError` は `func_sqrt.errors` から import できます。

#### 入力

```python
from_expr(expr, N: int, var: sympy.Symbol | str = "x") -> Series
from_derivatives(derivs: Sequence) -> Series          # a_n = f^(n)(0) / n!
to_derivatives(coeffs: Sequence) -> Series             # f^(n)(0) = n! a_n
parse_number(text: str) -> sympy.Expr                  # "1", "-1/2", "0.5", "sqrt(2)"
```

- `from_expr`: sympy の式または文字列を `0` のまわりでテイラー展開します。余分な記号は `unknown_symbol`、`0` で解析的でないとき（`sqrt(x)`、`x**x` など）は `not_analytic` です。
- `parse_number`: 空文字は `empty_number`、読めない値は `invalid_number`、自由変数があるときは `number_has_variable` です。

#### 累乗根と反復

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
verify(a: Sequence, b: Sequence, m: int = 2) -> Series   # g^[m] - f の係数
```

戻り値は `[0, b_1, …, b_N]` です。`functional_sqrt(a)` は `functional_root(a, 2)` と同じです。`t` には `1/2`、`"3/2"`、`-1` などを渡せます。`multiplier` は `g'(0)` で、`multiplier**m == f'(0)`（反復では `multiplier**q == f'(0)`）を満たす必要があります。既定の `g'(0)` は `principal_root(f'(0), m)` です。`value > 0` なら正の実根、`value < 0` かつ `m` が奇数なら負の実根、それ以外は sympy の主値（複素数になることがあります）です。

| 引数 | 既定 | 内容 |
| --- | --- | --- |
| `engine` | `"auto"` | `"auto"`, `"sympy"`, `"flint"`, `"flint_crt"` |
| `spill_dir` | `None` | `flint_crt` の剰余ディレクトリ。`None` なら一時ディレクトリ |
| `checkpoint` | `None` | pickle のパス。ファイルがあれば読み込んで延長 |
| `block_size` | `None` | `≥ 1`。チェックポイントまたは `chunk_dir` があるときの既定は `1000` |
| `chunk_dir` | `None` | `g_XXXXXX_XXXXXX.txt` チャンクを書き出す |
| `chunk_size` | `None` | チャンクあたりの項数。`chunk_dir` 指定時の既定は `1000`。増分モードでは `chunk_dir` が必要 |

FLINT バックエンドが使えるのは、**有理数**係数、**次数 2**、**`f'(0) = 1`**、**`g'(0) = 1`** のときだけです。`engine="auto"`（または `None`）は、FLINT が無いときや対象外のときに sympy に戻ります。`"flint"` / `"flint_crt"` を明示したときは、FLINT が無いと `flint_unavailable` / `flint_crt_unavailable`、対象外だと `flint_not_applicable` / `flint_crt_not_applicable` になります。未知の名前は `unknown_engine` です。

半反復 `t = 1/2` は平方根と同じ経路を使い、FLINT と再開計算にも乗ります。それ以外の反復は sympy の方法で、チェックポイントには完成した結果を保存します。

#### エラー

| 条件 | コード |
| --- | --- |
| `f(0) ≠ 0` | `nonzero_constant` |
| `f'(0) = 0` | `zero_derivative` |
| `m` が `≥ 1` の整数でない | `invalid_order` |
| 係数リストが空 | `no_coefficients` |
| `multiplier**m ≠ f'(0)` | `bad_multiplier` |
| `λ_n = 0`（例: `f'(0) = 1` かつ `g'(0) = -1`） | `not_unique` |
| チェックポイントの kind / order / iterate / `g'(0)` / 入力先頭が不一致、または要求が保存済み `f` より短い | `checkpoint_mismatch` |
| 読めない / 版が違う / 必須項目が欠けている | `checkpoint_corrupt` |
| `block_size < 1` / `chunk_size < 1` | `invalid_block_size` / `invalid_chunk_size` |
| チェックポイント中に `chunk_size` だけ指定し `chunk_dir` が無い | `chunk_dir_required` |

`chunk_size` だけ（チェックポイントも `block_size` も `chunk_dir` も無し）のときは無視され、一括計算になります。

#### チェックポイントとエンジン確認

```python
load_checkpoint(path: str) -> dict
save_checkpoint(
    path: str, *, f: Sequence, g: Sequence, n: int | None = None,
    kind: str = "root", order: int | None = 2, iterate: str | None = None,
    multiplier=None, b1=None, engine: str | None = None,
) -> dict
flint_available() -> bool          # python-flint を import できる
flint_crt_available() -> bool      # ctypes 経由で libflint の nmod_poly が使える
```

`load_checkpoint` はメタデータに加え、復号した sympy のリスト `f` と `g`、および `n`、`kind`、`order`、`iterate`、`multiplier`、`b1`、`engine`、`saved_at`、`version`、`raw`、`path` を返します。ファイルが無いときは `FileNotFoundError` です。版は `1` です。書き込みは同じディレクトリの `.tmp` に出してから `os.replace` します。

#### 級数の演算（`func_sqrt.series`）

```python
compose(outer, inner, N: int | None = None) -> Series   # inner(0) は 0 が必要
iterate(a, k: int, N: int | None = None) -> Series      # k=0 は恒等写像、k<0 は逆関数
inverse(a, N: int | None = None) -> Series              # f(0)=0 かつ f'(0)≠0 が必要
mul(a, b, N: int) -> Series
truncate(a, N: int) -> Series
identity(N: int) -> Series
to_series(coeffs) -> Series
clean(value) -> sympy.Expr
```

`N=None` のときは `min(len)-1` または `len(a)-1` を使います。

#### 整形

```python
format_series(coeffs, var: str = "x", *, style: str = "plain", big_o: bool = True) -> str
format_table(coeffs, *, digits: int | None = None, var: str = "g") -> str
format_json(coeffs, **meta) -> str
```

`style` は `"plain"` または `"latex"` です（それ以外は `unknown_style`）。JSON の値は sympy の文字列で、`coefficients`、`derivatives`、`series`、`latex` と `meta` を含みます。

## エンジン

従来の sympy エンジンはそのまま残してあります。代数的数の係数、関数的 m 乗根、分数回反復、追加パッケージのない環境は、これまでどおりこちらで計算します。係数が代数的なとき、`m ≠ 2` のとき、`f'(0) ≠ 1` のときは `sympy` を使います。有理数係数で `f'(0) = 1` かつ `g'(0) = 1` の関数的平方根（`exp(x)-1`、`sinh(x)`、`log(1+x)`、`x+x^2` など）を高次まで速く求めたいときは `flint` が向いています。さらに次数が高いときやメモリが厳しいときは、多数の素数で解いて剰余をディスクへ退避できる `flint_crt` を使います。

[python-flint](https://github.com/flintlib/python-flint) が入っているときは、この二つの任意バックエンドが同じ平方根を厳密に求めます。

| エンジン | 方法 | 向いている用途 |
| --- | --- | --- |
| `sympy` | 従来の厳密エンジン | 常に使える。代数的係数や `m ≠ 2` では必須 |
| `flint` | FLINT の `fmpq_series` によるニュートン倍化 | 中〜高次。厳密な有理数でオーバーヘッドが小さい |
| `flint_crt` | 63 ビット `nmod_poly`、積木 CRT、任意のディスク退避 | 非常に高い次数、メモリが厳しいとき |
| `auto`（既定） | 上から選ぶ | 32 次未満や対象外は sympy。32 次から `flint`。2000 次から libflint が使えれば `flint_crt` |

python-flint が無いとき、`auto` は sympy に戻ります。`--engine flint` / `--engine flint_crt` を明示したときに FLINT が無い、または級数が対象外ならエラーになります。

`flint_crt` は各ニュートン区間を多数の 63 ビット素数で解き、python-flint に同梱の libflint `nmod_poly` を ctypes 経由で使います。剰余はバッチ処理して `--spill-dir`（省略時は一時ディレクトリ）へ退避し、各ブロックのあとで消します。係数は 256 ビットの余裕を持った積木 CRT で復元し、足りなければ素数を足します。別の素数で `g(g(x)) ≡ f(x)` を検算します。

### ベンチマーク

このライブラリ上で、sympy エンジンと係数を一つずつ照合しています。`g(g(x)) = e^x - 1` の代表的な実行時間は次のとおりです。

| 次数 | sympy | flint（`fmpq_series`） | flint_crt |
| --- | --- | --- | --- |
| 80 | 0.25 秒 | 0.014 秒 | 0.89 秒 |
| 160 | 4.6 秒 | 0.095 秒 | 5.0 秒 |

この程度の次数では `flint` が最も速い厳密バックエンドです。`flint_crt` は多数の剰余計算の分だけ余分な時間がかかり、有理係数がメモリに載りにくくなる、さらに高い次数向けです。

このバックエンドの元になった CRT + ディスク退避ワーカーは、6000 次まで厳密な有理数計算と `0 / 6000` の不一致で検証されています。その計測では `n = 5000 → 6000` の拡張時のピーク RSS が約 **91.8 MB** で、`fmpq_series` の **6,069 MB** 超（約 1/66）でした。速度は `fmpq_series` の約 **4.25 倍**、純 gmpy2 実装の約 **350 倍** です。

## 仕組み

`g(x) = b_1 x + b_2 x^2 + …` とおいて、`g^[m]` と `f` の係数を低次から比べます。

`b_1` は `f'(0)` の m 乗根で、`n ≥ 2` では `x^n` の係数が `b_n` の一次式

```
λ_n b_n + (b_1, …, b_{n-1} で決まる項),   λ_n = Σ_{j=0}^{m-1} b_1^j b_1^{n(m-1-j)}
```

になるので、`b_n` が一つに決まります。

`λ_n = 0`（`f'(0) = 1` で `g'(0) = -1` など）のときは決まりません。

実際の計算では、次の方法で `g^[m]` を作り直さずに直接求めています（計算量はおよそ N³）。

- `f'(0) = 1` のとき：`M_{n,k} = [x^n] f^k` とおくと `f^[t] = Σ_l binom(t, l) (M - I)^l x` で、`M - I` は冪零なので有限和になります
- `f'(0) = -1` のとき：`h = f∘f` に上の方法を使い、`f^[t] = f∘h^[(t-1)/2]` とします
- それ以外（`f'(0)` が 1 の累乗根でないとき）：`f` と入れ替え可能（`g∘f = f∘g`）で `g'(0) = f'(0)^t` の級数を低次から決めます

分数回反復 `f^[p/q]` も、q 乗根を p 回合成せずに直接求めます。

係数に `√2` などの代数的数があるときは、それを含む代数体の中で計算します。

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

| パラメータ | |
| --- | --- |
| `f` | 式（`derivs` / `coeffs` でも可） |
| `n` | 次数（既定 10、最大 30） |
| `order` | `m` 乗根の `m`（最大 6） |
| `iterate` | `p/q`（`\|p\|` と `q` は最大 6） |
| `multiplier` | `g'(0)` |
| `branch` | `-1` で主値の根の符号を反転 |
| `desmos` | `1` で Desmos のリンクを付ける |
| `samples` | `1` で `[-5, 5]` 上の `f(x)` の標本を付ける |

使える名前は `sin cos tan sinh cosh tanh asin acos atan asinh acosh atanh exp log sqrt`、別名の `ln arcsin …`、定数の `pi E e I` などです。`https://api.naisu.moe/func_sqrt` をパラメータなしで開くと使い方を返します。

## ライセンス

MIT
