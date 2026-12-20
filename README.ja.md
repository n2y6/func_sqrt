# func_sqrt

[English](README.md) | 日本語

関数的平方根 `g(g(x)) = f(x)` のテイラー展開を、分数と根号のまま厳密に求めます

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

`f(0) = 0` かつ `f'(0) ≠ 0` の関数に対応しています

## インストール

Python 3.9+ と [sympy](https://www.sympy.org/) が必要です

```bash
pip install git+https://github.com/n2y6/func_sqrt.git
pip install "func-sqrt[flint] @ git+https://github.com/n2y6/func_sqrt.git"   # 任意: 高速な FLINT バックエンド
```

ローカルのクローンから入れる場合:

```bash
git clone https://github.com/n2y6/func_sqrt.git
cd func_sqrt
pip install -e .                   # func-sqrt コマンドとして入れる
pip install -e ".[flint]"          # 任意: 高速な FLINT バックエンド
pip install -r requirements.txt   # 依存だけ入れる
```

### `sympy` だけで使う場合

`python-flint` は任意です。上の基本インストール（`[flint]` なし）では sympy だけを使います。

このとき、既定の `engine="auto"` は自動的に sympy を使います。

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
python -m func_sqrt "exp(x)-1" -n 6 --order 3        # 3 乗根
python -m func_sqrt "x + x**2" -n 6 --iterate 3/2    # f^[3/2]
python -m func_sqrt "x + x**2" -n 6 --iterate -1     # 逆関数
python -m func_sqrt "4*x + x**2" -n 5 --multiplier -2  # g'(0) = -2 の枝
```

| オプション | |
| --- | --- |
| `-f series` / `latex` / `table` / `json` | 出力形式 |
| `--digits K` | 数値近似を併記 |
| `--check` | 合成して f に戻るか検算 |
| `--desmos` | Desmos のグラフを作る |
| `--engine auto\|sympy\|flint\|flint_crt` | 計算エンジン（既定は `auto`） |
| `--spill-dir DIR` | `flint_crt` が中間剰余を書き出すディレクトリ |
| `--checkpoint PATH` | pickle チェックポイントの保存と再開（例: `checkpoint.pkl`） |
| `--block-size B` | `B` 項ごとにチェックポイント（チェックポイント利用時の既定は 1000） |
| `--chunk-dir DIR` | 完了した範囲を `.txt` チャンクに書き出す（`1..C`、`C+1..2C`、…） |
| `--chunk-size C` | チャンク 1 個あたりの項数（既定は 1000） |
| `-f none` | 級数を標準出力に出さない（状態は標準エラー）。高次向け |

式が `-` で始まるときは `--` の後に置いてください（`python -m func_sqrt -- "-8*x + x**2"`）

### 高次計算の再開

数千項を求めるときは `--checkpoint checkpoint.pkl` を付けます。各ブロックのあと、同じディレクトリの一時ファイルへ書いてから `os.replace` するので、`Ctrl-C` やクラッシュでも直前まで完了した次数が残ります。同じコマンドを再実行するとファイルを読み、関数とパラメータが一致することを確かめて、保存済みの次数から続けます。チェックポイントがすでに `-n N` 以上なら、保存済みの先頭をすぐに返します。

```bash
python -m func_sqrt "exp(x)-1" -n 2000 --engine flint_crt \
    --checkpoint checkpoint.pkl --block-size 1000 \
    --chunk-dir chunks --chunk-size 1000 -f none
# 中断したあと、同じコマンドで再開できる
python -m func_sqrt "exp(x)-1" -n 4000 --engine flint_crt \
    --checkpoint checkpoint.pkl --chunk-dir chunks -f none
```

`--chunk-dir` は係数を 1 行に 1 個書きます。すでに揃っているチャンクは再開時に飛ばします。`--checkpoint` を付けないときの CLI の動きはこれまでどおりです。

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

# e^x-1 の高次の半反復（python-flint が必要）
a = from_expr("exp(x)-1", 80)
functional_sqrt(a, engine="flint")       # 厳密な fmpq_series ニュートン法
functional_sqrt(a, engine="flint_crt")   # 多モジュラ CRT。任意でディスク退避
functional_sqrt(a, engine="flint_crt", checkpoint="checkpoint.pkl")
```

級数の演算（`compose`, `iterate`, `inverse` など）は `func_sqrt.series` にあります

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
| `n` | 次数（最大 30） |
| `order` | m 乗根の m（最大 6） |
| `iterate` | `p/q` |
| `multiplier` | g'(0) |
| `desmos` | `1` で Desmos のリンクを付ける |

`https://api.naisu.moe/func_sqrt` をパラメータなしで開くと使い方を返します

## 仕組み

`g(x) = b_1 x + b_2 x^2 + …` とおいて、`g^[m]` と `f` の係数を低次から比べます

`b_1` は `f'(0)` の m 乗根で、`n ≥ 2` では `x^n` の係数が `b_n` の一次式

```
λ_n b_n + (b_1, …, b_{n-1} で決まる項),   λ_n = Σ_{j=0}^{m-1} b_1^j b_1^{n(m-1-j)}
```

になるので、`b_n` が一つに決まります

`λ_n = 0`（`f'(0) = 1` で `g'(0) = -1` など）のときは決まりません

実際の計算では、次の方法で `g^[m]` を作り直さずに直接求めています（計算量はおよそ N³）

- `f'(0) = 1` のとき：`M_{n,k} = [x^n] f^k` とおくと `f^[t] = Σ_l binom(t, l) (M - I)^l x` で、`M - I` は冪零なので有限和になります
- `f'(0) = -1` のとき：`h = f∘f` に上の方法を使い、`f^[t] = f∘h^[(t-1)/2]` とします
- それ以外（`f'(0)` が 1 の累乗根でないとき）：`f` と入れ替え可能（`g∘f = f∘g`）で `g'(0) = f'(0)^t` の級数を低次から決めます

分数回反復 `f^[p/q]` も、q 乗根を p 回合成せずに直接求めます

係数に `√2` などの代数的数があるときは、それを含む代数体の中で計算します

## 高速な FLINT バックエンド

従来の sympy エンジンはそのまま残してあります。代数的数の係数、関数的 m 乗根、分数回反復、追加パッケージのない環境は、これまでどおりこちらで計算します。

[python-flint](https://github.com/flintlib/python-flint) が入っているときは、**有理数**係数で `f'(0) = 1` かつ `g'(0) = 1` の関数的平方根（`exp(x)-1`、`sinh(x)`、`log(1+x)`、`x+x^2` など）に、次の任意バックエンドが使えます。

| エンジン | 方法 | 向いている用途 |
| --- | --- | --- |
| `sympy` | 従来の厳密エンジン | 常に使える。代数的係数や m ≠ 2 では必須 |
| `flint` | FLINT の `fmpq_series` によるニュートン倍化 | 中〜高次。厳密な有理数でオーバーヘッドが小さい |
| `flint_crt` | 63 ビット `nmod_poly`、積木 CRT、任意のディスク退避 | 非常に高い次数、メモリが厳しいとき |
| `auto`（既定） | 上から選ぶ | 低次や非対応ケースは sympy。32 次から `flint`。2000 次から libflint が使えれば `flint_crt` |

python-flint が無いとき、`auto` は sympy に戻ります。`--engine flint` / `--engine flint_crt` を明示したときに FLINT が無い、または級数が対象外ならエラーになります。

`flint_crt` は各ニュートン区間を多数の 63 ビット素数で解き、python-flint に同梱の libflint `nmod_poly` を ctypes 経由で使います。剰余はバッチ処理して `--spill-dir`（省略時は一時ディレクトリ）へ退避し、各ブロックのあとで消します。係数は 256 ビットの余裕を持った積木 CRT で復元し、足りなければ素数を足します。別の素数で `g(g(x)) ≡ f(x)` を検算します。

### ベンチマークの目安

このライブラリ上で、sympy エンジンと係数を一つずつ照合しています。`g(g(x)) = e^x - 1` の代表的な実行時間は次のとおりです。

| 次数 | sympy | flint（`fmpq_series`） | flint_crt |
| --- | --- | --- | --- |
| 80 | 0.25 秒 | 0.014 秒 | 0.89 秒 |
| 160 | 4.6 秒 | 0.095 秒 | 5.0 秒 |

この程度の次数では `flint` が最も速い厳密バックエンドです。`flint_crt` は多数の剰余計算の分だけ余分な時間がかかり、有理係数がメモリに載りにくくなる、さらに高い次数向けです。

このバックエンドの元になった CRT + ディスク退避ワーカーは、6000 次まで厳密な有理数計算と `0 / 6000` の不一致で検証されています。その計測では `n = 5000 → 6000` の拡張時のピーク RSS が約 **91.8 MB** で、`fmpq_series` の **6,069 MB** 超（約 1/66）でした。速度は `fmpq_series` の約 **4.25 倍**、純 gmpy2 実装の約 **350 倍** です。

## ライセンス

MIT
