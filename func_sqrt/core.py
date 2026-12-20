"""関数的平方根・関数的 m 乗根・分数回反復の計算。

f(0) = 0 (原点が不動点) かつ f'(0) ≠ 0 の関数 f について、

* 関数的平方根      g∘g = f
* 関数的 m 乗根     g^[m] = g∘g∘...∘g (m 回) = f
* 分数回反復        f^[p/q] = (f の関数的 q 乗根)^[p]

の x=0 におけるテイラー係数を、係数比較によって低次から順に厳密に求める。

アルゴリズム
------------
g(x) = b_1 x + b_2 x^2 + ... とおく。b_1^m = a_1 となるように b_1 を選び、
n = 2, 3, ... の順に b_n を決める。g^[m] の x^n の係数は b_n について一次式で、

    [x^n] g^[m] = λ_n · b_n + (b_1, ..., b_{n-1} だけで決まる項)
    λ_n = Σ_{j=0}^{m-1} b_1^j · b_1^{n(m-1-j)}

となる (m=2 なら λ_n = b_1 + b_1^n)。そこで b_n = 0 として g^[m] を計算し、
その x^n の係数 h_n を使って b_n = (a_n - h_n) / λ_n と求める。
λ_n = 0 になる場合は解が一意に決まらない (または存在しない) のでエラーにする。
"""

from __future__ import annotations

import time
from typing import Callable, Optional, Sequence

import sympy as sp

from .errors import FuncSqrtError
from .series import Series, clean, compose, iterate, to_series, truncate

__all__ = [
    "FunctionalRootError",
    "principal_root",
    "functional_root",
    "functional_sqrt",
    "fractional_iterate",
    "verify",
    "set_progress",
    "progress_stage",
]


# ---- 進み具合の報告 (ブラウザでのプログレスバー用。登録しなければ何もしない) ----
_progress_callback: Optional[Callable[[str, Optional[float]], None]] = None
_progress_state = {"label": "", "lo": 0.0, "hi": 1.0, "last": 0.0}


def set_progress(callback: Optional[Callable[[str, Optional[float]], None]]) -> None:
    """計算の進み具合を受け取る関数を登録する (None で解除)。

    callback(label, frac) の label は今の段階の説明、frac は 0〜1 の進み具合
    (測れない段階では None)。呼び出しは 0.1 秒に 1 回程度に間引かれる。
    """
    global _progress_callback
    _progress_callback = callback


def progress_stage(label: str, lo: float = 0.0, hi: float = 1.0) -> None:
    """これからの計算の段階を設定する。以後の報告は [lo, hi] の範囲に割り当てられる。"""
    _progress_state.update(label=label, lo=lo, hi=hi, last=0.0)
    if _progress_callback is not None:
        _progress_callback(label, None if lo >= hi else lo)


def _report(frac: float) -> None:
    if _progress_callback is None:
        return
    now = time.monotonic()
    if now - _progress_state["last"] < 0.1:
        return
    _progress_state["last"] = now
    lo, hi = _progress_state["lo"], _progress_state["hi"]
    if lo >= hi:
        return
    frac = min(max(frac, 0.0), 1.0)
    _progress_callback(_progress_state["label"], lo + (hi - lo) * frac)


def _cubic(done: int, total: int) -> float:
    """1 回あたりの手間が (残り)^2 に比例するループの進み具合 (全体で total^3 / 3)。"""
    if total <= 0:
        return 1.0
    return 1.0 - ((total - done) / total) ** 3


class FunctionalRootError(FuncSqrtError):
    """関数的累乗根が (この方法で) 一意に定まらないときに送出される。"""


def principal_root(value, m: int) -> sp.Expr:
    """value の m 乗根のうち「自然な」ものを返す。

    * value > 0 なら正の実数根
    * value < 0 かつ m が奇数なら負の実数根
    * それ以外は sympy の主値 (複素数になることがある)
    """
    value = sp.sympify(value)
    if m == 1:
        return value
    if value.is_extended_negative and m % 2 == 1:
        return clean(-sp.root(-value, m))
    return clean(sp.root(value, m))


def _linear_factor(b1: sp.Expr, n: int, m: int) -> sp.Expr:
    """λ_n = Σ_{j=0}^{m-1} b1^j · b1^{n(m-1-j)}  (b_n の係数)。"""
    return clean(sum(b1**j * b1 ** (n * (m - 1 - j)) for j in range(m)))


def _is_zero(value: sp.Expr) -> bool:
    value = sp.sympify(value)
    if value.is_Rational:
        return value == 0
    return sp.simplify(value) == 0


def functional_root(
    a: Sequence,
    m: int = 2,
    *,
    multiplier=None,
    engine: str = "auto",
    spill_dir: Optional[str] = None,
    checkpoint: Optional[str] = None,
    block_size: Optional[int] = None,
    chunk_dir: Optional[str] = None,
    chunk_size: Optional[int] = None,
) -> Series:
    """f の関数的 m 乗根 g (g^[m] = f) のテイラー係数を返す。

    Parameters
    ----------
    a:
        f のテイラー係数 ``[a_0, a_1, ..., a_N]`` (a_0 = 0, a_1 ≠ 0)。
    m:
        何乗根か (2 なら関数的平方根)。
    multiplier:
        g'(0) = b_1 として使う値。省略時は :func:`principal_root` で a_1 の
        m 乗根を選ぶ。``multiplier**m == a_1`` を満たす必要がある。
        例えば f(x) = 4x + ... に対し ``multiplier=-2`` とすると
        g'(0) = -2 の枝の解が得られる。
    engine:
        ``"auto"`` (既定), ``"sympy"``, ``"flint"``, ``"flint_crt"``。
        FLINT バックエンドは有理数係数・``f'(0) = 1``・平方根・``g'(0) = 1``
        のときに使える。python-flint が無いときは ``auto`` が sympy に戻る。
    spill_dir:
        ``flint_crt`` が中間剰余を書き出すディレクトリ。省略時は一時ディレクトリ。
    checkpoint:
        再開用チェックポイントのパス。既存なら読み込んで続きから計算し、
        各ブロックのあと原子的に保存する。
    block_size:
        チェックポイントやチャンク出力のときのブロック幅。省略時は、
        チェックポイント利用中なら 1000。
    chunk_dir:
        係数を固定長の ``.txt`` チャンクとして書き出すディレクトリ。
    chunk_size:
        チャンク 1 個あたりの項数 (``chunk_dir`` 指定時の既定は 1000)。

    Returns
    -------
    g のテイラー係数 ``[0, b_1, ..., b_N]``。
    """
    if not isinstance(m, int) or m < 1:
        raise FuncSqrtError("invalid_order", f"m must be a positive integer (m={m!r})", m=m)
    a = to_series(a)
    N = len(a) - 1
    if N < 0:
        raise FuncSqrtError("no_coefficients", "no coefficients given")
    if not _is_zero(a[0]):
        raise FunctionalRootError(
            "nonzero_constant",
            "f(0) is not 0; only functions with a fixed point at x = 0 are supported",
        )
    b: Series = [sp.Integer(0)] * (N + 1)
    if N == 0:
        return b
    if _is_zero(a[1]):
        raise FunctionalRootError("zero_derivative", "f'(0) = 0 is not supported by this method")

    if multiplier is None:
        b1 = principal_root(a[1], m)
    else:
        b1 = clean(sp.sympify(multiplier))
        if not _is_zero(b1**m - a[1]):
            raise FuncSqrtError(
                "bad_multiplier",
                f"multiplier={b1} does not satisfy multiplier^{m} = f'(0) = {a[1]}",
                value=b1, m=m, a1=a[1],
            )
    b[1] = b1

    from .engines import compute_flint_sqrt, resolve_engine

    chosen = resolve_engine(
        engine, a, m, b1, multiplier=multiplier, explicit=(engine not in (None, "auto"))
    )

    def _oneshot(series: Sequence) -> Series:
        return _functional_root_compute(
            series, m, b1, chosen_engine=chosen, spill_dir=spill_dir
        )

    from .checkpoint import _wants_incremental, run_functional_root

    if _wants_incremental(checkpoint, block_size, chunk_dir):
        return run_functional_root(
            a,
            m,
            b1,
            multiplier=multiplier,
            engine=engine,
            spill_dir=spill_dir,
            checkpoint=checkpoint,
            block_size=block_size,
            chunk_dir=chunk_dir,
            chunk_size=chunk_size,
            chosen_engine=chosen,
            oneshot=_oneshot,
        )
    return _oneshot(a)


def _functional_root_compute(
    a: Sequence,
    m: int,
    b1,
    *,
    chosen_engine: str,
    spill_dir: Optional[str] = None,
) -> Series:
    """Compute a functional root with no checkpointing (historical one-shot path)."""
    from .engines import compute_flint_sqrt

    a = to_series(a)
    N = len(a) - 1
    b: Series = [sp.Integer(0)] * (N + 1)
    if N == 0:
        return b
    b[1] = b1
    if chosen_engine in ("flint", "flint_crt"):
        return compute_flint_sqrt(a, chosen_engine, spill_dir=spill_dir)

    fast = _fast_iterate(a, sp.Rational(1, m), b1)
    if fast is not None:
        return fast

    if all(sp.sympify(c).is_Rational for c in a):
        # 有理数係数なら代数体 Q(b_1) の要素のまま計算する (速く、式も膨らまない)
        algebraic = _root_in_number_field(a, m, b1)
        if algebraic is not None:
            return algebraic

    for n in range(2, N + 1):
        _report((n / N) ** 4)
        lam = _linear_factor(b1, n, m)
        if _is_zero(lam):
            raise FunctionalRootError(
                "not_unique",
                f"λ_{n} = 0 at n={n}, so b_{n} is not determined uniquely (g'(0) = {b1})",
                n=n, b1=b1,
            )
        # b_n = 0 のまま g^[m] を n 次まで計算し、x^n の係数を見る
        h = iterate(b[: n + 1], m, n)
        b[n] = clean((a[n] - h[n]) / lam)
    return b


def _root_in_number_field(a: Series, m: int, b1: sp.Expr) -> Series | None:
    """有理数係数の f について、Q(b_1) (b_1 が有理数なら Q) の中で高速に厳密計算する。

    sympy の汎用の式 (Expr) ではなく、代数体の要素 (QQ<b_1>) のまま演算するので、
    2^(1/3) のような無理数が出ても式が膨らまない。b_1 が代数的数でない場合は None。
    """
    try:
        K = sp.QQ if b1.is_Rational else sp.QQ.algebraic_field(b1)
    except (NotImplementedError, ValueError, sp.polys.polyerrors.PolynomialError):
        return None
    N = len(a) - 1
    A = [K.convert(sp.Rational(c)) for c in a]
    zero, one = K.zero, K.one
    t = K.from_sympy(b1)

    def mul(P, Q, L):
        R = [zero] * L
        for i, p in enumerate(P[:L]):
            if not p:
                continue
            for j, q in enumerate(Q[: L - i]):
                if q:
                    R[i + j] += p * q
        return R

    def compose(outer, inner, L):
        R = [zero] * L
        for k in range(min(len(outer), L) - 1, -1, -1):
            R = mul(R, inner, L)
            R[0] += outer[k]
        return R

    b = [zero] * (N + 1)
    b[1] = t
    for n in range(2, N + 1):
        _report((n / N) ** 4)
        lam = sum((t**j * t ** (n * (m - 1 - j)) for j in range(m)), zero)
        if not lam:
            raise FunctionalRootError(
                "not_unique",
                f"λ_{n} = 0 at n={n}, so b_{n} is not determined uniquely (g'(0) = {b1})",
                n=n, b1=b1,
            )
        # b_n = 0 のまま g^[m] を n 次まで計算し、x^n の係数を見る
        h = [zero, one] + [zero] * (n - 1)
        for _ in range(m):
            h = compose(b[: n + 1], h, n + 1)
        b[n] = (A[n] - h[n]) / lam
    return [sp.expand(K.to_sympy(c)) for c in b]


def _power_of(v, g, max_exp: int = 60):
    """v = r·g^e (r は有理数、1 ≤ e ≤ max_exp) と書けるなら (e, r)、書けなければ None。"""
    for e in range(1, max_exp + 1):
        r = sp.sympify(v) / g**e
        if r.is_Rational:
            return e, r
    return None


def _field_for(values, max_degree: int = 64):
    """values をすべて含む体 K (Q か代数体) と、K の要素に変換した値を返す。作れなければ (None, None)。

    無理数を「生成元の累乗の有理数倍」として表す (2^(1/3) = (2^(1/15))^5、√2 = (2^(1/4))^2 など)。
    生成元が 1 つなら Q(g)、2 つ以上なら原始元 θ を求め、各生成元の θ による表し方から
    体の要素を直接作る。sympy の体の同型の計算 (次数が大きいと非常に遅い) を使わないので速い。
    体の次数が max_degree を超えるときや、代数的数でないときは None (従来の方法で計算する)。
    """
    vals = [sp.sympify(v) for v in values]
    irrational = []
    for v in vals:
        if not v.is_Rational and all(v != w for w in irrational):
            irrational.append(v)
    try:
        if not irrational:
            return sp.QQ, [sp.QQ.from_sympy(v) for v in vals]
        degree = {v: sp.minimal_polynomial(v, polys=True).degree() for v in irrational}
        gens = []
        for v in sorted(irrational, key=lambda w: -degree[w]):
            if not any(_power_of(v, g) is not None for g in gens):
                gens.append(v)
        total = 1
        for g in gens:
            total *= degree[g]
        if total > max_degree:
            return None, None
        if len(gens) == 1:
            K = sp.QQ.algebraic_field(gens[0])
            G = [K.from_sympy(gens[0])]
        else:
            X = sp.Dummy("x")
            _, coeffs, reps = sp.primitive_element(gens, X, ex=True)
            theta = sum(c * g for c, g in zip(coeffs, gens))
            K = sp.QQ.algebraic_field(theta)
            ANP = type(K.one)
            G = [ANP([K.dom.convert(c) for c in rep], K.one.mod, K.dom) for rep in reps]
        conv = []
        for v in vals:
            if v.is_Rational:
                conv.append(K.from_sympy(v))
                continue
            for g, gk in zip(gens, G):
                pr = _power_of(v, g)
                if pr is not None:
                    e, r = pr
                    conv.append(K.from_sympy(r) * gk**e)
                    break
            else:
                return None, None
        return K, conv
    except Exception:  # 代数的数でない (pi など)、または変換できない
        return None, None


def _compose_K(outer, inner, N, K, rng=(0.0, 1.0)):
    """outer(inner(x)) を N 次まで (係数は K の要素、inner(0) = 0)。"""
    zero = K.zero
    R = [zero] * (N + 1)
    R[0] = outer[0]
    pw = inner[: N + 1] + [zero] * (N + 1 - len(inner[: N + 1]))
    for k in range(1, N + 1):
        _report(rng[0] + (rng[1] - rng[0]) * _cubic(k, N))
        if outer[k]:
            for n in range(k, N + 1):
                if pw[n]:
                    R[n] += outer[k] * pw[n]
        if k < N:
            new = [zero] * (N + 1)
            for i in range(k, N + 1):
                if pw[i]:
                    for j in range(1, N + 1 - i):
                        if inner[j]:
                            new[i + j] += pw[i] * inner[j]
            pw = new
    return R


def _unipotent_K(A, K, t, N, rng=(0.0, 1.0)):
    """f'(0) = 1 の f の t 回反復 (t は有理数) を計算量 N^3 で求める (係数は K の要素)。

    反復行列 M_{n,k} = [x^n] f^k を使うと、g∘f の係数は M·(g の係数) になるので、
    f の t 回反復の係数は M^t e_1 = Σ_l binom(t, l) (M − I)^l e_1 (e_1 は恒等写像 x)。
    M − I は狭義下三角 (冪零) なので、和は l = N − 1 で止まる。t = 1/m なら関数的 m 乗根、
    t = p/q なら、q 乗根を p 回合成しなくても分数回反復 f^[p/q] が直接求まる。
    """
    zero, one = K.zero, K.one
    # F[k][n] = [x^n] f^k  (k = 1..N)
    lo, hi = rng
    mid = (lo + hi) / 2
    F = [None, list(A)]
    for k in range(2, N + 1):
        _report(lo + (mid - lo) * _cubic(k, N))
        prev = F[k - 1]
        cur = [zero] * (N + 1)
        for n in range(k, N + 1):
            s = zero
            for i in range(1, n - k + 2):
                if A[i] and prev[n - i]:
                    s += A[i] * prev[n - i]
            cur[n] = s
        F.append(cur)
    tK = K.from_sympy(sp.Rational(t))
    v = [zero] * (N + 1)
    v[1] = one                             # (M − I)^0 e_1
    out = v[:]
    coef = one                             # binom(t, l)
    for l in range(1, N):
        _report(mid + (hi - mid) * _cubic(l, N))
        new = [zero] * (N + 1)             # v ← (M − I) v ;  (M v)_n = Σ_k F[k][n] v_k
        for n in range(l + 1, N + 1):
            s = zero
            for kk in range(l, n):
                if v[kk] and F[kk][n]:
                    s += F[kk][n] * v[kk]
            new[n] = s
        v = new
        coef = coef * (tK - K.from_sympy(sp.Integer(l - 1))) / K.from_sympy(sp.Integer(l))
        if not any(v):
            break
        for n in range(l + 1, N + 1):
            if v[n]:
                out[n] += coef * v[n]
    return out


def _commuting_K(A, K, b1, N, rng=(0.0, 1.0)):
    """f'(0) = a_1 が 1 の累乗根でないとき、f と入れ替え可能 (g∘f = f∘g) で g'(0) = b_1 の級数。

    a_1 が 1 の累乗根でなければ、この級数はただ 1 つに決まる。b_1 = a_1^t のとき、
    f の t 回反復もこの性質を持つので、一意性からこれが f^[t] になる
    (関数的 m 乗根なら t = 1/m。m 回合成して確かめる必要もない)。

    x^n の係数を比べると
        [x^n] g∘f = Σ_k b_k [x^n] f^k
        [x^n] f∘g = Σ_j a_j [x^n] g^j
    で、b_n が入るのは g∘f 側の b_n a_1^n と f∘g 側の a_1 b_n だけなので
        b_n (a_1^n - a_1) = Σ_{j≥2} a_j [x^n] g^j - Σ_{k<n} b_k [x^n] f^k
    となり、低次から順に求まる。a_1^n = a_1 となる n があれば None を返す。
    """
    zero, one = K.zero, K.one
    a1 = A[1]
    lo, hi = rng
    mid = (lo + hi) / 2
    F = [[zero] * (N + 1) for _ in range(N + 1)]   # F[k][n] = [x^n] f^k
    F[0][0] = one
    for k in range(1, N + 1):
        _report(lo + (mid - lo) * _cubic(k, N))
        prev, cur = F[k - 1], F[k]
        for n in range(k, N + 1):
            s = zero
            for i in range(1, n - k + 2):
                if A[i] and prev[n - i]:
                    s += A[i] * prev[n - i]
            cur[n] = s
    G = [[zero] * (N + 1) for _ in range(N + 1)]   # G[j][n] = [x^n] g^j (b が決まるたびに埋める)
    G[0][0] = one
    b = [zero] * (N + 1)
    b[1] = b1
    G[1][1] = b1
    a1_pow = a1
    for n in range(2, N + 1):
        _report(mid + (hi - mid) * (n / N) ** 3)
        a1_pow *= a1                       # a_1^n
        if a1_pow == a1:
            return None
        for j in range(2, n + 1):          # [x^n] g^j は b_1..b_{n-1} だけで決まる
            s = zero
            prev = G[j - 1]
            for i in range(1, n - j + 2):
                if b[i] and prev[n - i]:
                    s += b[i] * prev[n - i]
            G[j][n] = s
        rhs = zero
        for j in range(2, n + 1):
            if A[j] and G[j][n]:
                rhs += A[j] * G[j][n]
        for k in range(1, n):
            if b[k] and F[k][n]:
                rhs -= b[k] * F[k][n]
        b[n] = rhs / (a1_pow - a1)
        G[1][n] = b[n]
    return b


def _fast_iterate(a: Series, t, b1) -> Series | None:
    """f の t 回反復 (g'(0) = b1 の解) を速い方法で求める。使えない場合は None。

    * f'(0) = 1、b1 = 1        : 反復行列の方法 (_unipotent_K)
    * f'(0) = −1               : h = f∘f (h'(0) = 1) を使い、b1 = −1 なら f∘h^[(t−1)/2]、
                                 b1 = 1 なら h^[t/2]
    * f'(0) が 1 の累乗根でない : f と入れ替え可能な級数 (_commuting_K)

    係数がすべて有理数なら Q、√2 などを含むならそれを含む代数体の中で計算する。
    """
    N = len(a) - 1
    if N < 1 or not _is_zero(a[0]) or _is_zero(a[1]):
        return None
    K, conv = _field_for(list(a) + [b1])
    if K is None:
        return None
    A, B1 = conv[:-1], conv[-1]
    one = K.one
    a1 = A[1]
    t = sp.Rational(t)
    if a1 == one:
        if B1 != one:
            return None
        out = _unipotent_K(A, K, t, N)
    elif a1 == -one:
        h = _compose_K(A, A, N, K, rng=(0.0, 0.2))
        if B1 == -one:
            u = _unipotent_K(h, K, (t - 1) / 2, N, rng=(0.2, 0.8))
            out = _compose_K(A, u, N, K, rng=(0.8, 1.0))
        elif B1 == one:
            out = _unipotent_K(h, K, t / 2, N, rng=(0.2, 1.0))
        else:
            return None
    else:
        out = _commuting_K(A, K, B1, N)
        if out is None:
            return None
    return [sp.expand(K.to_sympy(c)) for c in out]


def unipotent_iterate(a: Series, t) -> Series:
    """f'(0) = 1 の f の t 回反復 (g'(0) = 1)。"""
    out = _fast_iterate(to_series(a), t, sp.Integer(1))
    if out is None:
        raise FuncSqrtError("unipotent_only", "only for f with f(0) = 0, f'(0) = 1 and algebraic coefficients")
    return out


def functional_sqrt(
    a: Sequence,
    *,
    multiplier=None,
    engine: str = "auto",
    spill_dir: Optional[str] = None,
    checkpoint: Optional[str] = None,
    block_size: Optional[int] = None,
    chunk_dir: Optional[str] = None,
    chunk_size: Optional[int] = None,
) -> Series:
    """関数的平方根 g∘g = f のテイラー係数 (``functional_root(a, 2)`` と同じ)。"""
    return functional_root(
        a,
        2,
        multiplier=multiplier,
        engine=engine,
        spill_dir=spill_dir,
        checkpoint=checkpoint,
        block_size=block_size,
        chunk_dir=chunk_dir,
        chunk_size=chunk_size,
    )


def fractional_iterate(
    a: Sequence,
    t,
    *,
    multiplier=None,
    engine: str = "auto",
    spill_dir: Optional[str] = None,
    checkpoint: Optional[str] = None,
    block_size: Optional[int] = None,
    chunk_dir: Optional[str] = None,
    chunk_size: Optional[int] = None,
) -> Series:
    """分数回反復 f^[t] (t = p/q) のテイラー係数を返す。

    f の関数的 q 乗根 g を求め、それを p 回合成する (p < 0 なら逆関数を使う)。
    t = 1/2 なら関数的平方根、t = -1 なら逆関数、t = 3/2 なら f∘(√f) になる。

    ``multiplier`` は q 乗根 g の g'(0) を指定する (:func:`functional_root` 参照)。
    ``engine`` と ``spill_dir`` は q 乗根の計算に渡される。
    ``checkpoint`` / ``block_size`` / ``chunk_dir`` / ``chunk_size`` は
    半反復 (t = 1/2) では関数的平方根の再開計算に渡り、それ以外の反復では
    最終結果の保存と再開に使う。
    """
    t = sp.Rational(sp.nsimplify(t, rational=True))
    p, q = int(t.p), int(t.q)
    a = to_series(a)
    N = len(a) - 1
    if N >= 1 and not _is_zero(a[0]):
        raise FunctionalRootError(
            "nonzero_constant",
            "f(0) is not 0; only functions with a fixed point at x = 0 are supported",
        )
    if N >= 1 and not _is_zero(a[1]):
        if q == 1:
            b1 = clean(sp.sympify(a[1]) ** p)
        else:
            r = principal_root(a[1], q) if multiplier is None else clean(sp.sympify(multiplier))
            if not _is_zero(r**q - a[1]):
                raise FuncSqrtError(
                    "bad_multiplier",
                    f"multiplier={r} does not satisfy multiplier^{q} = f'(0) = {a[1]}",
                    value=r, m=q, a1=a[1],
                )
            b1 = clean(r**p)
        # Half-iterates can use the FLINT square-root backends; other iterates
        # keep the original direct method.
        incremental = dict(
            checkpoint=checkpoint,
            block_size=block_size,
            chunk_dir=chunk_dir,
            chunk_size=chunk_size,
        )
        if q == 2 and p == 1:
            return functional_root(
                a, 2, multiplier=multiplier, engine=engine, spill_dir=spill_dir, **incremental
            )

        from .checkpoint import _wants_incremental, run_fractional_iterate

        def _oneshot_iterate(series: Sequence) -> Series:
            return fractional_iterate(
                series, t, multiplier=multiplier, engine=engine, spill_dir=spill_dir
            )

        if _wants_incremental(checkpoint, block_size, chunk_dir):
            return run_fractional_iterate(
                a,
                t,
                multiplier=multiplier,
                engine=engine,
                spill_dir=spill_dir,
                checkpoint=checkpoint,
                block_size=block_size,
                chunk_dir=chunk_dir,
                chunk_size=chunk_size,
                oneshot_iterate=_oneshot_iterate,
                b1=b1,
            )
        fast = _fast_iterate(a, t, b1)
        if fast is not None:
            return fast
    root = a if q == 1 else functional_root(
        a, q, multiplier=multiplier, engine=engine, spill_dir=spill_dir
    )
    return iterate(root, p, N)


def verify(a: Sequence, b: Sequence, m: int = 2) -> Series:
    """g^[m] - f の各係数 (誤差) を返す。すべて 0 なら g は正しい解。"""
    a = to_series(a)
    N = len(a) - 1
    composed = iterate(truncate(b, N), m, N)
    return [clean(sp.simplify(c - ai)) for c, ai in zip(composed, a)]
