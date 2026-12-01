"""func_sqrt のエラー。

メッセージは英語。code (短い識別子) と params (メッセージに埋め込んだ値) を持つので、
ウェブページなどでは code を見て別の言語で表示できる。
"""

from __future__ import annotations


class FuncSqrtError(ValueError):
    """func_sqrt が出すエラーの基底クラス (ValueError の一種)。"""

    def __init__(self, code: str, message: str, **params) -> None:
        super().__init__(message)
        self.code = code
        self.params = {k: str(v) for k, v in params.items()}
