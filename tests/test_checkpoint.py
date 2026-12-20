"""Checkpoint save/resume, mismatch detection, atomic writes, and chunk output."""

from __future__ import annotations

import os
import pickle

import pytest

from func_sqrt import from_expr, functional_sqrt, load_checkpoint
from func_sqrt.checkpoint import atomic_write_bytes, save_checkpoint
from func_sqrt.cli import main
from func_sqrt.errors import FuncSqrtError
from func_sqrt.flint_support import flint_available, flint_crt_available


ENGINES = ["sympy"]
if flint_available():
    ENGINES.append("flint")
if flint_crt_available():
    ENGINES.append("flint_crt")


def _oneshot(expr, n, engine):
    return functional_sqrt(from_expr(expr, n), engine=engine)


@pytest.mark.parametrize("engine", ENGINES)
def test_fresh_run_writes_checkpoint(tmp_path, engine):
    path = tmp_path / "checkpoint.pkl"
    a = from_expr("exp(x)-1", 16)
    got = functional_sqrt(a, engine=engine, checkpoint=str(path), block_size=4)
    assert path.is_file()
    ckpt = load_checkpoint(str(path))
    assert ckpt["n"] == 16
    assert ckpt["kind"] == "root"
    assert ckpt["order"] == 2
    assert ckpt["g"] == got
    raw = pickle.loads(path.read_bytes())
    assert raw["version"] == 1
    assert isinstance(raw["n"], int)
    assert isinstance(raw["g"][2], tuple)
    leftovers = [p.name for p in tmp_path.iterdir() if p.name.endswith(".tmp")]
    assert leftovers == []


@pytest.mark.parametrize("engine", ENGINES)
def test_resume_to_higher_degree_matches_oneshot(tmp_path, engine):
    path = tmp_path / "checkpoint.pkl"
    first = functional_sqrt(
        from_expr("exp(x)-1", 12),
        engine=engine,
        checkpoint=str(path),
        block_size=4,
    )
    assert first == _oneshot("exp(x)-1", 12, engine)
    resumed = functional_sqrt(
        from_expr("exp(x)-1", 24),
        engine=engine,
        checkpoint=str(path),
        block_size=4,
    )
    exact = _oneshot("exp(x)-1", 24, engine)
    assert resumed == exact
    assert load_checkpoint(str(path))["n"] == 24


@pytest.mark.parametrize("engine", ENGINES)
def test_resume_when_already_at_or_beyond_target(tmp_path, engine, monkeypatch):
    path = tmp_path / "checkpoint.pkl"
    full = functional_sqrt(
        from_expr("sinh(x)", 18),
        engine=engine,
        checkpoint=str(path),
        block_size=5,
    )
    expected_prefix = _oneshot("sinh(x)", 11, engine)

    def boom(*_a, **_k):
        raise AssertionError("should not recompute when checkpoint already covers N")

    monkeypatch.setattr("func_sqrt.engines.compute_flint_sqrt", boom)
    monkeypatch.setattr("func_sqrt.checkpoint._continue_sympy_root", boom)
    monkeypatch.setattr("func_sqrt.core._functional_root_compute", boom)

    same = functional_sqrt(
        from_expr("sinh(x)", 18),
        engine=engine,
        checkpoint=str(path),
        block_size=5,
    )
    prefix = functional_sqrt(
        from_expr("sinh(x)", 11),
        engine=engine,
        checkpoint=str(path),
        block_size=5,
    )
    assert same == full
    assert prefix == full[:12]
    assert prefix == expected_prefix


@pytest.mark.parametrize("engine", ENGINES)
def test_checkpoint_mismatch_function(tmp_path, engine):
    path = tmp_path / "checkpoint.pkl"
    functional_sqrt(
        from_expr("exp(x)-1", 10),
        engine=engine,
        checkpoint=str(path),
        block_size=4,
    )
    with pytest.raises(FuncSqrtError, match="do not match"):
        functional_sqrt(
            from_expr("sinh(x)", 10),
            engine=engine,
            checkpoint=str(path),
        )


def test_checkpoint_mismatch_order(tmp_path):
    path = tmp_path / "checkpoint.pkl"
    functional_sqrt(
        from_expr("exp(x)-1", 8),
        engine="sympy",
        checkpoint=str(path),
    )
    from func_sqrt import functional_root

    with pytest.raises(FuncSqrtError, match="order"):
        functional_root(
            from_expr("exp(x)-1", 8),
            3,
            engine="sympy",
            checkpoint=str(path),
        )


def test_atomic_write_preserves_previous_checkpoint(tmp_path, monkeypatch):
    path = tmp_path / "checkpoint.pkl"
    a = from_expr("exp(x)-1", 8)
    g = functional_sqrt(a, engine="sympy")
    save_checkpoint(str(path), f=a, g=g, n=8, b1=1, engine="sympy")
    original = path.read_bytes()

    def boom(_src, _dst):
        raise OSError("simulated crash before replace")

    monkeypatch.setattr(os, "replace", boom)
    with pytest.raises(OSError, match="simulated crash"):
        save_checkpoint(str(path), f=a, g=g + [0], n=9, b1=1, engine="sympy")
    assert path.read_bytes() == original
    loaded = load_checkpoint(str(path))
    assert loaded["n"] == 8
    assert loaded["g"] == g


def test_atomic_write_bytes_replace(tmp_path):
    path = tmp_path / "data.bin"
    atomic_write_bytes(str(path), b"abc")
    atomic_write_bytes(str(path), b"xyz")
    assert path.read_bytes() == b"xyz"
    assert not (tmp_path / "data.bin.tmp").exists()


@pytest.mark.parametrize("engine", ENGINES)
def test_chunk_output_and_idempotent_resume(tmp_path, engine):
    chunk_dir = tmp_path / "chunks"
    path = tmp_path / "checkpoint.pkl"
    g = functional_sqrt(
        from_expr("exp(x)-1", 10),
        engine=engine,
        checkpoint=str(path),
        block_size=3,
        chunk_dir=str(chunk_dir),
        chunk_size=4,
    )
    names = sorted(p.name for p in chunk_dir.iterdir())
    assert names == ["g_000001_000004.txt", "g_000005_000008.txt", "g_000009_000010.txt"]
    lines = []
    for name in names:
        text = (chunk_dir / name).read_text(encoding="utf-8")
        lines.extend([ln for ln in text.splitlines() if ln.strip()])
    assert lines == [str(c) for c in g[1:]]

    before = {p.name: (p.read_bytes(), p.stat().st_mtime_ns) for p in chunk_dir.iterdir()}
    functional_sqrt(
        from_expr("exp(x)-1", 10),
        engine=engine,
        checkpoint=str(path),
        block_size=3,
        chunk_dir=str(chunk_dir),
        chunk_size=4,
    )
    after = {p.name: (p.read_bytes(), p.stat().st_mtime_ns) for p in chunk_dir.iterdir()}
    assert after.keys() == before.keys()
    for name in before:
        assert after[name][0] == before[name][0]


def test_chunk_resume_extends_and_skips_complete_files(tmp_path):
    chunk_dir = tmp_path / "chunks"
    path = tmp_path / "checkpoint.pkl"
    functional_sqrt(
        from_expr("sinh(x)", 6),
        engine="sympy",
        checkpoint=str(path),
        block_size=2,
        chunk_dir=str(chunk_dir),
        chunk_size=4,
    )
    first = chunk_dir / "g_000001_000004.txt"
    stamp = first.stat().st_mtime_ns
    payload = first.read_bytes()
    g = functional_sqrt(
        from_expr("sinh(x)", 10),
        engine="sympy",
        checkpoint=str(path),
        block_size=2,
        chunk_dir=str(chunk_dir),
        chunk_size=4,
    )
    assert first.read_bytes() == payload
    assert first.stat().st_mtime_ns == stamp
    names = sorted(p.name for p in chunk_dir.iterdir())
    assert "g_000005_000008.txt" in names
    assert "g_000009_000010.txt" in names
    assert "g_000005_000006.txt" not in names
    assert g == _oneshot("sinh(x)", 10, "sympy")


def test_cli_checkpoint_and_none_format(tmp_path, capsys):
    path = tmp_path / "checkpoint.pkl"
    chunks = tmp_path / "chunks"
    assert main([
        "exp(x)-1", "-n", "8", "--engine", "sympy",
        "--checkpoint", str(path), "--block-size", "3",
        "--chunk-dir", str(chunks), "--chunk-size", "4",
        "-f", "none",
    ]) == 0
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "n=8" in captured.err
    assert path.is_file()
    assert (chunks / "g_000001_000004.txt").is_file()

    assert main([
        "exp(x)-1", "-n", "12", "--engine", "sympy",
        "--checkpoint", str(path),
        "-f", "series",
    ]) == 0
    out = capsys.readouterr().out.strip()
    exact = _oneshot("exp(x)-1", 12, "sympy")
    from func_sqrt import format_series
    assert out == format_series(exact)


def test_cli_without_checkpoint_unchanged(capsys):
    assert main(["sinh(x)", "-n", "11", "-f", "series"]) == 0
    assert "O(x^12)" in capsys.readouterr().out
