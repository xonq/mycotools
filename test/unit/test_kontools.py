"""Unit tests for path helpers in mycotools.lib.kontools."""

from mycotools.lib.kontools import format_path


def test_force_dir_relative_path_is_absolute(monkeypatch, tmp_path):
    """`force_dir` paths (e.g. `mtdb update --init <DIR>`) are persisted into
    the user config, so they must be absolute, not cwd-relative."""
    monkeypatch.chdir(tmp_path)
    assert format_path("newdb", force_dir=True) == f"{tmp_path}/newdb/"
    assert format_path("./newdb", force_dir=True) == f"{tmp_path}/newdb/"


def test_trailing_parent_collapses_for_missing_dir(tmp_path):
    """`$MYCODB/..` must resolve even when the linked MTDB no longer exists."""
    missing = tmp_path / "gone" / "mtdb"
    assert format_path(f"{missing}/..") == f"{tmp_path}/gone/"


def test_trailing_parent_collapses_for_existing_dir(tmp_path):
    (tmp_path / "db" / "mtdb").mkdir(parents=True)
    assert format_path(f"{tmp_path}/db/mtdb/..") == f"{tmp_path}/db/"
