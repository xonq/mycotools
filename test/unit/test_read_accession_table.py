#! /usr/bin/env python3
"""Downloader input inference (`dbtools.read_accession_table`): an MTDB is
recognized with or without its `--headers` row, so `mtdb extract ... > x.mtdb`
feeds `mycotools download jgi/ncbi` directly, and each downloader keeps only its
own source's genomes."""
from pathlib import Path

import pytest

from mycotools.lib import mtdb_sql
from mycotools.lib.dbtools import mtdb, read_accession_table


@pytest.fixture
def ust_rows(ust_mtdb):
    return [l.split("\t") for l in Path(ust_mtdb).read_text().splitlines() if l.strip()]


@pytest.fixture
def headerless(tmp_path, ust_mtdb):
    path = tmp_path / "ust.mtdb"
    path.write_text(Path(ust_mtdb).read_text())
    return path


@pytest.fixture
def headed(tmp_path, ust_mtdb):
    path = tmp_path / "ust_headers.mtdb"
    path.write_text("#" + "\t".join(mtdb.columns) + "\n" + Path(ust_mtdb).read_text())
    return path


def _expected(rows, source):
    return [r[8] for r in rows if r[6] == source]


@pytest.mark.parametrize("which", ["headerless", "headed"])
@pytest.mark.parametrize("source", ["jgi", "ncbi"])
def test_mtdb_uses_assembly_acc_and_filters_source(request, ust_rows, which, source):
    path = request.getfixturevalue(which)
    df, column, kind = read_accession_table(str(path), source=source)
    assert kind == "mtdb"
    assert column == "assembly_acc"  # not the leading `ome` column
    assert list(df[column]) == _expected(ust_rows, source)
    assert set(df["source"]) == {source}


def test_mtdb_without_source_keeps_all(headerless, ust_rows):
    df, column, _ = read_accession_table(str(headerless))
    assert len(df) == len(ust_rows)


def test_mtdb_text_is_kept_verbatim(headerless):
    df, _, _ = read_accession_table(str(headerless))
    row = df[df["ome"] == "acaing1"].iloc[0]
    assert row["published"] == '"Kijpornyongpan T et al.,2018"'  # quotes kept
    assert row["taxonomy"].startswith('{"clade": "Opisthokonta"')  # JSON text
    assert row["fna"] == ""  # trailing blank fields are "", not NaN


def test_sqlite_mtdb(tmp_path, headerless, ust_rows):
    path = str(tmp_path / "mtdb.db")
    mtdb(str(headerless), add_paths=False).to_sql(path)
    assert mtdb_sql.is_sqlite(path)
    df, column, kind = read_accession_table(path, source="ncbi")
    assert (kind, column) == ("mtdb", "assembly_acc")
    assert sorted(df[column]) == sorted(_expected(ust_rows, "ncbi"))
    assert isinstance(df["taxonomy"].iloc[0], str)


def test_plain_list(tmp_path):
    path = tmp_path / "accs.txt"
    path.write_text("GCA_000001\nGCA_000002\n")
    df, column, kind = read_accession_table(str(path), source="ncbi")
    assert (kind, column) == ("list", 0)
    assert list(df[column]) == ["GCA_000001", "GCA_000002"]


@pytest.mark.parametrize("header", ["assembly_acc", "Assembly Accession", "#assembly_acc"])
def test_headed_table(tmp_path, header):
    path = tmp_path / "table.tsv"
    path.write_text(f"name\t{header}\nfoo\tGCA_1\nbar\tGCA_2\n")
    df, column, kind = read_accession_table(str(path))
    assert (kind, column) == ("table", "assembly_acc")
    assert list(df[column]) == ["GCA_1", "GCA_2"]


def test_column_by_position_and_name(tmp_path):
    path = tmp_path / "two.tsv"
    path.write_text("x1\tSAMN1\nx2\tSAMN2\n")
    df, column, kind = read_accession_table(str(path), column="1")
    assert (kind, column) == ("list", 1)
    assert list(df[column]) == ["SAMN1", "SAMN2"]

    named = tmp_path / "named.tsv"
    named.write_text("id\tbiosample\nx1\tSAMN1\n")
    df, column, kind = read_accession_table(str(named), column="biosample")
    assert (kind, column) == ("table", "biosample")


def test_ambiguous_or_missing_column_errors(tmp_path):
    path = tmp_path / "two.tsv"
    path.write_text("x1\tSAMN1\n")
    with pytest.raises(ValueError, match="-c"):
        read_accession_table(str(path))
    with pytest.raises(ValueError, match="column 5"):
        read_accession_table(str(path), column=5)
    with pytest.raises(ValueError, match="no column"):
        read_accession_table(str(path), column="biosample")


def test_download_jgi_cli_accepts_headerless_mtdb(monkeypatch, headerless, ust_rows):
    """`mtdb extract ... > x.mtdb` then `mycotools download jgi -i x.mtdb`
    used to download nothing (no assembly_acc header)."""
    from mycotools.download import jgi

    seen = {}

    def fake_main(df, *args, ome_col=None, **kwargs):
        seen["accs"] = list(df[ome_col])
        return df, set()

    monkeypatch.setattr(jgi, "main", fake_main)
    monkeypatch.setattr(
        "sys.argv", ["jgi", "-i", str(headerless), "-a", "-g", "--token", "x"]
    )
    with pytest.raises(SystemExit) as exit_info:
        jgi.cli()
    assert not exit_info.value.code
    assert seen["accs"] == _expected(ust_rows, "jgi")
    assert Path(str(headerless) + ".predb.tsv").is_file()


def test_download_ncbi_cli_accepts_headerless_mtdb(monkeypatch, tmp_path, headerless, ust_rows):
    """The NCBI downloader used to query an MTDB's `ome` codes (column 0)."""
    from mycotools.download import ncbi

    seen = {}

    def fake_main(**kwargs):
        df = kwargs["ncbi_df"]
        seen.update(accs=list(df[kwargs["column"]]), ncbi_column=kwargs["ncbi_column"])
        return df, []

    monkeypatch.setattr(ncbi, "main", fake_main)
    monkeypatch.setattr(ncbi, "find_execs", lambda *a, **k: [])
    monkeypatch.setattr(ncbi, "login_check", lambda *a, **k: ("", ""))
    out = tmp_path / "out"
    monkeypatch.setattr(
        "sys.argv", ["ncbi", "-i", str(headerless), "-a", "-o", str(out)]
    )
    try:
        ncbi.cli()
    except SystemExit as exit_info:
        assert not exit_info.code
    assert seen["accs"] == _expected(ust_rows, "ncbi")
    assert seen["ncbi_column"] == "assembly"
