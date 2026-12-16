#! /usr/bin/env python3
"""Regression tests for MTDB library bugs: per-column path expansion, pandas
round trips, lineage upserts, `published` coercion, the TaxID loop, primary DB
discovery, credential-file permissions and config-file targeting."""
import json
import os
import stat
import sys
import types

import pandas as pd
import pytest

from mycotools.lib import dbtools, mtdb_sql
from mycotools.lib.dbtools import mtdb, read_accession_table

FNA, FAA, GFF3 = (
    "/tmp/mtdb_unittest_fna/",
    "/tmp/mtdb_unittest_faa/",
    "/tmp/mtdb_unittest_gff3/",
)


def _row(ome, species="maydis", fna="", faa="", gff3="", tax="{}"):
    return (
        f"{ome}\tUstilago\t{species}\tX\t{tax}\tv1\tncbi\t\tGCA_{ome}\t"
        f"20240101\t1\t{fna}\t{faa}\t{gff3}"
    )


def test_flat_reader_expands_each_path_column(tmp_path):
    flat = tmp_path / "db.mtdb"
    flat.write_text(
        "\n".join(
            [
                _row("ustmay1", fna="/custom/ustmay1.fna"),
                _row("ustmay2", faa="/custom/ustmay2.faa", gff3="/custom/ustmay2.gff3"),
            ]
        )
        + "\n"
    )
    rows = mtdb(str(flat)).set_index("ome")
    assert rows["ustmay1"]["fna"] == "/custom/ustmay1.fna"
    assert rows["ustmay1"]["faa"] == FAA + "ustmay1.faa"
    assert rows["ustmay1"]["gff3"] == GFF3 + "ustmay1.gff3"
    assert rows["ustmay2"]["fna"] == FNA + "ustmay2.fna"
    assert rows["ustmay2"]["faa"] == "/custom/ustmay2.faa"
    assert rows["ustmay2"]["gff3"] == "/custom/ustmay2.gff3"


def test_flat_round_trip_keeps_mixed_paths(tmp_path):
    db = mtdb.from_string(_row("ustmay1", fna="/custom/ustmay1.fna"))
    out = tmp_path / "out.mtdb"
    db.df2db(str(out))
    again = mtdb(str(out)).set_index("ome")["ustmay1"]
    assert again["fna"] == "/custom/ustmay1.fna"
    assert again["faa"] == FAA + "ustmay1.faa"
    assert again["gff3"] == GFF3 + "ustmay1.gff3"


def test_pd2mtdb_fills_default_paths():
    df = pd.DataFrame({c: [""] for c in mtdb.columns})
    df.loc[0, "ome"] = "ustmay1"
    df.loc[0, "faa"] = "/custom/ustmay1.faa"
    db = mtdb.pd2mtdb(df)
    assert db["fna"] == [FNA + "ustmay1.fna"]
    assert db["faa"] == ["/custom/ustmay1.faa"]
    assert db["gff3"] == [GFF3 + "ustmay1.gff3"]


def test_blank_species_reads_the_same_from_flat_and_sqlite(tmp_path):
    flat = mtdb.from_string(_row("ustmay1", species=""))
    assert flat["taxonomy"][0]["species"] == "Ustilago"
    path = str(tmp_path / "mtdb.db")
    flat.to_sql(path)
    assert mtdb(path)["taxonomy"][0]["species"] == "Ustilago"


def test_upsert_blank_lineage_keeps_genus_lineage(tmp_path):
    tax = json.dumps({"kingdom": "Fungi", "phylum": "Basidiomycota"})
    db = mtdb.from_string(_row("ustmay1", tax=tax))
    path = str(tmp_path / "mtdb.db")
    db.to_sql(path)
    blank = dict(db.set_index("ome")["ustmay1"], ome="ustmay2")
    blank["assembly_acc"] = "GCA_ustmay2"
    blank["taxonomy"] = mtdb.read_tax("{}")
    mtdb_sql.upsert_rows(path, [blank])
    rows = mtdb(path).set_index("ome")
    assert rows["ustmay1"]["taxonomy"]["kingdom"] == "Fungi"
    assert rows["ustmay2"]["taxonomy"]["phylum"] == "Basidiomycota"


@pytest.mark.parametrize("value", [0.0, "0.0", "0.00", pd.NA, "<NA>", float("nan")])
def test_float_zero_and_na_are_unpublished(value):
    assert not mtdb_sql.is_published(value)
    assert mtdb_sql.normalize_published(value) == "0"


@pytest.mark.parametrize("value", ["2019", 1.0, "Rabe F et al.,2016"])
def test_nonzero_values_stay_published(value):
    assert mtdb_sql.is_published(value)


def test_taxonomy_tries_every_taxid(monkeypatch):
    lineages = {
        "1": [{"Rank": "kingdom", "ScientificName": "Metazoa"}],
        "2": [
            {"Rank": "kingdom", "ScientificName": "Fungi"},
            {"Rank": "phylum", "ScientificName": "Basidiomycota"},
        ],
        "3": [{"Rank": "kingdom", "ScientificName": "Viridiplantae"}],
    }
    fetched = []

    def esearch(db, term):
        return "search"

    def efetch(db, id, remode):
        fetched.append(id)
        return id

    def read(handle):
        if handle == "search":
            return {"IdList": ["1", "2", "3"]}
        return [{"LineageEx": lineages[handle]}]

    monkeypatch.setattr(
        dbtools, "Entrez", types.SimpleNamespace(esearch=esearch, efetch=efetch, read=read)
    )
    monkeypatch.setattr(dbtools.time, "sleep", lambda s: None)
    tax, _ = dbtools.query_ncbi4taxonomy("Ustilago", "key", "fungi", "kingdom")
    assert tax == {"kingdom": "Fungi", "phylum": "Basidiomycota"}
    assert fetched == ["1", "2"]  # stops at the first fungal match


def test_primary_db_skips_non_date_names(tmp_path, monkeypatch):
    for name in ("1.mtdb", "20241399.mtdb", "20240101.mtdb"):
        (tmp_path / name).write_text("")
    monkeypatch.setenv("MYCODB", str(tmp_path) + "/")
    assert dbtools.primary_db().endswith("20240101.mtdb")


def test_store_login_tightens_existing_file(tmp_path):
    path = tmp_path / "creds.json"
    path.write_text("{}")
    os.chmod(path, 0o644)
    modes = []
    real_fdopen = os.fdopen

    def spy(fd, *args, **kwargs):
        modes.append(stat.S_IMODE(os.fstat(fd).st_mode))
        return real_fdopen(fd, *args, **kwargs)

    os.fdopen = spy
    try:
        dbtools.store_login("k", "t", info_path=str(path), encrypted_path=str(tmp_path / "x"))
    finally:
        os.fdopen = real_fdopen
    assert modes == [0o600]  # already private when the token is written


def test_disconnect_reads_given_config(tmp_path):
    custom = tmp_path / "config.json"
    custom.write_text(json.dumps({"active": "/db/", "log": {}, "/db/": {"MYCODB": "x"}}))
    dbtools.mtdb_disconnect(str(custom))
    data = json.loads(custom.read_text())
    assert data["active"] is False
    assert data["/db/"] == {"MYCODB": "x"}


@pytest.mark.parametrize("header", ["Organism\tAccession", "#name\tacc"])
def test_positional_column_skips_header_row(tmp_path, header):
    path = tmp_path / "tab.tsv"
    path.write_text(f"{header}\nUstilago maydis\tGCA_1.1\n")
    df, column, kind = read_accession_table(str(path), column="1")
    assert list(df[column]) == ["GCA_1.1"]


def test_login_check_bad_password_exits_cleanly(tmp_path, monkeypatch):
    try:
        import cryptography.fernet  # noqa: F401
    except ImportError as err:  # missing, or a broken mixed-version install
        pytest.skip(f"cryptography unavailable: {err}")
    key = tmp_path / "mtdb_key"
    key.write_bytes(b"not-a-valid-token")
    monkeypatch.setattr(sys, "stdin", types.SimpleNamespace(
        isatty=lambda: False, readline=lambda: "wrong\n"
    ))
    with pytest.raises(SystemExit) as exc:
        dbtools.login_check(info_path=str(key))
    assert exc.value.code == 8
