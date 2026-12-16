#! /usr/bin/env python3
"""The `published` field: `0` is the stored form of a use-restricted genome, and
0/None/blank (plus NaN/False, the shapes a missing value takes in pandas and
Python) all read as unpublished. Every writer stores them as `0`."""
import pytest

from mycotools.lib import mtdb_sql
from mycotools.lib.dbtools import is_published, mtdb, normalize_published
from mycotools.mtdb.predb import _published_value

UNPUBLISHED_VALUES = ["0", 0, "", None, "None", "none", " NONE ", "nan",
                      float("nan"), False, "False"]
PUBLISHED_VALUES = ["Kijpornyongpan T et al.,2018", "2019/10/30", "1", 1, True]


@pytest.mark.parametrize("value", UNPUBLISHED_VALUES)
def test_unpublished_values(value):
    assert not is_published(value)
    assert normalize_published(value) == "0"


@pytest.mark.parametrize("value", PUBLISHED_VALUES)
def test_published_values(value):
    assert is_published(value)


def test_normalize_keeps_citations_and_maps_true_to_1():
    assert normalize_published("Rabe F et al.,2016") == "Rabe F et al.,2016"
    assert normalize_published(True) == "1"
    assert normalize_published(1) == "1"


def _row(ome, published):
    return (f"{ome}\tUstilago\tmaydis\tX\t{{}}\tv1\tncbi\t\tGCA_{ome}\t"
            f"20240101\t{published}\t/abs/{ome}.fna\t/abs/{ome}.faa\t/abs/{ome}.gff3")


@pytest.fixture
def mixed_db():
    values = {"pub1": "Rabe F et al.,2016", "pub2": "2019/10/30", "pub3": "1",
              "res1": "0", "res2": "None", "res3": "", "res4": "nan",
              "res5": "False"}
    return mtdb.from_string("\n".join(_row(o, v) for o, v in values.items()))


def test_flat_read_normalizes_unpublished(mixed_db):
    rows = mixed_db.set_index("ome")
    for ome in ("res1", "res2", "res3", "res4", "res5"):
        assert rows[ome]["published"] == "0"
    assert rows["pub1"]["published"] == "Rabe F et al.,2016"


def test_extract_pub_drops_every_unpublished_form(mixed_db):
    assert set(mixed_db.set_index("ome").extract_pub()) == {"pub1", "pub2", "pub3"}


def test_flat_export_stores_zero(tmp_path, mixed_db):
    out = tmp_path / "out.mtdb"
    db = mixed_db.set_index("ome")
    db["res1"]["published"] = False  # e.g. a restricted predb row
    db["res3"]["published"] = None
    db.reset_index().df2db(str(out))
    published = {l.split("\t")[0]: l.split("\t")[10]
                 for l in out.read_text().splitlines() if not l.startswith("#")}
    assert {published[o] for o in ("res1", "res2", "res3", "res4", "res5")} == {"0"}


@pytest.mark.parametrize("value", [False, None, "", "None", "nan", 0])
def test_sqlite_writers_store_zero(tmp_path, mixed_db, value):
    path = str(tmp_path / "mtdb.db")
    mixed_db.to_sql(path)
    row = mixed_db.set_index("ome")["pub1"]
    mtdb_sql.upsert_rows(path, [dict(row, ome="new1", published=value)])
    conn = mtdb_sql.connect(path)
    try:
        stored = dict(conn.execute("SELECT ome, published FROM genome").fetchall())
    finally:
        conn.close()
    assert stored["new1"] == "0"
    assert {stored[o] for o in ("res1", "res2", "res3", "res4", "res5")} == {"0"}
    assert stored["pub1"] == "Rabe F et al.,2016"


def test_legacy_blank_in_sqlite_reads_as_zero(tmp_path, mixed_db):
    path = str(tmp_path / "mtdb.db")
    mixed_db.to_sql(path)
    conn = mtdb_sql.connect(path, read_only=False)
    conn.execute("UPDATE genome SET published = '' WHERE ome = 'res1'")
    conn.commit()
    conn.close()
    db = mtdb(path, add_paths=False).set_index("ome")
    assert db["res1"]["published"] == "0"
    assert "res1" not in set(db.extract_pub())


@pytest.mark.parametrize(
    "published, restriction, expected",
    [
        ("Rabe F et al.,2016", None, "Rabe F et al.,2016"),
        ("Rabe F et al.,2016", False, "Rabe F et al.,2016"),
        ("Rabe F et al.,2016", True, "0"),  # explicit restriction wins
        ("", False, 1),                    # unrestricted, no citation
        ("", None, "0"),                   # neither stated: restricted
        ("0", None, "0"),
        ("None", False, 1),
        ("", True, "0"),
    ],
)
def test_predb_published_value(published, restriction, expected):
    assert _published_value(published, restriction) == expected
