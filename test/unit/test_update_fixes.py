#! /usr/bin/env python3
"""Regression tests for `mtdb update` defects found in review: empty-MTDB
truthiness, the init-time use-restriction opt-in, the taxonomy reset, ome and
version ordering in the redundancy check, accession overlap when adding, the
NCBI genome report download, and the pandas-2 DataFrame.append removals."""
import pandas as pd
import pytest

from mycotools.lib.dbtools import db2df, mtdb
from mycotools.mtdb import update as u
from mycotools.utils import jgi2db


def _rows(db, n):
    return mtdb({k: list(v[:n]) for k, v in db2df(db).to_dict(orient="list").items()})


# --- empty MTDB truthiness ---------------------------------------------------


def test_has_rows_sees_through_empty_mtdb_column_keys():
    assert mtdb()  # the trap: an empty unindexed MTDB is a non-empty dict
    assert not u.has_rows(mtdb())
    assert not u.has_rows(None)
    assert not u.has_rows(mtdb({}, index="ome"))


def test_combine_updates_is_unindexed_and_assimilates(ust_mtdb):
    full = _rows(str(ust_mtdb), 3)
    jgi = mtdb({k: v[:1] for k, v in full.items()})
    ncbi = mtdb({k: v[1:] for k, v in full.items()})

    # one side empty: still an MTDB assimilate_tax can work on
    only = u.combine_updates(mtdb(), ncbi)
    assert only.index is None and len(only["ome"]) == 2
    both = u.combine_updates(jgi, ncbi)
    assert sorted(both["ome"]) == sorted(full["ome"])
    both.assimilate_tax({g: {"kingdom": "Fungi"} for g in both["genus"]})
    assert u.combine_updates(mtdb(), None) is None


# --- --nonpublished at initialization ----------------------------------------


def test_validate_t_and_c_accepts_a_stored_bool():
    assert u.validate_t_and_c({"nonpublished": True}) == "yes"
    assert u.validate_t_and_c({"nonpublished": "yes"}) == "yes"
    assert u.validate_t_and_c({"nonpublished": False}) is False


def test_init_nonpublished_prompts_for_the_terms(monkeypatch):
    monkeypatch.setattr("builtins.input", lambda *a, **k: "y")
    assert u.parse_nonpublished("fungi", True, None) == "yes"
    monkeypatch.setattr("builtins.input", lambda *a, **k: "n")
    with pytest.raises(SystemExit):
        u.parse_nonpublished("fungi", True, None)


# --- taxonomy reset ----------------------------------------------------------


def test_taxonomy_update_accepts_the_loaded_dataframe(ust_mtdb, tmp_path, monkeypatch):
    df = db2df(str(ust_mtdb))
    monkeypatch.setattr(
        u,
        "gather_taxonomy",
        lambda db, **k: {g: {"kingdom": "Fungi", "phylum": "X"} for g in db["genus"]},
    )
    out = u.taxonomy_update(df, f"{tmp_path}/", "20260101", {}, None)
    assert isinstance(out, mtdb) and out.index is None
    assert all(t == {"kingdom": "Fungi", "phylum": "X"} for t in out["taxonomy"])


# --- internal redundancy check -----------------------------------------------


def test_redundancy_check_orders_omes_and_versions_numerically(ust_mtdb):
    df = db2df(str(ust_mtdb))
    ncbi = df[df["source"] == "ncbi"].iloc[0].copy()
    jgi = df[df["source"] == "jgi"].iloc[0].copy()

    # same accession & version: the larger ome *number* is kept
    n9, n10 = ncbi.copy(), ncbi.copy()
    n9["ome"], n10["ome"] = "dupome9", "dupome10"
    n9["assembly_acc"] = n10["assembly_acc"] = "GCA_999999999.1"
    # same portal: v2.1 outranks v2.0 (int(float()) made them equal)
    j20, j21 = jgi.copy(), jgi.copy()
    j20["ome"], j21["ome"] = "dupjgi2", "dupjgi1"
    j20["assembly_acc"] = j21["assembly_acc"] = "Dupjgi1"
    j20["version"], j21["version"] = "v2.0", "v2.1"

    out = u.internal_redundancy_check(
        pd.concat([df, pd.DataFrame([n9, n10, j20, j21])], ignore_index=True)
    )
    kept = set(out["ome"])
    assert "dupome10" in kept and "dupome9" not in kept
    assert "dupjgi1" in kept and "dupjgi2" not in kept


# --- mtdb update -a overlap --------------------------------------------------


def _add_case(ust_mtdb):
    orig = _rows(str(ust_mtdb), 3)
    add = mtdb({k: list(v[:1]) for k, v in orig.items()})
    add["ome"] = ["newome1"]  # same accession as orig's first genome, new ome
    return orig, add


def test_check_add_mtdb_overwrites_by_accession(ust_mtdb, tmp_path):
    orig, add = _add_case(ust_mtdb)
    old_ome = orig["ome"][0]
    new_add, pruned = u.check_add_mtdb(orig, add, f"{tmp_path}/")
    assert list(new_add["ome"]) == ["newome1"]
    assert old_ome not in pruned["ome"] and len(pruned["ome"]) == 2


def test_check_add_mtdb_keep_drops_the_addition(ust_mtdb, tmp_path):
    orig, add = _add_case(ust_mtdb)
    new_add, pruned = u.check_add_mtdb(orig, add, f"{tmp_path}/", overwrite=False)
    assert not u.has_rows(new_add)
    assert sorted(pruned["ome"]) == sorted(orig["ome"])


# --- NCBI genome report download ---------------------------------------------


def test_ncbi_report_error_page_is_never_cached(tmp_path, monkeypatch):
    out = str(tmp_path / "ncbi.tsv")

    def _curl(cmd):
        with open(cmd[-1], "w") as f:
            f.write("<html>404</html>\n")
        return 22  # what curl --fail exits with on an HTTP error

    monkeypatch.setattr(u.subprocess, "call", _curl)
    monkeypatch.setattr(u.time, "sleep", lambda *a: None)
    with pytest.raises(SystemExit):
        u.dwnld_ncbi_metadata(out)
    assert not (tmp_path / "ncbi.tsv").exists()


def test_ncbi_report_cached_junk_is_replaced(tmp_path, monkeypatch):
    out = tmp_path / "ncbi.tsv"
    out.write_text("<html>stale error page</html>\n")

    def _curl(cmd):
        with open(cmd[-1], "w") as f:
            f.write("#Organism/Name\tAssembly Accession\nA b\tGCA_1.1\n")
        return 0

    monkeypatch.setattr(u.subprocess, "call", _curl)
    df = u.dwnld_ncbi_metadata(str(out))
    assert list(df["Assembly Accession"]) == ["GCA_1.1"]
    assert "GCA_1.1" in out.read_text()


# --- MycoCosm redundancy: rows to restore are keyed by portal -----------------


def test_jgi_redundancy_check_keeps_replaced_rows_by_portal():
    cols = {
        "ome": ["aspni1", "fusgra1"],
        "genus": ["Aspergillus", "Fusarium"],
        "species": ["niger", "graminearum"],
        "strain": ["", ""],
        "version": ["1.0", "20200101"],
        "source": ["jgi", "ncbi"],
        "biosample": ["", "SAMN1"],
        "assembly_acc": ["Aspni1", "GCA_1.1"],
        "published": ["1", "1"],
    }
    db = pd.DataFrame(cols)
    db["index"] = db["assembly_acc"]
    db = db.set_index("index")
    jgi_df = pd.DataFrame(
        {
            "portal": ["Aspni1", "Fusgr1"],
            "version": ["2.0", "1.0"],
            "biosample": ["", "SAMN1"],
            "publication(s)": ["", ""],
            "name": ["Aspergillus niger", "Fusarium graminearum"],
        }
    )
    _, _, updates, old_rows = jgi2db.jgi_redundancy_check(db, jgi_df)
    # a JGI version update and an NCBI->JGI replacement both keep the row they
    # displace, keyed by the portal jgi2db reports failures under
    assert set(old_rows) == {"Aspni1", "Fusgr1"}
    assert old_rows["Fusgr1"]["ome"] == "fusgra1"
    # the logged organism is this row's name, not the whole name column
    assert updates["Aspni1"][2] == "Aspergillus_niger"
    assert updates["Fusgr1"][2] == "Fusarium_graminearum"


def test_jgi_versions_survive_the_posttax_cache_round_trip(tmp_path):
    # a strainless name never reached the version parse; its NaN version was
    # cached blank and reloaded as "", which crashed float() on resume
    df = pd.DataFrame(
        {
            "name": ["Aspergillus niger ATCC1015 v4.0", "Amanita muscaria"],
            "portal": ["Aspni7", "Amamu1"],
            "publication(s)": ["", ""],
        }
    )
    out = u.prep_jgi_cols(df, "name").set_index("portal")
    assert out.at["Amamu1", "version"] == 0.0
    assert out.at["Aspni7", "version"] == 4.0

    cache = tmp_path / "x.jgi.posttax.df"
    out.reset_index().to_csv(cache, sep="\t", index=None)
    jgi_df = pd.read_csv(cache, sep="\t", keep_default_na=False)
    jgi_df["biosample"] = ""
    db = pd.DataFrame(
        columns=["ome", "genus", "species", "strain", "version", "source",
                 "biosample", "assembly_acc", "published"]
    )
    jgi2db.jgi_redundancy_check(db, jgi_df)


@pytest.mark.parametrize("raw", ["", float("nan"), "v1.0", "1.0", 1.0])
def test_jgi_redundancy_check_coerces_mycocosm_versions(raw):
    db = pd.DataFrame(
        columns=["ome", "genus", "species", "strain", "version", "source",
                 "biosample", "assembly_acc", "published"]
    )
    jgi_df = pd.DataFrame(
        {
            "portal": ["Amamu1"],
            "version": [raw],
            "biosample": [""],
            "publication(s)": [""],
            "name": ["Amanita muscaria"],
        }
    )
    out, _, updates, _ = jgi2db.jgi_redundancy_check(db, jgi_df)
    assert out["version"].dtype == float
    assert "Amamu1" in updates


# --- MTDB version field ---------------------------------------------------------


@pytest.mark.parametrize(
    "raw, expected",
    [
        ("2020-11-10 00:00:00", "20201110"),  # NCBI predb (stringified datetime)
        (pd.Timestamp("2020-11-10"), "20201110"),
        ("20201110", "20201110"),
        (1.0, "1.0"),  # MycoCosm: the decimal point must survive
        ("2.1", "2.1"),
        ("v2.0", "v2.0"),
        ("", ""),
    ],
)
def test_normalize_version(raw, expected):
    from mycotools.mtdb.predb import normalize_version

    assert normalize_version(raw) == expected


def test_normalized_versions_compare_as_their_consumers_expect():
    from datetime import datetime

    from mycotools.mtdb.predb import normalize_version

    # jgi2db compares floats: a stored 1.0 must lose to a new MycoCosm 2.0
    assert 2.0 > float(normalize_version(1.0))
    assert u._version_key(normalize_version("2.0")) > u._version_key(
        normalize_version(1.0)
    )
    # ncbi2db parses the stored NCBI version as %Y%m%d
    datetime.strptime(normalize_version("2020-11-10 00:00:00"), "%Y%m%d")
