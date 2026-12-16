#! /usr/bin/env python3
"""Regression tests for bugs in `mtdb predb`, `mtdb manage`, `mtdb extract`, and
the bare `mtdb <ome>` lookup. All offline: built on the committed test MTDB."""
import json
from pathlib import Path

import pytest

from mycotools.lib import mtdb_sql
from mycotools.lib.dbtools import mtdb
from mycotools.mtdb import extract, manage, predb
import mycotools.mtdb as mtdb_pkg


# --------------------------------------------------------------------------- #
# predb
# --------------------------------------------------------------------------- #
def _write_predb(tmp_path, header, rows):
    path = tmp_path / "x.predb"
    lines = ["#" + "\t".join(header)] + ["\t".join(r) for r in rows]
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def test_read_predb_published_without_restriction_column(tmp_path):
    path = _write_predb(
        tmp_path,
        ["assembly_acc", "genus", "species", "assemblyPath", "gffPath", "source", "published"],
        [["ACC1", "Aspergillus", "niger", "/a.fna", "/a.gff3", "new", "1"]],
    )
    db = predb.read_predb(path)
    assert db["restriction"] == [None]
    assert db["published"] == ["1"]


def test_read_predb_requires_restriction_or_published(tmp_path):
    path = _write_predb(
        tmp_path,
        ["assembly_acc", "genus", "species", "assemblyPath", "gffPath", "source"],
        [["ACC1", "Aspergillus", "niger", "/a.fna", "/a.gff3", "new"]],
    )
    with pytest.raises(KeyError):
        predb.read_predb(path)


def test_read_predb_without_species_column(tmp_path):
    path = _write_predb(
        tmp_path,
        ["assembly_acc", "genus", "assemblyPath", "gffPath", "source", "published"],
        [
            ["ACC1", "Aspergillus", "/a.fna", "/a.gff3", "new", "1"],
            ["ACC2", "Fusarium", "/b.fna", "/b.gff3", "new", "1"],
        ],
    )
    db = predb.read_predb(path)
    assert db["species"] == ["sp.", "sp."]
    assert len(db["strain"]) == 2


def _newdb(rows):
    db = mtdb()
    for ome, acc in rows:
        db = db.append(
            {
                "ome": ome,
                "assembly_acc": acc,
                "genus": "Fibularhizoctonia",
                "species": "psychrophila",
            }
        )
    return db


def test_gen_omes_does_not_reuse_a_predb_supplied_ome(reference_mtdb):
    newdb = _newdb([("fibpsy1", "ACC_A"), ("", "ACC_B")])
    ref = mtdb(str(reference_mtdb))
    out, _ = predb.gen_omes(newdb, ref)
    assert out["ome"][0] == "fibpsy1"
    assert out["ome"][1] == "fibpsy2"


def test_gen_omes_rejects_duplicate_supplied_omes(reference_mtdb):
    newdb = _newdb([("fibpsy1", "ACC_A"), ("fibpsy1", "ACC_B")])
    with pytest.raises(ValueError, match="non-unique"):
        predb.gen_omes(newdb, mtdb(str(reference_mtdb)))


def test_forbidden_omes_skip_blank_lines(tmp_path, reference_mtdb):
    relics = tmp_path / "relics.txt"
    relics.write_text("fibpsy3\n\n  \n")
    forbidden = predb.acq_forbid_omes(str(relics))
    assert forbidden == {"fibpsy3"}
    out, _ = predb.gen_omes(
        _newdb([("", "ACC_A")]), mtdb(str(reference_mtdb)), forbidden=forbidden | {""}
    )
    assert out["ome"][0] == "fibpsy4"


# --------------------------------------------------------------------------- #
# manage
# --------------------------------------------------------------------------- #
@pytest.fixture
def linked_root(tmp_path, monkeypatch, ust_mtdb):
    root = tmp_path / "mycotoolsdb"
    for sub in ("mtdb", "log", "data/fna", "data/faa", "data/gff3"):
        (root / sub).mkdir(parents=True)
    flat = root / "mtdb" / "20240101.mtdb"
    flat.write_text(Path(ust_mtdb).read_text())
    monkeypatch.setenv("MYCODB", str(root / "mtdb") + "/")
    monkeypatch.setenv("MYCOFNA", str(root / "data/fna") + "/")
    monkeypatch.setenv("MYCOFAA", str(root / "data/faa") + "/")
    monkeypatch.setenv("MYCOGFF3", str(root / "data/gff3") + "/")
    config = tmp_path / "config.json"
    config.write_text(
        json.dumps({"active": "fungi", "fungi": {"MYCODB": str(root / "mtdb") + "/"}})
    )
    return root, str(flat), str(config)


def test_restrictions_deletes_with_yes_and_keeps_blank_fields(linked_root):
    root, flat, config = linked_root
    failed = root / "log" / "failed.tsv"
    failed.write_text("#code\tsource\tversion\tattempt_date\nOLD1\tncbi\t\t20240101")
    db = mtdb(flat).set_index("assembly_acc")
    assert "GCF_000417875.1" in db  # antflo1
    manage.restrictions(
        db,
        [["GCF_000417875.1", "ncbi", ""]],
        yes=True,
        db_path=flat,
    )
    # restrictions are kept apart from the failure ledger, which is untouched
    assert failed.read_text().split("\n")[1] == "OLD1\tncbi\t\t20240101"
    restricted = (root / "log" / "restricted.tsv").read_text().split("\n")
    assert restricted[1] == "GCF_000417875.1\tncbi\t"
    remaining = mtdb(flat).set_index("ome")
    assert "antflo1" not in remaining
    assert len(remaining) == 41


def test_restrictions_deletes_from_sqlite(linked_root):
    root, flat, config = linked_root
    sql = str(root / "mtdb" / mtdb_sql.PRIMARY_DB_NAME)
    mtdb(flat).to_sql(sql)
    db = mtdb(sql).set_index("assembly_acc")
    manage.restrictions(db, [["GCF_000417875.1", "ncbi", ""]], yes=True, db_path=sql)
    assert "antflo1" not in set(mtdb_sql.omes(sql))


def test_restrictions_declined_exits(linked_root, monkeypatch):
    root, flat, config = linked_root
    monkeypatch.setattr("builtins.input", lambda *a: "n")
    db = mtdb(flat).set_index("assembly_acc")
    with pytest.raises(SystemExit):
        manage.restrictions(db, [["GCF_000417875.1", "ncbi", ""]], db_path=flat)
    assert "antflo1" in mtdb(flat).set_index("ome")


def test_store_token_does_not_discard_unreadable_encrypted_key(tmp_path, monkeypatch):
    key = tmp_path / "mtdb_key"
    key.write_bytes(b"encrypted")
    monkeypatch.setattr(manage, "ENCRYPTED_LOGIN_PATH", str(key))

    def bad_password(*a, **k):
        raise ValueError("InvalidToken")

    monkeypatch.setattr(manage, "login_check", bad_password)
    with pytest.raises(SystemExit):
        manage.gather_credentials("TOKEN", password=False)
    assert key.is_file()


def test_store_token_carries_over_encrypted_ncbi_key(tmp_path, monkeypatch):
    key = tmp_path / "mtdb_key"
    key.write_bytes(b"encrypted")
    monkeypatch.setattr(manage, "ENCRYPTED_LOGIN_PATH", str(key))
    monkeypatch.setattr(manage, "login_check", lambda *a, **k: ("NCBIKEY", "old"))
    assert manage.gather_credentials("TOKEN", password=False) == ("NCBIKEY", "TOKEN")


# --------------------------------------------------------------------------- #
# extract
# --------------------------------------------------------------------------- #
def _with_restricted(ust_mtdb, restricted):
    db = mtdb(str(ust_mtdb)).set_index("ome")
    for ome in db:
        db[ome]["published"] = "0" if ome in restricted else "1"
    return db.reset_index()


def test_extract_samples_after_published_filter(ust_mtdb):
    # two Tilletia laevis genomes; one restricted
    db = _with_restricted(ust_mtdb, {"tillae1"})
    for seed in range(20):
        out = extract.main(db, rank="species", x_number=1, seed=seed)
        assert "tillae2" in set(out["ome"])


def test_extract_intersects_lineage_and_omes(ust_mtdb):
    db = _with_restricted(ust_mtdb, set())
    out = extract.main(
        db, lineage_list=["Tilletiaceae"], omes_set={"tillae1", "ustmay1"}
    )
    assert set(out["ome"]) == {"tillae1"}


def test_extract_inverse_keeps_published_filter(ust_mtdb):
    db = _with_restricted(ust_mtdb, {"ustmay1", "tillae1"})
    out = set(extract.main(db, lineage_list=["Tilletiaceae"], inverse=True)["ome"])
    assert "ustmay1" not in out  # restricted, outside the lineage
    assert "tillae1" not in out  # restricted, inside the lineage
    assert "tilwas1" in out


def test_extract_inverse_alone_returns_restricted(ust_mtdb):
    db = _with_restricted(ust_mtdb, {"ustmay1", "tillae1"})
    assert set(extract.main(db, inverse=True)["ome"]) == {"ustmay1", "tillae1"}


def test_extract_by_rank_unclassified_uses_rank(ust_mtdb):
    db = _with_restricted(ust_mtdb, set())
    dbs = extract.main(db, rank="family", by_rank=True)
    unclassified = set(dbs["unclassified"]["ome"])
    assert unclassified == {"jamros1.1", "jamsp.1", "pseglu1", "tilwas1"}
    assert sum(len(v["ome"]) for v in dbs.values()) == 42


def test_extract_rank_without_a_or_b_exits_nonzero(run_cli, ust_mtdb):
    result = run_cli("mtdb.extract", "-d", str(ust_mtdb), "-r", "species")
    assert result.returncode != 0
    assert not result.stdout


def test_extract_by_rank_to_output_dir(run_cli, ust_mtdb, tmp_path):
    out = tmp_path / "out"
    result = run_cli(
        "mtdb.extract", "-d", str(ust_mtdb), "-r", "class", "-b", "-n", "-o", str(out)
    )
    assert result.returncode == 0, result.stderr
    written = list(out.glob("extract_mtdb_*/*.mtdb"))
    assert {p.name.split(".")[1] for p in written} == {
        "exobasidiomycetes",
        "ustilaginomycetes",
        "malasseziomycetes",
    }


# --------------------------------------------------------------------------- #
# mtdb <ome> lookup
# --------------------------------------------------------------------------- #
def test_lookup_versioned_ome_without_extension(ust_mtdb, monkeypatch, capsys):
    monkeypatch.setattr(mtdb_pkg, "primary_db", lambda: str(ust_mtdb))
    mtdb_pkg.lookup_omes(["antflo2.1"])
    assert capsys.readouterr().out.startswith("antflo2.1\t")
    mtdb_pkg.lookup_omes(["antflo2.1.fna"])
    assert capsys.readouterr().out.strip().endswith("antflo2.1.fna")


def test_lookup_unversioned_prints_versioned_ome(ust_mtdb, monkeypatch, capsys):
    monkeypatch.setattr(mtdb_pkg, "primary_db", lambda: str(ust_mtdb))
    mtdb_pkg.lookup_omes(["antflo2"])
    assert capsys.readouterr().out.startswith("antflo2.1\t")


def test_extract_new_mtdb_builds_inside_the_output_dir(
    ust_mtdb, tmp_path, monkeypatch
):
    """`-m -o DIR` builds the hierarchy in DIR, not under a `.mtdb` file name."""
    monkeypatch.setenv("MYCODB", str(tmp_path / "mtdb") + "/")
    seen = {}
    monkeypatch.setattr(
        extract, "gen_full_mtdb", lambda db, out, og: seen.setdefault("out", out)
    )
    monkeypatch.setattr(
        "sys.argv",
        ["mtdb extract", "-d", str(ust_mtdb), "-m", "-o", str(tmp_path / "out")],
    )
    with pytest.raises(SystemExit):
        extract.cli()
    assert seen["out"] == f"{tmp_path}/out/"
