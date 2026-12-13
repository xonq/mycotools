#! /usr/bin/env python3
"""`mycotools rename` (ome2name): user-supplied characters to strip."""
from mycotools.lib.dbtools import mtdb
from mycotools import rename

# ust.mtdb: ustmay1 -> Ustilago maydis 521
INPUT = "ustmay1_1234\tustmay1\n"


def test_parse_args_collects_extra_forbidden_characters(ust_mtdb, tmp_path):
    """A trailing string of characters is collected for stripping, while the
    letter flags keep their meaning (`v` = no strain)."""
    inp = tmp_path / "in.txt"
    inp.write_text(INPUT)
    parsed = rename.parse_args(["ome2name", str(inp), str(ust_mtdb), "_v"])
    db, data_input, genus, species, strain, ome_code, alt, rank, forbidden = parsed
    assert forbidden == ["_"]
    assert strain is False and genus is True
    assert data_input == INPUT


def test_parse_args_accepts_a_database_path_containing_a_hyphen(ust_mtdb, tmp_path):
    db_path = tmp_path / "my-db.mtdb"
    db_path.write_text(ust_mtdb.read_text())
    inp = tmp_path / "in.txt"
    inp.write_text(INPUT)
    db = rename.parse_args(["ome2name", str(inp), str(db_path)])[0]
    assert "ustmay1" in db["ome"]


def test_main_strips_extra_forbidden_characters(ust_mtdb):
    db = mtdb(str(ust_mtdb))
    default = rename.main(db, INPUT, strain=False)
    stripped = rename.main(db, INPUT, strain=False, extra_forbidden=["_"])
    assert default.startswith("Ustilago_maydis_")
    assert stripped.startswith("Ustilagomaydis")
    assert "_" not in stripped.split("\t")[1]
