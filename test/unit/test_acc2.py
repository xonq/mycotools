#! /usr/bin/env python3
"""`mtdb accession gff` / `mtdb accession gbk` paths that crashed on
undefined names: `-g` (user GFF), `-o` (per-genome output), `-c` (column),
and `gbk --split`."""
import os
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import pytest

from mycotools.lib.biotools import gff2list
from mycotools.lib.dbtools import mtdb
from mycotools.mtdb.acc2 import gbk


def _gene(n, start, end, ome="ustmay1"):
    alias = f"{ome}_{n}"
    return (
        f"scaf1\tm\tgene\t{start}\t{end}\t.\t+\t.\tID=g{n};Alias={alias}\n"
        f"scaf1\tm\tmRNA\t{start}\t{end}\t.\t+\t.\tID=g{n}-T1;Parent=g{n};Alias={alias}\n"
        f"scaf1\tm\tCDS\t{start}\t{end}\t.\t+\t0\tID=g{n}-T1.cds;Parent=g{n}-T1;"
        f"Alias={alias};product=hypothetical\n"
    )


GFF3 = _gene(1, 1, 30) + _gene(2, 41, 70) + _gene(3, 501, 530)


@pytest.fixture
def gff_path(tmp_path):
    path = tmp_path / "in.gff3"
    path.write_text(GFF3)
    return path


REPO_ROOT = Path(__file__).resolve().parents[2]


def _acc2gff(cwd, *args):
    """Run from `cwd` (where -o writes) against this checkout, not whatever
    mycotools is installed."""
    env = dict(os.environ)
    env.pop("MYCODB", None)
    env["PYTHONPATH"] = str(REPO_ROOT)
    return subprocess.run(
        [sys.executable, "-m", "mycotools.mtdb.acc2.gff", *args],
        cwd=cwd,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        timeout=60,
        env=env,
    )


def test_acc2gff_from_a_user_gff(tmp_path, gff_path):
    res = _acc2gff(tmp_path, "-g", str(gff_path), "-a", "ustmay1_2")
    assert res.returncode == 0, res.stderr
    header, *lines = res.stdout.strip().split("\n")
    assert header == "##gff-version 3"
    assert len(lines) == 3 and all("Alias=ustmay1_2" in x for x in lines)


def test_acc2gff_per_genome_output_with_a_column(tmp_path, gff_path):
    """`-o` writes a file per key; `-c` is an integer column index."""
    accs = tmp_path / "accs.tsv"
    accs.write_text("x\tustmay1_1\ny\tustmay1_3\n")
    res = _acc2gff(tmp_path, "-g", str(gff_path), "-i", str(accs), "-c", "2", "-o")
    assert res.returncode == 0, res.stderr
    out_dir = tmp_path / f"acc2gff_{datetime.now().strftime('%Y%m%d')}"
    written = sorted(p.name for p in out_dir.iterdir())
    assert written == ["ustmay1_1.accs.gff3", "ustmay1_3.accs.gff3"]
    assert "Alias=ustmay1_3" in (out_dir / "ustmay1_3.accs.gff3").read_text()


def _gbk_inputs(ust_mtdb):
    row = mtdb(str(ust_mtdb)).set_index()["ustmay1"]
    fna = {"scaf1": {"sequence": "ATG" + "GCT" * 300}}
    faa = {f"ustmay1_{n}": {"sequence": "MAAAAAAAAA", "description": ""} for n in (1, 2, 3)}
    return row, fna, faa


def test_gbk_split_breaks_at_long_intergenic_gaps(ust_mtdb):
    """Genes 1 and 2 are 10 bp apart; gene 3 is 430 bp further on, so a
    100 bp `--split` yields two records."""
    row, fna, faa = _gbk_inputs(ust_mtdb)
    cds = gbk.col_cds(gff2list(GFF3, path=False))
    out = gbk.gen_gbk(
        cds["ustmay1"], row, fna, faa, "ustmay1", {"product": r"product=([^;]+)"},
        break_contigs=100,
    )
    assert sorted(out) == ["scaf1_0", "scaf1_1"]
    assert "ustmay1_2" in out["scaf1_0"] and "ustmay1_3" not in out["scaf1_0"]
    assert "ustmay1_3" in out["scaf1_1"]


def test_ome_main_forwards_split_as_break_contigs(ust_mtdb, monkeypatch, tmp_path):
    """`break_contigs` used to land in gen_gbk's `full` slot positionally."""
    row, _, _ = _gbk_inputs(ust_mtdb)
    for ext in ("faa", "fna"):
        (tmp_path / f"x.{ext}").write_text(">scaf1\nATG\n")
    row = dict(row, faa=str(tmp_path / "x.faa"), fna=str(tmp_path / "x.fna"))
    seen = {}

    def _gen_gbk(*args, full=False, break_contigs=False):
        seen.update(full=full, break_contigs=break_contigs)
        return {}

    monkeypatch.setattr(gbk, "gen_gbk", _gen_gbk)
    gbk.ome_main("ustmay1", {"k": [gff2list(GFF3, path=False)]}, row, break_contigs=100)
    assert seen == {"full": False, "break_contigs": 100}


def test_col_cds_skips_entries_without_an_alias(caplog):
    gff = gff2list("scaf1\tm\tgene\t1\t30\t.\t+\t.\tID=noalias\n" + GFF3, path=False)
    assert set(gbk.col_cds(gff)) == {"ustmay1"}
    assert "could not extract Alias ID from ID=noalias" in caplog.text
