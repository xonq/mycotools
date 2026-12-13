#! /usr/bin/env python3
"""`mycotools phylo tree -i <dir>` without `-o`."""
from datetime import datetime

from mycotools.phylo.tree import prep_fasta_path_input


def test_fasta_directory_without_output_uses_cwd(tmp_path, monkeypatch):
    fastas = tmp_path / "fastas"
    fastas.mkdir()
    (fastas / "a.fa").write_text(">x\nMAAA\n")
    monkeypatch.chdir(tmp_path)

    out_dir, wrk_dir, files = prep_fasta_path_input(str(fastas), None)

    expected = f"{tmp_path}/phylo_tree_{datetime.now().strftime('%Y%m%d')}/"
    assert out_dir == expected
    assert wrk_dir == expected + "working/"
    assert [f.rsplit("/", 1)[-1] for f in files] == ["a.fa"]
