#! /usr/bin/env python3
"""`mycotools phylo tree -i <dir or fasta>` output directory handling."""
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


def test_fasta_file_without_output_uses_cwd(tmp_path, monkeypatch):
    """A single fasta without `-o` used to raise TypeError (None + "/")."""
    fasta = tmp_path / "in" / "ustbro1_1795.search.fa"
    fasta.parent.mkdir()
    fasta.write_text(">x\nMAAA\n")
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    monkeypatch.chdir(run_dir)

    out_dir, wrk_dir, files = prep_fasta_path_input(str(fasta), None)

    assert out_dir == f"{run_dir}/ustbro1_1795_tree/"
    assert wrk_dir == out_dir + "working/"
    assert files == [str(fasta)]


def test_fasta_file_with_output(tmp_path):
    fasta = tmp_path / "gene.fa"
    fasta.write_text(">x\nMAAA\n")

    out_dir, wrk_dir, files = prep_fasta_path_input(str(fasta), str(tmp_path / "out"))

    assert out_dir == f"{tmp_path}/out/"
    assert wrk_dir == out_dir + "working/"
