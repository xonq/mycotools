#! /usr/bin/env python3
"""`mycotools cluster fasta`: iterative mmseqs direction switches, and the
retired usearch option."""
import pytest

import mycotools.cluster.fasta as cf


def _iterate(monkeypatch, tmp_path, sizes, min_seq=2, max_seq=5):
    """Run cluster_iter_mmseqs with mmseqs stubbed; each iteration's focal
    cluster has the next size from `sizes`."""
    sizes = iter(sizes)

    def _parse(path):
        genes = ["focal"] + [f"g{i}" for i in range(next(sizes) - 1)]
        return {0: genes}, {gene: 0 for gene in genes}

    monkeypatch.setattr(cf, "run_mmseqs", lambda *a, **k: None)
    monkeypatch.setattr(cf, "parse_mmseqs_clus", _parse)
    params = {
        "fa": str(tmp_path / "in.fa"),
        "bin": "mmseqs easy-cluster",
        "clus_const": 0.4,
        "dir": f"{tmp_path}/",
    }
    log = {"iterations": [], "successes": []}
    return cf.cluster_iter_mmseqs(
        params, min_seq, max_seq, 0.4, 0.5, 0.1, 0.05, 1, log,
        str(tmp_path / "log.json"), focal_gene="focal",
    )


def test_direction_switch_without_success_reports_overshoot(monkeypatch, tmp_path):
    """Too small, then too large: the search reverses and, with no success to
    fall back on, returns the closest cluster as overshot (exit code 2)."""
    cluster, log, code = _iterate(monkeypatch, tmp_path, [1, 10])
    assert code == 2
    assert sorted(i["size"] for i in log["iterations"]) == [1, 10]


def test_direction_switch_with_unchanged_size(monkeypatch, tmp_path):
    """A reversal where the cluster size did not change must not divide by 0."""
    cluster, log, code = _iterate(monkeypatch, tmp_path, [10, 1, 1], max_seq=5)
    assert code == 2


def test_usearch_is_no_longer_offered(run_cli, tmp_path):
    fa = tmp_path / "in.fa"
    fa.write_text(">a\nMAAA\n")
    res = run_cli("cluster.fasta", "-f", str(fa), "-a", "usearch")
    assert res.returncode == 2
    assert "invalid choice: 'usearch'" in res.stderr
