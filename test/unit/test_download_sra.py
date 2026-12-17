#! /usr/bin/env python3
"""`mycotools download ncbi -s`: SRA runs are dumped with `--split-3` and their
layout (paired/single-end) detected from the files written, so `-pe` is no
longer required for paired reads nor fatal for single-end ones."""
import pytest

from mycotools.download import ncbi


def _fake_tools(monkeypatch, written, fail_first=0):
    """Stand in for prefetch/vdb-validate/fastq-dump; fastq-dump writes the
    files named in `written`. The first `fail_first` prefetch calls fail."""
    calls = []

    def call(cmd, stdout=None):
        calls.append(cmd[0])
        if cmd[0] == "prefetch" and calls.count("prefetch") <= fail_first:
            return 1
        if cmd[0] == "fastq-dump":
            for name in written:
                open(name, "w").close()
        return 0

    monkeypatch.setattr(ncbi.subprocess, "call", call)
    return calls


@pytest.fixture(autouse=True)
def in_tmp(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return tmp_path


def test_paired_run_renamed_without_pe(monkeypatch, in_tmp):
    _fake_tools(monkeypatch, ["SRR1_1.fastq.gz", "SRR1_2.fastq.gz"])
    assert ncbi._dump_run("SRR1", "fastq-dump")
    assert ncbi._rename_run("SRR1", "GCA_1", pe=False) == "paired"
    assert sorted(p.name for p in in_tmp.iterdir()) == [
        "GCA_1_SRR1_1.fq.gz", "GCA_1_SRR1_2.fq.gz"]


def test_paired_run_keeps_unmated_reads(monkeypatch, in_tmp):
    _fake_tools(monkeypatch, ["SRR1_1.fastq.gz", "SRR1_2.fastq.gz", "SRR1.fastq.gz"])
    ncbi._dump_run("SRR1", "fastq-dump")
    assert ncbi._rename_run("SRR1", "GCA_1") == "paired"
    assert (in_tmp / "GCA_1_SRR1_unpaired.fq.gz").is_file()


def test_single_end_run_with_pe_warns(monkeypatch, in_tmp, caplog):
    _fake_tools(monkeypatch, ["SRR2.fastq.gz"])
    ncbi._dump_run("SRR2", "fastq-dump")
    with caplog.at_level("WARNING"):
        assert ncbi._rename_run("SRR2", "GCA_2", pe=True) == "single"
    assert (in_tmp / "GCA_2_SRR2.fq.gz").is_file()
    assert "single-end" in caplog.text


def test_single_end_run_without_pe_is_quiet(monkeypatch, in_tmp, caplog):
    _fake_tools(monkeypatch, ["SRR2.fastq.gz"])
    ncbi._dump_run("SRR2", "fastq-dump")
    with caplog.at_level("WARNING"):
        assert ncbi._rename_run("SRR2", "GCA_2", pe=False) == "single"
    assert "single-end" not in caplog.text


def test_dump_uses_split3_and_retries(monkeypatch):
    calls = _fake_tools(monkeypatch, ["SRR3.fastq.gz"], fail_first=2)
    assert ncbi._dump_run("SRR3", "fastq-dump")
    assert calls == ["prefetch", "prefetch", "prefetch", "vdb-validate", "fastq-dump"]


def test_dump_gives_up_after_attempts(monkeypatch):
    _fake_tools(monkeypatch, [], fail_first=99)
    assert not ncbi._dump_run("SRR4", "fastq-dump", attempts=3)


def test_nothing_written_reports_none(in_tmp):
    assert ncbi._rename_run("SRR5", "GCA_5") is None


def test_go_sra_passes_pe_through(monkeypatch, in_tmp):
    seen = []
    monkeypatch.setattr(ncbi, "find_execs", lambda *a, **k: [])
    monkeypatch.setattr(ncbi.shutil, "which", lambda name: "/bin/" + name)
    monkeypatch.setattr(ncbi, "get_sra", lambda acc, fq, pe=False: seen.append((acc, fq, pe)))
    ncbi.go_sra(ncbi.pd.DataFrame({"sra": ["SRX1"]}), str(in_tmp) + "/", pe=True)
    assert seen == [("SRX1", "/bin/fastq-dump", True)]
