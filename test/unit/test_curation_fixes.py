#! /usr/bin/env python3
"""Regression tests for MTDB genome-curation bottlenecks.

* ``fa2dict`` and its variants appended each FASTA line onto a dict-held string,
  copying the whole growing scaffold per line - quadratic in scaffold length,
  and the dominant cost of curating chromosome-level assemblies.
"""
import time

from mycotools.lib.biotools import fa2dict, fa2dict_accs, fa2dict_str

FASTA = (
    ">seq1 a description\n"
    "ACGT\n"
    "# a comment line\n"
    "TTTT\n"
    "GG\n"
    ">seq2\n"
    "CCCC\n"
    ">seq3 third\n"
    "AAAA\n"
    "AAAA\n"
)
EXPECTED = {
    "seq1": {"sequence": "ACGTTTTTGG", "description": "a description"},
    "seq2": {"sequence": "CCCC", "description": ""},
    "seq3": {"sequence": "AAAAAAAA", "description": "third"},
}


def test_fa2dict_joins_wrapped_lines_and_skips_comments(tmp_path):
    fa = tmp_path / "x.fa"
    fa.write_text(FASTA)
    assert fa2dict(str(fa)) == EXPECTED


def test_fa2dict_str_matches_fa2dict():
    assert fa2dict_str(FASTA) == EXPECTED


def test_fa2dict_accs_returns_only_requested(tmp_path):
    fa = tmp_path / "x.fa"
    fa.write_text(FASTA)
    out = fa2dict_accs(str(fa), accs={"seq1", "seq3"})
    assert out == {k: EXPECTED[k] for k in ("seq1", "seq3")}


def test_fa2dict_duplicate_header_keeps_last_record(tmp_path):
    fa = tmp_path / "x.fa"
    fa.write_text(">a\nAAAA\n>a\nCC\nGG\n")
    assert fa2dict(str(fa))["a"]["sequence"] == "CCGG"


def test_fa2dict_is_linear_on_long_scaffolds(tmp_path):
    """A 6 Mb scaffold in 60 bp lines took about a minute when every line
    copied the growing sequence; a linear parse takes well under a second."""
    line = "ACGT" * 15  # 60 bp
    n_lines = 100_000
    fa = tmp_path / "chrom.fa"
    fa.write_text(">chr1\n" + (line + "\n") * n_lines)
    start = time.time()
    parsed = fa2dict(str(fa))
    elapsed = time.time() - start
    assert len(parsed["chr1"]["sequence"]) == len(line) * n_lines
    assert elapsed < 5, f"fa2dict took {elapsed:.1f}s on a 6 Mb scaffold"

