#! /usr/bin/env python3
"""Unit tests for the pure parsers in ``mycotools.lib.biotools``.

These are login-free, filesystem-light functions - ideal unit-test targets and a
worked example of how to grow the per-script scaffolds beyond CLI smoke tests.
"""
import pytest

import gzip

from mycotools.lib.biotools import fa2dict, dict2fa, fq2dict, gff2list, list2gff


@pytest.fixture
def sample_fasta(tmp_path):
    fa = tmp_path / "sample.fa"
    fa.write_text(
        ">seq1 a description here\n"
        "ACGTACGT\n"
        "AAAA\n"  # multi-line sequence should be concatenated
        ">seq2\n"
        "TTTT\n"
    )
    return fa


def test_fa2dict_parses_headers_and_sequences(sample_fasta):
    parsed = fa2dict(str(sample_fasta))
    assert set(parsed) == {"seq1", "seq2"}
    assert parsed["seq1"]["sequence"] == "ACGTACGTAAAA"  # wrapped lines joined
    assert parsed["seq1"]["description"] == "a description here"
    assert parsed["seq2"]["sequence"] == "TTTT"
    assert parsed["seq2"]["description"] == ""  # no description


def test_dict2fa_emits_expected_format(sample_fasta):
    parsed = fa2dict(str(sample_fasta))
    out = dict2fa(parsed)
    assert ">seq1 a description here" in out
    assert ">seq2" in out
    assert "ACGTACGTAAAA" in out


def test_fa2dict_dict2fa_round_trip(sample_fasta, tmp_path):
    parsed = fa2dict(str(sample_fasta))
    roundtrip_path = tmp_path / "roundtrip.fa"
    roundtrip_path.write_text(dict2fa(parsed))
    assert fa2dict(str(roundtrip_path)) == parsed


# --------------------------------------------------------------------------- #
# GFF parsing
# --------------------------------------------------------------------------- #
GFF3_TEXT = (
    "##gff-version 3\n"
    "scaf1\tmtdb\tgene\t100\t900\t.\t+\t.\tID=g1;Alias=ustmay1_1\n"
    "scaf1\tmtdb\tmRNA\t100\t900\t.\t+\t.\tID=g1-T1;Parent=g1\n"
    "scaf1\tmtdb\tCDS\t100\t900\t.\t+\t0\tID=g1-T1.cds;Parent=g1-T1\n"
)


def test_gff2list_parses_column_dicts():
    """gff2list yields one dict per feature line -- the shape every caller
    indexes into -- with integer coordinates and raw column-9 attributes."""
    gff = gff2list(GFF3_TEXT, path=False)
    assert [entry["type"] for entry in gff] == ["gene", "mRNA", "CDS"]
    assert gff[0] == {
        "seqid": "scaf1",
        "source": "mtdb",
        "type": "gene",
        "start": 100,
        "end": 900,
        "score": ".",
        "strand": "+",
        "phase": ".",
        "attributes": "ID=g1;Alias=ustmay1_1",
    }


def test_gff2list_list2gff_round_trip(tmp_path):
    gff_path = tmp_path / "in.gff3"
    gff_path.write_text(GFF3_TEXT)
    parsed = gff2list(str(gff_path))
    assert list2gff(parsed) == GFF3_TEXT.rstrip()
    assert gff2list(list2gff(parsed), path=False) == parsed


def test_gff2list_stops_at_embedded_fasta():
    gff = gff2list(GFF3_TEXT + "##FASTA\n>scaf1\nACGT\n", path=False)
    assert len(gff) == 3


# --------------------------------------------------------------------------- #
# FASTQ parsing
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("gz", [False, True], ids=["plain", "gzip"])
def test_fq2dict(tmp_path, gz):
    text = "@r1 desc one\nACGT\n+\nIIII\n@r2\nGG\n+\nII\n"
    path = tmp_path / ("in.fq.gz" if gz else "in.fq")
    if gz:
        with gzip.open(path, "wt") as out:
            out.write(text)
    else:
        path.write_text(text)
    assert fq2dict(str(path)) == {
        "r1": {"sequence": "ACGT", "description": "desc one", "score": "IIII"},
        "r2": {"sequence": "GG", "description": "", "score": "II"},
    }
