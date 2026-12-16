#! /usr/bin/env python3
"""`mycotools seq gff` noncoding flanks with a minus-strand start gene."""
from Bio.Seq import Seq

from mycotools.lib.biotools import gff2list
from mycotools.seq.gff import ntmain

GFF3 = (
    "scaf1\tm\tgene\t21\t40\t.\t-\t.\tID=g1;Alias=ome1_1\n"
    "scaf1\tm\tmRNA\t21\t40\t.\t-\t.\tID=g1-T1;Parent=g1;Alias=ome1_1\n"
    "scaf1\tm\tCDS\t21\t40\t.\t-\t0\tID=g1-T1.cds;Parent=g1-T1;Alias=ome1_1\n"
    "scaf1\tm\tgene\t61\t80\t.\t+\t.\tID=g2;Alias=ome1_2\n"
    "scaf1\tm\tmRNA\t61\t80\t.\t+\t.\tID=g2-T1;Parent=g2;Alias=ome1_2\n"
    "scaf1\tm\tCDS\t61\t80\t.\t+\t0\tID=g2-T1.cds;Parent=g2-T1;Alias=ome1_2\n"
)
SEQ = "".join("ACGT"[i % 4] for i in range(100))


def test_minus_strand_start_flank():
    """The upstream flank of a minus-strand gene is the reverse complement of
    the bases just past its end (gene 1 ends at 40 -> bases 41..45)."""
    out = ntmain(
        gff2list(GFF3, path=False),
        {"scaf1": {"sequence": SEQ}},
        coding=False,
        flanks=True,
        plusminus=5,
    )
    assert set(out) == {"ome1_1", "ome1_2"}
    assert out["ome1_1"]["sequence"] == str(Seq(SEQ[40:45]).reverse_complement())
    assert len(out["ome1_2"]["sequence"]) == 5


# --------------------------------------------------------------------------- #
# protein translation (aamain)
# --------------------------------------------------------------------------- #
import pytest
from mycotools.seq.gff import aamain, translate_cds


def _model_gff(alias, cdss, strand="+", attrs=""):
    """gene/mRNA/CDS lines for one model; `cdss` = [(start, end, phase)]."""
    lo, hi = min(c[0] for c in cdss), max(c[1] for c in cdss)
    extra = (";" + attrs) if attrs else ""
    lines = [
        f"s1\tm\tgene\t{lo}\t{hi}\t.\t{strand}\t.\tID=g_{alias};Alias={alias}",
        f"s1\tm\tmRNA\t{lo}\t{hi}\t.\t{strand}\t.\tID=m_{alias};Parent=g_{alias};Alias={alias}{extra}",
    ]
    for i, (s, e, p) in enumerate(cdss):
        lines.append(
            f"s1\tm\tCDS\t{s}\t{e}\t.\t{strand}\t{p}\tID=c{i}_{alias};Parent=m_{alias}{extra};Alias={alias}"
        )
    return "\n".join(lines) + "\n"


def _proteins(gff, seq, **kw):
    out = aamain(gff2list(gff, path=False), {"s1": {"sequence": seq}}, **kw)
    return {k: v["sequence"] for k, v in out.items()}


def test_5prime_partial_plus_strand_honors_phase():
    # 5'-partial: one stray base, then ATG GCT TAA
    seq = "C" + "ATGGCTTAA" + "GGG"
    gff = _model_gff("o_1", [(1, 10, 1)])
    assert _proteins(gff, seq)["o_1"] == "MA*"


def test_5prime_partial_minus_strand_honors_phase():
    # the 5'-most CDS of a minus-strand model is its highest-coordinate one;
    # read 5'->3' the coding strand is: 2 stray bases + ATG|GC + T|TAA
    coding = "TT" + "ATGGC" + "TTAA"
    seq = "AAA" + str(Seq(coding).reverse_complement())
    # coding positions 1-7 -> genomic 14..8, positions 8-11 -> genomic 7..4
    gff = _model_gff("o_1", [(8, 14, 2), (4, 7, 2)], strand="-")
    assert _proteins(gff, seq)["o_1"] == "MA*"


def test_transl_table_attribute_is_used():
    seq = "ATGCTGTAA"  # CTG is Ser in the CTG clade (table 12), Leu otherwise
    assert _proteins(_model_gff("o_1", [(1, 9, 0)]), seq)["o_1"] == "ML*"
    gff = _model_gff("o_1", [(1, 9, 0)], attrs="transl_table=12")
    assert _proteins(gff, seq)["o_1"] == "MS*"


def test_default_table_applies_without_an_attribute():
    seq = "ATGTGATAA"  # TGA is Trp in fungal mitochondria (table 4)
    assert _proteins(_model_gff("o_1", [(1, 9, 0)]), seq, table=4)["o_1"] == "MW*"


def test_unambiguous_trailing_partial_codon_is_translated():
    assert translate_cds("ATGGCTCT") == "MAL"  # CTN is always Leu
    assert translate_cds("ATGGCTCT", table=12) == "MA"  # CTG is Ser: ambiguous
    assert translate_cds("ATGGCTA") == "MA"  # one base never determines a residue


@pytest.mark.parametrize(
    "attrs,expected",
    [
        pytest.param("gbkey=CDS", "MA*", id="ncbi-complete"),
        pytest.param("gbkey=CDS;partial=true;start_range=.,1", "LA*", id="ncbi-5'-partial"),
        pytest.param("", "LA*", id="no-partial-markup"),
    ],
)
def test_alternative_start_codon_only_when_start_is_known_complete(attrs, expected):
    seq = "CTGGCTTAA"
    gff = _model_gff("o_1", [(1, 9, 0)], attrs=attrs)
    assert _proteins(gff, seq)["o_1"] == expected
