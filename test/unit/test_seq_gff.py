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


def _model_gff(alias, cdss, strand="+", attrs="", seqid="s1"):
    """gene/mRNA/CDS lines for one model; `cdss` = [(start, end, phase)],
    written in the order given (real files list minus-strand CDSs either way)."""
    lo, hi = min(c[0] for c in cdss), max(c[1] for c in cdss)
    extra = (";" + attrs) if attrs else ""
    lines = [
        f"{seqid}\tm\tgene\t{lo}\t{hi}\t.\t{strand}\t.\tID=g_{alias};Alias={alias}",
        f"{seqid}\tm\tmRNA\t{lo}\t{hi}\t.\t{strand}\t.\tID=m_{alias};Parent=g_{alias};Alias={alias}{extra}",
    ]
    for i, (s, e, p) in enumerate(cdss):
        lines.append(
            f"{seqid}\tm\tCDS\t{s}\t{e}\t.\t{strand}\t{p}\tID=c{i}_{alias};Parent=m_{alias}{extra};Alias={alias}"
        )
    return "\n".join(lines) + "\n"


def _proteins(gff, seq, **kw):
    """`seq` is one contig's sequence (s1), or a {seqid: sequence} dict."""
    contigs = seq if isinstance(seq, dict) else {"s1": seq}
    assembly = {k: {"sequence": v} for k, v in contigs.items()}
    out = aamain(gff2list(gff, path=False), assembly, **kw)
    return {k: v["sequence"] for k, v in out.items()}


def _minus(coding, left_pad=""):
    """Genomic sequence holding `coding` on the minus strand after `left_pad`."""
    return left_pad + str(Seq(coding).reverse_complement())


def test_5prime_partial_plus_strand_honors_phase():
    # 5'-partial: one stray base, then ATG GCT TAA
    seq = "C" + "ATGGCTTAA" + "GGG"
    gff = _model_gff("o_1", [(1, 10, 1)])
    assert _proteins(gff, seq)["o_1"] == "MA*"


# minus-strand 5'-partial model, read 5'->3' on the coding strand as two
# stray bases + ATG|GC (CDS 1) and T|TAA (CDS 2). With 3 bases of padding,
# coding positions 1-7 lie at genomic 14..8 and 8-11 at genomic 7..4. CDS 1
# has phase 2; 7 - 2 = 5 bases leave a codon one base short, so CDS 2 has
# phase 1 (GFF3 phase = bases to skip to reach the next codon start)
MINUS_PARTIAL = _minus("TT" + "ATGGC" + "TTAA", left_pad="AAA")
MINUS_PARTIAL_CDS_5P, MINUS_PARTIAL_CDS_3P = (8, 14, 2), (4, 7, 1)


def test_5prime_partial_minus_strand_honors_phase():
    gff = _model_gff("o_1", [MINUS_PARTIAL_CDS_5P, MINUS_PARTIAL_CDS_3P], strand="-")
    assert _proteins(gff, MINUS_PARTIAL)["o_1"] == "MA*"


def test_minus_strand_phase_comes_from_the_5prime_cds_not_file_order():
    """Listed 3'-first, the first CDS in the file carries phase 1; reading
    with it would give YGL."""
    gff = _model_gff("o_1", [MINUS_PARTIAL_CDS_3P, MINUS_PARTIAL_CDS_5P], strand="-")
    assert _proteins(gff, MINUS_PARTIAL)["o_1"] == "MA*"


def test_5prime_partial_plus_strand_multi_cds():
    # coding strand: GG + ATGG (CDS 1, phase 2) | CTAAATAA (CDS 2), spliced
    # across an intron. CDS 1 leaves 6 - 2 = 4 bases, one codon + 1 base, so
    # CDS 2 has phase 2. Expected: ATG GCT AAA TAA -> MAK*
    cds1, intron, cds2 = "GGATGG", "GTAAGTCCCAG", "CTAAATAA"
    seq = cds1 + intron + cds2 + "CC"
    gff = _model_gff("o_1", [(1, 6, 2), (18, 25, 2)])
    assert _proteins(gff, seq)["o_1"] == "MAK*"


def test_unspecified_phase_reads_from_the_first_base():
    gff = _model_gff("o_1", [(1, 9, ".")])
    assert _proteins(gff, "ATGGCTTAA")["o_1"] == "MA*"


def test_transl_table_attribute_is_used():
    seq = "ATGCTGTAA"  # CTG is Ser in the CTG clade (table 12), Leu otherwise
    assert _proteins(_model_gff("o_1", [(1, 9, 0)]), seq)["o_1"] == "ML*"
    gff = _model_gff("o_1", [(1, 9, 0)], attrs="transl_table=12")
    assert _proteins(gff, seq)["o_1"] == "MS*"


def test_each_model_uses_its_own_genetic_code():
    """A mitochondrial model (table 4: TGA = Trp) and a nuclear model
    (standard code: TGA = stop) in one genome."""
    gff = _model_gff("o_mt", [(1, 9, 0)], attrs="transl_table=4", seqid="mito") + _model_gff(
        "o_nuc", [(1, 9, 0)], seqid="chr1"
    )
    prots = _proteins(gff, {"mito": "ATGTGATAA", "chr1": "ATGTGATAA"})
    assert prots == {"o_mt": "MW*", "o_nuc": "M**"}


def test_transl_table_attribute_overrides_the_default_table():
    # table 12: CTG = Ser; table 4: CTG = Leu
    gff = _model_gff("o_1", [(1, 9, 0)], attrs="transl_table=12")
    assert _proteins(gff, "ATGCTGTAA", table=4)["o_1"] == "MS*"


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


@pytest.mark.parametrize(
    "attrs,expected",
    [
        pytest.param("gbkey=CDS", "MA*", id="complete"),
        # on the minus strand the 5' end is the higher coordinate: end_range
        pytest.param("gbkey=CDS;partial=true;end_range=9,.", "LA*", id="5'-partial"),
        # start_range is the low coordinate - the 3' end on the minus strand
        pytest.param("gbkey=CDS;partial=true;start_range=.,1", "MA*", id="3'-partial"),
    ],
)
def test_minus_strand_start_completeness_reads_end_range(attrs, expected):
    gff = _model_gff("o_1", [(1, 9, 0)], strand="-", attrs=attrs)
    assert _proteins(gff, _minus("CTGGCTTAA"))["o_1"] == expected


def test_pseudogene_cds_is_not_translated_but_keeps_its_nucleotides():
    """Curated pseudogenes (gene type `pseudogene`) carry CDSs but no
    functional protein: they stay out of the proteome, not out of `seq gff`."""
    gff = _model_gff("o_1", [(1, 9, 0)]) + _model_gff(
        "o_pseudogene1", [(10, 18, 0)]
    ).replace("\tgene\t", "\tpseudogene\t")
    seq = "ATGGCTTAA" + "ATGTAAGCT"
    assert set(_proteins(gff, seq)) == {"o_1"}
    nts = ntmain(gff2list(gff, path=False), {"s1": {"sequence": seq}})
    assert set(nts) == {"o_1", "o_pseudogene1"}
