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
