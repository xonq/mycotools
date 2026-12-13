#! /usr/bin/env python3
"""`mtdb predb` GTF curation (gtf2gff3), with and without transcript lines."""
import pytest

from mycotools.lib.biotools import gff2list, list2gff
from mycotools.utils import gtf2gff3

BODY = (
    'scaf1\tm\texon\t1\t30\t.\t+\t.\tgene_id "g1"; transcript_id "g1.t1";\n'
    'scaf1\tm\tCDS\t1\t30\t.\t+\t0\tgene_id "g1"; transcript_id "g1.t1";\n'
)
TRANSCRIPT = 'scaf1\tm\ttranscript\t1\t30\t.\t+\t.\tgene_id "g1"; transcript_id "g1.t1";\n'

EXPECTED = (
    "scaf1\tm\tgene\t1\t30\t.\t+\t.\tID=gene_test1_1;Alias=test1_1\n"
    "scaf1\tm\tmRNA\t1\t30\t.\t+\t.\tID=mrna_test1_1;Parent=gene_test1_1;Alias=test1_1\n"
    "scaf1\tm\texon\t1\t30\t.\t+\t.\tID=exon0_test1_1;Parent=mrna_test1_1;Alias=test1_1\n"
    "scaf1\tm\tCDS\t1\t30\t.\t+\t0\tID=cds0_test1_1;Parent=mrna_test1_1;Alias=test1_1"
)


@pytest.mark.parametrize(
    "gtf", [pytest.param(BODY, id="inferred-rna"), pytest.param(TRANSCRIPT + BODY, id="annotated-rna")]
)
def test_gtf_curates_to_gff3(gtf):
    """An annotated transcript line used to crash add_genes (dict iterated
    without .items()) and then curate (the RNA was inserted twice)."""
    gff3 = gtf2gff3.main(gff2list(gtf, path=False), "test1")[0]
    assert list2gff(gff3, ver=None) == EXPECTED
