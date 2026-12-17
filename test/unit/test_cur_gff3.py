#! /usr/bin/env python3
"""GFF3-input curation (predb.gff_mngr -> cur_gff3 -> rename_and_organize) and
protein generation, on an NCBI-style GFF3 with alternate transcripts and
overlapping genes. Alternate transcripts are grouped only by the source's
Parent hierarchy, never by coordinate overlap."""
import re

from Bio.Seq import Seq

from mycotools.lib.biotools import gff2list
from mycotools.mtdb import predb
from mycotools.seq.gff import aamain


def _place(length, plus=(), minus=()):
    seq = ["C"] * length
    for start, coding in list(plus) + [
        (s, str(Seq(c).reverse_complement())) for s, c in minus
    ]:
        seq[start - 1 : start - 1 + len(coding)] = coding
    return "".join(seq)


def _row(t, s, e, strand, attrs, phase="."):
    return f"s1\tGenbank\t{t}\t{s}\t{e}\t.\t{strand}\t{phase}\t{attrs}"


def _gene(gene, strand, span, transcripts):
    """NCBI-style lines: gene, then per transcript an mRNA, one exon, one CDS.
    `transcripts` = [(rna_span, cds_span, n)] -> XM_n / XP_n."""
    lines = [
        _row("gene", *span, strand, f"ID=gene-{gene};Name={gene};gbkey=Gene;"
             f"gene_biotype=protein_coding;locus_tag={gene}")
    ]
    for rna_span, cds_span, n in transcripts:
        lines += [
            _row("mRNA", *rna_span, strand, f"ID=rna-XM_{n};Parent=gene-{gene};"
                 f"gbkey=mRNA;locus_tag={gene};transcript_id=XM_{n}"),
            _row("exon", *rna_span, strand, f"ID=exon-XM_{n}-1;Parent=rna-XM_{n};"
                 f"gbkey=mRNA;locus_tag={gene};transcript_id=XM_{n}"),
            _row("CDS", *cds_span, strand, f"ID=cds-XP_{n};Parent=rna-XM_{n};"
                 f"Name=XP_{n};gbkey=CDS;locus_tag={gene};protein_id=XP_{n}", "0"),
        ]
    return lines


# A (+) and B (-) share UTR sequence; C has two transcripts; D overlaps C on
# the same strand but is its own gene in the source and must stay separate
NCBI_GFF3 = "\n".join(
    ["##gff-version 3"]
    + _gene("A", "+", (100, 400), [((100, 400), (150, 158), 1)])
    + _gene("B", "-", (350, 700), [((350, 700), (500, 508), 2)])
    + _gene("C", "+", (1000, 1500), [((1000, 1300), (1150, 1158), 3),
                                     ((1100, 1500), (1200, 1211), 4)])
    + _gene("D", "+", (1450, 1900), [((1450, 1900), (1700, 1708), 5)])
) + "\n"
SEQ = _place(
    2000,
    plus=[(150, "ATGGCTTAA"), (1150, "ATGCCCTAA"), (1200, "ATGTGGTGGTAA"),
          (1700, "ATGCATTAA")],
    minus=[(500, "ATGAAATAA")],
)


def _attr(entry, key):
    hit = re.search(rf"(?:^|;){key}=([^;]+)", entry["attributes"])
    return hit[1] if hit else None


def _curate(tmp_path):
    out = tmp_path / "test1.gff3"
    predb.gff_mngr("test1", gff2list(NCBI_GFF3, path=False), str(out), "ncbi", "GCA_1")
    return gff2list(str(out))


def test_gff3_genes_follow_the_source_hierarchy_not_overlap(tmp_path):
    gff3 = _curate(tmp_path)
    assert {e["seqid"] for e in gff3} == {"test1_s1"}
    genes = {
        frozenset(_attr(e, "Alias").split("|")): (e["start"], e["end"], e["strand"])
        for e in gff3
        if e["type"] == "gene"
    }
    assert genes == {
        frozenset({"test1_XP_1"}): (100, 400, "+"),
        frozenset({"test1_XP_2"}): (350, 700, "-"),
        frozenset({"test1_XP_3", "test1_XP_4"}): (1000, 1500, "+"),
        frozenset({"test1_XP_5"}): (1450, 1900, "+"),
    }


def test_gff3_transcripts_parents_and_strands(tmp_path):
    gff3 = _curate(tmp_path)
    gene_ids = {_attr(e, "ID"): e for e in gff3 if e["type"] == "gene"}
    rnas = {_attr(e, "ID"): e for e in gff3 if e["type"] == "mRNA"}
    assert len(rnas) == 5
    for rna in rnas.values():
        gene = gene_ids[_attr(rna, "Parent")]
        assert _attr(rna, "Alias") in _attr(gene, "Alias").split("|")
        assert rna["strand"] == gene["strand"]
    for entry in gff3:
        assert entry["attributes"].count("Parent=") == (entry["type"] != "gene")
        if entry["type"] in {"exon", "CDS"}:
            rna = rnas[_attr(entry, "Parent")]
            assert _attr(rna, "Alias") == _attr(entry, "Alias")
            assert entry["strand"] == rna["strand"]


def test_gff3_proteins(tmp_path):
    prots = aamain(_curate(tmp_path), {"test1_s1": {"sequence": SEQ}})
    assert {k: v["sequence"] for k, v in prots.items()} == {
        "test1_XP_1": "MA*",
        "test1_XP_2": "MK*",
        "test1_XP_3": "MP*",
        "test1_XP_4": "MWW*",
        "test1_XP_5": "MH*",
    }
