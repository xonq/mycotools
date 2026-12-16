#! /usr/bin/env python3
"""Unit tests for mycotools.utils.gff2gff3: merging alternate transcripts of
JGI GFF2 gene models (resolve_alternate_splicing)."""
import re

from mycotools.utils import gff2gff3


def _model(seqid, start, end, strand, prot):
    """The gene/mRNA/CDS entries gff2gff3() emits for one JGI GFF2 model."""
    alias = f"ome_{prot}"
    base = dict(seqid=seqid, source="JGI", score=".", strand=strand, start=start, end=end)
    return [
        {**base, "type": "gene", "phase": ".",
         "attributes": f"ID=gene_{prot};Name=jgi.p|X|{prot};proteinId={prot};Alias={alias}"},
        {**base, "type": "mRNA", "phase": ".",
         "attributes": f"ID=mRNA_{prot};Parent=gene_{prot};Alias={alias}"},
        {**base, "type": "CDS", "phase": "0",
         "attributes": f"ID=CDS_{prot}_1;Parent=mRNA_{prot};Alias={alias}"},
    ]


def _alias(entry):
    return re.search(r"Alias=([^;]+)", entry["attributes"])[1]


def _genes(gff):
    return {_alias(e): (e["start"], e["end"], e["strand"]) for e in gff if e["type"] == "gene"}


def _parent(gff, prot):
    rna = next(e for e in gff if e["type"] == "mRNA" and _alias(e) == f"ome_{prot}")
    return re.search(r"Parent=([^;]+)", rna["attributes"])[1]


def test_opposite_strand_overlap_is_not_merged():
    """Antisense genes sharing UTR sequence are distinct genes."""
    gff = _model("s1", 100, 500, "+", 1) + _model("s1", 400, 900, "-", 2)
    out = gff2gff3.resolve_alternate_splicing(gff)
    assert _genes(out) == {"ome_1": (100, 500, "+"), "ome_2": (400, 900, "-")}
    assert _parent(out, 2) == "gene_2"
    assert len(out) == 6


def test_same_strand_overlap_merges_as_alternate_transcripts():
    gff = _model("s1", 100, 500, "+", 1) + _model("s1", 300, 900, "+", 2)
    out = gff2gff3.resolve_alternate_splicing(gff)
    assert _genes(out) == {"ome_1|ome_2": (100, 900, "+")}
    assert _parent(out, 2) == "gene_1"
    assert len(out) == 5  # only model 2's gene feature is dropped


def test_overlap_on_different_sequences_is_not_merged():
    gff = _model("s1", 100, 500, "+", 1) + _model("s2", 100, 500, "+", 2)
    assert len(_genes(gff2gff3.resolve_alternate_splicing(gff))) == 2


def test_abutting_models_are_not_merged():
    gff = _model("s1", 100, 500, "+", 1) + _model("s1", 500, 900, "+", 2)
    assert len(_genes(gff2gff3.resolve_alternate_splicing(gff))) == 2


def test_bridging_model_joins_one_locus_and_deletes_nothing_else():
    """Model 3 overlaps 1 and 2, which do not overlap each other. Listed in the
    order 1, 2, 3, the old forward-only grouping put model 3 in two groups and
    deleted its gene twice - the second deletion removing the next entry, an
    unrelated model's mRNA."""
    gff = (
        _model("s1", 100, 300, "+", 1)
        + _model("s1", 400, 600, "+", 2)
        + _model("s1", 250, 450, "+", 3)
        + _model("s1", 2000, 2500, "+", 4)
    )
    n_in = len(gff)  # resolve_alternate_splicing edits its input in place
    out = gff2gff3.resolve_alternate_splicing(gff)
    assert _genes(out) == {
        "ome_1|ome_2|ome_3": (100, 600, "+"),
        "ome_4": (2000, 2500, "+"),
    }
    # every mRNA and CDS survives; only the two absorbed gene features go
    assert sum(e["type"] == "mRNA" for e in out) == 4
    assert sum(e["type"] == "CDS" for e in out) == 4
    assert len(out) == n_in - 2
    assert {_parent(out, p) for p in (1, 2, 3)} == {"gene_1"}


def test_overlapping_gene_groups_strand_aware():
    groups = gff2gff3.overlapping_gene_groups(
        [
            ("s1", "+", 1, 10, "a"),
            ("s1", "-", 5, 15, "b"),
            ("s1", "+", 8, 20, "c"),
            ("s1", "-", 30, 40, "d"),
        ]
    )
    assert groups == [["a", "c"]]


# a two-exon minus-strand model as JGI GeneCatalog GFF2 writes it
JGI_GFF2 = (
    'scaffold_1\tJGI\texon\t100\t200\t.\t-\t.\tname "gw1.1.1.1"; transcriptId 11\n'
    'scaffold_1\tJGI\tCDS\t100\t200\t.\t-\t0\tname "gw1.1.1.1"; proteinId 22; exonNumber 2\n'
    'scaffold_1\tJGI\tstop_codon\t100\t102\t.\t-\t0\tname "gw1.1.1.1"\n'
    'scaffold_1\tJGI\texon\t300\t400\t.\t-\t.\tname "gw1.1.1.1"; transcriptId 11\n'
    'scaffold_1\tJGI\tCDS\t300\t400\t.\t-\t0\tname "gw1.1.1.1"; proteinId 22; exonNumber 1\n'
    'scaffold_1\tJGI\tstart_codon\t398\t400\t.\t-\t0\tname "gw1.1.1.1"\n'
)


def test_jgi_gff2_exons_carry_a_single_parent():
    """Exons were written with `Parent=` twice: once on the first pass and
    again when their Alias was resolved."""
    from mycotools.lib.biotools import gff2list

    gff3, errors = gff2gff3.main(gff2list(JGI_GFF2, path=False), "test1", "Test1")
    assert errors == {"ob": [], "nr": []}
    rna_ids = {
        re.search(r"ID=([^;]+)", e["attributes"])[1] for e in gff3 if e["type"] == "mRNA"
    }
    assert rna_ids == {"mrna_test1_22"}
    exons = [e for e in gff3 if e["type"] == "exon"]
    assert len(exons) == 2
    for entry in gff3:
        assert entry["attributes"].count("Parent=") == (entry["type"] != "gene")
    for entry in exons + [e for e in gff3 if e["type"] == "CDS"]:
        assert re.search(r"Parent=([^;]+)", entry["attributes"])[1] in rna_ids
