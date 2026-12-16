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


# --------------------------------------------------------------------------- #
# raw JGI GFF2 -> GFF3 -> proteins, with overlapping models
# --------------------------------------------------------------------------- #
from Bio.Seq import Seq

from mycotools.lib.biotools import gff2list
from mycotools.seq.gff import aamain


def _place(length, plus=(), minus=()):
    """A sequence of `length` C's with coding sequences written in at 1-based
    starts: `plus`/`minus` = [(start, coding_sequence)], minus-strand ones
    reverse complemented in place."""
    seq = ["C"] * length
    for start, coding in list(plus) + [
        (s, str(Seq(c).reverse_complement())) for s, c in minus
    ]:
        seq[start - 1 : start - 1 + len(coding)] = coding
    return "".join(seq)


def _gff2_model(name, strand, exon, cds, transcript, protein):
    """JGI GeneCatalog GFF2 lines for a one-exon model. `cds` includes the stop
    codon, as JGI's does."""
    lo, hi = cds
    start, stop = ((lo, lo + 2), (hi - 2, hi)) if strand == "+" else ((hi - 2, hi), (lo, lo + 2))
    row = lambda t, s, e, p, a: f"scaffold_1\tJGI\t{t}\t{s}\t{e}\t.\t{strand}\t{p}\t{a}"
    return [
        row("exon", *exon, ".", f'name "{name}"; transcriptId {transcript}'),
        row("CDS", lo, hi, "0", f'name "{name}"; proteinId {protein}; exonNumber 1'),
        row("start_codon", *start, "0", f'name "{name}"'),
        row("stop_codon", *stop, "0", f'name "{name}"'),
    ]


# A (+) and B (-) share UTR sequence (350-400) but are separate genes. C and D
# overlap on the same strand, so they are merged as alternate transcripts; the
# kept gene is D's (test1_205 sorts first) although C starts further left
OVERLAPPING_GFF2 = "\n".join(
    _gff2_model("mA", "+", (100, 400), (150, 158), 101, 201)
    + _gff2_model("mB", "-", (350, 700), (500, 508), 102, 202)
    + _gff2_model("mC", "+", (1000, 1300), (1150, 1158), 106, 206)
    + _gff2_model("mD", "+", (1100, 1500), (1200, 1211), 105, 205)
) + "\n"
OVERLAPPING_SEQ = _place(
    1600,
    plus=[(150, "ATGGCTTAA"), (1150, "ATGCCCTAA"), (1200, "ATGTGGTGGTAA")],
    minus=[(500, "ATGAAATAA")],
)


def _attr(entry, key):
    hit = re.search(rf"(?:^|;){key}=([^;]+)", entry["attributes"])
    return hit[1] if hit else None


def test_overlapping_jgi_gff2_models_curate_and_translate():
    gff3, errors = gff2gff3.main(
        gff2list(OVERLAPPING_GFF2, path=False), "test1", "Test1"
    )
    assert errors == {"ob": [], "nr": []}

    genes = {_attr(e, "Alias"): e for e in gff3 if e["type"] == "gene"}
    assert {a: (e["start"], e["end"], e["strand"]) for a, e in genes.items()} == {
        "test1_201": (100, 400, "+"),
        "test1_202": (350, 700, "-"),
        "test1_205|test1_206": (1000, 1500, "+"),
    }

    gene_ids = {_attr(e, "ID"): e for e in genes.values()}
    rnas = {_attr(e, "ID"): e for e in gff3 if e["type"] == "mRNA"}
    assert len(rnas) == 4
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

    prots = aamain(gff3, {"scaffold_1": {"sequence": OVERLAPPING_SEQ}})
    assert {k: v["sequence"] for k, v in prots.items()} == {
        "test1_201": "MA*",
        "test1_202": "MK*",
        "test1_205": "MWW*",
        "test1_206": "MP*",
    }
