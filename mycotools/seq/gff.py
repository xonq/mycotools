#! /usr/bin/env python3

import logging
import re
import sys
import argparse
from Bio.Seq import Seq
from Bio.Data import CodonTable
from mycotools.lib.dbtools import mtdb, primary_db
from mycotools.lib.biotools import fa2dict, gff2list, gff3_comps, dict2fa
from mycotools.lib.kontools import format_path, stdin2str, setup_logging

logger = logging.getLogger(__name__)


def sort_gene(sorting_group):

    out_group = []
    for entryType in ["gene", "mrna", "trna", "rrna", "exon", "cds"]:
        todel = []
        for i, entry in enumerate(sorting_group):
            if entry["type"].lower() == entryType:
                out_group.append(entry)
                todel.append(i)
        for i in reversed(todel):
            sorting_group.pop(i)

    for entry in sorting_group:
        out_group.append(entry)

    return out_group


def sort_contig(contigData):

    coordinates = {}
    for gene in contigData:
        t_coords = []
        for entry in contigData[gene]:
            t_coords.extend([int(entry["start"]), int(entry["end"])])
        coordinates[gene] = min(t_coords)
    coordinates = {
        k: v for k, v in sorted(coordinates.items(), key=lambda item: item[1])
    }
    outContig = []
    for gene in coordinates:
        outContig.extend(contigData[gene])

    return outContig


def sort_gff(unsorted_gff, idComp):

    sorting_groups = {}
    for i, entry in enumerate(unsorted_gff):
        seqid = entry["seqid"]
        if seqid not in sorting_groups:
            sorting_groups[seqid] = {}
        gene = idComp.search(entry["attributes"])[1]
        gene = re.sub(r"(.*?_\d+).*", r"\1", gene)
        if gene not in sorting_groups[seqid]:
            sorting_groups[seqid][gene] = []
        sorting_groups[seqid][gene].append(entry)

    sortedGff = []
    for seqid in sorting_groups:
        contigData = {}
        for gene in sorting_groups[seqid]:
            contigData[gene] = sort_gene(sorting_groups[seqid][gene])
        sortedGff.extend(sort_contig(contigData))

    return sortedGff


def sort_main(gff):

    id_comp = re.compile(gff3_comps()["id"])
    gff = sort_gff(gff, id_comp)

    return gff


def grab_cds(gff_dicts, spacer="\t", pseudogenes=True):
    """Grab CDSs that are associated with genes. gff_dicts is a
    mycotools.lib.biotools gff2list() list. `pseudogenes=False` drops the CDSs
    of `pseudogene`-typed genes, which do not encode a functional protein"""

    mrnas, genes, warning, ome = [], [], False, None
    pseudo_aliases = set()
    for entry in gff_dicts:
        if entry["type"] == "mRNA":
            try:
                alias = re.search(gff3_comps()["Alias"], entry["attributes"])[1]
                if not ome:
                    ome = alias[: alias.find("_")]
            except TypeError:
                raise TypeError(str(entry))
            mrnas.extend(alias.split("|"))  # account for posttranslational mods
        elif "gene" in entry["type"]:
            try:
                alias = re.search(gff3_comps()["Alias"], entry["attributes"])[1]
                genes.extend(alias.split("|"))
                if entry["type"] == "pseudogene":
                    pseudo_aliases.update(alias.split("|"))
            except TypeError:
                if not warning and ome:
                    logger.warning(spacer + "" + str(ome) + " missing aliases")
                    warning = True
                raise TypeError(str(entry))

    gene_set = set(genes)
    if not pseudogenes:
        gene_set -= pseudo_aliases
    mrna_set = set(x for x in mrnas if x in gene_set)
    out_cds = []
    for entry in gff_dicts:
        if entry["type"] == "CDS":
            alias = re.search(gff3_comps()["Alias"], entry["attributes"])[1]
            if alias in mrna_set:
                out_cds.append(entry)

    return out_cds


def order_neg_dict(neg_dict):

    for seqid in neg_dict:
        for gene in neg_dict[seqid]:
            for cds in neg_dict[seqid][gene]:
                cds.sort(reverse=True)
            neg_dict[seqid][gene] = sorted(
                neg_dict[seqid][gene], key=lambda x: x[0], reverse=True
            )

    return neg_dict


def grab_coords(cdss):

    pos_dict, neg_dict = {}, {}
    for entry in cdss:
        gene = re.search(gff3_comps()["Alias"], entry["attributes"])[1]
        seqid = entry["seqid"]
        if entry["strand"].rstrip() == "+":
            if seqid not in pos_dict:
                pos_dict[seqid], pos_dict[seqid][gene] = {}, []
            elif gene not in pos_dict[seqid]:
                pos_dict[seqid][gene] = []
            pos_dict[seqid][gene].append([int(entry["start"]) - 1, int(entry["end"])])
        elif entry["strand"].rstrip() == "-":
            if seqid not in neg_dict:
                neg_dict[seqid], neg_dict[seqid][gene] = {}, []
            elif gene not in neg_dict[seqid]:
                neg_dict[seqid][gene] = []
            neg_dict[seqid][gene].append([int(entry["start"]), int(entry["end"])])

    return pos_dict, order_neg_dict(neg_dict)


#: translation parameters for a model whose GFF says nothing to the contrary:
#: reading starts at the first coding base, standard code, start not asserted
DEFAULT_TRANSLATION = {"phase": 0, "table": 1, "complete_start": False}

_TRANSL_TABLE = re.compile(r"(?:^|;)transl_table=(\d+)")
# NCBI-style annotation states partiality explicitly (`partial`, and
# `start_range`/`end_range` on the partial end), so for it the absence of that
# markup means a model is complete
_PARTIAL_MARKUP = re.compile(r"(?:^|;)(?:start_range|end_range|partial)=|(?:^|;)gbkey=")


def translate_cds(nt_seq, phase=0, table=1, complete_start=False):
    """Translate a spliced CDS as the annotation specifies.

    * `phase` (of the 5'-most CDS) bases are skipped before the first codon -
      a 5'-partial model does not begin on a codon boundary.
    * `table` is the NCBI genetic code (e.g. 12 for the CTG clade, 3/4 for
      fungal mitochondria).
    * A trailing partial codon (a 3'-partial model) is translated when its
      known bases determine the amino acid regardless of the missing ones.
    * `complete_start`: the model is known to begin at its start codon, so an
      alternative start codon (e.g. CTG/TTG) is translated as M."""
    nt_seq = nt_seq[phase:]
    tail = len(nt_seq) % 3
    body = nt_seq[: len(nt_seq) - tail]
    prot = str(Seq(body).translate(table=table))
    if tail:
        last = str(Seq(nt_seq[-tail:] + "N" * (3 - tail)).translate(table=table))
        if last != "X":
            prot += last
    if complete_start and len(body) >= 3:
        start_codons = CodonTable.unambiguous_dna_by_id[table].start_codons
        if body[:3].upper() in start_codons:
            prot = "M" + prot[1:]
    return prot


def translation_info(gff_dicts, cdss, table=1):
    """Return {alias: {phase, table, complete_start}} for each translated model.

    The phase is that of the model's 5'-most CDS. The genetic code is the CDS
    `transl_table` attribute when present, else `table`. A model's start is
    only treated as complete when the annotation marks partial ends at all
    (NCBI-style) and this model carries no partial marker on its 5' end;
    sources without that markup cannot distinguish a 5'-partial model that
    happens to begin in frame from a complete one."""
    marked = any(_PARTIAL_MARKUP.search(e["attributes"]) for e in gff_dicts)
    by_alias = {}
    for entry in cdss:
        alias = re.search(gff3_comps()["Alias"], entry["attributes"])[1]
        by_alias.setdefault(alias, []).append(entry)

    five_prime_partial = set()
    if marked:
        for entry in gff_dicts:
            if entry["type"] not in {"mRNA", "CDS"}:
                continue
            alias = re.search(gff3_comps()["Alias"], entry["attributes"])
            if alias is None or alias[1] not in by_alias:
                continue
            # start_range/end_range name the partial end in genomic order, so
            # the 5' end is start_range on + and end_range on -
            key = "end_range=" if entry["strand"].rstrip() == "-" else "start_range="
            if key in entry["attributes"]:
                five_prime_partial.add(alias[1])

    info = {}
    for alias, entries in by_alias.items():
        if entries[0]["strand"].rstrip() == "-":
            five = max(entries, key=lambda x: int(x["end"]))
        else:
            five = min(entries, key=lambda x: int(x["start"]))
        phase = int(five["phase"]) if str(five["phase"]) in {"0", "1", "2"} else 0
        code = _TRANSL_TABLE.search(five["attributes"])
        info[alias] = {
            "phase": phase,
            "table": int(code[1]) if code else table,
            "complete_start": marked
            and phase == 0
            and alias not in five_prime_partial,
        }
    return info


def translate_pos(contig_seq, postig_dict, info=None):

    info = info or {}
    genes_fa_dict = {}
    for gene in postig_dict:
        nt_seq = "".join([contig_seq[x[0] : x[1]] for x in postig_dict[gene]])
        genes_fa_dict[gene] = {
            "sequence": translate_cds(nt_seq, **info.get(gene, DEFAULT_TRANSLATION)),
            "description": "",
        }

    return genes_fa_dict


def translate_neg(rev_seq, negtig_dict, info=None):

    info = info or {}
    genes_fa_dict = {}
    seqlen = len(rev_seq.rstrip())
    for gene in negtig_dict:
        nt_seq = "".join(
            [rev_seq[seqlen - x[0] : seqlen - x[1] + 1] for x in negtig_dict[gene]]
        )
        genes_fa_dict[gene] = {
            "sequence": translate_cds(nt_seq, **info.get(gene, DEFAULT_TRANSLATION)),
            "description": "",
        }

    return genes_fa_dict


def nt_pos(contig_seq, postig_dict):

    genes_fa_dict = {}
    for gene in postig_dict:
        genes_fa_dict[gene] = {
            "sequence": "".join([contig_seq[x[0] : x[1]] for x in postig_dict[gene]]),
            "description": "",
        }

    return genes_fa_dict


def pos_plus_minus_code(genePostig_dict, plusminus, contig_seq, plus=True, minus=True):
    geneDict = {"sequence": "", "description": ""}
    minimumList = []
    for x in genePostig_dict:
        minimumList.extend(x)
        geneDict["sequence"] += contig_seq[x[0] : x[1]]
    minimum = min(minimumList)
    maximum = max(minimumList)
    if minus:
        if minimum:
            if minimum - plusminus > 0:
                geneDict["sequence"] = (
                    contig_seq[minimum - plusminus : minimum] + geneDict["sequence"]
                )
                geneDict["description"] = "-" + str(plusminus)
            else:
                geneDict["sequence"] = contig_seq[0:minimum] + geneDict["sequence"]
                geneDict["description"] = "-" + str(minimum)
    if plus:
        geneDict["sequence"] += contig_seq[maximum + 1 : maximum + plusminus + 1]
        if len(contig_seq) < maximum + plusminus:
            geneDict["description"] += "+" + str(len(contig_seq) - maximum)
        else:
            geneDict["description"] += "+" + str(plusminus)
    return geneDict


def pos_plus_minus(genePostig_dict, plusminus, contig_seq, plus=True, minus=True):
    minimumList = []
    for x in genePostig_dict:
        minimumList.extend(x)
    minimum = min(minimumList)
    maximum = max(minimumList)

    geneDict = {"sequence": "", "description": ""}
    if minus:
        if minimum - plusminus > 0:
            geneDict["sequence"] = contig_seq[minimum - plusminus : maximum + 1]
            if plusminus:
                geneDict["description"] = "-" + str(plusminus)
        else:
            geneDict["sequence"] = contig_seq[: maximum + 1]
            if plusminus:
                geneDict["description"] = "-" + str(minimum)
    if plus:
        geneDict["sequence"] += contig_seq[maximum + 1 : maximum + 1 + plusminus]
        if plusminus:
            if maximum + plusminus > len(contig_seq):
                if geneDict["description"]:
                    geneDict["description"] += ";"
                geneDict["description"] += "+" + str(len(contig_seq) - maximum)
            else:
                if geneDict["description"]:
                    geneDict["description"] += ";"
                geneDict["description"] += "+" + str(plusminus)
    return geneDict


def nt_pos_noncode(contig_seq, postig_dict, plusminus=0):

    genes_fa_dict = {}
    for i, gene in enumerate(list(postig_dict.keys())):
        genes_fa_dict[gene] = {"sequence": "", "description": ""}
        if plusminus:
            genes_fa_dict[gene] = pos_plus_minus(
                postig_dict[gene], plusminus, contig_seq
            )
        else:
            minimumList = []
            for x in postig_dict[gene]:
                minimumList.extend(x)
            minimum = min(minimumList)
            maximum = max(minimumList)

            genes_fa_dict[gene]["sequence"] = contig_seq[minimum:maximum]

    return genes_fa_dict


def neg_plus_minus_code(
    geneNegtig_dict, seqlen, plusminus, rev_seq, plus=True, minus=True
):
    minimumList, geneDict = [], {"sequence": "", "description": ""}
    for x in geneNegtig_dict:
        minimumList.extend(x)
        geneDict["sequence"] += rev_seq[seqlen - x[0] : seqlen - x[1] + 1]
    minimum = min(minimumList)
    maximum = max(minimumList)
    if minus:
        if maximum + plusminus < seqlen:
            geneDict["sequence"] = (
                rev_seq[seqlen - maximum - plusminus : seqlen - maximum]
                + geneDict["sequence"]
            )
            geneDict["description"] = "-" + str(plusminus) + ";+"
        else:
            geneDict["sequence"] = rev_seq[: seqlen - maximum] + geneDict["sequence"]
            geneDict["description"] = "-" + str(seqlen - maximum) + ";+"
    if plus:
        if minimum - plusminus > 0:
            geneDict["sequence"] += rev_seq[
                seqlen - minimum + 1 : seqlen - minimum + plusminus + 1
            ]
            geneDict["description"] += str(plusminus)
        else:
            geneDict["sequence"] += rev_seq[seqlen - minimum + 1 :]
            geneDict["description"] += str(seqlen - minimum)
    return geneDict


def neg_plus_minus(neg_gene, seqlen, plusminus, rev_seq, plus=True, minus=True):
    minimumList = []
    for x in neg_gene:
        minimumList.extend(x)
    minimum = min(minimumList)
    maximum = max(minimumList)

    geneDict = {"sequence": "", "description": ""}
    if minus:
        if maximum + plusminus < seqlen:
            geneDict["sequence"] = rev_seq[
                seqlen - maximum - plusminus : seqlen - maximum
            ]
            if plusminus:
                geneDict["description"] = "-" + str(plusminus)
        else:
            geneDict["sequence"] = rev_seq[: seqlen - maximum]
            if plusminus:
                geneDict["description"] = "-" + str(seqlen - maximum)
    if plus:
        if minimum - plusminus > 0:
            geneDict["sequence"] += rev_seq[
                seqlen - maximum : seqlen - minimum + plusminus + 1
            ]
            if plusminus:
                if geneDict["description"]:
                    geneDict["description"] += ";"
                geneDict["description"] += "+" + str(plusminus)
        else:
            geneDict["sequence"] += rev_seq[seqlen - maximum + 1 :]
            if plusminus:
                if geneDict["description"]:
                    geneDict["description"] += ";"
                geneDict["description"] += "+" + str(seqlen - minimum)
    return geneDict


def nt_neg(rev_seq, negtig_dict, plusminus=0):

    genes_fa_dict = {}
    seqlen = len(rev_seq.rstrip())
    for gene in negtig_dict:
        genes_fa_dict[gene] = {
            "sequence": "".join(
                [rev_seq[seqlen - x[0] : seqlen - x[1] + 1] for x in negtig_dict[gene]]
            ),
            "description": "",
        }

    return genes_fa_dict


def nt_neg_noncode(rev_seq, negtig_dict, plusminus=0):

    genes_fa_dict = {}
    seqlen = len(rev_seq.rstrip())
    for gene in negtig_dict:
        if plusminus:
            genes_fa_dict[gene] = neg_plus_minus(
                negtig_dict[gene], plusminus, seqlen, rev_seq
            )
        else:
            minimumList = []
            for x in negtig_dict[gene]:
                minimumList.extend(x)
            minimum = min(minimumList)
            maximum = max(minimumList)

            genes_fa_dict[gene] = {
                "sequence": rev_seq[seqlen - maximum : seqlen - minimum + 1],
                "description": "",
            }

    return genes_fa_dict


def ntmain(
    gff_dicts,
    assem_dict,
    coding=True,
    flanks=True,
    fullRegion=False,
    plusminus=0,
    spacer="\t",
):

    if fullRegion:
        flanks, coding = True, False
    contig_dict, contig_info, genes_fa_dict, geneOrder = {}, {}, {}, {}
    cdss = grab_cds(sort_main(gff_dicts), spacer=spacer)
    for cds in cdss:
        seqid = cds["seqid"]
        if seqid not in contig_dict:
            contig_dict[seqid] = []
            geneOrder[seqid] = []
        contig_dict[seqid].append(cds)
        gene = re.search(gff3_comps()["Alias"], cds["attributes"])[1]
        if gene not in set(geneOrder[seqid]):
            geneOrder[seqid].append(gene)
    for seqid in contig_dict:
        contig_info[seqid] = [
            (
                re.search(gff3_comps()["Alias"], contig_dict[seqid][0]["attributes"])[
                    1
                ],
                contig_dict[seqid][0]["strand"],
            ),
            (
                re.search(gff3_comps()["Alias"], contig_dict[seqid][-1]["attributes"])[
                    1
                ],
                contig_dict[seqid][-1]["strand"],
            ),
        ]

    pos_dict, neg_dict = grab_coords(cdss)

    contig_fa_dict, startFlanks, endFlanks = (
        {seqid: {} for seqid in contig_info},
        {},
        {},
    )
    if flanks:
        if coding:
            for seqid in contig_info:
                startGene, startStrand = (
                    contig_info[seqid][0][0],
                    contig_info[seqid][0][1],
                )
                endGene, endStrand = contig_info[seqid][1][0], contig_info[seqid][1][1]
                if startGene == endGene:
                    if startStrand == "+":
                        startFlanks[seqid] = pos_plus_minus_code(
                            pos_dict[seqid][startGene],
                            plusminus,
                            assem_dict[seqid]["sequence"],
                        )
                        del pos_dict[seqid][startGene]
                    else:
                        rev_comp = str(
                            Seq(assem_dict[seqid]["sequence"]).reverse_complement()
                        )
                        startFlanks[seqid] = neg_plus_minus_code(
                            neg_dict[seqid][startGene],
                            len(rev_comp),
                            plusminus,
                            rev_comp,
                        )
                        del neg_dict[seqid][startGene]
                    continue
                if startStrand == "+":
                    startFlanks[seqid] = pos_plus_minus_code(
                        pos_dict[seqid][startGene],
                        plusminus,
                        assem_dict[seqid]["sequence"],
                        plus=False,
                    )
                    del pos_dict[seqid][startGene]
                else:
                    rev_comp = str(
                        Seq(assem_dict[seqid]["sequence"]).reverse_complement()
                    )
                    startFlanks[seqid] = neg_plus_minus_code(
                        neg_dict[seqid][startGene],
                        len(rev_comp),
                        plusminus,
                        rev_comp,
                        plus=False,
                    )
                    del neg_dict[seqid][startGene]
                if endStrand == "+":
                    endFlanks[seqid] = pos_plus_minus_code(
                        pos_dict[seqid][endGene],
                        plusminus,
                        assem_dict[seqid]["sequence"],
                        minus=False,
                    )
                    del pos_dict[seqid][endGene]
                else:
                    rev_comp = str(
                        Seq(assem_dict[seqid]["sequence"]).reverse_complement()
                    )
                    endFlanks[seqid] = neg_plus_minus_code(
                        neg_dict[seqid][endGene],
                        len(rev_comp),
                        plusminus,
                        rev_comp,
                        minus=False,
                    )
                    del neg_dict[seqid][endGene]
        else:
            for seqid in contig_info:
                startGene, startStrand = (
                    contig_info[seqid][0][0],
                    contig_info[seqid][0][1],
                )
                endGene, endStrand = contig_info[seqid][1][0], contig_info[seqid][1][1]

                if startGene == endGene:
                    if startStrand == "+":
                        startFlanks[seqid] = pos_plus_minus(
                            pos_dict[seqid][startGene],
                            plusminus,
                            assem_dict[seqid]["sequence"],
                        )
                        del pos_dict[seqid][startGene]
                    else:
                        rev_comp = str(
                            Seq(assem_dict[seqid]["sequence"]).reverse_complement()
                        )
                        startFlanks[seqid] = neg_plus_minus(
                            neg_dict[seqid][startGene],
                            len(rev_comp),
                            plusminus,
                            rev_comp,
                        )
                        del neg_dict[seqid][startGene]
                    continue

                elif fullRegion:
                    region = []
                    if startStrand == "+":
                        region.append(min(pos_dict[seqid][startGene]))
                    else:
                        region.append(min(neg_dict[seqid][startGene]))
                    if endStrand == "+":
                        region.append(max(pos_dict[seqid][endGene]))
                    else:
                        region.append(max(neg_dict[seqid][endGene]))
                    name = startGene + "-" + endGene
                    genes_fa_dict[name + "_sense"] = pos_plus_minus(
                        region, plusminus, assem_dict[seqid]["sequence"]
                    )
                    rev_comp = str(
                        Seq(assem_dict[seqid]["sequence"]).reverse_complement()
                    )
                    genes_fa_dict[name + "_antisense"] = neg_plus_minus(
                        region, len(rev_comp), plusminus, rev_comp
                    )

                if startStrand == "+":
                    startFlanks[seqid] = pos_plus_minus(
                        pos_dict[seqid][startGene],
                        plusminus,
                        assem_dict[seqid]["sequence"],
                        plus=False,
                    )
                    del pos_dict[seqid][startGene]
                else:
                    rev_comp = str(
                        Seq(assem_dict[seqid]["sequence"]).reverse_complement()
                    )
                    startFlanks[seqid] = neg_plus_minus(
                        neg_dict[seqid][startGene],
                        len(rev_comp),
                        plusminus,
                        rev_comp,
                        plus=False,
                    )
                    del neg_dict[seqid][startGene]
                if endStrand == "+":
                    endFlanks[seqid] = pos_plus_minus(
                        pos_dict[seqid][endGene],
                        plusminus,
                        assem_dict[seqid]["sequence"],
                        minus=False,
                    )
                    del pos_dict[seqid][endGene]
                else:
                    rev_comp = str(
                        Seq(assem_dict[seqid]["sequence"]).reverse_complement()
                    )
                    endFlanks[seqid] = neg_plus_minus(
                        neg_dict[seqid][endGene],
                        len(rev_comp),
                        plusminus,
                        rev_comp,
                        minus=False,
                    )
                    del neg_dict[seqid][endGene]

        if coding:
            for contig in contig_fa_dict:
                if contig in pos_dict:
                    contig_fa_dict[contig] = {
                        **nt_pos(assem_dict[contig]["sequence"], pos_dict[contig]),
                        **contig_fa_dict[contig],
                    }
                if contig in neg_dict:
                    rev_comp = str(
                        Seq(assem_dict[contig]["sequence"]).reverse_complement()
                    )
                    contig_fa_dict[contig] = {
                        **nt_neg(rev_comp, neg_dict[contig]),
                        **contig_fa_dict[contig],
                    }
        elif not fullRegion:
            for contig in contig_fa_dict:
                if contig in pos_dict:
                    contig_fa_dict[contig] = {
                        **nt_pos_noncode(
                            assem_dict[contig]["sequence"], pos_dict[contig]
                        ),
                        **contig_fa_dict[contig],
                    }
                if contig in neg_dict:
                    rev_comp = str(
                        Seq(assem_dict[contig]["sequence"]).reverse_complement()
                    )
                    contig_fa_dict[contig] = {
                        **nt_neg_noncode(rev_comp, neg_dict[contig]),
                        **contig_fa_dict[contig],
                    }
    if not fullRegion:
        for contig in geneOrder:
            if contig in startFlanks:
                genes_fa_dict[geneOrder[contig][0]] = startFlanks[contig]
            for gene in geneOrder[contig][1:-1]:
                genes_fa_dict[gene] = contig_fa_dict[contig][gene]
            if contig in endFlanks:
                genes_fa_dict[geneOrder[contig][-1]] = endFlanks[contig]

    return genes_fa_dict


def aamain(gff_dicts, assem_dict, spacer="\t", table=1):
    """Translate the proteins of a MycotoolsDB GFF3. `table` is the genetic
    code for CDSs that do not state their own `transl_table`."""

    cdss = grab_cds(gff_dicts, spacer, pseudogenes=False)
    pos_dict, neg_dict = grab_coords(cdss)
    info = translation_info(gff_dicts, cdss, table=table)

    genes_fa_dict = {}
    for contig in pos_dict:
        genes_fa_dict = {
            **translate_pos(assem_dict[contig]["sequence"], pos_dict[contig], info),
            **genes_fa_dict,
        }
    for contig in neg_dict:
        rev_comp = str(Seq(assem_dict[contig]["sequence"]).reverse_complement())
        genes_fa_dict = {
            **translate_neg(rev_comp, neg_dict[contig], info),
            **genes_fa_dict,
        }

    return genes_fa_dict


def cli():

    parser = argparse.ArgumentParser(
        description="Inputs MycoDB compatible gff3, assembly (optional), "
        + "and outputs nucleotides/proteins. Use an abstracted gene gff "
        + "(`mtdb accession gff`) to only output a smaller set of gene(s)."
    )
    parser.add_argument("-g", "--gff", help='"-" for stdin', required=True)
    parser.add_argument("-n", "--nucleotide", action="store_true")
    parser.add_argument("-p", "--protein", action="store_true")
    parser.add_argument("-a", "--assembly")
    parser.add_argument("-i", "--intergenic", action="store_true", help="-n only")
    parser.add_argument("-nc", "--noncoding", action="store_true", help="-n only")
    parser.add_argument("-pm", "--plusminus", default=0, type=int, help="-n only")
    parser.add_argument(
        "-af", "--all_flanks", action="store_true", help="-n and -nc only"
    )
    args = parser.parse_args()
    setup_logging(verbose=getattr(args, "verbose", False))

    if args.gff == "-":
        data = stdin2str()
        input_gff = gff2list(data, path=False)
    else:
        input_gff = gff2list(format_path(args.gff))
    if args.assembly:
        assembly_dicts = {"input": fa2dict(format_path(args.assembly))}
        gff_dicts = {"input": input_gff}
    else:
        db = mtdb(primary_db()).set_index("ome")
        gff_dicts, assembly_dicts = {}, {}
        try:
            for line in input_gff:
                gene = re.search(gff3_comps()["Alias"], line["attributes"])[1]
                ome = re.search(r"(.*?)_", gene)[1]
                if ome not in gff_dicts:
                    gff_dicts[ome] = []
                    assembly_dicts[ome] = fa2dict(db[ome]["fna"])
                gff_dicts[ome].append(line)
        except IndexError:
            logger.error("" + args.gff + " is incompatible with MycotoolsDB")
            sys.exit(1)

    if args.protein:
        for ome in gff_dicts:
            print(dict2fa(aamain(gff_dicts[ome], assembly_dicts[ome])), flush=True)
    else:
        for ome in assembly_dicts:
            print(
                dict2fa(
                    ntmain(
                        gff_dicts[ome],
                        assembly_dicts[ome],
                        not args.noncoding,
                        not args.all_flanks,
                        args.intergenic,
                        args.plusminus,
                    )
                ),
                flush=True,
            )

    sys.exit(0)


if __name__ == "__main__":
    cli()
