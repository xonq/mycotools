#! /usr/bin/env python3

# NEED to arrive at a consensus for protein and transcript IDs

import logging
import re
import sys
import argparse
from collections import defaultdict
from mycotools.lib.biotools import (
    gff2list,
    list2gff,
    gff2_comps,
    gff3_comps,
    gtf_comps,
)
from mycotools.lib.kontools import format_path, setup_logging
from mycotools.utils.gtf2gff3 import add_genes
from mycotools.utils.cur_gff3 import rename_and_organize

logger = logging.getLogger(__name__)


def gff2gff3(gff_list, ome, jgi_ome):

    comps2, exon_dict, cds_dict, out_list, gene_dict = gff2_comps(), {}, {}, [], {}
    for entry in gff_list:
        if entry["type"] == "exon":
            name = re.search(comps2["id"], entry["attributes"])[1]
            #          try:
            transcript = re.search(comps2["transcript"], entry["attributes"])[1]

            # except TypeError:
            #               print(entry['attributes'], comps2['transcript'], flush = True)
            #                sys.exit()
            if name not in exon_dict:
                exon_dict[name] = 0
            if name not in gene_dict:
                gene_dict[name] = {"protein": "", "transcript": "", "product": ""}
            gene_dict[name]["transcript"] = transcript
            exon_dict[name] += 1
            exon_id = "ID=exon_" + transcript + "_" + str(exon_dict[name])
            # no Parent yet, as with CDS: the pass below adds it from the same
            # transcript the mRNA is built from. Adding one here as well wrote
            # every exon with a duplicated `Parent=` tag
            entry["attributes"] = exon_id + ";Alias=" + name
        elif entry["type"] == "CDS":
            name = re.search(comps2["id"], entry["attributes"])[1]
            protein = re.search(comps2["prot"], entry["attributes"])[1]
            product = re.search(comps2["product"], entry["attributes"])
            if name not in cds_dict:
                cds_dict[name] = 0
            if name not in gene_dict:
                gene_dict[name] = {"protein": "", "transcript": "", "product": ""}
            if product is not None:
                gene_dict[name]["product"] = product[1]
            gene_dict[name]["protein"] = protein
            cds_dict[name] += 1
            cds_id = "CDS_$_" + str(cds_dict[name])
            entry["attributes"] = "ID=" + cds_id + ";Alias=" + name

    comps3 = gff3_comps()
    for entry in gff_list:
        if entry["type"] not in {"start_codon", "stop_codon"}:
            if entry["type"] == "exon":
                name = re.search(comps3["Alias"], entry["attributes"])[1]
                trans = gene_dict[name]["transcript"]
                prot = ome + "_" + gene_dict[name]["protein"]
                entry["attributes"] = re.sub(
                    comps3["Alias"],
                    "Parent=mRNA_" + trans + ";Alias=" + prot,
                    entry["attributes"],
                )
            elif entry["type"] == "CDS":
                name = re.search(comps3["Alias"], entry["attributes"])[1]
                trans = gene_dict[name]["transcript"]
                prot = ome + "_" + gene_dict[name]["protein"]
                entry["attributes"] = re.sub(
                    r"ID=CDS_\$_(\d+)",
                    "ID=CDS_" + trans + r"_\1;" + "Parent=mRNA_" + trans,
                    entry["attributes"],
                )
                entry["attributes"] = re.sub(
                    comps3["Alias"], "Alias=" + prot, entry["attributes"]
                )
            elif entry["type"] == "gene":
                name = re.search(comps2["id"], entry["attributes"])[1]
                gene = "gene_" + gene_dict[name]["transcript"]
                prot = gene_dict[name]["protein"]
                jgi = "jgi.p|" + jgi_ome + "|" + prot
                prod = gene_dict[name]["product"]
                trans = gene_dict[name]["transcript"]
                alias = ome + "_" + prot
                entry["attributes"] = (
                    "ID="
                    + gene
                    + ";Name="
                    + jgi
                    + ";portal_id="
                    + jgi_ome
                    + ";product_name="
                    + prod
                    + ";proteinId="
                    + prot
                    + ";transcriptId="
                    + trans
                    + ";Alias="
                    + alias
                )
            elif "RNA" in entry["type"]:
                name = re.search(comps2["id"], entry["attributes"])[1]
                gene = "gene_" + gene_dict[name]["transcript"]
                mrna = entry["type"] + "_" + gene_dict[name]["transcript"]
                prot = gene_dict[name]["protein"]
                jgi = "jgi.p|" + jgi_ome + "|" + prot
                trans = gene_dict[name]["transcript"]
                alias = ome + "_" + prot
                entry["attributes"] = (
                    "ID="
                    + mrna
                    + ";Name="
                    + jgi
                    + ";Parent="
                    + gene
                    + ";proteinId="
                    + prot
                    + ";transcriptId="
                    + trans
                    + ";Alias="
                    + alias
                )
            out_list.append(entry)

    return out_list


def overlapping_gene_groups(gene_coords):
    """Group gene models into loci of transitively overlapping models.

    `gene_coords` is an iterable of (seqid, strand, start, end, alias). Models
    only group with others on the same sequence AND strand: JGI GFF2 lists one
    model per transcript, so same-strand overlap is how alternate transcripts of
    a locus show up, whereas opposite-strand overlap (shared UTRs, nested or
    antisense genes) is two distinct genes. Overlap is strict, as before - two
    models that merely abut do not group.

    Returns a list of sorted alias lists, one per locus with >1 model. Each
    alias appears in at most one group."""
    by_strand = defaultdict(list)
    for seqid, strand, start, end, alias in gene_coords:
        by_strand[(seqid, strand)].append((min(start, end), max(start, end), alias))

    groups = []
    for models in by_strand.values():
        # sweep by start: a model joins the open locus when it starts before
        # the locus's furthest end, which yields connected components of the
        # pairwise-overlap graph in one pass
        group, group_end = [], None
        for start, end, alias in sorted(models):
            if group and start < group_end:
                group.append(alias)
                group_end = max(group_end, end)
            else:
                if len(group) > 1:
                    groups.append(sorted(group))
                group, group_end = [alias], end
        if len(group) > 1:
            groups.append(sorted(group))
    return groups


def resolve_alternate_splicing(gff):
    """Merge alternate transcripts of a locus under a single gene.

    JGI GFF2 carries no gene features, so add_genes makes one gene per model;
    models overlapping on the same strand are taken to be alternate transcripts
    and their RNAs are reparented to the first gene, whose Alias accumulates
    theirs (`a|b`) and whose coordinates span them all."""
    # this is a hack job and should be done during add_genes
    a2z, a2gi, gene_coords = defaultdict(list), {}, []
    for i, entry in enumerate(gff):
        alias = re.search(gff3_comps()["Alias"], entry["attributes"])[1]
        if entry["type"] == "gene":
            a2gi[alias] = i
            gene_coords.append(
                (entry["seqid"], entry["strand"], entry["start"], entry["end"], alias)
            )
        a2z[alias].append(entry)

    # previously any overlap merged regardless of strand, and the grouping only
    # followed overlaps forward, so a model could land in two groups; its gene
    # was then deleted twice, the second deletion removing the unrelated entry
    # that followed it (typically another model's mRNA)
    final = overlapping_gene_groups(gene_coords)

    todel = []
    for accs in final:
        if len(accs) == 1:
            continue
        a0 = accs[0]
        max_iz, min_iz = [], []
        for g_entry in a2z[a0]:
            if g_entry["type"] == "gene":
                gid = re.search(gff3_comps()["id"], g_entry["attributes"])[1]
                g_entry["attributes"] += "|" + "|".join(accs[1:])
                max_iz.append(max(g_entry["start"], g_entry["end"]))
                min_iz.append(min(g_entry["start"], g_entry["end"]))
                break
        for a1 in accs[1:]:
            todel.append(a2gi[a1])
            for entry in a2z[a1]:
                if "RNA" in entry["type"]:
                    entry["attributes"] = re.sub(
                        gff3_comps()["par"], f"Parent={gid}", entry["attributes"]
                    )
                    max_iz.append(max(entry["start"], entry["end"]))
                    min_iz.append(min(entry["start"], entry["end"]))
        g_entry["start"] = min(min_iz)
        g_entry["end"] = max(max_iz)
    for i in sorted(todel, reverse=True):
        del gff[i]

    return gff


def find_jgi_problems(gff3):
    # check for out of bounds CDS and exons
    rna2gene = {}
    gene_coords, other_coords, comps = {}, defaultdict(list), gff3_comps()
    for entry in gff3:
        if entry["type"] == "gene":
            gene = re.search(comps["id"], entry["attributes"])[1]
            gene_coords[gene] = sorted([entry["start"], entry["end"]])
        elif entry["type"] in {"CDS", "exon"}:
            rna = re.search(comps["par"], entry["attributes"])[1]
            other_coords[rna].extend([entry["start"], entry["end"]])
        elif "RNA" in entry["type"]:
            rna = re.search(comps["id"], entry["attributes"])[1]
            gene = re.search(comps["par"], entry["attributes"])[1]
            rna2gene[rna] = gene

    errors = {"ob": [], "nr": []}
    for rna, coords in other_coords.items():
        if rna in rna2gene:
            gene = rna2gene[rna]
        else:
            errors["nr"].append(rna)
            continue
        max_other, min_other = max(coords), min(coords)
        max_gene, min_gene = max(gene_coords[gene]), min(gene_coords[gene])
        if max_other > max_gene or min_other < min_gene:
            errors["ob"].append(gene)
    return errors


def main(gff_list, ome, jgi_ome, safe=True, verbose=True):

    if gff_list[0]["attributes"].startswith("gene_id"):
        comps = gtf_comps()
        gene_prefix = "gene_id"
    else:
        comps = gff2_comps()
        gene_prefix = "name"
    gff_prep, failed, flagged = add_genes(
        gff_list, safe=safe, comps=comps, gene_prefix=gene_prefix
    )
    if failed:
        logger.debug(str(len(failed)) + "genes failed")
    if flagged:
        logger.debug(str(len(flagged)) + "gene coordinates from exons")
    pregff3 = gff2gff3(gff_prep, ome, jgi_ome)
    gff3 = resolve_alternate_splicing(pregff3)
    gff3 = rename_and_organize(gff3)
    errors, err_name = find_jgi_problems(gff3), []
    for err, err_list in errors.items():
        if err_list:
            err_name.append(err.upper())
            if verbose:
                if err == "ob":
                    logger.error("genes with out of bounds coordinates")
                    logger.info(",".join(err_list))
                elif err == "nr":
                    logger.error("missing RNA")
                    logger.info(",".join(err_list))

    return gff3, errors


def cli():

    parser = argparse.ArgumentParser(description="Converts jgi gff2 to gff3")
    parser.add_argument("-i", "--input", required=True, help="JGI gff2")
    parser.add_argument("-o", "--ome", required=True, help="Internal ome")
    parser.add_argument("-j", "--jgi", required=True, help="JGI ome")
    parser.add_argument(
        "--fail",
        default=True,
        action="store_false",
        help="Fail genes w/o CDS sequences that lack start or stop codons",
    )
    args = parser.parse_args()
    setup_logging(verbose=getattr(args, "verbose", False))

    gff_list = gff2list(format_path(args.input))
    logger.info(args.ome + "" + args.input)
    gff3, errors = main(gff_list, args.ome, args.jgi, args.fail)
    print(list2gff(gff3), flush=True)

    sys.exit(0)


if __name__ == "__main__":
    cli()
