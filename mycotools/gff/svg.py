#! /usr/bin/env python3

# NEED TO PARSE FOR IN GENE COORDINATES AND ANNOTATIONS
# NEED to create a single file output option for multiple inputs

import re
import sys
import random
import logging
import argparse
from mycotools.lib.kontools import (
    format_path,
    file2list,
    get_colors,
    setup_logging,
)
import matplotlib.pyplot as plt
from dna_features_viewer import GraphicFeature, GraphicRecord
from mycotools.lib.biotools import gff2list, gff3_comps
from pathlib import Path


logger = logging.getLogger(__name__)


def compile_products(gff, prod_comp, types={"tRNA", "mRNA", "rRNA"}):
    # find all the product attributes for color pallette selection
    products = []
    for entry in gff:
        if entry["type"] in types:
            prod = re.search(prod_comp, entry["attributes"])
            if prod is not None:
                product = prod[1].lower()
                products.append(product)
    out_products = list(set([x.replace('"', "") for x in products]))
    return out_products


def gff2svg(
    gff,
    svg_path,
    product_dict,
    colors,
    prod_comp=gff3_comps()["product"],
    width=10,
    null="hypothetical protein",
    types={"tRNA", "mRNA", "rRNA"},
    max_size=100,
    labels=True,
    gen_new_colors=True,
):
    # needs to end with .svg
    if not svg_path.endswith(".svg"):
        svg_path += ".svg"

    # assign new products colors not already claimed by product_dict, cycling
    # through the palette when it runs out
    used = set(product_dict.values())
    palette = [x for x in (colors or []) if x not in used] or list(colors or [])
    count = 0

    seqs, lens = {}, {}
    for i in gff:  # for each line in the gff_list
        if i["seqid"] not in seqs:  # add the contig
            seqs[i["seqid"]], lens[i["seqid"]] = [], []
        if i["type"] in types:  # if it is a sequence type of interest
            prod = re.search(prod_comp, i["attributes"])  # find the product
            if prod is not None:
                product = prod[1].lower()  # lower case for uniformity
                product = product.replace('"', "")
                if product in product_dict:
                    pass
                elif product == null or not product:  # if the product is a null
                    # value it should be annotated as such
                    product = null
                elif not gen_new_colors:
                    product = null
                elif not palette:
                    raise ValueError("no colors available for new products")
                else:
                    logger.debug(product)
                    product_dict[product] = palette[count % len(palette)]
                    count += 1
            else:
                product = null
            # append the start, end, strand sense, color, and max name size
            seqs[i["seqid"]].append(
                [
                    int(i["start"]),
                    int(i["end"]),
                    # GFF "." / "?" strands are unstranded -> no arrow
                    {"+": 1, "-": -1}.get(i["strand"], 0),
                    product_dict[product],
                    product[:max_size],
                ]
            )
            # append the lengths independently to lens
            lens[i["seqid"]].append(int(i["start"]))
            lens[i["seqid"]].append(int(i["end"]))

    # one .svg per contig; only suffix the contig name when there are several
    # so single-locus outputs keep their expected path
    plot_seqs = [x for x in seqs if lens[x]]
    for seq in plot_seqs:
        if len(plot_seqs) > 1:
            seq_path = (
                svg_path[:-4] + "_" + re.sub(r"[^\w.-]", "_", seq) + ".svg"
            )
        else:
            seq_path = svg_path
        # sort each contig length set, start becomes the smallest
        lens[seq].sort()
        start, features = lens[seq][0], []
        for i in seqs[seq]:
            #            i[0] -= start
            #           i[1] -= start
            if i[-1] == null or not labels:
                features.append(
                    GraphicFeature(start=i[0], end=i[1], strand=i[2], color=i[3])
                )
            else:
                features.append(
                    GraphicFeature(
                        start=i[0], end=i[1], strand=i[2], color=i[3], label=i[4]
                    )
                )
        length = lens[seq][-1] - lens[seq][0]
        record = GraphicRecord(
            sequence_length=length, features=features, first_index=start
        )
        ax, _ = record.plot(figure_width=width, strand_in_label_threshold=7)
        ax.figure.savefig(seq_path, bbox_inches="tight")
        plt.close(ax.figure)

    return product_dict


def main(
    gff_list,
    svg_path,
    product_dict={},
    width=10,
    prod_comp=gff3_comps()["product"],
    null="hypothetical protein",
    types={"tRNA", "mRNA", "rRNA"},
    labels=True,
    wheel=None,
    shuffle=False,
    gen_new_colors=True,
):

    product_dict = {str(k.lower()): v for k, v in product_dict.items()}
    if wheel == 1:  # spoof function to get wheel
        colors = get_colors(1)
    elif wheel == 2:
        colors = get_colors(17)
    elif wheel == 3:
        colors = get_colors(28)
    else:
        # size the wheel by every product that will need a color, including
        # those carried over from previous calls
        products = set(compile_products(gff_list, prod_comp, types=types))
        products |= set(product_dict.keys())
        colors = get_colors(len(products))

    if shuffle:
        random.shuffle(colors)

    if null not in product_dict:
        product_dict[null] = "#ffffff"

    product_dict = gff2svg(
        gff_list,
        svg_path,
        product_dict,
        colors,
        prod_comp=prod_comp,
        width=width,
        null=null,
        labels=labels,
        types=types,
        gen_new_colors=gen_new_colors,
    )

    return product_dict


def svg_out_path(gff, out_dir=None):
    """Return the .svg path for a GFF, in `out_dir` or alongside the GFF"""
    name = re.sub(r"\.gf[^\.]+$", ".svg", Path(gff).name)
    parent = Path(format_path(out_dir)) if out_dir else Path(gff).parent
    return str(parent / name)


def cli():

    parser = argparse.ArgumentParser(description="Converts .gff3(s) to .svg")
    in_group = parser.add_mutually_exclusive_group(required=True)
    in_group.add_argument("-g", "--gff")
    in_group.add_argument("-i", "--input", help="New line delimited list of gffs")
    parser.add_argument(
        "-w", "--width", type=int, default=10, help=".svg width; DEFAULT: 10"
    )
    parser.add_argument(
        "-r",
        "--regex",
        help="Expression to gather annotation (group 1 is the label). "
        + "DEFAULT: the GFF3 product= attribute, quotes stripped",
    )
    parser.add_argument(
        "-t",
        "--type",
        default='"tRNA mRNA rRNA"',
        help='Type to extract. DEFAULT: "tRNA mRNA rRNA"',
    )
    parser.add_argument(
        "-n",
        "--nolabel",
        action="store_true",
        default=False,
        help="Don't output labels on svg",
    )
    parser.add_argument(
        "-c",
        "--color",
        default=None,
        type=int,
        choices=[1, 2, 3],
        help="Color wheel {1 smallest, 2, 3 largest}; DEFAULT: auto",
    )
    parser.add_argument(
        "-s", "--shuffle", help="Randomly shuffle color wheel", action="store_true"
    )
    parser.add_argument("-o", "--output", help="Optional output directory")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()
    setup_logging(verbose=args.verbose)

    if not args.regex:
        regex = gff3_comps()["product"]
    else:
        regex = args.regex
        if regex.startswith(("'", '"')):
            regex = regex[1:]
        if regex.endswith(("'", '"')):
            regex = regex[:-1]

    args.type = args.type.replace('"', "").replace("'", "")
    types = set(args.type.split())

    if args.input:
        gffs = [x.strip() for x in file2list(args.input) if x.strip()]
    else:
        gffs = [args.gff]

    # carry the product colors across inputs so they are consistent
    product_dict = {}
    for gff in gffs:
        product_dict = main(
            gff2list(gff),
            svg_out_path(gff, args.output),
            product_dict,
            args.width,
            prod_comp=regex,
            types=types,
            labels=not args.nolabel,
            wheel=args.color,
            shuffle=args.shuffle,
        )

    sys.exit(0)


if __name__ == "__main__":
    cli()
