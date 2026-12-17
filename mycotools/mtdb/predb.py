#!/usr/bin/env python3

# NEED source to reference the annotation source
# NEED to error check FAA generation simply by file size

import logging
import re
import sys
import copy
import shutil
import multiprocessing as mp
from tqdm import tqdm
from collections import Counter, defaultdict
from mycotools.lib.kontools import gunzip, mk_output, format_path
from mycotools.lib.biotools import (
    gff2list,
    list2gff,
    fa2dict,
    dict2fa,
    gff3_comps,
    gff2_comps,
    gtf_comps,
)
from mycotools.lib.dbtools import UNPUBLISHED, is_published, mtdb, primary_db
from mycotools.utils.gtf2gff3 import main as gtf2gff3
from mycotools.utils.cur_gff3 import main as cur_gff3
from mycotools.utils.gff2gff3 import main as gff2gff3
from mycotools.utils.cur_gff3 import rename_and_organize as rename_and_organize
from mycotools.seq.gff import aamain as gff2seq
from pathlib import Path

logger = logging.getLogger(__name__)

predb_headers = [
    "assembly_accession",
    "previous_ome",
    "genus",
    "species",
    "strain",
    "version",
    "biosample",
    "assemblyPath",
    "gffPath",
    "genomeSource (ncbi/jgi/new)",
    "useRestriction (yes/no)",
    "published",
]


def acq_forbid_omes(file_path):
    """Parse a file with forbidden ome accessions - ome codes that have been
    used before and are no longer valid"""
    if not Path(file_path).is_file():
        return set()
    with open(file_path, "r") as raw:
        relics = set([x.strip() for x in raw if x.strip()])
    return relics


def prep_output(base_dir):
    out_dir = mk_output(base_dir, "predb")
    wrk_dir = out_dir + "working/"
    dirs = [out_dir, wrk_dir, wrk_dir + "gff3/", wrk_dir + "fna/", wrk_dir + "faa/"]
    for dir_ in dirs:
        if not Path(dir_).is_dir():
            Path(dir_).mkdir()
    return dirs[:2]


def copy_file(old_path, new_path):
    try:
        shutil.copy(old_path, new_path)
        return True
    except:
        raise IOError


def move_biofile(old_path, ome, typ, wrk_dir, suffix=""):
    if old_path.endswith(".gz"):
        if not Path(old_path[:-3]).is_file():
            temp_path = gunzip(old_path)
            new_path = wrk_dir + ome + "." + typ + suffix
        else:
            new_path = wrk_dir + ome + "." + typ + suffix
            temp_path = old_path[:-3]
        copy_file(format_path(temp_path), new_path)
    else:
        new_path = wrk_dir + ome + "." + typ + suffix
        if not Path(new_path).is_file() and Path(old_path).is_file():
            copy_file(format_path(old_path), new_path)
        elif not Path(new_path).is_file():
            raise IOError(old_path, new_path)
        else:
            copy_file(format_path(old_path), new_path)

    return new_path


def gen_predb():
    example = [
        "Fibsp1",
        "fibpsy1",
        "Fibularhizoctonia",
        "psychrophila",
        "CBS",
        "1.0",
        "n",
        "<PATH/TO/ASSEMBLY>",
        "<PATH/TO/GFF3>",
        "jgi",
        "no",
        "2018",
    ]
    logger.info(
        'INSTRUCTIONS: fill in each column with the relevant information and \
        separate each column by a tab. The predb can be filled in \
        via spreadsheet software and exported as a tab delimited `.tsv`. \
        ASSEMBLY ACCESSIONS and PREVIOUS_OME fields must be unique to the \
        genome; otherwise predb will update the corresponding database entry. \
        Novel data must be filled in as "new" for the genomeSource column.'
    )
    outputStr = "#" + "\t".join(predb_headers)
    outputStr += "\n#" + "\t".join(example) + "\n"

    return outputStr


def read_predb(predb_path, spacer="\t"):
    """Read in a predatbase TSV and attempt to acquire the necessary columns
    for converting into the predb dataframe"""

    required_headers = {
        "assembly_accession",
        "genus",
        "assemblyPath",
        "gffPath",
        "genomeSource (ncbi/jgi/new)",
    }
    allowed_headers = {
        "previous_ome",
        "assembly_acc",
        "assembly_accession",
        "genus",
        "species",
        "strain",
        "version",
        "biosample",
        "assemblyPath",
        "gffPath",
        "genomeSource (ncbi/jgi/new)",
        "useRestriction (yes/no)",
        "published",
        "restriction",
        "source",
        "fna_path",
        "gff3_path",
        "genomeSource",
    }
    allowed2required = {
        "assembly_acc": "assembly_accession",
        "gff3_path": "gffPath",
        "fna_path": "assemblyPath",
        "source": "genomeSource (ncbi/jgi/new)",
        "genomeSource": "genomeSource (ncbi/jgi/new)",
    }

    #    predb, headers = {}, None
    predb = defaultdict(list)
    i2header = {}
    with open(predb_path, "r") as raw:
        for i, line in enumerate(raw):
            # flexibly identify headers from the first column
            if line.startswith("#") and not i2header and i == 0:
                d = line.split("\t")
                for i0, head_p in enumerate(d):
                    head = head_p.rstrip()
                    if head in allowed_headers:
                        i2header[i0] = head
                    elif head.replace("#", "") in allowed_headers:
                        i2header[i0] = head.replace("#", "")
                for head in i2header.values():
                    if head in allowed2required:
                        required_headers.remove(allowed2required[head])
                #                    elif head in required_headers:
                #                       required_headers.remove(head)
                missing_headers = required_headers.difference(set(i2header.values()))
                if missing_headers:
                    logger.error(
                        f"{spacer}ERROR: Required columns missing: "
                        + f"{missing_headers}"
                    )
                    sys.exit(4)
            #               if not headers:
            #                  predb = {x: [] for x in line.rstrip()[1:].split('\t')}
            #                 headers = list(predb.keys())
            elif not line.startswith("#") and line.rstrip():
                entry = line.split("\t")
                # proceed with default header organization scheme
                if not i2header:
                    if len(entry) != len(predb_headers):
                        logger.error(spacer + "Incorrect columns, line " + str(i))
                        logger.debug("%s\n%s", predb_headers, entry)
                        sys.exit(3)
                    for i1, v in enumerate(entry):
                        predb[predb_headers[i1]].append(v.rstrip())
                # allow for flexible header identification
                else:
                    used = []
                    for i1, v in enumerate(entry):
                        if i1 in i2header:
                            head = i2header[i1]
                            predb[head].append(v.rstrip())
                            used.append(i1)
                    for mi in set(i2header.keys()).difference(set(used)):
                        predb[i2header[mi]].append("")

    if not "assembly_acc" in predb and not "assembly_accession" in predb:
        raise KeyError("unique assembly accessions are required")
    elif "assembly_accession" in predb:
        predb["assembly_acc"] = predb["assembly_accession"]
        del predb["assembly_accession"]

    if len(predb["assembly_acc"]) != len(set(predb["assembly_acc"])):
        raise KeyError("unique assembly accessions are required")

    if not "source" in predb:
        if "genomeSource (ncbi/jgi/new)" in predb:
            predb["source"] = predb["genomeSource (ncbi/jgi/new)"]
            del predb["genomeSource (ncbi/jgi/new)"]
        elif "genomeSource" in predb:
            predb["source"] = predb["genomeSource"]
            del predb["genomeSource"]
        else:
            raise KeyError
    if not "assemblyPath" in predb:
        if "fna_path" in predb:
            predb["assemblyPath"] = predb["fna_path"]
            del predb["fna_path"]
        else:
            raise KeyError
    if not "gffPath" in predb:
        if "gff3_path" in predb:
            predb["gffPath"] = predb["gff3_path"]
            del predb["gff3_path"]
        else:
            raise KeyError
    # `predb` is a defaultdict, so missing columns must be checked explicitly:
    # indexing one would silently create it empty
    if "restriction" not in predb and "useRestriction (yes/no)" in predb:
        predb["restriction"] = predb["useRestriction (yes/no)"]
        del predb["useRestriction (yes/no)"]
    if "restriction" not in predb:
        if "published" not in predb:
            raise KeyError("restriction/published columns required")
        # no restriction column: `published` alone decides (blank restriction)
        predb["restriction"] = ["" for x in predb["published"]]
    if any(
        x.lower() not in {"y", "n", "yes", "no", "", "true", "false"}
        for x in predb["restriction"]
    ):
        logger.error(spacer + "useRestriction entries must be in {y, n, yes, no}")
        sys.exit(4)

    if any(x.lower() not in {"jgi", "ncbi", "new"} for x in predb["source"]):
        logger.info(
            [
                predb["assembly_acc"][i]
                for i, v in enumerate(predb["source"])
                if v not in {"jgi", "ncbi", "new"}
            ]
        )
        logger.error(spacer + "genomeSource entries must be in {jgi, ncbi, new}")
        sys.exit(5)

    # add a blank entry for each missing column from the entire predb up front,
    # so optional columns (e.g. species) can be read for every row
    missing_from_predb = list(set(predb_headers).difference(set(predb.keys())))
    for missing_header in missing_from_predb:
        predb[missing_header] = ["" for x in predb["assemblyPath"]]
    for i, path in enumerate(predb["assemblyPath"]):
        predb["assemblyPath"][i] = format_path(predb["assemblyPath"][i])
        predb["gffPath"][i] = format_path(predb["gffPath"][i])
        # restriction becomes True (yes), False (no), or None (blank: unstated)
        restriction = str(predb["restriction"][i]).strip().lower()
        if restriction in {"y", "yes", "true"}:
            predb["restriction"][i] = True
        elif restriction in {"n", "no", "false"}:
            predb["restriction"][i] = False
        else:
            predb["restriction"][i] = None
        if not predb["species"][i]:
            predb["species"][i] = "sp."

    return dict(predb)


def sub_disallowed(data, disallowed=r"""[^\w\d]"""):
    if data:
        return re.sub(disallowed, "", data)
    else:
        return data


_DATED_VERSION = re.compile(r"^(\d{4})-?(\d{2})-?(\d{2})(?:[ T]\d{2}:?\d{2}:?\d{2})?$")


def normalize_version(version):
    """The MTDB `version` field. A dated (NCBI) version becomes YYYYMMDD, the
    format ncbi2db parses; a numbered (MycoCosm) version keeps its decimal
    point so it compares numerically in jgi2db (1.0 must not become 10)"""
    if not version:
        return version
    if hasattr(version, "strftime"):
        return version.strftime("%Y%m%d")
    version = str(version).strip()
    dated = _DATED_VERSION.match(version)
    if dated:
        return "".join(dated.groups())
    return re.sub(r"[^\w.]", "", version)


def _published_value(published, restriction):
    """The `published` field for a predb row. An explicit use restriction
    always wins (`0`); otherwise a citation/date/1 in `published` is kept. A
    genome explicitly marked unrestricted without a citation is published (1);
    one with neither a restriction nor a citation is treated as restricted."""
    if restriction is True:
        return UNPUBLISHED
    if is_published(published):
        return published
    if restriction is False:
        return 1
    return UNPUBLISHED


def predb2mtdb(predb):
    infdb = mtdb()
    if not "assemblyPath" in predb and "fna" in predb:
        predb["assemblyPath"] = predb["fna"]
    if not "gffPath" in predb and "gff3" in predb:
        predb["gffPath"] = predb["gff3"]
    if not "previous_ome" in predb and "ome" in predb:
        predb["previous_ome"] = predb["ome"]
    elif not "previous_ome" in predb:
        predb["previous_ome"] = ["" for x in predb[list(predb.keys())[0]]]
    for i, code in enumerate(predb["genus"]):
        if not code:
            raise ValueError(f"no genus detected for genus {i}")
        toAdd = {
            "assembly_acc": predb["assembly_acc"][i],
            "ome": predb["previous_ome"][i].lower(),
            "genus": sub_disallowed(predb["genus"][i]),
            "species": sub_disallowed(predb["species"][i]),
            "strain": re.sub(r"[^a-zA-Z0-9]", "", predb["strain"][i]),
            "version": normalize_version(predb["version"][i]),
            "biosample": sub_disallowed(predb["biosample"][i]),
            "fna": predb["assemblyPath"][i],
            "gff3": predb["gffPath"][i],
            "source": predb["source"][i],
        }
        toAdd["published"] = _published_value(
            predb["published"][i] if "published" in predb else "",
            predb["restriction"][i] if "restriction" in predb else None,
        )
        #        if predb['published'][i]:
        #           toAdd['published'] = predb['published'][i]
        infdb = infdb.append(toAdd)
    return infdb


def gen_omes(newdb, refdb=None, ome_col="ome", forbidden=set(), spacer="\t"):

    t_failed = []
    ref_ome_check = [k for k, v in Counter(refdb["ome"]).items() if v > 1]
    #    new_ome_check = [k for k,v in Counter(newdb['ome']).items() if v > 1 and k]
    if ref_ome_check:
        raise ValueError(
            "corrupted reference database with non-unique omes: " + str(ref_ome_check)
        )
    #   elif new_ome_check:
    #      raise ValueError('corrupted pre-database with non-unique omes: '
    #                     + str(new_ome_check))
    # omes supplied in the pre-database are claimed too: a generated ome must
    # not collide with one, and two rows may not claim the same one
    given_omes = [x for x in newdb["ome"] if x]
    new_ome_check = [k for k, v in Counter(given_omes).items() if v > 1]
    if new_ome_check:
        raise ValueError(
            "non-unique omes (previous_ome) in pre-database: " + str(new_ome_check)
        )
    tax_list = list(set(refdb["ome"]).union(forbidden).union(given_omes))
    tax_count = {}
    for tax in tax_list:
        abb = tax[:6]
        num_search = re.search(r"^(\d+)", tax[6:])  # version may follow number
        if not num_search:  # blank or malformed; malformed omes error below
            continue
        num = int(num_search[1])
        if abb in tax_count:
            if tax_count[abb] < num:
                tax_count[abb] = num
        else:
            tax_count[abb] = num
    tax_count = Counter(tax_count)

    todel = []
    refdb_aas = refdb.set_index("assembly_acc")
    refdb_accs = set([x for x in list(refdb["assembly_acc"]) if x])
    refdb_omes = set([x for x in list(refdb["ome"])])
    refdb_nover = {re.sub(r"(^.{6}\d+)\.\d+", r"\1", x): x for x in list(refdb["ome"])}
    for i, ome in enumerate(newdb["ome"]):
        if not ome:  # if there isn't an ome for this entry yet
            if newdb["assembly_acc"][i] in refdb_accs:  # if this is an
                # established assembly accession; maybe make sure this works for
                # changed MycoCosm or NCBI assembly accs
                ome = refdb_aas[newdb["assembly_acc"][i]]["ome"]
                v_search = re.search(r"\.(\d+)$", ome[6:])
                if v_search:
                    v = int(v_search[1]) + 1  # new version
                    new_ome = re.sub(r"\.\d+$", "." + str(v), ome)
                else:
                    new_ome = ome + ".1"  # first modified version
                logger.info(spacer + ome + " update -> " + new_ome)
                newdb["ome"][i] = new_ome
                continue

            try:
                name = newdb["genus"][i][:3].lower() + newdb["species"][i][:3].lower()
            except TypeError:
                todel.append(i)
                if not isinstance(newdb["assembly_acc"][i], float):
                    logger.info(
                        spacer + newdb["assembly_acc"][i] + " no metadata - " + "failed"
                    )
                elif "index" in newdb:  # for updateDB
                    if not isinstance(newdb, float):
                        logger.info(
                            spacer + newdb["index"][i] + " no metadata - " + "failed"
                        )
                    continue
                else:  # no use appending failed when there's no identifiable
                    # info
                    continue
                row = {key: newdb[key][i] for key in mtdb.columns if key != "ome"}
                t_failed.append(add2failed(row))
                continue
            name = re.sub(
                r"\(|\)|\[|\]|\$|\#|\@| |\||\+|\=|\%|\^|\&|\*|\'|\"|\!|\~|\`|\,|\<|\>|\?|\;|\:|\\|\{|\}",
                "",
                name,
            )
            name.replace("(", "")
            name.replace(")", "")
            while len(name) < 6:
                name += "."
            tax_count[name] += 1
            new_ome = name + str(tax_count[name])
            newdb["ome"][i] = new_ome
        elif ome:
            format_search = re.search(
                r'^[^\d_,\'";:\\\|\[\]\{\}\=\+\!@#\$\%\^'
                + r"&\*\(\)]{6}\d+[^-_+=\\\|\{\[\}\]\:;"
                + r"\'\"\,\<\>\?/\`\~\!\@\#\$\%\^\&\*\("
                + r"\)\w\W]*\.{0,1}\d*$",
                ome,
            )  # crude format check
            if not format_search:
                raise ValueError("invalid ome " + ome)
            if ome in refdb_omes:  # it's an update
                v_search = re.search(r"\.(\d+)$", ome[6:])
                if v_search:
                    v = int(v_search[1]) + 1  # new version
                    new_ome = re.sub(r"\.\d+$", "." + str(v), ome)
                else:
                    new_ome = ome + ".1"  # first modified version
                logger.info(spacer + ome + " update -> " + new_ome)
                newdb["ome"][i] = new_ome
            elif ome in refdb_nover:  # has a version, wasn't given in predb
                version_ome = refdb_nover[ome]
                v_search = re.search(r"\.(\d+)$", version_ome[6:])
                if v_search:
                    v = int(v_search[1]) + 1  # new version
                    new_ome = ome + "." + str(v)
                else:
                    raise TypeError("unknown error " + ome)
                logger.info(spacer + ome + " version added -> " + new_ome)
                newdb["ome"][i] = new_ome

    for i in reversed(todel):
        for key in mtdb.columns:
            del newdb[key][i]

    return newdb, t_failed


def cur_fna(cur_raw_fna_path, uncur_raw_fna_path, ome):
    ome_ver = re.search(r"(.{6}\d+).(\d+)$", ome)
    if ome_ver:
        less_ome = ome_ver[1]
    else:
        less_ome = ome
    with open(cur_raw_fna_path + ".tmp", "w") as out:
        with open(uncur_raw_fna_path, "r") as in_:
            for line in in_:
                if line.startswith(">"):
                    if not line.startswith(">" + ome + "_"):
                        if re.search(r"^>" + less_ome + "_", line) is not None:
                            new_line = line.replace(
                                ">" + less_ome + "_", ">" + ome + "_"
                            )
                        elif re.search(r"^>" + less_ome + r"\.\d+_", line) is not None:
                            new_line = re.sub(
                                r"^>" + less_ome + r"\.\d+_", ">" + ome + "_", line
                            )
                        else:
                            new_line = ">" + ome + "_" + line[1:]
                        out.write(new_line)
                    else:  # already curated
                        out.write(line)
                else:
                    out.write(line)
    shutil.move(cur_raw_fna_path + ".tmp", cur_raw_fna_path)


def cur_mngr(
    ome,
    raw_fna_path,
    raw_gff_path,
    wrk_dir,
    source,
    assembly_accession,
    exit=False,
    remove=False,
    spacer="\t\t\t",
    verbose=False,
):

    predb_dir = Path(str(Path(wrk_dir[:-1]).parent)).name + "/working/"

    # assembly FNAs
    logger.debug("" + ome)
    uncur_fna_path = wrk_dir + "fna/" + ome + ".fna.uncur"
    cur_fna_path = wrk_dir + "fna/" + ome + ".fna"
    logger.debug("" + predb_dir + "fna/" + ome + ".fna")
    if not Path(cur_fna_path).is_file():
        try:
            uncur_fna_path = move_biofile(
                raw_fna_path, ome, "fa", wrk_dir + "fna/", suffix=".uncur"
            )
        except IOError as ie:
            logger.info(spacer + ome + "|" + assembly_accession + " failed FNA parsing")
            if exit:
                raise ie from None
            return ome, False, "fna"
        cur_fna(cur_fna_path, uncur_fna_path, ome)

    # gene coordinate GFF3s
    uncur_gff_path = wrk_dir + "gff3/" + ome + ".gff3.uncur"
    cur_gff_path = wrk_dir + "gff3/" + ome + ".gff3"
    logger.debug("" + predb_dir + "gff3/" + ome + ".gff3")
    if not Path(cur_gff_path).is_file():
        try:
            uncur_gff_path = move_biofile(
                raw_gff_path, ome, "gff3", wrk_dir + "gff3/", suffix=".uncur"
            )
        except IOError as ie:
            logger.info(
                spacer + ome + "|" + assembly_accession + " failed GFF3 parsing"
            )
            if exit:
                raise ie from None
            return ome, False, "gff3"
        try:
            gff = gff2list(uncur_gff_path)
        # malformatted
        except IndexError:
            return ome, False, "gff3"
        try:
            gff_mngr(ome, gff, cur_gff_path, source, assembly_accession)
        except Exception as e:  # catch all errors to continue script
            logger.info(
                spacer + ome + "|" + assembly_accession + " failed GFF3 curation"
            )
            if exit:
                raise e from None
            return ome, False, "gff3"

    # proteome FAAs
    faa_path = wrk_dir + "faa/" + ome + ".faa"
    logger.debug("" + predb_dir + "faa/" + ome + ".faa")
    if not Path(faa_path).is_file():
        try:
            faa = gff2seq(gff2list(cur_gff_path), fa2dict(cur_fna_path), spacer=spacer)
            # raise a value error if there is not a sequence for all predicted
            # CDSs
            missing_seq = [0 for k, v in faa.items() if not v["sequence"]]
            if faa and len(missing_seq) == len(faa):
                raise ValueError("no sequences generated in proteome")
            elif missing_seq:
                logger.warning(
                    f"{spacer}\tWARNING: {len(missing_seq)} "
                    + "CDSs translated blank sequences"
                )
        except Exception as e:  # catch all errors
            logger.info(
                spacer + ome + "|" + assembly_accession + " failed proteome generation"
            )
            if exit:
                raise e
            return ome, False, "faa"
        with open(faa_path + ".tmp", "w") as out:
            out.write(dict2fa(faa))
        shutil.move(faa_path + ".tmp", faa_path)

    if remove:
        if Path(uncur_gff_path).is_file():
            Path(uncur_gff_path).unlink()
        if Path(raw_gff_path).is_file():
            Path(raw_gff_path).unlink()
        if Path(re.sub(r"\.gz$", "", raw_gff_path)).is_file():
            Path(re.sub(r"\.gz$", "", raw_gff_path)).unlink()
        if Path(uncur_fna_path).is_file():
            Path(uncur_fna_path).unlink()
        if Path(raw_fna_path).is_file():
            Path(raw_fna_path).unlink()
        if Path(re.sub(r"\.gz$", "", raw_fna_path)).is_file():
            Path(re.sub(r"\.gz$", "", raw_fna_path)).unlink()

    return ome, cur_fna_path, cur_gff_path, faa_path


def gff_mngr(ome, gff, cur_path, source, assembly_accession):

    gffVer, alias = None, False
    for entry in gff:
        if re.search(gff3_comps()["id"], entry["attributes"]):
            gffVer = 3
            alias = re.search(gff3_comps()["Alias"], entry["attributes"])
            if alias is not None:
                #                if entry['seqid'].startswith(ome + '_'):
                alias = True
                # else:
                #   alias = False # remove the old aliases
                #  entry['attributes'] = re.sub(r';?Alias=[^;]+', '',
                #                              entry['attributes'])
            else:
                break
        elif re.search(gtf_comps()["id"], entry["attributes"]):
            gffVer = 2.5
            break
        elif re.search(gff2_comps()["id"], entry["attributes"]):
            gffVer = 2
            break

    if gffVer == 3:
        #        if source == 'new':
        if alias:  # already curated
            try:
                new_gff = copy.deepcopy(gff)
                old_ome_p = re.search(gff3_comps()["Alias"], new_gff[0]["attributes"])[
                    1
                ]
                old_ome = old_ome_p[: old_ome_p.find("_")]
                for entry in new_gff:
                    #                    alias0 = re.search(gff3_comps()['Alias'], entry['attributes'])[1]
                    #                   alias_num = alias0[alias0.find('_') + 1:]
                    #                    new_alias = ome + '_' + alias_num
                    #                   entry['attributes'] = re.sub(
                    #                      gff3_comps()['Alias'], 'Alias='+ new_alias,
                    #                     entry['attributes']
                    #                    )
                    entry["attributes"] = entry["attributes"].replace(old_ome, ome)
                new_gff = rename_and_organize(new_gff)
                gff = new_gff
            except:
                gff = cur_gff3(gff, ome, cur_seqids=True)
        #        else:
        #           gff = cur_gff3(gff, ome)
        else:
            gff = cur_gff3(gff, ome, cur_seqids=True)
    elif gffVer == 2.5:
        gff, trans_str, failed, flagged = gtf2gff3(gff, ome)
    else:
        gff, errors = gff2gff3(gff, ome, assembly_accession, verbose=False)

    ver_search = re.search(r"(.{6}\d+)\.(\d+)", ome)
    if ver_search is not None:
        less_ome = ver_search[1]
    else:
        less_ome = ome
    for line in gff:
        seqid = line["seqid"]
        if seqid.startswith(less_ome + "_"):
            line["seqid"] = re.sub(r"^" + less_ome + "_", ome + "_", seqid)
        elif re.search(r"^" + less_ome + r"\.\d+_", seqid):
            line["seqid"] = re.sub(r"^" + less_ome + r"[^_]+_", ome + "_", seqid)
        else:
            line["seqid"] = ome + "_" + seqid

    with open(cur_path + ".tmp", "w") as out:
        out.write(list2gff(gff))
    shutil.move(cur_path + ".tmp", cur_path)


def add2failed(row):
    if isinstance(row["assembly_acc"], float) or not row["assembly_acc"]:
        return False
    else:
        return [row["assembly_acc"], row["version"]]


def main(
    predb,
    refdb,
    wrk_dir,
    verbose=False,
    spacer="\t\t\t",
    forbidden=set(),
    cpus=1,
    exit=False,
    remove=False,
):

    for dir_ in [wrk_dir + "fna/", wrk_dir + "gff3/", wrk_dir + "faa/"]:
        if not Path(dir_).is_dir():
            Path(dir_).mkdir()

    infdb = predb2mtdb(predb)
    logger.debug("Generating omes")
    omedb, failed = gen_omes(
        infdb, refdb, ome_col="ome", forbidden=forbidden, spacer=spacer
    )

    cur_cmds = []
    omedb = omedb.set_index("ome")
    for ome, row in omedb.items():
        cur_cmds.append(
            [
                ome,
                row["fna"],
                row["gff3"],
                wrk_dir,
                row["source"],
                row["assembly_acc"],
                exit,
                remove,
                spacer,
                verbose,
            ]
        )

    logger.debug("Curating data")
    if cpus > 1:
        with mp.Pool(processes=cpus) as pool:
            cur_data = pool.starmap(cur_mngr, tqdm(cur_cmds, total=len(cur_cmds)))
    else:
        cur_data = []
        for cur_cmd in tqdm(cur_cmds, total=len(cur_cmds)):
            cur_data.append(cur_mngr(*cur_cmd))

    for data in cur_data:
        if not data[1]:
            failed.append(add2failed(omedb[data[0]]))
            del omedb[data[0]]
        else:
            ome, fna_path, gff3_path, faa_path = data
            omedb[ome]["fna"] = fna_path
            omedb[ome]["gff3"] = gff3_path
            omedb[ome]["faa"] = faa_path

    return omedb.reset_index(), failed


def cli():
    usage = (
        "Generate a predb file:\nmtdb predb\n\nCreate a mycotoolsdb "
        + "from a predb file:\nmtdb predb <PREDBFILE>\n\nCreate a mycotoolsdb "
        + "referencing an alternative master database:\nmtdb predb <PREDBFILE> "
        + "<REFERENCEDB>\nSkip failing genomes:\nmtdb predb <PREDBFILE> -s"
    )

    if any(x in {"-h", "--help", "-help"} for x in sys.argv):
        logger.info("" + usage + "\n")
        sys.exit(0)
    elif len(sys.argv) == 1:
        print(gen_predb())
        sys.exit(0)
    elif len(sys.argv) >= 3:
        if sys.argv[2] not in {"-s", "--skip"}:
            refDB = mtdb(format_path(sys.argv[2]))
        elif len(sys.argv) > 3:
            refDB = mtdb(format_path(sys.argv[3]))
        else:
            refDB = mtdb(primary_db())
    else:
        refDB = mtdb(primary_db())

    if set(sys.argv).intersection({"-s", "--skip"}):
        exit = False
    else:
        exit = True

    #   from Bio import Entrez
    #    ncbi_api, jgi_token = login_check(jgi = False)
    #  Entrez.email = ncbi_email
    # if ncbi_api:
    #    Entrez.api_key = ncbi_api

    logger.info("Preparing run")
    predb = read_predb(format_path(sys.argv[1]), spacer="\t")
    out_dir, wrk_dir = prep_output(str(Path(format_path(sys.argv[1])).parent))

    forbid_omes = acq_forbid_omes(file_path=format_path("$MYCODB/../log/relics.txt"))

    omedb, failed = main(
        predb, refDB, wrk_dir, exit=exit, verbose=True, forbidden=forbid_omes
    )

    #    from mycotools.lib.dbtools import gather_taxonomy, assimilate_tax
    #    tax_dicts = gather_taxonomy(omedb, api_key = ncbi_api)
    #   outdb, genus_dicts = assimilate_tax(omedb, tax_dicts)
    #  outdb.df2db(out_dir + 'predb.mtdb')
    omedb.df2db(out_dir + "predb.mtdb")
    sys.exit(0)


if __name__ == "__main__":
    cli()
