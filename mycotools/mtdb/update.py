#! /usr/bin/env python3

# NEED reinit implementation
# NEED to update introduction
# NEED revert version option (ome-by-ome/list of omes)
# NEED to reference a manually curated duplicate check
# NEED a prohibit option to import prohibited JGI/NCBI IDs and option to update
# NEED to finish --save implementation
# NEED an only one of a strain feature in config
# NEED to pull failed JGI from NCBI
# will require logging whatever NCBI omes directly overlap MycoCosm
# NEED to remove overlap when rerunning failed genomes

import logging
import os
import re
import sys
import json
import time
import shutil
import zipfile
import requests
import argparse
import warnings
import subprocess
import numpy as np
import pandas as pd
from tqdm import tqdm
from Bio import Entrez
from datetime import datetime
from collections import defaultdict
from mycotools.lib import mtdb_sql
from mycotools.lib.dbtools import (
    clean_jgi_token,
    db2df,
    df2db,
    gather_taxonomy,
    get_login,
    primary_db,
    login_check,
    log_editor,
    mtdb,
    mtdb_initialize,
    read_restricted,
    restricted_key,
)
from mycotools.lib.kontools import (
    intro,
    outro,
    format_path,
    prep_output,
    collect_files,
    read_json,
    write_json,
    split_input,
    find_execs,
    setup_logging,
    atomic_write,
)
from mycotools.lib.biotools import fa2dict, gff2list, dict2fa, list2gff
from mycotools.download.ncbi import (
    esearch_ncbi,
    esummary_ncbi,
    run_datasets,
    compile_organism_names,
    main as ncbiDwnld,
)
from mycotools.download.jgi import main as jgiDwnld, validate_jgi_token
from mycotools.utils.ncbi2db import main as ncbi2db
from mycotools.utils.jgi2db import main as jgi2db
from mycotools.mtdb.predb import main as predb2mtdb
from mycotools.mtdb.predb import predb_headers, read_predb, gen_omes
from pathlib import Path

logger = logging.getLogger(__name__)

# exit status for an invalid argument combination; matches argparse's own
# usage-error status so every bad invocation of `mtdb update` exits alike
USAGE_ERROR = 2

# metadata reports acquired per `datasets` call. Reports are KB-scale, so this
# is sized far above the genome chunk (`--chunk`); the CLI and every function
# default share this one value
DEFAULT_REPORT_CHUNK = 10000


def _read_ledger(file_path, comment="#"):
    """Return the meaningful lines of a ledger/sidecar file.

    Yields the shared read half of the ledger parsers below: returns a list of
    right-stripped lines, skipping comment lines (those beginning with
    `comment`) and lines that are empty once stripped. Returns an empty list if
    the file does not exist, so callers can treat a missing ledger as empty.
    """
    if not Path(file_path).is_file():
        return []
    with open(file_path, "r") as raw:
        return [
            line.rstrip()
            for line in raw
            if not line.startswith(comment) and line.strip()
        ]


def validate_t_and_c(config, discrepancy=False):
    """Validate that user understands and accepts the conditions of
    use-restricted data, and that responsibility over confirming the
    desigination of use-restriction is the user's responsibility"""

    # if there is a configuration json, just query that
    if config and not discrepancy:
        # the persisted value is "yes" once accepted, but a bool (True for
        # non-fungal kingdoms) may also be stored
        if str(config.get("nonpublished")).lower() in {"yes", "y", "true"}:
            nonpublished = "yes"
        else:
            nonpublished = False  # weird situation for prokaryotes, how to
            # handle?

    # if there isnt a configuration, alert the user to use-restriction policies
    else:
        logger.debug(
            "Please review JGI use-restricted data policy here: "
            + "https://jgi.doe.gov/user-programs/pmo-overview/policies/"
            + "\nPlease review GenBank use-restricted data policy here: "
            + "https://ncbi.nlm.nih.gov/genbank/"
            + "\nPlease review how Mycotools handles use-restricted data here:"
            + " https://github.com/xonq/mycotools/blob/master/MTDB.md"
        )
        check = ""
        if check.lower() not in {"y", "yes"}:
            check = input(
                "\nWARNING: This is a permanent configuration "
                + "option for the primary MTDB. Do you agree to honor "
                + "the terms and conditions "
                + "of use-restricted JGI and GenBank data; acknowledge that "
                + "Mycotools may not comprehensively determine use-restricted "
                + "designations; and acknowledge that you will validate "
                + "any use-restricted assignments in your local MTDB "
                + "prior to publication?"
                + "\n\nPlease type [y]es/[N]o if you acknowledge these terms: "
            )
        if check.lower() not in {"y", "yes"}:
            logger.info("Rerun without --nonpublished")
            sys.exit(1)

        nonpublished = "yes"

    return nonpublished


def gen_config(
    branch="fungi",
    nonpublished=False,
    jgi=False,
    rank2lineages={},
):

    config = {
        "branch": branch,
        "nonpublished": nonpublished,
        "jgi": jgi,
        "lineage_constraints": rank2lineages,
    }

    return config


def load_config(mycodb_root=None):
    """Load an MTDB's persistent configuration (`<root>/config/mtdb.json`).

    `mycodb_root` defaults to the linked database (`$MYCODB/..`)."""
    if mycodb_root is None:
        if "MYCODB" not in os.environ:
            raise FileNotFoundError("MTDB not linked. Link via `mtdb -i <MTDB_DIR>`")
        mycodb_root = format_path("$MYCODB/..")
    if not mycodb_root.endswith("/"):
        mycodb_root += "/"
    config_path = mycodb_root + "config/mtdb.json"
    if not Path(config_path).is_file():
        raise FileNotFoundError(
            f"corrupted MycotoolsDB - no configuration found at {config_path}"
        )
    config = read_json(config_path)
    # LEGACY installs predate lineage constraints
    config.setdefault("lineage_constraints", {})
    # LEGACY: an unused pointer to a nonexistent ledger (relics are kept in
    # log/relics.txt)
    config.pop("forbidden", None)
    return config


def resolve_init_root(init_dir):
    """Resolve `--init <DIR>` to the MTDB root directory (trailing `/`).

    An existing MTDB root (it holds `config/mtdb.json`) is used as-is, so a
    resumed initialization lands where the first attempt did; any other
    existing directory gets a `mycotoolsdb/` subdirectory; a path that does not
    exist yet becomes the root itself."""
    init_dir = format_path(init_dir, force_dir=True)
    if Path(init_dir + "config/mtdb.json").is_file():
        return init_dir
    elif Path(init_dir).is_dir():
        return init_dir + "mycotoolsdb/"
    return init_dir


def init_db(init_dir, date, kingdom, nonpublished, jgi, rank2lineages):
    """Initialize, or resume initializing, the MTDB rooted at `init_dir`.

    `init_dir` is the root from `resolve_init_root`. A root that already holds a
    configuration (an interrupted initialization) keeps it; otherwise one is
    generated from the arguments. Returns the empty starting database, the
    run's log directory, and the configuration."""
    if not init_dir.endswith("/"):
        init_dir += "/"

    # a linked MTDB may only be (re)initialized in place
    if os.environ.get("MYCODB"):
        linked_root = os.path.realpath(format_path("$MYCODB/.."))
        if not Path(linked_root, "mtdb").is_dir():
            # the linked MTDB was deleted/moved: nothing to protect, and the
            # link is replaced once this initialization connects
            logger.warning("Ignoring stale MTDB link to missing %s", linked_root)
        elif os.path.realpath(init_dir) != linked_root:
            logger.error(
                "MTDB linked at %s. Unlink via `mtdb -u` to initialize elsewhere",
                linked_root,
            )
            sys.exit(175)

    config_path = init_dir + "config/mtdb.json"
    if Path(config_path).is_file():
        # resuming: the persisted options win; `mtdb configure` edits them
        config = load_config(init_dir)
    else:
        config = gen_config(
            branch=kingdom,
            nonpublished=nonpublished,
            jgi=jgi,
            rank2lineages=rank2lineages,
        )
        # a fresh configuration has not accepted the use-restriction terms yet,
        # so the --nonpublished flag it carries must not stand in for acceptance
        config["nonpublished"] = parse_nonpublished(kingdom, nonpublished, None)

    output = prep_output(init_dir, cd=True)
    if not output.endswith("/"):
        output += "/"
    for new_dir in ("data/fna", "data/faa", "data/gff3", "data/db", "config", "mtdb", "log"):
        Path(output + new_dir).mkdir(parents=True, exist_ok=True)

    os.environ.update(
        {
            "MYCOFNA": output + "data/fna/",
            "MYCOFAA": output + "data/faa/",
            "MYCOGFF3": output + "data/gff3/",
            "MYCODB": output + "mtdb/",
        }
    )

    # a root that already holds genomes (an initialization rerun after it
    # completed) continues from them like an update; starting empty would
    # reacquire everything under new ome codes and replace the primary.
    # primary_db() also finds a legacy flat primary, which an empty mtdb.db
    # would otherwise shadow
    existing = primary_db(verbose=False)
    if existing and Path(existing).is_file():
        new_init_db = db2df(existing)
    else:
        mtdb().to_sql(output + "mtdb/" + mtdb_sql.PRIMARY_DB_NAME)
        new_init_db = db2df(mtdb())  # initialize a new database
    write_json(config, config_path, indent=1)

    return new_init_db, f"{output}log/{date}/", config


def parse_dups(file_path):
    """Parse a file of replicated genomes to ignore, for dereplicating
    discrepant NCBI/MycoCosm genus naming (e.g. MycoCosm sometimes names a genus
    by its anamorph rather than the consensus). Requires a manually curated
    file, ideally kept in a central repository."""
    duplicates = {}
    for line in _read_ledger(file_path):
        data = [x.rstrip() for x in line.split("\t") if x]
        if data:
            duplicates[data[0]] = [data[1], data[2], data[3]]
    return duplicates


def acq_forbid_omes(file_path):
    """Parse a file with forbidden ome accessions - ome codes that have been
    used before and are no longer valid"""
    return set(_read_ledger(file_path))


def write_forbid_omes(omes, file_path):
    """Add to a file of forbidden ome accessions so that these are not ever
    used again, even if the codename is removed from the database"""
    # union with any pre-existing relics; atomic_write guards against losing
    # the old data if the write is cancelled midway
    new_relics = set(_read_ledger(file_path)).union(set(omes))
    with atomic_write(file_path) as out:
        out.write("\n".join([str(x) for x in sorted(new_relics)]))


def load_restrictions(log_dir=None):
    """Return `{source: {normalized accession}}` for the genomes barred by
    `mtdb manage -r`. These are kept apart from the failure ledger, so they hold
    whether or not `--failed` resets it, and whatever their stated reason."""
    if log_dir is None:
        log_dir = format_path("$MYCODB/../log/", force_dir=True)
    barred = {"ncbi": set(), "jgi": set()}
    for acc, info in read_restricted(log_dir).items():
        if info["source"] in barred:
            barred[info["source"]].add(restricted_key(acc, info["source"]))
    return barred


def drop_restricted(df, col, source, barred):
    """Remove the rows of `df` whose `col` accession is restricted for
    `source` (see `load_restrictions`)."""
    if not barred.get(source) or col not in df.columns or not len(df):
        return df
    keep = [restricted_key(x, source) not in barred[source] for x in df[col]]
    excluded = len(keep) - sum(keep)
    if excluded:
        logger.info(f"\t{excluded} restricted {source} genome(s) excluded")
        df = df[keep]
    return df


def parse_failed(file_path=None, rerun=False):
    """Parse a file that stores the failed accessions and metadata of the
    attempted acquisition. Return a dictionary that contains the failed
    accession and its metadata."""
    if not Path(file_path).is_file() or rerun:
        with open(file_path, "w") as out:
            out.write("#code\tsource\tversion\tattempt_date")
        return {}
    prev_failed = {}
    for line in _read_ledger(file_path):
        data = [x.rstrip() for x in line.split("\t")]
        while len(data) < 4:
            data.append("")
        prev_failed[data[0]] = {
            "source": data[1],
            "version": data[2],
            "attempt_date": data[3],
        }
    return prev_failed


def parse_jgi2ncbi(file_path):
    """Parse previously collected NCBI to JGI data to limit querying"""
    if not Path(file_path).is_file():
        with open(file_path, "w") as out:
            out.write("#ncbi_acc\tmycocosm_portal")
        return {}
    jgi2ncbi = {}
    for line in _read_ledger(file_path):
        d = line.split("\t")
        jgi2ncbi[d[1].lower()] = d[0]
    return jgi2ncbi


def parse_true_ncbi(file_path):
    """Parse accessions considered to be unique to NCBI"""
    if not Path(file_path).is_file():
        with open(file_path, "w") as out:
            out.write("#ncbi_acc")
        return set()
    return set(_read_ledger(file_path))


def add_true_ncbi(true_ncbi, file_path=None):
    """Add to a ledger of accessions considered to be unique to NCBI"""
    with atomic_write(file_path) as out:
        out.write("#ncbi_acc\n" + "\n".join([str(x) for x in true_ncbi]))


def add_jgi2ncbi(jgi2ncbi, file_path=None):
    """Add to a ledger that seeks to associated NCBI accessions with JGI. This
    is prone to failure given that the field JGI uses to supply their genome
    accession is either absent from some NCBI entries, or is in a different
    field"""
    with atomic_write(file_path) as out:
        out.write("#ncbi_acc\tmycocosm_portal\n")
        for jgi, ncbi in jgi2ncbi.items():
            out.write(ncbi + "\t" + jgi + "\n")


def add_failed(code, source, version, date, file_path):
    """Add genomes to the failed acquisition file, including metadata on where
    it was downloaded, the version attempted to download, and the date of the
    run"""

    version = version.replace("-", "").replace(" 00:00:00", "")
    edit = code + "\t" + source + "\t" + version + "\t" + date
    log_editor(file_path, code, edit)


def read_mycocosm(table_path):
    """Parse a downloaded MycoCosm table into a dataframe, or raise ValueError
    if the file is not that table.

    Encodings are attempted strictest-first. MycoCosm does not declare one, and
    the table carries non-ASCII characters in its publication and strain
    fields, but single-byte codecs such as cp1252 and latin1 map nearly every
    byte, so they do not raise on input that is not theirs -- they silently
    decode it to mojibake. Only utf-8 rejects bytes that are not its own, so
    leading with it is what makes the fallback capable of choosing at all."""

    decode_error = None
    for encoding in ("utf-8", "cp1252", "latin1"):
        try:
            jgi_df = pd.read_csv(table_path, encoding=encoding)
        except UnicodeDecodeError as error:
            decode_error = error
            continue
        except pd.errors.ParserError as error:
            # not a decoding problem: the bytes were text, but not a table
            raise ValueError(f"{table_path} is not parseable as CSV: {error}")

        jgi_df.columns = [x.replace('"', "") for x in jgi_df.columns]
        missing = {"name", "portal"}.difference(set(jgi_df.columns))
        if missing:
            raise ValueError(
                f"{table_path} lacks the MycoCosm column(s) "
                + f"{'/'.join(sorted(missing))}"
            )
        return jgi_df

    raise ValueError(f"{table_path} could not be decoded: {decode_error}")


def dwnld_mycocosm(
    out_file,
    mycocosm_url="https://mycocosm.jgi.doe.gov/ext-api/mycocosm/catalog/download-group?flt=&seq=all&pub=all&grp=fungi&srt=released&ord=desc",
    max_attempts=3,
):
    """Download the MycoCosm genome data spreadsheet and return a Pandas
    dataframe of the data.

    The download is only accepted once it parses as the MycoCosm table. JGI
    answers a failed request with a 404 HTML page, which curl reports as a
    success unless it is asked not to, so an outage would otherwise be cached
    to out_file as though it were data -- and because the presence of out_file
    is what marks the download done, every later run would reread the error
    page rather than retry the download."""

    check_curl = find_execs(["curl"], verbose=False)

    if Path(out_file).is_file():
        try:
            return read_mycocosm(out_file)
        except ValueError as error:
            logger.warning(f"discarding unusable MycoCosm table: {error}")
            Path(out_file).unlink()

    for attempt in range(1, max_attempts + 1):
        if attempt > 1:
            time.sleep(3 * 2 ** (attempt - 2))
        try:
            if check_curl:
                # --fail turns an HTTP error into a non-zero exit rather than a
                # saved error page; --location follows the redirect JGI issues.
                # curl's stderr is captured rather than inherited so that its
                # 404 does not print over the run -- the exit status is what
                # this needs, and the message is only worth a debug line
                subprocess.run(
                    ["curl", "--fail", "--location", "--silent", "--show-error",
                     "-o", out_file + ".tmp", mycocosm_url],
                    check=True,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                )
            else:
                resp = requests.get(mycocosm_url)
                resp.raise_for_status()
                with open(out_file + ".tmp", "wb") as f:
                    f.write(resp.content)
            jgi_df = read_mycocosm(out_file + ".tmp")
        except (subprocess.CalledProcessError, requests.RequestException,
                ValueError) as error:
            # one failed attempt is not news until they have all failed, and
            # during a JGI outage this fires every time -- reporting each 404
            # buries the run in noise that says nothing the final message does
            # not say once
            logger.debug(f"MycoCosm table attempt {attempt} failed: {error}")
            Path(out_file + ".tmp").unlink(missing_ok=True)
            continue
        shutil.move(out_file + ".tmp", out_file)
        return jgi_df

    # every attempt failed the same way, which is far more often JGI being down
    # than anything wrong locally -- MycoCosm's ext-api has served nothing but
    # its 404 page for days at a time, and it is what this URL resolves to
    logger.error(
        "MycoCosm may be inaccessible; no table was retrieved in "
        + f"{max_attempts} attempts"
    )
    sys.exit(24)


def dwnld_ncbi_metadata(
    ncbi_file,
    ncbi_url="https://ftp.ncbi.nlm.nih.gov/genomes/GENOME_REPORTS/",
    group="eukaryotes",
):
    """Download the NCBI genome data spreadsheet for prokaryotes or
    eukaryotes, and return a Pandas dataframe"""

    ncbi_url = ncbi_url + group + ".txt"

    def _read_report(path):
        # an error page or empty transfer lacks the accession column; reject it
        # rather than cache it, since the cached file marks the download done
        df = pd.read_csv(path, sep="\t")
        if "Assembly Accession" not in df.columns:
            raise ValueError("not an NCBI genome report")
        return df

    if Path(ncbi_file).is_file():
        try:
            return _read_report(ncbi_file)
        except (ValueError, pd.errors.ParserError, pd.errors.EmptyDataError) as error:
            logger.warning(f"discarding unusable NCBI genome report: {error}")
            Path(ncbi_file).unlink()

    max_attempts = 3
    for attempt in range(1, max_attempts + 1):
        if attempt > 1:
            time.sleep(3 * 2 ** (attempt - 2))
        # --fail makes an HTTP error a non-zero exit instead of a saved error
        # page; a transfer cut off mid-way also exits non-zero
        exit_code = subprocess.call(
            ["curl", "--fail", "--location", ncbi_url, "-o", ncbi_file + ".tmp"]
        )
        if exit_code:
            logger.debug(f"NCBI genome report attempt {attempt} failed: {exit_code}")
            Path(ncbi_file + ".tmp").unlink(missing_ok=True)
            continue
        try:
            ncbi_df = _read_report(ncbi_file + ".tmp")
        except (ValueError, pd.errors.ParserError, pd.errors.EmptyDataError) as error:
            logger.debug(f"NCBI genome report attempt {attempt} unusable: {error}")
            Path(ncbi_file + ".tmp").unlink(missing_ok=True)
            continue
        shutil.move(ncbi_file + ".tmp", ncbi_file)
        return ncbi_df

    logger.error(
        f"NCBI genome report unavailable after {max_attempts} attempts: {ncbi_url}"
    )
    sys.exit(25)


def dwnld_data_reports(
    accs,
    out_dir,
    api=None,
    report_chunk=DEFAULT_REPORT_CHUNK,
    max_attempts=3,
    exit_code=11,
    label="GenBank",
):
    """Acquire NCBI assembly data reports; return acc2org, acc2meta, failed.

    `datasets` is called on `report_chunk` accessions at a time rather than on
    the whole list at once. A from-scratch initialization queries >16,000
    accessions, and one request that large is both slow enough to be dropped
    mid-transfer and all-or-nothing when it is: a single failure discards every
    record. Each chunk downloads into its own directory and is left there, so an
    interrupted run resumes at the first chunk it had not finished.

    These are dehydrated metadata records rather than genomes, so a chunk is a
    few hundred KB and is sized well above the genome chunk: the transfer is
    nowhere near large enough to be what NCBI resets, and a smaller size would
    only multiply the requests a from-scratch run makes."""
    acc2org, acc2meta, failed = {}, {}, []
    empty_chunks = []

    # a run started before chunking landed leaves a single whole-list download
    # here; parse it rather than re-acquiring everything
    legacy_dir = out_dir + "ncbi_dataset/"
    if Path(legacy_dir + "data/assembly_data_report.jsonl").is_file():
        return compile_organism_names(legacy_dir)

    acc_chunks = [
        accs[i : i + report_chunk] for i in range(0, len(accs), report_chunk)
    ]
    # `datasets` draws its own per-call bar, which is meaningless here because
    # it restarts every chunk; it is silenced below in favor of one bar over the
    # whole acquisition
    for chunk_i, acc_chunk in enumerate(
        tqdm(
            acc_chunks,
            total=len(acc_chunks),
            desc=f"{label} reports",
            unit=" chunk",
            disable=len(acc_chunks) < 2,
        )
    ):
        chunk_dir = f"{out_dir}chunk_{chunk_i}/"
        acc_file = f"{chunk_dir}assembly_accs.txt"
        unzip_dir = f"{chunk_dir}ncbi_dataset/"
        zip_path = f"{chunk_dir}ncbi_dataset.zip"
        if not Path(chunk_dir).is_dir():
            Path(chunk_dir).mkdir(parents=True)

        # only reuse a completed chunk that covers exactly these accessions;
        # otherwise the chunk boundaries have shifted since it was written and
        # its contents no longer correspond to this index
        expected = "\n".join(acc_chunk)
        cached = (
            Path(unzip_dir).is_dir()
            and Path(acc_file).is_file()
            and Path(acc_file).read_text() == expected
        )
        if not cached:
            shutil.rmtree(unzip_dir, ignore_errors=True)
            with open(acc_file, "w") as out:
                out.write(expected)
            # every message in this loop is debug: a retry is routine, it would
            # overdraw the bar above, and a chunk that never succeeds is
            # accounted for in the single summary once the bar has finished
            attempts = 0
            while attempts < max_attempts:
                if attempts:
                    logger.debug(f"Reattempting {label} chunk {chunk_i + 1}")
                    if Path(zip_path).is_file():
                        Path(zip_path).unlink()
                attempts += 1
                run_datasets(
                    None,
                    acc_file,
                    chunk_dir,
                    True,
                    api=api,
                    verbose=False,
                    # datasets' own stderr would overdraw the chunk bar above;
                    # it is kept at debug, and the failures below are what the
                    # user is told about
                    mute_stderr=True,
                )
                try:
                    with zipfile.ZipFile(zip_path, "r") as zip_ref:
                        zip_ref.extractall(chunk_dir)
                    Path(zip_path).unlink()
                    break
                except zipfile.BadZipFile:
                    # a truncated archive is corruption rather than absence, and
                    # exhausting the attempts on it is fatal -- so this one is
                    # said out loud
                    if attempts == max_attempts:
                        logger.error(f"{label} chunk {chunk_i + 1} download corrupted")
                        sys.exit(exit_code)
                    logger.debug(f"datasets download corrupted - {attempts}")
                except FileNotFoundError:
                    logger.debug(f"datasets failed - {attempts}")

        # datasets exited without writing a report on every attempt: the chunk
        # holds no retrievable genomes, which is not fatal to the remainder
        if not Path(unzip_dir + "data/assembly_data_report.jsonl").is_file():
            empty_chunks.append(chunk_i + 1)
            continue

        c_acc2org, c_acc2meta, c_failed = compile_organism_names(unzip_dir)
        acc2org.update(c_acc2org)
        acc2meta.update(c_acc2meta)
        failed.extend(c_failed)
        logger.debug(
            f"\t\t{label} chunk {chunk_i + 1}/{len(acc_chunks)}: "
            + f"{len(c_acc2meta)} genomes"
        )

    # one line once the bar is done, rather than a burst of them through it;
    # empty chunks are routine for the RefSeq pass, where most accessions are
    # speculative, so this reports the scale and leaves the detail to -v
    if empty_chunks:
        logger.warning(
            f"{len(empty_chunks)}/{len(acc_chunks)} {label} chunk(s) returned "
            + f"no genomes ({len(empty_chunks) * report_chunk} accessions at "
            + "most); "
            + "rerun with -v for the datasets output"
        )
        logger.debug(f"empty {label} chunks: {empty_chunks}")

    return acc2org, acc2meta, failed


def prep_taxa_cols(
    df,
    taxonomy_dir,
    col="#Organism/Name",
    api=None,
    acc2org={},
    max_attempts=3,
    report_chunk=DEFAULT_REPORT_CHUNK,
):

    skip_prep = list(acc2org.keys())
    skip = set(x.upper().replace("GCF", "GCA") for x in skip_prep)
    if not Path(taxonomy_dir).is_dir():
        Path(taxonomy_dir).mkdir()

    gb_accs = [x for x in list(df["assembly_acc"]) if x not in skip]
    acc2org_n, acc2meta, org_failed = dwnld_data_reports(
        gb_accs,
        taxonomy_dir,
        api=api,
        report_chunk=report_chunk,
        max_attempts=max_attempts,
        exit_code=11,
        label="GenBank",
    )
    logger.info(
        "%s %s",
        f"\t\t{len(acc2meta) + len(org_failed)}",
        "genomes queried from GenBank",
    )

    acc2org = {**acc2org, **acc2org_n}

    df["strain"] = ""
    todel = set()
    for i, row in df.iterrows():
        acc = row["assembly_acc"]
        if acc in acc2org:
            df.at[i, "genus"] = acc2org[acc]["genus"]
            df.at[i, "species"] = acc2org[acc]["species"]
            df.at[i, "strain"] = acc2org[acc]["strain"]
        else:
            todel.add(i)

    df = df[~df.index.isin(todel)]

    return df, acc2meta, acc2org


def prep_jgi_cols(jgi_df, name_col="name"):

    # fillna first: under pandas>=3 `astype(str)` keeps missing values as NaN
    # (the new `str` dtype) rather than stringifying them to 'nan'
    jgi_df["publication(s)"] = jgi_df["publication(s)"].fillna("").astype(str)
    # default every row: names without a strain never reach the version parse,
    # and a NaN version reloads as "" from the cached .jgi.posttax.df
    jgi_df["version"] = 0.0
    for i, row in jgi_df.iterrows():
        taxa = re.sub(r"[^ a-zA-Z0-9\.]", "", row[name_col]).split()
        jgi_df.at[i, "genus"] = taxa[0].replace(".", "")
        jgi_df.at[i, "publication(s)"] = jgi_df.at[i, "publication(s)"].replace(
            '"""', ""
        )
        if len(taxa) > 1:
            jgi_df.at[i, "species"] = taxa[1]
            if len(taxa) > 2:
                jgi_df.at[i, "strain"] = "".join(taxa[2:])
                vers_search = re.search(r"v(\d+\.\d+$)", jgi_df["strain"][i])
                if vers_search is not None:
                    version = vers_search[1]
                    jgi_df.at[i, "version"] = float(version)
                    jgi_df.at[i, "strain"] = jgi_df["strain"][i][: -len(vers_search[0])]
                else:
                    jgi_df.at[i, "version"] = 0
                jgi_df.at[i, "strain"] = jgi_df.at[i, "strain"].replace(".", "")
        else:
            jgi_df.at[i, "species"] = "sp."

    jgi_df = jgi_df.sort_values(by="version", ascending=False)
    jgi_df = jgi_df.drop_duplicates("portal")

    return jgi_df


def clean_ncbi_df(
    ncbi_df_init, update_path, kingdom="Fungi", api=None, max_attempts=3,
    report_chunk=DEFAULT_REPORT_CHUNK
):
    ncbi_df = ncbi_df_init.rename(columns={"Assembly Accession": "assembly_acc"}).astype(str).replace(np.nan, "")

    acc2org_path = update_path + "../gca2org.tsv"
    acc2org = {}
    if Path(acc2org_path).is_file():
        with open(acc2org_path, "r") as raw:
            for line in raw:
                d = line.split("\t")
                acc2org[d[0]] = {
                    "genus": d[1],
                    "species": d[2],
                    "strain": d[3].rstrip(),
                }

    if kingdom.lower() == "fungi":
        # extract group of interest (case sensitive to first letter)
        ncbi_df = ncbi_df[ncbi_df["Group"] == "Fungi"]
    elif kingdom.lower() in {"plants", "viridiplantae"}:
        ncbi_df = ncbi_df[ncbi_df["Group"] == "Plants"]
    elif kingdom.lower() in {"animals", "metazoa"}:
        ncbi_df = ncbi_df[ncbi_df["Group"] == "Animals"]
    elif kingdom.lower() in {"bacteria", "prokaryotes"}:
        ncbi_df = ncbi_df[ncbi_df["Group"] != "Archaea"]
    elif kingdom.lower() in {"archaea"}:
        ncbi_df = ncbi_df[ncbi_df["Group"] == "Archaea"]

    ncbi_df = ncbi_df[ncbi_df["assembly_acc"].str.startswith(("GCA", "GCF"))]
    ncbi_df, acc2meta, acc2org = prep_taxa_cols(
        ncbi_df,
        update_path + "taxonomy/",
        api=api,
        acc2org=acc2org,
        report_chunk=report_chunk,
    )

    with atomic_write(acc2org_path) as out:
        for acc, org in acc2org.items():
            org_meta = f'{org["genus"]}\t{org["species"]}\t{org["strain"]}'
            out.write(f"{acc}\t{org_meta}\n")

    # remove entries without sufficient metadata
    ncbi_df = ncbi_df.dropna(subset=["genus"])

    # remove assembly- & annotation-lacking entries
    ncbi_df = ncbi_df[~ncbi_df["Genes"].isin({"-", "", "0"})]
    ncbi_df = ncbi_df[~ncbi_df["Proteins"].isin({"-", "", "0"})]
    ncbi_df = ncbi_df[~ncbi_df["assembly_acc"].isin({"-", "", "0"})]

    # sort by version, keep most recent version of duplicate assemblies
    ncbi_df["version"] = pd.to_datetime(ncbi_df["Modify Date"])
    ncbi_df = ncbi_df.sort_values(by="version", ascending=False)
    ncbi_df = ncbi_df.drop_duplicates("assembly_acc")

    # check for explicit new versions of assemblies
    ncbi_df["assembly_base"] = [x[: x.find(".")] for x in list(ncbi_df["assembly_acc"])]
    ncbi_df["assembly_vers"] = [x[x.find(".") :] for x in list(ncbi_df["assembly_acc"])]
    ncbi_df = ncbi_df.sort_values(by="assembly_vers", ascending=False)
    ncbi_df = ncbi_df.drop_duplicates("assembly_base")

    return ncbi_df, acc2meta


def exec_rm_overlap(ncbi_df, todel_i):
    """Execute the removal of JGI redundancy from NCBI genomes and create a
    DataFrame that represents the overlapping genomes.

    Returns (ncbi_df without the overlap, the overlap) -- the order both callers
    unpack. It previously returned them swapped, so the JGI-redundant NCBI
    genomes were downloaded and the NCBI-unique ones were discarded."""
    todel = ncbi_df.index.intersection(todel_i)
    ncbi_jgi_overlap = ncbi_df.loc[todel]
    ncbi_df = ncbi_df.drop(todel)
    return ncbi_df, ncbi_jgi_overlap


def rm_ncbi_overlap(ncbi_df, mycocosm_df, jgi2ncbi, fails=set(), acc2meta={}, api=3):
    """Acquire MycoCosm assembly accessions from NCBI.
    pd.DataFrame(ncbi_df) = post clean ncbi_df;
    set(mycocosm_omes) = set of lower-cased mycocosm genome codes;
    api = number of iterations before sleeping (3/10);
    First, obtain the genome UID by esearching via Entrez;
    Next, use the genome UID to obtain the genome summary via Entrez;
    Finally, relate the accession to the MycoCosm dataframe"""
    version_comp = re.compile(r"\s[Vv]\d+\.\d+")
    mycocosm_omes = set([x.lower() for x in list(mycocosm_df["portal"])])

    todel = []
    ncbi2jgi, jgi2biosample = {v: k for k, v in jgi2ncbi.items()}, {}
    ass_count = 0

    # could vectorize these
    jgi_names = {
        f"{v['genus']}_{v['species']}_{v['strain']}" for k, v in mycocosm_df.iterrows()
    }
    jgi_gen_sp = {f"{v['genus']}_{v['species']}" for k, v in mycocosm_df.iterrows()}
    for i, row in tqdm(ncbi_df.iterrows(), total=len(ncbi_df)):
        if row["assembly_acc"] in ncbi2jgi:
            jgi2biosample[ncbi2jgi[row["assembly_acc"]]] = row["BioSample Accession"]
            todel.append(i)
        #        elif row['assembly_acc'] in fails:
        #           pass
        #            todel.append(i)
        elif row["assembly_acc"] not in fails:
            if row["assembly_acc"] in acc2meta:
                ass_name = acc2meta[row["assembly_acc"]]["accession"]
                submitter = acc2meta[row["assembly_acc"]]["submitter"]
            else:
                ass_uid = esearch_ncbi(row["assembly_acc"], "assembly", "assembly")
                if ass_uid is None:
                    # NCBI unreachable, not "no hit": `fails` is persisted as
                    # supported (NCBI-unique) genomes, so leave it out and let
                    # the next run check it again
                    continue
                elif not ass_uid:
                    fails.add(row["assembly_acc"])
                    continue
                # this is a huge bottleneck, taking approximately 1s per query
                try:
                    # UIDs are strings; compare numerically for the newest
                    summary = esummary_ncbi(max(ass_uid, key=int), "assembly")
                except RuntimeError as error:
                    logger.warning(f"{row['assembly_acc']}: {error}; skipped")
                    continue
                ass_name_prep = summary["DocumentSummarySet"]["DocumentSummary"][0][
                    "AssemblyName"
                ]
                ass_name = version_comp.sub("", ass_name_prep)
                submitter = summary["DocumentSummarySet"]["DocumentSummary"][0][
                    "SubmitterOrganization"
                ]
            if ass_name.lower() in mycocosm_omes:
                todel.append(i)
                jgi2ncbi[ass_name.lower()] = row["assembly_acc"]
                jgi2biosample[ass_name.lower()] = row["BioSample Accession"]
            elif any(
                x in submitter.lower()
                for x in ["joint genome institute", "jgi", "joint_genome_institute"]
            ):  # very crude, but mycocosm does not give the option to be
                # systematic
                todel.append(i)
                jgi2ncbi[ass_name.lower() + f"${ass_count}"] = row["assembly_acc"]
                jgi2biosample[ass_name.lower() + f"${ass_count}"] = row[
                    "BioSample Accession"
                ]
                ass_count += 1
            elif f"{row['genus']}_{row['species']}_{row['strain']}" in jgi_names:
                todel.append(i)
                jgi2ncbi[f"{row['genus']}_{row['species']}_{row['strain']}"] = row[
                    "assembly_acc"
                ]
                jgi2biosample[
                    f"{row['genus']}_{row['species']}_{row['strain']}_{ass_count}"
                ] = row["BioSample Accession"]
                ass_count += 1
            elif (
                not row["strain"].rstrip()
                and f'{row["genus"]}_{row["species"]}' in jgi_gen_sp
            ):
                # unfortunately we cannot validate that this is either a JGI or
                # NCBI unique specimen, but to err on the side of caution we
                # should remove it.
                todel.append(i)
                gen_sp = f'{row["genus"]}_{row["species"]}'
                jgi2ncbi[gen_sp] = row["assembly_acc"]
                jgi2biosample[gen_sp] = row["BioSample Accession"]
            else:
                fails.add(row["assembly_acc"])

    ncbi_df, ncbi_jgi_overlap = exec_rm_overlap(ncbi_df, todel)

    return ncbi_df, jgi2ncbi, jgi2biosample, fails, ncbi_jgi_overlap, todel


def write_primary(db, date, update_path=None):
    """Install `db` as the primary MTDB.

    The primary is the SQLite database at `$MYCODB/mtdb.db`, written atomically
    so an interrupted update can never leave a partial database where
    `primary_db()` would pick it up. The outgoing primary is archived under
    `log/<date>/` first, alongside a `.mtdb` snapshot of the new one -- every
    historical primary stays readable with nothing but a text editor."""
    new_path = format_path("$MYCODB/" + mtdb_sql.PRIMARY_DB_NAME)
    prior = primary_db(verbose=False)

    # copy, rather than move, so a failed write leaves the old primary in place
    if update_path and prior and Path(prior).is_file():
        archive = update_path + Path(prior).name
        if format_path(prior) != format_path(archive):
            shutil.copy(prior, archive)

    db.to_sql(new_path)

    if update_path:
        db.df2db(update_path + date + ".mtdb", headers=True)
    # a dated flat primary predates the SQLite backend; it has been archived, so
    # drop it rather than leave a stale database beside the real one
    if prior and Path(prior).is_file() and format_path(prior) != format_path(new_path):
        Path(prior).unlink()
    return new_path


def mk_wrk_dirs(update_path):
    """Make the download directories in the update path"""
    wrk_dirs = ["faa/", "fna/", "gff3/"]
    for wrk_dir in wrk_dirs:
        if not Path(update_path + wrk_dir).is_dir():
            Path(update_path + wrk_dir).mkdir()


def prepare_ref_db(ref_db, date):
    """Prepare MTDBs of the data in the reference MTDB that are from the two
    download sources"""
    ref_db["acquisition_date"] = [date for x in ref_db["acquisition_date"]]
    ref_db = ref_db.set_index()

    jgi = mtdb(
        {k: v for k, v in ref_db.items() if v["source"].lower() == "jgi"}, index="ome"
    )
    ncbi = mtdb(
        {k: v for k, v in ref_db.items() if v["source"].lower() == "ncbi"}, index="ome"
    )
    if set(ref_db.keys()).difference(set(jgi.keys()).union(set(ncbi.keys()))):
        logger.warning(
            '\tWARNING: reference entries that are not labeled "jgi/ncbi" are excluded'
        )

    return jgi.mtdb2pd(), ncbi.mtdb2pd()


def _ome_sort_key(ome):
    """Numeric sort key for an ome code, so fusgra10 sorts above fusgra9 and
    fusgra1.1 above fusgra1"""
    nums = re.search(r"(\d+)(?:\.(\d+))?$", ome)
    if not nums:
        return (0, 0, ome)
    return (int(nums[1]), int(nums[2] or 0), ome)


def _version_key(version):
    """Comparable key for a MycoCosm version string (v2.1 > v2.0 > v2)"""
    return tuple(int(x) for x in re.findall(r"\d+", str(version)))


def internal_redundancy_check(db):
    """Check the inputted database for overlapping assembly accessions and
    dereplicate, including those with different versions of the same
    accession"""
    db = mtdb.pd2mtdb(db).set_index()
    ncbi_db = {k: v for k, v in db.items() if v["source"] == "ncbi"}
    jgi_db = {k: v for k, v in db.items() if v["source"] == "jgi"}

    ncbi_accs = defaultdict(list)
    for ome, row in ncbi_db.items():
        ass_acc = row["assembly_acc"].split(".")[0]
        ncbi_accs[ass_acc].append(ome)
    red_ncbi = {k: v for k, v in ncbi_accs.items() if len(v) > 1}
    for ass_acc, omes in red_ncbi.items():
        omes = sorted(omes, key=_ome_sort_key, reverse=True)  # large ome number to small
        accs = defaultdict(list)
        for ome in omes:
            try:
                acc_ver = int(
                    ncbi_db[ome]["assembly_acc"][
                        ncbi_db[ome]["assembly_acc"].find(".") + 1 :
                    ]
                )
            except ValueError:
                acc_ver = 0
            accs[acc_ver].append(ome)
        max_ver = max(accs.keys())
        for ver, omes in accs.items():
            if ver != max_ver:
                for ome in omes:
                    del db[ome]
            else:
                for ome in omes[1:]:
                    del db[ome]

    jgi_accs = defaultdict(list)
    for ome, row in jgi_db.items():
        ass_acc = row["assembly_acc"]
        jgi_accs[ass_acc].append(ome)
    red_jgi = {k: v for k, v in jgi_accs.items() if len(v) > 1}
    for ass_acc, omes in red_jgi.items():
        omes = sorted(omes, key=_ome_sort_key, reverse=True)
        accs = defaultdict(list)
        for ome in omes:
            accs[_version_key(jgi_db[ome]["version"])].append(ome)
        max_ver = max(accs.keys())
        for ver, omes in accs.items():
            if ver != max_ver:
                for ome in omes:
                    del db[ome]
            else:
                for ome in omes[1:]:
                    del db[ome]

    return db2df(db.reset_index())


def read_prev_tax(tax_path):
    """Open a genus to taxonomy JSON path"""
    tax_dicts = {}
    for line in _read_ledger(tax_path):
        data = line.split("\t")
        tax_dicts[data[0]] = json.loads(data[1])
    return tax_dicts


def has_rows(db):
    """Whether an MTDB (or None) holds any genomes. An empty unindexed MTDB is
    still a non-empty dict - its column keys map to empty lists - so it cannot
    be tested for content by truthiness"""
    if db is None:
        return False
    if getattr(db, "index", None):
        return bool(len(db))
    return bool(len(db.get("ome", [])))


def combine_updates(jgi_mtdb, ncbi_mtdb):
    """Combine the per-source update MTDBs into one unindexed MTDB, or return
    None when neither acquired anything"""
    combined = {}
    for update in (jgi_mtdb, ncbi_mtdb):
        if has_rows(update):
            combined.update(update.set_index("ome"))
    if not combined:
        return None
    return mtdb(combined, index="ome").reset_index()


def ref_update(
    ref_db,
    update_path,
    date,
    rerun,
    jgi_token,
    config,
    ncbi_api,
    cpus=1,
    check_MD5=True,
    group="eukaryotes",
    kingdom="Fungi",
    remove=True,
    taxonomy=True,
    chunk=25,
    tape_wait=None,
):
    """Initialize/Update the primary MTDB based on a reference database
    acquired external from any existing primary MTDB"""
    # NEED to mark none for new databases' refdb
    # initialize update
    logger.info("Initializing run")
    mk_wrk_dirs(update_path)

    jgi_df, ncbi_df = prepare_ref_db(ref_db, date)
    barred = load_restrictions()
    jgi_df = drop_restricted(jgi_df, "assembly_acc", "jgi", barred)
    ncbi_df = drop_restricted(ncbi_df, "assembly_acc", "ncbi", barred)

    # run JGI
    if jgi_token and len(jgi_df) > 0:
        logger.info("Assimilating MycoCosm")
        jgi_predb_path = update_path + date + ".jgi.predb2.mtdb"

        if not Path(jgi_predb_path).is_file():
            logger.info("Downloading MycoCosm data")
            jgi_deferred = set()
            post_jgi_df, jgi_dwnld_failed = jgiDwnld(
                jgi_df,
                update_path,
                jgi_token,
                deferred=jgi_deferred,
                restore_wait=tape_wait,
                defer_tape=True,
            )
            jgi_predb = post_jgi_df.rename(
                columns={
                    "fna_path": "assemblyPath",
                    "gff3_path": "gffPath",
                }
            )

            logger.info("Curating MycoCosm data")
            jgi_premtdb = jgi_predb.fillna("").to_dict(orient="list")
            # jgiDwnld reports bare portal ids; the failed ledger records
            # [accession, version] pairs. Genomes only awaiting a JGI tape
            # restore are retryable, so they are not recorded as failures
            versions = dict(zip(jgi_df["assembly_acc"], jgi_df["version"]))
            jgi_failed = [
                [acc, versions.get(acc, "")]
                for acc in jgi_dwnld_failed
                if acc not in jgi_deferred
            ]
            if jgi_deferred:
                logger.info(
                    f"\t{len(jgi_deferred)} genome(s) awaiting JGI tape restore; "
                    "they will be retried on the next run"
                )
            # a downloaded assembly path is required to curate; if no JGI genome
            # was successfully retrieved (e.g. all portals failed) skip curation
            # rather than raising a KeyError and aborting the whole run
            if "assemblyPath" in jgi_premtdb:
                jgi_mtdb, jgi_failed1 = predb2mtdb(
                    jgi_premtdb,
                    mtdb(),
                    update_path,
                    #                                            forbidden = forbid_omes,
                    cpus=cpus,
                    remove=remove,
                    spacer="\t\t",
                )
                jgi_failed.extend(jgi_failed1)
            else:
                logger.warning(
                    "No JGI assemblies downloaded; skipping MycoCosm curation"
                )
                jgi_mtdb = mtdb()
            jgi_mtdb.df2db(jgi_predb_path)
            for failure in jgi_failed:
                add_failed(
                    failure[0],
                    "jgi",
                    str(failure[1]),
                    date,
                    format_path("$MYCODB/../log/failed.tsv"),
                )

        else:
            jgi_mtdb = mtdb(jgi_predb_path)

    else:
        if len(jgi_df) > 0:
            logger.warning(
                f"{len(jgi_df)} MycoCosm reference entries skipped: MycoCosm "
                "requires a JGI token and --mycocosm"
            )
        jgi_mtdb = mtdb()
    new_db = jgi_mtdb.mtdb2pd()

    logger.info("Assimilating NCBI")
    if not Path(update_path + date + ".ncbi.predb").is_file():
        logger.info("Downloading NCBI data")
        ncbi_predb, ncbi_failed1 = ncbiDwnld(
            assembly=True,
            proteome=False,
            gff3=True,
            ncbi_df=ncbi_df,
            remove=True,
            output_path=update_path,
            column="assembly_acc",
            ncbi_column="genome",
            check_MD5=check_MD5,
            verbose=True,
            chunk=chunk,
        )

        for failure in ncbi_failed1:
            add_failed(
                failure[0],
                "ncbi",
                str(failure[1]),
                date,
                format_path("$MYCODB/../log/failed.tsv"),
            )

        #        for dup in new_dups:
        #           add_dups(dup, new_dups[dup], format_path('$MYCODB/../log/duplicates.tsv'))
        ncbi_predb.to_csv(update_path + date + ".ncbi.predb", sep="\t", index=None)
    else:
        #        refdbncbi = mtdb(update_path + date + '.ncbi.ref.mtdb')
        ncbi_predb = pd.read_csv(update_path + date + ".ncbi.predb", sep="\t")

    logger.info("Curating NCBI data")
    if not Path(update_path + date + ".ncbi.predb2.mtdb").is_file():
        for key in ncbi_predb.columns:
            ncbi_predb[key] = ncbi_predb[key].fillna("")
        ncbi_predb["version"] = ncbi_predb["version"].astype(str)
        ncbi_premtdb = ncbi_predb.to_dict(orient="list")
        ncbi_mtdb, ncbi_failed2 = predb2mtdb(
            ncbi_premtdb,
            mtdb(),
            update_path,
            #                                       forbidden = forbid_omes,
            cpus=cpus,
            remove=remove,
            spacer="\t\t",
        )
        for failure in ncbi_failed2:
            add_failed(
                failure[0],
                "ncbi",
                str(failure[1]),
                date,
                format_path("$MYCODB/../log/failed.tsv"),
            )
        ncbi_mtdb.df2db(update_path + date + ".ncbi.predb2.mtdb")
    else:
        ncbi_mtdb = mtdb(f"{update_path}{date}.ncbi.predb2.mtdb")

    try:
        ncbi_db = db2df(update_path + date + ".ncbi.predb2.mtdb")
    except pd.errors.EmptyDataError:
        ncbi_db = pd.DataFrame({x: [] for x in mtdb.columns})
    if len(ncbi_db) > 0:
        #        df2db(ncbi_db, ncbi_db_path)
        new_db = pd.concat([new_db, ncbi_db])

    logger.info("Assimilating NCBI taxonomy data")
    new_mtdb = mtdb.pd2mtdb(new_db)

    if kingdom.lower() == "fungi":
        rank = "kingdom"
    else:
        rank = "superkingdom"

    update_mtdb = combine_updates(jgi_mtdb, ncbi_mtdb)
    if update_mtdb is None:
        logger.info("No updates")
        sys.exit(0)

    if taxonomy:  # already completed
        tax_path = f"{update_path}../taxonomy.tsv"
        tax_dicts = read_prev_tax(tax_path)
        tax_dicts = gather_taxonomy(
            new_mtdb,
            api_key=ncbi_api,
            king=kingdom,
            rank=rank,
            output_path=tax_path,
            tax_dicts=tax_dicts,
        )
        genus_dicts = new_mtdb.assimilate_tax(tax_dicts)
        update_mtdb.assimilate_tax(genus_dicts)

    return new_mtdb, update_mtdb


def extract_constraint_lineages(
    df, ncbi_api, kingdom, lineage_constraints, tax_dicts, tax_path
):
    """Extract genera from NCBI and JGI Pandas dataframes
    that hit a dictionary of lineages of interest"""

    # begin extracting lineages of interest and store tax_dicts for later
    if "taxonomy" not in df.columns:
        df["taxonomy"] = [{} for x in range(len(df))]
    if kingdom.lower() in {"fungi", "plants", "animals", "metazoa", "viridiplantae"}:
        query_rank = "kingdom"
    else:
        query_rank = "superkingdom"

    # skip querying ncbi if we are only gathering the genus
    if not set(lineage_constraints.keys()).difference({"genus"}):
        passing_tax = set(x[0].upper() + x[1:] for x in lineage_constraints["genus"])
        df = df[df["genus"].isin(passing_tax)]
        return tax_dicts, df

    tax_dicts = gather_taxonomy(
        df,
        api_key=ncbi_api,
        king=kingdom,
        rank=query_rank,
        tax_dicts=tax_dicts,
        output_path=tax_path,
    )

    lineage_constraints = {k: set(v) for k, v in lineage_constraints.items()}

    # extract genera that pass
    passing_tax = set()
    if "genus" in lineage_constraints:
        # add constraint genera immediately
        passing_tax = set(x[0].upper() + x[1:] for x in lineage_constraints["genus"])
        lineage_constraints = {
            k: v for k, v in lineage_constraints.items() if k != "genus"
        }

    for genus, tax in tax_dicts.items():
        for rank, lineages in lineage_constraints.items():
            if rank in tax:
                if tax[rank].lower() in lineages:
                    passing_tax.add(genus)

    df = df[df["genus"].isin(passing_tax)]
    
    return tax_dicts, df


def taxonomy_update(
    db,
    update_path,
    date,
    config,
    ncbi_api,
    rank="kingdom",
    group="fungi",
):
    """Reset the taxonomy for the entire database and overwrite the previous
    tax path data to accomodate new taxonomy"""
    # the primary is loaded as a DataFrame; assimilate_tax and write_primary
    # need an (unindexed) MTDB
    if isinstance(db, pd.DataFrame):
        db = mtdb({x: list(db[x]) for x in mtdb.columns})
    db = db.reset_index()
    db["taxonomy"] = [{} for x in db["taxonomy"]]
    tax_path = f"{update_path}../taxonomy.tsv"
    gca_path = f"{update_path}../gca2org.tsv"
    if Path(tax_path).is_file():
        Path(tax_path).rename(update_path + "old_taxonomy.tsv")
    if Path(gca_path).is_file():
        Path(gca_path).rename(update_path + "old_gca2org.tsv")
    tax_dicts = gather_taxonomy(
        db, api_key=ncbi_api, king=group, rank=rank, output_path=tax_path
    )
    genus_dicts = db.assimilate_tax(tax_dicts)
    return db


def rogue_update(
    db,
    update_path,
    date,
    rerun,
    jgi_token,
    config,
    ncbi_api,
    cpus=1,
    check_MD5=True,
    group="eukaryotes",
    kingdom="Fungi",
    remove=True,
    lineage_constraints={},
    chunk=25,
    report_chunk=DEFAULT_REPORT_CHUNK,
    tape_wait=None,
):
    """Initialize/update a standalone primary MTDB"""
    # initialize update
    logger.info("Initializing run")
    mk_wrk_dirs(update_path)
    # read (and migrate) the restrictions before parse_failed: `--failed` resets
    # failed.tsv, where an older `mtdb manage -r` logged them
    barred = load_restrictions()
    prev_failed = parse_failed(
        rerun=rerun, file_path=format_path("$MYCODB/../log/failed.tsv")
    )
    duplicates = parse_dups(format_path("$MYCODB/../log/duplicates.tsv"))
    forbid_omes = acq_forbid_omes(file_path=format_path("$MYCODB/../log/relics.txt"))

    db = internal_redundancy_check(db)

    # prepare ncbi_df
    if ncbi_api:
        api = 10
    else:
        api = 3
    ncbi_db_path = update_path + date + ".ncbi.mtdb"
    ncbi_df_init = dwnld_ncbi_metadata(update_path + date + ".ncbi.tsv", group=group)
    logger.info("Acquiring NCBI metadata")
    ncbi_df, acc2meta = clean_ncbi_df(
        ncbi_df_init,
        update_path,
        kingdom=kingdom,
        api=ncbi_api,
        report_chunk=report_chunk,
    )

    # begin extracting lineages of interest and store tax_dicts for later
    tax_path = f"{update_path}../taxonomy.tsv"
    tax_dicts = read_prev_tax(tax_path)
    if lineage_constraints:
        lineage_path = update_path + date + ".ncbi.posttax.df"
        if not Path(lineage_path).is_file():
            logger.info("Extracting lineages from NCBI")
            # NEED to transition to datasets
            tax_dicts, ncbi_df = extract_constraint_lineages(
                ncbi_df, ncbi_api, kingdom, lineage_constraints, tax_dicts, tax_path
            )
            ncbi_df.to_csv(lineage_path, sep="\t", index=None)
        else:
            # keep_default_na: blank strains must stay "" rather than NaN, as the
            # overlap check string-processes them
            ncbi_df = pd.read_csv(
                lineage_path, sep="\t", dtype=str, keep_default_na=False
            )
            ncbi_df["version"] = pd.to_datetime(ncbi_df["version"])

    old_len = len(db["ome"])
    new_len = len(db["ome"])
    if old_len - new_len:
        logger.debug("" + str(old_len - new_len) + " redundant entries removed")

    # run JGI
    if jgi_token:
        logger.info("Assimilating MycoCosm (1 download/minute)")
        jgi_db_path = update_path + date + ".jgi.mtdb"
        mycocosm_path = update_path + date + ".mycocosm.csv"

        # acquire the mycocosm master table
        jgi_df = dwnld_mycocosm(mycocosm_path)
        jgi_df["biosample"] = ""
        jgi_df = prep_jgi_cols(jgi_df, "name")

        # extract JGI lineages of interest and store tax_dicts for later
        if lineage_constraints:
            lineage_path = update_path + date + ".jgi.posttax.df"
            if not Path(lineage_path).is_file():
                logger.info("Extracting lineages from MycoCosm")
                tax_dicts, jgi_df = extract_constraint_lineages(
                    jgi_df, ncbi_api, kingdom, lineage_constraints, tax_dicts, tax_path
                )
                jgi_df.to_csv(lineage_path, sep="\t", index=None)
            else:
                jgi_df = pd.read_csv(lineage_path, sep="\t", keep_default_na=False)

        logger.info("Searching NCBI for MycoCosm overlap")
        jgi_ncbi_overlap_file = f"{update_path}/redundant_ncbi.tsv"
        jgi2ncbi = parse_jgi2ncbi(update_path + "../jgi2ncbi.tsv")
        ncbi_df = ncbi_df.set_index("assembly_acc", drop=False)
        if Path(jgi_ncbi_overlap_file).is_file():
            with open(jgi_ncbi_overlap_file, "r") as raw:
                todel_i = [x.rstrip() for x in raw]
            ncbi_df, ncbi_jgi_overlap = exec_rm_overlap(ncbi_df, todel_i)
            # jgi2biosample is not persisted: rebuild it from the overlapping
            # NCBI rows so resumed runs still carry JGI biosamples
            acc2biosample = dict(
                zip(
                    ncbi_jgi_overlap["assembly_acc"],
                    ncbi_jgi_overlap["BioSample Accession"],
                )
            )
            jgi2biosample = {
                portal: acc2biosample[acc]
                for portal, acc in jgi2ncbi.items()
                if acc in acc2biosample
            }
        else:
            true_ncbi = parse_true_ncbi(update_path + "../supported_ncbi.tsv")
            ncbi_df, jgi2ncbi, jgi2biosample, true_ncbi, ncbi_jgi_overlap, todel_i = (
                rm_ncbi_overlap(ncbi_df, jgi_df, jgi2ncbi, true_ncbi, acc2meta, api=api)
            )

            logger.debug("" + str(len(jgi2ncbi)) + " overlapping genomes")
            with atomic_write(jgi_ncbi_overlap_file) as out:
                out.write("\n".join([x for x in todel_i]))
            add_true_ncbi(true_ncbi, update_path + "../supported_ncbi.tsv")
            add_jgi2ncbi(jgi2ncbi, update_path + "../jgi2ncbi.tsv")
        for i, row in jgi_df.iterrows():
            if (
                row["portal"].lower() in jgi2ncbi
                and row["portal"].lower() in jgi2biosample
            ):
                jgi_df.at[i, "biosample"] = jgi2biosample[row["portal"].lower()]

        # restricted portals are dropped after the overlap search, so their NCBI
        # copies are still recognized as MycoCosm data, and before the restore
        # below, so those copies are not downloaded in their place
        jgi_df = drop_restricted(jgi_df, "portal", "jgi", barred)

        logger.info("Downloading MycoCosm data")
        jgi_predb_path = update_path + date + ".jgi.predb2.mtdb"
        jgi_predb, db, jgi_failed, jgi_deferred = jgi2db(
            jgi_df,
            db,
            update_path,
            jgi_token,
            date=date,
            nonpublished=config["nonpublished"],
            rerun=rerun,
            failed_dict=prev_failed,
            jgi2ncbi=jgi2ncbi,
            repeatmasked=True,
            restore_wait=tape_wait,
        )  # download JGI files and ready predb

        # restore the NCBI copy of every overlapping MycoCosm portal that did not
        # yield JGI data and is not already a JGI genome in the database -
        # failed downloads, genomes awaiting a JGI tape restore, and portals
        # jgi2db filtered before download (unpublished, previously failed) - so
        # NCBI covers them until a later run retrieves the MycoCosm copy.
        # jgi2ncbi keys are lowercase; portals keep MycoCosm's case
        jgi_have = set()
        if "assembly_acc" in jgi_predb.columns:
            jgi_have.update(str(x).lower() for x in jgi_predb["assembly_acc"])
        if db is not None and len(db) > 0:
            jgi_have.update(
                str(x).lower() for x in db.loc[db["source"] == "jgi", "assembly_acc"]
            )
        failed_ncbi2jgi = {
            jgi2ncbi[portal.lower()]: portal
            for portal in jgi_df["portal"]
            if portal.lower() in jgi2ncbi and portal.lower() not in jgi_have
        }
        ncbi_jgi_overlap = ncbi_jgi_overlap[
            ncbi_jgi_overlap["assembly_acc"].isin(failed_ncbi2jgi)
        ]
        ncbi_df = pd.concat([ncbi_df, ncbi_jgi_overlap])

        refdbjgi = mtdb.pd2mtdb(db)
        if not Path(jgi_predb_path).is_file():
            logger.info("Curating MycoCosm data")
            jgi_premtdb = jgi_predb.fillna("").to_dict(orient="list")
            if "assemblyPath" in jgi_premtdb:
                jgi_mtdb, jgi_failed1 = predb2mtdb(
                    jgi_premtdb,
                    refdbjgi,
                    update_path,
                    forbidden=forbid_omes,
                    cpus=cpus,
                    remove=remove,
                    spacer="\t\t",
                )
                jgi_failed.extend(jgi_failed1)
            else:
                jgi_mtdb = mtdb()
            jgi_mtdb.df2db(jgi_predb_path)

            # only genuine failures are blacklisted; genomes pending a JGI tape
            # restore are absent from jgi_failed so the next run retries them
            for failure in jgi_failed:
                add_failed(
                    failure[0],
                    "jgi",
                    str(failure[1]),
                    date,
                    format_path("$MYCODB/../log/failed.tsv"),
                )
        else:
            jgi_mtdb = mtdb(jgi_predb_path)

        try:
            jgi_db = db2df(jgi_predb_path)
        except pd.errors.EmptyDataError:  # empty JGI predb
            jgi_db = pd.DataFrame({x: [] for x in refdbjgi.keys()})

        new_db_path = update_path + date + ".checkpoint.jgi.mtdb"
        if not Path(new_db_path).is_file():
            if len(jgi_db) > 0:
                df2db(jgi_db, jgi_db_path)
                if not db is None:
                    new_db = pd.concat([jgi_db, db])
                else:
                    new_db = jgi_db
            else:
                new_db = db
            df2db(new_db, new_db_path)
        else:
            new_db = db2df(new_db_path)
    else:
        jgi_mtdb = None
        new_db = db

    logger.info("Assimilating NCBI (10 download/second w/API key, 3 w/o)")
    ncbi_df = drop_restricted(ncbi_df, "assembly_acc", "ncbi", barred)
    new_db["version"] = new_db["version"].astype(str)
    if not Path(update_path + date + ".ncbi.predb").is_file():
        #    if not os.path.isfile(update_path + date + '.ncbi.predb'):
        logger.info("Downloading NCBI data")
        ncbi_predb, new_db, ncbi_failed1 = ncbi2db(
            update_path,
            ncbi_df,
            ref_db=new_db,
            date=date,
            failed_dict=prev_failed,
            rerun=rerun,
            duplicates=duplicates,
            check_MD5=check_MD5,
            chunk=chunk,
        )

        for failure in ncbi_failed1:
            add_failed(
                failure[0],
                "ncbi",
                str(failure[1]),
                date,
                format_path("$MYCODB/../log/failed.tsv"),
            )
        refdbncbi = mtdb.pd2mtdb(new_db)
        refdbncbi.df2db(update_path + date + ".ncbi.ref.mtdb")
        ncbi_predb.to_csv(update_path + date + ".ncbi.predb", sep="\t", index=None)
    else:
        refdbncbi = mtdb(update_path + date + ".ncbi.ref.mtdb")
        # the reference ncbi2db left behind, not the pre-ncbi2db database:
        # otherwise the old versions it replaced return beside their updates
        new_db = db2df(refdbncbi)
        new_db["version"] = new_db["version"].astype(str)
        ncbi_predb = pd.read_csv(update_path + date + ".ncbi.predb", sep="\t")

    logger.info("Curating NCBI data")
    if not Path(update_path + date + ".ncbi.predb2.mtdb").is_file():
        for key in ncbi_predb.columns:
            ncbi_predb[key] = ncbi_predb[key].fillna("")
        ncbi_predb["version"] = ncbi_predb["version"].astype(str)
        ncbi_premtdb = ncbi_predb.to_dict(orient="list")
        for col in predb_headers:
            if col not in ncbi_premtdb:
                ncbi_premtdb[col] = ["" for x in ncbi_predb[key]]
        ncbi_premtdb["restriction"] = ["0" for x in ncbi_premtdb["assemblyPath"]]
        ncbi_mtdb, ncbi_failed2 = predb2mtdb(
            ncbi_premtdb,
            refdbncbi,
            update_path,
            forbidden=forbid_omes,
            cpus=cpus,
            remove=remove,
            spacer="\t\t",
        )
        for failure in ncbi_failed2:
            add_failed(
                failure[0],
                "ncbi",
                str(failure[1]),
                date,
                format_path("$MYCODB/../log/failed.tsv"),
            )
        ncbi_mtdb.df2db(update_path + date + ".ncbi.predb2.mtdb")

    try:
        ncbi_db = db2df(update_path + date + ".ncbi.predb2.mtdb")
        ncbi_mtdb = mtdb(update_path + date + ".ncbi.predb2.mtdb")
    except pd.errors.EmptyDataError:
        ncbi_db = pd.DataFrame({x: [] for x in refdbncbi.keys()})
        ncbi_mtdb = mtdb()
    if len(ncbi_db) > 0:
        df2db(ncbi_db, ncbi_db_path)
        new_db = pd.concat([new_db, ncbi_db])

    new_mtdb = mtdb.pd2mtdb(new_db)

    logger.info("Assimilating NCBI taxonomy data")
    if kingdom.lower() == "fungi":
        rank = "kingdom"
    else:
        rank = "superkingdom"

    tax_path = f"{update_path}../taxonomy.tsv"
    tax_dicts = gather_taxonomy(
        new_mtdb,
        api_key=ncbi_api,
        king=kingdom,
        rank=rank,
        tax_dicts=tax_dicts,
        output_path=tax_path,
    )

    update_mtdb = combine_updates(jgi_mtdb, ncbi_mtdb)
    if update_mtdb is None:
        logger.info("No updates")
        sys.exit(0)
    # newly acquired genomes; these rows supersede their new_mtdb copies
    update_mtdb["acquisition_date"] = [date for x in update_mtdb["ome"]]

    genus_dicts = new_mtdb.assimilate_tax(tax_dicts)
    update_mtdb.assimilate_tax(genus_dicts)

    return new_mtdb, update_mtdb


def rm_raw_data(out_dir):
    """Remove raw data after completion"""
    for i in ["faa", "gff3", "gff", "xml", "fna"]:
        if Path(out_dir + i).is_dir():
            shutil.rmtree(out_dir + i)


def check_add_mtdb(orig_mtdb, add_mtdb, update_path, overwrite=True):
    """Check the original MTDB for overlapping omes and curate if necessary.

    Returns (the curated addition, the original MTDB less any genomes the
    addition overwrites) - the original must be pruned before it is merged, or
    an overwritten genome remains beside its replacement."""
    orig_mtdb = orig_mtdb.set_index()
    add_mtdb = add_mtdb.set_index()
    orig_aa2ome = {v["assembly_acc"]: k for k, v in orig_mtdb.items() if v["assembly_acc"]}

    #    failed_aas = []
    overwrite_omes = set()
    # set_index() keys by ome; overlap is judged on the assembly accession
    for ome, row in add_mtdb.items():
        if row["assembly_acc"] in orig_aa2ome:
            #           failed_aas.append(assembly_acc)
            if overwrite:
                overwrite_omes.add(orig_aa2ome[row["assembly_acc"]])
            else:
                overwrite_omes.add(ome)

    #    if failed_aas:
    if overwrite:
        for ome in overwrite_omes:
            del orig_mtdb[ome]
    else:
        for ome in overwrite_omes:
            del add_mtdb[ome]

    orig_omes = set(orig_mtdb.keys())
    new_omes = set(add_mtdb.keys())
    inter_omes = orig_omes.intersection(new_omes)

    # if there are overlapping omes between the addition MTDB and existing
    if inter_omes:
        # prepare to create new omes for the overlapping names
        need_ome_mtdb = mtdb({k: add_mtdb[k] for k in sorted(inter_omes)}, index="ome")
        # these genomes have unique codenames and can be submitted as-is
        fine_ome_mtdb = mtdb(
            {k: v for k, v in add_mtdb.items() if k not in inter_omes}, index="ome"
        )
        need_ome_mtdb = need_ome_mtdb.reset_index()
        # delete the previous ome codes of those that need new ones
        need_ome_mtdb["ome"] = ["" for x in need_ome_mtdb["assembly_acc"]]
        # the reference database should now contain the original and fine
        # codenames
        ref_ome_mtdb = mtdb({**fine_ome_mtdb, **orig_mtdb}, index="ome")
        # generate new codenames

        part_ome_mtdb, failed = gen_omes(need_ome_mtdb, ref_ome_mtdb.reset_index())
        overlap_mtdb = add_mtdb.set_index("assembly_acc")

        # prepare a database of new genome codes and previously fine ones
        new_ome_mtdb = mtdb(
            {**part_ome_mtdb.set_index("ome"), **fine_ome_mtdb}, index="ome"
        )
        # choose the assembly accession column to reference for old names
        new_ome_mtdb = new_ome_mtdb.set_index("assembly_acc")
        old_ome2new_ome = {
            v["ome"]: new_ome_mtdb[k]["ome"]
            for k, v in overlap_mtdb.items()
            if v["ome"] in inter_omes
        }
        new_ome2old_ome = {v: k for k, v in old_ome2new_ome.items()}
        new_ome_mtdb = new_ome_mtdb.set_index("ome")
        for k, v in old_ome2new_ome.items():
            logger.debug(f"{k} converted to {v}")

        # create directories for new files
        fna_dir, gff_dir, faa_dir = (
            f"{update_path}fna/",
            f"{update_path}gff3/",
            f"{update_path}faa/",
        )
        for path_ in [fna_dir, gff_dir, faa_dir]:
            if not Path(path_).is_dir():
                Path(path_).mkdir()

        # convert the file header names to the new omes
        for ome, old_ome in new_ome2old_ome.items():
            row = new_ome_mtdb[ome]
            if row["assembly_acc"] == old_ome:
                new_ome_mtdb[ome]["assembly_acc"] = ome

            old_ome = new_ome2old_ome[ome]
            fna = fa2dict(row["fna"])
            new_fna = {k.replace(old_ome + "_", ome + "_"): v for k, v in fna.items()}
            with open(f"{fna_dir}{ome}.fna", "w") as out:
                out.write(dict2fa(new_fna))
            gff = gff2list(row["gff3"])
            for entry in gff:
                entry["seqid"] = entry["seqid"].replace(f"{old_ome}_", f"{ome}_")
                entry["attributes"] = entry["attributes"].replace(
                    f"{old_ome}_", f"{ome}_"
                )
            with open(f"{gff_dir}{ome}.gff3", "w") as out:
                out.write(list2gff(gff))
            faa = fa2dict(row["faa"])
            new_faa = {k.replace(old_ome + "_", ome + "_"): v for k, v in faa.items()}
            with open(f"{faa_dir}{ome}.faa", "w") as out:
                out.write(dict2fa(new_faa))
            row["fna"] = f"{fna_dir}{ome}.fna"
            row["faa"] = f"{faa_dir}{ome}.faa"
            row["gff3"] = f"{gff_dir}{ome}.gff3"

        # assembly accessions must be unique
        new_ome_mtdb = new_ome_mtdb.reset_index()

        return new_ome_mtdb, orig_mtdb.reset_index()
    else:
        return add_mtdb.reset_index(), orig_mtdb.reset_index()


def db2primary(add_mtdb, refDB, save=False, combined=False):
    """Finalize an update by converting the updated MTDB into the primary
    MTDB"""
    if save:
        move_ns = shutil.copy
    else:
        move_ns = shutil.move

    add_mtdb = add_mtdb.reset_index()
    refDB = refDB.reset_index()

    refOmes = set(refDB["ome"])
    addOmes = set(add_mtdb["ome"])
    base_ome2update_ome = {re.search(r"^[^\d]+\d+", x)[0]: x for x in refDB["ome"] if x}
    updates = {}
    refDB = refDB.set_index()
    if refOmes.intersection(addOmes) and not combined:
        logger.info(refOmes.intersection(addOmes))
        raise KeyError(
            "ERROR: ome codes exist in database. Rerun `mtdb predb` or remove manually"
        )
    for i, ome in enumerate(add_mtdb["ome"]):
        base_ome = re.search(r"^[^\d]+\d+", ome)[0]
        if base_ome in base_ome2update_ome:
            update_ome = base_ome2update_ome[base_ome]
            updates[update_ome] = ome
            del refDB[update_ome]
        for col, var in (("gff3", "MYCOGFF3"), ("fna", "MYCOFNA"), ("faa", "MYCOFAA")):
            src = add_mtdb[col][i]
            dest = format_path(f"${var}/{ome}.{col}")
            # a genome already in place (e.g. an addition that lists existing
            # genomes) must not be moved/copied onto itself
            if Path(src).is_file() and os.path.realpath(src) != os.path.realpath(dest):
                move_ns(src, dest)
            elif not Path(dest).is_file():
                raise FileNotFoundError(f"{ome} missing {col} for unknown reason")
        add_mtdb["gff3"][i] = os.environ["MYCOGFF3"] + ome + ".gff3"
        add_mtdb["fna"][i] = os.environ["MYCOFNA"] + ome + ".fna"
        add_mtdb["faa"][i] = os.environ["MYCOFAA"] + ome + ".faa"
    add_mtdb = add_mtdb.set_index()
    for ome, row in add_mtdb.items():
        refDB[ome] = row

    return refDB.reset_index(), updates


def error_handle_args(args):
    if not any(x for x in [args.init, args.update, args.reference, args.add, args.taxonomy]):
        raise ValueError("--update/--init/--reference/--add/--taxonomy must be specified")
    elif args.reference and not args.init:
        raise ValueError("--reference requires a --init directory")
    elif args.lineage and not args.rank:
        raise ValueError("--lineage requires --rank")
    elif args.lineage and not args.init:
        raise ValueError("--lineage requires --init")
    elif args.predb and not args.init:
        raise ValueError("--predb requires --init")
    elif args.predb and args.lineage:
        raise ValueError("--predb and --lineage are incompatible")
    # persistent configuration is fixed at initialization; after a database
    # exists it is changed through `mtdb configure`, not a plain update
    elif args.nonpublished and not args.init:
        raise ValueError(
            "--nonpublished is set at initialization; "
            "change it afterward via `mtdb configure --nonpublished`"
        )
    elif args.mycocosm and not args.init:
        raise ValueError(
            "--mycocosm is set at initialization; "
            "change it afterward via `mtdb configure --jgi`"
        )
    elif args.reference:
        if args.add:
            raise ValueError("--add and --reference are incompatible")
        elif args.predb:
            raise ValueError("--reference and --predb are incompatible")


def determine_kingdom(raw_kingdom):
    abbr2king = {
        "a": "animals",
        "r": "archaea",
        "f": "fungi",
        "b": "bacteria",
        "p": "plants",
    }

    kingdom = raw_kingdom.lower()
    if kingdom not in abbr2king:
        if kingdom not in set(abbr2king.values()):
            raise KeyError("invalid --kingdom")
    else:
        kingdom = abbr2king[kingdom]
    return kingdom


def parse_lineages(lineage, rank):
    # acquire the lineages inputted
    rank2lineages = {}
    permitted_ranks = {"phylum", "subphylum", "class", "order", "family", "genus"}
    if lineage:
        lineage_constraints = split_input(lineage)
        rank_constraints = split_input(rank)
        if len(lineage_constraints) != len(rank_constraints):
            raise ValueError("--lineage must be same length as --rank")
        for rank_c in rank_constraints:
            if rank_c.lower() not in permitted_ranks:
                raise KeyError(f"accepted ranks: {permitted_ranks}")
        rank2lineages = defaultdict(set)
        for i, v in enumerate(lineage_constraints):
            rank2lineages[rank_constraints[i]].add(v.lower())
        rank2lineages = {
            k.lower(): sorted(v)
            for k, v in sorted(rank2lineages.items(), key=lambda x: x[0])
        }
    return rank2lineages


def parse_nonpublished(kingdom, nonpublished, config):
    # nonfungi is nonpublished by default because it is all GenBank
    if kingdom != "fungi":
        return True
    elif nonpublished:
        return validate_t_and_c(config)
    else:
        return False


def gather_login(mycocosm, jgi_token=None):
    """Return (ncbi_api, jgi_token). NCBI-only is the default, so a MycoCosm
    session token is only sought when --mycocosm opted in at initialization or
    one was passed outright; otherwise the credential store is consulted for
    the NCBI api key alone and MycoCosm is left off."""
    jgi_token = clean_jgi_token(jgi_token)
    want_jgi = bool(mycocosm or jgi_token)

    ncbi_api, stored_token = login_check(jgi=want_jgi and not jgi_token)
    if ncbi_api:
        Entrez.api_key = ncbi_api

    if not want_jgi:
        return ncbi_api, None

    # the credential store only holds a JGI token when one was explicitly
    # stored (`mtdb manage -p/-s --jgi_token`), so fall back to a prompt rather
    # than silently dropping MycoCosm, and stop early without a token rather
    # than failing hours into the update
    jgi_token = jgi_token or stored_token
    if not jgi_token and sys.stdin.isatty():
        jgi_token = get_login(ncbi=False, jgi=True)[1]
    if not jgi_token:
        logger.error(
            "MycoCosm requires a JGI session token: pass --jgi_token or store "
            "one via `mtdb manage -s --jgi_token`"
        )
        sys.exit(100)
    # validate now: the MycoCosm downloads come hours into the update, after
    # the table, lineage, and NCBI overlap steps an expired token would waste
    logger.info("Validating the JGI session token")
    validate_jgi_token(jgi_token, spacer="")
    return ncbi_api, jgi_token


def set_kingdom_options(config, jgi_token): 
    if config["branch"] in {"prokaryote", "bacteria"}:
        jgi_token = None
        group = "prokaryotes"
        taxon = "bacteria"  # NEED to make DB tools pull from this
        rank = "superkingdom"
    elif config["branch"] in {"plants"}:
        jgi_token = None
        group = "eukaryotes"
        taxon = "viridiplantae"
        rank = "kingdom"
    elif config["branch"] in {"animals"}:
        jgi_token = None
        group = "eukaryotes"
        taxon = "metazoa"
        rank = "kingdom"
    elif config["branch"] in {"archaea"}:
        jgi_token = None
        group = "prokaryotes"
        taxon = "Archaea"
        rank = "superkingdom"
    else:
        group = "eukaryotes"
        taxon = "fungi"
        rank = "kingdom"
    return jgi_token, group, taxon, rank


def prep_predb_opts(predb, orig_db, update_path, cpus, rerun_failed):
    add_predb = read_predb(predb)
    # gen_omes looks references up by assembly accession, which needs an MTDB:
    # indexing a DataFrame by an accession reads it as a column name. This only
    # bites once `--init` resumes a populated root, as orig_db is then nonempty
    if isinstance(orig_db, pd.DataFrame):
        orig_db = mtdb.pd2mtdb(orig_db)
    add_mtdb, init_failed = predb2mtdb(
        add_predb, orig_db, update_path, cpus=cpus, remove=False, spacer="\t\t"
    )
    if init_failed:
        if not rerun_failed:
            raise ValueError("some genomes failed curation")
        else:
            logger.warning("some genomes failed curation")
    return add_mtdb


def add2mtdb(add_mtdb, date, ncbi_api, taxon, rank, overwrite=True):
    # we need full Paths for an add_mtdb
    gff_fail, fna_fail, faa_fail = False, False, False
    if not all(Path(format_path(x)).is_file() for x in add_mtdb.reset_index()["gff3"]):
        logger.error("some GFF paths do not exist")
        gff_fail = [
            x
            for x in add_mtdb.reset_index()["gff3"]
            if not Path(format_path(x)).is_file()
        ]
        logger.error(",".join(gff_fail))
    if not all(Path(format_path(x)).is_file() for x in add_mtdb.reset_index()["fna"]):
        logger.error("some FNA paths do not exist")
        fna_fail = [
            x
            for x in add_mtdb.reset_index()["fna"]
            if not Path(format_path(x)).is_file()
        ]
        logger.error(",".join(fna_fail))
    if not all(Path(format_path(x)).is_file() for x in add_mtdb.reset_index()["faa"]):
        logger.error("some FAA paths do not exist")
        faa_fail = [
            x
            for x in add_mtdb.reset_index()["faa"]
            if not Path(format_path(x)).is_file()
        ]
        logger.error(",".join(faa_fail))
    if gff_fail or fna_fail or faa_fail:
        raise FileNotFoundError()

    add_mtdb["acquisition_date"] = [date for x in add_mtdb["ome"]]
    # make date the acquisition time
    orig_mtdb = mtdb(primary_db())
    update_path = format_path("$MYCODB/../" + "log/" + date + "/")
    if not Path(update_path).is_dir():
        Path(update_path).mkdir()
    shutil.copy(primary_db(), update_path)

    tax_path = f"{update_path}../taxonomy.tsv"
    tax_dicts = read_prev_tax(tax_path)
    tax_dicts = gather_taxonomy(
        add_mtdb,
        api_key=ncbi_api,
        king=taxon,
        rank=rank,
        tax_dicts=tax_dicts,
        output_path=tax_path,
    )
    genus_dicts = add_mtdb.assimilate_tax(tax_dicts)
    add_mtdb, orig_mtdb = check_add_mtdb(
        orig_mtdb, add_mtdb, update_path, overwrite=overwrite
    )

    write_forbid_omes(set(add_mtdb["ome"]), format_path("$MYCODB/../log/relics.txt"))

    new_mtdb, update_omes = db2primary(add_mtdb, orig_mtdb, save=True)
    write_primary(new_mtdb, date, update_path)


def write_update_mtdb(new_mtdb, update_mtdb, date, update_path):
    # output new database and new list of omes
    logger.info("Moving data into database")
    write_forbid_omes(
        set(new_mtdb["ome"]), format_path("$MYCODB/../log/relics.txt")
    )

    full_mtdb, update_omes = db2primary(
        update_mtdb, new_mtdb, save=False, combined=True
    )
    write_primary(full_mtdb, date, update_path)
    rm_raw_data(update_path)
    logger.info("MTDB update complete")



def main():

    abbr2king = {
        "a": "[a]nimals",  #'r': 'a[r]chaea',
        "f": "[f]ungi",
        "b": "[b]acteria",
        "p": "[p]lants",
    }
    parser = argparse.ArgumentParser(
        description="Initializes or updates "
        + "MycotoolsDB (MTDB) derived from a kingdom of interest. Animals "
        + "= metazoa, plants = viridiplantae"
    )

    init_args = parser.add_argument_group("MTDB Initializiation")
    init_args.add_argument("-i", "--init", help="Initialize MTDB in dir")
    init_args.add_argument(
        "-r",
        "--reference",
        help="[-i]: Initialize primary MTDB using a reference .mtdb",
    )
    init_args.add_argument(
        "-p",
        "--predb",
        help="[-i]: Initialize primary MTDB using a reference predb .tsv",
    )
    init_args.add_argument(
        "-k",
        "--kingdom",
        default="fungi",
        help="[-i]: Kingdom - " + str(sorted(abbr2king.values())) + "; DEFAULT: fungi",
    )

    upd_args = parser.add_argument_group("MTDB Updating")
    upd_args.add_argument("-u", "--update", action="store_true")
    upd_args.add_argument(
        "-a", "--add", help=".mtdb with full paths to add to database"
    )
    upd_args.add_argument(
        "-t",
        "--taxonomy",
        action="store_true",
        help="Remove old taxonomy metadata, update taxonomy, and exit",
    )
    upd_args.add_argument(
        "--keep",
        action="store_true",
        help="[-a] Keep original MTDB data when adding overlapping accessions",
    )
    upd_args.add_argument(
        "--save",
        action="store_true",
        help="[-u] Do not integrate/delete new data; -a to complete",
    )

    conf_args = parser.add_argument_group(
        "Configuration (initialization only; change later via `mtdb configure`)"
    )
    conf_args.add_argument(
        "--nonpublished",
        action="store_true",
        help="[FUNGI, -i]: Include MycoCosm restricted-use",
    )
    conf_args.add_argument(
        "--mycocosm",
        help="[FUNGI, -i]: Include MycoCosm; WARNING: JGI requires ongoing access token updates. DEFAULT: NCBI only",
        action="store_true",
    )
    conf_args.add_argument(
        "-l", "--lineage", help="[-i, -r]: Lineage(s) to initialize MTDB with"
    )
    conf_args.add_argument(
        "-rk",
        "--rank",
        help="[-i, -l]: Rank(s) that positionally " + "correspond to -l",
    )
    conf_args.add_argument("--failed", action="store_true", help="Rerun/ignore failed")

    run_args = parser.add_argument_group("Runtime")
    run_args.add_argument(
        "--jgi_token",
        help="JGI Data Portal session token (with or without its `Bearer ` "
        + "prefix), required for MycoCosm; DEFAULT: the token stored via "
        + "`mtdb manage -s --jgi_token`",
    )
    run_args.add_argument("--resume", type=int, help="Resume previous date (YYYYmmdd)")
    run_args.add_argument(
        "--no_md5",
        action="store_true",
        help="Skip NCBI MD5" + " (expedite large reruns)",
    )
    run_args.add_argument(
        "--chunk",
        type=int,
        default=25,
        help="Genomes to download per datasets call; larger chunks are "
        + "likelier to be reset mid-transfer by NCBI; DEFAULT: 25",
    )
    run_args.add_argument(
        "--report_chunk",
        type=int,
        default=DEFAULT_REPORT_CHUNK,
        help="Metadata reports to acquire per datasets call; these are far "
        + "smaller than genomes, so this is sized above --chunk; DEFAULT: "
        + str(DEFAULT_REPORT_CHUNK),
    )
    run_args.add_argument(
        "--tape_wait",
        type=int,
        default=360,
        help="[FUNGI]: Maximum minutes to wait for a MycoCosm genome's tape "
        + "restore before deferring it to a later run; a negative value waits "
        + "indefinitely; DEFAULT: 360 minutes (6 hours)",
    )
    run_args.add_argument(
        "-c",
        "--cpu",
        type=int,
        default=os.cpu_count() or 1,
        help="CPUs for parallel genome curation; DEFAULT: all",
    )
    run_args.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Report per-genome JGI/NCBI search diagnostics (DEBUG logging)",
    )
    args = parser.parse_args()
    setup_logging(verbose=getattr(args, "verbose", False))
    # a negative --tape_wait requests the indefinite wait (None downstream)
    if args.tape_wait is not None and args.tape_wait < 0:
        args.tape_wait = None

    # reject bad invocations before the dependency check, banner, or login
    try:
        error_handle_args(args)
        kingdom = determine_kingdom(args.kingdom)
        rank2lineages = parse_lineages(args.lineage, args.rank)
    except (ValueError, KeyError) as exc:
        logger.error(exc.args[0] if exc.args else str(exc))
        return USAGE_ERROR

    args_dict = {
        "Primary MTDB": primary_db(verbose=False),
        "Update": args.update,
        "Initialize": args.init,
        "Add": format_path(args.add),
        "MycoCosm": bool(args.mycocosm),
        "Include Restricted": bool(args.nonpublished),
        "Resume": args.resume,
        "Retry failed": args.failed,
        "Save raw data": args.save,
        "Genome chunk": args.chunk,
        "Report chunk": args.report_chunk,
        "Max tape wait": (
            "indefinite" if args.tape_wait is None else f"{args.tape_wait} minute(s)"
        ),
    }

    find_execs(["datasets"], exit={"datasets"})
    start_time = intro("Update MycotoolsDB", args_dict)
    try:
        return run_update(args, kingdom, rank2lineages)
    finally:
        outro(start_time, exit=False)


def run_update(args, kingdom, rank2lineages):
    """Execute a validated `mtdb update` invocation; returns the exit status."""
    if args.init:
        config = None
        branch = kingdom
        want_jgi = bool(args.mycocosm)
    else:
        # MycoCosm is opted into at initialization and persisted in the config
        config = load_config()
        branch = config.get("branch", "fungi")
        want_jgi = bool(config.get("jgi"))
    jgi_arg = args.jgi_token
    # MycoCosm is fungal: other kingdoms discard the token in
    # set_kingdom_options, so do not demand (or persist) one for them
    if branch != "fungi":
        if want_jgi or jgi_arg:
            logger.warning("MycoCosm is fungi-only; ignoring it for %s", branch)
        want_jgi, jgi_arg = False, None
    ncbi_api, jgi_token = gather_login(want_jgi, jgi_arg)

    if not args.resume or args.add:
        date = datetime.now().strftime("%Y%m%d")
    else:
        date = str(args.resume)

    # initialize
    if args.init:
        init_root = resolve_init_root(args.init)
        orig_db, update_path, config = init_db(
            init_root, date, kingdom, args.nonpublished, bool(jgi_token), rank2lineages
        )
        mtdb_initialize(init_root, init=True)
        # a resumed initialization keeps its persisted MycoCosm opt-in
        if (
            config.get("jgi")
            and config.get("branch", "fungi") == "fungi"
            and not jgi_token
        ):
            ncbi_api, jgi_token = gather_login(True, args.jgi_token)
    # load existing database
    else:
        output = format_path("$MYCODB/..")
        update_path = output + "log/" + date + "/"
        orig_db = db2df(primary_db())

    if not Path(update_path).is_dir():
        Path(update_path).mkdir()
    orig_db = orig_db.dropna(subset=["ome"])
    jgi_token, group, taxon, rank = set_kingdom_options(config, jgi_token)

    # update taxonomy
    if args.taxonomy:
        update_mtdb = taxonomy_update(
            orig_db,
            update_path,
            date,
            config,
            ncbi_api,
            rank=rank,
            group=taxon,
        )
        write_primary(update_mtdb, date, update_path)
        return 0

    # add finalized DB
    if args.add or args.predb:  # add predb2mtdb 2 master database
        if args.predb:
            add_mtdb = prep_predb_opts(
                format_path(args.predb), orig_db, update_path, args.cpu, args.failed
            )
        else:
            add_mtdb = mtdb(format_path(args.add))
        add2mtdb(add_mtdb, date, ncbi_api, taxon, rank, overwrite=not args.keep)
        return 0

    # update w/a reference
    if args.reference:
        ref_db = mtdb(format_path(args.reference), add_paths=False)
        if not config["nonpublished"]:
            keep = [mtdb_sql.is_published(x) for x in ref_db["published"]]
            if not all(keep):
                logger.warning(
                    f"{keep.count(False)} nonpublished reference entries will be "
                    "ignored"
                )
                ref_db = mtdb(
                    {
                        col: [v for v, k in zip(ref_db[col], keep) if k]
                        for col in mtdb.columns
                    }
                )
        new_mtdb, update_mtdb = ref_update(
            ref_db,
            update_path,
            date,
            args.failed,
            jgi_token,
            config,
            ncbi_api,
            cpus=args.cpu,
            check_MD5=not bool(args.no_md5),
            group=group,
            kingdom=taxon,
            remove=not args.save,
            taxonomy=True,
            chunk=args.chunk,
            tape_wait=args.tape_wait,
        )
    # update de novo
    else:
        new_mtdb, update_mtdb = rogue_update(
            orig_db,
            update_path,
            date,
            args.failed,
            jgi_token,
            config,
            ncbi_api,
            cpus=args.cpu,
            check_MD5=not bool(args.no_md5),
            group=group,
            kingdom=taxon,
            remove=not args.save,
            lineage_constraints=config["lineage_constraints"],
            chunk=args.chunk,
            report_chunk=args.report_chunk,
            tape_wait=args.tape_wait,
        )

    if not has_rows(update_mtdb):
        logger.info("No new data acquired")
        return 0
    elif args.save:
        # only the newly acquired genomes, with the full paths of their raw
        # data: `-a` merges this into the primary, which already holds the rest
        save_path = format_path(update_path + date + ".mtdb")
        update_mtdb.df2db(save_path, paths=True)
        logger.info(f"Update ready for `mtdb u -a` at {save_path}")
        return 0
    else:
        write_update_mtdb(new_mtdb, update_mtdb, date, update_path)
        return 0


def cli():
    # BioPython (Bio.Entrez) raises a UserWarning when Entrez.email is unset;
    # silence it so update output stays readable.
    warnings.filterwarnings("ignore", category=UserWarning, module=r"Bio(\.|$)")
    sys.exit(main())


if __name__ == "__main__":
    cli()
