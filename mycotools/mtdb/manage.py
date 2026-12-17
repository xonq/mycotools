#! /usr/bin/env python3

import os
import sys
import logging
import argparse
from collections import Counter
from mycotools.lib.dbtools import (
    clean_jgi_token,
    login_check,
    primary_db,
    mtdb,
    encrypt_pw,
    get_login,
    read_plain_login,
    read_restricted,
    store_login,
    write_restricted,
    PLAIN_LOGIN_PATH,
)
from mycotools.lib import mtdb_sql
from mycotools.lib.kontools import format_path, read_json, setup_logging
from pathlib import Path

logger = logging.getLogger(__name__)

# the password-encrypted credential store (see dbtools.encrypt_pw/login_check)
ENCRYPTED_LOGIN_PATH = "~/.mycotools/mtdb_key"


def ome_list(db_path):
    """Every ome in the database, without materializing the rest of it."""
    if mtdb_sql.is_sqlite(db_path):
        return mtdb_sql.omes(db_path)
    return list(mtdb(db_path)["ome"])


def rm_outdated(omes, yes=False):
    """Remove outdated genomes after compiling them"""

    biofiles, to_del = [], []
    # compile the files
    biofiles.extend(
        [
            f"{os.environ['MYCOGFF3']}/{x}"
            for x in [p.name for p in Path(os.environ["MYCOGFF3"]).iterdir()]
        ]
    )
    biofiles.extend(
        [
            f"{os.environ['MYCOFAA']}/{x}"
            for x in [p.name for p in Path(os.environ["MYCOFAA"]).iterdir()]
        ]
    )
    biofiles.extend(
        [
            f"{os.environ['MYCOFNA']}/{x}"
            for x in [p.name for p in Path(os.environ["MYCOFNA"]).iterdir()]
        ]
    )

    # remove each biofile
    for i in biofiles:
        ome = None
        ome_prep = Path(i).name
        if ome_prep.endswith(".gff3"):
            ome = ome_prep[:-5]
        elif ome_prep.endswith(".faa"):
            ome = ome_prep[:-4]
        elif ome_prep.endswith(".fna"):
            ome = ome_prep[:-4]
        else:  # safer to preserve independent placements
            continue
        if ome not in omes:
            to_del.append(i)

    if to_del:
        if yes:
            data = "y"
        else:
            data = input(f"\n{len(to_del)} omes to be deleted.\n" + "Continue [y/N]? ")
        if data.lower() in {"yes", "y"}:
            for i in to_del:
                Path(i).unlink()
        else:
            raise KeyError("cache removal stopped")


def rm_from_primary(db_path, omes):
    """Delete genomes by ome from the primary MTDB, in place. A SQLite primary
    drops the rows; a flat-file primary is rewritten without them (atomically),
    keeping its header line if it had one. Their biofiles are left for
    `mtdb manage -c` to clear."""
    omes = set(omes)
    if mtdb_sql.is_sqlite(db_path):
        return mtdb_sql.delete_omes(db_path, omes)
    with open(db_path, "r") as raw:
        headers = raw.readline().startswith("#")
    db = mtdb(db_path).set_index("ome")
    removed = 0
    for ome in omes:
        if ome in db:
            del db[ome]
            removed += 1
    db.reset_index().df2db(db_path, headers=headers)
    return removed


def restrictions(
    db,
    restr_list,
    yes=False,
    db_path=None,
    log_dir=None,
):
    """Add `restr_list` ([ACCESSION, SOURCE, REASON]) to the restriction ledger
    (`log/restricted.tsv`), which `mtdb update` excludes from every download;
    accessions already in the MTDB `db` (indexed by assembly_acc) are deleted
    from the primary at `db_path` once confirmed."""
    if log_dir is None:
        if "MYCODB" not in os.environ:
            logger.error("Link a MycotoolsDB via `mtdb -i <MTDB_DIR>`")
            sys.exit(1)
        log_dir = format_path("$MYCODB/../log/", force_dir=True)

    # restrictions live apart from failed.tsv, which `mtdb update --failed`
    # resets; reading migrates any an older `manage` logged there
    restricted = read_restricted(log_dir)
    for r, s, reason in restr_list:
        if s.lower() in {"ncbi", "jgi"} and r not in restricted:
            restricted[r] = {"source": s.lower(), "reason": str(reason or "")}
            logger.info("%s %s", r, s)

    # only the accessions being restricted now
    in_db = sorted(
        {r for r, s, _ in restr_list if s.lower() in {"ncbi", "jgi"} and r in db}
    )
    if in_db:
        if not yes:
            check = input(
                f"{len(in_db)} restricted genome(s) are in the MTDB. "
                + "Delete them? [y/N]: "
            )
            if check.lower() not in {"yes", "y"}:
                sys.exit(1)
        omes = [db[acc]["ome"] for acc in in_db]
        if db_path is None:
            db_path = primary_db()
        removed = rm_from_primary(db_path, omes)
        logger.info("Removed %d restricted genome(s) from %s", removed, db_path)

    write_restricted(restricted, log_dir)


def migrate(yes=False):
    """Convert a flat-file primary MTDB into the SQLite backend.

    The `.mtdb` it was built from is left in place -- `primary_db()` prefers
    `mtdb.db` once it exists, so the flat file becomes an inert snapshot that
    can be deleted, kept for provenance, or handed to an older Mycotools."""
    db_path = primary_db()
    if not db_path:
        logger.error("Link a MycotoolsDB via `mtdb -i <MTDB_DIR>`")
        return 1
    if mtdb_sql.is_sqlite(db_path):
        logger.info("Primary MTDB is already SQLite: %s", db_path)
        return 0

    target = format_path("$MYCODB/" + mtdb_sql.PRIMARY_DB_NAME)
    db = mtdb(db_path)
    n = len(db["ome"])
    # SQLite keys genomes by ome, so a duplicate would silently collapse to one
    # row and a blank one would be skipped; refuse rather than drop genomes
    counts = Counter(db["ome"])
    dups = sorted(ome for ome, c in counts.items() if ome and c > 1)
    blank = counts.get("", 0)
    if dups or blank:
        if dups:
            logger.error(
                "%d ome(s) appear on more than one row: %s%s",
                len(dups),
                ", ".join(dups[:10]),
                "..." if len(dups) > 10 else "",
            )
        if blank:
            logger.error("%d row(s) have no ome", blank)
        logger.error("Resolve these in %s before migrating", db_path)
        return 1
    if not yes:
        check = input(f"Convert {n} genomes in {db_path} to {target}? [y/N]: ")
        if check.lower() not in {"yes", "y"}:
            return 1

    # build beside the target and swap in only once verified: `primary_db()`
    # prefers `mtdb.db` the moment it exists, so an incomplete one left there
    # would silently replace the flat primary
    staging = target + ".migrating"
    db.to_sql(staging)
    migrated = mtdb_sql.count(staging)
    if migrated != n:
        Path(staging).unlink()
        logger.error("migrated %d of %d genomes; %s left in place", migrated, n, db_path)
        return 1
    Path(staging).replace(target)
    logger.info("Migrated %d genomes -> %s", migrated, target)
    logger.info("%s is now a snapshot and is no longer read", db_path)
    return 0


JGI_TIMEOUT_WARNING = (
    "WARNING: JGI session tokens time out. Once the stored token expires, "
    "MycoCosm requests fail (HTTP 401) - including partway through a long "
    "`mtdb update` - so refresh it by rerunning `mtdb manage` with -p/-s "
    "--jgi_token, or pass a fresh one via `mtdb update --jgi_token`"
)


def gather_credentials(jgi_token_arg, password):
    """Return (ncbi_api, jgi_token) to store. A JGI session token is only
    sought when --jgi_token was passed (`jgi_token_arg` is not None): its value
    when one was given, otherwise an interactive prompt. Without it, the JGI
    token is left out of the store entirely."""
    want_jgi = jgi_token_arg is not None
    jgi_token = clean_jgi_token(jgi_token_arg) or None

    if password:
        # re-encrypt the NCBI key already stored (or prompt for one when there
        # is no store); any previously stored JGI token is not carried over
        ncbi_api = login_check(jgi=False)[0]
    elif jgi_token:
        # the token was given outright, so --jgi_token is usable without a
        # terminal: an already-stored NCBI key is carried over, and one is
        # only prompted for when there is a tty to prompt on
        ncbi_api = None
        if Path(format_path(ENCRYPTED_LOGIN_PATH)).is_file():
            # store_login removes the password-encrypted key, so its NCBI key
            # has to be recovered (password from the tty or stdin) first -
            # never silently discarded
            try:
                ncbi_api = login_check(info_path=ENCRYPTED_LOGIN_PATH, jgi=False)[0]
            except Exception:
                logger.error(
                    "Could not decrypt the NCBI api key in %s; refusing to "
                    "replace it. Rerun with the MTDB password on stdin, or "
                    "delete that file to discard the key.",
                    ENCRYPTED_LOGIN_PATH,
                )
                sys.exit(1)
        elif Path(format_path(PLAIN_LOGIN_PATH)).is_file():
            ncbi_api = read_plain_login()[0]
        if not ncbi_api:
            if sys.stdin.isatty():
                ncbi_api = get_login(ncbi=True, jgi=False)[0]
            else:
                logger.warning(
                    "No NCBI api key stored or supplied; storing the JGI "
                    "session token alone"
                )
    else:
        ncbi_api, prompted = get_login(ncbi=True, jgi=want_jgi)
        jgi_token = prompted or None

    if want_jgi and not jgi_token:
        if password:
            jgi_token = get_login(ncbi=False, jgi=True)[1]
        if not jgi_token:
            logger.error("--jgi_token was requested but no token was supplied")
            sys.exit(1)

    return ncbi_api, jgi_token


def cli():
    parser = argparse.ArgumentParser(
        description="Primary MycotoolsDB management utility"
    )
    parser.add_argument(
        "-m",
        "--migrate",
        action="store_true",
        help="Convert a flat-file primary MTDB to the SQLite backend",
    )
    parser.add_argument(
        "-c", "--clear_cache", action="store_true", help="Clear MycotoolsDB legacy data"
    )
    parser.add_argument(
        "-p",
        "--password",
        action="store_true",
        help="Encrypt NCBI api key (and JGI session token with --jgi_token) "
        + "to expedite access",
    )
    parser.add_argument(
        "-s",
        "--store",
        action="store_true",
        help="Store NCBI api key (and JGI session token with --jgi_token) "
        + "WITHOUT a password (unencrypted, chmod 600)",
    )
    parser.add_argument(
        "--jgi_token",
        nargs="?",
        const="",
        default=None,
        help="[-p, -s] Also store a JGI Data Portal session token for MycoCosm, "
        + "given here (with or without its `Bearer ` prefix) or prompted for "
        + "if left blank; WARNING: JGI session tokens time out and must be "
        + "refreshed by rerunning with --jgi_token. DEFAULT: NCBI api key only",
    )
    parser.add_argument(
        "-r",
        "--restrict",
        help="Restrict assembly accessions file, formatted: "
        + "<ACCESSION>\t<SOURCE>\t[REASON]",
    )
    parser.add_argument("-y", "--yes", help="Answer yes", action="store_true")
    args = parser.parse_args()
    setup_logging(verbose=getattr(args, "verbose", False))

    if args.migrate:
        sys.exit(migrate(args.yes))

    if args.password and args.store:
        logger.error("--password and --store are mutually exclusive")
        sys.exit(1)
    if args.jgi_token is not None and not (args.password or args.store):
        logger.error("--jgi_token requires --password or --store")
        sys.exit(1)
    if args.password or args.store:
        ncbi_api, jgi_token = gather_credentials(args.jgi_token, args.password)
        if args.password:
            encrypt_pw(ncbi_api, jgi_token)
        else:
            store_login(ncbi_api, jgi_token)
        if jgi_token:
            logger.warning(JGI_TIMEOUT_WARNING)
    if args.restrict:
        restrict_path = format_path(args.restrict)
        with open(restrict_path, "r") as raw:
            restricted = [x.rstrip().split("\t") for x in raw]
        # REASON is optional: pad each row out to [ACCESSION, SOURCE, REASON]
        restricted = [(v + ["", ""])[:3] for v in restricted if any(v)]
        # loaded here rather than up front so the credential and migration
        # operations do not pay for reading the whole database
        db_path = primary_db()
        db = mtdb(db_path).set_index("assembly_acc")
        restrictions(db, restricted, yes=args.yes, db_path=db_path)
    if args.clear_cache:
        rm_outdated(set(ome_list(primary_db())), args.yes)

    sys.exit(0)


if __name__ == "__main__":
    cli()
