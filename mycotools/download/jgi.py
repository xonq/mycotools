#! /usr/bin/env python3
"""
Download MycoCosm (JGI fungal) genome data.

JGI retired its legacy ``get-directory`` XML download endpoint. Downloads now go
through the JGI Data Portal API (https://files.jgi.doe.gov), which this module
drives directly (no Globus). Every endpoint is authorized with
``Authorization: Bearer <session token>``, where the session token is supplied
by the caller (``--token``, or the credential store written by
``mtdb manage -s --jgi_token``) rather than obtained from a login exchange:

    1. list an organism's files via the ``mycocosm_file_list`` search endpoint;
    2. restore any archived (PURGED, on-tape) files via ``request_archived_files``;
    3. download immediately-available (RESTORED) files as a single zip stream via
       the ``download_files`` endpoint.

The GFF3 hierarchy selects the *filtered* gene models only - JGI ``jat_label``
``genes_filtered`` (i.e. the GeneCatalog / FilteredModels ``.gff``) - never the
unfiltered ``genes_all`` models. Because ``genes_filtered`` also tags annotation
products that are not the organism's primary gene catalog, the label alone is
not sufficient and the GFF3 filename must match an approved family (see
``_GFF_FAMILIES``).

PLEASE respect JGI's rate limits.
"""

import os
import re
import sys
import json
import time
import base64
import datetime
import shutil
import zipfile
import logging
import argparse
import requests
import pandas as pd
from tqdm import tqdm
from mycotools.lib.kontools import format_path, outro, intro, setup_logging
from mycotools.lib.dbtools import (
    clean_jgi_token,
    get_login,
    login_check,
    read_accession_table,
)
from pathlib import Path

logger = logging.getLogger(__name__)

# JGI Data Portal API endpoints (non-Globus)
SEARCH_URL = "https://files.jgi.doe.gov/mycocosm_file_list/"
RESTORE_URL = "https://files.jgi.doe.gov/request_archived_files/"
DOWNLOAD_URL = "https://files-download.jgi.doe.gov/download_files/"
# JGI's Keycloak realm issues the Data Portal session token (a JWT access
# token). Its OIDC userinfo endpoint verifies a token's signature, expiry, and
# session server-side, without side effects. The search endpoint cannot stand
# in: it serves public listings, so it answers 200 to an expired token.
USERINFO_URL = (
    "https://auth.jgi.doe.gov/auth/realms/jgi-web/protocol/openid-connect/userinfo"
)
# warn when the token may not outlive a run; JGI tokens live ~12 h
TOKEN_WARN_REMAINING = datetime.timedelta(hours=2)


# ===========================================================================
# JGI Data Portal API - non-Globus download implementation (see module docstring)
# ===========================================================================

# Ordered, most-preferred-first jat_labels and acceptable (un-gzipped) file
# formats per download type. Most importantly, "gff3" resolves only to the
# filtered gene models (genes_filtered), never genes_all.
_TYPE_LABELS = {
    "gff3": (["genes_filtered"], {"gff", "gff3"}),
    "faa": (["proteins_filtered"], {"fasta", "fa", "aa"}),
    "transcript": (["transcripts_filtered"], {"fasta", "fa", "fna", "fsa", "nt"}),
    "est": (["ests", "est_clusters"], {"fasta", "fa", "fna", "fsa"}),
}

# File formats in preference order, for types MycoCosm ships in more than one.
# Older portals carry the same filtered gene catalog both as GFF3 and as a
# GTF-like GFF2, e.g.
#   Crevar1_GeneCatalog_20151207.gff3.gz
#   Crevar1_GeneCatalog_genes_20151207.gff.gz
# A GFF2 must be converted (utils/gff2gff3) before curation, so a GFF3 is taken
# whenever one exists - ahead of availability too, because a PURGED gff3 is
# restored from tape like any other file, whereas falling back to the GFF2
# routes the genome through the conversion path.
_FORMAT_PREFERENCE = {"gff3": ("gff3", "gff")}

# Mitochondrial files that MycoCosm misfiles under a nuclear label. Mito
# assemblies are routinely tagged `assembly_unmasked` and shelved under "Genome
# Assembly (unmasked)" (e.g. Suilu4_MitoAssemblyScaffolds.fasta.gz), and mito
# annotations are tagged `genes_filtered` (e.g. Lst7536_1_MitoGenes.gff3.gz).
# Some portals list one and the same file under both the nuclear label and
# `assembly_mitochondrial`, so the label cannot discriminate and the filename
# has to. A mitochondrion is not an organismal genome and must never stand in
# for one - it is ~1/1000th the size, so the substitution silently produces a
# nonsense MTDB entry rather than an obvious failure.
#
# "mito" must open a filename token and be followed either by the rest of
# "mitochondri*" or by an assembly/annotation noun. Both guards protect nuclear
# files whose organism name merely contains the substring: it appears mid-token
# in Fomitopsis_*_AssemblyScaffolds.fasta.gz and token-initially in
# Mitosporidium_*_AssemblyScaffolds.fasta.gz.
_MITO_FILE = re.compile(
    r"(?:^|[_.\-])mito"
    r"(?:chondri\w*|(?=[_.\-]?(?:assembl|scaffold|contig|chromosom|genome|gene)))",
    re.IGNORECASE,
)


# Approved GFF3 filename families, most-preferred first. `genes_filtered` is
# not by itself a promise that a .gff3 is the organism's primary gene catalog -
# MycoCosm files several *derived* annotations under the same label - so the
# chosen GFF3 must also look like one of MycoCosm's canonical gene-model
# products across its naming eras:
#   Aspni7_GeneCatalog_genes_20131226.gff.gz
#   Rhoto_IFO0880_4_GeneCatalog_genes_20170509.gff.gz
#   Trici4_FilteredModels1_deflines.gff3.gz
#   Lst7536_1_FilteredModels1_2023-09-10.gff3.gz
#   Trire2_GeneModels_FilteredModels3.gff.gz
# An unrecognized name is refused rather than guessed at: a genome excluded
# with a logged reason is recoverable, an MTDB entry built on the wrong gene
# set is not. Widen this tuple when a legitimate family shows up in the
# "no approved gff3" warning.
_GFF_FAMILIES = (
    re.compile(r"(?:^|[_.\-])GeneCatalog[_.\-]genes(?:[_.\-]|$)", re.IGNORECASE),
    re.compile(r"(?:^|[_.\-])GeneCatalog(?:[_.\-]|$)", re.IGNORECASE),
    re.compile(r"(?:^|[_.\-])FilteredModels\d*(?:[_.\-]|$)", re.IGNORECASE),
    re.compile(r"(?:^|[_.\-])GeneModels(?:[_.\-]|$)", re.IGNORECASE),
    re.compile(r"(?:^|[_.\-])best[_.\-]models(?:[_.\-]|$)", re.IGNORECASE),
)

# Allele-resolved annotations of a dikaryotic/diploid portal - e.g.
# Boled5_secondary_alleles_20170707.gff3.gz - which MycoCosm tags
# `genes_filtered` and `proteins_filtered` exactly like the primary catalog.
# They are the *other* haplotype's models, so they neither cover the primary
# assembly nor match the primary proteome; pairing one with either silently
# yields a partial, inconsistent entry. Screened for every annotation type,
# since the same release publishes a .gff3, an .aa.fa and transcripts.
_ALT_ALLELE_FILE = re.compile(
    r"(?:^|[_.\-])(?:secondary|second|alternate|alternative|alt)?"
    r"[_.\-]?alleles?(?:[_.\-]|$)",
    re.IGNORECASE,
)


def _file_format(f):
    """Return a file's lowercase format from its metadata, falling back to the
    filename extension (ignoring a trailing .gz)."""
    fmt = ((f.get("metadata") or {}).get("file_format") or "").lower()
    if fmt:
        return fmt
    name = re.sub(r"\.gz$", "", f.get("file_name", ""), flags=re.IGNORECASE)
    ext = re.search(r"\.([^.]+)$", name)
    return ext[1].lower() if ext else ""


def _jat_label(f):
    """Return a file's lowercase JGI Analysis Task label (the canonical file
    role, e.g. assembly_masked, genes_filtered)."""
    return ((f.get("metadata") or {}).get("jat_label") or "").lower()


def _is_restored(f):
    """Whether a file is immediately downloadable (on disk) rather than PURGED
    to tape."""
    return str(f.get("file_status", "")).upper() == "RESTORED"


def _is_mito(f):
    """Whether a file is a mitochondrial assembly/annotation rather than the
    organismal one, judged by filename because JGI's labels misreport it (see
    ``_MITO_FILE``)."""
    return bool(_MITO_FILE.search(f.get("file_name", "")))


def _is_alt_allele(f):
    """Whether a file is a secondary/alternate-allele annotation rather than the
    organism's primary one - see ``_ALT_ALLELE_FILE``."""
    return bool(_ALT_ALLELE_FILE.search(f.get("file_name", "")))


def _gff_family_rank(name):
    """Rank a GFF3 filename by ``_GFF_FAMILIES`` preference, or None when it
    matches no approved family and so must not be downloaded."""
    for rank, pattern in enumerate(_GFF_FAMILIES):
        if pattern.search(name):
            return rank
    return None


def select_file(files, ftype, masked=True):
    """Choose the single best file record for `ftype` from an organism's file
    list.

    Mitochondrial (``_MITO_FILE``) and secondary-allele (``_ALT_ALLELE_FILE``)
    files are excluded outright, whatever their label, and a gff3 must in
    addition match an approved filename family (``_GFF_FAMILIES``). Of the
    remainder, preference goes in order to:
      1. the type's own format preference (``_FORMAT_PREFERENCE``; GFF3 before
         GFF2 for gff3);
      2. immediately-available (RESTORED) files over archived (PURGED) ones;
      3. the type's own label preference (e.g. masked assembly before unmasked
         when ``masked`` is set);
      4. the type's own filename preference (e.g. GeneCatalog before
         FilteredModels).

    Returns the chosen file dict, or None if the organism has no approved file;
    a gff3 refused only because no candidate was approved is logged with the
    names it rejected, so a missing family can be added to ``_GFF_FAMILIES``.
    """
    if ftype == "fna":
        labels = (
            ["assembly_masked", "assembly_unmasked"]
            if masked
            else ["assembly_unmasked", "assembly_masked"]
        )
        formats = {"fasta", "fa", "fna", "fsa"}
        name_rank = lambda n: 0
    elif ftype in _TYPE_LABELS:
        labels, formats = _TYPE_LABELS[ftype]
        if ftype == "gff3":
            name_rank = _gff_family_rank
        elif ftype == "faa":
            # proteins_filtered also tags the .tab annotation and promoter files;
            # keep only the actual proteome fasta
            name_rank = lambda n: (
                0 if re.search(r"\.aa\.fa(sta)?(\.gz)?$", n, re.IGNORECASE) else None
            )
        else:
            name_rank = lambda n: 0
    else:
        return None

    format_order = _FORMAT_PREFERENCE.get(ftype)
    candidates, rejected = [], []
    for f in files:
        label = _jat_label(f)
        if label not in labels:
            continue
        if _is_mito(f) or _is_alt_allele(f):
            continue
        fmt = _file_format(f)
        if fmt not in formats:
            continue
        name = f.get("file_name", "")
        rank = name_rank(name)
        if rank is None:
            rejected.append(name)
            continue
        format_rank = format_order.index(fmt) if format_order else 0
        status_rank = 0 if _is_restored(f) else 1
        candidates.append((format_rank, status_rank, labels.index(label), rank, f))
    if not candidates:
        if ftype == "gff3" and rejected:
            # the organism has filtered gene models under no name this module
            # recognizes; name them rather than failing mutely, so the family
            # can be vetted and added to _GFF_FAMILIES
            logger.warning(
                "\t\tno approved gff3 family among filtered gene models: "
                + ", ".join(sorted(rejected))
            )
        return None
    candidates.sort(key=lambda t: t[:4])
    return candidates[0][4]


def parse_org_name(name):
    """Split a JGI organism name (e.g. "Acaromyces ingoldii MCA 4198 v1.0") into
    (genus, species, strain), dropping a trailing version token (strain is the
    remaining words concatenated)."""
    parts = str(name).split()
    if not parts:
        return "", "", ""
    genus = parts[0]
    species = parts[1] if len(parts) > 1 else "sp."
    rest = parts[2:]
    if rest and re.fullmatch(r"[vV]?\d+(\.\d+)*", rest[-1]):
        rest = rest[:-1]
    return genus, species, "".join(rest)


def _fill_if_empty(df, i, col, value):
    """Set df.at[i, col] = value only when there is no existing non-empty value,
    so curated reference genus/species/strain are preserved while bare-accession
    input is populated from JGI metadata."""
    if not value:
        return
    cur = df.at[i, col] if col in df.columns else None
    if (
        cur is None
        or (isinstance(cur, float) and pd.isna(cur))
        or str(cur).strip() == ""
    ):
        df.at[i, col] = value


def jgi_token_expiry(token):
    """Return the UTC expiry (`exp` claim) of a JWT JGI session token, or None
    when the token is not a decodable JWT. The signature is not verified: this
    only reads the token's own claim so an expired token is caught offline."""
    token = clean_jgi_token(token)
    parts = str(token or "").split(".")
    if len(parts) != 3:
        return None
    try:
        payload = parts[1] + "=" * (-len(parts[1]) % 4)
        exp = json.loads(base64.urlsafe_b64decode(payload))["exp"]
        return datetime.datetime.fromtimestamp(float(exp), datetime.timezone.utc)
    except (ValueError, KeyError, TypeError, OverflowError, OSError):
        return None


def _fmt_delta(delta):
    minutes = int(abs(delta.total_seconds()) // 60)
    return f"{minutes // 60}h{minutes % 60:02d}m"


def _reject_token(spacer, reason):
    logger.error(
        f"{spacer}JGI rejected the session token ({reason}); copy a current one "
        "from an authenticated JGI Data Portal session and pass it via "
        "--jgi_token or store it via `mtdb manage -s --jgi_token`"
    )
    sys.exit(100)


def validate_jgi_token(token, max_attempts=5, spacer="\t"):
    """Exit (100) unless `token` is a JGI session token JGI currently accepts;
    return its expiry (None when it is not a JWT).

    A JWT is checked offline against its `exp` claim, then server-side against
    the Keycloak userinfo endpoint, which also catches a revoked or logged-out
    session. A non-JWT token can only be checked against the search endpoint,
    which rejects malformed tokens but cannot detect expiry."""
    token = clean_jgi_token(token)
    if not token:
        logger.error(
            f"{spacer}No JGI session token. Supply one via --token or store it "
            "via `mtdb manage -s --jgi_token`"
        )
        sys.exit(100)

    expiry = jgi_token_expiry(token)
    now = datetime.datetime.now(datetime.timezone.utc)
    if expiry is not None and expiry <= now:
        _reject_token(
            spacer,
            f"expired {expiry:%Y-%m-%d %H:%M} UTC, {_fmt_delta(now - expiry)} ago",
        )

    if expiry is not None:
        url, params = USERINFO_URL, None
    else:
        url, params = SEARCH_URL, {"organism": "Acain1", "api_version": "2", "x": "1"}
    headers = {"Authorization": "Bearer " + token, "accept": "application/json"}

    for attempt in range(1, max_attempts + 1):
        try:
            resp = requests.get(url, params=params, headers=headers, timeout=120)
        except requests.RequestException as error:
            logger.warning(
                f"{spacer}\tJGI token check error (attempt {attempt}): {error}"
            )
            time.sleep(5)
            continue
        if resp.status_code in {401, 403}:
            # an expired, revoked, or malformed token is not retryable
            detail = resp.headers.get("www-authenticate", "")
            detail = re.search(r'error_description="([^"]+)"', detail)
            _reject_token(
                spacer,
                f"HTTP {resp.status_code}" + (f": {detail[1]}" if detail else ""),
            )
        if resp.status_code == 200:
            break
        logger.warning(
            f"{spacer}\tJGI token check failed (attempt {attempt}, status "
            f"{resp.status_code})"
        )
        time.sleep(5)
    else:
        logger.error(f"{spacer}Failed {max_attempts} JGI token validation attempts.")
        sys.exit(100)

    if expiry is None:
        logger.warning(
            f"{spacer}JGI session token is not a JWT; its expiry cannot be "
            "verified up front"
        )
        return None
    remaining = expiry - now
    msg = (
        f"{spacer}JGI session token valid until {expiry:%Y-%m-%d %H:%M} UTC "
        f"({_fmt_delta(remaining)} remaining)"
    )
    if remaining < TOKEN_WARN_REMAINING:
        logger.warning(
            msg + "; MycoCosm downloads after it expires will fail - consider a "
            "fresh token"
        )
    else:
        logger.info(msg)
    return expiry


def jgi_api_login(token, max_attempts=5, spacer="\t"):
    """Return (session, token) for a JGI Data Portal session token.

    `token` is the bearer token copied from an authenticated JGI session, with
    or without its ``Bearer `` prefix. It is validated up front (see
    `validate_jgi_token`) so an expired token fails here rather than as a
    run-long string of per-genome misses, then set as the session's default
    Authorization header so the search endpoint is authorized alongside the
    restore and download endpoints. Exits (100) on a rejected token."""
    token = clean_jgi_token(token)
    validate_jgi_token(token, max_attempts=max_attempts, spacer=spacer)
    session = requests.Session()
    session.headers.update({"Authorization": "Bearer " + token})
    return session, token


def search_organism(session, portal_id, spacer="\t", max_attempts=3):
    """Return (organism_record, files) for a MycoCosm portal id (e.g. "Acain1")
    from the JGI Data Portal search endpoint, paginating to gather every file.
    Returns (None, []) if the organism is absent or the query fails."""
    org, files, page = None, [], 1
    while True:
        params = {"organism": portal_id, "api_version": "2", "x": "50", "p": str(page)}
        data = None
        for attempt in range(1, max_attempts + 1):
            try:
                resp = session.get(
                    SEARCH_URL,
                    params=params,
                    headers={"accept": "application/json"},
                    timeout=120,
                )
            except requests.RequestException as error:
                # transient per-attempt search noise during bulk assimilation;
                # DEBUG so it is hidden unless --verbose is set
                logger.debug(
                    f"{spacer}\t{portal_id} search error (attempt {attempt}): {error}"
                )
                time.sleep(2)
                continue
            if resp.status_code != 200:
                logger.debug(f"{spacer}\t{portal_id} search HTTP {resp.status_code}")
                time.sleep(2)
                continue
            try:
                data = resp.json()
            except ValueError:
                logger.debug(f"{spacer}\t{portal_id} search returned non-JSON")
                time.sleep(2)
                continue
            break
        if data is None:
            return None, []
        organisms = data.get("organisms") or []
        if not organisms:
            break
        if org is None:
            org = organisms[0]
        files.extend(organisms[0].get("files") or [])
        total = data.get("file_total") or len(files)
        if len(files) >= total or not data.get("next_page"):
            break
        page += 1
    return org, files


def _mycocosm_ids(org_id, top_hit, portal_id, file_ids):
    """Build the request_archived_files / download_files ``ids`` payload for a
    MycoCosm organism."""
    entry = {"file_ids": list(file_ids)}
    if top_hit:
        entry["top_hit"] = top_hit
    if portal_id:
        entry["mycocosm_portal_id"] = portal_id
    return {org_id: entry}


def request_restore(session, token, ids_payload, spacer="\t"):
    """Request that archived (PURGED) files be restored to disk. Returns the
    restore request's status URL, or None on failure."""
    body = {"ids": ids_payload, "send_mail": False, "api_version": "2"}
    try:
        resp = session.post(
            RESTORE_URL,
            json=body,
            headers={
                "accept": "application/json",
                "content-type": "application/json",
                "Authorization": "Bearer " + token,
            },
            timeout=120,
        )
    except requests.RequestException as error:
        logger.warning(f"{spacer}\trestore request error: {error}")
        return None
    if resp.status_code != 200:
        logger.warning(f"{spacer}\trestore request failed (HTTP {resp.status_code})")
        return None
    try:
        return resp.json().get("request_status_url")
    except ValueError:
        return None


def _fmt_elapsed(seconds):
    """Human-friendly mm:ss / h:mm elapsed string."""
    seconds = int(seconds)
    if seconds < 3600:
        return f"{seconds // 60}m{seconds % 60:02d}s"
    return f"{seconds // 3600}h{(seconds % 3600) // 60:02d}m"


# what each JGI restore status means for a tape->disk transfer, surfaced to users
_RESTORE_STATUS_MSG = {
    "new": "request queued",
    "pending": "retrieving from tape",
    "staging": "staging to disk",
    "ready": "staged to disk",
    "expired": "restore expired",
}


def poll_restore(
    session, status_url, timeout=60, interval=30, spacer="\t", label="", heartbeat=60
):
    """Poll a tape-restore request until its files are READY (returns True) or
    the timeout / expiry is reached (returns False). A `timeout` of None polls
    until the restore resolves one way or the other, however long that takes.

    Progress is logged so the user can see the tape->disk transfer advance:
    every status transition (queued -> retrieving -> staging -> ready) is
    reported, plus a heartbeat every `heartbeat` seconds while a stage lingers."""
    if not status_url:
        return False
    tag = f"{label}: " if label else ""
    waited = 0
    last_status = None
    last_heartbeat = 0
    while timeout is None or waited <= timeout:
        status = ""
        try:
            resp = session.get(
                status_url, headers={"accept": "application/json"}, timeout=60
            )
            status = (resp.json().get("status") or "").lower()
        except (requests.RequestException, ValueError):
            pass
        if status == "ready":
            logger.info(
                f"{spacer}\t{tag}tape restore complete - files staged to disk "
                f"(waited {_fmt_elapsed(waited)})"
            )
            return True
        if status == "expired":
            logger.warning(
                f"{spacer}\t{tag}tape restore expired; a new request is needed"
            )
            return False
        # surface the transfer's progress: log each stage change, then a
        # periodic heartbeat so a long-running stage does not look hung
        detail = _RESTORE_STATUS_MSG.get(status, status or "waiting")
        if status != last_status:
            logger.info(
                f"{spacer}\t{tag}tape restore: {detail} "
                f"(elapsed {_fmt_elapsed(waited)}; disk restores usually take "
                "<1 h, up to a night)"
            )
            last_status = status
            last_heartbeat = waited
        elif heartbeat and waited - last_heartbeat >= heartbeat:
            logger.info(
                f"{spacer}\t{tag}tape restore still in progress: {detail} "
                f"(elapsed {_fmt_elapsed(waited)})"
            )
            last_heartbeat = waited
        time.sleep(interval)
        waited += interval
    logger.warning(
        f"{spacer}\t{tag}tape restore did not complete within {_fmt_elapsed(timeout)}"
    )
    return False


def download_zip(session, token, ids_payload, dest_zip, spacer="\t", max_attempts=3):
    """Download the given RESTORED files as a single zip stream. Returns True on
    success (dest_zip written), False otherwise."""
    body = {"ids": ids_payload, "api_version": "2"}
    for attempt in range(1, max_attempts + 1):
        try:
            resp = session.post(
                DOWNLOAD_URL,
                json=body,
                headers={
                    "accept": "application/json",
                    "content-type": "application/json",
                    "Authorization": "Bearer " + token,
                },
                timeout=1800,
                stream=True,
            )
        except requests.RequestException as error:
            logger.warning(f"{spacer}\tdownload error (attempt {attempt}): {error}")
            time.sleep(5)
            continue
        ctype = resp.headers.get("content-type", "")
        if resp.status_code == 200 and "zip" in ctype.lower():
            with open(dest_zip, "wb") as out:
                for chunk in resp.iter_content(chunk_size=1 << 20):
                    if chunk:
                        out.write(chunk)
            resp.close()
            return True
        resp.close()
        logger.warning(
            f"{spacer}\tdownload attempt {attempt} failed (HTTP {resp.status_code}, {ctype})"
        )
        time.sleep(5)
    return False


def extract_zip(zip_path, wanted, spacer="\t"):
    """Extract files from a JGI download archive. `wanted` maps a member's
    basename -> destination path. Returns the set of basenames extracted."""
    extracted = set()
    try:
        with zipfile.ZipFile(zip_path) as archive:
            members = {Path(m).name: m for m in archive.namelist()}
            for basename, dest in wanted.items():
                member = members.get(basename)
                if member is None:
                    continue
                Path(dest).parent.mkdir(parents=True, exist_ok=True)
                with archive.open(member) as src, open(dest, "wb") as out:
                    shutil.copyfileobj(src, out)
                extracted.add(basename)
    except zipfile.BadZipFile:
        logger.error(f"{spacer}\tcorrupt JGI download archive {zip_path}")
    return extracted


def _dwnld_org(
    session, token, ids_payload, portal_id, selected, output, tmp_dir, spacer
):
    """Download one organism's `selected` {type: file record} as a single zip and
    extract it into `output/<type>/`. Returns {type: destination path} for the
    files actually obtained (empty when the download itself failed)."""
    dest_zip = os.path.join(tmp_dir, f"{portal_id}.zip")
    if not download_zip(session, token, ids_payload, dest_zip, spacer=spacer):
        logger.warning(f"{spacer}\t{portal_id}: download failed")
        return {}

    wanted, type_dest = {}, {}
    for typ, f in selected.items():
        name = f["file_name"]
        dest = os.path.join(output, typ, name)
        wanted[name] = dest
        type_dest[typ] = (name, dest)
    extracted = extract_zip(dest_zip, wanted, spacer=spacer)
    if Path(dest_zip).is_file():
        Path(dest_zip).unlink()

    obtained = {}
    for typ, (name, dest) in type_dest.items():
        if name in extracted and Path(dest).is_file():
            obtained[typ] = dest
            logger.info(f"{spacer}\t{portal_id} {typ}: {name}")
        else:
            logger.warning(f"{spacer}\t{portal_id}: {typ} missing from archive")
    return obtained


def _flush_restores(session, token, buffer, spacer="\t"):
    """Request restores for a batch of organisms in one call - the
    request_archived_files ``ids`` payload is keyed by organism, so many
    organisms ride on a single request - and stamp each with the time its
    restore was asked for, which starts its wait clock."""
    if not buffer:
        return
    ids_payload = {}
    for entry in buffer:
        ids_payload.update(entry["ids"])
    request_restore(session, token, ids_payload, spacer=spacer)
    requested_at = time.time()
    for entry in buffer:
        entry["requested_at"] = requested_at
        entry["last_request"] = requested_at
    logger.info(
        f"{spacer}\trequested tape restores for {len(buffer)} organism(s): "
        + ", ".join(e["portal_id"] for e in buffer[:5])
        + (", ..." if len(buffer) > 5 else "")
    )
    buffer.clear()


# a restore request JGI drops or lets expire would otherwise strand an
# indefinite wait forever, so a still-pending organism is re-requested this
# often (seconds)
_REREQUEST_RESTORE = 6 * 3600


def _fmt_wait(minutes):
    """Human-friendly rendering of a wait allowance given in minutes; None is an
    unbounded wait."""
    if minutes is None:
        return "as long as it takes"
    minutes = int(minutes)
    if minutes < 60:
        return f"{minutes}m"
    if minutes % 60:
        return f"{minutes // 60}h{minutes % 60:02d}m"
    return f"{minutes // 60}h"


def circle_back(
    session,
    token,
    pending,
    df,
    output,
    tmp_dir,
    dwnlds,
    ome_set,
    deferred,
    masked=True,
    restore_wait=None,
    poll_interval=60,
    spacer="\t",
):
    """Revisit organisms whose files were left on tape during the main pass,
    downloading each as JGI stages it to disk.

    Availability is re-read from ``mycocosm_file_list`` per organism - that is
    the authoritative signal. The restore request's own status URL lags behind
    the files it restored (it still reports `pending` once they are RESTORED),
    and the generic ``/search/?datasets=`` endpoint, though it accepts many
    organisms at once, silently omits some MycoCosm portals; neither can be
    trusted here.

    One sweep of the pending organisms is made per `poll_interval` seconds. An
    organism is downloaded as soon as every file it still needs is RESTORED.
    `restore_wait` is how many minutes any one organism is waited on before it
    is given up on - deferred, not failed; None (the default) waits for as long
    as JGI takes, re-requesting a restore that has gone stale."""
    wait_seconds = None if restore_wait is None else max(0, restore_wait * 60)
    logger.info(
        f"{spacer}{len(pending)} genome(s) awaiting tape restore; checking every "
        f"{poll_interval}s, waiting {_fmt_wait(restore_wait)} per genome"
    )
    started = time.time()
    while pending:
        sweep_start = time.time()
        for portal_id in list(pending):
            entry = pending[portal_id]
            requested_at = entry.get("requested_at") or sweep_start
            waited = time.time() - requested_at

            # a dropped or expired restore request would strand an unbounded
            # wait, so reissue one that has been outstanding too long
            if time.time() - (entry.get("last_request") or requested_at) >= (
                _REREQUEST_RESTORE
            ):
                logger.info(
                    f"{spacer}\t{portal_id}: still on tape after "
                    f"{_fmt_elapsed(waited)}; re-requesting its restore"
                )
                request_restore(session, token, entry["ids"], spacer=spacer)
                entry["last_request"] = time.time()

            org, files = search_organism(session, portal_id, spacer=spacer)
            still_needed = {}
            if org:
                for typ in entry["typs"]:
                    chosen = select_file(files, typ, masked=masked)
                    if chosen is not None:
                        still_needed[typ] = chosen
                if not still_needed:
                    # JGI publishes none of these files any more - a permanent
                    # condition, so do not spend the wait allowance on it
                    logger.warning(
                        f"{spacer}\t{portal_id}: JGI no longer lists the requested "
                        "file(s)"
                    )
                    _finish_org(
                        df,
                        entry["i"],
                        portal_id,
                        dwnlds,
                        entry["dwnlded"],
                        ome_set,
                        spacer,
                    )
                    del pending[portal_id]
                    continue

            if still_needed and all(_is_restored(f) for f in still_needed.values()):
                logger.info(
                    f"{spacer}\t{portal_id}: staged to disk after "
                    f"{_fmt_elapsed(waited)}; downloading"
                )
                ids_payload = _mycocosm_ids(
                    org.get("id"),
                    (org.get("top_hit") or {}).get("_id"),
                    org.get("mycocosm_portal_id") or portal_id,
                    [f["_id"] for f in still_needed.values()],
                )
                entry["dwnlded"].update(
                    _dwnld_org(
                        session,
                        token,
                        ids_payload,
                        portal_id,
                        still_needed,
                        output,
                        tmp_dir,
                        spacer,
                    )
                )
                _finish_org(
                    df, entry["i"], portal_id, dwnlds, entry["dwnlded"], ome_set, spacer
                )
                del pending[portal_id]
            elif wait_seconds is not None and waited >= wait_seconds:
                logger.warning(
                    f"{spacer}\t{portal_id}: still on tape after "
                    f"{_fmt_elapsed(waited)}; deferring to a later run"
                )
                ome_set.add(portal_id)
                deferred.add(portal_id)
                del pending[portal_id]

            # spread a sweep's status checks over the interval so a large
            # backlog never bursts requests at JGI
            if pending:
                time.sleep(min(poll_interval / len(pending), 1))

        if pending:
            # an unbounded wait can be a long one; say what it is waiting on
            logger.info(
                f"{spacer}\t{len(pending)} genome(s) still on tape after "
                f"{_fmt_elapsed(time.time() - started)}"
            )
            remaining = poll_interval - (time.time() - sweep_start)
            if remaining > 0:
                time.sleep(remaining)


def _finish_org(df, i, portal_id, dwnlds, dwnlded, ome_set, spacer="\t"):
    """Record an organism's retrieved files as ``<type>_path`` columns and flag
    it as failed when an essential type (assembly or gff3) was not obtained -
    whether JGI had no such file, or the download/extraction did not yield it."""
    for typ, path in dwnlded.items():
        df.at[i, typ + "_path"] = path
    essential = [t for t in ("fna", "gff3") if t in dwnlds and t not in dwnlded]
    if essential:
        logger.warning(
            f"{spacer}\t{portal_id}: no {'/'.join(essential)} retrieved; excluding"
        )
        ome_set.add(portal_id)


def main(
    df,
    output,
    token,
    assembly=True,
    proteome=False,
    gff3=True,
    transcript=False,
    est=False,
    masked=True,
    spacer="\t",
    restore_wait=None,
    poll_interval=60,
    request_delay=3,
    ome_col=None,
    deferred=None,
    defer_tape=False,
    restore_chunk=50,
):
    """Download MycoCosm data for the JGI portal ids in `df` via the JGI Data
    Portal API (non-Globus): `df` gains
    ``<type>_path`` columns (e.g. fna_path, gff3_path) plus genus/species/strain,
    and the function returns (df, failed_portal_ids).

    `ome_col` names the portal id column; it defaults to ``assembly_acc``, or the
    lone column of a single-column input (MycoCosm tables label it ``portal``).

    Most MycoCosm files are archived on tape (file_status PURGED) and must be
    staged to disk before they can be downloaded. `defer_tape` chooses how that
    wait is spent:

      - False (default): each organism's restore is awaited in place, up to
        `restore_wait` minutes, before moving to the next portal id.
      - True: an organism needing tape I/O is skipped immediately - its restore
        is requested (batched `restore_chunk` organisms to a call) and it is
        revisited only after every portal id has been visited, then polled every
        `poll_interval` seconds until staged. Far faster over a large table,
        where nearly every genome needs a restore.

    Either way `restore_wait` is the maximum a single genome is waited on, in
    minutes, after which it is deferred rather than failed. None (the default)
    waits for as long as JGI takes. Pass a set as `deferred` to receive the
    portal ids given up on: unlike genuine failures (portal absent from
    MycoCosm, no such file type, corrupt download) they are pending JGI tape
    I/O, so callers should retry them rather than blacklist them."""
    if deferred is None:
        deferred = set()
    if ome_col is not None:
        if ome_col not in df.columns:
            logger.error(f"Invalid input. No {ome_col} column.")
            return df, set()
    elif "assembly_acc" in df.columns:
        ome_col = "assembly_acc"
    elif len(df.columns) == 1:
        ome_col = list(df.columns)[0]
    else:
        logger.error("Invalid input. No assembly_acc column and more than one column.")
        return df, set()

    dwnlds = []
    if assembly:
        dwnlds.append("fna")
    if proteome:
        dwnlds.append("faa")
    if gff3:
        dwnlds.append("gff3")
    if transcript:
        dwnlds.append("transcript")
    if est:
        dwnlds.append("est")

    output = str(output).rstrip("/")
    for typ in dwnlds:
        Path(os.path.join(output, typ)).mkdir(parents=True, exist_ok=True)
    tmp_dir = os.path.join(output, "jgi_zip")
    Path(tmp_dir).mkdir(parents=True, exist_ok=True)

    logger.info(spacer + "Validating the JGI session token")
    session, token = jgi_api_login(token, spacer=spacer)

    logger.info(
        f"{spacer}Downloading {len(df)} JGI organism(s) via the JGI Data Portal API"
    )
    ome_set = set()
    pending, restore_buffer = {}, []
    for i, row in tqdm(df.iterrows(), total=len(df)):
        portal_id = row[ome_col]

        org, files = search_organism(session, portal_id, spacer=spacer)
        if not org:
            # expected during bulk assimilation; DEBUG so it is hidden unless
            # --verbose is set
            logger.debug(f"{spacer}\t{portal_id} not found in JGI MycoCosm")
            ome_set.add(portal_id)
            continue

        org_id = org.get("id")
        top_hit = (org.get("top_hit") or {}).get("_id")
        portal = org.get("mycocosm_portal_id") or portal_id

        genus, species, strain = parse_org_name(org.get("name") or "")
        _fill_if_empty(df, i, "genus", genus)
        _fill_if_empty(df, i, "species", species)
        _fill_if_empty(df, i, "strain", strain)

        selected, absent = {}, []
        for typ in dwnlds:
            chosen = select_file(files, typ, masked=masked)
            if chosen is None:
                absent.append(typ)
            else:
                selected[typ] = chosen
        if absent:
            logger.warning(f"{spacer}\t{portal_id}: JGI has no {'/'.join(absent)} file")

        # resume a previous run: any file already retrieved is kept as-is.
        # Downloads arrive gzipped, but curation decompresses in place, so an
        # unzipped copy counts too
        dwnlded = {}
        for typ, f in tuple(selected.items()):
            dest = os.path.join(output, typ, f["file_name"])
            for path in (dest, re.sub(r"\.gz$", "", dest)):
                if Path(path).is_file() and Path(path).stat().st_size > 0:
                    dwnlded[typ] = path
                    del selected[typ]
                    logger.info(
                        f"{spacer}\t{portal_id} {typ}: {Path(path).name} (preexisting)"
                    )
                    break

        if not selected:
            # nothing left to retrieve - either all preexisting, or JGI has no
            # files for any requested type
            _finish_org(df, i, portal_id, dwnlds, dwnlded, ome_set, spacer)
            continue

        # JGI keeps most files in tape archive (file_status PURGED); those must
        # be transferred to disk (RESTORED) before they can be downloaded. Report
        # which files are on tape vs already on disk, then request the restore.
        on_disk = [f for f in selected.values() if _is_restored(f)]
        on_tape = [f for f in selected.values() if not _is_restored(f)]
        if on_disk:
            logger.info(
                f"{spacer}\t{portal_id}: {len(on_disk)} file(s) already on disk: "
                + ", ".join(f.get("file_name", f["_id"]) for f in on_disk)
            )
        if on_tape:
            logger.debug(
                f"{spacer}\t{portal_id}: {len(on_tape)} file(s) are archived on TAPE and "
                "must be restored to disk before download - "
                + ", ".join(f.get("file_name", f["_id"]) for f in on_tape)
            )
            tape_ids = _mycocosm_ids(
                org_id, top_hit, portal, [f["_id"] for f in on_tape]
            )
            if defer_tape:
                # do not block the pass on JGI tape I/O: queue the restore and
                # come back to this organism once every portal has been visited
                pending[portal_id] = {
                    "i": i,
                    "portal_id": portal_id,
                    "typs": list(selected),
                    "dwnlded": dwnlded,
                    "ids": tape_ids,
                    "requested_at": None,
                }
                restore_buffer.append(pending[portal_id])
                if len(restore_buffer) >= restore_chunk:
                    _flush_restores(session, token, restore_buffer, spacer=spacer)
                continue

            status_url = request_restore(session, token, tape_ids, spacer=spacer)
            if not poll_restore(
                session,
                status_url,
                timeout=None if restore_wait is None else restore_wait * 60,
                interval=poll_interval,
                spacer=spacer,
                label=portal_id,
            ):
                logger.warning(
                    f"{spacer}\t{portal_id}: tape restore still pending; deferring this "
                    "genome (rerun later to resume once JGI has staged it to disk)"
                )
                ome_set.add(portal_id)
                deferred.add(portal_id)
                continue

        ids_payload = _mycocosm_ids(
            org_id, top_hit, portal, [f["_id"] for f in selected.values()]
        )
        dwnlded.update(
            _dwnld_org(
                session,
                token,
                ids_payload,
                portal_id,
                selected,
                output,
                tmp_dir,
                spacer,
            )
        )
        _finish_org(df, i, portal_id, dwnlds, dwnlded, ome_set, spacer)
        if request_delay:
            time.sleep(request_delay)

    # circle back to the organisms skipped for tape restores above
    _flush_restores(session, token, restore_buffer, spacer=spacer)
    if pending:
        circle_back(
            session,
            token,
            pending,
            df,
            output,
            tmp_dir,
            dwnlds,
            ome_set,
            deferred,
            masked=masked,
            restore_wait=restore_wait,
            poll_interval=poll_interval,
            spacer=spacer,
        )

    # tidy the scratch zip dir if empty
    try:
        Path(tmp_dir).rmdir()
    except OSError:
        pass

    for col in ("gff3", "faa", "fna"):
        if col in df.columns:
            del df[col]

    return df, ome_set


def cli():

    parser = argparse.ArgumentParser(
        description="Imports table/database with a JGI `assembly_acc` column (MycoCosm "
        + "portal ids) and downloads assembly, proteome, and/or gff3 via the JGI Data "
        + "Portal API. Supports rerunning/continuing previous runs in the same directory."
    )
    parser.add_argument(
        "-i",
        "--input",
        required=True,
        help="Genome code or table with `assembly_acc` column of JGI ome codes",
    )
    parser.add_argument(
        "-a",
        "--assembly",
        default=False,
        action="store_true",
        help="Download assembly fastas",
    )
    parser.add_argument(
        "-p",
        "--proteome",
        default=False,
        action="store_true",
        help="Download proteome fastas",
    )
    parser.add_argument(
        "-g", "--gff", default=False, action="store_true", help="Download gff3s"
    )
    parser.add_argument(
        "-t",
        "--transcript",
        default=False,
        action="store_true",
        help="Download transcripts fastas",
    )
    parser.add_argument(
        "-e", "--est", default=False, action="store_true", help="Download EST fastas"
    )
    parser.add_argument(
        "--nonmasked",
        default=False,
        action="store_true",
        help="[-a] Download nonmasked assemblies",
    )
    parser.add_argument(
        "-s",
        "--skip-tape",
        default=False,
        action="store_true",
        help="Skip genomes with tape-archived files, request their restore, and "
        + "circle back to download them once JGI stages them to disk",
    )
    parser.add_argument(
        "-w",
        "--tape-wait",
        type=int,
        default=None,
        help="Maximum minutes to wait for a single genome's tape restore before "
        + "deferring it to a later run. DEFAULT: wait indefinitely",
    )
    parser.add_argument(
        "--token",
        help="JGI Data Portal session token (with or without its `Bearer ` "
        + "prefix); DEFAULT: the token stored via `mtdb manage -s --jgi_token`",
    )
    parser.add_argument("-o", "--output", default=str(Path.cwd()), help="Output dir")
    parser.add_argument(
        "-v",
        "--verbose",
        default=False,
        action="store_true",
        help="Report per-genome search/download diagnostics (DEBUG logging)",
    )
    args = parser.parse_args()
    setup_logging(verbose=getattr(args, "verbose", False))

    if args.nonmasked:
        args.assembly = True

    if (
        not args.assembly
        and not args.proteome
        and not args.transcript
        and not args.est
        and not args.gff
    ):
        logger.error("You must choose at least one download option.")

    if args.token:
        jgi_token = clean_jgi_token(args.token)
    else:
        ncbi_api, jgi_token = login_check(ncbi=False)
        # a credential store only holds a JGI token when one was explicitly
        # stored (`mtdb manage -p/-s --jgi_token`); prompt rather than fail
        if not jgi_token and sys.stdin.isatty():
            jgi_token = get_login(ncbi=False, jgi=True)[1]

    args_dict = {
        "JGI Table": args.input,
        "Assemblies": args.assembly,
        "RepeatMasked": not args.nonmasked,
        "Proteomes": args.proteome,
        ".gff3's": args.gff,
        "Transcripts": args.transcript,
        "EST": args.est,
        "Skip tape files": args.skip_tape,
        "Max tape wait": (
            "indefinite" if args.tape_wait is None else f"{args.tape_wait} minute(s)"
        ),
    }

    start_time = intro("Download JGI files", args_dict)
    logger.warning(
        "This script does NOT account for use-restricted data. "
        + "It is user responsibility to determine use restriction status "
        + "in accord with the MycoCosm terms and conditions: "
        + "https://jgi.doe.gov/user-programs/pmo-overview/policies/legacy-data-policies/"
    )
    logger.info("")

    ome_col = None
    if Path(args.input).is_file():
        # an MTDB (with or without --headers), a headed table, or a plain list
        # of portals; only an MTDB's JGI genomes are downloaded
        try:
            df, ome_col, _ = read_accession_table(args.input, source="jgi")
        except ValueError as error:
            logger.error(str(error))
            sys.exit(2)
    else:
        in_data = args.input.replace('"', "").replace("'", "").replace(",", " ").split()
        df = pd.DataFrame({"assembly_acc": in_data})

    output = format_path(args.output)

    jgi_df, ome_set = main(
        df,
        output,
        jgi_token,
        args.assembly,
        args.proteome,
        args.gff,
        args.transcript,
        args.est,
        not args.nonmasked,
        spacer="",
        restore_wait=args.tape_wait,
        defer_tape=args.skip_tape,
        ome_col=ome_col,
    )
    jgi_df = jgi_df.rename(columns={"assembly_acc": "#assembly_acc"})
    jgi_df["source"] = "jgi"
    jgi_df["restriction"] = "no"
    jgi_df.to_csv(str(Path(args.input)) + ".predb.tsv", sep="\t", index=False)

    outro(start_time)


if __name__ == "__main__":
    cli()
