#! /usr/bin/env python3

# NEED to make login check more intuitive and easier for NCBI only

from __future__ import annotations

import os
import re
import sys
import copy
import json
import logging
import time
import base64
import urllib
import getpass
import datetime
import random
from tqdm import tqdm
from Bio import Entrez
from typing import TYPE_CHECKING, Any, Dict, Iterable, Mapping, Optional, Union
from collections import defaultdict

if TYPE_CHECKING:  # pandas is imported lazily where it is used
    import pandas as pd
from mycotools.lib.kontools import (
    atomic_write,
    collect_files,
    format_path,
    read_json,
    write_json,
)
from mycotools.lib import mtdb_sql
from mycotools.lib.mtdb_sql import UNPUBLISHED, is_published, normalize_published  # noqa: F401  (re-exported)
from pathlib import Path

logger = logging.getLogger(__name__)


class mtdb(dict):
    """
    MycotoolsDB (mtdb) class. Designed to support high throughput "pandas-like"
    interface without the overhead of pandas.
    """

    columns = [
        "ome",
        "genus",
        "species",
        "strain",
        "taxonomy",
        "version",
        "source",
        "biosample",
        "assembly_acc",
        "acquisition_date",
        "published",
        "fna",
        "faa",
        "gff3",
    ]

    #: columns that may serve as the MTDB index (unique, hashable keys)
    _index_columns = frozenset({"assembly_acc", "ome"})
    #: taxonomic ranks excluded when assimilating taxonomy dictionaries
    _forbidden_tax_ranks = frozenset(
        {
            "no rank",
            "subkingdom",
            "genus",
            "species",
            "species group",
            "varietas",
            "forma",
        }
    )

    # NEED a detect index feature for adding dicts in with alternative indices
    def __init__(
        self,
        db: Union[str, Mapping[str, Any], "mtdb", None] = None,
        index: Optional[str] = None,
        add_paths: bool = True,
    ):
        if not db:
            if not index:
                super().__init__({x: [] for x in self.columns})
            else:
                super().__init__()
        elif isinstance(db, dict):
            if not index:
                if all(isinstance(db[x], list) for x in self.columns):
                    super().__init__(db)
                    self.index = None
            else:
                try:
                    if set(db[list(db.keys())[0]].keys()).union({index}) == set(
                        self.columns
                    ):
                        super().__init__(db)
                except AttributeError:
                    if set(db[list(db.keys())[0]][0]).union({index}) == set(
                        self.columns
                    ):
                        super().__init__(db)
        else:
            super().__init__(self.db2df(db, add_paths=add_paths))
        self.index = index

    def mtdb2pd(self) -> "pd.DataFrame":
        import pandas as pd

        copy_mtdb = copy.deepcopy(self)
        copy_mtdb = copy_mtdb.reset_index()
        return pd.DataFrame(copy_mtdb)  # assume pd is imported

    @staticmethod
    def pd2mtdb(df: "pd.DataFrame") -> "mtdb":  # legacy integration
        df = df.fillna("")
        # fill default paths column-wise: rows yielded by `iterrows` are copies,
        # so assigning to them never reached `df`
        data = {x: list(df[x]) for x in mtdb.columns}
        for col, var in (("gff3", "MYCOGFF3"), ("faa", "MYCOFAA"), ("fna", "MYCOFNA")):
            data[col] = [
                path if path else os.environ[var] + ome + "." + col
                for ome, path in zip(data["ome"], data[col])
            ]
        db = mtdb(data)
        return db

    def db2df(self, db_path: str, add_paths: bool = True) -> Dict[str, list]:
        """Read a database from disk into the column dict this class holds.

        Dispatches on the file itself, so a SQLite primary database and a
        tab-delimited `.mtdb` interchange file are interchangeable everywhere a
        path is accepted."""
        db_path = format_path(db_path)
        if mtdb_sql.is_sqlite(db_path):
            return mtdb_sql.read_db(db_path, add_paths=add_paths)
        return self._read_flat(db_path, add_paths=add_paths)

    @classmethod
    def from_string(cls, data: str, add_paths: bool = True) -> "mtdb":
        """Build an MTDB from the text of a `.mtdb` file.

        This is the stdin path -- `mtdb extract -d -` and anything else piping a
        database between tools."""
        db = cls()
        lines = [
            x.rstrip().split("\t")
            for x in data.splitlines()
            if not x.startswith("#") and x.rstrip()
        ]
        parsed = db._parse_rows(lines, "<stdin>", add_paths=add_paths)
        db.clear()
        db.update(parsed)
        db.index = None
        return db

    def _read_flat(self, db_path: str, add_paths: bool = True) -> Dict[str, list]:
        """Read a tab-delimited `.mtdb` interchange file."""
        if Path(db_path).stat().st_size == 0:
            return {x: [] for x in mtdb.columns}
        with open(db_path, "r") as raw:
            data = [
                x.rstrip().split("\t")
                for x in raw
                if not x.startswith("#") and x.rstrip()
            ]
        return self._parse_rows(data, db_path, add_paths=add_paths)

    def _parse_rows(
        self, data: "list[list[str]]", origin: str, add_paths: bool = True
    ) -> Dict[str, list]:
        """Turn split `.mtdb` fields into the column dict, validating arity."""
        df = defaultdict(list)
        columns = self.columns
        n_columns = len(columns)
        for line_no, entry in enumerate(data, 1):
            if len(entry) > n_columns:
                raise ValueError(
                    f"{origin} line {line_no}: {len(entry)} fields, expected at "
                    f"most {n_columns}. Columns are {', '.join(columns)}"
                )
            [df[c].append("") for c in columns]  # add a blank entry to each
            # column
            for i, d in enumerate(entry):
                df[columns[i]][-1] = d
            try:
                df["taxonomy"][-1] = self.read_tax(df["taxonomy"][-1])
            except json.decoder.JSONDecodeError:
                raise ValueError(
                    f"{origin} line {line_no}: malformed taxonomy "
                    f"{df['taxonomy'][-1]!r}"
                )
            df["taxonomy"][-1]["genus"] = df["genus"][-1]
            # stripped as the SQLite reader does, so a blank species reads the
            # same from either backend
            df["taxonomy"][-1]["species"] = (
                df["genus"][-1] + " " + df["species"][-1]
            ).strip()
            df["taxonomy"][-1]["strain"] = df["strain"][-1]
            # `0` is the canonical unpublished value; older files left it blank
            df["published"][-1] = mtdb_sql.normalize_published(df["published"][-1])

        if not add_paths:
            return df
        # read the data directories once: os.environ decodes the entire
        # environment on each access, which otherwise dominates load time and
        # makes it scale with the size of the user's shell environment
        env = mtdb_sql.read_path_env()
        # each path column is abbreviated independently on export, so each is
        # expanded independently here (as `mtdb_sql._resolve_paths` does)
        path_cols = (("fna", "MYCOFNA"), ("faa", "MYCOFAA"), ("gff3", "MYCOGFF3"))
        needs_env = [
            (i, col, var)
            for col, var in path_cols
            for i, ome in enumerate(df["ome"])
            if not df[col][i] or df[col][i] == ome + "." + col
        ]
        if not needs_env:
            return df
        if env is None:
            raise FileNotFoundError(
                "You are not connected to a primary MTDB. "
                + "Standalone databases need absolute paths"
            )
        for i, col, var in needs_env:
            df[col][i] = env[var] + df["ome"][i] + "." + col

        return df

    def _export_rows(self, paths: bool = False) -> "list[list[str]]":
        """Render this MTDB as the ordered field lists a `.mtdb` file holds.

        Row dicts are copied before the genome-level ranks are stripped from
        their taxonomy: `set_index` shares the taxonomy dict with the caller, so
        editing it in place would delete genus/species/strain out from under an
        MTDB that is still in use."""
        env = mtdb_sql.read_path_env()
        rows = []
        for ome, row in sorted(self.set_index("ome").items(), key=lambda x: x[0]):
            row = dict(row)
            if not paths and env is not None:
                for file_type, var in (
                    ("fna", "MYCOFNA"),
                    ("faa", "MYCOFAA"),
                    ("gff3", "MYCOGFF3"),
                ):
                    default = env[var] + ome + "." + file_type
                    if str(row.get(file_type) or "") == default:
                        row[file_type] = ""  # abbreviate when possible
            taxonomy = row.get("taxonomy")
            if isinstance(taxonomy, dict):
                taxonomy = {
                    k: v
                    for k, v in taxonomy.items()
                    if k not in {"species", "genus", "strain"}
                }
            row["taxonomy"] = json.dumps(taxonomy) if taxonomy else "{}"
            row["published"] = mtdb_sql.normalize_published(row.get("published"))
            rows.append(
                [ome]
                + [
                    "" if row.get(c) is None else str(row.get(c, ""))
                    for c in self.columns
                    if c != "ome"
                ]
            )
        return rows

    def df2db(
        self,
        db_path: Optional[str] = None,
        headers: bool = False,
        paths: bool = False,
    ) -> None:
        """Write this MTDB as a tab-delimited `.mtdb` interchange file.

        With no `db_path` the database is printed to stdout, which is what makes
        `mtdb extract | ...` composable. A file write is atomic."""
        rows = self._export_rows(paths=paths)
        header = "#" + "\t".join(self.columns)
        if db_path:
            with atomic_write(db_path) as out:
                if headers:
                    out.write(header + "\n")
                for row in rows:
                    out.write("\t".join(row) + "\n")
        else:
            if headers:
                print(header, flush=True)
            for row in rows:
                print("\t".join(row), flush=True)

    def to_sql(self, db_path: str) -> str:
        """Write this MTDB to a SQLite database, replacing it atomically."""
        return mtdb_sql.write_db(db_path, self.reset_index())

    def set_index(self, column: Optional[str] = "ome", inplace: bool = False) -> "mtdb":
        data, retry, error, df, columns = (
            {},
            bool(column),
            False,
            copy.copy(self),
            copy.copy(self.columns),
        )
        if not column:
            return df.reset_index()
        elif column not in self._index_columns:
            raise KeyError(f'MTDB index must be "assembly_acc"/"ome"')
        elif df.index and not df.keys():  # empty df
            return mtdb({}, index=column)
        elif not df.index:
            if not df["ome"]:
                return mtdb({}, index=column)
        while retry:
            try:
                columns.pop(columns.index(column))
            except (ValueError, IndexError):
                df = df.reset_index()  # will this actually reset the index
                columns.pop(columns.index(column))
            try:
                df[column]
            except KeyError:
                df = df.reset_index()
            if len(df[column]) == 0:
                return mtdb({}, index=column)
            if column in {
                "assembly_acc",
                "ome",
                "fna",
                "gff3",
                "faa",
            }:  # if it's unique
                for i, v in enumerate(df[column]):
                    data[v] = {}
                    for head in columns:
                        data[v][head] = df[head][i]
            else:
                for i, v in enumerate(df[column]):
                    if v not in data:
                        data[v] = []
                    data[v].append({})
                    for head in columns:
                        try:
                            data[v][-1][head] = df[head][i]
                        except KeyError:  # if an index exists
                            if error:
                                logger.error("invalid column")
                                return self
                            df = df.reset_index()
                            error = True
                            break

            retry = False
        return mtdb(data, column)

    def reset_index(self) -> "mtdb":
        df = copy.copy(self)
        if df.index:
            data = {x: [] for x in mtdb().columns}
            data[df.index] = list(df.keys())
            if df.index in {"assembly_acc", "ome", "biosample", "fna", "gff3", "faa"}:
                for key in df:
                    for otherCol in df[key]:
                        data[otherCol].append(df[key][otherCol])
            else:
                for key in df:
                    for v in df[key]:
                        for otherCol in v:
                            data[otherCol].append(v[otherCol])
            return mtdb(data, index=None)
        else:
            return df

    def append(self, info: Optional[Mapping[str, Any]] = None) -> "mtdb":
        """Return a new MTDB with `info` added as a row.

        `copy.copy` is shallow, so the column lists have to be rebuilt rather
        than appended to -- otherwise the returned MTDB shares its lists with
        this one and appending mutates both."""
        if info is None:
            info = {}
        index = self.index
        df = copy.copy(self).reset_index()
        info = {
            **info,
            **{k: None for k in set(self.columns).difference(set(info.keys()))},
        }
        df = mtdb({key: list(df[key]) + [info[key]] for key in self.columns})
        return df.set_index(index)

    @staticmethod
    def read_tax(
        taxonomy_string: Union[str, Mapping[str, Any], None]
    ) -> Dict[str, Any]:
        """Read taxonomy from an MTDB by converting the string into a dictionary"""
        tax_strs = [
            "superkingdom",
            "kingdom",
            "phylum",
            "subphylum",
            "class",
            "order",
            "family",
            "subfamily",
        ]
        if taxonomy_string:
            if isinstance(taxonomy_string, str):
                dict_string = taxonomy_string.replace("'", '"')
                try:
                    tax_dict = json.loads(dict_string)
                except TypeError:
                    tax_dict = {}
            else:
                tax_dict = taxonomy_string
            try:
                tax_dict = {
                    **tax_dict,
                    **{x: "" for x in tax_strs if x not in tax_dict},
                }
            except TypeError:  # inappropriate tax_dict in the column
                tax_dict = {x: "" for x in tax_strs}
            return tax_dict
        else:
            return {}

    @staticmethod
    def _reconcile_tax_dicts(
        genera: Iterable[str],
        tax_dicts: Mapping[str, Mapping[str, Any]],
        forbid: Iterable[str],
    ) -> Dict[str, Dict[str, Any]]:
        """Drop empty/forbidden taxonomy entries and backfill missing genera"""
        forbid = set(forbid)
        tax_dicts = {x: tax_dicts[x] for x in tax_dicts if tax_dicts[x]}
        for genus in tax_dicts:
            tax_dicts[genus] = {
                rank: name
                for rank, name in tax_dicts[genus].items()
                if rank not in forbid
            }
        for miss in set(genera).difference(tax_dicts.keys()):
            tax_dicts[miss] = {}
        return tax_dicts

    def prepare_tax_dicts(
        self, tax_dicts: Optional[Dict[str, Any]] = None
    ) -> "tuple[set, Dict[str, Any]]":
        """Identify the genera that do not have higher taxonomy ascribed to them"""
        if tax_dicts is None:
            tax_dicts = {}
        need_tax = set()
        for ome, entry in self.set_index("ome").items():
            if entry["genus"] in tax_dicts:
                continue
            tax_json = self.read_tax(entry["taxonomy"])
            if any(
                name
                for rank, name in tax_json.items()
                if rank not in {"genus", "species", "strain"}
            ):
                tax_dicts[entry["genus"]] = tax_json
            else:
                need_tax.add(entry["genus"])
        need_tax = need_tax.difference(tax_dicts.keys())
        return need_tax, tax_dicts

    def assimilate_tax(
        self,
        tax_dicts: Mapping[str, Mapping[str, Any]],
        forbid: Optional[Iterable[str]] = None,
    ) -> "tuple[mtdb, Dict[str, Any]]":
        """Assign the resolved taxonomy dictionaries to this MTDB's taxonomy column"""
        if forbid is None:
            forbid = self._forbidden_tax_ranks
        tax_dicts = self._reconcile_tax_dicts(set(self["genus"]), tax_dicts, forbid)
        for i, genus in enumerate(self["genus"]):
            self["taxonomy"][i] = tax_dicts[genus]
        return tax_dicts

    def infer_rank(self, lineage: str) -> str:
        """Identify the taxonomic rank associated with an inputted lineage of
        interest"""
        linlow = lineage.lower()
        for ome, row in self.items():
            for rank, name in row["taxonomy"].items():
                if isinstance(name, str) and name.lower() == linlow:
                    return rank

        raise KeyError(f"no entry for {lineage}")

    def extract_unique(
        self, allowed: int = 1, rank: str = "species", seed: Optional[int] = None
    ) -> "mtdb":
        """Extract unique rank from an MTDB.

        Genomes are sampled in a shuffled order, so `seed` is accepted to make a
        selection reproducible."""
        keys = list(self.keys())
        random.Random(seed).shuffle(keys)
        prep_db1 = mtdb().set_index("ome")
        if rank == "strain":
            found = set()
            for ome in keys:
                row = self[ome]
                name = row["taxonomy"]["species"] + " " + row["strain"]
                if name not in found:
                    prep_db1[ome] = row
                found.add(name)
        else:
            found = defaultdict(int)
            for ome in keys:
                row = self[ome]
                name = row["taxonomy"][rank]
                found[name] += 1
                if found[name] <= allowed:
                    prep_db1[ome] = row

        return prep_db1

    def extract_tax(self, lineages: Union[str, Iterable[str]]) -> "mtdb":
        """Extract specific taxonomic lineages of interest based on their rank"""
        if isinstance(lineages, str):
            lineages = [lineages]
        lineages = set(x.lower() for x in lineages)
        rank_dict = {k: self.infer_rank(k) for k in list(lineages)}
        ranks = list(set(rank_dict.values()))

        new_db = mtdb().set_index()
        for ome in self:
            for rank in ranks:
                try:
                    if self[ome]["taxonomy"][rank].lower() in lineages:
                        new_db[ome] = self[ome]
                except KeyError:  # invalid rank key for row
                    pass  # probably should standardize tax jsons period

        return new_db

    def extract_ome(self, omes: Iterable[str], column: str = "ome") -> "mtdb":
        """Extract a list of genome codes (omes) of interest"""
        omes = set(omes)  # hoisted: rebuilding this per row is quadratic
        new_db = mtdb().set_index(column)
        db = self.set_index(column)
        for i in db:
            if i in omes:
                new_db[i] = db[i]
        return new_db.set_index()

    def extract_source(self, source: str) -> "mtdb":
        """Extract an MTDB with genomes from a particular source"""
        return mtdb(
            {
                ome: row
                for ome, row in self.items()
                if row["source"].lower() == source.lower()
            },
            index="ome",
        )

    def extract_pub(self) -> "mtdb":
        """Extract only published and usable genomes; `0` (and blank, None,
        NaN, False) marks a genome use-restricted"""
        new_db = mtdb().set_index()
        for ome, row in self.items():
            if is_published(row["published"]):
                new_db[ome] = row
        return new_db


def load_omes(db_path: str, omes: Iterable[str], add_paths: bool = True) -> "mtdb":
    """Load only `omes` from the database at `db_path`.

    Against the SQLite backend this is an index seek per genome; against a
    `.mtdb` flat file the whole file still has to be parsed, so the result is
    the same either way and only the cost differs. This is the read that most
    Mycotools commands actually want -- they operate on the genomes behind a
    handful of accessions, not on the whole database."""
    db_path = format_path(db_path)
    omes = set(omes)
    if mtdb_sql.is_sqlite(db_path):
        return mtdb(mtdb_sql.select_omes(db_path, omes, add_paths=add_paths))
    return mtdb(db_path, add_paths=add_paths).set_index("ome").extract_ome(omes)


#: header names a downloader accepts as its accession column
_ACC_HEADERS = {"assembly_acc", "Assembly Accession"}

#: labels that, as the first value of a positionally-selected column, mark that
#: first line as a header naming the column rather than an accession
_POSITIONAL_HEADER_LABELS = {
    "acc", "accession", "accessions", "assembly", "assembly accession",
    "assembly_acc", "biosample", "biosamples", "portal", "portals", "run",
    "runs", "sra",
}


def _looks_like_mtdb(fields: "list[str]") -> bool:
    """A headerless `.mtdb` row: up to 14 fields, a JSON taxonomy in field 5."""
    return 4 < len(fields) <= len(mtdb.columns) and fields[4].startswith("{")


def read_accession_table(
    path: str, column: "Optional[str | int]" = None, source: Optional[str] = None
) -> "tuple[pd.DataFrame, str | int, str]":
    """Read a downloader's input file, inferring its layout from the first line.

    Returns (df, column, kind), where `column` names the accession column and
    `kind` is one of:

      - "mtdb":  an MTDB, with or without its `#ome...` header row (or a SQLite
                 database); columns carry the MTDB names, so the accession
                 column is `assembly_acc` rather than the leading `ome`
      - "table": a table whose header row names its columns
      - "list":  no header; positional columns (a plain accession list is the
                 single column 0)

    `column` overrides the accession column: an integer picks a column by
    position, a string by name. With `source`, input holding a `source` column
    is narrowed to that source's rows, so an MTDB mixing NCBI and JGI genomes
    can be handed to either downloader."""
    import csv
    import pandas as pd

    path = format_path(path)
    if mtdb_sql.is_sqlite(path):
        first = None
    else:
        first = []
        with open(path, "r") as raw:
            for line in raw:
                if line.strip():
                    first = line.rstrip("\n").split("\t")
                    break
    header = [h.lstrip("#").strip() for h in first] if first else []

    # text is read verbatim: every field a string, quotes kept, blanks as ""
    read = dict(sep="\t", dtype=str, keep_default_na=False, quoting=csv.QUOTE_NONE)
    has_header = bool(_ACC_HEADERS.intersection(header)) or (
        isinstance(column, str) and not column.isdigit() and column in header
    )
    if first is None:  # a SQLite database
        kind = "mtdb"
        df = mtdb(path, add_paths=False).reset_index()
        df["taxonomy"] = [
            json.dumps({k: v for k, v in t.items() if k not in {"genus", "species", "strain"}})
            for t in df["taxonomy"]
        ]
        df = pd.DataFrame({c: list(df[c]) for c in mtdb.columns})
    elif header and header[0] == "ome" and "assembly_acc" in header:
        kind = "mtdb"  # exported with --headers
        df = pd.read_csv(path, **read)
    elif _looks_like_mtdb(first):
        kind = "mtdb"  # exported without --headers; rows may omit trailing fields
        df = pd.read_csv(path, header=None, names=mtdb.columns, **read)
    elif has_header:
        kind = "table"
        df = pd.read_csv(path, **read)
    else:
        kind = "list"
        df = pd.read_csv(path, header=None, **read)
    df.columns = [c.lstrip("#").strip() if isinstance(c, str) else c for c in df.columns]
    if "assembly_acc" not in df.columns and "Assembly Accession" in df.columns:
        df = df.rename(columns={"Assembly Accession": "assembly_acc"})

    if column is not None and str(column).isdigit():
        index = int(column)
        if index >= len(df.columns):
            raise ValueError(
                f"column {index} requested, but {path} has {len(df.columns)} column(s)"
            )
        column = df.columns[index]
        # a header row that names no `assembly_acc` column is read as data;
        # drop it rather than pass its label on as an accession
        if kind == "list" and len(df) and (
            first[0].startswith("#")
            or str(df[column].iloc[0]).strip().lower() in _POSITIONAL_HEADER_LABELS
        ):
            df = df.iloc[1:].reset_index(drop=True)
    elif column is not None:
        if column not in df.columns:
            raise ValueError(
                f"no column {column!r} in {path}; columns are "
                + ", ".join(str(c) for c in df.columns)
            )
    elif "assembly_acc" in df.columns:
        column = "assembly_acc"
    elif len(df.columns) == 1:
        column = df.columns[0]
    else:
        raise ValueError(
            f"cannot tell which of the {len(df.columns)} columns in {path} holds "
            "accessions; give a header row with an `assembly_acc` column, or name "
            "the column with -c"
        )

    if source and "source" in df.columns:
        keep = df["source"].astype(str).str.lower() == source.lower()
        skipped = int((~keep).sum())
        if skipped:
            logger.info(f"Skipping {skipped} non-{source} genome(s) in {path}")
        df = df[keep].reset_index(drop=True)

    return df, column, kind


def db_stem(db_path: Optional[str]) -> str:
    """Basename of a database with its backend extension removed.

    Export filenames are built from this rather than from the primary's own
    filename, so they stay `.mtdb` interchange files whichever backend they were
    extracted from -- `20240101.mtdb` and `mtdb.db` give `20240101` and `mtdb`."""
    if not db_path:
        return "mtdb"
    name = Path(db_path).name
    for suffix in (".mtdb", ".db"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def omes_from_accessions(accs: Iterable[str]) -> "set[str]":
    """MTDB aliases are `<ome>_<acc>`, so the ome is the leading field."""
    return {acc[: acc.find("_")] for acc in accs if "_" in acc}


# An NCBI api key is sent to the API as the `Api-Key` HTTP header, and the
# `datasets` CLI additionally echoes its own argv -- api key included -- into
# `X-Datasets-Client-Cmd`. Go's net/http refuses to transmit a header value
# holding a control character, so a key carrying the newline it was pasted with
# fails every request before it ever leaves the machine, reporting either
# `invalid header field value for "Api-Key"` or the same for
# `"X-Datasets-Client-Cmd"` depending on which header it validated first.
_ILLEGAL_HEADER_CHARS = re.compile(r"[\x00-\x1f\x7f]")


def clean_api_key(api_key):
    """Remove characters that make an api key an illegal HTTP header value.

    Falsy keys pass through untouched so callers that distinguish `None` from
    `""` keep doing so."""
    if not api_key:
        return api_key
    cleaned = _ILLEGAL_HEADER_CHARS.sub("", str(api_key)).strip()
    if cleaned != api_key:
        logger.warning(
            "Removed whitespace/control characters from the NCBI api key; "
            "they are not transmissible as an HTTP header"
        )
    return cleaned


def clean_jgi_token(token):
    """Normalize a JGI Data Portal session token for use as a bearer credential.

    Accepts the token either bare or with the ``Bearer `` prefix it is copied
    with, and strips the surrounding whitespace and the control characters that
    would make it an illegal HTTP header value. Falsy tokens pass through
    untouched so callers that distinguish `None` from `""` keep doing so."""
    if not token:
        return token
    cleaned = _ILLEGAL_HEADER_CHARS.sub("", str(token)).strip()
    cleaned = re.sub(r"^[Bb]earer\s+", "", cleaned).strip()
    return cleaned


def get_login(ncbi, jgi):

    ncbi_api, jgi_token = None, None
    print(flush=True)
    if ncbi:
        ncbi_api = clean_api_key(
            getpass.getpass(prompt="NCBI api key (blank if none): ")
        )
    if jgi:
        jgi_token = clean_jgi_token(
            getpass.getpass(prompt="JGI session token (required): ")
        )
    print(flush=True)

    return ncbi_api, jgi_token


# Path to the UNENCRYPTED credential store (see store_login). Kept separate from
# the password-encrypted key (`~/.mycotools/mtdb_key`) so the two never collide.
PLAIN_LOGIN_PATH = "~/.mycotools/mtdb_credentials.json"


def store_login(
    ncbi_api,
    jgi_token,
    info_path=PLAIN_LOGIN_PATH,
    encrypted_path="~/.mycotools/mtdb_key",
):
    """Store NCBI/JGI credentials WITHOUT a MycotoolsDB password.

    Credentials are written as JSON with owner-only (0600) permissions. Unlike
    `encrypt_pw`, no password is set or required to read them back - trading
    encryption for convenience. Anyone able to read the file can read the JGI
    session token in the clear, so the file permissions are its only protection.
    """
    info_path = format_path(info_path)
    Path(info_path).parent.mkdir(parents=True, exist_ok=True)
    data = {
        "ncbi_api": ncbi_api or "",
        "jgi_token": clean_jgi_token(jgi_token) or "",
    }
    # create the file with restrictive permissions *before* writing the secret,
    # so the token is never briefly exposed with a broader umask
    fd = os.open(info_path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    # the mode above only applies on creation; tighten a pre-existing file
    # before the token is written to it
    os.fchmod(fd, 0o600)
    with os.fdopen(fd, "w") as out:
        json.dump(data, out)
    os.chmod(info_path, 0o600)
    logger.warning(
        "Stored credentials UNENCRYPTED at %s (permissions 600). Anyone able to "
        "read this file can read your JGI session token.",
        info_path,
    )
    # a password-encrypted key would otherwise take precedence in login_check;
    # remove it so the no-password store is the one that is actually used
    enc = Path(format_path(encrypted_path))
    if enc.is_file():
        enc.unlink()
        logger.info("Removed prior password-encrypted key %s", str(enc))


def read_plain_login(info_path=PLAIN_LOGIN_PATH):
    """Return (ncbi_api, jgi_token) from the unencrypted store written by
    `store_login`. Missing fields come back as empty strings."""
    with open(format_path(info_path), "r") as raw:
        data = json.load(raw)
    return (
        clean_api_key(data.get("ncbi_api", "")),
        clean_jgi_token(data.get("jgi_token", "")),
    )


def encrypt_pw(
    ncbi_api,
    jgi_token,
    info_path=format_path("~/.mycotools/mtdb_key"),
):
    salt = b"D9\x82\xbfSibW(\xb1q\xeb\xd1\x84\x118"
    from cryptography.fernet import Fernet
    from cryptography.hazmat.primitives import hashes
    from cryptography.hazmat.primitives.kdf.pbkdf2 import PBKDF2HMAC

    kdf = PBKDF2HMAC(
        algorithm=hashes.SHA256(),
        length=32,
        salt=salt,
        iterations=480000,
    )
    print(flush=True)
    hash_pwd, hash_check = True, False
    while hash_pwd != hash_check:
        if hash_pwd != True:
            logger.error("passwords do not match")
        hash_pwd = getpass.getpass(prompt="New MycotoolsDB login password: ")
        hash_check = getpass.getpass(prompt="Confirm password: ")

    key = base64.urlsafe_b64encode(kdf.derive(hash_pwd.encode("utf-8")))
    fernet = Fernet(key)
    out_data = (ncbi_api or "") + "\t" + (clean_jgi_token(jgi_token) or "")
    encrypt_data = fernet.encrypt(out_data.encode("utf-8"))
    with open(format_path(info_path), "wb") as out:
        out.write(encrypt_data)
    # keep credentials in exactly one place: drop any unencrypted store
    plain = Path(format_path(PLAIN_LOGIN_PATH))
    if plain.is_file():
        plain.unlink()
        logger.info("Removed unencrypted credential store %s", str(plain))


def login_check(info_path="~/.mycotools/mtdb_key", ncbi=True, jgi=True, encrypt=False):
    salt = b"D9\x82\xbfSibW(\xb1q\xeb\xd1\x84\x118"
    # Credential source precedence:
    #   1. password-encrypted key   (encrypt_pw)      - prompts for a password
    #   2. unencrypted store        (store_login)     - no password required
    #   3. interactive prompt       (get_login)        - not persisted
    if Path(format_path(info_path)).is_file():
        from cryptography.fernet import Fernet, InvalidToken
        from cryptography.hazmat.primitives.kdf.pbkdf2 import PBKDF2HMAC
        from cryptography.hazmat.primitives import hashes

        with open(format_path(info_path), "rb") as raw_file:
            data = raw_file.read()
        print(flush=True)
        interactive = sys.stdin.isatty()
        # a mistyped password is re-prompted interactively; piped stdin has
        # exactly one password to offer
        attempts = 3 if interactive else 1
        decrypted = None
        for attempt in range(attempts):
            if interactive:
                hash_pwd = getpass.getpass(
                    prompt="MTDB login password (stdin allowed): "
                )
            else:
                hash_pwd = sys.stdin.readline().rstrip()
            # a PBKDF2HMAC instance can only derive once
            kdf = PBKDF2HMAC(
                algorithm=hashes.SHA256(),
                length=32,
                salt=salt,
                iterations=480000,
            )
            key = base64.urlsafe_b64encode(kdf.derive(hash_pwd.encode("utf-8")))
            try:
                decrypted = Fernet(key).decrypt(data)
                break
            except InvalidToken:
                if attempt + 1 < attempts:
                    logger.error("Incorrect MycotoolsDB password, try again")
        if decrypted is None:
            logger.error(
                "Incorrect MycotoolsDB password. Rerun `mtdb manage -p` to reset "
                "stored credentials."
            )
            sys.exit(8)
        data = decrypted.decode("UTF-8").split("\t")
        if len(data) != 2:
            logger.error("BAD PASSWORD FILE. Delete ~/.mycotools/mtdb_key to reset.")
            sys.exit(8)
        ncbi_api = clean_api_key(data[0])
        jgi_token = clean_jgi_token(data[1].rstrip())
        return ncbi_api, jgi_token
    elif Path(format_path(PLAIN_LOGIN_PATH)).is_file():
        # unencrypted store written by store_login - no password required
        return read_plain_login(PLAIN_LOGIN_PATH)
    else:
        ncbi_api, jgi_token = get_login(ncbi, jgi)
        # CURRENTLY THE REST DOESNT WORK, SO SKIP FOR NOW
        return ncbi_api, jgi_token


# opens a `log` file path to read, searches for the `ome` code followed by a whitespace character, and edits the line with `edit`
def log_editor(log, ome, edit):

    try:
        with open(log, "r") as raw:
            data = raw.read()
    except FileNotFoundError:
        data = ""

    if re.search(ome + r"\s", data):
        new_data = re.sub(ome + r"\s.*", edit, data)
    else:
        data = data.rstrip()
        data += "\n"
        new_data = data + edit

    with open(log, "w") as towrite:
        towrite.write(new_data)


#: header of `log/restricted.tsv`, the ledger of genomes `mtdb manage -r` bars
RESTRICTED_HEADER = "#accession\tsource\treason"
_RESTRICTABLE_SOURCES = {"ncbi", "jgi"}


def restricted_key(acc, source):
    """Normalize an accession for restriction matching.

    An NCBI restriction bars the assembly, not one record of it: the version
    suffix is dropped and GenBank/RefSeq twins (GCA_/GCF_) are equated, so a
    new version or the paired record is still barred. MycoCosm portals are
    matched case-insensitively."""
    acc = str(acc).strip()
    if str(source).lower() == "ncbi":
        acc = re.sub(r"\.\d+$", "", acc.upper())
        return re.sub(r"^GCF_", "GCA_", acc)
    return acc.lower()


def _is_legacy_restriction(fields):
    """Whether a `failed.tsv` row was written by an older `mtdb manage -r`.

    Failures are always logged with four fields (code, source, version, date);
    restrictions were logged with three (accession, source, reason) or fewer.
    A three-field row ending in a YYYYmmdd date is a failure whose blank version
    an older `manage` collapsed away, not a restriction."""
    if len(fields) < 2 or fields[1].strip().lower() not in _RESTRICTABLE_SOURCES:
        return False
    if len(fields) >= 4:
        return False
    return not (len(fields) == 3 and re.fullmatch(r"\d{8}", fields[2].strip()))


def _read_restricted_file(path):
    restricted = {}
    if not Path(path).is_file():
        return restricted
    with open(path, "r") as raw:
        for line in raw:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            fields += [""] * (3 - len(fields))
            restricted[fields[0].strip()] = {
                "source": fields[1].strip().lower(),
                "reason": fields[2].strip(),
            }
    return restricted


def write_restricted(restricted, log_dir):
    """Write the restriction ledger (`{accession: {source, reason}}`)."""
    with atomic_write(str(Path(log_dir) / "restricted.tsv")) as out:
        out.write(RESTRICTED_HEADER + "\n")
        for acc in sorted(restricted):
            info = restricted[acc]
            out.write(f"{acc}\t{info['source']}\t{info.get('reason', '')}\n")


def migrate_restrictions(log_dir):
    """Move restrictions an older `mtdb manage -r` logged in `failed.tsv` into
    `restricted.tsv`, so resetting the failure ledger cannot discard them.
    Returns the number migrated."""
    failed_path = Path(log_dir) / "failed.tsv"
    if not failed_path.is_file():
        return 0
    with open(failed_path, "r") as raw:
        lines = raw.read().split("\n")
    keep, moved = [], {}
    for line in lines:
        fields = line.rstrip("\r").split("\t")
        if line.startswith("#") or not line.strip() or not _is_legacy_restriction(fields):
            keep.append(line)
            continue
        fields += [""] * (3 - len(fields))
        moved[fields[0].strip()] = {
            "source": fields[1].strip().lower(),
            "reason": fields[2].strip(),
        }
    if not moved:
        return 0
    restricted = _read_restricted_file(Path(log_dir) / "restricted.tsv")
    for acc, info in moved.items():
        restricted.setdefault(acc, info)
    write_restricted(restricted, log_dir)
    with atomic_write(str(failed_path)) as out:
        out.write("\n".join(keep))
    logger.info(
        "Moved %d restriction(s) from %s to %s",
        len(moved),
        failed_path,
        Path(log_dir) / "restricted.tsv",
    )
    return len(moved)


def read_restricted(log_dir):
    """Return the restriction ledger as `{accession: {source, reason}}`,
    migrating any restrictions still kept in `failed.tsv` first."""
    migrate_restrictions(log_dir)
    return _read_restricted_file(Path(log_dir) / "restricted.tsv")


def read_log(log, columns="", sep="\t"):

    log_dict = {}
    with open(log, "r") as raw:
        data = raw.read()
    dataLines = [x.split(sep) for x in data.split("\n")]

    if type(columns) is str:
        if dataLines[0][0].startswith("#"):
            dataLines[0][0] = re.sub(r"^\#+", "", dataLines[0][0])
        columns = [head for head in dataLines[0]]
        del dataLines[0]
    elif type(columns) is int:
        x = 0
        columns = [x + 1 for y in dataLines[0]]

    for line in dataLines:
        log_dict[line[0]] = {columns[x]: line[x] for x in range(1, len(line))}

    return log_dict


def primary_db(path="$MYCODB", verbose=True):
    """Acquire the path of the primary database.

    A SQLite `mtdb.db` in $MYCODB is the primary database when present;
    otherwise the newest dated `YYYYmmdd.mtdb` flat file is, which is what keeps
    databases predating the SQLite backend usable. Callers only ever see a path
    and pass it to `mtdb()`, which dispatches on the file's own format."""

    path = path.replace("$", "")
    try:
        full_path = os.environ[path]
    except KeyError:  # $MYCODB not initialized
        return None

    sql_path = format_path("$" + path + "/" + mtdb_sql.PRIMARY_DB_NAME)
    if Path(sql_path).is_file():
        return sql_path

    files = collect_files(full_path, "mtdb")
    basenames = [Path(x).name for x in files]
    dates = [x.replace(".mtdb", "") for x in basenames if re.search(r"^\d+\.mtdb$", x)]
    primary = "19991231"  # arbitrary primary for sorting
    for date in dates:
        try:
            dtDate = datetime.datetime.strptime(date, "%Y%m%d")
        except ValueError:  # a numeric name that is not a date, e.g. `1.mtdb`
            continue
        dtMast = datetime.datetime.strptime(primary, "%Y%m%d")
        if dtDate > dtMast:
            primary = date
    if primary == "19991231":  # if it is the arbitrary start
        if verbose:
            logger.warning("Primary MTDB not found in " + full_path)
        return None
    primary_path = format_path("$" + path + "/" + primary + ".mtdb")

    return primary_path


# imports database, converts into df
# returns database dataframe
def db2df(data, stdin=False):
    """Deprecated legacy Pandas implementation of MTDB import.

    Reading is delegated to the `mtdb` class so that a SQLite primary database,
    a `.mtdb` interchange file, and an in-memory MTDB all behave identically
    here; only the DataFrame conversion is still this function's own. The
    previous implementation parsed the file a second time with `pd.read_csv` and
    overwrote explicit `fna`/`faa`/`gff3` paths with $MYCO* defaults, silently
    relocating standalone genomes."""
    import pandas as pd

    if isinstance(data, mtdb):
        db = data.reset_index()
    elif stdin:
        db = mtdb.from_string(data)
    else:
        db = mtdb(format_path(data)).reset_index()

    db_df = pd.DataFrame({c: list(db[c]) for c in mtdb.columns})
    return db_df.fillna("")


def df2std(df):
    """
    Standardized organization of database columns. DEPRECATED pandas MTDB
    """
    # temporary check, will remove when all scripts account for new biosample column
    trans_df = df[mtdb.columns]
    return trans_df


# imports dataframe and organizes it in accord with the `std df` format
# exports as database file into `db_path`. If rescue is set to 1, save in home folder if output doesn't exist
# if rescue is set to 0, do not output database if output dir does not exit
def df2db(df, db_path, header=False, overwrite=False, std_col=True, rescue=True):
    """Deprecated output pandas MTDB implementation to file"""

    df = df.set_index("ome")
    df = df.sort_index()
    df = df.reset_index()

    if db_path != sys.stdout:
        db_path = format_path(db_path)
    elif overwrite:
        number = 0
        while Path(db_path).exists():
            number += 1
            db_path = str(Path(db_path)) + "_" + str(number)

    if std_col:
        df = df2std(df)

    while True:
        try:
            df.to_csv(db_path, sep="\t", index=None, header=header)
            break
        except FileNotFoundError:
            if rescue:
                logger.warning(
                    "Output directory does not exist. Attempting to save in home folder."
                )
                db_path = "~/" + Path(str(Path(db_path))).name
                df.to_csv(db_path, sep="\t", index=None)
                raise FileNotFoundError
                break
            else:
                logger.error("Output directory does not exist. Rescue not enabled.")
                raise FileNotFoundError
                break


def hit2taxonomy(
    taxid, rank="kingdom", lineage="fungi", skip=False, api=None
):
    """
    Takes a searchTerm string, queries NCBI via Entrez, obtains TaxIDs,
    if there are multiple hits return an error an query the TaxID for
    taxonomy to find a fungal hit. If there is a fungal hit, create a
    tax_dict and return it.
    tax_dict = { taxonomicRank: rankName }
    """

    tax_dict, count, sleep = {}, 0, False
    while True:
        try:
            tax_handle = Entrez.efetch(db="Taxonomy", id=taxid, retmode="xml")
            break
        except urllib.error.HTTPError as goon:
            count += 1
            if count == 5 and skip:
                logger.error("5 failed HTTP queries. Is NCBI down?")
                sys.exit(100)
            if 500 <= goon.code <= 599:
                time.sleep(1)
            sleep = True

    count = 0
    while True:
        try:
            records = Entrez.read(tax_handle, validate=False)
            break
        except Entrez.Parser.NotXMLError:
            time.sleep(1)
            count += 1
            if count == 5:
                logger.error("5 failed taxonomy queries. " + str(taxid))
                logger.debug("%s", tax_handle)
                for line in tax_handle:
                    logger.debug(line)
                if skip:
                    sys.exit(1)
                records = False
                break
            tax_handle = Entrez.efetch(db="Taxonomy", id=taxid, retmode="xml")
            if "latin-1" in str(tax_handle):
                count = 0

                logger.error("latin-1 encoding")
                for line in tax_handle:
                    logger.debug(line)
                time.sleep(30)
                Entrez.api_key = api
            sleep = True

    if records:
        if "LineageEx" in records[0]:
            lineages = records[0]["LineageEx"]
            for tax in lineages:
                if tax["Rank"].lower() == rank.lower():
                    tax_dict = {
                        str(x["Rank"]): str(x["ScientificName"]) for x in lineages
                    }
                    continue

    return tax_dict, sleep


def prepare_tax_dicts(df, tax_dicts=None):
    """Identify the genera that do not have higher taxonomy ascribed to them.

    Backwards-compatible dispatcher: MTDBs (and MTDB-shaped dicts) use
    ``mtdb.prepare_tax_dicts``; a deprecated pandas DataFrame uses the path
    below."""
    if tax_dicts is None:
        tax_dicts = {}
    # is the df of mtdb class or have a taxonomy column as a list?
    if isinstance(df, mtdb):
        return df.prepare_tax_dicts(tax_dicts)
    if isinstance(df["taxonomy"], list):
        return mtdb(df).prepare_tax_dicts(tax_dicts)
    # otherwise it is a pandas dataframe
    need_tax = set()
    df["taxonomy"] = df["taxonomy"].fillna({})
    for k, v in df.iterrows():
        if v["genus"] in tax_dicts:
            continue
        tax_json = read_tax(v["taxonomy"])
        if any(
            name
            for rank, name in tax_json.items()
            if rank not in {"genus", "species", "strain"}
        ):
            tax_dicts[v["genus"]] = tax_json
        else:
            need_tax.add(v["genus"])
    need_tax = set(need_tax).difference(set(tax_dicts.keys()))
    return need_tax, tax_dicts


def query_ncbi4taxonomy(genus, api_key, king, rank, count=0):
    """gather taxonomy from information present in the genus column
    and query NCBI using Entrez"""

    # acquire the TaxIDs related to the genus
    ids = []
    for attempt in range(5):
        try:
            search_term = str(genus) + " [GENUS]"
            handle = Entrez.esearch(db="Taxonomy", term=search_term)
            ids = Entrez.read(handle)["IdList"]
            break
        except:
            time.sleep(3)
            count = 0

    count += 1
    if not ids:
        logger.warning(f"{genus} TaxID acquisition failed")
        return None, count

    # for each taxID acquired, fetch the actual taxonomy information; the
    # first TaxID whose lineage falls in kingdom `king` is used, so each ID
    # must be fetched until one matches (a genus name can recur across
    # kingdoms)
    taxid = 0
    lineages = []
    for tax in ids:
        if not api_key and count >= 2:
            time.sleep(1)
            count = 0
        elif api_key and count >= 9:
            time.sleep(1)
            count = 0

        tax_lineages = []
        for attempt in range(5):
            try:
                handle = Entrez.efetch(db="Taxonomy", id=tax, remode="xml")
                records = Entrez.read(handle)
                if records:
                    tax_lineages = records[0]["LineageEx"]
                break
            except:
                time.sleep(3)
                tax_lineages = []
                count = 0
        count += 1

        if king:
            if any(
                lineage["Rank"].lower() == rank.lower()
                and lineage["ScientificName"].lower() == king.lower()
                for lineage in tax_lineages
            ):
                taxid, lineages = tax, tax_lineages
                if len(ids) > 1:
                    logger.warning("Multiple Tax IDs: " + str(ids))
                break
        elif tax_lineages:
            taxid, lineages = tax, tax_lineages
            break

    if taxid == 0:
        logger.warning(f"{genus} not recovered in {king}")
        return None, count

    # for each taxonomic classification, add it to the taxonomy dictionary string
    # append each taxonomy dictionary string to a list of dicts
    genus_tax = {}
    for tax in lineages:
        genus_tax[tax["Rank"].lower()] = tax["ScientificName"]

    return genus_tax, count


def gather_taxonomy(
    df, api_key=None, king="fungi", rank="kingdom", tax_dicts={}, output_path=None
):
    """Gather taxonomy for an MTDB or deprecated pd MTDB by querying NCBI's
    taxonomy hierarchy"""
    need_tax, tax_dicts = prepare_tax_dicts(df, tax_dicts)

    count = 0
    for genus in tqdm(sorted(need_tax), total=len(need_tax)):
        # if there is no api key, sleep for a second after 3 queries
        # if there is an api key, sleep for a second after 10 queries
        if not api_key and count >= 2:
            time.sleep(1)
            count = 0
        elif api_key and count >= 9:
            time.sleep(1)
            count = 0

        genus_tax, count = query_ncbi4taxonomy(genus, api_key, king, rank, count)
        if genus_tax:
            tax_dicts[genus] = genus_tax

    if output_path:
        with open(output_path + ".tmp", "w") as out:
            for genus, tax_dict in tax_dicts.items():
                out.write(f"{genus}\t{json.dumps(tax_dict)}\n")
        Path(f"{output_path}.tmp").rename(output_path)
    return tax_dicts


# read_tax is defined as mtdb.read_tax; expose it at module scope for the
# historical ``from mycotools.lib.dbtools import read_tax`` import.
read_tax = mtdb.read_tax


def parse_user_config(mtdb_config_file=format_path("~/.mycotools/config.json")):
    config_dir = format_path("~/.mycotools/")
    if not Path(config_dir).is_dir():
        Path(config_dir).mkdir()
        config_dir += "/"

    if Path(mtdb_config_file).is_file():
        config = read_json(mtdb_config_file)
    else:
        config = {"log": {}}
    return config


def mtdb_disconnect(mtdb_config_file=format_path("~/.mycotools/config.json")):
    user_config = parse_user_config(mtdb_config_file)
    user_config["active"] = False
    write_json(user_config, mtdb_config_file)


def mtdb_connect(
    user_config, mycodb_loc, mtdb_config_file=format_path("~/.mycotools/config.json")
):
    user_config["active"] = mycodb_loc
    write_json(user_config, mtdb_config_file)
    for var, env in user_config[user_config["active"]].items():
        os.environ[var] = env


def mtdb_initialize(
    mycodb_loc, mtdb_config_file=format_path("~/.mycotools/config.json"), init=False
):

    user_config = parse_user_config(mtdb_config_file)
    # to maintain legacy installs
    if "log" not in user_config:
        user_config["log"] = {}

    mtdb_config = read_json(mycodb_loc + "config/mtdb.json")
    dbtype = mtdb_config["branch"]
    logger.info("Establishing " + dbtype + " connection")

    if not Path(mycodb_loc + "mtdb/").is_dir() and not init:
        raise FileNotFoundError("invalid MycotoolsDB path")
    dPath = mycodb_loc + "data/"
    user_config[mycodb_loc] = {
        "MYCODB": mycodb_loc + "mtdb/",
        "MYCOFNA": dPath + "fna/",
        "MYCOFAA": dPath + "faa/",
        "MYCOGFF3": dPath + "gff3/",
    }

    login_time = datetime.datetime.now().strftime("%Y%m%d %H:%M:%S")
    if dbtype in user_config["log"]:
        user_config["log"][dbtype][mycodb_loc] = login_time
    else:
        user_config["log"][dbtype] = {mycodb_loc: login_time}

    mtdb_connect(user_config, mycodb_loc, mtdb_config_file)


interface = format_path("~/.mycotools/config.json")
if Path(interface).is_file():
    envs_info = read_json(interface)
    if envs_info["active"]:
        for var, env in envs_info[envs_info["active"]].items():
            os.environ[var] = env

# if not primary_db():
#    eprint('WARNING: Primary MycotoolsDB not connected; setup using `mtdb u/-i/-p/-f`', flush = True)
