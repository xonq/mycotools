#! /usr/bin/env python3
"""Full-script tests for ``mycotools.mtdb.update`` user-argument scenarios.

Scope and rationale
--------------------
``mtdb.update`` orchestrates MycotoolsDB (MTDB) initialization/updating. The
heavy lifting (``ref_update``/``rogue_update``/``taxonomy_update``) depends on
authenticated JGI/NCBI access (Entrez, MycoCosm, ``datasets``) and downloads
whole genomes, so it is deliberately *not* exercised here. Instead these tests
cover the layers a user actually drives through command-line arguments, which
run before any login/network is touched:

  * Argument validation. ``main()`` validates through three pure helpers that
    raise rather than exit: ``error_handle_args`` (mutually-exclusive /
    required-flag guards), ``determine_kingdom`` and ``parse_lineages``.
  * The argparse CLI surface (``python -m mycotools.mtdb.update``): help,
    unknown flags, and type-checked options all exit at the parser, before the
    ``datasets`` dependency check or validation.
  * The login-free helper "modules" the script is built from, driven with the
    committed ``test/ust.mtdb`` fungal database and an in-code lineage filter:
    config generation, internal dereplication, genus-only lineage constraint
    extraction, and the ledger/sidecar parsers.
  * ``main()``/``init_db`` orchestration with the network stages stubbed out.
    Those currently crash on undefined names; each is a strict ``xfail``
    (``raises=`` the exact error) that turns XPASS once the bug is fixed,
    signalling that the marker should be dropped.

Run with::

    micromamba run -n mycotools pytest test/update_mtdb/ -v

All tests are quick (no downloads, no genome assimilation) and require no JGI or
NCBI credentials. ``conftest.py`` points ``HOME`` at a throwaway directory so the
real ``~/.mycotools/config.json`` is never read or written.
"""
import argparse
import json
import os
import sys
import subprocess
import tempfile
from pathlib import Path

import pandas as pd
import pytest

import mycotools.mtdb.update as u
from mycotools.lib import mtdb_sql
from mycotools.lib import dbtools
from mycotools.lib.dbtools import db2df, mtdb


# --------------------------------------------------------------------------- #
# Paths / fixtures
# --------------------------------------------------------------------------- #
REPO_ROOT = Path(__file__).resolve().parents[2]
UST_MTDB = REPO_ROOT / "test" / "ust.mtdb"


@pytest.fixture(autouse=True)
def offline_env(monkeypatch):
    """Force the login-free branches for every test.

    * Removing ``MYCODB`` makes ``primary_db()`` return ``None`` and keeps
      ``init_db`` out of the "already linked" config path.
    * ``MYCOFNA``/``MYCOFAA``/``MYCOGFF3`` are only ever string-concatenated by
      the pandas MTDB machinery (``pd2mtdb``/``db2df``); dummy prefixes satisfy
      them without any filesystem or network access.
    """
    monkeypatch.delenv("MYCODB", raising=False)
    monkeypatch.setenv("MYCOFNA", "/tmp/mtdb_test_fna/")
    monkeypatch.setenv("MYCOFAA", "/tmp/mtdb_test_faa/")
    monkeypatch.setenv("MYCOGFF3", "/tmp/mtdb_test_gff3/")


@pytest.fixture
def tmp_ledger_dir():
    with tempfile.TemporaryDirectory() as d:
        yield Path(d)


@pytest.fixture
def restore_environ():
    """Snapshot/restore os.environ for code that exports MYCO* directly
    (``init_db``/``mtdb_initialize`` bypass monkeypatch)."""
    saved = dict(os.environ)
    yield
    os.environ.clear()
    os.environ.update(saved)


# --------------------------------------------------------------------------- #
# argument validation: error_handle_args / determine_kingdom / parse_lineages
# --------------------------------------------------------------------------- #
# the attributes error_handle_args reads off the parsed argparse Namespace
_ARG_DEFAULTS = dict(
    init=None,
    update=False,
    reference=None,
    add=None,
    taxonomy=False,
    predb=None,
    nonpublished=False,
    mycocosm=False,
    lineage=None,
    rank=None,
)


def _args(**overrides):
    kwargs = dict(_ARG_DEFAULTS)
    kwargs.update(overrides)
    return argparse.Namespace(**kwargs)


# Each case is a documented "user argument scenario" -> the ValueError message
# fragment that names the offending flag(s).
VALIDATION_CASES = [
    # id                              overrides                                      message
    ("no-mode", dict(), "must be specified"),
    # --predb is NOT counted as a standalone mode by the first guard, so
    # `--predb X` on its own fails as "no mode", not "--predb requires --init".
    ("predb-alone", dict(predb="/tmp/p.tsv"), "must be specified"),
    ("reference-without-init", dict(reference=str(UST_MTDB)), "--reference requires"),
    ("lineage-without-rank", dict(init="/tmp/x", lineage="Ceraceosorus"), "--lineage requires --rank"),
    (
        "lineage-without-init",
        dict(update=True, lineage="Ceraceosorus", rank="genus"),
        "--lineage requires --init",
    ),
    # --predb without --init, but with another mode set so we pass the first guard
    ("predb-without-init", dict(update=True, predb="/tmp/p.tsv"), "--predb requires --init"),
    (
        "predb-with-lineage",
        dict(init="/tmp/x", predb="/tmp/p.tsv", lineage="Foo", rank="genus"),
        "--predb and --lineage are incompatible",
    ),
    (
        "reference-plus-add",
        dict(init="/tmp/x", reference=str(UST_MTDB), add="/tmp/a.mtdb"),
        "--add and --reference are incompatible",
    ),
    (
        "reference-plus-predb",
        dict(init="/tmp/x", reference=str(UST_MTDB), predb="/tmp/p.tsv"),
        "--reference and --predb are incompatible",
    ),
    # persistent options are fixed at initialization; `mtdb configure` edits them
    (
        "nonpublished-without-init",
        dict(update=True, nonpublished=True),
        "mtdb configure --nonpublished",
    ),
    ("mycocosm-without-init", dict(update=True, mycocosm=True), "mtdb configure --jgi"),
]


@pytest.mark.parametrize(
    "overrides,message",
    [pytest.param(o, m, id=i) for (i, o, m) in VALIDATION_CASES],
)
def test_error_handle_args_rejects_bad_combinations(overrides, message):
    """Bad argument combinations are rejected before any login/network."""
    with pytest.raises(ValueError, match=message):
        u.error_handle_args(_args(**overrides))


@pytest.mark.parametrize(
    "overrides",
    [
        pytest.param(dict(update=True), id="update"),
        pytest.param(dict(init="/tmp/x"), id="init"),
        pytest.param(dict(taxonomy=True), id="taxonomy"),
        pytest.param(dict(add="/tmp/a.mtdb"), id="add"),
        pytest.param(dict(init="/tmp/x", reference=str(UST_MTDB)), id="init-reference"),
        pytest.param(dict(init="/tmp/x", predb="/tmp/p.tsv"), id="init-predb"),
        pytest.param(dict(init="/tmp/x", lineage="Foo", rank="genus"), id="init-lineage"),
        pytest.param(dict(init="/tmp/x", nonpublished=True, mycocosm=True), id="init-persistent"),
    ],
)
def test_error_handle_args_accepts_valid_combinations(overrides):
    assert u.error_handle_args(_args(**overrides)) is None


@pytest.mark.parametrize(
    "kingdom,expected",
    [
        ("f", "fungi"),
        ("a", "animals"),
        ("b", "bacteria"),
        ("p", "plants"),
        ("r", "archaea"),
        ("fungi", "fungi"),
        ("animals", "animals"),
        ("bacteria", "bacteria"),
        ("plants", "plants"),
        ("archaea", "archaea"),
        ("FUNGI", "fungi"),
        ("F", "fungi"),
    ],
)
def test_determine_kingdom_accepts_valid_kingdoms(kingdom, expected):
    """Abbreviations and full names, any case, resolve to the full name."""
    assert u.determine_kingdom(kingdom) == expected


@pytest.mark.parametrize("kingdom", ["xyz", "fungee", "protist", ""])
def test_determine_kingdom_rejects_invalid_kingdoms(kingdom):
    with pytest.raises(KeyError, match="invalid --kingdom"):
        u.determine_kingdom(kingdom)


def test_parse_lineages_without_lineage_is_unconstrained():
    assert u.parse_lineages(None, None) == {}


def test_parse_lineages_length_mismatch():
    with pytest.raises(ValueError, match="same length"):
        u.parse_lineages("A,B", "genus")


def test_parse_lineages_invalid_rank():
    with pytest.raises(KeyError, match="accepted ranks"):
        u.parse_lineages("Foo", "badrank")


# --------------------------------------------------------------------------- #
# argparse CLI surface (subprocess -> real parser in main())
# --------------------------------------------------------------------------- #
def _cli(*args, timeout=60):
    """Run `python -m mycotools.mtdb.update <args>` offline (stdin closed)."""
    return subprocess.run(
        [sys.executable, "-m", "mycotools.mtdb.update", *args],
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=timeout,
    )


def test_cli_help_exits_zero():
    res = _cli("--help")
    assert res.returncode == 0
    assert "usage" in res.stdout.lower()
    # a couple of real options should be advertised
    assert "--init" in res.stdout
    assert "--lineage" in res.stdout


def test_cli_unknown_flag_is_rejected():
    res = _cli("--definitely-not-a-flag")
    assert res.returncode == 2  # argparse usage error


@pytest.mark.parametrize("bad", [("--cpu", "notanint"), ("--resume", "notadate")])
def test_cli_type_checked_options_reject_bad_values(bad):
    """--cpu and --resume are ``type=int``; non-integers fail at the parser."""
    res = _cli(*bad)
    assert res.returncode == 2


# --------------------------------------------------------------------------- #
# --lineage/-l and --rank/-rk  (worked through `-l Galerina -rk genus`)
# --------------------------------------------------------------------------- #
def test_lineage_rank_short_flags_are_accepted_by_the_parser():
    """`-l Galerina -rk genus` parses; the run only stops later, at the
    --lineage-requires---init guard (or a missing `datasets`), not at argparse.
    Both are status 2, so the message tells them apart."""
    res = _cli("-l", "Galerina", "-rk", "genus")
    assert "unrecognized arguments" not in res.stderr
    assert "expected one argument" not in res.stderr
    assert "usage:" not in res.stderr


def test_lineage_rank_flags_are_advertised():
    # collapse the wrapping argparse applies to the usage line
    help_text = " ".join(_cli("--help").stdout.split())
    assert "-l LINEAGE" in help_text and "--lineage" in help_text
    assert "-rk RANK" in help_text and "--rank" in help_text


def test_galerina_genus_normalizes_to_rank2lineages():
    """`-l Galerina -rk genus` becomes {'genus': ['galerina']} -- keyed by rank,
    lowercased, and carried into the MTDB config as `lineage_constraints`."""
    rank2lineages = u.parse_lineages("Galerina", "genus")
    assert rank2lineages == {"genus": ["galerina"]}
    cfg = u.gen_config(rank2lineages=rank2lineages)
    assert cfg["lineage_constraints"] == {"genus": ["galerina"]}


@pytest.mark.parametrize("lineage", ["Galerina", "galerina", "GALERINA"])
@pytest.mark.parametrize("rank", ["genus", "Genus", "GENUS"])
def test_galerina_genus_is_case_insensitive(lineage, rank):
    assert u.parse_lineages(lineage, rank) == {
        "genus": ["galerina"]
    }


def test_lineage_and_rank_correspond_positionally():
    """-l and -rk are positionally paired, and same-rank constraints collapse
    into one sorted list."""
    assert u.parse_lineages("Galerina,Agaricales", "genus,order") == {
        "genus": ["galerina"],
        "order": ["agaricales"],
    }
    assert u.parse_lineages("Galerina,Amanita", "genus,genus") == {
        "genus": ["amanita", "galerina"]
    }


@pytest.mark.parametrize(
    "overrides,message",
    [
        pytest.param(
            dict(init="/tmp/x", lineage="Galerina"),
            "--lineage requires --rank",
            id="galerina-no-rank",
        ),
        pytest.param(
            dict(update=True, lineage="Galerina", rank="genus"),
            "--lineage requires --init",
            id="galerina-no-init",
        ),
    ],
)
def test_galerina_argument_validation(overrides, message):
    """-l/-rk must be accompanied by each other and by --init."""
    with pytest.raises(ValueError, match=message):
        u.error_handle_args(_args(**overrides))


def test_galerina_rank_length_mismatch():
    with pytest.raises(ValueError, match="same length"):
        u.parse_lineages("Galerina", "phylum,genus")


def test_galerina_unpermitted_rank():
    """`species` is not a permitted rank."""
    with pytest.raises(KeyError, match="accepted ranks"):
        u.parse_lineages("Galerina", "species")


def _df_with_galerina():
    """ust.mtdb is Ustilaginomycotina-only, so graft Galerina rows onto it to
    give a `-l Galerina` constraint something to select."""
    df = db2df(str(UST_MTDB))
    template = df.iloc[0].copy()
    rows = []
    for ome, species in (("galmar1", "marginata"), ("galpum1", "pumila")):
        row = template.copy()
        row["ome"], row["genus"], row["species"] = ome, "Galerina", species
        rows.append(row)
    return pd.concat([df, pd.DataFrame(rows)], ignore_index=True)


def test_galerina_genus_constraint_filters_a_database():
    """End to end for `-l Galerina -rk genus`: the lowercased constraint
    parse_lineages produces is re-capitalized by extract_constraint_lineages and
    selects exactly the Galerina rows, without an Entrez query."""
    rank2lineages = u.parse_lineages("Galerina", "genus")
    df = _df_with_galerina()

    tax_dicts, filtered = u.extract_constraint_lineages(
        df, None, "fungi", rank2lineages, {}, "/tmp/unused.tsv"
    )

    assert set(filtered["ome"]) == {"galmar1", "galpum1"}
    assert set(filtered["genus"]) == {"Galerina"}
    assert tax_dicts == {}  # genus-only -> returned before gather_taxonomy


def test_absent_genus_constraint_yields_an_empty_database():
    """A genus with no representatives filters to nothing rather than erroring."""
    rank2lineages = u.parse_lineages("Galerina", "genus")
    _, filtered = u.extract_constraint_lineages(
        db2df(str(UST_MTDB)), None, "fungi", rank2lineages, {}, "/tmp/unused.tsv"
    )
    assert len(filtered) == 0


# --------------------------------------------------------------------------- #
# Login-free helper "modules"
# --------------------------------------------------------------------------- #
def test_gen_config_shape_and_values():
    cfg = u.gen_config(
        branch="fungi",
        nonpublished="yes",
        jgi=True,
        rank2lineages={"genus": ["ceraceosorus"]},
    )
    assert cfg == {
        "branch": "fungi",
        "nonpublished": "yes",
        "jgi": True,
        "lineage_constraints": {"genus": ["ceraceosorus"]},
    }


def test_ust_mtdb_loads():
    """Sanity: the reference test database loads into the expected shape."""
    df = db2df(str(UST_MTDB))
    assert len(df) == 42
    assert set(df["source"]) == {"jgi", "ncbi"}
    assert "assembly_acc" in df.columns


def test_internal_redundancy_check_noop_on_clean_db():
    """ust.mtdb has no redundant assembly accessions -> nothing is dropped."""
    df = db2df(str(UST_MTDB))
    out = u.internal_redundancy_check(df)
    assert isinstance(out, pd.DataFrame)
    assert set(out["ome"]) == set(df["ome"])


def test_internal_redundancy_check_keeps_highest_ncbi_version():
    """Two versions of the same NCBI assembly base collapse to the higher one."""
    df = db2df(str(UST_MTDB))
    template = df[df["source"] == "ncbi"].iloc[0].copy()

    lo = template.copy()
    lo["ome"], lo["assembly_acc"] = "dupomelo", "GCA_999999999.1"
    hi = template.copy()
    hi["ome"], hi["assembly_acc"] = "dupomehi", "GCA_999999999.2"

    df_dup = pd.concat([df, pd.DataFrame([lo, hi])], ignore_index=True)
    out = u.internal_redundancy_check(df_dup)
    kept = set(out["ome"])

    assert "dupomehi" in kept  # higher version retained
    assert "dupomelo" not in kept  # lower version dereplicated
    assert len(out) == len(df) + 1  # exactly one of the two added rows kept


def test_extract_constraint_lineages_genus_only_is_offline():
    """A genus-only constraint filters purely on the 'genus' column and returns
    before any Entrez taxonomy query (ncbi_api=None would otherwise be used for
    a network call)."""
    df = db2df(str(UST_MTDB))
    tax_dicts, filtered = u.extract_constraint_lineages(
        df.copy(), None, "fungi", {"genus": ["ceraceosorus"]}, {}, "/tmp/unused.tsv"
    )
    assert set(filtered["genus"]) == {"Ceraceosorus"}
    assert 0 < len(filtered) < len(df)
    # nothing was queried, so no taxonomy dict was accumulated
    assert tax_dicts == {}


# --- ledger / sidecar parsers (round-trips) -------------------------------- #
def test_read_ledger_skips_comments_and_blanks(tmp_ledger_dir):
    p = tmp_ledger_dir / "ledger.txt"
    p.write_text("# a comment\n\nline1\n   \nline2\n")
    assert u._read_ledger(str(p)) == ["line1", "line2"]


def test_read_ledger_missing_file_is_empty(tmp_ledger_dir):
    assert u._read_ledger(str(tmp_ledger_dir / "nope.txt")) == []


def test_forbid_omes_round_trip(tmp_ledger_dir):
    p = str(tmp_ledger_dir / "relics.txt")
    u.write_forbid_omes({"acaing1", "antflo1"}, p)
    assert u.acq_forbid_omes(p) == {"acaing1", "antflo1"}
    # a second write unions rather than overwrites
    u.write_forbid_omes({"cerbom1"}, p)
    assert u.acq_forbid_omes(p) == {"acaing1", "antflo1", "cerbom1"}


def test_parse_failed_creates_header_then_round_trips(tmp_ledger_dir):
    p = str(tmp_ledger_dir / "failed.tsv")
    assert u.parse_failed(file_path=p) == {}  # creates the header file
    u.add_failed("acaing1", "jgi", "1.0", "20260101", p)
    assert u.parse_failed(file_path=p) == {
        "acaing1": {"source": "jgi", "version": "1.0", "attempt_date": "20260101"}
    }


def test_jgi2ncbi_round_trip(tmp_ledger_dir):
    p = str(tmp_ledger_dir / "jgi2ncbi.tsv")
    assert u.parse_jgi2ncbi(p) == {}
    u.add_jgi2ncbi({"acain1": "GCA_000417875.1"}, file_path=p)
    assert u.parse_jgi2ncbi(p) == {"acain1": "GCA_000417875.1"}


def test_true_ncbi_round_trip(tmp_ledger_dir):
    p = str(tmp_ledger_dir / "supported_ncbi.tsv")
    assert u.parse_true_ncbi(p) == set()
    u.add_true_ncbi({"GCA_1", "GCA_2"}, file_path=p)
    assert u.parse_true_ncbi(p) == {"GCA_1", "GCA_2"}


def test_parse_dups(tmp_ledger_dir):
    p = str(tmp_ledger_dir / "duplicates.tsv")
    p_path = Path(p)
    p_path.write_text("# header comment\ndupcode\tA\tB\tC\n")
    assert u.parse_dups(p) == {"dupcode": ["A", "B", "C"]}


# --------------------------------------------------------------------------- #
# main()/init_db orchestration
# --------------------------------------------------------------------------- #
# Each test drives one `mtdb update` mode through main() with every network
# stage (login, `datasets`, the update/curation workers) stubbed, so only the
# orchestration glue runs. These pin the regressions from splitting the old
# `control_flow()` into main() + helpers (undefined names, the mycotoolsdb/
# path mix-ups, the lost exit status).
class _Reached(Exception):
    """Raised by a stub to prove main() got as far as calling it."""


def _make_linked_db(root, branch="fungi"):
    """Lay out an initialized, empty MTDB at ``root`` (``<dir>/mycotoolsdb/``)
    and return the env a linked database exports."""
    for sub in ("config", "mtdb", "log", "data/fna", "data/faa", "data/gff3"):
        (root / sub).mkdir(parents=True, exist_ok=True)
    (root / "config" / "mtdb.json").write_text(
        json.dumps(u.gen_config(branch=branch))
    )
    mtdb().to_sql(str(root / "mtdb" / mtdb_sql.PRIMARY_DB_NAME))
    return {
        "MYCODB": f"{root}/mtdb/",
        "MYCOFNA": f"{root}/data/fna/",
        "MYCOFAA": f"{root}/data/faa/",
        "MYCOGFF3": f"{root}/data/gff3/",
    }


@pytest.fixture
def user_config_file():
    """The ``~/.mycotools/config.json`` ``mtdb_initialize`` writes the link to.

    Its path is bound when dbtools is imported (the session's throwaway HOME),
    so restore it afterwards: a link left behind would be picked up by every
    later test's subprocess."""
    path = Path(dbtools.interface)
    saved = path.read_bytes() if path.is_file() else None
    yield path
    if saved is None:
        path.unlink(missing_ok=True)
    else:
        path.write_bytes(saved)


@pytest.fixture
def offline_main(monkeypatch, tmp_path, restore_environ, user_config_file):
    """Run ``u.main()`` with ``argv`` and the network/login boundary stubbed."""
    monkeypatch.chdir(tmp_path)  # init_db's prep_output(cd=True) changes cwd
    # main() reconfigures the root logger, which would detach pytest's caplog
    monkeypatch.setattr(u, "setup_logging", lambda *a, **k: None)
    monkeypatch.setattr(u, "find_execs", lambda *a, **k: None)
    monkeypatch.setattr(u, "gather_login", lambda *a, **k: ("dummy_ncbi_api", None))

    def _run(*argv):
        monkeypatch.setattr(sys, "argv", ["mtdb update", *argv])
        return u.main()

    return _run


def test_cli_exits_with_mains_return_code(monkeypatch):
    monkeypatch.setattr(u, "main", lambda: 3)
    with pytest.raises(SystemExit) as exc:
        u.cli()
    assert exc.value.code == 3


def test_update_loads_the_linked_config(offline_main, monkeypatch, tmp_path):
    """`mtdb update -u` on a linked MTDB reaches rogue_update with its config."""
    os.environ.update(_make_linked_db(tmp_path / "mycotoolsdb", branch="plants"))
    seen = {}

    def _rogue_update(db, update_path, date, rerun, jgi_token, config, *a, **k):
        seen["config"] = config
        return None, None  # "No new data acquired"

    monkeypatch.setattr(u, "rogue_update", _rogue_update)
    assert offline_main("-u") == 0
    assert seen["config"]["branch"] == "plants"


def test_init_into_an_existing_directory_links_it(
    offline_main, monkeypatch, tmp_path, user_config_file
):
    """The documented `mtdb update --init <DIR>` with an existing <DIR>."""
    monkeypatch.setattr(u, "rogue_update", lambda *a, **k: (None, None))
    assert offline_main("-i", str(tmp_path)) == 0
    user_config = json.loads(user_config_file.read_text())
    assert user_config["active"] == f"{tmp_path}/mycotoolsdb/"


def test_init_into_a_new_directory_links_it(
    offline_main, monkeypatch, tmp_path, user_config_file
):
    """A not-yet-existing <DIR> is used as the MTDB root directly."""
    monkeypatch.setattr(u, "rogue_update", lambda *a, **k: (None, None))
    assert offline_main("-i", str(tmp_path / "new")) == 0
    user_config = json.loads(user_config_file.read_text())
    assert user_config["active"] == f"{tmp_path}/new/"
    assert (tmp_path / "new" / "mtdb" / mtdb_sql.PRIMARY_DB_NAME).is_file()


def test_init_with_reference_reaches_ref_update(offline_main, monkeypatch, tmp_path):
    monkeypatch.setattr(
        u, "ref_update", lambda ref_db, *a, **k: (_ for _ in ()).throw(_Reached(ref_db))
    )
    with pytest.raises(_Reached) as hit:
        offline_main("-i", str(tmp_path / "new"), "-r", str(UST_MTDB))
    assert len(hit.value.args[0]["ome"]) == 42


def test_init_with_predb_reaches_predb2mtdb(offline_main, monkeypatch, tmp_path):
    predb = tmp_path / "predb.tsv"
    predb.write_text("")
    monkeypatch.setattr(u, "read_predb", lambda path: {})

    def _predb2mtdb(predb, refdb, wrk_dir, *a, cpus=1, **k):
        raise _Reached(wrk_dir, cpus)

    monkeypatch.setattr(u, "predb2mtdb", _predb2mtdb)
    with pytest.raises(_Reached) as hit:
        offline_main("-i", str(tmp_path / "new"), "-p", str(predb), "--cpu", "3")
    wrk_dir, cpus = hit.value.args
    assert wrk_dir.startswith(f"{tmp_path}/new/log/") and cpus == 3


def test_cpu_defaults_to_all_cpus(offline_main, monkeypatch, tmp_path):
    """Without --cpu, curation uses every available CPU."""
    predb = tmp_path / "predb.tsv"
    predb.write_text("")
    monkeypatch.setattr(u, "read_predb", lambda path: {})

    def _predb2mtdb(predb, refdb, wrk_dir, *a, cpus=1, **k):
        raise _Reached(cpus)

    monkeypatch.setattr(u, "predb2mtdb", _predb2mtdb)
    with pytest.raises(_Reached) as hit:
        offline_main("-i", str(tmp_path / "new"), "-p", str(predb))
    assert hit.value.args[0] == (os.cpu_count() or 1)


def test_init_db_resumes_the_linked_database(monkeypatch, tmp_path, restore_environ):
    """Resuming an interrupted `--init` (which links the MTDB before the
    download finishes) must reuse the on-disk config, not refuse the run."""
    monkeypatch.chdir(tmp_path)
    os.environ.update(_make_linked_db(tmp_path / "mycotoolsdb", branch="animals"))
    root = u.resolve_init_root(str(tmp_path))
    assert root == f"{tmp_path}/mycotoolsdb/"
    # "fungi" is the CLI default; the persisted "animals" must win on resume
    _, update_path, config = u.init_db(root, "20260101", "fungi", False, False, {})
    assert config["branch"] == "animals"
    assert update_path == f"{tmp_path}/mycotoolsdb/log/20260101/"


def test_init_db_ignores_a_stale_link(monkeypatch, tmp_path, restore_environ):
    """A link left pointing at a deleted MTDB must not block initializing a new
    one -- previously `$MYCODB/..` never collapsed for a missing directory, so
    the in-place comparison could not match and every `--init` exited 175."""
    monkeypatch.chdir(tmp_path)
    os.environ["MYCODB"] = f"{tmp_path}/gone/mycotoolsdb/mtdb/"
    root = u.resolve_init_root(str(tmp_path / "new"))
    _, update_path, _ = u.init_db(root, "20260101", "fungi", False, False, {})
    assert update_path == f"{tmp_path}/new/log/20260101/"


def test_init_db_refuses_a_different_linked_database(
    monkeypatch, tmp_path, restore_environ, caplog
):
    """An existing linked MTDB still blocks initializing elsewhere, and the
    error names it."""
    monkeypatch.chdir(tmp_path)
    linked = tmp_path / "linked" / "mycotoolsdb"
    os.environ.update(_make_linked_db(linked))
    root = u.resolve_init_root(str(tmp_path / "new"))
    with pytest.raises(SystemExit) as exc:
        u.init_db(root, "20260101", "fungi", False, False, {})
    assert exc.value.code == 175
    assert str(linked) in caplog.text
    assert not (tmp_path / "new").exists()


def test_add_stamps_the_acquisition_date(monkeypatch, tmp_path, restore_environ):
    os.environ.update(_make_linked_db(tmp_path / "mycotoolsdb"))
    add = db2df(str(UST_MTDB)).head(2)
    for col, ext in (("fna", "fna"), ("faa", "faa"), ("gff3", "gff3")):
        paths = []
        for ome in add["ome"]:
            path = tmp_path / f"{ome}.{ext}"
            path.write_text("")
            paths.append(str(path))
        add[col] = paths
    add_mtdb = mtdb.pd2mtdb(add)

    def _gather_taxonomy(db, *a, **k):
        raise _Reached(db)

    monkeypatch.setattr(u, "gather_taxonomy", _gather_taxonomy)
    with pytest.raises(_Reached) as hit:
        u.add2mtdb(add_mtdb, "20260101", "dummy_ncbi_api", "fungi", "kingdom")
    assert list(hit.value.args[0]["acquisition_date"]) == ["20260101", "20260101"]


def test_main_rejects_bad_arguments_before_anything_runs(offline_main, monkeypatch):
    """Invalid combinations return the single usage status (argparse's 2)
    before the `datasets` check, the banner, or any login."""

    def _boom(*a, **k):
        raise AssertionError("ran past argument validation")

    monkeypatch.setattr(u, "find_execs", _boom)
    monkeypatch.setattr(u, "gather_login", _boom)
    assert u.USAGE_ERROR == 2
    assert offline_main("-l", "Galerina", "-rk", "genus") == u.USAGE_ERROR  # no --init
    assert offline_main("-u", "-k", "xyz") == u.USAGE_ERROR  # bad --kingdom
    assert offline_main("-i", "/tmp/x", "-l", "A,B", "-rk", "genus") == u.USAGE_ERROR


def test_main_does_not_mask_a_crash_as_success(offline_main, monkeypatch, tmp_path):
    """outro() runs in a `finally`; it must not sys.exit(0) over an error."""
    os.environ.update(_make_linked_db(tmp_path / "mycotoolsdb"))

    def _crash(*a, **k):
        raise RuntimeError("worker failed")

    monkeypatch.setattr(u, "rogue_update", _crash)
    with pytest.raises(RuntimeError, match="worker failed"):
        offline_main("-u")


@pytest.mark.parametrize("jgi", [True, False])
def test_update_requests_mycocosm_login_per_the_config(
    offline_main, monkeypatch, tmp_path, jgi
):
    """--mycocosm is barred after --init, so an update takes the MycoCosm
    opt-in from the persisted config."""
    root = tmp_path / "mycotoolsdb"
    os.environ.update(_make_linked_db(root))
    config = json.loads((root / "config" / "mtdb.json").read_text())
    config["jgi"] = jgi
    (root / "config" / "mtdb.json").write_text(json.dumps(config))
    asked = []

    def _gather_login(want_jgi, jgi_token=None):
        asked.append(want_jgi)
        return "dummy_ncbi_api", None

    monkeypatch.setattr(u, "gather_login", _gather_login)
    monkeypatch.setattr(u, "rogue_update", lambda *a, **k: (None, None))
    assert offline_main("-u") == 0
    assert asked == [jgi]


def test_update_without_a_linked_database_says_so(offline_main):
    with pytest.raises(FileNotFoundError, match="MTDB not linked"):
        offline_main("-u")


def test_resolve_init_root(tmp_path):
    """An existing dir gets mycotoolsdb/; a new path is the root; an existing
    MTDB root is reused, so resuming lands where the first attempt did."""
    assert u.resolve_init_root(str(tmp_path)) == f"{tmp_path}/mycotoolsdb/"
    assert u.resolve_init_root(str(tmp_path / "new")) == f"{tmp_path}/new/"
    _make_linked_db(tmp_path / "new")
    assert u.resolve_init_root(str(tmp_path / "new")) == f"{tmp_path}/new/"


def test_init_resumes_in_an_originally_new_directory(
    offline_main, monkeypatch, tmp_path, user_config_file
):
    """`-i <DIR>` twice, where <DIR> did not exist the first time: the second
    run reuses <DIR> rather than nesting a fresh <DIR>/mycotoolsdb/."""
    monkeypatch.setattr(u, "rogue_update", lambda *a, **k: (None, None))
    assert offline_main("-i", str(tmp_path / "new"), "-k", "plants") == 0
    seen = {}

    def _rogue_update(db, update_path, date, rerun, jgi_token, config, *a, **k):
        seen["config"] = config
        return None, None

    monkeypatch.setattr(u, "rogue_update", _rogue_update)
    # the first run linked it, exactly as an interrupted initialization would
    assert offline_main("-i", str(tmp_path / "new")) == 0
    assert not (tmp_path / "new" / "mycotoolsdb").exists()
    assert seen["config"]["branch"] == "plants"  # persisted, not the default


# --------------------------------------------------------------------------- #
# MycoCosm / NCBI overlap
# --------------------------------------------------------------------------- #
def test_prep_jgi_cols_tolerates_missing_publications():
    """MycoCosm leaves `publication(s)` blank for unpublished genomes. Under
    pandas>=3 `astype(str)` keeps those as NaN, which crashed on `.replace`."""
    df = pd.DataFrame(
        {
            "name": ["Aspergillus niger ATCC1015 v4.0", "Amanita sp."],
            "portal": ["Aspni7", "Amasp1"],
            "publication(s)": ['"""Pub"""', float("nan")],
        }
    )
    out = u.prep_jgi_cols(df, "name").set_index("portal")
    assert out.at["Amasp1", "publication(s)"] == ""
    assert out.at["Aspni7", "publication(s)"] == "Pub"
    assert out.at["Aspni7", "genus"] == "Aspergillus"
    assert out.at["Aspni7", "strain"] == "ATCC1015"
    assert out.at["Aspni7", "version"] == 4.0


def test_exec_rm_overlap_returns_remaining_then_overlap():
    """Callers unpack (ncbi_df, overlap); the swapped order kept the
    JGI-redundant NCBI genomes and discarded the NCBI-unique ones."""
    ncbi = pd.DataFrame({"assembly_acc": ["GCA_1.1", "GCA_2.1", "GCA_3.1"]})
    ncbi = ncbi.set_index("assembly_acc", drop=False)
    remaining, overlap = u.exec_rm_overlap(ncbi, ["GCA_2.1", "GCA_absent.1"])
    assert list(remaining["assembly_acc"]) == ["GCA_1.1", "GCA_3.1"]
    assert list(overlap["assembly_acc"]) == ["GCA_2.1"]


# --------------------------------------------------------------------------- #
# restriction ledger (`mtdb manage -r`)
# --------------------------------------------------------------------------- #
def test_failed_rerun_keeps_restrictions(tmp_ledger_dir):
    """`--failed` resets failed.tsv; restrictions an older `manage -r` logged
    there are moved to restricted.tsv first, so they survive the reset. A
    3-field row ending in a date is a collapsed failure, not a restriction."""
    failed = tmp_ledger_dir / "failed.tsv"
    failed.write_text(
        "#code\tsource\tversion\tattempt_date\n"
        "GCA_5.1\tncbi\t20230101\t20240101\n"
        "GCA_1.1\tncbi\tuse-restricted\n"
        "AcaIng1\tjgi\n"
        "GCA_9.1\tncbi\t20240101"
    )
    barred = u.load_restrictions(str(tmp_ledger_dir))
    assert barred == {"ncbi": {"GCA_1"}, "jgi": {"acaing1"}}
    assert failed.read_text().split("\n")[1:] == [
        "GCA_5.1\tncbi\t20230101\t20240101",
        "GCA_9.1\tncbi\t20240101",
    ]
    assert u.parse_failed(file_path=str(failed), rerun=True) == {}
    assert u.load_restrictions(str(tmp_ledger_dir)) == barred


def test_restriction_without_a_reason_still_excludes(tmp_ledger_dir):
    """A blank REASON bars the genome; NCBI matching ignores the version and
    equates GCA_/GCF_ twins, MycoCosm matching ignores case."""
    dbtools.write_restricted(
        {
            "GCF_000417875.1": {"source": "ncbi", "reason": ""},
            "AcaIng1": {"source": "jgi", "reason": ""},
        },
        str(tmp_ledger_dir),
    )
    barred = u.load_restrictions(str(tmp_ledger_dir))
    ncbi = pd.DataFrame({"assembly_acc": ["GCA_000417875.2", "GCA_1.1"]})
    assert list(u.drop_restricted(ncbi, "assembly_acc", "ncbi", barred)["assembly_acc"]) == ["GCA_1.1"]
    jgi = pd.DataFrame({"portal": ["acaing1", "Other1"]})
    assert list(u.drop_restricted(jgi, "portal", "jgi", barred)["portal"]) == ["Other1"]


# --------------------------------------------------------------------------- #
# --save / db2primary / re-initialization
# --------------------------------------------------------------------------- #
def _genomes_with_files(tmp_path, n=2):
    """`n` UST genomes whose data files exist under `tmp_path/raw`."""
    raw = tmp_path / "raw"
    raw.mkdir()
    add = db2df(str(UST_MTDB)).head(n)
    for col in ("fna", "faa", "gff3"):
        paths = []
        for ome in add["ome"]:
            path = raw / f"{ome}.{col}"
            path.write_text("")
            paths.append(str(path))
        add[col] = paths
    return mtdb.pd2mtdb(add)


def test_save_writes_only_the_new_genomes_with_full_paths(
    offline_main, monkeypatch, tmp_path
):
    """`-u --save` hands `-a` the acquired genomes alone: the full database
    would make `-a` copy every existing genome onto itself."""
    root = tmp_path / "mycotoolsdb"
    os.environ.update(_make_linked_db(root))
    full = mtdb(str(UST_MTDB))
    update = _genomes_with_files(tmp_path)
    monkeypatch.setattr(u, "rogue_update", lambda *a, **k: (full, update))
    assert offline_main("-u", "--save") == 0
    (saved,) = root.glob("log/*/*.mtdb")
    saved_db = mtdb(str(saved)).set_index("ome")
    assert set(saved_db) == set(update["ome"])
    for ome, row in saved_db.items():
        assert row["fna"] == str(tmp_path / "raw" / f"{ome}.fna")


def test_db2primary_does_not_copy_a_genome_onto_itself(tmp_path, restore_environ):
    os.environ.update(_make_linked_db(tmp_path / "mycotoolsdb"))
    add = db2df(str(UST_MTDB)).head(1)
    for col, var in (("fna", "MYCOFNA"), ("faa", "MYCOFAA"), ("gff3", "MYCOGFF3")):
        path = Path(os.environ[var]) / f"{add['ome'][0]}.{col}"
        path.write_text(">x\n")
        add[col] = [str(path)]
    new_db, _ = u.db2primary(mtdb.pd2mtdb(add), mtdb(), save=True)
    assert list(new_db["ome"]) == list(add["ome"])
    assert (Path(os.environ["MYCOFNA"]) / f"{add['ome'][0]}.fna").read_text() == ">x\n"


def test_init_db_rerun_continues_from_the_existing_primary(
    monkeypatch, tmp_path, restore_environ
):
    """Rerunning `--init` on a populated root must update it, not start from
    an empty database (which reacquires and renames every genome)."""
    monkeypatch.chdir(tmp_path)
    root = tmp_path / "mycotoolsdb"
    os.environ.update(_make_linked_db(root))
    mtdb(str(UST_MTDB)).to_sql(str(root / "mtdb" / mtdb_sql.PRIMARY_DB_NAME))
    orig_db, _, _ = u.init_db(f"{root}/", "20260101", "fungi", False, False, {})
    assert len(orig_db) == 42


def test_init_db_does_not_shadow_a_legacy_flat_primary(
    monkeypatch, tmp_path, restore_environ
):
    monkeypatch.chdir(tmp_path)
    root = tmp_path / "mycotoolsdb"
    os.environ.update(_make_linked_db(root))
    (root / "mtdb" / mtdb_sql.PRIMARY_DB_NAME).unlink()
    (root / "mtdb" / "20240101.mtdb").write_text(UST_MTDB.read_text())
    orig_db, _, _ = u.init_db(f"{root}/", "20260101", "fungi", False, False, {})
    assert len(orig_db) == 42
    assert not (root / "mtdb" / mtdb_sql.PRIMARY_DB_NAME).exists()


def test_prep_predb_opts_references_an_mtdb(monkeypatch, tmp_path):
    """gen_omes indexes the reference by accession, which a DataFrame cannot."""
    monkeypatch.setattr(u, "read_predb", lambda path: {})
    seen = {}

    def _predb2mtdb(predb, refdb, *a, **k):
        seen["refdb"] = refdb
        return mtdb(), []

    monkeypatch.setattr(u, "predb2mtdb", _predb2mtdb)
    u.prep_predb_opts("x.tsv", db2df(str(UST_MTDB)), str(tmp_path) + "/", 1, False)
    assert isinstance(seen["refdb"], mtdb)
    assert "GCF_000417875.1" in seen["refdb"].set_index("assembly_acc")
