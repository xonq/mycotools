# mycotools unit-test scaffold

Offline, quick unit tests for the mycotools scripts. No JGI/NCBI login, no
downloads, no genome assimilation — every test exercises argument handling,
argparse surfaces, or login-free helper functions.

## Run

```bash
micromamba run -n mycotools pytest test/unit/ -q          # this scaffold
micromamba run -n mycotools pytest test/ -q               # scaffold + update_mtdb suite
```

(~9 s.)

## Layout

| File | What it is |
| --- | --- |
| `conftest.py` | Shared fixtures: `offline_env` (autouse; strips `MYCODB`, sets dummy `MYCO*` prefixes), path fixtures (`ust_mtdb`, `reference_mtdb`, `repo_root`, `test_data_dir`), and a `run_cli` subprocess helper. |
| `test_cli_smoke.py` | Data-driven **import** + **`--help` doesn't crash** checks for every entry-point script. The backbone: one parametrized case per script. |
| `test_undefined_names.py` | Static pyflakes check: no undefined names anywhere in `mycotools/` (most of the package only runs past a JGI/NCBI login, so this is the one check that sees all of it). Needs `pyflakes` (in the `test` extra). |
| `test_rename.py`, `test_acc2.py`, `test_seq_gff.py`, `test_phylo_tree.py`, `test_cluster_fasta.py`, `test_gtf2gff3.py` | Regression tests for CLI paths that crashed on undefined names (and the bugs behind them): user-supplied rename characters, `mtdb accession gff -g/-o/-c`, `gbk --split`, minus-strand `seq gff` flanks, `phylo tree` without `-o`, iterative mmseqs direction switches, GTF transcript lines. External tools (mmseqs) are stubbed. |
| `test_kontools.py`, `test_mtdb_sql.py`, `test_read_accession_table.py`, `test_published.py`, `test_login_store.py` | Library behavior: `format_path` absolutization, SQLite MTDB reads equal to `.mtdb` reads, downloader input inference from (headerless) MTDBs, `published` normalization of use-restricted genomes, and the no-password credential store. |
| `test_download_jgi.py`, `test_download_ncbi_assemblies.py`, `test_download_sra.py`, `test_datasets_reports.py`, `test_mycocosm_table.py` | Download paths with the network stubbed: JGI mitochondrial-vs-genome file selection, retrying dropped NCBI transfers, SRA `--split-3` layout detection, `datasets` API-key hygiene and chunking, and rejecting MycoCosm-table error pages. |
| `test_lib_biotools.py` | A concrete, worked example of deeper unit tests (pure `fa2dict`/`dict2fa` parsers) — the pattern to copy for real logic. |
| `_template.py` | Copy to `test_<script>.py` and fill in the TODOs to grow a per-script suite. Not collected (leading underscore). |

The fuller, fully-implemented example lives one level up in
[`test/update_mtdb/`](../update_mtdb/) — argument-validation exit codes, CLI
parsing, and login-free helpers driven by `test/ust.mtdb`.

## How to extend a script

1. `cp test/unit/_template.py test/unit/test_<script>.py`
2. Point the import at the module, fill in the `--help` module name.
3. Add argument-validation tests (assert on `SystemExit.code` for bad flag
   combinations) and unit tests for the module's login-free helpers.
4. Use `ust_mtdb` / `reference_mtdb` fixtures for data; constrain heavier paths
   with a lineage or a tiny `.mtdb` to stay fast.

## Currently broken scripts (xfailed, not hidden)

`test_cli_smoke.py` marks modules listed in `KNOWN_BROKEN` as `xfail` so the
suite stays green while documenting the breakage; fixing one turns its test
**XPASS**, signalling that the entry should be dropped. The list is currently
empty.

## Isolation

`conftest.py` points `HOME` at a throwaway directory at import time. Importing
`mycotools.lib.dbtools` exports the active database from
`~/.mycotools/config.json` into `MYCODB`/`MYCO*`, overriding anything a test
sets, so without this the CLI tests resolve your real primary MTDB.

`test_entry_point_modules_match_pyproject` fails if a new `[project.scripts]`
entry is added without a scaffold entry, keeping the list from drifting.
