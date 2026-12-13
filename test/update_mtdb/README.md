# `mtdb update` argument-scenario tests

Fast, offline tests for `mycotools/mtdb/update.py` (the `mtdb update` / `mtdb u`
subcommand). They exercise the layers a user drives through the command line,
and deliberately stop at the JGI/NCBI login boundary — **no credentials,
downloads, or genome assimilation.**

## Run

```bash
micromamba run -n mycotools pytest test/update_mtdb/ -v
```

(~3 s, 88 tests.)

`conftest.py` points `HOME` at a throwaway directory before `mycotools` is
imported: importing `mycotools.lib.dbtools` exports the linked database from
`~/.mycotools/config.json` into the environment, and `--init` writes the link
back there, so without it the suite would read and write your real MTDB link.

## What is covered

| Area | How | Examples |
| --- | --- | --- |
| Argument validation | `error_handle_args`, `determine_kingdom`, `parse_lineages` called directly (they raise; nothing logs in) | bad flag combos -> `ValueError` naming the flags; junk `--kingdom` -> `KeyError` |
| argparse CLI surface | `python -m mycotools.mtdb.update` subprocess (parser exits before the `datasets` check) | `--help`, unknown flag, non-int `--cpu`/`--resume` |
| Login-free helpers | driven with `test/ust.mtdb` + an in-code genus lineage filter | `gen_config`, `internal_redundancy_check` dereplication, genus-only `extract_constraint_lineages`, ledger/sidecar round-trips |
| `main()`/`init_db` orchestration | `main()` with `find_execs`, `gather_login`, `setup_logging`, and the update workers stubbed | every mode reaches its worker; `--init` into new/existing dirs and resumed inits; bad args exit 2 before anything runs; crashes are not masked as exit 0; MycoCosm login follows the persisted config |

## Regressions pinned

The orchestration tests lock in the fixes for the breakage introduced when
`control_flow()` was split into `main()` + helpers: `cli()`'s lost exit status,
the undefined `import_config`, the `<DIR>` vs `<DIR>/mycotoolsdb/` link
mismatch, the `--reference`/`--predb` undefined names, the off-by-one linked-DB
check on resume, and the `aquisition_date` typo.

## What is intentionally **not** covered

Anything past the login boundary: `ref_update`, `rogue_update`,
`taxonomy_update`, MycoCosm/NCBI downloads, Entrez taxonomy queries, and the
`datasets` utility. These need authenticated network access and would download
whole genomes.

## Notes for maintainers

- The validation helpers raise; `main()` logs the message and returns
  `USAGE_ERROR` (2, argparse's own usage status) before the `datasets` check,
  the banner, or any login.
- `--predb` alone fails as "no mode" rather than "--predb requires --init"
  because the first guard does not count `--predb` as a mode -- asserted
  (`predb-alone`) to lock in the current behavior.
