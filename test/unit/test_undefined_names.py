#! /usr/bin/env python3
"""Static check: no undefined names anywhere in the package.

Runs pyflakes' undefined-name analysis (the class of bug that took down every
mode of `mtdb update` after `control_flow()` was split up, and ~40 more spots
across the CLI) over `mycotools/`. Most of the package is only exercised past a
JGI/NCBI login, so this is the one check that sees all of it.
"""
import ast
from pathlib import Path

from pyflakes import checker, messages

PACKAGE = Path(__file__).resolve().parents[2] / "mycotools"

_UNDEFINED = (messages.UndefinedName, messages.UndefinedLocal, messages.UndefinedExport)


def test_no_undefined_names():
    found = []
    for path in sorted(PACKAGE.rglob("*.py")):
        tree = ast.parse(path.read_text(), filename=str(path))
        for msg in checker.Checker(tree, filename=str(path)).messages:
            if isinstance(msg, _UNDEFINED):
                rel = path.relative_to(PACKAGE.parent).as_posix()
                found.append(f"{rel}:{msg.lineno}: {msg.message % msg.message_args}")
    assert not found, "undefined names:\n" + "\n".join(found)
