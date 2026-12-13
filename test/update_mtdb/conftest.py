#! /usr/bin/env python3
"""Shared setup for the offline `mtdb update` suite."""
import atexit
import os
import shutil
import tempfile

# Isolate HOME before the test module imports mycotools. Importing
# `mycotools.lib.dbtools` reads `~/.mycotools/config.json` and exports the
# linked database's MYCODB/MYCO* paths into os.environ, and `mtdb update`
# writes the link back there on --init -- neither may touch the developer's
# real configuration.
_TEST_HOME = tempfile.mkdtemp(prefix="mycotools-update-home-")
os.environ["HOME"] = _TEST_HOME
atexit.register(shutil.rmtree, _TEST_HOME, ignore_errors=True)
