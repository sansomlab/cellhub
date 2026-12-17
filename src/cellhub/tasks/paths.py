'''
paths.py
========

Locations of the code that is shipped with the cellhub package.

Code
====

'''

import sys
from pathlib import Path

__all__ = ["PYTHON", "SCRIPTS", "RSCRIPTS", "REPORTS"]

# The interpreter of the cellhub environment. It is used for all of the Python
# scripts so that they do not pick up the Python of a loaded module.
PYTHON = sys.executable

_PACKAGE = Path(__file__).resolve().parents[1]

SCRIPTS = str(_PACKAGE / "scripts")
RSCRIPTS = str(_PACKAGE / "R" / "scripts")
REPORTS = str(_PACKAGE / "reports")
