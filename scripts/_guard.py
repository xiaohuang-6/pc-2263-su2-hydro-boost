"""Refuse optimized Python execution (-O / PYTHONOPTIMIZE) with exit code 2."""
import os
import sys


def refuse_optimize() -> None:
    if sys.flags.optimize != 0 or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
        sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
        sys.exit(2)
