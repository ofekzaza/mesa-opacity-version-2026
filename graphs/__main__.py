"""Entry point for ``uv run graphs ...`` from the repository root.

It runs ``graphs/code/main.py`` with the same arguments, so

    uv run graphs POR -m 60 -M base -l PMS

is the same as ``uv run graphs/code/main.py POR -m 60 -M base -l PMS``.
"""
import os
import runpy
import sys

CODE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "code")
MAIN = os.path.join(CODE, "main.py")

# Python puts this folder first on the import path; the plot modules import
# each other by bare name, so they need their own folder there instead.
sys.path[0] = CODE
sys.argv[0] = MAIN
runpy.run_path(MAIN, run_name="__main__")
