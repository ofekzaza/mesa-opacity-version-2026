#!/bin/bash
# plot.sh — make the plots.  Every argument goes straight to
# graphs/code/main.py, run through uv:
#
#     ./plot.sh POR -m 60 -M base -l PMS
#     ./plot.sh --help
#
# It works from any folder: it moves to the repository root first.
cd "$(dirname "$0")" || exit 1
exec uv run graphs/code/main.py "$@"
