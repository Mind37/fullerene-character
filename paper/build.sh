#!/bin/sh
# Build the fullerene-character paper: draw and check the figure, then Markdown -> LaTeX -> PDF.
set -e
cd "$(dirname "$0")"
python3 make_figures.py
pandoc fullerene-character.md -s -o fullerene-character.tex
tectonic -X compile fullerene-character.tex
