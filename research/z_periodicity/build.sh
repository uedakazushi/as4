#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
command -v latexmk >/dev/null || { echo 'latexmk is required.' >&2; exit 1; }
command -v lualatex >/dev/null || { echo 'LuaLaTeX is required.' >&2; exit 1; }
mkdir -p .build
for src in papers/as4_z_periodicity_ja.tex research/plan_ja.tex research/notes_ja.tex; do
  latexmk -lualatex -interaction=nonstopmode -halt-on-error -outdir=.build "$src"
  name=$(basename "$src" .tex)
  cp -- ".build/$name.pdf" "$(dirname -- "$src")/$name.pdf"
done
