#!/bin/bash

# kinda like `quarto render`, but in order

OUTPUT_DIR="../docs/"
TARGETS=(
  index.md
  installation.md

  tutorial-fmri-spm/index.md
  tutorial-fmri-spm/preparation.qmd
  tutorial-fmri-spm/model.qmd
  tutorial-fmri-spm/cvmanova.qmd
  tutorial-fmri-spm/pairwise.qmd
  tutorial-fmri-spm/cvcrossmanova.qmd

  tutorial-other/index.md
  tutorial-other/preparation.qmd

  reference.qmd
)


shopt -s dotglob    # include hidden files in `*`
shopt -s globstar   # enable `**`
shopt -s nullglob   # no matches expands to nothing
set -e              # abort immediately upon SIGINT


echo
echo "––– Deleting caches and output -––––––––––––––––––––––––––––––––––––––––"
echo

names=("${OUTPUT_DIR%/}"/* **/.quarto/ **/.jupyter_cache/)
printf "  %s\n" "${names[@]}"
read -p "delete? " -n 1 -r
echo
if [[ $REPLY =~ ^[Yy]$ ]]
then
  rm -r "${names[@]}"
fi


echo
echo "––– Rendering with Quarto ––––––––––––––––––––––––––––––––––––––––––––––"
echo

# "quarto render" command. This version runs the command in the uv environment defined by `pyproject.toml`, in which the MKernel Jupyter kernel is installed.
Q="uv run quarto render"

for T in ${TARGETS[@]}
do
  $Q "$T"
done

echo
echo "––– Transforming text to paths in SVGs –––––––––––––––––––––––––––––––––"
echo

for F in "${OUTPUT_DIR%/}"/**/*.svg
do
  echo "processing '$F'"
  inkscape --export-type=svg --export-overwrite --export-text-to-path "$F" \
    |& grep -E -v "WARNING|appmenu-gtk-module|^$" \
    || true
  echo
done


echo
echo "––– Done –––––––––––––––––––––––––––––––––––––––––––––––––––––––––––––––"
echo
echo "Check the output in '${OUTPUT_DIR}', then publish it with"
echo "  uv run quarto publish gh-pages --no-render"
echo
