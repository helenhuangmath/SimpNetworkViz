#!/usr/bin/env bash
# TF network figures per cell type with the snv command, on the example tables in data/
# (see docs/tutorial/tf_network.md). Run from anywhere:
#
#     bash examples/tf_network/run_tf_network.sh [output folder]
#
# Writes one sub-folder per section of the tutorial to examples/tf_network/results/cli/ (or the folder given).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
D=$HERE/data
OUT=${1:-$HERE/results/cli}
SNV=${SNV:-snv}
TF="$D/tf_importance.tsv --partners $D/tf_partners.tsv.gz"

echo "### 1. everything at once"
$SNV tfnet $TF --edges "$D/tf_edges.tsv.gz" --tfs Tox,Tcf7 --highlight "$D/known_tfs.tsv" -o "$OUT/all"

echo "### 2. the top-20 backbone"
$SNV tfnet $TF --figures backbone -o "$OUT/backbone"

echo "### 3. the top-50 backbone of four cell types"
$SNV tfnet $TF --figures backbone --top 50 \
    --block "Tex progenitor, Cl13" --block "Tex intermediate, Cl13" --block "Tex KLR, Cl13" --block "Tex terminal, Cl13" \
    -o "$OUT/backbone_tex"

echo "### 4. the TF by cell type heat map"
$SNV tfnet $TF --figures heatmap -o "$OUT/heatmap"

echo "### 5. rank plots with known regulators marked"
$SNV tfnet $TF --figures ranking --highlight "$D/known_tfs.tsv" -o "$OUT/ranking"

echo "### 6. one cell type in detail"
$SNV tfnet $TF --edges "$D/tf_edges.tsv.gz" --block Naive --figures bars,modules,cards --highlight "$D/known_tfs.tsv" -o "$OUT/naive"

echo "### 7. one TF in detail"
$SNV tfnet $TF --edges "$D/tf_edges.tsv.gz" --tfs Tox --block "Tex terminal, Cl13" --figures cards -o "$OUT/tox_card"

echo "### 8. TFs correlated with one TF"
$SNV tfnet $TF --tfs Tox --figures partners --top 15 -o "$OUT/tox_partners"
$SNV tfnet $TF --tfs Tcf7 --block Naive --figures partners --top 40 --highlight "$D/known_tfs.tsv" -o "$OUT/tcf7_partners"

echo "### 9. from an edge list alone"
$SNV tfnet --edges "$D/naive_edges.tsv.gz" -o "$OUT/from_edges"
