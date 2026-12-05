# markers

## Overview

`snv markers` reads a single-cell marker table, takes the markers of each cell cluster as one condition, and draws the comparison network of [`snv compare`](compare.md): one pie slice per cluster. Marker tables from Seurat (`FindAllMarkers`) and scanpy (`sc.get.rank_genes_groups_df`) are recognized by their column names. See the [user guide](../user-guide.md#25-single-cell-marker-genes).

The test is over-representation analysis only; `--method gsea` is not available for marker lists.

## Examples of command-line usage

1. All clusters against Hallmark, on the whole-library view:

   ```bash
   snv markers markers.csv --library MSigDB_Hallmark_2020 --whole-library
   ```

2. Stricter markers, selected clusters:

   ```bash
   snv markers markers.csv --library KEGG_2021_Human --padj 0.01 --min-logfc 0.5 --top-genes 100 \
       --clusters "CD8 T,NK,B cells"
   ```

## Command-line options

* `MARKERS`

  Required. A table with cluster, gene, log fold-change and adjusted p-value columns.

* `--padj FLOAT`, `--min-logfc FLOAT`, `--top-genes INT`

  Keep markers with adjusted p-value at or below `--padj` (default 0.05) and |log2FC| of at least `--min-logfc` (default 0.25), at most `--top-genes` per cluster (default 200), ranked by the test score when the table has one.

* `--direction {up,down,both}`

  Which markers to keep. `up` (default) keeps positive markers. With `both`, up and down markers are tested separately.

* `--clusters LIST`

  Comma-separated cluster names to include. Default: all. A name that is not in the table is an error that lists the clusters found.

* Gene-set, network and output options

  As in [`run`](run.md#essential-command-line-options): `--library`, `--gmt`, `--msigdb`, `--species`, `--background`, `--whole-library`, `--map`, `--map-view`, `--map-style`, `--formats`, `--debug` and the others.

## Output

The same files as [`snv compare`](compare.md#output).
