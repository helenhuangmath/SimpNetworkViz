# compare

## Overview

`snv compare` tests several conditions (contrasts, time points, treatments, gene modules) against the same gene sets and draws them in one pathway network. A pathway enters the network when it passes the FDR cutoff in at least one condition, and its node is a pie chart with one slice per condition. The background is explained in the [user guide](../user-guide.md#24-comparing-several-conditions).

## Examples of command-line usage

1. One file per condition, each given a name:

   ```bash
   snv compare KO=ko_degs.csv WT=wt_degs.csv Day7=day7_degs.csv --library Reactome_2022
   ```

2. One table with a gene group per column (header = group name):

   ```bash
   snv compare --groups gene_modules.csv --library MSigDB_Hallmark_2020
   ```

3. Preranked GSEA, when every file is a full ranked table:

   ```bash
   snv compare KO=ko_all_genes.csv WT=wt_all_genes.csv --method gsea --library MSigDB_Hallmark_2020 --fdr 0.25
   ```

## Command-line options

* `NAME=FILE ...`

  Two or more conditions. Each file is a gene list or a table with a log2FC or statistic column, as for [`run`](run.md#input). Without `NAME=`, the file name is used as the condition name.

* `--groups TABLE`

  A wide CSV, TSV or XLSX table with one gene group per column. Can be combined with `NAME=FILE` conditions.

* `--library NAME`, `--gmt FILE`, `--msigdb COLLECTION`, `--species`, `--background FILE`, `--method {ora,gsea}`, `--no-split`, `--min-size`, `--max-size`, `--permutations`

  The gene sets and the test, as in [`run`](run.md#input). With `--method gsea` every condition needs scores, and `--background` restricts each ranked list to the background genes.

* Network, gene-network and output options

  The same as in [`run`](run.md#options-controlling-the-pathway-network), including `--whole-library`, `--map`, `--map-view`, `--map-style`, `--formats` and `--debug`. `--color-by condition` colors the slices by condition.

## Output

The same files as [`snv run`](run.md#output-files), with these differences: `enrichment.csv` has a `condition` column; `enrichment_matrix.csv` is a pathway × condition table of signed −log10 FDR; `pathway_network_nodes.csv` has `fdr__<condition>` and `direction__<condition>` columns.
