# map

## Overview

`snv map` embeds every gene set of a library in two dimensions from gene-set similarity, divides the map into labelled regions, and saves it as a CSV. Build it once per library; `snv run`, `snv compare` and `snv markers` then draw their enriched pathways on the same coordinates with `--map`. See the [user guide](../user-guide.md#26-the-whole-library-view).

It needs the `map` extra: `pip install "simpnetworkviz[map]"` (umap-learn and scikit-learn).

For a single analysis you can skip this step: `snv run genes.txt --library ... --map-view umap` builds the map inside the run and saves it as `library_map_umap.csv`. Use `snv map` when several analyses should share one map, or to set the size limits, the neighbors or the region resolution.

## Examples of command-line usage

1. One map for a GMT file, then use it:

   ```bash
   snv map --gmt m5.go.bp.v2025.1.Mm.symbols.gmt -o gobp_map.csv
   snv run genes.txt --gmt m5.go.bp.v2025.1.Mm.symbols.gmt --map gobp_map.csv
   ```

2. One t-SNE and one UMAP map per MSigDB collection of a combined file:

   ```bash
   snv map --gmt msigdb.v2025.1.Hs.symbols.gmt --by-category -o msigdb_maps
   ```

## Command-line options

* `--library NAME`, `--gmt FILE`, `--msigdb COLLECTION`, `--species`

  The gene sets, as in [`run`](run.md#input). One of them is required.

* `-o, --output FILE`

  The map table. Default: `pathway_map.csv`. A PDF and an interactive HTML with the same stem are written next to it, and the folder is created if missing. With `--by-category` this is an output folder.

* `--method {auto,umap,tsne,both}`

  The embedding. `auto` uses UMAP when umap-learn is installed, otherwise t-SNE. `both` is only valid with `--by-category`, where `auto` and `both` give a t-SNE and a UMAP map per category.

* `--by-category`, `--categories FILE`, `--min-sets INT`

  One map per category: the MSigDB collection prefixes (HALLMARK, GOBP, KEGG, REACTOME ...), one per `--gmt` file when several are given, or the groups in a `pathway<TAB>category` file. Categories with fewer than `--min-sets` gene sets (default 20) are skipped.

* `--min-size INT`, `--max-size INT`

  Gene-set size limits. Defaults: 10 and 500.

* `--neighbors INT`, `--resolution FLOAT`, `--seed INT`, `--dpi INT`

  Neighbours for the embedding and the regions (default 15), region resolution (default 1.0; higher gives more, smaller regions), random seed (default 0) and PNG resolution (default 300).

* `--debug`

  Show the full Python traceback if the command fails.

## Output

`MAP.csv` (columns `method`, `pathway`, `x`, `y`, `set_size`, `cluster`, `cluster_label`), `MAP.pdf` and `MAP.html`. With `--by-category`: one `<category>_map_<method>.csv/.pdf/.html` per map, an index `category_maps.csv` and an overview `category_maps.pdf`.
