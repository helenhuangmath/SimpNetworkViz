# tfnet

## Overview

`snv tfnet` draws transcription-factor (TF) network figures, one panel per cell type. A full TF network of several hundred TFs and their targets cannot be read as one map, so the command draws summaries of it instead: the top TFs of each cell type on a circle (the backbone), a TF by cell type heat map, rank plots, bar panels, module maps and one-TF cards.

It does not infer the network. The input is a table you already have, from any method: one row per TF and cell type with a score, and optionally the TF pairs and the TF-to-target links. See the [tutorial](../tutorial/tf_network.md) for a worked example and [File formats](../fileformats.md#tf-network-tables) for the columns.

## Examples of command-line usage

1. All figures from the three tables:

   ```bash
   snv tfnet tf_importance.tsv --partners tf_partners.tsv.gz --edges tf_edges.tsv.gz -o tf_network
   ```

2. Only the backbone and the heat map, for two cell types, with 30 TFs per circle:

   ```bash
   snv tfnet tf_importance.tsv --partners tf_partners.tsv.gz --figures backbone,heatmap --top 30 \
       --block "Naive" --block "Tex terminal, Cl13"
   ```

3. Cards for chosen TFs, and known regulators marked in blue:

   ```bash
   snv tfnet tf_importance.tsv --partners tf_partners.tsv.gz --edges tf_edges.tsv.gz \
       --tfs Tox,Tcf7 --highlight known_tfs.tsv
   ```

4. From a TF-to-target edge list alone. The TF table and the partner table are derived from it and written next to the figures:

   ```bash
   snv tfnet --edges regulons.tsv --score-label "Targets (n)"
   ```

5. Search for the TFs correlated with one TF. This writes the list (`tf_partners_of_Tox.tsv`), the network with Tox in the center, and the interactive viewer (`tf_partners_viewer.html`) opened on Tox:

   ```bash
   snv tfnet tf_importance.tsv --partners tf_partners.tsv.gz --tfs Tox --figures partners
   ```

## Command-line options

* `TF_TABLE`

  One row per TF and cell type. Needs the columns `tf` and `importance`; `block` names the cell type. Leave the table out to derive it from `--edges`.

* `--partners FILE`

  One row per TF pair (`tf_a`, `tf_b`): the grey lines and the arrows of the backbone, the left column of the cards, and the search for the TFs correlated with a TF of `--tfs`. Without it the backbone shows the nodes only.

* `--edges FILE`

  One row per TF-to-target link (`tf`, `target`, and `beta` or `effect`). Needed for the cards.

* `-o DIR`, `--outdir DIR`

  Output folder. Default: `tf_network`.

* `--top INT`

  TFs per cell type in the backbone and the bar panels, the number of TFs in the heat map, and the partners shown around a TF of `--tfs`. Default: 20. Above 25, the circles are drawn two per row with the names along the radius.

* `--block NAME`

  A cell type to draw. Repeat the option for several; they are drawn in the order given. Default: all, in the order of the TF table. A name that is not in the table is an error that lists the names found.

* `--tfs LIST`

  Comma-separated TFs to look at one by one. Each gets a card for every cell type where it is in the TF table (needs `--edges`), and a search for the TFs correlated with it (needs `--partners`): the list as a table, and a network with the TF in the center and its partners around it, one panel per cell type. Case is ignored in the search.

* `--highlight FILE`

  TFs to mark in blue in the backbone, the rank plots, the module maps and the partner networks: one TF per line, or `cell type<TAB>TF` per line to mark different TFs in each cell type.

* `--figures LIST`

  Comma-separated subset of `backbone`, `heatmap`, `ranking`, `bars`, `modules`, `cards`, `partners`. Default: all. `partners` writes the interactive viewer, and the list and network of every TF of `--tfs`.

* `--formats LIST`

  Comma-separated: `pdf`, `png`, `svg`. Default: `pdf,png`.

* `--score COLUMN`, `--score-label TEXT`

  The column of the TF table that ranks the TFs (default `importance`) and its axis label (default `Importance (-log10 P)`).

* `--min-shared INT`, `--min-fold FLOAT`, `--fdr FLOAT`

  Used only when the tables are derived from `--edges`: two TFs collaborate when they share at least `--min-shared` targets (default 3), at least `--min-fold` times the number expected by chance (default 2), with a Benjamini-Hochberg q below `--fdr` (default 0.05).

* `--dpi INT`

  PNG resolution. Default: 300.

## Output

| File | Content |
|---|---|
| `tf_backbone_top20` | The top 20 TFs of every cell type on a circle, grouped by module. |
| `tf_heatmap_top20` | TF by cell type heat map of the 20 best-ranked TFs. |
| `tf_heatmap_all` | The same heat map for every TF that is in the top 20 of at least one cell type. |
| `tf_ranking` | Rank plot of every TF, one panel per cell type. |
| `tf_bars_top20.pdf` | Bar panels of the top 20 TFs, one page per cell type. |
| `tf_modules.pdf` | Every TF grouped into module discs, one page per cell type. |
| `tf_cards_top3.pdf` | Cards of the three top TFs, one page per cell type. Needs `--edges`. |
| `tf_card_<TF>` | Cards of one TF from `--tfs`, one per cell type. Needs `--edges`. |
| `tf_partners_of_<TF>.tsv` | Every TF correlated with one TF from `--tfs`: one row per partner and cell type, strongest first. Needs `--partners`. |
| `tf_partners_of_<TF>` | The same as a network: the TF in the center, its strongest partners on a circle, one panel per cell type. |
| `tf_partners_viewer.html` | Interactive viewer with two views. **One TF**: the same search for any TF; pick the TF and the cell type, set the number of TFs shown, and tick rows of the partner table to choose the TFs drawn. **Top TFs**: the top 15 TFs of a cell type and their partners as one network, with sliders for the number of top TFs and of partners per TF. One file, opens offline. Written whenever there is a partner table. |
| `tf_importance.tsv`, `tf_partners.tsv` | Only when the tables are derived from `--edges`. |

The first four figures and the `tf_card_<TF>` and `tf_partners_of_<TF>` figures are written in every format of `--formats`. The figures with one page per cell type are multi-page PDFs. A figure whose input is missing is skipped with a one-line warning: the bar panels need the count columns of the TF table, the module maps need a `module` column, the heat map needs at least two cell types, and a TF of `--tfs` without a partner gets no partner list.

### The partner list

`tf_partners_of_<TF>.tsv` has one row per partner and cell type. A partner is a TF that shares a row of the partner table with the searched TF in which `partner` is true.

| Column | Content |
|---|---|
| `block` | Cell type |
| `tf`, `partner_tf` | The searched TF and its partner |
| `r` | Correlation of the two TFs. Only when the partner table has an `r` column |
| `sign` | 1 when the two TFs move together, -1 when they move in opposite directions |
| `n_shared`, `p_shared` | Shared targets and the P-value of the overlap. Only when in the partner table |
| `regulates`, `regulated_by` | Signed strength of the link from the searched TF to the partner, and back. Empty means no link |
| `partner_rank`, `partner_importance`, `partner_module` | The partner in the TF table |
| `same_module` | True when the partner is in the module of the searched TF |
| `n_blocks` | Number of cell types in which the two TFs are partners |

Within a cell type the rows are sorted by \|r\| when the partner table has a correlation, and by the number of shared targets otherwise.
