# TF networks per cell type

A regulatory network with several hundred transcription factors (TFs) and their targets cannot be read as one node-link map. This tutorial draws the summaries that can be read, with the `snv tfnet` command: the top TFs of each cell type on a circle, a TF by cell type heat map, rank plots, close-ups of one cell type or one TF, and a search for the TFs correlated with one TF.

SimpNetworkViz draws these figures; it does not infer the network. You bring the tables from your own analysis (pySCENIC, decoupler, a regression of your own). The tutorial uses the example tables in `examples/tf_network/data` and runs offline. All commands are run from the repository root.

The script `examples/tf_network/run_tf_network.sh` runs every command on this page. To make the same figures in Python, where each can be adjusted further, see [TF networks in Python](tf_network_python.md).

## The example data

The tables come from a TF analysis of mouse CD8 T cells responding to LCMV Armstrong (acute) or Clone 13 (chronic) infection, computed from the single-cell RNA-seq data of Giles et al. (*Immunity*, 2022). The network was estimated separately in each of 14 cell type and infection groups, called blocks here: `Naive`, `Teff, Arm`, `Tex terminal, Cl13` and so on.

| File | Rows | Content |
|---|---|---|
| `tf_importance.tsv` | 6,764 | One row per TF and block: `importance`, `rank`, `module`, `n_targets` and the target counts. |
| `tf_partners.tsv.gz` | 32,829 | TF pairs within a block: do they collaborate, how strongly are their activities correlated (`r`), and does one regulate the other. |
| `tf_edges.tsv.gz` | 6,275 | TF-to-target links, for the three top TFs of each block and six TFs of interest. |
| `naive_edges.tsv.gz` | 15,977 | Every TF-to-target link of the `Naive` block, for the [last section](#start-from-an-edge-list). |
| `known_tfs.tsv` | 119 | TFs the literature reports as regulators of each cell type, to mark in the figures. |

What the columns mean in this data set:

* **`importance`** is −log10 of a P-value: how much more strongly a TF is coupled to its targets than expected for that TF, within one block. 2 means P = 0.01.
* **`line`** is `R` for a TF scored from its database targets and `E` for a TF scored from its own mRNA level. The figures add a `*` to the `E` TFs. Their links are co-expression only, so read them as leads.
* **`module`** groups TFs that collaborate: they share more targets than expected and their activities rise and fall together.

Your own tables need only two columns, `tf` and `importance`. Everything else is optional and adds detail to the figures. [File formats](../fileformats.md#tf-network-tables) lists every column.

The commands below use a shell variable for the data folder:

```bash
D=examples/tf_network/data
```

## Draw everything with one command

```bash
snv tfnet $D/tf_importance.tsv --partners $D/tf_partners.tsv.gz --edges $D/tf_edges.tsv.gz \
    --tfs Tox,Tcf7 --highlight $D/known_tfs.tsv -o tf_network
```

```text
22 files written to tf_network/
  tf_backbone_top20.pdf
  tf_backbone_top20.png
  tf_heatmap_top20.pdf
  tf_heatmap_top20.png
  tf_heatmap_all.pdf
  tf_heatmap_all.png
  tf_ranking.pdf
  tf_ranking.png
  tf_bars_top20.pdf
  tf_modules.pdf
  tf_cards_top3.pdf
  tf_card_Tox.pdf
  tf_card_Tox.png
  tf_card_Tcf7.pdf
  tf_card_Tcf7.png
  tf_partners_viewer.html
  tf_partners_of_Tox.tsv
  tf_partners_of_Tox.pdf
  tf_partners_of_Tox.png
  tf_partners_of_Tcf7.tsv
  tf_partners_of_Tcf7.pdf
  tf_partners_of_Tcf7.png
```

The three inputs are the TF table, the partner table and the edge table. `--tfs` names the TFs to look at one by one, and `--highlight` gives the TFs to mark in blue. The figures with one page per block (`tf_bars_top20.pdf`, `tf_modules.pdf`, `tf_cards_top3.pdf`) are multi-page PDFs.

The rest of this tutorial makes the figures one group at a time with `--figures`, and explains how to read each. See [`snv tfnet`](../commands/tfnet.md) for every option.

## The top-20 backbone

```bash
snv tfnet $D/tf_importance.tsv --partners $D/tf_partners.tsv.gz --figures backbone -o tf_network
```

This writes `tf_backbone_top20.pdf` and `tf_backbone_top20.png`.

[<img src="../images/tutorial/tfnet_backbone_top20.png" alt="Top-20 TF backbone of every cell type" width="60%">](../images/tutorial/tfnet_backbone_top20.png)

How to read it:

* One circle per block, with its 20 most important TFs.
* **Node color** is the module. Neighbors on the circle are in the same module. Light grey means the TF has no collaborator among the called TFs.
* **Node size** is the number of targets, on a square-root scale.
* **Grey line**: the two TFs collaborate. The line is wider when they share more targets. A dashed line means they share targets but move in opposite directions.
* **Arrow**: one TF is among the other's targets. Orange means the target goes up with the regulator, blue means down.

In this example the naive cells have one tight module of NF-κB and AP-1 factors (Rel, Rela, Nfkb1, Nfkb2, Jun, Fos) with many arrows among them. The effector-like and proliferating blocks share a dense module around the E2F factors. The three late exhausted blocks are sparse: their top TFs have few collaborators among each other.

Without the partner table the circles show the nodes only.

To draw some of the blocks, or more TFs, use `--block` and `--top`:

```bash
snv tfnet $D/tf_importance.tsv --partners $D/tf_partners.tsv.gz --figures backbone --top 50 \
    --block "Tex progenitor, Cl13" --block "Tex intermediate, Cl13" --block "Tex KLR, Cl13" --block "Tex terminal, Cl13" \
    -o tf_network_tex
```

This writes `tf_backbone_top50.pdf` and `tf_backbone_top50.png`.

[<img src="../images/tutorial/tfnet_backbone_top50_tex.png" alt="Top-50 backbone of the four exhausted subsets" width="60%">](../images/tutorial/tfnet_backbone_top50_tex.png)

`--block` is repeated once per block, and the panels are drawn in the order given. Above 25 TFs the names are written along the radius and two circles are drawn per row. `--top` applies to every figure of a run, so a top-20 and a top-50 backbone take two runs.

## The TF by cell type heat map

```bash
snv tfnet $D/tf_importance.tsv --figures heatmap -o tf_network
```

This writes two heat maps: `tf_heatmap_top20` and `tf_heatmap_all`. The heat map needs the TF table only.

[<img src="../images/tutorial/tfnet_heatmap_top20.png" alt="TF by cell type heat map" width="60%">](../images/tutorial/tfnet_heatmap_top20.png)

How to read it:

* Rows are TFs, columns are blocks.
* **Color** is the importance of the TF in that block, scaled so that the TF's strongest block is 1. The color says where a TF matters most. It does not compare one TF with another.
* Rows are ordered by the block where the TF scores highest, following the columns, so the dark cells run down the diagonal. White lines separate the groups.
* In `tf_heatmap_top20` the 20 TFs are those with the best rank in any block: every block's number 1 first, then the number 2s. `tf_heatmap_all` is a taller figure with every TF that reaches the top 20 of at least one block.

:::{note}
A TF that is dark in one column and pale elsewhere may simply be missing from the other blocks of your table. A missing TF is drawn as 0.
:::

A heat map with the rows clustered instead of ordered along the diagonal is made [in Python](tf_network_python.md#the-tf-by-cell-type-heat-map).

## Rank plots

```bash
snv tfnet $D/tf_importance.tsv --figures ranking --highlight $D/known_tfs.tsv -o tf_network
```

This writes `tf_ranking.pdf` and `tf_ranking.png`.

[<img src="../images/tutorial/tfnet_ranking_known.png" alt="Rank plots with known regulators marked" width="60%">](../images/tutorial/tfnet_ranking_known.png)

Each panel shows every TF of a block ordered by importance. Without `--highlight`, the six top TFs of each block are named. With it, the TFs of your list are drawn in blue and named with their rank.

The highlight file has one TF per line to mark the same TFs in every block, or `block<TAB>TF` per line to mark different TFs in each block, as `known_tfs.tsv` does:

```text
Naive	Tcf7
Naive	Lef1
Naive	Klf2
```

Most known regulators sit in the flat part of the curve in this example. The network was estimated inside one cell type at a time, and a TF that defines a cell type varies little within it.

## One cell type in detail

Three figures have one page per block. Choose the block with `--block`:

```bash
snv tfnet $D/tf_importance.tsv --partners $D/tf_partners.tsv.gz --edges $D/tf_edges.tsv.gz \
    --block Naive --figures bars,modules,cards --highlight $D/known_tfs.tsv -o tf_network_naive
```

```text
3 files written to tf_network_naive/
  tf_bars_top20.pdf
  tf_modules.pdf
  tf_cards_top3.pdf
```

Without `--block`, each PDF has one page for every block.

**Bar panels** (`tf_bars_top20.pdf`) for the top 20 TFs:

[<img src="../images/tutorial/tfnet_bars_naive.png" alt="Bar panels of the top 20 TFs in naive cells" width="60%">](../images/tutorial/tfnet_bars_naive.png)

From left to right: importance, the number of TFs among the targets, the number of other target genes (orange up, blue down), and the number of collaborating TFs. The bar panels need the count columns of the TF table (`n_tf_up`, `n_tf_down`, `n_gene_up`, `n_gene_down`, `n_partners`).

**Module map** (`tf_modules.pdf`) of every TF of the block:

[<img src="../images/tutorial/tfnet_modules_naive.png" alt="Module map of all TFs in naive cells" width="60%">](../images/tutorial/tfnet_modules_naive.png)

Each disc is one module, with its most important TF in the middle. The outer ring holds the TFs with no collaborator. The top 20 TFs are named in black and the highlighted TFs in blue. Here Tcf7, Lef1, Satb1, Foxo1, Foxp1 and Bach2 fall in one module although none of them is in the top 20. The module map needs a `module` column in the TF table.

**Cards** (`tf_cards_top3.pdf`) of the three top TFs of the block:

[<img src="../images/tutorial/tfnet_cards_naive_top3.png" alt="Cards of the three top TFs in naive cells" width="60%">](../images/tutorial/tfnet_cards_naive_top3.png)

The TF is the dark circle. The left column lists its collaborators, strongest overlap first, with antagonists dashed. The right column lists its targets: the TFs it regulates in bold on top, then its strongest target genes. Orange means up with the TF, blue means down. A card shows the strongest links only, up to 12 collaborators, 8 TFs and 14 genes. The cards need the edge table.

## One TF in detail

`--tfs` draws a card for any TF you name:

```bash
snv tfnet $D/tf_importance.tsv --partners $D/tf_partners.tsv.gz --edges $D/tf_edges.tsv.gz \
    --tfs Tox --block "Tex terminal, Cl13" --figures cards -o tf_network_tox
```

This writes `tf_card_Tox.pdf` and `tf_card_Tox.png`, next to the `tf_cards_top3.pdf` of that block.

[<img src="../images/tutorial/tfnet_card_Tox.png" alt="Card of Tox in terminally exhausted cells" width="60%">](../images/tutorial/tfnet_card_Tox.png)

Without `--block`, `tf_card_Tox` has one card for every block in which Tox is in the TF table. Several TFs are separated by commas: `--tfs Tox,Tcf7`.

## TFs correlated with one TF

To follow one TF, search the partner table for every TF correlated with it. `--tfs` with `--figures partners` writes the list and the network:

```bash
snv tfnet $D/tf_importance.tsv --partners $D/tf_partners.tsv.gz --tfs Tox --figures partners --top 15 -o tf_network_tox
```

```text
4 files written to tf_network_tox/
  tf_partners_viewer.html
  tf_partners_of_Tox.tsv
  tf_partners_of_Tox.pdf
  tf_partners_of_Tox.png
```

The name is matched ignoring case, so `--tfs tox` works. A name that is not in the tables is skipped with a warning that lists close names.

### The list

`tf_partners_of_Tox.tsv` has one row per partner and block, strongest first within a block. Tox has 199 rows: 161 different TFs in 9 of the 14 blocks. The first rows:

| block | tf | partner_tf | r | sign | n_shared | p_shared | regulates | regulated_by | partner_rank | partner_importance | partner_module | same_module | n_blocks |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Naive | Tox | Dmap1 | 0.4502 | 1 | 6 | 5.661e-05 | | | 59 | 1.4906 | 1 | True | 2 |
| Naive | Tox | Etv6 | 0.3931 | 1 | 3 | 0.001006 | | | 67 | 1.3844 | 1 | True | 1 |
| Naive | Tox | Xbp1 | 0.3878 | 1 | 7 | 5.065e-05 | | | 88 | 1.1489 | 1 | True | 1 |
| Naive | Tox | Nr1d2 | 0.3606 | 1 | 4 | 0.0001427 | | | 167 | 0.6016 | 1 | True | 3 |

A partner is a TF that shares a row of the partner table with Tox in which `partner` is true. In this data set that means the two TFs share more targets than expected and their activities are correlated across the cells of the block; `r` is that correlation.

* `sign` is 1 when the two TFs move together and -1 when they move in opposite directions.
* `regulates` and `regulated_by` hold the strength of a link from Tox to the partner, and back. Empty means no link.
* `partner_rank`, `partner_importance` and `partner_module` describe the partner in the TF table. `same_module` is true when it is in the module of Tox.
* `n_blocks` counts the blocks in which the pair is correlated. Nr1d2 is a partner of Tox in three blocks.

Partners are ranked by \|r\| when the partner table has an `r` column, and by the number of shared targets otherwise.

### The network

`tf_partners_of_Tox.png` draws the same search with the TF in the center:

[<img src="../images/tutorial/tfnet_partners_of_Tox.png" alt="Tox in the center and the TFs correlated with it, one panel per block" width="60%">](../images/tutorial/tfnet_partners_of_Tox.png)

How to read it:

* One panel per block in which the TF has a partner. Tox has partners in 9 of the 14 blocks.
* The searched TF is in the center. Its 15 strongest partners are on the circle (`--top 15`), and the title says how many there are in all.
* **Thick grey line**: the partner is correlated with the center TF. The line is wider for a stronger correlation, and dashed for a negative one.
* **Thin grey line**: two partners that are also correlated with each other.
* **Arrow**: one TF is among the other's targets. Orange means up, blue means down.
* **Node color** is the module and **node size** the number of targets, as in the backbone. Partners of one module sit next to each other.

In terminally exhausted cells Tox has its largest set of partners (47), and among the 15 strongest Zbtb25 is the only one that moves against it. In memory cells of the acute infection, Id2 and Zeb2 are anti-correlated with Tox.

For one block with more partners, the names are written along the radius:

```bash
snv tfnet $D/tf_importance.tsv --partners $D/tf_partners.tsv.gz --tfs Tcf7 --block Naive \
    --figures partners --top 40 --highlight $D/known_tfs.tsv -o tf_network_tcf7
```

[<img src="../images/tutorial/tfnet_partners_of_Tcf7_naive.png" alt="Tcf7 and its 33 partners in naive cells" width="60%">](../images/tutorial/tfnet_partners_of_Tcf7_naive.png)

### The interactive viewer

`tf_partners_viewer.html` is written whenever `snv tfnet` has a partner table. Open it in a browser. It is one self-contained file: it needs no server and no internet, so you can send it to a colleague. It opens on the first TF of `--tfs`, or on the TF with the most partners.

[<img src="../images/tutorial/tfnet_partners_viewer.png" alt="Interactive viewer: the network on the left, the table of all partners on the right" width="60%">](../images/tutorial/tfnet_partners_viewer.png)

The **One TF** view:

* **TF in the centre**: type a name or pick one from the list. Clicking a node, or a TF name in the table, moves that TF to the center, so you can walk through the network.
* **Cell type**: the blocks in which the TF has partners, with the number of partners.
* **TFs shown**: the slider sets how many partners are drawn, strongest first.
* **The table** lists every partner, drawn or not. Tick a row to draw that TF and untick it to remove it, so the network can show exactly the TFs you choose. Click a column header to sort, and use the box above the table to find a name.
* **Direction** and **Minimum |r|** filter the partners: correlated only, anti-correlated only, or above a correlation.
* **Download SVG** saves the network as drawn; **Download table** saves the table with a column that says which TFs are shown.

The **Top TFs** button at the top of the page switches to a second view: the network of the top TFs of one block and their partners.

[<img src="../images/tutorial/tfnet_partners_viewer_top.png" alt="Top TFs view: the top 15 TFs on the inner circle, their partners on the outer ring" width="60%">](../images/tutorial/tfnet_partners_viewer_top.png)

* The **inner circle** holds the 15 best-ranked TFs of the block, grouped by module. Dark lines join top TFs that are partners, and arrows show regulation among them.
* The **outer ring** holds their partners. Each top TF brings its 5 strongest partners, and a partner sits near the top TFs it is linked to. A partner is linked to every top TF it is a partner of, not only to the one that brought it.
* **Top TFs** and **Partners per top TF** are sliders, from 1 to 50 top TFs and from 0 to 30 partners each.
* Point at a TF, in the network or in the table, to see only its links. Click it to open it in the One TF view with all its partners.
* The table lists every TF of the network with its role, rank and number of links. Untick a row to remove that TF. **Download table** saves the lines of the network as drawn.

In terminally exhausted cells the top-ranked TF, Mbd2, has 86 partners, and five of the other top 15 are among them (Kat2a, Foxp1, Nfil3, E2f1 and Tox). Jarid2 ranks fourth and has no partner at all, so it stands alone on the inner circle.

:::{note}
A correlation between two TFs says that they vary together across the cells of a block. It does not say that one acts on the other, or that they bind together.
:::

## Start from an edge list

If all you have is a TF-to-target edge list, give it alone. The TF table and the partner table are derived from it and written next to the figures:

```bash
snv tfnet --edges $D/naive_edges.tsv.gz -o tf_network_naive_edges
```

```text
warning: heatmap skipped: it needs at least two cell types
TF table and partner table derived from examples/tf_network/data/naive_edges.tsv.gz: 504 TFs, 1793 collaborating pairs, 306 TF x cell type entries in a module
8 files written to tf_network_naive_edges/
  tf_backbone_top20.pdf
  tf_backbone_top20.png
  tf_ranking.pdf
  tf_ranking.png
  tf_bars_top20.pdf
  tf_modules.pdf
  tf_cards_top3.pdf
  tf_partners_viewer.html
```

The folder also holds the derived `tf_importance.tsv` and `tf_partners.tsv`. This edge list holds one cell type, so the panels have no title and the heat map is skipped.

[<img src="../images/tutorial/tfnet_cli_backbone_from_edges.png" alt="Backbone derived from an edge list" width="60%">](../images/tutorial/tfnet_cli_backbone_from_edges.png)

The edge list needs the columns `tf`, `target` and `beta` (or `effect` with `up` / `down`), and a `block` column when it holds several cell types. The rules are:

* Two TFs collaborate when they share at least 3 targets (`--min-shared`), at least twice the number expected by chance (`--min-fold`), with a Benjamini–Hochberg q below 0.05 (`--fdr`) in a hypergeometric test. The pair is drawn dashed when the two TFs move most of their shared targets in opposite directions.
* Modules are Markov clusters of the collaboration graph.
* The score is the number of targets, and the axes are labeled `Targets (n)`.

:::{note}
This backbone differs from the Naive circle above, and it should. Here the TFs are ranked by their number of targets, and collaboration is judged from shared targets alone. In the example tables the ranking is a test statistic, and collaboration also requires the two TF activities to move together.
:::

## Other options

* `--formats pdf,png,svg` chooses the file formats. The default is `pdf,png`.
* `--score COLUMN` ranks the TFs by another column of the TF table, and `--score-label TEXT` sets the axis label.
* `--dpi` sets the PNG resolution.

Figures are drawn at journal size (183 mm wide, 5.5–7 pt text), and PDF text stays editable.

## What needs Python

A few things are not on the command line. [TF networks in Python](tf_network_python.md) covers them:

* a heat map with clustered rows;
* renamed panels, the number of panels per row, and a different number of TFs for each figure in one script;
* the partner list filtered by direction or cut to the strongest partners;
* a partner table made from a matrix of TF activities or TF expression;
* the viewer opened directly on the Top TFs view;
* your own panel layout.
