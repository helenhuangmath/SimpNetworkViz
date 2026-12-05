# TF networks in Python

This tutorial draws the TF network figures with the Python API, one function per figure. Use it when you want to adjust a figure beyond what the command line offers: a clustered heat map, renamed panels, a filtered partner list, a partner table made from an activity matrix, or your own panel layout.

For the same figures with the `snv tfnet` command, and for how to read each of them, see [TF networks per cell type](tf_network.md). SimpNetworkViz draws these figures; it does not infer the network. You bring the tables from your own analysis (pySCENIC, decoupler, a regression of your own).

The tutorial uses the example tables in `examples/tf_network/data`, described in the [command-line tutorial](tf_network.md#the-example-data), and runs offline. All paths are relative to the repository root. The script `examples/tf_network/run_tf_network.py` runs every call on this page.

## Read the tables

```python
import simpnetworkviz as snv

data = "examples/tf_network/data"
tf, partners, edges = snv.read_tf_tables(f"{data}/tf_importance.tsv", f"{data}/tf_partners.tsv.gz", f"{data}/tf_edges.tsv.gz")
tf.block.nunique(), tf.tf.nunique()     # (14, 753)
```

`read_tf_tables` checks the columns and fills in the optional ones. Every plotting function also accepts the file paths directly. A block is one cell type in one infection, such as `Naive` or `Tex terminal, Cl13`.

To write the whole set of figures in one call, as `snv tfnet` does:

```python
snv.save_tf_figures(tf, partners, edges, "tf_network", tfs=["Tox", "Tcf7"])
```

## The top-20 backbone

```python
snv.plot_tf_backbones(tf, partners, "tf_backbone_top20.png", n=20)
```

[<img src="../images/tutorial/tfnet_backbone_top20.png" alt="Top-20 TF backbone of every cell type" width="60%">](../images/tutorial/tfnet_backbone_top20.png)

How to read it:

* One circle per block, with its 20 most important TFs.
* **Node color** is the module, named in the legend. Neighbors on the circle are in the same module. Light grey means the TF has no collaborator among the called TFs.
* Modules are found in each block on its own and numbered by size, so module 1 is the largest module of its block. The same color in two circles does not mean the same group of TFs.
* A **`*`** after a name marks a TF scored from its own mRNA level (`line` = `E`).
* **Node size** is the number of targets, on a square-root scale.
* **Grey line**: the two TFs collaborate. The line is wider when they share more targets. A dashed line means they share targets but move in opposite directions.
* **Arrow**: one TF is among the other's targets. Orange means the target goes up with the regulator, blue means down.

In this example the naive cells have one tight module of NF-κB and AP-1 factors (Rel, Rela, Nfkb1, Nfkb2, Jun, Fos) with many arrows among them. The effector-like and proliferating blocks share a dense module around the E2F factors. The three late exhausted blocks are sparse: their top TFs have few collaborators among each other.

To draw some of the blocks, or more TFs:

```python
tex = ["Tex progenitor, Cl13", "Tex intermediate, Cl13", "Tex KLR, Cl13", "Tex terminal, Cl13"]
snv.plot_tf_backbones(tf, partners, "tf_backbone_top50_tex.png", n=50, blocks=tex)
```

[<img src="../images/tutorial/tfnet_backbone_top50_tex.png" alt="Top-50 backbone of the four exhausted subsets" width="60%">](../images/tutorial/tfnet_backbone_top50_tex.png)

Above 25 TFs the names are written along the radius and two circles are drawn per row. `blocks` also sets the order of the panels. Other options: `labels={"Naive": "Naive CD8"}` renames panels, `ncol` sets the panels per row, and `highlight` writes chosen TFs in blue bold.

## The TF by cell type heat map

```python
snv.plot_tf_heatmap(tf, "tf_heatmap_top20.png", n=20)
```

[<img src="../images/tutorial/tfnet_heatmap_top20.png" alt="TF by cell type heat map" width="60%">](../images/tutorial/tfnet_heatmap_top20.png)

How to read it:

* Rows are TFs, columns are blocks.
* **Color** is the importance of the TF in that block, scaled so that the TF's strongest block is 1. The color says where a TF matters most. It does not compare one TF with another.
* Rows are ordered by the block where the TF scores highest, following the columns, so the dark cells run down the diagonal. White lines separate the groups.
* The 20 TFs are those with the best rank in any block: every block's number 1 first, then the number 2s.

:::{note}
A TF that is dark in one column and pale elsewhere may simply be missing from the other blocks of your table. A missing TF is drawn as 0.
:::

Two variations:

```python
snv.plot_tf_heatmap(tf, "tf_heatmap_all.png", n=20, select="all")                           # every TF in the top 20 of any block
snv.plot_tf_heatmap(tf, "tf_heatmap_top20_clustered.png", n=20, order="cluster", n_clusters=4)
```

`select="all"` gives a taller figure with every TF that reaches the top 20 somewhere. `order="cluster"` replaces the diagonal order by hierarchical clustering of the profiles and adds a color strip for the clusters.

[<img src="../images/tutorial/tfnet_heatmap_top20_clustered.png" alt="Clustered TF by cell type heat map" width="60%">](../images/tutorial/tfnet_heatmap_top20_clustered.png)

The matrix behind the figure is available as a table:

```python
mat = snv.tf_importance_matrix(tf, n=20)      # 20 TFs x 14 blocks
```

## Rank plots

```python
import pandas as pd

known = pd.read_csv(f"{data}/known_tfs.tsv", sep="\t", names=["block", "tf"]).groupby("block").tf.apply(list).to_dict()
snv.plot_tf_rankings(tf, "tf_ranking.png")                         # the six top TFs are named
snv.plot_tf_rankings(tf, "tf_ranking_known.png", highlight=known)  # the TFs of your list are named, with their rank
```

[<img src="../images/tutorial/tfnet_ranking_known.png" alt="Rank plots with known regulators marked" width="60%">](../images/tutorial/tfnet_ranking_known.png)

Each panel shows every TF of a block ordered by importance. With `highlight`, the TFs of your list are drawn in blue and named with their rank. `highlight` is a list of TF names for all blocks, or a dictionary from block to list as here.

Most known regulators sit in the flat part of the curve in this example. The network was estimated inside one cell type at a time, and a TF that defines a cell type varies little within it.

## One cell type in detail

Bar panels for the top 20 TFs:

```python
snv.plot_tf_bars(tf, "Naive", "tf_bars_naive.png")
```

[<img src="../images/tutorial/tfnet_bars_naive.png" alt="Bar panels of the top 20 TFs in naive cells" width="60%">](../images/tutorial/tfnet_bars_naive.png)

From left to right: importance, the number of TFs among the targets, the number of other target genes (orange up, blue down), and the number of collaborating TFs.

Every TF of the block, grouped into modules:

```python
snv.plot_tf_modules(tf, partners, "Naive", "tf_modules_naive.png", highlight=known)
```

[<img src="../images/tutorial/tfnet_modules_naive.png" alt="Module map of all TFs in naive cells" width="60%">](../images/tutorial/tfnet_modules_naive.png)

Each disc is one module, with its most important TF in the middle. The outer ring holds the TFs with no collaborator. The top 20 TFs are named in black and the highlighted TFs in blue. Here Tcf7, Lef1, Satb1, Foxo1, Foxp1 and Bach2 fall in one module although none of them is in the top 20.

## One TF in detail

```python
snv.plot_tf_cards(tf, edges, partners, "tf_cards_naive_top3.png", block="Naive")              # the three top TFs of a block
snv.plot_tf_cards(tf, edges, partners, "tf_card_Tox.png", tfs="Tox", block="Tex terminal, Cl13")
```

[<img src="../images/tutorial/tfnet_cards_naive_top3.png" alt="Cards of the three top TFs in naive cells" width="60%">](../images/tutorial/tfnet_cards_naive_top3.png)

The TF is the dark circle. The left column lists its collaborators, strongest overlap first, with antagonists dashed. The right column lists its targets: the TFs it regulates in bold on top, then its strongest target genes. Orange means up with the TF, blue means down. A card shows the strongest links only, up to 12 collaborators, 8 TFs and 14 genes.

Without `block`, `tfs="Tox"` draws one card for every block in which Tox is in the TF table.

[<img src="../images/tutorial/tfnet_card_Tox.png" alt="Card of Tox in terminally exhausted cells" width="60%">](../images/tutorial/tfnet_card_Tox.png)

## TFs correlated with one TF

To follow one TF, search the partner table for every TF correlated with it. `find_tf_partners` returns the list:

```python
found = snv.find_tf_partners(tf, partners, "Tox")
found.partner_tf.nunique(), found.block.nunique()      # (161, 9)
found[found.block == "Tex terminal, Cl13"].head(4)
```

```text
             block  tf partner_tf      r  sign  n_shared  p_shared  regulates  regulated_by  partner_rank  partner_importance  partner_module  same_module  n_blocks
Tex terminal, Cl13 Tox      Tbx21 0.7364     1        11 6.154e-09        NaN           NaN           158              0.5301               1        False         1
Tex terminal, Cl13 Tox        Myb 0.7178     1         7 8.919e-06        NaN           NaN            75              0.8706               1        False         2
Tex terminal, Cl13 Tox      Nfkb1 0.7142     1         7 3.264e-05        NaN           NaN           266              0.3206               1        False         1
Tex terminal, Cl13 Tox     Fbxl19 0.7137     1         4 1.527e-05        NaN           NaN            25              1.4551               4         True         1
```

The list has one row per partner and block, strongest first. A partner is a TF that shares a row of the partner table with Tox in which `partner` is true. In this data set that means the two TFs share more targets than expected and their activities are correlated across the cells of the block; `r` is that correlation.

* `sign` is 1 when the two TFs move together and -1 when they move in opposite directions.
* `regulates` and `regulated_by` hold the strength of a link from Tox to the partner, and back. Empty means no link.
* `partner_rank`, `partner_importance` and `partner_module` describe the partner in the TF table. `same_module` is true when it is in the module of Tox.
* `n_blocks` counts the blocks in which the pair is correlated. Myb is a partner of Tox in two blocks.

Options: `blocks` limits the search to some blocks, `n=10` keeps the ten strongest partners per block, and `sign=-1` keeps the anti-correlated TFs only. The name is matched ignoring case, so `"tox"` works.

`plot_tf_partners` draws the same search as a network, with the TF in the center:

```python
snv.plot_tf_partners(tf, partners, "Tox", "tf_partners_of_Tox.png", n=15)
```

[<img src="../images/tutorial/tfnet_partners_of_Tox.png" alt="Tox in the center and the TFs correlated with it, one panel per block" width="60%">](../images/tutorial/tfnet_partners_of_Tox.png)

How to read it:

* One panel per block in which the TF has a partner. Tox has partners in 9 of the 14 blocks.
* The searched TF is in the center. Its 15 strongest partners are on the circle, and the title says how many there are in all.
* **Thick grey line**: the partner is correlated with the center TF. The line is wider for a stronger correlation, and dashed for a negative one.
* **Thin grey line**: two partners that are also correlated with each other.
* **Arrow**: one TF is among the other's targets. Orange means up, blue means down.
* **Node color** is the module of the TF in that block, named in the legend. A partner with the color of the center TF is in its module. Module numbers restart in every block, so compare colors within a panel only.
* A **`*`** after a name marks a TF scored from its own mRNA level (`line` = `E`). Its arrows are co-expression only.
* **Node size** is the number of targets, as in the backbone. Partners of one module sit next to each other.

In terminally exhausted cells Tox has its largest set of partners (47), and among the 15 strongest Zbtb25 is the only one that moves against it. In memory cells of the acute infection, Id2 and Zeb2 are anti-correlated with Tox.

For one block with more partners, the names are written along the radius:

```python
snv.plot_tf_partners(tf, partners, "Tcf7", "tf_partners_of_Tcf7_naive.png", blocks=["Naive"], n=40, highlight=known)
```

[<img src="../images/tutorial/tfnet_partners_of_Tcf7_naive.png" alt="Tcf7 and its 33 partners in naive cells" width="60%">](../images/tutorial/tfnet_partners_of_Tcf7_naive.png)

On the command line, `--tfs` does both for each TF: `snv tfnet ... --tfs Tox --figures partners` writes `tf_partners_of_Tox.tsv` and the figure.

### Explore it interactively

`write_tf_partners_html` writes the same search as a page you open in a browser. It is one self-contained file: it needs no server and no internet, so you can send it to a colleague.

```python
snv.write_tf_partners_html(tf, partners, "tf_partners_viewer.html", query="Tox", block="Tex terminal, Cl13")
```

[<img src="../images/tutorial/tfnet_partners_viewer.png" alt="Interactive viewer: the network on the left, the table of all partners on the right" width="60%">](../images/tutorial/tfnet_partners_viewer.png)

In the page:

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

To open the page on this view: `snv.write_tf_partners_html(tf, partners, "viewer.html", view="top", block="Tex terminal, Cl13", top=15, per_tf=5)`.

In terminally exhausted cells the top-ranked TF, Mbd2, has 86 partners, and five of the other top 15 are among them (Kat2a, Foxp1, Nfil3, E2f1 and Tox). Jarid2 ranks fourth and has no partner at all, so it stands alone on the inner circle.

`snv tfnet` writes this page as `tf_partners_viewer.html` whenever it has a partner table.

If you have no partner table but a matrix of TF activities or TF expression (TFs as rows, cells or samples as columns), `tf_partners_from_matrix` makes one from the correlations:

```python
partners3 = snv.tf_partners_from_matrix("tf_activity.tsv", groups=cell_types, method="spearman", min_abs_r=0.3)
snv.find_tf_partners(None, partners3, "Tox")           # no TF table needed
snv.plot_tf_partners(None, partners3, "Tox", "tox_correlated.png")
```

`groups` gives the cell type of every column, so the correlation is computed within each cell type. A pair is kept when \|r\| is at least `min_abs_r` and the Benjamini–Hochberg q of the correlation test is below 0.05.

:::{note}
A correlation between two TFs says that they vary together across the cells of a block. It does not say that one acts on the other, or that they bind together.
:::

## Start from an edge list

If all you have is a TF-to-target edge list, `tf_tables_from_edges` derives the TF table and the partner table from it:

```python
tf2, partners2 = snv.tf_tables_from_edges(f"{data}/naive_edges.tsv.gz")
len(tf2), int(partners2.partner.sum()), tf2.module.max()      # (504, 1793, 33)
snv.plot_tf_backbones(tf2, partners2, "tf_backbone_from_edges.png", n=20, labels={"": "Naive, from the edge list"})
```

[<img src="../images/tutorial/tfnet_backbone_from_edges.png" alt="Backbone derived from an edge list" width="60%">](../images/tutorial/tfnet_backbone_from_edges.png)

The edge list needs the columns `tf`, `target` and `beta` (or `effect` with `up` / `down`), and a `block` column when it holds several cell types. The rules are:

* Two TFs collaborate when they share at least 3 targets, at least twice the number expected by chance, with a Benjamini–Hochberg q below 0.05 in a hypergeometric test. The pair is drawn dashed when the two TFs move most of their shared targets in opposite directions.
* Modules are Markov clusters of the collaboration graph.
* The score is the number of targets, unless you pass your own with `importance=`.

:::{note}
This backbone differs from the Naive circle above, and it should. Here the TFs are ranked by their number of targets, and collaboration is judged from shared targets alone. In the example tables the ranking is a test statistic, and collaboration also requires the two TF activities to move together. When the score is the number of targets, label the axes with `score_label="Targets (n)"`.
:::

On the command line, give the edge list alone:

```bash
snv tfnet --edges examples/tf_network/data/naive_edges.tsv.gz -o tf_network_naive
```

The derived `tf_importance.tsv` and `tf_partners.tsv` are written next to the figures.

## Custom layouts

The whole-figure functions return a matplotlib `Figure`. For your own panel arrangement, the single-panel functions in `simpnetworkviz.tfnet` draw into an `Axes` you supply:

```python
from simpnetworkviz import tfnet

plt = tfnet.nature_style()                       # journal text sizes for the session
fig, axes = plt.subplots(1, 2, figsize=(tfnet.W2 * 2 / 3, 54 * tfnet.MM))
for ax, block in zip(axes, ["Teff, Arm", "Teff, Cl13"]):
    tfnet.plot_backbone(ax, tf[tf.block == block], partners[partners.block == block], n=20, title=block)
fig.savefig("teff_arm_vs_cl13.pdf")
```

[<img src="../images/tutorial/tfnet_teff_arm_vs_cl13.png" alt="Top-20 backbones of effector cells in Arm and Cl13, side by side" width="60%">](../images/tutorial/tfnet_teff_arm_vs_cl13.png)

Figures are drawn at journal size (183 mm wide, 5.5–7 pt text), and PDF text stays editable.
