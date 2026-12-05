# SimpNetworkViz: Network-Based Pathway Simplification for Functional Genomic Discovery

[![docs](https://img.shields.io/badge/docs-github.io-blue)](https://helenhuangmath.github.io/SimpNetworkViz/)
[![tests](https://github.com/helenhuangmath/SimpNetworkViz/actions/workflows/tests.yml/badge.svg)](https://github.com/helenhuangmath/SimpNetworkViz/actions/workflows/tests.yml)
![Python ≥ 3.9](https://img.shields.io/badge/python-%E2%89%A5%203.9-blue)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)
![version v1.1](https://img.shields.io/badge/version-v1.1-orange)

**Documentation and tutorials: <https://helenhuangmath.github.io/SimpNetworkViz/>**

## Introduction

SimpNetworkViz is an open-source Python package that turns a long, redundant list of enriched pathways into a small number of readable biological themes. It represents the pathways as a network, joins those that share genes, clusters the network and labels each cluster. This is the EnrichmentMap and AutoAnnotate method, without Cytoscape. The same network approach is applied to transcription factors (TFs), to summarize a regulatory network one cell type at a time.

It provides two analyses, each run with a single command:

1. **Pathway simplification**, with `snv run`. A gene list, a differential expression table, an enrichment result or a list of pathway names goes in; a clustered pathway network with labeled themes, and the gene network behind it, come out.
2. **TF networks**, with `snv tfnet`. Your TF tables go in; per cell type summaries of the regulatory network, a search for the TFs correlated with a TF of interest, and an interactive viewer come out.

Pathway enrichment analysis is a standard step in interpreting transcriptomic, proteomic and other omics experiments, but its result is hard to read. One analysis typically returns dozens to hundreds of significant pathways, and many of them describe the same biology under different names because their gene sets overlap. An enrichment map removes this redundancy: pathways are nodes, pathways that share genes are connected, and the connected groups become a few annotated themes. The approach was established by EnrichmentMap and AutoAnnotate in Cytoscape and is widely used to present enrichment results. Producing it there, however, takes a desktop application and a series of manual steps that are hard to script, reproduce or put in an analysis pipeline.

SimpNetworkViz runs the whole analysis in one command. It starts from a gene list, a differential expression table, an existing enrichment result or a list of pathway names. It tests enrichment, scores every pair of pathways by the overlap of their gene sets, and joins the pairs above a similarity cutoff. It then groups the network into themes with Markov clustering (MCL), which needs no preset number of clusters and leaves a pathway that overlaps nothing on its own. Each theme is labeled with the words its pathway names share. A matching gene network links each theme to the genes that drive it, in the same color and under the same label. Figures are exported in publication-ready vector and raster formats, as an interactive viewer, and as files that open in Cytoscape for further editing.

TF networks are simplified in the same way. A regulatory network of several hundred TFs and their targets cannot be read as one map, so `snv tfnet` takes the TF tables you already have, from pySCENIC, decoupler or your own analysis, and draws the summaries that can be read: the top TFs of each cell type on a circle, a TF by cell type heat map, rank plots and one-TF cards. TFs that share targets, or whose activities are correlated, are joined as partners and grouped into modules. You can search for every TF correlated with a TF of interest, and explore the result in an interactive viewer that shows one TF with its partners or the top TFs of a cell type with theirs.

<table>
  <tr>
    <td width="41.5%" align="center"><a href="docs/images/tutorial/demo_pathway_network.png"><img src="docs/images/tutorial/demo_pathway_network.png" width="88%" alt="Clustered pathway network"></a></td>
    <td width="58.5%"><a href="docs/images/tutorial/demo_cluster_barplot.png"><img src="docs/images/tutorial/demo_cluster_barplot.png" alt="Cluster bar plot"></a></td>
  </tr>
  <tr>
    <td><b>Pathway network.</b> Each node is a pathway and each edge joins two pathways that share genes. Outlines are clusters with automatic labels. Red is up, blue is down.</td>
    <td><b>Cluster bar plot.</b> The themes ranked by their most significant pathway.</td>
  </tr>
  <tr>
    <td><a href="docs/images/tutorial/demo_gene_pathway_network.png"><img src="docs/images/tutorial/demo_gene_pathway_network.png" alt="Gene–pathway network"></a></td>
    <td><a href="docs/images/tutorial/demo_gene_network.png"><img src="docs/images/tutorial/demo_gene_network.png" alt="Gene network grouped by pathway cluster"></a></td>
  </tr>
  <tr>
    <td><b>Gene–pathway network.</b> Each gene is linked to the pathways it belongs to.</td>
    <td><b>Gene network.</b> The genes behind each theme, colored by log2FC. Clusters keep the same color and label as in the pathway network.</td>
  </tr>
</table>

Pathway results as interactive pages. Both pages below are from one run, the [Cl13 vs Arm example](examples/Cl13_vs_Arm/TUTORIAL.md) (genes of exhausted versus memory CD8 T cells) on GO Biological Process with `snv compare ... --map-view both`. `snv demo` writes the same network page for the bundled demo data.

[![Interactive pathway network viewer](docs/images/pathway_network_html.png)](docs/images/pathway_network_html.png)

*The interactive pathway network (`pathway_network.html`). Each node is an enriched pathway drawn as a pie, one slice per condition, and each box is a cluster of pathways that share genes. Nodes and whole clusters can be dragged, the search box finds a pathway or a gene, and clicking a node or a cluster lists its details in the panel on the right.*

[![Interactive pathway map](docs/images/pathway_map_html.png)](docs/images/pathway_map_html.png)

*The interactive pathway map (`pathway_map_tsne.html`) of the same run. Each dot is an enriched pathway, colored by condition, on the outlined regions of the whole library. The left panels switch conditions and regions on and off, and find a pathway by name.*

TF network figures and the interactive TF viewer from `snv tfnet`, on the example tables in [examples/tf_network](examples/tf_network):

<table>
  <tr>
    <td width="57.5%"><a href="docs/images/tutorial/tfnet_modules_naive.png"><img src="docs/images/tutorial/tfnet_modules_naive.png" alt="Module map of all TFs in naive cells"></a></td>
    <td width="42.5%"><a href="docs/images/tutorial/tfnet_partners_of_Tox.png"><img src="docs/images/tutorial/tfnet_partners_of_Tox.png" alt="Tox and the TFs correlated with it"></a></td>
  </tr>
  <tr>
    <td><b>Module map.</b> Every TF of one cell type. Each disc is a module of TFs that collaborate, with its most important TF in the middle; grey lines join collaborating TFs.</td>
    <td><b>Partners of one TF.</b> Tox with its most strongly correlated TFs, one panel per cell type. Solid lines are positive correlations, dashed lines negative.</td>
  </tr>
  <tr>
    <td colspan="2"><a href="docs/images/tutorial/tfnet_partners_viewer_top.png"><img src="docs/images/tutorial/tfnet_partners_viewer_top.png" alt="Interactive viewer, Top TFs view"></a></td>
  </tr>
  <tr>
    <td colspan="2"><b>Interactive viewer.</b> The top 15 TFs of a cell type on the inner circle and their partners on the outer ring. Sliders set the number of TFs, and ticking rows of the table chooses which are drawn.</td>
  </tr>
</table>

What it does:

* **Gene list → pathway enrichment.** A hypergeometric test with Benjamini–Hochberg FDR. With log2FC, up- and down-regulated genes are tested separately.
* **Pathways → clustered pathway network.** Gene-set similarity, MCL clusters and word labels, following EnrichmentMap and AutoAnnotate.
* **Pathways → gene networks.** Genes linked by shared pathways, by STRING protein–protein interactions, or to their pathways in a "cnet" plot.
* **TF tables → TF networks.** Top-N backbones per cell type, a TF by cell type heat map, rank plots and TF cards with `snv tfnet`; a search for the TFs correlated with one TF; and an interactive viewer of one TF or of the top TFs with their partners. See the [TF network tutorial](docs/tutorial/tf_network.md), or the same [in Python](docs/tutorial/tf_network_python.md).
* **It starts from what you already have.** A gene list, a DESeq2-style table, an Enrichr, clusterProfiler, g:Profiler or GSEA result table, or a list of pathway names.
* **Many output formats.** PNG, PDF and SVG with editable text, an interactive HTML viewer, files for Cytoscape desktop, GraphML and CSV tables.
* **Three ways to use it.** The `snv` command, a Python API, and a point-and-click web app.

Interactive views:

* **Pathway and gene network viewer.** `snv run` writes an HTML file next to each figure. Drag nodes or whole clusters, zoom, search for a pathway or gene, and click a node or cluster to see its details and genes. Add `--cytoscape-js FILE` to make the file work offline.
* **Pathway map.** With `--map`, the enriched pathways are shown on a fixed 2-D map of the whole gene-set library, built once with `snv map`. `pathway_map.html` is a three-pane page: display options, a pathway search, the conditions and the regions on the left, the map in the middle and the details on the right. Click a dot for its pathway, or lasso a group to list its regions, genes and p-values.
* **TF partner viewer.** `snv tfnet` writes `tf_partners_viewer.html`, one self-contained file with two views: one TF in the center with its partners, or the top TFs of a cell type with theirs. Sliders set how many TFs are drawn, and ticking rows of the table chooses them.
* **Web app.** `snv gui` runs the pathway workflow point-and-click in the browser. It needs the optional install, `pip install -e ".[gui]"`.

## Authors

Hua Huang ([helenhuangmath](https://github.com/helenhuangmath))

## Installation

SimpNetworkViz needs Python 3.9 or newer. Install it from GitHub with pip:

```bash
pip install git+https://github.com/helenhuangmath/SimpNetworkViz
```

Or install from a clone, which also gives you the examples and tests:

```bash
git clone https://github.com/helenhuangmath/SimpNetworkViz
cd SimpNetworkViz
pip install -e .            # command line + Python API
pip install -e ".[gui]"     # optional point-and-click web app
```

Check the install with the offline demo:

```bash
snv --version
snv demo                    # writes figures and tables to demo_output/
```

See the [install guide](docs/install.md) for details.

<a name="22-input-formats"></a>

## Usage

From a gene list, or a differential expression table with a log2FC column:

```bash
snv run degs.csv --library MSigDB_Hallmark_2020 --background measured_genes.txt
```

From an enrichment table you already have (Enrichr, clusterProfiler, g:Profiler, GSEA):

```bash
snv run --enrichment clusterProfiler_enrichGO.csv --gmt c5.go.bp.v2024.1.Hs.symbols.gmt
```

From a list of pathway names:

```bash
snv run --pathways my_pathways.txt --library Reactome_2022 --gene-network cnet
```

In Python:

```python
import simpnetworkviz as snv

genes = snv.read_gene_list("degs.csv")                     # {gene: log2FC or None}
gene_sets = snv.load_gene_sets("MSigDB_Hallmark_2020")     # Enrichr name, .gmt path, or "demo"

table = snv.analyze_genes(genes, gene_sets)                # enrichment
pnet = snv.build_pathway_network(table, gene_sets)         # similarity + clusters + labels
pnet.plot("pathway_network.pdf")

gnet = snv.build_gene_network(pnet, gene_sets, gene_values=genes)
gnet.plot("gene_network.pdf")
```

Or start the web app with `snv gui`.

| Subcommand | Description |
|---|---|
| [`run`](docs/commands/run.md) | Main workflow: gene list, enrichment table or pathway list in; pathway and gene networks out. |
| [`compare`](docs/commands/compare.md) | Several conditions in one network, with pie-chart nodes. |
| [`markers`](docs/commands/markers.md) | Single-cell marker table in; one network comparing the clusters out. |
| [`map`](docs/commands/map.md) | Build a fixed 2-D map of a whole gene-set library, to reuse with `--map`. |
| [`enrich`](docs/commands/enrich.md) | Run only the enrichment test and write the table. |
| [`tfnet`](docs/commands/tfnet.md) | TF network figures per cell type: top-N backbones, TF by cell type heat map, rank plots, cards. |
| [`demo`](docs/commands/demo.md) | Run the full workflow on the bundled demo data, offline. |
| [`libraries`](docs/commands/libraries.md) | List popular gene-set libraries. |
| [`gui`](docs/commands/gui.md) | Start the point-and-click web app. |

A command that cannot run prints one line starting with `error:` and exits with status 1; add `--debug` for the full traceback. Gene-set libraries named with `--library` or `--msigdb` are downloaded once and cached, so they need internet the first time only; local `--gmt` files and `snv demo` need none.

<a name="2-how-to-use-in-detail"></a>

## Documentation

The full documentation is at <https://helenhuangmath.github.io/SimpNetworkViz/>. Start with the [detailed user guide](docs/user-guide.md) or browse the sources in [docs/](docs/):

* **Tutorials:** [demo walkthrough](docs/tutorial/demo.md), [analyze your own data](docs/tutorial/your_data.md), [step-by-step in Python](docs/tutorial/python.md), [publication figures and Cytoscape](docs/tutorial/figures.md)
* **Reference:** [subcommands](docs/commands/index.md), [file formats](docs/fileformats.md), [how the network is built](docs/method.md), [API](docs/api.md)
* **Help:** [common Q & A](docs/qa.md)

## Contribute

Questions, bug reports and pull requests are welcome.

* Open an [issue](https://github.com/helenhuangmath/SimpNetworkViz/issues) for a question or a bug. For a bug, include the command you ran, the output of `snv --version`, and a small input file that reproduces it if you can share one.
* See the [contributing guide](docs/contributing.md) for how to set up, test and submit a change.

## Citation

If you use it, please cite the repository and state the version you used:

> Huang H. SimpNetworkViz: Network-Based Pathway Simplification for Functional Genomic Discovery. https://github.com/helenhuangmath/SimpNetworkViz

## Acknowledge

* **EnrichmentMap:** Merico D. et al. *PLoS ONE* 5, e13984 (2010).
* **AutoAnnotate:** Kucera M. et al. *F1000Research* 5, 1717 (2016).
* **MCL clustering:** Enright A.J., Van Dongen S., Ouzounis C.A. *Nucleic Acids Res.* 30, 1575–1584 (2002).
* **Enrichr libraries:** Kuleshov M.V. et al. *Nucleic Acids Res.* 44, W90–W97 (2016).
* **STRING:** Szklarczyk D. et al. *Nucleic Acids Res.* 51, D638–D646 (2023).
* The gene-sets: MSigDB, GO, Reactome, KEGG.

## License

SimpNetworkViz is released under the [MIT License](LICENSE).
