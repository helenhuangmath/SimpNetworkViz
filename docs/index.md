# SimpNetworkViz: Network-Based Pathway Simplification for Functional Genomic Discovery

[![tests](https://github.com/helenhuangmath/SimpNetworkViz/actions/workflows/tests.yml/badge.svg)](https://github.com/helenhuangmath/SimpNetworkViz/actions/workflows/tests.yml)
![Python ≥ 3.9](https://img.shields.io/badge/python-%E2%89%A5%203.9-blue)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](https://github.com/helenhuangmath/SimpNetworkViz/blob/main/LICENSE)

## Introduction

SimpNetworkViz is an open-source Python package that turns a long, redundant list of enriched pathways into a small number of readable biological themes. It represents the pathways as a network, joins those that share genes, clusters the network and labels each cluster. This is the EnrichmentMap and AutoAnnotate method, without Cytoscape. The same network approach is applied to transcription factors (TFs), to summarize a regulatory network one cell type at a time.

It provides two analyses, each run with a single command:

1. **Pathway simplification**, with `snv run`. A gene list, a differential expression table, an enrichment result or a list of pathway names goes in; a clustered pathway network with labeled themes, and the gene network behind it, come out.
2. **TF networks**, with `snv tfnet`. Your TF tables go in; per cell type summaries of the regulatory network, a search for the TFs correlated with a TF of interest, and an interactive viewer come out.

Pathway enrichment analysis is a standard step in interpreting transcriptomic, proteomic and other omics experiments, but its result is hard to read. One analysis typically returns dozens to hundreds of significant pathways, and many of them describe the same biology under different names because their gene sets overlap. An enrichment map removes this redundancy: pathways are nodes, pathways that share genes are connected, and the connected groups become a few annotated themes. The approach was established by EnrichmentMap and AutoAnnotate in Cytoscape and is widely used to present enrichment results. Producing it there, however, takes a desktop application and a series of manual steps that are hard to script, reproduce or put in an analysis pipeline.

SimpNetworkViz runs the whole analysis in one command. It starts from a gene list, a differential expression table, an existing enrichment result or a list of pathway names. It tests enrichment, scores every pair of pathways by the overlap of their gene sets, and joins the pairs above a similarity cutoff. It then groups the network into themes with Markov clustering (MCL), which needs no preset number of clusters and leaves a pathway that overlaps nothing on its own. Each theme is labeled with the words its pathway names share. A matching gene network links each theme to the genes that drive it, in the same color and under the same label. Figures are exported in publication-ready vector and raster formats, as an interactive viewer, and as files that open in Cytoscape for further editing.

[![Demo pathway network](images/tutorial/demo_pathway_network.png)](images/tutorial/demo_pathway_network.png)

*The pathway network from `snv demo`. Each node is a pathway, each edge joins two pathways that share genes, and each outline is a cluster with its automatic label.*

TF networks are simplified in the same way. A regulatory network of several hundred TFs and their targets cannot be read as one map, so `snv tfnet` takes the TF tables you already have, from pySCENIC, decoupler or your own analysis, and draws the summaries that can be read: the top TFs of each cell type on a circle, a TF by cell type heat map, rank plots and one-TF cards. TFs that share targets, or whose activities are correlated, are joined as partners and grouped into modules. You can search for every TF correlated with a TF of interest, and explore the result in an interactive viewer that shows one TF with its partners or the top TFs of a cell type with theirs. See the [TF network tutorial](tutorial/tf_network.md).

[![Top-20 TF backbone of every cell type](images/tutorial/tfnet_backbone_top20.png)](images/tutorial/tfnet_backbone_top20.png)

*The TF backbone from `snv tfnet`. Each circle is one cell type with its 20 top TFs. Grey lines join TFs that collaborate, and arrows show one TF regulating another.*

It comes in three forms:

* a command-line tool, `snv`
* a Python API, `import simpnetworkviz as snv`
* an optional point-and-click web app, `snv gui`

## Install

SimpNetworkViz needs Python 3.9 or newer. Install it from GitHub with pip:

```bash
pip install git+https://github.com/helenhuangmath/SimpNetworkViz
```

Then check the install with the offline demo:

```bash
snv --version
snv demo
```

See [Install SimpNetworkViz](install.md) for the requirements, the editable install and the optional web app.

## Usage

Example for a gene list, or a differential expression table with a log2FC column:

```bash
snv run degs.csv --library MSigDB_Hallmark_2020 --background measured_genes.txt
```

Example for an enrichment table you already have (Enrichr, clusterProfiler, g:Profiler, GSEA):

```bash
snv run --enrichment clusterProfiler_enrichGO.csv --gmt c5.go.bp.v2024.1.Hs.symbols.gmt
```

Example for a list of pathway names:

```bash
snv run --pathways my_pathways.txt --library Reactome_2022 --gene-network cnet
```

These are the subcommands:

| Subcommand | Description |
|---|---|
| [`run`](commands/run.md) | Main workflow: gene list, enrichment table or pathway list in; pathway and gene networks out. |
| [`compare`](commands/compare.md) | Several conditions in one network, with pie-chart nodes. |
| [`markers`](commands/markers.md) | Single-cell marker table in; one network comparing the clusters out. |
| [`map`](commands/map.md) | Build a fixed 2-D map of a whole gene-set library, to reuse with `--map`. |
| [`enrich`](commands/enrich.md) | Run only the enrichment test and write the table. |
| [`tfnet`](commands/tfnet.md) | TF network figures per cell type: top-N backbones, TF by cell type heat map, rank plots, cards. |
| [`demo`](commands/demo.md) | Run the full workflow on the bundled demo data, offline. |
| [`libraries`](commands/libraries.md) | List popular gene-set libraries. |
| [`gui`](commands/gui.md) | Start the point-and-click web app. |

New users should start with the [tutorial](tutorial/index.md). The [detailed user guide](user-guide.md) covers comparisons, ranked enrichment, single-cell markers, and interactive pathway maps.

## Contribute

Questions, bug reports and pull requests are welcome. See [Contributing](contributing.md).

## Citation

There is no paper for SimpNetworkViz yet. If you use it, please cite the repository and state the version you used:

> Huang H. SimpNetworkViz: Network-Based Pathway Simplification for Functional Genomic Discovery. <https://github.com/helenhuangmath/SimpNetworkViz>

Please also cite the methods and resources it builds on, as they apply to your analysis:

* **EnrichmentMap:** Merico D. et al. *PLoS ONE* 5, e13984 (2010).
* **AutoAnnotate:** Kucera M. et al. *F1000Research* 5, 1717 (2016).
* **MCL clustering:** Enright A.J., Van Dongen S., Ouzounis C.A. *Nucleic Acids Res.* 30, 1575–1584 (2002).
* **Enrichr libraries:** Kuleshov M.V. et al. *Nucleic Acids Res.* 44, W90–W97 (2016).
* **STRING:** Szklarczyk D. et al. *Nucleic Acids Res.* 51, D638–D646 (2023).
* The gene-set collection you used (MSigDB, GO, Reactome, KEGG, …).

## Other useful links

* [Cytoscape](https://cytoscape.org/), with the [EnrichmentMap](https://apps.cytoscape.org/apps/enrichmentmap) and [AutoAnnotate](https://apps.cytoscape.org/apps/autoannotate) apps
* [Enrichr gene-set libraries](https://maayanlab.cloud/Enrichr/#libraries)
* [MSigDB gene-set downloads](https://www.gsea-msigdb.org/gsea/downloads.jsp)
* [STRING](https://string-db.org/)

```{toctree}
:maxdepth: 2
:hidden:

install
commands/index
fileformats
tutorial/index
method
qa
contributing
api
user-guide
```
