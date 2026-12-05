# File formats

This page describes the files SimpNetworkViz reads and the tables it writes.

## Input files

### Gene list

Either a plain text file with one gene symbol per line:

```text
MKI67
TOP2A
CDK1
```

or a CSV/TSV table whose first column is the gene. If the table has a numeric column, it is read as the fold change:

```text
gene	log2FC
MCM2	1.34
MCM3	3.12
COL1A1	-2.40
```

* A column named `log2FC`, `logFC`, `log2FoldChange` or `avg_log2FC` is used as the fold change, so results from DESeq2, edgeR, limma and Seurat can be used after filtering to the significant genes. If there is no column with one of these names, the first numeric column is used.
* The first row is treated as a header when its first cell is a word such as `gene` or `symbol`.
* With fold changes, genes with positive and negative values are tested separately, and gene nodes are colored by fold change.
* Gene symbols are matched without regard to case.
* Lines starting with `#` are ignored.

:::{note}
Pass only the genes you consider differentially expressed. SimpNetworkViz does not filter a full results table by p-value; it treats every gene in the file as a hit. Give the full set of measured genes as the background instead.
:::

### Background gene list

The same format as a gene list; only the gene column is used. It should hold every gene that could have been a hit, such as all genes that passed the expression filter in an RNA-seq experiment.

### Gene sets (GMT)

A tab-separated file with one gene set per line: the name, a description, then the genes.

```text
HALLMARK_G2M_CHECKPOINT	description	AURKA	AURKB	BUB1	CCNA2	...
HALLMARK_E2F_TARGETS	description	AURKA	BRCA1	CDK1	MCM2	...
```

This is the format [MSigDB](https://www.gsea-msigdb.org/gsea/downloads.jsp) distributes. Choose the file with gene symbols, not Entrez IDs, unless your gene list uses Entrez IDs too.

### Enrichment table

A CSV, TSV or Excel table with one pathway per row. The columns are recognized by name:

| Source | Pathway column | Significance column | Genes column |
|---|---|---|---|
| SimpNetworkViz | `pathway` | `fdr` | `genes` |
| Enrichr | `Term` | `Adjusted P-value` | `Genes` |
| clusterProfiler | `Description` | `p.adjust` | `geneID` |
| g:Profiler | `term_name` | `p_value` | `intersections` |
| GSEA | `NAME` | `FDR q-val` | none |

* A `NES` column, as in GSEA results, is read as the normalized enrichment score and can be used to color the nodes.
* A simple two-column table of pathway and FDR also works.
* Pass the gene sets the table was computed from with `--gmt` or `--library`. They are required when the table has no genes column, and recommended otherwise.

### Pathway list

A text file with one pathway name per line:

```text
G2M checkpoint
E2F targets
Interferon gamma response
```

Names are matched against the gene sets ignoring case and punctuation, so `G2M checkpoint` matches `HALLMARK_G2M_CHECKPOINT`.

### TF network tables

Input of [`snv tfnet`](commands/tfnet.md) and the `plot_tf_*` functions. CSV or TSV, plain or `.gz`; a file ending in `.csv` is read as comma-separated, anything else as tab-separated. Columns are found by name, and extra columns are ignored.

**TF table**: one row per TF and cell type.

| Column | Needed | Description |
|---|---|---|
| `tf` | yes | TF name |
| `importance` | yes | Score that ranks the TFs within a cell type; higher is more important. Another column can be chosen with `--score` |
| `block` | for several cell types | Cell type, or any other grouping (cell type and condition). It is the panel title. Left out, the table is one cell type |
| `rank` | no | Rank within the cell type. Computed from the score when absent |
| `module` | no | Module of the TF in that cell type: an integer, 0 for none, or a name. Sets the node color and the order on the circle |
| `n_targets` | no | Number of targets; sets the node size |
| `line` | no | `E` adds a `*` to the TF name. Use it to mark TFs scored by a second, weaker line of evidence |
| `n_tf_up`, `n_tf_down`, `n_gene_up`, `n_gene_down`, `n_partners` | for the bar panels | Regulated TFs and genes by direction, and the number of collaborating TFs |

**Partner table**: one row per TF pair, within a cell type.

| Column | Needed | Description |
|---|---|---|
| `tf_a`, `tf_b` | yes | The two TFs |
| `block` | for several cell types | Cell type, as in the TF table |
| `partner` | no | `True` when the two TFs collaborate (a grey line). Default: `True` for every row |
| `n_shared` | no | Shared targets; sets the line width |
| `p_shared` | no | P-value of the overlap; when a circle has more lines than it can show, the smallest are kept |
| `partner_sign` | no | Negative draws a dashed line (the two TFs move in opposite directions) |
| `r` | no | Correlation of the two TFs, between -1 and 1, for example of their activities across cells. It ranks the partners of a TF in the [partner list](commands/tfnet.md#the-partner-list) and sets the line width in the partner network. When `p_shared` or `partner_sign` is absent it is filled in from `r` |
| `a_regulates_b`, `b_regulates_a` | no | A number draws an arrow from one TF to the other: positive is orange (up), negative is blue (down). Empty means no arrow |

**Edge table**: one row per TF-to-target link, within a cell type.

| Column | Needed | Description |
|---|---|---|
| `tf`, `target` | yes | Regulator and target |
| `beta` | yes, or `effect` | Signed strength of the link. Instead, an `effect` column with `up` / `down` |
| `block` | for several cell types | Cell type, as in the TF table |
| `target_is_tf` | no | `True` when the target is itself a TF. Default: the target is a TF of either table |

## Output tables

### enrichment.csv

Written by [`snv enrich`](commands/enrich.md), and by [`snv run`](commands/run.md) when it starts from a gene list.

| Column | Meaning |
|---|---|
| `pathway` | Gene-set name |
| `overlap` | Number of your genes in the gene set |
| `set_size` | Size of the gene set, within the background |
| `query_size` | Number of your genes, within the background |
| `background_size` | Size of the background |
| `fold_enrichment` | Observed overlap divided by the overlap expected by chance |
| `pvalue` | Hypergeometric p-value |
| `fdr` | Benjamini–Hochberg adjusted p-value |
| `direction` | `up` or `down`, when genes were split by fold change |
| `genes` | The overlapping genes, separated by `;` |

### PREFIX_nodes.csv

One row per node of a network.

| Column | Meaning |
|---|---|
| `id`, `name` | The node identifier: the pathway name or gene symbol |
| `label` | The cleaned-up name drawn in the figure |
| `type` | `pathway` or `gene` |
| `size_value` | The value that sets the node size |
| `cluster` | Cluster number; 0 means the node is in no cluster |
| `cluster_label` | The cluster's label |
| `x`, `y` | Layout coordinates |

Pathway nodes also have:

| Column | Meaning |
|---|---|
| `fdr`, `pvalue`, `nes`, `direction` | Carried over from the enrichment table |
| `set_size`, `overlap` | Gene-set size and number of your genes in it |
| `genes` | Your genes in the pathway, separated by `;` |

Gene nodes also have:

| Column | Meaning |
|---|---|
| `logfc` | The fold change from your gene list, if given |
| `n_pathways` | Number of drawn pathways the gene belongs to |
| `pathways` | Those pathways, separated by `; ` |

### PREFIX_edges.csv

| Column | Network | Meaning |
|---|---|---|
| `source`, `target` | all | The two nodes |
| `weight` | all | Edge weight: gene-set similarity in a pathway network, number of shared pathways in a `shared` gene network |
| `shared` | pathway | Number of genes the two pathways share |
| `shared_pathways` | gene (`shared`) | Number of pathways the two genes share |
| `similarity` | gene (`shared`) | Fraction of their pathways the two genes share (Jaccard) |

### pathway_network_clusters.csv

| Column | Meaning |
|---|---|
| `cluster` | Cluster number, ordered from the most significant cluster |
| `label` | The automatic label |
| `n_nodes` | Number of pathways in the cluster |
| `best_fdr` | The smallest FDR among its pathways |
| `members` | The member pathways, separated by `; ` |

## Network files

| File | Use |
|---|---|
| `PREFIX.html` | Interactive viewer for any browser |
| `PREFIX.cyjs` + `PREFIX_style.xml` | Cytoscape desktop; see [Fine-tune in Cytoscape](tutorial/figures.md#fine-tune-in-cytoscape) |
| `PREFIX.graphml` | Gephi, igraph, networkx and other network tools |
