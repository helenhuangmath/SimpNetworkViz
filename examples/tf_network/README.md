# TF networks per cell type

Example for [`snv tfnet`](../../docs/commands/tfnet.md) and the `plot_tf_*` functions. The walkthrough is in
[docs/tutorial/tf_network.md](../../docs/tutorial/tf_network.md) (command line) and
[docs/tutorial/tf_network_python.md](../../docs/tutorial/tf_network_python.md) (Python).

```bash
bash examples/tf_network/run_tf_network.sh              # the snv tfnet commands of the tutorial, into examples/tf_network/results/cli/
python examples/tf_network/run_tf_network.py            # the same figures in Python, into examples/tf_network/results/
```

## Data

The tables in `data/` come from a TF analysis of mouse CD8 T cells in LCMV Armstrong and Clone 13 infection, computed
from the single-cell RNA-seq data of Giles et al. (*Immunity*, 2022). A block is one cell type in one infection.

| File | Content |
|---|---|
| `tf_importance.tsv` | One row per TF and block: `importance` (−log10 P), `rank`, `line` (`E` = scored from the TF's own expression), `module`, `n_targets` and the target counts. |
| `tf_partners.tsv.gz` | TF pairs within a block that collaborate, plus every pair among the top 50 TFs in which one regulates the other. `r` is the correlation of the two TF activities across the cells of the block. |
| `tf_edges.tsv.gz` | TF-to-target links of the three top TFs of each block and of Stat5a, Stat5b, Bach2, Tox, Tcf7 and Batf. |
| `naive_edges.tsv.gz` | Every stored TF-to-target link of the `Naive` block (`tf`, `target`, `beta`). |
| `known_tfs.tsv` | `block<TAB>TF`: regulators reported in the literature for each cell type. |

The links are statistical associations within a cell type, not validated regulation. The tables are here to show the
figures.
