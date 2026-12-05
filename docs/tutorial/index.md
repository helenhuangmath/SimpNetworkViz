# Tutorial

Here is a collection of tutorials for SimpNetworkViz. They are ordered from the quickest start to the most control.

| Tutorial | What you learn | Needs |
|---|---|---|
| [Demo walkthrough](demo.md) | What one run produces and how to read each figure and table | Nothing; runs offline |
| [Analyze your own data](your_data.md) | The three starting points: a gene list, an enrichment table, a pathway list | Your data; internet for Enrichr libraries |
| [Step-by-step in Python](python.md) | Each step of the workflow as a separate call, with the choices you can make at each | Nothing; runs offline |
| [Publication figures and Cytoscape](figures.md) | Text sizes, colors, formats, the interactive viewer and Cytoscape desktop | Output from any run |
| [TF networks per cell type](tf_network.md) | The `snv tfnet` command: top-20 backbones, the TF by cell type heat map, rank plots, module maps, TF cards, the TFs correlated with one TF, and the interactive viewer | The example tables in `examples/tf_network/data`; runs offline |
| [TF networks in Python](tf_network_python.md) | The same figures one function at a time, and what the command line does not offer: a clustered heat map, a partner table from an activity matrix, custom layouts | The same example tables; runs offline |

Every command and code block in the first and third tutorials runs on the bundled demo data, and the output shown is real output from those commands.

```{toctree}
:maxdepth: 2
:hidden:

demo
your_data
python
figures
tf_network
tf_network_python
```
