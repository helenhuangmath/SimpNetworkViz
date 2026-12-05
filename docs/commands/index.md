# Subcommands

The command-line tool is `snv` (`simpnetworkviz` is a longer alias). It has nine subcommands:

| Subcommand | Description |
|---|---|
| [`run`](run.md) | Main workflow: gene list, enrichment table or pathway list in; pathway and gene networks out. |
| [`compare`](compare.md) | Several conditions in one network, with pie-chart nodes. |
| [`markers`](markers.md) | Single-cell marker table in; one network comparing the clusters out. |
| [`map`](map.md) | Build a fixed 2-D map of a whole gene-set library, to reuse with `--map`. |
| [`enrich`](enrich.md) | Run only the enrichment test and write the table. |
| [`tfnet`](tfnet.md) | TF network figures per cell type: top-N backbones, TF by cell type heat map, rank plots, cards. |
| [`demo`](demo.md) | Run the full workflow on the bundled demo data, offline. |
| [`libraries`](libraries.md) | List popular gene-set libraries. |
| [`gui`](gui.md) | Start the point-and-click web app. |

General help and the version:

```bash
snv -h              # list the subcommands, with examples
snv run -h          # all options of one subcommand
snv --version
```

A command that cannot run (a missing file, no pathway passing the cutoff, no internet for a library that is not cached) prints one line starting with `error:` and exits with status 1. Add `--debug`, before or after the subcommand, to see the full Python traceback.

```{toctree}
:maxdepth: 1
:hidden:

run
compare
markers
map
enrich
tfnet
demo
libraries
gui
```
