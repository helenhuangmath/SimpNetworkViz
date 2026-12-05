"""TF network figures per cell type in Python, on the example tables in data/ (see docs/tutorial/tf_network_python.md).

    python examples/tf_network/run_tf_network.py [output folder]

Writes every figure of the tutorial to examples/tf_network/results/ (or the folder given).
run_tf_network.sh makes the figures with the snv tfnet command instead.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

import simpnetworkviz as snv  # noqa: E402

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "results"
OUT.mkdir(parents=True, exist_ok=True)

# 1. the three tables
tf, partners, edges = snv.read_tf_tables(DATA / "tf_importance.tsv", DATA / "tf_partners.tsv.gz", DATA / "tf_edges.tsv.gz")
print(f"{tf.block.nunique()} cell types, {tf.tf.nunique()} TFs, {int(partners.partner.sum())} collaborating pairs, {len(edges)} edges")

# 2. top-20 backbone of every cell type
snv.plot_tf_backbones(tf, partners, OUT / "tf_backbone_top20.png", n=20)

# 3. TF x cell type heat map: the 20 best-ranked TFs, then every TF in a top 20
snv.plot_tf_heatmap(tf, OUT / "tf_heatmap_top20.png", n=20)
snv.plot_tf_heatmap(tf, OUT / "tf_heatmap_all.png", n=20, select="all")
snv.plot_tf_heatmap(tf, OUT / "tf_heatmap_top20_clustered.png", n=20, order="cluster", n_clusters=4)

# 4. a subset of cell types, more TFs
tex = ["Tex progenitor, Cl13", "Tex intermediate, Cl13", "Tex KLR, Cl13", "Tex terminal, Cl13"]
snv.plot_tf_backbones(tf, partners, OUT / "tf_backbone_top50_tex.png", n=50, blocks=tex)

# 5. rank plots, plain and with literature TFs marked
known = pd.read_csv(DATA / "known_tfs.tsv", sep="\t", names=["block", "tf"]).groupby("block").tf.apply(list).to_dict()
snv.plot_tf_rankings(tf, OUT / "tf_ranking.png")
snv.plot_tf_rankings(tf, OUT / "tf_ranking_known.png", highlight=known)

# 6. one cell type in detail
snv.plot_tf_bars(tf, "Naive", OUT / "tf_bars_naive.png")
snv.plot_tf_modules(tf, partners, "Naive", OUT / "tf_modules_naive.png", highlight=known)

# 7. TF cards
snv.plot_tf_cards(tf, edges, partners, OUT / "tf_cards_naive_top3.png", block="Naive")
snv.plot_tf_cards(tf, edges, partners, OUT / "tf_card_Tox.png", tfs="Tox", block="Tex terminal, Cl13")
plt.close("all")

# 8. TFs correlated with one TF: the list, then the network with that TF in the centre
found = snv.find_tf_partners(tf, partners, "Tox")
found.to_csv(OUT / "tf_partners_of_Tox.tsv", sep="\t", index=False)
print(f"Tox: {found.partner_tf.nunique()} correlated TFs in {found.block.nunique()} cell types")
print(found[found.block == "Tex terminal, Cl13"].head(8).to_string(index=False))
snv.plot_tf_partners(tf, partners, "Tox", OUT / "tf_partners_of_Tox.png", n=15)
snv.plot_tf_partners(tf, partners, "Tcf7", OUT / "tf_partners_of_Tcf7_naive.png", blocks=["Naive"], n=40, highlight=known)
snv.write_tf_partners_html(tf, partners, OUT / "tf_partners_viewer.html", query="Tox", block="Tex terminal, Cl13")   # interactive
plt.close("all")

# 9. everything at once (multi-page PDFs for the per-cell-type figures)
files = snv.save_tf_figures(tf, partners, edges, OUT / "all_figures", tfs=["Tox", "Tcf7"], highlight=known, formats=["pdf"])
print(f"{len(files)} files in {OUT / 'all_figures'}")

# 10. from an edge list alone: derive the TF table and the partner table
tf2, partners2 = snv.tf_tables_from_edges(DATA / "naive_edges.tsv.gz")
print(f"edge list -> {len(tf2)} TFs, {int(partners2.partner.sum())} collaborating pairs, {tf2.module.max()} modules")
print(tf2.head(5).to_string(index=False))
snv.plot_tf_backbones(tf2, partners2, OUT / "tf_backbone_from_edges.png", n=20, labels={"": "Naive, from the edge list"})
print("figures written to", OUT)
