"""Tests for the TF network figures (simpnetworkviz.tfnet) and the ``snv tfnet`` command."""
import os

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import simpnetworkviz as snv
from simpnetworkviz import tfnet as T
from simpnetworkviz.cli import main

BLOCKS = ["Naive", "Teff, Arm", "Tex"]


def _edges(seed=0):
    """Three cell types, 24 TFs, 300 genes. TF00-TF05 share one target pool (a planted module);
    TF00 regulates TF01; TF06 and TF07 share targets with opposite signs."""
    rng = np.random.default_rng(seed)
    tfs, genes = [f"TF{i:02d}" for i in range(24)], [f"G{i:03d}" for i in range(300)]
    rows = []
    for b in BLOCKS:
        pool = rng.choice(genes, 40, replace=False)
        for t in tfs[:6]:
            rows += [(b, t, g, 0.5) for g in rng.choice(pool, 25, replace=False)]
        anti = rng.choice(genes, 20, replace=False)
        rows += [(b, "TF06", g, 0.4) for g in anti] + [(b, "TF07", g, -0.4) for g in anti]
        for t in tfs[8:]:
            rows += [(b, t, g, float(rng.choice([-0.3, 0.3]))) for g in rng.choice(genes, int(rng.integers(4, 12)), replace=False)]
        rows.append((b, "TF00", "TF01", 0.7))
        rows.append((b, "TF02", "TF03", -0.6))
    return pd.DataFrame(rows, columns=["block", "tf", "target", "beta"]).drop_duplicates(["block", "tf", "target"])


def _title(ax):
    return ax.get_title(loc="left")                                   # the journal style puts panel titles on the left


@pytest.fixture(scope="module")
def edges():
    return _edges()


@pytest.fixture(scope="module")
def tables(edges):
    return snv.tf_tables_from_edges(edges)


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


def test_tables_from_edges(tables, edges):
    tf, partners = tables
    assert list(pd.unique(tf.block)) == BLOCKS
    for b in BLOCKS:
        t = tf[tf.block == b]
        assert list(t["rank"]) == list(range(1, len(t) + 1))
        assert t.importance.is_monotonic_decreasing
        n = edges[(edges.block == b) & (edges.tf == "TF00")].target.nunique()
        assert int(t.loc[t.tf == "TF00", "n_targets"].iloc[0]) == n
        mods = t.set_index("tf").module
        assert mods["TF00"] > 0 and len({mods[f"TF0{i}"] for i in range(6)}) == 1          # the planted module is found
        p = partners[partners.block == b].set_index(["tf_a", "tf_b"])
        assert bool(p.loc[("TF00", "TF01"), "partner"]) and p.loc[("TF00", "TF01"), "a_regulates_b"] == pytest.approx(0.7)
        assert np.isnan(p.loc[("TF00", "TF01"), "b_regulates_a"])
        assert p.loc[("TF02", "TF03"), "a_regulates_b"] == pytest.approx(-0.6)
        assert bool(p.loc[("TF06", "TF07"), "partner"]) and p.loc[("TF06", "TF07"), "partner_sign"] == -1
        assert p.loc[("TF00", "TF01"), "partner_sign"] == 1
    assert set(T.COUNT_COLUMNS) <= set(tf.columns)
    assert (tf.n_tf_up + tf.n_tf_down + tf.n_gene_up + tf.n_gene_down == tf.n_targets).all()


def test_tables_from_edges_importance(edges):
    tf, _ = snv.tf_tables_from_edges(edges, importance={"TF09": 99.0})
    assert (tf[tf["rank"] == 1].tf == "TF09").all()
    imp = pd.DataFrame({"block": ["Tex"], "tf": ["TF10"], "importance": [5.0]})
    tf, _ = snv.tf_tables_from_edges(edges, importance=imp)
    assert tf[(tf.block == "Tex") & (tf["rank"] == 1)].tf.iloc[0] == "TF10"
    assert tf[tf.block == "Naive"].importance.max() == 0


def test_backbones(tables, tmp_path):
    tf, partners = tables
    before = dict(matplotlib.rcParams)
    path = tmp_path / "backbone.pdf"
    fig = snv.plot_tf_backbones(tf, partners, path, n=10)
    assert path.stat().st_size > 2000
    assert dict(matplotlib.rcParams) == before                       # the journal style does not leak into the session
    drawn = [ax for ax in fig.axes if _title(ax)]
    assert [_title(ax) for ax in drawn] == BLOCKS
    for ax in drawn:
        names = [t.get_text() for t in ax.texts]
        assert len(names) == 10 and "TF00" in names
        assert len(ax.patches) >= 2                                   # the two planted regulation arrows
    fig2 = snv.plot_tf_backbones(tf, partners, n=10, blocks=["Tex", "Naive"], labels={"Tex": "Exhausted"}, ncol=1, legend=False)
    assert [_title(ax) for ax in fig2.axes] == ["Exhausted", "Naive"]
    fig3 = snv.plot_tf_backbones(tf, partners, n=24, radial_labels=True, highlight={"Naive": ["TF00"]})
    bold = [t.get_text() for t in fig3.axes[0].texts if t.get_fontweight() == "bold"]
    assert bold == ["TF00"]


def test_backbone_minimal_table(tmp_path):
    """Only tf + importance (no block, no partners): one circle, no lines."""
    tf = pd.DataFrame({"tf": list("ABCDE"), "importance": [5, 4, 3, 2, 1]})
    fig = snv.plot_tf_backbones(tf, path=tmp_path / "one.png", n=3)
    assert len(fig.axes) == 1 and sorted(t.get_text() for t in fig.axes[0].texts) == ["A", "B", "C"]
    star = tf.assign(line=["E", "R", "R", "R", "R"], module=["m1", "m1", None, "m2", "m2"])
    t, _, _ = snv.read_tf_tables(star)
    assert list(t.module) == [1, 1, 0, 2, 2] and list(t["rank"]) == [1, 2, 3, 4, 5]
    fig = snv.plot_tf_backbones(star, n=5)
    assert "A*" in [x.get_text() for x in fig.axes[0].texts]


def test_heatmap(tables, tmp_path):
    tf, _ = tables
    mat = snv.tf_importance_matrix(tf, n=8)
    assert list(mat.columns) == BLOCKS and len(mat) == 8
    assert len(snv.tf_importance_matrix(tf, n=8, select="all")) >= 8
    fig = snv.plot_tf_heatmap(tf, tmp_path / "heat.png", n=8)
    ax = fig.axes[0]
    assert [t.get_text() for t in ax.get_xticklabels()] == BLOCKS
    rows = [t.get_text() for t in ax.get_yticklabels()]
    peak = mat.loc[rows].to_numpy().argmax(1)
    assert (np.diff(peak) >= 0).all()                                 # rows follow the columns: a diagonal
    img = ax.images[0].get_array()
    assert np.allclose(np.asarray(img).max(1), 1.0)                   # every row is scaled to its maximum
    fig = snv.plot_tf_heatmap(tf, n=8, order="cluster", select="all", blocks=BLOCKS[::-1])
    assert [t.get_text() for t in fig.axes[0].get_xticklabels()] == BLOCKS[::-1]
    flat = pd.DataFrame(1.0, index=list("abcd"), columns=BLOCKS)       # flat profiles: correlation distance is undefined
    flat.loc["a"] = [3, 1, 0]
    order, groups = T.cluster_tfs(flat, n_clusters=2)
    assert sorted(order) == list("abcd") and set(groups) <= {1, 2}
    with pytest.raises(ValueError, match="order must be"):
        snv.plot_tf_heatmap(tf, order="x")


def test_other_figures(tables, edges, tmp_path):
    tf, partners = tables
    fig = snv.plot_tf_rankings(tf, tmp_path / "rank.pdf", score_label="Targets (n)")
    assert fig.axes[0].get_ylabel() == "Targets (n)" and (tmp_path / "rank.pdf").exists()
    fig = snv.plot_tf_rankings(tf, highlight=["TF20"], blocks=["Tex"])
    assert any(t.get_text().startswith("TF20") for t in fig.axes[0].texts)
    fig = snv.plot_tf_bars(tf, "Naive", tmp_path / "bars.png", n=10)
    assert len(fig.axes) == 4 and len(fig.axes[0].get_yticklabels()) == 10
    with pytest.raises(ValueError, match="choose one cell type"):
        snv.plot_tf_bars(tf)
    with pytest.raises(ValueError, match="n_tf_up"):
        snv.plot_tf_bars(tf[["block", "tf", "importance"]], "Naive")
    fig = snv.plot_tf_modules(tf, partners, "Tex", tmp_path / "mod.png", n_label=5, highlight=["TF23"])
    assert "Tex: 24 TFs" == _title(fig.axes[0])
    fig = snv.plot_tf_cards(tf, edges, partners, tmp_path / "cards.pdf", block="Naive")
    assert len(fig.axes) == 3
    fig = snv.plot_tf_cards(tf, edges, partners, tfs="TF00")
    assert [_title(ax) for ax in fig.axes] == [f"{b}: rank {r}" for b, r in zip(BLOCKS, tf[tf.tf == "TF00"]["rank"])]
    assert "TF01" in [t.get_text() for t in fig.axes[0].texts]        # collaborator and regulated TF
    with pytest.raises(ValueError, match="not in the TF table"):
        snv.plot_tf_cards(tf, edges, partners, tfs="Nope")


def test_table_errors(tables):
    tf, _ = tables
    with pytest.raises(ValueError, match="needs the column"):
        snv.read_tf_tables(tf.drop(columns="importance"))
    with pytest.raises(ValueError, match="more than once"):
        snv.read_tf_tables(pd.concat([tf, tf.head(1)]))
    with pytest.raises(ValueError, match="not in the TF table: Nope. Found: Naive; Teff, Arm; Tex"):
        snv.plot_tf_backbones(tf, blocks=["Nope"])
    with pytest.raises(ValueError, match="tf_a"):
        snv.read_tf_tables(tf, pd.DataFrame({"a": [1]}))
    t, p, e = snv.read_tf_tables(tf.assign(score2=tf.importance[::-1].to_numpy()), score="score2")
    assert (t.importance == t.score2).all() and p.empty and e is None


def test_save_all_and_cli(tables, edges, tmp_path):
    tf, partners = tables
    tf.to_csv(tmp_path / "tf.tsv", sep="\t", index=False)
    partners.to_csv(tmp_path / "partners.tsv.gz", sep="\t", index=False)
    edges.to_csv(tmp_path / "edges.csv", index=False)
    out = tmp_path / "out"
    rc = main(["tfnet", str(tmp_path / "tf.tsv"), "--partners", str(tmp_path / "partners.tsv.gz"), "--edges", str(tmp_path / "edges.csv"),
               "-o", str(out), "--top", "10", "--tfs", "TF00", "--dpi", "80"])
    assert rc == 0
    have = sorted(os.listdir(out))
    for name in ("tf_backbone_top10.pdf", "tf_backbone_top10.png", "tf_heatmap_top10.png", "tf_heatmap_all.pdf", "tf_ranking.png",
                 "tf_bars_top10.pdf", "tf_modules.pdf", "tf_cards_top3.pdf", "tf_card_TF00.png", "tf_partners_of_TF00.tsv",
                 "tf_partners_of_TF00.pdf", "tf_partners_of_TF00.png", "tf_partners_viewer.html"):
        assert name in have, (name, have)
    # an edge list alone: the tables are derived and written next to the figures
    out2 = tmp_path / "out2"
    assert main(["tfnet", "--edges", str(tmp_path / "edges.csv"), "-o", str(out2), "--figures", "backbone,heatmap", "--formats", "png",
                 "--block", "Teff, Arm", "--block", "Tex", "--dpi", "80"]) == 0
    assert sorted(os.listdir(out2)) == ["tf_backbone_top20.png", "tf_heatmap_all.png", "tf_heatmap_top20.png", "tf_importance.tsv",
                                        "tf_partners.tsv"]
    derived = pd.read_csv(out2 / "tf_importance.tsv", sep="\t")
    pd.testing.assert_frame_equal(derived, tf, check_dtype=False)
    assert main(["tfnet", str(tmp_path / "tf.tsv"), "-o", str(tmp_path / "o3"), "--block", "Nope"]) == 1
    assert main(["tfnet", str(tmp_path / "tf.tsv"), "-o", str(tmp_path / "o3"), "--formats", "html"]) == 1
    assert main(["tfnet", str(tmp_path / "tf.tsv"), "-o", str(tmp_path / "o3"), "--figures", "nope"]) == 1
    with pytest.warns(UserWarning, match="cards skipped"):
        files = snv.save_tf_figures(tf, partners, outdir=tmp_path / "o4", figures=["cards", "heatmap"], formats="png", blocks=["Tex"], dpi=80)
    assert files == []


def test_find_partners(tables):
    tf, partners = tables
    found = snv.find_tf_partners(tf, partners, "tf00")                 # case is ignored
    assert set(found.tf) == {"TF00"} and list(pd.unique(found.block)) == BLOCKS
    assert "r" not in found.columns                                    # the partner table has no correlation
    for b in BLOCKS:
        f = found[found.block == b]
        assert {f"TF{i:02d}" for i in range(1, 6)} <= set(f.partner_tf)
        assert f.n_shared.is_monotonic_decreasing                      # strongest first
        row = f[f.partner_tf == "TF01"].iloc[0]
        assert row.regulates == 0.7 and np.isnan(row.regulated_by) and row.sign == 1 and row.same_module and row.n_blocks == 3
    back = snv.find_tf_partners(tf, partners, "TF01", blocks="Tex")
    assert back[back.partner_tf == "TF00"].regulated_by.iloc[0] == 0.7
    anti = snv.find_tf_partners(tf, partners, "TF06")
    assert set(anti[anti.partner_tf == "TF07"].sign) == {-1}
    assert "TF07" not in set(snv.find_tf_partners(tf, partners, "TF06", sign=1).partner_tf)
    assert snv.find_tf_partners(tf, partners, "TF00", n=2).groupby("block").size().max() == 2
    plain = snv.find_tf_partners(None, partners, "TF00")               # the partner table alone
    assert "partner_rank" not in plain.columns and len(plain) == len(found)
    assert snv.find_tf_partners(tf, None, "TF00").empty
    with pytest.raises(ValueError, match="not in the TF or partner table: TF0. Close names: TF"):
        snv.find_tf_partners(tf, partners, "TF0")
    with pytest.raises(ValueError, match="sign must be"):
        snv.find_tf_partners(tf, partners, "TF00", sign=0)


def test_partner_network(tables, tmp_path):
    tf, partners = tables
    total = snv.find_tf_partners(tf, partners, "TF00").groupby("block").size()
    fig = snv.plot_tf_partners(tf, partners, "TF00", tmp_path / "p.pdf", n=3)
    assert (tmp_path / "p.pdf").exists() and len(fig.axes) == 3
    assert [_title(ax) for ax in fig.axes] == [f"{b}: 3 of {total[b]} partners" for b in BLOCKS]
    texts = [t.get_text() for t in fig.axes[0].texts]
    assert "TF00" in texts and len(texts) == 4                         # the centre and three partners
    assert [t.get_text() for t in fig.legends[0].get_texts()][:2] == ["collaborate", "antagonist"]
    fig = snv.plot_tf_partners(tf, partners, "TF00", blocks=["Tex"], n=40, labels={"Tex": "Exhausted"}, highlight=["TF01"])
    assert _title(fig.axes[0]) == f"Exhausted: {total['Tex']} partners"
    lone = tf[(tf.block == "Naive") & (tf.n_partners == 0)].tf.iloc[0]
    with pytest.raises(ValueError, match=f"{lone} has no partner in the partner table in Naive"):
        snv.plot_tf_partners(tf, partners, lone, blocks=["Naive"])
    with pytest.warns(UserWarning, match="partners skipped: TF not in"):
        files = snv.save_tf_figures(tf, partners, outdir=tmp_path / "o", tfs=["Nope"], figures="partners", formats="png", dpi=80)
    assert [os.path.basename(p) for p in files] == ["tf_partners_viewer.html"]          # the viewer needs no TF name


def test_partners_from_matrix(tmp_path):
    rng = np.random.default_rng(1)
    base = rng.normal(size=60)
    mat = pd.DataFrame({"A": base + 0.3 * rng.normal(size=60), "B": base + 0.5 * rng.normal(size=60),
                        "C": -base + 0.8 * rng.normal(size=60), "D": rng.normal(size=60), "flat": 1.0}).T
    mat.columns = [f"s{i}" for i in range(60)]
    pm = snv.tf_partners_from_matrix(mat)
    pairs = {frozenset(x): r for x, r in zip(zip(pm.tf_a, pm.tf_b), pm.r)}
    assert set(pairs) == {frozenset("AB"), frozenset("AC"), frozenset("BC")}
    assert pairs[frozenset("AB")] > 0.7 and pairs[frozenset("AC")] < -0.5 and pm.partner.all() and (pm.n_samples == 60).all()
    np.testing.assert_allclose(pairs[frozenset("AB")], np.corrcoef(mat.loc["A"], mat.loc["B"])[0, 1])
    found = snv.find_tf_partners(None, pm, "A")
    assert list(found.partner_tf) == ["B", "C"] and list(found.sign) == [1, -1] and found.r.abs().is_monotonic_decreasing
    fig = snv.plot_tf_partners(None, pm, "A", tmp_path / "a.png")
    assert _title(fig.axes[0]) == "2 partners"
    assert [t.get_text() for t in fig.legends[0].get_texts()][:2] == ["correlated", "anti-correlated"]
    # within cell types, from a file, rank correlation
    mat.to_csv(tmp_path / "activity.tsv", sep="\t", index_label="tf")
    groups = ["x"] * 30 + ["y"] * 27 + ["z"] * 3
    with pytest.warns(UserWarning, match="z skipped: 3 samples"):
        pg = snv.tf_partners_from_matrix(tmp_path / "activity.tsv", groups=groups, method="spearman")
    assert list(pd.unique(pg.block)) == ["x", "y"] and (pg.n_samples.isin([30, 27])).all()
    assert snv.find_tf_partners(None, pg, "A", blocks="x").partner_tf.iloc[0] == "B"
    with pytest.raises(ValueError, match="more than once"):
        snv.tf_partners_from_matrix(pd.concat([mat, mat.head(1)]))
    with pytest.raises(ValueError, match="method must be"):
        snv.tf_partners_from_matrix(mat, method="kendall")
    with pytest.raises(ValueError, match="60 matrix columns"):
        snv.tf_partners_from_matrix(mat, groups=["x"] * 5)


def test_partners_viewer(tables, tmp_path):
    import json
    import re

    tf, partners = tables
    out = snv.write_tf_partners_html(tf, partners, tmp_path / "v.html", query="tf00", block="Tex", n=7, title="A <b> title")
    text = open(out, encoding="utf-8").read()
    assert "<title>A &lt;b&gt; title</title>" in text and "http" not in text.replace("http://www.w3.org/2000/svg", "")   # offline
    data = json.loads(re.search(r"const D = (\{.*?\});\n", text, re.S).group(1))
    assert data["blocks"] == BLOCKS and data["start"] == {"tf": "TF00", "block": "Tex", "n": 7, "view": "tf", "top": 15, "per": 5}
    assert not data["useR"] and data["hasShared"] and data["hasTf"]
    for b in BLOCKS:
        nodes, pairs = data["nodes"][b], data["pairs"][b]
        assert len(pairs["a"]) == int((partners.partner & (partners.block == b)).sum())
        assert len({len(v) for v in pairs.values()}) == 1 and len({len(v) for v in nodes.values()}) == 1
        i, j = nodes["name"].index("TF00"), nodes["name"].index("TF01")
        k = [n for n, (a, c) in enumerate(zip(pairs["a"], pairs["b"])) if {a, c} == {i, j}][0]
        assert (pairs["ab"][k] if pairs["a"][k] == i else pairs["ba"][k]) == 0.7 and pairs["sign"][k] == 1
        found = snv.find_tf_partners(tf, partners, "TF00", blocks=b)
        mine = {nodes["name"][c if a == i else a] for a, c in zip(pairs["a"], pairs["b"]) if i in (a, c)}
        assert mine == set(found.partner_tf)
    # a correlation table alone
    pm = pd.DataFrame({"tf_a": ["A", "A", "B"], "tf_b": ["B", "C", "C"], "r": [0.9, -0.6, -0.5]})
    text = open(snv.write_tf_partners_html(None, pm, tmp_path / "r.html"), encoding="utf-8").read()
    data = json.loads(re.search(r"const D = (\{.*?\});\n", text, re.S).group(1))
    assert data["useR"] and not data["hasShared"] and not data["hasTf"] and data["pairs"][""]["sign"] == [1, -1, -1]
    assert data["start"]["tf"] is None
    # the Top TFs view: every cell type also holds its best-ranked TFs, with or without a partner
    for b in BLOCKS:
        best = list(tf[tf.block == b].sort_values("rank").tf.head(50))
        assert set(best) <= set(json.loads(re.search(r"const D = (\{.*?\});\n", open(out, encoding="utf-8").read(), re.S).group(1))["nodes"][b]["name"])
    text = open(snv.write_tf_partners_html(tf, partners, tmp_path / "t.html", view="top", top=99, per_tf=3), encoding="utf-8").read()
    start = json.loads(re.search(r"const D = (\{.*?\});\n", text, re.S).group(1))["start"]
    assert start["view"] == "top" and start["top"] == 50 and start["per"] == 3 and "Top TFs" in text
    with pytest.raises(ValueError, match="view must be"):
        snv.write_tf_partners_html(tf, partners, tmp_path / "x.html", view="all")
    with pytest.raises(ValueError, match="cell type not in the partner table: Nope"):
        snv.write_tf_partners_html(tf, partners, tmp_path / "x.html", block="Nope")
    with pytest.raises(ValueError, match="no pair with partner = True"):
        snv.write_tf_partners_html(tf, None, tmp_path / "x.html")
