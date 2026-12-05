"""Regression tests for the errors found in the 2026-12-01 review (item numbers in the test names)."""
import inspect
import json
import os
import subprocess
import sys

import pandas as pd
import pytest
import requests

import simpnetworkviz as snv
from simpnetworkviz import genesets
from simpnetworkviz.cli import main
from simpnetworkviz.genesets import demo_path
from simpnetworkviz.pathmap import save_map
from simpnetworkviz.singlecell import markers_to_conditions

DEMO_GENES = demo_path("demo_genes.tsv")


@pytest.fixture(scope="module")
def gene_sets():
    return snv.load_gene_sets("demo")


@pytest.fixture(scope="module")
def gene_values():
    return snv.read_gene_list(DEMO_GENES)


@pytest.fixture()
def no_network(monkeypatch):
    """Every HTTP request fails, as on a machine without internet."""
    def refuse(*args, **kwargs):
        raise requests.exceptions.ConnectionError("no network in this test")

    monkeypatch.setattr(requests, "get", refuse)
    monkeypatch.setattr(requests, "post", refuse)


def _one_line_error(capsys):
    captured = capsys.readouterr()
    lines = [l for l in captured.err.splitlines() if l.strip()]
    assert len(lines) == 1 and lines[0].startswith("error: "), captured.err
    assert "Traceback" not in captured.err + captured.out
    return lines[0]


def _markers_file(tmp_path, gene_values):
    rows = ["gene,cluster,avg_log2FC,p_val_adj"]
    rows += [f"{g},{'A' if v > 0 else 'B'},{abs(v)},0.001" for g, v in gene_values.items()]
    p = tmp_path / "markers.csv"
    p.write_text("\n".join(rows) + "\n")
    return p


# ---------------------------------------------------------------- item 1: GSEA and --background

def test_item01_gsea_background_restricts_the_ranking(gene_values, gene_sets):
    ranked = list(gene_values)
    keep = ranked[::2]
    full = snv.gsea_prerank(gene_values, gene_sets, min_size=5, n_perm=200)
    restricted = snv.gsea_prerank(gene_values, gene_sets, min_size=5, n_perm=200, background=keep)
    by_hand = snv.gsea_prerank({g: gene_values[g] for g in keep}, gene_sets, min_size=5, n_perm=200)
    assert (full["query_size"] == len(ranked)).all() and (restricted["query_size"] == len(keep)).all()
    pd.testing.assert_frame_equal(restricted, by_hand)
    # a background that contains every ranked gene changes nothing
    pd.testing.assert_frame_equal(snv.gsea_prerank(gene_values, gene_sets, min_size=5, n_perm=200,
                                                   background=ranked + ["NOT_RANKED"]), full)
    with pytest.raises(ValueError, match="background"):
        snv.gsea_prerank(gene_values, gene_sets, min_size=5, n_perm=50, background=["NOT_A_GENE"])


def test_item01_background_reaches_gsea_from_every_entry_point(gene_values, gene_sets, tmp_path):
    keep = list(gene_values)[::2]
    table = snv.analyze_genes(gene_values, gene_sets, method="gsea", background=keep, min_size=5, n_perm=100)
    assert (table["query_size"] == len(keep)).all()
    cmp = snv.compare_conditions({"A": gene_values, "B": gene_values}, gene_sets, method="gsea", background=keep,
                                 min_size=5, n_perm=100)
    assert (cmp["query_size"] == len(keep)).all()
    bg = tmp_path / "bg.txt"
    bg.write_text("\n".join(keep) + "\n")
    out = tmp_path / "gsea.csv"
    assert main(["enrich", DEMO_GENES, "--library", "demo", "--method", "gsea", "--min-size", "5",
                 "--permutations", "100", "--background", str(bg), "-o", str(out)]) == 0
    assert (pd.read_csv(out)["query_size"] == len(keep)).all()


# ---------------------------------------------------------------- item 4: map method names

def test_item04_unknown_map_method_is_a_clear_error(gene_sets):
    with pytest.raises(ValueError, match="'auto', 'umap' or 'tsne'"):
        snv.build_pathway_map(gene_sets, method="spectral")


# ---------------------------------------------------------------- items 10, 11: snv markers

def test_item10_markers_rejects_gsea_cleanly(gene_values, tmp_path, capsys):
    markers = _markers_file(tmp_path, gene_values)
    with pytest.raises(SystemExit) as exc:
        main(["markers", str(markers), "--library", "demo", "--method", "gsea", "-o", str(tmp_path / "o")])
    assert str(exc.value).startswith("error: ") and "over-representation" in str(exc.value)
    assert not (tmp_path / "o").exists()
    # the default (and an explicit --method ora) still runs
    assert main(["markers", str(markers), "--library", "demo", "--method", "ora", "--formats", "csv",
                 "--gene-network", "none", "-o", str(tmp_path / "ok")]) == 0
    assert (tmp_path / "ok" / "enrichment.csv").exists()


def test_item11_missing_cluster_message_lists_the_real_clusters(gene_values, tmp_path):
    markers = _markers_file(tmp_path, gene_values)
    with pytest.raises(ValueError, match=r"\['Z'\]. Available: \['A', 'B'\]"):
        markers_to_conditions(str(markers), clusters=["A", "Z"])
    assert set(markers_to_conditions(str(markers), clusters=["A"])) == {"A"}


# ---------------------------------------------------------------- item 12: --species in snv enrich

def test_item12_enrich_passes_species_to_msigdb(gene_sets, tmp_path, monkeypatch):
    asked = []

    def fake_fetch(collection, species="human", **kwargs):
        asked.append((collection, species))
        return gene_sets

    monkeypatch.setattr(genesets, "fetch_msigdb", fake_fetch)
    assert main(["enrich", DEMO_GENES, "--msigdb", "Hallmark", "--species", "mouse", "-o", str(tmp_path / "e.csv")]) == 0
    assert asked == [("Hallmark", "mouse")]
    snv.analyze_genes(["MCM2", "MCM3", "PCNA"], "msigdb:Hallmark", species="mouse")
    snv.compare_conditions({"A": ["MCM2", "MCM3"], "B": ["PCNA", "CDK1"]}, "msigdb:Hallmark", species="mouse")
    assert asked[1:] == [("Hallmark", "mouse")] * 2


# ---------------------------------------------------------------- item 13: mistyped GMT path

@pytest.mark.parametrize("source", ["nope/missing.gmt", "missing_file.gmt", "./typo.txt"])
def test_item13_missing_gmt_is_file_not_found_not_an_enrichr_request(source, monkeypatch):
    def must_not_be_called(*args, **kwargs):
        raise AssertionError("a file path was sent to Enrichr")

    monkeypatch.setattr(requests, "get", must_not_be_called)
    with pytest.raises(FileNotFoundError) as exc:
        snv.load_gene_sets(source)
    assert exc.value.filename == source


# ---------------------------------------------------------------- item 14: snv map into a new folder

def test_item14_map_is_saved_into_a_new_folder(gene_sets, tmp_path):
    pytest.importorskip("sklearn")
    pmap = snv.build_pathway_map(gene_sets, method="tsne")
    target = tmp_path / "new" / "deeper" / "map.csv"
    save_map(pmap, str(target))
    assert len(snv.load_map(str(target))) == len(pmap)
    out = tmp_path / "cli_new" / "map.csv"
    assert main(["map", "--library", "demo", "--method", "tsne", "-o", str(out), "--dpi", "50"]) == 0
    assert out.exists() and out.with_suffix(".pdf").exists()


# ---------------------------------------------------------------- item 16: same output whatever PYTHONHASHSEED

_DETERMINISM_SCRIPT = r"""
import json
import simpnetworkviz as snv
from simpnetworkviz.genesets import demo_path

gs = snv.load_gene_sets("demo")
genes = snv.read_gene_list(demo_path("demo_genes.tsv"))
table = snv.analyze_genes(genes, gs)
out = {}
for method in ("mcl", "louvain", "greedy", "label_propagation", "hierarchical", "components"):
    net = snv.build_pathway_network(table, gs, similarity_cutoff=0.3, cluster_method=method)
    out[method] = {"labels": {str(k): v for k, v in net.group_labels.items()}, "groups": net.groups,
                   "pos": {k: list(v) for k, v in net.pos.items()}, "members": net.cluster_table()["members"].tolist()}
    if method == "mcl":
        gnet = snv.build_gene_network(net, gs, gene_values=genes)
        out["gene"] = {"groups": gnet.groups, "pos": {k: list(v) for k, v in gnet.pos.items()}}
print(json.dumps(out, sort_keys=True))
"""


def test_item16_networks_do_not_depend_on_pythonhashseed():
    outputs = []
    for hash_seed in ("1", "2", "3", "random"):
        env = dict(os.environ, PYTHONHASHSEED=hash_seed, MPLBACKEND="Agg")
        res = subprocess.run([sys.executable, "-c", _DETERMINISM_SCRIPT], env=env, capture_output=True, text=True)
        assert res.returncode == 0, res.stderr
        outputs.append(res.stdout)
    assert all(o == outputs[0] for o in outputs[1:]), "cluster labels, members or coordinates changed with PYTHONHASHSEED"
    mcl = json.loads(outputs[0])["mcl"]
    # The two top pathways of cluster 1 tie on FDR and size; the better connected one names the cluster,
    # which is the label shown in the README figure.
    assert mcl["labels"]["1"] == "Extracellular matrix organization"
    assert mcl["members"][0].startswith("REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION; HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION")


# ---------------------------------------------------------------- item 17: run_params.json

def test_item17_run_params_records_only_the_arguments(gene_values, gene_sets, tmp_path):
    snv.run_pipeline(genes=gene_values, gene_sets=gene_sets, background=list(gene_values), outdir=str(tmp_path),
                     similarity_cutoff=0.3, formats=("csv", "png"), dpi=50)
    params = json.load(open(tmp_path / "run_params.json"))
    allowed = set(inspect.signature(snv.run_pipeline).parameters) | {"simpnetworkviz", "date"}
    assert set(params) == allowed
    assert params["genes"] == f"<{len(gene_values)} genes>" and params["gene_sets"] == f"<{len(gene_sets)} gene sets>"
    assert params["background"] == f"<{len(gene_values)} genes>"
    assert params["similarity_cutoff"] == 0.3 and params["formats"] == ["csv", "png"]


# ---------------------------------------------------------------- item 8: no network

def test_item08_library_download_without_network(no_network, tmp_path, monkeypatch, gene_sets):
    monkeypatch.setenv("SIMPNETWORKVIZ_CACHE", str(tmp_path))
    with pytest.raises(genesets.DownloadError, match="Enrichr library 'Reactome_2022'.*--gmt FILE") as exc:
        snv.load_gene_sets("Reactome_2022")
    assert str(tmp_path) in str(exc.value)
    with pytest.raises(genesets.DownloadError, match="MSigDB collection 'Hallmark'"):
        snv.load_gene_sets("msigdb:Hallmark")
    # a library that is already in the cache folder needs no network
    snv.write_gmt(gene_sets, tmp_path / "My_Cached_Library.gmt")
    assert snv.load_gene_sets("My_Cached_Library") == gene_sets


def test_item08_cli_reports_no_network_in_one_line(no_network, tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("SIMPNETWORKVIZ_CACHE", str(tmp_path / "cache"))
    assert main(["run", DEMO_GENES, "--library", "Reactome_2022", "-o", str(tmp_path / "o")]) == 1
    assert "Could not download Enrichr library 'Reactome_2022'" in _one_line_error(capsys)
    assert not (tmp_path / "o").exists()


def test_item08_item15_string_failure_leaves_no_partial_networks(no_network, tmp_path, capsys):
    out = tmp_path / "o"
    assert main(["run", DEMO_GENES, "--library", "demo", "--gene-network", "string", "-o", str(out)]) == 1
    assert "Could not query STRING" in _one_line_error(capsys)
    assert sorted(p.name for p in out.iterdir()) == ["enrichment.csv"]


# ---------------------------------------------------------------- item 9: one-line errors, --debug

def test_item09_user_errors_are_one_line_and_exit_1(tmp_path, capsys):
    assert main(["run", str(tmp_path / "missing.txt"), "--library", "demo", "-o", str(tmp_path / "o")]) == 1
    assert "file not found" in _one_line_error(capsys) and not (tmp_path / "o").exists()
    fake = tmp_path / "fake.txt"
    fake.write_text("FAKE1\nFAKE2\nFAKE3\n")
    assert main(["run", str(fake), "--library", "demo", "-o", str(tmp_path / "o2"), "--formats", "csv"]) == 1
    assert "No pathways left to plot" in _one_line_error(capsys)
    noscore = tmp_path / "genes.txt"
    noscore.write_text("MCM2\nMCM3\nPCNA\n")
    assert main(["enrich", str(noscore), "--library", "demo", "--method", "gsea", "-o", str(tmp_path / "e.csv")]) == 1
    assert "GSEA needs a ranked table" in _one_line_error(capsys)


def test_item09_debug_flag_shows_the_exception(tmp_path, monkeypatch):
    missing = str(tmp_path / "missing.txt")
    for argv in (["--debug", "run", missing, "--library", "demo"], ["run", missing, "--library", "demo", "--debug"]):
        with pytest.raises(FileNotFoundError):
            main(argv)
    monkeypatch.setenv("SNV_DEBUG", "1")
    with pytest.raises(FileNotFoundError):
        main(["run", missing, "--library", "demo"])


# ---------------------------------------------------------------- item 15: inputs are checked first

def test_item15_missing_map_fails_before_anything_is_written(gene_values, gene_sets, tmp_path):
    out = tmp_path / "o"
    with pytest.raises(FileNotFoundError):
        snv.run_pipeline(genes=gene_values, gene_sets=gene_sets, outdir=str(out), pathway_map=str(tmp_path / "no_map.csv"))
    assert not out.exists()
    with pytest.raises(SystemExit) as exc:
        main(["run", DEMO_GENES, "--library", "demo", "--map", str(tmp_path / "no_map.csv"), "-o", str(out)])
    assert "--map file not found" in str(exc.value) and not out.exists()


# ---------------------------------------------------------------- items 18, 19: --formats and the closing message

def test_item18_unknown_format_is_rejected(tmp_path):
    with pytest.raises(SystemExit) as exc:
        main(["run", DEMO_GENES, "--library", "demo", "--formats", "csv,xlsx", "-o", str(tmp_path / "o")])
    assert "unknown output format(s): xlsx" in str(exc.value) and not (tmp_path / "o").exists()


def test_item18_item19_every_figure_follows_formats(tmp_path, capsys):
    out = tmp_path / "o"
    assert main(["run", DEMO_GENES, "--library", "demo", "--cutoff", "0.3", "--formats", "jpg,csv", "--dpi", "50",
                 "-o", str(out)]) == 0
    for stem in ("pathway_network", "gene_network", "gene_pathway_network", "cluster_barplot"):
        assert (out / f"{stem}.jpg").exists(), stem
    printed = capsys.readouterr().out
    assert "Results written to" in printed and ".html" not in printed and ".cyjs" not in printed


# ---------------------------------------------------------------- item 22: GSEA comparison without scores

def test_item22_compare_gsea_without_scores_names_the_problem(gene_sets):
    with pytest.raises(ValueError, match="GSEA needs a ranked table for condition 'A'"):
        snv.compare_conditions({"A": ["MCM2", "MCM3"], "B": ["CDK1"]}, gene_sets, method="gsea")
    with pytest.raises(ValueError, match="GSEA needs a ranked table"):
        snv.compare_conditions({"A": {"MCM2": None, "MCM3": None}}, gene_sets, method="gsea")
