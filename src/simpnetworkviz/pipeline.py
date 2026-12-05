"""One-call workflows used by the CLI and the GUI."""
from __future__ import annotations

import json
import os
from datetime import datetime
from typing import Dict, Iterable, Optional, Sequence

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .compare import compare_conditions, enrichment_matrix, is_comparison
from .enrichment import enrich, enrich_updown, split_by_sign, table_from_pathways
from .genesets import GeneSets, load_gene_sets
from .export import IMAGE_FORMATS
from .network import Network, build_gene_network, build_library_network, build_pathway_network
from .plotting import plot_cluster_barplot


def analyze_genes(
    genes,
    gene_sets="demo",
    background: Optional[Iterable[str]] = None,
    split_updown: bool = True,
    method: str = "ora",
    species: str = "human",
    **enrich_kwargs,
) -> pd.DataFrame:
    """Enrichment for a gene list or ``{gene: log2FC}`` dict.

    ``method="ora"``: hypergeometric test. With fold changes and
    ``split_updown=True``, up- and down-regulated genes are tested separately so
    the network can be colored red/blue.

    ``method="gsea"``: preranked GSEA on the ``{gene: score}`` values (all
    measured genes with their statistic, not only the significant ones). A
    ``background`` restricts the ranked list to those genes before scoring.

    ``species`` (``"human"``/``"mouse"``) selects MSigDB collections when
    ``gene_sets`` names one (``"msigdb:Hallmark"``).
    """
    gs = gene_sets if isinstance(gene_sets, dict) else load_gene_sets(gene_sets, species=species)
    if method == "gsea":
        from .gsea import gsea_prerank, has_scores

        if not has_scores(genes):
            raise ValueError("GSEA needs a ranked table: gene + statistic (log2FC, t, stat ...) for all measured genes.")
        return gsea_prerank({g: v for g, v in genes.items() if v is not None}, gs, background=background, **enrich_kwargs)
    if isinstance(genes, dict):
        parts = split_by_sign(genes) if split_updown else None
        if parts and parts[0] and parts[1]:
            return enrich_updown(parts[0], parts[1], gs, background=background, **enrich_kwargs)
        if parts and (parts[0] or parts[1]):
            enrich_kwargs.setdefault("direction", "up" if parts[0] else "down")
        genes = list(genes)
    return enrich(genes, gs, background=background, **enrich_kwargs)


def _merge_gene_values(conditions: Dict[str, object]) -> Optional[Dict[str, Optional[float]]]:
    """Union of the genes of all conditions; value = mean log2FC where available."""
    vals: Dict[str, list] = {}
    for genes in conditions.values():
        if isinstance(genes, pd.DataFrame):
            continue
        items = genes.items() if isinstance(genes, dict) else [(g, None) for g in genes]
        for g, v in items:
            vals.setdefault(g, [])
            if v is not None and v == v:
                vals[g].append(float(v))
    if not vals:
        return None
    return {g: (float(np.mean(v)) if v else None) for g, v in vals.items()}


def _map_rc(map_style: str):
    """Matplotlib settings for the map figures: the journal style, or nothing."""
    import contextlib

    import matplotlib

    if map_style != "nature":
        return contextlib.nullcontext()
    from .tfnet import NATURE_RC

    return matplotlib.rc_context(NATURE_RC)


def _map_methods(map_method) -> list:
    """``map_method`` of :func:`run_pipeline` as a list of embeddings: None, a name, ``"both"`` or several names."""
    if map_method is None or map_method is False:
        return []
    names = ["tsne", "umap"] if map_method == "both" else ([map_method] if isinstance(map_method, str) else list(map_method))
    bad = [m for m in names if m not in ("umap", "tsne")]
    if bad or not names:
        raise ValueError(f"Unknown map method {', '.join(map(repr, bad)) or map_method!r}: use 'umap', 'tsne' or 'both'.")
    return list(dict.fromkeys(names))


def run_pipeline(
    genes=None,
    enrichment=None,
    pathways: Optional[Sequence[str]] = None,
    conditions: Optional[Dict[str, object]] = None,
    gene_sets="demo",
    outdir: str = "snv_output",
    background: Optional[Iterable[str]] = None,
    method: str = "ora",
    fdr_cutoff: float = 0.05,
    max_pathways: int = 100,
    similarity_cutoff: float = 0.375,
    similarity_metric: str = "combined",
    use_full_gene_sets: bool = True,
    cluster_method: str = "mcl",
    cluster_kwargs: Optional[dict] = None,
    library_network: bool = False,
    gene_network_mode: str = "shared",
    color_by: str = "auto",
    formats: Sequence[str] = ("pdf", "svg", "html", "cyjs", "graphml", "csv"),
    title: Optional[str] = None,
    js_path: Optional[str] = None,
    seed: int = 0,
    dpi: int = 300,
    split_updown: bool = True,
    gene_network_kwargs: Optional[dict] = None,
    enrich_kwargs: Optional[dict] = None,
    pathway_map=None,
    map_method=None,
    map_kwargs: Optional[dict] = None,
    map_style: str = "default",
    map_js_path: Optional[str] = None,
    species: str = "human",
) -> Dict[str, object]:
    """Gene list / enrichment table / pathway list / conditions -> networks + figures on disk.

    Exactly one of ``genes`` (list or ``{gene: log2FC}``), ``enrichment`` (table
    or path), ``pathways`` (names in ``gene_sets``) or ``conditions``
    (``{name: genes}``, see :func:`~simpnetworkviz.compare.compare_conditions`)
    is the starting point; ``genes`` may also be given with the others to color
    gene nodes.

    ``method``: ``"ora"`` or ``"gsea"`` (``genes``/``conditions`` must then carry
    scores for all measured genes). ``library_network=True`` draws every pathway
    of the library and highlights the enriched ones. ``cluster_kwargs`` passes
    ``categories``, ``themes``, ``louvain_resolution``, ``mcl_inflation`` or
    ``hierarchical_threshold`` to :func:`build_pathway_network`. ``pathway_map``
    (a map table or the CSV path from :func:`~simpnetworkviz.pathmap.build_pathway_map`)
    adds ``pathway_map.pdf`` with the enriched pathways highlighted on the fixed
    library map, plus ``pathway_map_hits.csv`` and ``pathway_map_regions.csv``.
    ``map_method`` (``"umap"``, ``"tsne"`` or ``"both"``) builds that map here, from
    ``gene_sets``, instead of reading one: every gene set of the library is embedded
    in 2-D (``map_kwargs`` goes to :func:`~simpnetworkviz.pathmap.build_pathway_map`)
    and saved as ``library_map_<method>.csv``, to reuse with ``pathway_map``. With
    more than one map the files are named ``pathway_map_<method>.*``. ``map_style="nature"``
    draws the map figures for a journal page (see :func:`~simpnetworkviz.pathmap.plot_pathway_map`),
    and ``map_js_path`` (a local ``plotly.min.js``) makes the interactive map work offline.
    ``species`` (``"human"``/``"mouse"``) selects MSigDB collections given as
    ``"msigdb:NAME"`` in ``gene_sets``.
    """
    params = _collect_params(locals())
    # Read every input before anything is written, so a bad path cannot leave a half-filled folder.
    gs: Optional[GeneSets] = None
    if gene_sets is not None:
        gs = gene_sets if isinstance(gene_sets, dict) else load_gene_sets(gene_sets, species=species)
    maps: Dict[str, pd.DataFrame] = {}                       # file-name suffix -> library map
    if pathway_map is not None:
        from .pathmap import load_map

        maps["given"] = pathway_map if isinstance(pathway_map, pd.DataFrame) else load_map(pathway_map)
    map_methods = _map_methods(map_method)
    if map_style not in ("default", "nature"):
        raise ValueError(f"Unknown map style {map_style!r}: use 'default' or 'nature'.")
    if map_js_path and not os.path.exists(map_js_path):
        raise FileNotFoundError(2, "No such file", str(map_js_path))
    if map_methods:
        if gs is None:
            raise ValueError("map_method needs the gene sets (gene_sets=...) to build the library map from")
        from .pathmap import build_pathway_map

        for m in map_methods:                                # built before anything is written: a failure leaves no folder
            maps[m] = build_pathway_map(gs, method=m, seed=seed, **(map_kwargs or {}))
    if js_path and not os.path.exists(js_path):
        raise FileNotFoundError(2, "No such file", str(js_path))
    gene_values = genes if isinstance(genes, dict) else ({g: None for g in genes} if genes else None)
    enrich_kwargs = dict(enrich_kwargs or {})

    if conditions:
        table = compare_conditions(conditions, gs, background=background, method=method, split_updown=split_updown, **enrich_kwargs)
        os.makedirs(outdir, exist_ok=True)
        table.to_csv(os.path.join(outdir, "enrichment.csv"), index=False)
        if is_comparison(table):
            enrichment_matrix(table, fdr_cutoff=fdr_cutoff).to_csv(os.path.join(outdir, "enrichment_matrix.csv"))
        if gene_values is None:
            gene_values = _merge_gene_values(conditions)
    elif enrichment is not None:
        table = enrichment
    elif pathways is not None:
        if gs is None:
            raise ValueError("A pathway list needs gene sets (library name or GMT) to look up the pathway genes.")
        table = table_from_pathways(pathways, gs, query=list(gene_values) if gene_values else None)
        fdr_cutoff = None
    elif gene_values:
        table = analyze_genes(gene_values, gs, background=background, split_updown=split_updown, method=method, **enrich_kwargs)
        os.makedirs(outdir, exist_ok=True)
        table.to_csv(os.path.join(outdir, "enrichment.csv"), index=False)
        if method == "gsea":
            # The gene network should show leading-edge genes, not every ranked gene.
            lead = {g for s in table.loc[table["fdr"] <= (fdr_cutoff or 1), "genes"] for g in str(s).split(";") if g}
            gene_values = {g: v for g, v in gene_values.items() if g in lead}
    else:
        raise ValueError("Provide genes, an enrichment table, a list of pathways or conditions.")

    net_kwargs = dict(similarity_cutoff=similarity_cutoff, similarity_metric=similarity_metric,
                      use_full_gene_sets=use_full_gene_sets, cluster_method=cluster_method, seed=seed, **(cluster_kwargs or {}))
    if library_network:
        if gs is None:
            raise ValueError("library_network=True needs gene sets (library name or GMT).")
        pnet = build_library_network(table, gs, fdr_cutoff=fdr_cutoff, max_pathways=max(max_pathways, 400), **net_kwargs)
    else:
        pnet = build_pathway_network(table, gs, fdr_cutoff=fdr_cutoff, max_pathways=max_pathways, **net_kwargs)
    # Build the gene networks before saving anything: a failed STRING query then leaves no partial network files.
    gnet = cnet = None
    if gene_network_mode:
        gkw = dict(gene_network_kwargs or {})
        if library_network:
            # Only the highlighted (enriched) pathways contribute genes.
            gkw.setdefault("pathways", [n for n, d in pnet.graph.nodes(data=True) if d.get("highlight")])
        gnet = build_gene_network(pnet, gs, mode=gene_network_mode, gene_values=gene_values, seed=seed, **gkw)
        if gene_network_mode != "cnet":
            gkw.pop("max_genes", None)
            gkw.pop("string_species", None)
            cnet = build_gene_network(pnet, gs, mode="cnet", gene_values=gene_values, seed=seed, **gkw)

    files = {"pathway_network": pnet.save(outdir, "pathway_network", formats, title=title, color_by=color_by, js_path=js_path, dpi=dpi)}
    fig = plot_cluster_barplot(pnet, None, dpi=dpi)
    if fig is not None:
        for fmt in IMAGE_FORMATS:
            if fmt in formats:
                fig.savefig(os.path.join(outdir, f"cluster_barplot.{fmt}"), dpi=dpi, facecolor="white")
        plt.close(fig)

    result = {"enrichment": table, "pathway_network": pnet, "files": files}
    if maps:
        from .pathmap import map_hits, plot_pathway_map, region_summary, save_map

        if not isinstance(table, pd.DataFrame):
            from .enrichment import read_enrichment

            table = read_enrichment(table)
        for key, pmap in maps.items():
            stem = "pathway_map" if len(maps) == 1 else f"pathway_map_{key}"
            if key != "given":
                save_map(pmap, os.path.join(outdir, f"library_map_{key}.csv"))
            hits = map_hits(pmap, table, fdr_cutoff)
            hits.to_csv(os.path.join(outdir, f"{stem}_hits.csv"), index=False)
            region_summary(pmap, hits).to_csv(os.path.join(outdir, f"{stem}_regions.csv"), index=False)
            files[stem] = {}
            if "html" in formats:
                from .maphtml import write_map_html

                files[stem]["html"] = write_map_html(pmap, os.path.join(outdir, f"{stem}.html"), table,
                                                     fdr_cutoff=fdr_cutoff, title=title, js_path=map_js_path)
            with _map_rc(map_style):                           # the journal style must also cover savefig (editable PDF text)
                fig = plot_pathway_map(pmap, table, None, fdr_cutoff=fdr_cutoff, title=title, dpi=dpi, style=map_style)
                for fmt in IMAGE_FORMATS:
                    if fmt in formats:
                        p = os.path.join(outdir, f"{stem}.{fmt}")
                        fig.savefig(p, dpi=dpi, facecolor="white", bbox_inches="tight")
                        files[stem][fmt] = p
                plt.close(fig)
            result.setdefault("pathway_map_hits", hits)
            if key != "given":
                files[stem]["map"] = os.path.join(outdir, f"library_map_{key}.csv")
        files.setdefault("pathway_map", files[next(k for k in files if k.startswith("pathway_map"))])
    if gnet is not None:
        files["gene_network"] = gnet.save(outdir, "gene_network", formats, color_by="auto", js_path=js_path, dpi=dpi)
        result["gene_network"] = gnet
    if cnet is not None:
        files["gene_pathway_network"] = cnet.save(outdir, "gene_pathway_network", formats, color_by="auto", js_path=js_path, dpi=dpi)
        result["gene_pathway_network"] = cnet
    _write_params(outdir, params)
    return result


#: Arguments of :func:`run_pipeline` whose value is data: only their size goes into ``run_params.json``.
_SIZE_ONLY = {"genes": "genes", "pathways": "pathways", "background": "genes", "gene_sets": "gene sets"}


def _collect_params(arguments: dict) -> dict:
    """The arguments of a :func:`run_pipeline` call in a JSON-friendly form (inputs summarised by size)."""
    out = {}
    for k, v in arguments.items():
        if isinstance(v, pd.DataFrame):
            v = f"<table with {len(v)} rows>"
        elif k == "conditions" and isinstance(v, dict):
            v = {str(a): (f"<{len(b)} genes>" if isinstance(b, (dict, list, set, tuple, pd.Series)) else
                          f"<table with {len(b)} rows>" if isinstance(b, pd.DataFrame) else str(b)) for a, b in v.items()}
        elif k in _SIZE_ONLY and isinstance(v, (dict, list, tuple, set, pd.Series)):
            v = f"<{len(v)} {_SIZE_ONLY[k]}>"
        elif isinstance(v, dict):
            v = {str(a): str(b) for a, b in v.items()}
        elif isinstance(v, (list, tuple, set)):
            v = list(v)
        elif v is not None and not isinstance(v, (str, int, float, bool)):
            v = str(v)
        out[k] = v
    return out


def _write_params(outdir, params):
    """Record the settings of a run (``run_params.json``) for reproducibility."""
    from . import __version__

    out = {"simpnetworkviz": __version__, "date": datetime.now().isoformat(timespec="seconds")}
    out.update(params)
    with open(os.path.join(outdir, "run_params.json"), "w") as fh:
        json.dump(out, fh, indent=2)
