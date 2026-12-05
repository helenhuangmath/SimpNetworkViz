"""Command line interface: ``simpnetworkviz`` (alias ``snv``)."""
from __future__ import annotations

import argparse
import os
import sys

from . import __version__
from .enrichment import read_enrichment, read_pathway_list
from .export import OUTPUT_FORMATS
from .genesets import POPULAR_LIBRARIES, demo_path, load_gene_sets, read_gene_list, species_taxon
from .network import CLUSTER_METHODS, read_category_file, read_theme_file
from .pipeline import analyze_genes, run_pipeline
from .tfnet import TF_FIGURES

EPILOG = """examples:
  snv demo                                              # try it with bundled data
  snv run genes.txt --library MSigDB_Hallmark_2020      # genes -> enrichment -> networks
  snv run degs.csv --library KEGG_2021_Human,Reactome_2022 --background measured.txt
  snv run deseq2_all_genes.csv --method gsea --library MSigDB_Hallmark_2020   # preranked GSEA
  snv run --enrichment clusterprofiler_result.csv --gmt c2.cp.v2024.gmt
  snv run --pathways my_pathways.txt --library GO_Biological_Process_2023
  snv run genes.txt --library MSigDB_Hallmark_2020 --whole-library            # all 50 hallmarks, hits highlighted
  snv compare KO=ko_degs.csv WT=wt_degs.csv --library Reactome_2022           # pie-chart nodes
  snv markers seurat_markers.csv --library MSigDB_Hallmark_2020 --whole-library
  snv map --gmt m5.go.bp.v2025.1.Mm.symbols.gmt -o gobp_map.csv       # once per library
  snv run genes.txt --gmt m5.go.bp.v2025.1.Mm.symbols.gmt --map gobp_map.csv   # hits on the fixed map
  snv run genes.txt --library GO_Biological_Process_2023 --map-view umap     # build the map and draw the hits in one step
  snv enrich genes.txt --gmt h.all.v2024.1.Hs.symbols.gmt -o enrichment.csv
  snv tfnet tf_importance.tsv --partners tf_partners.tsv.gz --edges tf_edges.tsv.gz   # TF network figures per cell type
  snv libraries
"""


def _add_network_args(p):
    p.add_argument("-o", "--outdir", default="snv_output", help="output folder (default: snv_output)")
    p.add_argument("--fdr", type=float, default=0.05, help="FDR cutoff for pathways (default 0.05)")
    p.add_argument("--max-pathways", type=int, default=100,
                   help="max pathways in the network (default 100); with --whole-library the limit is never below 400")
    p.add_argument("--similarity", choices=["combined", "jaccard", "overlap"], default="combined",
                   help="gene-set similarity metric (default combined = EnrichmentMap default)")
    p.add_argument("--similarity-genes", choices=["full", "hits"], default="full",
                   help="compare full gene sets (EnrichmentMap default) or only the hit genes")
    p.add_argument("--cutoff", type=float, default=0.375, help="similarity cutoff for edges (default 0.375)")
    p.add_argument("--cluster", choices=list(CLUSTER_METHODS), default="mcl",
                   help="grouping: mcl (AutoAnnotate default), louvain, greedy, label_propagation, hierarchical, "
                        "components, category (by source/--categories), keyword (--themes), none")
    p.add_argument("--categories", help="TSV 'pathway<TAB>category' for --cluster category (default: name prefix)")
    p.add_argument("--themes", help="TSV 'theme<TAB>keyword1,keyword2' for --cluster keyword")
    p.add_argument("--resolution", type=float, default=1.0, help="louvain/greedy resolution (higher = more clusters)")
    p.add_argument("--inflation", type=float, default=2.0, help="MCL inflation (higher = more clusters)")
    p.add_argument("--linkage-threshold", type=float, default=None, help="hierarchical: max average distance, 1-similarity (default 1 - cutoff)")
    p.add_argument("--whole-library", action="store_true",
                   help="draw every pathway of the library and highlight the enriched ones "
                        "(libraries above max(--max-pathways, 400) sets are trimmed to the enriched plus the largest others)")
    p.add_argument("--map", metavar="MAP.csv", default=None,
                   help="library map from 'snv map': also draw the enriched pathways on it (pathway_map.pdf)")
    p.add_argument("--map-view", choices=["umap", "tsne", "both"], default=None,
                   help="build the global map of the whole library here (UMAP, t-SNE or both) and draw the enriched "
                        "pathways on it: pathway_map.pdf and the interactive pathway_map.html. The map is saved as "
                        "library_map_<method>.csv, to reuse with --map")
    p.add_argument("--map-style", choices=["default", "nature"], default="default",
                   help="style of the map figure: nature = journal page (183 mm wide, 5.5-7 pt Arial, color-blind-safe "
                        "colors, editable text)")
    p.add_argument("--plotly-js", metavar="FILE", default=None,
                   help="local plotly.min.js to embed in the interactive map, so that pathway_map.html works offline")
    p.add_argument("--color-by", default="auto",
                   help="auto | cluster | direction | significance | nes | condition (pathway network coloring)")
    p.add_argument("--gene-network", choices=["shared", "string", "cnet", "none"], default="shared",
                   help="gene network type: shared pathways (offline), STRING PPI (internet), cnet, or none")
    p.add_argument("--max-genes", type=int, default=150, help="max genes in gene network (default 150)")
    p.add_argument("--formats", default="pdf,svg,html,cyjs,graphml,csv",
                   help="comma separated output formats, from: " + ", ".join(OUTPUT_FORMATS)
                        + " (default pdf,svg,html,cyjs,graphml,csv; add png for raster figures)")
    p.add_argument("--title", default=None, help="figure title")
    p.add_argument("--cytoscape-js", default=None, help="local cytoscape.min.js to embed (offline HTML)")
    p.add_argument("--seed", type=int, default=0, help="random seed for layouts")
    p.add_argument("--dpi", type=int, default=300, help="PNG resolution in dots per inch (default 300)")


def _add_debug_arg(p, top=False):
    """``--debug`` works before or after the subcommand; without it errors are one line."""
    p.add_argument("--debug", action="store_true", default=False if top else argparse.SUPPRESS,
                   help="show the full Python traceback when a command fails")


def _add_species_args(p):
    p.add_argument("--species", default="human",
                   help="human or mouse (default human): picks the MSigDB collections for --msigdb and the STRING taxon")
    p.add_argument("--msigdb", action="append", metavar="COLLECTION",
                   help="MSigDB collection for --species, downloaded once (Hallmark, GO_BP, GO_CC, GO_MF, Reactome, "
                        "WikiPathways, BioCarta, KEGG, CP, TFT, ImmuneSigDB, CellType, All ...; repeatable; 'snv libraries' lists them)")


def _add_enrich_args(p):
    p.add_argument("--library", default=None, help="Enrichr library name(s), comma separated, or 'demo'")
    p.add_argument("--gmt", action="append", help="GMT gene-set file (repeatable)")
    _add_species_args(p)
    p.add_argument("--background", help="background/universe gene list (recommended: all measured genes); "
                                        "with --method gsea the ranked list is restricted to these genes")
    p.add_argument("--method", choices=["ora", "gsea"], default="ora",
                   help="ora = hypergeometric test on a gene list; gsea = preranked GSEA on gene + statistic for all genes")
    p.add_argument("--no-split", action="store_true", help="do not split up/down genes by log2FC sign")
    p.add_argument("--min-size", type=int, default=None, help="min gene-set size (default 5 ora, 15 gsea)")
    p.add_argument("--max-size", type=int, default=None, help="max gene-set size (default 1000 ora, 500 gsea)")
    p.add_argument("--permutations", type=int, default=1000, help="gsea: gene permutations (default 1000)")


def _gene_sets_arg(args):
    sources = list(getattr(args, "gmt", None) or [])
    sources += [f"msigdb:{c}" for c in (getattr(args, "msigdb", None) or [])]
    if args.library:
        sources.append(args.library)
    return ",".join(sources) if sources else None


def _species(args) -> str:
    from .genesets import normalize_species

    try:
        return normalize_species(getattr(args, "species", "human") or "human")
    except ValueError as exc:
        sys.exit(f"error: {exc}")


def _enrich_kwargs(args):
    kw = {}
    if args.min_size is not None:
        kw["min_size"] = args.min_size
    if args.max_size is not None:
        kw["max_size"] = args.max_size
    if args.method == "gsea":
        kw["n_perm"] = args.permutations
    return kw


def _formats(args):
    formats = [f.strip().lower() for f in args.formats.split(",") if f.strip()]
    unknown = [f for f in formats if f not in OUTPUT_FORMATS]
    if unknown or not formats:
        what = f"unknown output format(s): {', '.join(unknown)}" if unknown else "--formats is empty"
        sys.exit(f"error: {what}. Choose from: {', '.join(OUTPUT_FORMATS)}")
    return formats


def _pipeline_kwargs(args):
    cluster_kwargs = {"mcl_inflation": args.inflation, "louvain_resolution": args.resolution,
                      "hierarchical_threshold": args.linkage_threshold}
    if args.categories:
        cluster_kwargs["categories"] = read_category_file(args.categories)
    if args.themes:
        cluster_kwargs["themes"] = read_theme_file(args.themes)
    if args.cluster == "keyword" and not args.themes:
        sys.exit("error: --cluster keyword needs --themes FILE (theme<TAB>keyword1,keyword2 per line)")
    # Check the remaining input files before any work is done or any output is written.
    for opt, path in (("--map", args.map), ("--cytoscape-js", args.cytoscape_js), ("--plotly-js", args.plotly_js)):
        if path and not os.path.exists(path):
            sys.exit(f"error: {opt} file not found: {path}")
    return dict(
        outdir=args.outdir, fdr_cutoff=args.fdr, max_pathways=args.max_pathways, similarity_cutoff=args.cutoff,
        similarity_metric=args.similarity, use_full_gene_sets=args.similarity_genes == "full", cluster_method=args.cluster,
        cluster_kwargs=cluster_kwargs, library_network=args.whole_library,
        gene_network_mode=None if args.gene_network == "none" else args.gene_network, color_by=args.color_by,
        formats=_formats(args), title=args.title, js_path=args.cytoscape_js,
        seed=args.seed, dpi=args.dpi, gene_network_kwargs={"max_genes": args.max_genes, "string_species": species_taxon(_species(args))},
        species=_species(args),
        pathway_map=args.map, map_method=args.map_view, map_style=args.map_style, map_js_path=args.plotly_js,
    )


def _require_gene_sets(args, needed=True):
    gene_sets = _gene_sets_arg(args)
    if gene_sets is None and needed:
        sys.exit("error: choose gene sets with --library NAME, --gmt FILE or --msigdb COLLECTION (or 'snv libraries' to list)")
    return gene_sets


def cmd_run(args):
    genes = read_gene_list(args.genes) if args.genes else None
    background = list(read_gene_list(args.background)) if args.background else None
    enrichment = read_enrichment(args.enrichment) if args.enrichment else None
    pathways = read_pathway_list(args.pathways) if args.pathways else None
    if not any([genes, enrichment is not None, pathways]):
        sys.exit("error: give a gene list, --enrichment TABLE or --pathways FILE (see snv run -h)")
    gene_sets = _require_gene_sets(args, needed=enrichment is None or args.whole_library)
    res = run_pipeline(
        genes=genes, enrichment=enrichment, pathways=pathways, gene_sets=gene_sets, background=background,
        method=args.method, split_updown=not args.no_split, enrich_kwargs=_enrich_kwargs(args), **_pipeline_kwargs(args),
    )
    _report(res, args.outdir, _formats(args))


def _parse_conditions(items):
    conds = {}
    for item in items:
        if "=" in item:
            name, path = item.split("=", 1)
        else:
            path = item
            name = os.path.splitext(os.path.basename(path))[0]
        if not os.path.exists(path):
            sys.exit(f"error: file not found: {path}")
        conds[name.strip()] = read_gene_list(path)
    return conds


def cmd_compare(args):
    if args.groups:
        from .compare import read_gene_groups

        conditions = read_gene_groups(args.groups)
        if args.conditions:
            conditions.update(_parse_conditions(args.conditions))
    else:
        conditions = _parse_conditions(args.conditions)
    if len(conditions) < 2:
        sys.exit("error: give at least two conditions as NAME=FILE, or --groups TABLE with one column per group")
    print(f"{len(conditions)} groups: " + ", ".join(f"{k} ({len(v)} genes)" for k, v in conditions.items()))
    background = list(read_gene_list(args.background)) if args.background else None
    res = run_pipeline(conditions=conditions, gene_sets=_require_gene_sets(args), background=background, method=args.method,
                       split_updown=not args.no_split, enrich_kwargs=_enrich_kwargs(args), **_pipeline_kwargs(args))
    _report(res, args.outdir, _formats(args))


def cmd_markers(args):
    from .singlecell import markers_to_conditions

    if args.method == "gsea":
        sys.exit("error: snv markers tests marker lists by over-representation only; --method gsea is not available here "
                 "(for ranked tables use: snv compare NAME=FILE ... --method gsea)")
    conditions = markers_to_conditions(
        args.markers, padj_cutoff=args.padj, min_logfc=args.min_logfc, top_n=args.top_genes, direction=args.direction,
        clusters=[c.strip() for c in args.clusters.split(",")] if args.clusters else None,
    )
    print(f"{len(conditions)} clusters: " + ", ".join(f"{k} ({len(v)} markers)" for k, v in conditions.items()))
    background = list(read_gene_list(args.background)) if args.background else None
    res = run_pipeline(conditions=conditions, gene_sets=_require_gene_sets(args), background=background, method="ora",
                       split_updown=args.direction == "both", enrich_kwargs=_enrich_kwargs(args), **_pipeline_kwargs(args))
    _report(res, args.outdir, _formats(args))


def _report(res, outdir, formats=("html", "cyjs")):
    pnet = res["pathway_network"]
    ct = pnet.cluster_table()
    n_hl = sum(1 for _, d in pnet.graph.nodes(data=True) if d.get("highlight"))
    extra = f", {n_hl} enriched (highlighted)" if any("highlight" in d for _, d in pnet.graph.nodes(data=True)) else ""
    print(f"Pathway network: {pnet.graph.number_of_nodes()} pathways, {pnet.graph.number_of_edges()} edges, {len(ct)} clusters{extra}")
    if pnet.conditions:
        print(f"Conditions (pie slices): {', '.join(pnet.conditions)}")
    for _, r in ct.head(15).iterrows():
        print(f"  [{r['cluster']:>2}] {r['label']}  ({r['n_nodes']} pathways)")
    if len(ct) > 15:
        print(f"  ... {len(ct) - 15} more (see pathway_network_clusters.csv)")
    if "gene_network" in res:
        g = res["gene_network"].graph
        print(f"Gene network: {g.number_of_nodes()} genes, {g.number_of_edges()} edges")
    print(f"\nResults written to {os.path.abspath(outdir)}/")
    if "html" in formats:
        print("  open pathway_network.html in a browser for the interactive view;")
        maps = sorted(k for k in res["files"] if k.startswith("pathway_map") and "html" in res["files"][k])
        if maps:
            print(f"  open {os.path.basename(res['files'][maps[-1]]['html'])} for the interactive map of the whole library;")
    if "cyjs" in formats:
        print("  import *.cyjs into Cytoscape (File > Import > Network from File) with *_style.xml.")


def cmd_enrich(args):
    genes = read_gene_list(args.genes)
    background = list(read_gene_list(args.background)) if args.background else None
    table = analyze_genes(genes, _require_gene_sets(args), background=background, split_updown=not args.no_split,
                          method=args.method, species=_species(args), **_enrich_kwargs(args))
    table.to_csv(args.output, index=False)
    sig = (table["fdr"] <= 0.05).sum()
    what = "pathways tested" if args.method == "gsea" else "pathways tested with overlap"
    print(f"{len(table)} {what}, {sig} with FDR <= 0.05 -> {args.output}")


#: ``snv demo`` draws edges at a lower similarity than the general default (0.375): the
#: bundled gene sets are shortened to 20-34 genes, so they overlap less than full pathways.
DEMO_CUTOFF = 0.3


def cmd_demo(args):
    if args.cytoscape_js and not os.path.exists(args.cytoscape_js):
        sys.exit(f"error: --cytoscape-js file not found: {args.cytoscape_js}")
    genes = read_gene_list(demo_path("demo_genes.tsv"))
    print(f"Demo: {len(genes)} genes, bundled gene sets, similarity cutoff {DEMO_CUTOFF} (the default of 'snv run' is 0.375)")
    res = run_pipeline(genes=genes, gene_sets="demo", outdir=args.outdir, similarity_cutoff=DEMO_CUTOFF,
                       js_path=args.cytoscape_js, dpi=args.dpi)
    _report(res, args.outdir)
    if args.compare:
        up = {g: v for g, v in genes.items() if v is not None and v > 0}
        down = {g: v for g, v in genes.items() if v is not None and v < 0}
        out = os.path.join(args.outdir, "compare")
        res = run_pipeline(conditions={"Up genes": up, "Down genes": down, "All genes": genes}, gene_sets="demo",
                           outdir=out, similarity_cutoff=DEMO_CUTOFF, library_network=True,
                           js_path=args.cytoscape_js, dpi=args.dpi)
        _report(res, out)


def cmd_map(args):
    from .pathmap import build_pathway_map, plot_pathway_map, save_map

    if args.by_category:
        return _cmd_map_by_category(args)
    if args.method == "both":
        sys.exit("error: --method both needs --by-category (one map per category and method); choose tsne or umap otherwise")
    gs = load_gene_sets(_require_gene_sets(args), species=_species(args))
    print(f"{len(gs)} gene sets; building the map ({args.method}) ...")
    pmap = build_pathway_map(gs, method=args.method, min_size=args.min_size, max_size=args.max_size,
                             n_neighbors=args.neighbors, cluster_resolution=args.resolution, seed=args.seed)
    save_map(pmap, args.output)
    stem = os.path.splitext(args.output)[0]
    fig = plot_pathway_map(pmap, None, f"{stem}.pdf", dpi=args.dpi)
    from .maphtml import write_map_html

    write_map_html(pmap, f"{stem}.html")
    import matplotlib.pyplot as plt

    plt.close(fig)
    regions = pmap[pmap["cluster"] > 0].groupby("cluster").agg(n=("pathway", "size"), label=("cluster_label", "first"))
    print(f"{len(pmap)} pathways placed with {pmap.attrs['method'].upper()}, {len(regions)} labelled regions -> {args.output}, {stem}.pdf, {stem}.html (interactive)")
    for c, r in regions.head(20).iterrows():
        print(f"  [{c:>2}] {r['label']}  ({r['n']} pathways)")
    if len(regions) > 20:
        print(f"  ... {len(regions) - 20} more")
    print("Use it with:  snv run genes.txt --library ... --map " + args.output)


def _gmt_label(path: str) -> str:
    """Category label for a GMT file: ``m5.go.bp.v2025.1.Mm.symbols.gmt`` -> ``m5.go.bp``."""
    import re

    label = os.path.basename(path)
    label = re.sub(r"\.gmt$", "", label, flags=re.I)
    label = re.sub(r"\.v\d+(\.\d+)*(?=\.|$)", "", label)  # MSigDB release tag
    label = re.sub(r"\.(Hs|Mm|symbols|entrez|ensembl)(?=\.|$)", "", label)
    return label or os.path.basename(path)


def _cmd_map_by_category(args):
    """``snv map --by-category``: one t-SNE and/or UMAP map per MSigDB collection (or GMT file, or category file)."""
    import warnings

    from .network import read_category_file
    from .pathmap import build_category_maps, plot_category_maps, save_category_maps, split_by_category

    species = _species(args)
    sources = list(args.gmt or []) + [f"msigdb:{c}" for c in (args.msigdb or [])] + ([args.library] if args.library else [])
    if not sources:
        sys.exit("error: choose gene sets with --library NAME, --gmt FILE or --msigdb COLLECTION (repeatable: one category per file)")
    categories = read_category_file(args.categories) if args.categories else None
    if len(sources) > 1 and categories is None:
        # Several files: each file is a category, named after the file (e.g. m5.go.bp.v2025.1.Mm.symbols -> m5.go.bp).
        gs, categories = {}, {}
        for src in sources:
            label = src.split(":", 1)[1] if src.lower().startswith("msigdb:") else _gmt_label(src)
            loaded = load_gene_sets(src, species=species)
            for k, v in loaded.items():
                key = k if k not in gs else f"{label}: {k}"
                gs[key] = v
                categories[key] = label
    else:
        gs = load_gene_sets(",".join(sources), species=species)
        if categories is None and len(sources) == 1 and (os.path.exists(sources[0]) or sources[0].lower().startswith("msigdb:")):
            # Sets without a recognised prefix (e.g. MSigDB C6/C7) take the file's name rather than "Other".
            from .network import pathway_category

            label = sources[0].split(":", 1)[1] if sources[0].lower().startswith("msigdb:") else _gmt_label(sources[0])
            categories = {k: label for k in gs if pathway_category(k) == "Other"}
            if not categories:
                categories = None
    methods = ("tsne", "umap") if args.method in ("both", "auto") else (args.method,)
    groups = split_by_category(gs, categories)
    print(f"{len(gs)} gene sets in {len(groups)} categories:")
    for cat, sub in groups.items():
        print(f"  {cat:<32} {len(sub):>6} sets")
    print(f"Building {' + '.join(m.upper() for m in methods)} maps per category (>= {args.min_sets} sets of {args.min_size}-{args.max_size} genes) ...")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        maps = build_category_maps(gs, methods=methods, categories=categories, min_sets=args.min_sets,
                                   min_size=args.min_size, max_size=args.max_size, n_neighbors=args.neighbors,
                                   cluster_resolution=args.resolution, seed=args.seed)
    for w in caught:
        if "n_jobs" not in str(w.message):  # umap-learn's seed/parallelism notice is noise here
            print(f"  note: {w.message}")
    outdir = args.output
    if outdir.lower().endswith(".csv"):
        outdir = os.path.splitext(outdir)[0]
    index = save_category_maps(maps, outdir, dpi=args.dpi)
    import matplotlib.pyplot as plt

    fig = plot_category_maps(maps, os.path.join(outdir, "category_maps.pdf"), dpi=args.dpi)
    plt.close(fig)
    print(f"\n{len(index)} maps written to {outdir}/ (index: category_maps.csv, overview: category_maps.pdf)")
    for _, r in index.iterrows():
        print(f"  {r['category']:<32} {r['method']:<5} {r['n_sets']:>6} sets  {r['n_regions']:>3} regions  {os.path.basename(r['csv'])}")
    print("Use one with:  snv run genes.txt --gmt ... --map " + index["csv"].iloc[0])


def _read_highlight(path):
    """TF names to highlight: one name per line (every cell type), or two columns ``cell type<TAB>TF``."""
    if not path:
        return None
    out, flat = {}, []
    with open(path) as fh:
        for line in fh:
            parts = [x.strip() for x in line.rstrip("\n").split("\t")]
            if not parts[0] or parts[0].startswith("#"):
                continue
            if len(parts) == 1:
                flat.append(parts[0])
            else:
                out.setdefault(parts[0], []).append(parts[1])
    if flat and out:
        sys.exit(f"error: {path} mixes one-column and two-column lines; use one TF per line, or 'cell type<TAB>TF' on every line")
    return out or flat or None


def cmd_tfnet(args):
    """``snv tfnet``: TF network figures per cell type from a TF table (or from an edge list alone)."""
    from . import tfnet as T

    if not args.tf and not args.edges:
        sys.exit("error: give a TF table (snv tfnet tf_importance.tsv ...), or an edge list alone with --edges")
    formats = [f.strip().lower() for f in args.formats.split(",") if f.strip()]
    figures = [f.strip().lower() for f in args.figures.split(",") if f.strip()] if args.figures else None
    tfs = [t.strip() for t in args.tfs.split(",") if t.strip()] if args.tfs else None
    os.makedirs(args.outdir, exist_ok=True)
    score_label = args.score_label
    if args.tf:
        tf, partners = args.tf, args.partners
    else:
        tf, partners = T.tf_tables_from_edges(args.edges, min_shared=args.min_shared, min_fold=args.min_fold, fdr=args.fdr)
        tf.to_csv(os.path.join(args.outdir, "tf_importance.tsv"), sep="\t", index=False)
        partners.to_csv(os.path.join(args.outdir, "tf_partners.tsv"), sep="\t", index=False)
        print(f"TF table and partner table derived from {args.edges}: {tf.tf.nunique()} TFs, {int(partners.partner.sum())} collaborating pairs, "
              f"{int((tf.module > 0).sum())} TF x cell type entries in a module")
        score_label = score_label or "Targets (n)"
    written = T.save_tf_figures(tf, partners, args.edges, args.outdir, n=args.top, blocks=args.block, tfs=tfs,
                                highlight=_read_highlight(args.highlight), figures=figures, formats=formats,
                                score_label=score_label or T.SCORE_LABEL, score=args.score, dpi=args.dpi)
    print(f"{len(written)} files written to {args.outdir}/")
    for p in written:
        print(f"  {os.path.basename(p)}")


def cmd_libraries(args):
    from .genesets import MSIGDB_COLLECTIONS, MSIGDB_RELEASE

    print(f"MSigDB {MSIGDB_RELEASE} collections (--msigdb NAME --species human|mouse; downloaded once):\n")
    print(f"  {'collection':<16} {'human':<22} mouse")
    for k, (hs, mm) in MSIGDB_COLLECTIONS.items():
        print(f"  {k:<16} {hs or '-':<22} {mm or '-'}")
    print("  (mouse collections are MSigDB's native mouse sets; KEGG, PID, HPO, C6, C7 exist for human only)")
    print("\nPopular Enrichr libraries (any Enrichr library name works with --library):\n")
    for k, v in POPULAR_LIBRARIES.items():
        print(f"  {k:<30} {v}")
    print("\nFull list: https://maayanlab.cloud/Enrichr/#libraries")
    print("Local GMT files: --gmt FILE (repeatable)")
    print("Offline test set: --library demo")


def cmd_gui(args):
    try:
        import streamlit  # noqa: F401
    except ImportError:
        sys.exit("error: the GUI needs streamlit:  pip install 'simpnetworkviz[gui]'")
    import subprocess

    app = os.path.join(os.path.dirname(__file__), "app.py")
    sys.exit(subprocess.call([sys.executable, "-m", "streamlit", "run", app]))


def build_parser():
    parser = argparse.ArgumentParser(
        prog="snv", description="Pathway enrichment + EnrichmentMap-style pathway and gene network plots.",
        epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", action="version", version=f"simpnetworkviz {__version__}")
    sub = parser.add_subparsers(dest="command")

    p = sub.add_parser("run", help="gene list / enrichment table / pathway list -> networks",
                       epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("genes", nargs="?", help="gene list (txt, one per line) or table with gene + log2FC/statistic columns")
    p.add_argument("--enrichment", help="existing enrichment table (this tool, Enrichr, clusterProfiler, g:Profiler, GSEA)")
    p.add_argument("--pathways", help="text file with pathway names (one per line) to draw directly")
    _add_enrich_args(p)
    _add_network_args(p)
    p.set_defaults(func=cmd_run)

    p = sub.add_parser("compare", help="several conditions (NAME=FILE ...) -> one network with pie-chart nodes",
                       epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("conditions", nargs="*", metavar="NAME=FILE", help="gene lists / DE tables, one per condition")
    p.add_argument("--groups", metavar="TABLE", help="wide CSV/TSV/XLSX with one gene group per column (header = group name)")
    _add_enrich_args(p)
    _add_network_args(p)
    p.set_defaults(func=cmd_compare)

    p = sub.add_parser("markers", help="single-cell marker table (Seurat FindAllMarkers / scanpy) -> per-cluster networks",
                       epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("markers", help="marker table with cluster, gene, log2FC and adjusted p-value columns")
    p.add_argument("--padj", type=float, default=0.05, help="adjusted p-value cutoff for markers (default 0.05)")
    p.add_argument("--min-logfc", type=float, default=0.25, help="min |log2FC| for markers (default 0.25)")
    p.add_argument("--top-genes", type=int, default=200, help="max markers per cluster (default 200)")
    p.add_argument("--direction", choices=["up", "down", "both"], default="up", help="marker sign to keep (default up)")
    p.add_argument("--clusters", help="comma separated cluster names to include (default all)")
    _add_enrich_args(p)
    _add_network_args(p)
    p.set_defaults(func=cmd_markers)

    p = sub.add_parser("map", help="build a fixed 2-D map of a whole gene-set library (reuse it with --map)")
    p.add_argument("--library", default=None, help="Enrichr library name")
    p.add_argument("--gmt", action="append", help="GMT gene-set file (repeatable)")
    _add_species_args(p)
    p.add_argument("-o", "--output", default="pathway_map.csv",
                   help="map table (a PDF with the same stem is written too); with --by-category: an output folder")
    p.add_argument("--method", choices=["auto", "umap", "tsne", "both"], default="auto",
                   help="embedding (auto = UMAP if installed, else t-SNE; with --by-category auto/both = t-SNE and UMAP)")
    p.add_argument("--by-category", action="store_true",
                   help="one map per category: MSigDB collection prefixes (HALLMARK, GOBP, KEGG, REACTOME ...), "
                        "or one per --gmt file when several are given, or --categories FILE")
    p.add_argument("--categories", default=None, help="pathway<TAB>category file for --by-category")
    p.add_argument("--min-sets", type=int, default=20, help="--by-category: skip categories with fewer sets (default 20)")
    p.add_argument("--min-size", type=int, default=10)
    p.add_argument("--max-size", type=int, default=500)
    p.add_argument("--neighbors", type=int, default=15, help="neighbours for the embedding and the regions (default 15)")
    p.add_argument("--resolution", type=float, default=1.0, help="region resolution (higher = more, smaller regions)")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--dpi", type=int, default=300)
    p.set_defaults(func=cmd_map)

    p = sub.add_parser("tfnet", help="TF network figures per cell type: top-N backbones, TF x cell type heat map, rankings, cards")
    p.add_argument("tf", nargs="?", help="TF table: one row per TF and cell type (columns block, tf, importance; optional rank, "
                                         "module, n_targets, line). Leave out to derive it from --edges")
    p.add_argument("--partners", help="TF pair table (block, tf_a, tf_b; optional partner, n_shared, p_shared, partner_sign, "
                                      "a_regulates_b, b_regulates_a, r): the lines and arrows of the backbone, and the "
                                      "TFs correlated with each TF of --tfs")
    p.add_argument("--edges", help="TF -> target table (block, tf, target, beta or effect): needed for the TF cards; "
                                   "given without a TF table, the TF and partner tables are derived from it")
    p.add_argument("-o", "--outdir", default="tf_network", help="output folder (default: tf_network)")
    p.add_argument("--top", type=int, default=20, help="TFs per cell type in the backbone, bars and heat map (default 20)")
    p.add_argument("--block", action="append", metavar="NAME", help="cell type to draw (repeatable; default: all, in table order)")
    p.add_argument("--tfs", help="comma separated TFs to look at one by one: a card (needs --edges), and the list and the "
                                 "network of the TFs correlated with it (needs --partners)")
    p.add_argument("--highlight", metavar="FILE", help="TFs to mark in blue: one TF per line, or 'cell type<TAB>TF' per line")
    p.add_argument("--figures", help=f"comma separated subset of: {','.join(TF_FIGURES)} (default: all)")
    p.add_argument("--formats", default="pdf,png", help="comma separated: pdf,png,svg (default pdf,png)")
    p.add_argument("--score", default="importance", help="column of the TF table that ranks the TFs (default importance)")
    p.add_argument("--score-label", default=None, help="axis label of the score (default 'Importance (-log10 P)')")
    p.add_argument("--min-shared", type=int, default=3, help="edge list only: shared targets for two TFs to collaborate (default 3)")
    p.add_argument("--min-fold", type=float, default=2.0, help="edge list only: shared targets over the number expected (default 2)")
    p.add_argument("--fdr", type=float, default=0.05, help="edge list only: BH q cutoff of the shared-target test (default 0.05)")
    p.add_argument("--dpi", type=int, default=300, help="PNG resolution in dots per inch (default 300)")
    p.set_defaults(func=cmd_tfnet)

    p = sub.add_parser("enrich", help="only run enrichment (ORA or GSEA), no network")
    p.add_argument("genes")
    _add_enrich_args(p)
    p.add_argument("-o", "--output", default="enrichment.csv")
    p.set_defaults(func=cmd_enrich)

    p = sub.add_parser("demo", help="run the full workflow on bundled demo data (offline)")
    p.add_argument("-o", "--outdir", default="demo_output")
    p.add_argument("--compare", action="store_true", help="also run a three-condition comparison into demo_output/compare")
    p.add_argument("--cytoscape-js", default=None)
    p.add_argument("--dpi", type=int, default=300, help="PNG resolution in dots per inch (default 300)")
    p.set_defaults(func=cmd_demo)

    sub.add_parser("libraries", help="list popular gene-set libraries").set_defaults(func=cmd_libraries)
    sub.add_parser("gui", help="launch the point-and-click web app (needs streamlit)").set_defaults(func=cmd_gui)
    _add_debug_arg(parser, top=True)
    for p in sub.choices.values():
        _add_debug_arg(p)
    return parser


#: Errors a user can cause (bad input, missing file, no network): reported as one line.
_USER_ERRORS = (ValueError, OSError, ImportError, RuntimeError)


def _error_text(exc: BaseException) -> str:
    if isinstance(exc, FileNotFoundError) and exc.filename:
        return f"file not found: {exc.filename}"
    text = " ".join(str(exc).split()) or type(exc).__name__
    return text if isinstance(exc, _USER_ERRORS) else f"{type(exc).__name__}: {text}"


def _show_warning(message, category, filename, lineno, file=None, line=None):
    print(f"warning: {' '.join(str(message).split())}", file=sys.stderr)


def main(argv=None):
    """Run the command line. Returns 0, or 1 after printing a one-line ``error: ...``.

    ``--debug`` (or the environment variable ``SNV_DEBUG=1``) shows the full
    traceback instead.
    """
    import warnings

    parser = build_parser()
    args = parser.parse_args(argv)
    if not getattr(args, "func", None):
        parser.print_help()
        return 0
    debug = bool(getattr(args, "debug", False)) or os.environ.get("SNV_DEBUG", "") not in ("", "0")
    if debug:
        args.func(args)
        return 0
    with warnings.catch_warnings():
        warnings.showwarning = _show_warning  # one line per warning, no source excerpt
        try:
            args.func(args)
        except Exception as exc:
            print(f"error: {_error_text(exc)}", file=sys.stderr)
            if not isinstance(exc, _USER_ERRORS):
                print("       (unexpected; run again with --debug for the traceback and please report it)", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
