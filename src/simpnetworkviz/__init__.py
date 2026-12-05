"""SimpNetworkViz: Network-Based Pathway Simplification for Functional Genomic Discovery.

Quick start::

    import simpnetworkviz as snv

    gene_sets = snv.load_gene_sets("MSigDB_Hallmark_2020")   # or a .gmt path, or "demo"
    table = snv.enrich(my_genes, gene_sets)                    # ORA, BH-corrected
    pnet = snv.build_pathway_network(table, gene_sets)          # cluster + annotate
    pnet.plot("pathway_network.pdf")
    pnet.to_html("pathway_network.html")                        # interactive
    gnet = snv.build_gene_network(pnet, gene_sets, mode="shared")
    gnet.plot("gene_network.pdf")

Several conditions (contrasts, time points, single-cell clusters)::

    table = snv.compare_conditions({"KO": ko_genes, "WT": wt_genes}, gene_sets)
    pnet = snv.build_pathway_network(table, gene_sets)          # pie-chart nodes

Preranked GSEA::

    table = snv.gsea_prerank(ranked_scores, gene_sets)

Transcription-factor networks, one panel per cell type::

    snv.plot_tf_backbones("tf_importance.tsv", "tf_partners.tsv.gz", "tf_backbone_top20.pdf")
    snv.plot_tf_heatmap("tf_importance.tsv", "tf_heatmap_top20.pdf")
    snv.find_tf_partners("tf_importance.tsv", "tf_partners.tsv.gz", "Tox")      # every TF correlated with Tox
    snv.plot_tf_partners("tf_importance.tsv", "tf_partners.tsv.gz", "Tox", "tf_partners_of_Tox.pdf")
    snv.write_tf_partners_html("tf_importance.tsv", "tf_partners.tsv.gz", "tf_partners_viewer.html")   # interactive
"""
from .compare import compare_conditions, enrichment_matrix, merge_conditions, read_gene_groups
from .enrichment import bh_fdr, enrich, enrich_updown, read_enrichment, read_pathway_list, table_from_pathways
from .export import save_all, write_cyjs, write_graphml, write_html
from .genesets import (MSIGDB_COLLECTIONS, POPULAR_LIBRARIES, SPECIES, DownloadError, fetch_enrichr_library, fetch_msigdb, load_gene_sets,
                       normalize_species, read_gene_list, read_gmt, species_taxon, write_gmt)
from .gsea import gsea_prerank, read_ranking
from .network import (CLUSTER_METHODS, Network, annotate_cluster, build_gene_network, build_library_network,
                      build_pathway_network, clean_pathway_name, group_by_category, group_by_keywords, pathway_category)
from .pathmap import (build_category_maps, build_pathway_map, load_map, map_hits, plot_category_maps, plot_pathway_map,
                      region_summary, save_category_maps, save_map, split_by_category)
from .maphtml import write_map_html
from .pipeline import analyze_genes, run_pipeline
from .plotting import plot_cluster_barplot, plot_network, plot_pathway_gene_network
from .singlecell import markers_to_conditions, read_marker_table
from .tfnet import (find_tf_partners, plot_tf_backbones, plot_tf_bars, plot_tf_cards, plot_tf_heatmap, plot_tf_modules,
                    plot_tf_partners, plot_tf_rankings, read_tf_tables, save_tf_figures, tf_importance_matrix,
                    tf_partners_from_matrix, tf_tables_from_edges)
from .tfhtml import write_tf_partners_html

__version__ = "1.1.0"
__author__ = "Hua Huang"

__all__ = [
    "CLUSTER_METHODS", "DownloadError", "MSIGDB_COLLECTIONS", "Network", "POPULAR_LIBRARIES", "SPECIES", "analyze_genes", "annotate_cluster", "bh_fdr", "build_gene_network",
    "build_category_maps", "build_library_network", "build_pathway_map", "build_pathway_network", "clean_pathway_name", "compare_conditions", "enrich", "enrich_updown",
    "enrichment_matrix", "fetch_enrichr_library", "fetch_msigdb", "group_by_category", "group_by_keywords", "gsea_prerank", "load_gene_sets", "load_map", "map_hits",
    "markers_to_conditions", "merge_conditions", "normalize_species", "pathway_category", "plot_category_maps", "plot_cluster_barplot", "plot_network", "plot_pathway_map",
    "plot_pathway_gene_network", "read_enrichment", "read_gene_list", "read_gmt", "read_marker_table", "read_gene_groups", "read_pathway_list",
    "read_ranking", "region_summary", "run_pipeline", "save_all", "save_category_maps", "save_map", "species_taxon", "split_by_category", "table_from_pathways",
    "find_tf_partners", "plot_tf_backbones", "plot_tf_bars", "plot_tf_cards", "plot_tf_heatmap", "plot_tf_modules", "plot_tf_partners",
    "plot_tf_rankings", "read_tf_tables", "save_tf_figures", "tf_importance_matrix", "tf_partners_from_matrix", "tf_tables_from_edges", "write_cyjs", "write_gmt", "write_graphml", "write_html", "write_map_html", "write_tf_partners_html",
]
