"""Readable transcription-factor (TF) network figures, one panel per cell type.

A whole TF network drawn as one node-link map is a hairball. These figures replace it.

Whole figures (take the tables, return a matplotlib Figure, save it when ``path`` is given):

    plot_tf_backbones   the top-N TFs of every cell type on a circle, grouped by module
    plot_tf_heatmap     TF x cell type heat map of importance, rows ordered along the diagonal
    plot_tf_rankings    rank plot of every TF, one panel per cell type
    plot_tf_bars        top-N TFs of one cell type: importance, regulated TFs, regulated genes, collaborators
    plot_tf_modules     every TF of one cell type, grouped into module discs
    plot_tf_cards       one TF per card: collaborators on the left, targets on the right
    plot_tf_partners    one TF in the centre, the TFs correlated with it on a circle, one panel per cell type
    save_tf_figures     all of the above into one folder

The interactive version of ``plot_tf_partners`` is ``simpnetworkviz.tfhtml.write_tf_partners_html``.

Tables:

    read_tf_tables           read and check the TF, partner and edge tables
    tf_tables_from_edges     derive the TF and partner tables from a plain TF -> target edge list
    find_tf_partners         search for every TF correlated with one TF: one row per partner and cell type
    tf_partners_from_matrix  partner table from a TF x sample matrix of activity or expression (correlation)

The single-panel functions (``plot_backbone``, ``plot_tf_ranking``, ``plot_top_tf_bars``,
``plot_module_network``, ``plot_tf_target_network``, ``plot_tf_card``, ``plot_tf_clustermap``,
``plot_partner_network``)
draw into an Axes or Figure you supply, for custom layouts.

Figures are drawn in journal style (Arial-compatible sans, 5.5-7 pt, 0.5 pt lines, 89 / 183 mm
widths, editable text in the PDF). A TF name followed by * is scored from its own expression
(column ``line`` equal to ``E``).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

MM = 1 / 25.4
W1, W2 = 89 * MM, 183 * MM                       # Nature single / double column
UP, DOWN = "#D55E00", "#0072B2"                  # Okabe-Ito vermillion / blue
INK, GREY, LIGHT = "#222222", "#8C8C8C", "#D9D9D9"
SCORE_LABEL = "Importance (-log10 P)"
LEGEND_ROW = 3.1 * MM                            # height of one more legend row
MODULE_COLORS = ["#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#F0E442", "#0072B2", "#D55E00", "#999999"]


#: Journal-style matplotlib settings used by every figure in this module.
NATURE_RC = {
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 6, "axes.titlesize": 7, "axes.labelsize": 6, "xtick.labelsize": 5.5, "ytick.labelsize": 5.5,
    "legend.fontsize": 5.5, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2, "ytick.major.size": 2, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "axes.titlepad": 3,
    "axes.labelpad": 2, "lines.linewidth": 0.75, "patch.linewidth": 0.5, "legend.frameon": False,
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none", "figure.dpi": 300, "savefig.dpi": 300,
    "axes.edgecolor": INK, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK}


def nature_style():
    """Apply :data:`NATURE_RC` to the whole session and return ``matplotlib.pyplot``.

    Only needed with the single-panel functions; the whole-figure functions apply the style
    themselves and leave the session settings unchanged.
    """
    import matplotlib.pyplot as plt

    plt.rcParams.update(NATURE_RC)
    return plt


# larger type for the rank plots (panel titles, axes, TF names): plt.rcParams.update(RANK_RC), then nature_style() to reset
RANK_LABEL = 8.0
RANK_RC = {"font.size": 8, "axes.titlesize": 9.5, "axes.labelsize": 8.5, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5}


def module_color(m) -> str:
    return LIGHT if not m or m <= 0 else MODULE_COLORS[(int(m) - 1) % len(MODULE_COLORS)]


def tf_labels(tf: pd.DataFrame) -> list:
    """TF names; * marks TFs scored from their own expression (column `line` == 'E')."""
    if "line" not in tf.columns:
        return list(tf.tf)
    return [f"{t}*" if ln == "E" else t for t, ln in zip(tf.tf, tf.line)]


def _node_handles(shown: pd.DataFrame, n_missing: int = 0) -> list:
    """Legend entries for the nodes of a figure: one per module colour on show, light grey for the TFs without a
    module, and the * of :func:`tf_labels`. `shown` = the rows of the TF table that are drawn; `n_missing` = drawn
    TFs that are not in the TF table."""
    from matplotlib.lines import Line2D

    def dot(colour, label):
        return Line2D([], [], color=INK, marker="o", ms=3, lw=0, mfc=colour, mew=0.4, label=label)

    mods = pd.to_numeric(shown.module, errors="coerce").fillna(0).astype(int) if "module" in shown.columns else pd.Series(0, index=shown.index)
    by_colour = {}
    for m in sorted(set(mods[mods > 0])):                             # the colours repeat after len(MODULE_COLORS) modules
        by_colour.setdefault((m - 1) % len(MODULE_COLORS), []).append(m)
    h = [dot(MODULE_COLORS[k], "module " + ", ".join(map(str, v))) for k, v in sorted(by_colour.items(), key=lambda kv: kv[1][0])]
    if (mods <= 0).any() or n_missing:
        h.append(dot(LIGHT, "no module"))
    if "line" in shown.columns and (shown.line == "E").any():
        h.append(Line2D([], [], color=INK, marker="$*$", ms=3.5, lw=0, mew=0, label="scored from the TF's own expression"))
    return h


def _legends(fig, line_handles, node_handles, line_ncol: int, width: float):
    """Line legend above, node legend below, both centred at the bottom of `fig`. Call :func:`_legend_band` first."""
    ncol, rows = _node_grid(node_handles, width)
    kw = dict(loc="lower center", handlelength=1.6, columnspacing=1.5)
    fig.legend(handles=line_handles, ncol=line_ncol, bbox_to_anchor=(0.5, rows * LEGEND_ROW / fig.get_figheight()), **kw)
    if node_handles:
        fig.legend(handles=node_handles, ncol=ncol, **kw)


def _node_grid(node_handles, width: float):
    ncol = max(2, int(width / (26 * MM)))
    return ncol, int(np.ceil(len(node_handles) / ncol))


def _legend_band(node_handles, width: float, base: float) -> float:
    """Height of the legend band: `base` for the line legend plus one row per row of node entries."""
    return base + _node_grid(node_handles, width)[1] * LEGEND_ROW


# ------------------------------------------------------------------ 1. ranking
def plot_tf_ranking(ax, tf: pd.DataFrame, score: str = "importance", n_label: int = 6, title: str = "", highlight=None,
                    also_top: bool = False, label_size: float = RANK_LABEL):
    """One cell type. Points = TFs ordered by `score`; the top `n_label` are named in a column, no overlaps.
    highlight = list of TF names: these are marked (blue) and named with their rank instead of the top `n_label`;
    with also_top the top `n_label` are named as well (black)."""
    t = tf.sort_values(score, ascending=False).reset_index(drop=True)
    x = np.arange(1, len(t) + 1)
    ax.scatter(x, t[score], s=4, color=GREY, linewidths=0, rasterized=len(t) > 400)
    ymax = float(t[score].max()) if len(t) else 1.0
    ymax = ymax if ymax > 0 else 1.0
    ymin = min(float(t[score].min()), 0.0) if len(t) else 0.0
    xl = max(len(t), 10)
    labs_all = tf_labels(t)
    if highlight is None:
        sel, cols, labs = list(range(min(n_label, len(t)))), [UP] * n_label, labs_all
        step = 0.72 / max(n_label, 1)
    else:
        hl = t.tf.isin(set(highlight)).to_numpy()
        sel = [i for i in range(len(t)) if hl[i] or (also_top and i < n_label)]
        cols = [DOWN if hl[i] else INK for i in sel]
        rk = t["rank"].to_numpy() if "rank" in t.columns else x
        labs = {i: f"{labs_all[i]}  {int(rk[i])}" if hl[i] else labs_all[i] for i in sel}
        step = min(0.12, 0.95 / max(len(sel), 1))
    for k, i in enumerate(sel):
        c = cols[k]
        ax.scatter(i + 1, t[score].iloc[i], s=10, color=c, linewidths=0, zorder=3)
        ax.annotate(labs[i], xy=(i + 1, t[score].iloc[i]), xytext=(0.36 * xl, ymin + (ymax - ymin) * (1.0 - k * step)), fontsize=label_size,
                    va="center", style="italic", color=c if highlight is not None else INK,
                    arrowprops=dict(arrowstyle="-", lw=0.3, color=GREY, shrinkA=0, shrinkB=1))
    ax.set_xlim(-0.03 * xl, xl * 1.03)
    ax.set_ylim(ymin - 0.03 * (ymax - ymin), ymax + 0.08 * (ymax - ymin))
    ax.set_title(title)


# ------------------------------------------------------------------ 2. top-N bars
def plot_top_tf_bars(fig, tf: pd.DataFrame, n: int = 20, title: str = "", extra=None, rect=(0.11, 0.1, 0.87, 0.8),
                     score_label: str = SCORE_LABEL):
    """Aligned panels for the top `n` TFs of one cell type (rows share the TF axis).
    extra = (column, axis label, x max) adds a fifth dot panel, e.g. ("n_datasets_important", "Datasets", 3)."""
    t = tf.sort_values("importance", ascending=False).head(n).iloc[::-1]
    y = np.arange(len(t))
    widths = [1.15, 1, 1, 1] + ([0.6] if extra else [])
    x0, y0, w, h = rect
    gap = 0.022
    unit = (w - gap * (len(widths) - 1)) / sum(widths)
    axes, left = [], x0
    for wi in widths:
        axes.append(fig.add_axes([left, y0, unit * wi, h]))
        left += unit * wi + gap
    a = axes[0]
    a.barh(y, t.importance, color="#4D4D4D", height=0.72)
    a.set_xlabel(score_label)
    a.set_yticks(y)
    a.set_yticklabels(tf_labels(t), style="italic")
    for ax, (cu, cd, lab) in zip(axes[1:3], [("n_tf_up", "n_tf_down", "Regulated TFs"), ("n_gene_up", "n_gene_down", "Regulated genes")]):
        ax.barh(y, t[cu], color=UP, height=0.72, label="up")
        ax.barh(y, t[cd], left=t[cu], color=DOWN, height=0.72, label="down")
        ax.set_xlabel(lab)
    axes[3].barh(y, t.n_partners, color=GREY, height=0.72)
    axes[3].set_xlabel("Collaborating TFs")
    if extra:
        col, lab, xmax = extra
        v = t[col].to_numpy(float)
        axes[4].hlines(y, 0, np.nan_to_num(v), color=LIGHT, lw=0.5)
        axes[4].scatter(v, y, s=7, color=INK, linewidths=0, zorder=3)
        axes[4].set_xlim(0, xmax * 1.08)
        axes[4].set_xlabel(lab)
    for ax in axes:
        ax.set_ylim(-0.6, len(t) - 0.4)
        ax.tick_params(axis="y", length=0)
    for ax in axes[1:]:
        ax.set_yticklabels([])
    axes[2].legend(loc="lower right", handlelength=0.8, handletextpad=0.4, borderaxespad=0.1)
    fig.text(x0, y0 + h + 0.03, title, fontsize=7, fontweight="bold", va="bottom")
    return axes


# ------------------------------------------------------------------ 3. backbone
def plot_backbone(ax, tf: pd.DataFrame, partners: pd.DataFrame, n: int = 20, title: str = "", max_links: int = 60,
                  radial_labels: bool = False, score: str = "importance", highlight=()):
    """Top `n` TFs on a circle, neighbours = same module. Grey chord = collaboration (shared targets and
    co-activity); arrow = one TF regulates the other (vermillion up, blue down). Node area = regulated targets.
    radial_labels: write names along the radius (needed above ~25 TFs).
    score: column that picks and orders the top `n`. highlight: TF names written in blue bold."""
    from matplotlib.patches import FancyArrowPatch
    t = tf.sort_values(score, ascending=False).head(n)
    t = t.assign(mkey=np.where(t.module > 0, t.module, 10 ** 6), lab=tf_labels(t)).sort_values(["mkey", score], ascending=[True, False])
    hl = set(highlight)
    names = list(t.tf)
    ang = {tfn: np.pi / 2 - 2 * np.pi * i / max(len(names), 1) for i, tfn in enumerate(names)}
    pos = {k: (np.cos(a), np.sin(a)) for k, a in ang.items()}
    p = partners[partners.tf_a.isin(names) & partners.tf_b.isin(names)] if len(partners) else partners
    if len(p):
        links = p[p.partner].sort_values("p_shared").head(max_links)
        wmax = max(float(np.log10(links.n_shared.max() + 1)), 1e-9) if len(links) else 1.0
        for r in links.itertuples():
            (x1, y1), (x2, y2) = pos[r.tf_a], pos[r.tf_b]
            ax.plot([x1, x2], [y1, y2], color=GREY, lw=0.3 + 1.2 * np.log10(r.n_shared + 1) / wmax, alpha=0.45, zorder=1,
                    ls="-" if r.partner_sign >= 0 else (0, (2, 2)), solid_capstyle="round")
        for r in p.itertuples():
            for src, dst, beta in ((r.tf_a, r.tf_b, r.a_regulates_b), (r.tf_b, r.tf_a, r.b_regulates_a)):
                if np.isfinite(beta):
                    ax.add_patch(FancyArrowPatch(pos[src], pos[dst], connectionstyle="arc3,rad=0.18", arrowstyle="-|>",
                                                 mutation_scale=4, lw=0.6, color=UP if beta > 0 else DOWN, alpha=0.9,
                                                 shrinkA=4, shrinkB=4, zorder=2))
    smax = max(float(np.sqrt(t.n_targets.max())), 1.0)
    for r in t.itertuples():
        x, y = pos[r.tf]
        ax.scatter(x, y, s=12 + 70 * np.sqrt(r.n_targets) / smax, color=module_color(r.module), edgecolor=INK, linewidths=0.4, zorder=3)
        a = ang[r.tf]
        if radial_labels:
            right = np.cos(a) >= 0
            ax.text(1.08 * np.cos(a), 1.08 * np.sin(a), r.lab, rotation=np.degrees(a) + (0 if right else 180), rotation_mode="anchor",
                    ha="left" if right else "right", va="center", fontsize=5.5, style="italic",
                    color=DOWN if r.tf in hl else INK, fontweight="bold" if r.tf in hl else "normal")
            continue
        ax.text(1.13 * np.cos(a), 1.13 * np.sin(a), r.lab, ha="left" if np.cos(a) > 0.05 else "right" if np.cos(a) < -0.05 else "center",
                va="center" if abs(np.sin(a)) < 0.95 else ("bottom" if np.sin(a) > 0 else "top"), fontsize=5.5, style="italic",
                color=DOWN if r.tf in hl else INK, fontweight="bold" if r.tf in hl else "normal")
    lim = (1.6, 1.6) if radial_labels else (1.75, 1.35)
    ax.set_xlim(-lim[0], lim[0])
    ax.set_ylim(-lim[1], lim[1])
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title)


def _pack_circles(radii, pad=0.06):
    """Greedy packing: circles (largest first) are put at the first free spot along a spiral. Returns centres."""
    placed = []
    for r in radii:
        k = 0
        while True:
            a = 0.35 * k
            x, y = 0.12 * a * np.cos(a), 0.12 * a * np.sin(a)
            if all((x - px) ** 2 + (y - py) ** 2 >= (r + pr + pad) ** 2 for px, py, pr in placed):
                placed.append((x, y, r))
                break
            k += 1
    return [(x, y) for x, y, _ in placed]


def plot_module_network(ax, tf: pd.DataFrame, partners: pd.DataFrame, n_label: int = 20, highlight=(), title: str = "",
                        max_links: int = 4000, label_size: float = 8.0, node_scale: float = 2.2, legend: bool = True):
    """Every called TF of one cell type. TFs of one module sit together as a disc (most important TF in the middle); TFs
    without a collaborator form the outer ring. Grey line = collaboration. Node colour = module, node area = regulated
    targets. Named in the side columns: the top `n_label` TFs (black) and the TFs in `highlight` (blue).
    `label_size` (pt) is reduced automatically when a side column holds too many names to fit."""
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    t = tf.sort_values("importance", ascending=False).assign(lab=tf_labels(tf.sort_values("importance", ascending=False)))
    mods = t[t.module > 0].groupby("module").size().sort_values(ascending=False)
    radii = 0.1 * np.sqrt(mods.to_numpy()) if len(mods) else np.array([])
    pos = {}
    for (m, _), (cx, cy), r in zip(mods.items(), _pack_circles(radii), radii):
        names = list(t.tf[t.module == m])
        for i, tfn in enumerate(names):
            rr, th = 0.85 * r * np.sqrt(i / max(len(names), 1)), i * 2.39996
            pos[tfn] = (cx + rr * np.cos(th), cy + rr * np.sin(th))
    core = max((np.hypot(x, y) for x, y in pos.values()), default=0.5)
    lone = list(t.tf[t.module <= 0])
    for i, tfn in enumerate(lone):
        a = np.pi / 2 - 2 * np.pi * i / max(len(lone), 1)
        pos[tfn] = ((core + 0.25) * np.cos(a), (core + 0.25) * np.sin(a))
    scale = 1.0 / (core + 0.25)
    pos = {k: (x * scale, y * scale) for k, (x, y) in pos.items()}
    if len(partners):
        links = partners[partners.partner].sort_values("p_shared").head(max_links)
        ax.add_collection(LineCollection([[pos[a], pos[b]] for a, b in zip(links.tf_a, links.tf_b) if a in pos and b in pos],
                                         colors=GREY, linewidths=0.3, alpha=0.18, zorder=1, rasterized=True))
    smax = max(float(np.sqrt(t.n_targets.max())), 1.0)

    def size(n):
        return node_scale * (1.5 + 16 * np.sqrt(n) / smax)

    xy = np.array([pos[x] for x in t.tf])
    ax.scatter(xy[:, 0], xy[:, 1], s=size(t.n_targets), c=[module_color(m) for m in t.module], edgecolors=INK,
               linewidths=0.2, zorder=2)
    hl = set(highlight)
    named = t[t.tf.isin(hl) | (np.arange(len(t)) < n_label)]
    sides = {s: named[[s * pos[x][0] > 0 or (s == 1 and pos[x][0] == 0) for x in named.tf]] for s in (-1, 1)}
    y_top, y_bot = 1.0, (-0.86 if legend else -1.0)                       # the legend sits under the name columns
    ylim = (-1.12, 1.1)
    most = max(max(len(g) for g in sides.values()), 2)
    step_pt = (y_top - y_bot) / (most - 1) / (ylim[1] - ylim[0]) * ax.get_position().height * ax.figure.get_figheight() * 72
    fs = min(label_size, 0.8 * step_pt)
    for side, g in sides.items():
        g = g.assign(y=[pos[x][1] for x in g.tf]).sort_values("y", ascending=False)
        ys = np.linspace(y_top, y_bot, len(g)) if len(g) > 1 else np.array([0.0])
        for yl, r in zip(ys, g.itertuples()):
            col = DOWN if r.tf in hl else INK
            x, y = pos[r.tf]
            ax.plot([x, side * 1.2], [y, yl], color=col, lw=0.4, alpha=0.55, zorder=3)
            ax.scatter(x, y, s=size(r.n_targets), facecolors="none", edgecolors=col, linewidths=0.9, zorder=4)
            ax.text(side * 1.23, yl, r.lab, ha="left" if side > 0 else "right", va="center", fontsize=fs, style="italic", color=col,
                    fontweight="bold" if r.tf in hl else "normal")
    if legend:
        ns = sorted({int(v) for v in (10, 50, t.n_targets.max()) if v <= t.n_targets.max()})
        h = [Line2D([], [], marker="o", ls="", mfc=LIGHT, mec=INK, mew=0.3, ms=np.sqrt(size(n)), label=str(n)) for n in ns]
        lg = ax.legend(handles=h, title="Targets", loc="lower left", bbox_to_anchor=(0.0, 0.0), ncol=len(h), fontsize=fs - 1,
                       title_fontsize=fs - 1, handletextpad=0.1, columnspacing=0.8, borderpad=0, alignment="left")
        ax.add_artist(lg)
        h = [Line2D([], [], marker="o", ls="", mfc="none", mec=INK, mew=0.9, ms=4.5, label=f"Top {n_label}")]
        if hl:
            h.append(Line2D([], [], marker="o", ls="", mfc="none", mec=DOWN, mew=0.9, ms=4.5, label="Known regulator"))
        h.append(Line2D([], [], color=GREY, lw=0.8, label="Collaborate"))
        ax.legend(handles=h, loc="lower right", bbox_to_anchor=(1.0, 0.0), ncol=len(h), fontsize=fs - 1, handletextpad=0.3,
                  columnspacing=1.0, borderpad=0)
    ax.set_xlim(-1.75, 1.75)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, fontsize=label_size + 1.5)


def plot_tf_target_network(ax, tfs: pd.DataFrame, links: pd.DataFrame, pairs: pd.DataFrame | None = None, per_tf: int = 5,
                           highlight=(), title: str = "", max_tf_links: int = 80):
    """TFs and targets of one cell type, with links measured by the caller's method.
    tfs:   columns tf, score (+ line); drawn on the inner circle in this order, node area = score.
    links: columns tf, target, weight, effect ('up' / 'down'), target_is_tf. A link between two TFs of `tfs` is an arrow
           inside the circle; for every TF its `per_tf` heaviest other targets go on the outer ring. Line width = weight.
    pairs: optional undirected TF-TF links (tf_a, tf_b, weight), drawn as grey chords.
    highlight: TF names written in blue."""
    import matplotlib.patheffects as pe
    from matplotlib.patches import FancyArrowPatch
    t = tfs.reset_index(drop=True)
    names, labs = list(t.tf), tf_labels(t)
    R_TF, R_TG = 0.5, 1.0
    ang = {x: np.pi / 2 - 2 * np.pi * i / max(len(names), 1) for i, x in enumerate(names)}
    pos = {x: (R_TF * np.cos(a), R_TF * np.sin(a)) for x, a in ang.items()}
    l = links[links.tf.isin(names) & (links.tf != links.target)]
    tt = l[l.target.isin(names)].sort_values("weight", ascending=False).head(max_tf_links)
    tg = l[~l.target.isin(names)].sort_values("weight", ascending=False).groupby("tf", sort=False).head(per_tf)
    hl = set(highlight)
    halo = [pe.withStroke(linewidth=1.6, foreground="white")]

    def width(w, wmax, lo, hi):
        return lo + (hi - lo) * float(w) / wmax if wmax > 0 else lo

    if pairs is not None and len(pairs):
        p = pairs[pairs.tf_a.isin(names) & pairs.tf_b.isin(names)]
        pm = float(p.weight.max()) if len(p) else 1.0
        for r in p.itertuples():
            (x1, y1), (x2, y2) = pos[r.tf_a], pos[r.tf_b]
            ax.plot([x1, x2], [y1, y2], color=GREY, lw=width(r.weight, pm, 0.4, 2.2), alpha=0.4, zorder=1, solid_capstyle="round")
    # targets on the outer ring, ordered by the mean direction of their regulators
    if len(tg):
        vec = tg.assign(c=[np.cos(ang[x]) for x in tg.tf], s=[np.sin(ang[x]) for x in tg.tf]).groupby("target")[["c", "s"]].mean()
        clock = np.mod(np.pi / 2 - np.arctan2(vec.s, vec.c), 2 * np.pi)
        order = clock.sort_values(kind="stable").index
        # rotate the even spacing so that targets sit as close as possible to their regulators
        slots = 2 * np.pi * (np.arange(len(order)) + 0.5) / len(order)
        shift = float(np.angle(np.mean(np.exp(1j * (clock.loc[order].to_numpy() - slots)))))
        tang = {g: np.pi / 2 - (s + shift) for g, s in zip(order, slots)}
        is_tf = tg.groupby("target").target_is_tf.first()
        wm = float(tg.weight.max())
        for r in tg.itertuples():
            a = tang[r.target]
            ax.plot([pos[r.tf][0], R_TG * np.cos(a)], [pos[r.tf][1], R_TG * np.sin(a)], color=UP if r.effect == "up" else DOWN,
                    lw=width(r.weight, wm, 0.25, 1.1), alpha=0.55, zorder=2, solid_capstyle="round")
        for g, a in tang.items():
            right = np.cos(a) >= 0
            ax.scatter(R_TG * np.cos(a), R_TG * np.sin(a), s=7, color="white", edgecolor=INK, linewidths=0.4, zorder=3)
            ax.text(1.04 * R_TG * np.cos(a), 1.04 * R_TG * np.sin(a), g, rotation=np.degrees(a) + (0 if right else 180), rotation_mode="anchor",
                    ha="left" if right else "right", va="center", fontsize=6.5, style="italic",
                    fontweight="bold" if bool(is_tf.get(g, False)) else "normal")
    wm = float(tt.weight.max()) if len(tt) else 1.0
    for r in tt.itertuples():
        ax.add_patch(FancyArrowPatch(pos[r.tf], pos[r.target], connectionstyle="arc3,rad=0.2", arrowstyle="-|>", mutation_scale=6,
                                     lw=width(r.weight, wm, 0.5, 1.8), color=UP if r.effect == "up" else DOWN, alpha=0.9,
                                     shrinkA=4, shrinkB=4, zorder=4))
    smax = max(float(t.score.max()), 1e-12)
    for x, lab, sc in zip(names, labs, t.score):
        a = ang[x]
        ax.scatter(*pos[x], s=18 + 70 * max(float(sc), 0.0) / smax, color="#4D4D4D", edgecolor=INK, linewidths=0.4, zorder=5)
        ax.text(1.16 * R_TF * np.cos(a), 1.16 * R_TF * np.sin(a), lab, ha="left" if np.cos(a) > 0.05 else "right" if np.cos(a) < -0.05 else "center",
                va="center" if abs(np.sin(a)) < 0.95 else ("bottom" if np.sin(a) > 0 else "top"), fontsize=8, style="italic", fontweight="bold",
                color=DOWN if x in hl else INK, path_effects=halo, zorder=6)
    ax.set_xlim(-1.5, 1.5)
    ax.set_ylim(-1.5, 1.5)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, fontsize=10)


# ------------------------------------------------------------------ 4. TF card
def tf_card_data(tf: str, edges: pd.DataFrame, partners: pd.DataFrame, n_partners: int = 12, n_tfs: int = 8, n_genes: int = 14):
    """Pick what one card shows from the edge and partner tables of ONE cell type."""
    e = edges[edges.tf == tf].assign(a=lambda d: d.beta.abs())
    e = e.sort_values(["n_datasets", "a"] if "n_datasets" in e.columns else ["a"], ascending=False)
    p = partners[((partners.tf_a == tf) | (partners.tf_b == tf)) & partners.partner] if len(partners) else pd.DataFrame()
    if len(p):
        p = p.assign(other=np.where(p.tf_a == tf, p.tf_b, p.tf_a)).sort_values("p_shared")
    return dict(tf=tf, partners=p.head(n_partners), n_partners=len(p), tfs=e[e.target_is_tf].head(n_tfs), n_tfs=int(e.target_is_tf.sum()),
                genes=e[~e.target_is_tf].head(n_genes), n_genes=int((~e.target_is_tf).sum()))


def plot_tf_card(ax, card: dict, title: str = "", label: str | None = None):
    """Hub TF in the middle; collaborating TFs left; regulated TFs (bold, top right) and genes (below) right.
    Line colour = target goes up / down with the TF."""
    ax.set_xlim(-1.75, 1.85)
    ax.set_ylim(-0.06, 1.1)
    ax.axis("off")
    hub = (0.0, 0.5)
    P, T, G = card["partners"], card["tfs"], card["genes"]
    n_right = len(T) + len(G) + (1 if len(T) and len(G) else 0)
    ys_right = np.linspace(0.97, 0.0, max(n_right, 2))
    ys_left = np.linspace(0.92, 0.08, max(len(P), 2)) if len(P) > 1 else np.array([0.5])

    def spoke(x, y, color, ls="-", lw=0.6):
        ax.plot([hub[0], x], [hub[1], y], color=color, lw=lw, ls=ls, zorder=1, solid_capstyle="round")
        ax.scatter(x, y, s=7, color=color, linewidths=0, zorder=3)

    for y, r in zip(ys_left, P.itertuples()):
        spoke(-0.95, y, GREY, ls="-" if r.partner_sign >= 0 else (0, (2, 2)))
        ax.text(-1.02, y, r.other, ha="right", va="center", fontsize=5.5, style="italic")
    i = 0
    for r in T.itertuples():
        spoke(0.95, ys_right[i], UP if r.beta > 0 else DOWN)
        ax.text(1.02, ys_right[i], r.target, ha="left", va="center", fontsize=5.5, style="italic", fontweight="bold")
        i += 1
    if len(T) and len(G):
        i += 1
    for r in G.itertuples():
        spoke(0.95, ys_right[i], UP if r.beta > 0 else DOWN)
        ax.text(1.02, ys_right[i], r.target, ha="left", va="center", fontsize=5.5, style="italic")
        i += 1
    ax.scatter(*hub, s=150, color="#4D4D4D", edgecolor=INK, linewidths=0.5, zorder=4)
    ax.text(hub[0], hub[1] - 0.075, label or card["tf"], ha="center", va="top", fontsize=7, fontweight="bold", style="italic", zorder=5)
    ax.text(-0.95, 1.06, "Collaborators", ha="center", va="bottom", fontsize=5.5, color=GREY)
    ax.text(1.0, 1.06, "Targets", ha="center", va="bottom", fontsize=5.5, color=GREY)
    ax.set_title(title)


def card_legend(fig, x=0.01, y=0.005):
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=UP, lw=0.8, label="up"), Line2D([], [], color=DOWN, lw=0.8, label="down"),
         Line2D([], [], color=GREY, lw=0.8, label="collaborator"),
         Line2D([], [], color=GREY, lw=0.8, ls=(0, (2, 2)), label="antagonist")]
    fig.legend(handles=h, loc="lower left", bbox_to_anchor=(x, y), ncol=4, handlelength=1.4, columnspacing=1.2, handletextpad=0.4)


# ------------------------------------------------------------------ 5. TF clusters across cell types
def cluster_tfs(mat: pd.DataFrame, n_clusters: int = 6):
    """Hierarchical clustering (average linkage, correlation distance) of TFs on their row-scaled profile.
    Returns (row order, cluster id per TF numbered top to bottom)."""
    from scipy.cluster.hierarchy import fcluster, leaves_list, linkage
    from scipy.spatial.distance import pdist
    z = mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1).replace(0, 1), axis=0)
    if len(z) < 3:
        return list(mat.index), pd.Series(1, index=mat.index)
    with np.errstate(invalid="ignore", divide="ignore"):
        d = pdist(z.to_numpy(), metric="correlation")
    d = np.clip(np.where(np.isfinite(d), d, 1.0), 0.0, None)        # a flat profile has no correlation: treated as unrelated
    L = linkage(d, method="average")
    order = [mat.index[i] for i in leaves_list(L)]
    raw = pd.Series(fcluster(L, t=min(n_clusters, len(z)), criterion="maxclust"), index=mat.index)
    remap = {c: i + 1 for i, c in enumerate(pd.unique(raw.loc[order]))}
    return order, raw.map(remap)


def order_tfs_by_peak(mat: pd.DataFrame):
    """Order TFs by the cell type (column) where they score highest, following the column order, so the heatmap reads as
    a diagonal. Within a cell type the most specific TFs come first. Returns (row order, group id per TF = peak column, 1-based)."""
    m = mat.div(mat.max(axis=1).replace(0, 1), axis=0)
    peak = pd.Series(m.to_numpy().argmax(1) + 1, index=mat.index)
    key = pd.DataFrame({"peak": peak, "spread": m.sum(axis=1), "name": mat.index}, index=mat.index).sort_values(["peak", "spread", "name"])
    return list(key.index), peak


def plot_tf_clustermap(mat: pd.DataFrame, order, clusters: pd.Series, col_labels, row_labels=None, label_size: float = 7.0,
                       row_mm: float = 3.4, col_mm: float = 6.0, cbar_label: str = "Importance (row max = 1)", strip: bool = True):
    """Heatmap of TF x cell type, rows in cluster order with a colour strip (`strip`) and white gaps between TF clusters.
    The figure is sized from the number of rows and columns so that labels stay readable at `label_size` pt."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    m = mat.loc[order]
    m = m.div(m.max(axis=1).replace(0, 1), axis=0)
    left, right, top, bottom = 24.0, 30.0, 4.0, 34.0                      # mm margins: TF names, strip + colourbar, -, column names
    hm_w, hm_h = col_mm * m.shape[1], row_mm * len(m)
    W, H = left + hm_w + right, top + hm_h + bottom
    fig = plt.figure(figsize=(W * MM, H * MM))
    ax = fig.add_axes([left / W, bottom / H, hm_w / W, hm_h / H])
    im = ax.imshow(m.to_numpy(), aspect="auto", cmap="Reds", vmin=0, vmax=1, interpolation="nearest")
    ax.set_xticks(range(m.shape[1]))
    ax.set_xticklabels(col_labels, rotation=45, ha="right", rotation_mode="anchor", fontsize=label_size)
    ax.set_yticks(range(len(m)))
    ax.set_yticklabels(row_labels if row_labels is not None else m.index, style="italic", fontsize=label_size)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cl = clusters.loc[order].to_numpy()
    for i in np.where(cl[1:] != cl[:-1])[0]:
        ax.axhline(i + 0.5, color="white", lw=1.5)
    if strip:
        strip = fig.add_axes([(left + hm_w + 1.2) / W, bottom / H, 2.2 / W, hm_h / H])
        ncl = int(cl.max())
        strip.imshow(cl[:, None], aspect="auto", cmap=ListedColormap([module_color(i) for i in range(1, ncl + 1)]), vmin=1, vmax=ncl,
                     interpolation="nearest")
        strip.axis("off")
        for c in range(1, ncl + 1):
            idx = np.where(cl == c)[0]
            strip.text(1.5, idx.mean(), f"C{c}", ha="left", va="center", fontsize=label_size, transform=strip.get_yaxis_transform())
    cax = fig.add_axes([(left + hm_w + 14) / W, (bottom + hm_h - min(26, hm_h)) / H, 2.5 / W, min(26, hm_h) / H])
    cb = fig.colorbar(im, cax=cax)
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(labelsize=label_size - 1)
    cb.set_label(cbar_label, fontsize=label_size)
    return fig


# ------------------------------------------------------------------ 6. tables
COUNT_COLUMNS = ("n_tf_up", "n_tf_down", "n_gene_up", "n_gene_down", "n_partners")
PARTNER_DEFAULTS = {"partner": True, "n_shared": 1, "p_shared": 0.0, "partner_sign": 1, "a_regulates_b": np.nan, "b_regulates_a": np.nan}
TF_FIGURES = ("backbone", "heatmap", "ranking", "bars", "modules", "cards", "partners")


def _read_table(x, what: str):
    """A DataFrame, or a CSV / TSV path (``.gz`` allowed). An empty file gives None."""
    if x is None or isinstance(x, pd.DataFrame):
        return x
    path = str(x)
    stem = path[:-3] if path.lower().endswith(".gz") else path
    try:
        return pd.read_csv(path, sep="," if stem.lower().endswith(".csv") else "\t")
    except pd.errors.EmptyDataError:
        return None
    except UnicodeDecodeError as exc:
        raise ValueError(f"cannot read the {what} table {path}: not a text table ({exc})") from exc


def _need(df: pd.DataFrame, cols, what: str):
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise ValueError(f"the {what} table needs the column(s) {', '.join(missing)}; found: {', '.join(map(str, df.columns))}")


def _as_bool(s: pd.Series) -> pd.Series:
    if s.dtype == bool:
        return s
    if pd.api.types.is_numeric_dtype(s):
        return s.fillna(0).astype(float) != 0
    return s.astype(str).str.strip().str.lower().isin(["true", "t", "1", "yes", "y"])


def _check_tf(tf: pd.DataFrame, score: str = "importance") -> pd.DataFrame:
    _need(tf, ["tf", score], "TF")
    t = tf.copy()
    if "block" not in t.columns:
        t["block"] = ""
    t["block"], t["tf"] = t["block"].astype(str), t["tf"].astype(str)
    t["importance"] = pd.to_numeric(t[score], errors="coerce")
    t = t[t.importance.notna()].reset_index(drop=True)
    if t.empty:
        raise ValueError(f"the TF table has no row with a numeric '{score}'")
    dup = t[t.duplicated(["block", "tf"])]
    if len(dup):
        r = dup.iloc[0]
        raise ValueError(f"the TF table lists {r.tf} more than once" + (f" in {r.block}" if r.block else "")
                         + "; it needs one row per TF and cell type")
    if "rank" not in t.columns:
        t["rank"] = t.groupby("block").importance.rank(ascending=False, method="first").astype(int)
    if "n_targets" not in t.columns:
        t["n_targets"] = 1
    if "module" not in t.columns:
        t["module"] = 0
    elif not pd.api.types.is_numeric_dtype(t.module):          # named modules -> 1, 2, ... in order of appearance
        named = t.module.notna() & ~t.module.astype(str).str.strip().isin(["", "0", "none", "None", "nan"])
        t["module"] = np.where(named, pd.factorize(t.module.where(named))[0] + 1, 0)
    t["module"] = pd.to_numeric(t.module, errors="coerce").fillna(0).astype(int)
    t["n_targets"] = pd.to_numeric(t.n_targets, errors="coerce").fillna(0).clip(lower=0)
    return t


def _check_partners(partners) -> pd.DataFrame:
    cols = ["block", "tf_a", "tf_b"] + list(PARTNER_DEFAULTS)
    if partners is None or len(partners) == 0:
        return pd.DataFrame(columns=cols).astype({"partner": bool})
    _need(partners, ["tf_a", "tf_b"], "partner")
    p = partners.copy()
    p.attrs.setdefault("given", [str(c) for c in partners.columns])          # the columns supplied, before defaults
    if "block" not in p.columns:
        p["block"] = ""
    if "r" in p.columns:                                        # a correlation stands in for the columns it implies
        p["r"] = pd.to_numeric(p.r, errors="coerce")
        if "p_shared" not in p.columns:
            p["p_shared"] = (1.0 - p.r.abs().clip(upper=1.0)).fillna(1.0)     # strongest correlation first
        if "partner_sign" not in p.columns:
            p["partner_sign"] = np.where(p.r < 0, -1, 1)
    for c, v in PARTNER_DEFAULTS.items():
        if c not in p.columns:
            p[c] = v
    p["block"], p["tf_a"], p["tf_b"] = p["block"].astype(str), p["tf_a"].astype(str), p["tf_b"].astype(str)
    p["partner"] = _as_bool(p.partner)
    for c in ("n_shared", "p_shared", "partner_sign", "a_regulates_b", "b_regulates_a"):
        p[c] = pd.to_numeric(p[c], errors="coerce")
    p["n_shared"], p["p_shared"], p["partner_sign"] = p.n_shared.fillna(1), p.p_shared.fillna(0.0), p.partner_sign.fillna(1)
    return p


def _check_edges(edges, tf_names=()) -> pd.DataFrame:
    _need(edges, ["tf", "target"], "edge")
    e = edges.copy()
    if "block" not in e.columns:
        e["block"] = ""
    e["block"], e["tf"], e["target"] = e["block"].astype(str), e["tf"].astype(str), e["target"].astype(str)
    if "beta" not in e.columns:
        if "effect" in e.columns:
            e["beta"] = np.where(e.effect.astype(str).str.lower().isin(["down", "-", "-1", "repression", "negative"]), -1.0, 1.0)
        else:
            w = next((c for c in ("weight", "mor", "score", "importance") if c in e.columns), None)
            e["beta"] = pd.to_numeric(e[w], errors="coerce") if w else 1.0
    e["beta"] = pd.to_numeric(e.beta, errors="coerce")
    e = e[e.beta.notna() & (e.tf != e.target)].reset_index(drop=True)
    if "target_is_tf" in e.columns:
        e["target_is_tf"] = _as_bool(e.target_is_tf)
    else:
        e["target_is_tf"] = e.target.isin(set(e.tf) | set(tf_names))
    return e


def read_tf_tables(tf, partners=None, edges=None, score: str = "importance"):
    """Read and check the tables behind the TF figures. Returns ``(tf, partners, edges)``.

    Each argument is a DataFrame or a path to a CSV / TSV file (``.gz`` allowed).

    Parameters
    ----------
    tf : one row per TF and cell type. Needs ``tf`` and the score column; ``block`` names the cell
        type (left out for a single cell type). Optional: ``rank``, ``module`` (0 = no module),
        ``n_targets`` (node size), ``line`` (``E`` adds a * to the name), and for
        :func:`plot_tf_bars` ``n_tf_up``, ``n_tf_down``, ``n_gene_up``, ``n_gene_down``, ``n_partners``.
    partners : one row per TF pair. Needs ``tf_a`` and ``tf_b``. Optional: ``block``, ``partner``
        (True = the two TFs collaborate; default True), ``n_shared`` (line width), ``p_shared``
        (which lines are kept), ``partner_sign`` (negative = dashed), ``a_regulates_b`` and
        ``b_regulates_a`` (a number draws an arrow; positive = up, negative = down), ``r``
        (correlation of the two TFs: ranks the partners of a TF in :func:`find_tf_partners`).
    edges : one row per TF -> target link. Needs ``tf`` and ``target``; ``beta`` (or ``effect`` =
        up / down) gives the sign. Optional: ``block``, ``target_is_tf``.
    score : column of the TF table that ranks the TFs (default ``importance``).
    """
    t = _read_table(tf, "TF")
    if t is None:
        raise ValueError("the TF table is empty")
    t = _check_tf(t, score)
    p = _check_partners(_read_table(partners, "partner"))
    e = _read_table(edges, "edge")
    e = _check_edges(e, set(t.tf)) if e is not None else None
    if "n_partners" not in t.columns and len(p):
        pp = p[p.partner]
        n = pd.concat([pp[["block", "tf_a"]].set_axis(["block", "tf"], axis=1), pp[["block", "tf_b"]].set_axis(["block", "tf"], axis=1)])
        t = t.merge(n.value_counts().rename("n_partners").reset_index(), on=["block", "tf"], how="left")
        t["n_partners"] = t.n_partners.fillna(0).astype(int)
    return t, p, e


def tf_tables_from_edges(edges, importance=None, min_shared: int = 3, min_fold: float = 2.0, fdr: float = 0.05,
                         inflation: float = 2.0):
    """TF table and partner table from a plain TF -> target edge list. Returns ``(tf, partners)``.

    Use this when you have a regulatory network (pySCENIC regulons, a decoupler network, your own
    regression) but no per-TF summary. Each cell type (``block``) is treated on its own.

    * Two TFs collaborate when they share at least `min_shared` targets, at least `min_fold` times
      the number expected by chance, with a Benjamini-Hochberg q below `fdr` (hypergeometric test;
      the universe is every target gene of the cell type). The pair is marked antagonistic
      (dashed line) when the two TFs move most of their shared targets in opposite directions.
    * Modules are Markov clusters (MCL, `inflation`) of the collaboration graph.
    * An arrow is drawn between two TFs when one is a target of the other.
    * `importance` gives the TF score: a dict or Series (TF -> score), or a DataFrame with ``tf``,
      ``importance`` and optionally ``block``. Without it the number of targets is used; label the
      axis accordingly, for example ``score_label="Targets (n)"``.
    """
    import networkx as nx
    from scipy.stats import hypergeom

    from .enrichment import bh_fdr
    from .network import mcl_clusters

    e = _check_edges(_read_table(edges, "edge"))
    if e.empty:
        raise ValueError("the edge table has no usable row (it needs tf, target and a numeric beta or an up/down effect)")
    e = e.drop_duplicates(["block", "tf", "target"])
    tf_rows, partner_rows = [], []
    for block, eb in e.groupby("block", sort=False):
        tfs, genes = list(pd.unique(eb.tf)), list(pd.unique(eb.target))
        ti, gi = {t: i for i, t in enumerate(tfs)}, {g: i for i, g in enumerate(genes)}
        S = np.zeros((len(tfs), len(genes)), dtype=np.float32)
        S[eb.tf.map(ti).to_numpy(), eb.target.map(gi).to_numpy()] = np.where(eb.beta.to_numpy() >= 0, 1.0, -1.0)
        M = np.abs(S)
        size = M.sum(1)
        is_tf = eb.groupby("target").target_is_tf.first().reindex(genes).to_numpy(bool)
        up = S > 0
        t = pd.DataFrame(dict(block=block, tf=tfs, n_targets=size.astype(int),
                              n_regulated_tfs=M[:, is_tf].sum(1).astype(int), n_regulated_genes=M[:, ~is_tf].sum(1).astype(int),
                              n_tf_up=up[:, is_tf].sum(1), n_tf_down=(S < 0)[:, is_tf].sum(1),
                              n_gene_up=up[:, ~is_tf].sum(1), n_gene_down=(S < 0)[:, ~is_tf].sum(1)))
        member, co = {}, None
        if len(tfs) > 1:
            iu = np.triu_indices(len(tfs), 1)
            sh, agree = (M @ M.T)[iu], (S @ S.T)[iu]
            na, nb = size[iu[0]], size[iu[1]]
            p = hypergeom.sf(sh - 1, len(genes), na, nb)
            B = np.full((len(tfs), len(tfs)), np.nan)
            tt = eb[eb.target.isin(ti)]
            if len(tt):        # an empty selection maps to a non-integer dtype, which cannot index
                B[tt.tf.map(ti).to_numpy(), tt.target.map(ti).to_numpy()] = tt.beta.to_numpy()
            arr = np.array(tfs)
            co = pd.DataFrame(dict(block=block, tf_a=arr[iu[0]], tf_b=arr[iu[1]], n_shared=sh.astype(int), n_a=na.astype(int),
                                   n_b=nb.astype(int), fold_shared=sh / np.maximum(na * nb / len(genes), 1e-9), p_shared=p,
                                   q_shared=bh_fdr(p), a_regulates_b=B[iu], b_regulates_a=B.T[iu]))
            co["partner"] = (co.q_shared < fdr) & (co.n_shared >= min_shared) & (co.fold_shared >= min_fold)
            co["partner_sign"] = np.where(co.partner, np.where(agree >= 0, 1, -1), 0).astype(int)
            co = co[co.partner | co.a_regulates_b.notna() | co.b_regulates_a.notna()].reset_index(drop=True)
            G = nx.Graph()
            G.add_nodes_from(tfs)
            for r in co[co.partner].itertuples():
                G.add_edge(r.tf_a, r.tf_b, weight=float(min(-np.log10(max(r.p_shared, 1e-300)), 50.0)))
            for i, c in enumerate(sorted(mcl_clusters(G, inflation=inflation), key=lambda c: (-len(c), sorted(c)[0])), 1):
                for x in c:
                    member[x] = i if len(c) > 1 else 0
            partner_rows.append(co)
        pc = pd.concat([co.tf_a[co.partner], co.tf_b[co.partner]]).value_counts() if co is not None and len(co) else pd.Series(dtype=int)
        t["n_partners"] = [int(pc.get(x, 0)) for x in tfs]
        t["module"] = [member.get(x, 0) for x in tfs]
        tf_rows.append(t)
    tf = pd.concat(tf_rows, ignore_index=True)
    if importance is None:
        tf["importance"] = tf.n_targets.astype(float)
    elif isinstance(importance, pd.DataFrame):
        _need(importance, ["tf", "importance"], "importance")
        imp = importance.astype({"tf": str})
        on = ["block", "tf"] if "block" in imp.columns else ["tf"]
        if "block" in imp.columns:
            imp = imp.astype({"block": str})
        tf = tf.merge(imp[on + ["importance"]].drop_duplicates(on), on=on, how="left")
    else:
        tf["importance"] = tf.tf.map(dict(importance))
    tf["importance"] = pd.to_numeric(tf.importance, errors="coerce").fillna(0.0)
    tf = tf.sort_values(["importance", "n_targets"], ascending=False, kind="stable")
    tf = tf.set_index("block").loc[list(pd.unique(e.block))].reset_index()        # blocks in input order, TFs by score
    tf.insert(1, "rank", tf.groupby("block").cumcount() + 1)
    cols = ["block", "tf_a", "tf_b", "n_shared", "n_a", "n_b", "fold_shared", "p_shared", "q_shared", "a_regulates_b", "b_regulates_a",
            "partner", "partner_sign"]
    partners = pd.concat(partner_rows, ignore_index=True) if partner_rows else pd.DataFrame(columns=cols).astype({"partner": bool})
    return tf, partners


def tf_importance_matrix(tf, n: int = 20, select: str = "top", blocks=None, score: str = "importance") -> pd.DataFrame:
    """TF x cell type matrix of the score (0 where a TF is absent), for :func:`plot_tf_heatmap`.

    select : ``"top"`` = the `n` TFs with the best rank in any cell type (every number 1 first,
        then the number 2s); ``"all"`` = every TF that is in the top `n` of at least one cell type.
    """
    t = _check_tf(_read_table(tf, "TF"), score)
    blocks = _blocks(t, blocks)
    if select == "top":
        names = t.sort_values(["rank", "importance"], ascending=[True, False]).drop_duplicates("tf").head(n).tf
    elif select == "all":
        names = t[t["rank"] <= n].tf.unique()
    else:
        raise ValueError("select must be 'top' or 'all'")
    mat = t[t.tf.isin(set(names)) & t.block.isin(blocks)].pivot_table(index="tf", columns="block", values="importance", aggfunc="first")
    mat = mat.reindex(columns=blocks).fillna(0)
    return mat[mat.max(axis=1) > 0]


# ------------------------------------------------------------------ 7. whole figures
def _blocks(tf: pd.DataFrame, blocks=None) -> list:
    have = list(pd.unique(tf.block))
    if blocks is None:
        return have
    blocks = [blocks] if isinstance(blocks, str) else [str(b) for b in blocks]
    unknown = [b for b in blocks if b not in have]
    if unknown:
        raise ValueError(f"cell type(s) not in the TF table: {'; '.join(unknown)}. Found: {'; '.join(have)}")
    return blocks


def _one_block(tf: pd.DataFrame, block) -> str:
    have = list(pd.unique(tf.block))
    if block is None:
        if len(have) > 1:
            raise ValueError(f"choose one cell type with block=...: {'; '.join(have)}")
        return have[0]
    return _blocks(tf, [block])[0]


def _label(block: str, labels) -> str:
    return str(labels.get(block, block)) if labels else block


def _join(label: str, rest: str) -> str:
    return f"{label}: {rest}" if label else rest


def _hl(highlight, block):
    """highlight = None, a list of TF names (every cell type) or a dict {cell type: [TF, ...]}."""
    if highlight is None:
        return None
    if isinstance(highlight, dict):
        return list(highlight.get(block, ()))
    return [highlight] if isinstance(highlight, str) else list(highlight)


def _style(extra=None):
    import matplotlib

    return matplotlib.rc_context({**NATURE_RC, **(extra or {})})


def _save(fig, path, dpi):
    if path:
        fig.savefig(path, dpi=dpi, facecolor="white")
    return fig


def plot_tf_backbones(tf, partners=None, path=None, n: int = 20, blocks=None, labels=None, ncol=None, radial_labels=None,
                      max_links=None, highlight=None, legend: bool = True, score: str = "importance", dpi: int = 300):
    """Top-`n` TF backbone of every cell type, one circle per cell type.

    On each circle the top `n` TFs are grouped by module, so neighbours collaborate. Node colour =
    module (light grey = none), node area = number of targets. Grey line = the two TFs collaborate
    (dashed = antagonists; width = shared targets). Arrow = one TF is a target of the other
    (vermillion = up, blue = down).

    Parameters
    ----------
    tf, partners : tables or paths, see :func:`read_tf_tables`
    path : output file; the extension sets the format
    n : TFs per circle
    blocks : cell types to draw, in this order (default: all, in table order)
    labels : dict {cell type: panel title}
    ncol : panels per row (default 3; 2 with radial labels)
    radial_labels : write names along the radius (default: when `n` is above 25)
    max_links : collaboration lines per circle, strongest first (default 60; 250 with radial labels)
    highlight : TF names written in blue bold: a list, or a dict {cell type: [TF, ...]}
    """
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    tf, partners, _ = read_tf_tables(tf, partners, score=score)
    blocks = _blocks(tf, blocks)
    radial = n > 25 if radial_labels is None else bool(radial_labels)
    per_row = 2 if radial else 3
    ncol = max(1, min(int(ncol or per_row), len(blocks)))
    nrow = int(np.ceil(len(blocks) / ncol))
    col_w, row_h = W2 / per_row, (93 if radial else 54) * MM
    shown = pd.concat([tf[tf.block == b].sort_values("importance", ascending=False).head(n) for b in blocks])
    nodes = _node_handles(shown)
    base = (4.9 if ncol > 1 else 9.0) * MM
    band = _legend_band(nodes, col_w * ncol, base) if legend else 0.0
    fixed = radial or ncol == 1 or nrow == 1                                       # tight_layout clips the titles of these layouts
    H = row_h * nrow + (band if fixed else 0.0)
    with _style():
        fig, axes = plt.subplots(nrow, ncol, figsize=(col_w * ncol, H), squeeze=False)
        for ax, b in zip(axes.ravel(), blocks):
            plot_backbone(ax, tf[tf.block == b], partners[partners.block == b], n=n, title=_label(b, labels),
                          max_links=max_links or (250 if radial else 60), radial_labels=radial, highlight=_hl(highlight, b) or ())
        for ax in axes.ravel()[len(blocks):]:
            ax.axis("off")
        if legend:
            h = [Line2D([], [], color=GREY, lw=1, label="collaborate"),
                 Line2D([], [], color=UP, lw=0.8, marker=">", ms=2.5, label="regulates, up"),
                 Line2D([], [], color=DOWN, lw=0.8, marker=">", ms=2.5, label="regulates, down")]
            _legends(fig, h, nodes, 3 if ncol > 1 else 2, col_w * ncol)
        if fixed:
            fig.subplots_adjust(left=0.01, right=0.99, top=1 - 6 * MM / H, bottom=(band + 1 * MM) / H, wspace=0.02,
                                hspace=0.12 if radial else 0.2)
        else:
            fig.tight_layout(pad=0.5, rect=(0, band / H, 1, 1))
        return _save(fig, path, dpi)


def plot_tf_heatmap(tf, path=None, n: int = 20, select: str = "top", order: str = "peak", blocks=None, labels=None,
                    n_clusters: int = 6, label_size=None, score: str = "importance", dpi: int = 300):
    """Heat map of TF x cell type: where each TF matters most.

    Colour = score of the TF in that cell type, scaled so that the TF's strongest cell type is 1.
    It says where a TF matters most, not how strong it is compared with other TFs.

    Parameters
    ----------
    select : ``"top"`` = the `n` TFs with the best rank in any cell type; ``"all"`` = every TF in
        the top `n` of at least one cell type
    order : ``"peak"`` = rows ordered by the cell type where the TF scores highest, following the
        columns, so the dark cells run down the diagonal; ``"cluster"`` = hierarchical clustering
        into `n_clusters` groups, shown as a colour strip
    blocks : cell types (columns), in this order
    """
    t = _check_tf(_read_table(tf, "TF"), score)
    blocks = _blocks(t, blocks)
    mat = tf_importance_matrix(t, n=n, select=select, blocks=blocks)
    if mat.empty:
        raise ValueError("no TF with a positive score to draw")
    if order == "peak":
        rows, groups = order_tfs_by_peak(mat)
    elif order == "cluster":
        rows, groups = cluster_tfs(mat, n_clusters=n_clusters)
    else:
        raise ValueError("order must be 'peak' or 'cluster'")
    star = t.groupby("tf").line.agg(lambda s: (s == "E").mean() >= 0.5) if "line" in t.columns else {}
    big = len(mat) <= 25
    with _style():
        fig = plot_tf_clustermap(mat, rows, groups, [_label(b, labels) for b in blocks],
                                 row_labels=[f"{x}*" if star.get(x, False) else x for x in rows],
                                 label_size=label_size or (7.5 if big else 6.5), row_mm=4.2 if big else 3.0,
                                 col_mm=7.0 if big else 6.0, strip=order == "cluster")
        return _save(fig, path, dpi)


def plot_tf_rankings(tf, path=None, blocks=None, labels=None, n_label: int = 6, highlight=None, also_top: bool = False,
                     ncol: int = 3, score_label: str = SCORE_LABEL, score: str = "importance", dpi: int = 300):
    """Rank plot of every TF, one panel per cell type. The top `n_label` TFs are named.

    highlight : TF names (a list, or a dict {cell type: [TF, ...]}) marked in blue and named with
        their rank instead of the top `n_label`; with `also_top` the top TFs are named as well.
    """
    import matplotlib.pyplot as plt

    t = _check_tf(_read_table(tf, "TF"), score)
    blocks = _blocks(t, blocks)
    ncol = max(1, min(int(ncol), len(blocks)))
    nrow = int(np.ceil(len(blocks) / ncol))
    with _style(RANK_RC):
        fig, axes = plt.subplots(nrow, ncol, figsize=(W2 * ncol / 3, (74 if highlight is not None else 56) * MM * nrow), squeeze=False)
        for ax, b in zip(axes.ravel(), blocks):
            plot_tf_ranking(ax, t[t.block == b], n_label=n_label, title=_label(b, labels), highlight=_hl(highlight, b), also_top=also_top)
        for ax in axes.ravel()[len(blocks):]:
            ax.axis("off")
        for ax in axes[:, 0]:
            ax.set_ylabel(score_label)
        for ax in axes[-1]:
            ax.set_xlabel("TF rank")
        fig.tight_layout(pad=0.6, w_pad=1.0, h_pad=1.2)
        return _save(fig, path, dpi)


def plot_tf_bars(tf, block=None, path=None, n: int = 20, title=None, extra=None, score_label: str = SCORE_LABEL,
                 score: str = "importance", dpi: int = 300):
    """Top `n` TFs of one cell type as aligned bar panels: score, regulated TFs, regulated genes
    (vermillion = up with the TF, blue = down) and collaborating TFs.

    extra : ``(column, axis label, x max)`` adds a dot panel for another column of the TF table.
    """
    import matplotlib.pyplot as plt

    t = _check_tf(_read_table(tf, "TF"), score)
    block = _one_block(t, block)
    missing = [c for c in COUNT_COLUMNS if c not in t.columns]
    if missing:
        raise ValueError(f"the bar figure needs the TF-table column(s) {', '.join(missing)}; tf_tables_from_edges() makes them from an edge list")
    with _style():
        fig = plt.figure(figsize=(W2, max(40.0, 18.0 + 3.0 * n) * MM))
        plot_top_tf_bars(fig, t[t.block == block], n=n, title=block if title is None else title, extra=extra, score_label=score_label)
        return _save(fig, path, dpi)


def plot_tf_modules(tf, partners=None, block=None, path=None, n_label: int = 20, highlight=None, title=None,
                    score: str = "importance", dpi: int = 300):
    """Every TF of one cell type. Each disc is one module (TFs that collaborate), with its top TF
    in the middle; TFs without a collaborator form the outer ring. Named at the sides: the top
    `n_label` TFs (black) and the TFs in `highlight` (blue bold)."""
    import matplotlib.pyplot as plt

    tf, partners, _ = read_tf_tables(tf, partners, score=score)
    block = _one_block(tf, block)
    t = tf[tf.block == block]
    with _style():
        fig = plt.figure(figsize=(W2, 124 * MM))
        ax = fig.add_axes([0.01, 0.01, 0.98, 0.92])                 # fixed before drawing: the name size is fitted to it
        plot_module_network(ax, t, partners[partners.block == block], n_label=n_label, highlight=_hl(highlight, block) or (),
                            title=_join(block, f"{len(t)} TFs") if title is None else title)
        return _save(fig, path, dpi)


def plot_tf_cards(tf, edges, partners=None, path=None, tfs=None, block=None, n_top: int = 3, labels=None, ncol: int = 3,
                  score: str = "importance", dpi: int = 300):
    """TF cards: the TF in the middle, its collaborators on the left (dashed = antagonist), the
    TFs it regulates (bold) and its strongest target genes on the right (vermillion = up, blue = down).

    tfs : one TF name or a list -> one card per cell type in which the TF is present
        (limited to `block` when given). Without `tfs`: the top `n_top` TFs of `block`.
    """
    import matplotlib.pyplot as plt

    tf, partners, edges = read_tf_tables(tf, partners, edges, score=score)
    if edges is None:
        raise ValueError("TF cards need the edge table")
    if tfs is None:
        b = _one_block(tf, block)
        top = tf[tf.block == b].sort_values("importance", ascending=False).head(n_top)
        items = [(b, x) for x in top.tf]
    else:
        tfs = [tfs] if isinstance(tfs, str) else list(tfs)
        blocks = _blocks(tf, None if block is None else [block])
        absent = [x for x in tfs if x not in set(tf.tf[tf.block.isin(blocks)])]
        if absent:
            raise ValueError(f"TF(s) not in the TF table: {', '.join(absent)}")
        items = [(b, x) for x in tfs for b in blocks if ((tf.block == b) & (tf.tf == x)).any()]
    ncol = max(1, min(int(ncol), len(items)))
    nrow = int(np.ceil(len(items) / ncol))
    with _style():
        fig, axes = plt.subplots(nrow, ncol, figsize=(W2 * ncol / 3, 88 * MM * nrow), squeeze=False)
        for ax, (b, x) in zip(axes.ravel(), items):
            row = tf[(tf.block == b) & (tf.tf == x)].iloc[0]
            plot_tf_card(ax, tf_card_data(x, edges[edges.block == b], partners[partners.block == b]),
                         title=_join(_label(b, labels), f"rank {int(row['rank'])}"), label=tf_labels(row.to_frame().T)[0])
        for ax in axes.ravel()[len(items):]:
            ax.axis("off")
        fig.subplots_adjust(left=0.01, right=0.99, top=1 - 0.07 / nrow, bottom=0.08 / nrow, wspace=0.05, hspace=0.2)
        card_legend(fig, y=0.005 / nrow)
        return _save(fig, path, dpi)


# ------------------------------------------------------------------ 8. TFs correlated with one TF
def _match_tf(query, names) -> str:
    """The TF that `query` names: an exact match, else the only name that differs by case."""
    import difflib

    q = str(query).strip()
    names = list(dict.fromkeys(map(str, names)))
    if q in names:
        return q
    same = [x for x in names if x.lower() == q.lower()]
    if len(same) == 1:
        return same[0]
    low = set(difflib.get_close_matches(q.lower(), [x.lower() for x in names], n=5, cutoff=0.6))
    close = [x for x in names if x.lower() in low]
    raise ValueError(f"TF not in the TF or partner table: {q}" + (f". Close names: {', '.join(close)}" if close else ""))


def _partner_tables(tf, partners, score: str = "importance"):
    """Checked TF and partner tables, and the partner columns the user supplied. Without a TF table, a plain one is made
    from the names in the partner table."""
    raw = _read_table(partners, "partner")
    have = set(raw.attrs.get("given", raw.columns)) if raw is not None else set()
    if tf is not None:
        t, p, _ = read_tf_tables(tf, raw, score=score)
        return t, p, have
    p = _check_partners(raw)
    names = pd.concat([p[["block", "tf_a"]].set_axis(["block", "tf"], axis=1), p[["block", "tf_b"]].set_axis(["block", "tf"], axis=1)])
    if names.empty:
        raise ValueError("the partner table is empty")
    return _check_tf(names.drop_duplicates().assign(importance=0.0).reset_index(drop=True)), p, have


def _has_r(partners: pd.DataFrame) -> bool:
    return "r" in partners.columns and bool(partners.r.notna().any())


def _partner_list(t: pd.DataFrame, p: pd.DataFrame, q: str, blocks) -> pd.DataFrame:
    """Every partner of `q`, one row per partner and cell type, strongest first within a cell type. `strength` ranks the
    partners and sets the line width: |r| when the table has a correlation, else the number of shared targets."""
    use_r = _has_r(p)
    m = p[p.partner & p.block.isin(blocks) & ((p.tf_a == q) | (p.tf_b == q)) & (p.tf_a != p.tf_b)]
    a = (m.tf_a == q).to_numpy()
    r = m.r.to_numpy(float) if "r" in m.columns else np.full(len(m), np.nan)
    out = pd.DataFrame({"block": m.block.to_numpy(), "tf": q, "partner_tf": np.where(a, m.tf_b, m.tf_a), "r": r,
                        "sign": np.where(np.isfinite(r), np.where(r < 0, -1, 1), np.where(m.partner_sign.to_numpy() < 0, -1, 1)),
                        "n_shared": m.n_shared.to_numpy(), "p_shared": m.p_shared.to_numpy(),
                        "regulates": np.where(a, m.a_regulates_b, m.b_regulates_a),
                        "regulated_by": np.where(a, m.b_regulates_a, m.a_regulates_b)})
    out["strength"] = np.nan_to_num(np.abs(r)) if use_r else out.n_shared.astype(float)
    info = t[["block", "tf", "rank", "importance", "module", "n_targets"]]
    out = out.merge(info.set_axis(["block", "partner_tf", "partner_rank", "partner_importance", "partner_module", "partner_targets"], axis=1),
                    on=["block", "partner_tf"], how="left")
    own = info[info.tf == q].set_index("block").module
    out["same_module"] = (out.partner_module > 0) & (out.partner_module == out.block.map(own))
    out["n_blocks"] = out.groupby("partner_tf").block.transform("nunique")
    out["_b"] = out.block.map({b: i for i, b in enumerate(blocks)})
    out = out.sort_values(["_b", "strength", "p_shared", "partner_tf"], ascending=[True, False, True, True], kind="stable")
    return out.drop(columns="_b").reset_index(drop=True)


def find_tf_partners(tf, partners, query, blocks=None, n=None, sign=None, score: str = "importance") -> pd.DataFrame:
    """Search the partner table for every TF correlated with one TF. Returns one row per partner and cell type.

    A partner is a TF that shares a row of the partner table with `query` in which ``partner`` is
    True. What that means is set by the table: correlated activity, shared targets, or both.

    Parameters
    ----------
    tf, partners : tables or paths, see :func:`read_tf_tables`. `tf` may be None: the search then
        needs the partner table only, and the columns taken from the TF table are left out.
    query : the TF to search for. Case is ignored when that leaves one match.
    blocks : cell types to search (default: all)
    n : keep the `n` strongest partners of each cell type (default: all)
    sign : 1 keeps the TFs that move with `query`, -1 those that move against it (default: both)

    Returns
    -------
    A table sorted by cell type, strongest partner first, with the columns

    ``block``, ``tf`` (the query), ``partner_tf``;
    ``r`` : correlation of the two TFs, when the partner table has an ``r`` column;
    ``sign`` : 1 = the two TFs move together, -1 = in opposite directions;
    ``n_shared``, ``p_shared`` : shared targets and the P-value of the overlap, when in the partner table;
    ``regulates``, ``regulated_by`` : signed strength of the link `query` -> partner and partner -> `query`;
    ``partner_rank``, ``partner_importance``, ``partner_module`` : the partner in the TF table;
    ``same_module`` : True when the partner is in the module of `query`;
    ``n_blocks`` : number of searched cell types in which the two TFs are partners.

    Partners are ranked by \\|r\\| when the table has a correlation, else by the number of shared targets.
    """
    t, p, have = _partner_tables(tf, partners, score)
    blocks = _blocks(t, blocks)
    q = _match_tf(query, pd.concat([t.tf, p.tf_a, p.tf_b]))
    out = _partner_list(t, p, q, blocks)
    if sign is not None:
        if sign not in (1, -1):
            raise ValueError("sign must be 1, -1 or None")
        out = out[out["sign"] == sign]
    if n is not None:
        out = out.groupby("block", sort=False).head(int(n))
    drop = ["strength", "partner_targets"] + [c for c in ("r", "n_shared", "p_shared") if c not in have]
    if tf is None:
        drop += ["partner_rank", "partner_importance", "partner_module", "same_module"]
    return out.drop(columns=drop).reset_index(drop=True)


def plot_partner_network(ax, query: str, tf: pd.DataFrame, partners: pd.DataFrame, n: int = 20, title: str = "",
                         inner_links: bool = True, max_links: int = 80, radial_labels: bool = False, highlight=()):
    """One cell type: `query` in the centre, its `n` strongest partners on a circle, grouped by module.

    Grey line from the centre = the two TFs are partners (dashed = they move in opposite directions; width = \\|r\\|, or the
    shared targets when the table has no correlation). Thin grey line between two TFs on the circle = these two are
    partners as well (`inner_links`, the `max_links` strongest). Arrow = one TF is a target of the other (vermillion up,
    blue down). Node colour = module, node area = regulated targets. `tf` and `partners` are the checked tables of ONE
    cell type. Returns (partners shown, partners in all)."""
    import matplotlib.patheffects as pe
    from matplotlib.patches import FancyArrowPatch
    block = [str(partners.block.iloc[0])] if len(partners) else [""]
    lst = _partner_list(tf, partners, query, block)
    total = len(lst)
    lst = lst.head(n)
    lst = lst.assign(mkey=np.where(lst.partner_module > 0, lst.partner_module, 10 ** 6)).sort_values(["mkey", "strength"], ascending=[True, False])
    names = list(lst.partner_tf)
    star = dict(zip(tf.tf, tf_labels(tf)))
    ang = {x: np.pi / 2 - 2 * np.pi * i / max(len(names), 1) for i, x in enumerate(names)}
    pos = {x: (np.cos(a), np.sin(a)) for x, a in ang.items()}
    hl = set(highlight)
    if inner_links and len(names) > 1:
        inner = partners[partners.partner & partners.tf_a.isin(names) & partners.tf_b.isin(names)]
        inner = inner.assign(w=inner.r.abs().fillna(0.0) if _has_r(partners) else inner.n_shared.astype(float))
        for r in inner.sort_values(["w", "p_shared"], ascending=[False, True]).head(max_links).itertuples():
            (x1, y1), (x2, y2) = pos[r.tf_a], pos[r.tf_b]
            ax.plot([x1, x2], [y1, y2], color=GREY, lw=0.3, alpha=0.3, zorder=1, ls="-" if r.partner_sign >= 0 else (0, (2, 2)))
    wmax = max(float(lst.strength.max()), 1e-9) if len(lst) else 1.0
    for r in lst.itertuples():
        x, y = pos[r.partner_tf]
        ax.plot([0, x], [0, y], color="#5A5A5A", lw=0.4 + 1.6 * r.strength / wmax, alpha=0.6, zorder=2,
                ls="-" if r.sign >= 0 else (0, (2, 2)), solid_capstyle="round")
        for src, dst, beta in (((0, 0), (x, y), r.regulates), ((x, y), (0, 0), r.regulated_by)):
            if np.isfinite(beta):
                ax.add_patch(FancyArrowPatch(src, dst, connectionstyle="arc3,rad=0.22", arrowstyle="-|>", mutation_scale=4, lw=0.6,
                                             color=UP if beta > 0 else DOWN, alpha=0.9, shrinkA=6, shrinkB=5, zorder=3))
    own = tf[tf.tf == query]
    own_targets = float(own.n_targets.iloc[0]) if len(own) else 1.0
    targets = lst.partner_targets.fillna(1.0).to_numpy(float)
    smax = max(float(np.sqrt(max(targets.max() if len(targets) else 1.0, own_targets))), 1.0)
    for r, nt in zip(lst.itertuples(), targets):
        x, y = pos[r.partner_tf]
        a = ang[r.partner_tf]
        ax.scatter(x, y, s=12 + 70 * np.sqrt(nt) / smax, color=module_color(r.partner_module if np.isfinite(r.partner_module) else 0),
                   edgecolor=INK, linewidths=0.4, zorder=4)
        lab, bold = star.get(r.partner_tf, r.partner_tf), "bold" if r.partner_tf in hl else "normal"
        if radial_labels:
            right = np.cos(a) >= 0
            ax.text(1.08 * np.cos(a), 1.08 * np.sin(a), lab, rotation=np.degrees(a) + (0 if right else 180), rotation_mode="anchor",
                    ha="left" if right else "right", va="center", fontsize=5.5, style="italic", color=DOWN if r.partner_tf in hl else INK,
                    fontweight=bold)
        else:
            ax.text(1.13 * np.cos(a), 1.13 * np.sin(a), lab, ha="left" if np.cos(a) > 0.05 else "right" if np.cos(a) < -0.05 else "center",
                    va="center" if abs(np.sin(a)) < 0.95 else ("bottom" if np.sin(a) > 0 else "top"), fontsize=5.5, style="italic",
                    color=DOWN if r.partner_tf in hl else INK, fontweight=bold)
    ax.scatter(0, 0, s=1.6 * (12 + 70 * np.sqrt(own_targets) / smax), color=module_color(int(own.module.iloc[0]) if len(own) else 0),
               edgecolor=INK, linewidths=1.0, zorder=5)
    ax.text(0, -0.14, star.get(query, query), ha="center", va="top", fontsize=7, fontweight="bold", style="italic", zorder=6,
            path_effects=[pe.withStroke(linewidth=1.8, foreground="white")])
    lim = (1.6, 1.6) if radial_labels else (1.75, 1.35)
    ax.set_xlim(-lim[0], lim[0])
    ax.set_ylim(-lim[1], lim[1])
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title)
    return len(lst), total


def plot_tf_partners(tf, partners, query, path=None, n: int = 20, blocks=None, labels=None, ncol=None, radial_labels=None,
                     inner_links: bool = True, highlight=None, legend: bool = True, score: str = "importance", dpi: int = 300):
    """Network of one TF and the TFs correlated with it: the TF in the centre, its partners on a
    circle around it, one panel per cell type.

    The partners are those :func:`find_tf_partners` returns; each panel shows the `n` strongest and
    its title says how many there are. Grey line from the centre = partner (dashed = the two TFs
    move in opposite directions; width = \\|r\\|, or the shared targets when the partner table has no
    ``r`` column). Thin grey line = two partners that are also partners of each other. Arrow = one
    TF is a target of the other (vermillion = up, blue = down). Node colour = module, node area =
    number of targets; partners of one module sit next to each other.

    Parameters
    ----------
    tf, partners : tables or paths, see :func:`read_tf_tables`; `tf` may be None
    query : the TF in the centre
    n : partners per panel, strongest first
    blocks : cell types to draw, in this order (default: every cell type in which `query` has a partner)
    labels : dict {cell type: panel title}
    ncol : panels per row (default 3; 2 with radial labels)
    radial_labels : write names along the radius (default: when `n` is above 25)
    inner_links : also draw the lines among the partners
    highlight : TF names written in blue bold: a list, or a dict {cell type: [TF, ...]}
    """
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    t, p, _ = _partner_tables(tf, partners, score)
    asked = blocks is not None
    blocks = _blocks(t, blocks)
    q = _match_tf(query, pd.concat([t.tf, p.tf_a, p.tf_b]))
    with_partner = set(_partner_list(t, p, q, blocks).block)
    if not with_partner:
        raise ValueError(f"{q} has no partner in the partner table" + (f" in {'; '.join(blocks)}" if asked else ""))
    blocks = [b for b in blocks if b in with_partner]
    radial = n > 25 if radial_labels is None else bool(radial_labels)
    per_row = 2 if radial else 3
    ncol = max(1, min(int(ncol or per_row), len(blocks)))
    nrow = int(np.ceil(len(blocks) / ncol))
    col_w, row_h = W2 / per_row, (93 if radial else 54) * MM
    drawn = [_partner_list(t[t.block == b], p[p.block == b], q, [b]).head(n).partner_tf for b in blocks]
    shown = pd.concat([t[(t.block == b) & (t.tf.isin(names) | (t.tf == q))] for b, names in zip(blocks, drawn)])
    nodes = _node_handles(shown, n_missing=sum(len(names) + 1 for names in drawn) - len(shown))
    base = (4.9 if ncol > 1 else 9.0) * MM
    band = _legend_band(nodes, col_w * ncol, base) if legend else 0.0
    H = row_h * nrow + band
    with _style():
        fig, axes = plt.subplots(nrow, ncol, figsize=(col_w * ncol, H), squeeze=False)
        for ax, b in zip(axes.ravel(), blocks):
            shown, total = plot_partner_network(ax, q, t[t.block == b], p[p.block == b], n=n, inner_links=inner_links,
                                                radial_labels=radial, highlight=_hl(highlight, b) or ())
            count = f"{total} partner{'s' if total != 1 else ''}" if shown == total else f"{shown} of {total} partners"
            ax.set_title(_join(_label(b, labels), count))
        for ax in axes.ravel()[len(blocks):]:
            ax.axis("off")
        if legend:
            words = ("correlated", "anti-correlated") if _has_r(p) else ("collaborate", "antagonist")
            h = [Line2D([], [], color="#5A5A5A", lw=1, label=words[0]),
                 Line2D([], [], color="#5A5A5A", lw=1, ls=(0, (2, 2)), label=words[1]),
                 Line2D([], [], color=UP, lw=0.8, marker=">", ms=2.5, label="regulates, up"),
                 Line2D([], [], color=DOWN, lw=0.8, marker=">", ms=2.5, label="regulates, down")]
            _legends(fig, h, nodes, 4 if ncol > 1 else 2, col_w * ncol)
        fig.subplots_adjust(left=0.01, right=0.99, top=1 - 6 * MM / H, bottom=(band + 1 * MM) / H, wspace=0.02,
                            hspace=0.12 if radial else 0.2)
        return _save(fig, path, dpi)


def tf_partners_from_matrix(matrix, groups=None, method: str = "pearson", min_abs_r: float = 0.3, fdr: float = 0.05,
                            min_samples: int = 5) -> pd.DataFrame:
    """Partner table from a TF x sample matrix: two TFs are partners when their values correlate.

    Use this when you have TF activities (decoupler, AUCell, chromVAR) or TF expression per cell or
    per sample, but no partner table. The result goes into :func:`find_tf_partners`,
    :func:`plot_tf_partners` and :func:`plot_tf_backbones` as `partners`.

    Parameters
    ----------
    matrix : DataFrame with TFs as rows and samples (or cells) as columns, or a path to a CSV / TSV
        file whose first column holds the TF names
    groups : cell type of every sample: a dict or Series {sample: cell type}, or a list in column
        order. The correlation is then computed within each cell type. Default: all samples together.
    method : ``"pearson"`` or ``"spearman"``
    min_abs_r, fdr : a pair is kept when \\|r\\| is at least `min_abs_r` and the Benjamini-Hochberg q
        of the correlation test is below `fdr`
    min_samples : cell types with fewer samples are skipped with a warning

    Returns
    -------
    One row per kept pair: ``block``, ``tf_a``, ``tf_b``, ``r``, ``p_value``, ``q_value``,
    ``n_samples``, ``partner`` (True) and ``partner_sign`` (the sign of ``r``).
    """
    import warnings

    from scipy.stats import t as t_dist

    from .enrichment import bh_fdr

    if method not in ("pearson", "spearman"):
        raise ValueError("method must be 'pearson' or 'spearman'")
    m = _read_table(matrix, "matrix")
    if m is None or m.empty:
        raise ValueError("the matrix is empty")
    if not isinstance(matrix, pd.DataFrame):
        m = m.set_index(m.columns[0])
    m = m.apply(pd.to_numeric, errors="coerce")
    m.index = m.index.astype(str)
    if m.index.duplicated().any():
        raise ValueError(f"the matrix lists {m.index[m.index.duplicated()][0]} more than once; it needs one row per TF")
    if groups is None:
        g = pd.Series("", index=m.columns)
    elif isinstance(groups, (dict, pd.Series)):
        g = pd.Series(groups).reindex(m.columns)
        if g.isna().all():
            raise ValueError("groups names none of the matrix columns")
    else:
        if len(groups) != m.shape[1]:
            raise ValueError(f"groups has {len(groups)} entries for {m.shape[1]} matrix columns")
        g = pd.Series(list(groups), index=m.columns)
    cols = ["block", "tf_a", "tf_b", "r", "p_value", "q_value", "n_samples", "partner", "partner_sign"]
    rows = []
    for block in pd.unique(g.dropna()):
        x = m.loc[:, (g == block).to_numpy()]
        k = x.shape[1]
        if k < max(int(min_samples), 3):
            warnings.warn(f"{block or 'matrix'} skipped: {k} samples, fewer than min_samples = {min_samples}")
            continue
        if method == "spearman":
            x = x.rank(axis=1)
        x = x[x.notna().all(axis=1) & (x.std(axis=1) > 0)]             # a flat or incomplete row has no correlation
        if len(x) < 2:
            continue
        iu = np.triu_indices(len(x), 1)
        r = np.clip(np.corrcoef(x.to_numpy(float))[iu], -1.0, 1.0)
        with np.errstate(divide="ignore"):
            p = 2 * t_dist.sf(np.abs(r) * np.sqrt((k - 2) / np.maximum(1 - r ** 2, 1e-300)), k - 2)
        q = bh_fdr(p)
        keep = (np.abs(r) >= min_abs_r) & (q < fdr)
        names = x.index.to_numpy()
        rows.append(pd.DataFrame({"block": str(block), "tf_a": names[iu[0]][keep], "tf_b": names[iu[1]][keep], "r": r[keep],
                                  "p_value": p[keep], "q_value": q[keep], "n_samples": k, "partner": True,
                                  "partner_sign": np.where(r[keep] < 0, -1, 1)}))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=cols).astype({"partner": bool})


def _file_name(text: str) -> str:
    import re

    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(text)).strip("_") or "all"


def save_tf_figures(tf, partners=None, edges=None, outdir="tf_network", n: int = 20, blocks=None, labels=None, tfs=None,
                    highlight=None, figures=None, formats=("pdf", "png"), score_label: str = SCORE_LABEL,
                    score: str = "importance", dpi: int = 300) -> list:
    """Write the whole set of TF figures into `outdir`. Returns the list of files written.

    ==========================  ==================================================================
    ``tf_backbone_top<n>``      :func:`plot_tf_backbones`, every cell type on one page
    ``tf_heatmap_top<n>``       :func:`plot_tf_heatmap`, the `n` best-ranked TFs
    ``tf_heatmap_all``          :func:`plot_tf_heatmap`, every TF in a top `n`
    ``tf_ranking``              :func:`plot_tf_rankings`
    ``tf_bars_top<n>.pdf``      :func:`plot_tf_bars`, one page per cell type
    ``tf_modules.pdf``          :func:`plot_tf_modules`, one page per cell type
    ``tf_cards_top3.pdf``       :func:`plot_tf_cards`, one page per cell type (needs `edges`)
    ``tf_card_<TF>``            :func:`plot_tf_cards` for every TF in `tfs` (needs `edges`)
    ``tf_partners_of_<TF>``     :func:`plot_tf_partners` for every TF in `tfs` (needs `partners`)
    ``tf_partners_of_<TF>.tsv`` :func:`find_tf_partners` for every TF in `tfs`: the list behind it
    ``tf_partners_viewer.html`` :func:`write_tf_partners_html`: the interactive viewer, for any TF
    ==========================  ==================================================================

    The first four and the per-TF figures are written in every format of `formats` (pdf, png, svg);
    the one-page-per-cell-type figures are multi-page PDFs. `figures` limits the set to some of
    ``backbone, heatmap, ranking, bars, modules, cards, partners``. A figure whose input is
    missing is skipped with a warning.
    """
    import os
    import warnings

    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    formats = [formats] if isinstance(formats, str) else [f.lower().lstrip(".") for f in formats]
    bad = [f for f in formats if f not in ("pdf", "png", "svg")]
    if bad or not formats:
        raise ValueError(f"TF figure formats are pdf, png and svg (got: {', '.join(bad) or 'none'})")
    figures = list(TF_FIGURES) if figures is None else ([figures] if isinstance(figures, str) else list(figures))
    bad = [f for f in figures if f not in TF_FIGURES]
    if bad:
        raise ValueError(f"unknown TF figure(s): {', '.join(bad)}. Choose from: {', '.join(TF_FIGURES)}")
    tf, partners, edges = read_tf_tables(tf, partners, edges, score=score)
    blocks = _blocks(tf, blocks)
    tfs = [] if tfs is None else ([tfs] if isinstance(tfs, str) else list(tfs))
    os.makedirs(outdir, exist_ok=True)
    written = []

    def out(fig, stem):
        for f in formats:
            p = os.path.join(outdir, f"{stem}.{f}")
            fig.savefig(p, dpi=dpi, facecolor="white")
            written.append(p)
        plt.close(fig)

    def pages(stem, draw):
        p = os.path.join(outdir, f"{stem}.pdf")
        with _style(), PdfPages(p) as pdf:
            for b in blocks:
                fig = draw(b)
                pdf.savefig(fig, dpi=dpi)
                plt.close(fig)
        written.append(p)

    with _style():                                                 # also covers savefig (editable PDF text)
        if "backbone" in figures:
            out(plot_tf_backbones(tf, partners, n=n, blocks=blocks, labels=labels, highlight=highlight), f"tf_backbone_top{n}")
        if "heatmap" in figures:
            if len(blocks) < 2:
                warnings.warn("heatmap skipped: it needs at least two cell types")
            else:
                out(plot_tf_heatmap(tf, n=n, select="top", blocks=blocks, labels=labels), f"tf_heatmap_top{n}")
                out(plot_tf_heatmap(tf, n=n, select="all", blocks=blocks, labels=labels), "tf_heatmap_all")
        if "ranking" in figures:
            with _style(RANK_RC):
                out(plot_tf_rankings(tf, blocks=blocks, labels=labels, highlight=highlight, score_label=score_label), "tf_ranking")
    if "bars" in figures:
        missing = [c for c in COUNT_COLUMNS if c not in tf.columns]
        if missing:
            warnings.warn(f"bars skipped: the TF table has no column {', '.join(missing)}")
        else:
            pages(f"tf_bars_top{n}", lambda b: plot_tf_bars(tf, b, n=n, title=_label(b, labels), score_label=score_label))
    if "modules" in figures:
        if not (tf.module > 0).any():
            warnings.warn("modules skipped: the TF table has no module column (or every TF is in module 0)")
        else:
            pages("tf_modules", lambda b: plot_tf_modules(tf, partners, b, n_label=n, highlight=highlight,
                                                          title=_join(_label(b, labels), f"{int((tf.block == b).sum())} TFs")))
    if "cards" in figures:
        if edges is None:
            warnings.warn("cards skipped: they need the edge table")
        else:
            pages("tf_cards_top3", lambda b: plot_tf_cards(tf, edges, partners, block=b, labels=labels))
            with _style():
                for x in tfs:
                    if not ((tf.tf == x) & tf.block.isin(blocks)).any():
                        warnings.warn(f"card skipped: {x} is not in the TF table")
                        continue
                    sub = tf[tf.block.isin(blocks)]
                    out(plot_tf_cards(sub, edges, partners, tfs=x, labels=labels), f"tf_card_{_file_name(x)}")
    if "partners" in figures:
        if not partners.partner.any():
            if tfs:
                warnings.warn("partners skipped: they need the partner table")
        else:
            from .tfhtml import write_tf_partners_html

            found = {}
            for x in tfs:
                try:
                    f = find_tf_partners(tf, partners, x, blocks=blocks)
                except ValueError as exc:
                    warnings.warn(f"partners skipped: {exc}")
                    continue
                if f.empty:
                    warnings.warn(f"partners skipped: {x} has no partner in the partner table")
                    continue
                found[x] = f
            first = next(iter(found.values())).tf.iloc[0] if found else None
            written.append(write_tf_partners_html(tf[tf.block.isin(blocks)], partners[partners.block.isin(blocks)],
                                                  os.path.join(outdir, "tf_partners_viewer.html"), query=first, n=n))
            with _style():
                for x, f in found.items():
                    stem = f"tf_partners_of_{_file_name(f.tf.iloc[0])}"
                    f.to_csv(os.path.join(outdir, f"{stem}.tsv"), sep="\t", index=False)
                    written.append(os.path.join(outdir, f"{stem}.tsv"))
                    out(plot_tf_partners(tf, partners, x, n=n, blocks=blocks, labels=labels, highlight=highlight), stem)
    return written
