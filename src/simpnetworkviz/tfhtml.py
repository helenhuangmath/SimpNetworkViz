"""Interactive viewer of TF partner networks (a standalone HTML file).

    write_tf_partners_html   one page with two views of the partner table:

        One TF     pick a TF and a cell type; the TF sits in the centre, its partners on a circle.
        Top TFs    the top TFs of a cell type (15 at the start) on an inner circle, their partners on an outer ring.

In both views a slider sets how many TFs are drawn, and the table next to the network lists them:
tick a row to draw that TF, click a name to see that TF in the centre.

The file holds the data and plain JavaScript; it needs no server, no internet and no library.
"""
from __future__ import annotations

import html
import json

import numpy as np
import pandas as pd

from . import tfnet as T

TOP_MAX = 50          # the "Top TFs" view offers up to this many top TFs per cell type


def _num(values, digits: int = 4) -> list:
    """Floats for JSON: rounded to `digits` significant digits, None where missing."""
    out = []
    for v in np.asarray(values, dtype=float):
        out.append(float(f"{v:.{digits}g}") if np.isfinite(v) else None)
    return out


def tf_partners_viewer_data(tf, partners, score: str = "importance") -> dict:
    """The tables as the viewer stores them: per cell type the TFs (every TF with a partner, and the
    `TOP_MAX` best-ranked TFs whether they have one or not) and the partner pairs."""
    t, p, have = T._partner_tables(tf, partners, score)
    use_r = T._has_r(p)
    p = p[p.partner & (p.tf_a != p.tf_b)]
    blocks = [b for b in pd.unique(t.block) if (p.block == b).any()]
    if not blocks:
        raise ValueError("the partner table has no pair with partner = True")
    nodes, pairs = {}, {}
    for b in blocks:
        pb, tb = p[p.block == b], t[t.block == b]
        names = list(pd.unique(pd.concat([pb.tf_a, pb.tf_b])))
        if tf is not None:
            have_pair = set(names)
            names += [x for x in tb.sort_values("rank").tf.head(TOP_MAX) if x not in have_pair]
        idx = {x: i for i, x in enumerate(names)}
        info = tb.assign(label=T.tf_labels(tb)).set_index("tf").reindex(names)
        nodes[b] = {"name": names, "label": [x if isinstance(x, str) else n for x, n in zip(info.label, names)],
                    "module": [int(m) if np.isfinite(m) else 0 for m in info.module],
                    "targets": _num(info.n_targets.fillna(1.0)), "rank": _num(info["rank"], 6), "importance": _num(info.importance)}
        r = pb.r.to_numpy(float) if "r" in pb.columns else np.full(len(pb), np.nan)
        sign = np.where(np.isfinite(r), np.where(r < 0, -1, 1), np.where(pb.partner_sign.to_numpy() < 0, -1, 1))
        pairs[b] = {"a": [idx[x] for x in pb.tf_a], "b": [idx[x] for x in pb.tf_b], "r": _num(r), "sign": [int(s) for s in sign],
                    "shared": _num(pb.n_shared, 6), "ab": _num(pb.a_regulates_b), "ba": _num(pb.b_regulates_a)}
    return {"blocks": blocks, "nodes": nodes, "pairs": pairs, "useR": bool(use_r), "hasShared": "n_shared" in have,
            "hasTf": tf is not None, "topMax": TOP_MAX, "colors": T.MODULE_COLORS, "up": T.UP, "down": T.DOWN}


def write_tf_partners_html(tf, partners, path, query=None, block=None, n: int = 20, view: str = "tf", top: int = 15,
                           per_tf: int = 5, title=None, score: str = "importance") -> str:
    """Write the interactive viewer of the TF partner networks; returns ``path``.

    The page has two views, switched with the buttons at the top.

    **One TF** shows what :func:`simpnetworkviz.plot_tf_partners` draws, for any TF of the tables:
    the chosen TF in the centre and its partners on a circle.

    **Top TFs** shows the `top` best-ranked TFs of one cell type on an inner circle, grouped by
    module, and their partners on an outer ring. Each top TF brings its `per_tf` strongest partners;
    a partner sits near the top TFs it is linked to. Pointing at a TF lights up its links.
    Without a TF table the TFs are ranked by their number of partners.

    In both views you can

    * pick the cell type, and set with sliders how many TFs are drawn (strongest first);
    * keep only the correlated or the anti-correlated pairs, and set a minimum \\|r\\| when the
      partner table has an ``r`` column;
    * use the table of the TFs: tick a row to draw that TF, click a column header to sort,
      click a TF name (or a node) to see that TF in the centre of the One TF view;
    * download the network as SVG and the table as TSV.

    Parameters
    ----------
    tf, partners : tables or paths, see :func:`simpnetworkviz.read_tf_tables`; `tf` may be None
    path : the ``.html`` file to write. It is self-contained and opens offline.
    query : the TF shown first in the One TF view (default: the TF with the most partners)
    block : the cell type shown first (default: the one in which `query` has the most partners)
    n : partners drawn at the start in the One TF view
    view : the view shown first: ``"tf"`` (One TF) or ``"top"`` (Top TFs)
    top, per_tf : top TFs, and partners per top TF, drawn at the start in the Top TFs view
    title : page title
    """
    if view not in ("tf", "top"):
        raise ValueError("view must be 'tf' or 'top'")
    data = tf_partners_viewer_data(tf, partners, score)
    names = [x for b in data["blocks"] for x in data["nodes"][b]["name"]]
    if query is not None:
        query = T._match_tf(query, names)
    if block is not None and str(block) not in data["blocks"]:
        raise ValueError(f"cell type not in the partner table: {block}. Found: {'; '.join(data['blocks'])}")
    data["start"] = {"tf": query, "block": None if block is None else str(block), "n": int(n), "view": view,
                     "top": max(1, min(int(top), TOP_MAX)), "per": max(0, int(per_tf))}
    title = title or "TF partner networks"
    doc = _HTML.replace("__TITLE__", html.escape(title)).replace("__DATA__", json.dumps(data, separators=(",", ":")).replace("</", "<\\/"))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(doc)
    return str(path)


_HTML = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
  :root { --ink: #222; --grey: #6b6b6b; --line: #d9d9d9; --soft: #f5f5f3; --accent: #0072B2; }
  * { box-sizing: border-box; }
  body { margin: 0; font: 14px/1.4 Arial, Helvetica, "Liberation Sans", sans-serif; color: var(--ink); background: #fff; }
  header { padding: 12px 20px 10px; border-bottom: 1px solid var(--line); }
  .top { display: flex; flex-wrap: wrap; gap: 8px 24px; align-items: center; margin: 0 0 10px; }
  h1 { font-size: 18px; margin: 0; font-weight: 600; }
  .tabs { display: flex; }
  .tabs button { border-radius: 0; margin-left: -1px; padding: 5px 14px; }
  .tabs button:first-child { border-radius: 4px 0 0 4px; margin-left: 0; }
  .tabs button:last-child { border-radius: 0 4px 4px 0; }
  .tabs button.active { background: var(--accent); color: #fff; border-color: var(--accent); }
  .controls { display: flex; flex-wrap: wrap; gap: 10px 22px; align-items: flex-end; }
  .controls label { display: flex; flex-direction: column; gap: 3px; font-size: 12px; color: var(--grey); }
  .controls input[type=text], .controls select { font: inherit; padding: 5px 7px; border: 1px solid #bbb; border-radius: 4px; min-width: 150px; color: var(--ink); background: #fff; }
  .controls input[type=range] { width: 170px; }
  .controls .inline { flex-direction: row; align-items: center; gap: 6px; color: var(--ink); font-size: 13px; padding-bottom: 5px; }
  .val { color: var(--ink); font-weight: 600; }
  main { display: flex; flex-wrap: wrap; gap: 18px; padding: 14px 20px 24px; align-items: flex-start; }
  #netbox { flex: 1 1 560px; max-width: 800px; min-width: 340px; }
  #side { flex: 1 1 460px; min-width: 340px; }
  #summary { font-size: 15px; margin: 0 0 6px; }
  #net { width: 100%; height: auto; border: 1px solid var(--line); border-radius: 6px; background: #fff; display: block; }
  .legend { display: flex; flex-wrap: wrap; gap: 6px 16px; font-size: 12px; color: var(--grey); margin-top: 8px; align-items: center; }
  .legend svg { vertical-align: middle; margin-right: 4px; }
  .bar { display: flex; flex-wrap: wrap; gap: 8px; align-items: center; margin: 0 0 8px; font-size: 13px; }
  button { font: inherit; font-size: 13px; padding: 4px 10px; border: 1px solid #bbb; border-radius: 4px; background: var(--soft); color: var(--ink); cursor: pointer; }
  button:hover { background: #e9e9e6; }
  #find { font: inherit; padding: 4px 7px; border: 1px solid #bbb; border-radius: 4px; width: 150px; }
  .tablewrap { max-height: 680px; overflow: auto; border: 1px solid var(--line); border-radius: 6px; }
  table { border-collapse: collapse; width: 100%; font-size: 13px; }
  th, td { padding: 4px 6px; text-align: right; white-space: nowrap; border-bottom: 1px solid #eee; }
  th { position: sticky; top: 0; background: var(--soft); cursor: pointer; user-select: none; font-weight: 600; z-index: 1; }
  th.sorted::after { content: attr(data-arrow); margin-left: 3px; color: var(--accent); }
  td.name, th.name { text-align: left; }
  td.name a { color: var(--accent); font-style: italic; cursor: pointer; text-decoration: none; }
  td.name a:hover { text-decoration: underline; }
  tr.shown td { background: #fff; } tr.hidden td { color: #999; background: #fafafa; }
  tr.toprow td.name a { font-weight: bold; }
  tr.hover td { background: #fff3d6 !important; }
  .dot { display: inline-block; width: 10px; height: 10px; border-radius: 50%; border: 1px solid var(--ink); vertical-align: middle; margin-right: 4px; }
  .pos { color: #444; } .neg { color: #b00020; font-weight: 600; }
  .note { font-size: 12px; color: var(--grey); margin: 8px 0 0; }
  #net text { font-family: Arial, Helvetica, "Liberation Sans", sans-serif; }
  #net .node { cursor: pointer; }
  #net .node.hover circle { stroke: #E69F00; stroke-width: 3; }
  #net.focus .edge { opacity: 0.06; } #net.focus .edge.hl { opacity: 1; }
  #net.focus .node { opacity: 0.22; } #net.focus .node.hl { opacity: 1; }
  .off { display: none !important; }
</style>
</head>
<body>
<header>
  <div class="top">
    <h1>__TITLE__</h1>
    <div class="tabs"><button id="mode-one">One TF</button><button id="mode-top">Top TFs</button></div>
  </div>
  <div class="controls">
    <label id="tfbox">TF in the centre
      <input type="text" id="tf" list="tflist" autocomplete="off" spellcheck="false" placeholder="type a TF name">
      <datalist id="tflist"></datalist>
    </label>
    <label>Cell type <select id="block"></select></label>
    <label><span><span id="nlabel"></span>: <span class="val" id="nval"></span></span>
      <input type="range" id="n" min="1" max="20" step="1" value="20">
    </label>
    <label id="perbox"><span>Partners per top TF: <span class="val" id="perval"></span></span>
      <input type="range" id="per" min="0" max="30" step="1" value="5">
    </label>
    <label>Direction
      <select id="sign"><option value="0">both</option><option value="1" id="optpos"></option><option value="-1" id="optneg"></option></select>
    </label>
    <label id="minrbox"><span>Minimum |r|: <span class="val" id="rval"></span></span>
      <input type="range" id="minr" min="0" max="1" step="0.01" value="0">
    </label>
    <label class="inline" id="innerbox"><input type="checkbox" id="inner" checked> lines among partners</label>
  </div>
</header>
<main>
  <div id="netbox">
    <p id="summary"></p>
    <svg id="net" viewBox="-350 -350 700 700" xmlns="http://www.w3.org/2000/svg"></svg>
    <div class="legend" id="legend"></div>
    <p class="note" id="note"></p>
  </div>
  <div id="side">
    <div class="bar">
      <input type="text" id="find" placeholder="find in table" spellcheck="false">
      <button id="all">Show all</button><button id="none">Show none</button><button id="reset">Reset</button>
      <span style="flex:1"></span>
      <button id="dlsvg">Download SVG</button><button id="dltsv">Download table</button>
    </div>
    <div class="tablewrap"><table id="tab"><thead></thead><tbody></tbody></table></div>
    <p class="note" id="tabnote"></p>
  </div>
</main>
<script>
const D = __DATA__;
const NS = "http://www.w3.org/2000/svg";
const $ = id => document.getElementById(id);
const W = D.useR ? ["correlated", "anti-correlated"] : ["collaborate", "antagonist"];
const S = {mode: D.start.view === "top" ? "top" : "one", tf: null, block: null, n: D.start.n, top: D.start.top, per: D.start.per,
           sign: 0, minr: 0, inner: true, checked: null, hidden: new Set(), find: ""};

// adjacency per cell type: TF index -> list of pair indices
const ADJ = {}, INDEX = {};
for (const b of D.blocks) {
  const P = D.pairs[b], m = new Map();
  for (let i = 0; i < P.a.length; i++) for (const k of [P.a[i], P.b[i]]) { if (!m.has(k)) m.set(k, []); m.get(k).push(i); }
  ADJ[b] = m;
  INDEX[b] = new Map(D.nodes[b].name.map((x, i) => [x, i]));
}
const ALL = [...new Set(D.blocks.flatMap(b => D.nodes[b].name))].sort((x, y) => x.localeCompare(y, undefined, {sensitivity: "base"}));

function partners(tf, b) {                      // every partner of tf in cell type b, strongest first
  const i = INDEX[b].get(tf);
  if (i === undefined) return [];
  const P = D.pairs[b], N = D.nodes[b], rows = [];
  for (const k of ADJ[b].get(i) || []) {
    const first = P.a[k] === i, j = first ? P.b[k] : P.a[k];
    rows.push({name: N.name[j], label: N.label[j], idx: j, pair: k, r: P.r[k], sign: P.sign[k], shared: P.shared[k],
               reg: first ? P.ab[k] : P.ba[k], regby: first ? P.ba[k] : P.ab[k], module: N.module[j], targets: N.targets[j],
               rank: N.rank[j], importance: N.importance[j],
               strength: D.useR ? Math.abs(P.r[k] || 0) : (P.shared[k] || 0)});
  }
  rows.sort((x, y) => y.strength - x.strength || x.name.localeCompare(y.name));
  return rows;
}
const pass = r => (S.sign === 0 || r.sign === S.sign) && (!D.useR || Math.abs(r.r || 0) >= S.minr);
function blocksOf(tf) { return D.blocks.map(b => [b, partners(tf, b).length]).filter(x => x[1] > 0); }
function match(text) {                          // exact name, else the only name that differs by case
  const q = text.trim();
  if (ALL.includes(q)) return q;
  const same = ALL.filter(x => x.toLowerCase() === q.toLowerCase());
  return same.length === 1 ? same[0] : null;
}
function color(m) { return m > 0 ? D.colors[(m - 1) % D.colors.length] : "#D9D9D9"; }
function fmt(v, d) { return v === null || v === undefined ? "" : (Math.abs(v) >= 100 || Number.isInteger(v) ? String(v) : v.toPrecision(d || 3)); }
function el(tag, attrs, parent, text) {
  const e = document.createElementNS(NS, tag);
  for (const k in attrs) e.setAttribute(k, attrs[k]);
  if (text !== undefined) e.textContent = text;
  if (parent) parent.appendChild(e);
  return e;
}
function canvas(half) {                         // empty the drawing, set its size, add the arrow heads
  const svg = $("net");
  svg.textContent = "";
  svg.classList.remove("focus");
  svg.setAttribute("viewBox", `${-half} ${-half} ${2 * half} ${2 * half}`);
  const defs = el("defs", {}, svg);
  for (const [id, c] of [["up", D.up], ["down", D.down]])
    el("path", {d: "M0,0 L8,3 L0,6 z", fill: c}, el("marker", {id: "arr-" + id, viewBox: "0 0 8 6", refX: 7, refY: 3, markerWidth: 7, markerHeight: 6, orient: "auto"}, defs));
  el("rect", {x: -half, y: -half, width: 2 * half, height: 2 * half, fill: "#fff"}, svg);
  return svg;
}
function arrow(parent, from, to, beta, gap, cls, a, b) {
  const dx = to[0] - from[0], dy = to[1] - from[1], len = Math.hypot(dx, dy) || 1, ux = dx / len, uy = dy / len;
  const x1 = from[0] + ux * gap, y1 = from[1] + uy * gap, x2 = to[0] - ux * gap, y2 = to[1] - uy * gap;
  const cx = (x1 + x2) / 2 - uy * len * 0.16, cy = (y1 + y2) / 2 + ux * len * 0.16;
  const p = el("path", {d: `M${x1},${y1} Q${cx},${cy} ${x2},${y2}`, fill: "none", stroke: beta > 0 ? D.up : D.down, "stroke-width": 1.4,
                        "marker-end": `url(#arr-${beta > 0 ? "up" : "down"})`}, parent);
  if (cls) { p.setAttribute("class", cls); p.dataset.a = a; p.dataset.b = b; }
}
function hover(name, on) {                      // a node and its table row light up together
  for (const n of document.querySelectorAll("#net .node")) if (n.dataset.name === name) n.classList.toggle("hover", on);
  for (const tr of document.querySelectorAll("#tab tbody tr")) if (tr.dataset.name === name) tr.classList.toggle("hover", on);
  if (S.mode === "top") focus(name, on);
}
function focus(name, on) {                      // Top TFs view: only the links of one TF stay visible
  const svg = $("net");
  if (on && !svg.querySelector(`.node[data-name="${name}"]`)) return;
  svg.classList.toggle("focus", on);
  const near = new Set([name]);
  for (const e of svg.querySelectorAll(".edge")) {
    const hit = on && (e.dataset.a === name || e.dataset.b === name);
    e.classList.toggle("hl", hit);
    if (hit) { near.add(e.dataset.a); near.add(e.dataset.b); }
  }
  for (const n of svg.querySelectorAll(".node")) n.classList.toggle("hl", on && near.has(n.dataset.name));
}

// ------------------------------------------------------------------ view 1: one TF in the centre
let ROWS = [];
function computeOne() {
  ROWS = partners(S.tf, S.block).filter(pass);
  const nb = new Map();
  for (const b of D.blocks) for (const r of partners(S.tf, b)) nb.set(r.name, (nb.get(r.name) || 0) + 1);
  for (const r of ROWS) r.nblocks = nb.get(r.name) || 1;
}
function topN() { S.checked = new Set(ROWS.slice(0, S.n).map(r => r.name)); }
function shown() { return ROWS.filter(r => S.checked.has(r.name)); }

function setTf(name, keepBlock) {
  const bl = blocksOf(name);
  S.tf = name;
  $("tf").value = name;
  if (!(keepBlock && bl.some(x => x[0] === S.block))) S.block = bl.length ? bl.reduce((x, y) => y[1] > x[1] ? y : x)[0] : null;
  fillBlocks();
  refresh(true);
}
function drawOne() {
  const rows = shown();
  $("nval").textContent = `${rows.length} of ${ROWS.length}`;
  $("summary").textContent = S.block === null ? `${S.tf} has no partner in the table.`
    : `${S.tf}${S.block ? " in " + S.block : ""}: ${rows.length} of ${ROWS.length} partner${ROWS.length === 1 ? "" : "s"} shown`;
  const svg = canvas(350);
  if (S.block === null) return;
  const order = rows.slice().sort((x, y) => (x.module > 0 ? x.module : 1e6) - (y.module > 0 ? y.module : 1e6) || y.strength - x.strength);
  const radial = order.length > 25, R = radial ? 235 : 250, pos = new Map();
  order.forEach((r, i) => { const a = Math.PI / 2 - 2 * Math.PI * i / Math.max(order.length, 1); pos.set(r.idx, [R * Math.cos(a), -R * Math.sin(a), a]); });
  const gInner = el("g", {}, svg), gSpoke = el("g", {}, svg), gArrow = el("g", {}, svg), gNode = el("g", {}, svg);
  if (S.inner && order.length > 1) {
    const P = D.pairs[S.block], seen = [];
    for (const r of order) for (const k of ADJ[S.block].get(r.idx) || [])
      if (P.a[k] === r.idx && pos.has(P.b[k])) seen.push(k);
    seen.sort((x, y) => (D.useR ? Math.abs(P.r[y] || 0) - Math.abs(P.r[x] || 0) : (P.shared[y] || 0) - (P.shared[x] || 0)));
    for (const k of seen.slice(0, 400)) {
      const p1 = pos.get(P.a[k]), p2 = pos.get(P.b[k]);
      el("line", {x1: p1[0], y1: p1[1], x2: p2[0], y2: p2[1], stroke: "#8C8C8C", "stroke-width": 0.7, "stroke-opacity": 0.35,
                  "stroke-dasharray": P.sign[k] < 0 ? "4 4" : "none"}, gInner);
    }
  }
  const wmax = Math.max(...order.map(r => r.strength), 1e-9);
  const own = INDEX[S.block].get(S.tf), N = D.nodes[S.block];
  const smax = Math.max(Math.sqrt(Math.max(...order.map(r => r.targets || 1), N.targets[own] || 1)), 1);
  const rad = t => 5 + 9 * Math.sqrt(t || 1) / smax;
  for (const r of order) {
    const [x, y, a] = pos.get(r.idx);
    el("line", {x1: 0, y1: 0, x2: x, y2: y, stroke: "#5A5A5A", "stroke-opacity": 0.6, "stroke-linecap": "round",
                "stroke-width": 1 + 4 * r.strength / wmax, "stroke-dasharray": r.sign < 0 ? "7 6" : "none"}, gSpoke);
    if (r.reg !== null) arrow(gArrow, [0, 0], [x, y], r.reg, 16);
    if (r.regby !== null) arrow(gArrow, [x, y], [0, 0], r.regby, 16);
    const g = el("g", {class: "node", "data-name": r.name}, gNode);
    el("circle", {cx: x, cy: y, r: rad(r.targets), fill: color(r.module), stroke: "#222", "stroke-width": 1}, g);
    const cos = Math.cos(a), sin = Math.sin(a), lr = R + rad(r.targets) + 6;
    const t = {x: lr * cos, y: -lr * sin, "font-size": 13, "font-style": "italic", fill: "#222", "dominant-baseline": "middle"};
    if (radial) {
      const right = cos >= 0;
      t["text-anchor"] = right ? "start" : "end";
      t.transform = `rotate(${-a * 180 / Math.PI + (right ? 0 : 180)} ${t.x} ${t.y})`;
    } else {
      t["text-anchor"] = cos > 0.05 ? "start" : cos < -0.05 ? "end" : "middle";
      if (Math.abs(sin) >= 0.95) t.y += sin > 0 ? -7 : 7;
    }
    el("text", t, g, r.label);
    const tip = [`${r.label} and ${S.tf}`];
    if (D.useR && r.r !== null) tip.push(`r = ${fmt(r.r)}`);
    if (D.hasShared) tip.push(`shared targets: ${fmt(r.shared)}`);
    tip.push(r.sign < 0 ? W[1] : W[0]);
    if (r.reg !== null) tip.push(`${S.tf} regulates ${r.name} (${fmt(r.reg)})`);
    if (r.regby !== null) tip.push(`${r.name} regulates ${S.tf} (${fmt(r.regby)})`);
    el("title", {}, g, tip.join("\n"));
    g.addEventListener("click", () => setTf(r.name, true));
    g.addEventListener("mouseenter", () => hover(r.name, true));
    g.addEventListener("mouseleave", () => hover(r.name, false));
  }
  el("circle", {cx: 0, cy: 0, r: 1.3 * rad(N.targets[own]), fill: color(N.module[own]), stroke: "#222", "stroke-width": 2.4}, gNode);
  el("text", {x: 0, y: 1.3 * rad(N.targets[own]) + 16, "text-anchor": "middle", "font-size": 17, "font-weight": "bold", "font-style": "italic",
              fill: "#222", stroke: "#fff", "stroke-width": 4, "paint-order": "stroke"}, gNode, N.label[own]);
}

// ------------------------------------------------------------------ view 2: the top TFs and their partners
let TOP = {nodes: [], edges: []};
function topOrder(b) {                          // TFs of a cell type, best first: by rank, or by number of partners
  const N = D.nodes[b], idx = [...N.name.keys()], deg = i => (ADJ[b].get(i) || []).length;
  if (D.hasTf) idx.sort((x, y) => (N.rank[x] === null ? 1e9 : N.rank[x]) - (N.rank[y] === null ? 1e9 : N.rank[y]) || deg(y) - deg(x));
  else idx.sort((x, y) => deg(y) - deg(x) || N.name[x].localeCompare(N.name[y]));
  return idx;
}
function computeTop() {
  const b = S.block, N = D.nodes[b];
  const tops = topOrder(b).slice(0, S.top), isTop = new Set(tops), nodes = new Map();
  const mk = (i, role, order) => ({name: N.name[i], label: N.label[i], idx: i, role, order, rank: N.rank[i], importance: N.importance[i],
                                   module: N.module[i], targets: N.targets[i], total: (ADJ[b].get(i) || []).length, links: 0});
  tops.forEach((i, k) => nodes.set(i, mk(i, "top", k)));
  const lists = new Map(tops.map(t => [t, partners(N.name[t], b).filter(pass)]));
  for (const t of tops) {                       // every top TF brings its strongest partners
    let k = 0;
    for (const r of lists.get(t)) {
      if (isTop.has(r.idx)) continue;
      if (k++ >= S.per) break;
      if (!nodes.has(r.idx)) nodes.set(r.idx, mk(r.idx, "partner", 1e6 + nodes.size));
    }
  }
  const edges = [], seen = new Set();           // every pair between a top TF and a TF of the network
  for (const t of tops) for (const r of lists.get(t)) {
    if (!nodes.has(r.idx) || seen.has(r.pair)) continue;
    seen.add(r.pair);
    edges.push({a: t, b: r.idx, r: r.r, sign: r.sign, shared: r.shared, strength: r.strength, reg: r.reg, regby: r.regby, tt: isTop.has(r.idx)});
  }
  TOP = {nodes: [...nodes.values()], edges, byIdx: nodes};
}
function visibleTop() {                         // what is drawn: ticked TFs; a partner needs a visible top TF
  const tops = TOP.nodes.filter(n => n.role === "top" && !S.hidden.has(n.name)), vis = new Set(tops.map(n => n.idx));
  const first = TOP.edges.filter(e => vis.has(e.a) || vis.has(e.b));
  const linked = new Set(first.flatMap(e => [e.a, e.b]));
  const parts = TOP.nodes.filter(n => n.role === "partner" && !S.hidden.has(n.name) && linked.has(n.idx));
  for (const n of parts) vis.add(n.idx);
  const edges = TOP.edges.filter(e => vis.has(e.a) && vis.has(e.b));
  for (const n of TOP.nodes) n.links = 0;
  for (const e of edges) { TOP.byIdx.get(e.a).links++; TOP.byIdx.get(e.b).links++; }
  TOP.vis = vis;
  return {tops, parts, edges, vis};
}
function drawTop() {
  const N = D.nodes[S.block], V = visibleTop();
  $("nval").textContent = String(S.top);
  $("perval").textContent = String(S.per);
  $("summary").textContent = `${S.block ? S.block + ": " : ""}top ${V.tops.length} TF${V.tops.length === 1 ? "" : "s"} and ${V.parts.length} partner${V.parts.length === 1 ? "" : "s"}`
    + ` (${D.hasTf ? "ranked by importance" : "ranked by number of partners"})`;
  const svg = canvas(400);
  const R1 = V.tops.length > 1 ? 150 : 0, R2 = 290, pos = new Map(), ang = new Map();
  const order = V.tops.slice().sort((x, y) => (x.module > 0 ? x.module : 1e6) - (y.module > 0 ? y.module : 1e6) || x.order - y.order);
  order.forEach((n, i) => { const a = Math.PI / 2 - 2 * Math.PI * i / Math.max(order.length, 1); ang.set(n.idx, a); pos.set(n.idx, [R1 * Math.cos(a), -R1 * Math.sin(a)]); });
  // a partner goes to the mean direction of its top TFs; the ring is then spaced evenly and turned to fit
  const dir = new Map(V.parts.map(n => [n.idx, [0, 0]]));
  for (const e of V.edges) for (const [p, t] of [[e.a, e.b], [e.b, e.a]])
    if (dir.has(p) && ang.has(t)) { const d = dir.get(p); d[0] += Math.cos(ang.get(t)); d[1] += Math.sin(ang.get(t)); }
  const clock = n => { const d = dir.get(n.idx); return ((Math.PI / 2 - Math.atan2(d[1], d[0])) % (2 * Math.PI) + 2 * Math.PI) % (2 * Math.PI); };
  const ring = V.parts.map(n => [n, clock(n)]).sort((x, y) => x[1] - y[1] || x[0].name.localeCompare(y[0].name));
  let sx = 0, sy = 0;
  ring.forEach(([n, c], i) => { const d = c - 2 * Math.PI * (i + 0.5) / ring.length; sx += Math.cos(d); sy += Math.sin(d); });
  const shift = ring.length ? Math.atan2(sy, sx) : 0;
  ring.forEach(([n], i) => { const a = Math.PI / 2 - (2 * Math.PI * (i + 0.5) / ring.length + shift); ang.set(n.idx, a); pos.set(n.idx, [R2 * Math.cos(a), -R2 * Math.sin(a)]); });
  const gOut = el("g", {}, svg), gIn = el("g", {}, svg), gArrow = el("g", {}, svg), gNode = el("g", {}, svg);
  const wmax = Math.max(...V.edges.map(e => e.strength), 1e-9);
  for (const e of V.edges) {
    const p1 = pos.get(e.a), p2 = pos.get(e.b), A = N.name[e.a], B = N.name[e.b];
    const line = el("line", {class: "edge", x1: p1[0], y1: p1[1], x2: p2[0], y2: p2[1], "stroke-linecap": "round",
                             stroke: e.tt ? "#4A4A4A" : "#8C8C8C", "stroke-opacity": e.tt ? 0.75 : 0.5,
                             "stroke-width": (e.tt ? 1.2 : 0.6) + (e.tt ? 3 : 1.6) * e.strength / wmax,
                             "stroke-dasharray": e.sign < 0 ? "6 5" : "none"}, e.tt ? gIn : gOut);
    line.dataset.a = A; line.dataset.b = B;
    const tip = [`${A} and ${B}: ${e.sign < 0 ? W[1] : W[0]}`];
    if (D.useR && e.r !== null) tip.push(`r = ${fmt(e.r)}`);
    if (D.hasShared) tip.push(`shared targets: ${fmt(e.shared)}`);
    el("title", {}, line, tip.join("\n"));
    if (e.tt) {
      if (e.reg !== null) arrow(gArrow, p1, p2, e.reg, 14, "edge", A, B);
      if (e.regby !== null) arrow(gArrow, p2, p1, e.regby, 14, "edge", A, B);
    }
  }
  const all = order.concat(ring.map(x => x[0]));
  const smax = Math.max(Math.sqrt(Math.max(...all.map(n => n.targets || 1), 1)), 1);
  const small = ring.length > 90 ? 9 : 11;
  for (const n of all) {
    const top = n.role === "top", [x, y] = pos.get(n.idx), a = ang.get(n.idx), cos = Math.cos(a), sin = Math.sin(a);
    const rad = top ? 6 + 8 * Math.sqrt(n.targets || 1) / smax : 3.5 + 4 * Math.sqrt(n.targets || 1) / smax;
    const g = el("g", {class: "node", "data-name": n.name}, gNode);
    el("circle", {cx: x, cy: y, r: rad, fill: color(n.module), stroke: "#222", "stroke-width": top ? 1.8 : 0.8}, g);
    const lr = (top ? R1 : R2) + rad + 5;
    const t = {x: lr * cos, y: -lr * sin, "font-style": "italic", fill: "#222", "dominant-baseline": "middle"};
    if (top) {
      Object.assign(t, {"font-size": 13, "font-weight": "bold", stroke: "#fff", "stroke-width": 3.5, "paint-order": "stroke",
                        "text-anchor": R1 === 0 ? "middle" : cos > 0.05 ? "start" : cos < -0.05 ? "end" : "middle"});
      if (R1 === 0) t.y = rad + 14; else if (Math.abs(sin) >= 0.95) t.y += sin > 0 ? -7 : 7;
    } else {
      const right = cos >= 0;
      Object.assign(t, {"font-size": small, "text-anchor": right ? "start" : "end",
                        transform: `rotate(${-a * 180 / Math.PI + (right ? 0 : 180)} ${t.x} ${t.y})`});
    }
    el("text", t, g, n.label);
    const tip = [n.label + (top ? `: top TF, rank ${fmt(n.rank)}` : ": partner")];
    if (D.hasTf && n.importance !== null) tip.push(`importance ${fmt(n.importance)}`);
    tip.push(`${n.links} link${n.links === 1 ? "" : "s"} drawn, ${n.total} partner${n.total === 1 ? "" : "s"} in this cell type`, "click: show it in the centre");
    el("title", {}, g, tip.join("\n"));
    g.addEventListener("click", () => { S.mode = "one"; setMode(); setTf(n.name, true); });
    g.addEventListener("mouseenter", () => hover(n.name, true));
    g.addEventListener("mouseleave", () => hover(n.name, false));
  }
}

// ------------------------------------------------------------------ the table, for both views
const VIEW = {
  one: {
    sort: {key: "strength", dir: -1},
    cols: () => [{key: "name", head: "TF", cls: "name"}, {key: "r", head: "r", when: D.useR, num: 3}, {key: "sign", head: "direction"},
                 {key: "shared", head: "shared", when: D.hasShared}, {key: "reg", head: "regulates", num: 3},
                 {key: "regby", head: "regulated by", num: 3}, {key: "rank", head: "rank", when: D.hasTf},
                 {key: "module", head: "module", when: D.hasTf}, {key: "nblocks", head: "cell types", when: D.blocks.length > 1}],
    rows: () => ROWS,
    isOn: r => S.checked.has(r.name),
    set: (r, on) => { if (on) S.checked.add(r.name); else S.checked.delete(r.name); },
    all: () => { S.checked = new Set(ROWS.map(r => r.name)); },
    none: () => { S.checked = new Set(); },
    reset: () => topN(),
    tie: (x, y) => y.strength - x.strength,
  },
  top: {
    sort: {key: "order", dir: 1},
    cols: () => [{key: "name", head: "TF", cls: "name"}, {key: "role", head: "role"}, {key: "rank", head: "rank", when: D.hasTf},
                 {key: "importance", head: "importance", when: D.hasTf, num: 3}, {key: "module", head: "module", when: D.hasTf},
                 {key: "links", head: "links drawn"}, {key: "total", head: "partners"}],
    rows: () => TOP.nodes,
    isOn: r => !S.hidden.has(r.name),
    drawn: r => !!TOP.vis && TOP.vis.has(r.idx),
    set: (r, on) => { if (on) S.hidden.delete(r.name); else S.hidden.add(r.name); },
    all: () => { S.hidden = new Set(); },
    none: () => { S.hidden = new Set(TOP.nodes.map(n => n.name)); },
    reset: () => { S.hidden = new Set(); },
    tie: (x, y) => x.order - y.order,
  },
};
function draw() { if (S.mode === "one") drawOne(); else drawTop(); }
function table() {
  const V = VIEW[S.mode], cols = V.cols().filter(c => c.when === undefined || c.when);
  const head = $("tab").tHead, body = $("tab").tBodies[0];
  head.textContent = ""; body.textContent = "";
  const hr = head.insertRow();
  const h0 = document.createElement("th"); h0.textContent = "show"; h0.dataset.key = "shown"; hr.appendChild(h0);
  for (const c of cols) { const th = document.createElement("th"); th.textContent = c.head; th.dataset.key = c.key; if (c.cls) th.className = c.cls; hr.appendChild(th); }
  for (const th of hr.cells) {
    if (th.dataset.key === V.sort.key) { th.classList.add("sorted"); th.dataset.arrow = V.sort.dir < 0 ? "▼" : "▲"; }
    th.addEventListener("click", () => {
      const k = th.dataset.key;
      if (V.sort.key === k) V.sort.dir = -V.sort.dir; else { V.sort.key = k; V.sort.dir = (k === "name" || k === "rank" || k === "role") ? 1 : -1; }
      table();
    });
  }
  const val = (r, k) => k === "shown" ? (V.isOn(r) ? 1 : 0) : r[k];
  const empty = v => v === null || v === undefined;
  const rows = V.rows().filter(r => !S.find || r.name.toLowerCase().includes(S.find)).slice().sort((x, y) => {
    const a = val(x, V.sort.key), b = val(y, V.sort.key);
    if (empty(a)) return empty(b) ? V.tie(x, y) : 1;                      // empty cells last
    if (empty(b)) return -1;
    return (typeof a === "string" ? a.localeCompare(b) : a - b) * V.sort.dir || V.tie(x, y);
  });
  for (const r of rows) {
    const tr = body.insertRow();
    tr.dataset.name = r.name;
    tr.className = ((V.drawn ? V.drawn(r) : V.isOn(r)) ? "shown" : "hidden") + (r.role === "top" ? " toprow" : "");
    const box = document.createElement("input");
    box.type = "checkbox"; box.checked = V.isOn(r);
    box.addEventListener("change", () => { V.set(r, box.checked); draw(); if (S.mode === "top") table(); else tr.className = box.checked ? "shown" : "hidden"; });
    tr.insertCell().appendChild(box);
    for (const c of cols) {
      const td = tr.insertCell();
      if (c.key === "name") {
        td.className = "name";
        const a = document.createElement("a"); a.textContent = r.label; a.title = `show ${r.name} in the centre`;
        a.addEventListener("click", () => { S.mode = "one"; setMode(); setTf(r.name, true); });
        td.appendChild(a);
      } else if (c.key === "sign") { td.textContent = r.sign < 0 ? "− " + W[1] : "+ " + W[0]; td.className = r.sign < 0 ? "neg" : "pos"; }
      else if (c.key === "module") {
        if (r.module > 0) { const d = document.createElement("span"); d.className = "dot"; d.style.background = color(r.module); td.appendChild(d); td.appendChild(document.createTextNode(r.module)); }
      } else if (c.key === "role") td.textContent = r.role === "top" ? "top TF" : "partner";
      else td.textContent = fmt(r[c.key], c.num);
    }
    tr.addEventListener("mouseenter", () => hover(r.name, true));
    tr.addEventListener("mouseleave", () => hover(r.name, false));
  }
}

// ------------------------------------------------------------------ controls
function fillBlocks() {                         // One TF: the cell types in which the TF has partners; Top TFs: all
  const sel = $("block");
  sel.textContent = "";
  const list = S.mode === "one" ? blocksOf(S.tf) : D.blocks.map(b => [b, null]);
  for (const [b, k] of list) { const o = document.createElement("option"); o.value = b; o.textContent = (b || "all samples") + (k === null ? "" : ` (${k})`); sel.appendChild(o); }
  if (S.block !== null) sel.value = S.block;
}
function setMode() {                            // show the controls of the current view
  const one = S.mode === "one";
  $("mode-one").classList.toggle("active", one);
  $("mode-top").classList.toggle("active", !one);
  $("tfbox").classList.toggle("off", !one);
  $("innerbox").classList.toggle("off", !one);
  $("perbox").classList.toggle("off", one);
  $("minrbox").classList.toggle("off", !D.useR);
  $("nlabel").textContent = one ? "TFs shown" : "Top TFs";
  $("reset").textContent = one ? "Top N" : "Reset";
  $("note").textContent = one
    ? `Click a node or a TF name to move that TF to the centre. Line width: ${D.useR ? "|r|" : "shared targets"}. Node size: number of targets.`
    : `Inner circle: the top TFs, grouped by module. Outer ring: their partners, each near the top TFs it is linked to. Point at a TF to see only its links; click it to see all its partners. Line width: ${D.useR ? "|r|" : "shared targets"}.`;
  $("tabnote").textContent = one
    ? `Tick a row to draw that TF. The slider ticks the strongest partners. "shared" is the number of shared targets; "cell types" counts the cell types in which the pair is found.`
    : `Tick a row to draw that TF; a partner is drawn while one of its top TFs is, and its row is grey when it is not. "links drawn" counts the lines of a TF in the network, "partners" all its partners in this cell type.`;
}
function refresh(reset) {                       // reset: tick the strongest partners again
  const slider = $("n");
  $("rval").textContent = S.minr.toFixed(2);
  if (S.mode === "one") {
    if (S.block === null) { ROWS = []; S.checked = new Set(); } else computeOne();
    slider.max = Math.max(ROWS.length, 1);
    if (reset || S.checked === null) { S.n = Math.min(Math.max(S.n, 1), Math.max(ROWS.length, 1)); topN(); }
    else S.checked = new Set(ROWS.filter(r => S.checked.has(r.name)).map(r => r.name));
    slider.value = Math.min(S.n, slider.max);
  } else {
    slider.max = Math.max(Math.min(D.topMax, D.nodes[S.block].name.length), 1);
    S.top = Math.min(S.top, +slider.max);
    slider.value = S.top;
    $("per").value = S.per;
    if (reset) S.hidden = new Set();
    computeTop();
  }
  draw(); table();
}
function switchMode(mode) {
  if (S.mode === mode) return;
  S.mode = mode;
  setMode();
  if (mode === "one") setTf(S.tf, true);
  else { if (S.block === null) S.block = D.blocks[0]; fillBlocks(); refresh(true); }
}
function download(name, text, type) {
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([text], {type}));
  a.download = name; document.body.appendChild(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}
function fileStem() {
  const what = S.mode === "one" ? `tf_partners_of_${S.tf}` : `tf_top${S.top}_partners`;
  return `${what}${S.block ? "_" + S.block : ""}`.replace(/[^A-Za-z0-9._-]+/g, "_");
}
function tsv() {
  const out = (cols, get, rows) => [cols.join("\t")].concat(rows.map(r => cols.map(c => { const v = get[c](r); return v === null || v === undefined ? "" : v; }).join("\t"))).join("\n") + "\n";
  if (S.mode === "one") {
    const cols = ["block", "tf", "partner_tf"].concat(D.useR ? ["r"] : [], ["sign"], D.hasShared ? ["n_shared"] : [], ["regulates", "regulated_by"],
                                                      D.hasTf ? ["partner_rank", "partner_module"] : [], ["n_blocks", "shown"]);
    return out(cols, {block: () => S.block, tf: () => S.tf, partner_tf: r => r.name, r: r => r.r, sign: r => r.sign, n_shared: r => r.shared,
                      regulates: r => r.reg, regulated_by: r => r.regby, partner_rank: r => r.rank, partner_module: r => r.module,
                      n_blocks: r => r.nblocks, shown: r => S.checked.has(r.name) ? "yes" : "no"}, ROWS);
  }
  const V = visibleTop(), N = D.nodes[S.block];                   // Top TFs: the lines of the network as drawn
  const cols = ["block", "tf_a", "role_a", "tf_b", "role_b"].concat(D.useR ? ["r"] : [], ["sign"], D.hasShared ? ["n_shared"] : [], ["a_regulates_b", "b_regulates_a"]);
  return out(cols, {block: () => S.block, tf_a: e => N.name[e.a], role_a: () => "top", tf_b: e => N.name[e.b], role_b: e => e.tt ? "top" : "partner",
                    r: e => e.r, sign: e => e.sign, n_shared: e => e.shared, a_regulates_b: e => e.reg, b_regulates_a: e => e.regby}, V.edges);
}
function legend() {
  const L = $("legend");
  const item = (svgInner, text) => { const s = document.createElement("span"); s.innerHTML = `<svg width="30" height="12">${svgInner}</svg>`; s.appendChild(document.createTextNode(text)); L.appendChild(s); };
  item('<line x1="1" y1="6" x2="29" y2="6" stroke="#5A5A5A" stroke-width="3"/>', W[0]);
  item('<line x1="1" y1="6" x2="29" y2="6" stroke="#5A5A5A" stroke-width="3" stroke-dasharray="6 5"/>', W[1]);
  item(`<line x1="1" y1="6" x2="22" y2="6" stroke="${D.up}" stroke-width="1.6"/><path d="M21,2 L29,6 L21,10 z" fill="${D.up}"/>`, "regulates, up");
  item(`<line x1="1" y1="6" x2="22" y2="6" stroke="${D.down}" stroke-width="1.6"/><path d="M21,2 L29,6 L21,10 z" fill="${D.down}"/>`, "regulates, down");
  item(`<circle cx="15" cy="6" r="5" fill="${D.colors[0]}" stroke="#222"/>`, "node colour = module");
  $("optpos").textContent = W[0]; $("optneg").textContent = W[1];
}
function init() {
  const dl = $("tflist");
  for (const x of ALL) { const o = document.createElement("option"); o.value = x; dl.appendChild(o); }
  legend();
  $("mode-one").addEventListener("click", () => switchMode("one"));
  $("mode-top").addEventListener("click", () => switchMode("top"));
  $("tf").addEventListener("change", () => { const m = match($("tf").value); if (m) setTf(m, true); else $("tf").value = S.tf; });
  $("tf").addEventListener("focus", () => $("tf").select());
  $("block").addEventListener("change", () => { S.block = $("block").value; refresh(true); });
  $("n").addEventListener("input", () => {
    if (S.mode === "one") { S.n = +$("n").value; topN(); draw(); table(); } else { S.top = +$("n").value; refresh(false); }
  });
  $("per").addEventListener("input", () => { S.per = +$("per").value; refresh(false); });
  $("sign").addEventListener("change", () => { S.sign = +$("sign").value; refresh(true); });
  $("minr").addEventListener("input", () => { S.minr = +$("minr").value; refresh(true); });
  $("inner").addEventListener("change", () => { S.inner = $("inner").checked; draw(); });
  $("find").addEventListener("input", () => { S.find = $("find").value.trim().toLowerCase(); table(); });
  for (const id of ["all", "none", "reset"]) $(id).addEventListener("click", () => { VIEW[S.mode][id](); draw(); table(); });
  $("dlsvg").addEventListener("click", () => download(fileStem() + ".svg", new XMLSerializer().serializeToString($("net")), "image/svg+xml"));
  $("dltsv").addEventListener("click", () => download(fileStem() + ".tsv", tsv(), "text/tab-separated-values"));
  let start = D.start.tf;
  if (!start) {                                 // the TF with the most partners in one cell type
    let best = -1;
    for (const b of D.blocks) for (const [i, ks] of ADJ[b]) if (ks.length > best) { best = ks.length; start = D.nodes[b].name[i]; }
  }
  S.tf = start;
  $("tf").value = start;
  const bl = blocksOf(start);
  if (D.start.block && (S.mode === "top" || bl.some(x => x[0] === D.start.block))) S.block = D.start.block;
  else S.block = S.mode === "top" ? D.blocks[0] : (bl.length ? bl.reduce((x, y) => y[1] > x[1] ? y : x)[0] : null);
  setMode();
  fillBlocks();
  refresh(true);
}
init();
</script>
</body>
</html>
"""
