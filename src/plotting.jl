#############################################################################
##
#A  plotting.jl                                                       OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
#B    This package is developed, documented and tested with Claude Code.
##
#C  Graphs drawn by d3: a page with the graph as JSON, written by hand,
#C  shown inline in a notebook or written to a file.
##
##  plot_edges, by GraphPlot, lives in ext/ and is reached through
##  OrbitAl.plot_edges.
##
module plotting

export D3Graph, write_d3, write_d3_edges, write_d3_col_edges

"""
    D3Graph(edges; labels, tips, groups, rank, names, directed,
            width = 800, height = 600)

A graph to be drawn by d3, with the `edges` `(i, j)` or `(i, j, label)`,
such as the `edges` of [`orbit_with_edges`](@ref
OrbitAl.orbits.orbit_with_edges) or the result of
[`edges_from_images`](@ref OrbitAl.orbits.edges_from_images).  In a
notebook it is shown inline; [`write_d3`](@ref) writes it to a page.

The nodes are `1:n` if the ends of the edges are integers (`n` the largest
end, or the length of `labels`), and the distinct ends otherwise, in the
order of their first appearance.  For each node, `labels` gives the text
next to it (default: the node itself), `tips` the text shown when the
pointer is over it (default: the label), `groups` a class that sets its
colour, and `rank` the level of a Hasse diagram: with `rank`, the nodes sit
on horizontal lines by rank, lowest at the bottom.  Each of these is a
vector with one entry per node or a function of the node.

The `label`s of the edges (generators, say) colour the links; `names` names
them in the legend, whose checkboxes show and hide the links of each label.
Links are drawn with arrows if `directed` (the default, except with
`rank`); a pair of edges `(i, j, k)` and `(j, i, k)`, as for an involution,
is one link without arrows.  Loops are left out.

The page draws on a canvas, so that graphs with thousands of nodes stay
responsive: drag a node to move it, drag the background to pan, scroll to
zoom; the pointer over a node highlights its neighbours; `fit` shows the
whole graph and `PNG` saves a picture.  It loads d3 from d3js.org.

# Examples
```jldoctest
julia> using OrbitAl

julia> s, t = Perm([2, 1, 3, 4]), Perm([2, 3, 4, 1]);

julia> o = orbit_with_images([s, t], 1, onPoints);

julia> g = D3Graph(edges_from_images(o.images); names = ["s", "t"])
D3Graph with 4 nodes and 5 links

julia> h = D3Graph([((1, 2), (1,)), ((1, 2), (2,))]; rank = length)
D3Graph with 3 nodes and 2 links
```
"""
struct D3Graph
    labels::Vector{String}            # the text next to each node
    tips::Vector{String}              # the text when the pointer is over it
    groups::Vector{Int}               # colour classes, 0: none
    rank::Vector{Int}                 # Hasse levels, empty: none
    links::Vector{NTuple{4, Int}}     # source, target, label, both ways
    names::Vector{String}             # the link labels, for the legend
    directed::Bool
    width::Int
    height::Int
end

function D3Graph(edges; labels = nothing, tips = nothing, groups = nothing,
                 rank = nothing, names = nothing,
                 directed = isnothing(rank), width = 800, height = 600)
    ends = Any[e[k] for e in edges for k in 1:2]
    if all(x -> x isa Integer, ends)
        n = isnothing(labels) || labels isa Function ?
            maximum(ends; init = 0) : length(labels)
        nodes = collect(1:n)
        index = x -> Int(x)
    else
        nodes = unique(ends)
        n = length(nodes)
        pos = Dict(x => k for (k, x) in enumerate(nodes))
        index = x -> pos[x]
    end
    errEnd() = ArgumentError("an edge leaves the nodes 1:$n")
    all(x -> 1 <= index(x) <= n, ends) || throw(errEnd())
    errLen(w) = ArgumentError("$w needs one entry for each of $n nodes")
    function perNode(f, w)
        f isa Function && return map(f, nodes)
        length(f) == n || throw(errLen(w))
        return collect(f)
    end
    labs = string.(isnothing(labels) ? nodes : perNode(labels, "labels"))
    tps = isnothing(tips) ? labs : string.(perNode(tips, "tips"))
    grp = isnothing(groups) ? zeros(Int, n) :
        classIndices(perNode(groups, "groups"))
    rnk = isnothing(rank) ? Int[] : Int.(perNode(rank, "rank"))
    # the edge labels, as 1, 2, ...: integers as they are, others numbered
    ks = [length(e) > 2 ? e[3] : 1 for e in edges]
    if all(k -> k isa Integer, ks)
        num = Int.(ks)
        errPos() = ArgumentError("integer edge labels must be positive")
        all(>(0), num) || throw(errPos())
        m = maximum(num; init = 1)
        nms = isnothing(names) ? (m == 1 ? [""] : string.(1:m)) : names
    else
        vals = unique(ks)
        num = indexin(ks, vals)
        nms = isnothing(names) ? string.(vals) : names
    end
    errNames() = ArgumentError("names needs one entry for each edge label")
    length(nms) >= maximum(num; init = 1) || throw(errNames())
    arcs = unique((index(e[1]), index(e[2]), k)
                  for (e, k) in zip(edges, num) if e[1] != e[2])
    has = Set(arcs)
    links = NTuple{4, Int}[]
    for (i, j, k) in arcs
        back = (j, i, k) in has
        back && i > j && continue          # one link for both directions
        push!(links, (i, j, k, Int(back)))
    end
    return D3Graph(labs, tps, grp, rnk, links, string.(nms), directed,
                   width, height)
end

##  the values xs numbered 1, 2, ... in the order of first appearance
function classIndices(xs)
    num = Dict{Any, Int}()
    return [get!(num, x, length(num) + 1) for x in xs]
end

Base.show(io::IO, g::D3Graph) =
    print(io, "D3Graph with ", length(g.labels), " nodes and ",
          length(g.links), " links")

##  -- JSON, for the few kinds of values that occur here --

function json(io::IO, s::AbstractString)
    print(io, '"')
    for c in s
        if c == '"' || c == '\\'
            print(io, '\\', c)
        elseif c < ' ' || c == '<' || c == '>' || c == '&'
            print(io, "\\u", string(UInt16(c); base = 16, pad = 4))
        else
            print(io, c)
        end
    end
    print(io, '"')
end
json(io::IO, x::Union{Integer, Bool}) = print(io, x)
function json(io::IO, xs::AbstractVector)
    print(io, '[')
    for (k, x) in enumerate(xs)
        k > 1 && print(io, ',')
        json(io, x)
    end
    print(io, ']')
end
function json(io::IO, x::NamedTuple)
    print(io, '{')
    for (k, (key, val)) in enumerate(pairs(x))
        k > 1 && print(io, ',')
        json(io, string(key))
        print(io, ':')
        json(io, val)
    end
    print(io, '}')
end

##  the graph as JSON, for the page
function graphJSON(g::D3Graph)
    layered = !isempty(g.rank)
    nodes = [(id = k, label = g.labels[k], tip = g.tips[k],
              group = g.groups[k], rank = layered ? g.rank[k] : 0)
             for k in eachindex(g.labels)]
    links = [(source = i, target = j, label = k, both = b == 1)
             for (i, j, k, b) in g.links]
    data = (nodes = nodes, links = links, names = g.names,
            directed = g.directed, layered = layered,
            width = g.width, height = g.height)
    return sprint(json, data)
end

##  -- the page --

const PAGE_HEAD = raw"""
<!DOCTYPE html>
<html><head><meta charset="utf-8">
<style>
body { margin: 0; font: 12px sans-serif; position: relative; }
#legend { position: absolute; top: 4px; left: 4px; padding: 2px 6px;
          background: rgba(255, 255, 255, 0.85); }
#legend label { margin-right: 10px; cursor: pointer; }
#buttons { position: absolute; top: 4px; right: 4px; }
#tip { position: absolute; display: none; pointer-events: none;
       white-space: pre; background: #fffbe6; border: 1px solid #ccc;
       padding: 2px 5px; }
canvas { display: block; }
</style></head><body>
<div id="legend"></div>
<div id="buttons"><button id="fit">fit</button>
<button id="png">PNG</button></div>
<div id="tip"></div>
<canvas id="canvas"></canvas>
<script src="https://d3js.org/d3.v7.min.js"></script>
<script>
const graph = """

const PAGE_TAIL = raw""";
const W = graph.width, H = graph.height;
const nodes = graph.nodes, links = graph.links, n = nodes.length;
const color = d3.scaleOrdinal(d3.schemeCategory10);
const fill = d3.scaleOrdinal(d3.schemeTableau10);
const legend = graph.names.length > 1 || graph.names[0] !== "";
const r = n > 2000 ? 3 : n > 300 ? 5 : 8;
const shown = graph.names.map(() => true);

// parallel links bend apart, by their place among the links of a pair
const pairs = new Map();
for (const l of links) {
  const key = Math.min(l.source, l.target) + "," +
              Math.max(l.source, l.target);
  if (!pairs.has(key)) pairs.set(key, []);
  pairs.get(key).push(l);
}
for (const ls of pairs.values()) {
  ls.forEach((l, i) => {
    const side = l.source < l.target ? 1 : -1;
    l.bend = (i - (ls.length - 1) / 2) * 0.3 * side;
  });
}

const canvas = document.getElementById("canvas");
const dpr = window.devicePixelRatio || 1;
canvas.width = W * dpr;
canvas.height = H * dpr;
canvas.style.width = W + "px";
canvas.style.height = H + "px";
const ctx = canvas.getContext("2d");
const tip = document.getElementById("tip");
let transform = d3.zoomIdentity, hover = null, moved = false;

// a Hasse diagram: levels by rank, each ordered by the mean place of the
// neighbours of its nodes in a few sweeps up and down, then spaced evenly
if (graph.layered) {
  const lo = d3.min(nodes, d => d.rank), hi = d3.max(nodes, d => d.rank);
  const gap = Math.min(80, (H - 60) / Math.max(1, hi - lo));
  const levels = d3.groups(nodes, d => d.rank)
    .sort((a, b) => a[0] - b[0]).map(g => g[1]);
  const adj = nodes.map(() => []);
  for (const l of links) {
    adj[l.source - 1].push(nodes[l.target - 1]);
    adj[l.target - 1].push(nodes[l.source - 1]);
  }
  const place = level => level.forEach((d, i) => {
    d.cx = i - (level.length - 1) / 2;
  });
  levels.forEach(place);
  for (let sweep = 0; sweep < 12; sweep++) {
    const order = sweep % 2 ? levels.slice().reverse() : levels;
    for (const level of order) {
      for (const d of level) {
        const ps = adj[d.id - 1].filter(e => e.rank !== d.rank);
        d.bary = ps.length ? d3.mean(ps, e => e.cx) : d.cx;
      }
      level.sort((a, b) => a.bary - b.bary);
      place(level);
    }
  }
  const sp = 2 * r + 30;
  for (const d of nodes) {
    d.tx = d.x = W / 2 + d.cx * sp;
    d.fy = d.y = H - 30 - (d.rank - lo) * gap;
  }
}

const linkForce = d3.forceLink(links).id(d => d.id)
  .distance(graph.layered ? 30 : n <= 100 ? 60 : 20 + 2 * r);
if (graph.layered) linkForce.strength(0.05);
const sim = d3.forceSimulation(nodes)
  .force("link", linkForce)
  .force("charge", d3.forceManyBody()
    .strength(n > 2000 ? -10 : graph.layered ? -30 : -100))
  .force("collide", d3.forceCollide(graph.layered ? r + 4 : r + 2));
if (graph.layered) {
  sim.force("x", d3.forceX(d => d.tx).strength(0.5));
} else {
  sim.force("x", d3.forceX(W / 2).strength(0.03))
    .force("y", d3.forceY(H / 2).strength(0.03));
}

const nbrs = nodes.map(() => new Set());
for (const l of links) {
  nbrs[l.source.index].add(l.target.index);
  nbrs[l.target.index].add(l.source.index);
}

function drawLink(l) {
  const s = l.source, t = l.target;
  const dx = t.x - s.x, dy = t.y - s.y;
  const cx = (s.x + t.x) / 2 - dy * l.bend;
  const cy = (s.y + t.y) / 2 + dx * l.bend;
  ctx.beginPath();
  ctx.moveTo(s.x, s.y);
  ctx.quadraticCurveTo(cx, cy, t.x, t.y);
  ctx.stroke();
  if (!graph.directed || l.both) return;
  const ux = t.x - cx, uy = t.y - cy, len = Math.hypot(ux, uy) || 1;
  const ex = ux / len, ey = uy / len, a = Math.max(5, r * 0.9);
  const px = t.x - ex * r, py = t.y - ey * r;
  ctx.beginPath();
  ctx.moveTo(px, py);
  ctx.lineTo(px - ex * a - ey * a / 2, py - ey * a + ex * a / 2);
  ctx.lineTo(px - ex * a + ey * a / 2, py - ey * a - ex * a / 2);
  ctx.closePath();
  ctx.fill();
}

function draw() {
  ctx.save();
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, W, H);
  ctx.translate(transform.x, transform.y);
  ctx.scale(transform.k, transform.k);
  const near = hover ? nbrs[hover.index] : null;
  ctx.lineWidth = 1 / Math.sqrt(transform.k);
  for (const l of links) {
    if (!shown[l.label - 1]) continue;
    const lit = !hover || l.source === hover || l.target === hover;
    ctx.globalAlpha = lit ? 0.9 : 0.08;
    ctx.strokeStyle = ctx.fillStyle = legend ? color(l.label) : "#999";
    drawLink(l);
  }
  for (const d of nodes) {
    const lit = !hover || d === hover || near.has(d.index);
    ctx.globalAlpha = lit ? 1 : 0.15;
    ctx.beginPath();
    ctx.arc(d.x, d.y, d === hover ? r * 1.4 : r, 0, 2 * Math.PI);
    ctx.fillStyle = d.group > 0 ? fill(d.group) : "steelblue";
    ctx.fill();
    ctx.strokeStyle = d === hover ? "#000" : "#fff";
    ctx.lineWidth = 1.5 / Math.sqrt(transform.k);
    ctx.stroke();
  }
  // labels: all of them when there is room, else those near the pointer
  const all = n <= 60 || transform.k * r >= 12;
  ctx.fillStyle = "#222";
  ctx.font = 12 / transform.k + "px sans-serif";
  for (const d of nodes) {
    const lit = !hover || d === hover || near.has(d.index);
    if (!(all && lit) && !(hover && lit)) continue;
    ctx.globalAlpha = 1;
    ctx.fillText(d.label, d.x + r + 2 / transform.k, d.y - r);
  }
  ctx.restore();
}

function fit() {
  const xs = nodes.map(d => d.x), ys = nodes.map(d => d.y);
  const x0 = d3.min(xs) - 2 * r, x1 = d3.max(xs) + 2 * r;
  const y0 = d3.min(ys) - 2 * r, y1 = d3.max(ys) + 2 * r;
  const k = Math.min(1.5, 0.95 * Math.min(W / (x1 - x0), H / (y1 - y0)));
  const t = d3.zoomIdentity.translate(W / 2, H / 2).scale(k)
    .translate(-(x0 + x1) / 2, -(y0 + y1) / 2);
  d3.select(canvas).call(zoom.transform, t);
}

function nodeAt(event) {
  const [x, y] = transform.invert(d3.pointer(event, canvas));
  return sim.find(x, y, r + 4 / transform.k);
}

const zoom = d3.zoom().scaleExtent([0.02, 40])
  .filter(e => !e.button && e.type !== "dblclick")
  .on("zoom", e => {
    transform = e.transform;
    if (e.sourceEvent) moved = true;
    draw();
  });

const drag = d3.drag()
  .subject(e => nodeAt(e.sourceEvent))
  .on("start", e => {
    if (!e.active) sim.alphaTarget(0.3).restart();
  })
  .on("drag", e => {
    const [x, y] = transform.invert(d3.pointer(e.sourceEvent, canvas));
    e.subject.fx = x;
    if (!graph.layered) e.subject.fy = y;
  })
  .on("end", e => {
    if (!e.active) sim.alphaTarget(0);
    e.subject.fx = null;
    if (!graph.layered) e.subject.fy = null;
  });

d3.select(canvas).call(drag).call(zoom)
  .on("dblclick", fit)
  .on("mousemove", e => {
    hover = nodeAt(e) || null;
    if (hover) {
      const [px, py] = d3.pointer(e, document.body);
      tip.textContent = hover.tip;
      tip.style.left = px + 12 + "px";
      tip.style.top = py + 12 + "px";
      tip.style.display = "block";
    } else {
      tip.style.display = "none";
    }
    draw();
  })
  .on("mouseleave", () => {
    hover = null;
    tip.style.display = "none";
    draw();
  });

if (legend) {
  const box = d3.select("#legend");
  graph.names.forEach((name, i) => {
    const item = box.append("label");
    item.append("input").attr("type", "checkbox").property("checked", true)
      .on("change", function () {
        shown[i] = this.checked;
        linkForce.links(links.filter(l => shown[l.label - 1]));
        sim.alpha(0.5).restart();
      });
    item.append("span").text(" \u25cf ").style("color", color(i + 1));
    item.append("span").text(name);
  });
}

document.getElementById("fit").onclick = fit;
document.getElementById("png").onclick = () => {
  const a = document.createElement("a");
  a.download = "graph.png";
  a.href = canvas.toDataURL("image/png");
  a.click();
};

fit();
let ticks = 0;
sim.on("tick", () => {
  ticks += 1;
  if (!moved && ticks % 10 === 0) fit();
  draw();
});
sim.on("end", () => { if (!moved) fit(); });
</script>
</body></html>
"""

##  the page that draws g
page(g::D3Graph) = PAGE_HEAD * graphJSON(g) * PAGE_TAIL

##  in a notebook: the page in an iframe, so that each graph has its own
##  document
function Base.show(io::IO, ::MIME"text/html", g::D3Graph)
    doc = replace(page(g), '&' => "&amp;", '"' => "&quot;")
    print(io, "<iframe srcdoc=\"", doc, "\" width=\"", g.width + 4,
          "\" height=\"", g.height + 4, "\" style=\"border: none\">",
          "</iframe>")
end

"""
    write_d3(g::D3Graph, filename = "graph.html")

Write the page that draws `g` to `filename`, to be opened in a browser.
"""
write_d3(g::D3Graph, filename::String = "graph.html") =
    write(filename, page(g))

"""
    write_d3_edges(edges, filename = "graph.html")

Write a page `filename` with the d3 graph of the `edges` `(i, j)`, as
[`write_d3`](@ref)`(`[`D3Graph`](@ref)`(edges), filename)`.
"""
write_d3_edges(edges, filename::String = "graph.html") =
    write_d3(D3Graph(edges), filename)

"""
    write_d3_col_edges(edges, filename = "graph.html")

As [`write_d3_edges`](@ref), for edges `(i, j, label)`, each link coloured
by its label, such as the generator of an edge.
"""
write_d3_col_edges(edges, filename::String = "graph.html") =
    write_d3(D3Graph(edges), filename)

end # module
