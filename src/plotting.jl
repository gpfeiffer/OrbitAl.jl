#############################################################################
##
#A  plotting.jl                                                       OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Graphs drawn by d3: a page with the graph as JSON, written by hand,
#C  shown inline in a notebook or written to a file.
##
#D  This package is developed, documented and tested with Claude Code.
##
##  plot_edges, by GraphPlot, lives in ext/ and is reached through
##  OrbitAl.plot_edges.
##
module plotting

export D3Graph, write_d3, write_d3_edges, write_d3_col_edges

"""
    D3Graph(edges; labels, tips, groups, rank, names, directed,
            width = 800, height = 600, layout = :force)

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
colour (an integer, `0` for the default colour, or any other value, the
values numbered in the order of their first appearance; ten colours from
d3's Tableau 10, then hues spread round the colour wheel), and `rank` the
level of a Hasse diagram: with `rank`, the nodes sit on horizontal lines
by rank, lowest at the bottom.  Each of these is a vector with one entry
per node or a function of the node.

The `label`s of the edges (generators, say) colour the links; `names` names
them in the legend, whose checkboxes show and hide the links of each label.
Links are drawn with arrows if `directed` (the default, except with
`rank`); a pair of edges `(i, j, k)` and `(j, i, k)`, as for an involution,
is one link without arrows.  Loops are left out.

The page draws on a canvas, so that graphs with thousands of nodes stay
responsive: drag a node to move it, drag the background to pan, scroll to
zoom; the pointer over a node highlights its neighbours; `fit` shows the
whole graph and `PNG` saves a picture.  It loads d3 from d3js.org.

Where the page cannot be shown, as in a notebook exported to LaTeX or PDF,
a graph with at most 1000 nodes is shown as a picture (SVG), with a layout
computed in Julia: the same layered layout for a Hasse diagram, and
otherwise a force layout, or with `layout = :stress` a layout whose
distances follow the distances in the graph (stress majorization), often
with fewer crossings in large regular graphs.  The page always uses its own
forces.  All pictures share one scale, so a small graph
gives a small picture; only a graph too large for `width` x `height` is
shrunk to fit, with smaller nodes.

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
    layout::Symbol                    # the picture: :force or :stress
end

function D3Graph(edges; labels = nothing, tips = nothing, groups = nothing,
                 rank = nothing, names = nothing,
                 directed = isnothing(rank), width = 800, height = 600,
                 layout = :force)
    errLayout() = ArgumentError("layout must be :force or :stress")
    layout in (:force, :stress) || throw(errLayout())
    ends = Any[e[k] for e in edges for k in 1:2]
    nodes, index = if all(x -> x isa Integer, ends)
        m = isnothing(labels) || labels isa Function ?
            maximum(ends; init = 0) : length(labels)
        (collect(1:m), x -> Int(x))
    else
        xs = unique(ends)
        pos = Dict(x => k for (k, x) in enumerate(xs))
        (xs, x -> pos[x])
    end
    n = length(nodes)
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
    # the groups: integers as they are (0: no group), others numbered
    grp = isnothing(groups) ? Any[] : perNode(groups, "groups")
    if all(x -> x isa Integer && !(x isa Bool), grp)
        errGrp() = ArgumentError("integer groups must not be negative")
        all(>=(0), grp) || throw(errGrp())
        grp = isempty(grp) ? zeros(Int, n) : Int.(grp)
    else
        grp = classIndices(grp)
    end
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
                   width, height, layout)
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

##  -- a picture: a layout computed here, drawn as SVG --

##  d3's palettes: schemeCategory10 for the links, schemeTableau10 for the
##  node groups; beyond ten, hues 137.508 degrees (the golden angle) apart,
##  as on the page
const CATEGORY10 = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
                    "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf"]
const TABLEAU10 = ["#4e79a7", "#f28e2c", "#e15759", "#76b7b2", "#59a14f",
                   "#edc949", "#af7aa1", "#ff9da7", "#9c755f", "#bab0ab"]
wheelColor(k) = "hsl($(round(mod((k - 11) * 137.508 + 20, 360),
                                digits = 1)), 55%, 50%)"
linkColor(k) = k <= 10 ? CATEGORY10[k] : wheelColor(k)
nodeColor(k) = k <= 0 ? "steelblue" : k <= 10 ? TABLEAU10[k] : wheelColor(k)

##  the node radius, smaller for larger graphs, as on the page
nodeRadius(n) = n > 2000 ? 3 : n > 300 ? 5 : 8

##  the largest graph that gets a picture (the force layout is quadratic)
const SVG_LIMIT = 1000

##  the neighbours of each node
function neighbours(g::D3Graph)
    adj = [Int[] for _ in g.labels]
    for (i, j, _, _) in g.links
        push!(adj[i], j)
        push!(adj[j], i)
    end
    return adj
end

##  a Hasse diagram: levels by rank, each ordered by the mean place of the
##  neighbours of its nodes in a few sweeps up and down, as on the page;
##  places in units of the gap between nodes and between levels
function layeredLayout(rank, adj)
    cx = zeros(length(rank))
    levels = [findall(==(k), rank) for k in sort(unique(rank))]
    function place!(level)
        for (k, x) in enumerate(level)
            cx[x] = k - (length(level) + 1) / 2
        end
    end
    foreach(place!, levels)
    mean(xs) = sum(xs) / length(xs)
    for sweep in 1:12
        for level in (isodd(sweep) ? levels : reverse(levels))
            other(x) = filter(y -> rank[y] != rank[x], adj[x])
            bary = Dict(x => isempty(other(x)) ? cx[x] : mean(cx[other(x)])
                        for x in level)
            sort!(level; by = x -> bary[x])
            place!(level)
        end
    end
    return cx, -Float64.(rank)
end

##  a force layout (Fruchterman-Reingold), from places on a spiral, so that
##  the result does not depend on chance; places in units of the length of
##  a link
function forceLayout(adj; steps = 300)
    n = length(adj)
    x = [sqrt(k + 0.5) * cos(2.39996 * k) for k in 1:n]
    y = [sqrt(k + 0.5) * sin(2.39996 * k) for k in 1:n]
    edges = [(i, j) for i in 1:n for j in adj[i] if i < j]
    dx, dy = zeros(n), zeros(n)
    for step in 1:steps
        fill!(dx, 0.0)
        fill!(dy, 0.0)
        for i in 1:n, j in i+1:n               # repulsion, 1/d
            ex, ey = x[i] - x[j], y[i] - y[j]
            f = 1 / max(ex^2 + ey^2, 1e-4)
            dx[i] += ex * f
            dy[i] += ey * f
            dx[j] -= ex * f
            dy[j] -= ey * f
        end
        for (i, j) in edges                     # attraction, d^2
            ex, ey = x[i] - x[j], y[i] - y[j]
            f = hypot(ex, ey)
            dx[i] -= ex * f
            dy[i] -= ey * f
            dx[j] += ex * f
            dy[j] += ey * f
        end
        heat = sqrt(n) * (1 - step / steps) / 4 + 0.01
        for i in 1:n                            # and a little gravity
            dx[i] -= 0.05 * x[i]
            dy[i] -= 0.05 * y[i]
            d = hypot(dx[i], dy[i])
            d > 0 || continue
            s = min(d, heat) / d
            x[i] += dx[i] * s
            y[i] += dy[i] * s
        end
    end
    return x, y
end

##  the distances from node s in the graph with neighbours adj, by BFS;
##  -1 for nodes out of reach
function graphDistances(adj, s)
    d = fill(-1, length(adj))
    d[s] = 0
    queue = [s]
    k = 1
    while k <= length(queue)
        x = queue[k]
        k += 1
        for y in adj[x]
            d[y] < 0 || continue
            d[y] = d[x] + 1
            push!(queue, y)
        end
    end
    return d
end

##  a stress layout (localized stress majorization, after Gansner, Koren
##  and North): each node in turn moves to the mean, weighted by d^-2, of
##  the places at distance d from the others in its direction, d the
##  distance in the graph (nodes out of reach one more than the largest
##  distance); from places on a spiral, as forceLayout, in units of the
##  length of a link
function stressLayout(adj; sweeps = 200)
    n = length(adj)
    x = [sqrt(k + 0.5) * cos(2.39996 * k) for k in 1:n]
    y = [sqrt(k + 0.5) * sin(2.39996 * k) for k in 1:n]
    dist = [graphDistances(adj, s) for s in 1:n]
    far = maximum(maximum, dist; init = 0) + 1
    for d in dist
        replace!(d, -1 => far)
    end
    for sweep in 1:sweeps, i in 1:n
        sx, sy, sw = 0.0, 0.0, 0.0
        for j in 1:n
            j == i && continue
            d = dist[i][j]
            w = 1 / d^2
            ex, ey = x[i] - x[j], y[i] - y[j]
            r = max(hypot(ex, ey), 1e-9)
            sx += w * (x[j] + d * ex / r)
            sy += w * (y[j] + d * ey / r)
            sw += w
        end
        sw > 0 || continue
        x[i], y[i] = sx / sw, sy / sw
    end
    return x, y
end

xmlEscape(s) = replace(s, '&' => "&amp;", '<' => "&lt;", '>' => "&gt;",
                       '"' => "&quot;")

##  the gap between nodes on a level (levels 3/4 of it apart), and the
##  length of a link, in the picture
const SVG_GAP = 40

##  the picture of g as SVG: the layout at a fixed scale, shrunk only to fit
##  into width x height, with smaller nodes then; the picture as large as
##  the drawing
function svg(io::IO, g::D3Graph)
    n = length(g.labels)
    adj = neighbours(g)
    if isempty(g.rank)
        x, y = g.layout == :stress ? stressLayout(adj) : forceLayout(adj)
    else
        x, y = layeredLayout(g.rank, adj)
        y .*= 0.75                              # levels a little closer
    end
    legend = g.names != [""]
    top = legend ? 24 : 0
    wide = legend ? 8 + sum(24 + 7 * length(name) for name in g.names) : 0
    m = nodeRadius(n) + 30                      # room for the labels
    x0, x1 = n > 0 ? extrema(x) : (0.0, 0.0)
    y0, y1 = n > 0 ? extrema(y) : (0.0, 0.0)
    k = min(1.0, (g.width - 2m) / max(SVG_GAP * (x1 - x0), 1),
            (g.height - top - 2m) / max(SVG_GAP * (y1 - y0), 1))
    # nodes half as large as on the page, smaller if shrunk
    r = min(nodeRadius(n) / 2, max(2, round(k * SVG_GAP / 8)))
    k *= SVG_GAP
    W = round(Int, max(k * (x1 - x0) + 2m, wide))
    H = round(Int, k * (y1 - y0) + 2m + top)
    x = W / 2 .+ k .* (x .- (x0 + x1) / 2)
    y = (H + top) / 2 .+ k .* (y .- (y0 + y1) / 2)
    f(v) = string(round(v; digits = 1))
    println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"$W\" ",
            "height=\"$H\" viewBox=\"0 0 $W $H\" ",
            "font-family=\"sans-serif\" font-size=\"12\">")
    println(io, "<rect width=\"$W\" height=\"$H\" fill=\"white\"/>")
    # the links: parallel ones bent apart, arrows at the target
    pairs = Dict{Tuple{Int, Int}, Vector{Int}}()
    for (l, (i, j, _, _)) in enumerate(g.links)
        push!(get!(pairs, minmax(i, j), Int[]), l)
    end
    for ls in values(pairs), (p, l) in enumerate(ls)
        i, j, k, both = g.links[l]
        bend = (p - 1 - (length(ls) - 1) / 2) * 0.3 * (i < j ? 1 : -1)
        ex, ey = x[j] - x[i], y[j] - y[i]
        cx, cy = (x[i] + x[j]) / 2 - ey * bend, (y[i] + y[j]) / 2 + ex * bend
        c = legend ? linkColor(k) : "#999"
        println(io, "<path d=\"M", f(x[i]), " ", f(y[i]), " Q", f(cx), " ",
                f(cy), " ", f(x[j]), " ", f(y[j]), "\" fill=\"none\" ",
                "stroke=\"$c\" stroke-width=\"1\"/>")
        g.directed && both == 0 || continue
        ux, uy = x[j] - cx, y[j] - cy
        len = max(hypot(ux, uy), 1e-9)
        ux, uy, a = ux / len, uy / len, max(4, 1.2r)
        px, py = x[j] - ux * r, y[j] - uy * r
        bx, by = px - ux * a, py - uy * a          # the base of the arrow
        tri = [(px, py), (bx - uy * a / 2, by + ux * a / 2),
               (bx + uy * a / 2, by - ux * a / 2)]
        println(io, "<polygon points=\"",
                join((f(u) * "," * f(v) for (u, v) in tri), " "),
                "\" fill=\"$c\"/>")
    end
    for v in 1:n
        println(io, "<circle class=\"node\" cx=\"", f(x[v]), "\" cy=\"",
                f(y[v]), "\" r=\"", f(r), "\" fill=\"",
                nodeColor(g.groups[v]), "\" stroke=\"white\" ",
                "stroke-width=\"1\"/>")
    end
    if n <= 100
        for v in 1:n
            println(io, "<text x=\"", f(x[v] + r + 2), "\" y=\"",
                    f(y[v] - r), "\" fill=\"#222\">",
                    xmlEscape(g.labels[v]), "</text>")
        end
    end
    if legend               # the names, left to right, above the drawing
        lx = n > 0 ? max(4, min(minimum(x) - r, W - wide)) : 4
        ly = n > 0 ? max(14, minimum(y) - r - 24) : 14
        for (k, name) in enumerate(g.names)
            println(io, "<circle cx=\"", f(lx + 4), "\" cy=\"", f(ly),
                    "\" r=\"3\" fill=\"", linkColor(k), "\"/>")
            println(io, "<text x=\"", f(lx + 12), "\" y=\"", f(ly + 4),
                    "\">", xmlEscape(name), "</text>")
            lx += 24 + 7 * length(name)
        end
    end
    println(io, "</svg>")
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
// ten colours from d3's palettes, then hues the golden angle apart
const wheel = k =>
  `hsl(${(((k - 11) * 137.508 + 20) % 360).toFixed(1)}, 55%, 50%)`;
const color = k => k <= 10 ? d3.schemeCategory10[k - 1] : wheel(k);
const fill = k => k <= 10 ? d3.schemeTableau10[k - 1] : wheel(k);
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
  return nodeAtPoint(d3.pointer(event, canvas));
}
function nodeAtPoint(p) {
  const [x, y] = transform.invert(p);
  return sim.find(x, y, r + 4 / transform.k);
}

const zoom = d3.zoom().scaleExtent([0.02, 40])
  .filter(e => !e.button && e.type !== "dblclick")
  .on("zoom", e => {
    transform = e.transform;
    if (e.sourceEvent) moved = true;
    draw();
  });

// the drag works in canvas coordinates, from the event's x and y, which
// d3 also finds for a touch (a touch event has no clientX for d3.pointer)
const drag = d3.drag()
  .container(canvas)
  .subject(e => {
    const d = nodeAtPoint([e.x, e.y]);
    return d && {d, x: transform.applyX(d.x), y: transform.applyY(d.y)};
  })
  .on("start", e => {
    if (!e.active) sim.alphaTarget(0.3).restart();
  })
  .on("drag", e => {
    e.subject.d.fx = transform.invertX(e.x);
    if (!graph.layered) e.subject.d.fy = transform.invertY(e.y);
  })
  .on("end", e => {
    if (!e.active) sim.alphaTarget(0);
    e.subject.d.fx = null;
    if (!graph.layered) e.subject.d.fy = null;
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

##  a picture, for what cannot show the page, such as a notebook exported
##  to LaTeX or PDF; up to SVG_LIMIT nodes
Base.show(io::IO, ::MIME"image/svg+xml", g::D3Graph) = svg(io, g)
Base.showable(::MIME"image/svg+xml", g::D3Graph) =
    length(g.labels) <= SVG_LIMIT

"""
    write_d3(g::D3Graph, filename = "graph.html")

Write the page that draws `g` to `filename`, to be opened in a browser; or,
for a `filename` ending in `.svg`, a picture of `g`, with a layout computed
in Julia (as the picture shown where the page cannot be, such as in a
notebook exported to PDF).
"""
function write_d3(g::D3Graph, filename::String = "graph.html")
    endswith(filename, ".svg") || return write(filename, page(g))
    return write(filename, sprint(svg, g))
end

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
