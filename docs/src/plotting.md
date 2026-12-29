# Plotting

A graph, such as the action graph of an orbit, the Cayley graph of a group
or the Hasse diagram of a poset, can be drawn by d3 in a web page: a
[`D3Graph`](@ref OrbitAl.plotting.D3Graph) shows itself inline in a
notebook (Jupyter, Pluto, VS Code), and [`write_d3`](@ref
OrbitAl.plotting.write_d3) writes it to a page to open in a browser.  The
page draws on a canvas, so that graphs with thousands of nodes stay
responsive.

- Drag a node to move it, drag the background to pan, scroll to zoom;
  double-click or `fit` to see the whole graph, `PNG` to save a picture
  (of the graph only, without the legend).
- The pointer over a node highlights it and its neighbours and shows its
  tooltip.
- Edges with labels, such as the generators that give them, are coloured
  by label, and the legend shows and hides the links of each label.
- With ranks, the nodes sit on levels, as in a Hasse diagram, each level
  ordered to keep crossings few.  A node that is dragged along its level
  stays there.

The page loads d3 from d3js.org, so it needs a connection to the internet.
No other package is needed.

Where the page cannot be shown, as in a notebook exported to LaTeX or PDF,
a graph with at most 1000 nodes is shown as a picture instead: an SVG,
with a layout computed in Julia (the same layered layout for a Hasse
diagram, otherwise a force layout, or a stress layout with
`layout = :stress`).  All pictures share one scale, so
that a small graph gives a small picture.  `write_d3(g, "g.svg")` writes
that picture to a file.

## Action graphs

The edges of an orbit with the generator that gives each, from
[`orbit_with_images`](@ref OrbitAl.orbits.orbit_with_images) and
[`edges_from_images`](@ref OrbitAl.orbits.edges_from_images), with the
orbit points as labels:

```julia
using OrbitAl

s, t = Perm([2, 1, 3, 4]), Perm([1, 3, 4, 2])
o = orbit_with_images([s, t], Set([1, 2]), onSets)
D3Graph(edges_from_images(o.images); names = ["s", "t"],
        labels = x -> join(sort(collect(o.list[x])), ","))
```

The Cayley graph of ``M_{11}``, 7920 nodes coloured by the order of the
element, with the cycles of the element as its tooltip:

```julia
G = PermGp(OrbitAl.permgroups.m11, Perm(11))
c = orbit_with_images(G.gens, Perm(11), onRight)
g = D3Graph(edges_from_images(c.images); names = ["a", "b"],
            tips = x -> string(cycles(c.list[x])),
            groups = x -> order(c.list[x]))
write_d3(g, "m11.html")
```

## Hasse diagrams

Young's lattice below the partition ``(4, 3, 2, 1)``, ranked by size:

```julia
using OrbitAl, OrbitAl.syt

Y = OrbitAl.syt.youngLattice([4, 3, 2, 1])
D3Graph([(x, z.pos) for x in eachindex(Y.list) for z in Y.next[x]];
        labels = x -> join(Y.list[x], ","), rank = x -> sum(Y.list[x]))
```

The right weak order of the Coxeter group of type ``A_3``, ranked by
length:

```julia
using OrbitAl, OrbitAl.coxeter

W = CoxeterGp(cartanMat("A", 3))
o = prefixes_with_edges(W, longestElt(W, [1, 2, 3]))
D3Graph(o.edges; labels = x -> join(coxeterWord(W, o.list[x])),
        rank = x -> coxeterLength(W, o.list[x]))
```

## GraphPlot

[`plot_edges`](@ref OrbitAl.plot_edges) draws the same edges by GraphPlot,
as a package extension: it works once Graphs and GraphPlot are loaded.

```julia
using OrbitAl, Graphs, GraphPlot

plot_edges(o.edges)                     # in a notebook
```

```@docs
OrbitAl.plotting.D3Graph
OrbitAl.plotting.write_d3
OrbitAl.plotting.write_d3_edges
OrbitAl.plotting.write_d3_col_edges
OrbitAl.plot_edges
```
