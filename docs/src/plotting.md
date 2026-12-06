# Plotting

The edges of an orbit graph, such as those of
[`orbit_with_edges`](@ref OrbitAl.orbits.orbit_with_edges), can be drawn by
a plotting package, or written to a web page with a d3 force-directed graph.
These functions are exported by `OrbitAl`, but work only once the packages
they need are loaded, as package extensions: Graphs and GraphPlot for
`plot_edges`, JSON for the two writers.

```julia
using OrbitAl, Graphs, GraphPlot, JSON

s, t = Perm([2, 1, 3, 4]), Perm([1, 3, 4, 2])
o = orbit_with_edges([s, t], Set([1, 2]), onSets)
plot_edges(o.edges)                     # in a notebook
write_d3_edges(o.edges, "graph.html")   # a page to open in a browser
```

```@docs
OrbitAl.plot_edges
OrbitAl.write_d3_edges
OrbitAl.write_d3_col_edges
```
