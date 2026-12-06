module OrbitAl

include("permutation.jl")
using .permutation
export Perm, degree, domain, cycles, shape, order, isidentity, last_moved
export permuted, transpositions, shuffle!

include("orbits.jl")
using .orbits
export Orbit
export orbit, orbitl, onPoints, onRight, onWords, onPairs, onSets
export orbit_with_words, orbit_with_transversal, orbit_with_stabilizer
export orbit_with_schreier
export orbit_with_dist, orbit_with_tree, orbit_with_edges, orbit_with_images
export orbit_with_kids
export orbitx, orbitx_with_words, orbitx_with_dist, orbitx_with_edges
export edges_from_images
export orbit_and_more, orbit_and_data
export Item, orbit_with_data

include("sparsevec.jl")                  # on-demand, but needed by permgroup
include("unionfind.jl")
include("modn.jl")                       # on-demand, but needed by permgroup
include("permgroup.jl")
using .permgroup
export PermGp, cyclicGroup, elements, conjClasses, closure, subgroups, subgpClasses
export sizeOfGroup, randomGroupElement, memberOfGroup, wordOfElement
export isPrimePower, zuppos, normalizer, sylowSubgroup
export support, orbitsOfGroup, isTransitive, minimalBlocks, blockSystem, isPrimitive

include("bfsdfs.jl")
include("plotting.jl")

##  Methods are added by the extensions in ext/, when the packages they need
##  are loaded.
"""
    plot_edges(edges)

A plot of the graph with the edges `(i, j)` in `edges`, such as the `edges`
of [`orbit_with_edges`](@ref OrbitAl.orbits.orbit_with_edges), by GraphPlot,
its vertices labelled `1, 2, ...`.  It needs the packages Graphs and
GraphPlot: `using Graphs, GraphPlot`, and an error otherwise.
"""
plot_edges(args...) =
    error("plot_edges needs Graphs and GraphPlot: `using Graphs, GraphPlot`")

"""
    write_d3_edges(edges, filename = "graph.html")

Write a page `filename` that draws the graph with the edges `(i, j)` in
`edges` as a d3 force-directed graph, whose nodes can be dragged; the page
loads d3 from d3js.org.  It needs the package JSON: `using JSON`, and an
error otherwise.
"""
write_d3_edges(args...) = error("write_d3_edges needs JSON: `using JSON`")

"""
    write_d3_col_edges(edges, filename = "graph.html")

As [`write_d3_edges`](@ref), for edges `(i, j, label)`, each link coloured
by its label, such as the generator of an edge.
"""
write_d3_col_edges(args...) = error("write_d3_col_edges needs JSON: `using JSON`")

export plot_edges, write_d3_edges, write_d3_col_edges

# on-demand modules: load with e.g. `using OrbitAl.syt`
include("simsgroup.jl")
include("syt.jl")
include("coxeter.jl")
include("streets.jl")
include("forests.jl")
include("involution.jl")
include("coset.jl")
include("cyclotomics.jl")
include("chartab.jl")
include("charsym.jl")
include("charweyl.jl")
include("hecke.jl")
include("palg.jl")
include("linear.jl")
include("enumerator.jl")
include("vectorenum.jl")

# data: presentations and perm groups
include("data/presentations.jl")
include("data/permgroups.jl")

end # module OrbitAl
