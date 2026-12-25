#############################################################################
##
#A  OrbitAlGraphPlotExt.jl                                            OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  plot_edges, when Graphs and GraphPlot are loaded.
##
#D  This package is developed, documented and tested with Claude Code.
##
module OrbitAlGraphPlotExt

using OrbitAl, Graphs, GraphPlot

function OrbitAl.plot_edges(edges)
    graph = SimpleGraph(Edge.(edges))
    return gplot(graph; nodelabel = vertices(graph))
end

##  to save the plot as a PDF:
##      using Compose, Cairo
##      p = plot_edges(orb.edges)
##      draw(PDF("graph.pdf", 600px, 400px), p)

end # module OrbitAlGraphPlotExt
