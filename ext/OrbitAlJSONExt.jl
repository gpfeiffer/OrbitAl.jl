#############################################################################
##
#A  OrbitAlJSONExt.jl                                                 OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
#B    This package is developed, documented and tested with Claude Code.
##
#C  The d3 writers, when JSON is loaded.
##
module OrbitAlJSONExt

using OrbitAl, JSON

using OrbitAl.plotting: d3_json, d3_col_json, html_d3_force_graph,
    html_d3_col_force_graph

function OrbitAl.write_d3_edges(edges, filename::String = "graph.html")
    json = JSON.json(d3_json(edges))
    return write(filename, html_d3_force_graph(json))
end

function OrbitAl.write_d3_col_edges(edges, filename::String = "graph.html")
    json = JSON.json(d3_col_json(edges))
    return write(filename, html_d3_col_force_graph(json))
end

end # module OrbitAlJSONExt
