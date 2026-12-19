#############################################################################
##
#A  plotting.jl                                                       OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
#B    This package is developed, documented and tested with Claude Code.
##
#C  The graph data and the d3 page, as plain Dicts and strings.
##
##  What needs a plotting or a JSON package lives in ext/, and is reached
##  through OrbitAl.plot_edges, OrbitAl.write_d3_edges, and
##  OrbitAl.write_d3_col_edges.
##
module plotting

##  the nodes of the edges (i, j, ...), in the order of first appearance
nodesOf(edges) = unique(Iterators.flatten((e[1], e[2]) for e in edges))

##  the graph with the nodes of the edges and the links, node ids as strings
function d3_graph(edges, links)
    nodes = [Dict("id" => string(n)) for n in nodesOf(edges)]
    return Dict("nodes" => nodes, "links" => links)
end

##  the graph of the edges (i, j)
d3_json(edges) = d3_graph(edges,
    [Dict("source" => string(i), "target" => string(j)) for (i, j) in edges])

##  the graph of the edges (i, j, label)
d3_col_json(edges) = d3_graph(edges,
    [Dict("source" => string(i), "target" => string(j), "label" => k)
     for (i, j, k) in edges])

##  a page with a d3 force-directed graph of graph_json, links coloured by
##  their labels if `colored`
function html_d3(graph_json::String; width = 600, height = 400,
                 distance = 50, strength = -200, radius = 8,
                 colored = false)
    stroke = colored ? "d => color(d.label)" : "\"#aaa\""
    return """
    <div id="d3graph"></div>
    <script src="https://d3js.org/d3.v7.min.js"></script>
    <script>
    const width = $width, height = $height;

    const graph = $graph_json;

    const color = d3.scaleOrdinal(d3.schemeCategory10);

    const svg = d3.select("#d3graph")
        .append("svg")
        .attr("width", width)
        .attr("height", height);

    const simulation = d3.forceSimulation(graph.nodes)
        .force("link", d3.forceLink(graph.links)
            .id(d => d.id).distance($distance))
        .force("charge", d3.forceManyBody().strength($strength))
        .force("center", d3.forceCenter(width / 2, height / 2));

    const link = svg.append("g")
        .selectAll("line")
        .data(graph.links)
        .join("line")
        .attr("stroke", $stroke)
        .attr("stroke-width", 1);

    const node = svg.append("g")
        .attr("stroke", "#fff")
        .attr("stroke-width", 1.5)
        .selectAll("circle")
        .data(graph.nodes)
        .join("circle")
        .attr("r", $radius)
        .attr("fill", "steelblue")
        .call(drag(simulation));

    const label = svg.append("g")
        .selectAll("text")
        .data(graph.nodes)
        .join("text")
        .text(d => d.id)
        .attr("font-size", 12)
        .attr("dy", -10);

    simulation.on("tick", () => {
        link
            .attr("x1", d => d.source.x)
            .attr("y1", d => d.source.y)
            .attr("x2", d => d.target.x)
            .attr("y2", d => d.target.y);

        node
            .attr("cx", d => d.x)
            .attr("cy", d => d.y);

        label
            .attr("x", d => d.x)
            .attr("y", d => d.y);
    });

    function drag(simulation) {
        function dragstarted(event, d) {
            if (!event.active) simulation.alphaTarget(0.3).restart();
            d.fx = d.x;
            d.fy = d.y;
        }

        function dragged(event, d) {
            d.fx = event.x;
            d.fy = event.y;
        }

        function dragended(event, d) {
            if (!event.active) simulation.alphaTarget(0);
            d.fx = null;
            d.fy = null;
        }

        return d3.drag()
            .on("start", dragstarted)
            .on("drag", dragged)
            .on("end", dragended);
    }
    </script>
    """
end

html_d3_force_graph(graph_json::String) = html_d3(graph_json)

html_d3_col_force_graph(graph_json::String) =
    html_d3(graph_json; width = 1200, height = 800, distance = 5,
            strength = -40, radius = 5, colored = true)

end # module
