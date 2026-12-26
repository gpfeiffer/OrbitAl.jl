##  Tests for src/plotting.jl
using Test
using OrbitAl

@testset "Plotting" begin
    P = OrbitAl.plotting
    # labelled edges: a pair (i, j, k), (j, i, k) is one link, loops go
    g = D3Graph([(1, 2, 1), (2, 1, 1), (2, 3, 2), (3, 3, 1)];
                names = ["s", "t"])
    @test g.labels == ["1", "2", "3"] && g.directed &&
          g.links == [(1, 2, 1, 1), (2, 3, 2, 0)] && g.names == ["s", "t"]
    @test D3Graph([(1, 2)]).names == [""]                  # no legend
    @test D3Graph([(1, 2, 1), (2, 3, 3)]).names == ["1", "2", "3"]
    # other nodes, in order of appearance; labels, tips, groups by function
    g = D3Graph([("b", "a"), ("a", "c")];
                tips = uppercase, groups = x -> x == "a")
    @test g.labels == ["b", "a", "c"] && g.tips == ["B", "A", "C"] &&
          g.groups == [1, 2, 1] && g.links == [(1, 2, 1, 0), (2, 3, 1, 0)]
    # integer groups are the colours, 0 the default; Bools are classes
    @test D3Graph([(1, 2), (2, 3)]; groups = [0, 2, 0]).groups == [0, 2, 0]
    @test D3Graph([(1, 2)]; groups = [false, true]).groups == [1, 2]
    @test_throws ArgumentError D3Graph([(1, 2)]; groups = [0, -1])
    # non-integer edge labels are numbered, and name themselves
    @test D3Graph([(1, 2, :x), (2, 3, :y)]).names == ["x", "y"]
    # and so are Bools, as nodes and as labels
    g = D3Graph([(true, false, false), (true, true, true)])
    @test g.labels == ["true", "false"] && g.names == ["false", "true"] &&
          g.links == [(1, 2, 1, 0)]
    # edges that can be read only once, and names as a tuple
    edges = Iterators.Stateful([(1, 2, 1), (2, 3, 2)])
    g = D3Graph(edges; names = ("s", "t"))
    @test length(g.links) == 2 && g.names == ["s", "t"]
    # a Hasse diagram: levels by rank, undirected unless asked
    h = D3Graph([(2, 1), (3, 1)]; labels = ["0", "a", "b"], rank = [0, 1, 1])
    @test h.rank == [0, 1, 1] && !h.directed && length(h.labels) == 3
    @test D3Graph([(1, 2)]; rank = [0, 1], directed = true).directed
    # isolated nodes come from labels
    @test length(D3Graph(Tuple{Int, Int}[]; labels = ["x", "y"]).labels) == 2
    @test_throws ArgumentError D3Graph([(1, 3)]; labels = ["x", "y"])
    @test_throws ArgumentError D3Graph([(1, 2)]; labels = ["x"])
    @test_throws ArgumentError D3Graph([(1, 2, 3)]; names = ["s"])
    @test_throws ArgumentError D3Graph([(1, 2, 0)])
    # the JSON: escaped, and no "</script>" from a label
    js = P.graphJSON(D3Graph([(1, 2)]; labels = ["a\"b", "</script>"]))
    @test occursin("a\\\"b", js) && !occursin("</", js) &&
          occursin("\\u003c", js)
    # in a notebook, an iframe with the page; to a file, the page
    html = sprint(show, MIME"text/html"(), D3Graph([(1, 2)]))
    @test startswith(html, "<iframe srcdoc=\"") && occursin("&quot;", html)
    @test repr(D3Graph([(1, 2)])) == "D3Graph with 2 nodes and 1 links"
    # the picture: one circle per node, arrows only one way, levels by rank
    g = D3Graph([(1, 2, 1), (2, 1, 1), (2, 3, 2)]; names = ["s", "t"])
    pic = sprint(show, MIME"image/svg+xml"(), g)
    @test startswith(pic, "<svg") && count("class=\"node\"", pic) == 3 &&
          count("<polygon", pic) == 1 && occursin(">s</text>", pic)
    x, y = P.layeredLayout([0, 1, 1, 2], [[2, 3], [1, 4], [1, 4], [2, 3]])
    @test y == [0, -1, -1, -2] && x[2] + x[3] == 0 && x[1] == x[4] == 0
    # evenly spaced, whatever the gaps between the ranks, on the page, too
    @test P.layeredLayout([1, 168, 7], [[3], [3], [1, 2]])[2] == [0, -2, -1]
    js = P.graphJSON(D3Graph([(1, 2), (1, 3)]; rank = [5, 9, 9]))
    @test occursin("\"cx\":-0.5,\"cy\":-1.0", js) &&
          occursin("\"cx\":0.5,\"cy\":-1.0", js)
    big = D3Graph([(k, k + 1) for k in 1:1000])
    @test showable(MIME"image/svg+xml"(), g) &&
          !showable(MIME"image/svg+xml"(), big)
    # parallel links bend apart
    @test P.bends([(1, 2, 1, 0), (2, 1, 2, 0), (2, 3, 1, 0)]) ==
          [-0.15, -0.15, 0]
    # the stress layout: links of nearly one length on a 3 x 3 grid (a
    # little over 1, as the diagonals are 2 apart in the graph), the same
    # places each time, and finite places for nodes out of reach
    grid = [(i, i + 1) for i in 1:8 if i % 3 != 0]
    append!(grid, [(i, i + 3) for i in 1:6])
    adj = P.neighbours(D3Graph(grid))
    x, y = P.stressLayout(adj)
    lens = [hypot(x[i] - x[j], y[i] - y[j]) for (i, j) in grid]
    @test 1.1 < minimum(lens) && maximum(lens) < 1.15
    @test (x, y) == P.stressLayout(adj)
    x, y = P.stressLayout(P.neighbours(D3Graph([(1, 2), (3, 4)])))
    @test all(isfinite, [x; y])
    @test abs(hypot(x[1] - x[2], y[1] - y[2]) - 1) < 0.1
    s = D3Graph(grid; layout = :stress)
    @test s.layout == :stress && D3Graph(grid).layout == :force
    @test count("class=\"node\"", sprint(P.svg, s)) == 9
    @test_throws ArgumentError D3Graph(grid; layout = :spring)
    mktempdir() do dir
        for name in ("g.svg", "h.SVG", SubString("k.svg", 1))
            write_d3(g, joinpath(dir, name))
            @test startswith(read(joinpath(dir, name), String), "<svg")
        end
        write_d3(g, SubString(joinpath(dir, "k.html"), 1))
        @test startswith(read(joinpath(dir, "k.html"), String), "<!DOCTYPE")
        f = joinpath(dir, "g.html")
        write_d3_edges([(1, 2), (2, 3)], f)
        @test occursin("d3.v7.min.js", read(f, String))
        write_d3(D3Graph([(1, 2, 1)]), f)
        @test occursin("\"links\":[{\"source\":1", read(f, String))
        h = joinpath(dir, "h.html")
        write_d3_edges([(1, 2, 1), (2, 3, 2)], f)
        write_d3_col_edges([(1, 2, 1), (2, 3, 2)], h)
        @test read(f, String) == read(h, String)
    end
end

@testset "Plotting: the Picture" begin
    svg(g) = sprint(OrbitAl.plotting.svg, g)
    # the numbers in the first group of each match
    nums(r, s) = [parse(Float64, m[1]) for m in eachmatch(r, s)]
    width(s) = only(nums(r"<svg [^>]*? width=\"(\d+)\"", s))
    heights(s) = nums(r"class=\"node\" cx=\"[^\"]*\" cy=\"([^\"]*)\"", s)
    # a long label at the right edge has room
    label = "(1,2,3)(4,5,6)"
    s = svg(D3Graph([(1, 2)]; rank = [0, 1], labels = ["a", label]))
    @test maximum(nums(r"<text x=\"([^\"]*)\"", s)) + 7 * length(label) <
          width(s)
    # however small the box, higher ranks are higher up
    for size in (1, 50, 90, 100, 600), names in (["s"], [""])
        g = D3Graph([(1, 2), (2, 3)]; rank = [0, 1, 2], names,
                    width = size, height = size)
        ys = heights(svg(g))
        @test issorted(ys; rev = true) && allunique(ys)
    end
    # the bent links lie inside: their middles, between the control points
    # and the vertical line through the two nodes
    edges = [[(k, k + 1, 1) for k in 1:16]; [(1, 17, k) for k in 1:5]]
    s = svg(D3Graph(edges; rank = 0:16))
    x = only(unique(nums(r"class=\"node\" cx=\"([^\"]*)\"", s)))
    @test all(0 < (x + c) / 2 < width(s) for c in nums(r" Q([-\d.]+) ", s))
    # escaped, and without control characters
    s = svg(D3Graph([(1, 2)]; labels = ["<\x01", ">"]))
    @test occursin("&lt;\ufffd", s) && !occursin('\x01', s)
    # no nodes at all
    @test startswith(svg(D3Graph(Tuple{Int, Int}[])), "<svg")
end
