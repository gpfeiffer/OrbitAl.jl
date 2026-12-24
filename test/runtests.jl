using Test
import Random
using OrbitAl

Random.seed!(20261205)          # the random tests below are reproducible

using OrbitAl.permutation
@testset "Permutation Basics" begin
    p = Perm([2, 3, 1])
    q = p^2
    r = p * q

    @test degree(p) == 3
    @test domain(p) == 1:3
    @test isidentity(p^3)
    @test inv(p) * p == one(p)
    @test r == p * q
    @test p / q == p * inv(q)
    @test sign(one(p)) == 1
    @test copy(p) == p && copy(p) !== p
    @test p^Int32(2) == p^2 && p^big(-4) == p^-1          # any Integer exponent
    @test Int32(1)^p == 1^p && Int8[1, 2]^p == [1, 2]^p   # and any Integer points
    @test p^1 == p && p^1 !== p                       # a copy, not p itself
    @test one(Perm, 3) == Perm(3)
    @test_throws MethodError one(Int, 3)            # no method for other types
end

@testset "Cycle Operations" begin
    n = 10^5                                    # one long cycle, no recursion
    @test shape(Perm(vcat(2:n, 1))) == [n]
    @test cycles(Perm([2, 1, 3, 5, 4])) == [[1, 2], [3], [4, 5]]
    p = Perm([2, 3, 1, 5, 4])
    @test shape(p) == [3, 2]
    @test order(p) == 6
    @test sign(p) == -1
end

@testset "Point and Vector Action" begin
    p = Perm([3, 1, 2])
    v = [10, 20, 30]
    @test 1^p == 3
    @test [1,2,3]^p == [3,1,2]
    @test permuted(v, p) == v[inv(p).list]
    for _ in 1:10                            # a right action; conjugation
        p, q = rand(Perm, 9), rand(Perm, 9)
        w = rand(1:5, 9)
        @test permuted(permuted(w, p), q) == permuted(w, p * q)
        @test p^q == inv(q) * p * q
        @test all(p^n == prod(fill(p, n); init = one(p)) for n in 0:7)
    end
    @test_throws ArgumentError Perm(3, [[1, 2], [2, 3]])
    @test cycles(Perm(4, [[1, 3]])) isa Vector{Vector{Int}}
end

@testset "Random and Identity Checks" begin
    @test shuffle! === Random.shuffle!                      # no clash with Random
    @test sort(shuffle!(Perm(8)).list) == 1:8
    p = rand(Perm, 10)
    @test length(p.list) == 10
    @test isidentity(one(p))
end

@testset "Transposition and Moved Point" begin
    p = Perm(5, [[2, 4]])
    @test p.list[2] == 4
    @test p.list[4] == 2
    @test last_moved(p) == 4
end

using OrbitAl.bfsdfs

@testset "Trees: BFS and DFS" begin
    # the tree with edges i -> k, the root 6
    nodes = [Node(i, []) for i in 1:7]
    for (i, k) in pairs([3, 4, 4, 5, 6, 6, 6])
        i == k || push!(nodes[k].next, nodes[i])
    end
    root = nodes[6]
    ids(search) = (v = Int[]; search(root, x -> push!(v, x.id)); v)
    @test ids(DFS) == [6, 5, 4, 2, 3, 1, 7]
    @test ids(BFS) == [6, 5, 7, 4, 2, 3, 1]
    out = mktemp() do path, io
        redirect_stdout(() -> tree_print(root), io)
        flush(io)
        read(path, String)
    end
    @test out == "-6-5-4-2\n      -3-1\n  -7"
    # labels wider than one character: children below the first child
    out = mktemp() do path, io
        redirect_stdout(() -> tree_print(Node(10, [Node(2, [Node(4, [])]), Node(3, [Node(5, []), Node(6, [])])])), io)
        flush(io)
        read(path, String)
    end
    @test out == "-10-2-4\n   -3-5\n     -6"
end

@testset "Permutation Products" begin
    a = Perm([3, 8, 7, 2, 1, 4, 6, 9, 5])
    b = Perm([3, 2, 4, 8, 7, 9, 5, 6, 1])
    c = Perm([4, 6, 8, 3, 2, 5, 1, 7, 9])
    @test (a * b) * c == a * (b * c)
    @test (collect(1:9)^a)^b == collect(1:9)^(a * b)
end

using OrbitAl.syt

@testset "Newton Sums and Compositions" begin
    list = [1, 3, 6, 10]
    @test newtonDif(newtonSum(list)) == list
    @test newtonSum(newtonDif(list)) == list
    @test newtonDifR(newtonSumR(list)) == list
    @test newtonSumR(newtonDifR(list)) == list
    set, composition = [4, 5, 7], [1, 1, 1, 3, 2, 1]
    @test compositionSubset(9, set) == composition
    @test subsetComposition(9, composition) == set
    @test length(partitions(6)) == 11
end

@testset "Hook Length Formula" begin
    @test all(hookFormula(lambda) == length(standardYTs(lambda)) for n in 0:7 for lambda in partitions(n))
    @test sum(hookFormula(lambda)^2 for lambda in partitions(8)) == factorial(8)
    # beyond typemax(Int): a BigInt, still sum f^2 = n!
    @test hookFormula(fill(6, 7)) isa BigInt && hookFormula([3, 2]) isa Int
    @test sum(big(hookFormula(λ))^2 for λ in partitions(36)) == factorial(big(36))
    # the Young lattice below the staircase (5, 4, 3, 2, 1): Catalan(6) = 132
    @test length(OrbitAl.syt.youngLattice(collect(5:-1:1)).list) == 132
end


using OrbitAl.orbits

@testset "Orbit Basics" begin
    aaa = transpositions(3)
    o = orbit(aaa, 1, ^)
    @test length(o) == 3
    o = orbit(aaa, aaa[1], *)
    @test length(o) == 6

    # orbitl agrees with orbit, order included
    for n in [1, 5, 30, 200], k in 0:3, _ in 1:5
        aaa = [shuffle!(Perm(n)) for _ in 1:k]
        x = rand(1:n)
        @test orbitl(aaa, x, onPoints) == orbit(aaa, x, onPoints)
    end
end

@testset "Orbit with Kids" begin
    ##  an operator with several images: take away one element at a time and
    ##  the orbit of a set is its power set
    down(x) = [setdiff(x, [s]) for s in x]
    @test all(length(orbit_with_kids(collect(1:n), down)) == 2^n for n in 0:5)

    ##  an action is the case where every list has one element
    aaa = transpositions(3)
    @test orbit_with_kids(aaa, 1, (y, a) -> [y^a]) == orbit(aaa, 1, ^)

    ##  a graph is the case of a single operator whose kids are the
    ##  neighbours of a vertex, and the orbit is the component of the start
    adj = Dict(1 => [2, 3], 2 => [1, 4], 3 => [1], 4 => [2], 5 => [6], 6 => [5])
    @test sort(orbit_with_kids(1, v -> adj[v])) == 1:4
    @test sort(orbit_with_kids(5, v -> adj[v])) == 5:6

    ##  Young's lattice: remove a corner box, and reach every partition
    ##  contained in lambda
    function corners(l)
        out = Vector{Int}[]
        for k in eachindex(l)
            (k == length(l) || l[k] > l[k+1]) || continue
            p = copy(l)
            p[k] -= 1
            isempty(p) || p[end] != 0 || pop!(p)
            push!(out, p)
        end
        out
    end
    lambda = [3, 2, 1]
    inside(mu) = length(mu) <= length(lambda) && all(mu[i] <= lambda[i] for i in eachindex(mu))
    want = 1 + sum(count(inside, partitions(n)) for n in 1:sum(lambda))
    @test length(orbit_with_kids(lambda, corners)) == want
end

@testset "Schreier Tree" begin
    aaa = transpositions(4)
    r = orbit_with_tree(aaa, 1, ^)

    # a spanning tree of the orbit: one edge per non-root point, and every
    # edge is an application of the generator it names
    @test sort(r.list) == 1:4
    @test length(r.tree) == length(r.list)
    @test r.tree[r.list[1]] == (0 => r.list[1])        # the root: no generator
    @test all(z == r.tree[z].second^aaa[r.tree[z].first] for z in r.list[2:end])

    # the generators are tried in the order given, so the orbit does not
    # depend on that order and the tree does
    big = [Perm([mod(i, 50) + 1 for i in 1:50]), Perm(50, [[1, 2]])]
    f = orbit_with_tree(big, 1, ^)
    g = orbit_with_tree(reverse(big), 1, ^)
    @test Set(f.list) == Set(g.list) == Set(1:50)
    @test f.tree != g.tree

    # membership is the tree's own keys, so the cost is linear in the orbit:
    # a quadratic scan does not finish this in the time a test may take
    deg = 40
    gens = [Perm(deg, [[1, 2]]), Perm([mod(i, deg) + 1 for i in 1:deg])]
    h = orbit_with_tree(gens, Perm(deg, [[1, 2, 3]]), (p, a) -> p^a)
    @test length(h.list) == 19760 && length(h.tree) == 19760
end

@testset "Schreier Generators" begin
    # the version of Part 4 of the notebooks, as a reference
    function reference(aaa, x, under)
        list = [x]
        reps = [aaa[1]^0]
        images = [[] for _ in aaa]
        for (i, y) in enumerate(list)
            for (k, a) in enumerate(aaa)
                z = under(y, a)
                l = findfirst(==(z), list)
                if isnothing(l)
                    push!(list, z)
                    push!(reps, reps[i] * a)
                    l = length(list)
                end
                push!(images[k], (poss=[l], vals=[reps[i] * a / reps[l]]))
            end
        end
        return (list = list, images = images)
    end
    for (aaa, x, under) in [(transpositions(4), 4, onPoints), (transpositions(5), Set([1, 2]), onSets)]
        o = orbit_with_schreier(aaa, x, under)
        r = reference(aaa, x, under)
        @test o.list == r.list && o.images == r.images
        for (k, a) in enumerate(aaa), (i, y) in enumerate(o.list)
            l, h = o.images[k][i].poss[1], o.images[k][i].vals[1]
            @test under(y, a) == o.list[l]
            @test o.reps[i] * a == h * o.reps[l]
            @test under(x, h) == x
        end
    end
end

using OrbitAl.presentations
using OrbitAl.enumerator

@testset "Coset Enumeration" begin
    for (name, index, order) in [(:A2, 3, 6), (:A3, 4, 24), (:G4, 8, 24),
            (:G5, 24, 72), (:G6, 16, 48), (:G7, 48, 144), (:G8, 24, 96),
            (:G9, 48, 192), (:G10, 72, 288), (:G11, 144, 576),
            (:G12, 24, 48), (:G13, 48, 96), (:G17, 240, 1200),
            (:G24, 42, 336), (:G29, 160, 7680), (:G333, 9, 54)]
        G = getfield(presentations, name)
        T = coset_table(G, G.sbgp)
        @test T.active == index == length(active_cosets(T))
        @test length(perms(T)) == length(G.gens)
        @test sizeOfGroup(PermGp(coset_table(G, Vector{Int}[]))) == order
    end
    # the Fibonacci group F(2,7), cyclic of order 29, after many more cosets
    T = coset_table(presentations.F27, presentations.F27.sbgp)
    @test T.active == 29 && length(T.parent) == 123415

    # the tables are complete, and the relators (signed letters in G24) and
    # the subgroup generators close
    for name in (:G4, :G12, :G333, :G24, :M12)
        G = getfield(presentations, name)
        P = perms(coset_table(G, G.sbgp))
        g(s) = s < 0 ? G.invr[-s] : s
        act(x, w) = foldl((y, s) -> y^P[g(s)], w; init = x)
        n = length(P[1].list)
        @test all(act(x, [l; -reverse(r)]) == x for x in 1:n for (l, r) in G.rels)   # l r^-1 = 1
        @test all(act(1, w) == 1 for w in G.sbgp)
    end
    @test coset_table(presentations.A2, [Int[]]).active == 6      # the empty word
    let G = presentations.G24                                    # a signed letter in a subgroup word
        @test coset_table(G, [[-1]]).active == coset_table(G, [[G.invr[1]]]).active
    end
end

@testset "Reidemeister-Schreier" begin
    for (name, counts) in [(:A3, (4, 6, 18)), (:G333, (9, 16, 57)), (:G24, (42, 34, 192))]   # G24: signed letters
        G = getfield(presentations, name)
        rs = reidemeister_schreier(G, G.sbgp)
        @test (rs.index, length(rs.edges), length(rs.rels)) == counts
        # the relators hold for the Schreier generators, in the regular representation
        Q = perms(coset_table(G, Vector{Int}[]))
        t(x) = prod(Q[rs.word[x]]; init = one(Q[1]))
        val = [t(x) * Q[s] / t(x^rs.perms[s]) for (x, s) in rs.edges]
        ev(w) = prod((k > 0 ? val[k] : inv(val[-k]) for k in w); init = one(Q[1]))
        @test all(isidentity(ev(w)) for w in rs.rels)
    end
    # Nielsen-Schreier: a subgroup of index n in F_2 is free of rank n + 1
    F2 = (gens = [1, 2, 3, 4], invr = [3, 4, 1, 2], rels = Vector{Vector{Int}}[])
    for H in [[[1, 1], [2], [1, 2, 3]], [[1, 1, 1], [2], [1, 2, 3], [1, 1, 2, 3, 3]]]
        rs = reidemeister_schreier(F2, H)
        @test length(rs.edges) == rs.index + 1 && isempty(rs.rels)
    end
end

using OrbitAl.sparsevec

@testset "Cosets" begin
    using OrbitAl.coset
    G = PermGp([Perm([2, 3, 4, 5, 6, 7, 1]), Perm([2, 1, 3, 4, 5, 6, 7])], Perm(7))   # S7
    for H in [PermGp([Perm([2, 3, 4, 5, 1, 6, 7]), Perm([2, 3, 1, 4, 5, 6, 7])], Perm(7)),  # A5
              PermGp([Perm([1, 2, 3, 4, 5, 7, 6])], Perm(7))]                               # fixing 1
        C = cosets(G, H)
        @test length(C) == sizeOfGroup(G) ÷ sizeOfGroup(H) && allunique(C)
        length(C) < 100 && @test C == orbit(G.gens, Coset(H, G.one), onRight)    # same order
        # equal cosets, different representatives and subgroup objects: equal hashes
        H2 = PermGp(reverse(H.gens), H.one)
        @test all(Coset(H, h * c.element) == c && hash(Coset(H2, h * c.element)) == hash(c)
                  for c in C[1:20] for h in H.gens)
        # the hash is that of the lexicographically smallest element of H g
        hs = elements(H)
        @test all(OrbitAl.simsgroup.lexMin(c.chain, c.element).list ==
                  minimum((h * c.element).list for h in hs) for c in C[1:20])
    end
    # M12 over a cyclic subgroup with an orbit of length 11 and a fixed point:
    # hashing by the images of the orbits would have only 12 values
    M = PermGp(OrbitAl.permgroups.m12, Perm(12))
    C = cosets(M, PermGp(M.gens[1:1], Perm(12)))
    @test length(C) == 8640 && allunique(C) && length(unique(hash.(C))) == 8640
end

@testset "Plotting" begin
    P = OrbitAl.plotting
    # labelled edges: a pair (i, j, k), (j, i, k) is one link, loops go
    g = D3Graph([(1, 2, 1), (2, 1, 1), (2, 3, 2), (3, 3, 1)]; names = ["s", "t"])
    @test g.labels == ["1", "2", "3"] && g.directed &&
          g.links == [(1, 2, 1, 1), (2, 3, 2, 0)] && g.names == ["s", "t"]
    @test D3Graph([(1, 2)]).names == [""]                  # no legend
    @test D3Graph([(1, 2, 1), (2, 3, 3)]).names == ["1", "2", "3"]
    # other nodes, in order of appearance; labels, tips, groups by function
    g = D3Graph([("b", "a"), ("a", "c")]; tips = uppercase, groups = x -> x == "a")
    @test g.labels == ["b", "a", "c"] && g.tips == ["B", "A", "C"] &&
          g.groups == [1, 2, 1] && g.links == [(1, 2, 1, 0), (2, 3, 1, 0)]
    # integer groups are the colours, 0 the default; Bools are classes
    @test D3Graph([(1, 2), (2, 3)]; groups = [0, 2, 0]).groups == [0, 2, 0]
    @test D3Graph([(1, 2)]; groups = [false, true]).groups == [1, 2]
    @test_throws ArgumentError D3Graph([(1, 2)]; groups = [0, -1])
    # non-integer edge labels are numbered, and name themselves
    @test D3Graph([(1, 2, :x), (2, 3, :y)]).names == ["x", "y"]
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
    @test occursin("a\\\"b", js) && !occursin("</", js) && occursin("\\u003c", js)
    # in a notebook, an iframe with the page; to a file, the page
    html = sprint(show, MIME"text/html"(), D3Graph([(1, 2)]))
    @test startswith(html, "<iframe srcdoc=\"") && occursin("&quot;", html)
    @test sprint(show, D3Graph([(1, 2)])) == "D3Graph with 2 nodes and 1 links"
    # the picture: one circle per node, arrows only one way, levels by rank
    g = D3Graph([(1, 2, 1), (2, 1, 1), (2, 3, 2)]; names = ["s", "t"])
    pic = sprint(show, MIME"image/svg+xml"(), g)
    @test startswith(pic, "<svg") && count("class=\"node\"", pic) == 3 &&
          count("<polygon", pic) == 1 && occursin(">s</text>", pic)
    x, y = P.layeredLayout([0, 1, 1, 2], [[2, 3], [1, 4], [1, 4], [2, 3]])
    @test y == [0, -1, -1, -2] && x[2] + x[3] == 0 && x[1] == x[4] == 0
    @test showable(MIME"image/svg+xml"(), g) &&
          !showable(MIME"image/svg+xml"(), D3Graph([(k, k + 1) for k in 1:1000]))
    @test occursin("&lt;", sprint(P.svg, D3Graph([(1, 2)]; labels = ["<", ">"])))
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
    @test all(isfinite, [x; y]) && abs(hypot(x[1] - x[2], y[1] - y[2]) - 1) < 0.1
    s = D3Graph(grid; layout = :stress)
    @test s.layout == :stress && D3Graph(grid).layout == :force
    @test count("class=\"node\"", sprint(show, MIME"image/svg+xml"(), s)) == 9
    @test_throws ArgumentError D3Graph(grid; layout = :spring)
    mktempdir() do dir
        write_d3(g, joinpath(dir, "g.svg"))
        @test startswith(read(joinpath(dir, "g.svg"), String), "<svg")
        f = joinpath(dir, "g.html")
        write_d3_edges([(1, 2), (2, 3)], f)
        @test occursin("d3.v7.min.js", read(f, String))
        write_d3(D3Graph([(1, 2, 1)]), f)
        @test occursin("\"links\":[{\"source\":1", read(f, String))
    end
end

@testset "Sparse Vectors" begin
    e(i) = unitVec(Rational{Int}, i)
    v = SparseVec(3 => 2//1, 1 => 1//1, 3 => 1//1)
    @test v.poss == [1, 3] && v.vals == [1, 3]
    @test v == e(1) + 3 * e(3)
    @test SparseVec(Rational{Int}[1, 0, 3]) == v == SparseVec(Rational{Int}[1 0 3 0])
    @test SparseVec(Rational{Int}[0 0 0]) == zero(v)
    @test v[3] == 3 && v[2] == 0 && v[7] == 0
    @test length(v) == 2
    @test drop(v, 3) == e(1) && drop(v, 2) == v && iszero(drop(e(1), 1))
    @test drop(v, 1) + v[1] * e(1) == v
    for _ in 1:20    # addition agrees with dense addition, cancellations included
        a, b = rand(-1:1, 12) .// 1, rand(-1:1, 12) .// 1
        @test SparseVec(a) + SparseVec(b) == SparseVec(a + b)
    end
    @test eltype(v) == eltype(SparseVec{Rational{Int}}) == Rational{Int}
    @test iszero(v - v) && v - v == zero(v)
    @test -v + v == zero(v)
    @test 0 * v == zero(v)
    @test v / 3 == SparseVec(1 => 1//3, 3 => 1//1)
    @test e(1) + e(2) == e(2) + e(1)
    @test length(Set([e(1) + e(2), e(2) + e(1)])) == 1
    @test sprint(show, v) == "e1 + (3)e3"
    @test sprint(show, zero(v)) == "0"
    # off the support, the zero of a coefficient: Hecke algebras have no zero(HElt)
    H = OrbitAl.hecke.HeckeAlg(OrbitAl.coxeter.CoxeterGp("A", 2), 2//1)
    @test iszero(unitVec(H, 3)[2]) && isone(unitVec(H, 3)[3])
    @test_throws ArgumentError [1, 2] * SparseVec(1 => 3, 2 => 4)
end

using OrbitAl.unionfind

@testset "Union-Find" begin
    n = 10
    pairs = [(1, 6), (4, 9), (6, 2), (8, 3), (9, 10), (2, 7), (3, 5)]
    forest = collect(1:n)
    @test [unite!(forest, i, j) for (i, j) in pairs] == [6, 9, 2, 8, 10, 7, 5]
    @test unite!(forest, 7, 1) == 0
    @test classes(forest) == [[1, 2, 6, 7], [3, 5, 8], [4, 9, 10]]
    @test classes(forest) == [[i for i in 1:n if find(forest, i) == r] for r in 1:n if forest[r] == r]
    @test classes(forest, [10, 7, 2, 9]) == [[2, 7], [9, 10]]
    @test classes(forest, Int[]) == Vector{Int}[]
    @test [findfirst(c -> i in c, classes(forest)) for i in 1:n] == classNumbers(forest)
    # a labelled forest: 4 -> 3 -> 2 -> 1, with labels 9, 8, 7
    parent, label = [1, 1, 2, 3, 5], [0, 7, 8, 9, 0]
    @test find_with_labels(parent, label, 4) == (1, [9, 8, 7])
    @test find_with_labels(parent, label, 5) == (5, Int[])

    # linear: x_4 = x_1 + x_3, x_3 = 2 x_2, x_4 + x_5 = x_1
    e(i) = unitVec(Rational{Int}, i)
    parent = Dict{Int, SparseVec{Rational{Int}}}()
    @test unite!(parent, e(4), e(1) + e(3)) == 4
    @test unite!(parent, e(3), 2 * e(2)) == 3
    @test unite!(parent, e(4) + e(5), e(1)) == 5
    @test parent[5] == -2 * e(2)
    @test find(parent, e(4)) == e(1) + 2 * e(2)
    @test unite!(parent, e(5), -2 * e(2)) == 0

    # Union-Find is linear Union-Find for the relations e_i = e_j
    parent = Dict{Int, SparseVec{Rational{Int}}}()
    for (i, j) in pairs
        unite!(parent, e(i), e(j))
    end
    @test all(find(parent, e(i)) == e(find(forest, i)) for i in 1:n)

    # every relation holds in canonical form, and canonical forms are reduced
    m = 30
    for _ in 1:20
        rels = [(SparseVec(rand(1:m) => rand([-2, -1, 1, 2])//1, rand(1:m) => 1//1),
                 SparseVec(rand(1:m) => rand(1:3)//1)) for _ in 1:20]
        parent = Dict{Int, SparseVec{Rational{Int}}}()
        for (u, w) in rels
            unite!(parent, u, w)
        end
        @test all(find(parent, u) == find(parent, w) for (u, w) in rels)
        @test all(!haskey(parent, j) for i in 1:m for j in find(parent, e(i)).poss)
    end
end

# integers, whose only units are 1 and -1, as coefficients with non-units
struct Ints
    n::Int
end
Base.zero(::Type{Ints}) = Ints(0)
Base.one(::Type{Ints}) = Ints(1)
Base.iszero(a::Ints) = a.n == 0
Base.isone(a::Ints) = a.n == 1
Base.:+(a::Ints, b::Ints) = Ints(a.n + b.n)
Base.:-(a::Ints) = Ints(-a.n)
Base.:*(a::Ints, b::Ints) = Ints(a.n * b.n)
Base.:*(c::Int, a::Ints) = Ints(c * a.n)
Base.inv(a::Ints) = a                    # for the units 1 and -1
Base.broadcastable(a::Ints) = Ref(a)
OrbitAl.unionfind.isunit(a::Ints) = abs(a.n) == 1

@testset "Union-Find with Unit Pivots" begin
    # over a field, every nonzero coefficient is a unit
    @test isunit(2//1) && !isunit(0//1)

    e(i) = unitVec(Ints, i)
    parent = Dict{Int, SparseVec{Ints}}()
    # e_1 + 2 e_3 = 0: 2 is not a unit, so solve for e_1
    @test unite!(parent, e(1) + 2 * e(3), zero(e(1))) == 1
    @test parent[1] == -2 * e(3)
    # 2 e_4 = 0 cannot be solved
    @test unite!(parent, 2 * e(4), zero(e(1))) == -1
    @test !haskey(parent, 4)
    # e_3 = 3 e_2 + e_5: solved for e_5, the last position with a unit coefficient
    @test unite!(parent, e(3), 3 * e(2) + e(5)) == 5
    @test find(parent, e(1)) == -2 * e(3)
    @test find(parent, e(5)) == e(3) - 3 * e(2)
    # a relation that follows from the earlier ones
    @test unite!(parent, e(1), -2 * e(3)) == 0
    @test find(parent, e(1) + 2 * e(3)) == zero(e(1))
end

using OrbitAl.linear

@testset "Spinning" begin
    # companion matrix of x^5 + x^4 + x^3 + x^2 + x + 1, acting on row vectors
    A = Rational{Int}[0 1 0 0 0; 0 0 1 0 0; 0 0 0 1 0; 0 0 0 0 1; -1 -1 -1 -1 -1]
    list = spinning([A], Rational{Int}[0 0 1 0 0], onRight)
    @test vcat(list...) == Rational{Int}[0 0 1 0 0; 0 0 0 1 0; 0 0 0 0 1; -1 -1 -1 -1 -1; 1 0 0 0 0]
    @test length(spinning([A], Rational{Int}[1 1 0 1 1], onRight)) == 2
    @test length(spinning([A], Rational{Int}[1 0 1 0 1], onRight)) == 1

    # companion matrix of x^20 - 1: e_1 + e_2 spans a subspace of dimension 19
    n = 20
    C = zeros(Rational{Int}, n, n)
    for i in 1:n-1
        C[i, i+1] = 1
    end
    C[n, 1] = 1
    x = zeros(Rational{Int}, 1, n); x[1] = x[2] = 1
    @test length(spinning([C], x, onRight)) == 19

    # spinning with images: the same basis, and the images express the action
    acts(res, aaa) = all(onRight(res.list[j], a) ==
                         sum(c * res.list[l] for (l, c) in zip(res.images[k][j].poss, res.images[k][j].vals))
                         for (k, a) in enumerate(aaa) for j in eachindex(res.list))
    for v in (Rational{Int}[0 0 1 0 0], Rational{Int}[1 1 0 1 1],
              Rational{Int}[1 0 1 0 1], Rational{Int}[0 0 0 0 0])   # 0: empty
        res = spinning_with_images([A], v, onRight)
        @test res.list == spinning([A], v, onRight)
        @test acts(res, [A])
    end
    res = spinning_with_images([A], Rational{Int}[1 1 0 1 1], onRight)
    @test res.images[1] == [SparseVec(2 => 1//1), SparseVec(1 => -1//1, 2 => -1//1)]
    for _ in 1:10
        B = [Rational{Int}.(rand(-1:1, 8, 8)) for _ in 1:2]
        x = Rational{Int}.(rand(-1:1, 1, 8))
        res = spinning_with_images(B, x, onRight)
        @test res.list == spinning(B, x, onRight) && acts(res, B)
    end

    # integer vectors: computed with over the rationals, returned as they are
    Ai = Int[0 1 0 0 0; 0 0 1 0 0; 0 0 0 1 0; 0 0 0 0 1; -1 -1 -1 -1 -1]
    for v in ([0 0 2 0 0], [1 1 0 1 1], [3 0 3 0 3])
        @test spinning([Ai], v, onRight) == spinning([A], Rational{Int}.(v), onRight)
        res = spinning_with_images([Ai], v, onRight)
        @test eltype(res.list[1]) == Int && res.images == spinning_with_images([A], Rational{Int}.(v), onRight).images
    end
    @test left_nullspace([2 4; 1 2]) == [Rational{Int}[-1//2 1]]

    # inverse: Gauss-Jordan by linear Union-Find with witnesses
    Id(n) = [i == j ? 1 : 0 for i in 1:n, j in 1:n]
    rng = Random.MersenneTwister(7)     # leaves the global seed alone
    for n in [1, 2, 5, 12]
        A = Rational{BigInt}.(rand(rng, -3:3, n, n))
        while length(left_nullspace(A)) > 0
            A = Rational{BigInt}.(rand(rng, -3:3, n, n))
        end
        B = inverse(A)
        @test A * B == Id(n) && B * A == Id(n)
    end
    Z7 = OrbitAl.modn.Zn{7}
    @test inverse(Z7[1 2; 3 4]) * Z7[1 2; 3 4] == Id(2)
    @test inverse(zeros(Int, 0, 0)) == zeros(Rational{Int}, 0, 0)
    @test_throws ArgumentError inverse([1 2 3; 4 5 6; 7 8 9])
    @test_throws ArgumentError inverse([1 2 3])
end

using OrbitAl.coxeter, OrbitAl.hecke

@testset "Hecke Algebras" begin
    let W = CoxeterGp("B", 3), len(w) = coxeterLength(W, w)   # right descents
        @test all(OrbitAl.hecke.isRightDescent(W, w, s) ==
                  (len(w * W.gens[s]) < len(w)) for w in elements(W), s in 1:3)
    end
    for q in (2//1, 1//1, -1//1, 1//3)
        H = HeckeAlg(CoxeterGp(cartanMat("A", 2)), q)
        T1, T2, T0 = Tw(H, 1), Tw(H, 2), one(H)
        @test T1 * T1 == (q - 1) * T1 + q * T0              # quadratic relation
        @test T1 * T2 * T1 == T2 * T1 * T2 == Tw(H, 1, 2, 1)    # braid relation
        @test (T1 - q * T0) * (T1 + T0) == zero(H) == zero(T1)
        @test isone(T0) && iszero(T1 - T1) && T1 + T2 == T2 + T1
        @test inv(T1) == (1 / q) * T1 - (1 - 1 / q) * T0
        @test !isunit(T1 + T0) && isunit(T1 * T2) && isunit(3 * T0)
        @test !isunit(T1 + 5 * T0)        # a unit, but not a monomial
        h = 3 * Tw(H, 1, 2)
        @test inv(h) * h == T0 == h * inv(h)
    end
    H = HeckeAlg(CoxeterGp(cartanMat("A", 2)), 0//1)     # q = 0: T_s is no unit
    @test !isunit(Tw(H, 1)) && isunit(2 * one(H)) && Tw(H, 1) * Tw(H, 1) == -Tw(H, 1)
    @test_throws ErrorException inv(Tw(H, 1))
    H = HeckeAlg(CoxeterGp(cartanMat("B", 3)), 2//1)
    w = Tw(H, 1, 2, 3, 2, 1, 2, 3, 2, 3)                    # the longest element
    @test inv(w) * w == one(H) == w * inv(w)
    @test (Tw(H, 1) * Tw(H, 2)) * Tw(H, 3) == Tw(H, 1) * (Tw(H, 2) * Tw(H, 3))
    @test sprint(show, Tw(H, 1) - 2 * one(H)) == "-2 + T1"
    G = HeckeAlg(CoxeterGp(cartanMat("A", 2)), 2//1)
    @test_throws ErrorException Tw(H, 1) + Tw(G, 1)
    @test Tw(H, 1) != Tw(G, 1)

    # linear Union-Find over H(A_2), solving for unit coefficients only
    H = HeckeAlg(CoxeterGp(cartanMat("A", 2)), 2//1)
    T1, T2, T0 = Tw(H, 1), Tw(H, 2), one(H)
    e(i) = unitVec(H, i)
    parent = Dict{Int, SparseVec{HElt{Rational{Int}}}}()
    @test unite!(parent, T1 * e(1), e(3)) == 3              # e_3 = T_1 e_1
    @test unite!(parent, (T1 + T0) * e(2), zero(e(1))) == -1    # T_1 + 1 is no unit
    @test unite!(parent, (T1 + T0) * e(2) + T2 * e(4), e(1)) == 4
    @test find(parent, e(4)) == inv(T2) * (e(1) - (T1 + T0) * e(2))
    @test find(parent, T2 * e(3)) == (T2 * T1) * e(1)
    @test unite!(parent, T2 * e(4) + (T1 + T0) * e(2), e(1)) == 0
end

@testset "Coxeter Presentations" begin
    for (series, n) in [("A", 3), ("B", 3), ("C", 3), ("D", 4), ("F", 4)]
        G = OrbitAl.coxeter.coxeterPresentation(series, n)
        @test coset_table(G, Vector{Int}[]).active == sizeOfGroup(CoxeterGp(cartanMat(series, n)))
        @test coxeterMat(series, n) == transpose(coxeterMat(series, n))
        @test CoxeterGp(series, n).gens == CoxeterGp(cartanMat(series, n)).gens
    end
    @test coxeterMat("B", 2) == [1 4; 4 1] && coxeterMat("F", 4)[3, 4] == 4
    for (series, n, m) in [("H", 3, ()), ("I", 2, (7,)), ("I", 2, (8,))]
        G = OrbitAl.coxeter.coxeterPresentation(series, n, m...)
        @test coset_table(G, Vector{Int}[]).active == sizeOfGroup(CoxeterGp(series, n, m...))
    end
end

@testset "Non-crystallographic Types" begin
    using OrbitAl.coxeter, OrbitAl.cyclotomics
    tau = -(E(5)^2 + E(5)^3)
    @test cartanMat("H", 3) == [2 -tau 0; -tau 2 -1; 0 -1 2]
    @test cartanMat("H", 2) == cartanMat("I", 2, 5)                  # H2 = I2(5), as in CHEVIE
    @test coxeterMat("H", 4) == [1 5 2 2; 5 1 3 2; 2 3 1 3; 2 2 3 1]
    # order, positive roots, Coxeter number, classes; the degrees 2, 6, 10 and 2, 12, 20, 30
    for (n, size, N, h, k, degs) in [(3, 120, 15, 10, 10, [2, 6, 10]), (4, 14400, 60, 30, 34, [2, 12, 20, 30])]
        W = CoxeterGp("H", n)
        @test (sizeOfGroup(W), W.data[:N], coxeterNumber(W)) == (size, N, h)
        @test length(coxeterConjugacyClasses(W; progress = false)) == k
        @test poincareByChain(W) == reduce(conv, qint.(degs))
    end
    for m in 2:13
        W = CoxeterGp("I", 2, m)
        @test (sizeOfGroup(W), W.data[:N], coxeterNumber(W)) == (2m, m, m)
        @test coxeterMat("I", 2, m) == [1 m; m 1]
        @test length(coxeterConjugacyClasses(W; progress = false)) == (isodd(m) ? (m + 3) ÷ 2 : (m + 6) ÷ 2)
    end
    @test cartanMat("I", 2, 3) == cartanMat("A", 2) && cartanMat("I", 2, 4) == cartanMat("C", 2)
    @test cartanMat("I", 2, 6) == [2 -1; -3 2]
    for args in [("I", 2), ("I", 3, 5), ("I", 2, 1), ("H", 1), ("H", 5)]
        @test_throws ArgumentError cartanMat(args...)
    end
    @test_throws ArgumentError coxeterMat([2 -1; -4 2])     # affine A1: s_1 s_2 of infinite order
end

@testset "Parabolic complements" begin
    using OrbitAl.coxeter, OrbitAl.permgroup
    # N_W(W_J) = W_J ⋊ N_J, for one J in each shape: the generators
    # stabilize J, the ears are involutions, and the orders multiply,
    # against `normalizer`
    for (series, n) in [("A", 3), ("B", 3), ("D", 4), ("F", 4)]
        W = CoxeterGp(series, n)
        for J in first.(shapes(W))
            c = parabolicComplement(W, J)
            gens = collect(union(c.ears, c.eyes))
            @test all(g -> sort([j^g for j in J]) == J, gens)
            @test all(x -> isidentity(x * x), c.ears)
            WJ = PermGp(W.gens[J], W.one)
            @test size(WJ) * size(PermGp(gens, W.one)) ==
                  size(normalizer(W, WJ))
        end
    end
    # eyes: in D4 only for the shape of type A2, one eye and no ears
    W = CoxeterGp("D", 4)
    eyed(W) = [J for J in first.(shapes(W))
               if !isempty(parabolicComplement(W, J).eyes)]
    @test eyed(W) == [[1, 3]]
    c = parabolicComplement(W, [1, 3])
    @test isempty(c.ears) && order(only(c.eyes)) == 2
    @test length(eyed(CoxeterGp("E", 6))) == 1
end

@testset "Coxeter Series and Ranks" begin
    using OrbitAl.coxeter
    for (series, n) in [("E", 9), ("G", 2), ("H", 5), ("C", 1), ("D", 1), ("Z", 4), ("a", 3), ("F", 5)]
        @test_throws ArgumentError cartanMat(series, n)
    end
    @test [size(CoxeterGp(s, n)) for (s, n) in [("F", 4), ("D", 3), ("E", 5)]] == [1152, 24, 1920]
    @test [size(CoxeterGp(s, n)) for (s, n) in [("A", 0), ("B", 1), ("D", 2)]] == [1, 2, 4]
    @test cartanMat("B", 1) == cartanMat("A", 1) && cartanMat("D", 2) == [2 0; 0 2]
    A0 = CoxeterGp("A", 0)
    @test poincareByChain(A0) == [1] && coxeterNumber(A0) == 1
    W = CoxeterGp("A", 3)
    @test shape(W, [1]) == [[1], [2], [3]] && shape(Perm([2, 3, 1])) == [3]   # one function
end

@testset "Weak Order" begin
    using OrbitAl.coxeter
    W = CoxeterGp(cartanMat("A", 2))
    w0 = longestElt(W, [1, 2])
    o = prefixes_with_edges(W, w0)
    @test Set(o.list) == Set(prefixes(W, w0)) && length(o.list) == 6
    W4 = CoxeterGp("B", 4)                   # all of W lies below w0
    @test sort(prefixes(W4, longestElt(W4, 1:4))) == elements(W4)
    # the Hasse diagram of the weak order on S3: a hexagon, each edge one step down
    @test length(o.edges) == 6
    @test all(coxeterLength(W, o.list[i]) == coxeterLength(W, o.list[j]) + 1 for (i, j) in o.edges)
end

@testset "Weak Order Meets" begin
    using OrbitAl.coxeter, OrbitAl.involution
    isSuffix(W, t, x) = coxeterLength(W, x * t^-1) == coxeterLength(W, x) - coxeterLength(W, t)
    for (series, n, m...) in [("A", 3), ("B", 3), ("H", 3), ("I", 2, 5)]
        W = CoxeterGp(series, n, m...)
        els = elements(W)
        for x in els, y in els                            # lr is in the set and longest there
            z = leftRightMeet(W, x, y)
            P = [t for t in prefixes(W, y) if isSuffix(W, t, x)]
            @test z in P && coxeterLength(W, z) == maximum(coxeterLength(W, t) for t in P)
        end
    end
    for (series, n) in [("A", 4), ("B", 4), ("D", 4), ("F", 4), ("H", 3)]
        W = CoxeterGp(series, n)
        for w in elements(W)                              # against all involution prefixes
            u = longestInvolutionPrefix(W, w)
            I = [t for t in prefixes(W, w) if isone(t * t)]
            l = maximum(coxeterLength(W, t) for t in I)
            @test isone(u * u) && u in I && coxeterLength(W, u) == l
            @test count(t -> coxeterLength(W, t) == l, I) == 1
        end
    end
end

@testset "Cyclic Shifts" begin
    using OrbitAl.coxeter
    W = CoxeterGp("E", 6)
    for w in coxeterConjugacyClasses(W; progress = false)    # minimal length
        C = cyclic_shifts(W, w)
        @test Set(C) == Set(OrbitAl.coxeter.minLenCons(W, w))
        @test allequal(coxeterLength(W, x) for x in C)
        o = cyclic_shifts_with_edges(W, w)
        @test o.list == C && all(any(o.list[j] == o.list[i]^g for g in W.gens) for (i, j) in o.edges)
    end
end

@testset "Involutions" begin
    using OrbitAl.coxeter, OrbitAl.involution
    for (series, n) in [("A", 4), ("B", 4), ("D", 4), ("F", 4)]
        W = CoxeterGp(series, n)
        invs = Set(x for x in elements(W) if isone(x * x))
        @test Set(involutions(W)) == invs
        C = involutionClasses(W)
        @test Set(C) == Set(c for c in conjClasses(W) if isone(c.elts[1]^2))
        @test sum(size, C) == length(invs)
    end
end

@testset "Poincaré Polynomials" begin
    a, b = [1, -2, 3], [4, 0, 5, 1]                  # conv against expansion
    @test conv(a, b) == [sum(a[i] * b[k-i+1] for i in eachindex(a)
                             if 1 <= k-i+1 <= length(b)) for k in 1:6]
    @test conv([1//2], [2, 4]) == [1, 2] && conv([1], Int[]) == Int[]
    for (series, n, degrees) in [("A", 4, [2, 3, 4, 5]), ("B", 4, [2, 4, 6, 8]), ("D", 4, [2, 4, 4, 6]),
                                 ("F", 4, [2, 6, 8, 12]), ("E", 6, [2, 5, 6, 8, 9, 12])]
        W = CoxeterGp(cartanMat(series, n))
        P = poincareByChain(W)
        @test P == foldl(conv, qint.(degrees))
        @test sum(P) == sizeOfGroup(W) && P == reverse(P)
        @test coxeterNumber(W) == maximum(degrees)
        J = 1:n-1
        @test conv(poincareByChain(CoxeterGp(cartanMat(series, n)[J, J])), lengthPoly(W, parabolicTransversal(W, J))) == P
    end
end

using OrbitAl.streets

@testset "Streets and Descent Algebras" begin
    # numbers of streets as in [Pf09, Table 1], and arrows of the quiver of
    # Sigma(W) as in [Pf09, Figure 6 and Tables 2-4] for A_3, A_5, B_6, D_6
    for (series, n, nrs, xi, sigma) in [("A", 3, 27, 8, 2), ("A", 5, 536, 36, 9),
                                        ("B", 4, 136, 30, 4), ("B", 6, 3720, 318, 28),
                                        ("D", 4, 123, 33, 5), ("D", 6, 3417, 418, 30),
                                        ("F", 4, 136, 28, 4), ("E", 6, 3347, 141, 19)]
        X = StreetSystem(CoxeterGp(cartanMat(series, n)))
        @test nrAlleys(X) == factorial(n) * sum(2^l // factorial(l) for l in 0:n)
        @test nrStreets(X) == nrs
        q = xiQuiver(X)
        @test q.ispath && sum(values(q.arrows)) == xi      # [Pf09, Conjecture 6.14]
        s = descentQuiver(X)
        @test s.dimrad == 2^n - nrShapes(X) && sum(values(s.arrows)) == sigma
    end
    X = StreetSystem(CoxeterGp(cartanMat("A", 3)))
    @test sort(length.(shapeReps(X))) == [0, 1, 2, 2, 3]

    # presentations: the numbers of relations [Pf09, Section 10], and the
    # dimension 2^n = #shapes + #paths - #relations
    for (series, n, nrel) in [("A", 4, 0), ("A", 5, 1), ("B", 5, 0), ("B", 6, 1),
                              ("D", 5, 0), ("D", 6, 3)]
        X = StreetSystem(CoxeterGp(cartanMat(series, n)))
        for mode in (:orthogonal, :streets)
            R = descentPresentation(X; arrows = mode)
            @test length(R.arrows) == sum(values(descentQuiver(X).arrows))
            @test sum(length, values(R.relations); init = 0) == nrel
            @test nrShapes(X) + sum(length, values(R.paths)) -
                  sum(values(R.allrelations); init = 0) == 2^n
        end
    end
    # the numbers of relations for Sigma(S_n), n = 6, 7, 8, as in [Bishop and
    # Pfeiffer, J. Algebra 383 (2013), Table 1]
    for (n, nrel) in [(6, 1), (7, 4), (8, 11)]
        R = descentPresentation(StreetSystem(CoxeterGp(cartanMat("A", n - 1))))
        @test sum(length, values(R.relations)) == nrel
    end
    # the canonical arrows give the relations of [Pf09, Table 4] with
    # coefficients +-1
    R = descentPresentation(StreetSystem(CoxeterGp(cartanMat("D", 6))))
    @test all(abs(c) == 1 for rs in values(R.relations) for r in rs for c in values(r))
    @test_throws ArgumentError descentPresentation(X; arrows = :other)
    # the relations are in reduced echelon form, also when a new vector
    # involves an earlier pivot below its own
    @test OrbitAl.streets.echelon([Dict(2 => 1), Dict(2 => 1, 3 => 1)]) ==
          [Dict(2 => 1), Dict(3 => 1)]
end

using OrbitAl.forests

@testset "Forests: the Descent Algebra of S_n" begin
    # the arrows as from the streets of A_(n-1), the dimension 2^(n-1) =
    # #vertices + #paths - #relations, and the numbers of minimal relations as
    # in [Bishop and Pfeiffer, J. Algebra 383 (2013), Table 1]
    nrel = Dict(6 => 1, 7 => 4, 8 => 11, 9 => 24, 10 => 48)
    for n in 1:10
        P = symmetricPresentation(n)
        n <= 7 && @test length(P.arrows) ==
            sum(values(descentQuiver(StreetSystem(CoxeterGp(cartanMat("A", n - 1)))).arrows); init = 0)
        @test length(P.vertices) + sum(length, values(P.paths); init = 0) -
              sum(values(P.allrelations); init = 0) == 2^(n - 1)
        @test sum(length, values(P.relations); init = 0) == get(nrel, n, 0)
    end
    # the arrows split a part into two distinct parts
    P = symmetricPresentation(4)
    @test sort([(a, P.vertices[s], P.vertices[t]) for (a, s, t) in P.arrows]) ==
          [((1, 2), [3, 1], [2, 1, 1]), ((1, 3), [4], [3, 1])]
    @test_throws ArgumentError symmetricPresentation(0)
end

using OrbitAl.vecenum

@testset "Vector Enumeration" begin
    # every relator acts as 0 on every active coset
    e(V, x) = SparseVec([x], [V.one])
    holds(V) = all(iszero(sum(c * knownact(V, e(V, x), word) for (c, word) in rel))
                   for x in active_cosets(V) for rel in V.relators)
    parabolic(series, n, J, q) = HeckeAlg(CoxeterGp(cartanMat(series, n)[J, J]), q)

    # A_3, J = {1, 2}: the table of Part 4, over Q and over H_J
    q = 2//1
    V = vector_enum(presentations.A3, q, [1, 2], [q, q])
    @test length(active_cosets(V)) == length(V.next) == 4 && holds(V)
    @test V.words == [Int[], [3], [3, 2], [3, 2, 1]]
    M = matrices(V)
    @test M[3] == Rational{Int}[0 1 0 0; 2 1 0 0; 0 0 2 0; 0 0 0 2]
    @test all(M[s]^2 == (q - 1) * M[s] + q * M[s]^0 for s in 1:3)
    @test M[1] * M[2] * M[1] == M[2] * M[1] * M[2] && M[1] * M[3] == M[3] * M[1]
    H = parabolic("A", 3, [1, 2], q)
    V = vector_enum(presentations.A3, q, [1, 2], [Tw(H, 1), Tw(H, 2)])
    @test length(active_cosets(V)) == length(V.next) == 4 && holds(V)
    @test V.next[1][1] == Tw(H, 1) * e(V, 1) && V.next[4][2] == Tw(H, 1) * e(V, 4)
    @test V.next[3][2] == 2 * e(V, 2) + e(V, 3)

    # Deodhar: |W : W_J| cosets, and no coincidences, over Q and over H_J
    for (series, n, J, index) in [("A", 4, [1, 3], 30), ("B", 3, [2, 3], 8), ("D", 4, [1, 2, 3], 8), ("F", 4, [2, 3, 4], 24)]
        genrel = OrbitAl.coxeter.coxeterPresentation(series, n)
        for q in (2//1, 1//1, -1//1, 1//3, 0//1)
            V = vector_enum(genrel, q, J, fill(q, length(J)))
            @test length(active_cosets(V)) == length(V.next) == index && holds(V) && isempty(V.pending)
        end
        q = 3//1
        H = parabolic(series, n, J, q)
        V = vector_enum(genrel, q, J, [Tw(H, k) for k in eachindex(J)])
        @test length(active_cosets(V)) == length(V.next) == index && holds(V)
    end

    # G(3,3,3), with H_J = H(A_2) and T_{t_2} = T_{t_1} T_{t_0} T_{t_1}^{-1}:
    # the hand-made table of Part 4
    G = presentations.G333
    H = HeckeAlg(CoxeterGp(cartanMat("A", 2)), q)
    t0, t1 = Tw(H, 1), Tw(H, 2)
    t2 = t1 * t0 * inv(t1)
    @test t2 * t1 == t1 * t0 == t0 * t2
    defs = [[4], [4, 1], [4, 2], [4, 3], [4, 2, 1], [4, 3, 1], [4, 2, 1, 4], [4, 3, 1, 4]]
    V = vector_enum(G, q, [1, 2, 3], [t0, t1, t2]; defs)
    @test length(active_cosets(V)) == length(V.next) == 9 && holds(V)
    x = [e(V, i) for i in active_cosets(V)]           # x[k] is x_{k-1}
    entry(i, s) = find(V.parent, V.next[active_cosets(V)[i + 1]][s])
    t0p, c = inv(t0), one(H)
    @test entry(2, 2) == ((q - 1) * c) * x[4] + ((1 - q) * c) * x[5] + x[7]
    @test entry(8, 2) == ((q - 1) * t2) * x[6] + (q * (q - 1) * (t2 * t0p)) * x[4] + t0 * x[9] +
                         ((1 - q) * (t0 * t2)) * x[5] + (q * (1 - q) * t1) * x[2]
    @test entry(8, 3) == (q * (q - 1) * c) * x[4] + ((q - 1) * t0) * x[6] + t1 * x[9] +
                         ((1 - q) * t1) * x[7] + (q * (1 - q) * (t1 * t0p)) * x[3]
    V = vector_enum(G, q, [1, 2, 3], [t0, t1, t2])
    @test length(active_cosets(V)) == 9 && holds(V)

    # signed letters (G24) are for the coset enumerator only; an incomplete table has no matrices
    @test_throws ArgumentError vector_enum(presentations.G24, q, [1], [q])
    # integer coefficients (inv(2) is a Float64), and letters beyond the generators
    @test_throws ArgumentError vector_enum(presentations.A2, 2, Int[], Int[])
    @test_throws ArgumentError vector_enum(presentations.A2, q, [3], [q])
    @test_throws ArgumentError vector_enum((gens = [1, 2],), q, Int[], Rational{Int}[];
                                           relators = [[(1//1, [3])]])
    V = VectorTable(q, OrbitAl.vecenum.heckeRelators(presentations.A2, q, q), 2)
    OrbitAl.vecenum.newcoset!(V, Int[])
    @test_throws ArgumentError matrices(V)

    # other algebras, by their relators: Temperley-Lieb TL_n(delta), e_i^2 = delta e_i,
    # e_i e_j e_i = e_i for |i - j| = 1, e_i e_j = e_j e_i otherwise
    function tl(n, d)
        rels = [[(1//1, [i, i]), (-d, [i])] for i in 1:n-1]
        for i in 1:n-1, j in 1:n-1
            abs(i - j) == 1 && push!(rels, [(1//1, [i, j, i]), (-1//1, [i])])
            abs(i - j) > 1 && i < j && push!(rels, [(1//1, [i, j]), (-1//1, [j, i])])
        end
        return rels
    end
    for d in (2//1, 1//1, 0//1)
        rels = tl(3, d)
        V = vector_enum((gens = [1, 2],), d, [1], [0//1]; relators = rels)
        @test length(active_cosets(V)) == 3 && holds(V) && isempty(V.pending)
        E = matrices(V)
        @test E[1]^2 == d * E[1] && E[1] * E[2] * E[1] == E[1] && E[2] * E[1] * E[2] == E[2]
        # the regular module: dim TL_3 = Catalan(3) = 5
        V = vector_enum((gens = [1, 2],), d, Int[], Rational{Int}[]; relators = rels)
        @test length(active_cosets(V)) == 5 && holds(V)
    end
    # TL_4 regular: Catalan(4) = 14; the nil-Coxeter algebra of A_2 (T_s^2 = 0): |W| = 6
    V = vector_enum((gens = [1, 2, 3],), 2//1, Int[], Rational{Int}[]; relators = tl(4, 2//1))
    @test length(active_cosets(V)) == 14 && holds(V)
    nil = [[(1//1, [1, 1])], [(1//1, [2, 2])], [(1//1, [1, 2, 1]), (-1//1, [2, 1, 2])]]
    V = vector_enum((gens = [1, 2],), 0//1, Int[], Rational{Int}[]; relators = nil)
    @test length(active_cosets(V)) == 6 && holds(V)
    @test_throws ArgumentError vector_enum((gens = [1, 2],), 0//1, Int[], Rational{Int}[];
                                           relators = [[(1//1, [1, -2])]])

    # module relators, at x_1 only
    x1(V) = find(V.parent, e(V, 1))
    holds1(V) = all(iszero(sum(c * knownact(V, x1(V), word) for (_, c, word) in rel)) for rel in V.modrels)
    # TL_3, x_1 e_1 = 0 and x_1 e_2 e_1 = x_1 e_2: then x_1 e_2 = (x_1 e_2) e_1 = 0 unless delta = 1
    m = [[(1//1, [2, 1]), (-1//1, [2])]]
    V = vector_enum((gens = [1, 2],), 2//1, [1], [0//1]; relators = tl(3, 2//1), modrels = m)
    @test active_cosets(V) == [1] && holds(V) && holds1(V) && all(iszero, matrices(V))
    V = vector_enum((gens = [1, 2],), 1//1, [1], [0//1]; relators = tl(3, 1//1), modrels = m)
    @test length(active_cosets(V)) == 2 && holds(V) && holds1(V)
    # x_1.t = q x_1 as module relators instead of Jcoef: the same table
    q = 2//1
    V = vector_enum(presentations.A3, q, [1, 2], [q, q])
    W = vector_enum(presentations.A3, q, Int[], Rational{Int}[];
                    modrels = [[(1//1, [t]), (-q, Int[])] for t in [1, 2]])
    @test length(active_cosets(W)) == 4 && holds(W) && holds1(W) && matrices(W) == matrices(V)
    # x_1 = 0: the zero module
    V = vector_enum((gens = [1, 2],), 2//1, Int[], Rational{Int}[]; relators = tl(3, 2//1),
                    modrels = [[(1//1, Int[])]])
    @test isempty(active_cosets(V))
    @test_throws ArgumentError vector_enum(presentations.A3, q, Int[], Rational{Int}[];
                                           modrels = [[(1//1, [-1])]])

    # group algebras, with the relation variants from invr: the permutation module on the
    # cosets of sbgp, with exactly the index defined (without variants: 61 for G7, 1011 for M12)
    for (G, index) in [(presentations.G7, 48), (presentations.G24, 42), (presentations.M12, 144)]
        rels = [[(1//1, l), (-1//1, r)] for (l, r) in G.rels]     # signed letters
        mods = [[(1//1, w), (-1//1, Int[])] for w in G.sbgp]
        V = vector_enum(G, 1//1, Int[], Rational{Int}[]; relators = rels, modrels = mods,
                        invr = G.invr)
        @test length(active_cosets(V)) == index == coset_table(G, G.sbgp).active && holds(V)
        index < 100 && @test length(V.next) == index
        M = matrices(V)
        @test all(M[s] * M[G.invr[s]] == M[s]^0 for s in G.gens)
    end
    # the Hecke algebra with q = 1 is the group algebra: the variants of the braid relations
    V = vector_enum(presentations.A3, 1//1, [1, 2], [1//1, 1//1]; invr = [1, 2, 3])
    @test length(active_cosets(V)) == length(V.next) == 4 && holds(V)
    # invr must be an involution on the generators, and -t needs an inverse
    @test_throws ArgumentError vector_enum(presentations.A3, q, Int[], Rational{Int}[];
                                           invr = [2, 3, 1])
    @test_throws ArgumentError vector_enum(presentations.A3, q, Int[], Rational{Int}[];
                                           modrels = [[(1//1, [-1])]], invr = [0, 2, 3])
    # for q != 1 the T_s are not involutions: invr would collapse the module
    @test_throws ArgumentError vector_enum(presentations.A3, 2//1, Int[], Rational{Int}[];
                                           invr = [1, 2, 3])
    # defs: nonempty words in the generators, -t translated by invr
    @test_throws ArgumentError vector_enum(presentations.A3, q, Int[], Rational{Int}[];
                                           defs = [Int[]])
    @test_throws ArgumentError vector_enum(presentations.A3, q, Int[], Rational{Int}[];
                                           defs = [[4]])
    V = vector_enum(presentations.A3, 1//1, Int[], Rational{Int}[]; invr = [1, 2, 3],
                    defs = [[-2]])
    @test V.words[2] == [2] && length(active_cosets(V)) == 24
    # several module generators (ngens): S3 = <a, b>, b^-1 = 3
    s3 = [[(1//1, [2, 2, 2]), (-1//1, Int[])],
          [(1//1, [1, 2, 1, 2]), (-1//1, Int[])]]
    s3enum(mods, m) = vector_enum((gens = [1, 2, 3],), 1//1, Int[],
        Rational{Int}[]; relators = s3, modrels = mods, invr = [1, 3, 2],
        ngens = m)
    # the free module of rank 2, and two permutation modules on 3 points
    # with their fixed vectors identified (VE's s3b)
    @test length(active_cosets(s3enum([], 2))) == 12
    fix(j) = [(j, 1//1, [1]), (j, -1//1, Int[])]
    sum3(j, c) = [(j, c, w) for w in [Int[], [2], [2, 2]]]
    V = s3enum([fix(1), fix(2), [sum3(1, 1//1); sum3(2, -1//1)]], 2)
    a, b, _ = matrices(V)
    @test length(active_cosets(V)) == 5 == length(V.next) &&
          a^2 == b^3 == (a * b)^2 == one(a)
    # pairs (c, w) are terms at x_1; x_3 = x_1 + x_2 adds nothing
    V = s3enum([fix(1), fix(2), fix(3),
                [(1//1, Int[]), (2, 1//1, Int[]), (3, -1//1, Int[])]], 3)
    @test length(active_cosets(V)) == 6
    @test_throws ArgumentError s3enum([], 0)
    @test_throws ArgumentError s3enum([[(3, 1//1, Int[])]], 2)
    @test_throws ArgumentError vector_enum(presentations.A3, q, [1], [q];
                                           ngens = 2)
    # a relator a l - a r gives no variants unless a is a unit
    @test OrbitAl.vecenum.variantsRelators([[(0//1, [1]), (0//1, [2])]], [1, 2], 1//1) ==
          [[(0//1, [1]), (0//1, [2])], [(1//1, [1, 1]), (-1//1, Int[])],
           [(1//1, [2, 2]), (-1//1, Int[])]]

    # Funar's algebra K_n over GF(p): s_i^3 = 1, braid relations, far commutation and
    # c(x, y) = yx^2y + xy^2x + x^2yx + xyx^2 + x^2y^2 + y^2x^2 + x + y at (s_i, s_{i+1});
    # t_i = s_i^-1 by invr.  A task with several unknown entries waits until all but one
    # are known: none is left waiting at the end
    function funar(F, n)
        o, m = one(F), n - 1
        rels = [[(o, [i, i, i]), (-o, Int[])] for i in 1:m]
        for x in 1:m-1
            y = x + 1
            push!(rels, [(o, [x, y, x]), (-o, [y, x, y])])
            push!(rels, [(o, w) for w in ([y, x, x, y], [x, y, y, x], [x, x, y, x],
                                          [x, y, x, x], [x, x, y, y], [y, y, x, x], [x], [y])])
        end
        append!(rels, [[(o, [i, j]), (-o, [j, i])] for i in 1:m for j in i+2:m])
        return vector_enum((gens = 1:2m,), o, Int[], F[]; relators = rels,
                           invr = [m+1:2m; 1:m])
    end
    for (p, n, dim) in [(2, 3, 21), (5, 4, 183)]
        V = funar(OrbitAl.modn.Zn{p}, n)
        @test length(active_cosets(V)) == dim && holds(V)
        @test isempty(V.watch) && isempty(V.waiting) && isempty(V.pending)
    end
end

using OrbitAl.modn

@testset "Modular Arithmetic" begin
    F = Zn{7}
    a, b = F(3), F(-2)
    @test b == F(5) && b.val == 5 && modulus(a) == modulus(F) == 7
    @test a + b == F(1) && a - b == F(5) && -a == F(4) && a * b == F(1)
    @test inv(a) == F(5) && a / b == F(2) && a^6 == one(F) && a^-1 == inv(a)
    @test iszero(zero(a)) && isone(one(a)) && a + 2 == F(5)     # promotion of Int
    @test hash(F(10)) == hash(F(3)) && F(10) == F(3)
    @test a == 3 && a == 10 && !isequal(a, 3) && !isequal(3, a)  # as hash
    @test isequal(a, F(10)) && length(Set(Any[a, 3, 10, F(10)])) == 3
    @test_throws DivideError inv(zero(F))
    @test_throws ArgumentError Zn{1}(0)
    @test sprint(show, a) == "3 mod 7"
    @test sprint(show, [a b]) == "Zn{7}[3 5]"                       # the bare residues in a Matrix{Zn{7}}
    @test sprint(show, a; context = :typeinfo => Zn{5}) == "3 mod 7"
    @test isunit(a) && !isunit(zero(F))

    # a composite modulus: Z/6Z, with units 1 and 5
    R = Zn{6}
    @test inv(R(5)) == R(5)                      # Fermat would give 5^4 = 1
    @test_throws DomainError inv(R(2))
    @test [isunit(R(x)) for x in 0:5] == [false, true, false, false, false, true]
    parent = Dict{Int, SparseVec{R}}()
    f(i) = unitVec(R, i)
    @test unite!(parent, 2 * f(1) + 3 * f(2), zero(f(1))) == -1    # no unit coefficient
    @test unite!(parent, 2 * f(1) + 5 * f(2), zero(f(1))) == 2     # solved for e_2
    @test find(parent, f(2)) == 2 * f(1)                           # e_2 = -5^-1 2 e_1 = 2 e_1
    @test Zn{2^61 - 1}(2^60) * Zn{2^61 - 1}(4) == Zn{2^61 - 1}(2)  # 2^62 = 2 * 2^61, via Int128

    # the number theory, against brute force
    M = OrbitAl.modn
    for n in 1:200
        units = [k for k in 1:n if gcd(k, n) == 1]
        reached = orbitl(M.unitGens(n), 1 % n, (x, g) -> mod(x * g, n))
        @test length(reached) == length(units) == M.totient(n)
        @test M.mobius(n) == (any(n % d^2 == 0 for d in 2:n) ? 0 :
                              (-1)^length(M.primePowers(n)))
        s, m = M.squarePart(-n)
        @test s^2 * m == -n && M.mobius(abs(m)) != 0
    end
    @test [M.primitiveRoot(p) for p in (2, 3, 5, 7, 23)] == [1, 2, 2, 3, 5]

    # both branches of the multiply, at the widest modulus each takes: below
    # 2^31 in Int64, above it in Int128
    W = Zn{2^31 - 1}
    @test W(2^31 - 2) * W(2^31 - 2) == W(1)                        # (-1)^2, the product near 2^62
    @test W(2^20) * W(2^20) == W(mod(2^40, 2^31 - 1))
    V = Zn{2^31}
    @test V(2^31 - 1) * V(2^31 - 1) == V(1)                        # the first modulus taking Int128

    # coefficients of sparse vectors, linear Union-Find, spinning
    e(i) = unitVec(F, i)
    parent = Dict{Int, SparseVec{F}}()
    @test unite!(parent, 3 * e(2), e(1)) == 2 && find(parent, e(2)) == 5 * e(1)
    E = [Int(i == j) for i in 1:4, j in 1:4]
    pm = [F.(E[Perm(g).list, :]) for g in [[2, 1, 3, 4], [1, 3, 2, 4], [1, 2, 4, 3]]]
    @test [length(spinning(pm, F.(v), onRight)) for v in ([1 0 0 0], [1 1 1 1], [1 -1 0 0])] == [4, 1, 3]
    # mod 2, the vector (1 1 1 1) lies in the 3-dimensional submodule spanned by (1 -1 0 0)
    G = Zn{2}
    pm2 = [G.(E[Perm(g).list, :]) for g in [[2, 1, 3, 4], [1, 3, 2, 4], [1, 2, 4, 3]]]
    w = spinning(pm2, G.([1 1 0 0]), onRight)
    parent = Dict{Int, SparseVec{G}}()
    foreach(v -> unite!(parent, SparseVec(v), zero(SparseVec{G})), w)
    @test length(w) == 3 && unite!(parent, SparseVec(G.([1 1 1 1])), zero(SparseVec{G})) == 0
end

using OrbitAl.cyclotomics
@testset "Cyclotomic Numbers" begin
    # the Zumbroich basis has phi(n) elements, as GAP's ZumbroichBase(n, 1)
    totient(n) = count(k -> Base.gcd(k, n) == 1, 1:n)
    @test all(length(zumbroichBase(n)) == totient(n) for n in 1:200)
    @test zumbroichBase(45) == [1, 2, 3, 6, 7, 8, 11, 12, 16, 17, 19, 21, 24,
                                26, 28, 29, 33, 34, 37, 38, 39, 42, 43, 44]

    # values as GAP 4.15.1 prints them
    gap(x) = sprint(show, x)
    @test gap(E(9)) == "-E(9)^4-E(9)^7"
    @test gap(E(12)) == "-E(12)^7"
    @test gap(E(3) * E(4)) == "E(12)^7"
    @test gap(E(45) + E(45)^5) == "E(45)+E(45)^2+E(45)^8+E(45)^11+E(45)^17+E(45)^26+E(45)^29+E(45)^38+E(45)^44"
    @test gap(inv(E(5) + 2)) == "-8/11*E(5)-4/11*E(5)^2-6/11*E(5)^3-5/11*E(5)^4"
    @test gap((E(3) - E(4)) / (1 + E(5))) == "-E(60)^7-E(60)^11-E(60)^31-E(60)^32-E(60)^47-E(60)^56"
    @test gap(galois(E(9) + E(9)^2, 3)) == "-2*E(3)+E(3)^2"       # not a field map

    # rationals are the cyclotomics of conductor 1
    @test E(3) + E(3)^2 == -1
    @test sum(E(7)^k for k in 1:6) == -1
    @test (E(8) + E(8)^3)^2 == -2
    @test E(4)^2 == -1 && conductor(E(4)^2) == 1
    @test hash(E(4)^2) == hash(Cyc(-1)) == hash(-1)
    @test length(Set([Cyc(2), 2, 2//1])) == 1                   # hash agrees with ==
    @test length(Set([E(5), E(5)^6, Cyc{Rational{Int}}(E(5))])) == 1
    @test Cyc(3) / 6 == Cyc(1//2)

    # back to plain numbers
    @test isrational(E(4)^2) && !isrational(E(4)) && isrational(zero(E(3))) && isrational(7)
    @test Integer(E(4)^2) === -1 && Int(E(3) + E(3)^2) === -1 && Integer(zero(E(5))) === 0
    @test Rational(ER(9) / 2) === 3//2 && Rational(Cyc(2)) === 2//1
    @test BigInt(ER(16)) == 4 && BigInt(ER(16)) isa BigInt
    @test Rational{BigInt}(Cyc(1//3)) isa Rational{BigInt}
    @test Integer(Cyc(6//2)) === 3
    @test_throws InexactError Int(E(4))
    @test_throws InexactError Rational(ER(2))
    @test_throws InexactError Integer(Cyc(1//2))

    # field laws, on a few cyclotomics of different conductors
    xs = [E(3), E(4) - 2, E(5) + E(5)^4, E(8) - E(3)^2, Cyc(2//3) * E(9) + 1,
          E(7) + E(7)^2 + E(7)^4, E(12)^5 - E(15)]
    for x in xs, y in xs
        @test x + y == y + x
        @test x * y == y * x
        @test mod(conductor(x * y), 4) != 2
        for z in xs[1:3]
            @test (x + y) * z == x * z + y * z
            @test (x * y) * z == x * (y * z)
        end
    end
    for x in xs
        @test isone(x * inv(x))
        @test conj(conj(x)) == x
        for y in xs
            n = lcm(conductor(x), conductor(y))   # k must be prime to both
            for k in 1:n
                Base.gcd(k, n) == 1 || continue
                @test galois(x * y, k) == galois(x, k) * galois(y, k)
                @test galois(x + y, k) == galois(x, k) + galois(y, k)
            end
        end
    end

    # the coefficients in a larger field
    @test coefficients(E(4), 8) == [0, 0, 1, 0, 0, 0, 0, 0]
    @test coefficients(Cyc(1), 3) == [0, -1, -1]
    @test_throws ArgumentError coefficients(E(4), 6)

    # square roots, as GAP's ER
    @test gap(ER(5)) == "E(5)-E(5)^2-E(5)^3+E(5)^4"
    @test gap(ER(-3)) == "E(3)-E(3)^2"
    @test gap(ER(12)) == "-2*E(12)^7+2*E(12)^11"
    @test gap(ER(-5//12)) == "1/6*E(15)+1/6*E(15)^2+1/6*E(15)^4-1/6*E(15)^7+1/6*E(15)^8-1/6*E(15)^11-1/6*E(15)^13-1/6*E(15)^14"
    @test ER(0) == 0 && ER(9) == 3 && ER(-1) == E(4) && ER(2) == E(8) - E(8)^3
    @test all(ER(n)^2 == n for n in -60:60)
    @test all(ER(r)^2 == r for r in [1//2, 3//4, -5//12, 7//18, -9//50])
    @test all(EI(n) == E(4) * ER(n) && EI(n)^2 == -n for n in [-30:30; [1//2, -3//4, 5//12]])
    @test all(EI(n) == ER(-n) for n in 1:30)
    @test gap(EB(7)) == "E(7)+E(7)^2+E(7)^4" && EB(9) == 1 && EB(1) == 0
    @test all(2 * EB(n) + 1 == (mod(n, 4) == 1 ? ER(n) : EI(n)) for n in 1:2:99)
    @test_throws ArgumentError EB(4)
    @test_throws ArgumentError EB(-3)

    # the other ATLAS irrationalities, as GAP's EC, ..., EH
    @test gap.([EC(7), ED(13), EE(11), EF(7), EG(29), EH(17)]) ==
        ["E(7)+E(7)^6", "E(13)+E(13)^3+E(13)^9", "E(11)+E(11)^10", "E(7)",
         "E(29)+E(29)^12+E(29)^17+E(29)^28", "E(17)+E(17)^16"]
    # for a prime p = 1 mod k, the k Galois conjugates of the period sum to -1
    for (f, k) in [(EB, 2), (EC, 3), (ED, 4), (EE, 5), (EF, 6), (EG, 7), (EH, 8)],
            p in [29, 37, 41, 43, 61, 71, 73, 97, 113, 127]
        mod(p, k) == 1 || continue
        g = first(a for a in 2:p-1 if all(powermod(a, d, p) != 1 for d in 1:p-2))   # a primitive root
        @test sum(galois(f(p), powermod(g, i, p)) for i in 0:k-1) == -1
        @test length(f(p).exps) == (p - 1) ÷ k
    end
    @test EC(1) == 0 && EH(1) == 0
    @test_throws ArgumentError EC(4)                       # not a cyclotomic integer
    @test_throws ArgumentError EH(9)
    @test_throws ArgumentError ED(7)                       # 7 is not 1 mod 4
    @test all(conductor(ER(n)) == (mod(n, 4) == 1 ? abs(n) : 4abs(n)) for n in [-7, -3, -2, -1, 2, 3, 5, 6, 13, 21, -15])

    # Int coefficients do not wrap
    @test_throws OverflowError Cyc(typemax(Int)) * E(3) * E(3)^2 * 2
    @test_throws ArgumentError E(0)
    @test_throws DivideError inv(zero(E(3)))
end

##  the parent table of the Zumbroich basis, computed: position k+1 is E(n)^k,
##  inactive iff it is dead for some prime, with the parent of the first one
struct ZumbroichParent <: AbstractDict{Int, SparseVec{Int}}
    n::Int
end
deadprime(z::ZumbroichParent, k) = findfirst(((p, q, w),) -> OrbitAl.cyclotomics.isdead(k, p, q, w),
                                             OrbitAl.cyclotomics.pqw(z.n))
Base.haskey(z::ZumbroichParent, i::Int) = !isnothing(deadprime(z, i - 1))
function Base.getindex(z::ZumbroichParent, i::Int)
    p = OrbitAl.cyclotomics.pqw(z.n)[deadprime(z, i - 1)][1]
    ls = sort(collect(OrbitAl.cyclotomics.parent(z.n, i - 1, p)))
    return SparseVec(ls .+ 1, fill(-1, p - 1))
end

@testset "Cyclotomic Numbers: linear Union-Find" begin
    C = OrbitAl.cyclotomics
    for n in 1:200
        z = ZumbroichParent(n)
        # the active positions are the Zumbroich basis
        @test [k for k in 0:n-1 if !haskey(z, k + 1)] == zumbroichBase(n)
        # findroot is find on one root, find! is find on a dense vector
        @test all(0:n-1) do k
            v = OrbitAl.unionfind.find(z, SparseVec([k + 1], [1]))
            pos, ls = C.findroot(n, k)
            v.poss .- 1 == ls && all(==(pos ? 1 : -1), v.vals)
        end
        x = [mod(7k^2 + 3k, 11) - 5 for k in 0:n-1]
        v = OrbitAl.unionfind.find(z, SparseVec(x))
        @test C.find!(copy(x), n) == [v[i] for i in 1:n]
    end
    # inverses that overflow Rational{Int} are redone over Rational{BigInt}
    x = E(3) + 2E(25)^2 - Cyc(1//3) * E(75)^7 + 1
    @test x * inv(x) == 1
    @test eltype(inv(x).cofs) == Rational{BigInt}
end

using OrbitAl.chartab
@testset "Character Tables" begin
    # the characteristic polynomial mod p, against determinants by Laplace
    detmod(A, p) = size(A, 1) == 1 ? mod(A[1, 1], p) :
        mod(sum((-1)^(j+1) * A[1, j] * detmod(A[2:end, setdiff(1:size(A, 1), j)], p)
                for j in axes(A, 1)), p)
    let p = 13, I = OrbitAl.chartab.I
        for n in 1:5, _ in 1:20
            A = rand(0:p-1, n, n)
            rand(Bool) && (A[rand(1:n), :] .= 0)
            c = OrbitAl.chartab.charpoly_mod(A, p)
            @test length(c) == n + 1 &&
                all(OrbitAl.chartab.evalpoly_mod(c, x, p) == detmod(x * I(n) - A, p) for x in 0:p-1)
        end
    end

    # GAP's class names past z: 31 classes of order 2 in C_2^5
    let names = OrbitAl.chartab.gapClassNames([1; fill(2, 31)])
        @test names[[1, 2, 27, 28, 32]] == ["1a", "2a", "2z", "2aa", "2ae"]
    end

    sym(n) = PermGp([Perm(n, [[1, 2]]), Perm(n, [collect(1:n)])], Perm(n, Vector{Int}[]))
    groups = [sym(n) for n in 2:6]
    push!(groups, PermGp([Perm(5, [[1, 2, 3]]), Perm(5, [[1, 2, 3, 4, 5]])], Perm(5, Vector{Int}[])))
    push!(groups, PermGp([Perm(7, [collect(1:7)])], Perm(7, Vector{Int}[])))
    push!(groups, PermGp(OrbitAl.permgroups.m11, Perm(11, Vector{Int}[])))
    for G in groups
        t = charTable(G)
        X, h = t.irrs, t.lens
        N, r = sum(h), length(h)
        @test N == size(G)
        @test isidentity(t.reps[1]) && all(X[1, :] .== 1)
        @test sum(Int(X[i, 1])^2 for i in 1:r) == N
        @test issorted(Int.(X[:, 1]))
        # both orthogonality relations, exactly
        @test all(sum(h[k] * X[i, k] * conj(X[j, k]) for k in 1:r) == (i == j ? N : 0)
                  for i in 1:r, j in 1:r)
        @test all(sum(X[i, k] * conj(X[i, l]) for i in 1:r) == (k == l ? N ÷ h[k] : 0)
                  for k in 1:r, l in 1:r)
    end

    # Galois classes: C5 x C8 has 40 linear characters, in classes by the order
    # of the character, phi(d) of each order d | 40
    C = PermGp([Perm(13, [[1, 2, 3, 4, 5]]), Perm(13, [collect(6:13)])], Perm(13, Vector{Int}[]))
    t = charTable(C)
    @test sort(length.(galoisClasses(t))) == sort([count(k -> Base.gcd(k, d) == 1, 1:d) for d in 1:40 if 40 % d == 0])
    @test all(length(c) == 1 for c in galoisClasses(charTable(sym(6))))     # S6 is rational
    @test galoisClasses(charTable(groups[6])) == [[1], [2, 3], [4], [5]]     # A5
    @test rationalClasses(charTable(groups[6])) == [[1], [2], [3, 4], [5]]   # A5
    # rational classes: g ~ h iff <g> and <h> are conjugate; in an abelian
    # group these are the cyclic subgroups, phi(d) elements for each order d.
    # Brauer's permutation lemma: as many as Galois classes of characters.
    @test sort(length.(rationalClasses(t))) == sort(length.(galoisClasses(t)))
    for G in groups
        t = charTable(G)
        @test length(rationalClasses(t)) == length(galoisClasses(t))
        @test all(allequal(t.ords[c]) for c in rationalClasses(t))
        # j maps the class of g to that of g^j: the class sizes agree
        @test all(allequal(t.lens[c]) for c in rationalClasses(t))
    end

    # the degrees of S6 and M11
    @test sort(Int.(charTable(sym(6)).irrs[:, 1])) == [1, 1, 5, 5, 5, 5, 9, 9, 10, 10, 16]
    t = charTable(groups[end])
    @test Int.(t.irrs[:, 1]) == [1, 10, 10, 10, 11, 16, 16, 44, 45, 55]
    @test sort(t.ords) == [1, 2, 3, 4, 5, 6, 8, 8, 11, 11]

    # a SimsGp numbers its elements by its stabilizer chain: a bijection,
    # inverse to `element`, and the same classes as without the chain
    E, element, stabChain = OrbitAl.simsgroup.ChainIndex, OrbitAl.simsgroup.chainElement, OrbitAl.simsgroup.stabChain
    for G in groups
        Q = OrbitAl.simsgroup.SimsGp(G.gens, G.one)
        if !isnothing(stabChain(Q))
            idx = E(stabChain(Q), length(Q.one.list))
            N = Int(size(Q))
            @test [idx(element(idx, i, Q.one)) for i in 1:N] == 1:N
            @test length(Set(element(idx, i, Q.one) for i in 1:N)) == N
            @test OrbitAl.simsgroup.elements(idx, Q.one) == [element(idx, i, Q.one) for i in 1:N]
        end
        cls, class = OrbitAl.permgroup.elementClasses(Q)
        @test sort(sort.(cls)) == sort(sort.(first(OrbitAl.permgroup.elementClasses(G))))
        @test all(class[x] == k for (k, c) in enumerate(cls) for x in c)
        # the same table, up to the order of the classes
        t, u = charTable(G), charTable(Q)
        @test sort(t.lens) == sort(u.lens) && sort(t.ords) == sort(u.ords)
        @test sort([sort(string.(t.irrs[i, :])) for i in axes(t.irrs, 1)]) ==
              sort([sort(string.(u.irrs[i, :])) for i in axes(u.irrs, 1)])
    end
end

@testset "Symmetric Groups" begin
    using OrbitAl.charsym, OrbitAl.syt
    @test betaSet([4, 2, 1]) == [1, 3, 6]
    for n in 1:7
        t = charTableSymmetric(n)
        X, h = Int.(t.irrs), t.lens
        N, r = factorial(n), length(h)
        ps = partitions(n)
        @test sum(h) == N && t.ords == lcm.(ps) && shape.(t.reps) == ps
        @test X[1, :] == ones(Int, r) && X[:, 1] == hookFormula.(reverse(ps))
        @test all(X[i, c] == charValue(reverse(ps)[i], ps[c]) for i in 1:r, c in 1:r)
        @test all(sum(h[k] * X[i, k] * X[j, k] for k in 1:r) == (i == j ? N : 0) for i in 1:r, j in 1:r)
        @test all(sum(X[i, k] * X[i, l] for i in 1:r) == (k == l ? N ÷ h[k] : 0) for k in 1:r, l in 1:r)
        # the same characters as by Dixon's method, with the columns matched by cycle type
        if n >= 2
            d = charTable(PermGp([Perm(n, [[1, 2]]), Perm(n, [collect(1:n)])], Perm(n)))
            col = [findfirst(==(shape(z)), ps) for z in d.reps]
            @test sort([Int.(d.irrs[i, :]) for i in 1:r]) == sort([X[i, col] for i in 1:r])
        end
    end
    @test charValue([3, 1, 1], [5]) == 1 && charValue([3, 1, 1], [3, 1, 1]) == 0
    @test length(charTableSymmetric(12).lens) == 77

    # alternating groups: against Dixon, classes matched by conjugacy in the group
    import OrbitAl.permgroup: elementClasses
    for n in 3:7
        t = charTableAlternating(n)
        N, r, X = factorial(n) ÷ 2, length(t.lens), t.irrs
        @test sum(t.lens) == N && size(X) == (r, r) && all(isone, X[1, :])
        @test all(sum(t.lens[k] * X[i, k] * conj(X[j, k]) for k in 1:r) == Cyc{Int}(i == j ? N : 0) for i in 1:r, j in 1:r)
        d = charTable(t.group)
        _, class = elementClasses(t.group)
        col = [findfirst(z -> class[z] == class[x], d.reps) for x in t.reps]
        @test allunique(col) && t.lens == d.lens[col] && t.ords == d.ords[col]
        @test Set(eachrow(X)) == Set(eachrow(d.irrs[:, col]))
    end
    # A5 as GAP's CharacterTable("Alternating", 5), + and - included
    t = charTableAlternating(5)
    @test t.classnames == ["11111", "221", "311", "5+", "5-"] && t.charnames == ["5", "41", "32", "311+", "311-"]
    @test t.irrs[4, 4:5] == [-E(5) - E(5)^4, -E(5)^2 - E(5)^3] && t.irrs[5, 4:5] == [-E(5)^2 - E(5)^3, -E(5) - E(5)^4]
    @test length(charTableAlternating(12).lens) == 43

    # beyond n = 20: the class lengths are BigInts
    t = charTableSymmetric(21)
    @test eltype(t.lens) == BigInt && sum(t.lens) == factorial(big(21))
    @test Int.(t.irrs[:, 1]) == hookFormula.(reverse(partitions(21)))
    X = big.(Int.(t.irrs)); N = factorial(big(21))
    @test all(sum(t.lens[k] * X[i, k] * X[j, k] for k in axes(X, 2)) == (i == j ? N : 0) for (i, j) in ((1, 1), (2, 2), (400, 400), (1, 2), (300, 301)))
    t = charTableAlternating(24)
    @test length(t.lens) == 804 && eltype(t.lens) == BigInt && sum(t.lens) == factorial(big(24)) ÷ 2
end

@testset "Wreath Products" begin
    using OrbitAl.charsym, OrbitAl.syt, OrbitAl.cyclotomics, OrbitAl.chartab
    import OrbitAl.permgroup: elementClasses
    # the number of r-tuples of partitions of n
    npt(n, r) = r == 1 ? length(partitions(n)) : sum(npt(n - k, r - 1) * length(partitions(k)) for k in 0:n)
    for r in 1:4, n in 0:6
        ts = partitionTuples(n, r)
        @test length(ts) == npt(n, r) && allunique(ts) && all(t -> sum(sum, t; init = 0) == n, ts)
    end
    @test partitionTuples(2, 2) == [[[1, 1], []], [[1], [1]], [[], [1, 1]], [[2], []], [[], [2]]]

    # G(r, 1, n): orthogonality, class lengths, the reflection character
    for (r, n) in [(1, 4), (2, 3), (3, 3), (4, 2), (5, 2), (3, 4)]
        t = charTableImprimitive(r, n)
        X, h, c = t.irrs, t.lens, length(t.lens)
        N = r^n * factorial(n)
        @test sum(h) == N && size(X) == (c, c)
        @test all(sum(h[k] * X[i, k] * conj(X[j, k]) for k in 1:c) == Cyc(i == j ? N : 0) for i in 1:c, j in 1:c)
        @test all(sum(X[i, k] * conj(X[i, l]) for i in 1:c) == Cyc(k == l ? N ÷ h[k] : 0) for k in 1:c, l in 1:c)
        tr(z) = sum((E(r)^((((b-1)*r + 1)^z - 1) % r) for b in 1:n if div(((b-1)*r + 1)^z - 1, r) == b - 1); init = zero(Cyc{Int}))
        refl = Vector{Int}[[n - 1], [1], (Int[] for _ in 3:r)...]
        r > 1 && @test X[findfirst(==(refl), partitionTuples(n, r)), :] == tr.(t.reps)
    end
    # CHEVIE's CharTable(ComplexReflectionGroup(3, 1, 2)), second row
    t = charTableImprimitive(3, 2)
    @test t.irrs[2, :] == [2, -E(3)^2, -E(3), 2 * E(3), -1, 2 * E(3)^2, 0, 0, 0]
    @test t.classnames == ["11..", "1.1.", "1..1", ".11.", ".1.1", "..11", "2..", ".2.", "..2"]
    # the representatives lie in distinct classes of the right lengths
    t = charTableImprimitive(3, 3)
    cls, class = elementClasses(t.group)
    ks = [class[z] for z in t.reps]
    @test allunique(ks) && [length(cls[k]) for k in ks] == t.lens && order.(t.reps) == t.ords

    # S3 wr S2, as in Pfeiffer's Character tables of Weyl groups in GAP (rows
    # up to order: GAP's S3 has its characters in another order)
    t = charTableWreathSymmetric(charTableSymmetric(3), 2)
    gap = [[1, -1, 1, 1, -1, 1, -1, 1, -1], [4, -2, 1, 0, 1, -2, 0, 0, 0], [2, 0, 2, -2, 0, 2, 0, 0, 0],
           [4, 0, -2, 0, 0, 1, -2, 0, 1], [4, 2, 1, 0, -1, -2, 0, 0, 0], [1, 1, 1, 1, 1, 1, -1, -1, -1],
           [1, -1, 1, 1, -1, 1, 1, -1, 1], [4, 0, -2, 0, 0, 1, 2, 0, -1], [1, 1, 1, 1, 1, 1, 1, 1, 1]]
    @test Set([Int.(t.irrs[i, :]) for i in 1:9]) == Set(gap)
    @test t.lens == [1, 6, 4, 9, 12, 4, 6, 18, 12] && t.ords == [1, 2, 3, 2, 6, 3, 2, 4, 6]

    # G(r, p, n): against the Dixon-Schneider table of the group, classes
    # matched by the representatives; G(8, 8, 4) has characters split in 4
    for (r, p, n) in [(2, 2, 4), (3, 3, 3), (4, 2, 3), (4, 4, 4), (8, 8, 4), (4, 2, 1), (5, 5, 2)]
        t = charTableImprimitive(r, p, n)
        @test size(t.group) == r^n * factorial(n) ÷ p && order.(t.reps) == t.ords
        ct = charTable(t.group)
        cls, class = elementClasses(t.group)
        pos = Dict(class[z] => j for (j, z) in enumerate(ct.reps))
        perm = [pos[class[z]] for z in t.reps]
        @test sort(perm) == eachindex(ct.reps) && t.lens == ct.lens[perm]
        @test Set(eachrow(t.irrs)) == Set(eachrow(ct.irrs[:, perm]))
    end
    @test charTableImprimitive(4, 1, 3).irrs == charTableImprimitive(4, 3).irrs
    @test_throws ArgumentError charTableImprimitive(4, 3, 2)
    # CHEVIE's CharTable(ComplexReflectionGroup(4, 4, 4)), with names
    t = charTableImprimitive(4, 4, 4)
    @test t.charnames[1:7] == ["1+", "1I", "1-", "1-I", ".11.1.1", ".11+", ".11-"]
    @test t.classnames[end-3:end] == ["4...+", "4...I", "4...-", "4...-I"]
    @test t.irrs[1, end-3:end] == [2, 0, -2, 0] && t.irrs[2, end-3:end] == [0, -2, 0, 2]
    @test t.irrs[6, end-3:end] == [-1, 1, -1, 1]
    # G(2, 2, n) is CHEVIE's type D_n, with the same names
    t = charTableImprimitive(2, 2, 4)
    @test t.classnames == ["1111.", "11.11", ".1111", "211.", "1.21", "2.11", "22.+", "22.-", ".22", "31.", ".31", "4.+", "4.-"]
    @test t.charnames == ["11+", "11-", "1.111", ".1111", "11.2", "1.21", ".211", "2+", "2-", ".22", "1.3", ".31", ".4"]
end

@testset "Character Tables from Characters" begin
    using OrbitAl.charweyl, OrbitAl.coxeter
    h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]])     # S3
    @test scalarProduct(h, [2, 0, -1], [2, 0, -1]) == 1
    @test inducedCyclic(h) == [[6, 0, 0], [3, 1, 0], [3, -1, 0], [2, 0, 2], [4, 0, -2]]
    @test induced(h, [2, 2], [1, 2], [1, -1]) == [3, -1, 0]
    @test symmetrizations(h, [2, 0, -1]) == ([3, 1, 0], [1, -1, 1])
    @test irreducibles(h, [[1, 1, 1], [3, 1, 0]]) == [[1, 1, 1], [1, -1, 1], [2, 0, -1]]
    # induced from cyclic subgroups alone: a sublattice of index 2, no norm 1
    @test isempty(irreducibles(h, inducedCyclic(h)))
    @test irreducibles(h, vcat([[1, 1, 1]], inducedCyclic(h))) == [[1, 1, 1], [1, -1, 1], [2, 0, -1]]
    # E6 against Dixon, with the classes matched by coxeterMinRep
    t = charTableE(6)
    W = t.group
    hd, reps, classOf = coxeterClassHead(W)
    @test reps == t.reps && hd.lens == t.lens
    d = charTable(W)
    col = [classOf(z) for z in d.reps]
    @test sort(col) == 1:25 && Set(eachrow(Int.(d.irrs))) == Set(eachrow(Int.(t.irrs[:, col])))
    # E7: orthonormal, with the degrees of W(E7)
    t = charTableE(7)
    hd, _, _ = coxeterClassHead(t.group)
    X = Int.(t.irrs)
    @test all(scalarProduct(hd, X[i, :], X[j, :]) == (i == j) for i in 1:60, j in 1:60)
    @test sort(X[:, 1]) == sort(repeat([1, 7, 15, 21, 21, 27, 35, 35, 56, 70, 84, 105, 105, 105, 120, 168, 189, 189, 189,
                                        210, 210, 216, 280, 280, 315, 336, 378, 405, 420, 512], 2))
end

@testset "MeatAxe" begin
    # left null spaces: d A = 0, one vector for each row that is not new,
    # and rank A = rank A^T
    for _ in 1:20
        m, n = rand(1:6), rand(1:6)
        A = Rational{Int}.(rand(-1:1, m, n) .* rand(0:1, m, n))
        N, M = left_nullspace(A), left_nullspace(permutedims(A))
        @test all(iszero(d * A) for d in N) && all(iszero(d * permutedims(A)) for d in M)
        @test m - length(N) == n - length(M)
        @test allunique(findlast(!iszero, vec(d)) for d in N)     # independent
    end
    F = Zn{7}
    @test length(left_nullspace(F.([1 2; 2 4; 3 6]))) == 2

    # the permutation module of S_4 is reducible, its reflection module irreducible
    one4 = [Int(i == j) for i in 1:4, j in 1:4]
    pm = [F.(one4[Perm(g).list, :]) for g in [[2,1,3,4], [1,3,2,4], [1,2,4,3]]]
    @test meataxe(pm).irreducible == false
    C = [2 -1 0; -1 2 -1; 0 -1 2]
    refl = [begin m = [Int(i == j) for i in 1:3, j in 1:3]; m[:, s] = m[s, :] - C[s, :]; F.(m) end for s in 1:3]
    @test meataxe(refl).irreducible == true
end

using OrbitAl.simsgroup, OrbitAl.permgroups

# S4 acting on its three pairings {1 i | rest}, numbered i - 1: a chain of
# elements of another type than Perm, with a kernel of order 4
struct OnPairings
    p::Perm
end
Base.:*(x::OnPairings, y::OnPairings) = OnPairings(x.p * y.p)
Base.:/(x::OnPairings, y::OnPairings) = OnPairings(x.p / y.p)
function Base.:^(i::Int, x::OnPairings)
    q = [1^x.p, (i + 1)^x.p]
    k = 1 in q ? sum(q) - 1 : only(setdiff(2:4, q))
    return k - 1
end
OrbitAl.permutation.isidentity(x::OnPairings) = all(i^x == i for i in 1:3)

@testset "Schreier-Sims: other elements, residues" begin
    gens = OnPairings.([Perm([2, 1, 3, 4]), Perm([2, 3, 4, 1])])
    residues = OnPairings[]
    chain = schreier_sims(gens, OnPairings(Perm(4)); base = [1, 2],
                          residues)
    @test chain isa Link{OnPairings} && sizeOfGroup(chain) == 6
    @test size(PermGp([x.p for x in residues], Perm(4))) == 4
    h, rest = liftBase(chain, [3, 1], OnPairings(Perm(4)))
    @test (1^h, 2^h) == (3, 1) && isnothing(rest)
end

@testset "Schreier-Sims: liftBase, lexMin" begin
    gens = permgroups.m12
    chain = schreier_sims(gens, Perm(12); base = 1:12)
    G = SimsGp(gens, Perm(12))
    Random.seed!(5)
    for _ in 1:20
        g = rand(G)
        imgs = [i^g for i in 1:3]
        h, rest = liftBase(chain, imgs, Perm(12))
        @test [i^h for i in 1:3] == imgs && sizeOfGroup(rest) == 72
        @test isnothing(liftBase(chain, [imgs[1], imgs[1]], Perm(12)))
        k = lexMin(rest, h)
        K = elements(SimsGp(strong_gens(rest), Perm(12)))
        @test [i^k for i in 1:3] == imgs && length(K) == 72 &&
              k.list == minimum((x * h).list for x in K)
    end
    @test_throws ArgumentError liftBase(nothing, [1], Perm(12))
end

@testset "Schreier-Sims: Schreier trees" begin
    transversal = OrbitAl.simsgroup.transversal
    W = CoxeterGp("E", 6)
    Random.seed!(11)
    for (gens, id, bs) in [(permgroups.m12, Perm(12), 1:12),
                           (permgroups.m24, Perm(24), Int[]),
                           (W.gens, W.one, Int[])]
        ra, rb = Perm[], Perm[]
        a = schreier_sims(gens, id; base = bs, residues = ra)
        b = schreier_sims(gens, id; base = bs, residues = rb, tree = true)
        # the same links, with the same transversal elements
        same, la, lb = true, a, b
        while !isnothing(la) && !isnothing(lb)
            same &= la.point == lb.point && la.orbit == lb.orbit &&
                la.gens == lb.gens && lb.tree && length(lb.reps) == 1 &&
                all(transversal(la, y) == transversal(lb, y)
                    for y in la.orbit)
            la, lb = la.next, lb.next
        end
        @test same && isnothing(la) && isnothing(lb)
        @test all(isidentity, rb) && length(rb) < length(ra)
        ok, n = true, length(id.list)
        for _ in 1:20
            g, h = prod(rand(gens, 10)), rand(Perm, n)
            imgs = [p^g for p in base(a)[1:2]]
            ok &= sift(a, g) == sift(b, g) && sift(a, h) == sift(b, h)
            ok &= lexMin(a, h) == lexMin(b, h)
            ok &= liftBase(a, imgs, id)[1] == liftBase(b, imgs, id)[1]
            ok &= isidentity(sift(a, randomGroupElement(b, id)))
        end
        @test ok
    end
    S6 = transpositions(6)
    ch = schreier_sims(S6, Perm(6); tree = true)
    x = Perm(6, [[1, 2], [3, 4]])
    @test length(backtrack(ch, Perm(6), g -> x^g == x).found) == 16
    @test size(SimsGp(subgp_gens(ch, g -> x^g == x), Perm(6))) == 16
    @test ChainIndex(ch, 6).reps ==
        ChainIndex(schreier_sims(S6, Perm(6)), 6).reps
    # other elements: the residues still generate the kernel
    gens = OnPairings.([Perm([2, 1, 3, 4]), Perm([2, 3, 4, 1])])
    residues = OnPairings[]
    chain = schreier_sims(gens, OnPairings(Perm(4)); base = [1, 2],
                          residues, tree = true)
    @test chain.tree && sizeOfGroup(chain) == 6
    @test size(PermGp([x.p for x in residues], Perm(4))) == 4
end

@testset "Schreier-Sims: random elements" begin
    PR = OrbitAl.simsgroup.productReplacement
    next! = OrbitAl.simsgroup.randomElement!
    gens = permgroups.m24
    chain = schreier_sims(gens, Perm(24))
    pr = PR(gens, Perm(24), Random.Xoshiro(24))
    elts = [next!(pr) for _ in 1:200]
    @test all(g -> memberOfGroup(chain, g), elts)
    @test length(unique(elts)) == 200
    @test sizeOfGroup(schreier_sims(elts, Perm(24))) == sizeOfGroup(chain)
    @test_throws ArgumentError PR(Perm[], Perm(24), Random.Xoshiro(1))
    # randomized Schreier-Sims, against the deterministic chains
    W = CoxeterGp("E", 8)
    for (gens, id, bs) in [(permgroups.m12, Perm(12), 1:12),
                           (permgroups.m24, Perm(24), Int[]),
                           (W.gens, W.one, Int[])]
        a = schreier_sims(gens, id; base = bs)
        N = sizeOfGroup(a)
        b = schreier_sims(gens, id; base = bs, random = 10^6, order = N,
                          rng = Random.Xoshiro(1))
        c = schreier_sims(gens, id; base = bs, random = 10^6, order = N,
                          rng = Random.Xoshiro(1), tree = true)
        d = schreier_sims(gens, id; base = bs, random = 30,
                          rng = Random.Xoshiro(2))
        e = schreier_sims(gens, id; base = bs, random = 30, order = 2N,
                          rng = Random.Xoshiro(3))
        @test sizeOfGroup(b) == N && sizeOfGroup(d) == N &&
            sizeOfGroup(e) == N
        @test base(b) == base(c) && c.tree && !b.tree
        @test base(b)[1:length(bs)] == bs
        n = length(id.list)
        @test all(memberOfGroup(b, randomGroupElement(a, id)) &&
                  !memberOfGroup(b, rand(Perm, n)) for _ in 1:20)
    end
    @test isnothing(schreier_sims([Perm(4)], Perm(4); random = 5))
    @test_throws ArgumentError schreier_sims(permgroups.m24, Perm(24);
                                             order = 10)
    @test_throws ArgumentError schreier_sims(permgroups.m24, Perm(24);
                                             random = 5, residues = Perm[])
end

@testset "Schreier-Sims" begin
    G = SimsGp(transpositions(6), Perm(6))
    @test size(G) == 720 && rand(G) in G && size(SimsGp([], Perm(6))) == 1
    ch = schreier_sims(transpositions(6), Perm(6); base = [1, 2])
    @test base(ch)[1:2] == [1, 2] && sizeOfGroup(ch) == 720
    rubik = SimsGp(permgroups.cube, Perm(48))
    @test size(rubik) == 43252003274489856000
    @test !(Perm(48, [[1, 3]]) in rubik)
    mathieu = [permgroups.m11, permgroups.m12, permgroups.m22, permgroups.m23, permgroups.m24]
    @test [size(SimsGp(gens, one(gens[1]))) for gens in mathieu] == [7920, 95040, 443520, 10200960, 244823040]
    a, b = Perm([2, 3, 1, 4]), Perm([2, 1, 4, 3])        # A4
    r, s = Perm([2, 3, 4, 1]), Perm([3, 2, 1, 4])        # D8
    K = SimsGp([a, b], Perm(4)) ∩ SimsGp([r, s], Perm(4))
    @test size(K) == 4 && all(k -> k in SimsGp([a, b], Perm(4)) && k in SimsGp([r, s], Perm(4)), K.gens)
    x = Perm(6, [[1, 2], [3, 4]])
    @test length(backtrack(stabChain(G), Perm(6), g -> x^g == x).found) == 16
    @test size(SimsGp(subgp_gens(stabChain(G), g -> x^g == x), Perm(6))) == 16
    # against the elements of random subgroups of S5
    for _ in 1:50
        gs, hs = [rand(Perm, 5) for _ in 1:2], [rand(Perm, 5)]
        E = intersect(Set(elements(PermGp(gs, Perm(5)))), Set(elements(PermGp(hs, Perm(5)))))
        @test size(SimsGp(gs, Perm(5)) ∩ SimsGp(hs, Perm(5))) == length(E)
    end

    # a SimsGp is an APermGp, with the generic algorithms
    S4 = SimsGp(transpositions(4), Perm(4))
    @test S4 isa OrbitAl.APermGp && length(elements(S4)) == 24 && length(conjClasses(S4)) == 5
    @test length(elements(S4 ∩ PermGp([a], Perm(4)))) == 3        # the generic ∩

    # a Coxeter group is an ASimsGp, with its chain kept in W.data
    W = CoxeterGp(cartanMat("E", 8))
    @test W isa ASimsGp && sizeOfGroup(W) == 696729600 && haskey(W.data, :chain)
    @test rand(W) in W && !(Perm(240, [[1, 2]]) in W)
    W = CoxeterGp(cartanMat("A", 3))
    @test size(W ∩ SimsGp(W.gens[1:2], W.one)) == 6
end

@testset "Action Homomorphisms" begin
    # S6 on its 15 pairs: faithful
    S6 = SimsGp(transpositions(6), Perm(6))
    φ = action_hom(S6, orbit(S6.gens, Set([1, 2]), onSets), onSets)
    @test size(image(φ)) == 720 && size(kernel(φ)) == 1
    @test all(g -> preimage(φ, image(φ, g)) == g, [rand(S6) for _ in 1:20])
    @test isnothing(preimage(φ, Perm(15, [[1, 2]])))   # not induced by S6
    @test_throws ArgumentError preimage(φ, PermGp([Perm(15, [[1, 2]])], Perm(15)))
    # S3 x S3 on the orbit {1, 2, 3}
    H = SimsGp([Perm(6, [[1, 2]]), Perm(6, [[1, 2, 3]]), Perm(6, [[4, 5]]), Perm(6, [[4, 5, 6]])], Perm(6))
    ψ = action_hom(H, [1, 2, 3], onPoints)
    @test size(image(ψ)) == 6 && size(kernel(ψ)) == 6
    @test size(preimage(ψ, PermGp([Perm(3, [[1, 2]])], Perm(3)))) == 12
    y = rand(image(ψ))
    @test image(ψ, preimage(ψ, y)) == y
    # S2 wr S3 on its blocks {1, 2}, {3, 4}, {5, 6}
    W = SimsGp([Perm(6, [[1, 2]]), Perm(6, [[1, 3], [2, 4]]), Perm(6, [[1, 3, 5], [2, 4, 6]])], Perm(6))
    χ = action_hom(W, orbit(W.gens, Set([1, 2]), onSets), onSets)
    @test size(W) == 48 && size(image(χ)) == 6 && size(kernel(χ)) == 8
    @test size(preimage(χ, image(χ))) == 48 && size(preimage(χ, PermGp(Perm(3)))) == 8
end

@testset "Sylow Subgroups by Reduction" begin
    pp(N, p) = N % p == 0 ? p * pp(N ÷ p, p) : 1
    W = SimsGp([Perm(6, [[1, 2]]), Perm(6, [[1, 3], [2, 4]]), Perm(6, [[1, 3, 5], [2, 4, 6]])], Perm(6))
    M11 = SimsGp(permgroups.m11, Perm(11))
    for _ in 1:5
        z = rand(M11)
        @test size(centralizer(M11, z)) == size(SimsGp(subgp_gens(stabChain(M11), g -> z^g == z), M11.one))
    end
    # conjugators: z^h == g for conjugates, nothing for non-conjugates
    for _ in 1:5
        z, x = rand(M11), rand(M11)
        h = conjugator(M11, z, z^x)
        @test !isnothing(h) && h in M11 && z^h == z^x
    end
    A5 = SimsGp([Perm(5, [[1, 2, 3]]), Perm(5, [[1, 2, 3, 4, 5]])], Perm(5))
    @test isnothing(conjugator(A5, Perm(5, [[1, 2, 3, 4, 5]]), Perm(5, [[1, 3, 5, 2, 4]])))   # 5a, 5b
    # class representatives without the elements, against elementClasses
    for G in [A5, M11, SimsGp(permgroups.m12, Perm(12)), SimsGp(transpositions(6), Perm(6))]
        c = classReps(G)
        cls, class = OrbitAl.permgroup.elementClasses(G)
        ks = [class[z] for z in c.reps]
        @test isidentity(c.reps[1]) && allunique(ks) && length(ks) == length(cls)
        @test all(length(cls[k]) == l for (k, l) in zip(ks, c.lens))
        @test all(size(C) * l == size(G) && z in C for (z, l, C) in zip(c.reps, c.lens, c.cents))
        @test c.lens isa Vector{Int}           # BigInt only beyond typemax(Int)
    end
    # a Coxeter group: minimal length representatives, the same classes
    for (t, n) in [("A", 4), ("B", 3), ("D", 4), ("F", 4)]
        W = CoxeterGp(cartanMat(t, n))
        c, d = classReps(W), invoke(classReps, Tuple{OrbitAl.simsgroup.ASimsGp}, W)
        cls, class = OrbitAl.permgroup.elementClasses(W)
        @test sort([class[w] for w in c.reps]) == 1:length(cls)
        @test sort(c.lens) == sort(d.lens) && sum(c.lens) == size(W)
        # no element of a class is shorter than its representative
        @test all(minimum(x -> coxeterLength(W, x), cls[class[w]]) == coxeterLength(W, w) for w in c.reps)
    end
    groups = [SimsGp(transpositions(8), Perm(8)), M11, SimsGp(permgroups.m24, Perm(24)),
              SimsGp(permgroups.cube, Perm(48)), CoxeterGp(cartanMat("E", 8))]
    for G in groups, p in [2, 3, 5, 7, 11]
        P = sylowSubgroup(G, p)
        @test P isa SimsGp && size(P) == pp(size(G), p) && all(g -> g in G, P.gens)
    end
end

@testset "Blocks" begin
    W = PermGp([Perm(6, [[1, 2]]), Perm(6, [[1, 3], [2, 4]]), Perm(6, [[1, 3, 5], [2, 4, 6]])], Perm(6))
    @test minimalBlocks(W, 1, 2) == [[1, 2], [3, 4], [5, 6]]
    @test minimalBlocks(W, 3, 1) == [[1, 2, 3, 4, 5, 6]]
    @test minimalBlocks(W, 2, 1) == [[1, 2], [3, 4], [5, 6]]
    D8 = PermGp([Perm([2, 3, 4, 1]), Perm([3, 2, 1, 4])], Perm(4))
    @test minimalBlocks(D8, 1, 3) == [[1, 3], [2, 4]] && length(minimalBlocks(D8, 1, 2)) == 1
    @test blockSystem(D8) == [[2, 4], [1, 3]] && !isPrimitive(D8)
    @test isnothing(blockSystem(PermGp(transpositions(6), Perm(6)))) && isPrimitive(PermGp(transpositions(6), Perm(6)))
    @test isPrimitive(SimsGp(permgroups.m24, Perm(24))) && !isPrimitive(W)
    @test !isPrimitive(PermGp([Perm(6, [[1, 2]]), Perm(6, [[4, 5]])], Perm(6)))   # intransitive
    E8 = CoxeterGp(cartanMat("E", 8))          # on 240 roots: the pairs {r, -r} are blocks
    blocks = blockSystem(E8)
    @test !isnothing(blocks) && all(B -> length(B) == length(blocks[1]), blocks) && 240 % length(blocks) == 0

    # transitivity on the domain 1:n
    @test isTransitive(W) && isTransitive(D8) && isTransitive(E8)
    @test isTransitive(SimsGp(permgroups.m24, Perm(24)))
    @test !isTransitive(PermGp([Perm(6, [[1, 2]]), Perm(6, [[4, 5]])], Perm(6)))
    S3 = PermGp([Perm([2, 1, 3, 4]), Perm([2, 3, 1, 4])], Perm(4))     # fixes 4
    @test !isTransitive(S3) && !isPrimitive(S3)                       # primitive on its support only
    @test orbitsOfGroup(S3) == [[1, 2, 3], [4]] && orbitsOfGroup(S3, support(S3)) == [[1, 2, 3]]
    @test !isTransitive(PermGp(Perm[], Perm(2)))                      # trivial on 2 points
    T1 = PermGp(Perm[], Perm(1))                                      # trivial on 1 point
    @test isTransitive(T1) && isPrimitive(T1)
end

@testset "Normalizers and Sylow Subgroups" begin
    S6 = PermGp(transpositions(6), Perm(6))
    @test size(PermGp(Perm(6))) == 1 && PermGp(Perm(6)) == PermGp([Perm(6)], Perm(6))
    s, t = Perm([2, 1, 3, 4, 5, 6]), Perm([1, 2, 4, 3, 5, 6])
    @test PermGp([s, t], Perm(6)) == PermGp([t, s, s * t], Perm(6))
    @test hash(PermGp([s, t], Perm(6))) == hash(PermGp([s * t, t], Perm(6)))
    for _ in 1:20          # equal groups hash alike, whatever their generators
        g, h = rand(S6), rand(S6)
        G = PermGp([g, h], Perm(6))
        K = PermGp([rand(G) for _ in 1:3], Perm(6))
        K == G && @test hash(K) == hash(G)
        @test hash(G) == hash(PermGp([h, g, g * h], Perm(6)))
    end
    @test elements(S6) == sort(orbit(S6.gens, S6.one, onRight))
    M11 = PermGp(OrbitAl.permgroups.m11, Perm(11))
    @test [size(sylowSubgroup(M11, p)) for p in (2, 3, 5, 11)] == [16, 9, 5, 11]
    @test PermGp([s], Perm(6)) != PermGp([t], Perm(6))
    @test length(orbit_with_stabilizer(S6.gens, PermGp([s], Perm(6)), onPoints).list) == 15
    @test size(normalizer(S6, PermGp([s], Perm(6)))) == 48
    for (p, q, np) in [(2, 16, 45), (3, 9, 10), (5, 5, 36)]
        P = sylowSubgroup(S6, p)
        @test size(P) == q && size(S6) ÷ size(normalizer(S6, P)) == np
    end
    @test size(sylowSubgroup(SimsGp(permgroups.m11, Perm(11)), 2)) == 16
end

@testset "Hashing Classes and Cosets" begin
    using OrbitAl.coset
    S4 = PermGp([Perm([2, 3, 4, 1]), Perm([2, 1, 3, 4])], Perm(4))
    a, b = Perm([2, 1, 3, 4]), Perm([1, 2, 4, 3])
    @test a^S4 == b^S4 && hash(a^S4) == hash(b^S4)
    @test length(Set(conjClasses(S4))) == 5
    H = PermGp([Perm([2, 1, 3, 4]), Perm([1, 3, 2, 4])], Perm(4))    # S3 on 1:3
    g = Perm([4, 1, 2, 3])
    c, d = Coset(H, g), Coset(H, Perm([2, 1, 3, 4]) * g)
    @test c == d && hash(c) == hash(d)
    @test length(Set(Coset(H, x) for x in elements(S4))) == 4
end

@testset "Orbit Result Types" begin
    s, t = Perm([2, 1, 3]), Perm([1, 3, 2])
    M = [-1 0; 0 1]                                  # a matrix fixing [0, 1]
    @test orbit_with_stabilizer([M], [0, 1], (v, a) -> a * v).stab == [M]
    @test orbit_and_more([s, t], 1, onPoints).words isa Vector{Vector{Int}}
    @test orbit_and_data([s, t], 1, onPoints).words isa Vector{Vector{Int}}
    @test all(x -> x.data[:word] isa Vector{Int}, orbit_with_data([s, t], Item(1), onPoints))
    @test orbitx_with_edges([s, t], [1], onPoints).edges isa Vector{Tuple{Int, Int}}
    @test eltype(orbit_with_schreier([s, t], 1, onPoints).images[1]).types[2] == Vector{Perm}
end

@testset "Orbit Variants Agree" begin
    # M11 on the 55 2-sets: every variant lists the orbit as `orbit` does
    gens, x = OrbitAl.permgroups.m11, Set([1, 2])
    list = orbit(gens, x, onSets)
    @test length(list) == 55 && orbitl(gens, x, onSets) == list
    act(w) = foldl((y, k) -> onSets(y, gens[k]), w; init = x)
    o = orbit_with_words(gens, x, onSets)
    @test o.list == list && all(act(w) == y for (y, w) in zip(o.list, o.words))
    d = orbit_with_dist(gens, x, onSets)
    @test d.list == list && d.dist == length.(o.words)
    r = orbit_with_transversal(gens, x, onSets)
    @test r.list == list && all(onSets(x, g) == y for (y, g) in zip(list, r.reps))
    m = orbit_and_more(gens, x, onSets)
    @test m.words == o.words && m.reps == r.reps
    @test [x.key for x in orbit_with_data(gens, Item(x), onSets)] == list
    e = orbit_with_edges(gens, x, onSets).edges
    @test allunique(e) && Set(e) == Set((i, j) for (i, j, k) in
        edges_from_images(orbit_with_images(gens, x, onSets).images))
    xxx = [x, Set([3, 4])]
    @test orbitx_with_dist(gens, xxx, onSets).list == orbitx(gens, xxx, onSets)
end

@testset "orbitx keeps its input" begin
    s, t, xxx = Perm([2, 1, 3]), Perm([1, 3, 2]), [1, 2]
    @test sort(orbitx([s, t], xxx, onPoints)) == [1, 2, 3] && xxx == [1, 2]
end

@testset "Sylow Subgroups: p must be a prime" begin
    V4 = PermGp([Perm([2, 1, 4, 3]), Perm([3, 4, 1, 2])], Perm(4))
    @test_throws ArgumentError sylowSubgroup(V4, 4)
    @test size(sylowSubgroup(V4, 2)) == 4
    @test_throws ArgumentError sylowSubgroup(SimsGp(V4.gens, V4.one), 4)
end

@testset "Group Orders beyond Int" begin
    ps = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]   # 53# > 2^63
    n, starts = sum(ps), cumsum([1; ps[1:end-1]])
    gens = [Perm(n, [collect(s:s+p-1)]) for (s, p) in zip(starts, ps)]
    @test size(PermGp(gens, Perm(n))) == size(SimsGp(gens, Perm(n))) == prod(big.(ps))
    @test OrbitAl.modn.ppart(big(2)^70 * 3, 2) == big(2)^70
end

@testset "Zuppos" begin
    @test [n for n in 1:30 if isPrimePower(n)] == [2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29]
    # S4: 9 subgroups of order 2, 4 of order 3, 3 cyclic of order 4
    S4 = PermGp([Perm([2, 3, 4, 1]), Perm([2, 1, 3, 4])], Perm(4))
    @test sort(order.(zuppos(S4))) == [fill(2, 9); fill(3, 4); fill(4, 3)]
    # S5: one generator per cyclic subgroup of prime power order
    S5 = PermGp(transpositions(5), Perm(5))
    cyc(g) = Set(orbit([g], g, onRight))
    pp = Set(cyc(g) for g in elements(S5) if isPrimePower(order(g)))
    @test Set(cyc.(zuppos(S5))) == pp && length(zuppos(S5)) == length(pp)
end

@testset "Words for Elements" begin
    evaluate(G, w) = prod((k > 0 ? G.gens[k] : inv(G.gens[-k]) for k in w); init = G.one)
    S5 = PermGp(transpositions(5), Perm(5))
    @test all(evaluate(S5, wordOfElement(S5, a)) == a for a in elements(S5))
    D10 = PermGp([Perm([2, 3, 4, 5, 1]), Perm([1, 5, 4, 3, 2])], Perm(5))
    @test all(isnothing(wordOfElement(D10, a)) == !(a in D10) for a in elements(S5))
    M24 = PermGp(permgroups.m24, Perm(24))
    a = randomGroupElement(M24)
    @test evaluate(M24, wordOfElement(M24, a)) == a
    @test isnothing(wordOfElement(M24, Perm(24, [[1, 2]])))
end

using OrbitAl.palg
using OrbitAl.modn

##  the regular representation of a cyclic algebra: u acts on
##  (1, u, .., u^(d-1)) by the companion matrix C of the minimal polynomial,
##  so x y has coordinates xl * sum_i yl[i] C^(i-1).  A different computation
##  from the one under test, not a rearrangement of it.
function companion(params::Vector{T}) where T
    d = length(params)
    C = fill(zero(params[1]), d, d)
    for i in 1:d-1; C[i, i+1] = one(params[1]); end
    for m in 1:d; C[d, m] = params[m]; end
    C
end

matmul(A::Matrix{T}, B::Matrix{T}) where T =
    [sum(A[i, k] * B[k, j] for k in axes(A, 2)) for i in axes(A, 1), j in axes(B, 2)]

function refmul(params::Vector{T}, xl::Vector{T}, yl::Vector{T}) where T
    d = length(params)
    C = companion(params)
    P = [fill(zero(params[1]), d, d)]
    for i in 1:d; P[1][i, i] = one(params[1]); end
    for k in 2:d; push!(P, matmul(P[k-1], C)); end
    A = P[1] * yl[1]
    for i in 2:d; A = A + P[i] * yl[i]; end
    [sum(xl[k] * A[k, j] for k in eachindex(xl)) for j in axes(A, 2)]
end

##  the group algebra of S3 on <s, t>: the basis is the six positive words
##  closed under prefixes, and the two multiplication tables are read off the
##  permutations, so the fixture needs no group machinery
const S3WORDS = [Int[], [1], [2], [1, 2], [2, 1], [1, 2, 1]]
const S3GENS = [[2, 1, 3], [1, 3, 2]]
compose(p, q) = [q[p[i]] for i in eachindex(p)]
s3perm(w) = foldl((g, l) -> compose(g, S3GENS[l]), w; init = [1, 2, 3])

function s3alg(::Type{T}) where T
    P = [s3perm(w) for w in S3WORDS]
    at = Dict(p => x for (x, p) in enumerate(P))
    o = one(zero(T) + one(T))
    unit(x) = PElt{T}(Int32[x], T[o])
    right = [[unit(at[compose(P[x], S3GENS[j])]) for x in 1:6] for j in 1:2]
    left = [[unit(at[compose(S3GENS[j], P[x])]) for x in 1:6] for j in 1:2]
    PAlg("F[S3]", [T[o, zero(o)], T[o, zero(o)]], S3WORDS, right, left)   # T_j^2 = 1
end

##  x y by convolution over the group
function s3refmul(A::PAlg{T}, x::PElt{T}, y::PElt{T}) where T
    P = [s3perm(w) for w in S3WORDS]
    at = Dict(p => x for (x, p) in enumerate(P))
    out = fill(zero(A.params[1][1]), 6)
    for i in eachindex(x.idx), j in eachindex(y.idx)
        out[at[compose(P[x.idx[i]], P[y.idx[j]])]] += x.val[i] * y.val[j]
    end
    fromcoeffs(A, out)
end

##  the cyclic algebra against the regular representation, over whatever
##  ground ring the parameters come from
function testcyclic(params::Vector{T}) where T
    d = length(params)
    A = cyclicAlg(params)
    o, z = one(params[1]), zero(params[1])

    @test A.d == d && iscyclic(A) && A.words == [fill(1, j) for j in 0:d-1]
    @test coeffs(A, one(A)) == [i == 1 ? o : z for i in 1:d]
    @test tau(A, one(A)) == o && iszero(zero(A))

    # u^d = c_0 + c_1 u + .. + c_(d-1) u^(d-1), and u^k u^-k = 1
    @test coeffs(A, upow(A, d)) == params
    @test all(mul(A, upow(A, k), upow(A, -k)) == one(A) for k in -4:4)
    @test mul(A, uinv(A), ugen(A)) == one(A) == mul(A, ugen(A), uinv(A))

    ##  several coefficient vectors, sparse ones among them, so that the
    ##  support shapes differ
    for t in 1:6
        xl = [iseven(t) && i > 1 ? z : params[i] * t + i for i in 1:d]
        yl = [t == 3 && i < d ? z : params[i] * i - t for i in 1:d]
        wl = [params[d + 1 - i] + t * i for i in 1:d]
        x, y, w = fromcoeffs(A, xl), fromcoeffs(A, yl), fromcoeffs(A, wl)

        @test coeffs(A, x) == xl
        @test mul(A, one(A), x) == x == mul(A, x, one(A))
        @test iszero(mul(A, zero(A), x))
        @test x - x == zero(A)
        @test mul(A, x, y) == mul(A, y, x)                      # cyclic: commutative
        @test mul(A, mul(A, x, y), w) == mul(A, x, mul(A, y, w))
        @test mul(A, x, y + w) == mul(A, x, y) + mul(A, x, w)

        # against the regular representation
        @test coeffs(A, mul(A, x, y)) == refmul(params, xl, yl)
        # row i of the multiplication matrix is u^(i-1) x
        @test all(multMatrix(A, x)[i, :] == refmul(params, coeffs(A, upow(A, i - 1)), xl)
                  for i in 1:d)
    end
end

@testset "Linear Union-Find: echelon!" begin
    Z = Zn{12}                     # a composite modulus, so there are non-units
    parent = Dict()

    ##  neither relation has a unit coefficient -- 2 and 3 both share a factor
    ##  with 12 -- so unite! can solve neither on its own
    r1 = SparseVec([1, 2], [Z(2), Z(3)])
    r2 = SparseVec([1, 2], [Z(3), Z(2)])
    @test unite!(parent, r1, zero(r1)) == -1
    @test unite!(parent, r2, zero(r2)) == -1

    ##  but a combination of them does: 2 r2 - 3 r1 = -5 e2, and -5 = 7 is a
    ##  unit mod 12.  As the pivot coefficient 2 is not a unit, r2 is kept.
    rels = [r1, r2]
    @test echelon!(parent, rels) > 0 && rels[1:2] == [r1, r2]
    @test SparseVec([2], [Z(7)]) in rels
    @test unite!(parent, rels[3], zero(rels[3])) == 2
    @test find(parent, rels[1]) == SparseVec([1], [Z(2)])
    @test find(parent, rels[2]) == SparseVec([1], [Z(3)])

    ##  2 e1 and 3 e1 span all of Z/6 e1: neither may be dropped
    R = Zn{6}
    rels = [SparseVec([1], [R(2)]), SparseVec([1], [R(3)])]
    @test echelon!(Dict(), rels) == 0 && length(rels) == 2

    ##  over a field, a relation is replaced; one that collapses is dropped,
    ##  and a second pass changes nothing
    rels = [SparseVec([1, 2], [2//1, 3//1]), SparseVec([1, 2], [4//1, 6//1])]
    @test echelon!(Dict(), rels) == 1
    @test length(rels) == 1                       # the second was 2 x the first
    @test echelon!(Dict(), rels) == 0

    ##  the step needs commuting coefficients, and says so
    @test commutes(Z(1)) && commutes(2//1)
    @test !commutes("not a coefficient")
end

@testset "Prefix Algebras: the cyclic case" begin
    # over the rationals, and over F_p for a small prime and a large one
    for d in 1:5
        testcyclic([Rational{BigInt}(3 + 2k, 1 + (k % 3)) for k in 1:d])
        testcyclic([Zn{65521}(7 + 13k + d) for k in 1:d])
        testcyclic([Zn{(1 << 61) - 1}(11 + 17k + d) for k in 1:d])
    end

    # with c_0 != 1, where u^-1 needs the leading c_0^-1
    Z = Zn{101}
    A = cyclicAlg([Z(3), Z(5)])
    @test coeffs(A, uinv(A)) == [-5 * inv(Z(3)), inv(Z(3))]
    @test mul(A, uinv(A), ugen(A)) == one(A)

    # params is [c_0, c_1], constant term first: u^2 = 7 + 5u
    B = cyclicAlg([Z(7), Z(5)])
    @test coeffs(B, mul(B, ugen(B), ugen(B))) == [Z(7), Z(5)]
end

@testset "Prefix Algebras: a non-commutative one" begin
    Z = Zn{65521}
    A = s3alg(Z)

    @test A.d == 6 && A.ngens == 2 && !iscyclic(A)
    @test A.parent == [0, 1, 1, 2, 3, 4]
    @test A.letter == [0, 1, 2, 2, 1, 1]

    # THE CONTROL: without it every test of a side below is consistent with a
    # commutative algebra and says nothing
    @test mul(A, basis(A, 2), basis(A, 3)) != mul(A, basis(A, 3), basis(A, 2))
    @test mul(A, basis(A, 2), basis(A, 3)) == basis(A, 4)       # s t = st
    @test mul(A, basis(A, 3), basis(A, 2)) == basis(A, 5)       # t s = ts
    @test tau(A, basis(A, 1)) == 1 && iszero(tau(A, basis(A, 4)))

    # the relations hold on every basis element, on both sides
    for x in 1:6
        b = basis(A, x)
        @test all(mul(A, mul(A, b, element(A, [j])), element(A, [j])) == b for j in 1:2)
        @test mul(A, b, element(A, [1, 2, 1])) == mul(A, b, element(A, [2, 1, 2]))
        @test all(mul(A, element(A, [j]), mul(A, b, element(A, [k]))) ==
                  mul(A, mul(A, element(A, [j]), b), element(A, [k])) for j in 1:2, k in 1:2)
        @test mul(A, basis(A, x), basisInverse(A, x)) == one(A)
        @test mul(A, basisInverse(A, x), basis(A, x)) == one(A)
    end

    # against convolution over the group, in support shapes that take both
    # branches of mul's prefix/suffix choice
    for n in 1:6
        xl = [i <= n ? Z(3i + 1) : Z(0) for i in 1:6]
        yl = [i >= n ? Z(7i + 2) : Z(0) for i in 1:6]
        x, y = fromcoeffs(A, xl), fromcoeffs(A, yl)
        @test mul(A, x, y) == s3refmul(A, x, y)
        @test mul(A, mul(A, x, y), basis(A, 6)) == mul(A, x, mul(A, y, basis(A, 6)))
    end
end

##  a product computed while a buffer is held must not corrupt it
@testset "Prefix Algebras: the accumulator pool is reentrant" begin
    Z = Zn{65521}
    A = s3alg(Z)
    held, inner = withAcc(A) do a
        palg.addmul!(a, 1, one(Z(1)), one(Z(1)))
        v = mul(A, basis(A, 2), basis(A, 3))
        (palg.collect!(a, zero(Z(1))), v)
    end
    @test held == one(A)
    @test inner == basis(A, 4)
end

@testset "Prefix Algebras: units" begin
    Z = Zn{101}
    A = s3alg(Z)                                   # T_j^2 = 1, so b^-1 = b
    unitZ(c) = isunit(c)

    for x in 1:A.d
        y = findUnitInverse(A, basis(A, x), unitZ)
        @test y !== nothing && mul(A, basis(A, x), y) == one(A)
        @test findUnitInverse(A, Z(3) * basis(A, x), unitZ) == inv(Z(3)) * y
    end

    # a zero divisor: (1 + T_1)(1 - T_1) = 1 - T_1^2 = 0
    z = one(A) + basis(A, 2)
    @test iszero(mul(A, z, one(A) - basis(A, 2)))
    @test findUnitInverse(A, z, unitZ) === nothing
    @test findUnitInverse(A, zero(A), unitZ) === nothing

    # generic parameters, where b_x^-1 b_y is not a single term
    B = cyclicAlg([Z(3), Z(7)])
    @test findUnitInverse(B, ugen(B), unitZ) == uinv(B)
end

@testset "Prefix Algebras: squareParams" begin
    # m(x) = x^2 - 5x - 7 has roots with sum 5 and product -7, so u^2 has
    # trace 25 + 14 and norm 49: y^2 - 39y + 49, which is [-49, 39]
    @test squareParams([7, 5]) == [-49, 39]
    @test squareParams([1, 0, 0, 0, 0]) == [1, 0, 0, 0, 0]     # u^5 = 1
    @test squareParams([1, 0]) == [-1, 2]
    @test squareParams([3]) == [9]

    # m_sq(u^2) = 0 in the algebra, by Cayley-Hamilton
    Z = Zn{65521}
    for d in 1:6
        c = [Z(3 + 7k + d) for k in 1:d]
        A = cyclicAlg(c)
        sq = mul(A, ugen(A), ugen(A))
        pow(k) = foldl((h, _) -> mul(A, h, sq), 1:k; init = one(A))
        m = squareParams(c)
        @test iszero(pow(d) - sum(m[k+1] * pow(k) for k in 0:d-1))
    end
end

@testset "Prefix Algebras: rejects" begin
    Z = Zn{101}
    @test_throws ArgumentError cyclicAlg(Z[])
    @test_throws ArgumentError cyclicAlg([Z(0), Z(5)])          # c_0 = 0: u is no unit

    A = cyclicAlg([Z(7), Z(5)])
    @test_throws ArgumentError fromcoeffs(A, [Z(1)])

    # the cyclic-only operations decline an algebra that is not cyclic
    B = s3alg(Z)
    @test_throws ArgumentError ugen(B)
    @test_throws ArgumentError uinv(B)
    @test_throws ArgumentError upow(B, 2)

    # the basis must start at 1, be closed under prefixes, and be ordered
    rows = [PElt{Zn{101}}(Int32[1], Zn{101}[one(Z(1))])]
    @test_throws ArgumentError PAlg("bad", [[Z(1), Z(0)]], [[1]], [rows], [rows])
    @test_throws ArgumentError PAlg("bad", [[Z(1), Z(0)]], [Int[], [1, 1]],
                                    [rows, rows], [rows, rows])
end
