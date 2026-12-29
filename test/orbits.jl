##  Tests for src/orbits.jl
using Test
import Random
using OrbitAl
using OrbitAl.orbits
using OrbitAl.syt                # partitions

Random.seed!(20261205)          # the random tests below are reproducible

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
    @test all(length(orbit_with_kids(collect(1:n), down)) == 2^n
      for n in 0:5)

    ##  an action is the case where every list has one element
    aaa = transpositions(3)
    @test orbit_with_kids(aaa, 1, (y, a) -> [y^a]) == orbit(aaa, 1, ^)

    ##  a graph is the case of a single operator whose kids are the
    ##  neighbours of a vertex, and the orbit is the component of the start
    adj = Dict(1 => [2, 3], 2 => [1, 4], 3 => [1], 4 => [2],
      5 => [6], 6 => [5])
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
    inside(mu) = length(mu) <= length(lambda) &&
      all(mu[i] <= lambda[i] for i in eachindex(mu))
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
    @test r.tree[r.list[1]] == (0 => r.list[1])   # the root: no generator
    @test all(z == r.tree[z].second^aaa[r.tree[z].first]
      for z in r.list[2:end])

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
    for (aaa, x, under) in [(transpositions(4), 4, onPoints),
      (transpositions(5), Set([1, 2]), onSets)]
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

@testset "Orbit Result Types" begin
    s, t = Perm([2, 1, 3]), Perm([1, 3, 2])
    M = [-1 0; 0 1]                                  # a matrix fixing [0 1]
    @test orbit_with_stabilizer([M], [0 1], onRight).stab == [M]
    @test orbit_and_more([s, t], 1, onPoints).words isa Vector{Vector{Int}}
    @test orbit_and_data([s, t], 1, onPoints).words isa Vector{Vector{Int}}
    @test all(x -> x.data[:word] isa Vector{Int},
      orbit_with_data([s, t], Item(1), onPoints))
    @test orbitx_with_edges([s, t], [1], onPoints).edges isa
      Vector{Tuple{Int, Int}}
    @test eltype(orbit_with_schreier([s, t], 1,
      onPoints).images[1]).types[2] == Vector{Perm}
end

@testset "Orbit Variants Agree" begin
    # M11 on the 55 2-sets: every variant lists the orbit as `orbit` does
    gens, x = OrbitAl.permgroups.m11, Set([1, 2])
    list = orbit(gens, x, onSets)
    @test length(list) == 55 && orbitl(gens, x, onSets) == list
    act(w) = foldl((y, k) -> onSets(y, gens[k]), w; init = x)
    o = orbit_with_words(gens, x, onSets)
    @test o.list == list &&
      all(act(w) == y for (y, w) in zip(o.list, o.words))
    d = orbit_with_dist(gens, x, onSets)
    @test d.list == list && d.dist == length.(o.words)
    r = orbit_with_transversal(gens, x, onSets)
    @test r.list == list &&
      all(onSets(x, g) == y for (y, g) in zip(list, r.reps))
    m = orbit_and_more(gens, x, onSets)
    @test m.words == o.words && m.reps == r.reps
    @test [x.key for x in orbit_with_data(gens, Item(x), onSets)] == list
    e = orbit_with_edges(gens, x, onSets).edges
    @test allunique(e) && Set(e) == Set((i, j) for (i, j, k) in
      edges_from_images(orbit_with_images(gens, x, onSets).images))
    xxx = [x, Set([3, 4])]
    @test orbitx_with_dist(gens, xxx, onSets).list ==
      orbitx(gens, xxx, onSets)
end

@testset "orbitx keeps its input" begin
    s, t, xxx = Perm([2, 1, 3]), Perm([1, 3, 2]), [1, 2]
    @test sort(orbitx([s, t], xxx, onPoints)) == [1, 2, 3] && xxx == [1, 2]
end

@testset "Orbits of Several Points" begin
    s, t = Perm([2, 1, 3, 4]), Perm([1, 3, 2, 4])
    for xxx in ([1, 2], 1:2, (1, 2), [1, 1, 2, 1])       # any collection
        @test orbitx([s, t], xxx, onPoints) == [1, 2, 3]
        @test orbitx_with_words([s, t], xxx, onPoints) ==
          (list = [1, 2, 3], words = [[1], [2], [2, 2]])
        @test orbitx_with_dist([s, t], xxx, onPoints) ==
          (list = [1, 2, 3], dist = [0, 0, 1])
        o = orbitx_with_edges([s, t], xxx, onPoints)
        @test o.list == [1, 2, 3] &&
          sort(o.edges) == [(1, 2), (2, 1), (2, 3), (3, 2)]
    end
    @test sort(orbitx([s, t], Set([1]), onPoints)) == [1, 2, 3]
    xxx = [1]
    # a new list
    @test orbitx([s, t], xxx, onPoints) == [1, 2, 3] && xxx == [1]
end

@testset "Induced Permutations" begin
    s = Perm([2, 1, 3])
    @test Perm(s, 1:2, onPoints) == Perm([2, 1])
    @test_throws ArgumentError Perm(s, [1, 3], onPoints)       # not closed
    @test_throws ArgumentError Perm(s, [1, 2, 1], onPoints)    # repeats
end

@testset "Items, Classes and Matrices" begin
    s, t = Perm([2, 1, 3]), Perm([1, 3, 2])
    item = Item(1)
    for _ in 1:2                           # the second time as the first
        o = orbit_with_data([s, t], item, onPoints)
        @test [[z.key for z in x.next] for x in o] ==
          [[2, 1], [1, 3], [3, 2]]
    end
    @test !isequal(Item(0.0), Item(-0.0)) && isequal(Item(1), Item(1.0))

    # an element of a class can be changed without changing the group
    G = PermGp([s, t], Perm(3))
    (G.one^G).elts[1].list .= [2, 3, 1]
    @test G.one == Perm(3)

    # the stabilizer of a root of F4 in the reflection representation
    mats = [Rational.(m)
      for m in OrbitAl.coxeter.CoxeterGp("F", 4).data[:mats]]
    x = one(mats[1])[1:1, :]
    o = orbit_with_stabilizer(mats, x, onRight)
    @test length(o.list) == 24 &&
      all(x * r == y for (r, y) in zip(o.reps, o.list))
    @test !isempty(o.stab) && all(x * h == x for h in o.stab)
end
