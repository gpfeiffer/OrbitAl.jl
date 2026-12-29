##  Tests for src/enumerator.jl
using Test
import Random
using OrbitAl
using OrbitAl.presentations
using OrbitAl.enumerator

Random.seed!(20261205)          # the random tests below are reproducible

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
    @test T.active == 29 && length(T.parent) == 123505

    # the tables are complete, and the relators (signed letters in G24) and
    # the subgroup generators close
    for name in (:G4, :G12, :G333, :G24, :M12)
        G = getfield(presentations, name)
        P = perms(coset_table(G, G.sbgp))
        g(s) = s < 0 ? G.invr[-s] : s
        act(x, w) = foldl((y, s) -> y^P[g(s)], w; init = x)
        n = length(P[1].list)
        @test all(act(x, [l; -reverse(r)]) == x for x in 1:n
          for (l, r) in G.rels)   # l r^-1 = 1
        @test all(act(1, w) == 1 for w in G.sbgp)
    end
    # the empty word
    @test coset_table(presentations.A2, [Int[]]).active == 6
    let G = presentations.G24   # a signed letter in a subgroup word
        @test coset_table(G, [[-1]]).active ==
          coset_table(G, [[G.invr[1]]]).active
    end
end

##  do the relators of G hold at every coset, and the words H at coset 1?
function isCosetTable(T, G, H)
    P = perms(T)
    act(x, w) = foldl((y, s) -> y^P[s < 0 ? G.invr[-s] : s], w; init = x)
    return all(act(x, l) == act(x, r) for x in 1:T.active
      for (l, r) in G.rels) && all(act(1, w) == 1 for w in H)
end

@testset "Collapsing presentations" begin
    # relations that close only after a coincidence
    G = (gens = 1:3, invr = [1, 2, 3], rels = [[[3], Int[]], [[1, 3], Int[]],
      [[2, 1, 2, 1, 2, 1], Int[]]])             # s3 = s1 = 1, s2^3 = 1
    @test coset_table(G, []).active == 1
    G = (gens = 1:4, invr = [3, 4, 1, 2],
      rels = [[repeat([4, 1, 1], 3), Int[]], [[3, 3], Int[]],
        [fill(4, 5), Int[]], [fill(2, 5), Int[]]])
    @test coset_table(G, []).active == 2           # did not stop
    # relators with a letter next to its inverse, and trivial ones
    G = (gens = 1:2, invr = [1, 2], rels = [[[1, 1, 2, 1, 2, 1, 2], [2]],
      [[1, 1], Int[]], [[2, 1, 2, 2, 1, 2], Int[]]])
    @test isCosetTable(coset_table(G, [[1]]), G, [[1]])
    # quotients of finite groups by random relators
    for name in (:A2, :A3, :G4, :G8, :G12, :G333, :G24), _ in 1:40
        G = getfield(presentations, name)
        rels = [G.rels;
          [[rand(G.gens, rand(1:9)), Int[]] for _ in 1:rand(1:2)]]
        Q = (gens = G.gens, invr = G.invr, rels = rels)
        H = rand(Bool) ? Vector{Int}[] : [[rand(G.gens)]]
        T = coset_table(Q, H)
        @test isCosetTable(T, Q, H)
        @test coset_table(G, H).active % T.active == 0
    end
end

@testset "Input and display" begin
    # no generators: the trivial group
    G = (gens = Int[], invr = Int[], rels = [])
    @test sizeOfGroup(PermGp(coset_table(G, []))) == 1
    # invr not an involution, incomplete, or with zeros; gens not 1:k
    A2 = presentations.A2
    for bad in ((invr = [1, 1],), (invr = [1],), (invr = [0, 0],),
      (gens = [2, 1],))
        @test_throws ArgumentError coset_table(merge(A2, bad), [])
    end
    # not a list of words
    @test_throws ArgumentError coset_table(A2, [1, 2])
    # the words are separated by dots, and end without a newline
    str(T) = repr("text/plain", T)
    @test str(coset_table(A2, A2.sbgp)) == """
        CosetTable: 3 active of 3 cosets
           1:            [2, 1]
           2: 1          [1, 3]
           3: 1.2        [3, 2]"""
    @test endswith(str(coset_table(presentations.G333, [])), "\n   ...")
end

@testset "Reidemeister-Schreier" begin
    for (name, counts) in [(:A3, (4, 6, 16)), (:G333, (9, 16, 52)),
      (:G24, (42, 34, 143))]   # G24: signed letters
        G = getfield(presentations, name)
        rs = reidemeister_schreier(G, G.sbgp)
        @test (rs.index, length(rs.edges), length(rs.rels)) == counts
        @test allunique(rs.rels)
        # the relators hold for the Schreier generators, in the regular
        # representation
        Q = perms(coset_table(G, Vector{Int}[]))
        t(x) = prod(Q[rs.word[x]]; init = one(Q[1]))
        val = [t(x) * Q[s] / t(x^rs.perms[s]) for (x, s) in rs.edges]
        ev(w) = prod((k > 0 ? val[k] : inv(val[-k]) for k in w);
          init = one(Q[1]))
        @test all(isidentity(ev(w)) for w in rs.rels)
    end
    # Nielsen-Schreier: a subgroup of index n in F_2 is free of rank n + 1
    F2 = (gens = [1, 2, 3, 4], invr = [3, 4, 1, 2],
      rels = Vector{Vector{Int}}[])
    for H in [[[1, 1], [2], [1, 2, 3]],
      [[1, 1, 1], [2], [1, 2, 3], [1, 1, 2, 3, 3]]]
        rs = reidemeister_schreier(F2, H)
        @test length(rs.edges) == rs.index + 1 && isempty(rs.rels)
    end
end
