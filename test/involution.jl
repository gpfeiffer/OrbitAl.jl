##  Tests for src/involution.jl
using Test
import Random
using OrbitAl
using OrbitAl.coxeter, OrbitAl.involution

Random.seed!(20261225)          # the random tests below are reproducible

@testset "Involutions" begin
    for (series, n) in [("A", 4), ("B", 4), ("D", 4), ("F", 4), ("H", 3)]
        W = CoxeterGp(series, n)
        invs = Set(x for x in elements(W) if isone(x * x))
        @test Set(involutions(W)) == invs
        C = involutionClasses(W)
        @test Set(C) == Set(c for c in conjClasses(W) if isone(c.elts[1]^2))
        @test sum(size, C) == length(invs) && allunique(C)
        # with and without a table of classes
        classOf = Dict()
        @test all(onInvolutionClasses(c, a, classOf).elts ==
                  onInvolutionClasses(c, a).elts
                  for c in C for a in reflections(W)[1:4])
        @test all(u in c for (u, c) in classOf)
    end
    # an action of words in s and t, not of the group
    W = CoxeterGp("A", 2)
    s, t = W.gens
    act(word) = foldl(onInvolutions, word; init = W.one)
    @test s * t * s == t * s * t
    @test act([s, t, s]) == t && act([t, s, t]) == s
    # by an element of order 3, not all in the orbit are involutions
    a = Perm([2, 3, 1])
    @test onInvolutions(Perm(3), a) == a
    # Coxeter groups only
    S4 = PermGp([Perm([2, 3, 4, 1]), Perm([2, 1, 3, 4])], Perm(4))
    @test_throws MethodError involutions(S4)
    @test_throws MethodError involutionClasses(S4)
end

@testset "Longest Involution Prefixes" begin
    for (series, n) in [("A", 4), ("B", 4), ("D", 4), ("F", 4), ("H", 3)]
        W = CoxeterGp(series, n)
        for w in elements(W)               # against all involution prefixes
            u = longestInvolutionPrefix(W, w)
            I = [t for t in prefixes(W, w) if isone(t * t)]
            l = maximum(coxeterLength(W, t) for t in I)
            @test isone(u * u) && u in I && coxeterLength(W, u) == l
            @test count(t -> coxeterLength(W, t) == l, I) == 1
            @test u == leftRightMeet(W, w^-1, w)
        end
    end
    W = CoxeterGp("E", 8)
    for _ in 1:20
        w = rand(W)
        u = longestInvolutionPrefix(W, w)
        @test u == leftRightMeet(W, w^-1, w)
        @test isone(u * u) && coxeterLength(W, u) +
            coxeterLength(W, u * w) == coxeterLength(W, w)
    end
    # -1 on the roots of A2 is not in W
    W = CoxeterGp("A", 2)
    for w in [Perm([4, 5, 6, 1, 2, 3]), Perm([2, 1, 3, 4, 5, 6])]
        @test_throws ArgumentError longestInvolutionPrefix(W, w)
    end
end
