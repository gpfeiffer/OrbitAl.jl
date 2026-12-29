##  Tests for src/permgroup.jl
using Test
import Random
using OrbitAl
using OrbitAl.simsgroup
using OrbitAl.permgroups
using OrbitAl.coxeter

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Blocks" begin
    W = PermGp([Perm(6, [[1, 2]]), Perm(6, [[1, 3], [2, 4]]),
      Perm(6, [[1, 3, 5], [2, 4, 6]])], Perm(6))
    @test minimalBlocks(W, 1, 2) == [[1, 2], [3, 4], [5, 6]]
    @test minimalBlocks(W, 3, 1) == [[1, 2, 3, 4, 5, 6]]
    @test minimalBlocks(W, 2, 1) == [[1, 2], [3, 4], [5, 6]]
    D8 = PermGp([Perm([2, 3, 4, 1]), Perm([3, 2, 1, 4])], Perm(4))
    @test minimalBlocks(D8, 1, 3) == [[1, 3], [2, 4]] &&
      length(minimalBlocks(D8, 1, 2)) == 1
    @test blockSystem(D8) == [[2, 4], [1, 3]] && !isPrimitive(D8)
    @test isnothing(blockSystem(PermGp(transpositions(6), Perm(6)))) &&
      isPrimitive(PermGp(transpositions(6), Perm(6)))
    @test_throws ArgumentError minimalBlocks(D8, 1, 1)
    @test_throws ArgumentError minimalBlocks(
      PermGp([Perm(4, [[1, 2], [3, 4]])], Perm(4)), 1, 3)
    @test isPrimitive(SimsGp(permgroups.m24, Perm(24))) && !isPrimitive(W)
    @test !isPrimitive(PermGp([Perm(6, [[1, 2]]), Perm(6, [[4, 5]])],
      Perm(6)))   # intransitive
    # on 240 roots: the pairs {r, -r} are blocks
    E8 = CoxeterGp(cartanMat("E", 8))
    blocks = blockSystem(E8)
    @test !isnothing(blocks) &&
      all(B -> length(B) == length(blocks[1]), blocks) &&
      240 % length(blocks) == 0

    # transitivity on the domain 1:n
    @test isTransitive(W) && isTransitive(D8) && isTransitive(E8)
    @test isTransitive(SimsGp(permgroups.m24, Perm(24)))
    @test !isTransitive(PermGp([Perm(6, [[1, 2]]), Perm(6, [[4, 5]])],
      Perm(6)))
    # fixes 4
    S3 = PermGp([Perm([2, 1, 3, 4]), Perm([2, 3, 1, 4])], Perm(4))
    # primitive on its support only
    @test !isTransitive(S3) && !isPrimitive(S3)
    @test orbitsOfGroup(S3) == [[1, 2, 3], [4]] &&
      orbitsOfGroup(S3, support(S3)) == [[1, 2, 3]]
    @test !isTransitive(PermGp(Perm[], Perm(2)))   # trivial on 2 points
    T1 = PermGp(Perm[], Perm(1))   # trivial on 1 point
    @test isTransitive(T1) && isPrimitive(T1)
end

@testset "Normalizers and Sylow Subgroups" begin
    S6 = PermGp(transpositions(6), Perm(6))
    @test size(PermGp(Perm(6))) == 1 &&
      PermGp(Perm(6)) == PermGp([Perm(6)], Perm(6))
    s, t = Perm([2, 1, 3, 4, 5, 6]), Perm([1, 2, 4, 3, 5, 6])
    @test PermGp([s, t], Perm(6)) == PermGp([t, s, s * t], Perm(6))
    @test hash(PermGp([s, t], Perm(6))) == hash(PermGp([s * t, t], Perm(6)))
    for _ in 1:20   # equal groups hash alike, whatever their generators
        g, h = rand(S6), rand(S6)
        G = PermGp([g, h], Perm(6))
        K = PermGp([rand(G) for _ in 1:3], Perm(6))
        K == G && @test hash(K) == hash(G)
        @test hash(G) == hash(PermGp([h, g, g * h], Perm(6)))
    end
    @test elements(S6) == sort(orbit(S6.gens, S6.one, onRight))
    M11 = PermGp(OrbitAl.permgroups.m11, Perm(11))
    @test [size(sylowSubgroup(M11, p)) for p in (2, 3, 5, 11)] ==
      [16, 9, 5, 11]
    @test PermGp([s], Perm(6)) != PermGp([t], Perm(6))
    @test length(orbit_with_stabilizer(S6.gens, PermGp([s], Perm(6)),
      onPoints).list) == 15
    @test size(normalizer(S6, PermGp([s], Perm(6)))) == 48
    for (p, q, np) in [(2, 16, 45), (3, 9, 10), (5, 5, 36)]
        P = sylowSubgroup(S6, p)
        @test size(P) == q && size(S6) ÷ size(normalizer(S6, P)) == np
    end
    @test size(sylowSubgroup(SimsGp(permgroups.m11, Perm(11)), 2)) == 16
end

@testset "Sylow Subgroups: p must be a prime" begin
    V4 = PermGp([Perm([2, 1, 4, 3]), Perm([3, 4, 1, 2])], Perm(4))
    @test_throws ArgumentError sylowSubgroup(V4, 4)
    @test size(sylowSubgroup(V4, 2)) == 4
    @test_throws ArgumentError sylowSubgroup(SimsGp(V4.gens, V4.one), 4)
end

@testset "Group Orders beyond Int" begin
    # 53# > 2^63
    ps = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]
    n, starts = sum(ps), cumsum([1; ps[1:end-1]])
    gens = [Perm(n, [collect(s:s+p-1)]) for (s, p) in zip(starts, ps)]
    @test size(PermGp(gens, Perm(n))) == size(SimsGp(gens, Perm(n))) ==
      prod(big.(ps))
    @test OrbitAl.modn.ppart(big(2)^70 * 3, 2) == big(2)^70
end

@testset "Zuppos" begin
    @test [n for n in 1:30 if isPrimePower(n)] ==
      [2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29]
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
    evaluate(G, w) =
      prod((k > 0 ? G.gens[k] : inv(G.gens[-k]) for k in w); init = G.one)
    S5 = PermGp(transpositions(5), Perm(5))
    @test all(evaluate(S5, wordOfElement(S5, a)) == a for a in elements(S5))
    D10 = PermGp([Perm([2, 3, 4, 5, 1]), Perm([1, 5, 4, 3, 2])], Perm(5))
    @test all(isnothing(wordOfElement(D10, a)) == !(a in D10)
      for a in elements(S5))
    M24 = PermGp(permgroups.m24, Perm(24))
    a = randomGroupElement(M24)
    @test evaluate(M24, wordOfElement(M24, a)) == a
    @test isnothing(wordOfElement(M24, Perm(24, [[1, 2]])))
end

@testset "Trivial Groups and Other Degrees" begin
    S4 = PermGp([Perm([2, 3, 4, 1]), Perm([2, 1, 3, 4])], Perm(4))
    for T in (PermGp(Perm(4)), PermGp([Perm(4)], Perm(4)))
        @test last_moved(T) == 0
        @test normalizer(T, S4) == T && normalizer(S4, T) == S4
    end
    @test PermGp(Perm(3)) != PermGp(Perm(4))
    @test PermGp(Perm(4)) == PermGp([Perm(4)], Perm(4))

    # a permutation of another degree is not an element
    for G in (S4, SimsGp(S4.gens, S4.one)), n in (3, 5)
        @test !(Perm(n) in G) && !(Perm(n, [[1, 2]]) in G)
    end
    @test isnothing(wordOfElement(S4, Perm(5)))

    @test size(cyclicGroup(1)) == 1
    @test_throws ArgumentError cyclicGroup(0)
    @test_throws ArgumentError cyclicGroup(-1)
end

@testset "Subgroups" begin
    S4 = PermGp([Perm([2, 3, 4, 1]), Perm([2, 1, 3, 4])], Perm(4))
    subs = subgroups(S4)
    @test length(subs) == 30 && allunique(Set.(elements.(subs)))
    @test all(U -> all(in(S4), U.gens), subs)
    @test sum(size, subgpClasses(S4)) == 30 && length(subgpClasses(S4)) == 11
end

@testset "Groups with a Stabilizer Chain" begin
    gens, C2 = transpositions(4), [Perm([2, 1, 3, 4])]
    S4, B3 = SimsGp(gens, Perm(4)), CoxeterGp(cartanMat("B", 3))
    for H in (PermGp(C2, Perm(4)), SimsGp(C2, Perm(4)))
        @test size(normalizer(S4, H)) == 4
        @test size(H^S4) == 6
    end
    @test size(normalizer(B3, B3)) == 48 && size(B3^B3) == 1
    a = Perm([4, 3, 1, 2])
    # involutions
    @test prod(gens[k] for k in abs.(wordOfElement(S4, a))) == a
end

@testset "Generators and Identity" begin
    for Gp in (PermGp, SimsGp)
        @test_throws ArgumentError Gp([Perm([2, 3, 1])], Perm(2))
        @test_throws ArgumentError Gp([Perm([2, 1])], Perm(3))

        # an element can be changed in place without changing the group
        for gens in ([Perm([2, 1, 3, 4])], Perm[])
            G = Gp(gens, Perm(4))
            for a in [elements(G); [rand(G) for _ in 1:5]]
                a.list .= [2, 3, 4, 1]
            end
            @test G.one == Perm(4)
        end
    end
end
