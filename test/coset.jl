##  Tests for src/coset.jl
using Test
import Random
using OrbitAl
using OrbitAl.coset, OrbitAl.simsgroup

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Cosets" begin
    # S7, with subgroups A5 and one fixing 1
    G = PermGp([Perm([2, 3, 4, 5, 6, 7, 1]), Perm([2, 1, 3, 4, 5, 6, 7])],
               Perm(7))
    A5 = PermGp([Perm([2, 3, 4, 5, 1, 6, 7]), Perm([2, 3, 1, 4, 5, 6, 7])],
                Perm(7))
    for H in [A5, PermGp([Perm([1, 2, 3, 4, 5, 7, 6])], Perm(7))]
        C = cosets(G, H)
        @test length(C) == sizeOfGroup(G) ÷ sizeOfGroup(H) && allunique(C)
        @test C == orbit(G.gens, Coset(H, G.one), onRight)    # same order
        # equal cosets, different representatives and subgroup objects:
        # equal hashes
        H2 = PermGp(reverse(H.gens), H.one)
        @test all(Coset(H2, h * c.element) == c &&
                  hash(Coset(H2, h * c.element)) == hash(c)
                  for c in C[1:20] for h in H.gens)
        # the element is the lexicographically smallest one of H g
        hs = elements(H)
        @test all(c.element.list == minimum((h * c.element).list for h in hs)
                  for c in C[1:20])
    end
    # M12 over a cyclic subgroup with an orbit of length 11 and a fixed
    # point: hashing by the images of the orbits would have only 12 values
    M = PermGp(OrbitAl.permgroups.m12, Perm(12))
    C = cosets(M, PermGp(M.gens[1:1], Perm(12)))
    @test length(C) == 8640 && allunique(C)
    @test length(unique(hash.(C))) == 8640
end

@testset "Random Subgroups" begin
    randPerm(n) = Perm(Random.randperm(n))
    for n in 1:5, _ in 1:10
        G = PermGp([randPerm(n) for _ in 1:2], Perm(n))
        H = PermGp([rand(G) for _ in 1:rand(0:2)], Perm(n))
        hs = elements(H)
        rightCoset(a) = Set(h * a for h in hs)
        @test allunique(rightCoset(c.element) for c in cosets(G, H))
        @test length(cosets(G, H)) * length(hs) == sizeOfGroup(G)
        for _ in 1:5
            a, b = rand(G), rand(G)
            @test (Coset(H, a) == Coset(H, b)) ==
                (rightCoset(a) == rightCoset(b))
            @test Coset(H, a) * b == Coset(H, a * b)
        end
    end
end

@testset "Hashing Classes and Cosets" begin
    S4 = PermGp([Perm([2, 3, 4, 1]), Perm([2, 1, 3, 4])], Perm(4))
    a, b = Perm([2, 1, 3, 4]), Perm([1, 2, 4, 3])
    @test a^S4 == b^S4 && hash(a^S4) == hash(b^S4)
    @test length(Set(conjClasses(S4))) == 5
    # S3 on 1:3
    H = PermGp([Perm([2, 1, 3, 4]), Perm([1, 3, 2, 4])], Perm(4))
    g = Perm([4, 1, 2, 3])
    c, d = Coset(H, g), Coset(H, Perm([2, 1, 3, 4]) * g)
    @test c == d && hash(c) == hash(d)
    @test length(Set(Coset(H, x) for x in elements(S4))) == 4
end

@testset "Arguments and Display" begin
    S4 = PermGp([Perm([2, 3, 4, 1]), Perm([2, 1, 3, 4])], Perm(4))
    H = PermGp([Perm([2, 1, 3, 4])], Perm(4))
    S3 = PermGp([Perm([2, 3, 1]), Perm([2, 1, 3])], Perm(3))
    trivial(n) = PermGp(Perm[], Perm(n))
    # not a subgroup, or of another degree
    @test_throws ArgumentError cosets(H, S4)
    @test_throws ArgumentError cosets(S4, S3)
    @test_throws ArgumentError cosets(S4, trivial(3))
    @test_throws ArgumentError Coset(H, Perm(3))
    @test_throws ArgumentError Coset(S3, Perm(3)) * Perm([1, 2, 4, 3])
    @test Coset(trivial(3), Perm(3)) != Coset(trivial(4), Perm(4))
    @test Coset(H, Perm(4)) != Coset(trivial(4), Perm(4))
    # equal subgroups of different types
    @test Coset(H, Perm(4)) == Coset(SimsGp(H.gens, H.one), H.gens[1])
    # the first coset does not share the identity of the group
    for K in (H, trivial(4))
        @test cosets(S4, K)[1].element == S4.one
        @test cosets(S4, K)[1].element.list !== S4.one.list
    end
    @test length(cosets(S4, trivial(4))) == 24
    # points fixed by the subgroup are no base points
    n = 2000
    c = Coset(PermGp([Perm(n, [[n - 1, n]])], Perm(n)), Perm(n))
    @test base(c.chain) == [n - 1, n]
    @test repr(Coset(H, H.gens[1])) == "Coset($H, Perm([1, 2, 3, 4]))"
end
