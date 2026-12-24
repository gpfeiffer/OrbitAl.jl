##  Tests for src/coset.jl
using Test
import Random
using OrbitAl

Random.seed!(20261205)          # the random tests below are reproducible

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
