##  Tests for src/permutation.jl
using Test
import Random
using OrbitAl
using OrbitAl.permutation

Random.seed!(20261205)          # the random tests below are reproducible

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
    @test p^Int32(2) == p^2 && p^big(-4) == p^-1      # any Integer exponent
    @test p^typemin(Int) == p^big(typemin(Int)) && p^Int8(-128) == p^-128
    # and any Integer points
    @test Int32(1)^p == 1^p && Int8[1, 2]^p == [1, 2]^p
    @test p^1 == p && p^1 !== p                       # a copy, not p itself
    @test one(Perm, 3) == Perm(3)
    @test_throws MethodError one(Int, 3)       # no method for other types
    @test_throws ArgumentError Perm(-1)
    @test degree(Perm(0)) == 0 && order(Perm(0)) == 1
    # dotted operations take a permutation as a scalar
    @test (1:3) .^ p == (1:3)^p
    @test transpositions(3) .^ p == [t^p for t in transpositions(3)]
    @test transpositions(3) .* p == [t * p for t in transpositions(3)]
end

@testset "Cycle Operations" begin
    n = 10^5                                # one long cycle, no recursion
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
    # cycles that are not disjoint, also if they give a permutation
    for cs in ([[1, 2], [2, 3]], [[1, 2], [1, 2]], [[1, 2], [1, 2, 3]],
               [[1, 2, 3], [1, 3, 2]], [[1, 2], [1], [2]], [[1, 1]])
        @test_throws ArgumentError Perm(3, cs)
    end
    @test_throws BoundsError Perm(3, [[3, 4]])
    @test Perm(5, [[4, 1, 2], [3], Int[]]) == Perm([2, 4, 3, 1, 5])
    @test Perm(4, [1:3]) == Perm(4, [[1, 2, 3]]) && Perm(3, []) == Perm(3)
    @test all(Perm(9, cycles(p)) == p for p in [rand(Perm, 9) for _ in 1:20])
    @test cycles(Perm(4, [[1, 3]])) isa Vector{Vector{Int}}
end

@testset "Random and Identity Checks" begin
    @test shuffle! === Random.shuffle!                 # no clash with Random
    @test sort(shuffle!(Perm(8)).list) == 1:8
    # with a random number generator: the same seed, the same permutation
    rng() = Random.Xoshiro(1)
    @test rand(rng(), Perm, 20) == rand(rng(), Perm, 20)
    @test shuffle!(rng(), Perm(20)) == rand(rng(), Perm, 20)
    @test length(unique(rand(Perm, 3) for _ in 1:200)) == 6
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


@testset "Permutation Products" begin
    a = Perm([3, 8, 7, 2, 1, 4, 6, 9, 5])
    b = Perm([3, 2, 4, 8, 7, 9, 5, 6, 1])
    c = Perm([4, 6, 8, 3, 2, 5, 1, 7, 9])
    @test (a * b) * c == a * (b * c)
    @test (collect(1:9)^a)^b == collect(1:9)^(a * b)
end
