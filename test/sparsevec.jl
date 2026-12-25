##  Tests for src/sparsevec.jl
using Test
import Random
using OrbitAl
using OrbitAl.coxeter, OrbitAl.cyclotomics, OrbitAl.hecke, OrbitAl.modn
using OrbitAl.sparsevec

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Sparse Vectors" begin
    e(i) = unitVec(Rational{Int}, i)
    v = SparseVec(3 => 2//1, 1 => 1//1, 3 => 1//1)
    @test v.poss == [1, 3] && v.vals == [1, 3]
    @test v == e(1) + 3 * e(3)
    @test SparseVec(Rational{Int}[1, 0, 3]) == v
    @test SparseVec(Rational{Int}[1 0 3 0]) == v
    @test SparseVec(Rational{Int}[0 0 0]) == zero(v)
    @test v[3] == 3 && v[2] == 0 && v[7] == 0
    @test length(v) == 2
    @test dense(v, 4) == [1, 0, 3, 0] && SparseVec(dense(v, 3)) == v
    @test_throws BoundsError dense(v, 2)
    @test drop(v, 3) == e(1) && drop(v, 2) == v && iszero(drop(e(1), 1))
    @test drop(v, 1) + v[1] * e(1) == v
    for _ in 1:20    # addition agrees with dense addition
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
    # off the support, the zero of a coefficient: there is no zero(HElt)
    H = HeckeAlg(CoxeterGp("A", 2), 2//1)
    @test iszero(unitVec(H, 3)[2]) && isone(unitVec(H, 3)[3])
    @test dense(unitVec(H, 2), 3) == [zero(H), one(H), zero(H)]
    @test isempty(dense(zero(v), 0)) && dense(zero(v), 2) == [0, 0]
    T = Tw(H, 1)                    # scalars act from the left
    @test (T * (Tw(H, 2) * unitVec(H, 1)))[1] == Tw(H, 1, 2)
end

@testset "Constructors" begin
    # a common type for the coefficients
    v = SparseVec(1 => 1, 2 => 1//2)
    @test v isa SparseVec{Rational{Int}}
    @test v == SparseVec(1 => 1) + SparseVec(2 => 1//2)
    @test SparseVec(1 => 2//1, 2 => E(3)) isa SparseVec{<:Cyc}
    @test iszero(SparseVec(4 => 1, 4 => -1)) && iszero(SparseVec(1 => 0))
    # positions of any integer type, but positive
    @test SparseVec(Int32(2) => 1) == unitVec(Int, Int32(2)) ==
          SparseVec(2 => 1)
    @test v[Int32(2)] == 1//2 && drop(v, Int32(2)) == SparseVec(1 => 1)
    for i in (0, -1)
        @test_throws ArgumentError SparseVec(1 => 1, i => 1)
        @test_throws ArgumentError unitVec(Int, i)
    end
    @test_throws ArgumentError SparseVec()
    for _ in 1:20    # repeated positions, in any order
        ps = [rand(1:9) => rand(-2:2) for _ in 1:12]
        @test SparseVec(ps...) == sum(SparseVec(p) for p in ps)
    end
end

@testset "Scalars" begin
    v = SparseVec(1 => 3//1, 2 => 4//1)
    @test v * 2 == 2 * v == v + v && (v * 2) / 2 == v
    @test isempty(0 * v) && isempty(v * 0) && !isempty(v)
    @test 2 * zero(v) isa typeof(v) && zero(v) / 2 isa typeof(v)
    @test_throws DivideError v / 0
    @test iszero(SparseVec(1 => 1e-300) / 1e300)
    @test_throws MethodError (1, 2) * v
    for x in ([1, 2], v)
        @test_throws ArgumentError x * v
        @test_throws ArgumentError v / x
    end
    z = Zn{6}(2) * SparseVec(1 => Zn{6}(3), 2 => Zn{6}(1))   # a zero divisor
    @test z == SparseVec(2 => Zn{6}(2))
end

@testset "Hash" begin
    v, w = SparseVec(1 => Zn{7}(2)), SparseVec(1 => 2)
    @test v == w && !isequal(v, w) && length(Dict(v => 1, w => 1)) == 2
    v, w = SparseVec(1 => 2//1), SparseVec(1 => 2)
    @test isequal(v, w) && hash(v) == hash(w)
end
