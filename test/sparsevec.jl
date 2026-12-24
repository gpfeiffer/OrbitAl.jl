##  Tests for src/sparsevec.jl
using Test
import Random
using OrbitAl
using OrbitAl.sparsevec

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Sparse Vectors" begin
    e(i) = unitVec(Rational{Int}, i)
    v = SparseVec(3 => 2//1, 1 => 1//1, 3 => 1//1)
    @test v.poss == [1, 3] && v.vals == [1, 3]
    @test v == e(1) + 3 * e(3)
    @test SparseVec(Rational{Int}[1, 0, 3]) == v == SparseVec(Rational{Int}[1 0 3 0])
    @test SparseVec(Rational{Int}[0 0 0]) == zero(v)
    @test v[3] == 3 && v[2] == 0 && v[7] == 0
    @test length(v) == 2
    @test dense(v, 4) == [1, 0, 3, 0] && SparseVec(dense(v, 3)) == v
    @test_throws BoundsError dense(v, 2)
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
