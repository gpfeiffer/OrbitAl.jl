##  Tests for src/hecke.jl
using Test
import Random
using OrbitAl
using OrbitAl.coxeter, OrbitAl.hecke
using OrbitAl.cyclotomics
using OrbitAl.modn
using OrbitAl.sparsevec
using OrbitAl.unionfind

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Hecke Algebras" begin
    let W = CoxeterGp("B", 3), len(w) = coxeterLength(W, w)
        @test all(OrbitAl.hecke.isRightDescent(W, w, s) ==
                  (len(w * W.gens[s]) < len(w))
                  for w in elements(W), s in 1:3)
    end
    for q in (2//1, 1//1, -1//1, 1//3)
        H = HeckeAlg(CoxeterGp(cartanMat("A", 2)), q)
        T1, T2, T0 = Tw(H, 1), Tw(H, 2), one(H)
        @test T1 * T1 == (q - 1) * T1 + q * T0          # quadratic relation
        @test T1 * T2 * T1 == T2 * T1 * T2 == Tw(H, 1, 2, 1)    # braids
        @test (T1 - q * T0) * (T1 + T0) == zero(H) == zero(T1)
        @test isone(T0) && iszero(T1 - T1) && T1 + T2 == T2 + T1
        @test inv(T1) == (1 / q) * T1 - (1 - 1 / q) * T0
        @test !isunit(T1 + T0) && isunit(T1 * T2) && isunit(3 * T0)
        @test !isunit(T1 + 5 * T0)        # a unit, but not a monomial
        h = 3 * Tw(H, 1, 2)
        @test inv(h) * h == T0 == h * inv(h)
    end
    H = HeckeAlg(CoxeterGp(cartanMat("A", 2)), 0//1)     # T_s is no unit
    @test !isunit(Tw(H, 1)) && isunit(2 * one(H))
    @test Tw(H, 1) * Tw(H, 1) == -Tw(H, 1)
    @test_throws ErrorException inv(Tw(H, 1))
    H = HeckeAlg(CoxeterGp(cartanMat("B", 3)), 2//1)
    w = Tw(H, 1, 2, 3, 2, 1, 2, 3, 2, 3)                # a long element
    @test inv(w) * w == one(H) == w * inv(w)
    @test (Tw(H, 1) * Tw(H, 2)) * Tw(H, 3) ==
          Tw(H, 1) * (Tw(H, 2) * Tw(H, 3))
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
    # T_1 + 1 is no unit
    @test unite!(parent, (T1 + T0) * e(2), zero(e(1))) == -1
    @test unite!(parent, (T1 + T0) * e(2) + T2 * e(4), e(1)) == 4
    @test find(parent, e(4)) == inv(T2) * (e(1) - (T1 + T0) * e(2))
    @test find(parent, T2 * e(3)) == (T2 * T1) * e(1)
    @test unite!(parent, T2 * e(4) + (T1 + T0) * e(2), e(1)) == 0
end

##  a field whose elements are not Numbers
struct Quot
    x::Rational{Int}
end
Base.:+(a::Quot, b::Quot) = Quot(a.x + b.x)
Base.:-(a::Quot) = Quot(-a.x)
Base.:-(a::Quot, b::Int) = Quot(a.x - b)
Base.:*(a::Quot, b::Quot) = Quot(a.x * b.x)
Base.:/(a::Quot, b::Quot) = Quot(a.x / b.x)
Base.inv(a::Quot) = Quot(inv(a.x))
Base.zero(::Quot) = Quot(0)
Base.one(::Quot) = Quot(1)
Base.iszero(a::Quot) = iszero(a.x)
Base.isone(a::Quot) = isone(a.x)

@testset "Parameters" begin
    W = CoxeterGp("A", 2)
    for q in (2, big(2), true, 2.0, Complex(2), 2.0 + 1im)
        @test_throws ArgumentError HeckeAlg(W, q)
    end
    # integral cyclotomics become elements of a field
    for q in (2 * E(1), E(3), 1 + E(4), Cyc{BigInt}(E(3)), Complex(2//1, 1),
              big(2)//1, Zn{7}(3), Quot(2))
        H = HeckeAlg(W, q)
        T1, h = Tw(H, 1), (q + q) * Tw(H, 1, 2)
        @test T1 * T1 == (q - 1) * T1 + q * one(H)
        @test isunit(h) && isone(inv(h) * h) && isone(h * inv(h))
        @test HeckeAlg(W, q) == H && hash(HeckeAlg(W, q)) == hash(H)
        @test T1 + Tw(HeckeAlg(W, q), 1) == T1 + T1
        @test T1 * H.q == H.q * T1 && (T1 * H.q) / H.q == T1
    end
    H = HeckeAlg(W, 2 * E(1))
    parent = Dict{Int, SparseVec{typeof(one(H))}}()
    e(i) = unitVec(H, i)
    @test unite!(parent, Tw(H, 1) * e(1), Tw(H, 2) * e(2)) == 2
    @test find(parent, Tw(H, 2) * e(2)) == Tw(H, 1) * e(1)
    # another group, another parameter, another type
    @test HeckeAlg(W, 2//1) != HeckeAlg(CoxeterGp("A", 2), 2//1)
    @test HeckeAlg(W, 2//1) != HeckeAlg(W, 3//1)
    @test HeckeAlg(W, 2//1) != HeckeAlg(W, big(2)//1)
end

@testset "Scalars and Powers" begin
    H = HeckeAlg(CoxeterGp("B", 3), 3//2)
    T1, h = Tw(H, 1), Tw(H, 1, 2, 3)
    @test T1 * 2 == 2 * T1 == T1 + T1 && (T1 * 2) / 2 == T1
    @test T1 / 3 == (1//3) * T1
    @test h^0 == one(H) && h^1 == h && h^2 == h * h && h^3 == h * h * h
    @test h^-1 == inv(h) && h^-2 * h^2 == one(H)
    @test (T1 + h)^0 == one(H) && (T1 + h)^2 == (T1 + h) * (T1 + h)
    @test iszero(zero(H)^2) && isone(zero(H)^0)
    @test_throws ErrorException (T1 + h)^-1
    # random elements: associative and distributive
    els = elements(H.W)
    word() = coxeterWord(H.W, rand(els))
    x() = sum(rand(-3:3) * Tw(H, word()...) for _ in 1:4)
    @test all(1:20) do _
        a, b, c = x(), x(), x()
        (a * b) * c == a * (b * c) && a * (b + c) == a * b + a * c
    end
end

@testset "Printing" begin
    H = HeckeAlg(CoxeterGp("A", 2), 2//1)
    T1, T2 = Tw(H, 1), Tw(H, 2)
    @test sprint(show, 2 * T1 - T2) == "2T1 + -T2"
    @test sprint(show, inv(T1)) == "-1//2 + (1//2)T1"
    @test sprint(show, zero(H)) == "0"
    H = HeckeAlg(CoxeterGp("A", 2), E(3))
    @test sprint(show, Tw(H, 1)^2) == "E(3) + (2*E(3)+E(3)^2)T1"
    H = HeckeAlg(CoxeterGp("A", 12), 2//1)
    @test sprint(show, Tw(H, 12) + Tw(H, 1, 2)) == "T12 + T1,2"
end
