##  Tests for src/unionfind.jl
using Test
import Random
using OrbitAl
using OrbitAl.unionfind
using OrbitAl.sparsevec          # SparseVec
using OrbitAl.modn

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Union-Find" begin
    n = 10
    pairs = [(1, 6), (4, 9), (6, 2), (8, 3), (9, 10), (2, 7), (3, 5)]
    forest = collect(1:n)
    @test [unite!(forest, i, j) for (i, j) in pairs] == [6, 9, 2, 8, 10, 7, 5]
    @test unite!(forest, 7, 1) == 0
    @test classes(forest) == [[1, 2, 6, 7], [3, 5, 8], [4, 9, 10]]
    @test classes(forest) == [[i for i in 1:n if find(forest, i) == r] for r in 1:n if forest[r] == r]
    @test classes(forest, [10, 7, 2, 9]) == [[2, 7], [9, 10]]
    @test classes(forest, Int[]) == Vector{Int}[]
    @test [findfirst(c -> i in c, classes(forest)) for i in 1:n] == classNumbers(forest)
    # a labelled forest: 4 -> 3 -> 2 -> 1, with labels 9, 8, 7
    parent, label = [1, 1, 2, 3, 5], [0, 7, 8, 9, 0]
    @test find_with_labels(parent, label, 4) == (1, [9, 8, 7])
    @test find_with_labels(parent, label, 5) == (5, Int[])

    # linear: x_4 = x_1 + x_3, x_3 = 2 x_2, x_4 + x_5 = x_1
    e(i) = unitVec(Rational{Int}, i)
    parent = Dict{Int, SparseVec{Rational{Int}}}()
    @test unite!(parent, e(4), e(1) + e(3)) == 4
    @test unite!(parent, e(3), 2 * e(2)) == 3
    @test unite!(parent, e(4) + e(5), e(1)) == 5
    @test parent[5] == -2 * e(2)
    @test find(parent, e(4)) == e(1) + 2 * e(2)
    @test unite!(parent, e(5), -2 * e(2)) == 0

    # Union-Find is linear Union-Find for the relations e_i = e_j
    parent = Dict{Int, SparseVec{Rational{Int}}}()
    for (i, j) in pairs
        unite!(parent, e(i), e(j))
    end
    @test all(find(parent, e(i)) == e(find(forest, i)) for i in 1:n)

    # every relation holds in canonical form, and canonical forms are reduced
    m = 30
    for _ in 1:20
        rels = [(SparseVec(rand(1:m) => rand([-2, -1, 1, 2])//1, rand(1:m) => 1//1),
                 SparseVec(rand(1:m) => rand(1:3)//1)) for _ in 1:20]
        parent = Dict{Int, SparseVec{Rational{Int}}}()
        for (u, w) in rels
            unite!(parent, u, w)
        end
        @test all(find(parent, u) == find(parent, w) for (u, w) in rels)
        @test all(!haskey(parent, j) for i in 1:m for j in find(parent, e(i)).poss)
    end
end

# integers, whose only units are 1 and -1, as coefficients with non-units
struct Ints
    n::Int
end
Base.zero(::Type{Ints}) = Ints(0)
Base.one(::Type{Ints}) = Ints(1)
Base.iszero(a::Ints) = a.n == 0
Base.isone(a::Ints) = a.n == 1
Base.:+(a::Ints, b::Ints) = Ints(a.n + b.n)
Base.:-(a::Ints) = Ints(-a.n)
Base.:*(a::Ints, b::Ints) = Ints(a.n * b.n)
Base.:*(c::Int, a::Ints) = Ints(c * a.n)
Base.inv(a::Ints) = a                    # for the units 1 and -1
Base.broadcastable(a::Ints) = Ref(a)
OrbitAl.unionfind.isunit(a::Ints) = abs(a.n) == 1

@testset "Union-Find with Unit Pivots" begin
    # over a field, every nonzero coefficient is a unit
    @test isunit(2//1) && !isunit(0//1)

    e(i) = unitVec(Ints, i)
    parent = Dict{Int, SparseVec{Ints}}()
    # e_1 + 2 e_3 = 0: 2 is not a unit, so solve for e_1
    @test unite!(parent, e(1) + 2 * e(3), zero(e(1))) == 1
    @test parent[1] == -2 * e(3)
    # 2 e_4 = 0 cannot be solved
    @test unite!(parent, 2 * e(4), zero(e(1))) == -1
    @test !haskey(parent, 4)
    # e_3 = 3 e_2 + e_5: solved for e_5, the last position with a unit coefficient
    @test unite!(parent, e(3), 3 * e(2) + e(5)) == 5
    @test find(parent, e(1)) == -2 * e(3)
    @test find(parent, e(5)) == e(3) - 3 * e(2)
    # a relation that follows from the earlier ones
    @test unite!(parent, e(1), -2 * e(3)) == 0
    @test find(parent, e(1) + 2 * e(3)) == zero(e(1))
end

@testset "Linear Union-Find: echelon!" begin
    Z = Zn{12}                     # a composite modulus, so there are non-units
    parent = Dict()

    ##  neither relation has a unit coefficient -- 2 and 3 both share a factor
    ##  with 12 -- so unite! can solve neither on its own
    r1 = SparseVec([1, 2], [Z(2), Z(3)])
    r2 = SparseVec([1, 2], [Z(3), Z(2)])
    @test unite!(parent, r1, zero(r1)) == -1
    @test unite!(parent, r2, zero(r2)) == -1

    ##  but a combination of them does: 2 r2 - 3 r1 = -5 e2, and -5 = 7 is a
    ##  unit mod 12.  As the pivot coefficient 2 is not a unit, r2 is kept.
    rels = [r1, r2]
    @test echelon!(parent, rels) > 0 && rels[1:2] == [r1, r2]
    @test SparseVec([2], [Z(7)]) in rels
    @test unite!(parent, rels[3], zero(rels[3])) == 2
    @test find(parent, rels[1]) == SparseVec([1], [Z(2)])
    @test find(parent, rels[2]) == SparseVec([1], [Z(3)])

    ##  2 e1 and 3 e1 span all of Z/6 e1: neither may be dropped
    R = Zn{6}
    rels = [SparseVec([1], [R(2)]), SparseVec([1], [R(3)])]
    @test echelon!(Dict(), rels) == 0 && length(rels) == 2

    ##  over a field, a relation is replaced; one that collapses is dropped,
    ##  and a second pass changes nothing
    rels = [SparseVec([1, 2], [2//1, 3//1]), SparseVec([1, 2], [4//1, 6//1])]
    @test echelon!(Dict(), rels) == 1
    @test length(rels) == 1                       # the second was 2 x the first
    @test echelon!(Dict(), rels) == 0

    ##  the step needs commuting coefficients, and says so
    @test commutes(Z(1)) && commutes(2//1)
    @test !commutes("not a coefficient")
end
