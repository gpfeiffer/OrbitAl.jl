##  Tests for src/unionfind.jl
using Test
import Random
using OrbitAl
using OrbitAl.unionfind
using OrbitAl.sparsevec          # SparseVec
using OrbitAl.modn
import OrbitAl.cyclotomics
import OrbitAl.cyclotomics: Cyc

const E3 = cyclotomics.E(3)

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Union-Find" begin
    n = 10
    pairs = [(1, 6), (4, 9), (6, 2), (8, 3), (9, 10), (2, 7), (3, 5)]
    forest = collect(1:n)
    @test [unite!(forest, i, j) for (i, j) in pairs] ==
      [6, 9, 2, 8, 10, 7, 5]
    @test unite!(forest, 7, 1) == 0
    @test classes(forest) == [[1, 2, 6, 7], [3, 5, 8], [4, 9, 10]]
    @test classes(forest) == [[i for i in 1:n if find(forest, i) == r]
      for r in 1:n if forest[r] == r]
    @test classes(forest, [10, 7, 2, 9]) == [[2, 7], [9, 10]]
    @test classes(forest, Int[]) == Vector{Int}[]
    @test [findfirst(c -> i in c, classes(forest)) for i in 1:n] ==
      classNumbers(forest)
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
        rels = [(SparseVec(rand(1:m) => rand([-2, -1, 1, 2])//1,
            rand(1:m) => 1//1), SparseVec(rand(1:m) => rand(1:3)//1))
          for _ in 1:20]
        parent = Dict{Int, SparseVec{Rational{Int}}}()
        for (u, w) in rels
            unite!(parent, u, w)
        end
        @test all(find(parent, u) == find(parent, w) for (u, w) in rels)
        @test all(!haskey(parent, j) for i in 1:m
          for j in find(parent, e(i)).poss)
    end
end

@testset "Union-Find with Unit Pivots" begin
    # over a field, every nonzero coefficient is a unit
    @test isunit(2//1) && !isunit(0//1)

    # integers: the only units are 1 and -1, and nothing becomes a Float64
    @test [isunit(c) for c in -2:2] == [false, true, false, true, false]
    e(i) = unitVec(Int, i)
    parent = Dict{Int, SparseVec{Int}}()
    # e_1 + 2 e_3 = 0: 2 is not a unit, so solve for e_1
    @test unite!(parent, e(1) + 2 * e(3), zero(e(1))) == 1
    @test parent[1] == -2 * e(3)
    # 2 e_4 = 0 cannot be solved
    @test unite!(parent, 2 * e(4), zero(e(1))) == -1
    @test !haskey(parent, 4)
    # e_3 = 3 e_2 + e_5: solved for e_5, the last position with a unit
    # coefficient
    @test unite!(parent, e(3), 3 * e(2) + e(5)) == 5
    @test find(parent, e(1)) == -2 * e(3)
    @test find(parent, e(5)) == e(3) - 3 * e(2)
    # a relation that follows from the earlier ones
    @test unite!(parent, e(1), -2 * e(3)) == 0
    @test find(parent, e(1) + 2 * e(3)) == zero(e(1))
    parent = Dict()
    @test unite!(parent, e(1) - e(2)) == 2 && parent[2] isa SparseVec{Int}
end

@testset "Eliminator" begin
    # random vectors v_1, ..., v_m: the combinations returned are right, and
    # the reduced rows are a reduced echelon form
    for T in (Rational{Int}, Zn{7}, Zn{101}), _ in 1:100
        m, n = rand(1:7), rand(1:6)
        vs = [SparseVec([T(rand(Bool) * rand(-3:3)) for _ in 1:n])
          for _ in 1:m]
        comb(c) = sum(c[k] * vs[k] for k in 1:m)
        E = Eliminator{T}()
        rels = [eliminate!(E, vs[k], unitVec(T, k)) for k in 1:m]
        ker, rows = kernel(vs), reducedRows(E)
        @test ker == filter(!isnothing, rels) && all(iszero ∘ comb, ker)
        @test spanDim(E) == length(rows) == m - length(ker)
        @test all(comb(c) == v for (v, c) in rows)
        pivots = [last(v.poss) for (v, _) in rows]
        @test issorted(pivots) && allunique(pivots)
        @test all(v[i] == T(i == last(v.poss)) for (v, _) in rows
          for i in pivots)
        @test all(inspan!(E, v) for v in vs) && spanDim(E) == length(rows)
        # the coordinates in terms of the vectors that were added
        E, base = Eliminator{T}(), SparseVec{T}[]
        for v in vs
            c, new = coordinates!(E, v, length(base) + 1)
            new && push!(base, v)
            @test v == sum(c[k] * base[k]
              for k in eachindex(base); init = zero(v))
        end
    end
    # over a ring, a vector without a unit coefficient
    @test_throws ArgumentError inspan!(Eliminator{Zn{6}}(),
      2 * unitVec(Zn{6}, 1))
    # an overflow leaves E as it was
    E, e1 = Eliminator{Rational{Int}}(), unitVec(Rational{Int}, 1)
    @test_throws OverflowError eliminate!(E, 1//typemax(Int) * e1, 3 * e1)
    @test spanDim(E) == 0 && !inspan!(E, e1) && inspan!(E, e1)
    # inverses of cyclotomic numbers keep the coefficient type
    C = Cyc{Rational{Int}}
    E, v = Eliminator{C}(), C(E3) * unitVec(C, 1) + 2 * unitVec(C, 2)
    @test !inspan!(E, v) && inspan!(E, C(E3) * v)
end

@testset "Linear Union-Find: echelon!" begin
    Z = Zn{12}   # a composite modulus, so there are non-units
    parent = Dict()

    ##  neither relation has a unit coefficient -- 2 and 3 both share a
    ##  factor with 12 -- so unite! can solve neither on its own
    r1 = SparseVec([1, 2], [Z(2), Z(3)])
    r2 = SparseVec([1, 2], [Z(3), Z(2)])
    @test unite!(parent, r1, zero(r1)) == -1
    @test unite!(parent, r2, zero(r2)) == -1

    ##  but a combination of them does: 2 r2 - 3 r1 = -5 e2, and -5 = 7 is a
    ##  unit mod 12.  As the pivot coefficient 2 is not a unit, it is added,
    ##  and then clears position 2 of r2: 7 r2 - 2 (7 e2) = 9 e1
    rels = [r1, r2]
    @test echelon!(parent, rels) == 2 &&
      rels[1:2] == [r1, SparseVec([1], [Z(9)])]
    @test SparseVec([2], [Z(7)]) in rels
    @test unite!(parent, rels[3], zero(rels[3])) == 2
    @test find(parent, rels[1]) == SparseVec([1], [Z(2)])
    @test find(parent, r2) == SparseVec([1], [Z(3)])

    ##  2 e1 and 3 e1 span all of Z/6 e1: neither may be dropped
    R = Zn{6}
    rels = [SparseVec([1], [R(2)]), SparseVec([1], [R(3)])]
    @test echelon!(Dict(), rels) == 0 && length(rels) == 2

    ##  over a field, one that collapses is dropped
    rels = [SparseVec([1, 2], [2//1, 3//1]), SparseVec([1, 2], [4//1, 6//1])]
    @test echelon!(Dict(), rels) == 0             # nothing new
    @test length(rels) == 1   # the second was 2 x the first
    @test echelon!(Dict(), rels) == 0

    ##  a unit is preferred as pivot, and replaces: no relation is added
    Y = Zn{8}
    rels = [SparseVec([1, 2], [Y(2), Y(1)]), SparseVec([1, 2], [Y(1), Y(1)])]
    @test echelon!(Dict(), rels) == 1
    @test rels == [SparseVec([2], [Y(7)]), SparseVec([1, 2], [Y(1), Y(1)])]

    ##  the span stays the same
    span(rels, T) = Set(sum(T(a) * r for (a, r) in zip(as, rels);
        init = zero(rels[1]))
      for as in Iterators.product(fill(0:modulus(T(1))-1, length(rels))...))
    for T in (Zn{6}, Zn{8}), _ in 1:50
        old = [SparseVec(T.(rand(0:7, 2))) for _ in 1:3]
        rels = copy(old)
        echelon!(Dict(), rels)
        length(rels) <= 5 && @test isempty(rels) ? all(iszero, old) :
          span(rels, T) == span(old, T)
    end

    ##  repeated passes come to an end
    for T in (Zn{8}, Zn{12}), _ in 1:50
        rels = [SparseVec(T.(rand(0:11, 3))) for _ in 1:3]
        @test any(_ -> echelon!(Dict(), rels) == 0, 1:20)
    end

    ##  the step needs commuting coefficients, and says so
    @test commutes(Z(1)) && commutes(2//1)
    @test !commutes("not a coefficient")
end
