##  Tests for src/charweyl.jl
using Test
import Random
using OrbitAl
using OrbitAl.chartab
using OrbitAl.cyclotomics

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Character Tables from Characters" begin
    using OrbitAl.charweyl, OrbitAl.coxeter
    h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]])     # S3
    @test scalarProduct(h, [2, 0, -1], [2, 0, -1]) == 1
    @test inducedCyclic(h) ==
      [[6, 0, 0], [3, 1, 0], [3, -1, 0], [2, 0, 2], [4, 0, -2]]
    @test induced(h, [2, 2], [1, 2], [1, -1]) == [3, -1, 0]
    @test symmetrizations(h, [2, 0, -1]) == ([3, 1, 0], [1, -1, 1])
    @test irreducibles(h, [[1, 1, 1], [3, 1, 0]]) ==
      [[1, 1, 1], [1, -1, 1], [2, 0, -1]]
    # induced from cyclic subgroups alone: a sublattice of index 2, no norm
    # 1; the irreducibles are the only completion by the dual lattice
    X3 = [[1, 1, 1], [1, -1, 1], [2, 0, -1]]
    @test irreducibles(h, inducedCyclic(h)) == X3
    cands = inducedCyclic(h)
    @test !OrbitAl.charweyl.latticeRound!(h, Vector{Int}[], cands)
    @test length(cands) == 3 && all(x -> scalarProduct(h, x, x) > 1, cands)
    @test map(Set, completions(h, Vector{Int}[], cands)) == [Set(X3)]
    @test isempty(completions(h, [[1, 1, 1]], cands))         # rank 3, not 2
    @test adams(h, [2, 0, -1], 3) == [2, 0, 2]
    # the vectors of norm 2 of the hexagonal lattice, up to sign
    @test sort(OrbitAl.charweyl.shortVectors([2 1; 1 2], 2)) ==
      [[-1, 1], [0, 1], [1, 0]]
    @test irreducibles(h, vcat([[1, 1, 1]], inducedCyclic(h))) ==
      [[1, 1, 1], [1, -1, 1], [2, 0, -1]]
    # the rows of a matrix; the identity must come first; lengths,
    # integrality
    @test irreducibles(h, eachrow([1 1 1; 3 1 0])) ==
      [[1, 1, 1], [1, -1, 1], [2, 0, -1]]
    @test_throws ArgumentError irreducibles(ClassHead(6, [3, 1, 2],
      [[2, 1], [2], [2, 3, 3]]), [[1, 1, 1]])
    @test_throws ArgumentError induced(h, [2, 2], [1], [1, -1])
    @test_throws ErrorException symmetrizations(h, [1, 0, 0])
    @test_throws OverflowError symmetrizations(h, [2^32, 0, 0])
    @test_throws BoundsError scalarProduct(h, Cyc{Int}.([1, 1]),
      Cyc{Int}.([1, 1, 1]))
    # large groups: the 5-cycles of S20, with centralizer order 5 * 15!
    N, z = factorial(20), 5 * factorial(15)
    @test [v[1] for v in inducedCyclic(ClassHead(N, [1, N ÷ z],
      [[1], [1, 2, 2, 2, 2]]))] == [N, N ÷ 5, N ÷ 5 * 4]

    # exterior powers: the last one is the sign; also for H3 and rank 0
    for W in (CoxeterGp("B", 3), CoxeterGp("H", 3), CoxeterGp("D", 4))
        hd, reps, _ = coxeterClassHead(W)
        ext = exteriorPowers(W, reps)
        @test ext[end] == [(-1)^coxeterLength(W, w) for w in reps]
        @test all(scalarProduct(hd, f, g) == (f == g) for f in ext, g in ext)
    end
    @test isempty(exteriorPowers(CoxeterGp("A", 0), [CoxeterGp("A", 0).one]))

    # the reduction with irrational values: A5 from three sums of characters
    A5 = PermGp([Perm(5, [[1, 2, 3]]), Perm(5, [[1, 2, 3, 4, 5]])], Perm(5))
    t = charTable(A5)
    ha = ClassHead(60, t.lens, Vector{Int}[])
    X = [t.irrs[i, :] for i in 1:5]
    irr = [X[1]]
    cands = [X[1] + X[2] + X[4], X[4] + X[5], X[2] + X[4] + X[5]]
    OrbitAl.charweyl.sweep!(ha, irr, cands)
    @test length(irr) == 1 && OrbitAl.charweyl.latticeRound!(ha, irr, cands)
    @test Set(irr) == Set(X) && isempty(cands)

    # completions with irrational values: C3, from a sublattice of index 2
    h3 = ClassHead(3, [1, 1, 1], [[1], [1, 2, 3], [1, 3, 2]])
    w = E(3)
    X = [Cyc{Int}[1, 1, 1], Cyc{Int}[1, w, w^2], Cyc{Int}[1, w^2, w]]
    sets = completions(h3, [X[1]], [X[2] + X[3], X[2] - X[3]])
    @test map(Set, sets) == [Set(X[2:3])]
    @test OrbitAl.charweyl.divideExact([2w, Cyc(4)], 2) == [w, 2]
    @test isnothing(OrbitAl.charweyl.divideExact([2w, Cyc(3)], 2))

    # the steps of `irreducibles`, as reported with `verbose = true`
    function steps(args...; kwargs...)
        mktemp() do _, io
            irr = redirect_stdout(io) do
                irreducibles(args...; verbose = true, kwargs...)
            end
            seekstart(io)
            return irr, readlines(io)
        end
    end
    triv = [[1, 1, 1]]
    irr, out = steps(h, triv; extra = [[3, 1, 0]])
    @test irr == X3 && out == [
      "from the characters given: 1 irreducibles",
      "with tensor products and symmetrizations: 1 irreducibles",
      "with Adams operations: 1 irreducibles",
      "with the extra characters: 2 irreducibles",
      "with tensor products and symmetrizations: 3 irreducibles"]
    irr, out = steps(h, inducedCyclic(h))
    @test irr == X3 && out[end] == "with LLL: 3 irreducibles"
    irr, out = steps(h, triv)          # not enough: two are missing
    @test irr == triv &&
      out[end] == "from the dual lattice, 0 ways: 1 irreducibles"

    # LLL with dependent vectors: the even sublattice of Z^2, from five
    # vectors, one of them 0; the Gram matrix is reduced, of determinant 4
    vs = [big.(v) for v in ([2, 0], [0, 2], [1, 1], [3, 3], [0, 0])]
    b = OrbitAl.charweyl.lll(vs, vs, 1)
    @test length(b) == 2 && sort([sum(x .* x) for x in b]) == [2, 2] &&
      abs(b[1][1] * b[2][2] - b[1][2] * b[2][1]) == 2
    @test_throws ErrorException OrbitAl.charweyl.lll(vs, vs, 3)

    # E6 against Dixon, with the classes matched by coxeterMinRep
    t = charTableE(6)
    W = t.group
    hd, reps, classOf = coxeterClassHead(W)
    @test reps == t.reps && hd.lens == t.lens
    d = charTable(W)
    col = [classOf(z) for z in d.reps]
    @test sort(col) == 1:25 &&
      Set(eachrow(Int.(d.irrs))) == Set(eachrow(Int.(t.irrs[:, col])))
    # E7: orthonormal, with the degrees of W(E7)
    t = charTableE(7)
    hd, _, _ = coxeterClassHead(t.group)
    X = Int.(t.irrs)
    @test all(scalarProduct(hd, X[i, :], X[j, :]) == (i == j)
      for i in 1:60, j in 1:60)
    @test sort(X[:, 1]) == sort(repeat([1, 7, 15, 21, 21, 27, 35, 35, 56, 70,
      84, 105, 105, 105, 120, 168, 189, 189, 189, 210, 210, 216, 280, 280,
      315, 336, 378, 405, 420, 512], 2))
end
