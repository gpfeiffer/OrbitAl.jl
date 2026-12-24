##  Tests for src/charweyl.jl
using Test
import Random
using OrbitAl
using OrbitAl.chartab

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Character Tables from Characters" begin
    using OrbitAl.charweyl, OrbitAl.coxeter
    h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]])     # S3
    @test scalarProduct(h, [2, 0, -1], [2, 0, -1]) == 1
    @test inducedCyclic(h) == [[6, 0, 0], [3, 1, 0], [3, -1, 0], [2, 0, 2], [4, 0, -2]]
    @test induced(h, [2, 2], [1, 2], [1, -1]) == [3, -1, 0]
    @test symmetrizations(h, [2, 0, -1]) == ([3, 1, 0], [1, -1, 1])
    @test irreducibles(h, [[1, 1, 1], [3, 1, 0]]) == [[1, 1, 1], [1, -1, 1], [2, 0, -1]]
    # induced from cyclic subgroups alone: a sublattice of index 2, no norm 1
    @test isempty(irreducibles(h, inducedCyclic(h)))
    @test irreducibles(h, vcat([[1, 1, 1]], inducedCyclic(h))) == [[1, 1, 1], [1, -1, 1], [2, 0, -1]]
    # E6 against Dixon, with the classes matched by coxeterMinRep
    t = charTableE(6)
    W = t.group
    hd, reps, classOf = coxeterClassHead(W)
    @test reps == t.reps && hd.lens == t.lens
    d = charTable(W)
    col = [classOf(z) for z in d.reps]
    @test sort(col) == 1:25 && Set(eachrow(Int.(d.irrs))) == Set(eachrow(Int.(t.irrs[:, col])))
    # E7: orthonormal, with the degrees of W(E7)
    t = charTableE(7)
    hd, _, _ = coxeterClassHead(t.group)
    X = Int.(t.irrs)
    @test all(scalarProduct(hd, X[i, :], X[j, :]) == (i == j) for i in 1:60, j in 1:60)
    @test sort(X[:, 1]) == sort(repeat([1, 7, 15, 21, 21, 27, 35, 35, 56, 70, 84, 105, 105, 105, 120, 168, 189, 189, 189,
                                        210, 210, 216, 280, 280, 315, 336, 378, 405, 420, 512], 2))
end
