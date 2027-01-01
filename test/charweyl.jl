##  Tests for src/charweyl.jl
using Test
using OrbitAl
using OrbitAl.chartab, OrbitAl.charweyl, OrbitAl.coxeter

@testset "Character Tables of Weyl Groups" begin
    # exterior powers: the last one is the sign; also for H3 and rank 0
    for W in (CoxeterGp("B", 3), CoxeterGp("H", 3), CoxeterGp("D", 4))
        hd, reps, _ = coxeterClassHead(W)
        ext = exteriorPowers(W, reps)
        @test ext[end] == [(-1)^coxeterLength(W, w) for w in reps]
        @test all(scalarProduct(hd, f, g) == (f == g) for f in ext, g in ext)
    end
    @test isempty(exteriorPowers(CoxeterGp("A", 0), [CoxeterGp("A", 0).one]))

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
