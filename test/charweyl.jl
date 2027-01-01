##  Tests for src/charweyl.jl
using Test
using OrbitAl
using OrbitAl.chartab, OrbitAl.charweyl, OrbitAl.coxeter

@testset "Character Tables of Coxeter Groups" begin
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
    t = charTableCoxeter(CoxeterGp("E", 7))
    hd = ClassHead(sum(t.lens), t.lens, Vector{Int}[])
    # the names are unique; the reflection character, times the sign
    @test allunique(t.charnames) && !any(endswith("'"), t.charnames)
    @test t.charnames[[1, 2, 3, 4, 59, 60]] ==
      ["φ{1,0}", "φ{1,63}", "φ{7,1}", "φ{7,46}", "φ{512,11}", "φ{512,12}"]
    X = Int.(t.irrs)
    @test all(scalarProduct(hd, X[i, :], X[j, :]) == (i == j)
      for i in 1:60, j in 1:60)
    @test sort(X[:, 1]) == sort(repeat([1, 7, 15, 21, 21, 27, 35, 35, 56, 70,
      84, 105, 105, 105, 120, 168, 189, 189, 189, 210, 210, 216, 280, 280,
      315, 336, 378, 405, 420, 512], 2))

    # the names for other types, as in CHEVIE up to the order of the primes
    for (W, names) in [
      (CoxeterGp("A", 0), "{1,0}"),
      (CoxeterGp("B", 2), "{1,0} {1,2}' {1,2}'' {1,4} {2,1}"),
      (CoxeterGp("H", 3), "{1,0} {1,15} {3,1} {3,3} {3,6} {3,8} {4,3} " *
        "{4,4} {5,2} {5,5}"),
      (CoxeterGp("F", 4), "{1,0} {1,12}' {1,12}'' {1,24} {2,4}' {2,4}'' " *
        "{2,16}' {2,16}'' {4,1} {4,7}' {4,7}'' {4,8} {4,13} {6,6}' " *
        "{6,6}'' {8,3}' {8,3}'' {8,9}' {8,9}'' {9,2} {9,6}' {9,6}'' " *
        "{9,10} {12,4} {16,5}")]
        t = charTableCoxeter(W)
        @test t.charnames == "φ" .* split(names)
        _, reps, _ = coxeterClassHead(W)
        @test t.reps == reps && t.ords == order.(reps)
        d = charTable(W)
        @test Set(Set.(eachrow(t.irrs))) == Set(Set.(eachrow(d.irrs)))
        W.data[:rank] == 0 && continue
        # φ{r,1} is the reflection character, for W irreducible
        r = W.data[:rank]
        @test t.irrs[findfirst(==("φ{$r,1}"), t.charnames), :] ==
          exteriorPowers(W, reps)[1]
    end
end
