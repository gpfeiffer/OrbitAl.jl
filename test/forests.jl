##  Tests for src/forests.jl
using Test
using OrbitAl
using OrbitAl.forests
using OrbitAl.coxeter
using OrbitAl.streets

@testset "Forests: the Descent Algebra of S_n" begin
    # the dimension 2^(n-1) = #vertices + #paths - #relations, and the
    # numbers of minimal relations as in [Bishop and Pfeiffer, J. Algebra 383
    # (2013), Table 1]
    nrel = Dict(6 => 1, 7 => 4, 8 => 11, 9 => 24, 10 => 48)
    for n in 1:10
        P = symmetricPresentation(n)
        @test length(P.vertices) + sum(length, values(P.paths); init = 0) -
              sum(values(P.allrelations); init = 0) == 2^(n - 1)
        @test sum(length, values(P.relations); init = 0) == get(nrel, n, 0)
    end
    # as from the streets of A_(n-1): the numbers of arrows, and in each
    # block those of paths, minimal relations and all relations
    counts(P) = sort([(length(ps), length(get(P.relations, key, [])),
                       get(P.allrelations, key, 0))
                      for (key, ps) in P.paths])
    for n in 1:8
        P = symmetricPresentation(n)
        D = descentPresentation(StreetSystem(CoxeterGp("A", n - 1)))
        @test length(P.arrows) == length(D.arrows) && counts(P) == counts(D)
    end
    # the arrows split a part into two distinct parts
    P = symmetricPresentation(4)
    @test sort([(a, P.vertices[s], P.vertices[t])
                for (a, s, t) in P.arrows]) ==
          [((1, 2), [3, 1], [2, 1, 1]), ((1, 3), [4], [3, 1])]
    @test all(symmetricPresentation(k) == P for k in (Int8(4), big(4)))
    @test_throws ArgumentError symmetricPresentation(0)
end

@testset "Forests: the Relation for n = 6" begin
    P = symmetricPresentation(6)
    @test collect(keys(P.relations)) == [(11, 3)]
    splitsOf(path) = [P.arrows[i][1] for i in path]
    @test Dict(splitsOf(P.paths[(11, 3)][j]) => x
               for (j, x) in only(P.relations[(11, 3)])) ==
          Dict([(1, 5), (2, 3), (1, 2)] => -1, [(2, 4), (1, 3), (1, 2)] => 1)
end
