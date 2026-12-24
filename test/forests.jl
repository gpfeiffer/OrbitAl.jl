##  Tests for src/forests.jl
using Test
import Random
using OrbitAl
using OrbitAl.forests
using OrbitAl.coxeter
using OrbitAl.streets

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Forests: the Descent Algebra of S_n" begin
    # the arrows as from the streets of A_(n-1), the dimension 2^(n-1) =
    # #vertices + #paths - #relations, and the numbers of minimal relations as
    # in [Bishop and Pfeiffer, J. Algebra 383 (2013), Table 1]
    nrel = Dict(6 => 1, 7 => 4, 8 => 11, 9 => 24, 10 => 48)
    for n in 1:10
        P = symmetricPresentation(n)
        n <= 7 && @test length(P.arrows) ==
            sum(values(descentQuiver(StreetSystem(CoxeterGp(cartanMat("A", n - 1)))).arrows); init = 0)
        @test length(P.vertices) + sum(length, values(P.paths); init = 0) -
              sum(values(P.allrelations); init = 0) == 2^(n - 1)
        @test sum(length, values(P.relations); init = 0) == get(nrel, n, 0)
    end
    # the arrows split a part into two distinct parts
    P = symmetricPresentation(4)
    @test sort([(a, P.vertices[s], P.vertices[t]) for (a, s, t) in P.arrows]) ==
          [((1, 2), [3, 1], [2, 1, 1]), ((1, 3), [4], [3, 1])]
    @test_throws ArgumentError symmetricPresentation(0)
end
