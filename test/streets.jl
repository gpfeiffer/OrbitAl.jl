##  Tests for src/streets.jl
using Test
import Random
using OrbitAl
using OrbitAl.streets
using OrbitAl.coxeter

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Streets and Descent Algebras" begin
    # numbers of streets as in [Pf09, Table 1], and arrows of the quiver of
    # Sigma(W) as in [Pf09, Figure 6 and Tables 2-4] for A_3, A_5, B_6, D_6
    for (series, n, nrs, xi, sigma) in [
            ("A", 3, 27, 8, 2), ("A", 5, 536, 36, 9),
            ("B", 4, 136, 30, 4), ("B", 6, 3720, 318, 28),
            ("D", 4, 123, 33, 5), ("D", 6, 3417, 418, 30),
            ("F", 4, 136, 28, 4), ("E", 6, 3347, 141, 19)]
        X = StreetSystem(CoxeterGp(cartanMat(series, n)))
        @test nrAlleys(X) ==
            factorial(n) * sum(2^l // factorial(l) for l in 0:n)
        @test nrStreets(X) == nrs
        q = xiQuiver(X)
        # ispath: [Pf09, Conjecture 6.14]
        @test q.ispath && sum(values(q.arrows)) == xi
        s = descentQuiver(X)
        @test s.dimrad == 2^n - nrShapes(X)
        @test sum(values(s.arrows)) == sigma
    end
    X = StreetSystem(CoxeterGp(cartanMat("A", 3)))
    @test sort(length.(shapeReps(X))) == [0, 1, 2, 2, 3]

    # presentations: the numbers of relations [Pf09, Section 10], and the
    # dimension 2^n = #shapes + #paths - #relations
    for (series, n, nrel) in [("A", 4, 0), ("A", 5, 1), ("B", 5, 0),
                              ("B", 6, 1), ("D", 5, 0), ("D", 6, 3)]
        X = StreetSystem(CoxeterGp(cartanMat(series, n)))
        for mode in (:orthogonal, :streets)
            R = descentPresentation(X; arrows = mode)
            @test length(R.arrows) == sum(values(descentQuiver(X).arrows))
            @test sum(length, values(R.relations); init = 0) == nrel
            @test nrShapes(X) + sum(length, values(R.paths)) -
                  sum(values(R.allrelations); init = 0) == 2^n
        end
    end
    # the numbers of relations for Sigma(S_n), n = 6, 7, 8, as in [Bishop and
    # Pfeiffer, J. Algebra 383 (2013), Table 1]
    for (n, nrel) in [(6, 1), (7, 4), (8, 11)]
        X = StreetSystem(CoxeterGp(cartanMat("A", n - 1)))
        R = descentPresentation(X)
        @test sum(length, values(R.relations)) == nrel
    end
    # the canonical arrows give the relations of [Pf09, Table 4] with
    # coefficients +-1
    R = descentPresentation(StreetSystem(CoxeterGp(cartanMat("D", 6))))
    @test all(abs(c) == 1 for rs in values(R.relations) for r in rs
              for c in values(r))
    @test_throws ArgumentError descentPresentation(X; arrows = :other)
    # the relations are in reduced echelon form, also when a new vector
    # involves an earlier pivot below its own
    @test OrbitAl.streets.echelon([Dict(2 => 1), Dict(2 => 1, 3 => 1)]) ==
          [Dict(2 => 1), Dict(3 => 1)]
end

##  the numbers of shapes, arrows and relations of the descent algebra, by
##  descentPresentation with both kinds of arrows
function quiverNumbers(C)
    X = StreetSystem(CoxeterGp(C))
    n = size(C, 1)
    @test xiQuiver(X).ispath
    @test descentQuiver(X).dimrad == 2^n - nrShapes(X)
    numbers = map((:orthogonal, :streets)) do mode
        R = descentPresentation(X; arrows = mode)
        @test nrShapes(X) + sum(length, values(R.paths); init = 0) -
              sum(values(R.allrelations); init = 0) == 2^n
        (nrShapes(X), length(R.arrows),
         sum(length, values(R.relations); init = 0))
    end
    @test numbers[1] == numbers[2]
    return numbers[1]
end

##  the Cartan matrix of a direct product
directSum(A, B) = [A zeros(Int, size(A, 1), size(B, 1));
                   zeros(Int, size(B, 1), size(A, 1)) B]

@testset "Streets of Direct Products" begin
    types = [("A", 1), ("A", 3), ("A", 5), ("B", 2), ("H", 3), ("H", 4)]
    C = Dict(t => cartanMat(t...) for t in types)
    numbers = Dict(t => quiverNumbers(C[t]) for t in types)
    @test numbers[("H", 3)] == (6, 2, 0) && numbers[("H", 4)] == (10, 6, 0)

    # the descent algebra of W1 x W2 is the tensor product: an arrow of one
    # factor at each vertex of the other, and also the relations of each
    # factor; and each pair of arrows, one from each factor, commutes
    for (t, u) in [(("A", 1), ("A", 1)), (("A", 3), ("A", 3)),
                   (("A", 3), ("B", 2)), (("A", 5), ("A", 1)),
                   (("H", 3), ("A", 3))]
        (v1, a1, r1), (v2, a2, r2) = numbers[t], numbers[u]
        @test quiverNumbers(directSum(C[t], C[u])) ==
            (v1 * v2, a1 * v2 + v1 * a2, r1 * v2 + v1 * r2 + a1 * a2)
    end

    # rank 0, and a rank with too many alleys
    X = StreetSystem(CoxeterGp(zeros(Int, 0, 0)))
    @test (nrAlleys(X), nrStreets(X), nrShapes(X)) == (1, 1, 1)
    @test isempty(descentPresentation(X).arrows)
    @test_throws ArgumentError StreetSystem(CoxeterGp(cartanMat("A", 12)))
end
