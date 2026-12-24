##  Tests for src/coxeter.jl
using Test
import Random
using OrbitAl
using OrbitAl.coxeter
using OrbitAl.presentations
using OrbitAl.enumerator

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Coxeter Presentations" begin
    for (series, n) in [("A", 3), ("B", 3), ("C", 3), ("D", 4), ("F", 4)]
        G = OrbitAl.coxeter.coxeterPresentation(series, n)
        @test coset_table(G, Vector{Int}[]).active == sizeOfGroup(CoxeterGp(cartanMat(series, n)))
        @test coxeterMat(series, n) == transpose(coxeterMat(series, n))
        @test CoxeterGp(series, n).gens == CoxeterGp(cartanMat(series, n)).gens
    end
    @test coxeterMat("B", 2) == [1 4; 4 1] && coxeterMat("F", 4)[3, 4] == 4
    for (series, n, m) in [("H", 3, ()), ("I", 2, (7,)), ("I", 2, (8,))]
        G = OrbitAl.coxeter.coxeterPresentation(series, n, m...)
        @test coset_table(G, Vector{Int}[]).active == sizeOfGroup(CoxeterGp(series, n, m...))
    end
end

@testset "Non-crystallographic Types" begin
    using OrbitAl.coxeter, OrbitAl.cyclotomics
    tau = -(E(5)^2 + E(5)^3)
    @test cartanMat("H", 3) == [2 -tau 0; -tau 2 -1; 0 -1 2]
    @test cartanMat("H", 2) == cartanMat("I", 2, 5)                  # H2 = I2(5), as in CHEVIE
    @test coxeterMat("H", 4) == [1 5 2 2; 5 1 3 2; 2 3 1 3; 2 2 3 1]
    # order, positive roots, Coxeter number, classes; the degrees 2, 6, 10 and 2, 12, 20, 30
    for (n, size, N, h, k, degs) in [(3, 120, 15, 10, 10, [2, 6, 10]), (4, 14400, 60, 30, 34, [2, 12, 20, 30])]
        W = CoxeterGp("H", n)
        @test (sizeOfGroup(W), W.data[:N], coxeterNumber(W)) == (size, N, h)
        @test length(coxeterConjugacyClasses(W)) == k
        @test poincareByChain(W) == reduce(conv, qint.(degs))
    end
    for m in 2:13
        W = CoxeterGp("I", 2, m)
        @test (sizeOfGroup(W), W.data[:N], coxeterNumber(W)) == (2m, m, m)
        @test coxeterMat("I", 2, m) == [1 m; m 1]
        @test length(coxeterConjugacyClasses(W)) == (isodd(m) ? (m + 3) ÷ 2 : (m + 6) ÷ 2)
    end
    @test cartanMat("I", 2, 3) == cartanMat("A", 2) && cartanMat("I", 2, 4) == cartanMat("C", 2)
    @test cartanMat("I", 2, 6) == [2 -1; -3 2]
    for args in [("I", 2), ("I", 3, 5), ("I", 2, 1), ("H", 1), ("H", 5)]
        @test_throws ArgumentError cartanMat(args...)
    end
    @test_throws ArgumentError coxeterMat([2 -1; -4 2])     # affine A1: s_1 s_2 of infinite order
end

@testset "Parabolic complements" begin
    using OrbitAl.coxeter, OrbitAl.permgroup
    # N_W(W_J) = W_J ⋊ N_J, for one J in each shape: the generators
    # stabilize J, the ears are involutions, and the orders multiply,
    # against `normalizer`
    for (series, n) in [("A", 3), ("B", 3), ("D", 4), ("F", 4)]
        W = CoxeterGp(series, n)
        for J in first.(shapes(W))
            c = parabolicComplement(W, J)
            gens = collect(union(c.ears, c.eyes))
            @test all(g -> sort([j^g for j in J]) == J, gens)
            @test all(x -> isidentity(x * x), c.ears)
            WJ = PermGp(W.gens[J], W.one)
            @test size(WJ) * size(PermGp(gens, W.one)) ==
                  size(normalizer(W, WJ))
        end
    end
    # eyes: in D4 only for the shape of type A2, one eye and no ears
    W = CoxeterGp("D", 4)
    eyed(W) = [J for J in first.(shapes(W))
               if !isempty(parabolicComplement(W, J).eyes)]
    @test eyed(W) == [[1, 3]]
    c = parabolicComplement(W, [1, 3])
    @test isempty(c.ears) && order(only(c.eyes)) == 2
    @test length(eyed(CoxeterGp("E", 6))) == 1
end

@testset "Subsets J in any form" begin
    using OrbitAl.coxeter
    for (series, n) in [("A", 3), ("B", 4), ("D", 4)]
        W = CoxeterGp(series, n)
        @test shape(W, 1:2) == shape(W, [2, 1]) == shape(W, [1, 2])
        for f in (shape, shape_with_edges, shape_with_transversal, parabolicComplement)
            @test f(W, [3, 1]) == f(W, [1, 3])
        end
        # the transversal of a shape: J^reps[i] == list[i]
        o = shape_with_transversal(W, [3, 1])
        @test all(sort([1, 3] .^ Ref(r)) == K for (K, r) in zip(o.list, o.reps))
    end
end

@testset "Words, display and input" begin
    using OrbitAl.coxeter
    W = CoxeterGp("B", 4)
    for w in [rand(W) for _ in 1:20]
        word = coxeterWord(W, w)
        @test length(word) == coxeterLength(W, w) && permCoxeterWord(W, word) == w
        @test all(OrbitAl.coxeter.isRightDescent(W, w, s) ==
                  (coxeterLength(W, w * W.gens[s]) < length(word)) for s in 1:4)
    end
    # not in W: of the right degree, but no product of generators
    A = CoxeterGp("A", 3)
    @test_throws ArgumentError coxeterWord(A, Perm(12, [[1, 7, 8]]))
    @test_throws ArgumentError coxeterWord(A, Perm(12, [[1, 2]]))
    @test repr("text/plain", W) == "CoxeterGp(rank 4, 16 reflections)"
    @test_throws ArgumentError CoxeterGp([2.0 -1.0; -1.0 2.0])
    @test_throws ArgumentError coxeterMat([2.0 -1.0; -1.0 2.0])
end

@testset "Coxeter Series and Ranks" begin
    using OrbitAl.coxeter
    for (series, n) in [("E", 9), ("G", 2), ("H", 5), ("C", 1), ("D", 1), ("Z", 4), ("a", 3), ("F", 5)]
        @test_throws ArgumentError cartanMat(series, n)
    end
    @test [size(CoxeterGp(s, n)) for (s, n) in [("F", 4), ("D", 3), ("E", 5)]] == [1152, 24, 1920]
    @test [size(CoxeterGp(s, n)) for (s, n) in [("A", 0), ("B", 1), ("D", 2)]] == [1, 2, 4]
    @test cartanMat("B", 1) == cartanMat("A", 1) && cartanMat("D", 2) == [2 0; 0 2]
    A0 = CoxeterGp("A", 0)
    @test poincareByChain(A0) == [1] && coxeterNumber(A0) == 1
    W = CoxeterGp("A", 3)
    @test shape(W, [1]) == [[1], [2], [3]] && shape(Perm([2, 3, 1])) == [3]   # one function
end

@testset "Weak Order" begin
    using OrbitAl.coxeter
    W = CoxeterGp(cartanMat("A", 2))
    w0 = longestElt(W, [1, 2])
    o = prefixes_with_edges(W, w0)
    @test Set(o.list) == Set(prefixes(W, w0)) && length(o.list) == 6
    W4 = CoxeterGp("B", 4)                   # all of W lies below w0
    @test sort(prefixes(W4, longestElt(W4, 1:4))) == elements(W4)
    # the Hasse diagram of the weak order on S3: a hexagon, each edge one step down
    @test length(o.edges) == 6
    @test all(coxeterLength(W, o.list[i]) == coxeterLength(W, o.list[j]) + 1 for (i, j) in o.edges)
end

@testset "Weak Order Meets" begin
    using OrbitAl.coxeter, OrbitAl.involution
    isSuffix(W, t, x) = coxeterLength(W, x * t^-1) == coxeterLength(W, x) - coxeterLength(W, t)
    for (series, n, m...) in [("A", 3), ("B", 3), ("H", 3), ("I", 2, 5)]
        W = CoxeterGp(series, n, m...)
        els = elements(W)
        for x in els, y in els                            # lr is in the set and longest there
            z = leftRightMeet(W, x, y)
            P = [t for t in prefixes(W, y) if isSuffix(W, t, x)]
            @test z in P && coxeterLength(W, z) == maximum(coxeterLength(W, t) for t in P)
        end
    end
    for (series, n) in [("A", 4), ("B", 4), ("D", 4), ("F", 4), ("H", 3)]
        W = CoxeterGp(series, n)
        for w in elements(W)                              # against all involution prefixes
            u = longestInvolutionPrefix(W, w)
            I = [t for t in prefixes(W, w) if isone(t * t)]
            l = maximum(coxeterLength(W, t) for t in I)
            @test isone(u * u) && u in I && coxeterLength(W, u) == l
            @test count(t -> coxeterLength(W, t) == l, I) == 1
        end
    end
end

@testset "Cyclic Shifts" begin
    using OrbitAl.coxeter
    W = CoxeterGp("E", 6)
    for w in coxeterConjugacyClasses(W)    # minimal length
        C = cyclic_shifts(W, w)
        @test Set(C) == Set(OrbitAl.coxeter.minLenCons(W, w))
        @test allequal(coxeterLength(W, x) for x in C)
        o = cyclic_shifts_with_edges(W, w)
        @test o.list == C && all(any(o.list[j] == o.list[i]^g for g in W.gens) for (i, j) in o.edges)
    end
end

@testset "Involutions" begin
    using OrbitAl.coxeter, OrbitAl.involution
    for (series, n) in [("A", 4), ("B", 4), ("D", 4), ("F", 4)]
        W = CoxeterGp(series, n)
        invs = Set(x for x in elements(W) if isone(x * x))
        @test Set(involutions(W)) == invs
        C = involutionClasses(W)
        @test Set(C) == Set(c for c in conjClasses(W) if isone(c.elts[1]^2))
        @test sum(size, C) == length(invs)
    end
end

@testset "Poincaré Polynomials" begin
    a, b = [1, -2, 3], [4, 0, 5, 1]                  # conv against expansion
    @test conv(a, b) == [sum(a[i] * b[k-i+1] for i in eachindex(a)
                             if 1 <= k-i+1 <= length(b)) for k in 1:6]
    @test conv([1//2], [2, 4]) == [1, 2] && conv([1], Int[]) == Int[]
    @test conv(Int[], Int[]) == Int[] == lengthPoly(CoxeterGp("A", 2), Perm[])
    P = poincareByChain(CoxeterGp("A", 21))          # |W| = 22! is not an Int
    @test P == foldl(conv, qint.(2:22); init = [big(1)]) && sum(P) == factorial(big(22))
    for (series, n, degrees) in [("A", 4, [2, 3, 4, 5]), ("B", 4, [2, 4, 6, 8]), ("D", 4, [2, 4, 4, 6]),
                                 ("F", 4, [2, 6, 8, 12]), ("E", 6, [2, 5, 6, 8, 9, 12])]
        W = CoxeterGp(cartanMat(series, n))
        P = poincareByChain(W)
        @test P == foldl(conv, qint.(degrees))
        @test sum(P) == sizeOfGroup(W) && P == reverse(P)
        @test coxeterNumber(W) == maximum(degrees)
        J = 1:n-1
        @test conv(poincareByChain(CoxeterGp(cartanMat(series, n)[J, J])), lengthPoly(W, parabolicTransversal(W, J))) == P
    end
end
