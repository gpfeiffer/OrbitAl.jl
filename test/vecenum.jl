##  Tests for src/vecenum.jl
using Test
import Random
using OrbitAl
using OrbitAl.vecenum
using OrbitAl.presentations
using OrbitAl.sparsevec
using OrbitAl.hecke
using OrbitAl.coxeter
using OrbitAl.unionfind
using OrbitAl.enumerator
using OrbitAl.cyclotomics

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Vector Enumeration" begin
    # every relator acts as 0 on every active coset
    e(V, x) = SparseVec([x], [V.one])
    holds(V) = all(iszero(sum(c * knownact(V, e(V, x), word) for (c, word) in rel))
                   for x in active_cosets(V) for rel in V.relators)
    parabolic(series, n, J, q) = HeckeAlg(CoxeterGp(cartanMat(series, n)[J, J]), q)

    # A_3, J = {1, 2}: the table of Part 4, over Q and over H_J
    q = 2//1
    V = vector_enum(presentations.A3, q, [1, 2], [q, q])
    @test length(active_cosets(V)) == length(V.next) == 4 && holds(V)
    @test V.words == [Int[], [3], [3, 2], [3, 2, 1]]
    M = matrices(V)
    @test M[3] == Rational{Int}[0 1 0 0; 2 1 0 0; 0 0 2 0; 0 0 0 2]
    @test all(M[s]^2 == (q - 1) * M[s] + q * M[s]^0 for s in 1:3)
    @test M[1] * M[2] * M[1] == M[2] * M[1] * M[2] && M[1] * M[3] == M[3] * M[1]
    H = parabolic("A", 3, [1, 2], q)
    V = vector_enum(presentations.A3, q, [1, 2], [Tw(H, 1), Tw(H, 2)])
    @test length(active_cosets(V)) == length(V.next) == 4 && holds(V)
    @test V.next[1][1] == Tw(H, 1) * e(V, 1) && V.next[4][2] == Tw(H, 1) * e(V, 4)
    @test V.next[3][2] == 2 * e(V, 2) + e(V, 3)

    # Deodhar: |W : W_J| cosets, and no coincidences, over Q and over H_J
    for (series, n, J, index) in [("A", 4, [1, 3], 30), ("B", 3, [2, 3], 8), ("D", 4, [1, 2, 3], 8), ("F", 4, [2, 3, 4], 24)]
        genrel = OrbitAl.coxeter.coxeterPresentation(series, n)
        for q in (2//1, 1//1, -1//1, 1//3, 0//1)
            V = vector_enum(genrel, q, J, fill(q, length(J)))
            @test length(active_cosets(V)) == length(V.next) == index && holds(V) && isempty(V.pending)
        end
        q = 3//1
        H = parabolic(series, n, J, q)
        V = vector_enum(genrel, q, J, [Tw(H, k) for k in eachindex(J)])
        @test length(active_cosets(V)) == length(V.next) == index && holds(V)
    end

    # G(3,3,3), with H_J = H(A_2) and T_{t_2} = T_{t_1} T_{t_0} T_{t_1}^{-1}:
    # the hand-made table of Part 4
    G = presentations.G333
    H = HeckeAlg(CoxeterGp(cartanMat("A", 2)), q)
    t0, t1 = Tw(H, 1), Tw(H, 2)
    t2 = t1 * t0 * inv(t1)
    @test t2 * t1 == t1 * t0 == t0 * t2
    defs = [[4], [4, 1], [4, 2], [4, 3], [4, 2, 1], [4, 3, 1], [4, 2, 1, 4], [4, 3, 1, 4]]
    V = vector_enum(G, q, [1, 2, 3], [t0, t1, t2]; defs)
    @test length(active_cosets(V)) == length(V.next) == 9 && holds(V)
    x = [e(V, i) for i in active_cosets(V)]           # x[k] is x_{k-1}
    entry(i, s) = find(V.parent, V.next[active_cosets(V)[i + 1]][s])
    t0p, c = inv(t0), one(H)
    @test entry(2, 2) == ((q - 1) * c) * x[4] + ((1 - q) * c) * x[5] + x[7]
    @test entry(8, 2) == ((q - 1) * t2) * x[6] + (q * (q - 1) * (t2 * t0p)) * x[4] + t0 * x[9] +
                         ((1 - q) * (t0 * t2)) * x[5] + (q * (1 - q) * t1) * x[2]
    @test entry(8, 3) == (q * (q - 1) * c) * x[4] + ((q - 1) * t0) * x[6] + t1 * x[9] +
                         ((1 - q) * t1) * x[7] + (q * (1 - q) * (t1 * t0p)) * x[3]
    V = vector_enum(G, q, [1, 2, 3], [t0, t1, t2])
    @test length(active_cosets(V)) == 9 && holds(V)

    # signed letters (G24) are for the coset enumerator only; an incomplete table has no matrices
    @test_throws ArgumentError vector_enum(presentations.G24, q, [1], [q])
    # integer coefficients (inv(2) is a Float64), and letters beyond the generators
    @test_throws ArgumentError vector_enum(presentations.A2, 2, Int[], Int[])
    @test_throws ArgumentError vector_enum(presentations.A2, q, [3], [q])
    @test_throws ArgumentError vector_enum((gens = [1, 2],), q, Int[], Rational{Int}[];
                                           relators = [[(1//1, [3])]])
    V = VectorTable(q, OrbitAl.vecenum.heckeRelators(presentations.A2, q, q), 2)
    OrbitAl.vecenum.newcoset!(V, Int[])
    @test_throws ArgumentError matrices(V)

    # other algebras, by their relators: Temperley-Lieb TL_n(delta), e_i^2 = delta e_i,
    # e_i e_j e_i = e_i for |i - j| = 1, e_i e_j = e_j e_i otherwise
    function tl(n, d)
        rels = [[(1//1, [i, i]), (-d, [i])] for i in 1:n-1]
        for i in 1:n-1, j in 1:n-1
            abs(i - j) == 1 && push!(rels, [(1//1, [i, j, i]), (-1//1, [i])])
            abs(i - j) > 1 && i < j && push!(rels, [(1//1, [i, j]), (-1//1, [j, i])])
        end
        return rels
    end
    for d in (2//1, 1//1, 0//1)
        rels = tl(3, d)
        V = vector_enum((gens = [1, 2],), d, [1], [0//1]; relators = rels)
        @test length(active_cosets(V)) == 3 && holds(V) && isempty(V.pending)
        E = matrices(V)
        @test E[1]^2 == d * E[1] && E[1] * E[2] * E[1] == E[1] && E[2] * E[1] * E[2] == E[2]
        # the regular module: dim TL_3 = Catalan(3) = 5
        V = vector_enum((gens = [1, 2],), d, Int[], Rational{Int}[]; relators = rels)
        @test length(active_cosets(V)) == 5 && holds(V)
    end
    # TL_4 regular: Catalan(4) = 14; the nil-Coxeter algebra of A_2 (T_s^2 = 0): |W| = 6
    V = vector_enum((gens = [1, 2, 3],), 2//1, Int[], Rational{Int}[]; relators = tl(4, 2//1))
    @test length(active_cosets(V)) == 14 && holds(V)
    nil = [[(1//1, [1, 1])], [(1//1, [2, 2])], [(1//1, [1, 2, 1]), (-1//1, [2, 1, 2])]]
    V = vector_enum((gens = [1, 2],), 0//1, Int[], Rational{Int}[]; relators = nil)
    @test length(active_cosets(V)) == 6 && holds(V)
    @test_throws ArgumentError vector_enum((gens = [1, 2],), 0//1, Int[], Rational{Int}[];
                                           relators = [[(1//1, [1, -2])]])

    # module relators, at x_1 only
    x1(V) = find(V.parent, e(V, 1))
    holds1(V) = all(iszero(sum(c * knownact(V, x1(V), word) for (_, c, word) in rel)) for rel in V.modrels)
    # TL_3, x_1 e_1 = 0 and x_1 e_2 e_1 = x_1 e_2: then x_1 e_2 = (x_1 e_2) e_1 = 0 unless delta = 1
    m = [[(1//1, [2, 1]), (-1//1, [2])]]
    V = vector_enum((gens = [1, 2],), 2//1, [1], [0//1]; relators = tl(3, 2//1), modrels = m)
    @test active_cosets(V) == [1] && holds(V) && holds1(V) && all(iszero, matrices(V))
    V = vector_enum((gens = [1, 2],), 1//1, [1], [0//1]; relators = tl(3, 1//1), modrels = m)
    @test length(active_cosets(V)) == 2 && holds(V) && holds1(V)
    # x_1.t = q x_1 as module relators instead of Jcoef: the same table
    q = 2//1
    V = vector_enum(presentations.A3, q, [1, 2], [q, q])
    W = vector_enum(presentations.A3, q, Int[], Rational{Int}[];
                    modrels = [[(1//1, [t]), (-q, Int[])] for t in [1, 2]])
    @test length(active_cosets(W)) == 4 && holds(W) && holds1(W) && matrices(W) == matrices(V)
    # x_1 = 0: the zero module
    V = vector_enum((gens = [1, 2],), 2//1, Int[], Rational{Int}[]; relators = tl(3, 2//1),
                    modrels = [[(1//1, Int[])]])
    @test isempty(active_cosets(V))
    @test_throws ArgumentError vector_enum(presentations.A3, q, Int[], Rational{Int}[];
                                           modrels = [[(1//1, [-1])]])

    # group algebras, with the relation variants from invr: the permutation module on the
    # cosets of sbgp, with exactly the index defined (without variants: 61 for G7, 1011 for M12)
    for (G, index) in [(presentations.G7, 48), (presentations.G24, 42), (presentations.M12, 144)]
        rels = [[(1//1, l), (-1//1, r)] for (l, r) in G.rels]     # signed letters
        mods = [[(1//1, w), (-1//1, Int[])] for w in G.sbgp]
        V = vector_enum(G, 1//1, Int[], Rational{Int}[]; relators = rels, modrels = mods,
                        invr = G.invr)
        @test length(active_cosets(V)) == index == coset_table(G, G.sbgp).active && holds(V)
        index < 100 && @test length(V.next) == index
        M = matrices(V)
        @test all(M[s] * M[G.invr[s]] == M[s]^0 for s in G.gens)
    end
    # the Hecke algebra with q = 1 is the group algebra: the variants of the braid relations
    V = vector_enum(presentations.A3, 1//1, [1, 2], [1//1, 1//1]; invr = [1, 2, 3])
    @test length(active_cosets(V)) == length(V.next) == 4 && holds(V)
    # invr must be an involution on the generators, and -t needs an inverse
    @test_throws ArgumentError vector_enum(presentations.A3, q, Int[], Rational{Int}[];
                                           invr = [2, 3, 1])
    @test_throws ArgumentError vector_enum(presentations.A3, q, Int[], Rational{Int}[];
                                           modrels = [[(1//1, [-1])]], invr = [0, 2, 3])
    # for q != 1 the T_s are not involutions: invr would collapse the module
    @test_throws ArgumentError vector_enum(presentations.A3, 2//1, Int[], Rational{Int}[];
                                           invr = [1, 2, 3])
    # defs: nonempty words in the generators, -t translated by invr
    @test_throws ArgumentError vector_enum(presentations.A3, q, Int[], Rational{Int}[];
                                           defs = [Int[]])
    @test_throws ArgumentError vector_enum(presentations.A3, q, Int[], Rational{Int}[];
                                           defs = [[4]])
    V = vector_enum(presentations.A3, 1//1, Int[], Rational{Int}[]; invr = [1, 2, 3],
                    defs = [[-2]])
    @test V.words[2] == [2] && length(active_cosets(V)) == 24
    # several module generators (ngens): S3 = <a, b>, b^-1 = 3
    s3 = [[(1//1, [2, 2, 2]), (-1//1, Int[])],
          [(1//1, [1, 2, 1, 2]), (-1//1, Int[])]]
    s3enum(mods, m) = vector_enum((gens = [1, 2, 3],), 1//1, Int[],
        Rational{Int}[]; relators = s3, modrels = mods, invr = [1, 3, 2],
        ngens = m)
    # the free module of rank 2, and two permutation modules on 3 points
    # with their fixed vectors identified (VE's s3b)
    @test length(active_cosets(s3enum([], 2))) == 12
    fix(j) = [(j, 1//1, [1]), (j, -1//1, Int[])]
    sum3(j, c) = [(j, c, w) for w in [Int[], [2], [2, 2]]]
    V = s3enum([fix(1), fix(2), [sum3(1, 1//1); sum3(2, -1//1)]], 2)
    a, b, _ = matrices(V)
    @test length(active_cosets(V)) == 5 == length(V.next) &&
          a^2 == b^3 == (a * b)^2 == one(a)
    # pairs (c, w) are terms at x_1; x_3 = x_1 + x_2 adds nothing
    V = s3enum([fix(1), fix(2), fix(3),
                [(1//1, Int[]), (2, 1//1, Int[]), (3, -1//1, Int[])]], 3)
    @test length(active_cosets(V)) == 6
    @test_throws ArgumentError s3enum([], 0)
    @test_throws ArgumentError s3enum([[(3, 1//1, Int[])]], 2)
    @test_throws ArgumentError vector_enum(presentations.A3, q, [1], [q];
                                           ngens = 2)
    # J: distinct generators, one coefficient for each, of one type
    A3, none = presentations.A3, Rational{Int}[]
    for (J, Jcoef) in [([1, 2], [q]), (Int[], [q]), ([1, 1], [q, -1//1]),
                       ([3, 1], [q, Tw(parabolic("A", 1, [1], q), 1)])]
        @test_throws ArgumentError vector_enum(A3, q, J, Jcoef)
    end
    # inexact coefficients, and cyclotomic integers, which are no field
    @test_throws ArgumentError vector_enum(A3, 0.1, Int[], Float64[])
    @test_throws ArgumentError vector_enum(A3, 0.1, [1], [1//10])
    @test_throws ArgumentError vector_enum(A3, 2 * E(3), Int[], [])
    V = vector_enum(presentations.A2, 2//1 * E(3), Int[], [])
    @test length(active_cosets(V)) == 6 && holds(V)
    w = one(1//1 * E(3)) * E(3)
    V = vector_enum((gens = [1],), one(w), Int[], []; relators = [[(w, [1, 1]), (-one(w), Int[])]])
    @test length(active_cosets(V)) == 2 && holds(V) && V isa VectorTable{Cyc{Rational{Int}}}
    # q = 1: each T_s is its own inverse
    @test_throws ArgumentError vector_enum(A3, 1//1, Int[], none;
                                           invr = [2, 1, 3])
    # with relators, q only takes part in the coefficient type
    cyc(a) = [[(a, [1, 1]), (-a, Int[])]]
    for (a, o, C) in [(big(1)//1, 1//1, Rational{BigInt}), (1//1, 1, Rational{Int}),
                      (1, 1//1, Rational{Int})]
        V = vector_enum((gens = [1],), o, Int[], []; relators = cyc(a))
        @test V isa VectorTable{C} && length(active_cosets(V)) == 2
    end
    # module relators without generators of the algebra
    point(m, mods) = active_cosets(vector_enum((gens = Int[],), 1//1, Int[],
        none; relators = [], modrels = mods, ngens = m))
    @test point(1, [[(1//1, Int[])]]) == []
    @test point(2, [[(1, 1//1, Int[]), (2, -1//1, Int[])]]) == [1]
    # the cosets are shown with their original numbers: C_2, x_1 = 0
    V = vector_enum((gens = [1],), 1//1, Int[], none; relators = cyc(1//1),
                    modrels = [[(1//1, Int[])]], ngens = 2)
    x = active_cosets(V)
    @test x == [2, last(x)] && repr("text/plain", V) == """
        VectorTable: 2 active of $(length(V.next)) cosets
        x2
            .1 = x$(x[2])
        x$(x[2]) = x2.1
            .1 = x2"""
    # over a ring, a relation without a unit coefficient can be left
    z = OrbitAl.modn.Zn{6}
    V = @test_logs (:warn,) vector_enum((gens = [1],), z(1), Int[], z[];
        relators = [[(z(1), [1]), (z(-1), Int[])]], modrels = [[(z(2), Int[])]])
    @test active_cosets(V) == [1] && length(V.pending) == 1
    # a relator a l - a r gives no variants unless a is a unit
    @test OrbitAl.vecenum.variantsRelators([[(0//1, [1]), (0//1, [2])]], [1, 2], 1//1) ==
          [[(0//1, [1]), (0//1, [2])], [(1//1, [1, 1]), (-1//1, Int[])],
           [(1//1, [2, 2]), (-1//1, Int[])]]

    # Funar's algebra K_n over GF(p): s_i^3 = 1, braid relations, far commutation and
    # c(x, y) = yx^2y + xy^2x + x^2yx + xyx^2 + x^2y^2 + y^2x^2 + x + y at (s_i, s_{i+1});
    # t_i = s_i^-1 by invr.  A task with several unknown entries waits until all but one
    # are known: none is left waiting at the end
    function funar(F, n)
        o, m = one(F), n - 1
        rels = [[(o, [i, i, i]), (-o, Int[])] for i in 1:m]
        for x in 1:m-1
            y = x + 1
            push!(rels, [(o, [x, y, x]), (-o, [y, x, y])])
            push!(rels, [(o, w) for w in ([y, x, x, y], [x, y, y, x], [x, x, y, x],
                                          [x, y, x, x], [x, x, y, y], [y, y, x, x], [x], [y])])
        end
        append!(rels, [[(o, [i, j]), (-o, [j, i])] for i in 1:m for j in i+2:m])
        return vector_enum((gens = 1:2m,), o, Int[], F[]; relators = rels,
                           invr = [m+1:2m; 1:m])
    end
    for (p, n, dim) in [(2, 3, 21), (5, 4, 183)]
        V = funar(OrbitAl.modn.Zn{p}, n)
        @test length(active_cosets(V)) == dim && holds(V)
        @test isempty(V.watch) && isempty(V.waiting) && isempty(V.pending)
    end
end
