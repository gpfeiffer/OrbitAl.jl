##  Tests for src/chartab.jl
using Test
import Random
using OrbitAl
using OrbitAl.chartab
using OrbitAl.cyclotomics

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Character Tables" begin
    # the characteristic polynomial mod p, against determinants by Laplace
    detmod(A, p) = size(A, 1) == 1 ? mod(A[1, 1], p) :
      mod(sum((-1)^(j+1) * A[1, j] *
        detmod(A[2:end, setdiff(1:size(A, 1), j)], p)
        for j in axes(A, 1)), p)
    let p = 13, I = OrbitAl.chartab.I
        for n in 1:5, _ in 1:20
            A = rand(0:p-1, n, n)
            rand(Bool) && (A[rand(1:n), :] .= 0)
            c = OrbitAl.chartab.charpoly_mod(A, p)
            @test length(c) == n + 1 &&
              all(OrbitAl.chartab.evalpoly_mod(c, x, p) ==
                detmod(x * I(n) - A, p) for x in 0:p-1)
        end
    end

    # GAP's class names past z: 31 classes of order 2 in C_2^5
    let names = OrbitAl.chartab.gapClassNames([1; fill(2, 31)])
        @test names[[1, 2, 27, 28, 32]] == ["1a", "2a", "2z", "2aa", "2ae"]
    end

    sym(n) = PermGp([Perm(n, [[1, 2]]), Perm(n, [collect(1:n)])],
      Perm(n, Vector{Int}[]))
    groups = [sym(n) for n in 2:6]
    push!(groups, PermGp([Perm(5, [[1, 2, 3]]), Perm(5, [[1, 2, 3, 4, 5]])],
      Perm(5, Vector{Int}[])))
    push!(groups, PermGp([Perm(7, [collect(1:7)])], Perm(7, Vector{Int}[])))
    push!(groups, PermGp(OrbitAl.permgroups.m11, Perm(11, Vector{Int}[])))
    for G in groups
        t = charTable(G)
        X, h = t.irrs, t.lens
        N, r = sum(h), length(h)
        @test N == size(G)
        @test isidentity(t.reps[1]) && all(X[1, :] .== 1)
        @test sum(Int(X[i, 1])^2 for i in 1:r) == N
        @test issorted(Int.(X[:, 1]))
        # both orthogonality relations, exactly
        @test all(sum(h[k] * X[i, k] * conj(X[j, k]) for k in 1:r) ==
          (i == j ? N : 0) for i in 1:r, j in 1:r)
        @test all(sum(X[i, k] * conj(X[i, l]) for i in 1:r) ==
          (k == l ? N ÷ h[k] : 0) for k in 1:r, l in 1:r)
    end

    # Galois classes: C5 x C8 has 40 linear characters, in classes by the
    # order of the character, phi(d) of each order d | 40
    C = PermGp([Perm(13, [[1, 2, 3, 4, 5]]), Perm(13, [collect(6:13)])],
      Perm(13, Vector{Int}[]))
    t = charTable(C)
    @test sort(length.(galoisClasses(t))) ==
      sort([count(k -> Base.gcd(k, d) == 1, 1:d)
        for d in 1:40 if 40 % d == 0])
    # S6 is rational
    @test all(length(c) == 1 for c in galoisClasses(charTable(sym(6))))
    # A5
    @test galoisClasses(charTable(groups[6])) == [[1], [2, 3], [4], [5]]
    @test rationalClasses(charTable(groups[6])) == [[1], [2], [3, 4], [5]]
    # rational classes: g ~ h iff <g> and <h> are conjugate; in an abelian
    # group these are the cyclic subgroups, phi(d) elements for each order d.
    # Brauer's permutation lemma: as many as Galois classes of characters.
    @test sort(length.(rationalClasses(t))) ==
      sort(length.(galoisClasses(t)))
    for G in groups
        t = charTable(G)
        @test length(rationalClasses(t)) == length(galoisClasses(t))
        @test all(allequal(t.ords[c]) for c in rationalClasses(t))
        # j maps the class of g to that of g^j: the class sizes agree
        @test all(allequal(t.lens[c]) for c in rationalClasses(t))
    end

    # each printed name stands for its value: read the entries back
    names = Set{String}()
    for G in (cyclicGroup(12), cyclicGroup(15), groups[6], groups[end])
        irrs = Tuple{Cyc{Int}, Cyc{Int}, Union{Cyc{Int}, Nothing}}[]
        for x in charTable(G).irrs
            m = match(r"^(-?)([/*]?)([A-Z]+)$",
              OrbitAl.chartab.irrString!(irrs, x))
            isnothing(m) && (@test isrational(x); continue)
            i = findfirst(i -> OrbitAl.chartab.letters(i) == m[3],
              eachindex(irrs))
            y = irrs[i][1]
            z = m[2] == "/" ? conj(y) : m[2] == "*" ? starCyc(y) : y
            @test x == (m[1] == "-" ? -z : z)
            push!(names, m[1] * m[2])
        end
    end
    @test issubset(["", "-", "/", "-/", "*"], names)
    @test OrbitAl.chartab.irrString!([], Cyc(0)) == "."

    # the display: zeros as dots, names for irrational values, and a legend
    # with their quadratic form, if they have one
    @test repr(charTable(groups[2])) == """
             1a  2a  3a
        X.1   1   1   1
        X.2   1  -1   1
        X.3   2   .  -1"""
    @test repr(charTable(groups[6])) == """
             1a  3a  5a  5b  2a
        X.1   1   1   1   1   1
        X.2   3   .   A  *A  -1
        X.3   3   .  *A   A  -1
        X.4   4   1  -1  -1   .
        X.5   5  -1   .   .   1

        A = -E(5)-E(5)^4
          = (1-Sqrt(5))/2 = -b5"""
    @test endswith(repr(charTable(cyclicGroup(5))),
      "\n\nA = E(5)^4\nB = E(5)^3")

    # the degrees of S6 and M11
    @test sort(Int.(charTable(sym(6)).irrs[:, 1])) ==
      [1, 1, 5, 5, 5, 5, 9, 9, 10, 10, 16]
    t = charTable(groups[end])
    @test Int.(t.irrs[:, 1]) == [1, 10, 10, 10, 11, 16, 16, 44, 45, 55]
    @test sort(t.ords) == [1, 2, 3, 4, 5, 6, 8, 8, 11, 11]

    # a SimsGp numbers its elements by its stabilizer chain: a bijection,
    # inverse to `element`, and the same classes as without the chain
    E, element, stabChain = OrbitAl.simsgroup.ChainIndex,
      OrbitAl.simsgroup.chainElement, OrbitAl.simsgroup.stabChain
    for G in groups
        Q = OrbitAl.simsgroup.SimsGp(G.gens, G.one)
        if !isnothing(stabChain(Q))
            idx = E(stabChain(Q), length(Q.one.list))
            N = Int(size(Q))
            @test [idx(element(idx, i, Q.one)) for i in 1:N] == 1:N
            @test length(Set(element(idx, i, Q.one) for i in 1:N)) == N
            @test OrbitAl.simsgroup.elements(idx, Q.one) ==
              [element(idx, i, Q.one) for i in 1:N]
        end
        cls, class = OrbitAl.permgroup.elementClasses(Q)
        @test sort(sort.(cls)) ==
          sort(sort.(first(OrbitAl.permgroup.elementClasses(G))))
        @test all(class[x] == k for (k, c) in enumerate(cls) for x in c)
        # the same table, up to the order of the classes
        t, u = charTable(G), charTable(Q)
        @test sort(t.lens) == sort(u.lens) && sort(t.ords) == sort(u.ords)
        @test sort([sort(string.(t.irrs[i, :])) for i in axes(t.irrs, 1)]) ==
          sort([sort(string.(u.irrs[i, :])) for i in axes(u.irrs, 1)])
    end
end
