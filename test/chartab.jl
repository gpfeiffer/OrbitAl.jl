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

@testset "Class Functions" begin
    h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]])     # S3
    @test scalarProduct(h, [2, 0, -1], [2, 0, -1]) == 1
    @test inducedCyclic(h) ==
      [[6, 0, 0], [3, 1, 0], [3, -1, 0], [2, 0, 2], [4, 0, -2]]
    @test induced(h, [2, 2], [1, 2], [1, -1]) == [3, -1, 0]
    @test symmetrizations(h, [2, 0, -1]) == ([3, 1, 0], [1, -1, 1])
    @test adams(h, [2, 0, -1], 3) == [2, 0, 2]
    # lengths, integrality, overflow
    @test_throws ArgumentError induced(h, [2, 2], [1], [1, -1])
    @test_throws ErrorException symmetrizations(h, [1, 0, 0])
    @test_throws OverflowError symmetrizations(h, [2^32, 0, 0])
    @test_throws BoundsError scalarProduct(h, Cyc{Int}.([1, 1]),
      Cyc{Int}.([1, 1, 1]))
    # large groups: the 5-cycles of S20, with centralizer order 5 * 15!
    N, z = factorial(20), 5 * factorial(15)
    @test [v[1] for v in inducedCyclic(ClassHead(N, [1, N ÷ z],
      [[1], [1, 2, 2, 2, 2]]))] == [N, N ÷ 5, N ÷ 5 * 4]
end

@testset "Characters and Subgroups" begin
    using OrbitAl.simsgroup, OrbitAl.permgroups, OrbitAl.charsym
    # a point stabilizer K of G = M11
    G = SimsGp(permgroups.m11, Perm(11))
    K = SimsGp(strong_gens(schreier_sims(G.gens, G.one; base = [1]).next),
      G.one)
    t, u = charTable(G), charTable(K)
    h, s = ClassHead(t), ClassHead(u)
    X, Y = collect.(eachrow(t.irrs)), collect.(eachrow(u.irrs))
    f = classOf(G, t.reps).(u.reps)                    # the true fusion
    fs = possibleFusions(s, h)
    gs = possibleFusions(s, h; chars = X, irr = Y)
    @test f in gs && gs ⊆ fs
    @test isempty(possibleFusions(s, h; allowed = (c, j) -> j != f[end]))
    @test_throws ErrorException possibleFusions(s, h; limit = 0)
    @test all(fs) do g
        all(g[s.pw[c]] == h.pw[g[c]] for c in eachindex(g))
    end
    # the permutation character; Frobenius reciprocity
    pi = induced(h, s.cents, f, ones(Int, length(f)))
    @test pi == [count(i -> i^z == i, 1:11) for z in t.reps]
    @test pi isa Vector{Int}
    ind = [induced(h, s.cents, f, y) for y in Y]
    @test ind isa Vector{Vector{Cyc{Int}}}
    @test all(scalarProduct(h, x, z) == scalarProduct(s, x[f], y)
      for x in X, (y, z) in zip(Y, ind))
    @test_throws ArgumentError induced(h, 7 .* s.cents, f, pi[f])

    # big integers give the same
    b = ClassHead(big(h.N), big.(h.lens), h.pw)
    @test b isa ClassHead{BigInt} && b.cents == h.cents
    @test inducedLinear(b) == inducedLinear(h)
    @test inducedCyclic(b) == inducedCyclic(h)
    @test induced(b, s.cents, f, ones(Int, length(f))) == pi
    @test all(scalarProduct(b, x, y) == (x == y) for x in X, y in X)

    # characters, not only virtual ones
    lin = inducedLinear(h)
    @test allunique(lin)
    @test all(c -> isinteger(c) && c >= 0,
      scalarProduct(h, v, x) for v in lin, x in X)

    # indicators count the involutions; the parity test
    nu = [indicator(h, x) for x in X]
    @test all(in((0, 1, -1)), nu)
    @test all((n == 0) == (conj.(x) != x) for (n, x) in zip(nu, X))
    @test sum(n * Integer(x[1]) for (n, x) in zip(nu, X)) ==
      1 + sum(l for (l, o) in zip(t.lens, t.ords) if o == 2)
    @test all(1:50) do _
        w = sum(rand(-2:2) * x for x in X)
        passesParity(h, w + conj.(w)) && passesParity(h, w .* conj.(w))
    end
    real = [x for (n, x) in zip(nu, X) if n != 0]
    @test all(passesParity(h, x + y) for x in real, y in real)
    @test_throws ArgumentError passesParity(h, X[findfirst(==(0), nu)])
    V4 = ClassHead(4, [1, 1, 1, 1], [[1], [1, 2], [1, 3], [1, 4]])
    @test !passesParity(V4, [2, 0, 0, 0]) && passesParity(V4, [4, 0, 0, 0])
    @test !passesParity(V4, [1, 0, 0, 0])               # norm 1/4

    # the classes of tables made without listing the group: squares are
    # virtual characters only with the right power maps
    for t in (charTableSymmetric(6), charTableAlternating(6),
      charTableWreathSymmetric(charTableSymmetric(3), 3),
      charTable(PermGp(G.gens, G.one)))
        h = ClassHead(t)
        @test length.(h.pw) == t.ords
        rows = [t.irrs[i, :] for i in axes(t.irrs, 1)]
        @test all(in((0, 1, -1)), indicator(h, x) for x in rows)
        @test all(isinteger(scalarProduct(h, adams(h, x, p), y))
          for x in rows, y in rows, p in (2, 3, 5))
    end
end
