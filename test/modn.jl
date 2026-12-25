##  Tests for src/modn.jl
using Test
import Random
using OrbitAl
using OrbitAl.modn
using OrbitAl.sparsevec
using OrbitAl.unionfind
using OrbitAl.linear

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Modular Arithmetic" begin
    F = Zn{7}
    a, b = F(3), F(-2)
    @test b == F(5) && b.val == 5 && modulus(a) == modulus(F) == 7
    @test a + b == F(1) && a - b == F(5) && -a == F(4) && a * b == F(1)
    @test inv(a) == F(5) && a / b == F(2) && a^6 == one(F) && a^-1 == inv(a)
    @test iszero(zero(a)) && isone(one(a))
    @test a + 2 == F(5) == 2 + a                 # promotion of Int
    @test hash(F(10)) == hash(F(3)) && F(10) == F(3)
    @test a == 3 && a == 10 && !isequal(a, 3) && !isequal(3, a)  # as hash
    @test isequal(a, F(10)) && length(Set(Any[a, 3, 10, F(10)])) == 3
    @test_throws DivideError inv(zero(F))
    @test_throws ArgumentError Zn{1}(0)
    # no error for other numbers, even if hashes collide in a Dict
    for x in (Zn{5}(3), 3//1, 3.0, big(3), 3 + 0im)
        @test !isequal(a, x) && !isequal(x, a)
    end
    @test length(Set(Any[m(k) for m in (Zn{101}, Zn{103})
                         for k in 0:100])) == 202
    @test isempty(detect_ambiguities(OrbitAl.modn))
    A = F[1 2; 3 4]
    @test A' == transpose(A) && [a, 1] isa Vector{F} && F(a) === a
    @test a^Int8(-128) == a^-128 == inv(a)^128
    @test a^typemin(Int) == inv(a)^(big(2)^63)
    @test sprint(show, a) == "3 mod 7"
    @test sprint(show, [a b]; context = :module => @__MODULE__) ==
        "Zn{7}[3 5]"   # the bare residues in a Matrix{Zn{7}}
    @test sprint(show, a; context = :typeinfo => Zn{5}) == "3 mod 7"
    @test isunit(a) && !isunit(zero(F))

    # a composite modulus: Z/6Z, with units 1 and 5
    R = Zn{6}
    @test inv(R(5)) == R(5)                      # Fermat would give 5^4 = 1
    @test_throws DomainError inv(R(2))
    @test_throws DivideError inv(R(0))
    @test [x for x in 0:5 if isunit(R(x))] == [1, 5]
    parent = Dict{Int, SparseVec{R}}()
    f(i) = unitVec(R, i)
    # no unit coefficient; then solved for e_2 = -5^-1 2 e_1 = 2 e_1
    @test unite!(parent, 2 * f(1) + 3 * f(2), zero(f(1))) == -1
    @test unite!(parent, 2 * f(1) + 5 * f(2), zero(f(1))) == 2
    @test find(parent, f(2)) == 2 * f(1)
    # 2^62 = 2 * 2^61, via Int128
    @test Zn{2^61 - 1}(2^60) * Zn{2^61 - 1}(4) == Zn{2^61 - 1}(2)

    # the number theory, against brute force
    M = OrbitAl.modn
    for n in 1:200
        units = [k for k in 1:n if gcd(k, n) == 1]
        reached = orbitl(M.unitGens(n), 1 % n, (x, g) -> mod(x * g, n))
        @test length(reached) == length(units) == M.totient(n)
        @test M.mobius(n) == (any(n % d^2 == 0 for d in 2:n) ? 0 :
                              (-1)^length(M.primePowers(n)))
        s, m = M.squarePart(-n)
        @test s^2 * m == -n && M.mobius(abs(m)) != 0
    end
    @test_throws DomainError M.totient(0)
    @test_throws DomainError M.mobius(-4)
    @test_throws DomainError M.squarePart(0)
    @test_throws DomainError M.ppart(0, 2)
    @test_throws DomainError M.ppart(6, 1)
    @test_throws OverflowError M.squarePart(typemin(Int))
    @test M.ppart(-24, 2) == 8 && M.ppart(big(24), 3) == 3
    @test isPrimePower(big(3)^50) && isPrimePower(Int32(8))
    @test !isPrimePower(1) && !isPrimePower(0) && !isPrimePower(12)
    # of order totient(q) for q = 71^10, although q^2 is far beyond Int
    q = 71^10
    g = only(M.unitGens(2q))
    @test isodd(g) && powermod(g, M.totient(q), q) == 1
    @test all(powermod(g, M.totient(q) ÷ p, q) != 1 for p in (2, 5, 7, 71))
    # those of a BigInt do not overflow
    @test M.primePowers(big(10)^40) == [(2, big(2)^40), (5, big(5)^40)]
    @test M.squarePart(-3 * big(10)^40) == (big(10)^20, -3)
    @test M.primePowers(Int32(46341)) isa Vector{Tuple{Int, Int}}
    @test [M.primitiveRoot(p) for p in (2, 3, 5, 7, 23)] == [1, 2, 2, 3, 5]

    # both branches of the multiply, at the widest modulus each takes: below
    # 2^31 in Int64, above it in Int128
    W = Zn{2^31 - 1}
    @test W(2^31 - 2) * W(2^31 - 2) == W(1)     # (-1)^2, near 2^62
    @test W(2^20) * W(2^20) == W(mod(2^40, 2^31 - 1))
    V = Zn{2^31}
    @test V(2^31 - 1) * V(2^31 - 1) == V(1)     # the first via Int128

    # coefficients of sparse vectors, linear Union-Find, spinning
    e(i) = unitVec(F, i)
    parent = Dict{Int, SparseVec{F}}()
    @test unite!(parent, 3 * e(2), e(1)) == 2
    @test find(parent, e(2)) == 5 * e(1)
    E = [Int(i == j) for i in 1:4, j in 1:4]
    pm = [F.(E[g.list, :]) for g in transpositions(4)]
    @test [length(spinning(pm, F.(v), onRight))
           for v in ([1 0 0 0], [1 1 1 1], [1 -1 0 0])] == [4, 1, 3]
    # mod 2, the vector (1 1 1 1) lies in the 3-dimensional submodule
    # spanned by (1 -1 0 0)
    G = Zn{2}
    pm2 = [G.(E[g.list, :]) for g in transpositions(4)]
    w = spinning(pm2, G.([1 1 0 0]), onRight)
    parent = Dict{Int, SparseVec{G}}()
    foreach(v -> unite!(parent, SparseVec(v), zero(SparseVec{G})), w)
    u = SparseVec(G.([1 1 1 1]))
    @test length(w) == 3 && unite!(parent, u, zero(SparseVec{G})) == 0
end
