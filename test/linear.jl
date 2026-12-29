##  Tests for src/linear.jl
using Test
import Random
using OrbitAl
using OrbitAl.linear
using OrbitAl.sparsevec
using OrbitAl.modn
using OrbitAl.cyclotomics

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Spinning" begin
    # companion matrix of x^5 + x^4 + x^3 + x^2 + x + 1, acting on
    # row vectors
    A = Rational{Int}[0 1 0 0 0; 0 0 1 0 0; 0 0 0 1 0; 0 0 0 0 1;
      -1 -1 -1 -1 -1]
    list = spinning([A], Rational{Int}[0 0 1 0 0], onRight)
    @test vcat(list...) == Rational{Int}[0 0 1 0 0; 0 0 0 1 0; 0 0 0 0 1;
      -1 -1 -1 -1 -1; 1 0 0 0 0]
    @test length(spinning([A], Rational{Int}[1 1 0 1 1], onRight)) == 2
    @test length(spinning([A], Rational{Int}[1 0 1 0 1], onRight)) == 1

    # companion matrix of x^20 - 1: e_1 + e_2 spans a subspace
    # of dimension 19
    n = 20
    C = zeros(Rational{Int}, n, n)
    for i in 1:n-1
        C[i, i+1] = 1
    end
    C[n, 1] = 1
    x = zeros(Rational{Int}, 1, n); x[1] = x[2] = 1
    @test length(spinning([C], x, onRight)) == 19

    # spinning with images: the same basis, and the images express the action
    acts(res, aaa) = all(onRight(res.list[j], a) == sum(c * res.list[l]
        for (l, c) in zip(res.images[k][j].poss, res.images[k][j].vals))
      for (k, a) in enumerate(aaa) for j in eachindex(res.list))
    for v in (Rational{Int}[0 0 1 0 0], Rational{Int}[1 1 0 1 1],
      Rational{Int}[1 0 1 0 1], Rational{Int}[0 0 0 0 0])   # 0: empty
        res = spinning_with_images([A], v, onRight)
        @test res.list == spinning([A], v, onRight)
        @test acts(res, [A])
    end
    res = spinning_with_images([A], Rational{Int}[1 1 0 1 1], onRight)
    @test res.images[1] ==
      [SparseVec(2 => 1//1), SparseVec(1 => -1//1, 2 => -1//1)]
    for _ in 1:10
        B = [Rational{Int}.(rand(-1:1, 8, 8)) for _ in 1:2]
        x = Rational{Int}.(rand(-1:1, 1, 8))
        res = spinning_with_images(B, x, onRight)
        @test res.list == spinning(B, x, onRight) && acts(res, B)
    end

    # integer vectors: taken as rational vectors
    Ai = Int[0 1 0 0 0; 0 0 1 0 0; 0 0 0 1 0; 0 0 0 0 1; -1 -1 -1 -1 -1]
    for v in ([0 0 2 0 0], [1 1 0 1 1], [3 0 3 0 3])
        @test spinning([Ai], v, onRight) ==
          spinning([A], Rational{Int}.(v), onRight)
        res = spinning_with_images([Ai], v, onRight)
        @test eltype(res.list[1]) == Rational{Int} && res.images ==
          spinning_with_images([A], Rational{Int}.(v), onRight).images
    end
    @test left_nullspace([2 4; 1 2]) == [Rational{Int}[-1//2 1]]

    # inverse: Gauss-Jordan by linear Union-Find with witnesses
    Id(n) = [i == j ? 1 : 0 for i in 1:n, j in 1:n]
    rng = Random.MersenneTwister(7)     # leaves the global seed alone
    for n in [1, 2, 5, 12]
        A = Rational{BigInt}.(rand(rng, -3:3, n, n))
        while length(left_nullspace(A)) > 0
            A = Rational{BigInt}.(rand(rng, -3:3, n, n))
        end
        B = inverse(A)
        @test A * B == Id(n) && B * A == Id(n)
    end
    Z7 = OrbitAl.modn.Zn{7}
    @test inverse(Z7[1 2; 3 4]) * Z7[1 2; 3 4] == Id(2)
    @test inverse(zeros(Int, 0, 0)) == zeros(Rational{Int}, 0, 0)
    @test_throws ArgumentError inverse([1 2 3; 4 5 6; 7 8 9])
    @test_throws ArgumentError inverse([1 2 3])
end

@testset "MeatAxe" begin
    # left null spaces: d A = 0, one vector for each row that is not new,
    # and rank A = rank A^T
    for _ in 1:20
        m, n = rand(1:6), rand(1:6)
        A = Rational{Int}.(rand(-1:1, m, n) .* rand(0:1, m, n))
        N, M = left_nullspace(A), left_nullspace(permutedims(A))
        @test all(iszero(d * A) for d in N) &&
          all(iszero(d * permutedims(A)) for d in M)
        @test m - length(N) == n - length(M)
        @test allunique(findlast(!iszero, vec(d)) for d in N)   # independent
    end
    F = Zn{7}
    @test length(left_nullspace(F.([1 2; 2 4; 3 6]))) == 2

    # the permutation module of S_4 is reducible, its reflection module
    # irreducible
    one4 = [Int(i == j) for i in 1:4, j in 1:4]
    pm = [F.(one4[Perm(g).list, :])
      for g in [[2,1,3,4], [1,3,2,4], [1,2,4,3]]]
    @test meataxe(pm).irreducible == false
    C = [2 -1 0; -1 2 -1; 0 -1 2]
    refl = [begin
        m = [Int(i == j) for i in 1:3, j in 1:3]
        m[:, s] = m[s, :] - C[s, :]
        F.(m)
    end for s in 1:3]
    @test meataxe(refl).irreducible == true
end

@testset "MeatAxe: proper submodules, prime fields" begin
    # the sum of two copies of a module, where no null space has dimension 1
    F = Zn{2}
    twice(m) = [m zero(m); zero(m) m]
    for gens in ([F[1 0; 0 1]], [twice(F[0 1; 1 0]), twice(F[0 1; 1 1])])
        @test meataxe(gens).irreducible == false
    end

    # against all vectors: irreducible if each of them spins to everything
    for p in (2, 3), n in 1:3, _ in 1:20
        gens = [Zn{p}.(rand(0:p-1, n, n)) for _ in 1:2]
        res = meataxe(gens)
        ismissing(res.irreducible) && continue
        vs = [Zn{p}[t[j] for _ in 1:1, j in 1:n]
          for t in Iterators.product(fill(0:p-1, n)...)]
        dims = [length(spinning(gens, v, onRight)) for v in vs if !iszero(v)]
        @test res.irreducible == all(==(n), dims)
        res.irreducible && continue
        U = res.submodule
        @test 0 < length(U) < n && isempty(left_nullspace(reduce(vcat, U)))
        @test all(length(left_nullspace(vcat(U..., u * g))) == 1
          for u in U, g in gens)
    end

    @test_throws ArgumentError meataxe([Zn{4}[1;;]])
    @test_throws ArgumentError meataxe([[0 1; 1 0]])
end

@testset "Entries in any exact type" begin
    # an overflow is an error, not a wrong answer
    B = 2^32
    gens, x = [[0 B 0; 0 0 B; 1 0 0]], [1 0 0]
    @test_throws OverflowError spinning(gens, x, onRight)
    @test length(spinning([big.(gens[1])], big.(x), onRight)) == 3
    @test_throws OverflowError spinning_with_images([[0 B; B 0]],
      [1 0], onRight)

    # cyclotomic entries
    chi = [E(3)^(i * j) for i in 0:2, j in 0:2]
    C = [2E(3) E(4) 1; 3 E(5)+2 0; 1 1 E(7)]
    for A in (chi, C)
        @test A * inverse(A) == [i == j for i in 1:3, j in 1:3]
    end
    @test left_nullspace([Cyc(3) Cyc(0); Cyc(2) Cyc(0)]) == [[-2//3 1]]
    @test length(spinning([chi], [Cyc(2) Cyc(1) Cyc(1)], onRight)) == 2

    # Bool, unsigned and small integers, entries without a concrete type
    @test inverse([false true; true false]) == [0 1; 1 0]
    @test inverse(UInt8[1 0; 1 1]) == [1 0; -1 1]
    @test inverse(Int8[100 1; 1 100]) * [100 1; 1 100] == [1 0; 0 1]
    for T in (Rational, Integer, Any)
        @test inverse(T[2 1; 1 1]) == [1 -1; -1 2]
        @test left_nullspace(T[2 4; 1 2]) == [[-1//2 1]]
    end
    @test inverse(Any[E(3) 0; 0 1//2]) == [E(3)^2 0; 0 2]
    @test spinning([[0 1//2; 1 0]], [1 0], onRight) == [[1 0], [0 1//2]]
    @test spinning([[0 1; 1 0]], view([1 0], 1:1, :), onRight) ==
      [[1 0], [0 1]]

    @test_throws ArgumentError inverse([0.1 0.2; 0.3 0.6])
    @test_throws ArgumentError left_nullspace([0.1 0.2; 0.3 0.6])
    @test_throws ArgumentError spinning([[0 1; 1 0]], [1.0 0.0], onRight)
end
