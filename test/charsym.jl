##  Tests for src/charsym.jl
using Test
import Random
using OrbitAl
using OrbitAl.chartab
using OrbitAl.cyclotomics

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Symmetric Groups" begin
    using OrbitAl.charsym, OrbitAl.syt
    @test betaSet([4, 2, 1]) == [1, 3, 6]
    for n in 1:7
        t = charTableSymmetric(n)
        X, h = Int.(t.irrs), t.lens
        N, r = factorial(n), length(h)
        ps = partitions(n)
        @test sum(h) == N && t.ords == lcm.(ps) && shape.(t.reps) == ps
        @test X[1, :] == ones(Int, r) && X[:, 1] == hookFormula.(reverse(ps))
        @test all(X[i, c] == charValue(reverse(ps)[i], ps[c])
          for i in 1:r, c in 1:r)
        @test all(sum(h[k] * X[i, k] * X[j, k] for k in 1:r) ==
          (i == j ? N : 0) for i in 1:r, j in 1:r)
        @test all(sum(X[i, k] * X[i, l] for i in 1:r) ==
          (k == l ? N ÷ h[k] : 0) for k in 1:r, l in 1:r)
        # the same characters as by Dixon's method, with the columns matched
        # by cycle type
        if n >= 2
            d = charTable(PermGp([Perm(n, [[1, 2]]),
              Perm(n, [collect(1:n)])], Perm(n)))
            col = [findfirst(==(shape(z)), ps) for z in d.reps]
            @test sort([Int.(d.irrs[i, :]) for i in 1:r]) ==
              sort([X[i, col] for i in 1:r])
        end
    end
    @test charValue([3, 1, 1], [5]) == 1 &&
      charValue([3, 1, 1], [3, 1, 1]) == 0
    @test length(charTableSymmetric(12).lens) == 77
    @test_throws ArgumentError charValue([3, 1], [2])
    @test_throws ArgumentError charValue([1], [2])
    # each value is computed once, and the degrees overflow Int from
    # n = 36 on
    for n in (21, 35, 36, 45)
        alpha = [k for k in 9:-1:1 if k * (k + 1) ÷ 2 <= n]
        alpha[1] += n - sum(alpha)
        @test charValue(alpha, ones(Int, n)) == hookFormula(alpha)
        @test charValue(alpha, ones(Int, n)) isa (n <= 35 ? Int : BigInt)
    end
    @test OrbitAl.charsym.symmetricColumns(36, [ones(Int, 36)])[:, 1] ==
      hookFormula.(partitions(36))

    # alternating groups: against Dixon, classes matched by conjugacy in the
    # group
    import OrbitAl.permgroup: elementClasses
    for n in 3:7
        t = charTableAlternating(n)
        N, r, X = factorial(n) ÷ 2, length(t.lens), t.irrs
        @test sum(t.lens) == N && size(X) == (r, r) && all(isone, X[1, :])
        @test all(sum(t.lens[k] * X[i, k] * conj(X[j, k]) for k in 1:r) ==
          Cyc{Int}(i == j ? N : 0) for i in 1:r, j in 1:r)
        d = charTable(t.group)
        _, class = elementClasses(t.group)
        col = [findfirst(z -> class[z] == class[x], d.reps) for x in t.reps]
        @test allunique(col) && t.lens == d.lens[col] &&
          t.ords == d.ords[col]
        @test Set(eachrow(X)) == Set(eachrow(d.irrs[:, col]))
    end
    # A5 as GAP's CharacterTable("Alternating", 5), + and - included
    t = charTableAlternating(5)
    @test t.classnames == ["11111", "221", "311", "5+", "5-"] &&
      t.charnames == ["5", "41", "32", "311+", "311-"]
    @test t.irrs[4, 4:5] == [-E(5) - E(5)^4, -E(5)^2 - E(5)^3] &&
      t.irrs[5, 4:5] == [-E(5)^2 - E(5)^3, -E(5) - E(5)^4]
    @test length(charTableAlternating(12).lens) == 43

    # beyond n = 20: the class lengths are BigInts
    t = charTableSymmetric(21)
    @test eltype(t.lens) == BigInt && sum(t.lens) == factorial(big(21))
    @test Int.(t.irrs[:, 1]) == hookFormula.(reverse(partitions(21)))
    X = big.(Int.(t.irrs)); N = factorial(big(21))
    @test all(sum(t.lens[k] * X[i, k] * X[j, k] for k in axes(X, 2)) ==
      (i == j ? N : 0)
      for (i, j) in ((1, 1), (2, 2), (400, 400), (1, 2), (300, 301)))
    t = charTableAlternating(24)
    @test length(t.lens) == 804 && eltype(t.lens) == BigInt &&
      sum(t.lens) == factorial(big(24)) ÷ 2
end

@testset "Wreath Products" begin
    using OrbitAl.charsym, OrbitAl.syt, OrbitAl.cyclotomics, OrbitAl.chartab
    import OrbitAl.permgroup: elementClasses
    # the number of r-tuples of partitions of n
    npt(n, r) = r == 1 ? length(partitions(n)) :
      sum(npt(n - k, r - 1) * length(partitions(k)) for k in 0:n)
    for r in 1:4, n in 0:6
        ts = partitionTuples(n, r)
        @test length(ts) == npt(n, r) && allunique(ts) &&
          all(t -> sum(sum, t; init = 0) == n, ts)
    end
    @test partitionTuples(2, 2) ==
      [[[1, 1], []], [[1], [1]], [[], [1, 1]], [[2], []], [[], [2]]]

    # G(r, 1, n): orthogonality, class lengths, the reflection character
    for (r, n) in [(1, 4), (2, 3), (3, 3), (4, 2), (5, 2), (3, 4)]
        t = charTableImprimitive(r, n)
        X, h, c = t.irrs, t.lens, length(t.lens)
        N = r^n * factorial(n)
        @test sum(h) == N && size(X) == (c, c)
        @test all(sum(h[k] * X[i, k] * conj(X[j, k]) for k in 1:c) ==
          Cyc(i == j ? N : 0) for i in 1:c, j in 1:c)
        @test all(sum(X[i, k] * conj(X[i, l]) for i in 1:c) ==
          Cyc(k == l ? N ÷ h[k] : 0) for k in 1:c, l in 1:c)
        tr(z) = sum((E(r)^((((b-1)*r + 1)^z - 1) % r) for b in 1:n
          if div(((b-1)*r + 1)^z - 1, r) == b - 1); init = zero(Cyc{Int}))
        refl = Vector{Int}[[n - 1], [1], (Int[] for _ in 3:r)...]
        r > 1 && @test X[findfirst(==(refl), partitionTuples(n, r)), :] ==
          tr.(t.reps)
    end
    # CHEVIE's CharTable(ComplexReflectionGroup(3, 1, 2)), second row
    t = charTableImprimitive(3, 2)
    @test t.irrs[2, :] ==
      [2, -E(3)^2, -E(3), 2 * E(3), -1, 2 * E(3)^2, 0, 0, 0]
    @test t.classnames ==
      ["11..", "1.1.", "1..1", ".11.", ".1.1", "..11", "2..", ".2.", "..2"]
    # brackets around a partition with a part >= 10, as CHEVIE's
    name = OrbitAl.charsym.tupleLabel
    @test name([[11], [1, 1]]) == "(11).11" &&
      name([[1, 1], [11]]) == "11.(11)"
    @test name([[10, 1], Int[], [2]]) == "(10,1)..2"
    @test allunique(name.(partitionTuples(13, 2)))
    @test_throws ArgumentError charTableImprimitive(3, 0)
    @test_throws ArgumentError charTableWreathSymmetric(
      charTableSymmetric(2), -1)
    # the representatives lie in distinct classes of the right lengths
    t = charTableImprimitive(3, 3)
    cls, class = elementClasses(t.group)
    ks = [class[z] for z in t.reps]
    @test allunique(ks) && [length(cls[k]) for k in ks] == t.lens &&
      order.(t.reps) == t.ords

    # S3 wr S2, as in Pfeiffer's Character tables of Weyl groups in GAP (rows
    # up to order: GAP's S3 has its characters in another order)
    t = charTableWreathSymmetric(charTableSymmetric(3), 2)
    gap = [[1, -1, 1, 1, -1, 1, -1, 1, -1], [4, -2, 1, 0, 1, -2, 0, 0, 0],
      [2, 0, 2, -2, 0, 2, 0, 0, 0], [4, 0, -2, 0, 0, 1, -2, 0, 1],
      [4, 2, 1, 0, -1, -2, 0, 0, 0], [1, 1, 1, 1, 1, 1, -1, -1, -1],
      [1, -1, 1, 1, -1, 1, 1, -1, 1], [4, 0, -2, 0, 0, 1, 2, 0, -1],
      [1, 1, 1, 1, 1, 1, 1, 1, 1]]
    @test Set([Int.(t.irrs[i, :]) for i in 1:9]) == Set(gap)
    @test t.lens == [1, 6, 4, 9, 12, 4, 6, 18, 12] &&
      t.ords == [1, 2, 3, 2, 6, 3, 2, 4, 6]

    # G(r, p, n): against the Dixon-Schneider table of the group, classes
    # matched by the representatives; G(8, 8, 4) has characters split in 4
    for (r, p, n) in [(2, 2, 4), (3, 3, 3), (4, 2, 3), (4, 4, 4), (8, 8, 4),
      (4, 2, 1), (5, 5, 2)]
        t = charTableImprimitive(r, p, n)
        @test size(t.group) == r^n * factorial(n) ÷ p &&
          order.(t.reps) == t.ords
        ct = charTable(t.group)
        cls, class = elementClasses(t.group)
        pos = Dict(class[z] => j for (j, z) in enumerate(ct.reps))
        perm = [pos[class[z]] for z in t.reps]
        @test sort(perm) == eachindex(ct.reps) && t.lens == ct.lens[perm]
        @test Set(eachrow(t.irrs)) == Set(eachrow(ct.irrs[:, perm]))
    end
    @test charTableImprimitive(4, 1, 3).irrs ==
      charTableImprimitive(4, 3).irrs
    @test_throws ArgumentError charTableImprimitive(4, 3, 2)
    # CHEVIE's CharTable(ComplexReflectionGroup(4, 4, 4)), with names
    t = charTableImprimitive(4, 4, 4)
    @test t.charnames[1:7] ==
      ["1+", "1I", "1-", "1-I", ".11.1.1", ".11+", ".11-"]
    @test t.classnames[end-3:end] == ["4...+", "4...I", "4...-", "4...-I"]
    @test t.irrs[1, end-3:end] == [2, 0, -2, 0] &&
      t.irrs[2, end-3:end] == [0, -2, 0, 2]
    @test t.irrs[6, end-3:end] == [-1, 1, -1, 1]
    # G(2, 2, n) is CHEVIE's type D_n, with the same names
    t = charTableImprimitive(2, 2, 4)
    @test t.classnames == ["1111.", "11.11", ".1111", "211.", "1.21", "2.11",
      "22.+", "22.-", ".22", "31.", ".31", "4.+", "4.-"]
    @test t.charnames == ["11+", "11-", "1.111", ".1111", "11.2", "1.21",
      ".211", "2+", "2-", ".22", "1.3", ".31", ".4"]
end

@testset "Dihedral Groups" begin
    using OrbitAl.charweyl, OrbitAl.coxeter, OrbitAl.simsgroup
    for m in 3:12
        t = charTableDihedral(m)
        G = SimsGp(t.group.gens, t.group.one)
        @test size(G) == sum(t.lens) == 2m && t.ords == order.(t.reps)
        # all classes and characters, against Dixon
        d = charTable(G)
        col = classOf(G, t.reps).(d.reps)
        @test sort(col) == axes(t.irrs, 2) && t.lens[col] == d.lens
        @test Set(eachrow(t.irrs[:, col])) == Set(eachrow(d.irrs))
        # the same names as for the Coxeter group, on the words in s, t
        u = charTableCoxeter(CoxeterGp(cartanMat("I", 2, m)))
        W = u.group
        img(w) = prod(t.group.gens[coxeterWord(W, w)]; init = t.group.one)
        col = classOf(G, t.reps).(img.(u.reps))
        @test u.charnames == t.charnames && u.irrs == t.irrs[:, col]
    end
    h = ClassHead(400, charTableDihedral(200).lens, Vector{Int}[])
    X = collect.(eachrow(charTableDihedral(200).irrs))[[1:6; 100:103]]
    @test all(scalarProduct(h, x, y) == (x == y) for x in X, y in X)
    @test_throws ArgumentError charTableDihedral(2)
end
