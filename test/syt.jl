##  Tests for src/syt.jl
using Test
import Random
using OrbitAl
using OrbitAl.syt

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Newton Sums and Compositions" begin
    list = [1, 3, 6, 10]
    @test newtonDif(newtonSum(list)) == list
    @test newtonSum(newtonDif(list)) == list
    @test newtonDifR(newtonSumR(list)) == list
    @test newtonSumR(newtonDifR(list)) == list
    set, composition = [4, 5, 7], [1, 1, 1, 3, 2, 1]
    @test compositionSubset(9, set) == composition
    @test subsetComposition(9, composition) == set
    # the empty list, ranges, fractions
    for f in (newtonDif, newtonSum, newtonDifR, newtonSumR)
        @test f(Int[]) == Int[]
    end
    @test newtonDif(1:3) == [1, 1, 1] && newtonDifR(3:-1:1) == [1, 1, 1]
    @test newtonDif([1//2, 1]) == [1//2, 1//2]
    # mutually inverse, for all subsets
    for n in 1:7, set in subsets(1:n-1)
        com = compositionSubset(n, set)
        @test sum(com) == n && subsetComposition(n, com) == set
    end
    @test compositionSubset(0, Int[]) == subsetComposition(0, Int[]) == []
    @test compositionSubset(3, 1:2) == [3]
    @test subsetComposition(3, 1:2) == [2]
    @test_throws ArgumentError compositionSubset(4, [4])
    @test_throws ArgumentError compositionSubset(4, [0, 1])
    @test_throws ArgumentError subsetComposition(5, [1, 1])
    @test_throws ArgumentError subsetComposition(2, [2, 0])
end

@testset "Subsets" begin
    @test takeAway([3, 1, 3, 2], 2) == [3, 1, 3]
    @test takeAway(1:3, 2) == [1, 3]
    @test takeAway(Set([1, 2]), 2) == Set([1])
    @test takeAway([1, 2], 5) == [1, 2]
    set = [1, 2, 3]
    all8 = subsets(set)
    @test length(all8) == 8 == length(unique(all8))
    @test all8[1] == set && all8[1] !== set && all8[end] == []
    @test subsets(1:3) == all8
    @test Set(subsets(Set(set))) == Set(Set.(all8))
    @test subsets(Int[]) == [[]]
end

# the partitions of n with parts at most m, by recursion
parts(n, m = n) = n == 0 ? [Int[]] :
    [[k; p] for k in 1:min(n, m) for p in parts(n - k, k)]

@testset "Partitions" begin
    @test partitions(0) == [[]] && partitions(1) == [[1]]
    @test length(partitions(6)) == 11
    @test all(partitions(n) == parts(n) == sort(parts(n)) for n in 0:15)
    @test_throws ArgumentError partitions(-1)

    # as many tuples as r-tuples of partitions of sizes adding up to n
    for n in 0:5, r in 1:3
        tuples = partitionTuples(n, r)
        sizes = Iterators.filter(s -> sum(s) == n,
                                 Iterators.product(fill(0:n, r)...))
        @test allunique(tuples)
        @test all(t -> length(t) == r && sum(sum, t) == n, tuples)
        @test all(t -> all(p -> p in parts(sum(p)), t), tuples)
        @test length(tuples) ==
            sum(prod(length(parts(k)) for k in s) for s in sizes)
    end
    @test partitionTuples(4, 1) == [[p] for p in partitions(4)]
    @test partitionTuples(3, 2) == [
        [[1, 1, 1], []], [[1, 1], [1]], [[1], [1, 1]], [[], [1, 1, 1]],
        [[2, 1], []], [[1], [2]], [[2], [1]], [[], [2, 1]],
        [[3], []], [[], [3]]]
    @test partitionTuples(0, 2) == [[[], []]]
    @test isempty(partitionTuples(2, 0))
    @test_throws ArgumentError partitionTuples(-1, 2)
    @test_throws ArgumentError partitionTuples(2, -1)

    @test histogram([3, 1, 1]) == [2, 0, 1, 0, 0] && histogram(Int[]) == []
    @test all(sum(k * a for (k, a) in pairs(histogram(p)); init = 0) == n
              for n in 0:7 for p in partitions(n))

    conj = conjugatePartition
    @test conj([4, 2, 1]) == [3, 2, 1, 1] && conj(Int[]) == []
    @test all(conj(conj(p)) == p for n in 0:8 for p in partitions(n))
end

# whether tab is a standard tableau of shape lambda
function isStandard(tab, lambda)
    length.(tab) == lambda && all(issorted, tab) || return false
    sort(reduce(vcat, tab; init = Int[])) == 1:sum(lambda) || return false
    return all(all(tab[r][c] < tab[r+1][c] for c in eachindex(tab[r+1]))
               for r in 1:length(tab)-1)
end

@testset "Standard Young Tableaux" begin
    for n in 0:7, lambda in partitions(n)
        tabs = tableauPath.(standardYTs(lambda))
        @test length(tabs) == hookFormula(lambda) && allunique(tabs)
        @test all(tab -> isStandard(tab, lambda), tabs)
    end
    @test tableauPath([(1, 1), (2, 1), (1, 2)]) == [[1, 3], [2]]
    @test standardYTs(Int[]) == [[]] && tableauPath([]) == []
    @test standardYTs(2:-1:1) == standardYTs([2, 1])
    for lambda in ([2, 0], [1, 2], [0], [2, -1])
        @test_throws ArgumentError standardYTs(lambda)
        @test_throws ArgumentError hookFormula(lambda)
        @test_throws ArgumentError conjugatePartition(lambda)
    end
end

@testset "Hook Length Formula" begin
    @test sum(hookFormula(λ)^2 for λ in partitions(8)) == factorial(8)
    # beyond typemax(Int): a BigInt, still sum f^2 = n!
    @test hookFormula(fill(6, 7)) isa BigInt && hookFormula([3, 2]) isa Int
    @test sum(big(hookFormula(λ))^2 for λ in partitions(36)) ==
        factorial(big(36))
    # the Young lattice below the staircase (5, 4, 3, 2, 1): Catalan(6) = 132
    @test length(OrbitAl.syt.youngLattice(5:-1:1).list) == 132
end
