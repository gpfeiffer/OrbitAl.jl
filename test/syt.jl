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
    @test length(partitions(6)) == 11
end

@testset "Hook Length Formula" begin
    @test all(hookFormula(lambda) == length(standardYTs(lambda)) for n in 0:7 for lambda in partitions(n))
    @test sum(hookFormula(lambda)^2 for lambda in partitions(8)) == factorial(8)
    # beyond typemax(Int): a BigInt, still sum f^2 = n!
    @test hookFormula(fill(6, 7)) isa BigInt && hookFormula([3, 2]) isa Int
    @test sum(big(hookFormula(λ))^2 for λ in partitions(36)) == factorial(big(36))
    # the Young lattice below the staircase (5, 4, 3, 2, 1): Catalan(6) = 132
    @test length(OrbitAl.syt.youngLattice(collect(5:-1:1)).list) == 132
end
