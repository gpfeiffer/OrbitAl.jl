##  Tests for src/charlattice.jl
using Test
import Random
using OrbitAl
using OrbitAl.chartab, OrbitAl.charlattice
using OrbitAl.cyclotomics

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Irreducibles from Characters" begin
    h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]])     # S3
    @test irreducibles(h, [[1, 1, 1], [3, 1, 0]]) ==
      [[1, 1, 1], [1, -1, 1], [2, 0, -1]]
    # induced from cyclic subgroups alone: a sublattice of index 2, no norm
    # 1; the irreducibles are the only completion by the dual lattice
    X3 = [[1, 1, 1], [1, -1, 1], [2, 0, -1]]
    @test irreducibles(h, inducedCyclic(h)) == X3
    cands = inducedCyclic(h)
    @test !OrbitAl.charlattice.latticeRound!(h, Vector{Int}[], cands)
    @test length(cands) == 3 && all(x -> scalarProduct(h, x, x) > 1, cands)
    @test map(Set, completions(h, Vector{Int}[], cands)) == [Set(X3)]
    @test isempty(completions(h, [[1, 1, 1]], cands))         # rank 3, not 2
    # the vectors of norm 2 of the hexagonal lattice, up to sign
    @test sort(OrbitAl.charlattice.shortVectors([2 1; 1 2], 2)) ==
      [[-1, 1], [0, 1], [1, 0]]
    @test irreducibles(h, vcat([[1, 1, 1]], inducedCyclic(h))) ==
      [[1, 1, 1], [1, -1, 1], [2, 0, -1]]
    # the rows of a matrix; the identity must come first
    @test irreducibles(h, eachrow([1 1 1; 3 1 0])) ==
      [[1, 1, 1], [1, -1, 1], [2, 0, -1]]
    @test_throws ArgumentError irreducibles(ClassHead(6, [3, 1, 2],
      [[2, 1], [2], [2, 3, 3]]), [[1, 1, 1]])

    # the reduction with irrational values: A5 from three sums of characters
    A5 = PermGp([Perm(5, [[1, 2, 3]]), Perm(5, [[1, 2, 3, 4, 5]])], Perm(5))
    t = charTable(A5)
    ha = ClassHead(60, t.lens, Vector{Int}[])
    X = [t.irrs[i, :] for i in 1:5]
    irr = [X[1]]
    cands = [X[1] + X[2] + X[4], X[4] + X[5], X[2] + X[4] + X[5]]
    OrbitAl.charlattice.sweep!(ha, irr, cands)
    @test length(irr) == 1
    @test OrbitAl.charlattice.latticeRound!(ha, irr, cands)
    @test Set(irr) == Set(X) && isempty(cands)

    # completions with irrational values: C3, from a sublattice of index 2
    h3 = ClassHead(3, [1, 1, 1], [[1], [1, 2, 3], [1, 3, 2]])
    w = E(3)
    X = [Cyc{Int}[1, 1, 1], Cyc{Int}[1, w, w^2], Cyc{Int}[1, w^2, w]]
    sets = completions(h3, [X[1]], [X[2] + X[3], X[2] - X[3]])
    @test map(Set, sets) == [Set(X[2:3])]
    @test OrbitAl.charlattice.divideExact([2w, Cyc(4)], 2) == [w, 2]
    @test isnothing(OrbitAl.charlattice.divideExact([2w, Cyc(3)], 2))

    # the steps of `irreducibles`, as reported with `verbose = true`
    function steps(args...; kwargs...)
        mktemp() do _, io
            irr = redirect_stdout(io) do
                irreducibles(args...; verbose = true, kwargs...)
            end
            seekstart(io)
            return irr, readlines(io)
        end
    end
    triv = [[1, 1, 1]]
    irr, out = steps(h, triv; extra = [[3, 1, 0]])
    @test irr == X3 && out == [
      "from the characters given: 1 irreducibles",
      "with tensor products and symmetrizations: 1 irreducibles",
      "with Adams operations: 1 irreducibles",
      "with the extra characters: 2 irreducibles",
      "with tensor products and symmetrizations: 3 irreducibles"]
    irr, out = steps(h, inducedCyclic(h))
    @test irr == X3 && out[end] == "with LLL: 3 irreducibles"
    irr, out = steps(h, triv)          # not enough: two are missing
    @test irr == triv &&
      out[end] == "from the dual lattice, 0 ways: 1 irreducibles"

    # LLL with dependent vectors: the even sublattice of Z^2, from five
    # vectors, one of them 0; the Gram matrix is reduced, of determinant 4
    vs = [big.(v) for v in ([2, 0], [0, 2], [1, 1], [3, 3], [0, 0])]
    b = OrbitAl.charlattice.lll(vs, vs, 1)
    @test length(b) == 2 && sort([sum(x .* x) for x in b]) == [2, 2] &&
      abs(b[1][1] * b[2][2] - b[1][2] * b[2][1]) == 2
    @test_throws ErrorException OrbitAl.charlattice.lll(vs, vs, 3)
end
