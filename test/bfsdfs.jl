##  Tests for src/bfsdfs.jl
using Test
import Random
using OrbitAl
using OrbitAl.bfsdfs

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Trees: BFS and DFS" begin
    # the tree with edges i -> k, the root 6
    nodes = [Node(i, []) for i in 1:7]
    for (i, k) in pairs([3, 4, 4, 5, 6, 6, 6])
        i == k || push!(nodes[k].next, nodes[i])
    end
    root = nodes[6]
    ids(search) = (v = Int[]; search(root, x -> push!(v, x.id)); v)
    @test ids(DFS) == [6, 5, 4, 2, 3, 1, 7]
    @test ids(BFS) == [6, 5, 7, 4, 2, 3, 1]
    out = mktemp() do path, io
        redirect_stdout(() -> tree_print(root), io)
        flush(io)
        read(path, String)
    end
    @test out == "-6-5-4-2\n      -3-1\n  -7"
    # labels wider than one character: children below the first child
    out = mktemp() do path, io
        redirect_stdout(() -> tree_print(Node(10, [Node(2, [Node(4, [])]), Node(3, [Node(5, []), Node(6, [])])])), io)
        flush(io)
        read(path, String)
    end
    @test out == "-10-2-4\n   -3-5\n     -6"
end
