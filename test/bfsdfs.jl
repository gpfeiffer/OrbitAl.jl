##  Tests for src/bfsdfs.jl
using Test
using OrbitAl
using OrbitAl.bfsdfs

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
    @test sprint(tree_print, root) == "-6-5-4-2\n      -3-1\n  -7"
    # labels wider than one character: children below the first child
    three = Node(3, [Node(5, []), Node(6, [])])
    root = Node(10, [Node(2, [Node(4, [])]), three])
    @test sprint(tree_print, root) == "-10-2-4\n   -3-5\n     -6"
    # double-width characters
    root = Node("日本", [Node(1, []), Node(2, [])])
    @test sprint(tree_print, root) == "-日本-1\n     -2"
end
