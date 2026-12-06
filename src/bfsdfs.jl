#############################################################################
##
#A  bfsdfs.jl                                                         OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Simple BFS and DFS on trees of nodes that know their children.
##
module bfsdfs

export Node, BFS, DFS, tree_print

"""
    Node(id, next)

A node of a tree: a label `id` and the list `next` of its children, which
are `Node`s again.  A node with no children is a leaf, `Node(id, [])`.

# Examples
```jldoctest
julia> using OrbitAl.bfsdfs

julia> root = Node(1, [Node(2, [Node(4, [])]), Node(3, [])]);

julia> tree_print(root)
-1-2-4
  -3
```
"""
struct Node
    id
    next::Vector{Node}
end

"""
    BFS(x, visit)

Breadth first search: call `visit` on each node of the tree with root `x`,
level by level, by a `for` loop over a growing queue.

# Examples
```jldoctest
julia> using OrbitAl.bfsdfs

julia> root = Node(1, [Node(2, [Node(4, [])]), Node(3, [])]);

julia> BFS(root, x -> print(x.id, " "))
1 2 3 4
```
"""
function BFS(x, visit)
    Q = [x]
    for y in Q
        visit(y)
        append!(Q, y.next)
    end
end

"""
    DFS(x, visit)

Depth first search: call `visit` on each node of the tree with root `x`,
each node before its children, by recursion.

# Examples
```jldoctest
julia> using OrbitAl.bfsdfs

julia> root = Node(1, [Node(2, [Node(4, [])]), Node(3, [])]);

julia> DFS(root, x -> print(x.id, " "))
1 2 4 3
```
"""
function DFS(x, visit)
    visit(x)
    for z in x.next
        DFS(z, visit)
    end
end

"""
    tree_print(x)

Print the tree with root `x`, one branch per line, each child below the
first child of its parent (see [`Node`](@ref OrbitAl.bfsdfs.Node) for an
example).
"""
function tree_print(x, indent = "", first = true)
    first || print("\n", indent)
    label = "-" * string(x.id)
    print(label)
    first = true
    for c in x.next
        tree_print(c, indent * " "^length(label), first)   # the width of the label
        first = false
    end
end

end # module
