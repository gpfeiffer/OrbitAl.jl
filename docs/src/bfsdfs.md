# Trees: BFS and DFS

!!! note
    This is an on-demand module. Load it with `using OrbitAl.bfsdfs`.

Breadth first and depth first search on a tree whose nodes know their
children, as in Part 1 of the notebooks: BFS by a `for` loop over a queue
that grows while it is read, DFS by recursion.  The orbit algorithms of
[Orbits](orbits.md) are BFS on a tree that is not given in advance.

```@docs
OrbitAl.bfsdfs.Node
OrbitAl.bfsdfs.BFS
OrbitAl.bfsdfs.DFS
OrbitAl.bfsdfs.tree_print
```
