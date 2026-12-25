#############################################################################
##
#A  syt.jl                                                            OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
#B    This package is developed, documented and tested with Claude Code.
##
#C  Partitions and standard Young tableaux as orbits under suitable actions.
##
module syt

using ..orbits

export newtonDif, newtonSum, newtonDifR, newtonSumR
export compositionSubset, subsetComposition
export takeAway, subsets, partitions, partitionTuples, histogram
export standardYTs, hookFormula, tableauPath

#############################################################################
##
##  newtonSum(list) and newtonDif(list)
##
##  Newton's partial sums and forward differences of a list
##
##  properties:
##    newtonDif(newtonSum(list)) = list
##    newtonSum(newtonDif(list)) = list
##

## [l_1, l_2 ..  l_n] -> [l_1, l_2 - l_1, l_3 - l_2 .. l_n - l_{n-1}]
"""
    newtonDif(list)

Compute the Newton forward differences of `list`. Returns a vector whose
first element is `list[1]` and whose remaining elements are the differences
between consecutive elements.

Inverse of `newtonSum`: `newtonDif(newtonSum(list)) == list`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.syt

julia> print(newtonDif([1, 3, 6, 10]))
[1, 2, 3, 4]
```
"""
newtonDif(list::AbstractVector) = diff([0; list])

## [s_1, s_2 ..  s_n] -> [s_1, s_1 + s_2, s_1 + s_2 + s_3 .. s_1 + ... + s_n]
"""
    newtonSum(list)

Compute the Newton partial (cumulative) sums of `list`. The `k`-th element
of the result is `list[1] + list[2] + … + list[k]`.

Inverse of `newtonDif`: `newtonSum(newtonDif(list)) == list`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.syt

julia> print(newtonSum([1, 2, 3, 4]))
[1, 3, 6, 10]
```
"""
newtonSum(list::AbstractVector) = cumsum(list)

##  right handed versions:
##    newtonDifR(newtonSumR(list)) = list
##    newtonSumR(newtonDifR(list)) = list
##

## [l_1, l_2 ..  l_n] -> [l_2 - l_1 .. l_n - l_{n-1}, l_n]
"""
    newtonDifR(list)

Right-handed Newton differences: the mirror image of `newtonDif` applied
right-to-left. For a non-increasing sequence (such as a partition), the
`k`-th element of the result is `list[k] - list[k+1]` (with `list[end]` as
the last element), giving a non-negative vector.

Inverse of `newtonSumR`: `newtonDifR(newtonSumR(list)) == list`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.syt

julia> print(newtonDifR([6, 5, 3]))
[1, 2, 3]
```
"""
newtonDifR(list::AbstractVector) = reverse(newtonDif(reverse(list)))

## [s_1, s_2 ..  s_n] -> [s_1 + ... + s_n, s_2 + ... + s_n .. s_n]
"""
    newtonSumR(list)

Right-handed Newton partial sums: the mirror image of `newtonSum` applied
right-to-left. The `k`-th element of the result is
`list[k] + list[k+1] + … + list[end]`.

Inverse of `newtonDifR`: `newtonSumR(newtonDifR(list)) == list`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.syt

julia> print(newtonSumR([1, 2, 3]))
[6, 5, 3]
```
"""
newtonSumR(list::AbstractVector) = reverse(newtonSum(reverse(list)))

#############################################################################
##
##  Compositions (of n) vs Subsets (of {1..n-1})
##
##  how to turn a subset of [1..n-1] into a composition of n:
##  * find the complement cmp of L in [1..n]
##  * compute Newton differences of cmp
##  e.g. n = 9, L =    45 7  \subseteq [1..8],
##            cmp = 123  6 89,
##            com = 111  3 21.
##
"""
    compositionSubset(n, set)

Given a subset `set ⊆ 1:n-1`, return the composition of `n` whose partial
sums form the complement of `set` in `1:n`.

Inverse of `subsetComposition`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.syt

julia> print(compositionSubset(9, [4, 5, 7]))
[1, 1, 1, 3, 2, 1]
```
"""
function compositionSubset(n::Int, set::AbstractVector{Int})
    err() = ArgumentError("$set is not a subset of 1:$(n - 1)")
    n >= 0 && set ⊆ 1:n-1 || throw(err())
    return newtonDif(setdiff(1:n, set))
end

##  how to turn a composition of n into a subset of [1..n-1]
"""
    subsetComposition(n, com)

Given a composition `com` of `n`, return the subset of `1:n-1` corresponding
to the complement of the partial sums of `com` in `1:n`.

Inverse of `compositionSubset`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.syt

julia> print(subsetComposition(9, [1, 1, 1, 3, 2, 1]))
[4, 5, 7]
```
"""
function subsetComposition(n::Int, com::AbstractVector{Int})
    err() = ArgumentError("$com is not a composition of $n")
    all(>(0), com) && sum(com) == n || throw(err())
    return setdiff(1:n, newtonSum(com))
end

##  take-away action
"""
    takeAway(set, s)

Remove element `s` from `set` and return the resulting set, a new one.  The
other elements of a vector keep their order.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.syt

julia> print(takeAway([1, 2, 3], 2))
[1, 3]
```
"""
takeAway(set, s) = filter(!=(s), set)

##  power set as orbit under take-away
"""
    subsets(set)

Compute all subsets of `set` as the orbit of `set` under the take-away
action.  Returns a vector of all subsets, starting with a copy of `set`: as
`Set`s if `set` is one, and as vectors if it is a vector or a range.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.syt

julia> subsets([1, 2])
4-element Vector{Vector{Int64}}:
 [1, 2]
 [2]
 [1]
 []
```
"""
function subsets(set)
    full = set isa AbstractSet ? copy(set) : collect(set)
    return orbitl(full, full, takeAway)
end

"""
    partitions(n)

All integer partitions of `n`, as non-increasing integer vectors in
lexicographic order (the all-ones partition first, `[n]` last), as GAP's
`Partitions(n)`.  `partitions(0)` is `[Int[]]`, the empty partition.

After the function `partitions` of G. Pfeiffer, Character tables of Weyl
groups in GAP, Bayreuther Math. Schr. 47 (1994) 165–222.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.syt

julia> partitions(4)
5-element Vector{Vector{Int64}}:
 [1, 1, 1, 1]
 [2, 1, 1]
 [2, 2]
 [3, 1]
 [4]
```
"""
function partitions(n::Int)
    n >= 0 || throw(ArgumentError("n = $n must not be negative"))
    n == 0 && return [Int[]]

    # No recursion: the partitions of k with parts at most m are those with
    # parts at most m - 1, and m followed by a partition of k - m with parts
    # at most m.
    #
    # pm[k]: the partitions of k with largest part at most m, for k <= n - m.
    # A part m only ever goes into pm[k] for k <= n - m, so in the end pm[k]
    # holds exactly the partitions of k with parts at most n - k.  Stopping
    # at m = n÷2 loses none: either n - k <= n÷2, or k <= n÷2 bounds the
    # parts.
    pm = [Vector{Int}[] for _ in 1:n-1]
    for m in 1:n÷2
        push!(pm[m], [m])
        for k in m+1:n-m, t in pm[k-m]
            push!(pm[k], [m; t])
        end
    end

    # a first part k, then a partition of n - k from pm[n - k], whose parts
    # are therefore at most n - (n - k) = k
    res = [[k; t] for k in 1:n-1 for t in pm[n-k]]
    return push!(res, [n])
end

"""
    partitionTuples(n, r)

The `r`-tuples of partitions of total size `n`, in the order of GAP's (and
CHEVIE's) `PartitionTuples(n, r)`: built as [`partitions`](@ref), by adding
a largest part `m` to a component at or after the one that got the last
`m`.  They label the classes and the characters of the wreath product of a
group with `r` classes and ``S_n``.

# Examples
```jldoctest
julia> using OrbitAl.syt

julia> partitionTuples(2, 2)
5-element Vector{Vector{Vector{Int64}}}:
 [[1, 1], []]
 [[1], [1]]
 [[], [1, 1]]
 [[2], []]
 [[], [2]]
```
"""
function partitionTuples(n::Int, r::Int)
    err() = ArgumentError("n = $n and r = $r must not be negative")
    n >= 0 && r >= 0 || throw(err())
    empty = [Int[] for _ in 1:r]
    n == 0 && return [empty]

    # the tuples got from tup, with parts at most m, by a new largest part m
    # in one component: not before the last one that has a part m already
    function added(tup, m)
        last = findlast(p -> !isempty(p) && p[1] == m, tup)
        return map(something(last, 1):r) do i
            new = copy(tup)
            new[i] = [m; tup[i]]
            return new
        end
    end

    # pm[k]: the tuples of size k with parts at most m, as in partitions
    pm = [Vector{Vector{Int}}[] for _ in 1:n-1]
    for m in 1:n÷2
        append!(pm[m], added(empty, m))
        for k in m+1:n-m, tup in pm[k-m]
            append!(pm[k], added(tup, m))
        end
    end

    # a largest part k, then a tuple of n - k
    res = Vector{Vector{Int}}[]
    for k in 1:n-1, tup in pm[n-k]
        append!(res, added(tup, k))
    end
    return append!(res, added(empty, n))
end

"""
    histogram(pi)

The histogram of the partition `pi` of `n`: the list ``[a_1, …, a_n]``,
``a_k`` the number of parts ``k`` of `pi`, which is the exponential notation
``1^{a_1} 2^{a_2} ⋯ n^{a_n}`` of `pi`.

# Examples
```jldoctest
julia> using OrbitAl.syt

julia> print(histogram([3, 1, 1]))
[2, 0, 1, 0, 0]
```
"""
function histogram(pi)
    a = zeros(Int, sum(pi; init = 0))
    for k in pi
        a[k] += 1
    end
    return a
end

##  the conjugate partition: the column lengths of alpha
conjugatePartition(alpha) =
    [count(>=(j), alpha) for j in 1:maximum(alpha; init = 0)]

##  an error unless lambda is a partition: positive parts, not increasing
function checkPartition(lambda)
    err() = ArgumentError("$lambda is not a partition")
    all(>(0), lambda) && issorted(lambda; rev = true) || throw(err())
end

#############################################################################
##
##  SYT: a standard Young tableau is a shortest path in the Young lattice
##

# Remove a box from row k of the partition lambda (the caller ensures
# lambda[k] > lambda[k+1]), and the row if that was its only box.
function removeBox(lambda, k)
    new = copy(lambda)
    new[k] -= 1
    new[k] == 0 && pop!(new)
    return new
end

# an edge of the Young lattice, to the partition at position `pos`, removing
# the box (row, col); a box (row, col); a path of boxes
const Edge = @NamedTuple{pos::Int, row::Int, col::Int}
const Box = Tuple{Int, Int}
const Path = Vector{Box}

# Build the Hasse diagram of the Young lattice from `lambda` down to the
# empty partition via a BFS. Each directed edge records the (row, col) of the
# removed box, used to reconstruct the entry positions in a standard Young
# tableau.
#
# Returns (list = partitions in BFS order, next = adjacency list of
# (pos, row, col) named tuples for each node).
function youngLattice(lambda)
    checkPartition(lambda)

    ## orbit-with-edges
    list = Vector{Int}[lambda]
    index = Dict(list[1] => 1)
    next = [Edge[]]

    ## how to add to the list: y, with an edge from the i-th partition
    function grow(i, y, r, c)
        pos = get!(index, y) do
            push!(list, y)
            push!(next, Edge[])
            length(list)
        end
        push!(next[i], (pos = pos, row = r, col = c))
    end

    for (i, x) in enumerate(list)
        dif = newtonDifR(x)            # dif[k] > 0: row k has a corner
        for k in reverse(eachindex(x))
            dif[k] > 0 && grow(i, removeBox(x, k), k, x[k])
        end
    end
    return (list = list, next = next)
end

"""
    standardYTs(lambda)

Return all standard Young tableaux of shape `lambda` (a partition given as
a non-increasing integer vector). Each tableau is represented as a path in
the Young lattice: a vector of `(row, col)` pairs where the `i`-th pair is
the position of entry `i` in the tableau.

See also `tableauPath` to convert a path into a row-array representation.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.syt

julia> length(standardYTs([2, 1]))
2

julia> length(standardYTs([3, 2, 1]))
16
```
"""
function standardYTs(lambda)
    next = youngLattice(lambda).next

    # paths[x]: the paths from the empty partition, the last node, to node x.
    # Edges lead to later nodes, whose paths are complete when x is reached.
    paths = [Path[] for _ in next]
    push!(paths[end], Box[])
    for x in reverse(eachindex(next)), z in next[x], p in paths[z.pos]
        push!(paths[x], [p; [(z.row, z.col)]])
    end
    return paths[1]
end

"""
    hookFormula(lambda)

Return the number ``f^\\lambda`` of standard Young tableaux of shape
`lambda`, by the hook length formula
``f^\\lambda = n! / \\prod_{(i,j)} h(i,j)``, where the hook length
``h(i, j)`` of the box ``(i, j)`` counts the boxes to its right, the boxes
below it, and the box itself.  This is also the dimension of the Specht
module of `lambda`.  An `Int`, or a `BigInt` if it is larger than
`typemax(Int)` (from ``n = 36`` on).

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.syt

julia> hookFormula([2, 2, 1])
5

julia> all(hookFormula(λ) == length(standardYTs(λ)) for λ in partitions(6))
true
```
"""
function hookFormula(lambda)
    checkPartition(lambda)
    cols = conjugatePartition(lambda)
    hooks = prod((lambda[i] - j + cols[j] - i + 1
                  for i in eachindex(lambda) for j in 1:lambda[i]);
                 init = big(1))
    f = factorial(big(sum(lambda))) ÷ hooks
    return f <= typemax(Int) ? Int(f) : f
end

"""
    tableauPath(path)

Convert a standard Young tableau path (a vector of `(row, col)` pairs, as
returned by `standardYTs`) into a row array, where `tab[r][c]` is the entry
placed in row `r`, column `c`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.syt

julia> paths = standardYTs([2, 1]);

julia> tableauPath(paths[1])
2-element Vector{Vector{Int64}}:
 [1, 2]
 [3]

julia> tableauPath(paths[2])
2-element Vector{Vector{Int64}}:
 [1, 3]
 [2]
```
"""
function tableauPath(path)
    tab = Vector{Int}[]
    for i in eachindex(path)
        r, c = path[i]
        c == 1 && push!(tab, [])
        push!(tab[r], i)
    end
    return tab
end

end # module
