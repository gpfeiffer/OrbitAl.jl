#############################################################################
##
#A  syt.jl                                                            OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
#B    This package is developed, documented and tested with Claude Code.
##
#C  Partitions and Standard Young Tableaus as orbits under suitable actions.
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
function newtonDif(list::AbstractVector)
    isempty(list) && return collect(list)
    return [list[1]; diff(list)]
end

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
compositionSubset(n::Int, set::Vector{Int}) = newtonDif(setdiff(1:n, set))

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
subsetComposition(n::Int, com::Vector{Int}) = setdiff(1:n, newtonSum(com))

##  examples of orbits:

##  take-away action
"""
    takeAway(set, s)

Remove element `s` from `set` and return the resulting set.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.syt

julia> print(takeAway([1, 2, 3], 2))
[1, 3]
```
"""
takeAway(set::Union{Set,Vector}, s) = setdiff(set, (s,))

##  power set as orbit under take-away
"""
    subsets(set)

Compute all subsets of `set` as the orbit of `set` under the take-away
action.
Returns a vector of all subsets (as vectors), starting with `set` itself.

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
subsets(set) = orbitl(set, set, takeAway)

##  partitions of n, recursion-free, as `partitions` in Pfeiffer (1994)
"""
    partitions(n)

All integer partitions of `n`, as non-increasing integer vectors in
lexicographic order (the all-ones partition first, `[n]` last), as GAP's
`Partitions(n)`.  `partitions(0)` is `[Int[]]`, the empty partition.

No recursion: the partitions of ``k`` with largest part at most ``m`` are
those with largest part at most ``m - 1`` together with ``m`` followed by
the partitions of ``k - m`` with largest part at most ``m``.  These lists are
built up for ``m ≤ n/2``, and a partition of ``n`` is a first part ``k``
followed by a partition of ``n - k`` from them.  After the function
`partitions` of G. Pfeiffer, Character tables of Weyl groups in GAP,
Bayreuther Math. Schr. 47 (1994) 165–222.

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
    n == 0 && return [Int[]]
    # the partitions m followed by t
    function prepend(m, t)
        s = Vector{Int}(undef, length(t) + 1)
        s[1] = m
        copyto!(s, 2, t, 1, length(t))
        return s
    end

    # pm[k]: the partitions of k with largest part at most m, for k <= n - m.
    # A part m only ever goes into pm[k] for k <= n - m, so in the end pm[k]
    # holds exactly the partitions of k with parts at most n - k.  Stopping
    # at m = n÷2 loses none: either n - k <= n÷2, or k <= n÷2 bounds the
    # parts.
    pm = [Vector{Int}[] for _ in 1:n-1]
    for m in 1:n÷2
        push!(pm[m], [m])
        for k in m+1:n-m
            for t in pm[k-m]
                push!(pm[k], prepend(m, t))
            end
        end
    end

    # a first part k, then a partition of n - k from pm[n - k], whose parts
    # are therefore at most n - (n - k) = k
    res = Vector{Int}[]
    sizehint!(res, sum(length, pm; init = 0) + 1)
    for k in 1:n-1
        for t in pm[n-k]
            push!(res, prepend(k, t))
        end
    end
    push!(res, [n])
    return res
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
    empty() = [Int[] for _ in 1:r]
    n == 0 && return [empty()]
    # tup with the part m added to component i, as its new largest part
    function added(tup, m, i)
        t = copy(tup)
        t[i] = [m; tup[i]]
        return t
    end

    # pm[k]: (tuple, pos) with parts at most m, pos[m] the component that
    # got the last m
    pm = [Tuple{Vector{Vector{Int}}, Vector{Int}}[] for _ in 1:n-1]
    for m in 1:n÷2
        for i in 1:r
            pos = ones(Int, n - 1); pos[m] = i
            push!(pm[m], (added(empty(), m, i), pos))
        end
        for k in m+1:n-m
            for (tup, pos) in pm[k-m]
                for i in pos[m]:r
                    p = copy(pos); p[m] = i
                    push!(pm[k], (added(tup, m, i), p))
                end
            end
        end
    end

    # a largest part k, then a tuple of n - k
    res = Vector{Vector{Int}}[]
    for k in 1:n-1
        for (tup, pos) in pm[n-k]
            for i in pos[k]:r
                push!(res, added(tup, k, i))
            end
        end
    end
    for i in 1:r
        push!(res, added(empty(), n, i))
    end
    return res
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

#############################################################################
##
##  SYT: a standard Young tableau is a shortest path in the Young lattice
##

# Decrement part k of partition lambda (the caller ensures
# lambda[k] > lambda[k+1]).
function removeBox2(lambda, k)
    new = copy(lambda)
    new[k] -= 1
    return new
end

# Remove a box from row k: drops the row entirely when lambda[k] == 1.
function removeBox1(lambda, k)
    lambda[k] == 1 && return lambda[1:k-1]
    removeBox2(lambda, k)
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

    ## orbit-with-edges
    list = Vector{Int}[lambda]
    index = Dict(lambda => 1)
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

    i = 0
    while i < length(list)
        i += 1
        x = list[i]
        l = length(x)
        if l > 0
            dif = newtonDifR(x)        # dif[k] > 0: row k has a corner
            grow(i, removeBox1(x, l), l, x[l])     # the last row has one
            for k in reverse(1:l-1)
                dif[k] > 0 && grow(i, removeBox2(x, k), k, x[k])
            end
        end
    end
    return (list = list, next = next)
end

# Memoized DFS over the Young-lattice graph. Returns all paths from node `x`
# to the empty partition as vectors of (row, col) pairs; path[i] is the
# position (row, col) of entry i in the standard Young tableau.
function pathfinder(x, next, path)
    if isnothing(path[x])
        path[x] = Path[]
        for z in next[x]
            for p in pathfinder(z.pos, next, path)
                q = copyto!(Path(undef, length(p) + 1), p)
                q[end] = (z.row, z.col)
                push!(path[x], q)
            end
        end
        # base case: the empty partition
        isempty(path[x]) && push!(path[x], Box[])
    end
    return path[x]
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
    path = Union{Nothing, Vector{Path}}[nothing for x in next]
    return pathfinder(1, next, path)
end

"""
    hookFormula(lambda)

Return the number ``f^\\lambda`` of standard Young tableaux of shape
`lambda`,
by the hook length formula ``f^\\lambda = n! / \\prod_{(i,j)} h(i,j)``,
where the hook length ``h(i, j)`` of the box ``(i, j)`` counts the boxes to
its right, the boxes below it, and the box itself.  This is also the
dimension of the Specht module of `lambda`.  An `Int`, or a `BigInt` if it
is larger than `typemax(Int)` (from ``n = 36`` on).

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
    isempty(lambda) && return 1
    cols = [count(>=(j), lambda) for j in 1:lambda[1]]   # the column lengths
    hooks = prod(big(lambda[i] - j + cols[j] - i + 1)
                 for i in eachindex(lambda) for j in 1:lambda[i])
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
