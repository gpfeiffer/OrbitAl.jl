#############################################################################
##
#A  orbits.jl                                                         OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
#B    This package is developed, documented and tested with Claude Code.
##
#C  Orbit algorithms, standard actions.
##
module orbits

using ..permutation
import ..permutation: Perm

import Base: in, isless, size, ==, show, hash

export Orbit
export orbit, onPoints, onRight, onWords, onPairs, onSets
export orbit_with_words, orbit_with_transversal, orbit_with_stabilizer
export orbit_with_schreier
export orbit_with_dist, orbit_with_tree, orbit_with_edges, orbit_with_images
export orbit_with_kids
export orbitl, orbitx, orbitx_with_words, orbitx_with_dist, orbitx_with_edges
export edges_from_images
export orbit_and_more, orbit_and_data
export Item, orbit_with_data

## orbit
"""
    orbit(aaa, x, under)

Compute the orbit of a point `x` under the set of operators `aaa`
using the action function `under(y, a)`, which defines how elements of
the domain are acted upon.

Returns the list of points reachable from `x` by repeatedly applying
the elements of `aaa`.

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> print(orbit([s, t], 1, onPoints))
[1, 2, 3]
```
"""
function orbit(aaa, x, under::Function)
    list = [x]
    for y in list
        for a in aaa
            z = under(y, a)
            z in list || push!(list, z)
        end
    end
    return list
end

"""
    orbitl(aaa, x, under; progress = false)

Like `orbit`, the same list in the same order, but uses a `Dict` for O(1)
membership testing instead of linear search, so it takes linear time.  With
`progress = true`, prints a dot to stdout for each new element discovered.

# Examples
```jldoctest
julia> using OrbitAl

julia> print(orbitl([Perm([2,1])], 1, onPoints))
[1, 2]

julia> orbitl([Perm([2,1])], 1, onPoints; progress = true)
.2-element Vector{Int64}:
 1
 2
```
"""
function orbitl(aaa, x, under::Function; progress::Bool = false)
    list = [x]
    index = Dict(x => 1)
    for y in list
        for a in aaa
            z = under(y, a)
            get!(index, z) do
                push!(list, z)
                progress && print(".")
                length(list)
            end
        end
    end
    return list
end


## common actions (to be used as action function `under`):

"""
    onPoints(x, a)

Act on a point `x` by a permutation `a`, returning `x^a`.

# Examples
```jldoctest
julia> using OrbitAl

julia> onPoints(2, Perm([2,1,3]))
1
```
"""
onPoints(x, a) = x^a

"""
    onRight(x, a)

Act on an element `x` by right-multiplying by `a`, returning `x * a`.

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> onRight(s, t)
Perm([3, 1, 2])
```
"""
onRight(x, a) = x * a

"""
    onPairs(pair, a)

Act on a `Pair` by applying `a` to both components: `first^a => second^a`.

# Examples
```jldoctest
julia> using OrbitAl

julia> onPairs(1 => 2, Perm([2,1,3]))
2 => 1
```
"""
onPairs(pair::Pair, a) = pair.first^a => pair.second^a

"""
    onSets(set, a)

Act on a `Set` by applying `a` to each element: `{x^a : x in set}`.

# Examples
```jldoctest
julia> using OrbitAl

julia> print(sort(collect(onSets(Set([1, 3]), Perm([2, 1, 3])))))
[2, 3]
```
"""
onSets(set::Set, a) = Set(x^a for x in set)

"""
    onWords(word, s)

Extend a word (index sequence) by appending generator index `s`.

# Examples
```jldoctest
julia> using OrbitAl

julia> print(onWords([1, 2], 1))
[1, 2, 1]
```
"""
onWords(word::Vector, s) = [word; s]

"""
    Perm(a, xxx, under)

The permutation induced by `a` on the list `xxx`, under the action `under`:
it maps `i` to the position of `under(xxx[i], a)` in `xxx`.  The list must be
closed under the action of `a`.

# Examples
```jldoctest
julia> using OrbitAl

julia> Perm(Perm([2, 1, 3]), [Set([1, 2]), Set([1, 3]), Set([2, 3])], onSets)
Perm([1, 3, 2])
```
"""
Perm(a, xxx, under::Function) =
    Perm(indexin([under(x, a) for x in xxx], xxx))

## orbit with words
"""
    orbit_with_words(aaa, x, under)

Compute the orbit of `x` under the action of the generators `aaa`,
using the action function `under` and recording the sequence
of generator indices that led to each orbit element.

Returns a named tuple:
- `list`: orbit elements
- `words`: list of index sequences tracing how each was reached

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> o = orbit_with_words([s, t], 1, onPoints);

julia> print(o.list)
[1, 2, 3]

julia> o.words
3-element Vector{Vector{Int64}}:
 []
 [1]
 [1, 2]
```
"""
function orbit_with_words(aaa, x, under::Function)
    list = [x]
    index = Dict(x => 1)
    words = [Int[]] # empty word Int[] maps x to x
    for (i, y) in enumerate(list)
        for (k, a) in enumerate(aaa)
            z = under(y, a)
            get!(index, z) do
                push!(list, z)
                push!(words, onWords(words[i], k))
                length(list)
            end
        end
    end
    return (list = list, words = words)
end

"""
    orbit_with_dist(aaa, x, under)

Compute the orbit of `x` under the generators `aaa` and record the
BFS distance from `x` to each orbit element. Returns a named tuple:
- `list`: the orbit elements
- `dist`: the corresponding distances (word lengths) from `x`

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> o = orbit_with_dist([s, t], 1, onPoints);

julia> print(o.dist)
[0, 1, 2]
```
"""
function orbit_with_dist(aaa, x, under::Function)
    list = [x]
    index = Dict(x => 1)
    dist = [0]
    for (i, y) in enumerate(list)
        for a in aaa
            z = under(y, a)
            get!(index, z) do
                push!(list, z)
                push!(dist, dist[i] + 1)
                length(list)
            end
        end
    end
    return (list = list, dist = dist)
end

## orbit with Schreier tree
"""
    orbit_with_tree(aaa, x, under)

Compute the Schreier tree of the orbit of `x` under the generators `aaa`
using the action function `under`.

Returns a named tuple:
- `list`: a list of orbit elements, in the order they are found
- `tree`: a `Dict` mapping each node `z` to `(k => y)`, where:
    - `k` is the generator index used to reach `z`
    - `y` is the parent node so that `z = under(y, aaa[k])`

  The root `x` maps to `0 => x`: generator indices start at 1, so `k == 0`
  says "no generator", and `tree` is a total map on the orbit.  Its keys are
  then the orbit, which is how membership is tested as the orbit grows.

The generators are tried **in the order `aaa` gives them**, so the orbit is
the same for any order and the tree is not: reordering `aaa` is how a caller
asks for a different spanning tree.  The orbit elements have to be hashable,
since `tree` is keyed by them.

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> o = orbit_with_tree([s, t], 1, onPoints);

julia> o.tree[1]
0 => 1

julia> o.tree[2]
1 => 1

julia> o.tree[3]
2 => 2
```
"""
function orbit_with_tree(aaa, x, under::Function)
    list = [x]
    tree = Dict(x => (0 => x))    # its keys are the points found
    for (i, y) in enumerate(list)
        for (k, a) in enumerate(aaa)
            z = under(y, a)
            haskey(tree, z) || begin
                push!(list, z)
                tree[z] = k => y  # combined label and parent
            end
        end
    end
    return (list = list, tree = tree)
end

## orbit with transversal
"""
    orbit_with_transversal(aaa, x, under)

Compute the orbit of `x` under the action of `aaa`, along with
coset representatives. Returns a named tuple:
- `list`: the orbit of `x`
- `reps`: permutations such that `x^reps[i] == list[i]` for each `i`

The generators `aaa` must not be empty: the identity is made from `aaa[1]`.

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> o = orbit_with_transversal([s, t], 1, onPoints);

julia> print([1^r for r in o.reps])
[1, 2, 3]
```
"""
function orbit_with_transversal(aaa, x, under::Function)
    list = [x]
    index = Dict(x => 1)
    reps = [one(aaa[1])] # identity maps x to x
    for (i, y) in enumerate(list)
        for a in aaa
            z = under(y, a)
            get!(index, z) do
                push!(list, z)
                push!(reps, onRight(reps[i], a))
                length(list)
            end
        end
    end
    return (list = list, reps = reps)
end

## orbit with stabilizer
"""
    orbit_with_stabilizer(aaa, x, under)

Compute the orbit of `x` under generators `aaa` using Schreier's Lemma.
Returns a named tuple:
- `list`: the orbit elements
- `reps`: permutations such that `x^reps[i] == list[i]`
- `stab`: Schreier generators for the stabilizer of `x` (may contain
  duplicates)

The generators `aaa` must not be empty: the identity is made from `aaa[1]`.

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> o = orbit_with_stabilizer([s, t], 1, onPoints);

julia> length(o.list)
3

julia> print(unique(o.stab))
Perm[Perm([1, 3, 2])]
```
"""
function orbit_with_stabilizer(aaa, x, under::Function)
    list = [x]
    index = Dict(x => 1)
    reps = [one(aaa[1])]  # identity maps x to x
    stab = typeof(reps[1])[]
    for (i, y) in enumerate(list)
        for a in aaa
            z = under(y, a)
            t = onRight(reps[i], a)
            l = get!(index, z) do
                push!(list, z)
                push!(reps, t)
                length(list)
            end   # x^(reps[i] * a) = x^reps[l]
            t == reps[l] || push!(stab, t / reps[l])
        end
    end
    return (list = list, reps = reps, stab = stab)
end

## orbit with Schreier generators
"""
    orbit_with_schreier(aaa, x, under)

Compute the orbit of `x` under the generators `aaa`, and record for each
generator the images, together with their Schreier generators.  Returns a
named tuple:
- `list`: the orbit elements
- `reps`: permutations such that `x^reps[i] == list[i]`
- `images`: a vector of lists, one per generator, where `images[k][i]` is
  the sparse row `(poss = [l], vals = [h])` with
  `under(list[i], aaa[k]) == list[l]` and the Schreier generator
  `h = reps[i] * aaa[k] / reps[l]`, an element of the stabilizer of `x`

The rows `images[k]` form the **Schreier matrix** of `aaa[k]`: the
permutation matrix of its action on the orbit, with the Schreier generators
in place of the entries `1`.  The generators `aaa` must not be empty: the
identity is made from `aaa[1]`.

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> o = orbit_with_schreier([s, t], 1, onPoints);

julia> foreach(println, o.images[2])
(poss = [1], vals = Perm[Perm([1, 3, 2])])
(poss = [3], vals = Perm[Perm([1, 2, 3])])
(poss = [2], vals = Perm[Perm([1, 2, 3])])
```
"""
function orbit_with_schreier(aaa, x, under::Function)
    list = [x]
    index = Dict(x => 1)
    reps = [one(aaa[1])]  # identity maps x to x
    Row = NamedTuple{(:poss, :vals),
                     Tuple{Vector{Int}, Vector{eltype(reps)}}}
    images = [Row[] for a in aaa]
    for (i, y) in enumerate(list)
        for (k, a) in enumerate(aaa)
            z = under(y, a)
            t = onRight(reps[i], a)
            l = get!(index, z) do
                push!(list, z)
                push!(reps, t)
                length(list)
            end   # x^(reps[i] * a) = x^reps[l]
            push!(images[k], (poss = [l], vals = [t / reps[l]]))
        end
    end
    return (list = list, reps = reps, images = images)
end

## orbit with edges
"""
    orbit_with_edges(aaa, x, under)

Compute the orbit of `x` under the generators `aaa` and return:
- `list`: the list of orbit elements
- `edges`: the edges `(i, j)` of the action graph, one for each pair with
  `under(list[i], a) == list[j]` for some generator `a` and `i ≠ j`.  The
  edges are directed: `(j, i)` is an edge only if some generator maps
  `list[j]` to `list[i]`, as for involutions.  Each edge is listed once,
  in the order found.

# Examples
```jldoctest
julia> using OrbitAl

julia> o = orbit_with_edges([Perm([2,1])], 1, onPoints);

julia> print(o.list)
[1, 2]

julia> print(sort(o.edges))
[(1, 2), (2, 1)]
```
"""
function orbit_with_edges(aaa, x, under::Function)
    list = [x]
    index = Dict(x => 1)
    edges = Tuple{Int, Int}[]
    for (i, y) in enumerate(list)
        for a in aaa
            z = under(y, a)
            l = get!(index, z) do
                push!(list, z)
                length(list)
            end
            i == l || push!(edges, (i, l))
        end
    end
    return (list = list, edges = unique!(edges))
end

"""
    orbit_with_images(aaa, x, under)

Compute the orbit of `x` under the generators `aaa` and record, for
each generator, the list of image indices. Returns a named tuple:
- `list`: the orbit elements
- `images`: a vector of index lists, one per generator, where `images[k][i]`
  is the index of `under(list[i], aaa[k])` in `list`

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> o = orbit_with_images([s, t], 1, onPoints);

julia> print(o.images[1])
[2, 1, 3]

julia> print(o.images[2])
[1, 3, 2]
```
"""
function orbit_with_images(aaa, x, under::Function)
    list = [x]
    index = Dict(x => 1)
    images = [Int[] for a in aaa]
    for (i, y) in enumerate(list)
        for (k, a) in enumerate(aaa)
            z = under(y, a)
            l = get!(index, z) do
                push!(list, z)
                length(list)
            end
            push!(images[k], l)
        end
    end
    return (list = list, images = images)
end

## orbit with kids
"""
    orbit_with_kids(aaa, x, kids)
    orbit_with_kids(x, kids)

Compute the orbit of `x` where an operator yields SEVERAL images:
`kids(y, a)` returns a list of points rather than one. An action is the case
where every list has one element, and a graph is the case of a single
operator, whose `kids(y)` are the neighbours of a vertex, so this is the
orbit algorithm and breadth first search in one function. With no operators
given, `kids` is the only one: it takes the point alone, and the operator is
the function itself.

Returns the list of points reachable from `x`.

# Examples
```jldoctest
julia> using OrbitAl

julia> down(x) = [setdiff(x, [s]) for s in x];

julia> length(orbit_with_kids([1, 2, 3], down))      # the power set
8

julia> orbit_with_kids([1, 2], down)
4-element Vector{Vector{Int64}}:
 [1, 2]
 [2]
 [1]
 []

julia> adj = Dict(1 => [2, 3], 2 => [1], 3 => [1], 4 => [5], 5 => [4]);

julia> print(sort(orbit_with_kids(1, v -> adj[v])))    # the component of 1
[1, 2, 3]
```
"""
function orbit_with_kids(aaa, x, kids::Function)
    list = [x]
    index = Dict(x => 1)
    for y in list, a in aaa, z in kids(y, a)
        get!(index, z) do
            push!(list, z)
            length(list)
        end
    end
    return list
end

orbit_with_kids(x, kids::Function) =
    orbit_with_kids([kids], x, (y, a) -> a(y))

## edges from images
"""
    edges_from_images(images)

Convert the `images` field from [`orbit_with_images`](@ref) into a list of
labeled directed edges. Returns a vector of triples `(i, j, k)` where:
- `i` is the source index
- `j` is the target index (`images[k][i] == j`)
- `k` is the generator index

Self-loops (`i == j`) are excluded.

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> o = orbit_with_images([s, t], 1, onPoints);

julia> print(edges_from_images(o.images))
[(1, 2, 1), (2, 1, 1), (2, 3, 2), (3, 2, 2)]
```
"""
function edges_from_images(images)
    return [
        (i, j, k) for (k,img) in enumerate(images)
        for (i,j) in enumerate(img) if i != j
    ]
end

"""
    orbitx(aaa, xxx, under)

Like `orbit`, but starts from a set of points `xxx` rather than a single
point. Returns the list of all elements reachable from any element of `xxx`.

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> print(orbitx([s, t], [1, 2], onPoints))
[1, 2, 3]
```
"""
function orbitx(aaa, xxx, under::Function)
    list = copy(xxx)
    for y in list
        for a in aaa
            z = under(y, a)
            z in list || push!(list, z)
        end
    end
    return list
end

"""
    orbitx_with_words(aaa, xxx, under)

Like [`orbit_with_words`](@ref OrbitAl.orbits.orbit_with_words), but from
the points `xxx`, as [`orbitx`](@ref OrbitAl.orbits.orbitx): a named tuple
of `list` and `words`, where `words[j][1]` is the index in `xxx` of the
point the word for `list[j]` starts from.
"""
function orbitx_with_words(aaa, xxx, under::Function)
    list = copy(xxx)
    words = [[i] for i in eachindex(xxx)]
    index = Dict(x => i for (i, x) in enumerate(xxx))
    for (i, y) in enumerate(list)
        for (k, a) in enumerate(aaa)
            z = under(y, a)
            get!(index, z) do
                push!(list, z)
                push!(words, onWords(words[i], k))
                length(list)
            end
        end
    end
    return (list = list, words = words)
end

"""
    orbitx_with_dist(aaa, xxx, under)

Like [`orbit_with_dist`](@ref OrbitAl.orbits.orbit_with_dist), but from
the points `xxx`, as [`orbitx`](@ref OrbitAl.orbits.orbitx): a named tuple
of `list` and `dist`, the distance from the nearest point of `xxx`.
"""
function orbitx_with_dist(aaa, xxx, under::Function)
    list = copy(xxx)
    index = Dict(x => i for (i, x) in enumerate(xxx))
    dist = [0 for x in xxx]
    for (i, y) in enumerate(list)
        for a in aaa
            z = under(y, a)
            get!(index, z) do
                push!(list, z)
                push!(dist, dist[i] + 1)
                length(list)
            end
        end
    end
    return (list = list, dist = dist)
end

"""
    orbitx_with_edges(aaa, xxx, under)

Like [`orbit_with_edges`](@ref OrbitAl.orbits.orbit_with_edges), but from
the points `xxx`, as [`orbitx`](@ref OrbitAl.orbits.orbitx): a named tuple
of `list` and `edges`.
"""
function orbitx_with_edges(aaa, xxx, under::Function)
    list = copy(xxx)
    index = Dict(x => i for (i, x) in enumerate(xxx))
    edges = Tuple{Int, Int}[]
    for (i, y) in enumerate(list)
        for a in aaa
            z = under(y, a)
            l = get!(index, z) do
                push!(list, z)
                length(list)
            end
            i == l || push!(edges, (i, l))
        end
    end
    return (list = list, edges = unique!(edges))
end


## orbit_and_more, orbit_and_data: orbit + words + reps + images

"""
    orbit_and_more(aaa, x, under)

Compute the orbit of `x` under generators `aaa` with action `under`,
tracking words, coset representatives, and a generator image table in
parallel arrays.
Returns a named tuple:
- `list`: the orbit elements
- `words`: shortest generator word reaching each element
- `reps`: corresponding coset representative (product of generators)
- `images`: for each generator, the vector of image indices into `list`

The generators `aaa` must not be empty: the identity is made from `aaa[1]`.

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> o = orbit_and_more([s, t], 1, onPoints);

julia> print(o.list)
[1, 2, 3]

julia> o.images
2-element Vector{Vector{Int64}}:
 [2, 1, 3]
 [1, 3, 2]
```
"""
function orbit_and_more(aaa, x, under::Function)
    list = [x]
    index = Dict(x => 1)
    words = [Int[]]
    reps = [one(aaa[1])]
    images = [Int[] for a in aaa]
    for (i, y) in enumerate(list)
        for (k, a) in enumerate(aaa)
            z = under(y, a)
            l = get!(index, z) do
                push!(list, z)
                push!(words, onWords(words[i], k))
                push!(reps, onRight(reps[i], a))
                length(list)
            end
            push!(images[k], l)
        end
    end
    return (list = list, words = words, reps = reps, images = images)
end

"""
    orbit_and_data(aaa, x, under)

Like [`orbit_and_more`](@ref), with the same result:
- `list`: the orbit elements
- `words`: shortest generator word reaching each element
- `reps`: corresponding coset representative (product of generators)
- `images`: for each generator, the vector of image indices into `list`

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> o = orbit_and_data([s, t], 1, onPoints);

julia> print(o.list)
[1, 2, 3]

julia> o.images
2-element Vector{Vector{Int64}}:
 [2, 1, 3]
 [1, 3, 2]
```
"""
function orbit_and_data(aaa, x, under::Function)
    # all the lists in one named tuple, extended in place
    data = (
        list = [x],
        words = [Int[]],
        reps = [one(aaa[1])],
        images = [Int[] for a in aaa]
    )
    index = Dict(x => 1)
    for (i, y) in enumerate(data.list)
        for (k, a) in enumerate(aaa)
            z = under(y, a)
            l = get!(index, z) do
                push!(data.list, z)
                push!(data.words, onWords(data.words[i], k))
                push!(data.reps, onRight(data.reps[i], a))
                length(data.list)
            end
            push!(data.images[k], l)
        end
    end
    return data
end

## Item: a node carrying orbit metadata

"""
    Item(key)

A node object for orbit computation with attached metadata. Wraps a domain
element `key` and provides:
- `next`: list of successor `Item` nodes (one per generator)
- `data`: a `Dict{Symbol, Any}` for arbitrary per-node data (`:idx`, `:rep`,
  `:word`, etc.)

Items are compared and hashed by `key`.

# Examples
```jldoctest
julia> using OrbitAl

julia> a = Item(1); b = Item(1); c = Item(2);

julia> a == b
true

julia> a == c
false
```
"""
struct Item
    key
    next::Vector{Item}
    data::Dict{Symbol, Any}
    Item(key) = new(key, [], Dict())
end

show(io::IO, item::Item) = print(io, "Item(", item.key, ")")
==(lft::Item, rgt::Item) = lft.key == rgt.key
hash(item::Item, h::UInt) = hash(item.key, h)
isless(lft::Item, rgt::Item) = lft.key < rgt.key

"""
    orbit_with_data(aaa, item, under)

Compute the orbit starting from `item` (an `Item` wrapping the seed element)
under generators `aaa` with action `under`. Populates each node's `:idx`,
`:rep`, and `:word` data fields and links successor nodes via `next`.
Returns the list of `Item` nodes.  The generators `aaa` must not be empty:
the identity is made from `aaa[1]`.

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> o = orbit_with_data([s, t], Item(1), onPoints);

julia> length(o)
3

julia> print([x.key for x in o])
[1, 2, 3]
```
"""
function orbit_with_data(aaa, item, under::Function)
    list = [item]
    found = Dict(item => item)    # the node of each key
    item.data[:idx] = 1
    item.data[:rep] = one(aaa[1])
    item.data[:word] = Int[]
    for x in list
        for (k, a) in enumerate(aaa)
            y = Item(under(x.key, a))
            z = get!(found, y) do
                push!(list, y)
                y.data[:idx] = length(list)
                y.data[:rep] = x.data[:rep] * a
                y.data[:word] = onWords(x.data[:word], k)
                y
            end
            push!(x.next, z)
        end
    end
    return list
end

"""
    Orbit

Represents the conjugacy class (or similar orbit) of an element under a
group action. Created by `perm ^ group`, which computes the orbit of `perm`
under conjugation. Fields:
- `group`: the acting group
- `elts`: a sorted list of orbit elements

Supports `in`, `==` (by minimum element), `isless` (by minimum element),
and `size`.  An orbit is shown as its minimum element followed by `^G`.

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> G = PermGp([s, t], one(s));

julia> cc = conjClasses(G);

julia> length(cc)
3

julia> print(cc[1].elts)
Perm[Perm([1, 2, 3])]

julia> cc[2]
Perm([1, 3, 2])^G
```
"""
struct Orbit
    group
    elts # assume sorted!
end

## size, membership, equality, comparison
size(o::Orbit) = length(o.elts)
in(x, o::Orbit) = x in o.elts
==(o::Orbit, other::Orbit) = o.elts[1] == other.elts[1]
hash(o::Orbit, h::UInt) = hash(o.elts[1], h)
isless(o::Orbit, other::Orbit) = o.elts[1] < other.elts[1]

## shown as the minimum element ^G, the notation x^G for an orbit
show(io::IO, o::Orbit) = (show(io, o.elts[1]); print(io, "^G"))

end # module
