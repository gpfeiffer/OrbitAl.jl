#############################################################################
##
#A  enumerator.jl                                                     OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  A simple coset enumerator: orbit algorithm + Union-Find + relation
#C  variants, and the Reidemeister-Schreier method.
##
#D  This package is developed, documented and tested with Claude Code.
##
module enumerator

using ..permutation
import ..orbits: orbit_with_words, onPoints
import ..permgroup: PermGp
import ..unionfind: find, unite!

export variantsRelations
export CosetTable, coset_table, is_active, active_cosets, perms
export schreier_edges, rewrite, reidemeister_schreier

#############################################################################
##
##  Variants of relations (lists version)
##

##  a letter of a relation in genrel, signed: -t stands for t^-1, the
##  generator invr[t]
letter(genrel, s::Int) = s < 0 ? genrel.invr[-s] : s

##  whether invr pairs each of the generators 1:n with its inverse, or 0
isInvolution(invr, n) = length(invr) == n &&
    all(s -> invr[s] == 0 || 1 <= invr[s] <= n && invr[invr[s]] == s, 1:n)

##  w freely and cyclically reduced: no letter next to its inverse, nor at
##  the end and its inverse at the start
function cyclicReduce(w, invr)
    v = Int[]
    for s in w
        !isempty(v) && invr[last(v)] == s ? pop!(v) : push!(v, s)
    end
    while length(v) > 1 && invr[last(v)] == first(v)
        pop!(v)
        popfirst!(v)
    end
    return v
end

##  the relators l r^-1 of the relations l = r, in generator numbers,
##  cyclically reduced
relators(genrel) =
    [cyclicReduce([letter(genrel, s) for s in [l; -reverse(r)]], genrel.invr)
     for (l, r) in genrel.rels]

"""
    variantsRelations(genrel)

The relation variants of the presentation `genrel` (a named tuple as in
`OrbitAl.presentations`), for coset enumeration: for
each generator `s`, the words `w` with `s = w`, from all rotations of the
relators and of their inverses, sorted by length, and words of equal length
lexicographically.  Letters are generator numbers, and `genrel.invr` gives
the inverse of each; in a relation, a letter `-t` stands for the inverse
`invr[t]` of `t`.  The relators `l r⁻¹`, for the relations `l = r`, are
cyclically reduced first (no letter next to its inverse, also not from the
last letter to the first).

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.presentations, OrbitAl.enumerator

julia> variantsRelations(presentations.A2)   # s1 s2 s1 = s2 s1 s2
2-element Vector{Vector{Vector{Int64}}}:
 [[2, 1, 2, 1, 2]]
 [[1, 2, 1, 2, 1]]
```
"""
function variantsRelations(genrel)
    invr = genrel.invr
    variants = [Set{Vector{Int}}() for _ in genrel.gens]
    for relator in relators(genrel)                      # l * r^-1 = 1
        for (i, s) in enumerate(relator)
            vu = vcat(relator[i+1:end], relator[1:i-1])  #  u s v = 1
            push!(variants[s], reverse(invr[vu]))        #  s = (v u)^{-1}
            push!(variants[invr[s]], vu)                 #  s^-1 = v u
        end
    end
    # by length, and canonically among equal lengths (not in Set order)
    return [sort(collect(v), by = w -> (length(w), w)) for v in variants]
end

#############################################################################
##
##  Coset tables
##
"""
    CosetTable

A coset table under construction.  Cosets are numbered `1, 2, 3, ...`;
`next[x][s]` is the image of coset `x` under generator `s` (`0` if not yet
known), `parent` is a Union-Find forest on the cosets (`parent[x] == x` if
`x` is active), `queue` holds the pending coincidences, `fresh` the edges
whose relations are still to be checked, and `origin[y] = (x, s)` if coset
`y` was defined as `x.s`.  Of the presentation, `invr` lists the inverses of
the generators, and `variants` the relation variants (see
`variantsRelations`).  The number of active cosets is `active`.
"""
mutable struct CosetTable
    next::Vector{Vector{Int}}             # next[x][s], 0 = not yet known
    parent::Vector{Int}                   # Union-Find forest on the cosets
    queue::Vector{Tuple{Int,Int}}         # the pending coincidences
    fresh::Vector{Tuple{Int,Int}}         # the edges (x, s) to be checked
    origin::Vector{Tuple{Int,Int}}        # (x, s) if defined as x.s
    invr::Vector{Int}                     # invr[s] is the inverse of s
    variants::Vector{Vector{Vector{Int}}} # the relation variants
    active::Int                           # the number of active cosets
end

CosetTable(genrel) =
    CosetTable([], [], [], [], [], genrel.invr, variantsRelations(genrel), 0)

##  Union-Find: the active coset that x has been merged into
find(T::CosetTable, x) = find(T.parent, x)

"""
    is_active(T::CosetTable, x)

Whether coset `x` is active, that is, has not been merged into another coset.
"""
is_active(T::CosetTable, x) = T.parent[x] == x

"""
    active_cosets(T::CosetTable)

The list of active cosets of `T`.  Once the enumeration is complete, these
are the cosets of the subgroup, and their number is `T.active`.
"""
active_cosets(T::CosetTable) =
    filter(x -> is_active(T, x), eachindex(T.parent))

##  x.s as an active coset, or 0 if not yet known
image(T::CosetTable, x, s) = (y = T.next[x][s]; y > 0 ? find(T, y) : 0)

##  a new coset, defined as x.s, or the first one if x = 0
function newcoset!(T::CosetTable, x, s)
    push!(T.next, zeros(Int, length(T.invr)))
    push!(T.parent, length(T.parent) + 1)
    push!(T.origin, (x, s))
    T.active += 1
    return length(T.parent)
end

##  define a new coset y = x.s
function sprout!(T::CosetTable, x, s)
    y = newcoset!(T, x, s)
    T.next[x][s] = y
    T.next[y][T.invr[s]] = x
    return y
end

##  the word that defined coset x
function definingWord(T::CosetTable, x)
    word = Int[]
    while x > 1
        x, s = T.origin[x]
        push!(word, s)
    end
    return reverse!(word)
end

function Base.show(io::IO, ::MIME"text/plain", T::CosetTable)
    print(io, "CosetTable: ", T.active, " active of ", length(T.parent),
          " cosets")
    for x in first(active_cosets(T), 12)
        print(io, "\n", lpad(x, 4), ": ",
              rpad(join(definingWord(T, x), "."), 10), " ",
              [image(T, x, s) for s in eachindex(T.invr)])
    end
    T.active > 12 && print(io, "\n   ...")
end

##  the partial action gives up (returns 0) at an unknown image
function underWordPartial(T::CosetTable, x, word)
    for s in word
        x = image(T, x, s)
        x > 0 || return 0
    end
    return x
end

##  the defining action defines new cosets where necessary
function underWordSprout!(T::CosetTable, x, word)
    for s in word
        y = image(T, x, s)
        y > 0 || push!(T.fresh, (x, s))
        x = y > 0 ? y : sprout!(T, x, s)
    end
    return x
end

##  x.s = y, or a coincidence if x.s is already set
function setImage!(T::CosetTable, x, s, y)
    x, y = find(T, x), find(T, y)
    z = T.next[x][s]
    if z == 0
        T.next[x][s] = y
    else
        push!(T.queue, (y, z))
    end
end

##  x.s = y and y.s^-1 = x, an edge to be checked
function link!(T::CosetTable, x, s, y)
    push!(T.fresh, (x, s))
    setImage!(T, x, s, y)
    setImage!(T, y, T.invr[s], x)
end

##  merge the cosets a and b, and their rows: Union-Find with consequences
function unite!(T::CosetTable, a, b)
    b = unite!(T.parent, a, b)   # the coset that is no longer active, or 0
    b > 0 || return
    a = T.parent[b]              # the coset that b is merged into
    T.active -= 1
    for (t, y) in enumerate(T.next[b])     # move b's edges over to a
        y == 0 || link!(T, a, t, y)
    end
end

##  merge the pairs in the queue, which grows while we loop
function coincidences!(T::CosetTable)
    for (a, b) in T.queue
        unite!(T, a, b)
    end
    empty!(T.queue)
end

##  check the relations through the fresh edges, more of which can appear
##  while we loop: if x.s = y, but a variant of s takes x to z, then y = z
function checkEdges!(T::CosetTable)
    for (x, s) in T.fresh, variant in T.variants[s]
        is_active(T, x) || continue          # its edges have been moved
        y, z = image(T, x, s), underWordPartial(T, x, variant)
        z == 0 || z == y || (push!(T.queue, (y, z)); coincidences!(T))
    end
    empty!(T.fresh)
end

##  set x.s = y, with all its consequences
function updateEdge!(T::CosetTable, x, s, y)
    link!(T, x, s, y)
    coincidences!(T)
    checkEdges!(T)
end

##  make sure that x.word = x (nothing to do for the empty word)
function trace!(T::CosetTable, x, word)
    isempty(word) && return
    y = underWordSprout!(T, x, word[1:end-1])
    updateEdge!(T, y, word[end], x)
end

##  if x.s is unknown, find it from the relation variants, or define it.
##  A new coset y = x.s has no other edge, and the relators are cyclically
##  reduced, so no relation closes through the new edge: it needs no check
function finalize!(T::CosetTable, x, s)
    is_active(T, x) && T.next[x][s] == 0 || return
    for variant in T.variants[s]
        y = underWordPartial(T, x, variant)
        y == 0 || return updateEdge!(T, x, s, y)
    end
    sprout!(T, x, s)
end

"""
    coset_table(genrel, sbgp)

Enumerate the cosets of the subgroup generated by the words `sbgp` in the
group with presentation `genrel` (with fields `gens`, `invr` and `rels`).
The generators must be numbered `1:k`, and `invr` must pair them with their
inverses.  In the words, as in the relations, a letter `-t` stands for
`invr[t]`.  Returns a `CosetTable`; its active cosets are the cosets of the
subgroup.  The subgroup must have finite index: otherwise the enumeration
does not stop.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.presentations, OrbitAl.enumerator

julia> A2 = presentations.A2;

julia> T = coset_table(A2, A2.sbgp);           # <s2> in S3

julia> T.active, length(T.parent)
(3, 3)

julia> print([p.list for p in perms(T)])     # s1 and s2 on the 3 cosets
[[2, 1, 3], [1, 3, 2]]
```
"""
function coset_table(genrel, sbgp)
    (; gens, invr) = genrel
    errGens() = ArgumentError("gens must be 1:k, and invr their inverses")
    errSbgp() = ArgumentError("sbgp must be a list of words")
    gens == eachindex(invr) && isInvolution(invr, length(gens)) &&
        all(>(0), invr) || throw(errGens())
    all(word -> word isa AbstractVector, sbgp) || throw(errSbgp())

    T = CosetTable(genrel)
    x = newcoset!(T, 0, 0)
    for word in sbgp
        trace!(T, x, [letter(genrel, s) for s in word])
    end
    for (x, _) in enumerate(T.parent), s in gens  # grows while we loop
        finalize!(T, x, s)
    end
    return T
end

"""
    perms(T::CosetTable)

The permutations of the generators on the active cosets, renumbered
`1, ..., n`.
"""
function perms(T::CosetTable)
    acti = active_cosets(T)
    idx = Dict(x => i for (i, x) in enumerate(acti))
    return Perm[Perm([idx[image(T, x, s)] for x in acti])
                for s in eachindex(T.invr)]
end

##  how to convert a coset table into a permutation group
PermGp(T::CosetTable) = PermGp(perms(T), Perm(T.active))

#############################################################################
##
##  Presentations of subgroups: the Reidemeister-Schreier method
##

"""
    schreier_edges(genrel, P, list)

The Schreier generators of the subgroup: the redundant pairs of Union-Find on
the coset graph, where `P` holds the permutations of the generators on the
cosets and `list` holds the cosets in BFS order, so that the forest is the
BFS tree.  Returns `label, edges, rels`: `label[(x, s)]` is `k` or `-k` for
the pair of non-tree edges `edges[k]`, and `0` for a tree edge; `rels` holds
a relator `[k, k]` for each `edges[k]` that is a loop of an involution.
"""
function schreier_edges(genrel, P, list)
    invr = genrel.invr
    parent = collect(eachindex(list))
    label = Dict{Tuple{Int,Int},Int}()
    edges = Tuple{Int,Int}[]
    rels = Vector{Vector{Int}}()
    for x in list, s in genrel.gens
        haskey(label, (x, s)) && continue
        y = x^P[s]
        if unite!(parent, x, y) > 0         # a tree edge, and its partner
            label[(x, s)] = label[(y, invr[s])] = 0
            continue
        end
        push!(edges, (x, s)); k = length(edges)
        label[(x, s)] = k
        if (y, invr[s]) == (x, s)
            push!(rels, [k, k])       # an involution
        else
            label[(y, invr[s])] = -k
        end
    end
    return label, edges, rels
end

"""
    rewrite(P, label, x, w)

The word `w`, read from the coset `x`, rewritten in the Schreier generators
labelled by `label` (see `schreier_edges`): the word for `t_x w t_{x.w}^-1`.
The letters of `w` are generator numbers, with `invr[t]`, not `-t`, for the
inverse of `t`.
"""
function rewrite(P, label, x, w)
    rel = Int[]
    for s in w
        k = label[(x, s)]
        k == 0 || push!(rel, k)
        x = x^P[s]
    end
    return rel
end

"""
    reidemeister_schreier(genrel, sbgp)

A presentation of the subgroup generated by the words `sbgp` in the group
with presentation `genrel`, which must have finite index.  Returns a named
tuple: `index`, the Schreier transversal `word` (a word for each coset), the
generators `edges` (a non-tree edge `(x, s)` for the Schreier generator
`t_x s t_{x.s}^-1`), the relators `rels` (words in `±k` for `edges[k]`, each
once), and the permutations `perms` of the generators on the cosets.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.presentations, OrbitAl.enumerator

julia> A2 = presentations.A2;

julia> P = reidemeister_schreier(A2, A2.sbgp);   # <s2> in S3

julia> P.index, P.edges
(3, [(1, 2), (3, 1)])
```
"""
function reidemeister_schreier(genrel, sbgp)
    P = perms(coset_table(genrel, sbgp))
    # a Schreier transversal
    tvl = orbit_with_words(P[genrel.gens], 1, onPoints)
    label, edges, rels = schreier_edges(genrel, P, tvl.list)
    words = relators(genrel)
    for x in tvl.list, w in words
        rel = rewrite(P, label, x, w)
        isempty(rel) || push!(rels, rel)
    end
    return (index = length(tvl.list), word = Dict(zip(tvl.list, tvl.words)),
            edges = edges, rels = unique!(rels), perms = P)
end

end # module
