#############################################################################
##
#A  permgroup.jl                                                      OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Lightweight Permutation Groups with Applications of Orbit Algorithms
##
module permgroup

using ..permutation
using ..orbits
using ..unionfind: unite!, classes

import Base: in, isless, rand, size, ==, ^, intersect, hash
import ..permutation: isidentity, last_moved, degree, domain

export APermGp, PermGp
export elements, conjClasses, closure, subgroups, subgpClasses
export sizeOfGroup, randomGroupElement, memberOfGroup, wordOfElement
export isPrimePower, zuppos, normalizer, sylowSubgroup
export support, orbitsOfGroup, isTransitive, minimalBlocks, blockSystem, isPrimitive

"""
    APermGp

Abstract supertype for all permutation group types.  A subtype has fields
`gens` and `one`, and methods for `sizeOfGroup(G)`, `memberOfGroup(G, perm)`
and `randomGroupElement(G)`, which `size`, `in` and `rand` call.  The generic
algorithms on `APermGp`, such as `elements`, `conjClasses` and `∩`, use only
these.
"""
abstract type APermGp end

"""
    PermGp(gens, one)

A permutation group with generators `gens::Vector{Perm}` and identity element `one`.

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> G = PermGp([s, t], one(s));

julia> sizeOfGroup(G)
6
```
"""
struct PermGp <: APermGp
    gens::Vector{Perm}
    one::Perm
end

"""
    PermGp(one)

The trivial group, with no generators and identity element `one`.
"""
PermGp(one::Perm) = PermGp(Perm[], one)

"""
    elements(group)

Return all elements of `group` as a sorted vector.
"""
elements(group::APermGp) = sort(orbit(group.gens, group.one, onRight))

## equality, comparison
"""
    group == other

Two groups are equal if each contains the generators of the other, by
membership tests: no elements are listed.  Equal groups have the same order,
and so the same `hash`.  This makes groups usable as points of
`orbit_with_stabilizer`, e.g., under conjugation.
"""
==(group::APermGp, other::APermGp) = all(in(other), group.gens) && all(in(group), other.gens)
hash(group::APermGp, h::UInt) = hash(size(group), h)
isless(group::APermGp, other::APermGp) = elements(group) < elements(other)

"""
    closure(group, a)

Return a new `PermGp` formed by adding generator `a` to `group`.
"""
closure(group::APermGp, a::Perm) = PermGp(union(group.gens, [a]), group.one)
onGroups(x, a) = closure(x, a)

"""
    subgroups(group)

Return all subgroups of `group` as a vector of `PermGp` values,
computed by orbit enumeration under the closure action.
"""
subgroups(group) = orbit(elements(group), PermGp(group.one), onGroups)

## conjugation
class(group::APermGp, a::Perm) = orbit(group.gens, a, onPoints)
^(a::Perm, group::APermGp) = Orbit(group, sort(class(group, a)))

^(group::APermGp, a::Perm) = PermGp([x^a for x in group.gens], group.one)

subgpClass(gp::APermGp, subgp::APermGp) = orbit(gp.gens, subgp, onPoints)
^(subgp::APermGp, group::APermGp) = Orbit(group, sort(subgpClass(group, subgp)))

## conjugacy classes

##  the conjugacy classes of gp as lists of elements, each starting with its
##  representative, the identity first, and a dictionary that maps each
##  element to the number of its class: one pass along the elements (by
##  orbitl with onRight), where each element not yet in a class starts a new
##  one, its orbit under conjugation.  Linear in the order of gp.
function elementClasses(gp::APermGp)
    cls = Vector{Perm}[]
    class = Dict{Perm,Int}()
    for x in orbitl(gp.gens, gp.one, onRight)
        haskey(class, x) && continue
        push!(cls, orbitl(gp.gens, x, onPoints))
        for y in cls[end]
            class[y] = length(cls)
        end
    end
    return cls, class
end

"""
    conjClasses(gp)

Return the conjugacy classes of `gp` as a vector of `Orbit` objects, each
containing the (sorted) elements of one class, the class of the identity
first.  It makes one pass along the elements of `gp`, where each element
not yet in a class starts a new one, its orbit under conjugation, and so
takes time linear in the order of `gp`.

# Examples
```jldoctest
julia> using OrbitAl

julia> S4 = PermGp([Perm(4, [[1, 2]]), Perm(4, [[1, 2, 3, 4]])], Perm(4));

julia> [(size(c), order(c.elts[1])) for c in conjClasses(S4)]
5-element Vector{Tuple{Int64, Int64}}:
 (1, 1)
 (6, 2)
 (6, 4)
 (8, 3)
 (3, 2)
```
"""
conjClasses(gp::APermGp) = [Orbit(gp, sort(c)) for c in first(elementClasses(gp))]

onSubgpClasses(x, a) = onGroups(x.elts[1], a)^(x.group)

"""
    subgpClasses(gp)

Return the conjugacy classes of subgroups of `gp` as a vector of `Orbit` objects.
"""
function subgpClasses(gp::APermGp)
    orbit(elements(gp), PermGp(gp.one)^gp, onSubgpClasses)
end

## is trivial?
is_trivial(group::APermGp) = all(isidentity, group.gens)

## largest moved point
last_moved(group::APermGp) = max(last_moved.(group.gens)...)

"""
    degree(G::APermGp)

The degree `n` of `G`, the number of points on which its elements act.

# Examples
```jldoctest
julia> using OrbitAl

julia> degree(PermGp([Perm([2, 1, 3])], Perm(3)))
3
```
"""
degree(G::APermGp) = degree(G.one)

"""
    domain(G::APermGp)

The domain `1:n` of `G`, the points on which its elements act.

# Examples
```jldoctest
julia> using OrbitAl

julia> domain(PermGp([Perm([2, 1, 3])], Perm(3)))
1:3
```
"""
domain(G::APermGp) = domain(G.one)

"""
    support(G)

The points moved by `G`, in increasing order.

# Examples
```jldoctest
julia> using OrbitAl

julia> support(PermGp([Perm([1, 3, 2, 4, 6, 5])], Perm(6)))
4-element Vector{Int64}:
 2
 3
 5
 6
```
"""
support(G::APermGp) = [x for x in domain(G) if any(g -> x^g != x, G.gens)]

"""
    orbitsOfGroup(G, Ω = domain(G))

The orbits of `G` on the points of `Ω`, one for each orbit that meets `Ω`,
in the order of their first points in `Ω`.  Each orbit is a list as
returned by `orbit`.  By default, `Ω` is the whole domain, and each fixed
point is an orbit of length 1; with `Ω = support(G)`, the fixed points are
left out.

# Examples
```jldoctest
julia> using OrbitAl

julia> G = PermGp([Perm([2, 3, 1, 4, 6, 5])], Perm(6));

julia> orbitsOfGroup(G)
3-element Vector{Vector{Int64}}:
 [1, 2, 3]
 [4]
 [5, 6]

julia> orbitsOfGroup(G, support(G))
2-element Vector{Vector{Int64}}:
 [1, 2, 3]
 [5, 6]
```
"""
function orbitsOfGroup(G::APermGp, Ω = domain(G))
    orbs, seen = Vector{Int}[], falses(degree(G))    # one bit vector for all orbits
    for x in Ω
        seen[x] && continue
        O = [x]; seen[x] = true                      # as orbitl(G.gens, x, onPoints)
        for y in O, g in G.gens
            z = y^g
            seen[z] || (seen[z] = true; push!(O, z))
        end
        push!(orbs, O)
    end
    return orbs
end

"""
    sizeOfGroup(group::PermGp)

Return the order of `group` using the orbit-stabilizer theorem,
without enumerating all elements.

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> sizeOfGroup(PermGp([s, t], one(s)))
6
```
"""
function sizeOfGroup(group::PermGp)
    is_trivial(group) && return 1
    x = last_moved(group)
    orb = orbit_with_stabilizer(group.gens, x, onPoints)
    stab = PermGp(setdiff(orb.stab, [group.one]), group.one)
    return sizeOfGroup(stab) * length(orb.reps)
end
size(group::APermGp) = sizeOfGroup(group)

"""
    randomGroupElement(group::PermGp)

Return a uniformly random element of `group` using a recursive
orbit-stabilizer decomposition.
"""
function randomGroupElement(group::PermGp)
    is_trivial(group) && return group.one
    x = last_moved(group)
    orb = orbit_with_stabilizer(group.gens, x, onPoints)
    stab = PermGp(setdiff(orb.stab, [group.one]), group.one)
    return randomGroupElement(stab) * rand(orb.reps)
end
rand(group::APermGp) = randomGroupElement(group)

"""
    memberOfGroup(group::PermGp, perm)

Return `true` if `perm` belongs to `group`, using a recursive sifting algorithm.

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3]); t = Perm([1,3,2]);

julia> G = PermGp([s, t], one(s));

julia> memberOfGroup(G, s)
true

julia> memberOfGroup(G, Perm([2,3,4,1]))
false
```
"""
function memberOfGroup(group::PermGp, perm::Perm)
    is_trivial(group) && return perm == group.one
    x = last_moved(group)
    orb = orbit_with_stabilizer(group.gens, x, onPoints)
    l = findfirst(==(x^perm), orb.list)
    isnothing(l) && return false
    stab = PermGp(setdiff(orb.stab, [group.one]), group.one)
    return memberOfGroup(stab, perm / orb.reps[l])
end
in(a::Perm, group::APermGp) = memberOfGroup(group, a)

##  a word w in the generators, with -k for the inverse of generator k
inverseWord(w) = -reverse(w)

##  orbit_with_stabilizer, with words: for the transversal, and for the
##  distinct Schreier generators, in the letters of `words`
function orbit_with_stabilizer_words(aaa, words, x)
    list = [x]
    index = Dict(x => 1)
    reps = [aaa[1]^0]
    reps_words = [Int[]]
    stab = Dict{Perm, Vector{Int}}()    # the Schreier generators, with their words
    for (i, y) in enumerate(list)
        for (k, a) in enumerate(aaa)
            z = y^a
            t = reps[i] * a
            w = [reps_words[i]; words[k]]
            l = get!(index, z) do
                push!(list, z)
                push!(reps, t)
                push!(reps_words, w)
                length(list)
            end
            t == reps[l] || get!(stab, t / reps[l], [w; inverseWord(reps_words[l])])
        end
    end
    return (list = list, index = index, reps = reps, words = reps_words, stab = stab)
end

"""
    wordOfElement(group, a)

Return a word for `a` in the generators of `group`, as a list of indices, with
`-k` for the inverse of generator `k`, or `nothing` if `a` is not in `group`.
Like `memberOfGroup`, this works along the stabilizer chain, with a word for
each transversal element and each Schreier generator.  The words can be long.

# Examples
```jldoctest
julia> using OrbitAl

julia> G = PermGp(transpositions(4), Perm(4));

julia> w = wordOfElement(G, Perm([4, 3, 2, 1]));

julia> prod(k > 0 ? G.gens[k] : inv(G.gens[-k]) for k in w) == Perm([4, 3, 2, 1]), length(w)
(true, 6)

julia> isnothing(wordOfElement(PermGp([Perm([2, 3, 1])], Perm(3)), Perm([2, 1, 3])))
true
```
"""
function wordOfElement(group::PermGp, a::Perm, words = [[k] for k in eachindex(group.gens)])
    is_trivial(group) && return a == group.one ? Int[] : nothing
    x = last_moved(group)
    orb = orbit_with_stabilizer_words(group.gens, words, x)
    l = get(orb.index, x^a, 0)
    l == 0 && return nothing
    stab = PermGp(collect(keys(orb.stab)), group.one)
    w = wordOfElement(stab, a / orb.reps[l], collect(values(orb.stab)))
    isnothing(w) && return nothing
    return [w; orb.words[l]]
end

"""
    normalizer(G, H)

Return the normalizer of `H` in `G`, as the stabilizer of `H` under
conjugation, with the Schreier generators from `orbit_with_stabilizer`.
"""
function normalizer(G::APermGp, H::APermGp)
    orb = orbit_with_stabilizer(G.gens, H, onPoints)
    return PermGp(setdiff(orb.stab, [G.one]), G.one)
end

"""
    sylowSubgroup(G, p)

Return a Sylow `p`-subgroup of `G`, grown from the trivial subgroup `P`: as
long as `p` divides `|G : P|`, and hence `|N_G(P) : P|`, a random element of `N_G(P)` yields a
`p`-element `x`, and if `x ∉ P` then `P` is replaced by the larger `p`-group
`⟨P, x⟩ = P⟨x⟩`.

# Examples
```jldoctest
julia> using OrbitAl

julia> sizeOfGroup(sylowSubgroup(PermGp(transpositions(6), Perm(6)), 2))
16
```
"""
function sylowSubgroup(G::APermGp, p::Int)
    P, n = PermGp(G.one), size(G)
    while (n ÷ size(P)) % p == 0
        x = rand(normalizer(G, P))
        k = order(x)
        while k % p == 0; k ÷= p; end
        x = x^k                            # a p-element of N_G(P)
        x in P || (P = closure(P, x))      # then <P, x> = P<x> is a p-group
    end
    return P
end

## blocks of imprimitivity
"""
    minimalBlocks(G, a, b)

The finest block system of `G` on the orbit of the point `a` with `a` and
`b ≠ a` in the same block, as a list of sorted blocks, the block of `a`
first.  `b` lies in the orbit of `a`.

Atkinson's algorithm runs an orbit loop over pairs `x => y`, starting from
`a => b`, with Union-Find deciding what is new: a pair is new unless its
points are in the same class already, and a new pair joins their classes.
The pairs in the list form a spanning forest of the partition, so there
are at most `n` of them, with `2k` calls of `find` each, for `k`
generators on `n` points.

The Union-Find is that of `unionfind.jl`: `find` follows the parent
pointers as they are, and the smaller root wins a union, so that a `find`
may take up to `n` steps.  In practice, the trees stay shallow.  Possible
improvements are union by size, and path compression or path halving in
`find`: with any of them, a long path like that of the cycle `x -> x - 1`
from `a = n` and `b = n - 1` is avoided, and with union by size and either
of the others, the running time is almost linear, `O(n k α(n))`.

# Examples
```jldoctest
julia> using OrbitAl

julia> W = PermGp([Perm([2,1,3,4,5,6]), Perm([3,4,1,2,5,6]), Perm([3,4,5,6,1,2])], Perm(6));

julia> minimalBlocks(W, 1, 2)
3-element Vector{Vector{Int64}}:
 [1, 2]
 [3, 4]
 [5, 6]
```
"""
function minimalBlocks(G::APermGp, a::Int, b::Int)
    parent = collect(domain(G))                  # Union-Find
    pairs = [a => b]; unite!(parent, a, b)

    # an orbit loop over pairs
    for p in pairs, g in G.gens
        q = onPairs(p, g)
        unite!(parent, q...) == 0 || push!(pairs, q)    # 0: same class already
    end

    # the classes on the orbit of a, the block of a first
    return sort(classes(parent, orbitl(G.gens, a, onPoints)), by = B -> (a ∉ B, B))
end

"""
    blockSystem(G)
    blockSystem(G, a, stab)

A nontrivial block system of `G` on the orbit of a point `a`, or `nothing`
if there is none.  The block of `a` and `b` is the same for all `b` in an
orbit of the stabilizer `G_a`, so it suffices to try one `b` from each such
suborbit, other than `{a}`: its smallest point, the root of its tree when
Union-Find computes the suborbits.  The first `minimalBlocks(G, a, b)` with
more than one block is returned.  Here `stab` are generators of `G_a`, or of a
subgroup of `G_a`, whose finer orbits do just as well.  By default, `a` is
the largest moved point, with the Schreier generators of `G_a`; a group with
a stabilizer chain uses its first base point instead, and the strong
generators of `G_a` from the chain.
"""
function blockSystem(G::APermGp, a::Int, stab)
    parent = collect(domain(G))                  # the orbits of ⟨stab⟩, by Union-Find
    for g in stab, x in eachindex(parent)
        unite!(parent, x, x^g)
    end
    for b in orbitl(G.gens, a, onPoints)
        b != a && parent[b] == b || continue     # one root per suborbit, not {a}
        blocks = minimalBlocks(G, a, b)
        length(blocks) > 1 && return blocks
    end
    return nothing
end

function blockSystem(G::APermGp)
    is_trivial(G) && return nothing
    a = last_moved(G)
    return blockSystem(G, a, unique(orbit_with_stabilizer(G.gens, a, onPoints).stab))
end

"""
    isTransitive(G)

Whether `G` acts transitively on its domain `1:n`: whether the orbit of `1`
is all of it.  Fixed points count, so a group with a fixed point is
transitive only if `n = 1`.

# Examples
```jldoctest
julia> using OrbitAl

julia> isTransitive(PermGp([Perm([2, 3, 4, 1])], Perm(4)))
true

julia> isTransitive(PermGp([Perm([2, 3, 1, 4])], Perm(4)))
false
```
"""
isTransitive(G::APermGp) = length(orbitl(G.gens, 1, onPoints)) == degree(G)

"""
    isPrimitive(G)

Whether `G` acts primitively on its domain `1:n`: transitively, and with no
block system but the trivial ones.
"""
isPrimitive(G::APermGp) = isTransitive(G) && isnothing(blockSystem(G))

"""
    isPrimePower(n)

Return `true` if `n > 1` is a power of a single prime, i.e., `n = p^k` for some prime `p`
and `k ≥ 1`.
"""
function isPrimePower(n::Int)
    n > 1 || return false
    p = first(p for p in 2:n if n % p == 0)
    while n % p == 0; n ÷= p; end
    return n == 1
end

"""
    zuppos(group)

Return one generator for each cyclic subgroup of prime-power order (zuppo) of `group`.
The returned generators suffice to find all subgroups of `group` under the closure action.
"""
function zuppos(group::APermGp)
    list = [group.one]
    Z = Perm[]
    for g in list
        for a in group.gens
            z = g * a
            z ∈ list || push!(list, z)
        end
        g == group.one && continue
        ord = order(g)
        isPrimePower(ord) || continue
        any(order(z) == ord && g ∈ orbit([z], group.one, onRight) for z in Z) && continue
        push!(Z, g)
    end
    return Z
end

"""
    intersect(G, H)
    G ∩ H

Return generators of G ∩ H by a BFS through H's Cayley graph from the
identity. A `Dict` tracks visited elements with value `0` (in the current
`K` at discovery: marked seen but not queued), `1` (in G: queued and added
as a new generator of `K`), or `2` (not in G: queued as a coset
representative). Skipping elements of `K` is safe: for `z ∈ K` and
`b ∈ H.gens`, either `b ∈ G` (hence `b ∈ K`, so `z*b ∈ K` already) or
`b ∉ G` (so `z*b ∉ G`). Elements of non-trivial cosets of K in H lie
outside K and are therefore always queued on first encounter, so every
coset of K in H is represented in the queue. Not all elements of H
need be visited.

# Examples
```jldoctest
julia> using OrbitAl

julia> s = Perm([2,1,3,4]); t = Perm([1,3,2,4]); u = Perm([1,2,4,3]);

julia> G = PermGp([s, t], one(s));  # S3 on {1,2,3}, order 6

julia> H = PermGp([t, u], one(s));  # S3 on {2,3,4}, order 6

julia> K = G ∩ H;

julia> elements(K)
2-element Vector{Perm}:
 Perm([1, 2, 3, 4])
 Perm([1, 3, 2, 4])
```
"""
function intersect(G::APermGp, H::APermGp)
    K     = PermGp(G.one)
    list  = [G.one]
    index = Dict(G.one => 1)
    for y in list
        for b in H.gens
            z = y * b
            get!(index, z) do
                z ∈ K && return 0
                push!(list, z)
                z ∈ G && (K = closure(K, z))
                z ∈ G ? 1 : 2
            end
        end
    end
    return K
end

end # module
