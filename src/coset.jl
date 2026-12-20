#############################################################################
##
#A  coset.jl                                                         OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
#B    This package is developed, documented and tested with Claude Code.
##
#C  Action on the cosets of a subgroup.
##
module coset

import Base: ==, *, hash

using ..permutation
using ..orbits
using ..permgroup
import ..simsgroup: Link, schreier_sims, memberOfGroup

export Coset, cosets

"""
    Coset(subgp, element)

The right coset ``H g`` of the subgroup `subgp` ``= H`` represented by
`element` ``= g``.  Two cosets are equal if they belong to equal subgroups
and their representatives differ by an element of the subgroup; `c * a` is
the coset ``H g a``.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coset

julia> s = Perm([2, 1, 3]); t = Perm([1, 3, 2]);

julia> H = PermGp([s], Perm(3));

julia> Coset(H, t) == Coset(H, s * t)
true

julia> Coset(H, t) == Coset(H, t * s)
false
```
"""
struct Coset{G <: APermGp}
    subgp::G
    element::Perm
    chain::Union{Nothing, Link{Perm}}   # of subgp, with base 1, 2, ..., n
end

function Coset(subgp::APermGp, element::Perm)
    base = collect(eachindex(element.list))
    return Coset(subgp, element, schreier_sims(subgp.gens, subgp.one; base))
end

*(c::Coset, a::Perm) = Coset(c.subgp, c.element * a, c.chain)

==(c::Coset, other::Coset) =
    (c.subgp === other.subgp || c.subgp == other.subgp) &&
    memberOfGroup(c.chain, c.element / other.element)

##  the lexicographically smallest element of H g, minimizing the image of
##  each base point 1, 2, ... in turn along the chain
function lexMin(c::Coset)
    g, link = c.element, c.chain
    while !isnothing(link)
        y = argmin(y -> y^g, link.orbit)
        g = link.reps[y] * g
        link = link.next
    end
    return g
end

hash(c::Coset, h::UInt) = hash(lexMin(c), h)

"""
    cosets(group, subgp)

The right cosets of `subgp` in `group`, as `Coset`s, the trivial coset
first: the orbit of `subgp` itself under right multiplication by the
generators of `group`, by `orbitl`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coset

julia> G = PermGp([Perm([2, 3, 4, 1]), Perm([2, 1, 3, 4])], Perm(4));  # S4

julia> H = PermGp([Perm([2, 3, 1, 4]), Perm([2, 1, 3, 4])], Perm(4));  # S3

julia> C = cosets(G, H); length(C)
4

julia> print([4^c.element for c in C])     # H g is given by the image of 4
[4, 1, 2, 3]
```
"""
cosets(group::APermGp, subgp::APermGp) =
    orbitl(group.gens, Coset(subgp, group.one), onRight)

end # module
