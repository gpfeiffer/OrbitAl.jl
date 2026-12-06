#############################################################################
##
#A  coset.jl                                                         OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Action on the cosets of a subgroup.
##
module coset

import Base: ==, *, hash

using ..permutation
using ..orbits
using ..permgroup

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
end

*(c::Coset, a::Perm) = Coset(c.subgp, c.element * a)

==(c::Coset, other::Coset) =
    c.subgp == other.subgp && c.element / other.element ∈ c.subgp

# the images under g of the orbits of H on the points, the same for every
# representative g of H g (the orbits of H alone would be too weak a hash
# when H fixes many points)
function hash(c::Coset, h::UInt)
    g = c.element
    gens = c.subgp.gens
    seen = falses(length(g.list))
    h = hash(c.subgp, h)
    for i in eachindex(seen)
        seen[i] && continue
        orb = orbitl(gens, i, onPoints)
        seen[orb] .= true
        h = hash(sort!([x^g for x in orb]), h)
    end
    return h
end

"""
    cosets(group, subgp)

The right cosets of `subgp` in `group`, as `Coset`s, the trivial coset
first: the orbit of `subgp` itself under right multiplication by the
generators of `group`, by `orbitl`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coset

julia> G = PermGp([Perm([2, 3, 4, 1]), Perm([2, 1, 3, 4])], Perm(4));    # S4

julia> H = PermGp([Perm([2, 3, 1, 4]), Perm([2, 1, 3, 4])], Perm(4));    # S3, fixing 4

julia> C = cosets(G, H); length(C)
4

julia> print([4^c.element for c in C])     # H g is determined by the image of 4
[4, 1, 2, 3]
```
"""
cosets(group::APermGp, subgp::APermGp) =
    orbitl(group.gens, Coset(subgp, group.one), onRight)

end # module
