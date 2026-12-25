#############################################################################
##
#A  coset.jl                                                          OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Action on the cosets of a subgroup.
##
#D  This package is developed, documented and tested with Claude Code.
##
module coset

import Base: ==, *, hash, show

using ..permutation
using ..orbits
using ..permgroup
import ..simsgroup: Link, schreier_sims, memberOfGroup, lexMin

export Coset, cosets

function checkDegree(subgp, a)
    err() = ArgumentError("element and subgroup have different degrees")
    degree(a) == degree(subgp) || throw(err())
end

"""
    Coset(subgp, element)

The right coset ``H g`` of the subgroup `subgp` ``= H`` that contains
`element` ``= g``.  Its field `element` is the lexicographically smallest
element of ``H g``, not necessarily ``g`` itself.  Two cosets are equal if
they have the same elements.

`c * a` is the coset ``H g a``.  It shares the stabilizer chain of ``H``
with `c`, whereas each call of `Coset` computes a new one: so further cosets
of the same subgroup are best made as products.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coset

julia> s = Perm([2, 1, 3]); t = Perm([1, 3, 2]);

julia> H = PermGp([s], Perm(3));

julia> Coset(H, t) == Coset(H, s * t)
true

julia> Coset(H, t) == Coset(H, t * s)
false

julia> Coset(H, s * t).element           # t, the smaller of t and s * t
Perm([1, 3, 2])
```
"""
struct Coset{G <: APermGp}
    subgp::G
    element::Perm                       # the smallest one
    chain::Union{Nothing, Link{Perm}}   # of subgp, its base the moved points
    Coset(subgp::G, a::Perm, chain) where {G <: APermGp} =
        new{G}(subgp, lexMin(chain, a), chain)
end

##  the points fixed by H are no base points: all of H g agrees on them
function Coset(subgp::APermGp, element::Perm)
    checkDegree(subgp, element)
    chain = schreier_sims(subgp.gens, subgp.one; base = support(subgp))
    return Coset(subgp, element, chain)
end

function *(c::Coset, a::Perm)
    checkDegree(c.subgp, a)
    return Coset(c.subgp, c.element * a, c.chain)
end

##  is the subgroup of c contained in the subgroup of d?
isContained(c, d) = all(a -> memberOfGroup(d.chain, a), c.subgp.gens)

==(c::Coset, d::Coset) = c.element == d.element &&
    (c.subgp === d.subgp || isContained(c, d) && isContained(d, c))

hash(c::Coset, h::UInt) = hash(c.element, h)

show(io::IO, c::Coset) =
    print(io, "Coset(", c.subgp, ", ", c.element, ")")

"""
    cosets(group, subgp)

The right cosets of `subgp` in `group`, as `Coset`s, the trivial coset
first: the orbit of `subgp` itself under right multiplication by the
generators of `group`, by `orbitl`.  It is an `ArgumentError` if `subgp` is
not contained in `group`.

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
function cosets(group::APermGp, subgp::APermGp)
    err() = ArgumentError("not a subgroup of the group")
    all(in(group), subgp.gens) || throw(err())
    return orbitl(group.gens, Coset(subgp, copy(group.one)), onRight)
end

end # module
