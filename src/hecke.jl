#############################################################################
##
#A  hecke.jl                                                          OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Iwahori-Hecke algebras of finite Coxeter groups, in the basis T_w.
##
#D  This package is developed, documented and tested with Claude Code.
##
module hecke

using ..permutation
using ..coxeter
import ..coxeter: isRightDescent
import ..cyclotomics: Cyc
import ..unionfind: isunit

export HeckeAlg, HElt, Tw, isunit

"""
    HeckeAlg(W, q)

The Iwahori-Hecke algebra of the finite Coxeter group `W`, with parameter
`q`, an exact element of a field, such as `2//1` (an integer or a floating
point number is an `ArgumentError`).  It has a basis ``T_w``, ``w \\in W``,
with ``T_w T_s = T_{ws}`` if ``\\ell(ws) > \\ell(w)``, and
``T_s^2 = (q-1) T_s + q``.

A Hecke algebra makes its own elements: `zero(H)`, `one(H)` and
[`Tw`](@ref)`(H, s...)`.  It does not store the elements of `W`, so `W` can
be large.  Two Hecke algebras are equal if they have the same group object
`W` and equal parameters `q` of the same type.

# Examples
```jldoctest
julia> using OrbitAl.coxeter, OrbitAl.hecke

julia> H = HeckeAlg(CoxeterGp("A", 2), 3//1)
HeckeAlg(rank 2, q = 3//1)

julia> T = Tw(H, 1);

julia> T^2
3 + 2T1

julia> T^2 == (H.q - 1) * T + H.q * one(H)
true
```
"""
struct HeckeAlg{C}
    W::CoxeterGp
    q::C
end

##  types without exact inverses: inv(2) = 0.5
const NoField = Union{Integer, AbstractFloat,
                      Complex{<:Integer}, Complex{<:AbstractFloat}}

function HeckeAlg(W::CoxeterGp, q::NoField)
    err() = ArgumentError("q = $q must lie in an exact field, such as 2//1")
    throw(err())
end

HeckeAlg(W::CoxeterGp, q::Cyc{T}) where T <: Integer =
    HeckeAlg(W, Cyc{Rational{T}}(q))

##  === on q would tell equal BigInts and Cycs apart
Base.:(==)(H::HeckeAlg, K::HeckeAlg) = false
Base.:(==)(H::HeckeAlg{C}, K::HeckeAlg{C}) where C =
    H.W === K.W && H.q == K.q
Base.hash(H::HeckeAlg, x::UInt) = hash(H.q, hash(objectid(H.W), x))

Base.show(io::IO, H::HeckeAlg) =
    print(io, "HeckeAlg(rank ", length(H.W.gens), ", q = ", H.q, ")")

"""
    HElt

An element of a Hecke algebra `H`: the nonzero coefficients of the basis
elements ``T_w``, as a dictionary from `w` to its coefficient.  Each element
knows its algebra `H`, so `zero(h)` and `one(h)` work, but `zero(HElt)` does
not.
"""
struct HElt{C}
    H::HeckeAlg{C}
    coeffs::Dict{Perm, C}      # the coefficient of T_w, nonzero only
end

##  drop the zero coefficients
clean(H, d) = HElt(H, filter(p -> !iszero(p.second), d))

##  add c T_w to the terms d
addterm!(d, w, c) = (d[w] = get(d, w, zero(c)) + c)

"""
    Tw(H, s...)

The basis element ``T_w`` of `H`, for the element ``w = s_1 \\cdots s_k`` of
``W`` given by the word `s...` in its generators.  The word need not be
reduced: `Tw(H, 1, 1)` is the identity, as is `Tw(H)`.  Only for a reduced
word is ``T_w`` the product ``T_{s_1} \\cdots T_{s_k}``.

# Examples
```jldoctest
julia> using OrbitAl.coxeter, OrbitAl.hecke

julia> H = HeckeAlg(CoxeterGp("A", 2), 2//1);

julia> Tw(H, 1) * Tw(H, 2) * Tw(H, 1) == Tw(H, 1, 2, 1) == Tw(H, 2, 1, 2)
true

julia> Tw(H, 1, 1), Tw(H, 1) * Tw(H, 1)
(1, 2 + T1)
```
"""
Tw(H::HeckeAlg, word::Int...) =
    HElt(H, Dict(permCoxeterWord(H.W, [word...]) => one(H.q)))

Base.zero(H::HeckeAlg{C}) where C = HElt(H, Dict{Perm, C}())
Base.one(H::HeckeAlg) = Tw(H)
Base.zero(h::HElt) = zero(h.H)
Base.one(h::HElt) = one(h.H)
Base.copy(h::HElt) = HElt(h.H, copy(h.coeffs))
Base.iszero(h::HElt) = isempty(h.coeffs)
Base.isone(h::HElt) = h == one(h)

Base.:(==)(h::HElt, g::HElt) = h.H == g.H && h.coeffs == g.coeffs
Base.hash(h::HElt, x::UInt) = hash(h.coeffs, x)
Base.broadcastable(h::HElt) = Ref(h)

##  the algebra of h and g, which have to be the same
function algebra(h::HElt, g::HElt)
    h.H == g.H || error("elements of different Hecke algebras")
    return h.H
end

Base.:+(h::HElt, g::HElt) =
    clean(algebra(h, g), mergewith(+, h.coeffs, g.coeffs))
Base.:-(h::HElt, g::HElt) = h + (-g)

##  f applied to the coefficients of h
mapcoeffs(f, h::HElt{C}) where C =
    clean(h.H, Dict{Perm, C}(w => f(a) for (w, a) in h.coeffs))

##  the elements of a field C need not be Numbers
Base.:-(h::HElt) = mapcoeffs(-, h)
Base.:*(c::Union{Number, C}, h::HElt{C}) where C = mapcoeffs(a -> c * a, h)
Base.:*(h::HElt{C}, c::Union{Number, C}) where C = c * h
Base.:/(h::HElt{C}, c::Union{Number, C}) where C = mapcoeffs(a -> a / c, h)

##  h * T_s
function mulgen(h::HElt, s::Int)
    H = h.H
    d = empty(h.coeffs)
    for (w, c) in h.coeffs
        ws = w * H.W.gens[s]
        if isRightDescent(H.W, w, s)
            addterm!(d, w, (H.q - 1) * c)
            addterm!(d, ws, H.q * c)
        else
            addterm!(d, ws, c)
        end
    end
    return clean(H, d)
end

##  the terms h c T_w added into one dictionary, cleaned once
function Base.:*(h::HElt, g::HElt)
    H = algebra(h, g)
    d = empty(h.coeffs)
    for (w, c) in g.coeffs
        t = foldl(mulgen, coxeterWord(H.W, w); init = h)
        for (v, a) in t.coeffs
            addterm!(d, v, c * a)
        end
    end
    return clean(H, d)
end

##  h * T_s⁻¹, where T_s⁻¹ = q⁻¹ T_s + (q⁻¹ - 1)
mulinv(h::HElt, s::Int) = (p = inv(h.H.q); p * mulgen(h, s) + (p - 1) * h)

"""
    isunit(h::HElt)

Whether `h` is a monomial unit ``c T_w``: a single term, with ``c`` a unit,
and ``w = 1`` or ``q`` a unit.

Units that are not monomials, such as ``1 - T_s`` for ``q \\neq 1`` in
characteristic other than 2, are not recognised.  Linear
[Union-Find](@ref) then lets a relation with such a coefficient wait,
rather than solve it.
"""
function isunit(h::HElt)
    length(h.coeffs) == 1 || return false
    w, c = only(h.coeffs)
    return isunit(c) && (isidentity(w) || isunit(h.H.q))
end

"""
    inv(h::HElt)

The inverse of the monomial unit ``h = c T_w``: if ``w = s_1 \\cdots s_k`` is
reduced, then ``h^{-1} = c^{-1} T_{s_k}^{-1} \\cdots T_{s_1}^{-1}``, where
``T_s^{-1} = q^{-1} T_s + (q^{-1} - 1)``.  Negative powers `h^-n` are
powers of the inverse.
"""
function Base.inv(h::HElt)
    isunit(h) || error("not a monomial unit: ", h)
    w, c = only(h.coeffs)
    word = reverse(coxeterWord(h.H.W, w))
    return foldl(mulinv, word; init = inv(c) * one(h))
end

function Base.:^(h::HElt, n::Integer)
    n < 0 && return inv(h)^Base.checked_neg(n)
    return Base.power_by_squaring(h, n)
end

##  such as -1 + 2T1 + (1//2)T12, and T1,2 if the rank is above 9
function Base.show(io::IO, h::HElt)
    iszero(h) && return print(io, "0")
    terms = [(coxeterWord(h.H.W, w), c) for (w, c) in h.coeffs]
    sort!(terms, by = t -> (length(t[1]), t[1]))
    cf(c) = sprint(show, c; context = :typeinfo => typeof(c))
    paren(str) = occursin(r"^-?\d+$", str) ? str : "($str)"
    prefix(c) = isone(c) ? "" : isone(-c) ? "-" : paren(cf(c))
    sep = length(h.H.W.gens) > 9 ? "," : ""
    term(word, c) =
        isempty(word) ? cf(c) : prefix(c) * "T" * join(word, sep)
    print(io, join([term(word, c) for (word, c) in terms], " + "))
end

end # module
