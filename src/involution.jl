#############################################################################
##
#A  involution.jl                                                     OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Action on involutions and classes of involutions.
##
#D  This package is developed, documented and tested with Claude Code.
##
module involution

import ..permutation: isidentity
using ..orbits
import ..coxeter: ACoxeterGp, reflections, coxeterWord, permCoxeterWord
import ..coxeter: longestElt, isLeftDescent

export onInvolutions, involutions, onInvolutionClasses, involutionClasses
export longestInvolutionPrefix

"""
    onInvolutions(x, s)

The involution action of generator `s` on a group element `x`:
- If `x` and `s` commute (`x^s == x`): return `x*s` (right multiplication).
- Otherwise: return `x^s = s⁻¹*x*s` (conjugation by `s`).

If `s` is an involution, both cases preserve involutions: if `x² = 1` then
the result squares to 1, too.  For a Coxeter group ``W`` and its simple
reflections `s`, every involution is reached from the identity: so the orbit
of the identity, by `involutions`, is the set of all involutions of ``W``.
For other generators it need not be.

This is an action of words in the generators, not of ``W``: in type ``A_2``,
the words `sts` and `tst` take the identity to `t` and to `s`.  It is a
variant of the action of the 0-Hecke monoid on the involutions by Demazure
conjugation, which leaves `x` alone if `s` is a descent of `x` (R. W.
Richardson and T. A. Springer, The Bruhat order on symmetric varieties,
Geom. Dedicata 35 (1990)).

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.involution

julia> W = CoxeterGp(cartanMat("A", 2));

julia> s = W.gens[1];

julia> onInvolutions(W.one, s) == s
true
```
"""
onInvolutions(x, s) = (y = x^s; y == x ? onRight(x, s) : y)

"""
    involutions(W)

Return all involutions in the Coxeter group `W`, that is all elements `x`
with `x² = 1`, the identity included, as the orbit of the identity under the
involution action [`onInvolutions`](@ref OrbitAl.involution.onInvolutions)
of the simple reflections.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.involution

julia> W = CoxeterGp(cartanMat("A", 2));

julia> length(involutions(W))
4
```
"""
involutions(W::ACoxeterGp) = orbitl(W.gens, W.one, onInvolutions)

##  Every involution is a product r_1 ... r_k of pairwise commuting
##  reflections.  If y is conjugate to r_1 ... r_{k-1} by g, then the
##  conjugate r_k^g centralises y, so y r_k^g is in the class of r_1 ... r_k.
##  The action depends on the representative y, so it is not well defined on
##  classes, but the orbit algorithm needs no more.
"""
    onInvolutionClasses(x, a[, classOf])

The action of reflection `a` on a conjugacy class of involutions `x`
(an `Orbit`). Let `y` be the canonical (minimum) representative of `x`:
- If `a` centralises `y` (`y^a == y`, equivalently `y*a == a*y`): `y*a` is a
  new involution, return its conjugacy class.
- Otherwise: `a` conjugates `y` within its class, so the class is fixed;
  return `x` unchanged.

The orbit of the identity class under this action of the reflections of a
finite Coxeter group ``W``, by `involutionClasses`, is the set of all classes
of involutions of ``W``, as every involution is a product of pairwise
commuting reflections (R. W. Richardson, Conjugacy classes of involutions in
Coxeter groups, Bull. Austral. Math. Soc. 26 (1982)).

With a `Dict` `classOf` from involutions to their classes, the class of `y*a`
is looked up there first, and computed (and entered for all its elements)
only if it is new.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.involution

julia> W = CoxeterGp(cartanMat("A", 2));

julia> cls = W.one^W;

julia> size(onInvolutionClasses(cls, reflections(W)[1]))
3
```
"""
function onInvolutionClasses(x, a, classOf = Dict())
    y = x.elts[1]
    y^a == y || return x
    z = onRight(y, a)
    haskey(classOf, z) || begin
        c = z^x.group
        for u in c.elts
            classOf[u] = c
        end
    end
    return classOf[z]
end

"""
    involutionClasses(W)

Return all conjugacy classes of involutions in the finite Coxeter group
`W`, the class of the identity included, as the orbit of the identity class
under the action
[`onInvolutionClasses`](@ref OrbitAl.involution.onInvolutionClasses) of the
reflections.
Each element of the result is an `Orbit` (a conjugacy class).

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.involution

julia> W = CoxeterGp(cartanMat("A", 2));

julia> length(involutionClasses(W))
2
```
"""
function involutionClasses(W::ACoxeterGp)
    # each involution found so far => its class: as many reflections
    # centralise a representative, a class would otherwise be computed again
    # each time it is reached
    one = W.one^W
    classOf = Dict(W.one => one)
    under(x, a) = onInvolutionClasses(x, a, classOf)
    return orbit(reflections(W), one, under)
end

##  The left 0-Hecke action  s |> u = min(u, su)  makes a word a network of
##  comparators, applied to w from right to left; a letter fires if it is a
##  left descent of the current element.  Start with a reduced word for w0,
##  apply it to w, keep the letters that fire and reverse their order;
##  repeat, always on w, until every letter fires.
##
##  If the letters f fire in a word for a, then  a |> w = f w  with
##  l(fw) = l(w) - l(f),  so the next word is one for  f^-1 = br(a^-1, w),
##  the Bruhat-greatest prefix of w below a^-1 (see `bruhatRightMeet`).
##  These elements decrease in the Bruhat order, and if all letters fire
##  then f = a, so the next element a^-1 equals a.
##
##  In S_n, acting from the right on lists, the letter s_j sorts the entries
##  in positions j and j+1, and the word for w0 is a sorting network.
##
##  The result is also  leftRightMeet(W, w^-1, w):  the prefixes t of w with
##  t^-1 a prefix of w, too, form a set that is closed under inversion and
##  contains all involution prefixes, so its longest element, being unique,
##  is an involution.
"""
    longestInvolutionPrefix(W, w)

The unique longest involution ``u`` with ``u \\leq_R w`` (C. Gaetz and
Y. Gao, Separable elements and Bruhat orders, arXiv:2610.22857, Corollary
1.2, a conjecture of Hart and Rowley).  It lies above every involution prefix
of `w` in the Bruhat order.  No elements of `W` are listed, so this works in
``E_8``.  A reduced word for the longest element of `W` is computed once and
kept in `W.data[:w0word]`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.involution

julia> W = CoxeterGp("A", 3);

julia> w = permCoxeterWord(W, [1, 2, 3, 1]);

julia> print(coxeterWord(W, longestInvolutionPrefix(W, w)))
[1, 2, 1]
```
"""
function longestInvolutionPrefix(W, w)
    err() = ArgumentError("not an element of the Coxeter group")
    w0 = get!(W.data, :w0word) do
        coxeterWord(W, longestElt(W, 1:W.data[:rank]))
    end
    net, fired = Int[], reverse(w0)          # reversed on entry
    while length(fired) != length(net)
        # net: the letters in the order applied
        net, fired, u = reverse(fired), Int[], w
        for s in net
            if isLeftDescent(W, u, s)        # it fires
                u = W.gens[s] * u
                push!(fired, s)
            end
        end
        # w0 takes each element of W to the identity
        length(net) < length(w0) || isidentity(u) || throw(err())
    end
    return permCoxeterWord(W, net)    # an involution: in either order
end

end # module
