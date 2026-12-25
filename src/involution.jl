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

using ..orbits
import ..coxeter: reflections, coxeterWord, permCoxeterWord, longestElt

export onInvolutions, involutions, onInvolutionClasses, involutionClasses
export longestInvolutionPrefix

"""
    onInvolutions(x, s)

The involution action of generator `s` on a group element `x`:
- If `x` and `s` commute (`x^s == x`): return `x*s` (right multiplication).
- Otherwise: return `x^s = s⁻¹*x*s` (conjugation by `s`).

Both cases preserve involutions: if `x² = 1` then the result squares to 1
in either case.  For a Coxeter group ``W`` and its simple reflections `s`,
this is the action of Richardson and Springer on the involutions of ``W``
(R. W. Richardson and T. A. Springer, The Bruhat order on symmetric
varieties, Geom. Dedicata 35 (1990)), and every involution is reached from
the identity: so the orbit of the identity, by `involutions`, is the set of
all involutions of ``W``.  For other groups or other generators it may be
smaller.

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
involutions(W) = orbitl(W.gens, W.one, onInvolutions)

"""
    onInvolutionClasses(x, a)

The action of reflection `a` on a conjugacy class of involutions `x`
(an `Orbit`). Let `y` be the canonical (minimum) representative of `x`:
- If `a` centralises `y` (`y^a == y`, equivalently `y*a == a*y`): `y*a` is a
  new involution, return its conjugacy class.
- Otherwise: `a` conjugates `y` within its class, so the class is fixed;
  return `x` unchanged.

The orbit of the identity class under this action of the reflections of a
finite Coxeter group ``W``, by `involutionClasses`, is the set of all classes
of involutions of ``W``: every involution is a product of pairwise commuting
reflections (see R. W. Richardson, Conjugacy classes of involutions in
Coxeter groups, Bull. Austral. Math. Soc. 26 (1982)), and if `y` is
conjugate to ``r_1 ⋯ r_{k-1}`` by ``g``, then the conjugate ``r_k^g``
centralises `y`, so `y*r_k^g` is in the class of ``r_1 ⋯ r_k``.  The
action is not well defined on classes, as it depends on the representative
`y`, but the orbit algorithm needs no more.

With a `Dict` `classOf` from involutions to their classes as a third
argument, the class of `y*a` is looked up there first, and computed (and
entered for all its elements) only if it is new.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.involution

julia> W = CoxeterGp(cartanMat("A", 2));

julia> cls = W.one^W;

julia> size(onInvolutionClasses(cls, reflections(W)[1]))
3
```
"""
function onInvolutionClasses(x, a, classOf = nothing)
    y = x.elts[1]
    # y^a == y means a centralises y, so y*a is a new involution
    y^a == y || return x
    z = onRight(y, a)
    isnothing(classOf) && return z^x.group
    c = get(classOf, z, nothing)
    if isnothing(c)
        c = z^x.group
        for u in c.elts
            classOf[u] = c
        end
    end
    return c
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
function involutionClasses(W)
    # each involution found so far => its class: as many reflections
    # centralise a representative, a class would otherwise be computed again
    # each time it is reached (262 times for the 10 classes of E7)
    one = W.one^W
    classOf = Dict(W.one => one)
    under(x, a) = onInvolutionClasses(x, a, classOf)
    return orbit(reflections(W), one, under)
end

"""
    longestInvolutionPrefix(W, w)

The unique longest involution ``u`` with ``u \\leq_R w`` (Gaetz and Gao,
Corollary 1.2, a conjecture of Hart and Rowley).  It lies above every
involution prefix of `w` in the Bruhat order.

Uses the left 0-Hecke action ``s \\rhd u = \\min(u, su)`` as a network of
comparators, one for each letter of a reduced word, applied to `w` from right
to left; a letter *fires* if it is a left descent of the current element.
Start with a reduced word for the longest element ``w_0`` (computed once and
kept in `W.data[:w0word]`).  Apply it to `w`, keep the letters that fire and
reverse their order; repeat, always on `w`, until every letter fires.  The
final word is one for ``u``.  The first round turns ``w_0`` into `w`, so no
reduced word for `w` is needed in advance; its unfired letters cost one
descent test each.

If the letters ``f`` fire in a word for ``a``, then ``a \\rhd w = f w`` with
``\\ell(fw) = \\ell(w) - \\ell(f)``, so the next word is one for
``f^{-1} = w\\,(a \\rhd w)^{-1} = \\mathrm{br}(a^{-1}, w)``, the
Bruhat-greatest prefix of `w` below ``a^{-1}`` (see `bruhatRightMeet` in
`OrbitAl.coxeter`).  These elements decrease in the Bruhat order, and if all
letters fire then ``f = a``, so the next element ``a^{-1}`` equals ``a``.  No
elements of `W` are listed, so this works in `E_8`.

In ``S_n``, acting from the right on lists ``1^u \\cdots n^u``, the letter
``s_j`` is the comparator that sorts the entries in positions ``j`` and
``j+1``, and the word for ``w_0`` is a sorting network.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.involution

julia> W = CoxeterGp("A", 3);

julia> w = permCoxeterWord(W, [1, 2, 3, 1]);

julia> coxeterWord(W, longestInvolutionPrefix(W, w))
3-element Vector{Int64}:
 1
 2
 1
```
"""
function longestInvolutionPrefix(W, w)
    N = W.data[:N]
    w0 = get!(W.data, :w0word) do
        coxeterWord(W, longestElt(W, 1:W.data[:rank]))
    end
    net, fired = Int[], reverse(w0)          # reversed on entry
    while length(fired) != length(net)
        # net: the letters in the order applied
        net, fired, u = reverse(fired), Int[], w
        for s in net
            if s^u > N                       # a left descent of u: it fires
                u = W.gens[s] * u
                push!(fired, s)
            end
        end
    end
    return permCoxeterWord(W, net)    # an involution: in either order
end

end # module
