#############################################################################
##
#A  shifts.jl                                                         OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Enumerate and visualize cyclic shifts.
##
module shifts

export cyclic_shifts, cyclic_shifts_with_edges

using ..orbits
using ..coxeter: ACoxeterGp, coxeterLength

##  the action by cyclic shift on elements of length l: conjugation by a
##  generator s, if it keeps the length l, and the identity otherwise
byCyclicShift(W, l) = (x, s) -> (y = x^s; coxeterLength(W, y) == l ? y : x)

"""
    cyclic_shifts(W, w)

The cyclic shift class of the element `w` of the Coxeter group `W`: its orbit
under conjugation by the simple reflections `s` that keep the length, as
`s w s` for `w = s v` or `w = v s` (moving `s` from one end to the other).

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.shifts

julia> W = CoxeterGp(cartanMat("A", 3)); s = W.gens;

julia> [coxeterWord(W, x) for x in cyclic_shifts(W, s[1] * s[2] * s[3])]
4-element Vector{Vector{Int64}}:
 [1, 2, 3]
 [2, 1, 3]
 [1, 3, 2]
 [3, 2, 1]
```
"""
cyclic_shifts(W::ACoxeterGp, w) = orbit(W.gens, w, byCyclicShift(W, coxeterLength(W, w)))

"""
    cyclic_shifts_with_edges(W, w)

[`cyclic_shifts`](@ref OrbitAl.shifts.cyclic_shifts), with the edges of the
action graph as well, by `orbit_with_edges`: a named tuple `(list, edges)`.
"""
cyclic_shifts_with_edges(W::ACoxeterGp, w) =
    orbit_with_edges(W.gens, w, byCyclicShift(W, coxeterLength(W, w)))

end # module
