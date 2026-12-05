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
import ..coxeter.coxeterLength

##  the action by cyclic shift: conjugation by a generator s, if it keeps
##  the length, and the identity otherwise
byCyclicShift(W) = (x, s) -> (y = x^s; coxeterLength(W, x) == coxeterLength(W, y) ? y : x)

"""
    cyclic_shifts(W, w)

The cyclic shift class of the element `w` of the Coxeter group `W`: its orbit
under conjugation by the simple reflections `s` that keep the length, as
`s w s` for `w = s v` (moving `s` from the front to the back).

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
cyclic_shifts(W, w) = orbit(W.gens, w, byCyclicShift(W))

"""
    cyclic_shifts_with_edges(W, w)

[`cyclic_shifts`](@ref OrbitAl.shifts.cyclic_shifts), with the edges of the
action graph as well, by `orbit_with_edges`: a named tuple `(list, edges)`.
"""
cyclic_shifts_with_edges(W, w) = orbit_with_edges(W.gens, w, byCyclicShift(W))

end # module
