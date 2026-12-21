#############################################################################
##
#A  coxeter.jl                                                        OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
#B    This package is developed, documented and tested with Claude Code.
##
#C  Constructing finite Coxeter groups and related orbits.
##
module coxeter

using ..permutation
using ..orbits
using ..permgroup

import ..permutation: isidentity, last_moved, shape
import ..permgroup: PermGp
import ..simsgroup: ASimsGp, stabChain, schreier_sims, classReps, centralizer
import ..syt: takeAway
using ..cyclotomics: Cyc, E, conductor

export coxeterGraph, coxeterMat, cartanMat, CoxeterGp
export coxeterConjugacyClasses
export coxeterLength, coxeterWord, permCoxeterWord, reflections
export prefixes, prefixes_with_edges, shape, shapes, reducedWord
export shape_with_edges, shape_with_transversal, parabolicComplement
export longestElt, parabolicTransversal
export cyclic_shifts, cyclic_shifts_with_edges
export downAction, leftBruhatMeet, bruhatRightMeet, leftRightMeet
export qint, conv, lengthPoly, poincareByChain, coxeterNumber

"""
    coxeterGraph(series, rank)

Return the edge list of the Coxeter diagram for the finite Coxeter group of
the given `series` and `rank`: A (rank at least 0), B (at least 1), C and D
(at least 2), E (4 to 8), F (rank 4), H (rank 2 to 4, with
``H_2 = I_2(5)``) or I (rank 2).  Other series and ranks throw an
`ArgumentError`.  Each edge `(i, j)` joins generators `s_i` and `s_j` that
do not commute; the order of `s_i s_j`, 3 unless stated otherwise, comes
from [`cartanMat`](@ref): 4 on the double bonds of types B, C and F, 5 on
the edge `(1, 2)` of type H, and `m` for type ``I_2(m)``.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> print(coxeterGraph("A", 3))
[(1, 2), (2, 3)]
```
"""
function coxeterGraph(series::String, rank::Int)
    ok = series == "A" ? rank >= 0 : series == "B" ? rank >= 1 :
         series in ("C", "D") ? rank >= 2 : series == "E" ? 4 <= rank <= 8 :
         series == "F" ? rank == 4 : series == "H" ? rank in (2, 3, 4) :
         series == "I" ? rank == 2 : false
    err() = ArgumentError("no finite Coxeter group of type $series$rank")
    ok || throw(err())
    edges = [(j-1,j) for j in 2:rank]     # type A: chain
    series in ("H", "I") && return edges  # chains as well (no forks below)
    series == "D" && rank == 2 && empty!(edges)       # D2 = A1 x A1
    series >= "D" && rank >= 3 && (edges[1] = (1,3))  # type D: add fork
    series >= "E" && (edges[2] = (2,4))   # type E: another fork
    return edges
end

"""
    coxeterMat(series, rank)
    coxeterMat("I", 2, m)
    coxeterMat(C)

Return the Coxeter matrix for the group of given `series` and `rank`, or
of the Cartan matrix `C`.  Entry `m[i,j]` is the order of the product
`s_i * s_j` of generators, computed from the reflections of the Cartan
matrix: for an integer one, ``m_{ij} = 2, 3, 4, 6`` for
``a_{ij} a_{ji} = 0, 1, 2, 3``.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> coxeterMat("A", 2)
2×2 Matrix{Int64}:
 1  3
 3  1

julia> coxeterMat("B", 3)
3×3 Matrix{Int64}:
 1  4  2
 4  1  3
 2  3  1
```
"""
coxeterMat(series::String, n::Int, m::Int...) =
    coxeterMat(cartanMat(series, n, m...))

##  The order of s_i s_j is at most 6 for an integer Cartan matrix, and at
##  most twice the conductor of a cyclotomic one (a_ij a_ji = 2 + E(m) +
##  E(m)^-1, conductor m or m/2): beyond that the product has infinite order.
function coxeterMat(C::AbstractMatrix)
    n = size(C, 1)
    R = [reflection(C, s) for s in 1:n]
    bound = 6 + 2 * maximum(x -> x isa Cyc ? conductor(x) : 1, C; init = 1)
    function order(P)
        X, k = P, 1
        while X != one(X)
            X, k = X * P, k + 1
            k > bound && throw(ArgumentError("s_i s_j has infinite order"))
        end
        return k
    end
    return [i == j ? 1 : order(R[i] * R[j]) for i in 1:n, j in 1:n]
end


mij(i, j, m) = repeat([i,j], div(m+1,2))[1:m]

##  the braid relations (s_i s_j ...) = (s_j s_i ...), m_ij factors on each
##  side
function coxeterPresentation(series::String, rank::Int, mm::Int...)
    gens = collect(1:rank)
    genrel = (gens = gens, invr = gens, rels = [])
    m = coxeterMat(series, rank, mm...)
    for j in gens
        for i in 1:j-1
            push!(genrel.rels, [mij(i, j, m[i,j]), mij(j, i, m[i,j])])
        end
    end
    return genrel
end

"""
    cartanMat(series, rank)
    cartanMat("I", 2, m)

Return the Cartan matrix for the Lie algebra of given `series` and `rank`,
or for the finite Coxeter group of that type: as CHEVIE's `CartanMat`, an
integer matrix for the series A to F, and a matrix of cyclotomics
(`Cyc{Int}`) for types ``H_2 = I_2(5)``, ``H_3``, ``H_4`` (with
``-\\tau = E(5)^2 + E(5)^3``, ``\\tau`` the golden ratio, on the edge
`(1, 2)`) and the dihedral type ``I_2(m)``, ``m \\geq 2``
(symmetric with ``-2 \\cos(\\pi/m)`` for odd `m`, and with ``-1`` and
``-4 \\cos^2(\\pi/m)`` for even `m`, so that ``I_2(4)`` and ``I_2(6)`` are
``C_2`` and ``G_2``).  Type ``F_4`` is the exception: its diagram is
numbered 1–3=4–2, with the double bond between 3 and 4, not 1–2=3–4 as in
CHEVIE.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> cartanMat("A", 2)
2×2 Matrix{Int64}:
  2  -1
 -1   2

julia> cartanMat("I", 2, 5)
2×2 Matrix{OrbitAl.cyclotomics.Cyc{Int64}}:
             2  E(5)^2+E(5)^3
 E(5)^2+E(5)^3              2
```
"""
function cartanMat(series::String, rank::Int)
    err() = ArgumentError("type I2(m) needs m: cartanMat(\"I\", 2, m)")
    series == "I" && throw(err())
    if series == "H"
        coxeterGraph(series, rank)          # checks the rank
        C = Cyc.(cartanMat("A", rank))
        C[1,2] = C[2,1] = E(5)^2 + E(5)^3   # -tau
        return C
    end
    C = [i == j ? 2 : 0 for i in 1:rank, j in 1:rank]
    for (i,j) in coxeterGraph(series, rank)
        C[i,j] = -1;  C[j,i] = -1
    end
    series == "B" && rank >= 2 && (C[1,2] = -2)    # B1 = A1
    series == "C" && (C[2,1] = -2)
    series == "F" && (C[3,4] = -2)  # sic!
    return C
end

function cartanMat(series::String, rank::Int, m::Int)
    err() = ArgumentError("no finite Coxeter group of type $series$rank($m)")
    series == "I" && rank == 2 && m >= 2 || throw(err())
    C = Cyc.([2 0; 0 2])
    m == 2 && return C                          # I2(2) = A1 x A1
    if isodd(m)                                 # -2 cos(pi/m), symmetric
        C[1,2] = C[2,1] = E(m)^div(m-1, 2) + E(m)^div(m+1, 2)
    else                                        # -1 and -4 cos^2(pi/m)
        C[1,2] = Cyc(-1)
        C[2,1] = -2 - E(m) - E(m)^(m-1)
    end
    return C
end

##  All coordinates of a root have the same sign, so its sum decides whether
##  it is negative.  A cyclotomic sum (types H and I) is real, and decided by
##  its numerical value, with a check that it is not close to 0 (the root
##  sums of H3, H4 and I2(m) are at least 1).
isNegative(x::Real) = x < 0
function isNegative(x::Cyc)
    v = real(ComplexF64(x))
    abs(v) > 1e-6 || error("cannot decide the sign of the root sum $x")
    return v < 0
end
absRoot(r) = isNegative(sum(r)) ? -r : r
onRoots(x, a) = absRoot(onRight(x, a))

abstract type ACoxeterGp <: ASimsGp end
struct CoxeterGp <: ACoxeterGp
    gens::Vector{Perm}
    one::Perm
    data::Dict{Symbol, Any}
end

function reflection(C::AbstractMatrix, s::Int)
    mat = one(C)
    mat[:,s] = mat[s,:] - C[s,:]
    return mat
end

"""
    CoxeterGp(C)

Construct a Coxeter group from the Cartan matrix `C`, realized as a
permutation group acting on its root system. The generators correspond to
simple reflections.  The group must be finite: for an infinite one, the
root system has no end.
The entries of `C` are integers, or cyclotomics for the non-crystallographic
types (see [`cartanMat`](@ref)).

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> W = CoxeterGp(cartanMat("A", 2));

julia> sizeOfGroup(W)
6
```
"""
function CoxeterGp(C::AbstractMatrix)
    one = Base.one(C)
    S = axes(C, 1)
    mats = [reflection(C, s) for s in S]
    roots = orbitx_with_words(mats, [one[i:i,:] for i in S], onRoots)
    data = Dict(:mats => mats, :roots => roots, :rank => length(S))
    data[:C] = C;  data[:N] = length(roots.list)
    data[:phi] = [roots.list; -roots.list]
    perms = [Perm(m, data[:phi], onRight) for m in mats]
    return CoxeterGp(perms, Perm(length(data[:phi])), data)
end

"""
    CoxeterGp(series, rank)
    CoxeterGp("I", 2, m)

The finite Coxeter group of the given `series` and `rank` (as for
[`coxeterGraph`](@ref)): a shortcut for `CoxeterGp(cartanMat(series, rank))`,
and for the dihedral group of order `2m`, `CoxeterGp(cartanMat("I", 2, m))`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> sizeOfGroup(CoxeterGp("B", 3))
48

julia> sizeOfGroup(CoxeterGp("H", 4)), sizeOfGroup(CoxeterGp("I", 2, 7))
(14400, 14)
```
"""
CoxeterGp(series::String, rank::Int, m::Int...) =
    CoxeterGp(cartanMat(series, rank, m...))

"""
    stabChain(W::CoxeterGp)

The stabilizer chain of `W`, computed by `schreier_sims` on first use, and
kept in `W.data[:chain]`.
"""
stabChain(W::CoxeterGp) =
    get!(() -> schreier_sims(W.gens, W.one), W.data, :chain)

"""
    reflections(W)

Return all reflections in the Coxeter group `W` as a vector of permutations.
Reflections are conjugates of the generators; their count equals the
number of positive roots.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> W = CoxeterGp(cartanMat("A", 2));

julia> length(reflections(W))
3
```
"""
function reflections(W)
    refl(w) = W.gens[w[1]]^prod(W.gens[w[2:end]]; init=W.one)
    refl.(W.data[:roots].words)
end

"""
    coxeterLength(W, w)

Return the Coxeter length of `w` in `W`, i.e., the number of positive roots
sent to negative roots by `w`, which equals the length of a shortest
generator word for `w`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> W = CoxeterGp(cartanMat("A", 2));

julia> coxeterLength(W, W.gens[1] * W.gens[2])
2
```
"""
function coxeterLength(W, w)
    N = W.data[:N]
    return count(i^w > N for i in 1:N)
end

"""
    permCoxeterWord(W, word)

Return the permutation in `W` corresponding to the word `word`,
a vector of generator indices.
"""
permCoxeterWord(W, word) = prod(W.gens[word]; init = W.one)

isLeftDescent(W, w, s) = s^w > W.data[:N]

function firstDescent(W, w)
    n, N = W.data[:rank], W.data[:N]
    return findfirst(s -> s^w > N, 1:n)
end

"""
    coxeterWord(W, w)

Return a reduced word for `w` in `W` as a vector of generator indices,
computed by iteratively stripping left descents.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> W = CoxeterGp(cartanMat("A", 2));

julia> length(coxeterWord(W, W.gens[1] * W.gens[2]))
2
```
"""
function coxeterWord(W, w)
    word = Int[]
    while !isidentity(w)
        a = firstDescent(W, w)
        push!(word, a)
        w = W.gens[a] * w
    end
    return word
end

"""
    reducedWord(W, word)

A reduced word for the element of `W` given by `word`, a list of generator
indices: [`coxeterWord`](@ref) of [`permCoxeterWord`](@ref).

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> reducedWord(CoxeterGp("A", 3), [1, 2, 1, 2])
2-element Vector{Int64}:
 2
 1
```
"""
reducedWord(W, word) = coxeterWord(W, permCoxeterWord(W, word))

"""
    longestElt(W, J)

Return the longest element of the parabolic subgroup of `W` generated by
the simple reflections indexed by `J`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> W = CoxeterGp(cartanMat("A", 3));

julia> w0, w13 = longestElt(W, [1, 2, 3]), longestElt(W, [1, 3]);

julia> coxeterWord(W, w0), coxeterWord(W, w13)
([1, 2, 1, 3, 2, 1], [1, 3])
```
"""
function longestElt(W, J)
    wJ = W.one;  N = W.data[:N]
    while true
        w = wJ                      # bound once, for the closure
        i = findfirst(s -> s^w <= N, J)
        isnothing(i) && return wJ
        wJ = W.gens[J[i]] * wJ
    end
end

"""
    prefixes(W, w)

Return all right-sided prefixes of `w` in the right weak order of `W`,
i.e., the elements obtained from `w` by removing right descents one at a
time.
"""
function prefixes(W, w)
    weak_quo(w, s) = isLeftDescent(W, w^-1, s) ? w * W.gens[s] : w
    return orbitl(1:W.data[:rank], w, weak_quo)
end

"""
    prefixes_with_edges(W, w)

Like `prefixes`, but also returns the labeled edges of the Hasse diagram of
the right weak order interval below `w`.
"""
function prefixes_with_edges(W, w)
    weak_quo(w, s) = isLeftDescent(W, w^-1, s) ? w * W.gens[s] : w
    orbit_with_edges(1:W.data[:rank], w, weak_quo)
end

longestCosetElt(W, J, L) = longestElt(W, J) * longestElt(W, L)

"""
    parabolicTransversal(W, J)

Return the shortest representatives of the right cosets ``W_J x`` of the
parabolic subgroup ``W_J`` of `W` generated by `J`: the elements `x` with
``\\ell(s x) > \\ell(x)`` for all `s` in `J`.
"""
parabolicTransversal(W, J) =
    prefixes(W, longestCosetElt(W, J, 1:W.data[:rank]))

#############################################################################
##
##  Meets of weak order ideals, after
##  C. Gaetz and Y. Gao, Separable elements and Bruhat orders,
##  arXiv:2610.22857.
##

"""
    downAction(W, x, a)

The downward (0-Hecke) action ``x \\lhd a`` of `a` on `x`: along a reduced
word ``s_1 \\cdots s_k`` of `a`, replace `x` by ``x s_i`` whenever this is
shorter.  The result is a prefix of `x` of length at least
``\\ell(x) - \\ell(a)``; it does not depend on the reduced word.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> W = CoxeterGp("A", 2);

julia> x = permCoxeterWord(W, [1, 2]);

julia> coxeterWord(W, downAction(W, x, x))
1-element Vector{Int64}:
 1
```
"""
function downAction(W, x, a)
    N = W.data[:N];  xi = x^-1
    for s in coxeterWord(W, a)
        if s^xi > N                    # s is a right descent of x
            x, xi = x * W.gens[s], W.gens[s] * xi
        end
    end
    return x
end

"""
    leftBruhatMeet(W, x, y)

The Bruhat-greatest element ``\\mathrm{lb}(x, y)`` of the set of suffixes `t`
of `x` (``t \\leq_L x``) with ``t \\leq_B y`` in the Bruhat order:
``(x \\lhd y^{-1})^{-1} x``, by [`downAction`](@ref)
(Gaetz and Gao, Lemma 3.1).
"""
leftBruhatMeet(W, x, y) = downAction(W, x, y^-1)^-1 * x

"""
    bruhatRightMeet(W, x, y)

The Bruhat-greatest element ``\\mathrm{br}(x, y)`` of the set of prefixes `t`
of `y` (``t \\leq_R y``) with ``t \\leq_B x``:
``\\mathrm{lb}(y^{-1}, x^{-1})^{-1} = y\\,(y^{-1} \\lhd x)``, by
[`downAction`](@ref); so
``y = \\mathrm{br}(x, y) \\cdot (y^{-1} \\lhd x)^{-1}`` is reduced.
"""
bruhatRightMeet(W, x, y) = y * downAction(W, y^-1, x)

"""
    leftRightMeet(W, x, y)

The Bruhat-greatest element ``\\mathrm{lr}(x, y)`` of the set of elements
that are suffixes of `x` and prefixes of `y`, ``[e, x]_L \\cap [e, y]_R``
(Gaetz and Gao, Theorem 1.1): the limit of ``z_0 = x``,
``z_{i+1} = \\mathrm{lb}(x, \\mathrm{br}(z_i, y))``, a sequence that
decreases
in the Bruhat order, so stops after at most ``\\ell(x)`` rounds.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> W = CoxeterGp("A", 3);

julia> x, y = permCoxeterWord(W, [1, 2, 3]), permCoxeterWord(W, [2, 3, 1]);

julia> coxeterWord(W, leftRightMeet(W, x, y))
2-element Vector{Int64}:
 2
 3
```
"""
function leftRightMeet(W, x, y)
    p, z = nothing, x
    while z != p
        p, z = z, leftBruhatMeet(W, x, bruhatRightMeet(W, z, y))
    end
    return z
end

#############################################################################
##
##  Poincaré polynomials, as lists of coefficients, constant term first
##

"""
    qint(d)

Return the ``q``-integer ``[d]_q = 1 + q + \\dots + q^{d-1}``, as a list of
coefficients.
"""
qint(d) = ones(Int, d)

"""
    conv(a, b)

Return the product of the polynomials with coefficient lists `a` and `b`
(constant term first).

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> print(conv(qint(2), qint(3)))
[1, 2, 2, 1]
```
"""
function conv(a, b)
    c = zeros(promote_type(eltype(a), eltype(b)), length(a) + length(b) - 1)
    for i in eachindex(a), j in eachindex(b)
        c[i + j - 1] += a[i] * b[j]
    end
    return c
end

"""
    lengthPoly(W, list)

Return the polynomial ``\\sum_x q^{\\ell(x)}``, for the elements `x` in
`list`, as a list of coefficients.  For
`list = parabolicTransversal(W, J)`, this is the factor ``P_{X_J}(q)`` in
``P_W(q) = P_{W_J}(q) P_{X_J}(q)``.
"""
function lengthPoly(W, list)
    lens = [coxeterLength(W, x) for x in list]
    c = zeros(Int, maximum(lens) + 1)
    for l in lens
        c[l + 1] += 1
    end
    return c
end

"""
    poincareByChain(W)

Return the Poincaré polynomial ``P_W(q) = \\sum_{w \\in W} q^{\\ell(w)}`` of
the finite Coxeter group `W`, as a list of coefficients.  It is the product
of the factors ``P_{X_J}(q)`` along the chain of parabolic subgroups
``\\{1\\} \\subset \\{1, 2\\} \\subset \\dots \\subset S``, each computed
from the shortest coset representatives only.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> W = CoxeterGp(cartanMat("A", 2));

julia> print(poincareByChain(W))
[1, 2, 2, 1]

julia> W = CoxeterGp(cartanMat("E", 8));

julia> degrees = [2, 8, 12, 14, 18, 20, 24, 30];

julia> poincareByChain(W) == foldl(conv, qint.(degrees))
true
```
"""
function poincareByChain(W)
    factor(k) = lengthPoly(W, prefixes(W, longestCosetElt(W, 1:k-1, 1:k)))
    return foldl(conv, [factor(k) for k in 1:W.data[:rank]]; init = [1])
end

"""
    coxeterNumber(W)

Return the Coxeter number of `W`: the order of a Coxeter element, the
product of the simple reflections.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> coxeterNumber(CoxeterGp(cartanMat("E", 8)))
30
```
"""
coxeterNumber(W) = order(prod(W.gens; init = W.one))

tackOn(x, s) = sort(union(x, [s]))

onSortedTuples(tup, a) = sort([x^a for x in tup])

"""
    shape(W, J)

Return the orbit of the parabolic subset `J` under conjugation by double
coset representatives, i.e., the set of all parabolic subsets conjugate to
`J` in `W`.
"""
function shape(W::ACoxeterGp, J::AbstractVector{<:Integer})
    function onParabolics(K, s)
        return onSortedTuples(K, longestCosetElt(W, K, tackOn(K, s)))
    end
    sort(orbitl(1:W.data[:rank], J, onParabolics))
end

"""
    shapes(W)

Return all parabolic shapes in `W`, i.e., the orbits of all parabolic
subsets under conjugation by double coset representatives.
"""
function shapes(W)
    onShapes(x, s) = shape(W, takeAway(x[1], s))
    S = 1:W.data[:rank]
    orbitl(S, shape(W, collect(S)), onShapes)
end

"""
    shape_with_edges(W, J)

Like [`shape`](@ref shape(::ACoxeterGp, ::AbstractVector{<:Integer})),
as [`orbit_with_edges`](@ref OrbitAl.orbits.orbit_with_edges): the subsets
conjugate to `J` in the order found, as `list`, and the `edges` `(i, j)` of
its graph, where `list[i]` goes to `list[j]` by a generator.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> o = shape_with_edges(CoxeterGp("A", 3), [1]);

julia> print(o.list, " ", sort(o.edges))
[[1], [2], [3]] [(1, 2), (2, 1), (2, 3), (3, 2)]
```
"""
function shape_with_edges(W, J)
    function onParabolics(K, s)
        onSortedTuples(K, longestCosetElt(W, K, tackOn(K, s)))
    end
    orbit_with_edges(1:W.data[:rank], J, onParabolics)
end

"""
    shape_with_transversal(W, J)

Like [`shape`](@ref shape(::ACoxeterGp, ::AbstractVector{<:Integer})), with
a transversal: the subsets conjugate to `J` in the order found, as `list`,
and elements `reps` of `W` with `J^reps[i] == list[i]`, as sets of simple
roots.  Each step from `K` to `K ∪ {s}` conjugates by the longest element of
``W_{K ∪ \\{s\\}}`` times that of ``W_K``, so only `s` outside `K` are tried.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> W = CoxeterGp("A", 3);

julia> o = shape_with_transversal(W, [1]);

julia> print(o.list, " ", [coxeterWord(W, r) for r in o.reps])
[[1], [2], [3]] [Int64[], [2, 1], [2, 1, 3, 2]]
```
"""
function shape_with_transversal(W, J)
    S = 1:W.data[:rank]
    list = [J]
    index = Dict(J => 1)
    reps = [W.one]
    for (i, K) in enumerate(list)
        for s in setdiff(S, K)
            a = longestCosetElt(W, K, tackOn(K, s))
            L = onSortedTuples(K, a)
            get!(index, L) do
                push!(list, L)
                push!(reps, reps[i] * a)
                length(list)
            end
        end
    end
    return (list = list, reps = reps)
end

"""
    parabolicComplement(W, J)

Generators of the complement ``N_J`` of the parabolic subgroup ``W_J`` in
its normalizer, ``N_W(W_J) = W_J \\rtimes N_J``: the stabilizer of `J` in
the action on its shape, by Schreier generators, one for each edge of the
graph of the shape outside a spanning tree.  A named tuple of two sets:
the `ears`, from the loops ``K.s = K``, and the `eyes`, from the other
edges.  The ears can be regarded as reflections and generate a Coxeter
group; nontrivial eyes are rare (Howlett 1980, Brink and Howlett 1999).

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> W = CoxeterGp("A", 3);

julia> c = parabolicComplement(W, [1]);

julia> [coxeterWord(W, x) for x in c.ears], isempty(c.eyes)
([[3]], true)
```
"""
function parabolicComplement(W, J)
    S = 1:W.data[:rank]
    list = [J]
    index = Dict(J => 1)
    reps = [W.one]
    gens = (ears = Set(Perm[]), eyes = Set(Perm[]))
    for (i, K) in enumerate(list)
        for s in setdiff(S, K)
            a = longestCosetElt(W, K, tackOn(K, s))
            L = onSortedTuples(K, a)
            t = onRight(reps[i], a)
            l = get!(index, L) do
                push!(list, L)
                push!(reps, t)
                length(list)
            end
            if t != reps[l]
                push!(i == l ? gens.ears : gens.eyes, t / reps[l])
            end
        end
    end
    return gens
end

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
julia> using OrbitAl, OrbitAl.coxeter

julia> W = CoxeterGp(cartanMat("A", 3)); s = W.gens;

julia> [coxeterWord(W, x) for x in cyclic_shifts(W, s[1] * s[2] * s[3])]
4-element Vector{Vector{Int64}}:
 [1, 2, 3]
 [2, 1, 3]
 [1, 3, 2]
 [3, 2, 1]
```
"""
cyclic_shifts(W, w) =
    orbitl(W.gens, w, byCyclicShift(W, coxeterLength(W, w)))

"""
    cyclic_shifts_with_edges(W, w)

[`cyclic_shifts`](@ref OrbitAl.coxeter.cyclic_shifts), with the edges of the
action graph as well, by `orbit_with_edges`: a named tuple `(list, edges)`.
"""
cyclic_shifts_with_edges(W, w) =
    orbit_with_edges(W.gens, w, byCyclicShift(W, coxeterLength(W, w)))

##  the conjugates of x by cyclic shifts that do not increase the length,
##  after first going down to a shorter conjugate where there is one.  The
##  length of s y s needs no counting, only the descents of y at s: s is a
##  descent on one side if y sends the root a_s to a negative root, on the
##  other if y^-1 does.  With one of them, s y s has the length of y; with
##  both, it is shorter, unless y a_s = -a_s and s y s = y; with neither, it
##  is longer, or y again.  The inverses are kept along with the elements.
function minLenCons(W, x)
    N = W.data[:N]
    list = [x]
    invs = [inv(x)]
    seen = Set(list)                   # the elements seen so far
    for (i, y) in enumerate(list)
        yi = invs[i]
        for (s, g) in enumerate(W.gens)  # first a shorter conjugate, if any
            y.list[s] > N && yi.list[s] > N && y.list[s] != s + N &&
                return minLenCons(W, y^g)   # recurse!
        end
        for (s, g) in enumerate(W.gens)  # then conjugates of equal length
            if (y.list[s] > N) != (yi.list[s] > N)
                z = y^g
                z in seen || begin
                    push!(list, z)
                    push!(invs, yi^g)
                    push!(seen, z)
                end
            end
        end
    end
    return list
end

##  the canonical representative of the class of w: the smallest element of
##  the cyclic shift class of a minimal length conjugate whose support is
##  the smallest subset of its shape.  `cache` maps each element of each
##  such shift class searched so far to its smallest element: all of them
##  have the same shift class, so the same answer, and the search is skipped.
function coxeterMinRep(W, w, cache = Dict{Perm,Perm}())
    v = first(minLenCons(W, w))
    K = unique(sort(coxeterWord(W, v)))  # the support of v, sorted
    sh = shape_with_transversal(W, K)
    _, j = findmin(sh.list)
    u = v^sh.reps[j]
    m = get(cache, u, nothing)
    isnothing(m) || return m
    list = minLenCons(W, u)
    m = minimum(list)
    for x in list
        cache[x] = m
    end
    cache[u] = m
    return m
end

"""
    coxeterConjugacyClasses(W)

Return a list of minimum-length conjugacy class representatives in `W`,
one per conjugacy class.  With `progress = true` (the default), the orbit
algorithm reports its progress.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter

julia> W = CoxeterGp(cartanMat("A", 3));

julia> cc = coxeterConjugacyClasses(W; progress = false);

julia> [coxeterWord(W, w) for w in cc]
5-element Vector{Vector{Int64}}:
 []
 [1]
 [2, 1]
 [1, 3]
 [3, 2, 1]
```
"""
function coxeterConjugacyClasses(W; progress = true)
    cache = Dict{Perm,Perm}()
    onMinReps(x, a) = coxeterMinRep(W, x * a, cache)
    return orbitl(reflections(W), W.one, onMinReps; progress)
end

"""
    classReps(W::ACoxeterGp)

The conjugacy classes of the Coxeter group `W` as for any `ASimsGp`, but
with representatives of minimal length, from
[`coxeterConjugacyClasses`](@ref), instead of random ones: the
representatives `reps`, sorted by element order, the identity first, their
class lengths `lens` and their centralizers `cents`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.simsgroup

julia> W = CoxeterGp(cartanMat("A", 3));

julia> c = classReps(W);

julia> [coxeterWord(W, w) for w in c.reps]
5-element Vector{Vector{Int64}}:
 []
 [1]
 [1, 3]
 [2, 1]
 [3, 2, 1]

julia> print(c.lens)        # the class lengths
[1, 6, 3, 8, 6]
```
"""
function classReps(W::ACoxeterGp)
    reps = collect(coxeterConjugacyClasses(W; progress = false))
    sort!(reps, by = w -> (order(w), coxeterLength(W, w)))
    cents = [centralizer(W, w) for w in reps]
    N = size(W)
    lens = [Int(N ÷ size(C)) for C in cents]
    return (reps = reps, lens = lens, cents = cents)
end

end # module
