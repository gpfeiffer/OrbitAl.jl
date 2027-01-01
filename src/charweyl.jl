#############################################################################
##
#A  charweyl.jl                                                       OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Character tables of Coxeter groups: the Weyl groups E6, E7, E8.
##
#D  This package is developed, documented and tested with Claude Code.
##
##  The classes of a Coxeter group, with minimal length representatives; the
##  exterior powers of its reflection representation; and the tables of the
##  Weyl groups of type E, without listing elements, by `irreducibles` of
##  charlattice.jl from characters induced from reflection subgroups.
##
module charweyl

export coxeterClassHead, exteriorPowers, charTableE

using ..permutation
using ..cyclotomics: Cyc
using ..chartab
using ..charlattice
using ..syt: partitions
using ..charsym: charTableSymmetric
using ..coxeter: CoxeterGp, coxeterWord, permCoxeterWord, coxeterMinRep,
  reflections
using ..simsgroup: classReps, powerMaps

"""
    coxeterClassHead(W)

The classes of the Coxeter group `W`, with their minimal length
representatives `reps` (as [`classReps`](@ref OrbitAl.simsgroup.classReps)),
as a [`ClassHead`](@ref), together with the function `classOf` that finds
the class of an element, by `coxeterMinRep`: returns
`(head, reps, classOf)`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.charweyl

julia> W = CoxeterGp("A", 2);

julia> h, reps, classOf = coxeterClassHead(W);

julia> coxeterWord.(Ref(W), reps), h.lens, h.pw
([Int64[], [1], [2, 1]], [1, 3, 2], [[1], [1, 2], [1, 3, 3]])

julia> classOf(W.gens[2])
2
```
"""
function coxeterClassHead(W)
    reps, lens, _ = classReps(W)
    index = Dict(w => i for (i, w) in enumerate(reps))
    cache = Dict{Perm,Perm}()
    classOf(w) = index[coxeterMinRep(W, w, cache)]
    return ClassHead(size(W), lens, powerMaps(reps, classOf)), reps, classOf
end

##  Faddeev-LeVerrier: the characteristic polynomial
##  x^n + c[1] x^(n-1) + ... + c[n], with coefficients of the type of the
##  entries of M (an InexactError unless they are integral)
function charpoly(M)
    T, n = eltype(M), size(M, 1)
    c = T[]
    N, ck = zero(M), one(T)
    for k in 1:n
        N = M * (N + ck * one(M))
        ck = T(-sum(N[i, i] for i in 1:n) // k)
        push!(c, ck)
    end
    return c
end

"""
    exteriorPowers(W, reps)

The characters of the exterior powers ``Λ^k V``, ``k = 1, …, n``, of the
reflection representation ``V`` of the Coxeter group `W` of rank ``n``, on
the elements `reps`: the coefficients of ``\\det(1 + tM)``.  The last one is
the sign character.  For an irreducible Weyl group, they are irreducible.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.charweyl

julia> W = CoxeterGp("A", 2);

julia> exteriorPowers(W, [W.one, W.gens[1], W.gens[1] * W.gens[2]])
2-element Vector{Vector{Int64}}:
 [2, 0, -1]
 [1, -1, 1]
```
"""
function exteriorPowers(W, reps)
    mats = W.data[:mats]
    mat(w) = prod(mats[coxeterWord(W, w)]; init = one(W.data[:C]))
    cps = [charpoly(mat(w)) for w in reps]
    return [[(-1)^k * cp[k] for cp in cps] for k in 1:W.data[:rank]]
end

##  the reflection in the highest root
function highestReflection(W)
    roots = W.data[:roots].list
    return reflections(W)[argmax([sum(x) for x in roots])]
end

##  the classes of S_n inside W, along the chain of reflections ts (the
##  Coxeter generators of a subsystem of type A_(n-1)): the class of cycle
##  type pi is the product of the Coxeter elements of the blocks
function symmetricClasses(W, ts)
    n = length(ts) + 1
    elts = map(partitions(n)) do pi
        g = W.one
        p = 1
        for k in pi     # times the Coxeter element of the block
            g *= prod(ts[p:p+k-2]; init = W.one)
            p += k
        end
        g
    end
    t = charTableSymmetric(n)
    return elts, [factorial(n) ÷ l for l in t.lens], intRows(t)
end

##  the rows of a character table, as Int vectors
intRows(t) = [Int.(t.irrs[i, :]) for i in axes(t.irrs, 1)]

##  the classes of K x <s> for an involution s centralizing K
function timesA1(elts, cents, chars, s)
    return vcat(elts, [x * s for x in elts]), 2 .* vcat(cents, cents),
      [vcat(chi, eps .* chi) for chi in chars for eps in (1, -1)]
end

"""
    charTableE(n)

The character table of the Weyl group of type ``E_n``, ``n = 6, 7, 8``, from
characters, without listing elements: on the classes of
[`coxeterClassHead`](@ref), the trivial character, the exterior powers of
the reflection representation (the last is the sign character) and the
characters induced from a reflection subgroup of maximal rank, found from
the extended Dynkin diagram: ``A_5 × A_1`` (``S_6 × S_2``) for ``E_6``,
``A_7`` (``S_8``) for ``E_7``, ``E_7 × A_1`` and ``A_8`` (``S_9``) for
``E_8``; then [`irreducibles`](@ref).  The classes are those of
[`classReps`](@ref OrbitAl.simsgroup.classReps), with minimal length
representatives; the characters are sorted by degree.  ``E_8`` takes a few
minutes, most of it for its 112 classes.

# Examples
```jldoctest
julia> using OrbitAl.charweyl

julia> t = charTableE(6);

julia> length(t.lens), sort(Int.(t.irrs[:, 1]))[end-3:end]
(25, [80, 81, 81, 90])
```
"""
function charTableE(n::Int)
    n in 6:8 || throw(ArgumentError("charTableE: n must be 6, 7 or 8"))
    W = CoxeterGp("E", n)
    h, reps, classOf = coxeterClassHead(W)
    s = W.gens
    s0 = highestReflection(W)
    chars = [[ones(Int, length(reps))]; exteriorPowers(W, reps)]
    # the subgroups: (elements of their classes, centralizer orders,
    # characters)
    sources = Tuple{Vector{Perm}, Vector{Int}, Vector{Vector{Int}}}[]
    if n == 6           # A5 x A1: the chain 1-3-4-5-6, and s0 on node 2
        a5 = symmetricClasses(W, s[[1, 3, 4, 5, 6]])
        push!(sources, timesA1(a5..., s0))
    elseif n == 7       # A7: the chain 0-1-3-4-5-6-7
        push!(sources, symmetricClasses(W, [s0; s[[1, 3, 4, 5, 6, 7]]]))
    else                # E7 x A1 (nodes 1..7, and s0 on node 8),
                        # and A8: 1-3-4-5-6-7-8-0
        t7 = charTableE(7)
        W7 = t7.group
        elts = [permCoxeterWord(W, coxeterWord(W7, w)) for w in t7.reps]
        cents = [sum(t7.lens) ÷ l for l in t7.lens]
        push!(sources, timesA1(elts, cents, intRows(t7), s0))
        push!(sources, symmetricClasses(W, [s[[1, 3, 4, 5, 6, 7, 8]]; s0]))
    end
    for (elts, hcents, hchars) in sources
        fusion = classOf.(elts)
        append!(chars, [induced(h, hcents, fusion, chi) for chi in hchars])
    end
    irr = irreducibles(h, chars; extra = inducedCyclic(h))
    err() = ErrorException("charTableE: only $(length(irr)) irreducibles")
    length(irr) == length(reps) || throw(err())
    X = Cyc{Int}.(reduce(vcat, permutedims.(irr)))
    return CharTable(W, reps, h.lens, order.(reps), X)
end

end # module charweyl
