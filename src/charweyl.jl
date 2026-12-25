#############################################################################
##
#A  charweyl.jl                                                       OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Character tables from characters: induce, tensor, reduce, LLL.
##
#D  This package is developed, documented and tested with Claude Code.
##
##  Induce, tensor and symmetrize characters, reduce them by the irreducibles
##  found, and reduce the lattice they span by LLL, from a Z-basis kept as
##  coordinates in an independent subset (linear Union-Find); for Int
##  characters (the Weyl groups E6, E7, E8) and, in the reduction, Cyc{Int}
##  ones (scripts/chartabM24.jl).  The details are on the docs page,
##  docs/src/charweyl.md.
##
##  References: the character table functions of GAP (InducedCyclic,
##  Reduced, Tensored, Symmetrizations, LLL); H. Cohen, A course in
##  computational algebraic number theory, Algorithm 2.6.3 (LLL).
##
module charweyl

export ClassHead, scalarProduct, inducedCyclic, induced, symmetrizations
export irreducibles
export coxeterClassHead, exteriorPowers, charTableE

import Base.Checked: checked_mul, checked_add
using ..permutation
using ..cyclotomics: Cyc, conductor, coefficients, galoisOrbit
using ..modn: mobius, totient
using ..sparsevec: SparseVec, dense
using ..unionfind: Eliminator, coordinates!
using ..chartab: CharTable
using ..syt: partitions
using ..charsym: charTableSymmetric
using ..coxeter: CoxeterGp, coxeterWord, permCoxeterWord, coxeterMinRep,
    reflections
using ..simsgroup: classReps

const Q = Rational{BigInt}

"""
    ClassHead(N, lens, pw)

What a character table needs to know about the classes of a group of order
`N`: their lengths `lens`, the centralizer orders `cents`, and the power maps
`pw`, where `pw[i][k+1]` is the class of the `k`-th power of an element of
class `i`, for `k` in `0:order-1`.  The first class must be that of the
identity.

# Examples
```jldoctest
julia> using OrbitAl.charweyl

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> print(h.cents)
[6, 2, 3]
```
"""
struct ClassHead
    N::Int
    lens::Vector{Int}
    cents::Vector{Int}
    pw::Vector{Vector{Int}}
end
ClassHead(N, lens, pw) = ClassHead(N, lens, [N ÷ l for l in lens], pw)

"""
    scalarProduct(h::ClassHead, f, g)

The scalar product ``\\frac{1}{|G|} \\sum_x f(x) \\overline{g(x)}`` of two
class functions, given by their values on the classes, both integers or both
cyclotomics (`Cyc`), as a `Rational{BigInt}`.  The arithmetic is
overflow-checked.  It is an error if the scalar product is not rational; for
characters it is an integer.

# Examples
```jldoctest
julia> using OrbitAl.charweyl

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> scalarProduct(h, [2, 0, -1], [2, 0, -1])
1//1
```
"""
function scalarProduct(h::ClassHead, f::AbstractVector{<:Integer},
                       g::AbstractVector{<:Integer})
    s = 0
    for k in eachindex(h.lens)
        s = checked_add(s, checked_mul(checked_mul(h.lens[k], f[k]), g[k]))
    end
    return Q(s, h.N)
end

function scalarProduct(h::ClassHead, f::AbstractVector{<:Cyc},
                       g::AbstractVector{<:Cyc})
    s = sum(h.lens[k] * f[k] * conj(g[k]) for k in eachindex(h.lens))
    return Q(Rational(s)) / h.N
end

##  the Ramanujan sum c_d(k)
function ramanujan(d, k)
    g = gcd(d, k)
    return mobius(d ÷ g) * totient(d) ÷ totient(d ÷ g)
end

"""
    inducedCyclic(h::ClassHead)

The rational characters induced from the cyclic subgroups ``⟨g⟩``, one for
each class and each divisor ``d`` of the order of ``g``: the sum of the
linear characters of order ``d``, whose value at ``g^k`` is the Ramanujan
sum ``c_d(k)``, induced to the group.

# Examples
```jldoctest
julia> using OrbitAl.charweyl

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> inducedCyclic(h)
5-element Vector{Vector{Int64}}:
 [6, 0, 0]
 [3, 1, 0]
 [3, -1, 0]
 [2, 0, 2]
 [4, 0, -2]
```
"""
function inducedCyclic(h::ClassHead)
    r = length(h.lens)
    chars = Vector{Int}[]
    for i in 1:r
        m = length(h.pw[i])
        for d in 1:m
            m % d == 0 || continue
            v = zeros(Int, r)
            for k in 0:m-1
                v[h.pw[i][k+1]] += ramanujan(d, k)
            end
            # v[j] = 0 unless m divides the centralizer order
            push!(chars, [h.cents[j] ÷ m * v[j] for j in 1:r])
        end
    end
    return chars
end

"""
    induced(h::ClassHead, hcents, fusion, chi)

The character induced from a subgroup ``H``, whose classes have the
centralizer orders `hcents` in ``H`` and lie in the classes `fusion` of the
group, of the class function `chi` of ``H``:
``χ^G(x) = |C_G(x)| \\sum χ(y)/|C_H(y)|``, over the classes of ``H`` in that
of ``x``.

# Examples
```jldoctest
julia> using OrbitAl.charweyl

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> print(induced(h, [2, 2], [1, 2], [1, -1]))   # the sign of <(1,2)>
[3, -1, 0]
```
"""
function induced(h::ClassHead, hcents, fusion, chi)
    err() = ArgumentError("hcents, fusion and chi differ in length")
    length(hcents) == length(fusion) == length(chi) || throw(err())
    v = zeros(Q, length(h.lens))
    for (c, j) in enumerate(fusion)
        v[j] += Q(chi[c], hcents[c])
    end
    w = [h.cents[j] * v[j] for j in eachindex(v)]
    all(isinteger, w) || error("induced: not a character")
    return Int.(w)
end

"""
    symmetrizations(h::ClassHead, chi)

The symmetric and the antisymmetric square of the character `chi`:
``\\frac12 (χ(g)^2 ± χ(g^2))``.

# Examples
```jldoctest
julia> using OrbitAl.charweyl

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> symmetrizations(h, [2, 0, -1])
([3, 1, 0], [1, -1, 1])
```
"""
function symmetrizations(h::ClassHead, chi)
    p2 = [pw[mod(2, length(pw)) + 1] for pw in h.pw]
    # the pairs chi(g)^2, chi(g^2)
    vals = [(checked_mul(x, x), chi[k]) for (x, k) in zip(chi, p2)]
    all(iseven(s + t) for (s, t) in vals) ||
        error("symmetrizations: not a character")
    return [(s + t) ÷ 2 for (s, t) in vals], [(s - t) ÷ 2 for (s, t) in vals]
end

##  -- the reduction --

##  psi minus its projections onto the irreducibles
function reduceBy(h, irr, psi)
    for chi in irr
        c = scalarProduct(h, psi, chi)
        isinteger(c) || error("reduceBy: not a virtual character")
        iszero(c) || (psi = psi .- Int(c) .* chi)
    end
    return psi
end

##  -- where rational and cyclotomic characters differ --

##  the Galois conjugates of a character, itself first
galoisConjugates(chi::AbstractVector{<:Integer}) = [chi]
galoisConjugates(chi::AbstractVector{<:Cyc}) = galoisOrbit(chi)

##  characters as rational vectors: their values, or for cyclotomic values
##  their coefficients on the Zumbroich basis of Q(E(e_k)), e_k the lcm of
##  the conductors of the values on class k, one block of e_k positions for
##  each class (the bases of Q(E(n)) for n | e_k are not part of that of
##  Q(E(e_k)), so a common field is needed for the map to be linear)
rationalVecs(vs::AbstractVector{<:AbstractVector{<:Integer}}) =
    [SparseVec(Q.(v)) for v in vs]
function rationalVecs(vs::AbstractVector{<:AbstractVector{<:Cyc}})
    es = [lcm([conductor(v[k]) for v in vs]) for k in eachindex(vs[1])]
    return map(vs) do v
        cs = reduce(vcat, [coefficients(v[k], es[k]) for k in eachindex(v)])
        poss = findall(!iszero, cs)
        SparseVec(poss, Q.(cs[poss]))
    end
end

##  add an irreducible (up to sign) and its Galois conjugates, unless known
function addIrr!(irr, chi)
    Integer(chi[1]) < 0 && (chi = -chi)
    for g in galoisConjugates(chi)
        g in irr || push!(irr, g)
    end
    return irr
end

##  reduce the candidates until no new irreducible appears; drop zeros
function sweep!(h, irr, cands)
    changed = true
    while changed
        changed = false
        for i in eachindex(cands)
            cands[i] = reduceBy(h, irr, cands[i])
            all(iszero, cands[i]) && continue
            if scalarProduct(h, cands[i], cands[i]) == 1
                addIrr!(irr, cands[i])
                changed = true
            end
        end
        filter!(f -> !all(iszero, f), cands)
    end
    return cands
end

##  a Z-basis of the lattice spanned by cands: an independent subset B and
##  the coordinates of all candidates in B, by linear Union-Find with
##  witnesses (`coordinates!`, as in `linear.spinning_with_images`), cleared
##  of denominators and brought to echelon form over Z.  Returns B, the basis
##  as coordinates in B, and the Gram matrix of B.
function zBasis(h, cands)
    B = eltype(cands)[]
    E = Eliminator{Q}()                            # the span of B
    cs = [coordinates!(E, B, v, rv)
          for (v, rv) in zip(cands, rationalVecs(cands))]
    d = length(B)
    coords = [dense(c, d) for c in cs]
    Gm = Q[scalarProduct(h, u, v) for u in B, v in B]
    D = lcm([denominator(c) for v in coords for c in v])
    rows = [BigInt.(D .* v) for v in coords]
    out = Vector{BigInt}[]
    for c in 1:d
        while true
            nz = [v for v in rows if !iszero(v[c])]
            length(nz) <= 1 && break
            p = argmin(v -> abs(v[c]), nz)
            for v in rows
                v === p || iszero(v[c]) || (v .-= div(v[c], p[c]) .* p)
            end
        end
        i = findfirst(v -> !iszero(v[c]), rows)
        i === nothing && continue
        push!(out, rows[i])
        deleteat!(rows, i)
    end
    return B, Q[v[j] // D for v in out, j in 1:d], Gm
end

##  the class function with coordinates x in B, with values of the type of
##  those of B (an InexactError unless integral)
function combine(B, x)
    v = sum(x[j] .* B[j] for j in eachindex(B) if !iszero(x[j]))
    return eltype(eltype(B)).(v)
end

##  LLL reduction (delta = 3/4) of an independent basis with Gram matrix Gm,
##  after Cohen, Algorithm 2.6.3: mu and the squared Gram-Schmidt norms nrm
##  computed once, then updated by each size reduction and swap.  Returns T,
##  the new basis being T * (old).
function lll(Gm)
    n = size(Gm, 1)
    T = BigInt[i == j for i in 1:n, j in 1:n]
    mu = zeros(Q, n, n)
    nrm = zeros(Q, n)
    for i in 1:n
        for j in 1:i-1
            t = sum((mu[j, k] * mu[i, k] * nrm[k] for k in 1:j-1);
                    init = zero(Q))
            mu[i, j] = (Gm[i, j] - t) / nrm[j]
        end
        t = sum((mu[i, k]^2 * nrm[k] for k in 1:i-1); init = zero(Q))
        nrm[i] = Gm[i, i] - t
        nrm[i] > 0 || error("lll: the basis is not independent")
    end
    function red!(k, l)               # b_k -= q b_l
        abs(mu[k, l]) > 1//2 || return
        q = round(BigInt, mu[k, l])
        @views T[k, :] .-= q .* T[l, :]
        mu[k, l] -= q
        for i in 1:l-1
            mu[k, i] -= q * mu[l, i]
        end
    end
    function swap!(k)                 # exchange b_k and b_(k-1)
        T[k-1, :], T[k, :] = T[k, :], T[k-1, :]
        for j in 1:k-2
            mu[k-1, j], mu[k, j] = mu[k, j], mu[k-1, j]
        end
        m = mu[k, k-1]
        new = nrm[k] + m^2 * nrm[k-1]
        mu[k, k-1] = m * nrm[k-1] / new
        nrm[k] = nrm[k-1] * nrm[k] / new
        nrm[k-1] = new
        for i in k+1:n
            t = mu[i, k]
            mu[i, k] = mu[i, k-1] - m * t
            mu[i, k-1] = t + mu[k, k-1] * mu[i, k]
        end
    end
    k = 2
    while k <= n
        red!(k, k - 1)
        if nrm[k] < (3//4 - mu[k, k-1]^2) * nrm[k-1]
            swap!(k)
            k = max(k - 1, 2)
        else
            for l in k-2:-1:1
                red!(k, l)
            end
            k += 1
        end
    end
    return T
end

##  one lattice step: the candidates are replaced by an LLL-reduced Z-basis
##  of the lattice they span, and swept; true if new irreducibles were found
function latticeRound!(h, irr, cands)
    isempty(cands) && return false
    n0 = length(irr)
    B, M, GB = zBasis(h, cands)
    T = lll(M * GB * permutedims(M))
    copy!(cands, [combine(B, x) for x in eachrow(T * M)])
    sweep!(h, irr, cands)
    return length(irr) > n0
end

"""
    irreducibles(h::ClassHead, chars; extra = Vector{Int}[], verbose = false)

The rational irreducible characters found from the characters `chars`:
reduced by the irreducibles found so far, then with the tensor products and
symmetrizations of the new irreducibles with all, and with LLL on the
lattice spanned by what is left, as long as new irreducibles appear; the
characters `extra` are added once when this stalls.  Returns the
irreducibles found, sorted by degree, the trivial character first; all of
them, if the sources suffice.

# Examples
```jldoctest
julia> using OrbitAl.charweyl

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> irreducibles(h, [[1, 1, 1], [3, 1, 0]])
3-element Vector{Vector{Int64}}:
 [1, 1, 1]
 [1, -1, 1]
 [2, 0, -1]
```
"""
function irreducibles(h::ClassHead, chars; extra = Vector{Int}[],
                      verbose = false)
    err() = ArgumentError("the first class is not that of the identity")
    h.lens[1] == 1 && length(h.pw[1]) == 1 || throw(err())
    r = length(h.lens)
    irr = Vector{Int}[]
    cands = sweep!(h, irr, Vector{Int}[chi for chi in chars])
    function say(s)
        verbose || return
        println(s, ": ", length(irr), " irreducibles")
        flush(stdout)
    end
    say("from the characters given")
    done = 0
    while length(irr) < r
        n0 = length(irr)
        new = irr[done+1:end]
        done = length(irr)
        isempty(new) || begin
            append!(cands,
                    unique([chi .* psi for chi in new for psi in irr]))
            for chi in new
                append!(cands, collect(symmetrizations(h, chi)))
            end
            sweep!(h, irr, cands)
            say("with tensor products and symmetrizations")
        end
        while length(irr) < r && latticeRound!(h, irr, cands)
            say("with LLL")
        end
        if length(irr) == n0
            isempty(extra) && break
            append!(cands, extra)
            extra = Vector{Int}[]
            sweep!(h, irr, cands)
            say("with the extra characters")
        end
    end
    return sort!(irr, by = chi -> (chi[1], -chi))
end

##  -- Coxeter groups --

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
    pw = [[classOf(w^k) for k in 0:order(w)-1] for w in reps]
    return ClassHead(size(W), lens, pw), reps, classOf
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
