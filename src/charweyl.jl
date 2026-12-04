#############################################################################
##
#A  charweyl.jl                                                       OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Character tables from characters: induce, tensor, reduce, LLL
##
##  A character table can be built without listing the elements of the
##  group, from its classes (lengths and power maps) and some characters:
##  characters induced from subgroups with known tables, tensor products and
##  symmetrizations.  These are reduced by the irreducibles found so far
##  (anything of norm 1 is one, up to sign), and when that stalls, the
##  lattice they span is reduced by LLL, whose vectors of norm 1 are
##  irreducibles again.  Here for rational characters, as Int vectors on the
##  classes, as for the Weyl groups: E6, E7 and E8 from symmetric groups and
##  from each other.  The reduction (`sweep!`, `latticeRound!`) also takes
##  characters with cyclotomic values, as `Cyc{Int}` vectors, with Galois
##  conjugates (used by scripts/chartabM24.jl).
##
##  The lattice step needs a Z-basis of the span of all the characters, not
##  of an independent subset (which may span a sublattice of larger index):
##  the characters are written in coordinates of an independent subset
##  (found by linear Union-Find, as in `spinning_with_images`), brought to
##  echelon form over Z, and only the short vectors after LLL are formed as
##  class functions.
##
##  References: the character table functions of GAP (InducedCyclic,
##  Reduced, Tensored, Symmetrizations, LLL); H. Cohen, A course in
##  computational algebraic number theory, Algorithm 2.6.3 (LLL).
##
module charweyl

export ClassHead, scalarProduct, inducedCyclic, induced, symmetrizations, irreducibles
export coxeterClassHead, exteriorPowers, charTableE

import Base.Checked: checked_mul, checked_add
using ..permutation
using ..permgroup: PermGp
using ..cyclotomics: Cyc, conductor, coefficients, primePowers, galois, unitGens
using ..orbits: orbitl
using ..sparsevec: SparseVec, unitVec
using ..unionfind: find_with_coeffs
using ..chartab: CharTable
using ..syt: partitions
using ..charsym: charTableSymmetric
using ..coxeter: CoxeterGp, coxeterWord, permCoxeterWord, coxeterLength, reflections
import ..coxeter: coxeterMinRep
import ..simsgroup: classReps

const Q = Rational{BigInt}

"""
    ClassHead(N, lens, pw)

What a character table needs to know about the classes of a group of order
`N`: their lengths `lens`, the centralizer orders `cents`, and the power maps
`pw`, where `pw[i][k+1]` is the class of the `k`-th power of an element of
class `i`, for `k` in `0:order-1`.

# Examples
```jldoctest
julia> using OrbitAl.charweyl

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3: 1, (1,2), (1,2,3)

julia> h.cents
3-element Vector{Int64}:
 6
 2
 3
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

The scalar product ``\\frac{1}{|G|} \\sum_x f(x) g(x)`` of two rational class
functions, given by their values on the classes; in overflow-checked `Int`
arithmetic, as a `Rational{BigInt}`.

# Examples
```jldoctest
julia> using OrbitAl.charweyl

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> scalarProduct(h, [2, 0, -1], [2, 0, -1])
1//1
```
"""
function scalarProduct(h::ClassHead, f, g)
    s = 0
    for k in eachindex(h.lens)
        s = checked_add(s, checked_mul(checked_mul(h.lens[k], f[k]), g[k]))
    end
    return Q(s, h.N)
end

##  for cyclotomic values: (1/|G|) sum f(x) conj(g(x)), rational for
##  characters (an error otherwise); overflow-checked in Cyc{Int}
function scalarProduct(h::ClassHead, f::AbstractVector{<:Cyc}, g::AbstractVector{<:Cyc})
    s = sum(h.lens[k] * f[k] * conj(g[k]) for k in eachindex(f))
    return Q(Rational(s)) / h.N
end

##  number theory for the Ramanujan sums, from the prime powers q = p^k
##  exactly dividing n
mobius(n) = (pq = primePowers(n); all(p == q for (p, q) in pq) ? (-1)^length(pq) : 0)
totient(n) = prod(q - q ÷ p for (p, q) in primePowers(n); init = 1)
ramanujan(d, k) = (g = gcd(d, k); mobius(d ÷ g) * totient(d) ÷ totient(d ÷ g))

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
            push!(chars, [h.cents[j] * v[j] ÷ m for j in 1:r])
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

julia> induced(h, [2, 2], [1, 2], [1, -1])     # the sign of S2 = <(1,2)>
3-element Vector{Int64}:
  3
 -1
  0
```
"""
function induced(h::ClassHead, hcents, fusion, chi)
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
    p2 = [h.pw[i][mod(2, length(h.pw[i])) + 1] for i in eachindex(h.pw)]
    sq = [chi[i]^2 for i in eachindex(chi)]
    return ([(sq[i] + chi[p2[i]]) ÷ 2 for i in eachindex(chi)],
            [(sq[i] - chi[p2[i]]) ÷ 2 for i in eachindex(chi)])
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
galoisConjugates(chi::AbstractVector{<:Cyc}) =
    orbitl(unitGens(lcm(conductor.(chi))), chi, (x, j) -> galois.(x, j))

##  characters as rational vectors: their values, or for cyclotomic values
##  their coefficients on the Zumbroich basis of Q(E(e_k)), e_k the lcm of the
##  conductors of the values on class k, one block of e_k positions for each
##  class (the bases of Q(E(n)) for n | e_k are not part of that of Q(E(e_k)),
##  so a common field is needed for the map to be linear)
rationalVecs(vs::AbstractVector{<:AbstractVector{<:Integer}}) = [SparseVec(Q.(v)) for v in vs]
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
                addIrr!(irr, cands[i]); changed = true
            end
        end
        filter!(f -> !all(iszero, f), cands)
    end
    return cands
end

##  a Z-basis of the lattice spanned by cands: an independent subset B and
##  the coordinates of all candidates in B, by linear Union-Find with
##  witnesses (as `coordinates!` in `linear.spinning_with_images`: a
##  candidate that does not reduce to 0 is new, and joins B), cleared of
##  denominators and brought to echelon form over Z.  Returns B, the basis as
##  coordinates in B, and the Gram matrix of B.
function zBasis(h, cands)
    B = eltype(cands)[]
    parent = Dict{Int, SparseVec{Q}}()   # the span of B, as relations
    coeffs = Dict{Int, SparseVec{Q}}()   # the relations as combinations of B
    function coordinates!(z, rz)                   # rz: z as a rational vector
        v, c = find_with_coeffs(parent, coeffs, rz, zero(SparseVec{Q}))
        length(v) > 0 || return c                  # z = sum of c[l] B[l]
        push!(B, z)
        m = length(B)
        i, g = v.poss[end], v.vals[end]            # v = z - sum of c[l] B[l]
        parent[i] = unitVec(Q, i) - v / g
        coeffs[i] = (unitVec(Q, m) - c) / g
        return unitVec(Q, m)
    end
    cs = [coordinates!(v, rv) for (v, rv) in zip(cands, rationalVecs(cands))]
    d = length(B)
    coords = [(x = zeros(Q, d); x[c.poss] = c.vals; x) for c in cs]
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
        push!(out, rows[i]); deleteat!(rows, i)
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
##  after Cohen, Algorithm 2.6.3: mu and B computed once, then updated by
##  each size reduction and swap.  Returns T, the new basis being T * (old).
function lll(Gm)
    n = size(Gm, 1)
    T = BigInt[i == j for i in 1:n, j in 1:n]
    G = Q.(Gm)
    mu = zeros(Q, n, n); B = zeros(Q, n)
    for i in 1:n
        for j in 1:i-1
            mu[i, j] = (G[i, j] - sum((mu[j, k] * mu[i, k] * B[k] for k in 1:j-1); init = zero(Q))) / B[j]
        end
        B[i] = G[i, i] - sum((mu[i, k]^2 * B[k] for k in 1:i-1); init = zero(Q))
        B[i] > 0 || error("lll: the basis is not independent")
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
        Bn = B[k] + m^2 * B[k-1]
        mu[k, k-1] = m * B[k-1] / Bn
        B[k] = B[k-1] * B[k] / Bn
        B[k-1] = Bn
        for i in k+1:n
            t = mu[i, k]
            mu[i, k] = mu[i, k-1] - m * t
            mu[i, k-1] = t + mu[k, k-1] * mu[i, k]
        end
    end
    k = 2
    while k <= n
        red!(k, k - 1)
        if B[k] < (3//4 - mu[k, k-1]^2) * B[k-1]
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

##  one lattice step: Z-basis, LLL, and the vectors of norm 1; true if new
##  irreducibles were found
function latticeRound!(h, irr, cands)
    isempty(cands) && return false
    B, M, GB = zBasis(h, cands)
    T = lll(M * GB * permutedims(M))
    X = Q.(T) * M
    red = [combine(B, X[i, :]) for i in axes(X, 1)]
    n0 = length(irr)
    for f in red
        if scalarProduct(h, f, f) == 1
            f = reduceBy(h, irr, f)
            scalarProduct(h, f, f) == 1 && addIrr!(irr, f)
        end
    end
    append!(cands, red)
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
function irreducibles(h::ClassHead, chars; extra = Vector{Int}[], verbose = false)
    r = length(h.lens)
    irr = Vector{Int}[]
    cands = sweep!(h, irr, collect(chars))
    say(s) = verbose && (println(s, ": ", length(irr), " irreducibles"); flush(stdout))
    say("from the characters given")
    done = 0
    while length(irr) < r
        n0 = length(irr)
        new = irr[done+1:end]
        done = length(irr)
        if !isempty(new)
            append!(cands, unique([chi .* psi for chi in new for psi in irr]))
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
            append!(cands, extra); extra = Vector{Int}[]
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
    return ClassHead(sum(big.(lens)) |> Int, lens, pw), reps, classOf
end

##  Faddeev-LeVerrier: the characteristic polynomial x^n + c[1] x^(n-1) + ... + c[n]
function charpoly(M)
    n = size(M, 1)
    c = zeros(Int, n)
    Mk = zeros(Int, n, n)
    for k in 1:n
        Mk = M * Mk
        for i in 1:n
            Mk[i, i] += k == 1 ? 1 : c[k-1]        # + c[k-1] I, c[0] = 1
        end
        MMk = M * Mk
        t = sum(MMk[i, i] for i in 1:n)
        t % k == 0 || error("charpoly: not integral")
        c[k] = -t ÷ k
    end
    return c
end

"""
    exteriorPowers(W, reps)

The characters of the exterior powers ``Λ^k V``, ``k = 1, …, n``, of the
reflection representation ``V`` of the Coxeter group `W` of rank ``n``, on
the elements `reps`: the coefficients of ``\\det(1 + tM)``.  For a Weyl
group, they are irreducible.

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
    mat(w) = prod(mats[coxeterWord(W, w)]; init = mats[1]^0)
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
        g = W.one; p = 1
        for k in pi
            g *= prod(ts[p:p+k-2]; init = W.one)   # the Coxeter element of the block
            p += k
        end
        g
    end
    t = charTableSymmetric(n)
    return elts, [factorial(n) ÷ l for l in t.lens], [Int.(t.irrs[i, :]) for i in axes(t.irrs, 1)]
end

##  the classes of K x <s> for an involution s centralizing K
function timesA1(elts, cents, chars, s)
    return vcat(elts, [x * s for x in elts]), 2 .* vcat(cents, cents),
           [vcat(chi, eps .* chi) for chi in chars for eps in (1, -1)]
end

"""
    charTableE(n)

The character table of the Weyl group of type ``E_n``, ``n = 6, 7, 8``, from
characters, without listing elements: on the classes of
[`coxeterClassHead`](@ref), the trivial and sign characters, the exterior
powers of the reflection representation and the characters induced from a
reflection subgroup of maximal rank, found from the extended Dynkin
diagram: ``A_5 × A_1`` (``S_6 × S_2``) for ``E_6``, ``A_7`` (``S_8``) for
``E_7``, ``E_7 × A_1`` and ``A_8`` (``S_9``) for ``E_8``; then
[`irreducibles`](@ref).  The classes are those of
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
    sgn = [(-1)^coxeterLength(W, w) for w in reps]
    chars = vcat([ones(Int, length(reps)), sgn], exteriorPowers(W, reps))
    # the subgroups: (elements of its classes, centralizer orders, characters)
    sources = Tuple{Vector{Perm}, Vector{Int}, Vector{Vector{Int}}}[]
    if n == 6           # A5 x A1: the chain 1-3-4-5-6, and s0 on node 2
        push!(sources, timesA1(symmetricClasses(W, s[[1, 3, 4, 5, 6]])..., s0))
    elseif n == 7       # A7: the chain 0-1-3-4-5-6-7
        push!(sources, symmetricClasses(W, [s0; s[[1, 3, 4, 5, 6, 7]]]))
    else                # E7 x A1 (nodes 1..7, and s0 on node 8), and A8: 1-3-4-5-6-7-8-0
        t7 = charTableE(7)
        W7 = t7.group
        elts = [permCoxeterWord(W, coxeterWord(W7, w)) for w in t7.reps]
        cents = [sum(t7.lens) ÷ l for l in t7.lens]
        push!(sources, timesA1(elts, cents, [Int.(t7.irrs[i, :]) for i in axes(t7.irrs, 1)], s0))
        push!(sources, symmetricClasses(W, [s[[1, 3, 4, 5, 6, 7, 8]]; s0]))
    end
    for (elts, hcents, hchars) in sources
        fusion = classOf.(elts)
        append!(chars, [induced(h, hcents, fusion, chi) for chi in hchars])
    end
    irr = irreducibles(h, chars; extra = inducedCyclic(h))
    length(irr) == length(reps) || error("charTableE: only $(length(irr)) irreducibles found")
    X = Cyc{Int}.(reduce(vcat, permutedims.(irr)))
    return CharTable(W, reps, h.lens, order.(reps), X)
end

end # module charweyl
