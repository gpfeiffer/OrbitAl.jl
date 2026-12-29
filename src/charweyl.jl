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
##  found, and reduce the lattice they span by an integral LLL that takes
##  dependent vectors, on integer coordinates; for Int characters (the Weyl
##  groups E6, E7, E8) and, in the reduction, Cyc ones
##  (scripts/chartabM24.jl, scripts/chartabFi.jl).  The details are on the
##  docs page, docs/src/charweyl.md.
##
##  References: the character table functions of GAP (InducedCyclic,
##  Reduced, Tensored, Symmetrizations, LLL); H. Cohen, A course in
##  computational algebraic number theory, Algorithms 2.6.7 (integral LLL)
##  and 2.6.8 (MLLL, dependent vectors).
##
module charweyl

export ClassHead, scalarProduct, inducedCyclic, induced, symmetrizations
export adams, irreducibles, completions
export coxeterClassHead, exteriorPowers, charTableE

import Base.Checked: checked_mul, checked_add
using Base.GMP: MPZ
using ..permutation
using ..cyclotomics: Cyc, E, conductor, coefficients, galoisOrbit,
    zumbroichBase
using ..modn: mobius, totient, primePowers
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

"""
    adams(h::ClassHead, chi, k)

The Adams operation ``ψ^k``: the class function ``g ↦ χ(g^k)``.  For a
character ``χ`` it is a virtual character: ``ψ^2 χ`` is the symmetric
minus the antisymmetric square.  Its values are those of `chi`, permuted
by the power maps.

# Examples
```jldoctest
julia> using OrbitAl.charweyl

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> print(adams(h, [2, 0, -1], 2))
[2, 2, -1]
```
"""
adams(h, chi, k) = [chi[pw[mod(k, length(pw)) + 1]] for pw in h.pw]

#############################################################################
##
##  The reduction.
##

##  psi minus its projections onto the irreducibles
function reduceBy(h, irr, psi)
    for chi in irr
        c = scalarProduct(h, psi, chi)
        isinteger(c) || error("reduceBy: not a virtual character")
        iszero(c) || (psi = psi .- Int(c) .* chi)
    end
    return psi
end

#############################################################################
##
##  Where rational and cyclotomic characters differ.
##

##  the Galois conjugates of a character, itself first
galoisConjugates(chi::AbstractVector{<:Integer}) = [chi]
galoisConjugates(chi::AbstractVector{<:Cyc}) = galoisOrbit(chi)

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

#############################################################################
##
##  The lattice step.
##

##  the characters vs as integer vectors xs, with the scalar product as an
##  integral form: (x, y) = x . A y / den, the images A x in axs; and the
##  way back.  Cyc values are written on the Zumbroich basis of Q(E(e_k)),
##  e_k the lcm of the conductors on class k.  As the scalar product of
##  two characters is rational, it is its own mean over the Galois group,
##  and the trace of E(e)^m over Q(E(e)) is the Ramanujan sum c_e(m): so
##  A is block diagonal, with the blocks
##  lens[k] / totient(e_k) * c_e(a - b) for the basis exponents a, b.
function latticeCoordinates(h,
                            vs::AbstractVector{<:AbstractVector{<:Integer}})
    xs = [BigInt.(v) for v in vs]
    back(x) = eltype(eltype(vs)).(x)
    return xs, [h.lens .* x for x in xs], h.N, back
end

function latticeCoordinates(h,
                            vs::AbstractVector{<:AbstractVector{<:Cyc}})
    r = length(h.lens)
    es = [lcm([conductor(v[k]) for v in vs]) for k in 1:r]
    bases = [zumbroichBase(e) for e in es]
    L = lcm(totient.(es))
    blocks = map(1:r) do k
        e, f = es[k], h.lens[k] * (L ÷ totient(es[k]))
        [f * ramanujan(e, mod(a - b, e)) for a in bases[k], b in bases[k]]
    end
    ranges = [sum(length, bases[1:k-1]; init = 0) .+ eachindex(bases[k])
              for k in 1:r]
    coeffs(v, k) = BigInt.(coefficients(v[k], es[k])[bases[k] .+ 1])
    coords(v) = reduce(vcat, [coeffs(v, k) for k in 1:r])
    image(x) = reduce(vcat, [G * x[rg] for (rg, G) in zip(ranges, blocks)])
    function back(x)
        T = eltype(eltype(vs))
        return [T(sum(Cyc(x[rg[a]]) * E(es[k])^e
                      for (a, e) in enumerate(bases[k])))
                for (k, rg) in enumerate(ranges)]
    end
    xs = coords.(vs)
    return xs, image.(xs), h.N * L, back
end

##  x . y and x -= q y for BigInt vectors, in place: their entries must be
##  numbers of their own, not shared with any other vector
function dotz(x, y)
    s, t = big(0), big(0)
    @inbounds for i in eachindex(x, y)
        MPZ.mul!(t, x[i], y[i])
        MPZ.add!(s, t)
    end
    return s
end

function submul!(x, q, y)
    t = big(0)
    @inbounds for i in eachindex(x, y)
        MPZ.mul!(t, q, y[i])
        MPZ.sub!(x[i], t)
    end
    return x
end

##  integral LLL reduction (delta = 3/4) of the lattice spanned by the
##  integer vectors vs, which may be dependent, with the scalar product
##  (x, y) = x . A y / den, avs the images A x: after Cohen, Algorithms
##  2.6.7 and 2.6.8, with lam[k][j] = d_j mu_kj and d[k] the Gram
##  determinant of b[1:k], all integers.  The vectors are inserted one at a
##  time into a reduced basis.  A dependent one has d = 0; it stays on top
##  and is reduced fully: to 0, and it is dropped, or into the span of some
##  b[1:j], with b[j+1:k-1] put back into the queue.  Returns the basis.
##
##  This does the job of linear Union-Find (`unionfind.Eliminator`), over Z
##  instead of a field: each new vector is reduced by the basis so far, the
##  size reductions red! playing the part of the elimination by pivots, and
##  is dropped if it becomes 0, or else joins the basis.  Two things differ.
##  A vector in the rational span of the basis, but not in the lattice, is
##  not dropped: it refines the lattice.  And the swaps, which have no
##  counterpart in Union-Find, keep the basis reduced, so its vectors stay
##  short; an independent subset of the vectors, as Union-Find keeps, spans
##  a sublattice of larger index, with long vectors.
function lll(vs, avs, den)
    b, ab = Vector{BigInt}[], Vector{BigInt}[]
    lam, d = Vector{BigInt}[], BigInt[]
    D(j) = j == 0 ? big(1) : d[j]
    function scalar(x, ay)
        q, r = divrem(dotz(x, ay), den)
        iszero(r) || error("lll: not a virtual character")
        return q
    end
    function gramSchmidt!(k)
        row = zeros(BigInt, k - 1)
        u = big(0)
        for j in 1:k
            u = scalar(b[j], ab[k])
            for i in 1:j-1
                u = div(D(i) * u - row[i] * (j < k ? lam[j][i] : row[i]),
                        D(i - 1))
            end
            j < k && (row[j] = u)
        end
        push!(lam, row)
        push!(d, u)
    end
    function red!(k, l)               # b_k -= q b_l
        2 * abs(lam[k][l]) > d[l] || return
        q = div(lam[k][l], d[l], RoundNearest)
        submul!(b[k], q, b[l])
        submul!(ab[k], q, ab[l])
        lam[k][l] -= q * d[l]
        for i in 1:l-1
            lam[k][i] -= q * lam[l][i]
        end
    end
    function swap!(k)                 # exchange b_k and b_(k-1)
        b[k-1], b[k] = b[k], b[k-1]
        ab[k-1], ab[k] = ab[k], ab[k-1]
        for j in 1:k-2
            lam[k-1][j], lam[k][j] = lam[k][j], lam[k-1][j]
        end
        m = lam[k][k-1]
        new = div(D(k - 2) * d[k] + m^2, d[k-1])
        for i in k+1:length(b)        # d[k] = 0 only for k on top
            t = lam[i][k]
            lam[i][k] = div(d[k] * lam[i][k-1] - m * t, d[k-1])
            lam[i][k-1] = div(new * t + m * lam[i][k], d[k])
        end
        d[k-1] = new
    end
    function drop!(js)
        foreach(x -> deleteat!(x, js), (b, ab, lam, d))
    end
    own(x) = [MPZ.set(c) for c in x]
    queue = [(own(v), own(av)) for (v, av) in zip(vs, avs)]
    while !isempty(queue)
        v, av = popfirst!(queue)
        push!(b, v)
        push!(ab, av)
        k = length(b)
        gramSchmidt!(k)
        while true
            if k == 1
                iszero(d[1]) && drop!(1)
                length(b) <= 1 && break
                k = 2
            end
            k > length(b) && break
            if k == length(b) && iszero(d[k])
                for l in k-1:-1:1
                    red!(k, l)
                end
                j = findlast(!iszero, lam[k])
                isnothing(j) && (drop!(k); break)
                prepend!(queue, zip(b[j+1:k-1], ab[j+1:k-1]))
                drop!(j+1:k-1)
                resize!(lam[end], j)
                k = j + 1
            else
                red!(k, k - 1)
            end
            if 4 * (D(k - 2) * d[k] + lam[k][k-1]^2) < 3 * d[k-1]^2
                swap!(k)
                k = max(k - 1, 2)
            else
                for l in k-2:-1:1
                    red!(k, l)
                end
                k += 1
            end
        end
    end
    return b
end

##  one lattice step: the candidates are replaced by an LLL-reduced basis
##  of the lattice they span, found from them in the order of their norms,
##  and swept; true if new irreducibles were found
function latticeRound!(h, irr, cands)
    isempty(cands) && return false
    n0 = length(irr)
    xs, axs, den, back = latticeCoordinates(h, cands)
    p = sortperm([dotz(x, ax) for (x, ax) in zip(xs, axs)])
    copy!(cands, back.(lll(xs[p], axs[p], den)))
    sweep!(h, irr, cands)
    return length(irr) > n0
end

#############################################################################
##
##  Completing the table.
##

##  v / q, or nothing if the values are not integral
divideExact(v::AbstractVector{<:Integer}, q) =
    all(x -> iszero(x % q), v) ? v .÷ q : nothing
function divideExact(v::AbstractVector{<:Cyc}, q)
    all(x -> all(c -> iszero(c % q), x.cofs), v) || return nothing
    return [Cyc(x.n, x.exps, x.cofs .÷ q) for x in v]
end

##  the symmetric and the antisymmetric square of chi, or nothing if chi
##  is not a virtual character
function squares(h, chi)
    chi2 = adams(h, chi, 2)
    s, a = divideExact(chi .^ 2 .+ chi2, 2), divideExact(chi .^ 2 .- chi2, 2)
    return isnothing(s) || isnothing(a) ? nothing : (s, a)
end

##  the vectors x != 0 of Z^n, up to sign, with x G x' = b, for a positive
##  definite rational matrix G: Fincke-Pohst, on the exact form
##  Q(x) = sum q[i, i] (x_i + sum_(j > i) q[i, j] x_j)^2 (Cohen, Algorithm
##  2.7.5); floats only bound the ranges of the coordinates
function shortVectors(G, b)
    n = size(G, 1)
    q = Matrix{Q}(G)
    for i in 1:n
        for j in i+1:n
            q[j, i] = q[i, j]
            q[i, j] /= q[i, i]
        end
        for k in i+1:n, l in k:n
            q[k, l] -= q[k, i] * q[i, l]
        end
    end
    out, x = Vector{Int}[], zeros(Int, n)
    function search(i, t)        # t is left for the coordinates 1:i
        if i == 0
            iszero(t) && any(!iszero, x) && push!(out, copy(x))
            return
        end
        c = -sum((q[i, j] * x[j] for j in i+1:n); init = zero(Q))
        w = sqrt(Float64(t / q[i, i])) + 1
        for v in floor(Int, c - w):ceil(Int, c + w)
            s = t - q[i, i] * (v - c)^2
            s >= 0 || continue
            x[i] = v
            search(i - 1, s)
        end
        x[i] = 0
    end
    search(n, Q(b))
    return filter(x -> x[findlast(!iszero, x)] > 0, out)
end

"""
    completions(h, irr, cands; limit = 30)

All ways to complete the irreducibles `irr` to a full set, where `cands`
is a basis of the virtual characters orthogonal to `irr` found so far, of
rank `m`, the number of irreducibles missing.  Each missing irreducible is
a vector of norm 1 in the dual of the lattice spanned by `cands`, as its
scalar products with them are integers: these are enumerated, and kept if
their values are algebraic integers, their degree divides the group order,
and their squares decompose into `irr` with multiplicities ``≥ 0``.  The
result are the sets of `m` orthonormal ones among them for which the
squares of all characters decompose with multiplicities ``≥ 0``.  Empty if
`cands` has another rank or `m > limit`, as the enumeration grows with `m`.

# Examples
```jldoctest
julia> using OrbitAl.charweyl

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> cands = [[3, 1, 0], [3, -1, 0], [2, 0, 2]];   # index 2, no norm 1

julia> completions(h, Vector{Int}[], cands)
1-element Vector{Vector{Vector{Int64}}}:
 [[2, 0, -1], [1, 1, 1], [1, -1, 1]]
```
"""
function completions(h, irr, cands; limit = 30)
    m = length(h.lens) - length(irr)
    length(cands) == m && 0 < m <= limit || return typeof(irr)[]
    G = [scalarProduct(h, x, y) for x in cands, y in cands]
    A = inv(G)                 # the Gram matrix of the dual basis
    den = lcm(denominator.(A))
    adj = numerator.(den .* A)
    decomposes(x, chars) = all(chi -> (c = scalarProduct(h, x, chi);
                                       isinteger(c) && c >= 0), chars)
    found = eltype(irr)[]
    for c in shortVectors(A, 1)
        a = adj * c
        chi = divideExact(sum(a[i] .* cands[i] for i in 1:m), den)
        isnothing(chi) && continue
        d = Integer(chi[1])
        d < 0 && (chi = -chi; d = -d)
        d > 0 && iszero(h.N % d) || continue
        sq = squares(h, chi)
        !isnothing(sq) && all(x -> decomposes(x, irr), sq) &&
            push!(found, chi)
    end
    orth = [iszero(scalarProduct(h, x, y)) for x in found, y in found]
    sets = typeof(irr)[]
    function pick(s)
        length(s) == m && return push!(sets, found[s])
        for i in (isempty(s) ? 0 : s[end])+1:length(found)
            all(orth[i, j] for j in s) && pick([s; i])
        end
    end
    pick(Int[])
    return filter(sets) do new
        all(x -> decomposes(x, new), sq for chi in new
                                         for sq in squares(h, chi))
    end
end

"""
    irreducibles(h::ClassHead, chars; extra = Vector{Int}[], verbose = false)

The rational irreducible characters found from the characters `chars`:
reduced by the irreducibles found so far, then with the tensor products and
symmetrizations of the new irreducibles with all, and with LLL on the
lattice spanned by what is left, as long as new irreducibles appear.  When
this stalls, the Adams operations ``ψ^p`` ([`adams`](@ref)) of all, for the
primes ``p`` dividing the group order, are added once, and then the
characters `extra`.  If irreducibles are still missing, and their number is
the rank of the lattice that is left, they are its [`completions`](@ref),
if there is only one.  Returns the irreducibles found, sorted by degree,
the trivial character first; all of them, if the sources suffice.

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
    done, adamsDone = 0, false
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
        length(irr) == n0 || continue
        if !adamsDone
            adamsDone = true
            ps = [p for (p, _) in primePowers(h.N)]
            append!(cands, unique([adams(h, chi, p)
                                   for chi in [irr; cands] for p in ps]))
            sweep!(h, irr, cands)
            say("with Adams operations")
        elseif !isempty(extra)
            append!(cands, extra)
            extra = Vector{Int}[]
            sweep!(h, irr, cands)
            say("with the extra characters")
        else
            break
        end
    end
    if length(irr) < r
        sets = completions(h, irr, cands)
        length(sets) == 1 && append!(irr, sets[1])
        say("from the dual lattice, $(length(sets)) ways")
    end
    return sort!(irr, by = chi -> (chi[1], -chi))
end

#############################################################################
##
##  Coxeter groups.
##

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
