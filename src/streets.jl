#############################################################################
##
#A  streets.jl                                                        OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Alleys, streets, the street algebra Xi and the quiver of the descent
#C  algebra.
##
#D  This package is developed, documented and tested with Claude Code.
##
##  Everything here is combinatorial: the only input taken from the Coxeter
##  group W is the opposition involution  s -> w_J s w_J  of each parabolic
##  subset J.  The conjugation of J by omega(J, s) = w_J w_L, L = J + s, is
##  then  x -> opp_L(opp_J(x)).
##
##  Subsets of S = 1:n are bit masks (bit s-1 for s).  An alley (L; s_1, ...,
##  s_l) is a source L and a sequence of distinct elements of L; the alleys
##  are numbered 1, 2, ... by L, then by l, then by the mixed radix number of
##  the positions of the s_i among the remaining elements of L.  So there is
##  no table of alleys: `alley_id` and `decode!` translate.
##
##  Reference: [Pf09] G. Pfeiffer, A quiver presentation for Solomon's
##  descent algebra, Adv. Math. 220 (2009) 1428--1465.
##
module streets

using ..coxeter: ACoxeterGp, longestElt
using ..sparsevec: SparseVec, unitVec
using ..unionfind: unite!, classNumbers, Eliminator, kernel, reducedRows,
    spanDim
import ..unionfind

export StreetSystem, nrAlleys, nrStreets, nrShapes, shapeReps
export xiQuiver, descentQuiver, descentPresentation

#############################################################################
##
##  The street system: alley numbering, streets, shapes.
##
struct StreetSystem
    n::Int                       # the rank, |S|
    opp::Vector{Vector{Int8}}    # opp[J+1][s] = w_J s w_J, for s in J
    off::Vector{Vector{Int}}     # off[L+1][l+1]: alleys before (L, length l)
    street::Vector{Int32}        # the street of each alley
    rep::Vector{Int}             # the smallest alley of each street
    src::Vector{Int32}           # the source shape of each street
    tgt::Vector{Int32}           # the target shape of each street
    len::Vector{Int8}            # the length of each street
    shapeOf::Vector{Int32}       # shapeOf[J+1]: the shape of the subset J
    shapeRep::Vector{Int}        # a subset (mask) in each shape
    ranges::Vector{Tuple{Int,Int}}   # all (L, l), in the order of alleys
    starts::Vector{Int}          # their offsets off[L+1][l+1], increasing
end

bit(s) = 1 << (s - 1)
elements(J, n) = [s for s in 1:n if J & bit(s) != 0]

##  the target of the alley (L; seq[1:l])
target(L, seq, l) = foldl((J, s) -> J & ~bit(s), view(seq, 1:l); init = L)

##  the opposition involution of each parabolic subset, from W acting on
##  roots
function oppositions(W::ACoxeterGp)
    n = W.data[:rank];  N = W.data[:N]
    opp = Vector{Vector{Int8}}(undef, 1 << n)
    for J in 0:(1 << n) - 1
        o = zeros(Int8, n)
        if J != 0
            wJ = longestElt(W, elements(J, n))
            for s in 1:n
                # w_J a_s = -a_{opp(s)}
                J & bit(s) != 0 && (o[s] = s^wJ - N)
            end
        end
        opp[J + 1] = o
    end
    return opp
end

##  k!/(k-l)!: the number of alleys of length l with a source of size k
arrangements(k, l) = prod(k-l+1:k; init = 1)

##  the number of the alley (L; seq[1:l])
function alley_id(off, L, seq, l)
    k = count_ones(L);  rem = L;  r = 0
    for i in 1:l
        s = seq[i]
        r = r * (k - i + 1) + count_ones(rem & (bit(s) - 1))
        rem &= ~bit(s)
    end
    return off[L + 1][l + 1] + r + 1
end

##  the d-th (from 0) element of the subset rem
function nth_element(rem, d)
    for s in 1:64
        if rem & bit(s) != 0
            d == 0 && return s
            d -= 1
        end
    end
    error("no such element")
end

##  write the segments of the alley with number r (from 0) among those of
##  source L and length l into buf
function decode!(buf, L, l, r)
    k = count_ones(L)
    for i in l:-1:1
        q, d = divrem(r, k - i + 1)
        buf[i] = d;  r = q
    end
    rem = L
    for i in 1:l
        s = nth_element(rem, buf[i])
        buf[i] = s;  rem &= ~bit(s)
    end
    return buf
end

##  the source, length and rank (from 0) of the alley with number id
function locate(ranges, starts, id)
    i = searchsortedlast(starts, id - 1)
    return ranges[i]..., id - 1 - starts[i]
end

##  iterate over all alleys: f(id, L, l, seq)
function foreach_alley(f, n, ranges, starts)
    buf = zeros(Int, n)
    for ((L, l), o) in zip(ranges, starts)
        for r in 0:arrangements(count_ones(L), l) - 1
            f(o + r + 1, L, l, decode!(buf, L, l, r))
        end
    end
end

##  the image of a subset under the conjugation x -> opp_M(opp_L(x)), L ⊆ M
function conj_set(opp, L, M, J, n)
    oL = opp[L + 1];  oM = opp[M + 1];  K = 0
    for s in 1:n
        J & bit(s) != 0 && (K |= bit(oM[oL[s]]))
    end
    return K
end

##  the streets: the street number of each alley, numbered by their
##  roots, and the smallest alley of each street, by Union-Find along the
##  edges a -> a.r of the action graph
function streetClasses(n, opp, off, ranges, starts, total)
    parent = collect(Int32, 1:total)
    img = zeros(Int, n)
    foreach_alley(n, ranges, starts) do id, L, l, seq
        oL = opp[L + 1]
        for r in 1:n
            L & bit(r) != 0 && continue
            oM = opp[(L | bit(r)) + 1]
            for i in 1:l
                img[i] = oM[oL[seq[i]]]
            end
            jd = alley_id(off, conj_set(opp, L, L | bit(r), L, n), img, l)
            unite!(parent, id, jd)
        end
    end
    return classNumbers(parent), findall(id -> parent[id] == id, 1:total)
end

"""
    StreetSystem(W::ACoxeterGp)

The alleys, streets and shapes of the finite Coxeter group `W`.  The
streets are the orbits of the conjugation action of the free monoid on the
alleys [Pf09, Section 6]; the shapes are the streets of length 0.  The rank
of `W` can be at most 11.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.streets

julia> X = StreetSystem(CoxeterGp(cartanMat("A", 3)));

julia> (nrAlleys(X), nrStreets(X), nrShapes(X))
(38, 27, 5)
```
"""
function StreetSystem(W::ACoxeterGp)
    n = W.data[:rank]
    # the alleys are numbered in Int32: from rank 12 on there are too many
    n <= 11 || throw(ArgumentError("rank $n is larger than 11"))
    opp = oppositions(W)
    off = [zeros(Int, count_ones(L) + 1) for L in 0:(1 << n) - 1]
    ranges = [(L, l) for L in 0:(1 << n) - 1 for l in 0:count_ones(L)]
    starts = Int[];  total = 0
    for (L, l) in ranges
        off[L + 1][l + 1] = total
        push!(starts, total)
        total += arrangements(count_ones(L), l)
    end
    street, rep = streetClasses(n, opp, off, ranges, starts, total)

    # the shapes, numbered in order of their smallest subset
    shapeOf = zeros(Int32, 1 << n);  shapeRep = Int[]
    shapeNr = Dict{Int32,Int32}()
    for J in 0:(1 << n) - 1
        st = street[off[J + 1][1] + 1]
        shapeOf[J + 1] = get!(shapeNr, st) do
            push!(shapeRep, J)
            length(shapeRep)
        end
    end

    m = length(rep)
    src = zeros(Int32, m);  tgt = zeros(Int32, m);  len = zeros(Int8, m)
    seq = zeros(Int, n)
    for (g, id) in enumerate(rep)
        L, l, r = locate(ranges, starts, id)
        decode!(seq, L, l, r)
        src[g] = shapeOf[L + 1];  tgt[g] = shapeOf[target(L, seq, l) + 1]
        len[g] = l
    end
    return StreetSystem(n, opp, off, street, rep, src, tgt, len,
                        shapeOf, shapeRep, ranges, starts)
end

"""
    nrAlleys(X)

The number of alleys of the street system `X` (see
[`StreetSystem`](@ref OrbitAl.streets.StreetSystem) for an example).
"""
nrAlleys(X::StreetSystem) = length(X.street)

"""
    nrStreets(X)

The number of streets of the street system `X`, as [`nrAlleys`](@ref
OrbitAl.streets.nrAlleys).
"""
nrStreets(X::StreetSystem) = length(X.rep)

"""
    nrShapes(X)

The number of shapes of the street system `X`, as [`nrAlleys`](@ref
OrbitAl.streets.nrAlleys).
"""
nrShapes(X::StreetSystem) = length(X.shapeRep)

"""
    shapeReps(X)

A representative subset of each shape of `X`, as a sorted list of simple
reflections.  The shapes `lam`, `mu` of the quivers below are positions in
this list.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.streets

julia> X = StreetSystem(CoxeterGp(cartanMat("A", 3)));

julia> print(shapeReps(X))
[Int64[], [1], [1, 2], [1, 3], [1, 2, 3]]

julia> for (lam, mu) in sort(collect(keys(descentQuiver(X).arrows)))
           println(shapeReps(X)[lam], " -> ", shapeReps(X)[mu])
       end
[1, 2] -> [1]
[1, 2, 3] -> [1, 2]
```
"""
shapeReps(X::StreetSystem) = [elements(J, X.n) for J in X.shapeRep]

Base.show(io::IO, X::StreetSystem) =
    print(io, "StreetSystem of rank $(X.n): $(nrAlleys(X)) alleys, ",
          "$(nrStreets(X)) streets, $(nrShapes(X)) shapes")

#############################################################################
##
##  Linear algebra over the rationals, by linear Union-Find on `SparseVec`s
##  with witnesses (`unionfind.Eliminator`).  The positions are the subsets J
##  of S, as J + 1 for the bit mask J, or streets, or path numbers.
##
const Q = Rational{BigInt}

##  a SparseVec over Q, from a SparseVec, a Dict or a list of pairs
tosparse(v::SparseVec{Q}) = v
function tosparse(v)
    ps = Pair{Int,Q}[k => x for (k, x) in v if !iszero(x)]
    sort!(ps; by = first)
    return SparseVec(first.(ps), last.(ps))
end
todict(v::SparseVec) = Dict{Int,Q}(zip(v.poss, v.vals))

##  `unionfind.eliminate!` on an `Eliminator{Q}`, for vectors given as
##  SparseVecs, Dicts or lists of pairs: a relation among the inputs if v
##  reduces to 0, and nothing otherwise
eliminate!(E::Eliminator{Q}, v, c = zero(SparseVec{Q})) =
    unionfind.eliminate!(E, tosparse(v), tosparse(c))

##  the span of a list of vectors, and its dimension
function spanOf(vs)
    E = Eliminator{Q}()
    for v in vs
        eliminate!(E, v)
    end
    return E
end
rowRank(vs) = spanDim(spanOf(vs))

#############################################################################
##
##  The street algebra Xi and its radical.
##
##  The product of streets is a 0/1 combination of streets: gamma occurs in
##  alpha o beta iff the prefix of length l(alpha) of one (hence each) alley
##  in gamma lies in alpha and the remaining suffix in beta.  So rad^2 Xi is
##  spanned by the sets  {gamma : split at k gives (alpha, beta)}.
##
##  the streets of each block (lam, mu), lam != mu
function blocks(X::StreetSystem)
    B = Dict{Tuple{Int32,Int32}, Vector{Int32}}()
    for g in 1:nrStreets(X)
        X.len[g] > 0 || continue
        push!(get!(() -> Int32[], B, (X.src[g], X.tgt[g])), g)
    end
    return B
end

##  the generators of rad^2 Xi in one block, as sets of streets
function rad2_generators(X::StreetSystem, gs)
    n = X.n
    gens = Dict{NTuple{3,Int32}, Vector{Int32}}()
    seq = zeros(Int, n);  suf = zeros(Int, n)
    for g in gs
        L, l, r = locate(X.ranges, X.starts, X.rep[g])
        decode!(seq, L, l, r)
        K = L
        for k in 1:l-1
            K &= ~bit(seq[k])
            p = alley_id(X.off, L, seq, k)
            for i in k+1:l
                suf[i - k] = seq[i]
            end
            q = alley_id(X.off, K, suf, l - k)
            key = (Int32(k), X.street[p], X.street[q])
            push!(get!(() -> Int32[], gens, key), g)
        end
    end
    return values(gens)
end

##  the number of paths from lam to mu in the quiver with arrow counts A
function path_counts(X::StreetSystem, A)
    m = nrShapes(X)
    order = sortperm([-count_ones(J) for J in X.shapeRep])
    cnt = zeros(Int, m, m)
    for lam in 1:m
        cnt[lam, lam] = 1
        for mu in order
            mu == lam && continue
            cnt[lam, mu] =
                sum(cnt[lam, nu] * get(A, (nu, mu), 0) for nu in 1:m)
        end
    end
    return cnt
end

"""
    xiQuiver(X)

The Ext-quiver of the street algebra ``\\Xi`` of `X`: a named tuple with the
number of arrows `arrows[(lam, mu)]` from shape `lam` to shape `mu` (in the
direction of the streets, from source to target), the Cartan invariants
`cartan[(lam, mu)]`, and `ispath`, which says whether ``\\Xi`` is the path
algebra of this quiver, i.e., whether the Cartan invariants count its paths.
(It is in all cases computed so far; that it always is, i.e., that ``\\Xi``
is hereditary, is [Pf09, Conjecture 6.14].)

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.streets

julia> q = xiQuiver(StreetSystem(CoxeterGp(cartanMat("A", 3))));

julia> (sum(values(q.arrows)), q.ispath)
(8, true)
```
"""
function xiQuiver(X::StreetSystem)
    cartan = Dict{Tuple{Int32,Int32},Int}()
    for g in 1:nrStreets(X)
        key = (X.src[g], X.tgt[g])
        cartan[key] = get(cartan, key, 0) + 1
    end
    arrows = Dict{Tuple{Int32,Int32},Int}()
    for (key, gs) in blocks(X)
        c = length(gs)
        r2 = rowRank(Dict(x => 1 for x in s) for s in rad2_generators(X, gs))
        c > r2 && (arrows[key] = c - r2)
    end
    cnt = path_counts(X, arrows)
    m = nrShapes(X)
    ispath = all(cnt[lam, mu] == get(cartan, (lam, mu), 0)
                 for lam in 1:m, mu in 1:m)
    return (arrows = arrows, cartan = cartan, ispath = ispath)
end

#############################################################################
##
##  The descent algebra, via the anti-homomorphism Delta: Xi -> Sigma(W).
##
##  Delta(a) = Delta(b) - Delta(b)^omega, for b = sigma(a) and omega =
##  omega(K_s, s), where K is the source of a and s its first segment
##  [Pf09, Section 7 and Proposition 7.2].  So Delta(a) is computed along the
##  suffixes of a, without a table.  Only alleys whose source is the chosen
##  representative L of its shape are used: f_alpha e_L = f_{L o alpha}
##  [Pf09, Corollary 9.3], and x -> x e_L is injective on Sigma e_lambda.
##
function delta(X::StreetSystem, L, l, seq)
    n = X.n
    Ks = target(L, seq, l)
    v = Dict{Int,Int}(Ks => 1)   # Delta of the target, a path of length 0
    for k in l:-1:1
        Kk = Ks | bit(seq[k])        # the source of the suffix starting at k
        w = Dict{Int,Int}()
        for (J, x) in v
            w[J] = get(w, J, 0) + x
            J2 = conj_set(X.opp, Ks, Kk, J, n)
            w[J2] = get(w, J2, 0) - x
        end
        v = filter(p -> p.second != 0, w)
        Ks = Kk
    end
    return v
end

##  Delta(L o gamma) for each street gamma, with L the representative of its
##  source, as a sparse vector over the subsets; the alleys with source L are
##  consecutive
function delta_reps(X::StreetSystem)
    n = X.n
    D = [Pair{Int32,Int}[] for _ in 1:nrStreets(X)]
    seq = zeros(Int, n)
    for L in X.shapeRep
        acc = Dict{Int32, Dict{Int,Int}}()
        for l in 1:count_ones(L)
            o = X.off[L + 1][l + 1]
            for r in 0:arrangements(count_ones(L), l) - 1
                decode!(seq, L, l, r)
                a = get!(() -> Dict{Int,Int}(), acc, X.street[o + r + 1])
                for (J, x) in delta(X, L, l, seq)
                    a[J] = get(a, J, 0) + x
                end
            end
        end
        for (g, a) in acc
            D[g] = [Int32(J + 1) => x for (J, x) in a if x != 0]
        end
    end
    return D
end

##  Delta(L o x) for the sum x of the streets gs
function addup(D, gs)
    v = Dict{Int,Int}()
    for g in gs, (j, x) in D[g]
        v[j] = get(v, j, 0) + x
    end
    return v
end

"""
    descentQuiver(X)

The quiver of the descent algebra ``\\Sigma(W)`` of `X`, computed with
[Pf09, Algorithm 10.1]: a named tuple with the number of arrows
`arrows[(lam, mu)]` for each pair of shapes (in the direction of the
streets, from source `lam` to target `mu`; [Pf09] draws them from `mu` to
`lam`), and `dimrad`, the dimension of the radical, which is
``2^n - |\\Lambda|``.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.streets

julia> q = descentQuiver(StreetSystem(CoxeterGp(cartanMat("A", 3))));

julia> (sum(values(q.arrows)), q.dimrad)
(2, 3)
```
"""
function descentQuiver(X::StreetSystem)
    D = delta_reps(X)
    arrows = Dict{Tuple{Int32,Int32},Int}();  dimrad = 0
    for (key, gs) in blocks(X)
        r1 = rowRank(D[g] for g in gs)
        r2 = rowRank(addup(D, s) for s in rad2_generators(X, gs))
        dimrad += r1
        r1 > r2 && (arrows[key] = r1 - r2)
    end
    return (arrows = arrows, dimrad = dimrad)
end

##  a basis of the span of the vectors vs in reduced echelon form, pivots at
##  the largest positions, as Dicts
echelon(vs) = [todict(r) for (r, _) in reducedRows(spanOf(vs))]

##  Delta(J o x) for all J in the shape of the source L of x, from v =
##  Delta(L o x): conjugate along the action graph of the shape, using
##  Delta(a^y) = Delta(a)^y [Pf09, Proposition 7.2] and J o x = (L o x)^y.
##  All subsets are given by their positions J + 1
function spread(X::StreetSystem, L, v)
    rows = Dict{Int, Dict{Int,Q}}(L + 1 => v);  todo = [L]
    while !isempty(todo)
        K = pop!(todo)
        for s in 1:X.n
            K & bit(s) != 0 && continue
            M = K | bit(s);  K2 = conj_set(X.opp, K, M, K, X.n)
            haskey(rows, K2 + 1) && continue
            rows[K2 + 1] = Dict(conj_set(X.opp, K, M, j - 1, X.n) + 1 => x
                                for (j, x) in rows[K + 1])
            push!(todo, K2)
        end
    end
    return rows
end

##  the inner product of two vectors
dot(v::SparseVec, w) = sum(x * w[k] for (k, x) in zip(v.poss, v.vals))

##  the positions 1:N in reverse order
reversed(v::SparseVec, N) =
    SparseVec(reverse(N + 1 .- v.poss), reverse(v.vals))

##  the arrows of a block with streets gs, as combinations of streets with
##  their images Delta(L o arrow), for the span U of Delta(rad^2): the first
##  streets that are independent modulo U
streetArrows(D, gs, U) = [(Dict{Int32,Q}(g => 1), tosparse(D[g]))
                          for g in gs if isnothing(eliminate!(U, D[g]))]

##  or a basis of the orthogonal complement of U in Delta(block), in reduced
##  echelon form with pivots at the smallest of the N subsets
function orthogonalArrows(D, gs, U, N)
    V = Eliminator{Q}()              # Delta(block), with streets
    for g in gs
        eliminate!(V, D[g], unitVec(Q, g))
    end
    bs = reducedRows(V)
    us = first.(reducedRows(U))
    # the combinations of the bs orthogonal to all us
    gram = SparseVec{Q}[tosparse(j => dot(b, u) for (j, u) in enumerate(us))
                        for (b, _) in bs]
    perp = kernel(gram)
    C = Eliminator{Q}()
    for c in perp
        w = zero(SparseVec{Q});  comb = zero(SparseVec{Q})
        for (i, x) in zip(c.poss, c.vals)
            w += x * bs[i][1];  comb += x * bs[i][2]
        end
        eliminate!(C, reversed(w, N), comb)
    end
    return [(Dict{Int32,Q}(zip(comb.poss, comb.vals)), reversed(w, N))
            for (w, comb) in reverse(reducedRows(C))]
end

"""
    descentPresentation(X; arrows = :orthogonal)

A presentation of the descent algebra ``\\Sigma(W)`` of `X` as a quiver with
relations, by [Pf09, Algorithm 10.1], in exact arithmetic over the rationals.

The arrows from `lam` to `mu` are elements of ``\\Xi`` whose images span a
complement of ``\\Delta(\\mathrm{rad}^2 \\Xi)`` in
``\\Delta(\\mathrm{rad}\\, \\Xi)`` in that block.  With
`arrows = :orthogonal` (the default), this is the orthogonal complement
for the inner product in which the basis ``e_J`` of ``\\Sigma(W)``
[Pf09, Proposition 9.2] is orthonormal (restricted to
``\\Sigma(W) e_L`` for the representative ``L`` of `lam`), with the basis in
reduced echelon form in the coordinates ``e_J``.  This choice does not
depend on a choice of streets.  With `arrows = :streets`, the arrows are the
streets of the block, taken in order, that are independent modulo
``\\Delta(\\mathrm{rad}^2 \\Xi)`` and the arrows chosen before.

Returns a named tuple with

* `arrows`: a list of triples `(comb, source, target)`, one for each arrow of
  the quiver, in the direction of the streets (from source to target), where
  `comb` is the arrow as a linear combination of streets (a `Dict`, with
  rational coefficients);
* `paths`: for each pair `(lam, mu)` of shapes with a path, the list of all
  paths from `lam` to `mu`, as lists of arrow numbers;
* `relations`: for each pair `(lam, mu)` with relations that are not
  consequences of relations between shorter paths, a basis of these
  relations among the paths from `lam` to `mu`, in reduced echelon form, as
  `Dict`s from path numbers to rational coefficients;
* `allrelations`: the dimensions of the full spaces of relations, where they
  are not zero.

Paths compose like streets: a path `[e1, e2]` is the product
``\\alpha_1 \\circ \\alpha_2`` in ``\\Xi``, which ``\\Delta`` maps to
``f_{\\alpha_2} f_{\\alpha_1}``, as ``\\Delta`` is an anti-homomorphism.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.coxeter, OrbitAl.streets

julia> P = descentPresentation(StreetSystem(CoxeterGp(cartanMat("A", 5))));

julia> (length(P.arrows), sum(length, values(P.relations)))
(9, 1)
```
"""
function descentPresentation(X::StreetSystem; arrows = :orthogonal)
    err() = ArgumentError("arrows must be :orthogonal or :streets")
    arrows in (:orthogonal, :streets) || throw(err())
    D = delta_reps(X)

    # the arrows (comb, source, target), with their images Delta(L o arrow)
    quiver = Tuple{Dict{Int32,Q},Int32,Int32}[];  images = Dict{Int,Q}[]
    for (key, gs) in sort(collect(blocks(X)))
        U = spanOf(addup(D, s) for s in rad2_generators(X, gs))
        new = arrows == :streets ? streetArrows(D, gs, U) :
              orthogonalArrows(D, gs, U, 1 << X.n)
        for (comb, v) in new
            push!(quiver, (comb, key...))
            push!(images, todict(v))
        end
    end

    # mu(arrow): the subset J maps to Delta(J o arrow)
    mu = [spread(X, X.shapeRep[a[2]], v) for (a, v) in zip(quiver, images)]
    function act(v, i)
        w = Dict{Int,Q}()
        for (j, x) in v, (k, y) in mu[i][j]
            w[k] = get(w, k, zero(Q)) + x * y
        end
        return filter!(p -> !iszero(p.second), w)
    end
    starts = [Dict{Int,Q}(L + 1 => 1) for L in X.shapeRep]
    return (arrows = quiver, pathRelations(quiver, act, starts)...)
end

#############################################################################
##
##  Relations of a quiver presentation, from the images of the paths; shared
##  with `forests`.  The arrow i goes from arrows[i][2] to arrows[i][3].
##
##  the numbers of the arrows by source, for k = 2, or by target, for k = 3
function arrowsBy(arrows, k)
    by = Dict{Int, Vector{Int}}()
    for (i, a) in enumerate(arrows)
        push!(get!(() -> Int[], by, a[k]), i)
    end
    return by
end

##  depth first along the arrows from mu, with the arrows path so far and
##  its image v: visit(mu', path', v') for each longer path; out lists the
##  arrows by source
function pathsFrom!(visit, act, arrows, out, mu, path, v)
    isempty(path) || visit(mu, path, v)
    for i in get(out, mu, Int[])
        push!(path, i)
        pathsFrom!(visit, act, arrows, out, arrows[i][3], path, act(v, i))
        pop!(path)
    end
end

##  the relations among a list of paths: a basis of the kernel of the map
##  from the paths (numbered 1, 2, ...) to their images, Dicts with any keys
function pathKernel(images)
    pos = Dict{keytype(eltype(images)), Int}()
    number(k) = get!(() -> length(pos) + 1, pos, k)
    vs = SparseVec{Q}[tosparse(number(k) => x for (k, x) in v)
                      for v in images]
    return todict.(kernel(vs))
end

##  the paths from lam to mu, as lists of arrows, the minimal relations among
##  them, and the dimensions of the spaces of all relations, by (lam, mu).
##  The empty path at lam has the image starts[lam], and act(v, i) is the
##  image of a path followed by the arrow i, if v is the image of the path.
##  Only the images of the paths from one vertex are kept at a time
function pathRelations(arrows, act, starts::Vector{V}) where V
    out = arrowsBy(arrows, 2)
    paths = Dict{Tuple{Int,Int}, Vector{Vector{Int}}}()
    kernels = Dict{Tuple{Int,Int}, Vector{Dict{Int,Q}}}()
    for (lam, start) in enumerate(starts)
        images = Dict{Int, Vector{V}}()
        pathsFrom!(act, arrows, out, lam, Int[], start) do mu, path, v
            push!(get!(() -> Vector{Int}[], paths, (lam, mu)), copy(path))
            push!(get!(() -> V[], images, mu), v)
        end
        for (mu, ims) in images
            kernels[(lam, mu)] = pathKernel(ims)
        end
    end
    relations, allrelations = minimalRelations(arrows, paths, kernels)
    return (paths = paths, relations = relations,
            allrelations = allrelations)
end

##  the minimal relations: in each block (lam, mu), a complement of the
##  consequences e.rho and rho.e of the relations rho among shorter paths,
##  in reduced echelon form.  Here kernels[(lam, mu)] is the list of the
##  relations among paths[(lam, mu)], from pathKernel.  Returns the minimal
##  relations and the dimensions of the kernels, both by block.
function minimalRelations(arrows, paths, kernels)
    out = arrowsBy(arrows, 2);  inn = arrowsBy(arrows, 3)
    relations = empty(kernels)
    allrelations = Dict{Tuple{Int,Int}, Int}()
    for ((lam, mu), ker) in kernels
        isempty(ker) && continue
        index = Dict(p => i for (i, p) in enumerate(paths[(lam, mu)]))
        cons = Dict{Int,Q}[]
        for i in get(out, lam, Int[])            # e . rho
            key = (Int(arrows[i][3]), mu)
            for rho in get(kernels, key, [])
                push!(cons, Dict(index[[i; paths[key][j]]] => x
                                 for (j, x) in rho))
            end
        end
        for i in get(inn, mu, Int[])             # rho . e
            key = (lam, Int(arrows[i][2]))
            for rho in get(kernels, key, [])
                push!(cons, Dict(index[[paths[key][j]; i]] => x
                                 for (j, x) in rho))
            end
        end
        E = spanOf(cons)
        new = [rho for rho in ker if isnothing(eliminate!(E, rho))]
        allrelations[(lam, mu)] = length(ker)
        isempty(new) || (relations[(lam, mu)] = echelon(new))
    end
    return relations, allrelations
end

end # module streets
