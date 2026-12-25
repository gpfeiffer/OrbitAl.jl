#############################################################################
##
#A  palg.jl                                                           OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Algebras on a prefix-closed basis of words.
##
#D  This package is developed, documented and tested with Claude Code.
##
##  An algebra free of rank d over a commutative ring, on a prefix-closed
##  basis of words in its generators, with the multiplication by each
##  generator stored on each side, and one minimal polynomial per generator,
##  constant term first.  `cyclicAlg` is the one-generator case, where
##  `ugen`, `uinv`, `upow` and `squareParams` apply.  The details, and the
##  comparison with `OrbitAl.hecke`, are on the docs page, docs/src/palg.md.
##
module palg

import ..unionfind: isunit

export PAlg, PElt
export basis, element, basisInverse, tau, coefficient, mul, scale
export coeffs, fromcoeffs, multMatrix, zeroc, onec
export cyclicAlg, iscyclic, ugen, uinv, upow, squareParams
export addall, sumall
export rmulgen, lmulgen, mulinv, rmulword, lmulword
export findUnitInverse

"""
    PElt{T}

An element of a [`PAlg`](@ref), `sum val[k] b_(idx[k])` with `idx` strictly
increasing and `val` free of zeros.  That form is canonical, so equality is
structural.
"""
struct PElt{T}
    idx::Vector{Int32}
    val::Vector{T}
end

##  only for the same T, to agree with hash: Zn{5}(1) == 1, but they hash
##  differently
Base.:(==)(x::PElt{T}, y::PElt{T}) where T = x.idx == y.idx && x.val == y.val
Base.hash(x::PElt, h::UInt) = hash(x.val, hash(x.idx, h))
Base.iszero(x::PElt) = isempty(x.idx)

function Base.show(io::IO, x::PElt)
    isempty(x.idx) && return print(io, "0")
    cf(c) = isone(c) ? "" :
        "(" * sprint(show, c; context = :typeinfo => typeof(c)) * ")"
    terms = [cf(c) * "b$i" for (i, c) in zip(x.idx, x.val)]
    print(io, join(terms, " + "))
end

"""
    coefficient(x, i, z)

The coefficient of `b_i` in `x`, which is total: zero off the support.  The
zero is the one `z` supplies, since `T` need not define `zero(::Type{T})`.
"""
function coefficient(x::PElt{T}, i::Integer, z::T) where T
    k = searchsortedfirst(x.idx, Int32(i))
    (k <= length(x.idx) && x.idx[k] == i) ? x.val[k] : z
end

"""
    inverse(c)

The inverse of the coefficient `c` of `Lambda`: `inv(c)`, except that an
integer is a unit only at `±1` (an `ArgumentError` otherwise).
"""
inverse(x::Integer) =
    abs(x) == 1 ? x : throw(ArgumentError("$x is not a unit"))
inverse(x) = inv(x)

##  append the term v b_i, unless v is zero in T
function pushterm!(idx, val::Vector{T}, i, v) where T
    v = convert(T, v)
    iszero(v) || begin
        push!(idx, i)
        push!(val, v)
    end
end

"""
    scale(c, x)

The multiple `c x` of the element `x` by the coefficient `c`, also written
`c * x`.  Coefficients are central, so there is no side to choose; as
`Lambda` may have zero divisors, an entry may vanish.
"""
function scale(c, x::PElt{T}) where T
    isone(c) && return x
    idx = Int32[]; val = T[]
    for (i, v) in zip(x.idx, x.val)
        pushterm!(idx, val, i, c * v)
    end
    return PElt{T}(idx, val)
end

##  merge the two supports in one pass
function Base.:+(x::PElt{T}, y::PElt{T}) where T
    iszero(y) && return x
    iszero(x) && return y
    idx = Int32[]; val = T[]
    i = 1; j = 1
    nx = length(x.idx); ny = length(y.idx)
    @inbounds while i <= nx || j <= ny
        if j > ny || (i <= nx && x.idx[i] < y.idx[j])       # only in x
            push!(idx, x.idx[i]); push!(val, x.val[i])
            i += 1
        elseif i > nx || y.idx[j] < x.idx[i]                # only in y
            push!(idx, y.idx[j]); push!(val, y.val[j])
            j += 1
        else                                                # in both
            pushterm!(idx, val, x.idx[i], x.val[i] + y.val[j])
            i += 1; j += 1
        end
    end
    return PElt{T}(idx, val)
end

Base.:-(x::PElt{T}) where T = PElt{T}(x.idx, T[-v for v in x.val])
Base.:-(x::PElt{T}, y::PElt{T}) where T = x + (-y)
Base.:*(c::Number, x::PElt) = scale(c, x)
Base.:*(x::PElt, c::Number) = scale(c, x)
Base.:*(c::T, x::PElt{T}) where T = scale(c, x)
Base.:*(x::PElt{T}, c::T) where T = scale(c, x)

#############################################################################
##
##  The accumulator.
##
##  A product reaches each basis element many times, so the terms are summed
##  on a dense buffer and turned into an element once, at the end.  Only the
##  slots touched are visited, so the cost is the support and not the rank.
##
##  The buffers are POOLED and the pool is indexed by depth, because a
##  product may be computed while a buffer is in use: `addall` and `sumall`
##  take any iterator, and a generator may compute its elements by `mul`.
##  One shared buffer would be silently corrupted by that, and the result
##  would look plausible.  Nothing here is threaded and the pool does not
##  pretend to be thread-safe.
##
struct Acc{T}
    buf::Vector{T}
    touched::Vector{Int32}
    mark::BitVector
end

Acc{T}(d::Integer, z::T) where T = Acc{T}(fill(z, d), Int32[], falses(d))

##  add v into slot y, recording the slot the first time it is reached
@inline function add!(a::Acc, y::Integer, v)
    a.mark[y] || begin
        push!(a.touched, y)
        a.mark[y] = true
    end
    a.buf[y] += v
    return nothing
end

##  the canonical element in the buffer
function total(a::Acc{T}) where T
    idx = Int32[]; val = T[]
    for y in sort!(a.touched)
        pushterm!(idx, val, y, a.buf[y])
    end
    return PElt{T}(idx, val)
end

##  set the touched slots back to the zero z
function clear!(a::Acc{T}, z::T) where T
    for y in a.touched
        a.buf[y] = z
        a.mark[y] = false
    end
    empty!(a.touched)
end

#############################################################################

"""
    PAlg{T}

An algebra on a prefix-closed basis of positive words, with the right and
left multiplications by each generator stored.

`params[j] = [c_0, .., c_(k-1)]`, constant term first, is the minimal
polynomial of the generator `p_j`:
`T^k = c_(k-1) T^(k-1) + .. + c_1 T + c_0`.
Generators that share a minimal polynomial share a vector.
"""
mutable struct PAlg{T}
    name::String
    d::Int                                  # the rank over Lambda
    ngens::Int                              # the generators
    params::Vector{Vector{T}}               # minimal polynomials
    words::Vector{Vector{Int}}              # b_x as a word in 1 .. ngens
    parent::Vector{Int}
    letter::Vector{Int}
    right::Vector{Vector{PElt{T}}}          # right[j][x] = b_x T_j
    left::Vector{Vector{PElt{T}}}           # left[j][x]  = T_j b_x
    ##  the trie of all suffixes: suf[x] is the node of b_x's word, and
    ##  sufnext maps the node of `s w` to the node of `w`; node 1 is the
    ##  empty word
    suf::Vector{Int}
    sufnext::Vector{Int}
    sufletter::Vector{Int}
    bylength::Vector{Int}                   # the basis, by word length
    accs::Vector{Acc{T}}                    # the buffer pool, by depth
    depth::Int
end

Base.show(io::IO, A::PAlg) = print(io, A.name)

"""
    zeroc(A)

The zero of the coefficient ring `Lambda` of `A`, taken from a parameter, so
that a coefficient type that defines it only on instances still works.
"""
zeroc(A::PAlg) = zero(A.params[1][1])

"""
    onec(A)

The one of the coefficient ring `Lambda` of `A`, as [`zeroc`](@ref).
"""
onec(A::PAlg) = one(A.params[1][1])

Base.zero(A::PAlg{T}) where T = PElt{T}(Int32[], T[])
Base.one(A::PAlg{T}) where T = PElt{T}(Int32[1], T[onec(A)])

"""
    basis(A, x)

The basis element `b_x`, for `x` in `1:d`.
"""
function basis(A::PAlg{T}, x::Integer) where T
    err() = ArgumentError("no basis element $x in $A, of rank $(A.d)")
    1 <= x <= A.d || throw(err())
    return PElt{T}(Int32[x], T[onec(A)])
end

"""
    tau(A, h)

`tau(h)`, the coefficient of `b_1 = 1` in `h`.  For a cyclic algebra, a group
algebra or a Hecke algebra on its standard basis, this is the canonical
trace, but not every `PAlg` has `tau(x y) = tau(y x)`.
"""
tau(A::PAlg{T}, h::PElt{T}) where T = coefficient(h, 1, zeroc(A))

"""
    coefficient(A, h, i)

The coefficient of `b_i` in `h`, with the zero taken from `A`.
"""
coefficient(A::PAlg{T}, h::PElt{T}, i::Integer) where T =
    coefficient(h, i, zeroc(A))

"""
    iscyclic(A)

Whether `A` has one generator, so that it is commutative and `ugen`, `uinv`,
`upow` and `squareParams` apply.
"""
iscyclic(A::PAlg) = A.ngens == 1

##  the node of the word w in the trie of suffixes, added with its own
##  suffixes if new: its parent sufnext is w without its first letter
function sufNode!(node, sufnext, sufletter, w)
    haskey(node, w) && return node[w]
    t = sufNode!(node, sufnext, sufletter, w[2:end])
    push!(sufnext, t)
    push!(sufletter, w[1])
    return node[w] = length(sufnext)
end

"""
    PAlg(name, params, words, right, left)

The algebra on the basis `words`, which must begin with the empty word, be
closed under prefixes, and be ordered so that a word comes after its prefix.
For each generator `j`, `params[j]` is its minimal polynomial, whose constant
term must be a unit, and `right[j][x]` and `left[j][x]` are the elements
`b_x T_j` and `T_j b_x`.  An `ArgumentError` if these do not fit together;
that the tables define an associative algebra is up to the caller.

# Examples
The group ring of the symmetric group ``S_3``, on two transpositions:

```jldoctest
julia> using OrbitAl.palg

julia> words = [Int[], [1], [2], [1, 2], [2, 1], [1, 2, 1]];

julia> rows(xs) = [PElt{Int}([x], [1]) for x in xs];

julia> right = [rows([2, 1, 5, 6, 3, 4]), rows([3, 4, 1, 2, 6, 5])];

julia> left = [rows([2, 1, 4, 3, 6, 5]), rows([3, 5, 1, 6, 2, 4])];

julia> A = PAlg("Z[S3]", [[1, 0], [1, 0]], words, right, left)
Z[S3]

julia> mul(A, basis(A, 2), basis(A, 3)), mul(A, basis(A, 3), basis(A, 2))
(b4, b5)
```
"""
function PAlg(name::AbstractString, params::Vector{Vector{T}},
              words::Vector{Vector{Int}}, right, left) where T
    d = length(words)
    d >= 1 || throw(ArgumentError("the basis is empty"))
    err() = ArgumentError("the first basis element is not 1")
    isempty(words[1]) || throw(err())
    index = Dict(w => x for (x, w) in enumerate(words))
    length(index) == d || throw(ArgumentError("the basis repeats a word"))
    notclosed(w) = ArgumentError("basis not closed under prefixes: $w")
    parent = [isempty(w) ? 0 :
              get(() -> throw(notclosed(w)), index, w[1:end-1])
              for w in words]
    letter = [isempty(w) ? 0 : w[end] for w in words]
    errTree() = ArgumentError("the basis is not ordered along its tree")
    all(x -> x == 1 || parent[x] < x, 1:d) || throw(errTree())

    n = length(params)
    n >= 1 || throw(ArgumentError("there are no generators"))
    errPol() = ArgumentError("the constant term of a polynomial is no unit")
    all(c -> !isempty(c) && isunit(c[1]), params) || throw(errPol())
    errDeg() = ArgumentError("rank $d, but degree $(length(params[1]))")
    n > 1 || length(params[1]) == d || throw(errDeg())
    errTables() = ArgumentError("a table is missing or has not $d rows")
    length(right) == length(left) == n || throw(errTables())
    all(t -> length(t) == d, [right; left]) || throw(errTables())
    errLetter() = ArgumentError("a word has a letter outside 1:$n")
    all(in(1:n), letter[2:end]) || throw(errLetter())
    errWord(x) = ArgumentError("right does not give the word $(words[x])")
    for x in 2:d
        b = right[letter[x]][parent[x]]
        b.idx == [x] && isone(b.val[1]) || throw(errWord(x))
    end

    ##  the trie of all suffixes, so that a product can be expanded from
    ##  whichever side is cheaper
    node = Dict(Int[] => 1)
    sufnext = [0]
    sufletter = [0]
    suf = [sufNode!(node, sufnext, sufletter, w) for w in words]

    return PAlg{T}(name, d, n, params, words, parent, letter, right, left,
                   suf, sufnext, sufletter, sortperm(length.(words)),
                   [Acc{T}(d, zero(params[1][1]))], 0)
end

"""
    cyclicAlg(params)

The algebra of one generator `u`: the basis is `1, u, .., u^(d-1)` and the
algebra is commutative, so the two multiplication tables coincide.
`params = [c_0, .., c_(d-1)]`, constant term first, and `c_0` must be a unit
since `u^-1` is read off it.

# Examples
```jldoctest
julia> using OrbitAl.palg

julia> A = cyclicAlg([3//1, 5//1])        # u^2 = 5u + 3
Z2

julia> mul(A, ugen(A), ugen(A))
(3)b1 + (5)b2

julia> uinv(A)
(-5//3)b1 + (1//3)b2
```
"""
function cyclicAlg(params::AbstractVector{T}) where T
    k = length(params)
    k >= 1 || throw(ArgumentError("params is empty: deg must be >= 1"))
    o = one(params[1])
    words = [fill(1, j) for j in 0:k-1]
    ##  b_(j+1) T_1 = u^(j+1), which is a basis element until it folds back
    ##  (to the c_m that are not zero, so that the row is canonical)
    fold = [m for m in 1:k if !iszero(params[m])]
    top = PElt{T}(Int32.(fold), T[params[m] for m in fold])   # u^k
    rows = [j < k - 1 ? PElt{T}(Int32[j + 2], T[o]) : top for j in 0:k-1]
    PAlg("Z$k", [collect(T, params)], words, [rows], [rows])
end

#############################################################################
##
##  The product.
##
##  the element that f(a) adds up in the buffer a, which is its own, and is
##  left clean for the next one even if f fails
function withAcc(f, A::PAlg{T}) where T
    A.depth += 1
    A.depth <= length(A.accs) || push!(A.accs, Acc{T}(A.d, zeroc(A)))
    a = A.accs[A.depth]
    try
        f(a)
        return total(a)
    finally
        clear!(a, zeroc(A))
        A.depth -= 1
    end
end

"""
    addall(A, terms)

`sum c_k x_k` for `terms` of scalar-element pairs `(c_k, x_k)`.
"""
addall(A::PAlg, terms) = withAcc(A) do a
    for (c, x) in terms, k in eachindex(x.idx)
        add!(a, x.idx[k], c * x.val[k])
    end
end

"""
    sumall(A, xs)

The sum of a list of elements.
"""
sumall(A::PAlg, xs) = withAcc(A) do a
    for x in xs, k in eachindex(x.idx)
        add!(a, x.idx[k], x.val[k])
    end
end

##  x T_j with mats = A.right[j], or T_j x with mats = A.left[j]
mulgen(A::PAlg, x::PElt, mats) =
    addall(A, ((c, mats[i]) for (i, c) in zip(x.idx, x.val)))

"""
    rmulgen(A, x, j)

`x T_j`.
"""
rmulgen(A::PAlg, x::PElt, j::Integer) = mulgen(A, x, A.right[j])

"""
    lmulgen(A, j, x)

`T_j x`.
"""
lmulgen(A::PAlg, j::Integer, x::PElt) = mulgen(A, x, A.left[j])

"""
    mulinv(A, x, mats, j)

`x T_j^-1` with `mats = A.right[j]`, or `T_j^-1 x` with `mats = A.left[j]`,
by Horner on

    c_0 T^-1 = T^(k-1) - c_(k-1) T^(k-2) - ... - c_1.

`c_0` is the only coefficient that has to be a unit.
"""
function mulinv(A::PAlg, x::PElt, mats, j::Integer)
    c = A.params[j]
    img = x
    for i in length(c)-1:-1:1
        img = mulgen(A, img, mats) - scale(c[i+1], x)
    end
    return scale(inverse(c[1]), img)
end

##  A letter is a signed label: -s is the inverse of the generator s.  A word
##  multiplies on the right letter by letter from the left, and on the left
##  letter by letter from the right, so both read in the order written.
rmulletter(A::PAlg, x::PElt, s::Integer) =
    s > 0 ? rmulgen(A, x, s) : mulinv(A, x, A.right[-s], -s)
lmulletter(A::PAlg, s::Integer, x::PElt) =
    s > 0 ? lmulgen(A, s, x) : mulinv(A, x, A.left[-s], -s)

"""
    rmulword(A, x, w)

`x T_w` for a word `w` in the signed labels `±1 .. ±ngens`.
"""
rmulword(A::PAlg, x::PElt, w) =
    foldl((h, s) -> rmulletter(A, h, s), w; init = x)

"""
    lmulword(A, w, x)

`T_w x` for a word `w` in the signed labels `±1 .. ±ngens`.
"""
lmulword(A::PAlg, w, x::PElt) =
    foldr((s, h) -> lmulletter(A, s, h), w; init = x)

"""
    element(A, w)

`T_w` for a word `w` in the signed labels `±1 .. ±ngens`.
"""
element(A::PAlg, w) = rmulword(A, one(A), w)

"""
    basisInverse(A, x)

`b_x^-1 = T_(s_l)^-1 .. T_(s_1)^-1` for `b_x = T_(s_1) .. T_(s_l)`.  A basis
element is a product of generators, hence a unit.
"""
basisInverse(A::PAlg, x::Integer) = element(A, -reverse(A.words[x]))

##  A cyclic algebra is Lambda[u]/(minimal polynomial), where the product is
##  a convolution of the coordinate sequences followed by a fold through the
##  minimal polynomial, HIGHEST POWER FIRST: folding u^i adds into slots
##  i-d .. i-1, all of them lower, so one descending pass reduces everything.
##  That is cheaper than the general memo at the ranks the cyclic case uses.
function cyclicmul(A::PAlg{T}, x::PElt{T}, y::PElt{T}) where T
    d = A.d
    z = zeroc(A)
    c = A.params[1]
    p = fill(z, 2d - 1)
    for i in eachindex(x.idx), j in eachindex(y.idx)
        p[x.idx[i]+y.idx[j]-1] += x.val[i] * y.val[j]
    end
    for i in (2d-1):-1:(d+1)
        t = p[i]
        iszero(t) && continue
        for m in 1:d
            p[i-d+m-1] += c[m] * t
        end
    end
    fromcoeffs(A, p[1:d])
end

##  the given nodes and their ancestors, without the root 1, in increasing
##  order: a parent comes before its children
function ancestors(parent, nodes)
    seen = Set{Int}()
    for v in nodes
        x = Int(v)
        while x != 1 && !(x in seen)
            push!(seen, x)
            x = parent[x]
        end
    end
    return sort!(collect(seen))
end

##  the sum of c m(v) over the terms (v, c), where m(1) = x, and m(v) is
##  m(parent[v]) multiplied by the generator letter[v] by its table in mats;
##  need lists the nodes on the way
function expand(A::PAlg, x::PElt, mats, parent, letter, need, terms)
    memo = Dict(1 => x)
    for v in need
        memo[v] = mulgen(A, memo[parent[v]], mats[letter[v]])
    end
    return addall(A, ((c, memo[v]) for (v, c) in terms))
end

"""
    mul(A, x, y)

The product `x y`.

# Examples
```jldoctest
julia> using OrbitAl.palg

julia> A = cyclicAlg([3//1, 5//1]);       # u^2 = 5u + 3

julia> x = one(A) + ugen(A)
b1 + b2

julia> mul(A, x, x)
(4)b1 + (7)b2
```
"""
function mul(A::PAlg{T}, x::PElt{T}, y::PElt{T}) where T
    (iszero(x) || iszero(y)) && return zero(A)
    y.idx == [1] && return scale(y.val[1], x)
    x.idx == [1] && return scale(x.val[1], y)
    iscyclic(A) && return cyclicmul(A, x, y)

    ##  expand x b_w along the prefixes w of the words of supp(y), or T_u y
    ##  along the suffixes u of the words of supp(x), whichever is cheaper:
    ##  one generator multiplication for each word on the way
    need = ancestors(A.parent, y.idx)
    nodes = A.suf[x.idx]
    sufs = ancestors(A.sufnext, nodes)
    costR = length(need) * min(A.d, 8 * length(x.idx))
    costL = length(sufs) * min(A.d, 8 * length(y.idx))
    costR <= costL && return expand(A, x, A.right, A.parent, A.letter, need,
                                    zip(y.idx, y.val))
    return expand(A, y, A.left, A.sufnext, A.sufletter, sufs,
                  zip(nodes, x.val))
end

#############################################################################
##
##  Coordinates.
##
"""
    coeffs(A, x)

The `d` coordinates of `x` on the basis, zeros included: the dense form, for
a caller that wants a flat coefficient array.
"""
function coeffs(A::PAlg{T}, x::PElt{T}) where T
    out = fill(zeroc(A), A.d)
    out[x.idx] = x.val
    return out
end

"""
    fromcoeffs(A, l)

The element with coordinates `l`, which must have length `d`.
"""
function fromcoeffs(A::PAlg{T}, l::AbstractVector) where T
    err() = ArgumentError("$(length(l)) coordinates, expected $(A.d)")
    length(l) == A.d || throw(err())
    idx = Int32[]; val = T[]
    for (i, v) in enumerate(l)
        pushterm!(idx, val, i, v)
    end
    return PElt{T}(idx, val)
end

"""
    multMatrix(A, x)

The matrix of multiplication by `x` on the basis: row `i` is `b_i x`.  Its
entries are in `Lambda`, which is commutative whatever `A` is, so the
determinant of this matrix is the norm of `x`.
"""
function multMatrix(A::PAlg{T}, x::PElt{T}) where T
    mat = Matrix{T}(undef, A.d, A.d)
    for i in 1:A.d
        mat[i, :] = coeffs(A, mul(A, basis(A, i), x))
    end
    mat
end

#############################################################################
##
##  Units.
##
##  A basis element is a unit, and so is a product of a basis element with
##  the inverse of another.  `findUnitInverse` recognises `c b`, `c b^-1 b'`
##  and `c b b'^-1` for a unit `c` of `Lambda`, and verifies every candidate
##  by multiplying it out; it is the test a search for an invertible pivot
##  wants, where the norm through `multMatrix` is correct and too expensive.
##
##  Which coefficients are units of `Lambda` depends on the ground ring, so
##  `isunitcoeff` is an argument, for something narrower than `isunit` where
##  only part of `Lambda` is inverted.
##
##  The search looks at the `limit` shortest basis elements.  Too small a
##  limit declines a genuine unit; it never accepts a non-unit, since the
##  candidate is verified.
##
"""
    monomialOf(h, isunitcoeff)

`(c, x)` where `h = c b_x` with `c` a unit, `nothing` otherwise.
"""
function monomialOf(h::PElt, isunitcoeff)
    (length(h.idx) == 1 && isunitcoeff(h.val[1])) || return nothing
    (h.val[1], Int(h.idx[1]))
end

##  b_x h = c b_y gives h^-1 = c^-1 b_y^-1 b_x, and h b_x = c b_y gives
##  h^-1 = c^-1 b_x b_y^-1
function unitSearch(A::PAlg, h::PElt, isunitcoeff, limit)
    for k in 1:limit
        x = A.bylength[k]
        x == 1 && continue
        b = basis(A, x)
        m = monomialOf(mul(A, b, h), isunitcoeff)
        m === nothing ||
            return scale(inverse(m[1]), mul(A, basisInverse(A, m[2]), b))
        m = monomialOf(mul(A, h, b), isunitcoeff)
        m === nothing ||
            return scale(inverse(m[1]), mul(A, b, basisInverse(A, m[2])))
    end
    nothing
end

"""
    findUnitInverse(A, h, isunitcoeff = isunit; limit = 64)

`h^-1` where `h` is `c b`, `c b^-1 b'` or `c b b'^-1` for basis elements
`b`, `b'` and a unit `c` of `Lambda`; `nothing` otherwise, which does not say
that `h` is not a unit.  The coefficients `c` with `isunitcoeff(c)` count as
units, and the search takes the `limit` shortest basis elements for `b`.  An
inverse that it finds is verified on both sides before it is returned.

# Examples
```jldoctest
julia> using OrbitAl.palg

julia> A = cyclicAlg([3//1, 5//1]);       # u^2 = 5u + 3

julia> x = uinv(A)
(-5//3)b1 + (1//3)b2

julia> findUnitInverse(A, x)
b2

julia> isnothing(findUnitInverse(A, one(A) + ugen(A)))
true
```
"""
function findUnitInverse(A::PAlg{T}, h::PElt{T}, isunitcoeff = isunit;
                         limit::Integer = 64) where T
    iszero(h) && return nothing
    m = monomialOf(h, isunitcoeff)
    m === nothing || return scale(inverse(m[1]), basisInverse(A, m[2]))
    y = unitSearch(A, h, isunitcoeff, min(limit, A.d))
    err() = ErrorException("findUnitInverse: a wrong inverse for $h")
    y === nothing ||
        (mul(A, h, y) == one(A) && mul(A, y, h) == one(A)) || throw(err())
    y
end

#############################################################################
##
##  The cyclic case.
##
##  These are the operations one generator has and several do not.  They
##  assert `iscyclic`, so that a general algebra handed to a caller that
##  wants `u^k` is an error and not a wrong answer.
##
function assertcyclic(A::PAlg, what)
    err() = ArgumentError("$what: the algebra $(A.name) is not cyclic")
    iscyclic(A) || throw(err())
end

"""
    ugen(A)

`u`, the generator of a cyclic `A` over `Lambda`.
"""
function ugen(A::PAlg)
    assertcyclic(A, "ugen")
    return A.right[1][1]
end

"""
    uinv(A)

`u^-1`, from `c_0 u^-1 = u^(d-1) - c_(d-1) u^(d-2) - .. - c_1`.
"""
function uinv(A::PAlg)
    assertcyclic(A, "uinv")
    return element(A, [-1])
end

"""
    upow(A, k)

`u^k`, for `k` of either sign.
"""
function upow(A::PAlg, k::Integer)
    assertcyclic(A, "upow")
    return element(A, fill(k < 0 ? -1 : 1, abs(k)))
end

"""
    squareParams(params)

The minimal polynomial of `u^2` from that of `u`, `params` constant term
first, same degree `d`.

It is read off

    prod_i (y - xi_i^2) = (-1)^d m(sqrt y) m(-sqrt y),

for the roots `xi_i` of `m`, the characteristic polynomial of multiplication
by `u^2`, which annihilates `u^2` by Cayley-Hamilton.

The constant term is `(-1)^(d+1) c_0^2`, a unit exactly when `c_0` is.

It is the minimal polynomial of `u^2` if the squares of the roots of `m`,
counted with multiplicity, are distinct; otherwise it may be a proper
multiple of it.

# Examples
```jldoctest
julia> using OrbitAl.palg

julia> squareParams([3, 5]) == [-9, 31]   # u^2 = 5u + 3, u^4 = 31u^2 - 9
true
```
"""
function squareParams(params::AbstractVector)
    d = length(params)
    d >= 1 || throw(ArgumentError("params is empty"))
    ##  a[k+1] is the coefficient of x^k in m(x) = x^d - sum c_k x^k
    a = [[-c for c in params]; one(params[1])]
    ##  the coefficient of x^(2k) in m(x) m(-x)
    coef(k) = sum((-1)^j * a[2k-j+1] * a[j+1]
                  for j in max(0, 2k - d):min(d, 2k))
    return [(-1)^(d + 1) * coef(k) for k in 0:d-1]
end

end # module
