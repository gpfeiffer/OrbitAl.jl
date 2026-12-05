#############################################################################
##
#A  cyclotomics.jl                                                    OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Cyclotomic numbers in the Zumbroich basis, after GAP's src/cyclotom.c
#C  (Martin Schönert) and lib/fldabnum.gi (ZumbroichBase)
##
##  A cyclotomic is a Q-linear combination of roots of unity E(n)^k.  The n
##  roots E(n)^k, 0 <= k < n, span Q(E(n)), of dimension phi(n), subject to
##  the relations
##
##      E(n)^i + E(n)^(i + n/p) + ... + E(n)^(i + (p-1) n/p) = 0,
##
##  one for each prime p | n and each coset of <n/p> in Z/n (as 1 + E(p) +
##  ... + E(p)^(p-1) = 0).  Writing a cyclotomic in a basis is a linear
##  Union-Find (see unionfind.jl): the roots are the positions, each relation
##  is solved for one of its positions, which becomes inactive, with the rest
##  of the relation as its parent, and `find` replaces inactive positions by
##  their parents until only active ones are left: a basis.
##
##  The Zumbroich basis is the choice of active positions: E(n)^k such that,
##  for every prime p | n, with q the p-part of n, the coordinate b of k in
##
##      k = a q + b (n/q),   a mod n/q,  b mod q        (CRT, gcd(q, n/q) = 1)
##
##  is not in the "dead" set
##
##      B_2 = [q/2 .. q-1],         p = 2,
##      B_p = [-(q/p-1)/2 .. (q/p-1)/2]  mod q,   p odd.
##
##  For a dead position k, and any prime p it is dead for, the relation
##  through k can be solved for E(n)^k: its parent is
##
##      E(n)^k = -sum_{j=1}^{p-1} E(n)^(k + j n/p),
##
##  and these positions are active for p, and active or dead for every other
##  prime p' exactly as k is, since n/p = 0 mod q' leaves b' unchanged.  So
##  each step of `find` drops a prime from the dead primes of a position:
##  `find` stops, in any order, and with the pivots all -1, it works over Z,
##  and no relation is ever combined with another (no `unite!`, no
##  `echelon!`).  The parents are not stored: `isdead` and `parent` compute
##  them.  `findroot` is `find` on one root, fully path-compressed: the sum
##  over all dead primes at once, as Jean Michel's `Elist` in
##  CyclotomicNumbers.jl, and remembered.  `find!` is `find` on a dense
##  vector, prime by prime, as GAP's `ConvertToBase`.
##
##  A cyclotomic is kept in the smallest field Q(E(n)) that contains it,
##  `lower`, so its representation (n, exponents, coefficients) is unique and
##  `==` is structural.  The conductor n is never 2 mod 4.  `collapse` runs a
##  parent step backwards: a parent with a constant coefficient is replaced by
##  the dead root it stands for, which lies in a smaller field.
##
##  Reference: M. Zumbroich, Grundlagen der Kreisteilungskörper und deren
##  Implementation in CAS, Diplomarbeit, RWTH Aachen, 1989.
##
module cyclotomics

export Cyc, E, ER, EI, EB, EC, ED, EE, EF, EG, EH, starCyc, quadratic, conductor, isrational, galois, galoisOrbit, zumbroichBase, coefficients

import Base: +, -, *, /, //, ^, ==, inv, zero, one, iszero, isone, conj, hash, show

using ..orbits: orbitl

##  the rational numbers, as coefficients: GAP's IsRat
const Rat = Union{Integer, Rational}

"""
    Cyc{T}

A cyclotomic number with coefficients of type `T`, an `Integer` or a
`Rational` type: its conductor `n`, the smallest `n` with the number in
``\\mathbb{Q}(E(n))``, and its coefficients on the Zumbroich basis of that
field, as the sorted exponents `exps` of the roots ``E(n)^i`` and the nonzero
coefficients `cofs`.  This form is unique, so `==` compares the fields.
A rational is the case `n = 1`, and `Cyc(x)` makes one.  All rationals share
one vector of exponents, and the integers up to 1024 in absolute value are
made once, so no function may change the vectors of a `Cyc` in place.

Integer coefficients are checked for overflow; `inv` and `/` compute over
`Rational{BigInt}`.

# Examples
```jldoctest
julia> using OrbitAl.cyclotomics

julia> x = E(3) + E(4)
E(12)^4-E(12)^7-E(12)^11

julia> conductor(x), x.exps, x.cofs
(12, [4, 7, 11], [1, -1, -1])

julia> E(3) + E(3)^2 == -1
true

julia> Cyc(2//3)
2/3
```
"""
struct Cyc{T <: Rat} <: Number
    n::Int
    exps::Vector{Int}
    cofs::Vector{T}
end

##  Rationals share their exponent vectors, and the small integers are made
##  once: no function changes the vectors of a Cyc in place.
const NOEXPS = Int[]
const EXPS0 = [0]
const SMALLINTS = 1024
const SMALLCYCS = [k == 0 ? Cyc(1, NOEXPS, Int[]) : Cyc(1, EXPS0, [k]) for k in -SMALLINTS:SMALLINTS]

Cyc(x::Rat) = iszero(x) ? Cyc(1, NOEXPS, typeof(x)[]) : Cyc(1, EXPS0, [x])
Cyc(x::Int) = abs(x) <= SMALLINTS ? SMALLCYCS[x+SMALLINTS+1] : Cyc(1, EXPS0, [x])
Cyc{T}(x::Rat) where T = Cyc(T(x))
Cyc{T}(x::Cyc) where T = Cyc(x.n, x.exps, T.(x.cofs))
Cyc{T}(x::Cyc{T}) where T = x

"""
    conductor(x::Cyc)

The smallest `n` such that `x` lies in ``\\mathbb{Q}(E(n))``; `1` for a
rational.  It is never `2 mod 4`.

# Examples
```jldoctest
julia> using OrbitAl.cyclotomics

julia> conductor(E(6)), conductor(E(8) + E(8)^3), conductor(E(4)^2)
(3, 8, 1)
```
"""
conductor(x::Cyc) = x.n

zero(::Type{Cyc{T}}) where T = Cyc(zero(T))
one(::Type{Cyc{T}}) where T = Cyc(one(T))
zero(x::Cyc) = zero(typeof(x))
one(x::Cyc) = one(typeof(x))
iszero(x::Cyc) = isempty(x.exps)
isone(x::Cyc) = x.n == 1 && x.cofs == [1]

==(x::Cyc, y::Cyc) = x.n == y.n && x.exps == y.exps && x.cofs == y.cofs
##  consistent with `==`, also across promotion: a rational hashes as the
##  plain number, so that Cyc(2) and 2 are the same key in a Dict
function hash(x::Cyc, h::UInt)
    x.n == 1 && return hash(iszero(x) ? 0 : x.cofs[1], h)
    return hash(x.cofs, hash(x.exps, hash(x.n, h)))
end

Base.promote_rule(::Type{Cyc{S}}, ::Type{Cyc{T}}) where {S, T} = Cyc{promote_type(S, T)}
Base.promote_rule(::Type{Cyc{S}}, ::Type{T}) where {S, T <: Rat} = Cyc{promote_type(S, T)}
Base.convert(::Type{Cyc{T}}, x::Rat) where T = Cyc(T(x))
Base.convert(::Type{Cyc{T}}, x::Cyc) where T = Cyc{T}(x)

"""
    isrational(x)

Whether the cyclotomic `x` is rational, that is, has conductor 1.  Then
`Rational(x)` and, if the denominator is 1, `Integer(x)` give it as a plain
number, and so do `Int(x)`, `BigInt(x)`, `Rational{BigInt}(x)` and the
other `Integer` and `Rational` types.  For an `x` that is not rational, or
not integral, these raise an `InexactError`, as `Int(2.5)` does.

GAP returns such values as rationals; here they stay `Cyc`s of conductor 1,
which compare and hash as the plain number, so that every operation on
`Cyc`s returns a `Cyc`.

# Examples
```jldoctest
julia> using OrbitAl.cyclotomics

julia> x = E(4)^2
-1

julia> isrational(x), isrational(E(4)), isrational(3)
(true, false, true)

julia> Integer(x), Rational(ER(9) / 2)
(-1, 3//2)

julia> Int(E(4))
ERROR: InexactError: Int64(E(4))
[...]
```
"""
isrational(x::Cyc) = x.n == 1
isrational(::Rat) = true

##  the value of a rational x
ratvalue(x::Cyc) = iszero(x) ? zero(eltype(x.cofs)) : x.cofs[1]

function (::Type{T})(x::Cyc) where T <: Integer
    isrational(x) || throw(InexactError(nameof(T), T, x))
    return T(ratvalue(x))
end

function (::Type{T})(x::Cyc) where T <: Rational
    isrational(x) || throw(InexactError(nameof(T), T, x))
    return T(ratvalue(x))
end

#############################################################################
##
##  Arithmetic of exponents.
##
##  the prime powers q = p^k exactly dividing n, 2 first
function primePowers(n)
    pq = Tuple{Int, Int}[]
    p = 2
    while n > 1
        if n % p == 0
            q = 1
            while n % p == 0; q *= p; n ÷= p; end
            push!(pq, (p, q))
        end
        p += 1
    end
    return pq
end

##  the primes of n, with their p-parts q and w = (n/q)^-1 mod q, which turns
##  k mod q into the CRT coordinate b; remembered
const PQW = Dict{Int, Vector{NTuple{3, Int}}}()
pqw(n) = get!(() -> [(p, q, invmod(n ÷ q, q)) for (p, q) in primePowers(n)], PQW, n)

##  is the position E(n)^k dead for the prime p with p-part q?
function isdead(k, p, q, w)
    b = mod(k * w, q)
    p == 2 && return b >= q ÷ 2
    h = (q ÷ p - 1) ÷ 2
    return b <= h || b >= q - h
end

##  the parent of the position k, dead for p: E(n)^k = -sum of these roots
parent(n, k, p) = (mod(k + j * (n ÷ p), n) for j in 1:p-1)

"""
    zumbroichBase(n)

The exponents `i` in `0:n-1` for which `E(n)^i` is in the Zumbroich basis
of ``\\mathbb{Q}(E(n))``, the active positions of the linear Union-Find that
writes a cyclotomic in this basis: those such that, for each prime `p` dividing `n`,
with `q` the `p`-part of `n` and ``i = aq + b(n/q)``, `b` mod `q` is not in
``[q/2 .. q-1]`` if `p = 2`, and not in ``[-(q/p-1)/2 .. (q/p-1)/2]`` if
`p` is odd.  There are ``\\varphi(n)`` of them, as in GAP's
`ZumbroichBase(n, 1)`.

# Examples
```jldoctest
julia> using OrbitAl.cyclotomics

julia> zumbroichBase(20)
8-element Vector{Int64}:
  1
  4
  8
  9
 12
 13
 16
 17

julia> length(zumbroichBase(45))
24
```
"""
function zumbroichBase(n)
    ts = pqw(n)
    return [k for k in 0:n-1 if !any(isdead(k, p, q, w) for (p, q, w) in ts)]
end

##  the coefficient arithmetic, where an Int must not wrap (a Rational{Int}
##  checks by itself, a BigInt cannot overflow)
add(a::T, b::T) where T <: Integer = Base.checked_add(a, b)
sub(a::T, b::T) where T <: Integer = Base.checked_sub(a, b)
mul(a::T, b::T) where T <: Integer = Base.checked_mul(a, b)
add(a, b) = a + b
sub(a, b) = a - b
mul(a, b) = a * b

#############################################################################
##
##  find: write a sum of terms c E(n)^k, any k, in the Zumbroich basis.
##
##  `find` on the root E(n)^k, as (sign, active positions): with the parent
##  steps for all its dead primes p_1, ..., p_r at once, E(n)^k is (-1)^r
##  times the sum of E(n)^(k + j_1 n/p_1 + ... + j_r n/p_r), 1 <= j_i < p_i.
##  The fully compressed path, remembered in a table per n (found(n)), so
##  that a sum or product looks up its field once.
const FOUND = Dict{Int, Vector{Tuple{Bool, Vector{Int}}}}()
const NOTYET = (true, Int[])            # no root finds to the empty sum
found(n) = get!(() -> fill(NOTYET, n), FOUND, n)
function findroot(tbl, n, k)
    r = tbl[k+1]
    isempty(r[2]) || return r
    exps, pos = [k], true
    for (p, q, w) in pqw(n)
        isdead(k, p, q, w) || continue
        exps = [l for e in exps for l in parent(n, e, p)]
        pos = !pos
    end
    return tbl[k+1] = (pos, sort!(exps))
end
findroot(n, k) = findroot(found(n), n, k)

##  `find` on the dense vector acc over the positions 0:n-1, in place: prime
##  by prime, each dead position is replaced by its parent, whose positions
##  are active for p and so are not visited again
function find!(acc, n)
    for (p, q, w) in pqw(n)
        for k in 0:n-1
            c = acc[k+1]
            (iszero(c) || !isdead(k, p, q, w)) && continue
            acc[k+1] = zero(c)
            for l in parent(n, k, p)
                acc[l+1] = sub(acc[l+1], c)
            end
        end
    end
    return acc
end

##  the dense vector of the sum of the terms (k, c), not yet found: add them
##  up first, then find, so that each dead position is replaced once
function dense(::Type{T}, n, terms) where T
    acc = zeros(T, n)
    for (k, c) in terms
        acc[k+1] = add(acc[k+1], c)
    end
    return acc
end

##  the sum of the terms (k, c), at most len of them (a hint), found and in
##  its smallest field.  Many terms: on a dense vector; few: root by root.
function cyclotomic(::Type{T}, n, terms, len) where T
    4len >= n && return fromdense!(dense(T, n, terms), n)
    tbl, ts = found(n), Tuple{Int, T}[]
    for (k, c) in terms
        addroot!(ts, tbl, n, k, c)
    end
    return lower(n, compact!(ts)...)
end

##  the nonzero entries of the dense vector acc, found, in the smallest field
function fromdense!(acc, n)
    find!(acc, n)
    es = Vector{Int}(undef, count(!iszero, acc))
    cs = Vector{eltype(acc)}(undef, length(es))
    j = 0
    for i in 1:n
        iszero(acc[i]) && continue
        j += 1; es[j] = i - 1; cs[j] = acc[i]
    end
    return lower(n, es, cs)
end

##  push the terms of c E(n)^k, found, to the term list ts
function addroot!(ts, tbl, n, k, c)
    pos, ls = findroot(tbl, n, k)
    d = pos ? c : sub(zero(c), c)
    for l in ls
        push!(ts, (l, d))
    end
end

##  sort the term list by exponent, add the coefficients of equal exponents,
##  drop zeros: the sorted exponents and coefficients
function compact!(ts::Vector{Tuple{Int, T}}) where T
    sort!(ts; by = first)
    es, cs = Vector{Int}(undef, length(ts)), Vector{T}(undef, length(ts))
    k = 0
    for (e, c) in ts
        if k > 0 && es[k] == e
            cs[k] = add(cs[k], c)
        else
            k > 0 && iszero(cs[k]) && (k -= 1)
            k += 1; es[k] = e; cs[k] = c
        end
    end
    k > 0 && iszero(cs[k]) && (k -= 1)
    return resize!(es, k), resize!(cs, k)
end


##  the sum of two sorted term lists, by a linear merge, without zeros
function merge2(::Type{T}, xe, xc, ye, yc) where T
    es = Vector{Int}(undef, length(xe) + length(ye))
    cs = Vector{T}(undef, length(es))
    i = j = k = 0
    while i < length(xe) || j < length(ye)
        if j == length(ye) || (i < length(xe) && xe[i+1] < ye[j+1])
            i += 1; e, c = xe[i], T(xc[i])
        elseif i == length(xe) || ye[j+1] < xe[i+1]
            j += 1; e, c = ye[j], T(yc[j])
        else
            i += 1; j += 1; e, c = xe[i], add(T(xc[i]), T(yc[j]))
            iszero(c) && continue
        end
        k += 1; es[k] = e; cs[k] = c
    end
    return resize!(es, k), resize!(cs, k)
end

##  the cyclotomic sum c E(n)^e over the sorted basis exponents e and nonzero
##  coefficients c, in its smallest field
function lower(n, exps, cofs)
    # all exponents divisible by g: E(n)^(g i) = E(n/g)^i.  This is the only
    # way out for a prime whose square divides n, and for 2.
    g = foldl(gcd, exps; init = n)
    if g > 1
        exps, n = exps .÷ g, n ÷ g
    end

    # an odd prime p with p^2 not dividing n: if the terms are parents of
    # dead roots, with constant coefficients, collapse them to those roots
    for (p, q, _) in pqw(n)
        p > 2 && q == p && length(exps) % (p - 1) == 0 || continue
        c = collapse(n, p, exps, cofs)
        isnothing(c) && continue
        (exps, cofs), n = c, n ÷ p
    end
    return Cyc(n, exps, cofs)
end

##  `collapse` runs a parent step backwards.  For p with p^2 not dividing n, a
##  position i = 0 mod p is dead for p (b = 0), with parent the class
##  {i + j m : j = 1..p-1}, m = n/p, of active positions.  The class of an
##  active position e is its residue r mod m, and its dead root is
##  i = r + m s0, s0 = -r m^-1 mod p.  If the terms are whole classes with
##  constant coefficients c, each class is replaced by -c E(n)^i =
##  -c E(m)^(i/p).  Each class is checked at its smallest member, by binary
##  search.  Nothing if the terms are not whole classes.
function collapse(n, p, exps, cofs)
    m = n ÷ p
    u = invmod(m, p)
    k = 0                                               # first check, then build
    for (i, e) in enumerate(exps)
        r, c = mod(e, m), cofs[i]
        s0 = mod(-r * u, p)
        e == (s0 == 0 ? r + m : r) || continue          # not the smallest member
        for s in 0:p-1
            (s == s0 || r + m * s == e) && continue
            j = searchsortedfirst(exps, r + m * s)
            j <= length(exps) && exps[j] == r + m * s && cofs[j] == c || return nothing
        end
        k += 1
    end
    k * (p - 1) == length(exps) || return nothing
    es, cs = Vector{Int}(undef, k), similar(cofs, k)
    k = 0
    for (i, e) in enumerate(exps)
        r, c = mod(e, m), cofs[i]
        s0 = mod(-r * u, p)
        e == (s0 == 0 ? r + m : r) || continue
        k += 1
        es[k], cs[k] = (r + m * s0) ÷ p, sub(zero(c), c)
    end
    perm = sortperm(es)
    return es[perm], cs[perm]
end

#############################################################################
##
##  Field operations.
##
"""
    E(n)

The primitive `n`-th root of unity ``e^{2\\pi i/n}``, in the Zumbroich
basis, where it need not be a single term.

# Examples
```jldoctest
julia> using OrbitAl.cyclotomics

julia> E(5)
E(5)

julia> E(9)
-E(9)^4-E(9)^7

julia> E(6)
-E(3)^2

julia> E(5) + E(5)^2 + E(5)^3 + E(5)^4
-1
```
"""
function E(n::Int)
    n >= 1 || throw(ArgumentError("E(n) needs n >= 1"))
    return cyclotomic(Int, n, ((mod(1, n), 1),), 1)
end

function +(x::Cyc, y::Cyc)
    T = promote_type(eltype(x.cofs), eltype(y.cofs))
    x.n == y.n && return lower(x.n, merge2(T, x.exps, x.cofs, y.exps, y.cofs)...)
    n = lcm(x.n, y.n)
    fx, fy = n ÷ x.n, n ÷ y.n
    if 4 * (length(x.exps) + length(y.exps)) >= n
        acc = zeros(T, n)
        for (e, c) in zip(x.exps, x.cofs); acc[e*fx+1] = add(acc[e*fx+1], T(c)); end
        for (e, c) in zip(y.exps, y.cofs); acc[e*fy+1] = add(acc[e*fy+1], T(c)); end
        return fromdense!(acc, n)
    end
    tbl, ts = found(n), Tuple{Int, T}[]
    for (e, c) in zip(x.exps, x.cofs); addroot!(ts, tbl, n, e * fx, T(c)); end
    for (e, c) in zip(y.exps, y.cofs); addroot!(ts, tbl, n, e * fy, T(c)); end
    return lower(n, compact!(ts)...)
end

-(x::Cyc) = Cyc(x.n, x.exps, [sub(zero(c), c) for c in x.cofs])
-(x::Cyc, y::Cyc) = x + (-y)

function *(x::Cyc, y::Cyc)
    T = promote_type(eltype(x.cofs), eltype(y.cofs))
    (x.n == 1 || y.n == 1) && return scale(x.n == 1 ? x : y, x.n == 1 ? y : x)
    n = lcm(x.n, y.n)
    fx, fy = n ÷ x.n, n ÷ y.n
    if 4 * length(x.exps) * length(y.exps) >= n
        acc = zeros(T, n)
        for (e, c) in zip(x.exps, x.cofs), (f, d) in zip(y.exps, y.cofs)
            k = mod(e * fx + f * fy, n)
            acc[k+1] = add(acc[k+1], mul(T(c), T(d)))
        end
        return fromdense!(acc, n)
    end
    tbl, ts = found(n), Tuple{Int, T}[]
    for (e, c) in zip(x.exps, x.cofs), (f, d) in zip(y.exps, y.cofs)
        addroot!(ts, tbl, n, mod(e * fx + f * fy, n), mul(T(c), T(d)))
    end
    return lower(n, compact!(ts)...)
end

##  r x for a rational r = Cyc(1, ...)
function scale(r::Cyc, x::Cyc)
    iszero(r) && return zero(promote_type(typeof(r), typeof(x)))
    c = r.cofs[1]
    T = promote_type(typeof(c), eltype(x.cofs))
    return Cyc(x.n, x.exps, [mul(T(c), T(d)) for d in x.cofs])
end

"""
    galois(x, k)

The image of `x` under the Galois automorphism ``E(n) \\mapsto E(n)^k`` of
``\\mathbb{Q}(E(n))``, for `k` coprime to the conductor `n`: it permutes the
roots, then a change of basis.

For other `k`, as GAP's `GaloisCyc`, it maps each root ``E(n)^i`` of the
basis representation of `x` to ``E(n)^{ik}``.  That is not a map of the
field: `galois(E(9) + E(9)^2, 3)` is `-2*E(3)+E(3)^2`, not
`galois(E(9), 3) + galois(E(9)^2, 3) = -1`.

# Examples
```jldoctest
julia> using OrbitAl.cyclotomics

julia> galois(E(7) + E(7)^2 + E(7)^4, 3)
E(7)^3+E(7)^5+E(7)^6

julia> conj(E(4)) == -E(4)
true
```
"""
function galois(x::Cyc, k::Int)
    x.n == 1 && return x
    terms = ((mod(e * k, x.n), c) for (e, c) in zip(x.exps, x.cofs))
    return cyclotomic(eltype(x.cofs), x.n, terms, length(x.exps))
end

conj(x::Cyc) = galois(x, -1)

"""
    galoisOrbit(x, n)

The distinct Galois conjugates of the cyclotomic `x`, or of the vector `x` of
cyclotomics (acting on all entries at once), `x` first: its orbit under the
Galois group of ``\\mathbb{Q}(E(n))``, by `orbitl` with generators of the
units mod `n`, acting by [`galois`](@ref).  `n` must be a multiple of the
conductor of each entry; by default, the conductor of `x`, or the lcm of
those of its entries.

# Examples
```jldoctest
julia> using OrbitAl.cyclotomics

julia> galoisOrbit(E(5))
4-element Vector{Cyc{Int64}}:
   E(5)
 E(5)^2
 E(5)^4
 E(5)^3

julia> galoisOrbit([E(3), Cyc(1)])
2-element Vector{Vector{Cyc{Int64}}}:
 [E(3), 1]
 [E(3)^2, 1]
```
"""
galoisOrbit(x::Cyc, n = x.n) = orbitl(unitGens(n), x, galois)
galoisOrbit(x::AbstractVector{<:Cyc}, n = lcm(conductor.(x))) =
    orbitl(unitGens(n), x, (v, j) -> galois.(v, j))

"""
    inv(x::Cyc)

The inverse of `x`: the product `prd` of the distinct Galois conjugates of
`x` other than `x`, over the rational `x * prd`.  The conjugates are the
orbit of `x` under the Galois group, by `orbitl` with generators of the unit
group mod the conductor.  The norm of a small
cyclotomic integer can overflow `Int64`, so the result has coefficients in
`Rational{BigInt}`; it is computed over `Rational{Int}` first, and over
`Rational{BigInt}` only if that overflows.

# Examples
```jldoctest
julia> using OrbitAl.cyclotomics

julia> inv(E(5) + 2)
-8/11*E(5)-4/11*E(5)^2-6/11*E(5)^3-5/11*E(5)^4

julia> inv(E(7) + E(7)^2 + E(7)^4)
1/2*E(7)^3+1/2*E(7)^5+1/2*E(7)^6
```
"""
function inv(x::Cyc)
    iszero(x) && throw(DivideError())
    x.n == 1 && return Cyc(1 // x.cofs[1])
    if !(eltype(x.cofs) <: Union{BigInt, Rational{BigInt}})
        try
            return Cyc{Rational{BigInt}}(invconj(Cyc{Rational{Int}}(x)))
        catch e
            e isa OverflowError || rethrow()
        end
    end
    return invconj(Cyc{Rational{BigInt}}(x))       # the norm grows fast
end

function invconj(x::Cyc)
    others = galoisOrbit(x)[2:end]                  # the conjugates, x first
    prd = foldl(*, others; init = one(x))
    nrm = x * prd                                   # the norm of x over Q
    nrm.n == 1 || error("not rational: $nrm")
    return scale(Cyc(1 // nrm.cofs[1]), prd)
end

##  the smallest primitive root mod the prime p: g with g^((p-1)/r) != 1 for
##  each prime r dividing p - 1
primitiveRoot(p) =
    first(g for g in 2:p if all(powermod(g, (p - 1) ÷ r, p) != 1 for (r, _) in primePowers(p - 1)))

##  generators of the unit group (Z/n)^*, the Galois group of Q(E(n)): for
##  each prime power q exactly dividing n, generators of (Z/q)^*, lifted to
##  units = 1 mod n/q: a primitive root for odd q (one mod p that stays
##  primitive mod p^2), -1 for q = 4, and -1 and 5 for q = 8, 16, ...
function unitGens(n)
    gens = Int[]
    for (p, q) in primePowers(n)
        lift(g) = mod(1 + (n ÷ q) * mod((g - 1) * invmod(n ÷ q, q), q), n)
        if p == 2
            q >= 4 && push!(gens, lift(q - 1))
            q >= 8 && push!(gens, lift(5))
        else
            g = primitiveRoot(p)
            q > p && powermod(g, p - 1, p^2) == 1 && (g += p)
            push!(gens, lift(g))
        end
    end
    return gens
end

/(x::Cyc, y::Cyc) = x * inv(y)
//(x::Cyc, y::Cyc) = x * inv(y)

function ^(x::Cyc, k::Integer)
    k < 0 && return inv(x)^(-k)
    return Base.power_by_squaring(x, k)
end

"""
    EB(n)

The ATLAS irrationality ``b_n = \\frac12 \\sum_{j=1}^{n-1} E(n)^{j^2}``, for an
odd positive integer `n`, as GAP's `EB`.  Since ``j`` and ``n-j`` have the
same square, ``b_n = \\sum_{k=1}^{(n-1)/2} E(n)^{k^2}``, a cyclotomic integer.
The Gauss sum ``2b_n + 1`` is ``\\sqrt{n}`` if ``n \\equiv 1 \\bmod 4``, and
``i\\sqrt{n}`` if ``n \\equiv 3 \\bmod 4``, so for a prime `n` ``b_n`` is
``(-1 + \\sqrt{n})/2`` or ``(-1 + i\\sqrt{n})/2``.  (Conway et al., ATLAS of
Finite Groups, Chapter 7, Section 10.)

# Examples
```jldoctest
julia> using OrbitAl.cyclotomics

julia> EB(5)
E(5)+E(5)^4

julia> EB(7)
E(7)+E(7)^2+E(7)^4

julia> EB(9), EB(1)
(1, 0)

julia> 2 * EB(13) + 1 == ER(13)
true
```
"""
EB(n::Integer) = atlas(:EB, n, 2)

##  the ATLAS irrationality (1/k) sum_{j=1}^{n-1} E(n)^(j^k), for n = 1 mod k,
##  as GAP's Atlas1: an error unless it is a cyclotomic integer, which in the
##  integral Zumbroich basis means k divides every coefficient
function atlas(name, n::Integer, k::Int)
    n >= 1 && mod(n, k) == 1 ||
        throw(ArgumentError("$name(n) needs n >= 1 with n = 1 mod $k, not $n"))
    n == 1 && return Cyc(0)
    x = cyclotomic(Int, n, ((powermod(j, k, n), 1) for j in 1:n-1), n)
    all(c -> mod(c, k) == 0, x.cofs) ||
        throw(ArgumentError("$name($n): the sum divided by $k is not a cyclotomic integer"))
    return Cyc(x.n, x.exps, x.cofs .÷ k)
end

"""
    EC(n), ED(n), EE(n), EF(n), EG(n), EH(n)

The ATLAS irrationalities ``c_n, d_n, \\dots, h_n``: for ``k = 3, 4, \\dots, 8``
and ``n \\equiv 1 \\bmod k``,
```math
\\frac1k \\sum_{j=1}^{n-1} E(n)^{j^k},
```
as GAP's `EC`, ..., `EH`.  For a prime `n`, the map ``j \\mapsto j^k`` is
`k` to 1 on the units mod `n`, so this is the sum of the ``E(n)^r`` over the
`k`-th power residues `r`, a period of ``E(n)``, fixed by the Galois
automorphisms of order dividing `k`.  For other `n` it need not be a
cyclotomic integer, and then, as in GAP, it is an error.
(Conway et al., ATLAS of Finite Groups, Chapter 7, Section 10.)
[`EB`](@ref OrbitAl.cyclotomics.EB) is the case ``k = 2``.

# Examples
```jldoctest
julia> using OrbitAl.cyclotomics

julia> EC(7), ED(13), EE(11)
(E(7)+E(7)^6, E(13)+E(13)^3+E(13)^9, E(11)+E(11)^10)

julia> EF(7), EG(29), EH(17)
(E(7), E(29)+E(29)^12+E(29)^17+E(29)^28, E(17)+E(17)^16)

julia> EC(13) + galois(EC(13), 2) + galois(EC(13), 4) == -1
true

julia> EC(4)
ERROR: ArgumentError: EC(4): the sum divided by 3 is not a cyclotomic integer
[...]
```
"""
EC(n::Integer) = atlas(:EC, n, 3)
@doc (@doc EC) ED(n::Integer) = atlas(:ED, n, 4)
@doc (@doc EC) EE(n::Integer) = atlas(:EE, n, 5)
@doc (@doc EC) EF(n::Integer) = atlas(:EF, n, 6)
@doc (@doc EC) EG(n::Integer) = atlas(:EG, n, 7)
@doc (@doc EC) EH(n::Integer) = atlas(:EH, n, 8)

"""
    ER(n)

The square root ``\\sqrt{n}`` of the rational `n`, as GAP's `ER`: the
positive root for ``n > 0``, and `E(4)` times the positive root of `-n` for
``n < 0``.  For a squarefree integer `n`, its conductor is ``|n|`` if
``n \\equiv 1 \\bmod 4`` (so ``\\sqrt{-7}`` lies in ``\\mathbb{Q}(E(7))``), and
``4|n|`` otherwise.

With ``n = s^2 m``, ``m`` squarefree, ``\\sqrt{n} = s \\sqrt{m}``, and
``\\sqrt{2} = E(8) - E(8)^3``.  For an odd `m` the Gauss sum
``g = \\sum_{j=0}^{m-1} E(m)^{j^2}``, which is `2 * EB(m) + 1` (see
[`EB`](@ref OrbitAl.cyclotomics.EB)), is ``\\sqrt{m}`` if ``m \\equiv 1 \\bmod
4``, and ``i\\sqrt{m}`` if ``m \\equiv 3 \\bmod 4``.

# Examples
```jldoctest
julia> using OrbitAl.cyclotomics

julia> ER(5)
E(5)-E(5)^2-E(5)^3+E(5)^4

julia> ER(-3)
E(3)-E(3)^2

julia> ER(2), ER(12)
(E(8)-E(8)^3, -2*E(12)^7+2*E(12)^11)

julia> ER(7)^2, ER(1//8)^2
(7, 1/8)
```
"""
function ER(n::Integer)
    n == 0 && return Cyc(0)
    root = n < 0 ? E(4) : Cyc(1)
    s, m = 1, 1                                    # |n| = s^2 m, m squarefree
    for (p, q) in primePowers(abs(n))
        k = 0                                      # q = p^k
        while q > 1; q ÷= p; k += 1; end
        s *= p^(k ÷ 2)
        isodd(k) && (m *= p)
    end
    if iseven(m)                                   # sqrt(2) = E(8) - E(8)^3
        root *= E(8) - E(8)^3
        m ÷= 2
    end
    if m > 1                                       # the Gauss sum, odd m
        g = 2 * EB(m) + 1
        root *= mod(m, 4) == 1 ? g : -E(4) * g
    end
    return Cyc(s) * root
end

ER(n::Rational) = ER(numerator(n) * denominator(n)) / denominator(n)

"""
    EI(n)

The square root ``\\sqrt{-n}`` of `-n`, for a rational `n`, as GAP's `EI`:
``E(4) \\sqrt{n}``, which is ``i\\sqrt{n}`` for ``n > 0``.  So
`EI(n) == ER(-n)` for ``n > 0``, while `EI(-n)` is ``-\\sqrt{n}``, not
`ER(n)`.

# Examples
```jldoctest
julia> using OrbitAl.cyclotomics

julia> EI(3)
E(3)-E(3)^2

julia> EI(1) == E(4), EI(7)^2
(true, -7)

julia> EI(-5) == -ER(5)
true
```
"""
EI(n::Rat) = E(4) * ER(n)

"""
    starCyc(x)

The other Galois conjugate of `x` if `x` is an irrationality in a quadratic
field, `nothing` otherwise, as GAP's `StarCyc` (where it is `fail`).  A
character table display writes it as `*A` for an irrationality named `A`.

# Examples
```jldoctest
julia> using OrbitAl.cyclotomics

julia> starCyc(EB(5))
E(5)^2+E(5)^3

julia> starCyc(E(5)) === nothing
true
```
"""
function starCyc(x::Cyc)
    x.n == 1 && return nothing
    orb = galoisOrbit(x)
    return length(orb) == 2 ? orb[2] : nothing
end

"""
    quadratic(x)

For a cyclotomic integer `x` in a quadratic field, as GAP's `Quadratic`: a
named tuple `(a, b, root, d, atlas, display)` with
``x = (a + b \\sqrt{root}) / d``, `root` squarefree and `d` 1 or 2, where
`sqrt(root)` is `ER(root)`; `atlas` writes `x` with the ATLAS
irrationalities ``b_n``, ``i_n``, ``r_n`` (the shorter form if there are
two) and `display` as GAP input.  `nothing` if `x` is not a cyclotomic
integer in a quadratic field.

Found from the trace ``t = x + x^*`` and ``(x - x^*)^2 = f^2 n``, with `n`
squarefree: ``x = (t ± f \\sqrt n)/2``.  Unlike GAP's, `atlas` never
contains `+-`.

# Examples
```jldoctest
julia> using OrbitAl.cyclotomics

julia> quadratic(EB(5))
(a = -1, b = 1, root = 5, d = 2, atlas = "b5", display = "(-1+Sqrt(5))/2")

julia> quadratic(E(7) + E(7)^2 + E(7)^4).display
"(-1+Sqrt(-7))/2"

julia> quadratic(2 * E(4)).atlas, quadratic(1 + 3 * ER(5)).atlas, quadratic(-2 + 2 * ER(5)).atlas
("2i", "1+3r5", "4b5")

julia> quadratic(E(5)) === nothing
true
```
"""
function quadratic(x::Cyc)
    all(c -> isinteger(c), x.cofs) || return nothing
    if x.n == 1
        a = Int(Integer(x))
        return (a = a, b = 0, root = 1, d = 1, atlas = string(a), display = string(a))
    end
    y = starCyc(x)
    y === nothing && return nothing
    t = Int(Integer(x + y))
    s = x - y
    D = Int(Integer(s * s))                       # f^2 n, n squarefree
    f, n = 1, sign(D)
    for (p, q) in primePowers(abs(D))
        k = 0
        while q > 1; q ÷= p; k += 1; end
        f *= p^(k ÷ 2)
        isodd(k) && (n *= p)
    end
    b = 2 * x == t + f * ER(n) ? f : -f
    a, d = t, 2
    if iseven(t) && iseven(b)
        a, b, d = t ÷ 2, b ÷ 2, 1
    end
    sq = string(abs(n))
    if d == 2                                     # n = 1 mod 4: only b_n
        c = (a + b) ÷ 2
        atlas = (c == 0 ? "" : string(c)) *
                (b == 1 ? (c == 0 ? "" : "+") : b == -1 ? "-" : (c != 0 && b > 0 ? "+" : "") * string(b)) *
                "b" * sq
    else
        atlas = (a == 0 ? "" : string(a)) * (a != 0 && b > 0 ? "+" : "") *
                (b == 1 ? "" : b == -1 ? "-" : string(b)) *
                (n > 0 ? "r" * sq : n == -1 ? "i" : "i" * sq)
        if mod(n - 1, 4) == 0                    # also a + b + 2b b_n
            atlas2 = (a == -b ? "" : string(a + b) * (b > 0 ? "+" : "")) * string(2b) * "b" * sq
            length(atlas2) < length(atlas) && (atlas = atlas2)
        end
    end
    display = (a == 0 ? "" : string(a)) *
              (b == 1 ? (a == 0 ? "" : "+") : b == -1 ? "-" : (a != 0 && b > 0 ? "+" : "") * string(b) * "*") *
              "Sqrt($n)"
    d == 2 && (display = (a == 0 ? display : "(" * display * ")") * "/2")
    return (a = a, b = b, root = n, d = d, atlas = atlas, display = display)
end

"""
    coefficients(x, n)

The coefficients of `x` on the Zumbroich basis of ``\\mathbb{Q}(E(n))``, as a
dense vector over the `n` exponents `0:n-1`, zero off the basis; `n` must be
a multiple of the conductor.  This is GAP's `CoeffsCyc(x, n)`.

# Examples
```jldoctest
julia> using OrbitAl.cyclotomics

julia> coefficients(E(4), 8)
8-element Vector{Int64}:
 0
 0
 1
 0
 0
 0
 0
 0

julia> coefficients(Cyc(1), 3)
3-element Vector{Int64}:
  0
 -1
 -1
```
"""
function coefficients(x::Cyc, n::Int)
    n % x.n == 0 || throw(ArgumentError("$(x.n) does not divide $n"))
    f = n ÷ x.n
    return find!(dense(eltype(x.cofs), n, ((e * f, c) for (e, c) in zip(x.exps, x.cofs))), n)
end

##  as GAP prints it
cf(c::Rational) = isone(denominator(c)) ? string(numerator(c)) : string(numerator(c), "/", denominator(c))
cf(c) = string(c)

function show(io::IO, x::Cyc)
    iszero(x) && return print(io, "0")
    x.n == 1 && return print(io, cf(x.cofs[1]))
    for (i, (e, c)) in enumerate(zip(x.exps, x.cofs))
        root = e == 0 ? "" : e == 1 ? "E($(x.n))" : "E($(x.n))^$e"
        s = isempty(root) ? cf(c) : isone(c) ? root : c == -1 ? "-" * root : cf(c) * "*" * root
        i > 1 && !startswith(s, "-") && print(io, "+")
        print(io, s)
    end
end

end # module
