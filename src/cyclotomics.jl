#############################################################################
##
#A  cyclotomics.jl                                                    OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Cyclotomic numbers in the Zumbroich basis, after GAP's src/cyclotom.c
#C  (Martin Schönert) and lib/fldabnum.gi (ZumbroichBase)
##
##  A cyclotomic is a Q-linear combination of roots of unity E(n)^i.  The
##  roots E(n)^i, 0 <= i < n, span Q(E(n)), of dimension phi(n), so they are
##  dependent.  The Zumbroich basis takes the E(n)^i such that for every
##  prime p | n, with q the p-part of n, the residue b of i in
##
##      i = a q + b (n/q),   a mod n/q,  b mod q        (CRT, gcd(q, n/q) = 1)
##
##  is NOT in the "bad" set
##
##      B_2 = [q/2 .. q-1],         p = 2,
##      B_p = [-(q/p-1)/2 .. (q/p-1)/2]  mod q,   p odd.
##
##  These are phi(n) roots, an integral basis, and the bad roots can be
##  rewritten into good ones without polynomial arithmetic, by
##
##      E(n)^k = -E(n)^(k + n/2)                                (p = 2)
##      E(n)^k = -sum_{j=1}^{p-1} E(n)^(k + j n/p)             (p odd)
##
##  `toBase!`, one prime after the other, 2 first (the terms these create are
##  good for p, and good for the earlier primes too).  A cyclotomic is then
##  kept in the smallest field Q(E(n)) that contains it, `reduce!`, so its
##  representation (n, exponents, coefficients) is unique and `==` is
##  structural.  The conductor n is never 2 mod 4.
##
##  Reference: M. Zumbroich, Grundlagen der Kreisteilungskörper und deren
##  Implementation in CAS, Diplomarbeit, RWTH Aachen, 1989.
##
module cyclotomics

export Cyc, E, ER, EI, EB, EC, ED, EE, EF, EG, EH, conductor, isrational, galois, zumbroichBase, coefficients

import Base: +, -, *, /, //, ^, ==, inv, zero, one, iszero, isone, conj, hash, show

##  the rational numbers, as coefficients: GAP's IsRat
const Rat = Union{Integer, Rational}

"""
    Cyc{T}

A cyclotomic number with coefficients of type `T`, an `Integer` or a
`Rational` type: its conductor `n`, the smallest `n` with the number in
``\\mathbb{Q}(E(n))``, and its coefficients on the Zumbroich basis of that
field, as the sorted exponents `exps` of the roots ``E(n)^i`` and the nonzero
coefficients `cofs`.  This form is unique, so `==` compares the fields.
A rational is the case `n = 1`, and `Cyc(x)` makes one.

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

Cyc(x::Rat) = iszero(x) ? Cyc(1, Int[], typeof(x)[]) : Cyc(1, [0], [x])
Cyc{T}(x::Rat) where T = Cyc(T(x))
Cyc{T}(x::Cyc) where T = Cyc(x.n, x.exps, T.(x.cofs))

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

##  is E(n)^k not in the basis because of the prime p with p-part q?
##  w = (n/q)^-1 mod q turns k mod q into the CRT coordinate b
function isbad(k, p, q, w)
    b = mod(k * w, q)
    p == 2 && return b >= q ÷ 2
    h = (q ÷ p - 1) ÷ 2
    return b <= h || b >= q - h
end

"""
    zumbroichBase(n)

The exponents `i` in `0:n-1` for which `E(n)^i` is in the Zumbroich basis
of ``\\mathbb{Q}(E(n))``: those such that, for each prime `p` dividing `n`,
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
    pqw = [(p, q, invmod(n ÷ q, q)) for (p, q) in primePowers(n)]
    return [k for k in 0:n-1 if !any(isbad(k, p, q, w) for (p, q, w) in pqw)]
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
##  The dense buffer res[k+1] holds the coefficient of E(n)^k, for 0 <= k < n.
##
##  rewrite the roots that are not in the basis, prime by prime
function toBase!(res, n)
    for (p, q) in primePowers(n)
        w = invmod(n ÷ q, q)
        for k in 0:n-1
            c = res[k+1]
            (iszero(c) || !isbad(k, p, q, w)) && continue
            res[k+1] = zero(c)
            for j in 1:(p == 2 ? 1 : p - 1)        # E(n)^k = -sum E(n)^(k+jn/p)
                l = mod(k + j * (n ÷ p), n)
                res[l+1] = sub(res[l+1], c)
            end
        end
    end
    return res
end

##  the cyclotomic in res, in the basis of Q(E(n)), in its smallest field
function reduce!(res, n)
    T = eltype(res)
    nz = [k for k in 0:n-1 if !iszero(res[k+1])]
    isempty(nz) && return Cyc(1, Int[], T[])

    # all exponents divisible by g: E(n)^(g i) = E(n/g)^i.  This is the only
    # way out for a prime whose square divides n, and for 2.
    g = foldl(gcd, nz; init = n)
    if g > 1
        n ÷= g
        res = [res[g*i+1] for i in 0:n-1]
        nz = nz .÷ g
    end

    # for a squarefree n, the sum of the basis is mu(n), a rational
    pq = primePowers(n)
    if all(q == p for (p, q) in pq) && length(nz) == prod(p - 1 for (p, q) in pq; init = 1)
        c = res[nz[1]+1]
        all(==(c), res[k+1] for k in nz) &&
            return Cyc(isodd(length(pq)) ? -c : c)
    end

    # an odd prime p with p^2 not dividing n: if the coefficients are constant
    # on each class {i + j n/p : j = 1..p-1}, i = 0 mod p, then the class sums
    # to -E(n)^i, which is E(n/p)^(i/p): the inverse of toBase!
    for (p, q) in pq
        (p == 2 || q != p || length(nz) % (p - 1) != 0) && continue
        m = n ÷ p
        ok = all(i -> all(==(res[mod(i + m, n)+1]), (res[mod(i + j*m, n)+1] for j in 2:p-1)),
                 0:p:n-1)
        ok || continue
        res = [-res[mod(p*i + m, n)+1] for i in 0:m-1]
        n = m
        nz = [k for k in 0:n-1 if !iszero(res[k+1])]
    end

    n == 1 && return Cyc(res[1])
    return Cyc(n, nz, [res[k+1] for k in nz])
end

##  a dense buffer for Q(E(n)), with x embedded via E(m)^i = E(n)^(i n/m)
function buffer(T, n, x::Cyc)
    res = zeros(T, n)
    f = n ÷ x.n
    for (e, c) in zip(x.exps, x.cofs)
        res[e*f+1] = add(res[e*f+1], c)
    end
    return res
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
    res = zeros(Int, n); res[mod(1, n)+1] = 1
    return reduce!(toBase!(res, n), n)
end

function +(x::Cyc, y::Cyc)
    T = promote_type(eltype(x.cofs), eltype(y.cofs))
    n = lcm(x.n, y.n)
    res = buffer(T, n, x)
    f = n ÷ y.n
    for (e, c) in zip(y.exps, y.cofs)
        res[e*f+1] = add(res[e*f+1], c)
    end
    return reduce!(toBase!(res, n), n)
end

-(x::Cyc) = Cyc(x.n, x.exps, [sub(zero(c), c) for c in x.cofs])
-(x::Cyc, y::Cyc) = x + (-y)

function *(x::Cyc, y::Cyc)
    T = promote_type(eltype(x.cofs), eltype(y.cofs))
    (x.n == 1 || y.n == 1) && return scale(x.n == 1 ? x : y, x.n == 1 ? y : x)
    n = lcm(x.n, y.n)
    fx, fy = n ÷ x.n, n ÷ y.n
    res = zeros(T, n)
    for (e, c) in zip(x.exps, x.cofs), (f, d) in zip(y.exps, y.cofs)
        k = mod(e * fx + f * fy, n)
        res[k+1] = add(res[k+1], mul(T(c), T(d)))
    end
    return reduce!(toBase!(res, n), n)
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
    res = zeros(eltype(x.cofs), x.n)
    for (e, c) in zip(x.exps, x.cofs)
        res[mod(e * k, x.n)+1] = add(res[mod(e * k, x.n)+1], c)
    end
    return reduce!(toBase!(res, x.n), x.n)
end

conj(x::Cyc) = galois(x, -1)

"""
    inv(x::Cyc)

The inverse of `x`: the product `prd` of the distinct Galois conjugates of
`x` other than `x`, over the rational `x * prd`.  It is computed over
`Rational{BigInt}`, since the norm of a small cyclotomic integer already
overflows `Int64`.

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
    x = Cyc{Rational{BigInt}}(x)                    # the norm grows fast
    others = filter(!=(x), unique([galois(x, k) for k in 2:x.n-1 if gcd(k, x.n) == 1]))
    prd = foldl(*, others; init = one(x))
    nrm = x * prd                                   # the norm of x over Q
    nrm.n == 1 || error("not rational: $nrm")
    return scale(Cyc(1 // nrm.cofs[1]), prd)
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
    res = zeros(Int, n)
    for j in 1:n-1
        res[powermod(j, k, n)+1] += 1
    end
    x = reduce!(toBase!(res, n), n)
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
    return toBase!(buffer(eltype(x.cofs), n, x), n)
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
