#############################################################################
##
#A  modn.jl                                                           OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  The residues modulo n: the coefficient field F_n, if n is prime.
##
#D  This package is developed, documented and tested with Claude Code.
##
##  Zn{n} holds a residue in [0, n).  For a prime n, this is the field F_n;
##  otherwise the ring Z/nZ, whose units are the residues coprime to n.
##  Products of residues below 2^31 are exact in Int64; above that they go
##  through Int128, so n up to 2^62 is safe.  n is a type parameter, so a
##  ring over Zn{n} carries its modulus in its type, no operation has to be
##  told the modulus, and the choice between Int64 and Int128 products is
##  made at compile time.
##
module modn

import ..unionfind: isunit

export Zn, modulus, isunit, isPrimePower

"""
    Zn{n}(x)

The residue of the integer `x` modulo `n`.  For a prime `n`, `Zn{n}` is
the field ``\\mathbb{F}_n``; otherwise it is the ring
``\\mathbb{Z}/n\\mathbb{Z}``, where `inv` and `isunit` know which residues
are units.

# Examples
```jldoctest
julia> using OrbitAl.modn

julia> a = Zn{7}(10)
3 mod 7

julia> inv(a), a^6, a + 5
(5 mod 7, 1 mod 7, 1 mod 7)

julia> print([x for x in Zn{6}.(0:5) if isunit(x)])
Zn{6}[1, 5]
```
"""
struct Zn{n} <: Number
    val::Int64

    function Zn{n}(x::Integer) where n
        n isa Int64 || throw(ArgumentError("the modulus $n is not an Int64"))
        err() = ArgumentError("the modulus $n is out of range")
        1 < n <= 1 << 62 || throw(err())
        new{n}(Int64(mod(x, n)))
    end
end

"""
    modulus(x), modulus(Zn{n})

The modulus `n` of a residue `x` of type `Zn{n}`, or of the type itself.

# Examples
```jldoctest
julia> using OrbitAl.modn

julia> modulus(Zn{7}(10)), modulus(Zn{12})
(7, 12)
```
"""
modulus(::Type{Zn{n}}) where n = n
modulus(::Zn{n}) where n = n

Base.zero(::Type{Zn{n}}) where n = Zn{n}(0)
Base.one(::Type{Zn{n}}) where n = Zn{n}(1)
Base.conj(x::Zn) = x           # for A'

Base.hash(x::Zn{n}, h::UInt) where n = hash(x.val, hash(n, h))
# a residue is == to every integer in its class (by promotion), which no
# hash can follow; isequal, which Dict and Set use, keeps them apart, and
# is no error for numbers of any other kind, as == is
Base.isequal(x::Zn{n}, y::Zn{n}) where n = x.val == y.val
Base.isequal(::Zn, ::Zn) = false
Base.isequal(::Zn, ::Number) = false
Base.isequal(::Number, ::Zn) = false

Base.:+(x::Zn{n}, y::Zn{n}) where n = Zn{n}(x.val + y.val)
Base.:-(x::Zn{n}) where n = Zn{n}(-x.val)
Base.:-(x::Zn{n}, y::Zn{n}) where n = Zn{n}(x.val - y.val)
# residues below 2^31 have products below 2^62, so the Int64 multiply is
# exact; the Int128 of the wide case costs a library division
Base.:*(x::Zn{n}, y::Zn{n}) where n = n < (1 << 31) ?
    Zn{n}(x.val * y.val) : Zn{n}(widemul(x.val, y.val))

# by the extended Euclidean algorithm: a DivideError if x is 0, a DomainError
# if x is any other non-unit
function Base.inv(x::Zn{n}) where n
    iszero(x) && throw(DivideError())
    Zn{n}(invmod(x.val, n))
end

"""
    isunit(x::Zn)

Whether `x` is a unit: whether its residue is coprime to the modulus.  For a
prime modulus, this means `x` is not zero.
"""
isunit(x::Zn{n}) where n = gcd(x.val, n) == 1

Base.:/(x::Zn{n}, y::Zn{n}) where n = x * inv(y)

function Base.:^(x::Zn{n}, k::Integer) where n
    k < 0 && return inv(x)^-widen(k)
    Zn{n}(powermod(x.val, k, n))
end

Base.promote_rule(::Type{Zn{n}}, ::Type{<:Integer}) where n = Zn{n}

# the bare residue where the type is shown already, as in a Matrix{Zn{n}}
function Base.show(io::IO, x::Zn{n}) where n
    if get(io, :typeinfo, Any) == Zn{n}
        print(io, x.val)
    else
        print(io, x.val, " mod ", n)
    end
end

#############################################################################
##
##  Number theory, by trial division.
##
isprime(n) = n > 1 && all(n % d != 0 for d in 2:isqrt(n))

##  the prime powers q = p^k exactly dividing n > 0, 2 first, by trial
##  division up to sqrt(n): what is left then is 1 or a prime.  They have the
##  type of n, at least Int, so that those of a BigInt do not overflow.
function primePowers(n)
    n > 0 || throw(DomainError(n, "n must be positive"))
    T = promote_type(Int, typeof(n))
    pq = Tuple{T, T}[]
    p = T(2)
    while p <= n ÷ p                # p * p could overflow
        if n % p == 0
            q = one(T)
            while n % p == 0; q *= p; n ÷= p; end
            push!(pq, (p, q))
        end
        p += 1
    end
    n > 1 && push!(pq, (n, n))
    return pq
end

"""
    isPrimePower(n)

Return `true` if `n > 1` is a power of a single prime, i.e., `n = p^k` for
some prime `p` and `k ≥ 1`.
"""
isPrimePower(n::Integer) = n > 1 && length(primePowers(n)) == 1

##  (s, m) with n = s^2 m and m squarefree, for an integer n != 0 (m has the
##  sign of n): for each prime power q = p^k exactly dividing n, k is even
##  if and only if q is a square
function squarePart(n)
    s, m = 1, sign(n)
    for (p, q) in primePowers(Base.checked_abs(n))
        r = isqrt(q)
        r * r == q ? (s *= r) : (s *= isqrt(q ÷ p); m *= p)
    end
    return s, m
end

##  the p-part of n != 0: the largest power of the prime p dividing it
function ppart(n, p)
    iszero(n) && throw(DomainError(n, "n must not be 0"))
    p > 1 || throw(DomainError(p, "p must be a prime"))
    q = one(n)
    while n % p == 0
        n ÷= p; q *= p
    end
    return q
end

##  the Möbius function and Euler's totient, from the prime powers q = p^k
##  exactly dividing n
function mobius(n)
    pq = primePowers(n)
    return all(p == q for (p, q) in pq) ? (-1)^length(pq) : 0
end
totient(n) = prod(q - q ÷ p for (p, q) in primePowers(n); init = 1)

##  the smallest primitive root mod the prime p: g with g^((p-1)/r) != 1 for
##  each prime r dividing p - 1 (1 for p = 2)
function primitiveRoot(p)
    rs = [r for (r, _) in primePowers(p - 1)]
    return first(g for g in 1:p-1
                 if all(powermod(g, (p - 1) ÷ r, p) != 1 for r in rs))
end

##  generators of the unit group (Z/n)^*, the Galois group of Q(E(n)): for
##  each prime power q exactly dividing n, generators of (Z/q)^*, lifted to
##  units = 1 mod n/q: a primitive root for odd q (one mod p that stays
##  primitive mod p^2), -1 for q = 4, and -1 and 5 for q = 8, 16, ...
function unitGens(n)
    gens = Int[]
    for (p, q) in primePowers(n)
        m = n ÷ q
        lift(g) = mod(1 + m * mod(widemul(g - 1, invmod(m, q)), q), n)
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

##  a list of numbers that are at most N, such as the class lengths of a
##  group of order N: as Ints if N fits, else unchanged, as BigInts
fitInt(N, list) = N <= typemax(Int) ? Int.(list) : list

end # module
