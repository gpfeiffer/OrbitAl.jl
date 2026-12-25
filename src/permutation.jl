#############################################################################
##
#A  permutation.jl                                                    OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Permutations, group operations and some standard actions.
##
#D  This package is developed, documented and tested with Claude Code.
##
module permutation

import Base: copy, hash, inv, isless, one, sign, rand, ==, *, /, ^
##  a method of Random's shuffle!, so that the two do not clash
import Random: shuffle!, AbstractRNG, default_rng

export Perm, degree, domain, cycles, shape, order, isidentity, last_moved
export permuted, transpositions, shuffle!

##  Perm data type
"""
    Perm

A permutation represented by a list of integers.
The entry at index `i` indicates the image of `i` under the permutation.
`Perm(list)` neither checks that `list` is a permutation of `1:n`, nor
copies it.

Use `Perm(n)` for the identity permutation of size `n`, or
`Perm(n, cycles)` to construct from cycle notation.

# Examples
```jldoctest
julia> using OrbitAl

julia> p = Perm([6, 4, 7, 2, 5, 9, 8, 3, 1])
Perm([6, 4, 7, 2, 5, 9, 8, 3, 1])

julia> p == Perm(9, [[1, 6, 9], [2, 4], [3, 7, 8]])
true

julia> id9 = Perm(9)
Perm([1, 2, 3, 4, 5, 6, 7, 8, 9])

julia> p == id9
false
```
"""
struct Perm
    list::Vector{Int}
end

##  Constructors
"""
    Perm(n::Int)

Construct the identity permutation on `1:n`.

# Examples
```jldoctest
julia> using OrbitAl

julia> Perm(3)
Perm([1, 2, 3])
```
"""
function Perm(n::Int)
    n >= 0 || throw(ArgumentError("degree $n is negative"))
    return Perm(collect(1:n))
end

"""
    one(Perm, n::Int)
    one(perm::Perm)

The identity permutation on `n` points, `Perm(n)`, or of the same degree as
`perm`.
"""
one(::Type{Perm}, n::Int) = Perm(n)
one(perm::Perm) = Perm(degree(perm))

"""
    Perm(n::Int, cycles::Array)

Construct a permutation of degree `n` from disjoint cycles.
Each cycle is a vector of indices.  Cycles that are not disjoint are an
`ArgumentError`.

# Examples
```jldoctest
julia> using OrbitAl

julia> Perm(4, [[1, 2, 3]])
Perm([2, 3, 1, 4])
```
"""
function Perm(n::Int, cycles::Array)
    err() = ArgumentError("cycles are not disjoint")
    allunique(Iterators.flatten(cycles)) || throw(err())
    perm = Perm(n)
    for c in cycles
        perm.list[c] = circshift(c, -1)
    end
    return perm
end

"""
    copy(perm::Perm)

A new permutation with the same images as `perm`, which can be changed (for
example by [`shuffle!`](@ref shuffle!(::Perm))) without changing `perm`.
"""
copy(perm::Perm) = Perm(copy(perm.list))

##  a scalar under broadcasting: transpositions(n) .^ p
Base.broadcastable(perm::Perm) = Ref(perm)

##  Basic attributes
"""
    degree(perm::Perm)

Returns the degree (length of the domain) of the permutation.

# Examples
```jldoctest
julia> using OrbitAl

julia> degree(Perm([2, 1, 3]))
3
```
"""
degree(perm::Perm) = length(perm.list)

"""
    domain(perm::Perm)

Returns the domain of the permutation as range `1:n`.

# Examples
```jldoctest
julia> using OrbitAl

julia> domain(Perm([2, 1, 3]))
1:3
```
"""
domain(perm::Perm) = 1:degree(perm)

##  Equality, hash, comparison
"""
    ==(p::Perm, q::Perm)
    hash(p::Perm, h::UInt)
    isless(p::Perm, q::Perm)

Permutations compare and hash by their image lists, so that they can be
keys of a `Dict` or elements of a `Set`; `isless` orders them
lexicographically, so that lists of permutations can be sorted.
"""
==(perm::Perm, other::Perm) = perm.list == other.list
hash(perm::Perm, h::UInt) = hash(perm.list, h)
isless(perm::Perm, other::Perm) = perm.list < other.list

##  Action (on points)

"""
    x ^ p
    xs ^ p

Apply the permutation `p` to the integer point `x`, or to each point in the
integer vector `xs`, returning the image under `p`.

# Examples
```jldoctest
julia> using OrbitAl

julia> 1 ^ Perm([2, 1, 3])
2

julia> print([1, 2, 3] ^ Perm([2, 1, 3]))
[2, 1, 3]
```
"""
^(x::Integer, perm::Perm) = perm.list[x]
^(xs::AbstractVector{<:Integer}, perm::Perm) = perm.list[xs]

##  Inverse permutation
"""
    inv(perm::Perm)

Returns the inverse of the permutation.

# Examples
```jldoctest
julia> using OrbitAl

julia> p = Perm([2, 3, 1]);

julia> inv(p)
Perm([3, 1, 2])

julia> p * inv(p) == one(p)
true
```
"""
function inv(perm::Perm)
    other = similar(perm.list)
    other[perm.list] = eachindex(other)
    return Perm(other)
end

##  Group operations
"""
    p * q

Permutation multiplication: `i^(p*q) == (i^p)^q`.  The degrees are not
checked: `p` and `q` should have the same degree, otherwise the result can
be meaningless.

# Examples
```jldoctest
julia> using OrbitAl

julia> Perm([2, 1, 3]) * Perm([1, 3, 2])
Perm([3, 1, 2])
```
"""
*(perm::Perm, other::Perm) = Perm(perm.list^other)

"""
    p / q

Right division: `p * inv(q)`.
"""
/(perm::Perm, other::Perm) = perm * inv(other)

"""
    p ^ q

Conjugation of `p` by `q`: `inv(q) * p * q`.

# Examples
```jldoctest
julia> using OrbitAl

julia> p = Perm([2, 1, 3]); q = Perm([2, 3, 1]);

julia> p^q == inv(q) * p * q
true
```
"""
function ^(perm::Perm, other::Perm)
    list = similar(perm.list)
    list[other.list] = other.list[perm.list]    # i^q => i^(p q)
    return Perm(list)
end

"""
    p ^ n

Raise the permutation `p` to the integer power `n`.

# Examples
```jldoctest
julia> using OrbitAl

julia> p = Perm([2, 3, 1]);

julia> p^3 == one(p)
true
```
"""
function ^(perm::Perm, n::Integer)
    n == 1 && return copy(perm)
    n == 0 && return one(perm)
    n < 0 && return inv(perm)^(-widen(n))       # -typemin(n) is typemin(n)
    q, r = divrem(n, 2)
    perm_q = perm^q
    return r == 0 ? perm_q * perm_q : perm_q * perm_q * perm
end

##  shape, order, sign
"""
    shape(perm::Perm)

Returns the cycle type: cycle lengths sorted in decreasing order.

# Examples
```jldoctest
julia> using OrbitAl

julia> print(shape(Perm([2, 3, 1, 5, 4])))
[3, 2]
```
"""
shape(perm::Perm) = sort(length.(cycles(perm)), rev=true)

"""
    order(perm::Perm)

Returns the order of the permutation (the smallest positive `n` with
`p^n == one(p)`), as an `Int`.  For degrees in the thousands, the order can
be too large and then is an `OverflowError`; `lcm(big.(shape(perm)))` is the
order as a `BigInt`.

# Examples
```jldoctest
julia> using OrbitAl

julia> order(Perm([2, 3, 1, 5, 4]))
6
```
"""
order(perm::Perm) = lcm(shape(perm))

"""
    sign(perm::Perm)

Returns the sign of the permutation: `+1` for even permutations, `-1` for
odd.

# Examples
```jldoctest
julia> using OrbitAl

julia> sign(Perm([2, 1, 3]))
-1

julia> sign(Perm([2, 3, 1]))
1
```
"""
sign(perm::Perm) = (-1)^(degree(perm) - length(cycles(perm)))

##  largest moved point, is identity?
"""
    last_moved(perm::Perm)

Returns the largest index moved by the permutation, or `0` if it is the
identity.

# Examples
```jldoctest
julia> using OrbitAl

julia> last_moved(Perm([2, 1, 3]))
2

julia> last_moved(Perm([1, 2, 3]))
0
```
"""
function last_moved(perm::Perm)
    for i in reverse(eachindex(perm.list))
        perm.list[i] == i || return i
    end
    return 0
end

"""
    isidentity(perm::Perm)

Return `true` if the permutation is the identity.

# Examples
```jldoctest
julia> using OrbitAl

julia> isidentity(Perm([1, 2, 3]))
true

julia> isidentity(Perm([2, 1, 3]))
false
```
"""
isidentity(perm::Perm) = last_moved(perm) == 0

"""
    cycles(perm::Perm)

Decompose the permutation into disjoint cycles, returned as a vector of
index vectors in order of their smallest element.

# Examples
```jldoctest
julia> using OrbitAl

julia> cycles(Perm([2, 3, 1, 5, 4]))
2-element Vector{Vector{Int64}}:
 [1, 2, 3]
 [4, 5]
```
"""
function cycles(perm::Perm)
    fresh = trues(degree(perm))
    ccc = Vector{Int}[]
    for x in eachindex(fresh)
        fresh[x] || continue
        cycle = Int[]
        y = x
        while fresh[y]
            fresh[y] = false
            push!(cycle, y)
            y = y^perm
        end
        push!(ccc, cycle)
    end
    return ccc
end

##  transpositions
"""
    transpositions(n)

Return the list of adjacent transpositions `(j-1 j)` for `j = 2, …, n`.
These are the standard Coxeter generators of the symmetric group `Sₙ`.

# Examples
```jldoctest
julia> using OrbitAl

julia> print(transpositions(3))
Perm[Perm([2, 1, 3]), Perm([1, 3, 2])]
```
"""
transpositions(n::Int) = [Perm(n, [[j-1, j]]) for j in 2:n]

##  Shuffle:  Fisher-Yates.  The transpositions (k, l), l in k:n, represent
##  the cosets of the stabilizer of 1:k in that of 1:k-1, so this is a random
##  element by random coset representatives along a stabilizer chain.
"""
    shuffle!([rng,] perm::Perm)

Apply the Fisher-Yates shuffle to `perm` in place and return it: a
uniformly random rearrangement of its images, by the random number
generator `rng`.  `rand(Perm, n)` shuffles the identity of degree `n`.
"""
shuffle!(perm::Perm) = shuffle!(default_rng(), perm)

function shuffle!(rng::AbstractRNG, perm::Perm)
    n = degree(perm)
    for k in 1:n-1
        l = rand(rng, k:n)
        perm.list[k], perm.list[l] = perm.list[l], perm.list[k]
    end
    return perm
end

"""
    rand([rng,] Perm, n)

A uniformly random permutation of degree `n`, by
[`shuffle!`](@ref shuffle!(::Perm)).
"""
rand(::Type{Perm}, n::Int) = rand(default_rng(), Perm, n)
rand(rng::AbstractRNG, ::Type{Perm}, n::Int) = shuffle!(rng, Perm(n))

##  Pólya action
"""
    permuted(list, perm)

Return `list` rearranged by the inverse of `perm`:
`permuted(list, perm)[i] == list[i^inv(perm)]`, so the entry at `i` moves
to `i^perm`.  This is the standard Pólya action of a permutation on a list.
`list` and `perm` must have the same length.

# Examples
```jldoctest
julia> using OrbitAl

julia> print(permuted([10, 20, 30], Perm([2, 3, 1])))
[30, 10, 20]
```
"""
function permuted(list::AbstractVector, perm::Perm)
    result = similar(list)
    result[perm.list] = list
    return result
end

end # module
