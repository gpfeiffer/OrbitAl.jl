#############################################################################
##
#A  sparsevec.jl                                                      OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Sparse vectors: sorted positions and their nonzero coefficients.
##
#D  This package is developed, documented and tested with Claude Code.
##
module sparsevec

export SparseVec, unitVec, drop, dense

"""
    SparseVec{T}

A sparse vector over `T`: the positions `poss` of its nonzero coefficients,
in increasing order, and the coefficients `vals`.  It has no dimension: its
positions can be any positive integers, and `length(v)` is the number of its
nonzero coefficients, so `length(v) > 0` means `!iszero(v)`.

`SparseVec(poss, vals)` does not check that `poss` is sorted, without
repeats, and `vals` without zeros.

# Examples
```jldoctest
julia> using OrbitAl.sparsevec

julia> v = SparseVec(3 => 1//2, 1 => 1, 3 => 1)
e1 + (3//2)e3

julia> v.poss, v.vals
([1, 3], Rational{Int64}[1, 3//2])

julia> drop(v, 1)
(3//2)e3
```
"""
struct SparseVec{T}
    poss::Vector{Int}  # the positions of the nonzero coefficients, sorted
    vals::Vector{T}    # the coefficients
end

##  drop the zero coefficients
nonzero(poss, vals) = (nz = .!iszero.(vals); SparseVec(poss[nz], vals[nz]))

##  the sum of the terms vals[k] e_poss[k], in any order: sorted by position,
##  equal positions added, zeros dropped
function addUp(poss, vals)
    if all(k -> poss[k] < poss[k+1], 1:length(poss)-1)   # already in order
        return nonzero(poss, vals)
    end
    ps, vs = Int[], similar(vals, 0)
    for k in sortperm(poss)
        if isempty(ps) || last(ps) != poss[k]
            push!(ps, poss[k]); push!(vs, vals[k])
        else
            vs[end] += vals[k]
        end
    end
    return nonzero(ps, vs)
end

errPos() = ArgumentError("positions have to be positive")

"""
    SparseVec(i => c, ...)

The sparse vector with coefficient `c` at position `i`, for each pair.  The
coefficients of repeated positions are added up.  There has to be at least
one pair, to give the coefficient type, a common type for all coefficients;
`zero(SparseVec{T})` is the zero vector.  A position that is not positive is
an `ArgumentError`.
"""
function SparseVec(pairs::Pair...)
    errPairs() = ArgumentError("there has to be at least one pair")
    isempty(pairs) && throw(errPairs())
    poss = Int[i for (i, c) in pairs]
    all(>(0), poss) || throw(errPos())
    T = mapreduce(p -> typeof(p.second), promote_type, pairs)
    return addUp(poss, T[c for (i, c) in pairs])
end

"""
    SparseVec(v::AbstractArray)

The sparse vector of the dense vector `v`.  A row vector, or any other array,
is read as the plain vector `v[:]`.
"""
function SparseVec(v::AbstractArray)
    v = vec(v)
    poss = findall(!iszero, v)
    return SparseVec(poss, v[poss])
end

"""
    unitVec(K, i)

The unit vector ``e_i`` over `K`: a type, such as `Rational{Int}`, or a ring
that makes its own elements, such as a [`HeckeAlg`](@ref
OrbitAl.hecke.HeckeAlg), if each element `c` knows `zero(c)` and `one(c)`.
"""
function unitVec(K, i::Integer)
    i > 0 || throw(errPos())
    return SparseVec([Int(i)], [one(K)])
end

##  the type of the coefficients
Base.eltype(::Type{SparseVec{T}}) where T = T

Base.zero(::Type{SparseVec{T}}) where T = SparseVec(Int[], T[])
Base.zero(v::SparseVec) = zero(typeof(v))
Base.iszero(v::SparseVec) = isempty(v.poss)
Base.isempty(v::SparseVec) = isempty(v.poss)

##  the number of nonzero coefficients
Base.length(v::SparseVec) = length(v.poss)

##  the zero comes from a coefficient if there is one: a ring that makes its
##  own elements, such as a Hecke algebra, has no zero(T)
zeroCoeff(v) = isempty(v.vals) ? zero(eltype(v)) : zero(v.vals[1])

##  the coefficient at position i, by binary search
function Base.getindex(v::SparseVec, i::Integer)
    k = searchsortedfirst(v.poss, i)
    k <= length(v.poss) && v.poss[k] == i && return v.vals[k]
    return zeroCoeff(v)
end

"""
    drop(v::SparseVec, i)

The vector `v` without its coefficient at position `i`.
"""
function drop(v::SparseVec, i::Integer)
    keep = v.poss .!= i
    return SparseVec(v.poss[keep], v.vals[keep])
end

"""
    dense(v::SparseVec, n)

The vector `v` as a plain `Vector` of length `n`, which is at least the last
position of `v`.  If `v` is zero, its type `T` of coefficients has to know
`zero(T)`.
"""
function dense(v::SparseVec, n::Int)
    x = fill!(Vector{eltype(v)}(undef, n), zeroCoeff(v))
    x[v.poss] = v.vals
    return x
end

##  merge the two sorted lists of positions, adding where they meet
function Base.:+(v::SparseVec, w::SparseVec)
    poss, vals = Int[], promote_type(eltype(v), eltype(w))[]
    j, k = 1, 1
    m, n = length(v), length(w)
    while j <= m || k <= n
        if k > n || j <= m && v.poss[j] < w.poss[k]        # only in v
            push!(poss, v.poss[j]); push!(vals, v.vals[j])
            j += 1
        elseif j > m || w.poss[k] < v.poss[j]               # only in w
            push!(poss, w.poss[k]); push!(vals, w.vals[k])
            k += 1
        else                                                # in both
            c = v.vals[j] + w.vals[k]
            iszero(c) || begin
                push!(poss, v.poss[j])
                push!(vals, c)
            end
            j += 1; k += 1
        end
    end
    return SparseVec(poss, vals)
end

##  a scalar c acts from the left; c is untyped, for coefficients that are
##  not Numbers (Hecke algebras), but an array or a SparseVec would make
##  vectors of vectors
const NoScalar = Union{AbstractArray, SparseVec}
errScalar() = ArgumentError("a vector is not a scalar for a SparseVec")

Base.:*(c, v::SparseVec) = nonzero(v.poss, map(x -> c * x, v.vals))
Base.:*(c::NoScalar, v::SparseVec) = throw(errScalar())
Base.:*(v::SparseVec, c::Number) = c * v
Base.:-(v::SparseVec) = SparseVec(v.poss, -v.vals)
Base.:-(v::SparseVec, w::SparseVec) = v + (-w)

##  division by a unit c that commutes with the coefficients
function Base.:/(v::SparseVec, c)
    iszero(c) && throw(DivideError())
    return nonzero(v.poss, map(x -> x / c, v.vals))
end
Base.:/(v::SparseVec, c::NoScalar) = throw(errScalar())

Base.:(==)(v::SparseVec, w::SparseVec) = v.poss == w.poss && v.vals == w.vals
##  isequal(Zn{5}(1), 1) is false, unlike ==, and hash follows isequal
Base.isequal(v::SparseVec, w::SparseVec) =
    isequal(v.poss, w.poss) && isequal(v.vals, w.vals)
Base.hash(v::SparseVec, h::UInt) = hash(v.poss, hash(v.vals, h))

##  a linear combination, such as e1 + (2)e3 for the letter "e"; without the
##  parentheses, 2e3 would be a number
function showTerms(io::IO, poss, vals, letter)
    isempty(poss) && return print(io, "0")
    cf(c) = isone(c) ? "" :
        "(" * sprint(show, c; context = :typeinfo => typeof(c)) * ")"
    terms = [cf(c) * "$letter$i" for (i, c) in zip(poss, vals)]
    print(io, join(terms, " + "))
end

Base.show(io::IO, v::SparseVec) = showTerms(io, v.poss, v.vals, "e")

end # module
