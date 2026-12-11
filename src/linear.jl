#############################################################################
##
#A  linear.jl                                                         OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Linear orbit algorithms: spinning, and spinning with images,
#C  and the MeatAxe: Norton's irreducibility test.
##
module linear

using ..sparsevec
using ..unionfind
import ..orbits: onRight
import ..modn: modulus

export spinning, spinning_with_images, left_nullspace, meataxe

##  the field to compute in, for coefficients of type T: the rationals for an
##  integer type (inv(2) would be 0.5), and T itself otherwise
fieldOf(::Type{T}) where T <: Integer = Rational{T}
fieldOf(::Type{T}) where T = T

"""
    spinning(aaa, x, under)

The spinning algorithm, the linear version of the orbit algorithm: returns a
basis of the smallest subspace that contains the vector `x` and is invariant
under the operators in `aaa`, acting via `under`.  The basis consists of `x`
and images of earlier basis vectors; it is empty if `x` is `0`.  The
coefficients have to be a field, such as `Rational` or `Zn{p}`, here and in
the other functions of this module, or integers: an `Int` vector is computed
with over `Rational{Int}` (whose arithmetic is checked for overflow), but
the basis vectors returned are the vectors themselves.

A vector is new if it is not in the span of the basis so far.  Linear
Union-Find tests this incrementally: each basis vector `v` is entered as the
relation `v = 0`, and `unite!` returns `0` exactly for the vectors in the
span.
"""
function spinning(aaa, x, under)

    # the span of list, as relations v = 0
    F = fieldOf(eltype(x))
    parent = Dict{Int, SparseVec{F}}()

    # records v, if new
    function inSpan!(v)
        v = SparseVec(F.(v))
        i = unite!(parent, v, zero(v))
        i < 0 && throw(ArgumentError(
            "no unit coefficient in $v: spinning needs a field"))
        return i == 0
    end

    inSpan!(x) && return typeof(x)[]            # x = 0
    list = [x]
    for y in list, a in aaa
        z = under(y, a)
        inSpan!(z) || push!(list, z)
    end
    return list
end

"""
    spinning_with_images(aaa, x, under)

Spinning, with images: returns the basis `list` that `spinning` returns, and
for each operator `a` in `aaa` the list of the images `under(y, a)` of the
basis vectors `y`, as `SparseVec`s of coordinates in terms of `list`.  These
are the rows of the matrices of the operators on the subspace.

The coordinates come from linear Union-Find with witnesses, an
[`Eliminator`](@ref OrbitAl.unionfind.Eliminator): a vector that reduces to
`0` gives a relation among the basis vectors and itself, and so its
coordinates, as in extended Gaussian elimination.
"""
function spinning_with_images(aaa, x, under)
    T = fieldOf(eltype(x))
    E = Eliminator{T}()            # the span of list

    # the coordinates of z in terms of list, after adding z if it is new
    function coordinates!(z)
        m = length(list) + 1                       # z as the input b_m
        r = eliminate!(E, SparseVec(T.(z)), unitVec(T, m))
        # r = e_m - the coordinates of z
        isnothing(r) || return unitVec(T, m) - r
        push!(list, z)
        return unitVec(T, m)
    end

    list = typeof(x)[]
    coordinates!(x)
    images = [SparseVec{T}[] for _ in aaa]
    for y in list, (k, a) in enumerate(aaa)
        push!(images[k], coordinates!(under(y, a)))
    end
    return (list = list, images = images)
end

"""
    left_nullspace(A)

A basis of the left null space `{d : d A = 0}` of the matrix `A`, as a list
of row vectors; over the rationals if `A` has integer entries.

The rows of `A` are entered one by one into an
[`Eliminator`](@ref OrbitAl.unionfind.Eliminator), as in
`spinning_with_images`.  A row `k` that reduces to `0` gives a null vector
`d`, a relation among the rows; its last nonzero entry is `d[k] = 1`, so the
null vectors are linearly independent.
"""
function left_nullspace(A)
    n = size(A, 1)
    T = fieldOf(eltype(A))
    E = Eliminator{T}()            # the span of the rows so far

    nulls = Matrix{T}[]
    for k in 1:n
        d = eliminate!(E, SparseVec(T.(A[k, :])), unitVec(T, k))
        # d A = 0
        isnothing(d) || push!(nulls, permutedims([d[i] for i in 1:n]))
    end
    return nulls
end

"""
    meataxe(gens; tries = 50)

Parker's MeatAxe, with Norton's irreducibility test, for the module over a
prime field `Zn{p}` given by the matrices `gens`, acting on row vectors.  A
random element θ of the algebra, with a null space of dimension 1 spanned by
`v`, decides: the module is irreducible if and only if `v` spins to the
whole space, and a vector in the null space of θ^T spins to the whole space
under the transposed matrices.

Returns `(irreducible = false, submodule = U)` or `(irreducible = false,
dual_submodule = W)` with a basis of a proper submodule,
`(irreducible = true,)`, or `(irreducible = missing,)` if no suitable θ was
found in `tries` attempts.

Only the linear factors of the characteristic polynomial are used: θ − λ,
for λ in the prime field, is suitable if its null space has dimension 1.
For a module that is irreducible but not absolutely irreducible (its
endomorphism ring a larger field ``\\mathbb{F}_{p^k}``), the null space of
every singular θ has a dimension divisible by ``k``: no θ qualifies, and the
result is always `missing`.

# Examples
```jldoctest
julia> using OrbitAl.linear, OrbitAl.modn

julia> F = Zn{2};

julia> meataxe([F[0 1; 1 0], F[0 1; 1 1]])      # S3 on its 2-dim. module
(irreducible = true,)

julia> meataxe([F[0 1 0; 0 0 1; 1 0 0]]).irreducible   # a 3-cycle
false
```
"""
function meataxe(gens; tries = 50)
    n = size(gens[1], 1)
    F = eltype(gens[1])
    field = F.(0:modulus(F)-1)
    for _ in 1:tries
        words = [prod(rand(gens, rand(1:4))) for _ in 1:3]
        θ0 = sum(rand(field) * w for w in words)
        for λ in field
            θ = θ0 - λ * one(θ0)
            N = left_nullspace(θ)
            length(N) == 1 || continue
            U = spinning(gens, N[1], onRight)
            length(U) < n && return (irreducible = false, submodule = U)
            w = left_nullspace(transpose(θ))[1]
            W = spinning(transpose.(gens), w, onRight)
            length(W) < n && return (irreducible = false, dual_submodule = W)
            return (irreducible = true,)
        end
    end
    return (irreducible = missing,)
end

end # module
