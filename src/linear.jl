#############################################################################
##
#A  linear.jl                                                         OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
#B    This package is developed, documented and tested with Claude Code.
##
#C  Linear orbit algorithms: spinning, and spinning with images,
#C  and the MeatAxe: Norton's irreducibility test.
##
module linear

using ..sparsevec
using ..unionfind
import ..orbits: onRight
import ..modn: modulus

export spinning, spinning_with_images, left_nullspace, inverse, meataxe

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
Union-Find tests this incrementally, by
[`inspan!`](@ref OrbitAl.unionfind.inspan!).
"""
function spinning(aaa, x, under)

    # the span of list
    F = fieldOf(eltype(x))
    E = Eliminator{F}()

    # records v, if new
    inSpan!(v) = inspan!(E, SparseVec(F.(v)))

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

The coordinates come from linear Union-Find with witnesses, by
[`coordinates!`](@ref OrbitAl.unionfind.coordinates!) on an
[`Eliminator`](@ref OrbitAl.unionfind.Eliminator): a vector that reduces to
`0` gives a relation among the basis vectors and itself, and so its
coordinates, as in extended Gaussian elimination.
"""
function spinning_with_images(aaa, x, under)
    T = fieldOf(eltype(x))
    E = Eliminator{T}()            # the span of list

    # the coordinates of z in terms of list, after adding z if it is new
    function coords!(z)
        c, new = coordinates!(E, SparseVec(T.(z)), length(list) + 1)
        new && push!(list, z)
        return c
    end

    list = typeof(x)[]
    coords!(x)
    images = [SparseVec{T}[] for _ in aaa]
    for y in list, (k, a) in enumerate(aaa)
        push!(images[k], coords!(under(y, a)))
    end
    return (list = list, images = images)
end

"""
    left_nullspace(A)

A basis of the left null space `{d : d A = 0}` of the matrix `A`, as a list
of row vectors; over the rationals if `A` has integer entries.

The null vectors are the relations among the rows, by
[`kernel`](@ref OrbitAl.unionfind.kernel): a row `k` in the span of the
earlier ones gives a null vector `d` with last nonzero entry `d[k] = 1`, so
the null vectors are linearly independent.
"""
function left_nullspace(A)
    n = size(A, 1)
    T = fieldOf(eltype(A))
    rows = SparseVec{T}[SparseVec(T.(A[k, :])) for k in 1:n]
    return Matrix{T}[permutedims([d[i] for i in 1:n]) for d in kernel(rows)]
end

"""
    inverse(A)

The inverse of the square matrix `A`, over the rationals if `A` has
integer entries.  An `ArgumentError` if `A` is singular, naming a
combination of its rows that is zero.

This is Gauss-Jordan elimination on ``[A \\mid I]`` by linear Union-Find
with witnesses: row `k` of `A` goes into an
[`Eliminator`](@ref OrbitAl.unionfind.Eliminator) as the combination
``e_k``.  If all rows are independent, every position becomes a pivot,
so the reduced echelon form of
[`reducedRows`](@ref OrbitAl.unionfind.reducedRows) is the identity, and
the combination ``c`` of its row ``e_k`` has ``c A = e_k``: it is row `k`
of the inverse.

# Examples
```jldoctest
julia> using OrbitAl.linear

julia> inverse([2 1; 1 1])
2×2 Matrix{Rational{Int64}}:
  1  -1
 -1   2

julia> inverse([1 2; 2 4])
ERROR: ArgumentError: singular matrix: (-2)e1 + e2 times its rows is 0
```
"""
function inverse(A::AbstractMatrix)
    n = size(A, 1)
    errSquare() = ArgumentError("not a square matrix: $(size(A))")
    size(A, 2) == n || throw(errSquare())
    errSingular(r) = ArgumentError("singular matrix: $r times its rows is 0")
    T = fieldOf(eltype(A))
    E = Eliminator{T}()
    for k in 1:n
        r = eliminate!(E, SparseVec(T.(A[k, :])), unitVec(T, k))
        isnothing(r) || throw(errSingular(r))
    end
    B = zeros(T, n, n)
    for (k, (_, c)) in enumerate(reducedRows(E))   # row k of R is e_k
        B[k, c.poss] = c.vals
    end
    return B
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
