#############################################################################
##
#A  linear.jl                                                         OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Linear orbit algorithms: spinning, and spinning with images,
#C  and the MeatAxe: Norton's irreducibility test.
##
#D  This package is developed, documented and tested with Claude Code.
##
module linear

using ..sparsevec
using ..unionfind
import ..orbits: onRight
import ..modn: Zn, modulus, isprime
import ..cyclotomics: Cyc

export spinning, spinning_with_images, left_nullspace, inverse, meataxe

##  the field to compute in, for coefficients of type T: the rationals for an
##  integer type (inv(2) would be 0.5), rational coefficients for cyclotomics
##  (BigInt, as norms grow fast), and T itself otherwise
fieldOf(::Type{T}) where T = T
fieldOf(::Type{T}) where T <: Integer =
    Rational{promote_type(Int, signed(T))}
fieldOf(::Type{<:Cyc}) = Cyc{Rational{BigInt}}
fieldOf(::Type{<:AbstractFloat}) =
    throw(ArgumentError("linear algebra needs exact entries, not floats"))

##  the array A with its entries in that field; an array such as
##  Rational[1 2] has no concrete type, so its entries give the type
function overField(A)
    T = eltype(A)
    isconcretetype(T) || (T = promote_type(typeof.(A)...))
    return fieldOf(T).(A)
end

##  the rows of A
sparseRows(A) = SparseVec{eltype(A)}[SparseVec(row) for row in eachrow(A)]

"""
    spinning(aaa, x, under)

The spinning algorithm, the linear version of the orbit algorithm: returns a
basis of the smallest subspace that contains the vector `x` and is invariant
under the operators in `aaa`, acting via `under`.  The basis consists of `x`
and images of earlier basis vectors; it is empty if `x` is `0`.

The coefficients have to be a field, such as `Rational` or `Zn{p}`, here and
in the other functions of this module, and the images of `x` have to lie in
the same field as `x`.  Integers are taken as elements of `Rational{Int}`,
where an overflow is an error (`big.(x)` avoids it), and cyclotomic numbers
as elements of `Cyc{Rational{BigInt}}`; the results are over that field.
Floating-point numbers are an `ArgumentError`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.linear

julia> spinning([[0 1 0; 0 0 1; 1 0 0]], [1 -1 0], onRight)
2-element Vector{Matrix{Rational{Int64}}}:
 [1 -1 0]
 [0 1 -1]
```
"""
function spinning(aaa, x, under)
    x = overField(x)
    F = eltype(x)
    E = Eliminator{F}()                         # the span of list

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

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.linear

julia> A = [0 1 0; 0 0 1; 1 0 0];

julia> list, images = spinning_with_images([A], [1 -1 0], onRight);

julia> foreach(println, images[1])       # y_1 A = y_2, y_2 A = -y_1 - y_2
e2
(-1)e1 + (-1)e2
```
"""
function spinning_with_images(aaa, x, under)
    x = overField(x)
    F = eltype(x)
    E = Eliminator{F}()                         # the span of list
    list = typeof(x)[]

    # the coordinates of z in terms of list, after adding z if it is new
    coords!(z) = coordinates!(E, list, z, SparseVec(F.(z)))

    coords!(x)
    images = [SparseVec{F}[] for _ in aaa]
    for y in list, (k, a) in enumerate(aaa)
        push!(images[k], coords!(under(y, a)))
    end
    return (list = list, images = images)
end

"""
    left_nullspace(A)

A basis of the left null space `{d : d A = 0}` of the matrix `A`, as a list
of row vectors.  There is one for each row `k` of `A` in the span of the
earlier ones, with last nonzero entry `d[k] = 1`.  The coefficients are
those of [`spinning`](@ref OrbitAl.linear.spinning): the rationals if `A`
has integer entries.

# Examples
```jldoctest
julia> using OrbitAl.linear

julia> left_nullspace([1 2; 2 4; 0 1])
1-element Vector{Matrix{Rational{Int64}}}:
 [-2 1 0]
```
"""
function left_nullspace(A)
    A = overField(A)
    ds = kernel(sparseRows(A))          # the relations among the rows
    return Matrix{eltype(A)}[permutedims(dense(d, size(A, 1))) for d in ds]
end

"""
    inverse(A)

The inverse of the square matrix `A`, over the rationals if `A` has
integer entries.  An `ArgumentError` if `A` is singular, naming a
combination of its rows that is zero.  For an `Int` matrix of size 15, say,
the fractions often overflow, which is an error: use `inverse(big.(A))`.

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

    # Gauss-Jordan elimination on [A | I], with the witnesses as I
    A = overField(A)
    F = eltype(A)
    E = Eliminator{F}()
    for (k, row) in enumerate(sparseRows(A))
        r = eliminate!(E, row, unitVec(F, k))
        isnothing(r) || throw(errSingular(r))
    end

    # the rows are independent, so the reduced rows are e_1, ..., e_n, and
    # e_k = c A for the witness c of e_k
    B = zeros(F, n, n)
    for (k, (_, c)) in enumerate(reducedRows(E))
        B[k, :] = dense(c, n)
    end
    return B
end

"""
    meataxe(gens; tries = 50)

Parker's MeatAxe, with Norton's irreducibility test, for the module over a
prime field `Zn{p}` given by the matrices `gens`, acting on row vectors.  A
random element θ of the algebra with a nonzero null space decides if a
vector `v` in it spins to a proper submodule.  If not, and if `v` spans the
null space, the module is irreducible if and only if a vector in the null
space of θ^T spins to the whole space under the transposed matrices.

Returns `(irreducible = false, submodule = U)` with a basis `U` of a proper
submodule, `(irreducible = true,)`, or `(irreducible = missing,)` if no
suitable θ was found in `tries` attempts.  An `ArgumentError` unless the
matrices are over `Zn{p}` for a prime `p`.

Only the linear factors of the characteristic polynomial are used: the
elements θ − λ, for all λ in the prime field, so `p` should be small.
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

julia> meataxe([F[0 1; 1 0]])                   # a 2-cycle
(irreducible = false, submodule = Matrix{Zn{2}}[[1 1]])
```
"""
function meataxe(gens; tries = 50)
    n, F = size(gens[1], 1), eltype(gens[1])
    err() = ArgumentError("the entries are not in Zn{p} for a prime p")
    F <: Zn && isprime(modulus(F)) || throw(err())
    field = 0:modulus(F)-1
    for _ in 1:tries
        words = [prod(rand(gens, rand(1:4))) for _ in 1:3]
        θ0 = sum(F(rand(field)) * w for w in words)
        for λ in field
            θ = θ0 - F(λ) * one(θ0)
            N = left_nullspace(θ)
            isempty(N) && continue
            U = spinning(gens, N[1], onRight)
            length(U) < n && return (irreducible = false, submodule = U)
            length(N) == 1 || continue
            w = left_nullspace(transpose(θ))[1]
            W = spinning(transpose.(gens), w, onRight)
            length(W) == n && return (irreducible = true,)

            # W is a submodule of the dual: the vectors u with u w^T = 0 for
            # all w in W are a submodule
            U = left_nullspace(transpose(reduce(vcat, W)))
            return (irreducible = false, submodule = U)
        end
    end
    return (irreducible = missing,)
end

end # module
