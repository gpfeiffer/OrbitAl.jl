# Sparse Vectors

A `SparseVec` stores the positions `poss` of the nonzero coefficients of a
vector, in increasing order, together with the coefficients `vals`.  It has
no dimension, so vectors can involve more and more basis vectors, such as the
cosets of an enumeration.  The last position, which linear Union-Find asks
for all the time, is simply `v.poss[end]`.

Sparse vectors support `+`, `-`, multiplication by scalars from the left (and
by numbers from the right), division by invertible scalars that commute with
the coefficients, indexing `v[i]`, removing a position with `drop(v, i)`,
`zero`, `iszero`, `isempty` (the same as `iszero`), `length` (the number of
nonzero coefficients), `eltype` (the type of the coefficients), `==` and
`hash`.

This module is loaded on demand, with `using OrbitAl.sparsevec`.

```jldoctest
julia> using OrbitAl.sparsevec

julia> v = SparseVec(3 => 2//1, 1 => 1//1)
e1 + (2)e3

julia> v[3], v[2]
(2//1, 0//1)

julia> v - 2 * unitVec(Rational{Int}, 3)
e1

julia> SparseVec(Rational{Int}[0 1 0 4])
e2 + (4)e4

julia> print(dense(v, 4))
Rational{Int64}[1, 0, 2, 0]
```

---

## Type and Constructors

```@docs
OrbitAl.sparsevec.SparseVec
OrbitAl.sparsevec.unitVec
OrbitAl.sparsevec.drop
OrbitAl.sparsevec.dense
```
