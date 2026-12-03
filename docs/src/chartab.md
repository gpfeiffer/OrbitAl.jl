# Character Tables

!!! note
    This is an on-demand module. Load it with `using OrbitAl.chartab`.

The character table of a permutation group, by Dixon's method.  The class
sums span the centre of the group algebra, and an irreducible character
``\chi`` acts on it by its central character
``\omega_k = h_k \chi(z_k)/\chi(1)``, where ``z_k`` is a representative and
``h_k`` the length of the ``k``-th class.  The vectors ``\omega`` are the
common eigenvectors of the class matrices
``M_j = (a_{jkl})``, ``a_{jkl} = \#\{x \in C_j : x^{-1} z_l \in C_k\}``.

Dixon's idea is to find them modulo a prime ``p \equiv 1`` modulo the
exponent of the group, where all the character values live in
``\mathbb{F}_p``.  The degree ``\chi(1)`` follows from
``\sum_k \omega_k \omega_{k'}/h_k = |G|/\chi(1)^2``, and each value
``\chi(z)``, for ``z`` of order ``m``, is lifted to a cyclotomic
(see [Cyclotomic Numbers](cyclotomics.md)) from the multiplicities
``\frac1m \sum_l \chi(z^l) E(m)^{-al}`` of the eigenvalues ``E(m)^a`` of
``z``, small integers computed modulo ``p``.

Only one character in each Galois class is lifted: the Galois group of
``\mathbb{Q}(E(e))``, ``e`` the exponent, acts on the characters by
[`galois`](@ref OrbitAl.cyclotomics.galois) on their values, and the other
characters of the class are the orbit of the lifted one, by `orbitl` with
generators of the units mod ``e``.

J. D. Dixon, High speed computation of group characters, *Numer. Math.*
**10** (1967) 446–450.

```jldoctest
julia> using OrbitAl, OrbitAl.chartab

julia> S4 = PermGp([Perm(4, [[1, 2]]), Perm(4, [[1, 2, 3, 4]])], Perm(4, Vector{Int}[]));

julia> charTable(S4)
     1a  2a  4a  3a  2b
X.1   1   1   1   1   1
X.2   1  -1  -1   1   1
X.3   2   0   0  -1   2
X.4   3   1  -1   0  -1
X.5   3  -1   1   0  -1
```

```@docs
OrbitAl.chartab.CharTable
OrbitAl.chartab.charTable
OrbitAl.chartab.galoisClasses
```
