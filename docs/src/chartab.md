# Character Tables

The character table of a permutation group, by the Dixon-Schneider
method.  The class sums span the centre of the group algebra, and an
irreducible character ``\chi`` acts on it by its central character
``\omega_k = h_k \chi(z_k)/\chi(1)``, where ``z_k`` is a representative and
``h_k`` the length of the ``k``-th class.  With the class matrices
``M_j = (a_{jkl})_{kl}``, ``a_{jkl} = \#\{x \in C_j : x^{-1} z_l \in C_k\}``,
and ``j'`` the class of the inverses of ``C_j``, the relation
``a_{jkl} h_l = a_{j'lk} h_k`` gives ``\chi M_j = \omega_{j'} \chi``: the
characters themselves are the common row eigenvectors of the class matrices.

Dixon's idea is to find them modulo a prime ``p \equiv 1`` modulo the
exponent of the group, where all the character values live in
``\mathbb{F}_p``.  The space is split by the eigenspaces of one class
matrix after another, until all pieces are lines (Schneider): on a piece of
dimension ``d``, ``M_j`` acts through ``d`` of its rows, so only those rows
are computed.  An eigenvector ``v`` with ``v_1 = 1`` is ``\chi/\chi(1)``,
and the degree follows from the norm,
``\sum_k h_k v_k v_{k'} = |G|/\chi(1)^2``.  Each value
``\chi(z)``, for ``z`` of order ``m``, is lifted to a cyclotomic
(see [Cyclotomic Numbers](cyclotomics.md)) from the multiplicities
``\frac1m \sum_l \chi(z^l) E(m)^{-al}`` of the eigenvalues ``E(m)^a`` of
``z``, small integers computed modulo ``p``, with ``E(m) = g^{(p-1)/m}``
for a primitive root ``g`` modulo ``p``.  The prime is chosen with
``p > 2\sqrt{|G|}``, so that ``\chi(1)`` is the smaller of the two square
roots of ``|G|/(\sum_k h_k v_k v_{k'})`` modulo ``p``, and every
multiplicity is less than ``p``: the lifted values are exact.

Only one character in each Galois class is lifted: the Galois group of
``\mathbb{Q}(E(e))``, ``e`` the exponent, acts on the characters by
[`galois`](@ref OrbitAl.cyclotomics.galois) on their values, and the other
characters of the class are the orbit of the lifted one, by
[`galoisOrbit`](@ref OrbitAl.cyclotomics.galoisOrbit).

This module is loaded on demand, with `using OrbitAl.chartab`.

J. D. Dixon, High speed computation of group characters, *Numer. Math.*
**10** (1967) 446–450.

G. J. A. Schneider, Dixon's character table algorithm revisited,
*J. Symbolic Comput.* **9** (1990) 601–606.

```jldoctest
julia> using OrbitAl, OrbitAl.chartab

julia> S4 = PermGp([Perm(4, [[1, 2]]), Perm(4, [[1, 2, 3, 4]])], Perm(4));

julia> charTable(S4)
     1a  2a  4a  3a  2b
X.1   1   1   1   1   1
X.2   1  -1  -1   1   1
X.3   2   .   .  -1   2
X.4   3   1  -1   .  -1
X.5   3  -1   1   .  -1
```

```@docs
OrbitAl.chartab.CharTable
OrbitAl.chartab.charTable
OrbitAl.chartab.galoisClasses
OrbitAl.chartab.rationalClasses
```

## Class Functions

Many computations with characters need no elements of the group, only the
lengths and the power maps of its classes, a [`ClassHead`](@ref).  A class
function is then the vector of its values on the classes, integers or
cyclotomics.

To induce from a subgroup, one needs the fusion of its classes into those of
the group.  [`possibleFusions`](@ref) lists the maps that agree with the
element orders, the centralizer orders, the power maps and the restrictions
of known characters.  Candidates for virtual characters with real values are
tested without any irreducibles by [`passesParity`](@ref), which compares
the norm with the Frobenius-Schur [`indicator`](@ref) mod 2.

```@docs
OrbitAl.chartab.ClassHead
OrbitAl.chartab.scalarProduct
OrbitAl.chartab.inducedCyclic
OrbitAl.chartab.inducedLinear
OrbitAl.chartab.induced
OrbitAl.chartab.symmetrizations
OrbitAl.chartab.adams
OrbitAl.chartab.indicator
OrbitAl.chartab.passesParity
OrbitAl.chartab.possibleFusions
```
