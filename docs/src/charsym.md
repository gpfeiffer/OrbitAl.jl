# Character Tables of Symmetric Groups

!!! note
    This is an on-demand module. Load it with `using OrbitAl.charsym`.

The character table of the symmetric group ``S_n``, by the
Murnaghan-Nakayama formula.  The classes and the irreducible characters
are both labelled by the partitions of ``n``.  For a class
``π = (k, ρ)`` with largest part ``k``,
```math
χ^α(π) = \sum_R (-1)^{l(R)} χ^{α - R}(ρ),
```
the sum over the rim hooks ``R`` of length ``k`` of ``α``, with leg length
``l(R)``.  Rim hooks are found on beta sets, the positions of beads on an
abacus: removing a ``k``-hook moves a bead down ``k`` places to a free one,
and the leg length is the number of beads passed.

[`charValue`](@ref) computes a single value by this recursion.
[`charTableSymmetric`](@ref) computes the whole table without recursion on
values: the column of ``π`` is a signed sum of entries of the column of ``ρ``
in the table of ``S_{n-k}``, recorded once in a scheme of the rim hooks of
all partitions of ``m ≤ n``, and the columns are built as the partitions
are, by adding a largest part.  The result is a
[`CharTable`](@ref OrbitAl.chartab.CharTable), labelled by partitions.

G. Pfeiffer, Character tables of Weyl groups in GAP, *Bayreuther Math.
Schr.* **47** (1994) 165–222.

```@docs
OrbitAl.charsym.betaSet
OrbitAl.charsym.charValue
OrbitAl.charsym.charTableSymmetric
```
