# Character Tables of Symmetric Groups, Wreath Products and ``G(r, p, n)``

The character tables of the symmetric and alternating groups, of wreath
products ``G \wr S_n``, and of the complex reflection groups
``G(r, p, n)``, all from the Murnaghan-Nakayama formula, after G. Pfeiffer,
Character tables of Weyl groups in GAP, *Bayreuther Math. Schr.* **47**
(1994) 165–222.  The results are [`CharTable`](@ref OrbitAl.chartab.CharTable)s,
with classes and characters labelled by partitions or tuples of partitions.
The classes are in the order of GAP and CHEVIE; where the order or the names
of the characters differ from theirs, the descriptions below say so.

This module is loaded on demand, with `using OrbitAl.charsym`.

## Symmetric and alternating groups

The classes and the irreducible characters of ``S_n`` are both labelled by
the partitions of ``n``.  For a class ``π`` with a part ``k``, and ``ρ``
the class ``π`` without that part,
```math
χ^λ(π) = \sum_R (-1)^{l(R)} χ^{λ - R}(ρ),
```
the sum over the rim hooks ``R`` of length ``k`` of ``λ``, with leg length
``l(R)``.  Rim hooks are found on beta sets ([`betaSet`](@ref)), the
positions of beads on an abacus: removing a ``k``-hook moves a bead down
``k`` places to a free one, and the leg length is the number of beads
passed.

[`charValue`](@ref) computes a single value by this recursion.
[`charTableSymmetric`](@ref) computes the whole table column by column: the
column of ``π`` is a signed sum of entries of the column of ``ρ``, each
column is computed once, and the rim hooks of the partitions of each size
are listed once.

[`charTableAlternating`](@ref) derives the table of the alternating group
``A_n`` from that of ``S_n``: the classes with distinct odd parts split, the
characters of associated partitions ``λ ≠ λ'`` restrict to the same
irreducible, and a self-associated ``λ`` splits into ``χ^{λ±}``, whose
values involve the ATLAS irrationality ``b_N`` (James and Kerber, 2.5.13).

## Wreath products and ``G(r, 1, n)``

[`charTableWreathSymmetric`](@ref) computes the table of ``G \wr S_n``
from the table of ``G``, with classes ``g_1, …, g_r`` and irreducibles
``φ_1, …, φ_r``.  Classes and characters are both labelled by the
``r``-tuples of partitions of ``n``
([`partitionTuples`](@ref OrbitAl.syt.partitionTuples)).  For a class ``π``
with a part ``k`` in its component ``π^t``, and ``ρ`` the class ``π``
without that part,
```math
χ^λ(π) = \sum_{s=1}^r φ_s(g_t) \sum_R (-1)^{l(R)} χ^{λ - R}(ρ),
```
the inner sum over the rim ``k``-hooks ``R`` of ``λ^s``.  The table is
built column by column as for ``S_n``, which is the case of the trivial
group ``G``.

[`charTableImprimitive(r, n)`](@ref charTableImprimitive) is the case of
the cyclic group ``G = C_r`` ([`charTableCyclic`](@ref)): the complex
reflection group ``G(r, 1, n)``, with the classes, characters and names of
CHEVIE.

## The groups ``G(r, p, n)``

`charTableImprimitive(r, p, n)` computes the table of the normal subgroup
``G(r, p, n)`` of index ``p`` in ``G(r, 1, n)`` by Clifford theory.  Some
classes of ``G(r, 1, n)`` split into several classes of ``G(r, p, n)``,
and some characters into several characters.  The values of the split
characters on the split classes are averages of values of ``G(r, 1, n)``
and of the smaller groups ``G(r/e, 1, n/e)``; the formula is in the
docstring below.  For ``D_n = G(2, 2, n)`` it is Theorem 5.1 of Pfeiffer's
paper.

## Dihedral groups

The dihedral groups are the groups ``G(m, m, 2)``, but
[`charTableDihedral(m)`](@ref charTableDihedral) writes their tables down at
once, and names the characters as those of other Coxeter groups (see
[`charTableCoxeter`](@ref OrbitAl.charweyl.charTableCoxeter)).

## Functions

```@docs
OrbitAl.charsym.betaSet
OrbitAl.charsym.charValue
OrbitAl.charsym.charTableSymmetric
OrbitAl.charsym.charTableAlternating
OrbitAl.charsym.charTableWreathSymmetric
OrbitAl.charsym.charTableCyclic
OrbitAl.charsym.charTableImprimitive
OrbitAl.charsym.charTableDihedral
```
