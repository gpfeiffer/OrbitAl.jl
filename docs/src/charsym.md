# Character Tables of Symmetric Groups and Wreath Products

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

[`charTableAlternating`](@ref) derives the table of the alternating group
``A_n`` from that of ``S_n``.  A class of even permutations splits in ``A_n``
exactly when its parts are distinct and odd.  Of two associated partitions
``α ≠ α'`` the characters restrict to the same irreducible character; for a
self-associated ``α`` the restriction splits into ``χ^{α±}``, with half the
values of ``χ^α`` except on the two classes labelled by the diagonal hook
lengths ``h`` of ``α``, where they are ``-ε b_N`` and ``ε (1 + b_N)``, with
``ε = χ^α(h)``, ``N = \prod h_i`` and the ATLAS irrationality ``b_N``
(James and Kerber, 2.5.13).

[`charTableWreathSymmetric`](@ref) computes the table of a wreath product
``G \wr S_n`` from the table of ``G``, with ``r`` classes ``g_t`` and
irreducibles ``φ_s``.  Its classes and characters are both labelled by the
``r``-tuples of partitions of ``n``
([`partitionTuples`](@ref OrbitAl.syt.partitionTuples)), and for a class ``π``
with a part ``k`` in its component ``π^t``,
```math
χ^α(π) = \sum_{s=1}^r φ_s(g_t) \sum_R (-1)^{l(R)} χ^{α - R}(ρ),
```
the inner sum over the rim ``k``-hooks ``R`` of ``α^s``, and ``ρ`` the class
``π`` without that part; the table is again built column by column.
[`charTableImprimitive`](@ref) is the case of a cyclic group ``G = C_r``: the
complex reflection group ``G(r, 1, n)``, with the classes, characters and
names of CHEVIE.

G. Pfeiffer, Character tables of Weyl groups in GAP, *Bayreuther Math.
Schr.* **47** (1994) 165–222.

```@docs
OrbitAl.charsym.betaSet
OrbitAl.charsym.charValue
OrbitAl.charsym.charTableSymmetric
OrbitAl.charsym.charTableAlternating
OrbitAl.charsym.charTableWreathSymmetric
OrbitAl.charsym.charTableCyclic
OrbitAl.charsym.charTableImprimitive
```
