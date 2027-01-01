# Characters of Coxeter Groups

[`charTableCoxeter`](@ref) gives the character table of a finite Coxeter
group with minimal length representatives of the classes, and with the usual
names ``φ_{d,b}`` of the characters: ``d`` is the degree, and ``b`` the
least ``k`` for which the character occurs in the symmetric power ``S^k V``
of the reflection representation ``V``.  The symmetric powers come from the
exterior ones, by ``S^k = \sum_{i ≥ 1} (-1)^{i-1} Λ^i S^{k-i}``.

The character tables of the Weyl groups of type ``E`` are built without
listing elements, from characters (see [Irreducibles from
Characters](charlattice.md)).  For them, [`charTableE`](@ref) takes the classes
from [`coxeterClassHead`](@ref) (minimal length representatives, and the
class of any element by `coxeterMinRep`), the exterior powers of the
reflection representation ([`exteriorPowers`](@ref)), the last of which is
the sign character, and the characters
induced from a reflection subgroup of maximal rank, from the extended
Dynkin diagram: ``S_6 × S_2`` for ``E_6``, ``S_8`` for ``E_7``, and
``W(E_7) × W(A_1)`` and ``S_9`` for ``E_8``, with the tables of
[`charTableSymmetric`](@ref OrbitAl.charsym.charTableSymmetric) and of
``E_7``.

This module is loaded on demand, with `using OrbitAl.charweyl`.

```@docs
OrbitAl.charweyl.coxeterClassHead
OrbitAl.charweyl.exteriorPowers
OrbitAl.charweyl.charTableE
OrbitAl.charweyl.charTableCoxeter
```
