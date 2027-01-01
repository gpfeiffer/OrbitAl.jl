# Weyl Groups of Type E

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
```
