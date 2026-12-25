# Character Tables from Characters

A character table can be built without listing the elements of the group,
from its classes (their lengths and power maps, a [`ClassHead`](@ref)) and
some characters: induced from subgroups with known tables
([`induced`](@ref), [`inducedCyclic`](@ref)), tensor products and
[`symmetrizations`](@ref).  [`irreducibles`](@ref) reduces them by the
irreducibles found so far, anything of norm 1 being one up to sign, and
when that stalls, it reduces the lattice they span by LLL, whose vectors of
norm 1 are irreducibles again.  The lattice step needs a Z-basis of the
span of all the characters, not of an independent subset, which may span a
sublattice of larger index.  This is the approach of the character table
functions of GAP (`InducedCyclic`, `Reduced`, `Tensored`, `LLL`), here for
rational characters as `Int` vectors.

The reduction itself, the internal `sweep!` and `latticeRound!`, also takes
characters with irrational values, as vectors of cyclotomics `Cyc{Int}`: an
irreducible is then added together with its Galois conjugates.  The script
`scripts/chartabM24.jl` finds the table of ``M_{24}`` in this way.

For the Weyl groups of type ``E``, [`charTableE`](@ref) takes the classes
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
OrbitAl.charweyl.ClassHead
OrbitAl.charweyl.scalarProduct
OrbitAl.charweyl.inducedCyclic
OrbitAl.charweyl.induced
OrbitAl.charweyl.symmetrizations
OrbitAl.charweyl.irreducibles
OrbitAl.charweyl.coxeterClassHead
OrbitAl.charweyl.exteriorPowers
OrbitAl.charweyl.charTableE
```
