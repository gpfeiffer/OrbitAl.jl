# Streets and Descent Algebras

The alleys of a finite Coxeter group ``W`` with simple reflections ``S`` are
the paths in the Hasse diagram of the power set of ``S``; the streets are the
orbits of a conjugation action of the free monoid ``S^*`` on the alleys.  The
streets span the street algebra ``\Xi``, a path algebra, which maps onto
Solomon's descent algebra ``\Sigma(W)`` by the anti-homomorphism ``\Delta``.
See G. Pfeiffer, *A quiver presentation for Solomon's descent algebra*,
Adv. Math. 220 (2009) 1428--1465.

Everything is combinatorial: from ``W`` only the opposition involutions
``s \mapsto w_J s w_J`` of the parabolic subsets ``J`` are used.  Subsets are
bit masks, and the alleys are numbered without a table.  The rank can be at
most 11; type ``D_9`` has ``2\,681\,216`` alleys.

This module is loaded on demand, with `using OrbitAl.streets`.

```@docs
OrbitAl.streets.StreetSystem
OrbitAl.streets.nrAlleys
OrbitAl.streets.nrStreets
OrbitAl.streets.nrShapes
OrbitAl.streets.shapeReps
OrbitAl.streets.xiQuiver
OrbitAl.streets.descentQuiver
OrbitAl.streets.descentPresentation
```
