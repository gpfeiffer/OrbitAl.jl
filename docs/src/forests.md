# Forests and the Descent Algebra of the Symmetric Group

!!! note
    This is an on-demand module. Load it with `using OrbitAl.forests`.

For the symmetric group ``S_n``, M. Bishop and G. Pfeiffer, *On the quiver
presentation of the descent algebra of the symmetric group*, J. Algebra 383
(2013) 212--231, replace the alleys and streets of
[Streets and Descent Algebras](streets.md) by forests of binary trees, and
show that the quiver of ``\Sigma(S_n)`` has the partitions of ``n`` as
vertices, with an arrow for each way of splitting a part of a partition into
two distinct parts.  A path splits parts one at a time, and its image in
``\Sigma(S_n)`` is computed on compositions of ``n``: each split of a part
``a + b`` into ``a`` and ``b`` replaces that letter of a word by the Lie
bracket ``ab - ba``.  No alleys are listed, so ``n`` can be larger than with
[`StreetSystem`](@ref OrbitAl.streets.StreetSystem).

```@docs
OrbitAl.forests.symmetricPresentation
```
