# Cosets

This module provides a `Coset` type and orbit-based enumeration of right cosets
of a subgroup. Two cosets are identified by testing whether their representatives
differ by an element of the subgroup.

This module is loaded on demand, with `using OrbitAl.coset`.

---

## Types

```@docs
OrbitAl.coset.Coset
```

---

## Enumeration

```@docs
OrbitAl.coset.cosets
```
