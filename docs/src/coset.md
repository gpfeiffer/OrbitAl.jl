# Cosets

This module provides a `Coset` type and orbit-based enumeration of the right
cosets of a subgroup.  A coset is represented by its lexicographically
smallest element, found along a stabilizer chain of the subgroup.  Two cosets
are equal if their subgroups are equal and their smallest elements agree.
Cosets are hashed by that element, so `cosets` finds repeats by looking them
up, without comparing each coset with all the others.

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
