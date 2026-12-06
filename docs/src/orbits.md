# Orbits

This module provides orbit computation algorithms and standard group actions, with options to record word paths, Schreier trees, coset representatives, stabilizers, and more.

---

## Basic Orbit Computation

```@docs
OrbitAl.orbits.orbit
OrbitAl.orbits.orbitl
```

---

## Actions

Action functions passed as the `under` argument to orbit functions:

```@docs
OrbitAl.orbits.onPoints
OrbitAl.orbits.onRight
OrbitAl.orbits.onPairs
OrbitAl.orbits.onSets
OrbitAl.orbits.Perm(::Any, ::Any, ::Function)
OrbitAl.orbits.onWords
```

---

## Orbit Variants

These return richer data structures tracking more information about the orbit:

```@docs
OrbitAl.orbits.orbit_with_words
OrbitAl.orbits.orbit_with_dist
OrbitAl.orbits.orbit_with_tree
OrbitAl.orbits.orbit_with_transversal
OrbitAl.orbits.orbit_with_stabilizer
OrbitAl.orbits.orbit_with_schreier
OrbitAl.orbits.orbit_with_edges
OrbitAl.orbits.orbit_with_images
```

---

## Multivalued Actions

An operator need not be a map: `kids(y, a)` may return several images at
once. A graph is the case of a single operator, and an action the case where
every list has one element.

```@docs
OrbitAl.orbits.orbit_with_kids
```

---

## Orbit with Full Data

These compute the orbit together with words, coset representatives, and a
complete generator image table:

```@docs
OrbitAl.orbits.orbit_and_more
OrbitAl.orbits.orbit_and_data
```

---

## Item Nodes

An `Item` wraps an orbit element with attached metadata and successor links,
supporting a more object-oriented style of orbit computation:

```@docs
OrbitAl.orbits.Item
OrbitAl.orbits.orbit_with_data
```

---

## Multiple Starting Points

For cases where orbit computation begins from a set of starting points:

```@docs
OrbitAl.orbits.orbitx
OrbitAl.orbits.orbitx_with_words
OrbitAl.orbits.orbitx_with_dist
OrbitAl.orbits.orbitx_with_edges
```

---

## Utility

```@docs
OrbitAl.orbits.edges_from_images
```

---

## Data Type: `Orbit`

```@docs
OrbitAl.orbits.Orbit
```
