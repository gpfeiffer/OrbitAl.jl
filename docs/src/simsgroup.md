# Schreier-Sims Groups

This module is the code of Part 5 of the notebooks: the Schreier-Sims
algorithm, which computes a stabilizer chain with a strong generating set, and
backtrack search through the elements of a group along such a chain.  The
chain is recursive: each `Link` holds the next one, for the stabilizer of its
base point, as in the recursion of `sizeOfGroup` for a `PermGp`.  A `SimsGp`
is a permutation group together with its stabilizer chain, for fast size
computations and membership tests without enumerating its elements.

Each link keeps a transversal, one element for each point of its orbit.
For long orbits this is most of the memory: about 15 GiB for ``Fi_{23}``
on 31671 points.  With `schreier_sims(gens, id; tree = true)` a link keeps
a Schreier tree instead, a labelled forest of the orbit (see
[Union-Find](@ref)), and multiplies out a transversal element when it is
needed: there the chain takes 17 MiB, and its computation about twice the
time.

The Schreier-Sims algorithm sifts every Schreier generator, most of them
to the identity.  With `schreier_sims(gens, id; random = k, order = n)` it
sifts random elements instead, and adds those that do not sift through.
This is correct for a simple reason: the products of transversal elements
along a chain are distinct elements of the group, so the product of the
orbit lengths never exceeds the group order, and it reaches it only if
every element sifts through.  A residue that is not the identity always
makes the chain larger: its base image is new at the link where it
stopped, or it fixes the whole base and starts a new link.  So a chain
that reaches a known group order `n` is complete; without one, `k` random
elements in a row that sift through make a wrong answer unlikely: a residue
is added to every link up to the one where it stopped, so the orbits are
closed under the generators, and then at most half of the elements sift
through an incomplete chain.  For ``Fi_{23}`` on 31671 points, with
`tree = true`, this takes 0.3 s instead of 16 minutes.

This module is loaded on demand, with `using OrbitAl.simsgroup`.

---

## Stabilizer Chains

```@docs
OrbitAl.simsgroup.Link
OrbitAl.simsgroup.sift
OrbitAl.simsgroup.liftBase
OrbitAl.simsgroup.lexMin
OrbitAl.simsgroup.add!
OrbitAl.simsgroup.schreier_sims
OrbitAl.simsgroup.base
OrbitAl.simsgroup.strong_gens
OrbitAl.simsgroup.ChainIndex
OrbitAl.simsgroup.chainDigits
OrbitAl.simsgroup.chainElement
```

---

## Groups

```@docs
OrbitAl.simsgroup.ASimsGp
OrbitAl.simsgroup.SimsGp
OrbitAl.simsgroup.stabChain
```

The functions `sizeOfGroup`, `memberOfGroup` and `randomGroupElement` work on
a stabilizer chain.  For an `ASimsGp`, such as a `SimsGp` or a `CoxeterGp`, they
use its chain, and `size(G)`, `in(g, G)` and `rand(G)` call them.

```@docs
OrbitAl.permgroup.sizeOfGroup(::Nothing)
OrbitAl.permgroup.memberOfGroup(::Union{Nothing, OrbitAl.simsgroup.Link}, ::Any)
OrbitAl.permgroup.randomGroupElement(::Nothing, ::Any)
```

---

## Backtrack Search

```@docs
OrbitAl.simsgroup.backtrack
OrbitAl.simsgroup.subgp_gens
Base.intersect(::OrbitAl.simsgroup.ASimsGp, ::OrbitAl.simsgroup.ASimsGp)
```

---

## Action Homomorphisms

```@docs
OrbitAl.simsgroup.ActionHom
OrbitAl.simsgroup.action_hom
OrbitAl.simsgroup.image
OrbitAl.simsgroup.preimage
OrbitAl.simsgroup.kernel(::OrbitAl.simsgroup.ActionHom)
```

---

## Sylow Subgroups

```@docs
OrbitAl.simsgroup.centralizer
OrbitAl.simsgroup.conjugator
OrbitAl.simsgroup.classReps
OrbitAl.simsgroup.classRepsWithProgram
OrbitAl.simsgroup.ClassProgram
OrbitAl.simsgroup.classOf
OrbitAl.simsgroup.powerMaps
OrbitAl.simsgroup.sylowSubgroup(::OrbitAl.simsgroup.ASimsGp, ::Int)
```
