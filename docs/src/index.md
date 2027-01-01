# OrbitAl.jl

Welcome to the documentation for `OrbitAl.jl`, a Julia package for working with permutations and orbits in a simple and composable way, and for the algorithms built on them: permutation groups and stabilizer chains, Coxeter groups and Hecke algebras, cyclotomic numbers and character tables, coset and vector enumeration.

This package is developed, documented and tested with Claude Code.

## Core modules

Loaded automatically with `using OrbitAl`:

- [Permutations](permutation.md)
- [Orbits](orbits.md)
- [Permutation Groups](permgroup.md)
- [Plotting](plotting.md)

## On-demand modules

Load explicitly, e.g. `using OrbitAl.syt`:

- [Coxeter Groups](coxeter.md) — `using OrbitAl.coxeter`
- [Schreier-Sims Groups](simsgroup.md) — `using OrbitAl.simsgroup`
- [Standard Young Tableaux](syt.md) — `using OrbitAl.syt`
- [Cosets](coset.md) — `using OrbitAl.coset`
- [Involutions](involution.md) — `using OrbitAl.involution`
- [Modular Arithmetic](modn.md) — `using OrbitAl.modn`
- [Cyclotomic Numbers](cyclotomics.md) — `using OrbitAl.cyclotomics`
- [Character Tables](chartab.md) — `using OrbitAl.chartab`
- [Symmetric Groups, Wreath Products, G(r, p, n)](charsym.md) — `using OrbitAl.charsym`
- [Irreducibles from Characters](charlattice.md) — `using OrbitAl.charlattice`
- [Characters of Coxeter Groups](charweyl.md) — `using OrbitAl.charweyl`
- [Sparse Vectors](sparsevec.md) — `using OrbitAl.sparsevec`
- [Union-Find](unionfind.md) — `using OrbitAl.unionfind`
- [Trees: BFS and DFS](bfsdfs.md) — `using OrbitAl.bfsdfs`
- [Hecke Algebras](hecke.md) — `using OrbitAl.hecke`
- [Streets and Descent Algebras](streets.md) — `using OrbitAl.streets`
- [Forests and the Descent Algebra of the Symmetric Group](forests.md) — `using OrbitAl.forests`
- [Prefix Algebras](palg.md) — `using OrbitAl.palg`
- [Linear Orbit Algorithms](linear.md) — `using OrbitAl.linear`
- [Coset Enumeration](enumerator.md) — `using OrbitAl.enumerator`, with example presentations in `OrbitAl.presentations`
- [Vector Enumeration](vecenum.md) — `using OrbitAl.vecenum`
- [Example Groups](data.md) — `using OrbitAl.presentations`, `using OrbitAl.permgroups`

## Installation

OrbitAl is registered in Julia's General registry and needs Julia
1.10 or later:

```julia
using Pkg
Pkg.add("OrbitAl")
```

or `] add OrbitAl` at the REPL.  The development version, from the
`main` branch on GitHub:

```julia
Pkg.add(url="https://github.com/gpfeiffer/OrbitAl.jl")
```

## Features

### Core (`using OrbitAl`)

- **Permutations** — `Perm` with composition `*`, inversion `inv`, powers and conjugation `^`, cycles, shape, sign and order.
- **Orbit engine** — the BFS orbit algorithm in many variants: with words, distances, trees, transversals, stabilizers, Schreier generators, edges, images, and from several starting points (`orbitx`).
- **Standard actions** — `onPoints`, `onRight`, `onSets`, `onPairs`, `onWords`, ready to use or compose.
- **Permutation groups** — `PermGp`: elements, conjugacy classes, subgroups, closure, normalizers, intersections, block systems and primitivity, membership and random elements.

### On demand (`using OrbitAl.<module>`)

- **Schreier-Sims groups** (`simsgroup`) — `SimsGp` with a stabilizer chain: size and membership without listing the elements, backtrack search, centralizers, conjugators, class representatives, Sylow subgroups, intersections and action homomorphisms.
- **Coxeter groups** (`coxeter`, `involution`) — `CoxeterGp` from a Cartan matrix: root systems, reflections, length, reduced words, parabolic subgroups and transversals, Poincaré polynomials, conjugacy classes by minimal length representatives, cyclic shifts, and classes of involutions.
- **Hecke algebras** (`hecke`) — `HeckeAlg` and `HElt`: Iwahori-Hecke algebras of finite Coxeter groups in the basis `T_w`, without storing the group elements, so `W` can be as large as E8.
- **Prefix algebras** (`palg`) — `PAlg`: algebras free over a commutative ring, on a prefix-closed basis of words, with both multiplication tables stored and a minimal polynomial per generator.
- **Streets and descent algebras** (`streets`) — the street algebra of a finite Coxeter group and a presentation of Solomon's descent algebra as a quiver with relations.
- **Forests** (`forests`) — the quiver presentation of the descent algebra of the symmetric group after Bishop and Pfeiffer, on compositions, without alleys.
- **Cyclotomic numbers** (`cyclotomics`) — `Cyc`: exact cyclotomic numbers in the Zumbroich basis, as in GAP, with Galois conjugates, square roots `ER` and the ATLAS irrationalities `EB`, …, `EH`.
- **Character tables** (`chartab`, `charsym`, `charlattice`, `charweyl`) — the character table of a permutation group by the Dixon-Schneider method; the tables of symmetric and alternating groups and of wreath products `G wr S_n` (including `G(r, 1, n)`) by the Murnaghan-Nakayama formula, and of `G(r, p, n)` from `G(r, 1, n)` by Clifford theory; of dihedral and other finite Coxeter groups, with the characters named `φ{d,b}`; and tables built from characters alone, by induction, reduction and LLL, as for the Weyl groups of type E.
- **Union-Find** (`unionfind`) — for equivalence relations, as a forest, and for linear relations between basis vectors (linear Union-Find), with unit pivots when the coefficients come from a ring.
- **Linear algebra** (`linear`, `sparsevec`, `modn`) — spinning (the linear orbit algorithm) and the MeatAxe with Norton's irreducibility test; sparse vectors `SparseVec`; the residues `Zn{n}` modulo `n`, a field if `n` is prime.
- **Coset enumeration** (`enumerator`) — a Todd-Coxeter coset enumerator, `coset_table`, from the orbit algorithm, Union-Find and relation variants, and the Reidemeister-Schreier method for presentations of subgroups.
- **Cosets** (`coset`) — `Coset` and `cosets`: the right cosets of a subgroup, as an orbit.
- **Vector enumeration** (`vecenum`) — a vector enumerator after Linton for modules of Hecke algebras, such as those induced from parabolic subalgebras, and of other algebras given by generators and relations.
- **Combinatorics** (`syt`, `bfsdfs`) — partitions and partition tuples, compositions and subsets, standard Young tableaux; BFS and DFS on trees.
- **Example groups** (`permgroups`, `presentations`) — the Mathieu groups, the Rubik's cube group and a few group presentations.
- **Visualization** — `D3Graph`: action graphs, Cayley graphs and Hasse diagrams drawn by D3.js, inline in a notebook or as a web page, with zoom, tooltips, a legend by generator, and canvas drawing for thousands of nodes; `plot_edges` by GraphPlot (with `Graphs` and `GraphPlot` loaded).

## Usage

### Permutations and orbits

```julia
using OrbitAl

p = Perm([2, 3, 1])          # 3-cycle
p * inv(p) == one(p)         # true
shape(p), order(p)           # ([3], 3)

s = Perm([2, 1, 3, 4])       # transposition (1 2)
t = Perm([2, 3, 4, 1])       # 4-cycle (1 2 3 4)
orbit([s, t], 1, onPoints)   # [1, 2, 3, 4]
```

### Stabilizer chains

```julia
using OrbitAl, OrbitAl.simsgroup, OrbitAl.permgroups

size(SimsGp(permgroups.cube, Perm(48)))   # 43252003274489856000, the Rubik's cube group
M24 = SimsGp(permgroups.m24, Perm(24))
length(classReps(M24).reps)               # 26 conjugacy classes
```

### Coxeter groups

```julia
using OrbitAl, OrbitAl.coxeter

W = CoxeterGp(cartanMat("A", 3))   # the symmetric group S4 as a Coxeter group
sizeOfGroup(W)                     # 24
length(coxeterConjugacyClasses(W))   # 5, one for each partition of 4
```

### Cyclotomic numbers and character tables

```julia
using OrbitAl, OrbitAl.cyclotomics, OrbitAl.chartab, OrbitAl.charsym, OrbitAl.permgroups

E(3) + E(4)                  # E(12)^4-E(12)^7-E(12)^11
ER(5) == 2 * EB(5) + 1       # true
inv(E(5) + 2)                # -8/11*E(5)-4/11*E(5)^2-6/11*E(5)^3-5/11*E(5)^4

t = charTable(PermGp(permgroups.m11, Perm(11)))    # Dixon-Schneider, printed as GAP does
charTableSymmetric(20)                             # 627 classes, by Murnaghan-Nakayama
```

The script `scripts/chartabM24.jl` in the repository builds the character table of M24 from characters alone, without listing its 244823040 elements.

### Coset and vector enumeration

```julia
using OrbitAl, OrbitAl.presentations, OrbitAl.enumerator

T = coset_table(presentations.G12, presentations.G12.sbgp)
T.active                     # 24 cosets
sizeOfGroup(PermGp(T))       # 48: the order of the group acting on them

using OrbitAl.vecenum, OrbitAl.coxeter, OrbitAl.hecke

q = 2//1
H = HeckeAlg(CoxeterGp(cartanMat("A", 2)), q)          # H_J, for J = {1, 2}
V = vector_enum(presentations.A3, q, [1, 2], [Tw(H, 1), Tw(H, 2)])
length(active_cosets(V))     # 4 = |W : W_J|
```
