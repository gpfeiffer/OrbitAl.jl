# Cyclotomic Numbers

A cyclotomic number is a rational linear combination of roots of unity
``E(n) = e^{2\pi i/n}``, the kind of number that character values are.  The
roots ``E(n)^k``, ``0 \le k < n``, span the field ``\mathbb{Q}(E(n))``, of
dimension ``\varphi(n)``, so they are linearly dependent.  As in GAP, a
cyclotomic is written in the **Zumbroich basis**: the roots ``E(n)^k`` such
that, for each prime ``p`` dividing ``n``, with ``q`` the ``p``-part of ``n``
and ``k = aq + b(n/q)``, ``b`` is not in

* ``[q/2 \,..\, q-1] \bmod q``, if ``p = 2``,
* ``[-(q/p-1)/2 \,..\, (q/p-1)/2] \bmod q``, if ``p`` is odd.

Writing a cyclotomic in this basis is a **linear Union-Find** (see
[Union-Find](unionfind.md)).  The roots are the positions, and the relations
``\sum_{j=0}^{p-1} E(n)^{k + jn/p} = 0``, one for each prime ``p`` dividing
``n`` and each coset of ``\langle n/p \rangle`` in ``\mathbb{Z}/n``, are
solved for the roots outside the basis, which become inactive.  A root
``E(n)^k`` outside the basis because of ``p`` has the parent
``E(n)^k = -\sum_{j=1}^{p-1} E(n)^{k + jn/p}``, whose roots are in the
basis as far as ``p`` is concerned and, for every other prime, exactly where
``E(n)^k`` is.  So each step of `find` removes a prime, `find` stops in any
order, all pivots are ``-1``, and the parents need not be stored: they are
computed, without polynomial arithmetic.  The details are in
[The Zumbroich basis by linear Union-Find](@ref) below.

Each cyclotomic is then kept in the smallest field ``\mathbb{Q}(E(n))``
that contains it; that ``n`` is its [`conductor`](@ref
OrbitAl.cyclotomics.conductor).  So its representation is unique, `==` is a
comparison of the stored data, and a rational is a cyclotomic of
conductor 1.  The arithmetic and the printing follow GAP's
(`src/cyclotom.c`), and the results agree with GAP 4.15.1.

This module is loaded on demand, with `using OrbitAl.cyclotomics`.

M. Zumbroich, *Grundlagen der Kreisteilungskörper und deren Implementation
in CAS*, Diplomarbeit, RWTH Aachen, 1989.

```jldoctest
julia> using OrbitAl.cyclotomics

julia> E(9)
-E(9)^4-E(9)^7

julia> (E(8) - E(8)^3)^2
2

julia> x = E(3) - E(4);

julia> x / (1 + E(5))
-E(60)^7-E(60)^11-E(60)^31-E(60)^32-E(60)^47-E(60)^56

julia> y = E(5) + conj(E(5))
E(5)+E(5)^4

julia> y^2 + y
1

julia> ER(5) == 2y + 1
true
```

---

## The Zumbroich basis by linear Union-Find

This section explains how the module uses the idea of linear Union-Find
without calling the [Union-Find](unionfind.md) module.

### The setting

The roots ``E(n)^k``, ``k = 0, \dots, n-1``, are the positions.  They span
``\mathbb{Q}(E(n))``, but only ``\varphi(n)`` of them are independent.  The
dependencies come from one relation for each prime ``p`` dividing ``n`` and
each coset of ``\langle n/p \rangle`` in ``\mathbb{Z}/n``:

```math
E(n)^k + E(n)^{k + n/p} + \dots + E(n)^{k + (p-1)n/p} = 0,
```

that is, ``1 + E(p) + \dots + E(p)^{p-1} = 0`` times ``E(n)^k``.  In linear
Union-Find, each relation is solved for one of its positions.  That position
becomes inactive (dead), and its parent is the rest of the relation:

```math
E(n)^k = -\sum_{j=1}^{p-1} E(n)^{k + jn/p}.
```

The active positions are the basis, and `find` replaces dead positions by
their parents until none are left.

### The basis is fixed in advance

In the Union-Find module, [`unite!`](@ref OrbitAl.unionfind.unite!) chooses
the position to solve for as the relations arrive.  Here the Zumbroich basis
fixes the choice beforehand.  For each prime ``p`` with ``p``-part ``q``,
write ``k = aq + b(n/q)`` (by the Chinese remainder theorem).  The position
``k`` is dead for ``p`` if ``b`` lies in

* ``[q/2 \,..\, q-1]``, for ``p = 2``,
* ``[-(q/p-1)/2 \,..\, (q/p-1)/2] \bmod q``, for odd ``p``.

The internal `isdead(k, p, q, w)` tests this, with ``w = (n/q)^{-1} \bmod q``
computed once per ``n`` (`pqw(n)`).  For example, for ``n = 3`` the position
0 is dead with parent ``\{1, 2\}``: ``1 = -E(3) - E(3)^2``, which is why
`coefficients(Cyc(1), 3)` is `[0, -1, -1]`.

### Why no `unite!` or `echelon!` is needed

Two facts about this choice make the relations already solved.

1. **Each relation has exactly one dead position for its prime.**  The coset
   ``\{k + jn/p\}`` moves ``b`` in steps of ``q/p`` mod ``q``.  The dead set
   is a run of ``q/p`` consecutive residues (``\{0\}`` when ``q = p``, the
   upper half when ``p = 2``), so each coset meets it exactly once.  The
   other positions of the relation are active for ``p``.
2. **A parent step for ``p`` leaves every other prime alone.**  For another
   prime ``p'``, ``n/p`` is a multiple of its ``p'``-part ``q'``, so the
   coordinate ``b'`` does not change.  The positions of the parent are dead
   or active for ``p'`` exactly as ``k`` is.

So each step of `find` removes one prime from the primes a position is dead
for, and `find` stops after at most one step per prime, in any order.  Every
pivot is ``-1``, a unit in ``\mathbb{Z}``, so all of this works over the
integers, without denominators, and no relation is ever combined with
another.

### Parents are computed, not stored

There is no parent table; two functions compute what one would hold.

| Linear Union-Find (`unionfind.jl`)            | `cyclotomics.jl`                                                         |
|:----------------------------------------------|:-------------------------------------------------------------------------|
| `haskey(parent, k)`: is `k` inactive?         | `isdead(k, p, q, w)`                                                     |
| `parent[k]`: the vector replacing ``e_k``     | `parent(n, k, p)`: the other ``p - 1`` positions of the coset, each with coefficient ``-1`` |
| `unite!` chooses the pivot                    | the Zumbroich basis fixes it in advance                                  |
| `find(parent, v)`                             | `findroot` (one root) or `find!` (a dense vector)                        |

### Two versions of `find`

**`findroot(n, k)` handles one root, with the path fully compressed.**  If
``k`` is dead for the primes ``p_1, \dots, p_r``, all the steps can be taken
at once, because by fact 2 they do not interfere:

```math
E(n)^k = (-1)^r \sum E(n)^{k + j_1 n/p_1 + \dots + j_r n/p_r},
\qquad 1 \le j_i < p_i.
```

This is what Jean Michel's `Elist` in CyclotomicNumbers.jl does.  The result,
a sign and a sorted list of positions, is remembered in a table per ``n``,
which plays the role of path compression: each root is resolved only once.
Each task has its own tables (`tables`), so cyclotomics can be used in
several threads.

**`find!(acc, n)` handles a dense vector over ``0, \dots, n-1``, prime by
prime.**  For each prime ``p``, it moves the coefficient of every dead
position onto that position's parent.  By fact 1 the parent's positions are
active for ``p``, so the pass for ``p`` never comes back to them.  This is
GAP's `ConvertToBase`.

### How the arithmetic uses them

Everything that makes a cyclotomic from arbitrary terms ``(k, c)``, meaning
``c E(n)^k``, goes through the internal `cyclotomic(T, n, terms, len)`, which
picks one of the two:

* **many terms** (``4 \cdot len \ge n``): `dense` adds the terms up in a
  vector, and `fromdense!` runs `find!` once on the total, so each dead
  position is replaced only once, however many terms landed on it;
* **few terms**: `addroot!` looks up `findroot` for each term and pushes the
  resulting basis terms, and `compact!` sorts them and adds up equal
  positions.

Its callers:

* **`+` and `*` for different conductors** write both operands in
  ``\mathbb{Q}(E(\mathrm{lcm}))`` and pass their terms (all pairwise
  products, for `*`) to `cyclotomic`;
* **`+` for equal conductors** needs no `find`: both operands are already in
  the same basis, so `merge2` merges the two sorted lists;
* **[`galois`](@ref OrbitAl.cyclotomics.galois)** permutes the exponents,
  which may land on dead positions, and passes the result to `cyclotomic`;
* **[`E`](@ref OrbitAl.cyclotomics.E)**, the ATLAS irrationalities
  ([`EB`](@ref OrbitAl.cyclotomics.EB), [`EC`](@ref OrbitAl.cyclotomics.EC),
  …) and [`coefficients`](@ref OrbitAl.cyclotomics.coefficients) also go
  through `find`.

### `lower`: undoing a parent step

The result of `find` is unique in ``\mathbb{Q}(E(n))``, but a value must also
be stored in its smallest field, so that `==` can compare the stored data.
The internal `lower` does this in two steps.

* **The gcd step:** if every exponent is divisible by ``g``, then
  ``E(n)^{gk} = E(n/g)^k``.
* **`collapse`** runs a parent step backwards.  Take a prime ``p`` with
  ``p^2`` not dividing ``n``, and suppose the terms are complete parent sets
  ``\{k + jn/p : j = 1, \dots, p-1\}``, each with a constant coefficient
  ``c``.  Then each set is ``-c E(n)^k``, for the dead root ``k`` it
  replaced.  Since ``k \equiv 0 \bmod p``, that root lies in
  ``\mathbb{Q}(E(n/p))``.  Each set is checked at its smallest member, by
  binary search.

### Relation to the Union-Find module

This is the same idea as the linear [`find`](@ref OrbitAl.unionfind.find) of
the Union-Find module, with three changes: the parents are computed, not
stored; `findroot` takes the steps for all dead primes at once and remembers
the result; and `find!` works in place on a dense vector.  The connection is
checked, not shared: the test suite builds a computed parent table,
`ZumbroichParent`, an `AbstractDict` that the Union-Find `find` accepts, and
checks `findroot` and `find!` against that `find` on it.

---

## Type and Functions

```@docs
OrbitAl.cyclotomics.Cyc
OrbitAl.cyclotomics.E
OrbitAl.cyclotomics.ER
OrbitAl.cyclotomics.EI
OrbitAl.cyclotomics.EB
OrbitAl.cyclotomics.EC
OrbitAl.cyclotomics.ED
OrbitAl.cyclotomics.EE
OrbitAl.cyclotomics.EF
OrbitAl.cyclotomics.EG
OrbitAl.cyclotomics.EH
OrbitAl.cyclotomics.conductor
OrbitAl.cyclotomics.isrational
OrbitAl.cyclotomics.zumbroichBase
OrbitAl.cyclotomics.coefficients
OrbitAl.cyclotomics.galois
OrbitAl.cyclotomics.galoisOrbit
OrbitAl.cyclotomics.starCyc
OrbitAl.cyclotomics.quadratic
OrbitAl.cyclotomics.inv(::OrbitAl.cyclotomics.Cyc)
Base.ComplexF64(::OrbitAl.cyclotomics.Cyc)
```
