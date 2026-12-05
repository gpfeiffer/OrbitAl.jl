# Cyclotomic Numbers

!!! note
    This is an on-demand module. Load it with `using OrbitAl.cyclotomics`.

A cyclotomic number is a rational linear combination of roots of unity
``E(n) = e^{2\pi i/n}``, the kind of number that character values are.  The
roots ``E(n)^i``, ``0 \le i < n``, span the field ``\mathbb{Q}(E(n))``, of
dimension ``\varphi(n)``, so they are linearly dependent.  As in GAP, a
cyclotomic is written in the **Zumbroich basis**: the roots ``E(n)^i`` such
that, for each prime ``p`` dividing ``n``, with ``q`` the ``p``-part of ``n``
and ``i = aq + b(n/q)``, ``b`` is not in

* ``[q/2 \,..\, q-1] \bmod q``, if ``p = 2``,
* ``[-(q/p-1)/2 \,..\, (q/p-1)/2] \bmod q``, if ``p`` is odd.

Writing a cyclotomic in this basis is a **linear Union-Find** (see
[Union-Find](unionfind.md)).  The roots are the positions, and the relations
``\sum_{j=0}^{p-1} E(n)^{i + jn/p} = 0``, one for each prime ``p`` dividing
``n`` and each coset of ``\langle n/p \rangle`` in ``\mathbb{Z}/n``, are
solved for the roots outside the basis, which become inactive.  A root
``E(n)^k`` outside the basis because of ``p`` has the parent
``E(n)^k = -\sum_{j=1}^{p-1} E(n)^{k + jn/p}``, whose roots are in the
basis as far as ``p`` is concerned and, for every other prime, exactly where
``E(n)^k`` is.  So each step of `find` removes a prime, `find` stops in any
order, all pivots are ``-1``, and the parents need not be stored: they are
computed, without polynomial arithmetic.

Each cyclotomic is then kept in the smallest field ``\mathbb{Q}(E(n))``
that contains it; that ``n`` is its [`conductor`](@ref
OrbitAl.cyclotomics.conductor).  So its representation is unique, `==` is a
comparison of the stored data, and a rational is a cyclotomic of conductor
1.  The arithmetic and the printing follow GAP's (`src/cyclotom.c`), and the
results agree with GAP 4.15.1.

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

M. Zumbroich, *Grundlagen der Kreisteilungskörper und deren Implementation
in CAS*, Diplomarbeit, RWTH Aachen, 1989.

---

## Type and Functions

```@docs
OrbitAl.cyclotomics.Cyc
OrbitAl.cyclotomics.E
OrbitAl.cyclotomics.ER
OrbitAl.cyclotomics.EI
OrbitAl.cyclotomics.EB
OrbitAl.cyclotomics.EC
OrbitAl.cyclotomics.conductor
OrbitAl.cyclotomics.isrational
OrbitAl.cyclotomics.zumbroichBase
OrbitAl.cyclotomics.coefficients
OrbitAl.cyclotomics.galois
OrbitAl.cyclotomics.galoisOrbit
OrbitAl.cyclotomics.starCyc
OrbitAl.cyclotomics.quadratic
OrbitAl.cyclotomics.inv(::OrbitAl.cyclotomics.Cyc)
```
