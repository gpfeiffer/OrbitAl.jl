# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Commands

```bash
# Run all tests
julia --project -e 'using Pkg; Pkg.test("OrbitAl")'

# Run a single test file interactively
julia --project test/runtests.jl

# Build documentation locally
julia --project=docs docs/make.jl

# Start Julia REPL with the package loaded
julia --project -e 'using OrbitAl'
```

## Architecture

OrbitAl.jl is a Julia package for computational group theory and orbit algorithms. The architecture layers cleanly from primitives to applications:

**Foundation layer**
- `permutation.jl` — `Perm` struct (stored as `Vector{Int}` of images). All permutation arithmetic: `*`, `inv`, `^` (conjugation), cycles, sign, order. The `^` operator is overloaded for point/set/word actions.
- `orbits.jl` — The core BFS orbit engine with ~10 variants: `orbit`, `orbitl`, `orbit_with_words`, `orbit_with_tree`, `orbit_with_transversal`, `orbit_with_stabilizer`, `orbit_with_images`, `orbit_with_edges`. Standard actions (`onPoints`, `onRight`, `onSets`, `onPairs`, `onWords`) live here.

**Group layer** (depends on permutation + orbits)
- `permgroup.jl` — `APermGp`, the abstract type: subtypes provide `sizeOfGroup`, `memberOfGroup`, `randomGroupElement`, and get `size`/`in`/`rand` and the generic algorithms (elements, closure, conjugacy classes, subgroups). `PermGp` struct: those three by the recursive orbit-stabilizer method of Part 1. `conjClasses` (as `Orbit`s, sorted, identity first) from the internal `elementClasses` (both its methods, here and for `ASimsGp`, end in `conjugacyClasses`: Union-Find on the element numbers, each element united with its conjugates by the generators, computed into one buffer and numbered by a given function, then `classNumbers`): the classes as element lists plus a `Dict` element => class number, in one linear pass along the elements by `orbitl`, each new element's class its orbit under conjugation. Also `isPrimePower`, `zuppos`, and `intersect` (extending `Base.intersect`/`∩`) for orbit-stabilizer group intersection. Built on top of orbit algorithms.
- `simsgroup.jl` — the code of Part 5 of the notebooks: `Link` (a recursive chain: each link holds the `next`, `nothing` at the end), `sift`, `add!`, `schreier_sims` (stabilizer chains with a strong generating set), `backtrack` and `subgp_gens` (backtrack search), `ASimsGp <: APermGp`, the abstract type of groups with a stabilizer chain (`stabChain`), on which `sizeOfGroup`, `memberOfGroup`, `randomGroupElement` and `intersect` use the chain, and `SimsGp`, a group together with its chain.  `ChainIndex` numbers the elements by the chain (mixed radix of the transversal positions found by sifting, with the inverse transversal elements as image lists: no hashing), and `element` inverts it; `elements` lists them all in that order in place (a partial product per level, one product per element); `elementClasses(G::ASimsGp)` uses it in place of the dictionary, with a `ClassMap` (element => class number via its number) as the class map, so `charTable` of a `SimsGp` is faster (J1: 0.57 s against 1.6 s). Included before `coxeter.jl`. On-demand: `using OrbitAl.simsgroup`.
- `bfsdfs.jl` — `Node` struct, generic BFS/DFS tree traversal utilities.

**Algebraic structures** (depend on group layer)
- `coxeter.jl` — `CoxeterGp` from a Coxeter matrix or graph; `ACoxeterGp <: ASimsGp`, with the stabilizer chain kept in `W.data[:chain]`. Reflection matrices, root systems, conjugacy classes, lengths, parabolic subgroups.
- `involution.jl` — Actions on involutions; conjugacy class enumeration relative to Coxeter groups.
- `shifts.jl` — Cyclic shift enumeration with edge tracking.
- `syt.jl` — Standard Young tableaux: partitions, Newton polynomials, composition↔subset conversions, tableau paths.
- `palg.jl` — `PAlg`/`PElt`: an algebra free of rank `d` over a commutative ring, on a prefix-closed basis of positive words in its generators, with the sparse multiplication by each generator stored **on each side**, so it need not commute. One minimal polynomial per generator, constant term first, with an invertible constant term. A product expands along prefixes or along suffixes, whichever is cheaper, on a pooled accumulator indexed by depth — pooled because `mul` computes products while holding a buffer. `cyclicAlg` is the one-generator case, where `ugen`/`uinv`/`upow`/`squareParams` apply and assert `iscyclic`. `findUnitInverse` recognises `c b`, `c b^-1 b'` and `c b b'^-1`, and verifies each candidate. Against `hecke.jl`: that one stores no elements and serves `E_8`; this one stores both tables and serves an algebra whose basis fits in memory, with generators of differing orders and no Coxeter group behind it. On-demand: `using OrbitAl.palg`.

- `cyclotomics.jl` — `Cyc{T}`: cyclotomic numbers in the Zumbroich basis, after GAP's `src/cyclotom.c`.  A cyclotomic is its conductor `n` (smallest field `Q(E(n))`, never 2 mod 4), sorted basis exponents and nonzero coefficients, so `==` is structural; rationals have `n = 1`.  Writing in the basis is a linear Union-Find whose parents are computed, not stored: the roots are the positions, the relations (sums over cosets of `<n/p>`) are solved for the dead positions (`isdead`: outside the basis for some prime `p`), and `parent(n, k, p)` is `-sum_j E(n)^(k + j n/p)`, active for `p` and unchanged for the other primes, so `find` stops in any order and works over Z.  `findroot(n, k)` is `find` on one root, fully path-compressed (all dead primes at once, as Jean Michel's `Elist`) and remembered in `FOUND`, a table per `n`; `find!` is `find` on a dense vector, prime by prime (as GAP's `ConvertToBase`).  Sums, products and `cyclotomic` (any terms) go dense (add up, then `find!` and `fromdense!`) when there are many terms, else root by root (`addroot!` with `findroot`, then `compact!`: sort and add up); sums of equal conductors merge linearly (`merge2`).  Written without generators or closures, to keep allocations down (about as many as CyclotomicNumbers.jl).  `lower` drops to the smallest field: a gcd step, then `collapse`, a parent step backwards, checked per class by binary search.  The test suite checks `findroot` and `find!` against `unionfind.find` with a computed parent table (`ZumbroichParent`).  `E`, `ER` (square roots of rationals, as GAP 4's: square part pulled out, `sqrt(2) = E(8) - E(8)^3`, Gauss sum for odd squarefree `m`), `EI(n) = E(4) * ER(n)`, `isrational` and `Integer(x)`/`Rational(x)` (any `Integer`/`Rational` type; `InexactError` otherwise) for conductor-1 values, which otherwise stay `Cyc`s, `EB(n)` (the ATLAS `b_n`, odd `n`: `sum E(n)^(k^2)` for `k = 1..(n-1)/2`; `ER` uses `2 EB(m) + 1`) and `EC` … `EH` (the ATLAS `c_n` … `h_n`, `(1/k) sum E(n)^(j^k)` for `n = 1 mod k`, an error unless a cyclotomic integer, i.e. `k` divides every Zumbroich coefficient; all by `atlas`, as GAP's `Atlas1`), `galois` (for `k` not prime to `n` the basis-dependent map of GAP's `GaloisCyc`), `conj`, `inv` (product of the other conjugates over the norm, the conjugates as the orbit `orbitl(unitGens(n), x, galois)` with generators of `(Z/n)^*`, over `Rational{Int}` first and `Rational{BigInt}` on overflow; the result is `Rational{BigInt}`), `coefficients`, `zumbroichBase`; printing as GAP's.  Integer coefficients are checked for overflow.  Agrees with GAP 4.15.1 on 5676 test values.  On-demand: `using OrbitAl.cyclotomics`.

- `chartab.jl` — `charTable(G)`: the character table of a permutation group by the Dixon-Schneider method, as a `CharTable` (`group`, class representatives `reps`, lengths `lens`, element orders `ords`, and `irrs`, a `Matrix{Cyc{Int}}` with one row per irreducible, sorted by degree).  The classes come from `elementClasses` (in `permgroup.jl`), the identity first.  The characters are the common row eigenvectors of the class matrices (`chi M_j = w_j' chi`, from `a_jkl h_l = a_j'lk h_k`; stored transposed) mod a prime `p = 1` mod the exponent with `p^2 > 4|G|`, found by splitting the space piece by piece (Schneider): a piece is a basis `B` in column echelon form (`colEchelon`) with pivot rows `P` and the next class to try, the classes by length, the identity skipped; the classes tried before are constant on it, so its parts go on from the next.  `M_j` acts on it by `A = M_j[P, :] B`, so only those `d` rows are computed (`classRows`, without allocating: each product `x^-1 z_l` goes into one reused buffer, as `y[x[k]] = z_l[k]`), and only the roots of the characteristic polynomial of `A` (`charpoly_mod`, by Hessenberg form) are tried as eigenvalues; an eigenvector with `v_1 = 1` is `chi/chi(1)`, and `chi(1)` comes from the norm; values are lifted to cyclotomics from the eigenvalue multiplicities `(1/m) sum_l chi(z^l) E(m)^(-al)` mod `p`, for one character per Galois class only: the others are its orbit `orbitl(unitGens(e), row, (x, j) -> galois.(x, j))`, matched to the characters mod `p` by `modp`.  `galoisClasses(t)` returns these orbits as lists of row numbers.  `rationalClasses(t)` (algebraic conjugacy) is the same action on the columns: `j` maps the class of `g` to that of `g^j`, and `chi(g^j) = galois(chi(g), j)`; both by `galoisOrbits`.  Keeps all elements (in a `Dict`, or numbered by the chain for an `ASimsGp`): M12 takes 0.14 s, J1 1.6 s, or 0.57 s as a `SimsGp`.  Prints like GAP's `Display`, with classes named `1a`, `3a`, ….  On-demand: `using OrbitAl.chartab`.

- `streets.jl` — alleys, streets and the street algebra Xi of [Pf09] (G. Pfeiffer, Adv. Math. 220 (2009)), and the quiver of Solomon's descent algebra by Algorithm 10.1 there.  `StreetSystem(W)` takes from `W` only the opposition involutions `s -> w_J s w_J` (via `longestElt`); subsets are bit masks, alleys are numbered by source, length and a mixed radix rank (`alley_id`, `decode!`, `locate`), so there is no table of alleys.  Streets by Union-Find with path compression.  `xiQuiver` checks that Xi is a path algebra; `descentQuiver` computes Delta along suffixes (Delta(a) = Delta(b) - Delta(b)^omega) for alleys from one representative subset per shape only, and ranks mod 2^31 - 1.  `descentPresentation` adds the relations: by default (`arrows = :orthogonal`) the arrows of a block span the orthogonal complement of Delta(rad^2) in Delta(rad) for the inner product with the BBHT basis e_J orthonormal, in reduced echelon form (`rref_with_combs`), as combinations of streets; `arrows = :streets` takes the first independent streets; `spread` gets Delta(J o x) for all J in the shape by conjugating Delta(L o x) (Prop. 7.2); path images are extended arrow by arrow with the module structure J.mu(alpha) = Delta(J o alpha) of [Pf09, Prop. 8.2]; relations are the kernel on paths per block (`Eliminator`, `eliminate!`), minimal ones a complement of the consequences e.rho and rho.e, shown as rationals by rational reconstruction (`ratrecon`).  On-demand: `using OrbitAl.streets`.

**Coset enumeration** (experimental/in-progress)
- `data/presentations.jl` — module `presentations`: group presentations as named tuples (`gens`, `invr`, `rels`, `sbgp`), e.g. `A2`, `G333`, `M12`, and the Fibonacci group `F27`, a hard case for coset enumeration.
- `data/permgroups.jl` — module `permgroups`: generator lists of the Mathieu groups `m11` … `m24` (from GAP's `MathieuGroup`) and the Rubik's cube group `cube`.
- `variants.jl` — Relation variant generation from presentations.
- `enumerator.jl` — Todd-Coxeter-style modular coset enumerator.
- `unionfind.jl` — Union-Find for equivalence relations (`classNumbers`: the class number of each point, classes in the order of their smallest elements), and **linear** Union-Find for relations between basis vectors: `parent[i]` is the vector replacing `e_i`, `find` reduces, `unite!` solves a relation for its last position with a unit coefficient (`isunit`) or returns `-1` to say it must wait.  `echelon!` is one fraction-free pass over the waiting relations, which surfaces a unit that only a combination of them has; it forms `p[c]*r - r[c]*p`, so the coefficients must commute (`commutes`), and the caller checks.
- `coset.jl` — `Coset` struct; incomplete coset action implementation.

**Visualization**
- `plotting.jl` — D3.js force-directed graphs rendered in Jupyter notebooks; colored edge support.

## Key Conventions

- Permutations use **1-based indexing** throughout.
- The caret `^` operator is heavily overloaded: `x ^ g` applies permutation `g` to point/set/word `x`, and `g ^ h` conjugates `g` by `h`.
- Orbit functions follow a consistent BFS pattern — the primary `orbit` returns a `Vector`, while `orbitl` returns an `Orbit` struct containing both the list and a position lookup.
- The coset enumeration files (`presentations.jl`, `variants.jl`, `enumerator.jl`, `coset.jl`) are experimental and not yet part of the exported API.

## Documentation

Inline docstrings use `@doc`-compatible format and are tested via Documenter.jl doctests. When adding exported functions, add a docstring with at least one `jldoctest` block. The docs CI runs `julia --project=docs docs/make.jl` on push to `main`.
