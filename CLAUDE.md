# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Commands

```bash
# Run all tests
julia --project -e 'using Pkg; Pkg.test("OrbitAl")'

# Run the tests of some modules only (one file per module in test/)
julia --project -e 'using Pkg; Pkg.test("OrbitAl"; test_args = ["simsgroup", "coset"])'

# Run one module's test file on its own
julia --project test/simsgroup.jl

# Build documentation locally
julia --project=docs docs/make.jl

# Start Julia REPL with the package loaded
julia --project -e 'using OrbitAl'
```

## Architecture

OrbitAl.jl is a Julia package for computational group theory and orbit algorithms, layered from primitives to applications.  Most modules are also loadable on demand as `using OrbitAl.<module>`.

**Foundation layer**
- `permutation.jl` — `Perm` (a `Vector{Int}` of images) and its arithmetic; `^` is overloaded for point/set/word actions and conjugation (`g^h` in one pass).  `Perm(n, cycles)` is an `ArgumentError` for cycles that are not disjoint.
- `orbits.jl` — the BFS orbit engine: `orbit`, `orbitl`, `orbit_with_words`, `_tree`, `_transversal`, `_stabilizer`, `_images`, `_edges`, and the actions `onPoints`, `onRight`, `onSets`, `onPairs`, `onWords`.  The variants with words, transversals and data index the orbit by a `Dict`, so they are linear; `orbit` and `orbitx` stay quadratic, the plain versions of the notebooks.  Edges come in discovery order, without repeats.
- `modn.jl` — `Zn{n}`, residues mod `n` with the modulus in the type; `==` to the integers in their class but not `isequal`, so `hash` stays consistent.  Also the number theory shared by `permgroup`, `cyclotomics`, `chartab`, `charweyl`: `isprime`, `primePowers`, `isPrimePower`, `ppart`, `squarePart`, `mobius`, `totient`, `primitiveRoot`, `unitGens`.  Included before `permgroup.jl`.

**Group layer**
- `permgroup.jl` — `APermGp`: subtypes provide `sizeOfGroup`, `memberOfGroup`, `randomGroupElement` and get `size`/`in`/`rand` and the generic algorithms (elements by `orbitl`, closure, conjugacy classes, subgroups, `zuppos`, `intersect`).  `PermGp` by recursive orbit-stabilizer (Part 1 of the notebooks); `cyclicGroup(r)`.  `conjClasses` (as `Orbit`s, identity first) from the internal `elementClasses`, by Union-Find on element numbers (`conjugacyClasses`), linear in `|G|`.  Groups are `==` by membership of generators and hash by their orbits on points (hashing by order made `normalizer` slow).  `sylowSubgroup` keeps a lazy normalizer.
- `simsgroup.jl` — Part 5 of the notebooks: `Link{T}` (recursive chain; elements any `T` with `^` on `Int` points, `*`, `/`, `isidentity`), `sift`, `liftBase` (an element with given base images, and the rest of the chain), `lexMin` (the coset element with the least base images; `coset.jl` hashes by it), `add!`, `schreier_sims` (optional `residues` collects what sifts to an identity; opt-in `tree = true` keeps a Schreier tree per link instead of a transversal: a labelled forest, `parent`/`label` Dicts read by `unionfind.find_with_labels`, transversal elements multiplied out on use by `transversal(link, y)`, all lookups go through it and `inOrbit`; the same chain and strong generators; Fi23 on 31671 points 17 MiB instead of 15 GiB, 2.2 times the time, slowest for involution generators, whose trees are deep; opt-in `random = k` sifts random elements from product replacement instead of Schreier generators, adding each residue to every link up to the one where it stops (all of them: otherwise the orbits are not closed and the error bound 2^-k fails), and stops after `k` sifts in a row or at a known `order`, which proves the chain complete: Fi23 with a tree 0.3 s instead of 986 s, 3.Fi24 on 920808 points 6.4 s), `backtrack`, `subgp_gens`; `ASimsGp <: APermGp` (groups with `stabChain`) and `SimsGp`.  `ChainIndex` (exported) numbers the elements by the chain, no hashing: digits from base images by `chainDigits`, an element from its number or digits by `chainElement`; `elementClasses` uses that numbering with a `ClassMap`.  `classReps(G)` finds classes without listing elements (random elements tested by `conjugator`, a backtrack along `cycleBase`; J1 about 0.13 s); for an `ACoxeterGp` it uses `coxeterConjugacyClasses` instead (E6 0.1 s, E7 1.6 s, E8 104 s).  Class lengths `Int`, `BigInt` past `typemax(Int)`.  Included before `coxeter.jl`.
- `bfsdfs.jl` — `Node`, generic BFS/DFS tree traversal.

**Algebraic structures**
- `coxeter.jl` — `CoxeterGp` from a Coxeter matrix or graph; `ACoxeterGp <: ASimsGp`, chain in `W.data[:chain]`.  `H3`, `H4`, `I2(m)` have `Cyc{Int}` Cartan matrices (CHEVIE's), so `cyclotomics.jl` is included first; a cyclotomic root is negative by the numerical value of its coordinate sum.  Roots, reflections, lengths, classes, parabolics; `prefixes`, `shapes`, `cyclic_shifts` by `orbitl`; `minLenCons` (descents, no length counts); `coxeterMinRep` with a cache per shift class.  Weak order meets after Gaetz–Gao (arXiv:2610.22857): `downAction`, `leftBruhatMeet`, `bruhatRightMeet`, `leftRightMeet`.  **F4 is numbered 1–3=4–2 (`# sic!`), not CHEVIE's 1–2=3–4: deliberate, keep it.**
- `involution.jl` — actions on involutions (`involutions` by `orbitl`), classes relative to Coxeter groups, and `longestInvolutionPrefix` (Gaetz–Gao drop-and-reverse from a reduced word for `w0`, cached in `W.data[:w0word]`; lists no elements, E8 10–120 µs per element).
- `syt.jl` — partitions (lexicographic, as GAP's), `partitionTuples` (GAP's order), `histogram`, `conjugatePartition`, `hookFormula` (`BigInt` from n = 36), `youngLattice`, Newton polynomials, compositions/subsets, tableau paths.
- `hecke.jl` — `HeckeAlg{C}(W, q)`, basis `T_w`, `q` in an exact field (integers and floats are an `ArgumentError`, a `Cyc{Int}` becomes a `Cyc{Rational{Int}}`); `HElt` a `Dict` w => coefficient; `Tw(H, s...)`; products letter by letter; `isunit`/`inv` and negative powers for monomials.  Stores no elements of `W`, so it serves E8.
- `palg.jl` — `PAlg`/`PElt`: an algebra free of finite rank on a prefix-closed basis of words, multiplication by generators stored on both sides (need not commute), one minimal polynomial per generator with invertible constant term; `cyclicAlg` and its helpers; `findUnitInverse`.  Unlike `hecke.jl` it stores both tables: for algebras whose basis fits in memory, with no Coxeter group behind them.
- `cyclotomics.jl` — `Cyc{T}` in the Zumbroich basis, after GAP's `cyclotom.c`: conductor, sorted exponents, nonzero coefficients, so `==` is structural.  Reduction to the basis is a linear Union-Find with computed parents (`findroot`, cached in `FOUND`; `find!` on dense vectors).  `E`, `ER`, `EI`, `EB`, `EC`…`EH`, `isrational`, `Integer`/`Rational`, `starCyc`, `quadratic`, `galois`, `galoisOrbit`, `conj`, `inv`, `coefficients`, `zumbroichBase`; printing as GAP's.  Integer coefficients are overflow-checked.  **Rationals made by `Cyc(x)` share one exponent vector (`EXPS0`) and small integers are prebuilt (`SMALLCYCS`): no function may change a `Cyc`'s vectors in place.**  Agrees with GAP 4.15.1 on 5676 values.
- `chartab.jl` — `charTable(G)` by Dixon–Schneider mod a prime `p ≡ 1` mod the exponent, `p^2 > 4|G|`; values lifted to cyclotomics for one character per Galois class, the rest by `galoisOrbit`.  `CharTable{L}` (`group`, `reps`, `lens::Vector{L}`, `ords`, `irrs::Matrix{Cyc{Int}}`, `classnames`, `charnames`); `galoisClasses`, `rationalClasses`.  Prints like GAP's `Display`, irrationalities as `A`, `/A`, `*A` with a legend.  M12 0.14 s, J1 1.6 s (0.57 s as a `SimsGp`).
- `charsym.jl` — tables by Murnaghan–Nakayama, after `~/text/ctweyl`: `betaSet`, `charValue`, `charTableSymmetric` (`symmetricColumns` for selected columns, the case of the trivial group in `wreathColumns`), `charTableAlternating`, `charTableWreathSymmetric` (`wreathColumns`), `charTableCyclic`, `charTableImprimitive(r, n)` and `(r, p, n)` (Clifford theory; split values by twisted traces, derived here).  Classes in GAP's partition order, characters trivial first (GAP: sign first); for A_n the larger of each associated pair (GAP: the smaller).  Class lengths `BigInt` beyond n = 20.  Agrees with GAP for S_n, A_n (sign by sign) and with CHEVIE for G(r,p,n) (names too, except n = 2 with p = r or p even; and names for n = 1).  S20 0.03 s, S24 0.15 s.
- `charweyl.jl` — tables from characters without listing elements: `ClassHead`, `scalarProduct`, `inducedCyclic`, `induced`, `symmetrizations`, `irreducibles` (reduce, tensor/symmetrize, LLL on a Z-basis kept as coordinates), `coxeterClassHead`, `exteriorPowers`, `charTableE(n)` for E6, E7, E8 (E8 about 150 s, equal to CHEVIE).  The reduction (`sweep!`, `latticeRound!`, `zBasis`) also takes `Cyc{Int}` characters, by dispatch in `scalarProduct`, `galoisConjugates` and `rationalVecs` (a common field per class).
- `streets.jl` — alleys, streets, the street algebra Xi of [Pf09] and the quiver of Solomon's descent algebra (Alg. 10.1): `StreetSystem` (alleys numbered by mixed radix, no table; `Int32`, so at most A11), `xiQuiver`, `descentQuiver`, `descentPresentation` (`arrows = :orthogonal` gives the ±1 relations of [Pf09, Table 4], or `:streets`).  Exact over `Rational{BigInt}` via `unionfind.Eliminator`.  `pathRelations` (paths, their images, minimal relations) is shared with `forests`.
- `forests.jl` — `symmetricPresentation(n)`: the descent algebra of S_n after Bishop–Pfeiffer (J. Algebra 383, 2013), without alleys; vertices partitions, arrows split a part into distinct `a < b`, paths acting by `D_ab` on words.  Agrees with `descentQuiver` (n ≤ 10) and Table 1 of the paper (n ≤ 14).

**Coset and vector enumeration** (experimental)
- `data/presentations.jl` — module `presentations`: presentations as named tuples (`gens`, `invr`, `rels`, `sbgp`), e.g. `A2`, `G333`, `M12`, `F27`.  `data/permgroups.jl` — module `permgroups`: Mathieu generators `m11`…`m24`, `cube`.  (Top-level `data/` holds `.pres` files.)
- `enumerator.jl` — Todd–Coxeter (HLT with deductions from relation variants) and Reidemeister–Schreier; signed letters `-t` for `invr[t]`, normalized by `relators`; `variantsRelations`.
- `vecenum.jl` — vector enumeration after Linton.  `vector_enum(genrel, q, J, Jcoef; defs, relators, modrels, invr)`: a Hecke-algebra module induced from `H_J`, or with `relators` any algebra given by generators and relations (closes only if each generator has a relation with a unit leading coefficient); `modrels` act on `x_1` only; `invr` adds inverse relators and their rotations (fewer cosets defined).  `ngens = m` for a module with generators `x_1`…`x_m` (the first cosets; `modrels` terms `(j, c, word)`, a pair `(c, word)` meaning `j = 1`; `J` cyclic only).  A `VectorTable` with linear Union-Find `parent` (path-compressed `find!`), task `queue` and `watch`: a task waits on its unknown entries and is requeued only when all but one are known; `settle!` deduces when exactly one entry is unknown with a unit coefficient; stuck relations go to `echelon!` (commuting coefficients only).  Accessors `knownact`, `matrices`, `is_active`, `active_cosets`.  For Coxeter groups exactly `|W : W_J|` cosets.  Tried and dropped: combining waiting tasks' equations; defining along module relators first.
- `linear.jl` — `spinning`, `spinning_with_images`, `left_nullspace`, `inverse` (Gauss–Jordan by `reducedRows`), `meataxe` (irreducibility over a prime field, linear factors only: `missing` if irreducible but not absolutely); integer input computed, and returned, over `Rational{T}`, `Cyc` input over `Cyc{Rational{BigInt}}`; floats are an `ArgumentError`.
- `unionfind.jl` — Union-Find (`classNumbers`), labelled forests (`find_with_labels`, paths uncompressed: the Schreier trees of `simsgroup`) and linear Union-Find (`find`, `unite!` returning `-1` when it must wait); `Eliminator`/`eliminate!` with witnesses, shared by `linear`, `charweyl`, `streets`; `echelon!` needs commuting coefficients, checked by the caller.
- `coset.jl` — `Coset{G}`, a right coset `H g`, hashed by its lexicographically smallest element via a chain of `H` with base `1..n`; `cosets(G, H)` by `orbitl`.

**Scripts** (not part of the package; `julia --project scripts/<name>.jl`)
- `chartabM24.jl` — the table of M24 from restricted A24 characters and induced cyclic characters, one LLL round over `Cyc{Int}`; checks orthogonality and ATLAS degrees.
- `vepres.jl [-A] [--big] file[.pres] ...` — reads Linton's `me` presentation files (module `VEPres`: `parsePres`, `readPres` → `ModulePresentation{C}`, `C = Zn{p}`, `Rational{Int}`, or `Rational{BigInt}` with `--big`; overflow reported with a hint), and `enumeratePres` runs `vector_enum`.  Non-involutions get an extra inverse generator; `{s}` submodule generators in packed, sparse and universal form for `ngens = s`.  Agrees with `me` on its examples and `data/2s7.pres`.

**Visualization**
- `plotting.jl` — `D3Graph(edges; labels, tips, groups, rank, names, directed)`: a d3 page (JSON written by hand, no package needed), shown inline as an iframe (`text/html`) or written by `write_d3` (`write_d3_edges`, `write_d3_col_edges` kept).  The page draws on a canvas: zoom/pan, drag, hover with neighbours and tooltip, legend toggling edge labels, arrows and bent parallel links, fit and PNG; with `rank` a layered Hasse layout (barycentre sweeps, then forces).  Also `image/svg+xml` (up to `SVG_LIMIT` = 1000 nodes, for notebooks exported to LaTeX/PDF; `write_d3(g, "g.svg")`): `layeredLayout` (the same sweeps) or `forceLayout` (Fruchterman-Reingold from a spiral, deterministic), nodes as `class="node"` circles, which orbits-julia's `nb2book.py` counts to size the figure.  `plot_edges` is a stub in `OrbitAl.jl` given a method by the extension `OrbitAlGraphPlotExt` (Graphs, GraphPlot).

## Key Conventions

- Permutations use **1-based indexing** throughout.
- The caret `^` operator is heavily overloaded: `x ^ g` applies permutation `g` to point/set/word `x`, and `g ^ h` conjugates `g` by `h`.
- `orbit` and `orbitl` return the orbit as a `Vector` in the same order (`orbit` scans the list, `orbitl` uses a `Dict`).  `Orbit` is something else: the type of a class `x^G`, made by `^` and `conjClasses`, equal and hashed by its first element.
- Code style: no line beyond column 77 (count characters, not bytes); a negated guard is `cond || begin ... end` rather than `if !cond`, one statement per line inside, and a single statement without `begin` (`cond || stmt`); several statements in one parenthesis, `cond || (a; b)`, become such a block, while a plain line `a; b` is fine.  An error check that does not fit on one line is written as a named error on one line, `err() = ArgumentError("...")` (`ErrorException` for `error(...)`), then `cond || throw(err())`: the `throw(...)` is never split across lines, and the message is built only when thrown.  Local functions are hoisted, so with several checks in one function each gets its own name (`errInvr()`, `errQ()`, ...).  Comments say what the code does.
- Tests: `test/<module>.jl` for each module, with its own `using` lines (every module it uses, not only the one under test) and its own `Random.seed!`, so it runs alone; `test/runtests.jl` includes the files listed in `FILES` (dependency order; a new module adds its file there), each in a module of its own, so no names leak between files.
- The coset enumeration files (`presentations.jl`, `enumerator.jl`, `coset.jl`) are experimental and not yet part of the exported API.

## Documentation

Inline docstrings use `@doc`-compatible format and are tested via Documenter.jl doctests. The docs CI runs `julia --project=docs docs/make.jl` on push to `main`.

- Every exported name gets a docstring (indented signature first, then prose, then `# Examples` with a `jldoctest` block if it has one) and is listed on its module's page in `docs/src`.
- The main entry points of a module (constructors, the functions a user calls first, anything with a nontrivial result) get their own `jldoctest`.
- Lesser used exports (accessors, small helpers, variants of a documented function) may have a short docstring without an example, if a worked example on the module's docs page or in a related docstring shows them in use.
- Keep implementation notes and design rationale for maintainers in comments, not in docstrings.
- In doctests, print a flat vector (of numbers, tuples, permutations, ...) on one line with `print(...)` rather than letting the REPL display it one entry per line; vectors of vectors, whose entries are rows, may keep the REPL display.
