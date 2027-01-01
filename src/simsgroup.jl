#############################################################################
##
#A  simsgroup.jl                                                      OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  The Schreier-Sims algorithm, and backtrack search.
##
#D  This package is developed, documented and tested with Claude Code.
##
##  A stabilizer chain is a chain of links, each with a base point, the
##  strong generators that fix the earlier base points, the orbit of the
##  base point with a Schreier tree, and the next link, for the stabilizer of
##  the base point.  The chain of the trivial group is `nothing`.
##
module simsgroup

import Base: intersect, getindex

import ..permutation: Perm, isidentity, last_moved, degree, domain, order,
  shape, cycles
import ..orbits: onPoints, onSets
import ..modn: isprime, ppart, primePowers, fitInt
import ..unionfind: find, unite!, kernel, find_with_labels
import Random
import ..permgroup: APermGp, checkDegrees, elementClasses,
  conjugacyClasses, sizeOfGroup, memberOfGroup, randomGroupElement,
  sylowSubgroup, blockSystem, support, orbitsOfGroup

export ASimsGp, SimsGp, stabChain
export Link, sift, liftBase, lexMin, add!, schreier_sims, base, strong_gens
export ChainIndex, chainDigits, chainElement
export backtrack, subgp_gens
export ActionHom, action_hom, image, preimage, kernel
export centralizer, conjugator, classReps, classOf, powerMaps
export classRepsWithProgram, ClassProgram

#############################################################################
##
##  The links of a stabilizer chain.
##

"""
    Link(point, id, next = nothing; tree = false)

A link of a stabilizer chain: the base `point`, the generators `gens` of the
stabilizer of the earlier base points, the `orbit` of `point` under them, a
Schreier tree on the orbit, and the `next` link, for the stabilizer of
`point`, or `nothing` at the end of the chain.  A new link has no
generators yet.

The Schreier tree, classically a Schreier vector with its back pointers, is
a labelled forest in the sense of [`find_with_labels`](@ref
OrbitAl.unionfind.find_with_labels), with root `point`: `parent[y] = z` and
`label[y] = i` with `y = z^gens[i]`, for each point `y ≠ point` of the
orbit.  The transversal element for `y`, which takes `point` to `y`, is the
product of the labels on the path from `point` to `y`.

The transversal `reps` is the tree multiplied out: it maps each point of the
orbit to its transversal element.  With `tree = true` it holds only the
identity, at `point`.  A link then stores its generators and two integers
per point, but each transversal element costs a product along its path, a
shortest one in the action graph.  Some paths are long if the generators
are few: up to `n - 1` steps on `n` points for a single cycle.

The elements, of the type of `id`, are permutations, or anything that acts
on the points (integers) by `^` and has `*`, `/` and `isidentity`.  To
choose base points beyond those given, [`schreier_sims`](@ref) also needs
`last_moved` (a point moved by the element) and `one`; a base that only
identities fix needs neither.
"""
mutable struct Link{T}
    point::Int
    gens::Vector{T}
    orbit::Vector{Int}
    reps::Dict{Int, T}
    tree::Bool
    parent::Dict{Int, Int}
    label::Dict{Int, Int}
    next::Union{Nothing, Link{T}}
end

# is `y` in the orbit of the base point of `link`?
inOrbit(link::Link, y) = haskey(link.parent, y)

# append the new point z = y^gens[i] to the orbit of `link`, attached below y
function addPoint!(link::Link, z, y, i)
    push!(link.orbit, z)
    link.parent[z] = y
    link.label[z] = i
    link.tree || (link.reps[z] = link.reps[y] * link.gens[i])
end

# recompute the orbit, its tree and the transversal, after a change of
# `link.gens`, by breadth-first search, so the paths need no compression
function extend!(link::Link)
    id = link.reps[link.point]
    link.orbit = [link.point]
    link.reps = Dict(link.point => id)
    link.parent = Dict(link.point => link.point)
    link.label = Dict{Int, Int}()
    return extend!(link, 0, 0)
end

# the same, keeping the first `n` points of the orbit and their transversal
# elements, if they are closed under the first `k` generators
function extend!(link::Link, n, k)
    for (j, y) in enumerate(link.orbit)             # grows while we loop
        for i in Iterators.drop(eachindex(link.gens), j <= n ? k : 0)
            z = y^link.gens[i]
            inOrbit(link, z) || addPoint!(link, z, y, i)
        end
    end
    return link
end

# add the transversals to a chain of links with `tree = true`: in the orbit,
# the parent of a point comes before it
function multiplyOut!(chain)
    link = chain
    while !isnothing(link)
        for y in Iterators.drop(link.orbit, 1)      # skip the base point
            z, i = link.parent[y], link.label[y]
            link.reps[y] = link.reps[z] * link.gens[i]
        end
        link.tree = false
        link = link.next
    end
    return chain
end

function Link(point, id::T, next = nothing; tree = false) where T
    return Link{T}(point, T[], [point], Dict(point => id), tree,
      Dict(point => point), Dict{Int, Int}(), next)
end

# a link to follow `link` at the end of its chain, for an element `r` that
# fixes the whole base
newLink(link::Link, r) = Link(last_moved(r), one(r); link.tree)

# the product of the generators on the path from the base point to `y`,
# the labels from `find_with_labels` taken from the root down
function treeElement(link::Link, y)
    _, labels = find_with_labels(link.parent, link.label, y)
    isempty(labels) && return link.reps[link.point]
    return prod(link.gens[i] for i in Iterators.reverse(labels))
end

# the transversal element of `link` that takes its base point to `y`
transversal(link::Link, y) = link.tree ? treeElement(link, y) : link.reps[y]

#############################################################################
##
##  Sifting: dividing an element by transversal elements, link by link.
##

"""
    sift(chain, g)

Sift the permutation `g` through the stabilizer chain `chain`, and return the
residue: `g` divided by transversal elements, link by link, up to the first
link where the image of the base point is not in the orbit.  `g` lies in the
group if and only if the residue is the identity.
"""
sift(chain, g) = first(siftLink(chain, g))

# sift `g` through the chain from `link`: the residue, and the link where
# it stopped (`nothing` if it went through the whole chain)
function siftLink(link, g)
    while !isnothing(link)
        y = link.point^g
        inOrbit(link, y) || return g, link
        y == link.point || (g = g / transversal(link, y))
        link = link.next
    end
    return g, nothing
end

"""
    liftBase(chain, imgs, id)

An element `h` of the group with stabilizer chain `chain` that maps its
first base points ``b_1, \\dots, b_k`` to `imgs`, ``k`` = `length(imgs)`,
and the rest of the chain after ``k`` links, a chain of the stabilizer of
``b_1, \\dots, b_k`` (`nothing` if the chain ends there); `nothing` if there
is no such element.  The elements ``h`` are the coset ``G^{(k+1)} h``.
`id` is the identity.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.simsgroup

julia> chain = schreier_sims(transpositions(4), Perm(4); base = [1, 2]);

julia> h, rest = liftBase(chain, [3, 1], Perm(4)); (1^h, 2^h)
(3, 1)

julia> sizeOfGroup(rest), liftBase(chain, [3, 3], Perm(4))
(2, nothing)
```
"""
function liftBase(chain, imgs, id)
    h, link = id, chain
    errBase() = ArgumentError("more images than base points")
    for y in imgs
        isnothing(link) && throw(errBase())
        z = y^(id / h)
        inOrbit(link, z) || return nothing
        h = transversal(link, z) * h
        link = link.next
    end
    return h, link
end

"""
    lexMin(chain, g)

The element of the coset ``H g`` whose images of the base points of
`chain`, a stabilizer chain of ``H``, come first in lexicographic order.
For a chain with base ``1, 2, \\dots, n`` (`schreier_sims(gens, id; base =
1:n)`) this is the coset element with the lexicographically least list of
images.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.simsgroup

julia> H = schreier_sims([Perm([2, 3, 1, 4])], Perm(4); base = 1:4);

julia> lexMin(H, Perm([4, 3, 2, 1]))
Perm([2, 4, 3, 1])
```
"""
function lexMin(chain, g)
    link = chain
    while !isnothing(link)
        h = g                       # bound once, for the closure
        y = argmin(x -> x^h, link.orbit)
        g = transversal(link, y) * g
        link = link.next
    end
    return g
end

#############################################################################
##
##  The Schreier-Sims algorithm: the group of a link is the stabilizer of the
##  earlier base points if all its Schreier generators sift through the rest
##  of the chain.  The residues of those that do not are new generators
##  there.
##

# sift the Schreier generator `s` of `link` through the rest of the chain,
# and add its residue there if it is not the identity
function addSchreier!(link, s, residues)
    r = sift(link.next, s)
    if isidentity(r)
        isnothing(residues) || push!(residues, r)
        return
    end
    isnothing(link.next) && (link.next = newLink(link, r))
    add!(link.next, r; residues)
    return
end

# is the edge from y to z = y^gens[i] in the Schreier tree?  (The root has
# no label.)
function isTreeEdge(link, y, i, z)
    return get(link.label, z, 0) == i && link.parent[z] == y
end

"""
    add!(link, h; residues = nothing)

Add the permutation `h`, which fixes the earlier base points, to the
generators of `link`, and extend the rest of the chain by the Schreier
generators of `link` that do not sift through it.  The residues that do,
identities, are pushed to the vector `residues`, if given: for elements
that are identities only in their action on the points, they and their
conjugates in the group generate the kernel of that action (the residues
alone may generate a smaller group).
"""
function add!(link::Link, h; residues = nothing)
    n, k = length(link.orbit), length(link.gens)
    push!(link.gens, h)                     # h fixes the earlier base points
    extend!(link, n, k)
    # the Schreier generators of the first n points and k generators are the
    # same as before, and sift already
    for (j, y) in enumerate(link.orbit)
        u = transversal(link, y)
        for i in Iterators.drop(eachindex(link.gens), j <= n ? k : 0)
            a = link.gens[i]
            z = y^a
            # the edges of the Schreier tree give the identity
            isTreeEdge(link, y, i, z) ||
              addSchreier!(link, u * a / transversal(link, z), residues)
        end
    end
    return link
end

#############################################################################
##
##  Product replacement: random elements of a group given by generators, when
##  there is no stabilizer chain yet.
##
##  Start with a list x_1, ..., x_n of generators of the group, at least 10,
##  with repetitions if needed.  Each move (`scramble!`) replaces some x_i by
##  x_i x_j or x_i / x_j, for a random j != i: the list still generates the
##  group.  The random element is not x_i, but the product of all the new x_i
##  so far, kept in an accumulator.  The first moves only scramble the list.
##
##  This is a random walk on the action graph of these moves on the lists of
##  length n that generate the group.  Spare entries matter: for A_5, this
##  graph has 44 components if n = 2, but only one if n = 3.
##
##  It is linear Union-Find in reverse.  For vectors, the moves are the row
##  operations x_i + x_j and x_i - x_j, which change the list, but not its
##  span.  Linear Union-Find (`eliminate!`) chooses its row operations so as
##  to simplify the list, to a canonical form.  Product replacement
##  (`scramble!`) chooses them at random, and complicates the list, until
##  nothing in it recalls the original generators.
##
##  The elements are only nearly uniformly distributed, and successive ones
##  are not independent.  A chain gives uniform ones: see
##  `randomGroupElement`.
##
##  References: F. Celler, C. R. Leedham-Green, S. H. Murray, A. C. Niemeyer,
##  E. A. O'Brien, Generating random elements of a finite group, Comm.
##  Algebra 23 (1995) 4931-4948.
##  With the accumulator: C. R. Leedham-Green, S. H. Murray, Variants of
##  product replacement, Contemp. Math. 298 (2002) 97-104.
##

# the list of generators, the accumulator and the source of random numbers
mutable struct ProductReplacement{T, R}
    gens::Vector{T}
    acc::T
    rng::R
end

# a scrambled `ProductReplacement` for `gens`, with identity `id`
function productReplacement(gens, id, rng; moves = 50)
    errGens() = ArgumentError("product replacement needs generators")
    isempty(gens) && throw(errGens())
    n = max(10, length(gens))
    gens = repeat(collect(gens), cld(n, length(gens)))[1:n]
    pr = ProductReplacement(gens, id, rng)
    for _ in 1:moves
        randomElement!(pr)
    end
    return pr
end

# a random move on the list `gens`, a row operation in the case of vectors:
# it changes the list, but not the group generated.  Returns the new entry.
function scramble!(gens, rng)
    i = rand(rng, 1:length(gens))
    j = rand(rng, 1:length(gens) - 1)
    j < i || (j += 1)          # skip i: a move needs two different entries
    gens[i] = rand(rng, Bool) ? gens[i] * gens[j] : gens[i] / gens[j]
    return gens[i]
end

# the next random element: one move, multiplied into the accumulator
function randomElement!(pr::ProductReplacement)
    pr.acc = pr.acc * scramble!(pr.gens, pr.rng)
    return pr.acc
end

#############################################################################
##
##  Randomized Schreier-Sims: sift random elements instead of the Schreier
##  generators.  The chain may stay too small, unless the group order is
##  known.
##

# add the residue `r`, which stopped at the link `stop`, to the generators
# of all links up to that one, without Schreier generators: it lies in the
# group of each of them, whose orbits must be closed under it.  If it fixes
# the whole base (`stop` is `nothing`), a new link at the end is the last.
function addResidue!(chain, r, stop)
    link = chain
    while true
        push!(link.gens, r)
        extend!(link)
        link === stop && return chain
        isnothing(link.next) && (stop = link.next = newLink(link, r))
        link = link.next
    end
end

# randomized Schreier-Sims: sift the generators, then random elements,
# adding the residues that are not identities, until `random` elements in
# a row sift through, or the chain reaches the group order `order`
function randomSchreierSims!(chain, gens, id, random, order, rng)
    isempty(gens) && return chain
    for a in gens
        r, link = siftLink(chain, a)
        isidentity(r) || addResidue!(chain, r, link)
    end
    done() = !isnothing(order) && sizeOfGroup(chain) >= order
    done() && return chain
    pr = productReplacement(gens, id, rng)
    n = 0
    while n < random && !done()
        r, link = siftLink(chain, randomElement!(pr))
        if isidentity(r)
            n += 1
        else
            addResidue!(chain, r, link)
            n = 0
        end
    end
    return chain
end

#############################################################################
##
##  Stabilizer chains, by either algorithm, and what they tell of the group.
##

"""
    schreier_sims(gens, id; base = Int[], residues = nothing,
      tree = false, random = 0, order = nothing, rng = Random.default_rng())

A stabilizer chain of the group generated by `gens`, by the Schreier-Sims
algorithm: its first `Link`, or `nothing` for the trivial group.  The base
starts with the points in `base`.  The residues of the generators and
Schreier generators that sift to an identity are pushed to `residues`, if
given (see [`add!`](@ref)).  With `tree = true` the links keep only their
Schreier trees, no transversals (see [`Link`](@ref)): far less memory for
long orbits, at the cost of a product of generators for each transversal
element used.  The chain is the same, with the same strong generators.

With `random = k > 0` the algorithm is randomized: it sifts the
generators, then random elements (by product replacement, from `rng`),
and adds each residue that is not the identity to the links up to the
one where it stopped, without Schreier generators.  It stops when `k`
random elements in a row sift through, or as soon as the order of the
chain reaches `order`, if given.  The order of the chain (`sizeOfGroup`)
is a lower bound for the group order; it is the group order if it reaches
`order`, and otherwise with an error probability of about ``2^{-k}`` at
most.
`residues` is not available then.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.simsgroup

julia> chain = schreier_sims(transpositions(6), Perm(6); tree = true);

julia> sizeOfGroup(chain), base(chain)
(720, [2, 3, 4, 5, 6])

julia> sizeOfGroup(schreier_sims(transpositions(8), Perm(8); random = 20,
         order = factorial(8)))
40320
```
"""
function schreier_sims(gens, id; base = Int[], residues = nothing,
  tree = false, random = 0, order = nothing, rng = Random.default_rng())
    errOrder() = ArgumentError("`order` needs `random = k > 0`")
    errResidues() = ArgumentError("no `residues` with `random`")
    isnothing(order) || random > 0 || throw(errOrder())
    isnothing(residues) || random <= 0 || throw(errResidues())
    isnothing(residues) || append!(residues, filter(isidentity, gens))
    gens = filter(!isidentity, gens)
    isempty(base) && !isempty(gens) && (base = [last_moved(gens[1])])
    chain = nothing
    for b in reverse(base)
        # random elements need few transversal elements until the end
        chain = Link(b, id, chain; tree = tree || random > 0)
    end
    random <= 0 || begin
        randomSchreierSims!(chain, gens, id, random, order, rng)
        return tree ? chain : multiplyOut!(chain)
    end
    for a in gens
        r = sift(chain, a)
        if isidentity(r)
            isnothing(residues) || push!(residues, r)
        else
            add!(chain, a; residues)
        end
    end
    return chain
end

# a stabilizer chain of the group generated by `gens`, whose order is known
# to be `order`: by random elements, and yet exact, as it stops only when the
# chain has that order.  Its own random numbers make it reproducible, and
# leave the default ones alone.
chainOfOrder(gens, id, order; base = Int[]) =
  schreier_sims(gens, id; base, order, random = typemax(Int),
    rng = Random.Xoshiro(0))

"""
    sizeOfGroup(chain::Union{Nothing, Link})

The order of the group with stabilizer chain `chain`, as a `BigInt`: the
product of the orbit lengths along the chain.
"""
sizeOfGroup(::Nothing) = big(1)
sizeOfGroup(link::Link) = sizeOfGroup(link.next) * length(link.orbit)

"""
    memberOfGroup(chain::Union{Nothing, Link}, g)

Whether the permutation `g` lies in the group with stabilizer chain `chain`:
whether it sifts through the chain.
"""
memberOfGroup(chain::Union{Nothing, Link}, g) = isidentity(sift(chain, g))

"""
    randomGroupElement(chain::Union{Nothing, Link}, id)

A uniformly distributed random element of the group with stabilizer chain
`chain` and identity `id`: a product of random elements of the transversals
of the chain.
"""
randomGroupElement(::Nothing, id) = id
randomGroupElement(link::Link, id) =
  randomGroupElement(link.next, id) * transversal(link, rand(link.orbit))

"""
    base(chain)

The base points of the stabilizer chain `chain`.
"""
base(::Nothing) = Int[]
base(link::Link) = [link.point; base(link.next)]

"""
    strong_gens(chain)

The strong generating set of the stabilizer chain `chain`.
"""
strong_gens(::Nothing) = Perm[]
strong_gens(link::Link) = isnothing(link.next) ? unique(link.gens) :
  union(link.gens, strong_gens(link.next))

#############################################################################
##
##  Permutation groups with a stabilizer chain.
##

"""
    ASimsGp

Abstract supertype for permutation groups with a stabilizer chain.  A subtype
has a method for `stabChain(G)`; then `sizeOfGroup`, `memberOfGroup`,
`randomGroupElement` and `∩` use the chain.
"""
abstract type ASimsGp <: APermGp end

sizeOfGroup(G::ASimsGp) = sizeOfGroup(stabChain(G))
memberOfGroup(G::ASimsGp, g::Perm) =
  degree(g) == degree(G) && memberOfGroup(stabChain(G), g)
randomGroupElement(G::ASimsGp) =
  randomGroupElement(stabChain(G), copy(G.one))

"""
    SimsGp(gens, one)

A permutation group, given by generators `gens` and the identity `one`,
together with its stabilizer chain, computed by `schreier_sims`.  The
generators have the same degree as `one`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.simsgroup

julia> S5 = SimsGp([Perm([2, 3, 4, 5, 1]), Perm([2, 1, 3, 4, 5])], Perm(5));

julia> size(S5), Perm([5, 4, 3, 2, 1]) in S5
(120, true)
```
"""
struct SimsGp <: ASimsGp
    gens::Vector{Perm}
    one::Perm
    chain::Union{Nothing, Link{Perm}}
    function SimsGp(gens, one)
        checkDegrees(gens, one)
        return new(gens, one, schreier_sims(gens, one))
    end
    # with a stabilizer chain of the group, not checked
    SimsGp(gens, one, chain) = new(gens, one, chain)
end

# the group generated by `gens`, whose order is known to be `order`
simsGpOfOrder(gens, one, order) =
  SimsGp(gens, one, chainOfOrder(gens, one, order))

"""
    stabChain(G::SimsGp)

The stabilizer chain of `G`.
"""
stabChain(G::SimsGp) = G.chain

#############################################################################
##
##  Backtrack search: the elements of the group are the leaves of a tree,
##  with the images of the first i base points fixed at depth i.  Whole
##  subtrees are skipped where no element can have the property wanted.
##

"""
    backtrack(chain, id, accept, prune = (g, i) -> true)

Search the elements of the group ``G`` with stabilizer chain `chain` depth
first, for those with `accept(g)`.  The elements form a tree, whose nodes at
depth ``i`` are the cosets ``G^{(i+1)} h`` of the stabilizers in the chain,
each represented by a partial product `h`.  A node at depth `i` is skipped,
together with the subtree below it, unless `prune(h, i)`.  Returns the
elements found, and the number of nodes visited.
"""
function backtrack(chain, id, accept, prune = (g, i) -> true)
    found = typeof(id)[]
    nodes = backtrack!(found, chain, id, 1, accept, prune)
    return (found = found, nodes = nodes)
end

# the leaves with `accept` below the node g at depth i - 1 pushed to
# `found`; returns the number of nodes visited.  g fixes the images of
# b_1, ..., b_{i-1}.
function backtrack!(found, link, g, i, accept, prune)
    if isnothing(link)
        accept(g) && push!(found, g)
        return 1
    end
    nodes = 1
    for y in link.orbit
        h = transversal(link, y) * g
        prune(h, i) || continue
        nodes += backtrack!(found, link.next, h, i + 1, accept, prune)
    end
    return nodes
end

# the first leaf with `accept` below the node g at depth i - 1, or nothing.
# `forced(g, i)`, if not 0, is the only image of b_i allowed: as the node
# h = u g below g maps b_i to y^g for u in the transversal with b_i^u = y,
# that is the single point y = forced^(g^-1), if it is in the orbit.
function first_leaf(link, g, i, accept, prune, forced = (g, i) -> 0)
    isnothing(link) && return accept(g) ? g : nothing
    t = forced(g, i)
    if t == 0
        ys = link.orbit
    else
        y = findfirst(==(t), g.list)                  # t^(g^-1)
        ys = inOrbit(link, y) ? (y,) : ()
    end
    for y in ys
        h = transversal(link, y) * g
        prune(h, i) || continue
        f = first_leaf(link.next, h, i + 1, accept, prune, forced)
        isnothing(f) || return f
    end
    return nothing
end

"""
    subgp_gens(chain, accept, prune = (g, i) -> true)

Generators of the subgroup ``K = \\{g ∈ G : accept(g)\\}`` of the
permutation group ``G`` with stabilizer chain `chain`, by backtrack
search.  The generators of the stabilizer ``K^{(i+1)}`` are found first, at
the next link, recursively; then a point already in the orbit of the base
point under the generators found so far needs no search, and neither does a
point in the orbit of one whose search failed.  `accept` must define a
subgroup, and `prune` must not skip a node with an element of ``K`` below
it.
"""
subgp_gens(chain, accept, prune = (g, i) -> true) =
  first(searchSubgp(chain, accept, prune))

# the generators of `subgp_gens` for the subgroup K, and the order of K: the
# product of the lengths of the orbits of the base points b_i under K^(i)
function searchSubgp(link, accept, prune, i = 1, forced = (g, i) -> 0)
    isnothing(link) && return Perm[], big(1)
    # generators and order of K^(i+1)
    gens, N = searchSubgp(link.next, accept, prune, i + 1, forced)

    # the orbits of the generators found so far, by Union-Find
    parent = collect(domain(transversal(link, link.point)))
    function adjoin!(g)
        for p in eachindex(parent)
            unite!(parent, p, p^g)
        end
    end
    foreach(adjoin!, gens)

    # the roots of the orbits already settled: that of the base point, and
    # those of points that are not images of it
    settled = Set([find(parent, link.point)])
    for y in link.orbit
        r = find(parent, y)
        r in settled && continue
        t = transversal(link, y)
        g = prune(t, i) ?
          first_leaf(link.next, t, i + 1, accept, prune, forced) : nothing
        if isnothing(g)
            push!(settled, r)
        else
            push!(gens, g)
            adjoin!(g)
            settled = Set(find(parent, x) for x in settled)
        end
    end
    r = find(parent, link.point)
    return gens, N * count(y -> find(parent, y) == r, link.orbit)
end

# does g sift through the first i links of the chain?
function sifts(link, g, i)
    i == 0 && return true
    y = link.point^g
    inOrbit(link, y) || return false
    return sifts(link.next, g / transversal(link, y), i - 1)
end

"""
    intersect(G::ASimsGp, H::ASimsGp)
    G ∩ H

The intersection of `G` and `H`, as a `SimsGp` with generators found by
`subgp_gens`: a node at depth ``i`` in the tree of ``G`` is pruned
unless it sifts through the first ``i`` links of a stabilizer chain of ``H``
with the same base.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.simsgroup

julia> s = Perm([2,1,3,4]); t = Perm([1,3,2,4]); u = Perm([1,2,4,3]);

julia> G = SimsGp([s, t], one(s));  # S3 on {1,2,3}, order 6

julia> H = SimsGp([t, u], one(s));  # S3 on {2,3,4}, order 6

julia> K = G ∩ H;

julia> size(K)
2
```
"""
function intersect(G::ASimsGp, H::ASimsGp)
    chG = stabChain(G)
    chH = chainOfOrder(H.gens, H.one, sizeOfGroup(H); base = base(chG))
    accept(g) = memberOfGroup(chH, g)
    prune(h, i) = sifts(chH, h, i)
    gens, N = searchSubgp(chG, accept, prune)
    return simsGpOfOrder(gens, G.one, N)
end

#############################################################################
##
##  Action homomorphisms.
##
##  G acts on 1:n, and on a list `points` of m other objects, such as an
##  orbit or a block system.  The diagonal group of the elements (g, φ(g))
##  acts on 1:n+m, with φ(g) moved to n+1:n+m.  Its stabilizer chain, with
##  the points n+1:n+m first in the base, holds a chain of the image φ(G) in
##  its first m links, and one of the kernel in the rest.  Sifting (1, y)
##  through it finds a preimage of y, and decides whether y is an image at
##  all.
##

"""
    ActionHom

The homomorphism `φ` from a permutation group `G` on `1:n` to the
permutations of a list of `m` points, by an action `under`.  Made by
`action_hom`; see `image`, `preimage` and `kernel`.
"""
struct ActionHom
    n::Int                    # the degree of G
    points::Vector            # the points acted on, numbered 1:m
    index::Dict               # point => number
    under::Function
    images::Vector{Perm}      # the images of the generators of G
    # of the diagonal group, base n+1:n+m first
    chain::Union{Nothing, Link{Perm}}
end

# g on 1:n, y on n+1:n+m
diagonal(g::Perm, y::Perm, n) = Perm([g.list; y.list .+ n])
restrict(d::Perm, n) = Perm(d.list[1:n])

"""
    action_hom(G, points, under)

The action homomorphism of `G` on the list `points`, which must be closed
under the action `under` of the generators of `G`, e.g., an orbit under
`onPoints`, or a block system under `onSets`.  The generators of `G` all have
the degree of `G.one`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.simsgroup

julia> S4 = SimsGp(transpositions(4), Perm(4));

julia> φ = action_hom(S4, orbit(S4.gens, Set([1, 2]), onSets), onSets);

julia> size(image(φ)), size(kernel(φ))
(24, 1)
```
"""
function action_hom(G::APermGp, points, under)
    n, m = degree(G), length(points)
    index = Dict(x => i for (i, x) in enumerate(points))
    images = [Perm([index[under(x, g)] for x in points]) for g in G.gens]
    D = [diagonal(g, y, n) for (g, y) in zip(G.gens, images)]
    base = collect(n+1:n+m)
    # the diagonal group is isomorphic to G
    chain = G isa ASimsGp ?
      chainOfOrder(D, Perm(n + m), sizeOfGroup(G); base) :
      schreier_sims(D, Perm(n + m); base)
    return ActionHom(n, points, index, under, images, chain)
end

"""
    image(φ, g)
    image(φ)

The image of the element `g` under `φ`, a permutation of `1:m`, or the
image group `φ(G)`, as a `SimsGp`.
"""
image(φ::ActionHom, g::Perm) =
  Perm([φ.index[φ.under(x, g)] for x in φ.points])
image(φ::ActionHom) =
  simsGpOfOrder(φ.images, Perm(length(φ.points)),
    sizeOfGroup(φ.chain) ÷ sizeOfGroup(kernelChain(φ)))

"""
    preimage(φ, y)
    preimage(φ, Q)

A preimage of the permutation `y` of `1:m` under `φ`, or `nothing` if `y` is
not in the image; or the full preimage of a subgroup `Q` of the image, as a
`SimsGp`, generated by preimages of the generators of `Q` and the kernel.
"""
function preimage(φ::ActionHom, y::Perm)
    # (1, y) sifts through the chain of the diagonal group with a residue r.
    # If y is an image, r is trivial on n+1:n+m, and (1, y) = r t for an
    # element t = r^-1 (1, y) of the diagonal group, so the part of r^-1 on
    # 1:n maps to y.
    r = sift(φ.chain, diagonal(Perm(φ.n), y, φ.n))
    all(i -> r.list[i] == i, φ.n+1:length(r.list)) || return nothing
    return restrict(inv(r), φ.n)
end

function preimage(φ::ActionHom, Q::APermGp)
    gens = [preimage(φ, y) for y in Q.gens]
    err() = ArgumentError("Q is not a subgroup of the image")
    any(isnothing, gens) && throw(err())
    K = kernel(φ)
    Q isa ASimsGp || return SimsGp([gens; K.gens], Perm(φ.n))
    return simsGpOfOrder([gens; K.gens], Perm(φ.n),
      sizeOfGroup(Q) * sizeOfGroup(K))
end

"""
    kernel(φ)

The kernel of `φ`, as a `SimsGp`: the links of the chain of the diagonal
group after the base points `n+1:n+m` fix these points.
"""
function kernel(φ::ActionHom)
    link = kernelChain(φ)
    gens = [restrict(g, φ.n) for g in strong_gens(link)]
    return simsGpOfOrder(gens, Perm(φ.n), sizeOfGroup(link))
end

# the links of the chain of the diagonal group that fix n+1:n+m
function kernelChain(φ::ActionHom)
    link = φ.chain
    while !isnothing(link) && link.point > φ.n
        link = link.next
    end
    return link
end

#############################################################################
##
##  Centralizers and conjugacy, by backtrack search with a base along the
##  cycles of an element.
##

"""
    centralizer(G, z)

The centralizer of the permutation `z` in `G`, as a `SimsGp`, by backtrack
search through a stabilizer chain of `G` whose base runs along the cycles of
`z`.  An element `g` centralizes `z` if and only if `(b^z)^g = (b^g)^z` for
all points `b`, so that the image of a base point `b^z` is determined by the
image of the base point `b` before it: all other branches are pruned.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.simsgroup

julia> S5 = SimsGp([Perm([2, 3, 4, 5, 1]), Perm([2, 1, 3, 4, 5])], Perm(5));

julia> C = centralizer(S5, Perm([2, 1, 4, 3, 5]));     # of (1,2)(3,4)

julia> size(C), Perm([3, 4, 1, 2, 5]) in C
(8, true)
```
"""
function centralizer(G::ASimsGp, z::Perm,
  (chain, bs, pairs) = cycleBase(G, z))
    gens, N = searchSubgp(chain, g -> z^g == z, respects(bs, pairs, z), 1,
      forcing(bs, pairs, z))
    return simsGpOfOrder(gens, G.one, N)
end

# does h, with the images of b_1, ..., b_i fixed, agree there with z^h = g?
# If b_k = b_j^z, that is b_k^h = (b_j^h)^g: `prune` for the searches
respects(bs, pairs, g) = (h, i) ->
  all(((j, k),) -> max(j, k) > i || bs[k]^h == (bs[j]^h)^g, pairs)

# with b_i = b_j^z, j < i, the image of b_i under h with z^h = g is
# (b_j^h)^g: `forced` for `first_leaf`
function forcing(bs, pairs, g)
    pre = zeros(Int, length(bs))
    for (j, k) in pairs
        j < k && (pre[k] = j)
    end
    return (h, i) -> pre[i] == 0 ? 0 : (bs[pre[i]]^h)^g
end

# a stabilizer chain of G with its base bs along the cycles of z, the longest
# first, and the pairs (j, k) of base points with b_k = b_j^z.  The base
# starts with as many points as a base of G has, as a longer one makes
# Schreier-Sims slow; it is extended as needed.
function cycleBase(G::ASimsGp, z::Perm)
    cs = sort(filter(c -> length(c) > 1, cycles(z)), by = length, rev = true)
    pts = reduce(vcat, cs; init = Int[])
    pts = pts[1:min(end, length(base(stabChain(G))))]
    chain = chainOfOrder(G.gens, G.one, sizeOfGroup(G); base = pts)
    bs = base(chain)
    pos = Dict(b => i for (i, b) in enumerate(bs))
    pairs = [(j, pos[bs[j]^z])
      for j in eachindex(bs) if haskey(pos, bs[j]^z)]
    return chain, bs, pairs
end

# the length of the cycle of each point under z
function cycleLengths(z::Perm)
    lens = zeros(Int, length(z.list))
    for c in cycles(z), x in c
        lens[x] = length(c)
    end
    return lens
end

"""
    conjugator(G, z, g)

An element `h` of `G` with `z^h == g`, or `nothing` if `z` and `g` are not
conjugate in `G`, by backtrack search as for `centralizer`, through a chain
whose base runs along the cycles of `z`: as `(b^z)^h = (b^h)^g`, the image
of a base point `b^z` is determined by the image of `b`, and `b` must go
to a point on a cycle of the same length under `g`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.simsgroup

julia> A4 = SimsGp([Perm(4, [[1, 2, 3]]), Perm(4, [[2, 3, 4]])], Perm(4));

julia> z = Perm(4, [[1, 2, 3]]);

julia> g = z^Perm(4, [[2, 3, 4]])
Perm([3, 2, 4, 1])

julia> h = conjugator(A4, z, g); z^h == g
true

julia> conjugator(A4, z, Perm(4, [[1, 3, 2]]))    # z^-1, not conjugate
```
"""
function conjugator(G::ASimsGp, z::Perm, g::Perm,
  (chain, bs, pairs) = cycleBase(G, z))
    shape(z) == shape(g) || return nothing
    lz, lg = cycleLengths(z), cycleLengths(g)
    agrees = respects(bs, pairs, g)
    prune(h, i) = lz[bs[i]] == lg[bs[i]^h] && agrees(h, i)
    accept(h) = z^h == g
    return first_leaf(chain, G.one, 1, accept, prune, forcing(bs, pairs, g))
end

"""
    classReps(G::ASimsGp)

Representatives of the conjugacy classes of `G`, found without listing the
elements: random elements (uniform, from the stabilizer chain) and their
powers, each tested for conjugacy with the representatives of the same
cycle shape found so far by [`conjugator`](@ref), until the class lengths
``|G : C_G(z)|`` add up to ``|G|``.  Returns the representatives `reps`,
sorted by element order, the identity first, their class lengths `lens`
(`Int`s, or `BigInt`s if ``|G|`` exceeds `typemax(Int)`) and their
centralizers `cents`.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.simsgroup

julia> S5 = SimsGp([Perm(5, [[1, 2]]), Perm(5, [[1, 2, 3, 4, 5]])], Perm(5));

julia> c = classReps(S5); print(sort(c.lens))
[1, 10, 15, 20, 20, 24, 30]
```
"""
function classReps(G::ASimsGp)
    c = findClasses(G, _ -> (randomGroupElement(G), 0))
    return (reps = c.reps, lens = c.lens, cents = c.cents)
end

# the classes of G, from the elements g of pairs (g, k) = next(found), where
# `found` tells if the last one gave a new class.  In `powers`, a
# representative g^e has the pair (k, e); the identity has (1, 0).
function findClasses(G, next)
    N = size(G)
    reps, shapes, bases, cents = Perm[], Vector{Int}[], [], SimsGp[]
    powers = Tuple{Int, Int}[]
    total = Ref(big(0))
    function consider(g, k, e)        # a new class?
        s = shape(g)
        for i in eachindex(reps)
            shapes[i] == s || continue
            isnothing(conjugator(G, reps[i], g, bases[i])) || return false
        end
        cb = cycleBase(G, g)
        C = centralizer(G, g, cb)
        push!(reps, g); push!(shapes, s); push!(bases, cb); push!(cents, C)
        push!(powers, (k, e))
        total[] += N ÷ size(C)
        return true
    end
    found = consider(G.one, 1, 0)
    while total[] < N
        g, k = next(found)
        found = consider(g, k, 1)
        found || continue
        for e in 2:order(g)-1
            total[] < N && consider(g^e, k, e)
        end
    end
    p = sortperm(reps, by = order)
    lens = fitInt(N, [N ÷ size(cents[i]) for i in p])
    return (reps = reps[p], lens = lens, cents = cents[p],
      powers = powers[p])
end

"""
    ClassProgram(n, pairs, powers)

A straight line program for class representatives, as made by
[`classRepsWithProgram`](@ref).  From `n` generators ``x_1, \\dots, x_n``
it forms the products ``x_{n+k} = x_i x_j`` for the `k`-th pair `(i, j)` in
`pairs`, where ``i, j < n + k``.  The results are the powers ``x_k^e`` for
the pairs `(k, e)` in `powers`.

A program `prog` is applied to `n` elements `xs` of any one type with `*`
and `^` by `prog(xs)`, which returns the vector of the results.  Products
that no result needs are left out, and each product is a task of its own, so
they run in parallel if Julia has several threads.

# Examples
```jldoctest
julia> using OrbitAl.simsgroup

julia> prog = ClassProgram(2, [(1, 2), (3, 1)], [(1, 0), (2, 1), (4, 2)]);

julia> print(prog(["a", "b"]))        # words: "a" * "b" == "ab"
["", "b", "abaaba"]
```
"""
struct ClassProgram
    n::Int
    pairs::Vector{Tuple{Int, Int}}
    powers::Vector{Tuple{Int, Int}}
end

function (prog::ClassProgram)(xs::AbstractVector{T}) where T
    n = prog.n
    err() = ArgumentError("the program needs $n generators")
    length(xs) == n || throw(err())
    needed = Set(first.(prog.powers))
    for k in reverse(eachindex(prog.pairs))
        n + k in needed && union!(needed, prog.pairs[k])
    end
    products = Dict{Int, Task}()
    x(k) = k <= n ? xs[k] : fetch(products[k])::T
    for (k, (i, j)) in enumerate(prog.pairs)
        n + k in needed && (products[n + k] = Threads.@spawn x(i) * x(j))
    end
    return T[fetch(t) for t in [Threads.@spawn x(k)^e
      for (k, e) in prog.powers]]
end

"""
    classRepsWithProgram(G::ASimsGp)

The conjugacy classes of `G` as by [`classReps`](@ref), with a
[`ClassProgram`](@ref) `prog` that computes the representatives from the
generators: `prog(G.gens) == reps`.  Applied to the images of the generators
under a homomorphism, it gives the images of the representatives: to words,
matrices, or elements of a larger group.

Instead of uniform random elements it takes products of two elements of a
pool, at first the generators.  The pool grows by the products that give new
classes, and by some others, so the program stays short.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.simsgroup

julia> S4 = SimsGp([Perm(4, [[1, 2]]), Perm(4, [[1, 2, 3, 4]])], Perm(4));

julia> c = classRepsWithProgram(S4); c.prog(S4.gens) == c.reps
true

julia> mats = [[0 1 0; 1 0 0; 0 0 1], [0 0 -1; 1 0 -1; 0 1 -1]];

julia> chi = [sum(m[i, i] for i in 1:3) for m in c.prog(mats)];

julia> sum(c.lens .* chi .^ 2)        # an irreducible character of S4
24
```
"""
function classRepsWithProgram(G::ASimsGp)
    n, pool, pairs = length(G.gens), copy(G.gens), Tuple{Int, Int}[]
    count = Ref(0)
    function next(found)
        t = count[] += 1
        t <= n && return pool[t], t
        # the last product stays if it gave a new class, and the first 50
        # and every 100th in any case
        if t > n + 1 && !(found || t <= 50 || t % 100 == 0)
            pop!(pool); pop!(pairs)
        end
        i, j = rand(eachindex(pool), 2)
        push!(pool, pool[i] * pool[j]); push!(pairs, (i, j))
        return pool[end], length(pool)
    end
    c = findClasses(G, next)
    return (reps = c.reps, lens = c.lens, cents = c.cents,
      prog = ClassProgram(n, pairs, c.powers))
end

"""
    classOf(G::ASimsGp, reps)

A function that takes an element of `G` to the number of its conjugacy
class, for representatives `reps` of all classes, as from
[`classReps`](@ref).  It tests for conjugacy, by [`conjugator`](@ref), with
the representatives of the same cycle shape except the last, so an element
with a shape of its own needs no test.  Whether an element is in `G` is not
checked.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.simsgroup

julia> y = Perm(5, [[1, 2, 3]]); z = Perm(5, [[1, 2, 3, 4, 5]]);

julia> A5 = SimsGp([y, z], Perm(5)); t = Perm(5, [[1, 2], [3, 4]]);

julia> cl = classOf(A5, [A5.one, t, y, z, z^2]);

julia> print([cl(z^k) for k in 0:4], " ", cl(z * t))
[1, 4, 5, 5, 4] 3
```
"""
function classOf(G::ASimsGp, reps)
    index = Dict{Vector{Int}, Vector{Int}}()          # the classes by shape
    for (i, z) in enumerate(reps)
        push!(get!(Vector{Int}, index, shape(z)), i)
    end
    bases = Dict(i => cycleBase(G, reps[i])
      for is in values(index) for i in is[1:end-1])
    return function (g)
        is = index[shape(g)]
        conj(i) = !isnothing(conjugator(G, reps[i], g, bases[i]))
        return is[something(findfirst(conj, is[1:end-1]), length(is))]
    end
end

"""
    powerMaps(reps, classOf)
    powerMaps(G::ASimsGp, reps)

The power maps of a group with class representatives `reps`, as in a
[`ClassHead`](@ref OrbitAl.charweyl.ClassHead): `pw[i][k+1]` is the class of
the `k`-th power of an element of class `i`, for `k` in `0:order-1`.  The
function `classOf` takes an element to the number of its class; for a group
`G` it is that of [`classOf`](@ref).  It is used for the powers by primes
only, as the others follow.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.simsgroup

julia> S3 = SimsGp([Perm(3, [[1, 2]]), Perm(3, [[1, 2, 3]])], Perm(3));

julia> print(powerMaps(S3, classReps(S3).reps))
[[1], [1, 2], [1, 3, 3]]
```
"""
function powerMaps(reps, classOf)
    ords, e = order.(reps), findfirst(isidentity, reps)
    primes = [Dict(p => classOf(z^p) for p in 2:o-1 if isprime(p))
      for (z, o) in zip(reps, ords)]
    # the class of the k-th power: first the p-th power, for a prime p | k
    function power(i, k)
        k = mod(k, ords[i])
        k == 0 && return e
        k == 1 && return i
        p = first(first(primePowers(k)))
        return power(primes[i][p], k ÷ p)
    end
    return [[power(i, k) for k in 0:o-1] for (i, o) in enumerate(ords)]
end
powerMaps(G::ASimsGp, reps) = powerMaps(reps, classOf(G, reps))

#############################################################################
##
##  Sylow subgroups, by reduction to smaller groups.
##
##  A Sylow p-subgroup of G is found in a smaller group: the preimage of a
##  Sylow subgroup of the action on an orbit or on a block system, or the
##  centralizer of a p-central element z.  If z is central in G, G acts on
##  the cycles of z with a p-group as kernel.  Each step reduces the order of
##  the group, or its degree (in an image).
##

# a block system from the chain: the first base point a, and G_a from the
# next link
function blockSystem(G::ASimsGp)
    chain = stabChain(G)
    isnothing(chain) && return nothing
    return blockSystem(G, chain.point, strong_gens(chain.next))
end

# the preimage of a Sylow subgroup of the image of G on `points`, or nothing,
# if that image is a p-group and so gives no reduction
function sylow_preimage(G, points, under, p)
    φ = action_hom(G, points, under)
    I = image(φ)
    m = size(I)
    m == ppart(m, p) && return nothing
    return preimage(φ, sylowSubgroup(I, p))
end

"""
    sylowSubgroup(G::ASimsGp, p)

A Sylow `p`-subgroup of `G`, as a `SimsGp`, by reduction to smaller groups:

1. if `G` is intransitive on the points it moves: the preimage of a Sylow
   subgroup of the action on an orbit, unless that action is a `p`-group;
2. if `G` is imprimitive: the same with the action on a block system;
3. otherwise, or if these actions are `p`-groups: the centralizer of a
   `p`-central element `z` of order `p`, found among powers of random
   elements, with the full `p`-part of `|G|`.  If `z` is central in `G`,
   then the kernel of the action on the cycles of `z` is a `p`-group, and the
   preimage of a Sylow subgroup of the image is one of `G`.

`p` must be a prime.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.simsgroup, OrbitAl.permgroups

julia> M24 = SimsGp(permgroups.m24, Perm(24));

julia> size(sylowSubgroup(M24, 2))
1024
```
"""
function sylowSubgroup(G::ASimsGp, p::Int)
    isprime(p) || throw(ArgumentError("p = $p is not a prime"))
    N = size(G)
    N % p == 0 || return SimsGp(Perm[], G.one)
    N == ppart(N, p) && return SimsGp(G.gens, G.one, stabChain(G))

    orbs = orbitsOfGroup(G, support(G))
    if length(orbs) > 1                              # 1. intransitive
        for O in orbs
            H = sylow_preimage(G, O, onPoints, p)
            isnothing(H) || return sylowSubgroup(H, p)
        end
    else                                             # 2. imprimitive?
        blocks = blockSystem(G)
        isnothing(blocks) || begin
            H = sylow_preimage(G, Set.(blocks), onSets, p)
            isnothing(H) || return sylowSubgroup(H, p)
        end
    end

    while true                                  # 3. a p-central element z
        x = rand(G)
        o = order(x)
        o % p == 0 || continue
        z = x^(o ÷ p)
        C = centralizer(G, z)
        ppart(size(C), p) == ppart(N, p) || continue
        size(C) < N && return sylowSubgroup(C, p)
        # z is central: the kernel on the cycles of z is a p-group
        φ = action_hom(G, Set.(cycles(z)), onSets)
        return preimage(φ, sylowSubgroup(image(φ), p))
    end
end

#############################################################################
##
##  Numbering the elements by the chain.  With base b_1, ..., b_k and
##  transversals U_1, ..., U_k, each element is g = u_k ... u_1 for unique
##  u_i in U_i, and u_i is the transversal element for the image of b_i
##  under g u_1^-1 ... u_(i-1)^-1 (as `sift` finds it).  The positions of
##  these images in the orbits are the digits of the number of g, in mixed
##  radix: no hashing, only k(k+1)/2 point images.
##

"""
    ChainIndex(chain, n)

The stabilizer chain `chain` of a group of permutations of `1:n` as flat
tables, which number its elements without hashing.  With base points
``b_1, …, b_k`` and transversals ``U_1, …, U_k``, each element is
``g = u_k ⋯ u_1`` for unique ``u_i ∈ U_i``, and the positions
``d_i`` of the ``u_i`` in the orbits, from 0, are its *digits*
(see [`chainDigits`](@ref)).  Its number, from 1, is ``g`` in mixed
radix, with ``d_1`` the most significant digit: `E(g)` for a
`ChainIndex` `E`, and [`chainElement`](@ref) is the inverse.  The group
order must fit into an `Int`.  `E(g)` is meant for elements ``g`` of the
group: it looks only at the images of the base points, and is a `KeyError`
if no element of the group has these images.

The fields are `base`, `orbits` (orbit `i` in the order of the digits),
`pos` (`pos[i][y]`, the digit of the point `y` in orbit `i`, `-1` if it
is not in the orbit), `invs` and `reps` (`reps[i][d+1]`, the
transversal element ``u_i`` with digit `d`, as a `Perm`, and its inverse
as a list of images), and `strides` (`strides[i]`, the order of the
stabilizer of ``b_1, …, b_i``).

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.simsgroup

julia> a, b = Perm([2, 3, 4, 1]), Perm([2, 1, 3, 4]);

julia> E = ChainIndex(schreier_sims([a, b], Perm(4); base = 1:3), 4);

julia> E.base, E.strides
([1, 2, 3], [6, 2, 1])

julia> E(b * a), chainElement(E, E(b * a), Perm(4)) == b * a
(15, true)
```
"""
struct ChainIndex
    base::Vector{Int}
    orbits::Vector{Vector{Int}}
    pos::Vector{Vector{Int}}
    invs::Vector{Vector{Vector{Int}}}
    reps::Vector{Vector{Perm}}
    strides::Vector{Int}
end

function ChainIndex(chain, n)
    errOrder() = ArgumentError("the group order exceeds typemax(Int)")
    sizeOfGroup(chain) <= typemax(Int) || throw(errOrder())
    base, orbits, pos = Int[], Vector{Int}[], Vector{Int}[]
    invs, reps = Vector{Vector{Int}}[], Vector{Perm}[]
    link = chain
    while !isnothing(link)
        push!(base, link.point)
        push!(orbits, copy(link.orbit))
        p = fill(-1, n)
        for (d, y) in enumerate(link.orbit)
            p[y] = d - 1
        end
        push!(pos, p)
        us = [transversal(link, y) for y in link.orbit]
        push!(reps, us)
        push!(invs, [invperm(u.list) for u in us])
        link = link.next
    end
    strides = ones(Int, length(base))
    for i in length(base)-1:-1:1
        strides[i] = strides[i+1] * length(reps[i+1])
    end
    return ChainIndex(base, orbits, pos, invs, reps, strides)
end

"""
    chainDigits(E::ChainIndex, imgs, ds = zeros(Int, length(imgs)))

The digits ``d_1, …, d_m`` of the elements that map the first `m` base
points of `E` to the points `imgs`, written into `ds`, or `nothing` if
there are none.  Each digit is found with the earlier ones: ``d_i`` is
the position of the image of ``b_i`` under ``g u_1^{-1} ⋯
u_{i-1}^{-1}``.  With all base points, the digits of the one element
that maps them to `imgs`; [`chainElement`](@ref) builds it.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.simsgroup

julia> a, b = Perm([2, 3, 4, 1]), Perm([2, 1, 3, 4]);

julia> E = ChainIndex(schreier_sims([a, b], Perm(4); base = 1:3), 4);

julia> ds = chainDigits(E, [4, 3]); print(ds)
[3, 1]

julia> chainElement(E, ds, Perm(4))
Perm([4, 3, 1, 2])
```
"""
function chainDigits(E::ChainIndex, imgs, ds = zeros(Int, length(imgs)))
    errImgs() = ArgumentError("more images than base points")
    length(imgs) <= length(E.base) || throw(errImgs())
    for (i, y) in enumerate(imgs)
        for j in 1:i-1                        # y^(u_1^-1 ... u_(i-1)^-1)
            y = E.invs[j][ds[j]+1][y]
        end
        d = E.pos[i][y]
        d < 0 && return nothing
        ds[i] = d
    end
    return ds
end

##  the number of the element g, from 1, with its digits written into ds
function (E::ChainIndex)(g::Perm, ds = zeros(Int, length(E.base)))
    found = chainDigits(E, (b^g for b in E.base), ds)
    isnothing(found) && throw(KeyError(g))
    return sum(prod, zip(ds, E.strides); init = 1)
end

"""
    chainElement(E::ChainIndex, idx::Integer, one)
    chainElement(E::ChainIndex, ds::AbstractVector, one)

The element with number `idx`, or with digits `ds`, for the
`ChainIndex` `E`: ``u_k ⋯ u_1``, with ``u_i`` the identity `one`
beyond the given digits.  See [`ChainIndex`](@ref) and
[`chainDigits`](@ref).
"""
function chainElement(E::ChainIndex, idx::Integer, one::Perm)
    ds = zeros(Int, length(E.base))
    idx -= 1
    for i in eachindex(E.base)                # d_1 most significant
        ds[i], idx = divrem(idx, E.strides[i])
    end
    return chainElement(E, ds, one)
end

function chainElement(E::ChainIndex, ds::AbstractVector, one::Perm)
    us = (E.reps[i][ds[i]+1] for i in length(ds):-1:1)
    return prod(us; init = one)                           # u_k ... u_1
end

##  all elements, in the order of their numbers, built in place: with the
##  first digits fixed, the partial product u_i ... u_1 is kept in a buffer
##  per level, and each element costs one product, written straight into
##  the new element.  (Left multiplication: (u a)[k] = a[u[k]].)
function elements(E::ChainIndex, one::Perm)
    k = length(E.base)
    elts = Perm[]
    sizehint!(elts, prod(length, E.reps))
    bufs = [similar(one.list) for _ in 1:k-1]
    descend!(elts, bufs, E, 1, one.list)
    return elts
end

##  the elements with the first i - 1 digits fixed, a = u_(i-1) ... u_1,
##  pushed to elts
function descend!(elts, bufs, E::ChainIndex, i, a)
    k = length(E.base)
    for u in E.reps[i]
        us = u.list
        b = i == k ? similar(a) : bufs[i]
        @inbounds for j in eachindex(b)
            b[j] = a[us[j]]
        end
        i == k ? push!(elts, Perm(b)) : descend!(elts, bufs, E, i + 1, b)
    end
end

#############################################################################
##
##  The conjugacy classes, by the numbers of the elements.  With the elements
##  numbered by the stabilizer chain instead of a dictionary, listing them
##  takes no search, and finding the number of an element, such as a
##  conjugate, no hashing, only a few point images.
##

# the class numbers of the elements, looked up by their numbers
struct ClassMap
    index::ChainIndex
    number::Vector{Int}
    ds::Vector{Int}
end
getindex(c::ClassMap, g::Perm) = c.number[c.index(g, c.ds)]

"""
    elementClasses(G::ASimsGp)

The conjugacy classes of `G` and the class number of each element, as for
any permutation group: a pair `(cls, class)`, with `class[g]` the number of
the class of `g`.
"""
function elementClasses(G::ASimsGp)
    chain = stabChain(G)
    isnothing(chain) && return [[G.one]], Dict(G.one => 1)
    E = ChainIndex(chain, length(G.one.list))
    elts = elements(E, G.one)

    ds = zeros(Int, length(E.base))
    cls, number = conjugacyClasses(elts, G.gens, x -> E(x, ds))
    return cls, ClassMap(E, number, ds)
end

end # module
