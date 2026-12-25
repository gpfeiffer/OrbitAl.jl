#############################################################################
##
#A  vecenum.jl                                                        OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  A vector enumerator for Hecke algebras: the coset enumerator, with
#C  cosets as basis vectors and linear Union-Find for the coincidences.
##
#D  This package is developed, documented and tested with Claude Code.
##
module vecenum

using ..sparsevec
import ..sparsevec: nonzero
import ..unionfind: unite!, isunit, commutes, echelon!, lastInactive,
    unitInverse
import ..enumerator: cyclicReduce, isInvolution, is_active, active_cosets

export VectorTable, vector_enum, knownact, matrices, is_active, active_cosets

const Row{C} = Union{Nothing, SparseVec{C}}

"""
    VectorTable{C}

A vector table under construction, with coefficients of type `C`.  The
cosets `1, 2, 3, ...` are basis vectors ``e_1, e_2, e_3, \\dots``;
`next[x][s]` is the image ``e_x.s``, as a `SparseVec`, or `nothing` if not
yet known.  `parent` holds the linear relations between the cosets (see
[`OrbitAl.unionfind`](@ref Union-Find)), `dead` the rows `(i, s, w)` of
eliminated cosets, `pending` the relations that have no unit coefficient
(yet), and `words[x]` is the word that defined coset `x` from the module
generator `start[x]`, one of the first cosets ``x_1, \\dots, x_m``.  The
`relators` act as 0 on every coset, the `modrels` only on the module
generators: each is a list of terms `(j, c, word)`, for ``c\\, x_j.w``
(on the image of ``x_j`` under `parent`, should it be eliminated).  The
letters of the words are `1:nletters`, the generators of the algebra.
"""
mutable struct VectorTable{C}
    one::C                                     # the coefficient 1
    next::Vector{Vector{Row{C}}}               # next[x][s]: x.s, or nothing
    words::Vector{Vector{Int}}                 # the defining words
    start::Vector{Int}                         # ... from x_start[x]
    parent::Dict{Int, SparseVec{C}}            # linear Union-Find
    dead::Vector{Tuple{Int, Int, SparseVec{C}}}    # rows of dead cosets
    pending::Vector{SparseVec{C}}              # relations without a unit
    relators::Vector{Vector{Tuple{C, Vector{Int}}}}
    nletters::Int                              # generators of the algebra
    modrels::Vector{Vector{Tuple{Int, C, Vector{Int}}}}  # at x_j only
    # the tasks still to be done, those that wait for an unknown entry
    # (x, s), and for each of these the number of wakes it still needs
    queue::Vector{NTuple{3, Int}}
    watch::Dict{Tuple{Int, Int}, Vector{NTuple{3, Int}}}
    waiting::Dict{NTuple{3, Int}, Int}
end

VectorTable(c::C, relators, nletters, modrels = []) where C =
    VectorTable{C}(c, [], [], [], Dict(), [], [], relators, nletters,
                   modrels, [], Dict(), Dict())

basis(T::VectorTable, i) = SparseVec([i], [T.one])

"""
    is_active(T::VectorTable, x)

Whether coset `x` is active, that is, has not been eliminated by a relation.
"""
is_active(T::VectorTable, x) = !haskey(T.parent, x)

"""
    active_cosets(T::VectorTable)

The list of active cosets of `T`.  Once the enumeration is complete, these
form a basis of the module.
"""
active_cosets(T::VectorTable) =
    filter(x -> is_active(T, x), eachindex(T.next))

##  the tasks: (RELATOR, x, r) relator r at coset x, (MODREL, 0, r) module
##  relator r at the module generators, (DEAD, k, 0) the dead row T.dead[k]
const RELATOR, MODREL, DEAD = 1, 2, 3

##  a new coset x_j.word, with all relators to be applied at it
function newcoset!(T::VectorTable, word, j = 1)
    push!(T.next, fill(nothing, T.nletters))
    push!(T.words, word)
    push!(T.start, j)
    x = length(T.next)
    append!(T.queue, (RELATOR, x, r) for r in eachindex(T.relators))
    return x
end

##  the quadratic relators T_s^2 - (q-1) T_s - q, and l - r for the relations
##  l = r of the presentation, as lists of pairs (coefficient, word)
function heckeRelators(genrel, q, c)
    rels = [[(c, [s, s]), (-(q - 1) * c, [s]), (-q * c, Int[])]
            for s in genrel.gens]
    append!(rels, [[(c, l), (-c, r)] for (l, r) in genrel.rels])
end

##  a linear combination, collected as terms (positions poss, coefficients
##  vals) in any order, and added up in one pass by addUp: the terms
##  sorted by position, equal positions added, zeros dropped.  (Adding one
##  vector at a time copies the sum each time.)
function addTerm!(poss, vals, c, w::SparseVec)
    for (i, x) in zip(w.poss, w.vals)
        push!(poss, i)
        push!(vals, c * x)                 # c acts from the left
    end
end

function addUp(poss, vals)
    if all(k -> poss[k] < poss[k+1], 1:length(poss)-1)   # already in order
        return nonzero(poss, vals)
    end
    ps, vs = Int[], similar(vals, 0)
    for k in sortperm(poss)
        if isempty(ps) || last(ps) != poss[k]
            push!(ps, poss[k]); push!(vs, vals[k])
        else
            vs[end] += vals[k]
        end
    end
    return nonzero(ps, vs)
end

##  find, with path compression: parent[i] is reduced to active cosets
##  when it is used, and stored, so that later finds do not walk the same
##  chain again; then every eliminated coset of v is replaced in one pass.
##  (Not in unionfind.find, which an Eliminator uses with coefficients
##  that would have to follow.)  The recursion goes as deep as the chain is
##  long: a chain of tens of thousands of cosets overflows the stack
function find!(T::VectorTable, v::SparseVec)
    lastInactive(T.parent, v) > 0 || return v
    poss, vals = Int[], similar(v.vals, 0)
    for (i, c) in zip(v.poss, v.vals)
        if is_active(T, i)
            push!(poss, i)
            push!(vals, c)
        else
            p = T.parent[i]
            lastInactive(T.parent, p) > 0 && (p = T.parent[i] = find!(T, p))
            addTerm!(poss, vals, c, p)
        end
    end
    return addUp(poss, vals)
end

##  the relation variants: the relators rels, then for each relator
##  a l - a r (a a unit, l and r words in invertible letters) the relators
##  c w - c for all rotations w of l r^-1, cyclically reduced, and of its
##  inverse, and the relators s invr[s] - c for the invertible generators s,
##  each once.  Valid as the generators act invertibly, by invr; a rotation
##  of a relator at a coset is the relator at another coset on its cycle
function variantsRelators(rels, invr, c)
    inverse(w) = reverse(invr[w])
    invertible(w) = all(s -> invr[s] > 0, w)
    grouplike(r) = length(r) == 2 && isunit(r[1][1]) &&
        r[1][1] == -r[2][1] && invertible(r[1][2]) && invertible(r[2][2])
    seen = Set(w for r in rels if grouplike(r)
               for (l, w) in ((r[1][2], r[2][2]), (r[2][2], r[1][2]))
               if isempty(l))
    vars = [[s, invr[s]] for s in eachindex(invr) if invr[s] > 0]
    for r in filter(grouplike, rels)
        w = cyclicReduce([r[1][2]; inverse(r[2][2])], invr)
        isempty(w) && continue
        for v in (w, inverse(w)), k in eachindex(v)
            push!(vars, [v[k:end]; v[1:k-1]])
        end
    end
    rels = copy(rels)
    for w in vars
        w in seen && continue
        push!(seen, w)
        push!(rels, [(c, w), (-c, Int[])])
    end
    return rels
end

##  the partial action: v.word and (0, 0), or nothing and the first
##  unknown entry (j, s) on the way
function underWordPartial(T::VectorTable, v, word)
    for s in word
        v = find!(T, v)
        poss, vals = Int[], similar(v.vals, 0)
        for (j, h) in zip(v.poss, v.vals)
            w = T.next[j][s]
            isnothing(w) && return nothing, (j, s)
            addTerm!(poss, vals, h, w)
        end
        v = addUp(poss, vals)
    end
    return find!(T, v), (0, 0)
end

"""
    knownact(T::VectorTable, v, word)

The image `v.word`, if the table knows it, and `nothing` otherwise.
"""
knownact(T::VectorTable, v, word) = first(underWordPartial(T, v, word))

##  the entry (j, s) is known now, or its coset died: queue the tasks that
##  wait for it and have no other wake left to wait for.  A task that is
##  not in `waiting` is in the queue already, or done
function wake!(T::VectorTable, j, s)
    tasks = pop!(T.watch, (j, s), nothing)
    isnothing(tasks) && return
    for task in tasks
        c = get(T.waiting, task, 0)
        if c == 1
            delete!(T.waiting, task)
            push!(T.queue, task)
        elseif c > 1
            T.waiting[task] = c - 1
        end
    end
end

##  x.s = w, for an unknown entry x.s
function setImage!(T::VectorTable, x, s, w)
    T.next[x][s] = w
    wake!(T, x, s)
end

##  define a new coset y = x.s
function sprout!(T::VectorTable, x, s)
    y = newcoset!(T, [T.words[x]; s], T.start[x])
    setImage!(T, x, s, basis(T, y))
    return y
end

##  the relation v = 0: Union-Find with consequences.  It eliminates a
##  coset, whose rows become tasks, or waits for a unit coefficient
function unite!(T::VectorTable, v)
    i = unite!(T.parent, find!(T, v))
    i == -1 && push!(T.pending, v)
    i > 0 || return
    for s in 1:T.nletters
        w = T.next[i][s]
        isnothing(w) || begin
            push!(T.dead, (i, s, w))
            push!(T.queue, (DEAD, length(T.dead), 0))
        end
        T.next[i][s] = nothing
        wake!(T, i, s)
    end
end

##  the relation sum u.s + constant = 0, for the terms (u, s): a relation
##  between the cosets, or a deduction if exactly one entry is unknown and
##  its coefficient is a unit.  Returns nothing, or the unknown entries to
##  wait for
function settle!(T::VectorTable, terms, constant)
    poss, vals = copy(constant.poss), copy(constant.vals)
    unknown = Dict{Tuple{Int, Int}, typeof(T.one)}()
    for (u, s) in terms
        u = find!(T, u)
        for (j, h) in zip(u.poss, u.vals)
            w = T.next[j][s]
            if isnothing(w)
                unknown[(j, s)] = get(unknown, (j, s), zero(h)) + h
            else
                addTerm!(poss, vals, h, w)
            end
        end
    end
    filter!(p -> !iszero(p.second), unknown)
    v = find!(T, addUp(poss, vals))
    if isempty(unknown)
        iszero(v) || unite!(T, v)
        return nothing
    elseif length(unknown) == 1 && isunit(only(values(unknown)))
        ((j, s), h) = only(unknown)
        setImage!(T, j, s, find!(T, -(unitInverse(h) * v)))
        return nothing
    end
    return collect(keys(unknown))
end

##  the relation sum c v.word = 0, for the terms (v, c, word): nothing, or
##  the unknown entries to wait for (only the first, while a prefix is
##  unknown)
function applyTerms!(T::VectorTable, rel)
    terms = Tuple{SparseVec{typeof(T.one)}, Int}[]
    constant = zero(basis(T, 1))
    for (v, c, word) in rel
        if isempty(word)
            constant += c * v
        else
            u, b = underWordPartial(T, v, @view word[1:end-1])
            isnothing(u) && return [b]
            push!(terms, (c * u, word[end]))
        end
    end
    return settle!(T, terms, constant)
end

##  the relator rel at the vector v
applyRelator!(T::VectorTable, v::SparseVec, rel) =
    applyTerms!(T, ((v, c, word) for (c, word) in rel))

##  do a task: nothing, or the unknown entries to wait for
function run!(T::VectorTable, (kind, x, r))
    if kind == RELATOR
        is_active(T, x) || return nothing  # a combination of active ones
        return applyRelator!(T, basis(T, x), T.relators[r])
    elseif kind == MODREL                  # at x_j, or what it has become
        return applyTerms!(T, ((find!(T, basis(T, j)), c, word)
                               for (j, c, word) in T.modrels[r]))
    else                                   # the dead row e_i.s = w
        (i, s, w) = T.dead[x]
        return settle!(T, [(basis(T, i), s)], -w)
    end
end

##  retry the pending relations, with what is known now, and reduce them
##  against each other if that does not help.  Whether a coset was
##  eliminated
function retry!(T::VectorTable)
    isempty(T.pending) && return false
    n = length(T.parent)
    function again()
        pending, T.pending = T.pending, empty(T.pending)
        foreach(v -> unite!(T, v), pending)
        return length(T.parent) > n
    end
    again() && return true
    length(T.pending) > 1 && commutes(T.one) &&
        echelon!(T.parent, T.pending) > 0 || return false
    return again()
end

##  all deductions possible now: do the tasks in the queue, and those they
##  wake, until none is left, then retry the pending relations.  A task
##  that cannot be done waits for each of its unknown entries, and is
##  queued again only when all but one of them are known (or their cosets
##  died): a deduction needs one unknown entry, a relation none.
##  Registrations left from an earlier wait of the same task only count
##  down early: a task queued too soon waits again.  Unknown entries that
##  merge or cancel are still counted: such a task is queued later than
##  possible, but at the latest when all of its entries are known
function drain!(T::VectorTable)
    while true
        for task in T.queue                # the queue grows while we loop
            bs = run!(T, task)
            isnothing(bs) && continue
            T.waiting[task] = max(length(bs) - 1, 1)
            for b in bs
                push!(get!(T.watch, b, NTuple{3, Int}[]), task)
            end
        end
        empty!(T.queue)
        retry!(T) || return
    end
end

##  x_1.word, defining new cosets on the way where necessary
function underWordSprout!(T::VectorTable, word)
    while true
        drain!(T)
        _, (y, t) = underWordPartial(T, basis(T, 1), word)
        y == 0 && return
        sprout!(T, y, t)
    end
end

##  find x.s by all deductions possible now, or define it
function finalize!(T::VectorTable, x, s)
    drain!(T)
    is_active(T, x) || return
    isnothing(T.next[x][s]) && sprout!(T, x, s)
end

"""
    vector_enum(genrel, q, J, Jcoef;
                defs = [], relators = nothing, modrels = [], invr = nothing,
                ngens = 1)

Enumerate a basis of the module ``H \\otimes_{H_J} M`` of the Hecke algebra
``H`` with parameter `q` of the presentation `genrel` (with fields `gens` and
`rels`, the relations `l = r` holding in ``H`` for the ``T_s``, alongside the
quadratic relations ``T_s^2 = (q-1)T_s + q``; the relations have to be
positive words, as ``T_s^{-1}`` is not a letter here: a signed letter `-t`,
as the coset enumerator allows, is an `ArgumentError`, unless `invr`, below,
gives the inverse).  The generators `J` act on the first coset ``x_1`` as the
coefficients `Jcoef`: scalars, such as `q`, or elements of the Hecke algebra
``H_J``, such as [`HElt`](@ref OrbitAl.hecke.HElt)s, acting from the left.
The generators in `J` are distinct, with one coefficient each, all of one
type.  Scalar coefficients come from a field, such as `Rational{Int}`, and
are exact: integers and floating-point numbers are an `ArgumentError`.

New cosets are defined in breadth-first order, or first along the words
`defs`, in turn: from ``x_1`` along the word, at the first unknown entry,
until the word is known.  Returns a [`VectorTable`](@ref
OrbitAl.vecenum.VectorTable).  A relation without a unit coefficient
waits; if any are left at the end, there is a warning, and the active cosets
span the module but need not be a basis.  This cannot happen over a field,
but for example over `Zn{6}`, where even a module that is 0 can keep active
cosets.

For an algebra that is not a Hecke algebra, pass its relations as `relators`:
a list of relators, each a list of pairs `(coefficient, word)` standing for
the element ``\\sum c\\, T_w``, which acts as 0.  They replace the quadratic
relations and the relations of `genrel`, which then only supplies the
generators `genrel.gens`.  The value of `q` is not used then, but its type
is: without `Jcoef`, the coefficients have the common type of `q` and those
of the relators.  The words have to be positive.  The enumeration closes only
if the relators determine the action, typically through a relation for each
generator whose leading coefficient is a unit (for instance
``e^2 = \\delta e``, or ``T^2 = 0``).

Further relations of the module go in `modrels`, in the same form: each
relator ``m = \\sum c\\, T_w`` acts as 0 on ``x_1`` only, so the module is
the quotient by the right ideal they generate together with the
``T_t - h_t``, ``t \\in J``.  (`x_1.t = h_t x_1` is the relator
`[(1, [t]), (-h_t, [])]`.)

A module with `ngens` generators ``x_1, \\dots, x_m``, ``m > 1``, is the
quotient of the free module of rank ``m`` by the submodule that the
`modrels` generate, with terms `(j, c, word)` standing for
``c\\, x_j.w`` (and `(c, word)` for ``c\\, x_1.w``), as the submodule
generators of Linton's VE.  The module generators are the first ``m``
cosets; `J` has to be empty, and the words `defs` start at ``x_1``.

If the generators act invertibly, `invr` names the inverse `invr[s]` of each
generator `s` (or 0, if it has none), as in the presentations of the [coset
enumerator](@ref Coset-Enumeration), and a letter `-t` then stands for
`invr[t]`.  (For a Hecke algebra, from `genrel`, the ``T_s`` are invertible,
but not inverses of generators unless ``q = 1``, where each is its own
inverse: any other nonzero `invr[s]` is an `ArgumentError`.)  The relators
``s \\, s^{-1} - 1`` are added, and the relation variants: for each relator
``a l - a r`` (``a`` a unit scalar, ``l`` and ``r`` words in invertible
letters), all rotations of ``l r^{-1}`` and of its inverse ``r l^{-1}``, as
relators ``w - 1``.  They are consequences of the others, but each gives
deductions at every position of its cycle, where the relator itself gives
them only at its end: fewer cosets are defined.

# Examples

The Temperley-Lieb algebra ``TL_3(\\delta)``, ``\\delta = 2``, on its cyclic
module with ``x_1 e_1 = 0``, of dimension ``5 - 2 = 3``:

```jldoctest
julia> using OrbitAl.vecenum

julia> d = 2//1;

julia> rels = [[(1//1, [1, 1]), (-d, [1])], [(1//1, [2, 2]), (-d, [2])],
               [(1//1, [1, 2, 1]), (-1//1, [1])],
               [(1//1, [2, 1, 2]), (-1//1, [2])]];

julia> V = vector_enum((gens = [1, 2],), d, [1], [0//1]; relators = rels);

julia> V.words
3-element Vector{Vector{Int64}}:
 []
 [2]
 [2, 1]

julia> matrices(V)[1]
3×3 Matrix{Rational{Int64}}:
 0  0  0
 0  0  1
 0  0  2
```

With ``x_1 e_2 e_1 = x_1 e_2`` as well, ``x_1 e_2`` is an eigenvector of
``e_1`` for both 1 and ``\\delta = 2``, hence 0, and so is ``x_1 e_2 e_1``:

```jldoctest
julia> using OrbitAl.vecenum

julia> d = 2//1;

julia> rels = [[(1//1, [1, 1]), (-d, [1])], [(1//1, [2, 2]), (-d, [2])],
               [(1//1, [1, 2, 1]), (-1//1, [1])],
               [(1//1, [2, 1, 2]), (-1//1, [2])]];

julia> V = vector_enum((gens = [1, 2],), d, [1], [0//1]; relators = rels,
                       modrels = [[(1//1, [2, 1]), (-1//1, [2])]]);

julia> print(active_cosets(V))
[1]

julia> matrices(V)
2-element Vector{Matrix{Rational{Int64}}}:
 [0;;]
 [0;;]
```

Two copies of the permutation module of ``S_3 = \\langle a, b \\rangle`` on
three points (generators `1 = a`, `2 = b`, `3 =` ``b^{-1}``), the cosets of
``\\langle a \\rangle``, with their fixed vectors identified, of dimension
``3 + 3 - 1 = 5``:

```jldoctest
julia> using OrbitAl.vecenum

julia> rels = [[(1//1, [2, 2, 2]), (-1//1, Int[])],
               [(1//1, [1, 2, 1, 2]), (-1//1, Int[])]];

julia> fix(j) = [(j, 1//1, [1]), (j, -1//1, Int[])];

julia> sum3(j, c) = [(j, c, w) for w in [Int[], [2], [2, 2]]];

julia> mods = [fix(1), fix(2), [sum3(1, 1//1); sum3(2, -1//1)]];

julia> V = vector_enum((gens = [1, 2, 3],), 1//1, Int[], Rational{Int}[];
                       relators = rels, modrels = mods, invr = [1, 3, 2],
                       ngens = 2);

julia> print(V.start, " ", V.words)
[1, 2, 1, 1, 2] [Int64[], Int64[], [2], [3], [2]]
```
"""
function vector_enum(genrel, q, J, Jcoef;
                     defs = Vector{Int}[], relators = nothing, modrels = [],
                     invr = nothing, ngens = 1)
    n = length(genrel.gens)
    m = ngens
    errGens() = ArgumentError("ngens must be positive, not $m")
    m >= 1 || throw(errGens())
    errJ() = ArgumentError("J and Jcoef need a cyclic module, ngens = 1")
    m == 1 || isempty(J) || throw(errJ())
    errJcoef() = ArgumentError("J needs distinct generators, and Jcoef " *
        "one coefficient for each, of one type")
    allunique(J) && length(J) == length(Jcoef) &&
        all(h -> h isa typeof(first(Jcoef)), Jcoef) || throw(errJcoef())
    errInvr() = ArgumentError("invr must pair the generators 1:$n, or 0")
    isnothing(invr) || isInvolution(invr, n) || throw(errInvr())
    errQ() = ArgumentError("invr with a Hecke algebra needs q = 1 and " *
        "invr[s] = s, or 0")
    isnothing(invr) || relators !== nothing || all(iszero, invr) ||
        isone(q) && all(s -> invr[s] in (0, s), 1:n) || throw(errQ())
    # the coefficient 1, of the type of Jcoef, or of q and the relators
    c = !isempty(Jcoef) ? one(first(Jcoef)) : isnothing(relators) ? one(q) :
        one(sum(one(a) for rel in relators for (a, _) in rel; init = one(q)))
    errField() = ArgumentError("coefficients need a field, not $(typeof(c))")
    inv(c) isa typeof(c) || throw(errField())
    errExact() = ArgumentError("coefficients have to be exact")
    any(a -> a isa AbstractFloat, (q, c)) && throw(errExact())
    # with invr, a letter -t stands for invr[t] (0, an error, if none)
    letter(s) = s < 0 && !isnothing(invr) && -s <= n ? invr[-s] : s
    word(w) = Int[letter(s) for s in w]
    conv(rel) = [(a * c, word(w)) for (a, w) in rel]
    rels = isnothing(relators) ? heckeRelators((gens = genrel.gens,
        rels = [(word(l), word(r)) for (l, r) in genrel.rels]), q, c) :
        map(conv, relators)
    # a module relator term c x_j.w, as (j, c, w): (c, w) is c x_1.w
    mterm(t) = length(t) == 2 ? (1, t[1] * c, word(t[2])) :
        (Int(t[1]), t[2] * c, word(t[3]))
    mrels = [map(mterm, rel) for rel in modrels]
    errMod() = ArgumentError("module generators 1:$m in modrels")
    all(1 <= j <= m for rel in mrels for (j, _, _) in rel) ||
        throw(errMod())
    defs = map(word, defs)
    errWords() = ArgumentError("words in the generators 1:$n (-t: invr[t])")
    all(1 <= s <= n for rel in rels for (_, w) in rel for s in w) &&
        all(1 <= s <= n for rel in mrels for (_, _, w) in rel for s in w) &&
        all(w -> !isempty(w) && all(s -> 1 <= s <= n, w), defs) &&
        all(t -> 1 <= t <= n, J) || throw(errWords())
    isnothing(invr) || (rels = variantsRelators(rels, invr, c))
    T = VectorTable(c, rels, n, mrels)
    for j in 1:m                       # the module generators x_1, ..., x_m
        newcoset!(T, Int[], j)
    end
    for (t, h) in zip(J, Jcoef)
        T.next[1][t] = h * basis(T, 1)
    end
    append!(T.queue, (MODREL, 0, r) for r in eachindex(T.modrels))
    drain!(T)                          # finalize! needs a letter to do so
    for w in defs                      # prescribed definitions first
        underWordSprout!(T, w)
    end
    for (x, _) in enumerate(T.next), s in 1:n  # grows while we loop
        finalize!(T, x, s)
    end
    left = length(T.pending)
    left == 0 || @warn "$left relations without a unit coefficient left"
    return T
end

"""
    matrices(T::VectorTable)

The matrices of the generators on the active cosets, renumbered `1, ..., n`:
row `k` of the matrix of `s` holds the coefficients of the image under `s`
of the `k`-th active coset.  The table
has to be complete: an `ArgumentError` otherwise.
"""
function matrices(T::VectorTable)
    acti = active_cosets(T)
    idx = Dict(x => k for (k, x) in enumerate(acti))
    n = length(acti)
    mats = [fill(zero(T.one), n, n) for _ in 1:T.nletters]
    for (k, x) in enumerate(acti), s in 1:T.nletters
        err() = ArgumentError("the table is not complete: x$x.$s unknown")
        isnothing(T.next[x][s]) && throw(err())
        v = find!(T, T.next[x][s])
        for (j, h) in zip(v.poss, v.vals)
            mats[s][k, idx[j]] = h
        end
    end
    return mats
end

##  the cosets with their original numbers, as in active_cosets
function Base.show(io::IO, ::MIME"text/plain", T::VectorTable)
    acti = active_cosets(T)
    print(io, "VectorTable: ", length(acti), " active of ", length(T.next),
          " cosets")
    cf(h) = isone(h) ? "" :
        "(" * sprint(show, h; context = :typeinfo => typeof(h)) * ")"
    function vstr(v)
        isnothing(v) && return "?"
        v = find!(T, v)
        iszero(v) && return "0"
        join([cf(h) * "x$j" for (j, h) in zip(v.poss, v.vals)], " + ")
    end
    for x in first(acti, 8)
        print(io, "\nx", x, isempty(T.words[x]) ? "" :
              " = x$(T.start[x])." * join(T.words[x], "."))
        for s in 1:T.nletters
            print(io, "\n    .", s, " = ", vstr(T.next[x][s]))
        end
    end
    length(acti) > 8 && print(io, "\n  ...")
end

end # module
