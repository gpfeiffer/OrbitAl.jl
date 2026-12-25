#############################################################################
##
#A  forests.jl                                                        OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  The quiver presentation of the descent algebra of the symmetric group.
##
#D  This package is developed, documented and tested with Claude Code.
##
##  The quiver Q_n has the partitions of n as vertices, and an arrow for each
##  way of splitting a part a + b of a partition into two distinct parts
##  a < b [BP13, Prop. 22].  A path is p.<a_1 b_1| ... |a_l b_l| [BP13,
##  Section 8], and Delta o iota maps it to
##
##      D_{a_l b_l} ... D_{a_1 b_1} (the distinct rearrangements of p),
##
##  where D_{a b} replaces each letter a + b of a word (a composition of n)
##  by ab - ba, one letter at a time.  This is not stated in [BP13], but
##  follows from it: iota commutes with the branch monoid, which replaces a
##  leaf a + b by a node with children a and b [BP13, Prop. 10], and Delta =
##  pi o E [BP13, Lemma 15], where pi expands each node as a Lie bracket, a
##  substitution of the leaves.  So no forests are listed: the images of the
##  paths are computed on words, by depth first search from each vertex.
##
##  Reference: [BP13] M. Bishop and G. Pfeiffer, On the quiver presentation
##  of the descent algebra of the symmetric group, J. Algebra 383 (2013)
##  212--231.
##
module forests

using ..syt: partitions
using ..streets: pathRelations

export symmetricPresentation

const Word = Vector{Int8}

##  the list p without one of its entries x
without(p, x) = deleteat!(copy(p), findfirst(==(x), p))

##  the distinct rearrangements of the parts of p
rearrangements(p) = isempty(p) ? [Int8[]] :
    [[Int8(x); w] for x in unique(p) for w in rearrangements(without(p, x))]

##  D_{a b}: each letter a + b of each word replaced by ab - ba
function splitWords(v::Dict{Word,Int}, a, b)
    w = Dict{Word,Int}()
    for (word, x) in v, i in eachindex(word)
        word[i] == a + b || continue
        for (u, c) in ((Int8[a, b], x), (Int8[b, a], -x))
            t = [word[1:i-1]; u; word[i+1:end]]
            w[t] = Base.checked_add(get(w, t, 0), c)
        end
    end
    return filter!(p -> p.second != 0, w)
end

##  the partition f with a part a + b split into a and b
splitPart(f, a, b) = sort!([without(f, a + b); a; b]; rev = true)

##  the splits (a, b), a < b, of the parts of f
splits(f) = [(a, s - a) for s in sort(unique(f)) for a in 1:(s - 1) ÷ 2]

"""
    symmetricPresentation(n)

A presentation of the descent algebra ``\\Sigma(S_n)`` of the symmetric
group of degree `n` as a quiver with relations, after [Bishop and Pfeiffer,
J. Algebra 383 (2013)].  The vertices are the partitions of `n`, and the
arrows split a part ``a + b`` of a partition into two distinct parts
``a < b``.  The images of the paths in ``\\Sigma(S_n)`` are computed on
compositions, without the alleys and streets of
[`StreetSystem`](@ref OrbitAl.streets.StreetSystem), so `n` can be larger
than there; arithmetic is exact.

Returns a named tuple with

* `vertices`: the partitions of `n`, in the order of
  [`partitions`](@ref OrbitAl.syt.partitions);
* `arrows`: a list of triples `((a, b), source, target)`, one for each arrow,
  where `target` is `source` with a part ``a + b`` split into ``a`` and
  ``b`` (vertex numbers; Bishop and Pfeiffer draw the arrows the other way,
  from `target` to `source`);
* `paths`: for each pair `(lam, mu)` of vertices with a path, the list of all
  paths from `lam` to `mu`, as lists of arrow numbers;
* `relations`: for each pair `(lam, mu)` with relations that are not
  consequences of relations between shorter paths, a basis of these
  relations among the paths from `lam` to `mu`, in reduced echelon form, as
  `Dict`s from path numbers to rational coefficients;
* `allrelations`: the dimensions of the full spaces of relations, where they
  are not zero,

as [`descentPresentation`](@ref OrbitAl.streets.descentPresentation),
except that the arrows are those of Bishop and Pfeiffer, and the vertices are
numbered as partitions, not as shapes.  As there, products in
``\\Sigma(S_n)`` are in the opposite order: the image of a path `[e1, e2]` is
that of `e2` times that of `e1`.

# Examples
```jldoctest
julia> using OrbitAl.forests

julia> P = symmetricPresentation(6);

julia> (length(P.arrows), sum(length, values(P.relations)))
(9, 1)

julia> P.vertices[11], P.vertices[3]
([6], [2, 2, 1, 1])

julia> for (j, x) in sort(collect(P.relations[(11, 3)][1]))   # by splits
           println(x, "  ", [P.arrows[i][1] for i in P.paths[(11, 3)][j]])
       end
-1//1  [(1, 5), (2, 3), (1, 2)]
1//1  [(2, 4), (1, 3), (1, 2)]
```

The one relation for ``n = 6`` says that splitting ``6`` into ``1 + 5``, then
``5`` into ``2 + 3`` and ``3`` into ``1 + 2`` is the same as splitting ``6``
into ``2 + 4``, then ``4`` into ``1 + 3`` and ``3`` into ``1 + 2``.
"""
function symmetricPresentation(n::Integer)
    n >= 1 || throw(ArgumentError("n must be positive"))
    vertices = partitions(Int(n))
    number = Dict(p => i for (i, p) in enumerate(vertices))
    arrows = Tuple{Tuple{Int,Int},Int,Int}[]
    for (i, p) in enumerate(vertices), (a, b) in splits(p)
        push!(arrows, ((a, b), i, number[splitPart(p, a, b)]))
    end

    # the images of the paths: combinations of words
    starts = [Dict(w => 1 for w in rearrangements(p)) for p in vertices]
    act(v, i) = splitWords(v, arrows[i][1]...)
    return (vertices = vertices, arrows = arrows,
            pathRelations(arrows, act, starts)...)
end

end # module forests
