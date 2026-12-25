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
using ..streets: Q, pathKernel, minimalRelations

export symmetricPresentation

const Word = Vector{Int8}

##  the distinct rearrangements of the parts of p
function rearrangements(p)
    out = Word[]
    rearrange!(out, Int8[], Int8.(p))
    return out
end

##  the word w followed by each rearrangement of rest, pushed to out
function rearrange!(out, w, rest)
    isempty(rest) && return push!(out, copy(w))
    for x in unique(rest)
        push!(w, x)
        rearrange!(out, w, deleteat!(copy(rest), findfirst(==(x), rest)))
        pop!(w)
    end
end

##  D_{a b}: each letter a + b of each word replaced by ab - ba
function splitWords(v::Dict{Word,Int}, a, b)
    w = Dict{Word,Int}()
    s = Int8(a + b)
    for (word, x) in v, i in eachindex(word)
        word[i] == s || continue
        u = [word[1:i-1]; Int8(a); Int8(b); word[i+1:end]]
        t = [word[1:i-1]; Int8(b); Int8(a); word[i+1:end]]
        w[u] = Base.checked_add(get(w, u, 0), x)
        w[t] = Base.checked_sub(get(w, t, 0), x)
    end
    return filter(p -> p.second != 0, w)
end

##  the partition f with a part a + b split into a and b
function splitPart(f, a, b)
    g = deleteat!(copy(f), findfirst(==(a + b), f))
    return sort!([g; a; b]; rev = true)
end

##  the splits (a, b), a < b, of the parts of f
splits(f) = [(a, s - a) for s in sort(unique(f)) for a in 1:(s - 1) ÷ 2]

##  depth first along the arrows from mu, with the arrows path so far and
##  the image v of the words: visit(mu', path', v') for each longer path
function pathsFrom!(visit, vertices, arrows, arrowOf, mu, path, v)
    isempty(path) || visit(mu, path, v)
    for (a, b) in splits(vertices[mu])
        i = arrowOf[(mu, a, b)]
        push!(path, i)
        pathsFrom!(visit, vertices, arrows, arrowOf, arrows[i][3], path,
                   splitWords(v, a, b))
        pop!(path)
    end
end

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
* `paths`: for each pair `(lam, mu)` of vertices, the list of all paths from
  `lam` to `mu`, as lists of arrow numbers;
* `relations`: for each pair `(lam, mu)`, a basis of the relations among the
  paths from `lam` to `mu` that are not consequences of relations between
  shorter paths, in reduced echelon form, as `Dict`s from path numbers to
  rational coefficients;
* `allrelations`: the dimensions of the full spaces of relations,

as [`descentPresentation`](@ref OrbitAl.streets.descentPresentation),
except that the arrows are those of Bishop and Pfeiffer.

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
function symmetricPresentation(n::Int)
    n >= 1 || throw(ArgumentError("n must be positive"))
    vertices = partitions(n)
    number = Dict(p => i for (i, p) in enumerate(vertices))
    arrows = Tuple{Tuple{Int,Int},Int,Int}[]
    arrowOf = Dict{Tuple{Int,Int,Int},Int}()
    for (i, p) in enumerate(vertices), (a, b) in splits(p)
        push!(arrows, ((a, b), i, number[splitPart(p, a, b)]))
        arrowOf[(i, a, b)] = length(arrows)
    end

    # the paths from each vertex, with their images, and the relations among
    # them; the images from one vertex at a time
    paths = Dict{Tuple{Int,Int}, Vector{Vector{Int}}}()
    kernel = Dict{Tuple{Int,Int}, Vector{Dict{Int,Q}}}()
    words = Dict{Int, Dict{Word,Int}}()   # positions of the words, by vertex
    for (lam, p) in enumerate(vertices)
        images = Dict{Int, Vector{Dict{Int,Int}}}()
        # the paths from lam to mu, each with the image v of its words
        function visit(mu, path, v)
            push!(get!(() -> Vector{Int}[], paths, (lam, mu)), copy(path))
            pos = get!(() -> Dict{Word,Int}(), words, mu)
            im = Dict(get!(pos, w, length(pos) + 1) => x for (w, x) in v)
            push!(get!(() -> Dict{Int,Int}[], images, mu), im)
        end
        pathsFrom!(visit, vertices, arrows, arrowOf, lam, Int[],
                   Dict(w => 1 for w in rearrangements(p)))
        for (mu, ims) in images
            kernel[(lam, mu)] = pathKernel(ims)
        end
    end
    relations, allrelations = minimalRelations(arrows, paths, kernel)
    return (vertices = vertices, arrows = arrows, paths = paths,
            relations = relations, allrelations = allrelations)
end

end # module forests
