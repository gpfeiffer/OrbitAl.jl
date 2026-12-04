#############################################################################
##
#A  chartab.jl                                                        OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Character tables of permutation groups, by the Dixon-Schneider method
##
##  The class sums C_j span the centre of the group algebra, with
##
##      C_j C_k = sum_l a_jkl C_l,   a_jkl = #{x in C_j : x^-1 z_l in C_k},
##
##  for a representative z_l of class l.  An irreducible character chi acts on
##  the centre by the central character w_j = h_j chi(z_j) / chi(1), h_j the
##  class length, so w_j w_k = sum_l a_jkl w_l.  Counting triples gives
##  a_jkl h_l = a_j'lk h_k (j' the class of z_j^-1), and so
##
##      w_j' chi(z_k) = sum_l chi(z_l) a_jlk:
##
##  the character chi itself is a common row eigenvector of the class matrices
##  M_j = (a_jkl)_kl (Schneider), with eigenvalue w_j', and the common
##  eigenspaces are lines.
##
##  Dixon: all this works mod a prime p = 1 mod the exponent e of the group,
##  where the e-th roots of unity, and so the character values, live in GF(p).
##  Split the space by the eigenspaces of the class matrices, piece by piece
##  (Schneider): on a piece of dimension d, M_j acts through d rows of M_j,
##  so only those are computed, and the 1-dimensional pieces are done.
##  Normalize the eigenvector v by v_1 = 1 (class 1 is the identity), so v = chi / chi(1),
##  and get chi(1) from the norm
##
##      sum_k h_k v_k v_k' = |G| / chi(1)^2.
##
##  For z of order m, the eigenvalue E(m)^a
##  of z has multiplicity (1/m) sum_l chi(z^l) E(m)^(-a l), a small integer,
##  which is computed mod p with E(m) = g^((p-1)/m) for a primitive root g,
##  and chi(z) = sum_a mult_a E(m)^a.  With p > 2 sqrt|G|, chi(1) is the
##  smaller of the two square roots, and all multiplicities are < p.
##
##  References: J. D. Dixon, High speed computation of group characters,
##  Numer. Math. 10 (1967) 446-450.
##  G. J. A. Schneider, Dixon's character table algorithm revisited,
##  J. Symbolic Comput. 9 (1990) 601-606.
##
module chartab

export CharTable, charTable, galoisClasses, rationalClasses

using ..permutation
using ..orbits
using ..permgroup
using ..cyclotomics
import ..cyclotomics: unitGens
import ..permgroup: elementClasses

import Base: show

"""
    CharTable

The character table of a permutation group `group`, with the conjugacy
classes in the order in which they are found (the identity first), given by
their representatives `reps`, their lengths `lens` and the element orders
`ords`, and the irreducible characters `irrs`, a matrix of cyclotomics with a
row for each character, sorted by degree.  The labels `classnames` and
`charnames` are used for printing; by default, the classes are named as in
GAP, by the element order and a letter, and the characters `X.1`, `X.2`, ….
The class lengths are `Int`s, or `BigInt`s for a group too large for them
(as the tables of [`charTableSymmetric`](@ref OrbitAl.charsym.charTableSymmetric)
for ``n > 20``).
"""
struct CharTable{L <: Integer}
    group
    reps::Vector{Perm}
    lens::Vector{L}
    ords::Vector{Int}
    irrs::Matrix{Cyc{Int}}
    classnames::Vector{String}
    charnames::Vector{String}
end

##  by default, the classes are named as in GAP, and the characters X.1, X.2, ...
CharTable(group, reps, lens, ords, irrs) =
    CharTable(group, reps, lens, ords, irrs, gapClassNames(ords), ["X.$i" for i in axes(irrs, 1)])

"""
    charTable(G)

The character table of the permutation group `G`, by the Dixon-Schneider
method: the characters are the common row eigenvectors of the class matrices
mod a prime ``p \\equiv 1`` modulo the exponent of `G`, and the character
values are lifted to cyclotomics from the multiplicities of the eigenvalues
of each element.  It keeps all elements of `G` in memory, so it is for
groups of moderate size: ``J_1``, of order 175560, takes under two seconds,
and under one as a `SimsGp`, whose elements are numbered by its stabilizer
chain instead of a dictionary.

The classes are named as in GAP, by the element order and a letter; the
characters are sorted by degree.  It is displayed as by GAP's `Display`:
irrational values by names `A`, `B`, … (with `-A`, `/A` for the complex
conjugate and `*A` for the other conjugate of a quadratic irrationality),
explained in a legend below the table, by [`quadratic`](@ref
OrbitAl.cyclotomics.quadratic) where it applies.  Only one character per Galois class is
lifted to cyclotomics; the others are its orbit under `galois` (see
[`galoisClasses`](@ref)).

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.chartab

julia> A5 = PermGp([Perm(5, [[1, 2, 3]]), Perm(5, [[1, 2, 3, 4, 5]])], Perm(5, Vector{Int}[]));

julia> charTable(A5)
     1a  3a  5a  5b  2a
X.1   1   1   1   1   1
X.2   3   0   A  *A  -1
X.3   3   0  *A   A  -1
X.4   4   1  -1  -1   0
X.5   5  -1   0   0   1

A = -E(5)-E(5)^4
  = (1-Sqrt(5))/2 = -b5

julia> t = charTable(A5); t.lens, t.ords
([1, 20, 12, 12, 15], [1, 3, 5, 5, 2])
```
"""
function charTable(G)
    cls, class = elementClasses(G)
    reps = [c[1] for c in cls]
    lens = length.(cls)
    ords = order.(reps)
    r, n = length(cls), sum(lens)

    e = foldl(lcm, ords)
    p = first(q for q in e+1:e:typemax(Int) if isprime(q) && q^2 > 4n)

    # split the space into the common eigenspaces, piece by piece: a piece
    # is a basis B (columns) in column echelon form, with pivot rows P, and
    # the index i of the next class to try on it, the classes ordered by
    # length (class 1 is the identity, whose matrix splits nothing).  The
    # classes before i are constant on the piece, so its parts go on from
    # i + 1.  M_j acts on the piece by A = (M_j B)[P, :] = M_j[P, :] B, so
    # only the rows P of M_j are needed, d of them for a piece of dimension d.
    js = sort(2:r, by = j -> lens[j])
    spaces = Matrix{Int}[]
    todo = [(Matrix{Int}(I(r)), collect(1:r), 1)]
    while !isempty(todo)
        B, P, i = pop!(todo)
        if size(B, 2) == 1
            push!(spaces, B)
            continue
        end
        i <= length(js) || error("the eigenspaces do not split")
        A = mod.(classRows(js[i], P, cls, class, reps) * B, p)
        for N in eigenspaces(A, p)
            push!(todo, (colEchelon(B * N, p)..., i + 1))
        end
    end

    pw = [[class[reps[k]^l] for l in 0:ords[k]-1] for k in 1:r]   # power maps
    g = primitiveRoot(p)
    chis = Vector{Int}[]
    for B in spaces
        v = mod.(B[:, 1] * invmod(B[1, 1], p), p)        # chi / chi(1)
        s = mod(sum(lens[k] * v[k] * v[pw[k][end]] for k in 1:r), p)
        d = sqrtmod(mod(n * invmod(s, p), p), p)         # chi(1)
        push!(chis, mod.(d * v, p))
    end
    sort!(chis)

    # lift one character per Galois class; the others are its Galois orbit,
    # under the units mod e acting by galois on the values
    rows = Dict{Vector{Int}, Vector{Cyc{Int}}}()      # mod p => lifted
    for chi in chis
        haskey(rows, chi) && continue
        row = [lift(chi, pw[k], ords[k], g, p) for k in 1:r]
        for x in orbitl(unitGens(e), row, (x, j) -> galois.(x, j))
            rows[modp.(x, g, p)] = x
        end
    end
    length(rows) == r || error("the Galois orbits do not match the characters mod $p")
    irrs = permutedims(reduce(hcat, [rows[chi] for chi in chis]))
    return CharTable(G, reps, lens, ords, irrs)
end

##  the rows ls of the class matrix M_j, transposed: m[l, k] = a_jkl, so that
##  the characters are its column eigenvectors.  Each product x^-1 z_l is
##  written into one buffer, which is only looked up in class: since x^-1
##  maps x(k) to k, x^-1 z_l maps x(k) to z_l(k), and no inverse is needed.
function classRows(j, ls, cls, class, reps)
    m = zeros(Int, length(ls), length(cls))
    buf = Perm(similar(reps[1].list))
    y = buf.list
    for (i, l) in enumerate(ls)
        z = reps[l].list
        for x in cls[j]
            xs = x.list
            @inbounds for k in eachindex(xs)
                y[xs[k]] = z[k]
            end
            m[i, class[buf]] += 1
        end
    end
    return m
end

##  the value chi(z) for z of order m with power map pw (z^l in class pw[l+1])
##  from the multiplicities mod p of its eigenvalues E(m)^a, E(m) = g^((p-1)/m)
function lift(chi, pw, m, g, p)
    z = powermod(g, (p - 1) ÷ m, p)
    mult = [mod(invmod(m, p) * sum(chi[pw[l+1]] * powermod(z, -a*l, p) for l in 0:m-1), p)
            for a in 0:m-1]
    return sum(mult[a+1] * E(m)^a for a in 0:m-1)
end

##  the image mod p of a cyclotomic, with E(c) = g^((p-1)/c)
modp(x::Cyc, g, p) =
    mod(sum(c * powermod(g, (p - 1) ÷ conductor(x) * e, p) for (e, c) in zip(x.exps, x.cofs); init = 0), p)

"""
    galoisClasses(t::CharTable)

The Galois classes of the irreducible characters of `t`: the orbits of the
Galois group of ``\\mathbb{Q}(E(e))``, ``e`` the exponent of the group,
acting on the rows by `galois`, as lists of row numbers, by `orbitl` with
generators of the units mod ``e``.  `charTable` computes one character per
class and gets the others as its Galois orbit.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.chartab

julia> A5 = PermGp([Perm(5, [[1, 2, 3]]), Perm(5, [[1, 2, 3, 4, 5]])], Perm(5, Vector{Int}[]));

julia> galoisClasses(charTable(A5))
4-element Vector{Vector{Int64}}:
 [1]
 [2, 3]
 [4]
 [5]
```
"""
galoisClasses(t::CharTable) = galoisOrbits(eachrow(t.irrs), t.ords)

"""
    rationalClasses(t::CharTable)

The rational classes of the group of `t`: the orbits of the Galois group of
``\\mathbb{Q}(E(e))``, ``e`` the exponent of the group, on the conjugacy
classes, as lists of class numbers.  The unit ``j`` mod ``e`` maps the class
of ``g`` to the class of ``g^j``; as ``\\chi(g^j)`` is `galois(χ(g), j)`
and the columns of the table are distinct, this is `galois` acting on the
columns.  Two elements are in the same rational class iff they generate
conjugate cyclic subgroups.  By Brauer's permutation lemma there are as
many rational classes as Galois classes of characters (see
[`galoisClasses`](@ref)).

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.chartab

julia> A5 = PermGp([Perm(5, [[1, 2, 3]]), Perm(5, [[1, 2, 3, 4, 5]])], Perm(5, Vector{Int}[]));

julia> rationalClasses(charTable(A5))
4-element Vector{Vector{Int64}}:
 [1]
 [2]
 [3, 4]
 [5]
```
"""
rationalClasses(t::CharTable) = galoisOrbits(eachcol(t.irrs), t.ords)

##  the orbits of the units mod the exponent on the vectors vs (the rows or
##  the columns of a table), acting by galois on the values, as lists of
##  positions, by orbitl
function galoisOrbits(vs, ords)
    vs = collect.(vs)
    pos = Dict(v => i for (i, v) in enumerate(vs))
    gens = unitGens(foldl(lcm, ords))
    seen = falses(length(vs))
    res = Vector{Int}[]
    for i in eachindex(vs)
        seen[i] && continue
        orb = sort([pos[v] for v in orbitl(gens, vs[i], (v, j) -> galois.(v, j))])
        seen[orb] .= true
        push!(res, orb)
    end
    return res
end

##  the bases (as columns) of the eigenspaces of the square matrix A mod p:
##  only the roots of its characteristic polynomial are eigenvalues
function eigenspaces(A, p)
    d = size(A, 1)
    d == 1 && return [ones(Int, 1, 1)]
    c = charpoly_mod(A, p)
    return [nullspace_mod(A - λ * I(d), p) for λ in 0:p-1 if iszero(evalpoly_mod(c, λ, p))]
end

##  the same column space as B, in reduced column echelon form mod p, and
##  its pivot rows P, where B[P, :] is the identity
function colEchelon(B, p)
    R = permutedims(B)
    P = rref_mod!(R, p)
    return permutedims(R[1:length(P), :]), P
end

##  reduce A mod p to reduced row echelon form, in place; the pivot columns
function rref_mod!(A, p)
    A .= mod.(A, p)
    r, c = size(A)
    piv = Int[]
    row = 1
    for j in 1:c
        row > r && break
        i = findfirst(k -> A[k, j] != 0, row:r)
        isnothing(i) && continue
        i += row - 1
        A[[row, i], :] = A[[i, row], :]
        A[row, :] = mod.(A[row, :] * invmod(A[row, j], p), p)
        for k in 1:r
            k == row || iszero(A[k, j]) || (A[k, :] = mod.(A[k, :] - A[k, j] * A[row, :], p))
        end
        push!(piv, j)
        row += 1
    end
    return piv
end

##  a basis (as columns) of the null space of A mod p
function nullspace_mod(A, p)
    A = mod.(A, p)
    piv = rref_mod!(A, p)
    c = size(A, 2)
    free = setdiff(1:c, piv)
    N = zeros(Int, c, length(free))
    for (f, col) in enumerate(free)
        N[col, f] = 1
        for (k, j) in enumerate(piv)
            N[j, f] = mod(-A[k, col], p)
        end
    end
    return N
end

##  the characteristic polynomial det(x - A) of a square matrix A mod p, as
##  its coefficients, constant term first: reduce A to upper Hessenberg form
##  H by similarity, then expand det(x - H) along the last column,
##      P_k = (x - H[k, k]) P_{k-1} - sum_{i<k} H[i, k] H[i+1, i] ... H[k, k-1] P_{i-1}
function charpoly_mod(A, p)
    H = mod.(A, p)
    n = size(H, 1)
    for k in 2:n-1
        i = findfirst(i -> H[i, k-1] != 0, k:n)
        isnothing(i) && continue
        i += k - 1
        if i != k
            H[[i, k], :] = H[[k, i], :]
            H[:, [i, k]] = H[:, [k, i]]
        end
        t = invmod(H[k, k-1], p)
        for i in k+1:n
            u = mod(H[i, k-1] * t, p)
            iszero(u) && continue
            H[i, :] = mod.(H[i, :] - u * H[k, :], p)    # row i -= u row k
            H[:, k] = mod.(H[:, k] + u * H[:, i], p)    # col k += u col i
        end
    end
    P = [[1]]
    for k in 1:n
        q = vcat(0, P[k]) - H[k, k] * vcat(P[k], 0)    # (x - H[k, k]) P_{k-1}
        t = 1
        for i in k-1:-1:1
            t = mod(t * H[i+1, i], p)
            q[1:i] -= mod(H[i, k] * t, p) * P[i]
        end
        push!(P, mod.(q, p))
    end
    return P[end]
end

##  the value of the polynomial with coefficients c (constant first) at x mod p
evalpoly_mod(c, x, p) = foldr((a, s) -> mod(s * x + a, p), c; init = 0)

I(r) = [i == j ? 1 : 0 for i in 1:r, j in 1:r]
isprime(n) = n > 1 && all(n % d != 0 for d in 2:isqrt(n))
primeDivisors(n) = [q for q in 2:n if n % q == 0 && isprime(q)]
primitiveRoot(p) =
    first(g for g in 2:p-1 if all(powermod(g, (p-1) ÷ q, p) != 1 for q in primeDivisors(p-1)))

##  the square root of a mod p below p/2
function sqrtmod(a, p)
    d = findfirst(d -> mod(d^2, p) == a, 1:p÷2)
    isnothing(d) && error("$a is no square mod $p")
    return d
end

##  GAP's class names: the element order, and a letter by position among
##  the classes of that order
function gapClassNames(ords)
    seen = Dict{Int,Int}()
    return [begin
                seen[m] = get(seen, m, 0) + 1
                string(m, Char('a' + seen[m] - 1))
            end
            for m in ords]
end

##  the n-th name A, B, ..., Z, AA, AB, ...
function irrName(n)
    name = ""
    while n > 0
        name = string(Char('A' + (n - 1) % 26)) * name
        n = (n - 1) ÷ 26
    end
    return name
end

##  as GAP's CharacterTableDisplayStringEntryDefault: an irrational value is
##  written as a name for an earlier one (A), its negative (-A), complex
##  conjugate (/A, -/A) or other quadratic conjugate (*A, -*A), or gets the
##  next name; irrs holds the named values with their conjugates and stars
function irrString!(irrs, x)
    isrational(x) && return string(x)
    for (i, (y, cy, sy)) in enumerate(irrs)
        name = irrName(i)
        x == y && return name
        x == -y && return "-" * name
        x == cy && return "/" * name
        x == -cy && return "-/" * name
        if sy !== nothing
            x == sy && return "*" * name
            x == -sy && return "-*" * name
        end
    end
    push!(irrs, (x, conj(x), starCyc(x)))
    return irrName(length(irrs))
end

##  the table as GAP's Display, irrational values by name, with a legend
function show(io::IO, t::CharTable)
    r = size(t.irrs, 1)
    irrs = Tuple{Cyc{Int}, Cyc{Int}, Union{Cyc{Int}, Nothing}}[]
    vals = permutedims(hcat(t.classnames, [[irrString!(irrs, x) for x in t.irrs[i, :]] for i in 1:r]...))
    labs = ["", t.charnames...]
    wd = [maximum(length, vals[:, k]) for k in axes(vals, 2)]
    for i in axes(vals, 1)
        i > 1 && println(io)
        print(io, rpad(labs[i], maximum(length, labs)))
        for k in axes(vals, 2)
            print(io, "  ", lpad(vals[i, k], wd[k]))
        end
    end
    isempty(irrs) || println(io)
    for (i, (x, _, _)) in enumerate(irrs)
        print(io, "\n", irrName(i), " = ", x)
        q = quadratic(x)
        q === nothing || print(io, "\n  = ", q.display, " = ", q.atlas)
    end
end

end # module chartab
