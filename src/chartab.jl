#############################################################################
##
#A  chartab.jl                                                        OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Character tables of permutation groups, by the Dixon-Schneider method,
#C  and class functions.
##
#D  This package is developed, documented and tested with Claude Code.
##
##  The characters are the common eigenvectors of the class matrices mod a
##  prime p = 1 mod the exponent, found by splitting the space piece by
##  piece, then lifted to cyclotomics.  The method is described on
##  docs/src/chartab.md.
##
##  The class functions need no list of the elements, only the class lengths
##  and power maps (`ClassHead`): scalar products, induction along a fusion
##  of classes, possible fusions, Adams operations, indicators.  Their
##  values are integers or cyclotomics.
##
##  References: J. D. Dixon, High speed computation of group characters,
##  Numer. Math. 10 (1967) 446-450.
##  G. J. A. Schneider, Dixon's character table algorithm revisited,
##  J. Symbolic Comput. 9 (1990) 601-606.
##
module chartab

export CharTable, charTable, galoisClasses, rationalClasses
export ClassHead, scalarProduct, inducedCyclic, inducedLinear, induced
export symmetrizations, adams, indicator, passesParity, possibleFusions

using ..permutation
using ..cyclotomics
import ..cyclotomics: cyclotomic
import ..permgroup: elementClasses
import ..simsgroup: ASimsGp, SimsGp, powerMaps
import ..modn: isprime, primitiveRoot, mobius, totient

import Base: show
import Base.Checked: checked_mul, checked_add

"""
    CharTable(group, reps, lens, ords, irrs[, classnames, charnames])

The character table of a permutation group `group`, with the conjugacy
classes, the identity first, given by their representatives `reps`, their
lengths `lens` and the element orders `ords`, and the irreducible characters
`irrs`, a matrix of cyclotomics with a row for each character.  The labels
`classnames` and `charnames` are used for printing; by default, the classes
are named as in GAP, by the element order and a letter, and the characters
`X.1`, `X.2`, ….  The class lengths are `Int`s, or `BigInt`s for a group too
large for them (as the tables of
[`charTableSymmetric`](@ref OrbitAl.charsym.charTableSymmetric) for
``n > 20``).

It is displayed as by GAP's `Display`: a zero as `.`, and irrational values
by names `A`, `B`, … explained in a legend below the table, by
[`quadratic`](@ref OrbitAl.cyclotomics.quadratic) where it applies, with `-A`
for the negative, `/A` for the complex conjugate and `*A` for the other
conjugate of a quadratic irrationality, also combined as `-/A` and `-*A`.
Unlike in GAP, a wide table is not split into blocks of columns.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.chartab, OrbitAl.cyclotomics

julia> s = Perm([2, 3, 1]); w = E(3);

julia> CharTable(PermGp([s], Perm(3)), [s^0, s, s^2], [1, 1, 1], [1, 3, 3],
         [Cyc(1) 1 1; 1 w w^2; 1 w^2 w])
     1a  3a  3b
X.1   1   1   1
X.2   1   A  /A
X.3   1  /A   A

A = E(3)
  = (-1+Sqrt(-3))/2 = b3
```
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

##  by default, the classes are named as in GAP, the characters X.1, X.2, ...
CharTable(group, reps, lens, ords, irrs) =
  CharTable(group, reps, lens, ords, irrs, gapClassNames(ords),
    ["X.$i" for i in axes(irrs, 1)])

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

The classes are in the order in which they are found, the identity first,
and named as in GAP, by the element order and a letter; the characters are
sorted by degree.  For the display, see [`CharTable`](@ref).

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.chartab

julia> A5 = PermGp([Perm(5, [[1, 2, 3]]), Perm(5, [[1, 2, 3, 4, 5]])],
         Perm(5));

julia> charTable(A5)
     1a  3a  5a  5b  2a
X.1   1   1   1   1   1
X.2   3   .   A  *A  -1
X.3   3   .  *A   A  -1
X.4   4   1  -1  -1   .
X.5   5  -1   .   .   1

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

    e = lcm(ords)
    p = first(q for q in e+1:e:typemax(Int) if isprime(q) && q^2 > 4n)

    # split the space into lines: a piece is a basis B (columns), rows P
    # where B[P, :] is the identity, and the next class js[i] to split it;
    # M_j acts on it by the matrix M_j[P, :] B
    js = sort(2:r, by = j -> lens[j])
    spaces = Matrix{Int}[]
    todo = [(I(r), collect(1:r), 1)]
    while !isempty(todo)
        B, P, i = pop!(todo)
        if size(B, 2) == 1
            push!(spaces, B)
            continue
        end
        i <= length(js) || error("the eigenspaces do not split")
        A = mod.(classRows(js[i], P, cls, class, reps) * B, p)
        for (N, free) in eigenspaces(A, p)     # N[free, :] is the identity
            push!(todo, (mod.(B * N, p), P[free], i + 1))
        end
    end

    # the power maps
    pw = [[class[reps[k]^l] for l in 0:ords[k]-1] for k in 1:r]
    g = primitiveRoot(p)
    chis = Vector{Int}[]
    for B in spaces
        v = mod.(B[:, 1] * invmod(B[1, 1], p), p)        # chi / chi(1)
        # chi(1) from the norm sum_k h_k v(z_k) v(z_k^-1) = |G| / chi(1)^2
        s = mod(sum(lens[k] * v[k] * v[pw[k][end]] for k in 1:r), p)
        d = findfirst(d -> mod(d^2 * s - n, p) == 0, 1:isqrt(n))
        isnothing(d) && error("no degree for a character mod $p")
        push!(chis, mod.(d * v, p))
    end
    sort!(chis)               # by degree first

    # lift one character per Galois class, and add its Galois orbit
    rows = Dict{Vector{Int}, Vector{Cyc{Int}}}()      # mod p => lifted
    for chi in chis
        haskey(rows, chi) && continue
        row = [lift(chi, pw[k], ords[k], g, p) for k in 1:r]
        for x in galoisOrbit(row)
            rows[modp.(x, g, p)] = x
        end
    end
    err() = ErrorException("Galois orbits do not match characters mod $p")
    length(rows) == r && all(haskey(rows, chi) for chi in chis) ||
      throw(err())
    irrs = permutedims(reduce(hcat, [rows[chi] for chi in chis]))
    return CharTable(G, reps, lens, ords, irrs)
end

##  the rows ls of the transposed class matrix M_j: m[i, k] = a_jk(ls[i]),
##  counting x^-1 z_l for x in class j, formed in one buffer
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

##  the value chi(z) for z of order m with power map pw (z^l in class
##  pw[l+1]) from the multiplicities mod p of its eigenvalues E(m)^a,
##  E(m) = g^((p-1)/m)
function lift(chi, pw, m, g, p)
    z = powermod(g, (p - 1) ÷ m, p)
    zs = [powermod(z, k, p) for k in 0:m-1]          # zs[k+1] = z^k
    im = invmod(m, p)
    mult = [mod(im * sum(chi[pw[l+1]] * zs[mod(-a * l, m) + 1]
        for l in 0:m-1), p)
      for a in 0:m-1]
    return cyclotomic(Int, m, zip(0:m-1, mult), m)
end

##  the image mod p of a cyclotomic, with E(c) = g^((p-1)/c)
modp(x::Cyc, g, p) =
  mod(sum(c * powermod(g, (p - 1) ÷ conductor(x) * e, p)
    for (e, c) in zip(x.exps, x.cofs); init = 0), p)

"""
    galoisClasses(t::CharTable)

The Galois classes of the irreducible characters of `t`: the orbits of the
Galois group of ``\\mathbb{Q}(E(e))``, ``e`` the exponent of the group,
acting on the rows by [`galois`](@ref OrbitAl.cyclotomics.galois), as lists
of row numbers.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.chartab

julia> A5 = PermGp([Perm(5, [[1, 2, 3]]), Perm(5, [[1, 2, 3, 4, 5]])],
         Perm(5));

julia> galoisClasses(charTable(A5))
4-element Vector{Vector{Int64}}:
 [1]
 [2, 3]
 [4]
 [5]
```
"""
galoisClasses(t::CharTable) = galoisOrbits(eachrow(t.irrs))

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

julia> A5 = PermGp([Perm(5, [[1, 2, 3]]), Perm(5, [[1, 2, 3, 4, 5]])],
         Perm(5));

julia> rationalClasses(charTable(A5))
4-element Vector{Vector{Int64}}:
 [1]
 [2]
 [3, 4]
 [5]
```
"""
rationalClasses(t::CharTable) = galoisOrbits(eachcol(t.irrs))

##  the orbits of the Galois group on the vectors vs (the rows or the columns
##  of a table), acting by galois on the values, as lists of positions
function galoisOrbits(vs)
    vs = collect.(vs)
    pos = Dict(v => i for (i, v) in enumerate(vs))
    seen = falses(length(vs))
    res = Vector{Int}[]
    for i in eachindex(vs)
        seen[i] && continue
        orb = sort([pos[v] for v in galoisOrbit(vs[i])])
        seen[orb] .= true
        push!(res, orb)
    end
    return res
end

##  the eigenspaces of the square matrix A mod p, each as nullspace_mod gives
##  it: only the roots of its characteristic polynomial are eigenvalues
function eigenspaces(A, p)
    d = size(A, 1)
    c = charpoly_mod(A, p)
    return [nullspace_mod(A - λ * I(d), p)
      for λ in 0:p-1 if iszero(evalpoly_mod(c, λ, p))]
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
            k == row || iszero(A[k, j]) ||
              (A[k, :] = mod.(A[k, :] - A[k, j] * A[row, :], p))
        end
        push!(piv, j)
        row += 1
    end
    return piv
end

##  a basis N (as columns) of the null space of A mod p, and the rows free
##  where N[free, :] is the identity
function nullspace_mod(A, p)
    A = copy(A)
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
    return N, free
end

##  the characteristic polynomial det(x - A) of a square matrix A mod p, as
##  its coefficients, constant term first: reduce A to upper Hessenberg form
##  H by similarity, then expand det(x - H) along the last column,
##      P_k = (x - H[k, k]) P_{k-1}
##            - sum_{i<k} H[i, k] H[i+1, i] ... H[k, k-1] P_{i-1}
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
        q = vcat(0, P[k]) - H[k, k] * vcat(P[k], 0)   # (x - H[k,k]) P_{k-1}
        t = 1
        for i in k-1:-1:1
            t = mod(t * H[i+1, i], p)
            q[1:i] -= mod(H[i, k] * t, p) * P[i]
        end
        push!(P, mod.(q, p))
    end
    return P[end]
end

##  the value at x mod p of the polynomial with coefficients c (constant
##  first)
evalpoly_mod(c, x, p) = foldr((a, s) -> mod(s * x + a, p), c; init = 0)

I(r) = [i == j ? 1 : 0 for i in 1:r, j in 1:r]

##  the n-th name a, b, ..., z, aa, ab, ... (or A, B, ...), as GAP's
function letters(n, a = 'A')
    name = ""
    while n > 0
        name = string(Char(a + (n - 1) % 26)) * name
        n = (n - 1) ÷ 26
    end
    return name
end

##  GAP's class names: the element order, and letters numbering the classes
##  of that order
function gapClassNames(ords)
    seen = Dict{Int,Int}()       # the number of classes of order m so far
    names = String[]
    for m in ords
        seen[m] = get(seen, m, 0) + 1
        push!(names, string(m, letters(seen[m], 'a')))
    end
    return names
end

##  as GAP's CharacterTableDisplayStringEntryDefault: 0 is written as a dot,
##  an irrational value as a name for an earlier one (A), its negative (-A),
##  complex conjugate (/A, -/A) or other quadratic conjugate (*A, -*A), or
##  it gets the next name; irrs holds the named values with their conjugates
##  and stars (nothing if there is none, which equals no value)
function irrString!(irrs, x)
    iszero(x) && return "."
    isrational(x) && return string(x)
    for (i, ys) in enumerate(irrs), (mark, y) in zip(("", "/", "*"), ys)
        x == y && return mark * letters(i)
        -x == y && return "-" * mark * letters(i)
    end
    push!(irrs, (x, conj(x), starCyc(x)))
    return letters(length(irrs))
end

##  the table as GAP's Display, irrational values by name, with a legend
function show(io::IO, t::CharTable)
    r = size(t.irrs, 1)
    irrs = Tuple{Cyc{Int}, Cyc{Int}, Union{Cyc{Int}, Nothing}}[]
    rows = [[irrString!(irrs, x) for x in t.irrs[i, :]] for i in 1:r]
    vals = permutedims(hcat(t.classnames, rows...))
    labs = ["", t.charnames...]
    wl = maximum(length, labs)
    wd = [maximum(length, vals[:, k]) for k in axes(vals, 2)]
    for i in axes(vals, 1)
        i > 1 && println(io)
        print(io, rpad(labs[i], wl))
        for k in axes(vals, 2)
            print(io, "  ", lpad(vals[i, k], wd[k]))
        end
    end
    isempty(irrs) || println(io)
    for (i, (x, _, _)) in enumerate(irrs)
        print(io, "\n", letters(i), " = ", x)
        q = quadratic(x)
        q === nothing || print(io, "\n  = ", q.display, " = ", q.atlas)
    end
end

#############################################################################
##
##  Class functions.
##

const Q = Rational{BigInt}

"""
    ClassHead(N, lens, pw)
    ClassHead(t::CharTable)

What a character table needs to know about the classes of a group of order
`N`: their lengths `lens`, the centralizer orders `cents`, and the power maps
`pw`, where `pw[i][k+1]` is the class of the `k`-th power of an element of
class `i`, for `k` in `0:order-1`.  The first class must be that of the
identity.  The numbers have the type of the entries of `lens`: `BigInt`, if
the order of the group exceeds `typemax(Int)`.  For a character table `t`,
they are found from its group and its class representatives.

# Examples
```jldoctest
julia> using OrbitAl.chartab

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> print(h.cents)
[6, 2, 3]

julia> using OrbitAl.charsym

julia> print(ClassHead(charTableSymmetric(3)).pw)
[[1], [1, 2], [1, 3, 3]]
```
"""
struct ClassHead{L <: Integer}
    N::L
    lens::Vector{L}
    cents::Vector{L}
    pw::Vector{Vector{Int}}
end
ClassHead(N, lens, pw) =
  ClassHead{eltype(lens)}(N, lens, [N ÷ l for l in lens], pw)
ClassHead(t::CharTable) =
  ClassHead(sum(t.lens), t.lens, powerMaps(simsGroup(t.group), t.reps))

##  the group with a stabilizer chain
simsGroup(G::ASimsGp) = G
simsGroup(G) = SimsGp(G.gens, G.one)

"""
    scalarProduct(h::ClassHead, f, g)

The scalar product ``\\frac{1}{|G|} \\sum_x f(x) \\overline{g(x)}`` of two
class functions, given by their values on the classes, both integers or both
cyclotomics (`Cyc`), as a `Rational{BigInt}`.  The arithmetic is
overflow-checked.  It is an error if the scalar product is not rational; for
characters it is an integer.

# Examples
```jldoctest
julia> using OrbitAl.chartab

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> scalarProduct(h, [2, 0, -1], [2, 0, -1])
1//1
```
"""
function scalarProduct(h::ClassHead, f, g)
    s = productSum(h, f, g)
    return Q(s isa Cyc ? Rational(s) : s) / h.N
end

##  |G| times the scalar product
function productSum(h, f::AbstractVector{<:Integer},
  g::AbstractVector{<:Integer})
    s = zero(h.N)
    for k in eachindex(h.lens)
        s = checked_add(s, checked_mul(checked_mul(h.lens[k], f[k]), g[k]))
    end
    return s
end

productSum(h, f::AbstractVector{<:Cyc}, g::AbstractVector{<:Cyc}) =
  sum(h.lens[k] * f[k] * conj(g[k]) for k in eachindex(h.lens)
    if !(iszero(f[k]) || iszero(g[k])); init = zero(eltype(f)))

##  the Ramanujan sum c_d(k)
function ramanujan(d, k)
    g = gcd(d, k)
    return mobius(d ÷ g) * totient(d) ÷ totient(d ÷ g)
end

"""
    inducedCyclic(h::ClassHead)

The rational characters induced from the cyclic subgroups ``⟨g⟩``, one for
each class and each divisor ``d`` of the order of ``g``: the sum of the
linear characters of order ``d``, whose value at ``g^k`` is the Ramanujan
sum ``c_d(k)``, induced to the group.

# Examples
```jldoctest
julia> using OrbitAl.chartab

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> inducedCyclic(h)
5-element Vector{Vector{Int64}}:
 [6, 0, 0]
 [3, 1, 0]
 [3, -1, 0]
 [2, 0, 2]
 [4, 0, -2]
```
"""
function inducedCyclic(h::ClassHead)
    r = length(h.lens)
    chars = Vector{Int}[]
    for i in 1:r
        m = length(h.pw[i])
        for d in 1:m
            m % d == 0 || continue
            v = zeros(Int, r)
            for k in 0:m-1
                v[h.pw[i][k+1]] += ramanujan(d, k)
            end
            # v[j] = 0 unless m divides the centralizer order
            push!(chars, [h.cents[j] ÷ m * v[j] for j in 1:r])
        end
    end
    return chars
end

"""
    inducedLinear(h::ClassHead)

The characters induced from the linear characters of the cyclic subgroups
``⟨g⟩``, one ``g`` for each class, without repetitions, as vectors of
cyclotomics.

# Examples
```jldoctest
julia> using OrbitAl.chartab

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> foreach(chi -> println(join(chi, ", ")), inducedLinear(h))
6, 0, 0
3, 1, 0
3, -1, 0
2, 0, 2
2, 0, -1
```
"""
function inducedLinear(h::ClassHead{L}) where L
    chars = Vector{Cyc{L}}[]
    for pw in h.pw, a in eachindex(pw)
        m = length(pw)
        v = zeros(Cyc{L}, length(h.lens))
        for (k, j) in enumerate(pw)
            v[j] += E(m)^((a - 1) * (k - 1))
        end
        # v[j] = 0 unless m divides the centralizer order
        push!(chars, [(c ÷ m) * x for (c, x) in zip(h.cents, v)])
    end
    return unique(chars)
end

"""
    induced(h::ClassHead, hcents, fusion, chi)

The character induced from a subgroup ``H``, whose classes have the
centralizer orders `hcents` in ``H`` and lie in the classes `fusion` of the
group, of the class function `chi` of ``H``, with values integers or
cyclotomics:
``χ^G(x) = \\sum χ(y) |C_G(x)|/|C_H(y)|``, over the classes of ``H`` in
that of ``x``.

# Examples
```jldoctest
julia> using OrbitAl.chartab

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> print(induced(h, [2, 2], [1, 2], [1, -1]))   # the sign of <(1,2)>
[3, -1, 0]
```
"""
function induced(h::ClassHead{L}, hcents, fusion, chi) where L
    err() = ArgumentError("hcents, fusion and chi differ in length")
    length(hcents) == length(fusion) == length(chi) || throw(err())
    errFus() = ArgumentError("the centralizer orders do not fit the fusion")
    all(h.cents[j] % c == 0 for (c, j) in zip(hcents, fusion)) ||
      throw(errFus())
    T = eltype(chi) <: Cyc ? Cyc{BigInt} : BigInt
    v = zeros(T, length(h.lens))
    for (x, c, j) in zip(chi, hcents, fusion)
        v[j] += (h.cents[j] ÷ c) * x
    end
    return Vector{promote_type(L, eltype(chi))}(v)
end

"""
    symmetrizations(h::ClassHead, chi)

The symmetric and the antisymmetric square of the character `chi`:
``\\frac12 (χ(g)^2 ± χ(g^2))``.

# Examples
```jldoctest
julia> using OrbitAl.chartab

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> symmetrizations(h, [2, 0, -1])
([3, 1, 0], [1, -1, 1])
```
"""
function symmetrizations(h::ClassHead, chi)
    p2 = [pw[mod(2, length(pw)) + 1] for pw in h.pw]
    # the pairs chi(g)^2, chi(g^2)
    vals = [(checked_mul(x, x), chi[k]) for (x, k) in zip(chi, p2)]
    all(iseven(s + t) for (s, t) in vals) ||
      error("symmetrizations: not a character")
    return [(s + t) ÷ 2 for (s, t) in vals], [(s - t) ÷ 2 for (s, t) in vals]
end

"""
    adams(h::ClassHead, chi, k)

The Adams operation ``ψ^k``: the class function ``g ↦ χ(g^k)``.  For a
character ``χ`` it is a virtual character: ``ψ^2 χ`` is the symmetric
minus the antisymmetric square.  Its values are those of `chi`, permuted
by the power maps.

# Examples
```jldoctest
julia> using OrbitAl.chartab

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> print(adams(h, [2, 0, -1], 2))
[2, 2, -1]
```
"""
adams(h, chi, k) = [chi[pw[mod(k, length(pw)) + 1]] for pw in h.pw]

"""
    indicator(h::ClassHead, chi)

The Frobenius-Schur indicator ``ν(χ) = \\frac{1}{|G|} \\sum_x χ(x^2)`` of
the class function `chi`, as a `Rational{BigInt}`.  For an irreducible
character it is ``1`` or ``-1`` if the character is real, and ``0``
otherwise; it is ``1`` if and only if the character is that of a real
representation.

# Examples
```jldoctest
julia> using OrbitAl.chartab

julia> h = ClassHead(8, [1, 1, 2, 2, 2],
         [[1], [1, 2], [1, 3, 2, 3], [1, 4, 2, 4], [1, 5, 2, 5]]);   # Q8

julia> indicator(h, [2, -2, 0, 0, 0])
-1//1
```
"""
indicator(h::ClassHead, chi) =
  scalarProduct(h, adams(h, chi, 2), fill(one(eltype(chi)), length(chi)))

"""
    passesParity(h::ClassHead, chi)

Does the class function `chi`, with real values, pass the parity test for
virtual characters: are ``(χ, χ)`` and its [`indicator`](@ref) ``ν(χ)``
integers of the same parity?  This needs no irreducible characters.  A
virtual character ``χ = \\sum a_i χ_i`` with real values passes: in both
numbers, the two characters of a complex conjugate pair, which have the same
coefficient, contribute an even number, and a real ``χ_i`` contributes
``a_i^2`` and ``±a_i``.

# Examples
```jldoctest
julia> using OrbitAl.chartab

julia> h = ClassHead(4, [1, 1, 1, 1], [[1], [1, 2], [1, 3], [1, 4]]);

julia> chi = [2, 0, 0, 0];         # half the regular character of 2^2

julia> scalarProduct(h, chi, chi), indicator(h, chi), passesParity(h, chi)
(1//1, 2//1, false)
```
"""
function passesParity(h::ClassHead, chi)
    err() = ArgumentError("the values of chi are not real")
    all(x -> conj(x) == x, chi) || throw(err())
    a, b = productSum(h, chi, chi), productSum(h, adams(h, chi, 2),
      fill(one(eltype(chi)), length(chi)))
    all(isrational, (a, b)) || return false
    d = Q(Rational(a)) / h.N, Q(Rational(b)) / h.N
    return all(isinteger, d) && iseven(Int(d[1] - d[2]))
end

"""
    possibleFusions(s::ClassHead, h::ClassHead; allowed = (c, j) -> true,
      chars = [], irr = nothing, limit = 10^5)

The possible class fusions of a subgroup ``H`` with the classes `s` into the
group ``G`` with the classes `h`: the maps `f`, where class `c` of ``H``
lies in class `f[c]` of ``G``, that keep the element orders, commute with
the power maps, and for which the centralizer orders of ``H`` divide those
of ``G``.

With `allowed(c, j)` false, `f[c] == j` is excluded, for instance by the
value of a character known on both groups.  For characters `chars` of ``G``,
the multiplicities in their restrictions ``χ ∘ f`` of the irreducible
characters `irr` of ``H``, by default the trivial one only, must be integers
``≥ 0``.  The characters are either all integral or all vectors of
cyclotomics.

The true fusion is among the maps returned; often there are others, for
instance its images under automorphisms of the tables.  It is an error if
there are more than `limit` maps before the characters are used.

# Examples
```jldoctest
julia> using OrbitAl.chartab

julia> h = ClassHead(6, [1, 3, 2], [[1], [1, 2], [1, 3, 3]]);   # S3

julia> C3 = ClassHead(3, [1, 1, 1], [[1], [1, 2, 3], [1, 3, 2]]);

julia> possibleFusions(C3, h)
1-element Vector{Vector{Int64}}:
 [1, 3, 3]
```
"""
function possibleFusions(s::ClassHead, h::ClassHead;
  allowed = (c, j) -> true, chars = [], irr = nothing, limit = 10^5)
    fits(c, j) = length(s.pw[c]) == length(h.pw[j]) &&
      h.cents[j] % s.cents[c] == 0 && allowed(c, j)
    cands = [[j for j in eachindex(h.pw) if fits(c, j)]
      for c in eachindex(s.pw)]
    # elements of large order first: they determine their powers
    cs = sort(eachindex(s.pw),
      by = c -> (-length(s.pw[c]), length(cands[c])))
    fusions, f = Vector{Int}[], zeros(Int, length(s.pw))
    errLimit() = ErrorException("possibleFusions: more than $limit maps")
    function extend(i)
        if i > length(cs)
            length(fusions) < limit || throw(errLimit())
            push!(fusions, copy(f))
            return
        end
        c = cs[i]
        f[c] == 0 || return extend(i + 1)
        for j in cands[c]
            new = Int[]
            ok = all(zip(s.pw[c], h.pw[j])) do (d, k)
                f[d] == 0 || return f[d] == k
                k in cands[d] || return false
                f[d] = k
                push!(new, d)
                return true
            end
            ok && extend(i + 1)
            f[new] .= 0
        end
    end
    extend(1)
    return filter!(fusions) do f
        all(chi -> restricts(s, chi[f], irr), chars)
    end
end

##  are the multiplicities in chi of the characters irr (the trivial one, if
##  not given) integers >= 0?
function restricts(s, chi, irr)
    psis = isnothing(irr) ? [fill(one(eltype(chi)), length(chi))] : irr
    return all(psis) do psi
        x = productSum(s, chi, psi)
        isrational(x) || return false
        m = Q(Rational(x)) / s.N
        return isinteger(m) && m >= 0
    end
end

end # module chartab
