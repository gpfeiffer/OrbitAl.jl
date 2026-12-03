#############################################################################
##
#A  chartab.jl                                                        OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Character tables of permutation groups, by Dixon's method
##
##  The class sums C_j span the centre of the group algebra, with
##
##      C_j C_k = sum_l a_jkl C_l,   a_jkl = #{x in C_j : x^-1 z_l in C_k},
##
##  for a representative z_l of class l.  An irreducible character chi acts on
##  the centre by the central character w_k = h_k chi(z_k) / chi(1), h_k the
##  class length, so w_j w_k = sum_l a_jkl w_l: the vector w is a common
##  eigenvector of the class matrices M_j = (a_jkl)_kl, with eigenvalue w_j,
##  and the common eigenspaces are lines.
##
##  Dixon: all this works mod a prime p = 1 mod the exponent e of the group,
##  where the e-th roots of unity, and so the character values, live in GF(p).
##  Split the space by the eigenspaces of M_1, M_2, ... in turn, normalize w
##  by w_1 = 1 (class 1 is the identity), get chi(1) from
##
##      sum_k w_k w_k' / h_k = |G| / chi(1)^2      (k' the class of z_k^-1)
##
##  and chi(z_k) = w_k chi(1) / h_k.  For z of order m, the eigenvalue E(m)^a
##  of z has multiplicity (1/m) sum_l chi(z^l) E(m)^(-a l), a small integer,
##  which is computed mod p with E(m) = g^((p-1)/m) for a primitive root g,
##  and chi(z) = sum_a mult_a E(m)^a.  With p > 2 sqrt|G|, chi(1) is the
##  smaller of the two square roots, and all multiplicities are < p.
##
##  Reference: J. D. Dixon, High speed computation of group characters,
##  Numer. Math. 10 (1967) 446-450.
##
module chartab

export CharTable, charTable, galoisClasses

using ..permutation
using ..orbits
using ..permgroup
using ..cyclotomics
import ..cyclotomics: unitGens

import Base: show

"""
    CharTable

The character table of a permutation group `group`, with the conjugacy
classes in the order in which they are found (the identity first), given by
their representatives `reps`, their lengths `lens` and the element orders
`ords`, and the irreducible characters `irrs`, a matrix of cyclotomics with a
row for each character, sorted by degree.
"""
struct CharTable
    group
    reps::Vector{Perm}
    lens::Vector{Int}
    ords::Vector{Int}
    irrs::Matrix{Cyc{Int}}
end

"""
    charTable(G)

The character table of the permutation group `G`, by Dixon's method: the
central characters are the common eigenvectors of the class matrices mod a
prime ``p \\equiv 1`` modulo the exponent of `G`, and the character values
are lifted to cyclotomics from the multiplicities of the eigenvalues of each
element.  It keeps all elements of `G` in a dictionary, so it is for groups
of moderate size: ``M_{12}``, of order 95040, takes about a second.

The classes are named as in GAP, by the element order and a letter; the
characters are sorted by degree.  Only one character per Galois class is
lifted to cyclotomics; the others are its orbit under `galois` (see
[`galoisClasses`](@ref)).

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.chartab

julia> A5 = PermGp([Perm(5, [[1, 2, 3]]), Perm(5, [[1, 2, 3, 4, 5]])], Perm(5, Vector{Int}[]));

julia> charTable(A5)
     1a  3a              5a              5b  2a
X.1   1   1               1               1   1
X.2   3   0    -E(5)-E(5)^4  -E(5)^2-E(5)^3  -1
X.3   3   0  -E(5)^2-E(5)^3    -E(5)-E(5)^4  -1
X.4   4   1              -1              -1   0
X.5   5  -1               0               0   1

julia> t = charTable(A5); t.lens, t.ords
([1, 20, 12, 12, 15], [1, 3, 5, 5, 2])
```
"""
function charTable(G)
    cls, class = classes(G)
    reps = [c[1] for c in cls]
    lens = length.(cls)
    ords = order.(reps)
    r, n = length(cls), sum(lens)

    e = foldl(lcm, ords)
    p = first(q for q in e+1:e:typemax(Int) if isprime(q) && q^2 > 4n)

    # the class matrices M[j][k, l] = a_jkl
    M = [zeros(Int, r, r) for _ in 1:r]
    for j in 1:r, l in 1:r, x in cls[j]
        M[j][class[inv(x) * reps[l]], l] += 1
    end

    # split the space into the common eigenspaces, as bases (columns) B
    spaces = [Matrix{Int}(I(r))]
    for m in M
        spaces = [S for B in spaces for S in eigenspaces(m, B, p)]
        all(B -> size(B, 2) == 1, spaces) && break
    end
    length(spaces) == r || error("the eigenspaces do not split")

    pw = [[class[reps[k]^l] for l in 0:ords[k]-1] for k in 1:r]   # power maps
    g = primitiveRoot(p)
    chis = Vector{Int}[]
    for B in spaces
        w = mod.(B[:, 1] * invmod(B[1, 1], p), p)
        s = mod(sum(w[k] * w[pw[k][end]] * invmod(lens[k], p) for k in 1:r), p)
        d = sqrtmod(mod(n * invmod(s, p), p), p)
        push!(chis, [mod(w[k] * d * invmod(lens[k], p), p) for k in 1:r])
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
function galoisClasses(t::CharTable)
    rows = [t.irrs[i, :] for i in axes(t.irrs, 1)]
    row = Dict(x => i for (i, x) in enumerate(rows))
    gens = unitGens(foldl(lcm, t.ords))
    seen = falses(length(rows))
    res = Vector{Int}[]
    for i in eachindex(rows)
        seen[i] && continue
        orb = sort([row[x] for x in orbitl(gens, rows[i], (x, j) -> galois.(x, j))])
        seen[orb] .= true
        push!(res, orb)
    end
    return res
end

##  the conjugacy classes of G, each as the orbit of its first element, in
##  the order found along the elements, and the class number of each element
function classes(G)
    cls = Vector{Perm}[]
    class = Dict{Perm,Int}()
    for x in orbitl(G.gens, G.one, onRight)
        haskey(class, x) && continue
        push!(cls, orbitl(G.gens, x, onPoints))
        for y in cls[end]
            class[y] = length(cls)
        end
    end
    return cls, class
end

##  the basis (as columns) of each eigenspace of the matrix m on the column
##  space of B, which m leaves invariant, mod p
function eigenspaces(m, B, p)
    size(B, 2) == 1 && return [B]
    res = Matrix{Int}[]
    mB = mod.(m * B, p)
    for λ in 0:p-1
        N = nullspace_mod(mod.(mB - λ * B, p), p)
        isempty(N) || push!(res, mod.(B * N, p))
    end
    return res
end

##  a basis (as columns) of the null space of A mod p
function nullspace_mod(A, p)
    A = mod.(A, p)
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
function classNames(t::CharTable)
    seen = Dict{Int,Int}()
    return [begin
                seen[m] = get(seen, m, 0) + 1
                string(m, Char('a' + seen[m] - 1))
            end
            for m in t.ords]
end

function show(io::IO, t::CharTable)
    r = size(t.irrs, 1)
    vals = permutedims(hcat(classNames(t), [string.(t.irrs[i, :]) for i in 1:r]...))
    labs = ["", ("X.$i" for i in 1:r)...]
    wd = [maximum(length, vals[:, k]) for k in axes(vals, 2)]
    for i in axes(vals, 1)
        i > 1 && println(io)
        print(io, rpad(labs[i], maximum(length, labs)))
        for k in axes(vals, 2)
            print(io, "  ", lpad(vals[i, k], wd[k]))
        end
    end
end

end # module chartab
