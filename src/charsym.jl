#############################################################################
##
#A  charsym.jl                                                        OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Character tables of symmetric and alternating groups, of wreath products
#C  G wr S_n, of the complex reflection groups G(r, p, n), and of the
#C  dihedral groups.
##
#D  This package is developed, documented and tested with Claude Code.
##
##  After G. Pfeiffer, Character tables of Weyl groups in GAP, Bayreuth.
##  Math. Schr. 47 (1994) 165-222.
##
module charsym

export betaSet, charValue, charTableSymmetric, charTableAlternating
export charTableWreathSymmetric, charTableCyclic, charTableImprimitive
export charTableDihedral

using ..permutation: Perm, degree
using ..modn: fitInt
using ..permgroup: PermGp, cyclicGroup, elements
using ..cyclotomics: Cyc, E, EB
using ..chartab: CharTable, gapClassNames
using ..syt: partitions, partitionTuples, histogram, conjugatePartition

"""
    betaSet(alpha)

The beta set of the partition `alpha = [a_1, ..., a_l]`: the numbers
``a_i + l - i``, in increasing order.  Its elements are the positions of
beads on an abacus; removing a rim hook of length ``k`` moves a bead down
``k`` places to a free one.

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> print(betaSet([4, 2, 1]))
[1, 3, 6]
```
"""
betaSet(alpha) = [alpha[i] + length(alpha) - i for i in length(alpha):-1:1]

##  the partition of a beta set, without zero parts
function partitionOfBeta(beta)
    l = length(beta)
    return filter!(>(0), [beta[l+1-i] - (l - i) for i in 1:l])
end

"""
    charValue(alpha, pi)

The value of the irreducible character of the symmetric group labelled by
the partition `alpha` on the class of cycle type `pi`, by the
Murnaghan-Nakayama formula: remove a rim hook of length `pi[1]` from
`alpha` in all possible ways, with sign ``(-1)^{leg}``, and recurse on the
rest of `pi`.  Both must be partitions of the same `n`; for ``n > 35`` the
value is a `BigInt`.

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> classes = [[1, 1, 1, 1, 1], [5], [3, 1, 1]];

julia> print([charValue([3, 1, 1], pi) for pi in classes])
[6, 1, 0]
```
"""
function charValue(alpha, pi)
    n = sum(alpha)
    err() = ArgumentError("$alpha and $pi are not of the same size")
    n == sum(pi) || throw(err())
    vals = Dict{Tuple{Vector{Int}, Int}, valueType(n)}()
    return mn!(vals, betaSet(alpha), pi, 1)
end

##  the type for the character values of S_n: all degrees fit in an Int up
##  to n = 35, but not for n = 36
valueType(n) = n <= 35 ? Int : BigInt

##  the value for the beta set and the parts pi[i], pi[i+1], ..., kept in
##  vals, as different hooks removed in turn may leave the same beta set
function mn!(vals::Dict{K, T}, beta, pi, i) where {K, T}
    i > length(pi) && return one(T)
    return get!(vals, (beta, i)) do
        sum((sign * mn!(vals, gamma, pi, i + 1)
          for (sign, gamma) in rimHooks(beta, pi[i])); init = zero(T))
    end
end

##  the rim k-hooks of a beta set, as pairs (sign, the beta set without
##  the hook)
function rimHooks(beta, k)
    hks = Tuple{Int,Vector{Int}}[]
    for b in beta
        bk = b - k
        bk >= 0 && !insorted(bk, beta) || continue
        sign = (-1)^count(c -> bk < c < b, beta)
        push!(hks, (sign, sort!(replace(beta, b => bk))))
    end
    return hks
end

##  a label: the parts written together, or with commas if one has two digits
label(p) = all(<(10), p) ? join(p) : join(p, ",")

##  a label for a tuple of partitions, as CHEVIE's: e.g. "21..1", with
##  brackets around a partition with a part of two digits: "(11).11"
tupleLabel(tup) =
  join([all(<(10), p) ? label(p) : "($(label(p)))" for p in tup], ".")

##  the position of each entry of a list
positions(list) = Dict(x => i for (i, x) in enumerate(list))

##  a permutation of cycle type pi on 1:n, the cycles on consecutive points
function cycleTypePerm(n, pi)
    list = collect(1:n)
    pos = 0
    for k in pi
        for i in 1:k
            list[pos+i] = pos + mod(i, k) + 1
        end
        pos += k
    end
    return Perm(list)
end

##  the centralizer order prod_k k^a_k a_k! of a permutation of cycle type pi
zOrder(pi) = prod(big(k)^a * factorial(big(a))
  for (k, a) in enumerate(histogram(pi)); init = big(1))

##  the columns of the character table of G wr S_n for the given classes
##  (r-tuples of partitions of n), from the table phi of G, the rows in the
##  order of partitionTuples(n, r), with values of the type of phi: the
##  column of a class pi from that of pi without the largest part k of its
##  last nonempty component t, by the Murnaghan-Nakayama rule
##
##      chi^alpha(pi) = sum_s phi[s, t] sum_R (-1)^leg(R) chi^(alpha-R)(rho),
##
##  R the rim k-hooks of alpha^s.
function wreathColumns(phi::AbstractMatrix{T}, n, classes) where T
    r = size(phi, 1)
    tuples = [partitionTuples(m, r) for m in 0:n]
    index = positions.(tuples)

    # hooks[(m, k)][a]: (component, sign, position of the rest) for each rim
    # k-hook of the a-th tuple of size m
    hooks = Dict{Tuple{Int,Int}, Vector{Vector{NTuple{3,Int}}}}()
    function kHooks(m, k)
        get!(hooks, (m, k)) do
            pos = index[m-k+1]
            map(tuples[m+1]) do alpha
                hks = NTuple{3,Int}[]
                for s in 1:r, (sign, gamma) in rimHooks(betaSet(alpha[s]), k)
                    rest = copy(alpha)
                    rest[s] = partitionOfBeta(gamma)
                    push!(hks, (s, sign, pos[rest]))
                end
                hks
            end
        end
    end

    cols = Dict{Vector{Vector{Int}}, Vector{T}}()
    cols[[Int[] for _ in 1:r]] = [one(T)]
    acc = Vector{T}(undef, r)
    column(pi) = wreathColumn!(cols, acc, kHooks, phi, pi)
    return reduce(hcat, [column(pi) for pi in classes])
end

##  the column of the class pi, from that of pi without the first part of
##  its last nonempty component, kept in cols; acc is a buffer of length r
function wreathColumn!(cols, acc::Vector{T}, kHooks, phi, pi) where T
    haskey(cols, pi) && return cols[pi]
    r = length(acc)
    t = findlast(!isempty, pi)
    rho = copy(pi)
    rho[t] = pi[t][2:end]
    tc = wreathColumn!(cols, acc, kHooks, phi, rho)
    col = map(kHooks(sum(sum, pi), pi[t][1])) do hks
        fill!(acc, zero(T))
        for (s, sign, j) in hks
            acc[s] = sign == 1 ? acc[s] + tc[j] : acc[s] - tc[j]
        end
        sum(phi[s, t] * acc[s] for s in 1:r if !iszero(acc[s]);
          init = zero(T))
    end
    return cols[pi] = col
end

##  the columns of the table of S_n for the given classes (partitions of n),
##  the rows in the order of partitions(n): the case of the trivial group
symmetricColumns(n, classes) =
  wreathColumns(ones(valueType(n), 1, 1), n, [[pi] for pi in classes])

"""
    charTableSymmetric(n)

The character table of the symmetric group ``S_n``, by the
Murnaghan-Nakayama formula.

The classes are in the lexicographic order of
[`partitions(n)`](@ref OrbitAl.syt.partitions), the identity ``1^n`` first,
as in GAP's `CharacterTable("Symmetric", n)`; the characters in the reverse
order, the trivial character ``[n]`` first, as in
[`charTable`](@ref OrbitAl.chartab.charTable).  (GAP has the characters in
the order of the classes, the sign first.)  Classes and characters are
labelled by their partitions.  The class lengths are `Int`s for ``n ≤ 20``
and `BigInt`s beyond.

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> charTableSymmetric(4)
      1111  211  22  31   4
4        1    1   1   1   1
31       3    1  -1   .  -1
22       2    .   2  -1   .
211      3   -1  -1   .   1
1111     1   -1   1   1  -1
```
"""
function charTableSymmetric(n::Int)
    n >= 1 || throw(ArgumentError("charTableSymmetric: n must be positive"))
    classes = partitions(n)
    irrs = Cyc{Int}.(symmetricColumns(n, classes)[end:-1:1, :])
    one = Perm(n)
    gens = n == 1 ? [one] : [Perm(n, [[1, 2]]), Perm(n, [collect(1:n)])]
    N = factorial(big(n))
    lens = fitInt(N, [N ÷ zOrder(pi) for pi in classes])
    reps = [cycleTypePerm(n, pi) for pi in classes]
    return CharTable(PermGp(gens, one), reps, lens, lcm.(classes), irrs,
      label.(classes), label.(reverse(classes)))
end

##  the diagonal hook lengths of alpha, decreasing
diagonalHooks(alpha) =
  [2 * (alpha[i] - i) + 1 for i in eachindex(alpha) if alpha[i] >= i]

"""
    charTableAlternating(n)

The character table of the alternating group ``A_n``, from that of ``S_n``
([`charTableSymmetric`](@ref)).  The classes of ``A_n`` are the classes of
even permutations, in the order of [`partitions(n)`](@ref
OrbitAl.syt.partitions); a class whose parts are distinct and odd splits into
two, labelled `+` (with the representative of `charTableSymmetric`) and `-`
(its conjugate by ``(1,2)``).  Of two conjugate partitions ``α ≠ α'``, the
first in the order of `charTableSymmetric` labels the restriction of
``χ^α``; a self-conjugate ``α`` labels the two constituents ``χ^{α±}`` of
its restriction.  These take the values ``\\frac12 χ^α``, except on the two
classes whose parts are the diagonal hook lengths ``h`` of ``α``.  There,
with ``ε = χ^α(h)``, ``N = \\prod h_i`` and the ATLAS irrationality
``b_N = \\frac12 (-1 + \\sqrt{ε N})`` (`EB(N)`), the value of ``χ^{α±}``
is ``-ε b_N`` on the class of the same sign and ``ε (1 + b_N)`` on the
other, as in GAP.  (GAP's `CharacterTable("Alternating", n)` has the same
classes, but keeps the other partition of each conjugate pair, the
lexicographically smaller.)

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> charTableAlternating(5)
      11111  221  311  5+  5-
5         1    1    1   1   1
41        4    .    1  -1  -1
32        5    1   -1   .   .
311+      3   -1    .   A  *A
311-      3   -1    .  *A   A

A = -E(5)-E(5)^4
  = (1-Sqrt(5))/2 = -b5
```
"""
function charTableAlternating(n::Int)
    err() = ArgumentError("charTableAlternating: n must be positive")
    n >= 1 || throw(err())
    n == 1 && return charTableSymmetric(1)
    ps = partitions(n)

    # the classes (pi, j, s): pi has column j of X, and s = 1, -1 for the
    # halves of a split class, else 0
    even = filter(pi -> iseven(n - length(pi)), ps)
    X = symmetricColumns(n, even)
    cols = Tuple{Vector{Int},Int,Int}[]
    for (j, pi) in enumerate(even)
        if allunique(pi) && all(isodd, pi)
            push!(cols, (pi, j, 1), (pi, j, -1))
        else
            push!(cols, (pi, j, 0))
        end
    end

    rows = Vector{Cyc{Int}}[]
    names = String[]
    for i in length(ps):-1:1
        alpha = ps[i]
        beta = conjugatePartition(alpha)
        if beta < alpha                     # the larger one is the label
            push!(rows, [Cyc{Int}(X[i, j]) for (_, j, _) in cols])
            push!(names, label(alpha))
        elseif beta == alpha
            h = diagonalHooks(alpha)
            b = EB(prod(h))
            for (r, name) in ((1, "+"), (-1, "-"))
                row = map(cols) do (pi, j, s)
                    x = X[i, j]
                    s == 0 || pi != h ? Cyc{Int}(x ÷ 2) :
                      r == s ? -x * b : x * (1 + b)
                end
                push!(rows, row)
                push!(names, label(alpha) * name)
            end
        end
    end

    one = Perm(n)
    tau = Perm(n, [[1, 2]])
    cycle = collect(isodd(n) ? (1:n) : (2:n))
    gens = n == 2 ? [one] : [Perm(n, [[1, 2, 3]]), Perm(n, [cycle])]
    reps = [cycleTypePerm(n, pi)^(s == -1 ? tau : one)
      for (pi, _, s) in cols]
    N = factorial(big(n)) ÷ 2
    lens = fitInt(N, [2N ÷ zOrder(pi) ÷ (s == 0 ? 1 : 2)
      for (pi, _, s) in cols])
    cnames = [label(pi) * (s == 0 ? "" : s == 1 ? "+" : "-")
      for (pi, _, s) in cols]
    return CharTable(PermGp(gens, one), reps, lens,
      [lcm(pi) for (pi, _, _) in cols],
      permutedims(reduce(hcat, rows)), cnames, names)
end

"""
    charTableWreathSymmetric(t::CharTable, n)

The character table of the wreath product ``G \\wr S_n`` of the group ``G``
with character table `t` (a permutation group on `m` points) and the
symmetric group ``S_n``, a permutation group on `m n` points: the `n`
copies of ``G`` act on the blocks `(b-1)m+1:b*m`, which ``S_n`` permutes.

Classes and characters are both labelled by the `r`-tuples of partitions of
`n`, `r` the number of classes of ``G``, in the order of
[`partitionTuples(n, r)`](@ref OrbitAl.syt.partitionTuples), as in GAP and
CHEVIE, and named like `21..1`.  An element is in the class
``(π^1, …, π^r)`` if its cycles on the blocks of length `k` whose cycle
product lies in the `i`-th class of ``G`` are the parts `k` of ``π^i``; the
character ``χ^α`` is induced from
``\\prod_s \\overline{φ_s^{|α^s|}} ⊗ χ^{α^s}``.
The values are found by the Murnaghan-Nakayama formula for wreath products,
as `IrrX` (GAP's `MatCharsWreathSymmetric`) in Pfeiffer, Character tables
of Weyl groups in GAP.  The class lengths are `Int`s if ``|G|^n n!`` is
one, else `BigInt`s.

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> charTableWreathSymmetric(charTableSymmetric(2), 2)       # W(B2)
     11.  1.1  .11  2.  .2
11.    1    1    1  -1  -1
1.1    2    .   -2   .   .
.11    1   -1    1  -1   1
2.     1    1    1   1   1
.2     1   -1    1   1  -1
```
"""
function charTableWreathSymmetric(t::CharTable, n::Int)
    err() = ArgumentError("the wreath product with S_n needs n >= 1")
    n >= 1 || throw(err())
    r = length(t.reps)
    m = degree(t.reps[1])
    classes = partitionTuples(n, r)
    irrs = wreathColumns(t.irrs, n, classes)

    # centralizer orders prod_i z(pi^i) |C_G(g_i)|^l(pi^i)
    NG = sum(t.lens)
    N = big(NG)^n * factorial(big(n))
    cent(pi) = prod(zOrder(pi[i]) * big(NG ÷ t.lens[i])^length(pi[i])
      for i in 1:r)
    lens = fitInt(N, [N ÷ cent(pi) for pi in classes])
    ords = [lcm([k * t.ords[i] for i in 1:r for k in pi[i]])
      for pi in classes]

    # class representatives: a cycle of length k on the blocks moves each
    # block to the next, and the last back to the first by the class
    # representative of G
    point(b, x) = (b - 1) * m + x
    function rep(pi)
        img = collect(1:m*n)
        b = 1
        for i in 1:r, k in pi[i]
            for j in 0:k-1, x in 1:m
                img[point(b + j, x)] =
                  j < k - 1 ? point(b + j + 1, x) : point(b, x^t.reps[i])
            end
            b += k
        end
        return Perm(img)
    end
    # generators: those of G on the first block, and the permutations of the
    # blocks (1, 2) and (1, ..., n)
    block(g) = Perm([x <= m ? x^g : x for x in 1:m*n])
    blocks(c) = Perm(m * n, [[point(b, x) for b in c] for x in 1:m])
    gens = [block(g) for g in t.group.gens]
    n >= 2 && append!(gens, [blocks([1, 2]), blocks(collect(1:n))])
    names = tupleLabel.(classes)
    return CharTable(PermGp(gens, Perm(m * n)), rep.(classes), lens, ords,
      irrs, names, names)
end

"""
    charTableCyclic(r)

The character table of the cyclic group ``C_r = ⟨c⟩``, as
[`cyclicGroup(r)`](@ref OrbitAl.permgroup.cyclicGroup): the classes ``c^j``
and the characters ``c^j ↦ E(r)^{sj}``, for ``s, j = 0, …, r-1``, in this
order.

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> charTableCyclic(3)
     1a  3a  3b
X.1   1   1   1
X.2   1   A  /A
X.3   1  /A   A

A = E(3)
  = (-1+Sqrt(-3))/2 = b3
```
"""
function charTableCyclic(r::Int)
    C = cyclicGroup(r)
    js = 0:r-1                  # elements(C) are the c^j, in this order
    return CharTable(C, elements(C), ones(Int, r), r .÷ gcd.(js, r),
      E(r) .^ (js .* js'))
end

"""
    charTableDihedral(m)

The character table of the dihedral group of order ``2m``, ``m ≥ 3``, the
symmetry group of a polygon with vertices ``1, …, m``.  It is generated by
two reflections ``s, t``, the Coxeter group of type ``I_2(m)``.  The classes
are those of ``1``, ``s``, also ``t`` if ``m`` is even, and ``(st)^k`` for
``k = 1, …, ⌊m/2⌋``.  The characters are named `φ{d,b}` by the degree ``d``
and the least degree ``b`` of a homogeneous polynomial on the plane in a
representation with this character: the trivial character `φ{1,0}`, the sign
character `φ{1,m}`, if ``m`` is even `φ{1,m/2}'` and `φ{1,m/2}''`, with
value ``1`` at ``s`` and at ``t`` respectively, and the `φ{2,j}`,
``1 ≤ j < m/2``, with value ``E(m)^{jk} + E(m)^{-jk}`` at ``(st)^k``.

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> print("I2(5):\\n", charTableDihedral(5))
I2(5):
        1a  2a  5a  5b
φ{1,0}   1   1   1   1
φ{1,5}   1  -1   1   1
φ{2,1}   2   .   A  *A
φ{2,2}   2   .  *A   A

A = E(5)+E(5)^4
  = (-1+Sqrt(5))/2 = b5

julia> print("I2(4):\\n", charTableDihedral(4))
I2(4):
          1a  2a  2b  4a  2c
φ{1,0}     1   1   1   1   1
φ{1,2}'    1   1  -1  -1   1
φ{1,2}''   1  -1   1  -1   1
φ{1,4}     1  -1  -1   1   1
φ{2,1}     2   .   .   .  -2
```
"""
function charTableDihedral(m::Int)
    m >= 3 || throw(ArgumentError("charTableDihedral: m must be at least 3"))
    s, t = Perm(mod1.(-1:-1:-m, m)), Perm(mod1.(0:-1:1-m, m))
    ks, js = 1:m÷2, 1:(m-1)÷2
    refl = iseven(m) ? [s, t] : [s]
    reps = [s^0; refl; [(s * t)^k for k in ks]]
    lens = [1; fill(m ÷ length(refl), length(refl)); [2k == m ? 1 : 2
      for k in ks]]
    ords = [1; fill(2, length(refl)); m .÷ gcd.(ks, m)]
    # the linear characters, by their values x at s and y at t
    vals = iseven(m) ? [(1, 1), (1, -1), (-1, 1), (-1, -1)] :
      [(1, 1), (-1, -1)]
    lin = [[1; collect((x, y)[eachindex(refl)]); (x * y) .^ ks]
      for (x, y) in vals]
    two = [[Cyc(2); zeros(Cyc{Int}, length(refl));
      [E(m)^(j * k) + E(m)^(-j * k) for k in ks]] for j in js]
    irrs = Matrix{Cyc{Int}}(permutedims(reduce(hcat, [lin; two])))
    h = m ÷ 2
    names = [iseven(m) ? ["φ{1,0}", "φ{1,$h}'", "φ{1,$h}''", "φ{1,$m}"] :
      ["φ{1,0}", "φ{1,$m}"]; ["φ{2,$j}" for j in js]]
    return CharTable(PermGp([s, t], s^0), reps, lens, ords, irrs,
      gapClassNames(ords), names)
end

"""
    charTableImprimitive(r, n)

The character table of the complex reflection group ``G(r, 1, n)``, the
group of monomial ``n × n`` matrices with `r`-th roots of unity as nonzero
entries, which is the wreath product ``C_r \\wr S_n``: by
[`charTableWreathSymmetric`](@ref) from
[`charTableCyclic(r)`](@ref charTableCyclic).  Classes, characters, their
order, names and values are those of CHEVIE's
`CharTable(ComplexReflectionGroup(r, 1, n))`, except that for ``n = 1``
CHEVIE names the classes and characters of the cyclic group differently.
The reflection character is `[n-1].[1]..`.  The ``i``-th component of a class
collects the cycles with cycle product ``E(r)^{i-1}``.  The group acts on the
``r n`` points ``(b-1)r + j + 1``, standing for the vectors ``E(r)^j e_b``.
``G(2, 1, n)`` is the Weyl group of type ``B_n``.

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> charTableImprimitive(3, 2)
      11..  1.1.  1..1  .11.  .1.1  ..11  2..  .2.  ..2
11..     1     1     1     1     1     1   -1   -1   -1
1.1.     2     A    /A     B    -1    /B    .    .    .
1..1     2    /A     A    /B    -1     B    .    .    .
.11.     1   -/A    -A    -A     1   -/A   -1   /A    A
.1.1     2    -1    -1     2    -1     2    .    .    .
..11     1    -A   -/A   -/A     1    -A   -1    A   /A
2..      1     1     1     1     1     1    1    1    1
.2.      1   -/A    -A    -A     1   -/A    1  -/A   -A
..2      1    -A   -/A   -/A     1    -A    1   -A  -/A

A = -E(3)^2
  = (1+Sqrt(-3))/2 = 1+b3
B = 2*E(3)
  = -1+Sqrt(-3) = 2b3
```
"""
charTableImprimitive(r::Int, n::Int) =
  charTableWreathSymmetric(charTableCyclic(r), n)

##  E(a)^k as CHEVIE writes it at the end of a label: +, -, E3, E3^2, I, -I
function rootName(a, k)
    s = string(E(a)^k)
    s == "1" && return "+"
    s == "-1" && return "-"
    return replace(s, "E(4)" => "I", r"E\((\d+)\)" => s"E\1")
end

"""
    charTableImprimitive(r, p, n)

The character table of the complex reflection group ``G(r, p, n)``, for `p`
a divisor of `r`: the matrices of ``G(r, 1, n)`` whose nonzero entries have
a product that is an ``(r/p)``-th root of unity.  It is a normal subgroup of
index `p` in ``G(r, 1, n)``, and its table is found from that of
[`charTableImprimitive(r, n)`](@ref charTableImprimitive) by Clifford
theory, with the classes, characters and names of CHEVIE's
`CharTable(ComplexReflectionGroup(r, p, n))` (for ``G(2, 2, n)``, the Weyl
group of type ``D_n``, too), except for ``n = 2`` with ``p = r`` (the
dihedral groups) or `p` even, which CHEVIE labels otherwise.

Let ``a_{ik}`` be the number of cycles of length ``k`` and colour ``i``
(cycle product ``E(r)^i``) of the elements of a class
``μ = (μ^{(0)}, …, μ^{(r-1)})`` of ``G(r, 1, n)``.  The class lies in
``G(r, p, n)`` if ``\\sum_{i,k} i a_{ik}`` is a multiple of `p`, and splits
into `a` classes, where `a` is the gcd of `p` and of the ``k`` and ``i``
with ``a_{ik} ≠ 0`` (Hughes): the conjugates ``μ_k`` of a representative by
``t^k``, for ``k = 0, …, a-1``, ``t = \\mathrm{diag}(E(r), 1, …, 1)``,
named by the label of ``μ`` and ``E(a)^k``.  A character ``χ^λ`` restricts
to the same irreducible as its rotations by ``r/p`` places; if ``λ`` is
``m`` copies of an ``(r/m)``-tuple, it splits into `m` characters
``χ^λ_j``, named by that tuple and ``E(m)^j``, with values
```math
χ^λ_j(μ_k) = \\frac{1}{m} \\sum_{l=0}^{m-1} E(m)^{(j+k)l} τ_l,
```
where ``τ_0 = χ^λ(μ)`` and, for ``l > 0`` and ``e = m/\\gcd(l, m)``,
``τ_l = e^{ℓ(μ)} χ^{λ'}(μ')`` if ``e`` divides `a`, else 0.  Here ``λ'``
consists of the first ``r/e`` components of ``λ``, a character of
``G(r/e, 1, n/e)``, ``μ'`` is the class
``(μ^{(0)}/e, μ^{(e)}/e, μ^{(2e)}/e, …)`` of that group, its parts divided
by ``e``, and ``ℓ(μ)`` is the number of parts of ``μ``.  For ``G(2, 2, n)``
this is Theorem 5.1 of Pfeiffer, Character tables of Weyl groups in GAP.

The group acts on ``r n`` points as ``G(r, 1, n)`` does.

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> t = charTableImprimitive(3, 3, 3);

julia> println(join(t.classnames, "  "))
111..  1.1.1  .111.  ..111  21..  .1.2  .2.1  3..+  3..E3  3..E3^2

julia> println(join(t.charnames, "  "))
1+  1E3  1E3^2  .11.1  .1.11  ..111  .1.2  .2.1  ..21  ..3

julia> Int.(t.irrs[1:3, 8:10])      # the split characters, split classes
3×3 Matrix{Int64}:
  2  -1  -1
 -1  -1   2
 -1   2  -1
```
"""
function charTableImprimitive(r::Int, p::Int, n::Int)
    err() = ArgumentError("G(r, p, n) needs p to divide r, and n >= 1")
    (p >= 1 && r % p == 0 && n >= 1) || throw(err())
    t1 = charTableImprimitive(r, n)
    p == 1 && return t1
    d = r ÷ p
    tuples = partitionTuples(n, r)

    # the classes (c, a, k): the k-th of the a classes into which the c-th
    # class of G(r, 1, n) splits; component i has colour i-1
    cols = NTuple{3,Int}[]
    for (c, mu) in enumerate(tuples)
        sum((i - 1) * length(mu[i]) for i in 1:r) % p == 0 || continue
        a = foldl(gcd, (x for i in 1:r for k in mu[i] for x in (k, i - 1));
          init = p)
        append!(cols, (c, a, k) for k in 0:a-1)
    end

    # the characters (c, m, j): the j-th of the m into which the restriction
    # of the c-th character splits, c the smallest of its rotations by d
    rows = NTuple{3,Int}[]
    for (c, lambda) in enumerate(tuples)
        rots = [circshift(lambda, -i * d) for i in 1:p]
        lambda == minimum(rots) || continue
        m = p ÷ findfirst(==(lambda), rots)
        append!(rows, (c, m, j) for j in 0:m-1)
    end

    # twisted[(e, c)]: the values e^l(mu) chi^lambda'(mu') on the class c,
    # for each e > 1 dividing some m and some a, a column of the table of
    # G(r/e, 1, n/e), whose characters lambda' are numbered by position[e]
    twisted = Dict{Tuple{Int,Int}, Vector{Cyc{Int}}}()
    position = Dict{Int, Dict{Vector{Vector{Int}}, Int}}()
    for e in 2:p
        p % e == 0 && any(m % e == 0 for (_, m, _) in rows) || continue
        cs = unique(c for (c, a, _) in cols if a % e == 0)
        isempty(cs) && continue
        re = r ÷ e
        classes = [[tuples[c][1 + i * e] .÷ e for i in 0:re-1] for c in cs]
        X = wreathColumns(charTableCyclic(re).irrs, n ÷ e, classes)
        for (i, c) in enumerate(cs)
            twisted[(e, c)] = e^sum(length, tuples[c]) * X[:, i]
        end
        position[e] = positions(partitionTuples(n ÷ e, re))
    end

    function value((c, m, j), (c1, a, k))
        x = t1.irrs[c, c1]
        m == 1 && return x
        for l in 1:m-1
            e = m ÷ gcd(l, m)
            a % e == 0 || continue
            i = position[e][tuples[c][1:r÷e]]
            x += E(m)^((j + k) * l) * twisted[(e, c1)][i]
        end
        return Cyc{Int}(x / m)
    end
    irrs = [value(row, col) for row in rows, col in cols]

    # generators t^p, t / t^s, s, c from the generators t, s, c of
    # G(r, 1, n), with t = diag(E(r), 1, ..., 1), s = (1, 2), c = (1, ..., n)
    t = t1.group.gens[1]
    gens = [t^p]
    if n >= 2
        s, c = t1.group.gens[2:3]
        append!(gens, [t * inv(t^s), s, c])
    end

    reps = [t1.reps[c]^(t^k) for (c, _, k) in cols]
    lens = [t1.lens[c] ÷ a for (c, a, _) in cols]
    ords = [t1.ords[c] for (c, _, _) in cols]
    cnames = [a == 1 ? t1.classnames[c] : t1.classnames[c] * rootName(a, k)
      for (c, a, k) in cols]
    xnames = [m == 1 ? t1.charnames[c] :
      tupleLabel(tuples[c][1:r÷m]) * rootName(m, j)
      for (c, m, j) in rows]
    return CharTable(PermGp(gens, Perm(r * n)), reps, lens, ords, irrs,
      cnames, xnames)
end

end # module charsym
