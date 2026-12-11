#############################################################################
##
#A  charsym.jl                                                        OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Character tables of symmetric groups and wreath products G wr S_n, by the
#C  Murnaghan-Nakayama formula.
##
##  Values by rim hooks on beta sets; the whole table column by column, each
##  column of S_n a signed sum of entries of a column of S_(n-k), from the
##  k-hooks of the partitions of m, made when a column first needs them; A_n
##  from the even columns of S_n; G wr S_n and G(r, 1, n) column by column
##  as for S_n.  The details are on the docs page, docs/src/charsym.md.
##
##  Reference: G. Pfeiffer, Character tables of Weyl groups in GAP, Bayreuth.
##  Math. Schr. 47 (1994) 165-222: the functions `chi3`, `InductionScheme`,
##  `IrrS`, `PartitionTuples`, `CentralizerWreath` and `IrrX` there.
##
module charsym

export betaSet, charValue, charTableSymmetric, charTableAlternating
export charTableWreathSymmetric, charTableCyclic, charTableImprimitive

using ..permutation: Perm, degree
using ..permgroup: PermGp, cyclicGroup, elements
using ..cyclotomics: Cyc, E, EB
using ..chartab: CharTable
using ..syt: partitions, partitionTuples, histogram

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

##  the partition of a beta set, in increasing order, without zero parts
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
rest of `pi`.

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> charValue([3, 1, 1], [1, 1, 1, 1, 1]), charValue([3, 1, 1], [5]), charValue([3, 1, 1], [3, 1, 1])
(6, 1, 0)
```
"""
charValue(alpha, pi) = mn(betaSet(alpha), pi, 1)

function mn(beta, pi, i)
    i > length(pi) && return 1
    val = 0
    for (sign, gamma) in rimHooks(beta, pi[i])
        val += sign * mn(gamma, pi, i + 1)
    end
    return val
end

##  the rim k-hooks of a beta set: (sign, the beta set without the hook);
##  a k-hook is a bead b with b - k free, the sign (-1)^(beads passed)
function rimHooks(beta, k)
    hks = Tuple{Int,Vector{Int}}[]
    for b in beta
        bk = b - k                       # the place the bead moves to
        bk >= 0 && !insorted(bk, beta) || continue
        sign = (-1)^count(c -> bk < c < b, beta)
        push!(hks, (sign, sort!(replace(beta, b => bk))))
    end
    return hks
end

##  a label: the parts written together, or with commas if one has two digits
label(p) = isempty(p) ? "0" : all(<(10), p) ? join(p) : join(p, ",")

##  a permutation of cycle type pi on 1:n, with the cycles on consecutive points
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

##  the columns of the table of S_n for the given classes (partitions of n),
##  the rows in the order of partitions(n), by the Murnaghan-Nakayama rule:
##  the column of pi = (k, rho) from that of rho, by the k-hooks of the
##  partitions of m = |pi|, each list of hooks computed when first needed
function symmetricColumns(n, classes)
    parts = [partitions(m) for m in 0:n]   # parts[m+1]: partitions of m
    index = Dict{Int, Dict{Vector{Int}, Int}}()
    positions(m) = get!(() -> Dict(p => i for (i, p) in enumerate(parts[m+1])), index, m)

    # hooks[(m, k)][a]: the (sign, position) of the partitions of m - k left
    # by removing a rim hook of length k from the a-th partition of m
    hooks = Dict{Tuple{Int,Int}, Vector{Vector{Tuple{Int,Int}}}}()
    function kHooks(m, k)
        get!(hooks, (m, k)) do
            pos = positions(m - k)
            map(parts[m+1]) do alpha
                [(sign, pos[partitionOfBeta(gamma)]) for (sign, gamma) in rimHooks(betaSet(alpha), k)]
            end
        end
    end

    # the column of the class pi, from that of pi without its largest part
    cols = Dict{Vector{Int}, Vector{Int}}(Int[] => [1])
    function column(pi)
        haskey(cols, pi) && return cols[pi]
        t = column(pi[2:end])
        col = [sum((s * t[j] for (s, j) in hks); init = 0) for hks in kHooks(sum(pi), pi[1])]
        return cols[pi] = col
    end

    return reduce(hcat, [column(pi) for pi in classes])
end

##  the centralizer order z_pi = prod_k k^a_k a_k! of a permutation of cycle
##  type pi, as a BigInt
zOrder(pi) = prod(big(k)^a * factorial(big(a)) for (k, a) in enumerate(histogram(pi)); init = big(1))

##  the length n!/z_pi of the class of cycle type pi in S_n, as a BigInt;
##  the lengths of a list of classes as Ints if n! is one (n <= 20)
classLength(n, pi) = factorial(big(n)) ÷ zOrder(pi)
classLengths(n, lens) = n <= 20 ? Int.(lens) : lens

"""
    charTableSymmetric(n)

The character table of the symmetric group ``S_n``, by the
Murnaghan-Nakayama formula, column by column: the column of a class with
largest part ``k`` and the rest ``ρ`` is a signed sum of entries of the
column of ``ρ`` in the table of ``S_{n-k}``, as recorded in the list of the
rim ``k``-hooks of the partitions of ``m = |π|``, made when first needed.  The
columns are built as the partitions are, by adding a largest part, and each
is computed once.

The classes are in the lexicographic order of
[`partitions(n)`](@ref OrbitAl.syt.partitions), the identity ``1^n`` first,
as in GAP's `CharacterTable("Symmetric", n)`; the characters in the reverse
order, the trivial character ``[n]`` first, so that both start as in
[`charTable`](@ref OrbitAl.chartab.charTable).  (GAP has the characters in
the order of the classes, the sign first.)  Classes and characters are labelled
by their partitions.  The group is given by generators only; the class
lengths are ``n!/z_π``, `Int`s for ``n ≤ 20`` and `BigInt`s beyond.

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> charTableSymmetric(4)
      1111  211  22  31   4
4        1    1   1   1   1
31       3    1  -1   0  -1
22       2    0   2  -1   0
211      3   -1  -1   0   1
1111     1   -1   1   1  -1
```
"""
function charTableSymmetric(n::Int)
    classes = partitions(n)
    M = symmetricColumns(n, classes)
    chars = reverse(classes)
    irrs = Cyc{Int}.(M[end:-1:1, :])

    one = Perm(n)
    gens = n == 1 ? [one] : [Perm(n, [[1, 2]]), Perm(n, [collect(1:n)])]
    lens = classLengths(n, [classLength(n, pi) for pi in classes])
    return CharTable(PermGp(gens, one), [cycleTypePerm(n, pi) for pi in classes], lens,
                     [lcm(pi) for pi in classes], irrs, label.(classes), label.(chars))
end

##  the conjugate partition
conjugatePartition(alpha) = isempty(alpha) ? Int[] : [count(>=(j), alpha) for j in 1:alpha[1]]

##  the diagonal hook lengths of alpha, decreasing
diagonalHooks(alpha) = [2 * (alpha[i] - i) + 1 for i in eachindex(alpha) if alpha[i] >= i]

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
classes whose parts are the diagonal hook lengths ``h`` of ``α``, where
they are ``\\frac12 (ε ± \\sqrt{ε N})``, with ``ε = χ^α(h)`` and
``N = \\prod h_i``.  With the ATLAS irrationality ``b_N = \\frac12 (-1 +
\\sqrt{ε N})`` (`EB(N)`), the value of ``χ^{α±}`` is ``-ε b_N`` on the class
of the same sign, and ``ε (1 + b_N)`` on the other, as in GAP.  (GAP's
`CharacterTable("Alternating", n)` has the same classes, but keeps the
other partition of each conjugate pair, the lexicographically smaller.)

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> charTableAlternating(5)
      11111  221  311  5+  5-
5         1    1    1   1   1
41        4    0    1  -1  -1
32        5    1   -1   0   0
311+      3   -1    0   A  *A
311-      3   -1    0  *A   A

A = -E(5)-E(5)^4
  = (1-Sqrt(5))/2 = -b5
```
"""
function charTableAlternating(n::Int)
    n >= 1 || throw(ArgumentError("charTableAlternating: n must be positive"))
    n == 1 && return charTableSymmetric(1)
    ps = partitions(n)
    pos = Dict(a => i for (i, a) in enumerate(ps))

    # the columns: (class, sign), sign 0 for a class that does not split
    even = filter(pi -> iseven(n - length(pi)), ps)
    cols = Tuple{Vector{Int},Int}[]
    for pi in even
        if allunique(pi) && all(isodd, pi)
            push!(cols, (pi, 1), (pi, -1))
        else
            push!(cols, (pi, 0))
        end
    end
    # the values of S_n on the even classes, a row for each partition of n
    X = symmetricColumns(n, even)
    col = Dict(pi => j for (j, pi) in enumerate(even))

    rows = Vector{Cyc{Int}}[]
    names = String[]
    for alpha in reverse(ps)     # the trivial character first
        i = pos[alpha]
        beta = conjugatePartition(alpha)
        if beta != alpha
            pos[beta] < i || continue
            push!(rows, [Cyc{Int}(X[i, col[pi]]) for (pi, _) in cols])
            push!(names, label(alpha))
        else
            h = diagonalHooks(alpha)
            for (r, name) in ((1, "+"), (-1, "-"))
                row = map(cols) do (pi, s)
                    x = X[i, col[pi]]
                    if s != 0 && pi == h
                        b = EB(prod(h))
                        r == s ? -x * b : x * (1 + b)
                    else
                        Cyc{Int}(x ÷ 2)
                    end
                end
                push!(rows, row)
                push!(names, label(alpha) * name)
            end
        end
    end

    one = Perm(n)
    tau = Perm(n, [[1, 2]])
    gens = n == 2 ? [one] : [Perm(n, [[1, 2, 3]]), Perm(n, [collect(isodd(n) ? (1:n) : (2:n))])]
    reps = [s == -1 ? cycleTypePerm(n, pi)^tau : cycleTypePerm(n, pi) for (pi, s) in cols]
    lens = classLengths(n, [s == 0 ? classLength(n, pi) : classLength(n, pi) ÷ 2 for (pi, s) in cols])
    cnames = [s == 0 ? label(pi) : label(pi) * (s == 1 ? "+" : "-") for (pi, s) in cols]
    return CharTable(PermGp(gens, one), reps, lens, [lcm(pi) for (pi, _) in cols],
                     permutedims(reduce(hcat, rows)), cnames, names)
end

##  -- wreath products G wr S_n --

##  a label for a tuple of partitions, as CHEVIE's: the components joined by
##  dots, the empty partition as nothing, e.g. "21..1"
tupleLabel(tup) = join([isempty(p) ? "" : label(p) for p in tup], ".")

##  the columns of the table of G wr S_n for the given classes (r-tuples of
##  partitions of n), the rows in the order of partitionTuples(n, r), by the
##  Murnaghan-Nakayama rule for wreath products: for a class pi with a part
##  k in its t-th component, and rho = pi without it,
##
##      chi^alpha(pi) = sum_s phi_s(g_t) sum (-1)^l(R) chi^(alpha - R)(rho),
##
##  the inner sum over the rim k-hooks R of alpha^s.  Here phi[s, t] is the
##  value of the s-th irreducible of G on its t-th class; k is the largest
##  part of the last nonempty component.  The k-hooks of the tuples of size m
##  are listed once per (m, k), when first needed.
function wreathColumns(phi, n, classes)
    r = size(phi, 1)
    tuples = [partitionTuples(m, r) for m in 0:n]
    index = Dict{Int, Dict{Vector{Vector{Int}}, Int}}()
    positions(m) = get!(() -> Dict(p => i for (i, p) in enumerate(tuples[m+1])), index, m)

    # hooks[(m, k)][a]: the (component, sign, position) of the tuples of
    # m - k left by removing a rim k-hook from a component of the a-th tuple
    hooks = Dict{Tuple{Int,Int}, Vector{Vector{NTuple{3,Int}}}}()
    function kHooks(m, k)
        get!(hooks, (m, k)) do
            pos = positions(m - k)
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

    # the column of the class pi, from that of pi without a largest part of
    # its last nonempty component
    cols = Dict{Vector{Vector{Int}}, Vector{Cyc{Int}}}([Int[] for _ in 1:r] => [Cyc(1)])
    acc = Vector{Cyc{Int}}(undef, r)
    function column(pi)
        haskey(cols, pi) && return cols[pi]
        t = findlast(!isempty, pi)
        rho = copy(pi)
        rho[t] = pi[t][2:end]
        tc = column(rho)
        col = map(kHooks(sum(sum, pi), pi[t][1])) do hks
            fill!(acc, zero(Cyc{Int}))
            for (s, sign, j) in hks
                acc[s] = sign == 1 ? acc[s] + tc[j] : acc[s] - tc[j]
            end
            sum(phi[s, t] * acc[s] for s in 1:r if !iszero(acc[s]); init = zero(Cyc{Int}))
        end
        return cols[pi] = col
    end

    return reduce(hcat, [column(pi) for pi in classes])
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
character ``χ^α`` is induced from ``\\prod_s \\overline{φ_s^{|α^s|}} ⊗ χ^{α^s}``.
Its values are found by the Murnaghan-Nakayama formula for wreath products,
column by column as in [`charTableSymmetric`](@ref), after `IrrX` (GAP's
`MatCharsWreathSymmetric`) in Pfeiffer, Character tables of Weyl groups in
GAP.  The centralizer orders are
``\\prod_{i,k} a_{ik}! (k |C_G(g_i)|)^{a_{ik}}``, ``a_{ik}`` the number of
parts `k` of ``π^i``; the class lengths are `Int`s if ``|G|^n n!`` is one,
else `BigInt`s.

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> charTableWreathSymmetric(charTableSymmetric(2), 2)       # W(B2)
     11.  1.1  .11  2.  .2
11.    1    1    1  -1  -1
1.1    2    0   -2   0   0
.11    1   -1    1  -1   1
2.     1    1    1   1   1
.2     1   -1    1   1  -1
```
"""
function charTableWreathSymmetric(t::CharTable, n::Int)
    r = length(t.reps)
    m = degree(t.reps[1])
    classes = partitionTuples(n, r)
    irrs = wreathColumns(t.irrs, n, classes)

    # the table head
    NG = sum(t.lens)
    N = big(NG)^n * factorial(big(n))
    # the centralizer orders prod_i z_(pi^i) |C_G(g_i)|^l(pi^i)
    cent(pi) = prod(zOrder(pi[i]) * big(NG ÷ t.lens[i])^length(pi[i]) for i in 1:r)
    lens = [N ÷ cent(pi) for pi in classes]
    N <= typemax(Int) && (lens = Int.(lens))
    ords = [lcm([k * t.ords[i] for i in 1:r for k in pi[i]]) for pi in classes]

    # the group on m n points, and a representative of each class: a cycle
    # of length k on the blocks moves each block to the next, the last one
    # back to the first by the class representative of G
    point(b, x) = (b - 1) * m + x
    function rep(pi)
        img = collect(1:m*n)
        b = 1
        for i in 1:r, k in pi[i]
            for j in 0:k-1, x in 1:m
                img[point(b + j, x)] = j < k - 1 ? point(b + j + 1, x) : point(b, x^t.reps[i])
            end
            b += k
        end
        return Perm(img)
    end
    function block(g)                      # g on the first block
        img = collect(1:m*n)
        for x in 1:m
            img[x] = x^g
        end
        return Perm(img)
    end
    # the cycle c of blocks: m parallel cycles, one for each x in a block
    blocks(c) = Perm(m * n, [[point(b, x) for b in c] for x in 1:m])
    one = Perm(m * n)
    gens = [block(g) for g in t.group.gens]
    n >= 2 && append!(gens, [blocks([1, 2]), blocks(collect(1:n))])
    names = tupleLabel.(classes)
    return CharTable(PermGp(gens, one), rep.(classes), lens, ords, irrs, names, names)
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
    js = 0:r-1                               # elements(C): c^j, in this order
    jjs = js .* reshape(js, 1, :)            # s j, for s, j in js
    return CharTable(C, elements(C), ones(Int, r), r .÷ gcd.(js, r), E(r) .^ jjs)
end

"""
    charTableImprimitive(r, n)

The character table of the complex reflection group ``G(r, 1, n)``, the
group of monomial ``n × n`` matrices with `r`-th roots of unity as nonzero
entries, which is the wreath product ``C_r \\wr S_n``: by
[`charTableWreathSymmetric`](@ref) from
[`charTableCyclic(r)`](@ref charTableCyclic), as in CHEVIE's
`CharTable(ComplexReflectionGroup(r, 1, n))`: the same classes and
characters, in the same order and with the same names, and the same values
(checked for ``r ≤ 6``, ``n ≤ 6``, up to 400 classes; for ``n = 1``, CHEVIE
names the classes of the cyclic group differently).  The reflection
character is `[n-1].[1]..`.  The ``i``-th component of a class collects the
cycles with cycle product ``E(r)^{i-1}``.  The group acts on the ``r n`` points ``(b-1)r + j +
1``, standing for the vector ``E(r)^j e_b``.  ``G(2, 1, n)`` is the Weyl
group of type ``B_n``.

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> charTableImprimitive(3, 2)
      11..  1.1.  1..1  .11.  .1.1  ..11  2..  .2.  ..2
11..     1     1     1     1     1     1   -1   -1   -1
1.1.     2     A    /A     B    -1    /B    0    0    0
1..1     2    /A     A    /B    -1     B    0    0    0
.11.     1   -/A    -A    -A     1   -/A   -1   /A    A
.1.1     2    -1    -1     2    -1     2    0    0    0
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
charTableImprimitive(r::Int, n::Int) = charTableWreathSymmetric(charTableCyclic(r), n)

##  -- G(r, p, n), a normal subgroup of G(r, 1, n) --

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

A class ``S = (S_0, …, S_{r-1})`` of ``G(r, 1, n)`` lies in ``G(r, p, n)``
if ``\\sum_i i |S_i|`` is a multiple of `p`, and splits into `a` classes,
where `a` is the gcd of `p`, the parts of ``S`` and the `i` with ``S_i``
nonempty (Hughes): the conjugates of a representative by ``t^k``, for
``k = 0, …, a-1``, ``t`` the diagonal matrix ``\\mathrm{diag}(E(r), 1, …, 1)``,
named by the label of ``S`` and ``E(a)^k``.  A character ``χ^α`` restricts to
the same irreducible as its rotations by ``r/p`` places; if ``α`` is
``m`` copies of an ``(r/m)``-tuple, it splits into `m` characters ``χ^α_j``,
named by that tuple and ``E(m)^j``.  The values of ``χ^α_j`` on the class
``S`` split as ``S_k`` are
```math
χ^α_j(S_k) = \\frac{1}{m} \\sum_{l=0}^{m-1} E(m)^{(j+k)l} τ_l,
```
where ``τ_0 = χ^α(S)`` and, for ``l > 0`` and ``e = m/\\gcd(l, m)``,
``τ_l = e^{ℓ(S)} χ^{α'}(S')`` if ``e`` divides `a`, else 0: ``α'`` is the
first ``r/e`` components of ``α``, a character of ``G(r/e, 1, n/e)``, ``S'``
the class ``(S_0/e, S_e/e, S_{2e}/e, …)`` of that group, its parts divided
by ``e``, and ``ℓ(S)`` the number of parts of ``S``.  For the Weyl group
of type ``D_n``, ``G(2, 2, n)``, this is the formula of Pfeiffer,
Character tables of Weyl groups in GAP, Theorem 5.1.

The group acts on ``r n`` points as ``G(r, 1, n)`` does.

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> t = charTableImprimitive(3, 3, 3);

julia> print(t.classnames)
["111..", "1.1.1", ".111.", "..111", "21..", ".1.2", ".2.1", "3..+", "3..E3", "3..E3^2"]

julia> print(t.charnames)
["1+", "1E3", "1E3^2", ".11.1", ".1.11", "..111", ".1.2", ".2.1", "..21", "..3"]

julia> Int.(t.irrs[1:3, 8:10])      # the split characters on the split classes
3×3 Matrix{Int64}:
  2  -1  -1
 -1  -1   2
 -1   2  -1
```
"""
function charTableImprimitive(r::Int, p::Int, n::Int)
    (p >= 1 && r % p == 0 && n >= 1) ||
        throw(ArgumentError("G(r, p, n) needs p to divide r, and n >= 1"))
    t1 = charTableImprimitive(r, n)
    p == 1 && return t1
    d = r ÷ p
    tuples = partitionTuples(n, r)

    # the classes (c, a, k): the k-th of the a classes into which the c-th
    # class of G(r, 1, n) splits, the colour of its i-th component being i-1
    cols = NTuple{3,Int}[]
    for (c, S) in enumerate(tuples)
        sum((i - 1) * length(S[i]) for i in 1:r) % p == 0 || continue
        a = p
        for i in 1:r, part in S[i]
            a = gcd(a, part, i - 1)
        end
        append!(cols, (c, a, k) for k in 0:a-1)
    end

    # the characters (c, m, j): the j-th of the m into which the restriction
    # of the c-th character splits, c the smallest of its rotations by d
    rows = NTuple{3,Int}[]
    for (c, alpha) in enumerate(tuples)
        rots = [circshift(alpha, -i * d) for i in 1:p]
        alpha == minimum(rots) || continue
        m = p ÷ findfirst(==(alpha), rots)
        append!(rows, (c, m, j) for j in 0:m-1)
    end

    # the twisted values e^l(S) chi^alpha'(S') of the formula, for each e
    # dividing p and each split class (c, a) with e | a, as columns of the
    # table of G(r/e, 1, n/e), and the positions of its characters
    twisted = Dict{Tuple{Int,Int}, Vector{Cyc{Int}}}()
    position = Dict{Int, Dict{Vector{Vector{Int}}, Int}}()
    ms = Set(m for (_, m, _) in rows)
    for e in 2:p
        any(m -> m % e == 0, ms) || continue
        cs = unique(c for (c, a, _) in cols if a % e == 0)
        isempty(cs) && continue
        re = r ÷ e
        classes = [[tuples[c][1 + i * e] .÷ e for i in 0:re-1] for c in cs]
        X = wreathColumns(charTableCyclic(re).irrs, n ÷ e, classes)
        for (i, c) in enumerate(cs)
            twisted[(e, c)] = e^sum(length, tuples[c]) * X[:, i]
        end
        position[e] = Dict(beta => i for (i, beta) in enumerate(partitionTuples(n ÷ e, re)))
    end

    function value((c, m, j), (c1, a, k))
        x = t1.irrs[c, c1]
        m == 1 && return x
        for l in 1:m-1
            e = m ÷ gcd(l, m)
            a % e == 0 || continue
            tau = twisted[(e, c1)][position[e][tuples[c][1:r÷e]]]
            x += E(m)^((j + k) * l) * tau
        end
        return Cyc{Int}(x / m)
    end
    irrs = [value(row, col) for row in rows, col in cols]

    # the group, on the points (b-1) r + j + 1 for E(r)^j e_b, as G(r, 1, n)
    point(b, j) = (b - 1) * r + mod(j, r) + 1
    diagonal(b, s) = Perm([x in point(b, 0):b*r ? point(b, x - 1 + s) : x for x in 1:r*n])
    blocks(c) = Perm(r * n, [[point(b, j) for b in c] for j in 0:r-1])
    t = diagonal(1, 1)
    gens = [t^p]
    n >= 2 && append!(gens, [t * diagonal(2, -1), blocks([1, 2]), blocks(collect(1:n))])

    reps = [t1.reps[c]^(t^k) for (c, _, k) in cols]
    lens = [t1.lens[c] ÷ a for (c, a, _) in cols]
    ords = [t1.ords[c] for (c, _, _) in cols]
    cnames = [a == 1 ? t1.classnames[c] : t1.classnames[c] * rootName(a, k) for (c, a, k) in cols]
    xnames = [m == 1 ? t1.charnames[c] : tupleLabel(tuples[c][1:r÷m]) * rootName(m, j) for (c, m, j) in rows]
    return CharTable(PermGp(gens, Perm(r * n)), reps, lens, ords, irrs, cnames, xnames)
end

end # module charsym
