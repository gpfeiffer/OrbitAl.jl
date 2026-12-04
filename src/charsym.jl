#############################################################################
##
#A  charsym.jl                                                        OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Character tables of symmetric groups and wreath products G wr S_n, by the
##  Murnaghan-Nakayama formula
##
##  The classes and the irreducible characters of S_n are both labelled by
##  the partitions of n.  For a class pi = (k, rho) with largest part k,
##
##      chi^alpha(pi) = sum (-1)^l(R) chi^(alpha - R)(rho),
##
##  the sum over the rim hooks R of length k of alpha, l(R) the leg length.
##
##  Hooks are found on beta sets: alpha = (a_1, ..., a_l) has the beta set
##  {a_i + l - i}, beads on an abacus.  A k-hook is a bead b with b - k free;
##  removing it moves the bead to b - k, and the leg length is the number of
##  beads passed.
##
##  The whole table needs no recursion on values: the column of pi in the
##  table of S_n is a signed sum of entries of the column of rho in the table
##  of S_(n-k), as recorded in the list of k-hooks of the partitions of
##  m = |pi| (which partitions alpha - R, with which signs), each list made
##  when a column first needs it.  The columns are built as the partitions
##  are, by adding a largest part, each column only once, and only those
##  needed (for A_n, the even classes).
##
##  The table of A_n follows (Frobenius): a class of A_n is a class of S_n
##  of even permutations, and it splits in two exactly when its parts are
##  distinct and odd.  For alpha not self-conjugate, chi^alpha and
##  chi^alpha' restrict to the same irreducible character.  For alpha = alpha'
##  the restriction is chi^alpha+ + chi^alpha-, each half of chi^alpha, except
##  on the two classes whose parts are the diagonal hook lengths h of alpha,
##  where they take the values (e +- sqrt(e prod h))/2, e = chi^alpha(h),
##  or, with the ATLAS irrationality b_N = (-1 + sqrt(e N))/2 for N = prod h,
##  -e b_N on the class with the same sign and e (1 + b_N) on the other.
##
##  The wreath product G wr S_n of a group G with r classes (Case B there),
##  and so the complex reflection group G(r, 1, n) = C_r wr S_n: classes and
##  characters are labelled by the r-tuples of partitions of n, and a value
##  chi^alpha(pi) is, for a part k of pi^t, the sum over s of phi_s(g_t) times
##  the Murnaghan-Nakayama sum over the k-hooks of alpha^s; column by column
##  as for S_n.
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
using ..syt: partitions, partitionTuples

"""
    betaSet(alpha)

The beta set of the partition `alpha = [a_1, ..., a_l]`: the numbers
``a_i + l - i``, in increasing order.  Its elements are the positions of
beads on an abacus; removing a rim hook of length ``k`` moves a bead down
``k`` places to a free one.

# Examples
```jldoctest
julia> using OrbitAl.charsym

julia> betaSet([4, 2, 1])
3-element Vector{Int64}:
 1
 3
 6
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
    k = pi[i]
    val = 0
    for b in beta
        b >= k && !insorted(b - k, beta) || continue
        passed = count(c -> b - k < c < b, beta)
        val += (-1)^passed * mn(sort!(replace(beta, b => b - k)), pi, i + 1)
    end
    return val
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
                beta = betaSet(alpha)
                hks = Tuple{Int,Int}[]
                for b in beta
                    b >= k && !insorted(b - k, beta) || continue
                    sign = isodd(count(c -> b - k < c < b, beta)) ? -1 : 1
                    gamma = sort!(replace(beta, b => b - k))
                    push!(hks, (sign, pos[partitionOfBeta(gamma)]))
                end
                hks
            end
        end
    end

    # the column of the class pi, from that of pi without its largest part
    cols = Dict{Vector{Int}, Vector{Int}}(Int[] => [1])
    function column(pi)
        get(cols, pi, nothing) !== nothing && return cols[pi]
        t = column(pi[2:end])
        col = [sum((s * t[j] for (s, j) in hks); init = 0) for hks in kHooks(sum(pi), pi[1])]
        return cols[pi] = col
    end

    return reduce(hcat, [column(pi) for pi in classes])
end

##  the length n!/z_pi of the class of cycle type pi in S_n, as a BigInt;
##  the lengths of a list of classes as Ints if n! is one (n <= 20)
classLength(n, pi) = factorial(big(n)) ÷ prod(k^count(==(k), pi) * factorial(big(count(==(k), pi))) for k in unique(pi))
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
    r = length(ps)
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
                for s in 1:r
                    beta = betaSet(alpha[s])
                    for b in beta
                        b >= k && !insorted(b - k, beta) || continue
                        sign = isodd(count(c -> b - k < c < b, beta)) ? -1 : 1
                        gamma = copy(alpha)
                        gamma[s] = partitionOfBeta(sort!(replace(beta, b => b - k)))
                        push!(hks, (s, sign, pos[gamma]))
                    end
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
    cent(pi) = prod((prod(big(k) * (NG ÷ t.lens[i]) for k in pi[i]; init = big(1)) *
                     prod(factorial(big(count(==(k), pi[i]))) for k in unique(pi[i]); init = big(1))
                     for i in 1:r); init = big(1))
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
    function blocks(c)                     # the cycle c of blocks
        img = collect(1:m*n)
        for (j, b) in enumerate(c), x in 1:m
            img[point(b, x)] = point(c[mod1(j + 1, length(c))], x)
        end
        return Perm(img)
    end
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
[`charTableWreathSymmetric`](@ref) from [`charTableCyclic(r)`](@ref charTableCyclic), as in CHEVIE's `CharTable(ComplexReflectionGroup(r, 1, n))`:
the same classes and characters, in the same order and with the same
names, and the same values (checked for ``r ≤ 6``, ``n ≤ 6``, up to 400
classes; for ``n = 1``, CHEVIE names the classes of the cyclic group
differently).  The reflection character is `[n-1].[1]..`.  The ``i``-th component of a class collects the cycles with cycle
product ``E(r)^{i-1}``.  The group acts on the ``r n`` points ``(b-1)r + j +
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

end # module charsym
