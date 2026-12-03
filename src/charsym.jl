#############################################################################
##
#A  charsym.jl                                                        OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Character tables of symmetric groups, by the Murnaghan-Nakayama formula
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
##  of S_(n-k), as recorded once and for all in the scheme of hooks (which
##  partitions alpha - R, with which signs).  The columns are built as the
##  partitions are, by adding a largest part, each column only once.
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
##  Reference: G. Pfeiffer, Character tables of Weyl groups in GAP, Bayreuth.
##  Math. Schr. 47 (1994) 165-222: the functions `chi3`, `InductionScheme`
##  and `IrrS` there.
##
module charsym

export betaSet, charValue, charTableSymmetric, charTableAlternating

using ..permutation: Perm
using ..permgroup: PermGp
using ..cyclotomics: Cyc, EB
using ..chartab: CharTable
using ..syt: partitions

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

##  the rim hooks of the partition with beta set beta, in increasing order:
##  for each hook, its length k, the beta set after moving the bead b to b - k,
##  and the sign (-1)^leg, the parity of the beads passed
function rimHooks(beta)
    hooks = Tuple{Int, Vector{Int}, Int}[]
    for b in beta
        sign = 1
        for j in 1:b
            if insorted(b - j, beta)
                sign = -sign
            else
                push!(hooks, (j, sort!(replace(beta, b => b - j)), sign))
            end
        end
    end
    return hooks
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

"""
    charTableSymmetric(n)

The character table of the symmetric group ``S_n``, by the
Murnaghan-Nakayama formula, column by column: the column of a class with
largest part ``k`` and the rest ``ρ`` is a signed sum of entries of the
column of ``ρ`` in the table of ``S_{n-k}``, recorded once in a scheme of the
rim hooks of all partitions of ``m ≤ n``.  The columns are built as the
partitions are, by adding a largest part, and each is computed once.

The classes are in the lexicographic order of
[`partitions(n)`](@ref OrbitAl.syt.partitions), the identity ``1^n`` first,
as in GAP's `CharacterTable("Symmetric", n)`; the characters in the reverse
order, the trivial character ``[n]`` first, so that both start as in
[`charTable`](@ref OrbitAl.chartab.charTable).  (GAP has the characters in
the order of the classes, the sign first.)  Classes and characters are labelled
by their partitions.  The group is given by generators only; the class
lengths are ``n!/z_π``, so ``n ≤ 20``.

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
    parts = [partitions(m) for m in 0:n]   # parts[m+1]: partitions of m
    index = [Dict(p => i for (i, p) in enumerate(ps)) for ps in parts]

    # scheme[m+1][a][k]: the (sign, position) of the partitions of m - k left
    # by removing a rim hook of length k from the a-th partition of m
    scheme = [[begin
                   hks = [Tuple{Int,Int}[] for _ in 1:m]
                   for (k, gamma, sign) in rimHooks(betaSet(alpha))
                       push!(hks[k], (sign, index[m-k+1][partitionOfBeta(gamma)]))
                   end
                   hks
               end
               for alpha in parts[m+1]]
              for m in 0:n]

    # the column of the class pi, from that of pi without its largest part
    cols = Dict{Vector{Int}, Vector{Int}}(Int[] => [1])
    function column(pi)
        get(cols, pi, nothing) !== nothing && return cols[pi]
        k, m = pi[1], sum(pi)
        t = column(pi[2:end])
        col = [sum((s * t[j] for (s, j) in hks[k]); init = 0) for hks in scheme[m+1]]
        return cols[pi] = col
    end

    classes = parts[n+1]
    M = reduce(hcat, [column(pi) for pi in classes])
    chars = reverse(classes)
    irrs = Cyc{Int}.(M[end:-1:1, :])

    one = Perm(n)
    gens = n == 1 ? [one] : [Perm(n, [[1, 2]]), Perm(n, [collect(1:n)])]
    z(pi) = prod(k^count(==(k), pi) * factorial(big(count(==(k), pi))) for k in unique(pi))
    lens = [Int(factorial(big(n)) ÷ z(pi)) for pi in classes]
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
      11111  221  311              5+              5-
5         1    1    1               1               1
41        4    0    1              -1              -1
32        5    1   -1               0               0
311+      3   -1    0    -E(5)-E(5)^4  -E(5)^2-E(5)^3
311-      3   -1    0  -E(5)^2-E(5)^3    -E(5)-E(5)^4
```
"""
function charTableAlternating(n::Int)
    n >= 1 || throw(ArgumentError("charTableAlternating: n must be positive"))
    t = charTableSymmetric(n)
    n == 1 && return t
    X = Int.(t.irrs)
    ps = partitions(n)
    chars = reverse(ps)
    pos = Dict(a => i for (i, a) in enumerate(chars))

    # the columns: (class of S_n, sign), sign 0 for a class that does not split
    cols = Tuple{Int,Int}[]
    for (c, pi) in enumerate(ps)
        iseven(n - length(pi)) || continue
        if allunique(pi) && all(isodd, pi)
            push!(cols, (c, 1), (c, -1))
        else
            push!(cols, (c, 0))
        end
    end

    rows = Vector{Cyc{Int}}[]
    names = String[]
    for (i, alpha) in enumerate(chars)
        beta = conjugatePartition(alpha)
        if beta != alpha
            pos[beta] > i || continue
            push!(rows, [Cyc{Int}(X[i, c]) for (c, _) in cols])
            push!(names, label(alpha))
        else
            h = diagonalHooks(alpha)
            for (r, name) in ((1, "+"), (-1, "-"))
                row = map(cols) do (c, s)
                    if s != 0 && ps[c] == h
                        e, b = X[i, c], EB(prod(h))
                        r == s ? -e * b : e * (1 + b)
                    else
                        Cyc{Int}(X[i, c] ÷ 2)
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
    reps = [s == -1 ? t.reps[c]^tau : t.reps[c] for (c, s) in cols]
    lens = [s == 0 ? t.lens[c] : t.lens[c] ÷ 2 for (c, s) in cols]
    cnames = [s == 0 ? label(ps[c]) : label(ps[c]) * (s == 1 ? "+" : "-") for (c, s) in cols]
    return CharTable(PermGp(gens, one), reps, lens, [t.ords[c] for (c, _) in cols],
                     permutedims(reduce(hcat, rows)), cnames, names)
end

end # module charsym
