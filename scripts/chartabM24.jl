#############################################################################
##
#A  chartabM24.jl                                                     OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Example: the character table of M24 from characters, without elements
##
#D  This package is developed, documented and tested with Claude Code.
##
##  M24 has 244823040 elements, too many to list for Dixon-Schneider
##  (`charTable`).  Its table is built here from characters instead, as in
##  `charweyl.jl`, but with irrational values (`Cyc{Int}`):
##
##  1. the classes, by `classReps` on M24 as a `SimsGp` (26 classes);
##  2. the fusion into A24: by cycle type, and for a class that splits in
##     A24 by the sign of the permutation carrying the representative of
##     `charTableAlternating(24)` onto ours;
##  3. the restrictions of the characters of A24 of degree at most `D`;
##  4. the power maps, by cycle type and `conjugator` where two classes
##     share one (7AB, 14AB, 15AB, 21AB, 23AB);
##  5. the characters induced from the linear characters of the cyclic
##     subgroups <z>, one for each class and each character of <z> (253);
##  6. reduction, by `sweep!` and `latticeRound!` of `charweyl.jl`, which
##     take cyclotomic characters: anything of norm 1 is irreducible, up to
##     sign, with its Galois conjugates; then a Z-basis of the lattice
##     spanned by what is left, LLL, and its vectors of norm 1.
##
##  The two sources need each other.  The restrictions are constant on 7AB,
##  14AB and 15AB, so they cannot split the pairs 45, 231, 990; the induced
##  characters alone span a lattice without vectors of norm 1.  Together, one
##  LLL round finds all 26 irreducibles, for D >= 10^6 (with D = 10^5 only
##  13).  No tensor products are needed.  The inner products are exact over
##  `Cyc{Int}`: the Z-basis is kept as coordinates in an independent subset
##  (found by linear Union-Find on the Zumbroich coefficients of the values),
##  and class functions are formed only for the short LLL-reduced vectors,
##  so nothing overflows.
##
##  The result agrees with GAP's `CharacterTable("M24")` up to the order of
##  rows and columns; this script checks both orthogonality relations and
##  the degrees.  Run as
##
##      julia --project scripts/chartabM24.jl
##
##  (a few seconds).  It is a script, not included in the package.
##
using OrbitAl, OrbitAl.simsgroup, OrbitAl.permgroups, OrbitAl.cyclotomics
using OrbitAl.charsym: charTableAlternating, label, cycleTypePerm
using OrbitAl.chartab: CharTable
using OrbitAl.charweyl: ClassHead, scalarProduct, sweep!, latticeRound!

const C = Cyc{Int}

##  the column of the table A of A_n holding the class of z
function altColumn(A, z)
    n = degree(z)
    pi = shape(z)
    nm = label(pi)
    j = findfirst(==(nm), A.classnames)
    j === nothing || return j
    # a split class pi+ or pi-: the sign of h with
    # cycleTypePerm(n, pi)^h == z
    cs = sort(collect(cycles(z)), by = length, rev = true)
    fixed = setdiff(1:n, vcat(cs...))
    append!(cs, [[x] for x in fixed])
    h = Perm(vcat(cs...))
    @assert cycleTypePerm(n, pi)^h == z
    return findfirst(==(nm * (sign(h) == 1 ? "+" : "-")), A.classnames)
end

##  power maps: pw[i][k+1] is the class of reps[i]^k, for k in 0:order-1
function powerMaps(G, reps)
    shapes = shape.(reps)
    function classOf(w)
        js = findall(==(shape(w)), shapes)
        length(js) == 1 && return js[1]
        for j in js
            conjugator(G, reps[j], w) === nothing || return j
        end
        error("powerMaps: no class for ", w)
    end
    return [[classOf(z^k) for k in 0:order(z)-1] for z in reps]
end

##  the characters induced from the linear characters of the cyclic
##  subgroups: at class j, |C(x_j)|/m times the sum of lambda(z^k) over the
##  z^k in class j (and m divides |C(x_j)| if there are any)
function inducedLinear(cents, pw)
    r = length(pw)
    chars = Vector{C}[]
    for i in 1:r
        m = length(pw[i])
        for a in 0:m-1
            v = [zero(C) for _ in 1:r]
            for k in 0:m-1
                v[pw[i][k+1]] += E(m)^(a * k)
            end
            push!(chars,
              [iszero(v[j]) ? v[j] : C(cents[j] ÷ m) * v[j] for j in 1:r])
        end
    end
    return chars
end

#############################################################################
##
##  M24.
##

"""
    chartabM24(; D = 10^6, verbose = true)

The character table of M24, from the restrictions of the characters of A24
of degree at most `D` and the characters induced from the linear characters
of its cyclic subgroups, as a `CharTable`.
"""
function chartabM24(; D = 10^6, verbose = true)
    say(s, t) = verbose &&
      (println(rpad(s, 44), round(t, digits = 2), " s"); flush(stdout))
    G = SimsGp(permgroups.m24, Perm(24))
    N = size(G)
    t = @elapsed (reps, lens, _) = classReps(G)
    r = length(reps)
    say("$r classes", t)

    t = @elapsed begin
        A = charTableAlternating(24)
        fus = [altColumn(A, z) for z in reps]
        rest = unique([C.(A.irrs[i, fus]) for i in axes(A.irrs, 1)
          if Integer(A.irrs[i, 1]) <= D])
    end
    say("$(length(rest)) restrictions from A24", t)

    t = @elapsed pw = powerMaps(G, reps)
    say("power maps", t)
    cents = [N ÷ l for l in lens]
    ind = inducedLinear(cents, pw)
    say("$(length(ind)) induced characters", 0.0)

    h = ClassHead(N, lens, pw)
    irr = Vector{C}[]
    t = @elapsed cands = sweep!(h, irr, vcat(rest, ind))
    say("$(length(irr)) irreducibles of norm 1", t)
    t = @elapsed while length(irr) < r && latticeRound!(h, irr, cands) end
    say("$(length(irr)) irreducibles after LLL", t)
    length(irr) == r ||
      error("chartabM24: only $(length(irr)) irreducibles; try a larger D")

    sort!(irr, by = chi -> Integer(chi[1]))
    X = Matrix{C}(permutedims(hcat(irr...)))
    return CharTable(G, reps, lens, order.(reps), X)
end

##  both orthogonality relations, and the degrees from the ATLAS
function checkM24(t)
    N = sum(t.lens)
    h = ClassHead(N, t.lens, Vector{Int}[])      # no power maps needed
    r = size(t.irrs, 1)
    rows = [t.irrs[i, :] for i in 1:r]
    @assert all(scalarProduct(h, rows[i], rows[j]) == (i == j)
      for i in 1:r, j in 1:r)
    cols = [t.irrs[:, j] for j in 1:r]
    @assert all(sum(cols[i] .* conj.(cols[j])) ==
      C(i == j ? N ÷ t.lens[i] : 0) for i in 1:r, j in 1:r)
    @assert Integer.(t.irrs[:, 1]) == [1, 23, 45, 45, 231, 231, 252, 253,
      483, 770, 770, 990, 990, 1035, 1035, 1035, 1265, 1771, 2024, 2277,
      3312, 3520, 5313, 5544, 5796, 10395]
    return true
end

if abspath(PROGRAM_FILE) == @__FILE__
    t = chartabM24()
    checkM24(t) && println("orthogonality relations and degrees: ok\n")
    display(t)
end
