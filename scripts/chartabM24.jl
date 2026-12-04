#############################################################################
##
#A  chartabM24.jl                                                     OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Example: the character table of M24 from characters, without elements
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
##  6. reduction: anything of norm 1 is irreducible, up to sign, with its
##     Galois conjugates; then a Z-basis of the lattice spanned by what is
##     left, LLL (`charweyl.lll`), and its vectors of norm 1.
##
##  The two sources need each other.  The restrictions are constant on 7AB,
##  14AB and 15AB, so they cannot split the pairs 45, 231, 990; the induced
##  characters alone span a lattice without vectors of norm 1.  Together, one
##  LLL round finds all 26 irreducibles, for D >= 10^6 (with D = 10^5 only
##  13).  No tensor products are needed.  The inner products are exact over
##  `Cyc{Int}`: the Z-basis is kept as coordinates in an independent subset
##  (rational Gram matrix), and class functions are formed only for the
##  short LLL-reduced vectors, so nothing overflows.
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
using OrbitAl.charweyl: lll

const C = Cyc{Int}
const Q = Rational{BigInt}

##  the column of the table A of A_n holding the class of z
function altColumn(A, z)
    n = degree(z)
    pi = shape(z)
    nm = label(pi)
    j = findfirst(==(nm), A.classnames)
    j === nothing || return j
    # a split class pi+ or pi-: the sign of h with cycleTypePerm(n, pi)^h == z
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
            push!(chars, [iszero(v[j]) ? v[j] : C(cents[j] ÷ m) * v[j] for j in 1:r])
        end
    end
    return chars
end

##  -- the reduction, as in charweyl.jl, over Cyc{Int} --
##  h = (N = |G|, lens = class lengths as Cyc, e = exponent)

##  the scalar product of two virtual characters, as a rational
function ip(h, f, g)
    s = sum(h.lens[k] * f[k] * conj(g[k]) for k in eachindex(f))
    return Q(Rational(s)) / h.N
end

##  psi minus its projections onto the irreducibles
function reduceBy(h, irr, psi)
    for chi in irr
        c = ip(h, psi, chi)
        isinteger(c) || error("reduceBy: not a virtual character")
        iszero(c) || (psi = psi - C(Int(c)) * chi)
    end
    return psi
end

##  add an irreducible (up to sign) and its Galois conjugates, unless known
function addIrr!(h, irr, chi)
    Integer(chi[1]) < 0 && (chi = -chi)
    for k in 1:h.e
        gcd(k, h.e) == 1 || continue
        g = [galois(x, k) for x in chi]
        g in irr || push!(irr, g)
    end
    return irr
end

##  reduce the candidates until no new irreducible appears; drop zeros
function sweep!(h, irr, cands)
    changed = true
    while changed
        changed = false
        for i in eachindex(cands)
            cands[i] = reduceBy(h, irr, cands[i])
            all(iszero, cands[i]) && continue
            if ip(h, cands[i], cands[i]) == 1
                addIrr!(h, irr, cands[i]); changed = true
            end
        end
        filter!(f -> !all(iszero, f), cands)
    end
    return cands
end

##  a Z-basis of the lattice spanned by cands, as coordinates in an
##  independent subset B (each candidate tested by its norm after projection
##  onto the span of B), in echelon form over Z.  Returns B, the coordinates,
##  and the Gram matrix of B.
function zBasis(h, cands)
    B = Vector{C}[]
    Gm = zeros(Q, 0, 0); Gi = zeros(Q, 0, 0)
    for v in cands
        rhs = Q[ip(h, v, b) for b in B]
        vv = ip(h, v, v)
        res = vv - (isempty(B) ? zero(Q) : rhs' * (Gi * rhs))
        iszero(res) && continue
        push!(B, v)
        Gm = [Gm rhs; rhs' vv]
        Gi = inv(Gm)
    end
    d = length(B)
    coords = [Gi * Q[ip(h, v, b) for b in B] for v in cands]
    D = lcm([denominator(c) for v in coords for c in v])
    rows = [BigInt.(D .* v) for v in coords]
    out = Vector{BigInt}[]
    for c in 1:d
        while true
            nz = [v for v in rows if !iszero(v[c])]
            length(nz) <= 1 && break
            p = argmin(v -> abs(v[c]), nz)
            for v in rows
                v === p || iszero(v[c]) || (v .-= div(v[c], p[c]) .* p)
            end
        end
        i = findfirst(v -> !iszero(v[c]), rows)
        i === nothing && continue
        push!(out, rows[i]); deleteat!(rows, i)
    end
    return B, Q[v[j] // D for v in out, j in 1:d], Gm
end

##  the class function with coordinates x in B
combine(B, x) = C.(sum(Cyc{Q}(x[j]) * Cyc{Q}.(B[j]) for j in eachindex(B) if !iszero(x[j])))

##  one lattice step: Z-basis, LLL, and the vectors of norm 1; true if new
##  irreducibles were found
function latticeRound!(h, irr, cands)
    isempty(cands) && return false
    B, M, GB = zBasis(h, cands)
    T = lll(M * GB * permutedims(M))
    X = Q.(T) * M
    red = [combine(B, X[i, :]) for i in axes(X, 1)]
    n0 = length(irr)
    for f in red
        if ip(h, f, f) == 1
            f = reduceBy(h, irr, f)
            ip(h, f, f) == 1 && addIrr!(h, irr, f)
        end
    end
    append!(cands, red)
    sweep!(h, irr, cands)
    return length(irr) > n0
end

##  -- M24 --

"""
    chartabM24(; D = 10^6, verbose = true)

The character table of M24, from the restrictions of the characters of A24
of degree at most `D` and the characters induced from the linear characters
of its cyclic subgroups, as a `CharTable`.
"""
function chartabM24(; D = 10^6, verbose = true)
    say(s, t) = verbose && (println(rpad(s, 44), round(t, digits = 2), " s"); flush(stdout))
    G = SimsGp(permgroups.m24, Perm(24))
    N = size(G)
    t = @elapsed (reps, lens, _) = classReps(G)
    r = length(reps)
    say("$r classes", t)

    t = @elapsed begin
        A = charTableAlternating(24)
        fus = [altColumn(A, z) for z in reps]
        rest = unique([C.(A.irrs[i, fus]) for i in axes(A.irrs, 1) if Integer(A.irrs[i, 1]) <= D])
    end
    say("$(length(rest)) restrictions from A24", t)

    t = @elapsed pw = powerMaps(G, reps)
    say("power maps", t)
    cents = [N ÷ l for l in lens]
    ind = inducedLinear(cents, pw)
    say("$(length(ind)) induced characters", 0.0)

    h = (N = N, lens = C.(lens), e = lcm(order.(reps)))
    irr = Vector{C}[]
    t = @elapsed cands = sweep!(h, irr, vcat(rest, ind))
    say("$(length(irr)) irreducibles of norm 1", t)
    t = @elapsed while length(irr) < r && latticeRound!(h, irr, cands) end
    say("$(length(irr)) irreducibles after LLL", t)
    length(irr) == r || error("chartabM24: only $(length(irr)) irreducibles; try a larger D")

    sort!(irr, by = chi -> Integer(chi[1]))
    X = Matrix{C}(permutedims(hcat(irr...)))
    return CharTable(G, reps, lens, order.(reps), X)
end

##  both orthogonality relations, and the degrees from the ATLAS
function checkM24(t)
    N = sum(t.lens)
    h = (N = N, lens = C.(t.lens))
    r = size(t.irrs, 1)
    rows = [t.irrs[i, :] for i in 1:r]
    @assert all(ip(h, rows[i], rows[j]) == (i == j) for i in 1:r, j in 1:r)
    cols = [t.irrs[:, j] for j in 1:r]
    @assert all(sum(cols[i] .* conj.(cols[j])) == C(i == j ? N ÷ t.lens[i] : 0) for i in 1:r, j in 1:r)
    @assert Integer.(t.irrs[:, 1]) == [1, 23, 45, 45, 231, 231, 252, 253, 483, 770, 770, 990, 990,
        1035, 1035, 1035, 1265, 1771, 2024, 2277, 3312, 3520, 5313, 5544, 5796, 10395]
    return true
end

if abspath(PROGRAM_FILE) == @__FILE__
    t = chartabM24()
    checkM24(t) && println("orthogonality relations and degrees: ok\n")
    display(t)
end
