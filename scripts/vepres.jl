#############################################################################
##
#A  vepres.jl                                                         OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Presentation files of Linton's vector enumerator (VE, the program `me`),
#C  read into the relators and module relators of `vector_enum`.
##
#D  This package is developed, documented and tested with Claude Code.
##
##  A presentation file is
##
##      characteristic . generators . generators not known to be
##      invertible . generators not known to be involutions .
##      submodule generators . relations .
##
##  and anything after the last `.` is a comment (S. A. Linton, Vector
##  Enumeration, Version 3, the manual `docs/nme.txi` in GAP3's pkg/ve).
##
##  - Each generator is an involution unless it is listed as not
##    invertible (nothing is assumed) or as not an involution (an extra
##    generator `x^-1` is added, with x x^-1 = x^-1 x = 1, so that all
##    words are positive); `*` lists all generators.
##  - The relations are group relators w (meaning w = 1, invertible
##    generators only), then, after `:`, elements a (a = 1) or equations
##    a = b of the free algebra, with `+`, `-`, `*`, integers (and
##    fractions in characteristic 0), and group words with `~` (inverse),
##    powers (`(AB)3`), `^` (conjugate) and `[w1,w2]` (commutator).
##    Weights `<w>` are read and ignored.
##  - Submodule generators of a cyclic module fix x_1, in the form of the
##    relations.  Otherwise `{s}` gives the number s of module generators
##    x_1, ..., x_s, and the submodule generators annihilate: packed,
##    `(a_1, ..., a_s)` for the sum of the x_j a_j; sparse, `[j, a, k, b]`
##    for x_j a + x_k b; universal, `[i-j, a]` (and `[*, a]`, all of
##    them) for each of x_i a, ..., x_j a; or an equation `l = r` of
##    packed or sparse ones.
##
##  Every element is read, by recursive descent, as a `Dict` from positive
##  words to coefficients, in `Zn{p}` for a prime characteristic p and in
##  `Rational{Int}` for characteristic 0 (`Rational{BigInt}` with
##  big = true); generator names by longest match.  Run as
##
##      julia --project scripts/vepres.jl [-A] [--big] file[.pres] ...
##
##  to enumerate the module of each file and print its dimension (`-A`:
##  the generators commute, as the option of `me`; `--big`: characteristic
##  0 in `Rational{BigInt}`, exact without overflow, as `qme` with GMP,
##  where `Rational{Int}` stops with an `OverflowError`), or `include`
##  this file for `readPres`, `parsePres` and `enumeratePres`.
##
##  The examples of VE (s3, s3a, s3b, mond8, poly with -A, fromgap) give
##  the dimensions that `me` gives, and so does data/2s7.pres: 98 over
##  GF(3).
##
module VEPres

using OrbitAl.modn: Zn
using OrbitAl.vecenum: vector_enum, active_cosets

export ModulePresentation, parsePres, readPres, enumeratePres

const Term{C} = Tuple{C, Vector{Int}}

##  a module for an algebra: the characteristic p, the generator names
##  (the generator k is names[k]), the relators of the algebra, each a
##  list of pairs (coefficient, word) that acts as 0, with coefficients of
##  type C, the number ngens of module generators x_1, ..., x_ngens, the
##  modrels, sums of terms (j, coefficient, word) for x_j.word, and invr,
##  the inverse of each generator (0 if not invertible)
struct ModulePresentation{C}
    p::Int
    names::Vector{String}
    relators::Vector{Vector{Term{C}}}
    ngens::Int
    modrels::Vector{Vector{Tuple{Int, C, Vector{Int}}}}
    invr::Vector{Int}
end

function Base.show(io::IO, P::ModulePresentation)
    print(io, "ModulePresentation(p = $(P.p), ", join(P.names, ","),
          "; $(length(P.relators)) relators, ", P.ngens == 1 ? "" :
          "$(P.ngens) module generators, ",
          "$(length(P.modrels)) module relators)")
end

#############################################################################
##
##  The scanner.
##

##  the generator names of the generators section: single capital
##  letters, and runs of lower-case letters, separated by spaces, ',' or ';'
function generatorNames(s)
    rest = replace(s, r"\p{Lu}|\p{Ll}+|[\s,;]" => "")
    errChar() = ArgumentError("unexpected '$(first(rest))' in generators")
    isempty(rest) || throw(errChar())
    names = [String(m.match) for m in eachmatch(r"\p{Lu}|\p{Ll}+", s)]
    errTwice() = ArgumentError("a generator name occurs twice")
    allunique(names) || throw(errTwice())
    return names
end

##  the tokens of s: (:num, n) for a number (an Int, or a BigInt if it is
##  too large), (:gen, k) for the generator
##  names[k], by longest match (the names longest first in the pattern),
##  and (:sym, c) for any other character; a letter that starts no name is
##  an error
function tokens(s, names)
    order = sort(eachindex(names); by = k -> length(names[k]), rev = true)
    gens = isempty(names) ? "(?!)" :
        join(("\\Q" * names[k] * "\\E" for k in order), "|")
    index = Dict(name => k for (k, name) in enumerate(names))
    toks = Tuple{Symbol, Any}[]
    for m in eachmatch(Regex("(\\d+)|($gens)|(\\S)"), s)
        num, gen, sym = m.captures
        if !isnothing(num)
            push!(toks, (:num, something(tryparse(Int, num),
                                         parse(BigInt, num))))
        elseif !isnothing(gen)
            push!(toks, (:gen, index[gen]))
        elseif isletter(first(sym))
            throw(ArgumentError("unknown generator at '$(s[m.offset:end])'"))
        else
            push!(toks, (:sym, first(sym)))
        end
    end
    return toks
end

#############################################################################
##
##  The parser: elements as Dicts from words to coefficients.
##

mutable struct Parser{C}
    toks::Vector{Tuple{Symbol, Any}}
    pos::Int
    inv::Vector{Int}        # the inverse of each generator, 0 if unknown
end

peek(P::Parser) = P.pos <= length(P.toks) ? P.toks[P.pos] : (:end, nothing)
atEnd(P::Parser) = peek(P)[1] == :end
issym(P::Parser, c) = peek(P) == (:sym, c)

function next!(P::Parser)
    atEnd(P) && throw(ArgumentError("unexpected end of a section"))
    P.pos += 1
    return P.toks[P.pos-1]
end

##  the next token, consumed and its symbol returned if it is one of the
##  symbols cs; otherwise nothing
function accept!(P::Parser, cs...)
    t = peek(P)
    t[1] == :sym && t[2] in cs || return nothing
    P.pos += 1
    return t[2]
end

##  whether the next token is one of the symbols cs, which is then consumed
skip!(P::Parser, cs...) = !isnothing(accept!(P, cs...))

function expect!(P::Parser, c)
    skip!(P, c) || throw(ArgumentError("expected '$c', found $(peek(P))"))
end

invertible(P::Parser, w) = all(s -> P.inv[s] > 0, w)

const Elt{C} = Dict{Vector{Int}, C}

scalar(::Type{C}, c) where C = Elt{C}(Int[] => C(c))
function add(x::Elt{C}, y::Elt{C}, s = one(C)) where C
    z = copy(x)
    for (w, c) in y
        z[w] = get(z, w, zero(C)) + s * c
    end
    return filter!(t -> !iszero(t.second), z)
end
function mul(x::Elt{C}, y::Elt{C}) where C
    z = Elt{C}()
    for (v, c) in x, (w, d) in y
        u = [v; w]
        z[u] = get(z, u, zero(C)) + c * d
    end
    return filter!(t -> !iszero(t.second), z)
end
power(x::Elt{C}, n) where C =
    foldl((y, _) -> mul(y, x), 1:n; init = scalar(C, 1))

##  the inverse of a single term c w, letter by letter
function inverse(P::Parser{C}, x::Elt{C}) where C
    errTerm() = ArgumentError("only a single term can be inverted")
    length(x) == 1 || throw(errTerm())
    (w, c), = x
    errInv() = ArgumentError("a generator not known to be invertible")
    invertible(P, w) || throw(errInv())
    return Elt{C}(reverse(P.inv[w]) => inv(c))
end

##  sum := ['+'|'-'] product {('+'|'-') product}
function parseSum(P::Parser{C}) where C
    signOf(op) = op == '-' ? -one(C) : one(C)
    s = signOf(accept!(P, '+', '-'))
    x = add(Elt{C}(), parseProduct(P), s)
    while (op = accept!(P, '+', '-')) !== nothing
        x = add(x, parseProduct(P), signOf(op))
    end
    return x
end

##  product := factor {['*'] factor}
function parseProduct(P::Parser{C}) where C
    x = parseFactor(P)
    while true
        skip!(P, '*')
        t = peek(P)
        t[1] in (:gen, :num) || issym(P, '(') || issym(P, '[') || return x
        x = mul(x, parseFactor(P))
    end
end

##  factor := atom {'~' | number | '^' atom}, a number after an atom
##  being a power
function parseFactor(P::Parser{C}) where C
    x = parseAtom(P)
    while true
        if skip!(P, '~')
            x = inverse(P, x)
        elseif peek(P)[1] == :num
            x = power(x, next!(P)[2])
        elseif skip!(P, '^')
            y = parseAtom(P)
            x = mul(mul(inverse(P, y), x), y)
        else
            return x
        end
    end
end

##  atom := generator | number ['/' number] | '(' sum ')'
##        | '[' sum ',' sum ']'
function parseAtom(P::Parser{C}) where C
    t = next!(P)
    if t[1] == :gen
        return Elt{C}([t[2]] => one(C))
    elseif t[1] == :num
        skip!(P, '/') || return scalar(C, t[2])
        d = next!(P)
        d[1] == :num || throw(ArgumentError("expected a denominator"))
        return Elt{C}(Int[] => C(t[2]) / C(d[2]))
    elseif t == (:sym, '(')
        x = parseSum(P)
        expect!(P, ')')
        return x
    elseif t == (:sym, '[')
        x = parseSum(P)
        expect!(P, ',')
        y = parseSum(P)
        expect!(P, ']')
        return mul(mul(inverse(P, x), inverse(P, y)), mul(x, y))
    end
    throw(ArgumentError("unexpected $t"))
end

##  an optional weight <w> or <w1,w2>, which is ignored
function skipWeight!(P::Parser)
    skip!(P, '<') || return
    while !skip!(P, '>')
        next!(P)                   # an error at the end: an unclosed weight
    end
end

##  a list of items (read by item), separated by ',' or ';', up to the
##  symbol stop or the end of the section: an equation l = r gives l - r,
##  and a single item x gives x - 1 (x = 1), or x itself if not minus1
function parseList(P::Parser{C}, stop = nothing;
                   item = parseSum, minus1 = true) where C
    out = Elt{C}[]
    while !(atEnd(P) || issym(P, stop))
        skip!(P, ',', ';') && continue
        x = item(P)
        if skip!(P, '=')
            x = add(x, item(P), -one(C))
        elseif minus1
            x = add(x, scalar(C, 1), -one(C))
        end
        skipWeight!(P)
        isempty(x) || push!(out, x)
    end
    return out
end

##  the part "group relators : algebra relations" of a section
function parseRelations(P::Parser{C}) where C
    group = parseList(P, ':')
    for x in group      # w - 1, with w a group word
        errWord() = ArgumentError("not a group relator: $x")
        length(x) <= 2 && haskey(x, Int[]) || throw(errWord())
        errInv() = ArgumentError("group relators need invertible generators")
        all(w -> invertible(P, w), keys(x)) || throw(errInv())
    end
    skip!(P, ':') || return group
    return [group; parseList(P)]
end

##  the number of module generators, and the submodule generators as
##  vectors of elements, one per module generator: in the simple form they
##  fix x_1 (x - 1), in the form {s} they annihilate
function parseSubmodule(P::Parser{C}) where C
    skip!(P, '{') || return 1, [[x] for x in parseRelations(P)]
    t = next!(P)
    expect!(P, '}')
    err() = ArgumentError("a number of module generators, not $t")
    t[1] == :num && t[2] >= 1 || throw(err())
    n = t[2]
    out = Vector{Elt{C}}[]
    while !atEnd(P)
        skip!(P, ',', ';') && continue
        xs = parseEntry(P, n)
        if skip!(P, '=')
            ys = parseEntry(P, n)
            errEq() = ArgumentError("an equation of universal generators")
            length(xs) == length(ys) == 1 || throw(errEq())
            xs = [add.(only(xs), only(ys), -one(C))]
        end
        skipWeight!(P)
        append!(out, filter(x -> !all(isempty, x), xs))
    end
    return n, out
end

##  a module generator number in 1:n
function moduleGenerator!(P::Parser, n)
    t = next!(P)
    err() = ArgumentError("a module generator in 1:$n, not $t")
    t[1] == :num && 1 <= t[2] <= n || throw(err())
    return t[2]
end

##  an entry of the form {n}, a list of vectors: one for (x_1, ..., x_n)
##  and [j, x, k, y, ...], n for [*, x], and j-i+1 for [i-j, x]
function parseEntry(P::Parser{C}, n) where C
    function vector(pairs)
        v = [Elt{C}() for _ in 1:n]
        for (j, x) in pairs
            v[j] = add(v[j], x)
        end
        return v
    end
    if skip!(P, '(')
        xs = [parseSum(P)]
        while skip!(P, ',')
            push!(xs, parseSum(P))
        end
        expect!(P, ')')
        errLen() = ArgumentError("$(length(xs)) entries for $n generators")
        length(xs) == n || throw(errLen())
        return [xs]
    end
    expect!(P, '[')
    if skip!(P, '*')
        range = 1:n
    else
        a = moduleGenerator!(P, n)
        range = skip!(P, '-') ? (a:moduleGenerator!(P, n)) : nothing
    end
    expect!(P, ',')
    x = parseSum(P)
    if !isnothing(range)                   # universal
        expect!(P, ']')
        return [vector([(j, x)]) for j in range]
    end
    pairs = [(a, x)]
    while skip!(P, ',')
        j = moduleGenerator!(P, n)
        expect!(P, ',')
        push!(pairs, (j, parseSum(P)))
    end
    expect!(P, ']')
    return [vector(pairs)]
end

##  the terms of x, sorted, for vector_enum
terms(x::Elt{C}) where C = sort!([(c, w) for (w, c) in x]; by = last)

##  the ModulePresentation in the text of a presentation file; with
##  commute = true (the option -A of `me`) the generators commute, with
##  big = true characteristic 0 is in Rational{BigInt}
function parsePres(text::AbstractString; commute = false, big = false)
    parts = split(text, '.'; limit = 7)
    errParts() = ArgumentError("a presentation has six parts ending in '.'")
    length(parts) >= 6 || throw(errParts())
    p = parse(Int, strip(parts[1]))
    C = p != 0 ? Zn{p} : big ? Rational{BigInt} : Rational{Int}
    names = generatorNames(parts[2])
    n = length(names)
    function listed(s)
        strip(s) == "*" && return collect(1:n)
        toks = tokens(s, names)
        err() = ArgumentError("not a list of generators: $(strip(s))")
        all(t -> t[1] == :gen || t[2] in (',', ';'), toks) || throw(err())
        return [t[2] for t in toks if t[1] == :gen]
    end
    noinv, noinvol = listed(parts[3]), listed(parts[4])
    errBoth() = ArgumentError("a generator not invertible and no involution")
    isempty(intersect(noinv, noinvol)) || throw(errBoth())
    inv = [s in noinv ? 0 : s for s in 1:n]
    rels = Vector{Term{C}}[]
    for s in 1:n
        s in noinv && continue
        if s in noinvol
            push!(names, names[s] * "^-1")
            inv[s] = length(names)
            push!(inv, s)
            push!(rels, [(-one(C), Int[]), (one(C), [s, inv[s]])],
                  [(-one(C), Int[]), (one(C), [inv[s], s])])
        else
            push!(rels, [(-one(C), Int[]), (one(C), [s, s])])
        end
    end
    if commute
        for s in 1:n, t in s+1:n
            push!(rels, [(one(C), [s, t]), (-one(C), [t, s])])
        end
    end
    parser(s) = Parser{C}(tokens(s, names), 1, inv)
    m, sub = parseSubmodule(parser(parts[5]))
    append!(rels, terms.(parseRelations(parser(parts[6]))))
    mrels = [[(j, c, w) for j in 1:m for (c, w) in terms(x[j])]
             for x in sub]
    return ModulePresentation{C}(p, names, unique!(rels), m, mrels, inv)
end

##  the ModulePresentation in the file filename (with .pres added to a
##  name without it)
function readPres(filename::AbstractString; commute = false, big = false)
    endswith(filename, ".pres") || (filename *= ".pres")
    return parsePres(read(filename, String); commute, big)
end

##  the vector enumeration of the module presented by P, with the relation
##  variants of the group relators (invr)
enumeratePres(P::ModulePresentation{C}; defs = Vector{Int}[]) where C =
    vector_enum((gens = collect(eachindex(P.names)),), one(C), Int[], C[];
                defs, relators = P.relators, modrels = P.modrels,
                invr = P.invr, ngens = P.ngens)

end # module VEPres

using .VEPres
using OrbitAl.vecenum: active_cosets

##  the dimension of the module of each file on the command line; an
##  overflow of Rational{Int} suggests --big
function main(args)
    options = ["-A", "--big"]
    commute, big = "-A" in args, "--big" in args
    bad = filter(a -> startswith(a, "-") && !(a in options), args)
    errOpt() = ArgumentError("unknown option $(first(bad)); " *
                             "options are -A and --big")
    isempty(bad) || throw(errOpt())
    overflow(e) = e isa OverflowError || e isa InexactError
    for file in filter(a -> !(a in options), args)
        P = try
            readPres(file; commute, big)
        catch e
            e isa ArgumentError || overflow(e) || rethrow()
            println(file, ": ", overflow(e) ? "overflow, try --big" : e.msg)
            continue
        end
        V = nothing
        t = @elapsed try
            V = enumeratePres(P)
        catch e
            overflow(e) || rethrow()
        end
        if isnothing(V)
            println(file, ": overflow, try --big")
            continue
        end
        pending = isempty(V.pending) ? "" :
            ", $(length(V.pending)) relations pending"
        println(file, ": ", P)
        println("  ", length(active_cosets(V)), " dimensions", pending,
                ", ", round(t; digits = 2), " s")
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
