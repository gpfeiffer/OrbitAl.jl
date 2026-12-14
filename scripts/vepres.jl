#############################################################################
##
#A  vepres.jl                                                         OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Presentation files of Linton's vector enumerator (VE, the program `me`),
#C  read into the relators and module relators of `vector_enum`.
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
##    relations, or annihilate it, in the form `{1}(a), [1,a], [*,a]`.  A
##    module with several generators, `{s}` with s > 1, is an error, as
##    `vector_enum` enumerates cyclic modules only.
##
##  Every element is read, by recursive descent, as a `Dict` from positive
##  words to coefficients, in `Zn{p}` for a prime characteristic p and in
##  `Rational{Int}` for characteristic 0; generator names by longest match.
##  Run as
##
##      julia --project scripts/vepres.jl [-A] file[.pres] ...
##
##  to enumerate the module of each file and print its dimension (`-A`:
##  the generators commute, as the option of `me`), or `include` this file
##  for `readPres`, `parsePres` and `enumeratePres`.
##
##  The examples of VE (s3, s3a, mond8, poly with -A, the cyclic parts of
##  fromgap) give the dimensions that `me` gives, and so does
##  data/2s7.pres: 98 over GF(3).
##
module VEPres

using OrbitAl.modn: Zn
using OrbitAl.vecenum: vector_enum, active_cosets

export ModulePresentation, parsePres, readPres, enumeratePres

const Term{C} = Tuple{C, Vector{Int}}

##  a cyclic module for an algebra: the characteristic p, the generator
##  names (the generator k is names[k]), the relators of the algebra and
##  the modrels, relators at the module generator x_1 only, each a list of
##  pairs (coefficient, word) that acts as 0, with coefficients of type C,
##  and invr, the inverse of each generator (0 if not invertible)
struct ModulePresentation{C}
    p::Int
    names::Vector{String}
    relators::Vector{Vector{Term{C}}}
    modrels::Vector{Vector{Term{C}}}
    invr::Vector{Int}
end

function Base.show(io::IO, P::ModulePresentation)
    print(io, "ModulePresentation(p = $(P.p), ", join(P.names, ","),
          "; $(length(P.relators)) relators, ",
          "$(length(P.modrels)) module relators)")
end

##  -- the scanner --

##  the generator names of the generators section: single capital
##  letters, and runs of lower-case letters
function generatorNames(s)
    names = String[]
    i = firstindex(s)
    while i <= lastindex(s)
        c = s[i]
        if isuppercase(c)
            push!(names, string(c))
            i = nextind(s, i)
        elseif islowercase(c)
            j = i
            while j <= lastindex(s) && islowercase(s[j])
                j = nextind(s, j)
            end
            push!(names, s[i:prevind(s, j)])
            i = j
        elseif isspace(c) || c in ",;"
            i = nextind(s, i)
        else
            throw(ArgumentError("unexpected '$c' in the generators"))
        end
    end
    allunique(names) ||
        throw(ArgumentError("a generator name occurs twice"))
    return names
end

##  the tokens of s: (:gen, k) for the generator k, by longest match,
##  (:num, n) for a number, and (:sym, c) for any other character
function tokens(s, names)
    toks = Tuple{Symbol, Any}[]
    i = firstindex(s)
    while i <= lastindex(s)
        c = s[i]
        if isspace(c)
            i = nextind(s, i)
        elseif isdigit(c)
            j = i
            while j <= lastindex(s) && isdigit(s[j])
                j = nextind(s, j)
            end
            push!(toks, (:num, parse(Int, s[i:prevind(s, j)])))
            i = j
        elseif isletter(c)
            k = findmax(k -> startswith(SubString(s, i), names[k]) ?
                             length(names[k]) : 0, eachindex(names))
            k[1] == 0 &&
                throw(ArgumentError("unknown generator at '$(s[i:end])'"))
            push!(toks, (:gen, k[2]))
            i = nextind(s, i, k[1])
        else
            push!(toks, (:sym, c))
            i = nextind(s, i)
        end
    end
    return toks
end

##  -- the parser: elements as Dicts from words to coefficients --

mutable struct Parser{C}
    toks::Vector{Tuple{Symbol, Any}}
    pos::Int
    inv::Vector{Int}        # the inverse of each generator, 0 if unknown
end

peek(P::Parser) = P.pos <= length(P.toks) ? P.toks[P.pos] : (:end, nothing)
issym(P::Parser, c) = peek(P) == (:sym, c)
function next!(P::Parser)
    P.pos += 1
    return P.toks[P.pos-1]
end
function expect!(P::Parser, c)
    issym(P, c) || throw(ArgumentError("expected '$c', found $(peek(P))"))
    next!(P)
end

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
power(x::Elt{C}, n) where C = foldl(mul, fill(x, n); init = scalar(C, 1))

##  the inverse of a single term c w, letter by letter
function inverse(P::Parser{C}, x::Elt{C}) where C
    length(x) == 1 ||
        throw(ArgumentError("only a single term can be inverted"))
    (w, c), = x
    all(s -> P.inv[s] > 0, w) ||
        throw(ArgumentError("a generator not known to be invertible"))
    return Elt{C}(reverse(P.inv[w]) => inv(c))
end

##  sum := ['+'|'-'] product {('+'|'-') product}
function parseSum(P::Parser{C}) where C
    s = issym(P, '-') ? -one(C) : one(C)
    (issym(P, '-') || issym(P, '+')) && next!(P)
    x = add(Elt{C}(), parseProduct(P), s)
    while issym(P, '+') || issym(P, '-')
        s = next!(P)[2] == '+' ? one(C) : -one(C)
        x = add(x, parseProduct(P), s)
    end
    return x
end

##  product := factor {['*'] factor}
function parseProduct(P::Parser{C}) where C
    x = parseFactor(P)
    while true
        issym(P, '*') && next!(P)
        t = peek(P)
        t[1] in (:gen, :num) || t in ((:sym, '('), (:sym, '[')) || break
        x = mul(x, parseFactor(P))
    end
    return x
end

##  factor := atom {'~' | number | '^' atom}, a number after an atom
##  being a power
function parseFactor(P::Parser{C}) where C
    x = parseAtom(P)
    while true
        t = peek(P)
        if t == (:sym, '~')
            next!(P)
            x = inverse(P, x)
        elseif t[1] == :num
            x = power(x, next!(P)[2])
        elseif t == (:sym, '^')
            next!(P)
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
    t[1] == :gen && return Elt{C}([t[2]] => one(C))
    if t[1] == :num
        issym(P, '/') || return scalar(C, t[2])
        next!(P)
        d = next!(P)
        d[1] == :num || throw(ArgumentError("expected a denominator"))
        return Elt{C}(Int[] => C(t[2]) / C(d[2]))
    end
    if t == (:sym, '(')
        x = parseSum(P)
        expect!(P, ')')
        return x
    end
    if t == (:sym, '[')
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
    issym(P, '<') || return
    while !issym(P, '>')
        peek(P)[1] == :end && throw(ArgumentError("unclosed weight"))
        next!(P)
    end
    next!(P)
end

##  a list of elements or equations, separated by ',' or ';', up to `stop`:
##  an element x gives x - 1 (x = 1), an equation l = r gives l - r
function parseList(P::Parser{C}, stop; minus1 = true) where C
    out = Elt{C}[]
    while !(peek(P)[1] == :end || issym(P, stop))
        if issym(P, ',') || issym(P, ';')
            next!(P)
            continue
        end
        x = parseSum(P)
        if issym(P, '=')
            next!(P)
            x = add(x, parseSum(P), -one(C))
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
        length(x) <= 2 && haskey(x, Int[]) ||
            throw(ArgumentError("not a group relator: $x"))
        all(w -> all(s -> P.inv[s] > 0, w), keys(x)) ||
            throw(ArgumentError(
                "a group relator needs invertible generators"))
    end
    issym(P, ':') || return group
    next!(P)
    return [group; parseList(P, :none)]
end

##  the submodule generators of a cyclic module, as relators at x_1: in the
##  simple form they fix x_1 (x - 1), in the form {1} they annihilate it
function parseSubmodule(P::Parser{C}) where C
    issym(P, '{') || return parseRelations(P)
    next!(P)
    s = next!(P)
    expect!(P, '}')
    s == (:num, 1) || throw(ArgumentError(
        "only cyclic modules: {1}, not {$(s[2])} module generators"))
    out = Elt{C}[]
    while peek(P)[1] != :end
        if issym(P, ',') || issym(P, ';')
            next!(P)
            continue
        end
        x = parseEntry(P)
        if issym(P, '=')
            next!(P)
            x = add(x, parseEntry(P), -one(C))
        end
        isempty(x) || push!(out, x)
    end
    return out
end

##  an entry of the form {1}: (x), [1, x], [1-1, x] or [*, x]
function parseEntry(P::Parser)
    if issym(P, '(')
        next!(P)
        x = parseSum(P)
        expect!(P, ')')
        return x
    end
    expect!(P, '[')
    if issym(P, '*')
        next!(P)
    else
        a = next!(P)
        b = a
        if issym(P, '-')
            next!(P)
            b = next!(P)
        end
        a == b == (:num, 1) ||
            throw(ArgumentError("module generators $a to $b"))
    end
    expect!(P, ',')
    x = parseSum(P)
    expect!(P, ']')
    return x
end

##  the terms of x, sorted, for vector_enum
terms(x::Elt{C}) where C = sort!([(c, w) for (w, c) in x]; by = last)

##  the ModulePresentation in the text of a presentation file; with
##  commute = true (the option -A of `me`) the generators commute
function parsePres(text::AbstractString; commute = false)
    parts = split(text, '.'; limit = 7)
    length(parts) >= 6 ||
        throw(ArgumentError("a presentation has six parts ending in '.'"))
    p = parse(Int, strip(parts[1]))
    C = p == 0 ? Rational{Int} : Zn{p}
    names = generatorNames(parts[2])
    n = length(names)
    function listed(s)
        strip(s) == "*" && return collect(1:n)
        toks = tokens(s, names)
        all(t -> t[1] == :gen || t[2] in (',', ';'), toks) ||
            throw(ArgumentError("not a list of generators: $(strip(s))"))
        return [t[2] for t in toks if t[1] == :gen]
    end
    noinv, noinvol = listed(parts[3]), listed(parts[4])
    isempty(intersect(noinv, noinvol)) || throw(ArgumentError(
        "a generator is both not invertible and not an involution"))
    inv = [s in noinv ? 0 : s for s in 1:n]
    rels = Vector{Term{C}}[]
    for s in 1:n
        s in noinv && continue
        if s in noinvol
            push!(names, names[s] * "^-1")
            inv[s] = length(names)
            push!(inv, s)
            push!(rels, [(one(C), [s, inv[s]]), (-one(C), Int[])],
                  [(one(C), [inv[s], s]), (-one(C), Int[])])
        else
            push!(rels, [(one(C), [s, s]), (-one(C), Int[])])
        end
    end
    if commute
        for s in 1:n, t in s+1:n
            push!(rels, [(one(C), [s, t]), (-one(C), [t, s])])
        end
    end
    parser(s) = Parser{C}(tokens(s, names), 1, inv)
    sub = parseSubmodule(parser(parts[5]))
    append!(rels, terms.(parseRelations(parser(parts[6]))))
    foreach(r -> sort!(r; by = last), rels)
    return ModulePresentation{C}(p, names, unique!(rels), terms.(sub), inv)
end

##  the ModulePresentation in the file filename (with .pres added to a
##  name without it)
function readPres(filename::AbstractString; commute = false)
    endswith(filename, ".pres") || (filename *= ".pres")
    return parsePres(read(filename, String); commute)
end

##  the vector enumeration of the module presented by P, with the relation
##  variants of the group relators (invr)
enumeratePres(P::ModulePresentation{C}; defs = Vector{Int}[]) where C =
    vector_enum((gens = collect(eachindex(P.names)),), one(C), Int[], C[];
                defs, relators = P.relators, modrels = P.modrels,
                invr = P.invr)

end # module VEPres

using .VEPres
using OrbitAl.vecenum: active_cosets

##  the dimension of the module of each file on the command line
function main(args)
    commute = "-A" in args
    for file in filter(!=("-A"), args)
        P = try
            readPres(file; commute)
        catch e
            e isa ArgumentError || rethrow()
            println(file, ": ", e.msg)
            continue
        end
        t = @elapsed V = enumeratePres(P)
        pending = isempty(V.pending) ? "" :
            ", $(length(V.pending)) relations pending"
        println(file, ": ", P)
        println("  ", length(active_cosets(V)), " dimensions", pending,
                ", ", round(t; digits = 2), " s")
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
