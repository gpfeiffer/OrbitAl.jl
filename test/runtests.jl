##  OrbitAl's tests, one file per module: all of them, or only those
##  named in `test_args`, e.g. `Pkg.test("OrbitAl"; test_args =
##  ["simsgroup"])`.  Each file also runs on its own:
##  `julia --project test/simsgroup.jl`.
const FILES = ["permutation", "bfsdfs", "syt", "orbits", "modn",
               "sparsevec", "unionfind", "linear", "permgroup", "simsgroup",
               "coset", "enumerator", "plotting", "coxeter", "involution",
               "hecke", "streets", "forests", "vecenum", "cyclotomics",
               "chartab", "charsym", "charweyl", "palg"]

errName() = ArgumentError("no test file for $(setdiff(ARGS, FILES))")
all(in(FILES), ARGS) || throw(errName())
for name in FILES
    isempty(ARGS) || name in ARGS || continue
    # each file in a module of its own, so that no names leak; not
    # named as the module under test, which it would hide
    Base.include(Module(Symbol(name, "Tests")),
                 joinpath(@__DIR__, "$name.jl"))
end
