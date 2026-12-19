using Documenter
using OrbitAl
using OrbitAl.coxeter
using OrbitAl.simsgroup
using OrbitAl.syt
using OrbitAl.coset
using OrbitAl.involution
using OrbitAl.modn
using OrbitAl.cyclotomics
using OrbitAl.chartab
using OrbitAl.charsym
using OrbitAl.charweyl
using OrbitAl.sparsevec
using OrbitAl.unionfind
using OrbitAl.hecke
using OrbitAl.palg
using OrbitAl.linear
using OrbitAl.enumerator
using OrbitAl.vecenum

makedocs(
    sitename = "OrbitAl.jl",
    modules = [OrbitAl, OrbitAl.coxeter, OrbitAl.simsgroup, OrbitAl.syt, OrbitAl.coset, OrbitAl.involution,
               OrbitAl.modn, OrbitAl.cyclotomics, OrbitAl.chartab, OrbitAl.charsym, OrbitAl.charweyl, OrbitAl.sparsevec, OrbitAl.unionfind, OrbitAl.hecke, OrbitAl.streets, OrbitAl.forests, OrbitAl.palg, OrbitAl.linear, OrbitAl.enumerator, OrbitAl.vecenum],
    checkdocs = :none,
    doctest = true,
    format = Documenter.HTML(footer =
        "This package is developed, documented and tested with " *
        "[Claude Code](https://claude.com/claude-code).  Powered by " *
        "[Documenter.jl](https://github.com/JuliaDocs/Documenter.jl) " *
        "and the [Julia Programming Language](https://julialang.org/)."),
    repo = Remotes.GitHub("gpfeiffer", "OrbitAl.jl"),
    pages = [
        "Home" => "index.md",
        "Permutations" => "permutation.md",
        "Orbits" => "orbits.md",
        "Permutation Groups" => "permgroup.md",
        "Plotting" => "plotting.md",
        "On Demand" => [
            "Coxeter Groups" => "coxeter.md",
            "Schreier-Sims Groups" => "simsgroup.md",
            "Standard Young Tableaux" => "syt.md",
            "Cosets" => "coset.md",
            "Involutions" => "involution.md",
            "Modular Arithmetic" => "modn.md",
            "Cyclotomic Numbers" => "cyclotomics.md",
            "Character Tables" => "chartab.md",
            "Symmetric Groups, Wreath Products, G(r, p, n)" => "charsym.md",
            "Tables from Characters" => "charweyl.md",
            "Sparse Vectors" => "sparsevec.md",
            "Union-Find" => "unionfind.md",
            "Trees: BFS and DFS" => "bfsdfs.md",
            "Hecke Algebras" => "hecke.md",
            "Streets and Descent Algebras" => "streets.md",
            "Forests and the Descent Algebra of the Symmetric Group" => "forests.md",
            "Prefix Algebras" => "palg.md",
            "Linear Orbit Algorithms" => "linear.md",
            "Coset Enumeration" => "enumerator.md",
            "Vector Enumeration" => "vecenum.md",
            "Example Groups" => "data.md",
        ],
    ],
    authors = "Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>",
)

deploydocs(
    repo = "github.com/gpfeiffer/OrbitAl.jl.git",
    devbranch = "main",
)
