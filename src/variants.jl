#############################################################################
##
#A  variants.jl                                                       OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Variants of Relations  (Lists Version.)
##
module variants

export variantsRelations

"""
    variantsRelations(genrel)

The relation variants of the presentation `genrel` (a named tuple as in
`OrbitAl.presentations`), for coset enumeration: for
each generator `s`, the words `w` with `s = w`, from all rotations of the
relators and of their inverses, sorted by length.  Letters are generator
numbers, and `genrel.invr` gives the inverse of each.

# Examples
```jldoctest
julia> using OrbitAl, OrbitAl.presentations, OrbitAl.variants

julia> variantsRelations(presentations.A2)       # s1 s2 s1 = s2 s1 s2, involutions
2-element Vector{Vector{Vector{Int64}}}:
 [[2, 1, 2, 1, 2]]
 [[1, 2, 1, 2, 1]]
```
"""
function variantsRelations(genrel)
    abs(s::Int) = s < 0 ? genrel.invr[-s] : s
    variants = [Set{Vector{Int}}() for _ in genrel.gens]
    for (l, r) in genrel.rels
        relator =  vcat(l, -reverse(r))  # l * r^-1 = 1
        for (i, s) in enumerate(relator)
            vu = vcat(relator[i+1:end], relator[1:i-1])  #  u s v = 1
            push!(variants[abs(s)], abs.(-reverse(vu)))  #  s = (v u)^{-1}
            push!(variants[abs(-s)], abs.(vu))           #  s^-1 = v u
        end
    end
    return [sort(collect(v), by=length) for v in variants]
end

end # module
