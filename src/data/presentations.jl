#############################################################################
##
#A  presentations.jl                                                  OrbitAl
#B    by Götz Pfeiffer <goetz.pfeiffer@universityofgalway.ie>
##
#C  Example presentations of some groups of interest.
##
#D  This package is developed, documented and tested with Claude Code.
##
##  Each presentation is a named tuple with
##    gens: the generators 1, ..., n, the inverses of generators included;
##    invr: invr[s] is the inverse of s, so invr[s] == s makes s an
##          involution, and s^2 = 1 needs no relation;
##    rels: the relations l = r, as pairs [l, r] of words in the gens; a
##          letter -t stands for invr[t] (for the coset enumerator only:
##          vector_enum needs positive words);
##    sbgp: words that generate one subgroup, as for coset_table(G, G.sbgp).
##
module presentations

##  The Coxeter group of type A_2, the symmetric group S_3 (order 6).
A2 = (
  gens = [1,2],
  invr = [1,2],
  rels = [
    [[1,2,1], [2,1,2]],
  ],
  sbgp = [[2]],
)

##  The Coxeter group of type A_3, the symmetric group S_4 (order 24).
A3 = (
  gens = [1,2,3],
  invr = [1,2,3],
  rels = [
    [[1,2,1], [2,1,2]],
    [[1,3], [3,1]],
    [[2,3,2], [3,2,3]],
  ],
  sbgp = [[2], [3]],
)

##  The complex reflection groups G_4, ..., G_29 of Shephard and Todd, by
##  braid relations (order 24, 72, 48, 144, 96, 192, 288, 576, 48, 96,
##  1200, 336 and 7680).
G4 = (
  gens = [1,2,3,4],
  invr = [3,4,1,2],
  rels = [
    [[1,1,1], Int[]],
    [[2,2,2], Int[]],
    [[1,2,1], [2,1,2]],
  ],
  sbgp = [[1]],
)

G5 = (
  gens = [1,2,3,4],
  invr = [3,4,1,2],
  rels = [
    [[1,1,1], Int[]],
    [[2,2,2], Int[]],
    [[1,2,1,2], [2,1,2,1]],
  ],
  sbgp = [[1]],
)

G6 = (
  gens = [1,2,3],
  invr = [1,3,2],
  rels = [
    [[2,2,2], Int[]],
    [[1,2,1,2,1,2], [2,1,2,1,2,1]],
  ],
  sbgp = [[2]],
)

G7 = (
  gens = [1,2,3,4,5],
  invr = [1,4,5,2,3],
  rels = [
    [[2,2,2], Int[]],
    [[3,3,3], Int[]],
    [[1,2,3], [2,3,1]],
    [[2,3,1], [3,1,2]],
  ],
  sbgp = [[3]],
)

G8 = (
  gens = [1,2,3,4],
  invr = [3,4,1,2],
  rels = [
    [[1,1,1,1], Int[]],
    [[2,2,2,2], Int[]],
    [[1,2,1], [2,1,2]],
  ],
  sbgp = [[1]],
)

G9 = (
  gens = [1,2,3],
  invr = [1,3,2],
  rels = [
    [[2,2,2,2], Int[]],
    [[1,2,1,2,1,2], [2,1,2,1,2,1]],
  ],
  sbgp = [[2]],
)

G10 = (
  gens = [1,2,3,4],
  invr = [3,4,1,2],
  rels = [
    [[1,1,1], Int[]],
    [[2,2,2,2], Int[]],
    [[1,2,1,2], [2,1,2,1]],
  ],
  sbgp = [[2]],
)

G11 = (
  gens = [1,2,3,4,5],
  invr = [1,4,5,2,3],
  rels = [
    [[2,2,2], Int[]],
    [[3,3,3,3], Int[]],
    [[1,2,3], [2,3,1]],
    [[2,3,1], [3,1,2]],
  ],
  sbgp = [[3]],
)

G12 = (
  gens = [1,2,3],
  invr = [1,2,3],
  rels = [
    [[1,2,3,1], [2,3,1,2]],
    [[2,3,1,2], [3,1,2,3]],
  ],
  sbgp = [[1]],
)

G13 = (
  gens = [1,2,3],
  invr = [1,2,3],
  rels = [
    [[1,2,3,1,2], [3,1,2,3,1]],
    [[2,3,1,2], [3,1,2,3]],
  ],
  sbgp = [[1]],
)

G17 = (
  gens = [1,2,3],
  invr = [1,3,2],
  rels = [
    [[2,2,2,2,2], Int[]],
    [[1,2,1,2,1,2], [2,1,2,1,2,1]],
  ],
  sbgp = [[2]],
)

G24 = (
  gens = [1,2,3],
  invr = [1,2,3],
  rels = [
    [[1,2,1], [2,1,2]],
    [[1,3,1], [3,1,3]],
    [[2,3,2,3], [3,2,3,2]],
    [[1,2,3,1,2,3,1,-3], [2,3,-2,1,2,3,1,2]],
  ],
  sbgp = [[2], [3]],
)

G29 = (
  gens = [1,2,3,4],
  invr = [1,2,3,4],
  rels = [
    [[1,2,1], [2,1,2]],
    [[1,3], [3,1]],
    [[1,4], [4,1]],
    [[2,3,2,3], [3,2,3,2]],
    [[2,4,2], [4,2,4]],
    [[3,4,3], [4,3,4]],
    [[3,2,4,3,2,4], [4,3,2,4,3,2]],
  ],
  sbgp = [[1], [2], [3]],
)

##  The imprimitive complex reflection group G(3,3,3) (order 54).
G333 = (
  gens = [1,2,3,4],
  invr = [1,2,3,4],
  rels = [
    [[1,4,1], [4,1,4]],
    [[2,4,2], [4,2,4]],
    [[3,4,3], [4,3,4]],
    [[3,2], [2,1]],
    [[2,1], [1,3]],
  ],
  sbgp = [[1], [2], [3]],
)

##  The Mathieu group M_12 (order 95040); sbgp generates L_2(11), of index
##  144.  Generator 2 is the inverse of 1.
M12 = (
  gens = [1,2,3,4],
  invr = [2,1,3,4],
  rels = [
    [repeat([1], 11), Int[]],
    [repeat([1,3], 3), Int[]],
    [repeat([1,4], 3), Int[]],
    [repeat([3,4], 10), Int[]],
    [[1,1,3,4,3,4,1,4,3,4,3], Int[]],
  ],
  sbgp = [[1], [3]],
)

##  The Janko group J_1 (order 175560); sbgp generates L_2(11), of index
##  266.
J1 = (
  gens = [1,2,3,4,5],
  invr = [1,2,3,4,5],
  rels = [
    [[1,2,1], [2,1,2]],
    [[1,3], [3,1]],
    [[1,4], [4,1]],
    [[1,5], [5,1]],
    [[2,3,2,3,2], [3,2,3,2,3]],
    [[2,4], [4,2]],
    [[2,5], [5,2]],
    [[3,4,3], [4,3,4]],
    [[3,5], [5,3]],
    [[4,5,4,5,4], [5,4,5,4,5]],
    [repeat([1,2,3], 5), Int[]],
    [repeat([3,4,5], 5), [1]],
  ],
  sbgp = [[1], [2], [3], [4]],
)

##  The Fibonacci group F(2,7) = < x_1, ..., x_7 | x_i x_{i+1} = x_{i+2} >,
##  indices mod 7, cyclic of order 29.  A hard case for coset enumeration:
##  over the trivial subgroup, `coset_table` defines 123505 cosets to find
##  29.  Generators 1..7 are the x_i, and 8..14 their inverses.
F27 = (
  gens = collect(1:14),
  invr = [8:14; 1:7],
  rels = [[[i, i % 7 + 1], [(i + 1) % 7 + 1]] for i in 1:7],
  sbgp = Vector{Int}[],
)

end # module
