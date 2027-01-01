##  Tests for src/simsgroup.jl
using Test
import Random
using OrbitAl
using OrbitAl.simsgroup, OrbitAl.permgroups
using OrbitAl.coxeter

Random.seed!(20261205)          # the random tests below are reproducible

# S4 acting on its three pairings {1 i | rest}, numbered i - 1: a chain of
# elements of another type than Perm, with a kernel of order 4
struct OnPairings
    p::Perm
end
Base.:*(x::OnPairings, y::OnPairings) = OnPairings(x.p * y.p)
Base.:/(x::OnPairings, y::OnPairings) = OnPairings(x.p / y.p)
function Base.:^(i::Int, x::OnPairings)
    q = [1^x.p, (i + 1)^x.p]
    k = 1 in q ? sum(q) - 1 : only(setdiff(2:4, q))
    return k - 1
end
OrbitAl.permutation.isidentity(x::OnPairings) = all(i^x == i for i in 1:3)
# for a base that grows
OrbitAl.permutation.last_moved(x::OnPairings) =
  something(findlast(i -> i^x != i, 1:3), 0)
Base.one(::OnPairings) = OnPairings(Perm(4))

# permutations of 1:6 acting on the blocks 1:2, 3:4, 5:6
struct OnBlocks
    p::Perm
end
Base.:*(x::OnBlocks, y::OnBlocks) = OnBlocks(x.p * y.p)
Base.:/(x::OnBlocks, y::OnBlocks) = OnBlocks(x.p / y.p)
Base.:^(i::Int, x::OnBlocks) = cld((2i)^x.p, 2)
OrbitAl.permutation.isidentity(x::OnBlocks) = all(i^x == i for i in 1:3)

@testset "Schreier-Sims: other elements, residues" begin
    gens = OnPairings.([Perm([2, 1, 3, 4]), Perm([2, 3, 4, 1])])
    residues = OnPairings[]
    chain = schreier_sims(gens, OnPairings(Perm(4)); base = [1, 2], residues)
    @test chain isa Link{OnPairings} && sizeOfGroup(chain) == 6
    @test size(PermGp([x.p for x in residues], Perm(4))) == 4
    h, rest = liftBase(chain, [3, 1], OnPairings(Perm(4)))
    @test (1^h, 2^h) == (3, 1) && isnothing(rest)
end

@testset "Schreier-Sims: liftBase, lexMin" begin
    gens = permgroups.m12
    chain = schreier_sims(gens, Perm(12); base = 1:12)
    G = SimsGp(gens, Perm(12))
    Random.seed!(5)
    for _ in 1:20
        g = rand(G)
        imgs = [i^g for i in 1:3]
        h, rest = liftBase(chain, imgs, Perm(12))
        @test [i^h for i in 1:3] == imgs && sizeOfGroup(rest) == 72
        @test isnothing(liftBase(chain, [imgs[1], imgs[1]], Perm(12)))
        k = lexMin(rest, h)
        K = elements(SimsGp(strong_gens(rest), Perm(12)))
        @test [i^k for i in 1:3] == imgs && length(K) == 72 &&
          k.list == minimum((x * h).list for x in K)
    end
    @test_throws ArgumentError liftBase(nothing, [1], Perm(12))
end

@testset "Schreier-Sims: Schreier trees" begin
    transversal = OrbitAl.simsgroup.transversal
    W = CoxeterGp("E", 6)
    Random.seed!(11)
    for (gens, id, bs) in [(permgroups.m12, Perm(12), 1:12),
      (permgroups.m24, Perm(24), Int[]), (W.gens, W.one, Int[])]
        ra, rb = Perm[], Perm[]
        a = schreier_sims(gens, id; base = bs, residues = ra)
        b = schreier_sims(gens, id; base = bs, residues = rb, tree = true)
        # the same links, with the same transversal elements
        same, la, lb = true, a, b
        while !isnothing(la) && !isnothing(lb)
            same &= la.point == lb.point && la.orbit == lb.orbit &&
              la.gens == lb.gens && lb.tree && length(lb.reps) == 1 &&
              all(transversal(la, y) == transversal(lb, y) for y in la.orbit)
            la, lb = la.next, lb.next
        end
        @test same && isnothing(la) && isnothing(lb)
        @test all(isidentity, ra) && length(ra) == length(rb)
        ok, n = true, length(id.list)
        for _ in 1:20
            g, h = prod(rand(gens, 10)), rand(Perm, n)
            imgs = [p^g for p in base(a)[1:2]]
            ok &= sift(a, g) == sift(b, g) && sift(a, h) == sift(b, h)
            ok &= lexMin(a, h) == lexMin(b, h)
            ok &= liftBase(a, imgs, id)[1] == liftBase(b, imgs, id)[1]
            ok &= isidentity(sift(a, randomGroupElement(b, id)))
        end
        @test ok
    end
    S6 = transpositions(6)
    ch = schreier_sims(S6, Perm(6); tree = true)
    x = Perm(6, [[1, 2], [3, 4]])
    @test length(backtrack(ch, Perm(6), g -> x^g == x).found) == 16
    @test size(SimsGp(subgp_gens(ch, g -> x^g == x), Perm(6))) == 16
    @test ChainIndex(ch, 6).reps ==
      ChainIndex(schreier_sims(S6, Perm(6)), 6).reps
    # other elements: the residues still generate the kernel
    gens = OnPairings.([Perm([2, 1, 3, 4]), Perm([2, 3, 4, 1])])
    residues = OnPairings[]
    chain = schreier_sims(gens, OnPairings(Perm(4)); base = [1, 2],
      residues, tree = true)
    @test chain.tree && sizeOfGroup(chain) == 6
    @test size(PermGp([x.p for x in residues], Perm(4))) == 4
end

@testset "Schreier-Sims: other elements, growing base" begin
    gens = OnPairings.([Perm([2, 1, 3, 4]), Perm([2, 3, 4, 1])])
    id = OnPairings(Perm(4))
    for (bs, random) in [([1], 0), (Int[], 0), ([1], 20)]
        chain = schreier_sims(gens, id; base = bs, random,
          rng = Random.Xoshiro(1))
        @test sizeOfGroup(chain) == 6 && length(base(chain)) == 2
        @test strong_gens(chain) isa Vector{OnPairings}
        found, _ = backtrack(chain, id, x -> true)
        @test found isa Vector{OnPairings}
        @test length(unique([i^x for i in 1:3] for x in found)) == 6
    end
end

@testset "Schreier-Sims: residues and their conjugates" begin
    # a subgroup of C2 wr S3 on its blocks 1:2, 3:4, 5:6: the residues
    # generate the kernel, of order 8, only with their conjugates
    gens = [Perm([4, 3, 1, 2, 5, 6]), Perm([5, 6, 3, 4, 1, 2])]
    residues = OnBlocks[]
    chain = schreier_sims(OnBlocks.(gens), OnBlocks(Perm(6)); base = 1:3,
      residues)
    K = [x.p for x in residues]
    @test size(PermGp(gens, Perm(6))) == 48 && sizeOfGroup(chain) == 6
    @test size(PermGp(K, Perm(6))) == 4
    @test size(PermGp(orbitx(gens, K, ^), Perm(6))) == 8
end

@testset "Numbering Elements by the Chain" begin
    gens = [Perm([2, 3, 1, 4, 5]), Perm([1, 2, 3, 5, 4])]
    G = SimsGp(gens, Perm(5))
    E = ChainIndex(schreier_sims(gens, Perm(5); base = [1, 4]), 5)
    @test sort([E(g) for g in elements(G)]) == 1:6
    @test all(E(chainElement(E, i, Perm(5))) == i for i in 1:6)
    # not in G, which has the orbits 1:3 and 4:5
    g = Perm([1, 2, 4, 3, 5])
    @test_throws KeyError E(g)
    _, class = OrbitAl.simsgroup.elementClasses(G)
    @test_throws KeyError class[g]
    # the numbers of the elements must fit into an Int
    chain(n) = schreier_sims(transpositions(n), Perm(n))
    E = ChainIndex(chain(20), 20)
    @test all(1:20) do _
        g = rand(Perm, 20)
        chainElement(E, E(g), Perm(20)) == g
    end
    @test_throws ArgumentError ChainIndex(chain(21), 21)
end

@testset "Schreier-Sims: random elements" begin
    PR = OrbitAl.simsgroup.productReplacement
    next! = OrbitAl.simsgroup.randomElement!
    gens = permgroups.m24
    chain = schreier_sims(gens, Perm(24))
    pr = PR(gens, Perm(24), Random.Xoshiro(24))
    elts = [next!(pr) for _ in 1:200]
    @test all(g -> memberOfGroup(chain, g), elts)
    @test length(unique(elts)) == 200
    @test sizeOfGroup(schreier_sims(elts, Perm(24))) == sizeOfGroup(chain)
    @test_throws ArgumentError PR(Perm[], Perm(24), Random.Xoshiro(1))
    # randomized Schreier-Sims, against the deterministic chains
    W = CoxeterGp("E", 8)
    for (gens, id, bs) in [(permgroups.m12, Perm(12), 1:12),
      (permgroups.m24, Perm(24), Int[]), (W.gens, W.one, Int[])]
        a = schreier_sims(gens, id; base = bs)
        N = sizeOfGroup(a)
        b = schreier_sims(gens, id; base = bs, random = 10^6, order = N,
          rng = Random.Xoshiro(1))
        c = schreier_sims(gens, id; base = bs, random = 10^6, order = N,
          rng = Random.Xoshiro(1), tree = true)
        d = schreier_sims(gens, id; base = bs, random = 30,
          rng = Random.Xoshiro(2))
        e = schreier_sims(gens, id; base = bs, random = 30, order = 2N,
          rng = Random.Xoshiro(3))
        @test sizeOfGroup(b) == N && sizeOfGroup(d) == N &&
          sizeOfGroup(e) == N
        @test base(b) == base(c) && c.tree && !b.tree
        @test base(b)[1:length(bs)] == bs
        n = length(id.list)
        @test all(memberOfGroup(b, randomGroupElement(a, id)) &&
          !memberOfGroup(b, rand(Perm, n)) for _ in 1:20)
    end
    # without `order`: an (n-1)-cycle and a transposition, whose chains
    # are incomplete if a residue is added only where it stopped
    n = 20
    gens = [Perm([2:n-1; 1; n]), Perm([n; 2:n-1; 1])]
    @test all(1:100) do seed
        chain = schreier_sims(gens, Perm(n); random = 20,
          rng = Random.Xoshiro(seed))
        sizeOfGroup(chain) == factorial(n)
    end
    @test isnothing(schreier_sims([Perm(4)], Perm(4); random = 5))
    @test_throws ArgumentError schreier_sims(permgroups.m24, Perm(24);
      order = 10)
    @test_throws ArgumentError schreier_sims(permgroups.m24, Perm(24);
      random = 5, residues = Perm[])
end

@testset "Schreier-Sims" begin
    G = SimsGp(transpositions(6), Perm(6))
    @test size(G) == 720 && rand(G) in G && size(SimsGp([], Perm(6))) == 1
    ch = schreier_sims(transpositions(6), Perm(6); base = [1, 2])
    @test base(ch)[1:2] == [1, 2] && sizeOfGroup(ch) == 720
    rubik = SimsGp(permgroups.cube, Perm(48))
    @test size(rubik) == 43252003274489856000
    @test !(Perm(48, [[1, 3]]) in rubik)
    mathieu = [permgroups.m11, permgroups.m12, permgroups.m22,
      permgroups.m23, permgroups.m24]
    @test [size(SimsGp(gens, one(gens[1]))) for gens in mathieu] ==
      [7920, 95040, 443520, 10200960, 244823040]
    a, b = Perm([2, 3, 1, 4]), Perm([2, 1, 4, 3])        # A4
    r, s = Perm([2, 3, 4, 1]), Perm([3, 2, 1, 4])        # D8
    K = SimsGp([a, b], Perm(4)) ∩ SimsGp([r, s], Perm(4))
    @test size(K) == 4 && all(k -> k in SimsGp([a, b], Perm(4)) &&
      k in SimsGp([r, s], Perm(4)), K.gens)
    x = Perm(6, [[1, 2], [3, 4]])
    @test length(backtrack(stabChain(G), Perm(6), g -> x^g == x).found) == 16
    @test size(SimsGp(subgp_gens(stabChain(G), g -> x^g == x),
      Perm(6))) == 16
    # against the elements of random subgroups of S5
    for _ in 1:50
        gs, hs = [rand(Perm, 5) for _ in 1:2], [rand(Perm, 5)]
        E = intersect(Set(elements(PermGp(gs, Perm(5)))),
          Set(elements(PermGp(hs, Perm(5)))))
        @test size(SimsGp(gs, Perm(5)) ∩ SimsGp(hs, Perm(5))) == length(E)
    end

    # a SimsGp is an APermGp, with the generic algorithms
    S4 = SimsGp(transpositions(4), Perm(4))
    @test S4 isa OrbitAl.APermGp && length(elements(S4)) == 24 &&
      length(conjClasses(S4)) == 5
    @test length(elements(S4 ∩ PermGp([a], Perm(4)))) == 3   # the generic ∩

    # a Coxeter group is an ASimsGp, with its chain kept in W.data
    W = CoxeterGp(cartanMat("E", 8))
    @test W isa ASimsGp && sizeOfGroup(W) == 696729600 &&
      haskey(W.data, :chain)
    @test rand(W) in W && !(Perm(240, [[1, 2]]) in W)
    W = CoxeterGp(cartanMat("A", 3))
    @test size(W ∩ SimsGp(W.gens[1:2], W.one)) == 6
end

@testset "Action Homomorphisms" begin
    # S6 on its 15 pairs: faithful
    S6 = SimsGp(transpositions(6), Perm(6))
    φ = action_hom(S6, orbit(S6.gens, Set([1, 2]), onSets), onSets)
    @test size(image(φ)) == 720 && size(kernel(φ)) == 1
    @test all(g -> preimage(φ, image(φ, g)) == g, [rand(S6) for _ in 1:20])
    @test isnothing(preimage(φ, Perm(15, [[1, 2]])))   # not induced by S6
    @test_throws ArgumentError preimage(φ, PermGp([Perm(15, [[1, 2]])],
      Perm(15)))
    # S3 x S3 on the orbit {1, 2, 3}
    H = SimsGp([Perm(6, [[1, 2]]), Perm(6, [[1, 2, 3]]), Perm(6, [[4, 5]]),
      Perm(6, [[4, 5, 6]])], Perm(6))
    ψ = action_hom(H, [1, 2, 3], onPoints)
    @test size(image(ψ)) == 6 && size(kernel(ψ)) == 6
    @test size(preimage(ψ, PermGp([Perm(3, [[1, 2]])], Perm(3)))) == 12
    y = rand(image(ψ))
    @test image(ψ, preimage(ψ, y)) == y
    # S2 wr S3 on its blocks {1, 2}, {3, 4}, {5, 6}
    W = SimsGp([Perm(6, [[1, 2]]), Perm(6, [[1, 3], [2, 4]]),
      Perm(6, [[1, 3, 5], [2, 4, 6]])], Perm(6))
    χ = action_hom(W, orbit(W.gens, Set([1, 2]), onSets), onSets)
    @test size(W) == 48 && size(image(χ)) == 6 && size(kernel(χ)) == 8
    @test size(preimage(χ, image(χ))) == 48 &&
      size(preimage(χ, PermGp(Perm(3)))) == 8
end

@testset "Schreier-Sims: orbits extended by generators" begin
    links(chain) = isnothing(chain) ? [] : [chain; links(chain.next)]
    transversal = OrbitAl.simsgroup.transversal
    M12 = permgroups.m12
    for tree in (false, true)
        # each transversal element takes the base point to its point, and all
        # Schreier generators sift, not only those of the last step
        for chain in (schreier_sims(M12, Perm(12); tree),
          schreier_sims(M12, Perm(12); tree, random = 20,
            rng = Random.Xoshiro(3)))
            @test sizeOfGroup(chain) == 95040
            for l in links(chain)
                @test l.tree == tree &&
                  length(l.reps) == (tree ? 1 : length(l.orbit))
                @test all(l.point^transversal(l, y) == y for y in l.orbit)
                @test all(isidentity(sift(l.next,
                    transversal(l, y) * a / transversal(l, y^a)))
                  for y in l.orbit, a in l.gens)
            end
        end
    end
    # random elements give the same chain with and without trees
    a, b = (schreier_sims(M12, Perm(12); tree, random = 20,
      rng = Random.Xoshiro(3)) for tree in (false, true))
    @test all(la.orbit == lb.orbit && la.gens == lb.gens &&
      all(la.reps[y] == transversal(lb, y) for y in la.orbit)
      for (la, lb) in zip(links(a), links(b)))
end

@testset "Chains of Known Order" begin
    M24 = SimsGp(permgroups.m24, Perm(24))
    # the same group as by the full algorithm, for any base
    for bs in (Int[], [24, 1, 7], 1:24)
        chain = OrbitAl.simsgroup.chainOfOrder(M24.gens, M24.one, size(M24);
          base = bs)
        @test sizeOfGroup(chain) == size(M24) &&
          base(chain)[1:length(bs)] == bs
        @test all(memberOfGroup(chain, rand(M24)) for _ in 1:20)
        @test !memberOfGroup(chain, Perm(24, [[1, 2]]))
    end
    chain = OrbitAl.simsgroup.chainOfOrder(Perm[], Perm(4), 1)
    @test sizeOfGroup(chain) == 1
    # the default random numbers are left alone
    z = M24.gens[1]
    Random.seed!(1); a = rand(Int); Random.seed!(1); centralizer(M24, z)
    @test rand(Int) == a
    # the order found by the search, against the full algorithm and a count
    S6 = SimsGp(transpositions(6), Perm(6))
    for G in (S6, SimsGp(permgroups.m11, Perm(11))), _ in 1:10
        z = rand(G)
        C = centralizer(G, z)
        gens, N = OrbitAl.simsgroup.searchSubgp(stabChain(G), g -> z^g == z,
          (g, i) -> true)
        @test size(C) == N == size(SimsGp(C.gens, C.one)) ==
          count(g -> z^g == z, elements(G))
        @test gens == subgp_gens(stabChain(G), g -> z^g == z)
    end
    # intersections, images, kernels and preimages have the order of their
    # generators
    full(G) = size(SimsGp(G.gens, G.one))
    W = SimsGp([Perm(6, [[1, 2]]), Perm(6, [[1, 3], [2, 4]]),
      Perm(6, [[1, 3, 5], [2, 4, 6]])], Perm(6))
    φ = action_hom(W, orbit(W.gens, Set([1, 2]), onSets), onSets)
    for G in (image(φ), kernel(φ), preimage(φ, image(φ)),
      preimage(φ, sylowSubgroup(image(φ), 2)), S6 ∩ W)
        @test size(G) == full(G)
    end
end

@testset "Sylow Subgroups by Reduction" begin
    pp(N, p) = N % p == 0 ? p * pp(N ÷ p, p) : 1
    W = SimsGp([Perm(6, [[1, 2]]), Perm(6, [[1, 3], [2, 4]]),
      Perm(6, [[1, 3, 5], [2, 4, 6]])], Perm(6))
    M11 = SimsGp(permgroups.m11, Perm(11))
    for _ in 1:5
        z = rand(M11)
        @test size(centralizer(M11, z)) ==
          size(SimsGp(subgp_gens(stabChain(M11), g -> z^g == z), M11.one))
    end
    # conjugators: z^h == g for conjugates, nothing for non-conjugates
    for _ in 1:5
        z, x = rand(M11), rand(M11)
        h = conjugator(M11, z, z^x)
        @test !isnothing(h) && h in M11 && z^h == z^x
    end
    A5 = SimsGp([Perm(5, [[1, 2, 3]]), Perm(5, [[1, 2, 3, 4, 5]])], Perm(5))
    # the classes 5a and 5b
    @test isnothing(conjugator(A5, Perm(5, [[1, 2, 3, 4, 5]]),
      Perm(5, [[1, 3, 5, 2, 4]])))
    # class representatives without the elements, against elementClasses
    for G in [A5, M11, SimsGp(permgroups.m12, Perm(12)),
      SimsGp(transpositions(6), Perm(6))]
        c = classReps(G)
        cls, class = OrbitAl.permgroup.elementClasses(G)
        ks = [class[z] for z in c.reps]
        @test isidentity(c.reps[1]) && allunique(ks) &&
          length(ks) == length(cls)
        @test all(length(cls[k]) == l for (k, l) in zip(ks, c.lens))
        @test all(size(C) * l == size(G) && z in C
          for (z, l, C) in zip(c.reps, c.lens, c.cents))
        @test c.lens isa Vector{Int}   # BigInt only beyond typemax(Int)
        # the same classes, with a program for their representatives
        d = classRepsWithProgram(G)
        @test sort([class[z] for z in d.reps]) == 1:length(cls)
        @test [length(cls[class[z]]) for z in d.reps] == d.lens
        @test d.prog(G.gens) == d.reps
        ab = string.('a':'z')[eachindex(G.gens)]
        @test all(zip(d.prog(ab), d.reps)) do (w, z)
            prod(G.gens[x - 'a' + 1] for x in w; init = G.one) == z
        end
        @test_throws ArgumentError d.prog([G.gens; G.gens])
        # the class of an element, and the power maps
        cl = classOf(G, c.reps)
        @test all(ks[cl(x)] == class[x]
          for x in (randomGroupElement(G) for _ in 1:200))
        @test powerMaps(G, c.reps) == [[findfirst(==(class[z^k]), ks)
          for k in 0:order(z)-1] for z in c.reps]
    end
    # a Coxeter group: minimal length representatives, the same classes
    for (t, n) in [("A", 4), ("B", 3), ("D", 4), ("F", 4)]
        W = CoxeterGp(cartanMat(t, n))
        c = classReps(W)
        d = invoke(classReps, Tuple{OrbitAl.simsgroup.ASimsGp}, W)
        cls, class = OrbitAl.permgroup.elementClasses(W)
        @test sort([class[w] for w in c.reps]) == 1:length(cls)
        @test sort(c.lens) == sort(d.lens) && sum(c.lens) == size(W)
        # no element of a class is shorter than its representative
        @test all(minimum(x -> coxeterLength(W, x), cls[class[w]]) ==
          coxeterLength(W, w) for w in c.reps)
    end
    groups = [SimsGp(transpositions(8), Perm(8)), M11,
      SimsGp(permgroups.m24, Perm(24)), SimsGp(permgroups.cube, Perm(48)),
      CoxeterGp(cartanMat("E", 8))]
    for G in groups, p in [2, 3, 5, 7, 11]
        P = sylowSubgroup(G, p)
        @test P isa SimsGp && size(P) == pp(size(G), p) &&
          all(g -> g in G, P.gens)
    end
end
