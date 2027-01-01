##  Tests for src/cyclotomics.jl
using Test
import Random
using OrbitAl
using OrbitAl.cyclotomics
using OrbitAl.sparsevec

Random.seed!(20261205)          # the random tests below are reproducible

@testset "Cyclotomic Numbers" begin
    # the Zumbroich basis has phi(n) elements, as GAP's ZumbroichBase(n, 1)
    totient(n) = count(k -> Base.gcd(k, n) == 1, 1:n)
    @test all(length(zumbroichBase(n)) == totient(n) for n in 1:200)
    @test zumbroichBase(45) == [1, 2, 3, 6, 7, 8, 11, 12, 16, 17, 19, 21, 24,
      26, 28, 29, 33, 34, 37, 38, 39, 42, 43, 44]

    # values as GAP 4.15.1 prints them
    gap(x) = sprint(show, x)
    @test gap(E(9)) == "-E(9)^4-E(9)^7"
    @test gap(E(12)) == "-E(12)^7"
    @test gap(E(3) * E(4)) == "E(12)^7"
    @test gap(E(45) + E(45)^5) ==
      "E(45)+E(45)^2+E(45)^8+E(45)^11+E(45)^17+\
      E(45)^26+E(45)^29+E(45)^38+E(45)^44"
    @test gap(inv(E(5) + 2)) ==
      "-8/11*E(5)-4/11*E(5)^2-6/11*E(5)^3-5/11*E(5)^4"
    @test gap((E(3) - E(4)) / (1 + E(5))) ==
      "-E(60)^7-E(60)^11-E(60)^31-E(60)^32-E(60)^47-E(60)^56"
    @test gap(galois(E(9) + E(9)^2, 3)) == "-2*E(3)+E(3)^2"  # no field map

    # rationals are the cyclotomics of conductor 1
    @test E(3) + E(3)^2 == -1
    @test sum(E(7)^k for k in 1:6) == -1
    @test (E(8) + E(8)^3)^2 == -2
    @test E(4)^2 == -1 && conductor(E(4)^2) == 1
    @test hash(E(4)^2) == hash(Cyc(-1)) == hash(-1)
    @test length(Set([Cyc(2), 2, 2//1])) == 1        # hash agrees with ==
    @test length(Set([E(5), E(5)^6, Cyc{Rational{Int}}(E(5))])) == 1
    @test Cyc(3) / 6 == Cyc(1//2)

    # back to plain numbers
    @test isrational(E(4)^2) && !isrational(E(4)) &&
      isrational(zero(E(3))) && isrational(7)
    @test Integer(E(4)^2) === -1 && Int(E(3) + E(3)^2) === -1 &&
      Integer(zero(E(5))) === 0
    @test Rational(ER(9) / 2) === 3//2 && Rational(Cyc(2)) === 2//1
    @test BigInt(ER(16)) == 4 && BigInt(ER(16)) isa BigInt
    @test Rational{BigInt}(Cyc(1//3)) isa Rational{BigInt}
    @test Integer(Cyc(6//2)) === 3
    @test_throws InexactError Int(E(4))
    @test_throws InexactError Rational(ER(2))
    @test_throws InexactError Integer(Cyc(1//2))

    # field laws, on a few cyclotomics of different conductors
    xs = [E(3), E(4) - 2, E(5) + E(5)^4, E(8) - E(3)^2, Cyc(2//3) * E(9) + 1,
      E(7) + E(7)^2 + E(7)^4, E(12)^5 - E(15)]
    for x in xs, y in xs
        @test x + y == y + x
        @test x * y == y * x
        @test mod(conductor(x * y), 4) != 2
        for z in xs[1:3]
            @test (x + y) * z == x * z + y * z
            @test (x * y) * z == x * (y * z)
        end
    end
    for x in xs
        @test isone(x * inv(x))
        @test conj(conj(x)) == x
        for y in xs
            n = lcm(conductor(x), conductor(y))   # k must be prime to both
            for k in 1:n
                Base.gcd(k, n) == 1 || continue
                @test galois(x * y, k) == galois(x, k) * galois(y, k)
                @test galois(x + y, k) == galois(x, k) + galois(y, k)
            end
        end
    end

    # the coefficients in a larger field
    @test coefficients(E(4), 8) == [0, 0, 1, 0, 0, 0, 0, 0]
    @test coefficients(Cyc(1), 3) == [0, -1, -1]
    @test_throws ArgumentError coefficients(E(4), 6)

    # square roots, as GAP's ER
    @test gap(ER(5)) == "E(5)-E(5)^2-E(5)^3+E(5)^4"
    @test gap(ER(-3)) == "E(3)-E(3)^2"
    @test gap(ER(12)) == "-2*E(12)^7+2*E(12)^11"
    @test gap(ER(-5//12)) ==
      "1/6*E(15)+1/6*E(15)^2+1/6*E(15)^4-1/6*E(15)^7+\
      1/6*E(15)^8-1/6*E(15)^11-1/6*E(15)^13-1/6*E(15)^14"
    @test ER(0) == 0 && ER(9) == 3 && ER(-1) == E(4) &&
      ER(2) == E(8) - E(8)^3
    @test all(ER(n)^2 == n for n in -60:60)
    @test all(ER(r)^2 == r for r in [1//2, 3//4, -5//12, 7//18, -9//50])
    @test all(EI(n) == E(4) * ER(n) && EI(n)^2 == -n
      for n in [-30:30; [1//2, -3//4, 5//12]])
    @test all(EI(n) == ER(-n) for n in 1:30)
    @test gap(EB(7)) == "E(7)+E(7)^2+E(7)^4" && EB(9) == 1 && EB(1) == 0
    @test all(2 * EB(n) + 1 == (mod(n, 4) == 1 ? ER(n) : EI(n))
      for n in 1:2:99)
    @test_throws ArgumentError EB(4)
    @test_throws ArgumentError EB(-3)

    # the other ATLAS irrationalities, as GAP's EC, ..., EH
    @test gap.([EC(7), ED(13), EE(11), EF(7), EG(29), EH(17)]) ==
      ["E(7)+E(7)^6", "E(13)+E(13)^3+E(13)^9", "E(11)+E(11)^10", "E(7)",
        "E(29)+E(29)^12+E(29)^17+E(29)^28", "E(17)+E(17)^16"]
    # for a prime p = 1 mod k, the k conjugates of the period sum to -1
    for (f, k) in [(EB, 2), (EC, 3), (ED, 4), (EE, 5), (EF, 6), (EG, 7),
        (EH, 8)],
      p in [29, 37, 41, 43, 61, 71, 73, 97, 113, 127]
        mod(p, k) == 1 || continue
        # a primitive root
        g = first(a for a in 2:p-1
          if all(powermod(a, d, p) != 1 for d in 1:p-2))
        @test sum(galois(f(p), powermod(g, i, p)) for i in 0:k-1) == -1
        @test length(f(p).exps) == (p - 1) ÷ k
    end
    @test EC(1) == 0 && EH(1) == 0
    @test_throws ArgumentError EC(4)              # not a cyclotomic integer
    @test_throws ArgumentError EH(9)
    @test_throws ArgumentError ED(7)              # 7 is not 1 mod 4
    @test all(conductor(ER(n)) == (mod(n, 4) == 1 ? abs(n) : 4abs(n))
      for n in [-7, -3, -2, -1, 2, 3, 5, 6, 13, 21, -15])

    # Int coefficients do not wrap
    @test_throws OverflowError Cyc(typemax(Int)) * E(3) * E(3)^2 * 2
    @test_throws ArgumentError E(0)
    @test_throws DivideError inv(zero(E(3)))
end

@testset "Cyclotomic Numbers: Large and BigInt Arguments" begin
    @test Cyc(typemin(Int)) == typemin(Int)
    @test Integer(Cyc(typemin(Int) + 1) - 1) === typemin(Int)
    @test ER(3^30 // 2^62) == 3^15 // 2^31
    @test ER(2^62 // 3^38) == 2^31 // 3^19
    @test_throws OverflowError ER(typemin(Int))
    @test all(galois(E(7)^3, k) == E(7)^mod(3k, 7)
      for k in [2^62 + 1, typemin(Int), big(10)^30, -1])

    # inverses of coefficients that do not fit into Rational{Int}
    for c in [Int128(2)^70, Int128(2)^70 // 3, big(2)^70]
        x = c * E(5) + 1
        @test x * inv(x) == 1
    end

    # an n of any Integer type
    @test E(big(5)) == E(5) && EB(big(5)) == EB(5)
    @test all(ER(big(n)) == ER(n) for n in -30:30)
    @test ER(big(12) // 5) == ER(12 // 5)
    @test ER(big(10)^40) == big(10)^20

    # the numerical value is a ComplexF64 for all coefficients
    @test all(ComplexF64(x) isa ComplexF64
      for x in [E(5), E(5) / 3, big(2) * E(5), Cyc(0), Cyc(big(3))])
    @test ComplexF64(inv(E(5) + 2)) ≈ 1 / (cispi(2/5) + 2)

    # `quadratic` does not square or factor large coefficients
    @test quadratic(4_000_000_000 * E(4)).display == "4000000000*Sqrt(-1)"
    @test quadratic(big(10)^30 * ER(5) + 1).b == big(10)^30
    @test quadratic(Cyc(big(2)^70)).a == big(2)^70
    @test all(Iterators.product(-30:30, -3:3, (-2, -1, 1, 3))) do (n, a, b)
        q = quadratic(a + b * ER(n))
        (q.a + q.b * ER(q.root)) / q.d == a + b * ER(n)
    end
    @test all(quadratic((a + b * ER(n)) / 2) ==
      (a = a, b = b, root = n, d = 2,
        quadratic((a + b * ER(n)) / 2)[(:atlas, :display)]...)
      for n in (-15, -7, -3, 5, 13, 21), a in (-3, 1), b in (-1, 5))

    # `//` with plain numbers, Bools, extreme powers
    @test E(3) // 2 == E(3) / 2 && 2 // E(3) == 2 * E(3)^2
    @test [E(3), E(4)] // 2 == [E(3) / 2, E(4) / 2]
    @test Cyc(true) + Cyc(true) == 2 && true * E(4) == E(4)
    @test E(5)^typemin(Int) == E(5)^2                # -2^63 = 2 mod 5
    @test conductor(3) == conductor(1 // 2) == 1

    # n must be a multiple of the conductor
    @test length(galoisOrbit(E(5), 20)) == 4
    @test_throws ArgumentError galoisOrbit(E(5), 4)
    @test_throws ArgumentError galoisOrbit([E(5), E(3)], 5)
    @test_throws ArgumentError coefficients(E(4), 0)
end

##  the parent table of the Zumbroich basis, computed: entry k+1 is E(n)^k,
##  inactive iff it is dead for some prime, with the parent of the first one
struct ZumbroichParent <: AbstractDict{Int, SparseVec{Int}}
    n::Int
end
deadprime(z::ZumbroichParent, k) =
  findfirst(((p, q, w),) -> OrbitAl.cyclotomics.isdead(k, p, q, w),
    OrbitAl.cyclotomics.pqw(z.n))
Base.haskey(z::ZumbroichParent, i::Int) = !isnothing(deadprime(z, i - 1))
function Base.getindex(z::ZumbroichParent, i::Int)
    p = OrbitAl.cyclotomics.pqw(z.n)[deadprime(z, i - 1)][1]
    ls = sort(collect(OrbitAl.cyclotomics.parent(z.n, i - 1, p)))
    return SparseVec(ls .+ 1, fill(-1, p - 1))
end

@testset "Cyclotomic Numbers: linear Union-Find" begin
    C = OrbitAl.cyclotomics
    for n in 1:200
        z = ZumbroichParent(n)
        # the active positions are the Zumbroich basis
        @test [k for k in 0:n-1 if !haskey(z, k + 1)] == zumbroichBase(n)
        # findroot is find on one root, find! is find on a dense vector
        @test all(0:n-1) do k
            v = OrbitAl.unionfind.find(z, SparseVec([k + 1], [1]))
            pos, ls = C.findroot(n, k)
            v.poss .- 1 == ls && all(==(pos ? 1 : -1), v.vals)
        end
        x = [mod(7k^2 + 3k, 11) - 5 for k in 0:n-1]
        v = OrbitAl.unionfind.find(z, SparseVec(x))
        @test C.find!(copy(x), n) == [v[i] for i in 1:n]
    end
    # inverses that overflow Rational{Int} are redone over Rational{BigInt}
    x = E(3) + 2E(25)^2 - Cyc(1//3) * E(75)^7 + 1
    @test x * inv(x) == 1
    @test eltype(inv(x).cofs) == Rational{BigInt}
end

@testset "Cyclotomic Numbers in several threads" begin
    f(ns) = [E(n)^(n - 1) + E(n) for n in ns]
    f(1:2)                        # compiled: the tasks start together
    ns = 1:1000
    ts = [Threads.@spawn f(ns) for _ in 1:16]
    xs = f(ns)
    @test all(t -> fetch(t) == xs, ts)
end
