using Antipode
using Test

const AP = Antipode
const Q = Rational{BigInt}

function check_result(r, n, k)
    @test iscomplete(r)
    @test length(enclosures(r)) == k
    @test size(eigenvectors(r)) == (n,k)
    @test length(eigenvalues(r)) == k
    @test all(x -> sum(abs2,x) ≈ 1, eachcol(eigenvectors(r)))
    @test all(p -> max(AP.width(p.value), AP.width(p.vector)) <= 1e-8, enclosures(r))
    s = r.stats
    @test s.nodes == sum(s.chartnodes) == 2*s.splits+n
    @test s.splits+n == length(r.records)+s.covered+s.excluded
    @test all(a -> AP.inside(a.inner, a.outer), r.records)
    for (i,a) in pairs(r.roots), b in r.roots[1:i-1]
        @test AP.separate(r.records[a.record], r.records[b.record])
    end
end

@testset "Representatives, boundary roots, repeated eigenvalues" begin
    @var x[1:3]
    f = sum(x.^4)
    r = zeig(f,x)
    check_result(r,3,13)
    @test length(r.records) == 48
    @test [count(a -> 1//j in a.value, enclosures(r)) for j in 1:3] == [3,6,4]
    for p in enclosures(r)
        @test p.vector[r.records[p.record].pivot].lo > 0
    end
    sparse = zeig(Form(f,x); method=:sparse)
    check_result(sparse,3,13)
    @test sort(eigenvalues(r)) ≈ sort(eigenvalues(sparse))
    @test occursin("COMPLETE", string(r))
end

@testset "Odd order and zero eigenvalue" begin
    @var x[1:2]
    r = zeig(3*x[1]*x[2]^2,x)
    check_result(r,2,3)
    @test count(p -> 0 in p.value, r.roots) == 1
    for (v, λ) in zip(eachcol(eigenvectors(r)), eigenvalues(r))
        for s in (1,-1)
            a,b = s .* v
            @test maximum(abs.([b^2,2*a*b] - (s*λ) .* [a,b])) < 1e-12
        end
    end
    A = zeros(Int,2,2,2)
    A[1,2,2] = A[2,1,2] = A[2,2,1] = 1
    @test eigenvectors(zeig(A)) ≈ eigenvectors(r)
    A[2,1,2] = 2
    @test_throws ArgumentError Form(A)
    check_result(zeig(A),2,3)
end

@testset "Orders, dimensions and representations" begin
    for (m,n,k) in [(3,4,15),(3,5,31),(5,3,7),(6,3,13),(9,2,3),(10,2,4)]
        @var x[1:n]
        check_result(zeig(sum(x.^m),x),n,k)
    end
    @var z[1:6]
    f = sum(i*z[i]^3 for i in 1:6) + 30*sum(z[i]^2*z[i+1] for i in 1:5)
    r = zeig(f,z)
    check_result(r,6,19)
    @test r.stats.method == :sparse
    for (v, λ) in zip(eachcol(eigenvectors(r)), eigenvalues(r))
        g = collect(1:6) .* v.^2
        g[1:5] .+= 20 .* v[1:5] .* v[2:6]
        g[2:6] .+= 10 .* v[1:5].^2
        @test maximum(abs.(g - λ.*v)) < 1e-10
    end
    @var y[1:3]
    for (c,k) in [(1//10,1),(4//5,5)]
        g = y[1]^3 + y[1]*(y[2]^2+y[3]^2) + c*(y[2]^3+y[3]^3)
        check_result(zeig(g,y),3,k)
        check_result(zeig(g,y;method=:sparse),3,k)
    end
    # Exercise a large support dimension without building a Bernstein grid.
    large = Form(50, [(1, [i == 1 ? 3 : 0 for i=1:50])])
    @test !iscomplete(zeig(large; maxboxes=1))
end

@testset "Input semantics and incomplete results" begin
    f = Form(2, [(1//3,(3,0)),(1//6,(3,0)),(1//10,(0,3))])
    @test f.terms[2].c == AP.point(0.5)
    a = f.terms[1].c
    @test Q(a.lo) < 1//10 < Q(a.hi)
    @test nextfloat(a.lo) == a.hi
    @test Form(2, [(0.1, (3,0))]).terms[1].c == AP.point(0.1)
    @var x[1:3]
    @test_throws ArgumentError Form(x[1]^3+x[2]^2,x)
    @test_throws ArgumentError Form(x[1]^3+x[3]^3,x[1:2])
    @test_throws ArgumentError Form(x[1]^3,[x[1],x[1]])
    @test_throws ArgumentError Form(2, [(1,(3,0)), (-1,(3,0))])
    @test_throws ArgumentError Form(2, [(Inf,(3,0))])
    @test_throws ArgumentError Form(2, [(1,(4,-1))])
    @test_throws ArgumentError zeig(zeros(2,3,2))
    @test_throws ArgumentError zeig(f;tol=0)
    @test_throws ArgumentError zeig(f;method=:unknown)
    @test_throws ArgumentError zeig(f;maxboxes=-1)
    unit = sum(x.^4)
    for r in (zeig(unit,x;maxboxes=2), zeig(unit,x;timeout=0),
              zeig(unit,x;tol=1e-25), zeig(sum(x.^2)^2,x;maxboxes=500))
        @test r.status == :UNRESOLVED
        @test !isempty(r.reason)
        @test isempty(r.roots)
        @test_throws ArgumentError eigenvalues(r)
        @test_throws ArgumentError eigenvectors(r)
        @test_throws ArgumentError enclosures(r)
    end
end

@testset "Exact directions after a rational Householder reflection" begin
    @var x[1:3]
    # H = I - (2/3)11ᵀ. All 13 projective representatives H*v are rational
    # before normalization, so containment can be checked without a tolerance.
    H = [(i == j ? 1//3 : -2//3) for i in 1:3, j in 1:3]
    y = [sum(H[i,j]*x[j] for j in 1:3) for i in 1:3]
    r = zeig(sum(y.^4),x)
    check_result(r,3,13)
    matched = Set{Int}()
    for v in Iterators.product(-1:1, -1:1, -1:1)
        first = findfirst(!iszero,v)
        (isnothing(first) || v[first] < 0) && continue
        u = [sum(H[i,j]*v[j] for j in 1:3) for i in 1:3]
        k = count(!iszero,v)
        candidates = Int[]
        for (i,p) in pairs(r.roots)
            a = r.records[p.record]
            t = u[a.pivot]
            if t != 0 && all(u[j]/t in a.inner[j] for j in 1:3)
                @test 1//k in p.value
                push!(candidates,i)
            end
        end
        @test length(candidates) == 1
        union!(matched, candidates)
    end
    @test length(matched) == 13
end

include("bounds.jl")
include("coverage.jl")
include("threading.jl")
include("maps.jl")
