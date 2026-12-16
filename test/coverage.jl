# Exercise the actual branching logic against known rational projective
# zeros. For each chart check every exclusion and every retained parent point,
# including points belonging to both children or to several charts.
function domain(s::AP.DenseSearch, depth)
    x = s.layers[depth+1]
    return [AP.Interval(c-w,c+w) for (c,w) in zip(x.c,x.w)]
end
domain(s::AP.SparseSearch, depth) = copy(s.layers[depth+1])

function audit_tree!(s, zeros_in_chart, depth=0)
    X = domain(s,depth)
    free = s.iso.chart.free
    contained(v,B) = all(v[k] in B[i] for (i,k) in pairs(free))
    before = [v for v in zeros_in_chart if contained(v,X)]
    op, k = AP.assess!(s,depth)
    if op == :split
        AP.child!(s,depth,k,false)
        left = domain(s,depth+1)
        audit_tree!(s,zeros_in_chart,depth+1)
        AP.child!(s,depth,k,true)
        right = domain(s,depth+1)
        @test all(v -> contained(v,left) || contained(v,right), before)
        audit_tree!(s,zeros_in_chart,depth+1)
    elseif op == :excluded
        @test isempty(before)
    elseif op == :root
        a = last(s.iso.records)
        agrees(v) = all(v[i] in a.inner[i] for i in eachindex(v))
        @test count(agrees, zeros_in_chart) == 1
        @test all(agrees, before)
    else
        @test op == :covered
        for v in before
            @test any(a -> all(v[i] in a.inner[i] for i in eachindex(v)), s.iso.records)
        end
    end
end

@testset "Every node of two known forests" begin
    for (m,n) in [(3,4),(4,3)]
        @var x[1:n]
        H = [(i==j ? 1 : 0) - 2//n for i in 1:n, j in 1:n]
        f = Form(sum(sum(H[i,j]*x[j] for j in 1:n)^m for i in 1:n),x)
        entries = isodd(m) ? (0:1) : (-1:1)
        lines = [[sum(H[i,j]*v[j] for j in 1:n) for i in 1:n]
                 for v in Iterators.product(ntuple(_ -> entries, n)...)]
        ix = AP.TaylorIndex(n-1,m)
        threshold = 1/(64.0*m^2*n*isqrt(n))
        for pivot in 1:n
            known = unique([Q.(v)./v[pivot] for v in lines if v[pivot] != 0])
            chart = AP.Chart(f,pivot)
            sys = AP.DenseSystem(ix,f,chart)
            a = AP.Isolator(chart,AP.Isolation[],1e-8,sys)
            b = AP.Isolator(chart,AP.Isolation[],1e-8)
            audit_tree!(AP.DenseSearch(a,ix,threshold),known)
            audit_tree!(AP.SparseSearch(b,threshold),known)
        end
    end
end
