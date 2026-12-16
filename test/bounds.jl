# Test arithmetic against exact rational endpoints, including subnormals.
@testset "Outward rounding" begin
    vals = [0.0, -0.0, nextfloat(0.0), -nextfloat(0.0), floatmin(Float64),
            -floatmin(Float64), 2.0^-90, 0.1, -0.7, 1.0, -2.0, 1e100]
    for x in vals
        @test AP.up(x) === nextfloat(x)
        @test AP.down(x) === prevfloat(x)
        @test AP.inflate_ulp(x) >= nextfloat(x)
        for y in vals
            a,b = AP.point(x), AP.point(y)
            @test Q(x)+Q(y) in a+b
            @test Q(x)-Q(y) in a-b
            @test Q(x)*Q(y) in a*b
            for z in (0.0, -0.5, 0.9, 32767.0)
                @test Q(x)+Q(y)*Q(z) in AP.fused_iv(a,z,b)
            end
            if !iszero(y)
                @test Q(x)/Q(y) in a/b
            end
        end
    end
end

@testset "Quadratic contraction preserves possible roots" begin
    # Construct exact dyadic polynomials with a specified root t.
    for t in -1.0:0.125:1.0, a in (-2.0,0.0,3.0), b in (-3.0,0.0,2.0)
        c = -(a*t+b)*t
        g = AP.Quadratic(AP.point(a),AP.point(b),AP.point(c))
        @test t in AP.narrow(g,AP.Interval(-1,1))
        h = AP.Quadratic(AP.Interval(a-0.125,a),AP.Interval(b,b+0.375),AP.point(c))
        @test t in AP.narrow(h,AP.Interval(t-0.25,t+0.25))
    end
end

# Taylor coefficients are tested against the binomial formula for each
# monomial of f, with no use of the translation algorithm.
function exponents(ix, k)
    a = zeros(Int,ix.d)
    while k > 1
        a[ix.axis[k]] += 1
        k = ix.parent[k]
    end
    return a
end
function exact_coefficient(terms, chart, center, a)
    p, q = Q(0), Q(0)
    for (c,b) in terms
        v = Q(c)
        for (k,j) in pairs(chart.free)
            if b[j] < a[k]
                v = Q(0)
                break
            end
            v *= binomial(b[j],a[k])*Q(center[k])^(b[j]-a[k])
        end
        p += v
        q += b[chart.pivot]*v
    end
    return p,q
end

@testset "Translated jets and differential enclosures" begin
    terms = [(2//3,(6,0,0)),(-3//7,(1,2,3)), (5//11,(0,4,2)), (4//5,(2,1,3))]
    f = Form(3,terms)
    ix = AP.TaylorIndex(2,6)
    for pivot in 1:3
        chart = AP.Chart(f,pivot)
        system = AP.DenseSystem(ix,f,chart)
        x = copy(system.top)
        for (axis,right) in [(1,false),(2,true),(2,true),(1,true),(1,false)]
            y = copy(system.top)
            AP.translate!(y, x, ix, axis, right)
            for k in eachindex(y.p)
                p,q = exact_coefficient(terms,chart,y.c,exponents(ix,k))
                @test p in y.p[k]
                k <= ix.P && @test q in y.q[k]
            end
            # Compare independently assembled interval gradients and Jacobians.
            function eval_at(eq)
                F, J, aux = zeros(AP.Interval,2), zeros(AP.Interval,2,2), zeros(AP.Interval,2)
                AP.equations!(F,J,aux,eq,AP.point.(y.c))
                return [F;vec(J)]
            end
            @test all(!AP.disjoint(a,b) for (a,b) in zip(eval_at(chart),eval_at(system)))
            x = y
        end
    end
end
