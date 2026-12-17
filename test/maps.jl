@testset "First-index contraction and general homogeneous maps" begin
    @var x y z
    g = [x^2,2*x*y+y^2,z^2]
    A = zeros(Int,3,3,3)
    A[1,1,1] = A[2,2,2] = A[3,3,3] = 1
    A[2,1,2] = 2
    expected = [(1,b,c) for b in (0,-1) for c in (0,1)]
    append!(expected, [(0,1,0),(0,1,1),(0,0,1)])
    for method in (:taylor,:sparse)
        r = zeig(A;method)
        check_result(r,3,7)
        @test signature(r) == signature(zeig(g,[x,y,z];method,threading=false))
        @test signature(r) == signature(zeig(permutedims(A,(1,3,2));method))
        for v in expected
            matches = filter(r.roots) do root
                rec = r.records[root.record]
                d = v[rec.pivot]
                d != 0 && all(v[i]//d in rec.inner[i] for i in 1:3)
            end
            @test length(matches) == 1
            a = only(matches)
            @test 1//sum(abs2,v) in AP.square(a.value)
            @test sign(AP.mid(a.value)) == v[r.records[a.record].pivot]
        end
        rot = [-(x^2+y^2)*y,(x^2+y^2)*x]
        empty = zeig(rot,[x,y];method)
        check_result(empty,2,0)
        @test !iscomplete(zeig(rot,[x,y];method,timeout=0))
        skew = zeig([-(x^2+y^2+z^2)*y,(x^2+y^2+z^2)*x,0],[x,y,z];method)
        check_result(skew,3,1)
        @test 0 in only(skew.roots).value
        @test 1 in only(skew.roots).vector[3]
        @test !iscomplete(zeig([x^2,x*y],[x,y];method,maxboxes=64))
    end
    @test_throws ArgumentError TensorMap([x^2,y^3],[x,y])
    @test_throws ArgumentError TensorMap([x^2,y^2],[x,z])
    @test_throws ArgumentError TensorMap([x,y],[x,y])
    @test_throws ArgumentError TensorMap([x^2],[x,y])
    @test_throws ArgumentError TensorMap(2,[(3,1,(0,2))])
    @test_throws ArgumentError TensorMap(2,[(1,1,(1,1)),(1,-1,(1,1))])
end

@testset "Translated component coefficients and nonsymmetric Jacobians" begin
    rows = [[(1//3,(2,1,1)),(5//7,(0,4,0))], [(-1//2,(0,1,3))], [(1//9,(4,0,0))]]
    f = TensorMap(3,((i,c,b) for (i,row) in pairs(rows) for (c,b) in row))
    ix = AP.TaylorIndex(2,5)
    for pivot in 1:3
        chart = AP.Chart(f,pivot)
        system = AP.DenseSystem(ix,f,chart)
        x = copy(system.top)
        for (axis,right) in [(1,false),(2,true),(1,true),(2,false)]
            y = copy(system.top)
            AP.translate!(y,x,ix,axis,right)
            for k in 1:ix.P, (i,j) in pairs([chart.free; pivot])
                a = exponents(ix,k)
                c,_ = exact_coefficient(rows[j],chart,y.c,a)
                @test c in (j == pivot ? y.q[k] : y.p[k,i])
            end
            function evaluate_at(eq)
                F,J,dq = zeros(AP.Interval,2),zeros(AP.Interval,2,2),zeros(AP.Interval,2)
                AP.equations!(F,J,dq,eq,AP.point.(y.c))
                return [F;vec(J)]
            end
            @test all(!AP.disjoint(a,b) for (a,b) in zip(evaluate_at(chart),evaluate_at(system)))
            x = y
        end
    end
end
