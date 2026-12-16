function signature(r)
    s = r.stats
    roots = [(p.record, p.value, p.vector) for p in enclosures(r)]
    records = [(a.pivot, a.inner, a.outer) for a in r.records]
    return (roots, records, s.method, s.nodes, s.splits, s.covered, s.excluded,
            s.chartnodes, s.depth)
end

@testset "Threaded search and deterministic reduction" begin
    @var x[1:6]
    f = sum(x[1:3].^4)
    g = sum(i*x[i]^3 for i in 1:6) + 30*sum(x[i]^2*x[i+1] for i in 1:5)
    dense = Form(f,x[1:3])
    sparse = Form(g,x)
    for form in (dense, sparse)
        serial = zeig(form; threading=false)
        @test serial.stats.workers == 1
        expected = signature(serial)
        parallel = zeig(form)
        @test (parallel.stats.workers > 1) == (Threads.nthreads(:default) > 1)
        @test isequal(signature(parallel), expected)
        @test isequal(signature(zeig(form; threading=true)), expected)
        @test isequal(signature(zeig(form; maxboxes=serial.stats.nodes)), expected)
        for limit in (1, 7, serial.stats.nodes-1)
            r = zeig(form; maxboxes=limit)
            @test !iscomplete(r) && isempty(r.roots)
            @test r.reason == "box limit"
            @test r.stats.nodes == sum(r.stats.chartnodes) == limit
        end
        expired = zeig(form; timeout=0)
        @test !iscomplete(expired) && expired.reason == "time limit"
        @test expired.stats.nodes == 0
    end

    @test isequal(signature(zeig(f,x[1:3]; threading=false)), signature(zeig(dense)))
    A = zeros(Int,2,2,2)
    A[1,2,2] = A[2,1,2] = A[2,2,1] = 1
    @test isequal(signature(zeig(A; threading=false)), signature(zeig(A)))
    @test !iscomplete(zeig(sum(x[1:3].^2)^2,x[1:3]; maxboxes=10_000))

    # Concurrent calls must not share quotas, isolation records or cancellation.
    a = Threads.@spawn zeig(sparse; maxboxes=5)
    b = Threads.@spawn zeig(dense)
    @test fetch(a).reason == "box limit"
    @test isequal(signature(fetch(b)), signature(zeig(dense; threading=false)))
end
