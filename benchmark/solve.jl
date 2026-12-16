# One fresh single-threaded Julia process, the same warm-up as Section 5.
using Antipode
push!(LOAD_PATH, @__DIR__)
import JSON
using LinearAlgebra

function loadform(path)
    input = JSON.parsefile(path)
    exact(c) = parse(Rational{BigInt}, replace(c, "/" => "//"))
    return Form(input.n, ((exact(t.c), Vector{Int}(t.powers)) for t in input.terms))
end

function measure(f::Form)
    t = time_ns()
    r = zeig(f; threading=false)
    return r, (time_ns()-t)*1e-9
end

# Convert the one-based Julia records to the zero-based archive schema
# expected by the independent integer checker. This is outside the timing.
iv(x) = (; Lo=x.lo, Hi=x.hi)
function archive(r)
    s = r.stats
    roots = [(; Record=a.record-1, V=iv.(a.vector), Lambda=iv(a.value)) for a in r.roots]
    records = [(; Pivot=a.pivot-1, Inner=iv.(a.inner), Outer=iv.(a.outer)) for a in r.records]
    return (; Status=string(r.status), K=length(roots), Roots=roots, Records=records,
            Nodes=s.nodes, ChartNodes=s.chartnodes, Splits=s.splits, Excluded=s.excluded,
            Covered=s.covered, Depth=s.depth, Backend=string(s.method))
end

function main()
    BLAS.set_num_threads(1)
    @assert Threads.nthreads() == BLAS.get_num_threads() == 1
    version = "Antipode.jl $(pkgversion(Antipode)) / Julia $(VERSION)"
    warm, target = loadform("warm.json"), loadform("target.json")
    check, warmup_seconds = measure(warm)
    @assert iscomplete(check)
    write("ready", version)
    r, seconds = measure(target)
    vectors = iscomplete(r) ? collect(eachcol(eigenvectors(r))) : Vector{Float64}[]
    values = iscomplete(r) ? eigenvalues(r) : Float64[]
    answer = (; version, cpu=Sys.cpu_info()[1].model, warmup_seconds, seconds,
              vectors, eigenvalues=values, error=r.reason, native=archive(r))
    write("answer.json", JSON.json(answer))
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
