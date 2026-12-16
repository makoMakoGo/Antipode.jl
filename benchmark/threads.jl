# Run once per Julia pool size. Input files use the Section 5 JSON schema.
include("solve.jl")

function time_search(f)
    t = time_ns()
    r = zeig(f)
    return r, (time_ns()-t)*1e-9
end

function run_threads(out, warmup, inputs)
    BLAS.set_num_threads(1)
    mkpath(out)
    check, warmup_seconds = time_search(loadform(warmup))
    @assert iscomplete(check)
    threads = Threads.nthreads(:default)
    for file in inputs
        f = loadform(file)
        GC.gc()
        r, seconds = time_search(f)
        name = splitext(basename(file))[1]
        println(name, "    pool=", threads, "    tasks=", r.stats.workers,
                "    ", seconds, " s    ", r)
        flush(stdout)
        record = (; name, version=string(pkgversion(Antipode)), julia=string(VERSION),
                  cpu=Sys.cpu_info()[1].model, threads, workers=r.stats.workers,
                  warmup_seconds, seconds, native=archive(r), reason=r.reason)
        write(joinpath(out, basename(file)), JSON.json(record))
    end
end

run_threads(ARGS[1], ARGS[2], ARGS[3:end])
