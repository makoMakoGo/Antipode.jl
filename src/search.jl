# Only the work queue, cancellation flag and optional global budget are shared.
struct Schedule
    next::Threads.Atomic{Int}
    stopped::Threads.Atomic{Bool}
    used::Threads.Atomic{Int}
    limit::Int
    start::UInt64
    timeout::Float64
end
Schedule(limit, timeout) = Schedule(Threads.Atomic{Int}(1), Threads.Atomic{Bool}(false),
                                    Threads.Atomic{Int}(0), limit, time_ns(), timeout)

@inline function enter!(s, schedule, depth)
    if s.nodes % 1024 == 0
        schedule.stopped[] && return false
        (time_ns()-schedule.start)*1e-9 >= schedule.timeout && throw(Unresolved("time limit"))
    end
    if schedule.limit > 0 && Threads.atomic_add!(schedule.used, 1) >= schedule.limit
        throw(Unresolved("box limit"))
    end
    s.nodes += 1
    s.depth = max(s.depth, depth)
    return true
end

# A positive axis on the stack denotes a pending right sibling. Negative
# entries have already entered their right subtree. Both children are closed.
function traverse!(state, stats, schedule, levels, part)
    # The first d dense splits always visit axes 1 through d in order.
    # Recreate the path to this subtree. Its leftmost descendant owns
    # each shared ancestor, so the forest counts and budgets stay exact.
    for depth in 0:levels-1
        span = 1 << (levels-depth)
        if part % span == 0
            enter!(stats, schedule, depth) || return
            stats.splits += 1
        end
        child!(state, depth, depth+1, (part & (span >> 1)) != 0)
    end
    path = Int[]
    while true
        depth = levels + length(path)
        enter!(stats, schedule, depth) || return
        op, axis = assess!(state, depth)
        if op === :split
            stats.splits += 1
            push!(path, axis)
            child!(state, depth, axis, false)
            continue
        elseif op === :excluded
            stats.excluded += 1
        elseif op === :covered
            stats.covered += 1
        else
            @assert op === :root
        end
        while !isempty(path) && last(path) < 0
            pop!(path)
        end
        isempty(path) && return
        child!(state, levels+length(path)-1, last(path), true)
        path[end] = -last(path)
    end
end

# Bound the number of simultaneous Taylor workspaces using the same storage
# estimate as the serial method. Reducing concurrency preserves the method.
function taylor_capacity(f)
    f.m <= 128 && all(t -> mag(t.c) <= 0x1p350, f.terms) || return 0
    count, d = 1.0, f.n-1
    # Each map layer holds d independent polynomials instead of one potential.
    bytes = 56.0*d + 2 + (f isa TensorMap ? 16.0*d : 0.0)
    for i in 1:f.m
        count *= 1+d/i
        count*bytes*48 <= 384*1024^2 || return 0
    end
    return floor(Int, (384*1024^2)/(count*bytes*48))
end

function plan(f, method, threading)
    available = threading ? Threads.nthreads(:default) : 1
    sparse = method === :sparse || (method === :auto && f.n >= 5 && length(f.terms) <= 3*f.n)
    capacity = sparse ? 0 : taylor_capacity(f)
    if sparse || (method === :auto && capacity == 0)
        # Sparse searches reuse uniqueness regions within one chart.
        return nothing, 0, min(available, f.n)
    end
    method in (:auto, :taylor) && capacity > 0 ||
        throw(ArgumentError("choose :auto, :sparse, or :taylor for a form that fits the Taylor workspace"))
    workers = min(available, capacity)
    levels = 0
    while workers > 1 && levels < f.n-1 && f.n << levels < 4*workers
        levels += 1
    end
    return TaylorIndex(f.n-1, f.m), levels, min(workers, f.n << levels)
end

function search_job!(job, f, pivot, part, levels, index, tol, schedule)
    chart = Chart(f, pivot)
    threshold = 1/(64.0*Float64(f.m)^2*f.n*isqrt(f.n))
    if isnothing(index)
        state = SparseSearch(Isolator(chart, job.records, tol), threshold)
    else
        system = DenseSystem(index, f, chart)
        state = DenseSearch(Isolator(chart, job.records, tol, system), index, threshold)
    end
    traverse!(state, job, schedule, levels, part)
end

function worker!(jobs, f, levels, index, tol, schedule)
    while !schedule.stopped[]
        i = Threads.atomic_add!(schedule.next, 1)
        i > length(jobs) && return
        pivot, part = divrem(i-1, 1 << levels)
        try
            rounding(Float64) == RoundNearest && !Base.get_zero_subnormals() ||
                throw(Unresolved("worker requires round-to-nearest and gradual underflow"))
            search_job!(jobs[i], f, pivot+1, part, levels, index, tol, schedule)
        catch e
            schedule.stopped[] = true
            e isa Unresolved || rethrow()
            jobs[i].error = e.reason
        end
    end
end

function search(f, method, threading, tol, schedule)
    index, levels, workers = plan(f, method, threading)
    jobs = [SearchJob() for _ in 1:(f.n << levels)]
    if workers == 1
        worker!(jobs, f, levels, index, tol, schedule)
    else
        @sync for _ in 1:workers
            Threads.@spawn :default worker!(jobs, f, levels, index, tol, schedule)
        end
    end
    # Merge in chart and left-to-right DFS order, independent of completion order.
    records = Isolation[]
    chartnodes = zeros(Int, f.n)
    splits = excluded = covered = depth = 0
    reason = ""
    for (i,job) in pairs(jobs)
        chartnodes[((i-1) >> levels)+1] += job.nodes
        splits += job.splits
        excluded += job.excluded
        covered += job.covered
        depth = max(depth, job.depth)
        append!(records, job.records)
        isempty(reason) && (reason = job.error)
    end
    mode = isnothing(index) ? :sparse : :taylor
    stats = Statistics(mode, sum(chartnodes), splits, excluded, covered, depth, chartnodes, workers)
    return records, stats, reason
end

"""
    zeig(f, x; threading=true, tol=1e-8, maxboxes=0, timeout=Inf, method=:auto)
    zeig(A; kwargs...)
    zeig(g::AbstractVector, x; kwargs...)
    zeig(map::TensorMap; kwargs...)
    zeig(form::Form; kwargs...)

Enclose all real Z-eigenpairs of a real tensor, with one unit
representative per projective direction. For the opposite representative,
multiply the eigenvalue by (-1)^m. The accuracy target `tol` is an absolute
upper bound on each returned interval width. Arrays contract all indices
except the first. A vector g specifies the contraction directly. A scalar
form f specifies the symmetric case g = grad(f)/m.

By default, charts and independent dense subtrees run on Julia's worker pool.
Start Julia with `--threads=auto` or a worker count. Use `threading=false`
for serial search. Budgets apply to the entire solve across all workers.
`r.stats.workers` reports the number of search tasks scheduled.

The default chooses translated Taylor bounds for dense forms and interval
contraction for sparse or large forms. `maxboxes=0` leaves the search
unlimited. `timeout` is a cooperative time limit in seconds. An unfinished
search yields `:UNRESOLVED` with no eigenpairs. Check `iscomplete` first.
"""
function zeig(f::Union{Form,TensorMap}; threading::Bool=true, tol::Real=1e-8, maxboxes::Integer=0,
              timeout::Real=Inf, method::Symbol=:auto)
    isfinite(tol) && Float64(tol) > 0 || throw(ArgumentError("tol must be finite and positive"))
    maxboxes >= 0 && timeout >= 0 || throw(ArgumentError("negative search budget"))
    rounding(Float64) == RoundNearest && !Base.get_zero_subnormals() ||
        throw(ArgumentError("requires round-to-nearest and gradual underflow"))
    schedule = Schedule(Int(maxboxes), Float64(timeout))
    records, stats, reason = search(f, method, threading, Float64(tol), schedule)
    isempty(reason) || return Result(:UNRESOLVED, reason, Eigenpair[], records, stats)
    try
        @assert stats.nodes == 2*stats.splits + f.n == sum(stats.chartnodes)
        @assert stats.splits + f.n == stats.excluded + stats.covered + length(records)
        roots = identify(f, records, Float64(tol))
        return Result(:COMPLETE, "", roots, records, stats)
    catch e
        e isa Unresolved || rethrow()
        return Result(:UNRESOLVED, e.reason, Eigenpair[], records, stats)
    end
end
zeig(f::MP.AbstractPolynomialLike, x::AbstractVector; kwargs...) = zeig(Form(f,x); kwargs...)
zeig(g::AbstractVector, x::AbstractVector; kwargs...) = zeig(TensorMap(g,x); kwargs...)
zeig(A::AbstractArray{<:Real}; kwargs...) = zeig(array_input(A,false); kwargs...)
