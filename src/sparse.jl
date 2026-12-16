# A necessary condition for 0 ∈ a t² + b t + c on t ≥ 0 is that the
# lower envelope is nonpositive and the upper envelope nonnegative.
struct Quadratic
    a::Interval
    b::Interval
    c::Interval
end
Quadratic(c=zero(Interval)) = Quadratic(zero(Interval), zero(Interval), c)
const EMPTY = Interval(Inf, -Inf)

function nonpositive(a::Float64, b::Float64, c::Float64, x::Interval)
    isempty(x) && return x
    if iszero(a)
        iszero(b) && return c <= 0 ? x : EMPTY
        t = -c/b
        return b > 0 ? Interval(x.lo, min(x.hi, nextfloat(t))) :
                       Interval(max(x.lo, prevfloat(t)), x.hi)
    end
    a > 0 && b >= 0 && c > 0 && return EMPTY
    a < 0 && b <= 0 && c <= 0 && return x
    D = square(point(b)) - point(a)*point(c)*4.0
    D.hi < 0 && return a < 0 ? x : EMPTY
    a < 0 && D.lo <= 0 && return x
    r = Interval(max(0.0, down(sqrt(max(0.0, D.lo)))), up(sqrt(D.hi)))
    t = (point(-b) + (b >= 0 ? -r : r))*0.5
    u = t/point(a)
    v = away(t) ? point(c)/t : (point(-b) + (b >= 0 ? r : -r))*0.5/point(a)
    if (a > 0) == (b < 0)
        u, v = v, u
    end
    a > 0 && return intersect_iv(x, Interval(u.lo,v.hi))
    # For a concave quadratic keep both feasible rays when both survive.
    x.lo > u.hi && return Interval(max(x.lo,v.lo), x.hi)
    x.hi < v.lo && return Interval(x.lo, min(x.hi,u.hi))
    return x
end

@inline function feasible(y, a, b, c)
    return nonpositive(-a.hi, -b.hi, -c.hi, nonpositive(a.lo, b.lo, c.lo, y))
end

function narrow(g::Quadratic, x::Interval)
    a, b, c = g.a, g.b, g.c
    if mag(a) < 1e-280
        c += a*square(x)
        a = zero(Interval)
    end
    if iszero(a)
        away(b) && return intersect_iv(x, (-c)/b)
        iszero(b) && return away(c) ? EMPTY : x
    end
    right = feasible(Interval(max(0.0,x.lo),x.hi), a, b, c)
    left = feasible(Interval(max(0.0,-x.hi),-x.lo), a, -b, c)
    isempty(left) && return right
    isempty(right) && return -left
    return Interval(-left.hi, right.hi)
end

# Collect powers of coordinate k. The remaining factors are evaluated on
# their intervals. Optional transformations subtract z_i*q or cancel z_i
# in g_i/z_i, the latter only if its interval excludes zero.
function collect_quadratic(g::Quadratic, poly, k, X, multiply=0, divide=0)
    a, b, c = g.a, g.b, g.c
    @inbounds for term in poly
        v = term.c
        exponent = 0
        cancelled = false
        for (i, e) in term.factors
            if i == divide
                e -= 1
                cancelled = true
            end
            if i == k
                exponent = e
            elseif e > 0
                v *= power(X[i], e)
            end
        end
        divide > 0 && !cancelled && (v /= X[divide])
        if multiply > 0
            if multiply == k
                exponent += 1
            else
                v *= X[multiply]
            end
            v = -v
        end
        if exponent == 0
            c += v
        elseif exponent == 1
            b += v
        else
            a += exponent == 2 ? v : v*power(X[k], exponent-2)
        end
    end
    return Quadratic(a,b,c)
end

struct SparseSearch
    iso::Isolator{Chart}
    layers::Vector{Box}
    gbox::Box
    deps::Vector{Vector{Int}}
    qaxes::Vector{Int}
    firstrecord::Int
    threshold::Float64
end
function SparseSearch(s::Isolator, threshold)
    d = length(s.chart.free)
    active(poly) = sort!(unique!([i for t in poly for (i,_) in t.factors]))
    qaxes = active(s.chart.q)
    deps = [sort!(union(active(s.chart.g[i]), [i], qaxes)) for i in 1:d]
    SparseSearch(s, [fill(Interval(-1,1),d)], zeros(Interval,d), deps, qaxes,
                 length(s.records)+1, threshold)
end

function sweep!(state::SparseSearch, X::Box, reverse::Bool)
    chart, G = state.iso.chart, state.gbox
    mu = evaluate(chart.q, X)
    for i in eachindex(G)
        G[i] = evaluate(chart.g[i], X)
        if away(X[i])
            mu = intersect_iv(mu, G[i]/X[i])
            isempty(mu) && return false
        end
    end
    for i in eachindex(X)
        if away(mu)
            X[i] = intersect_iv(X[i], G[i]/mu)
            isempty(X[i]) && return false
        elseif away(G[i]-X[i]*mu)
            return false
        end
    end
    for k in state.qaxes
        q = collect_quadratic(Quadratic(-mu), chart.q, k, X)
        X[k] = narrow(q, X[k])
        isempty(X[k]) && return false
    end
    for j in eachindex(X)
        i = reverse ? length(X)+1-j : j
        for k in state.deps[i]
            width(X[k]) < 1e-13 && continue
            g = collect_quadratic(Quadratic(), chart.g[i], k, X)
            q = i == k ? Quadratic(g.a, g.b-mu, g.c) : Quadratic(g.a, g.b, g.c-X[i]*mu)
            X[k] = narrow(q, X[k])
            isempty(X[k]) && return false
            direct = collect_quadratic(g, chart.q, k, X, i)
            X[k] = narrow(direct, X[k])
            isempty(X[k]) && return false
            if i != k && distance0(X[i]) > 1e-64
                quotient = collect_quadratic(Quadratic(-mu), chart.g[i], k, X, 0, i)
                X[k] = narrow(quotient, X[k])
                isempty(X[k]) && return false
            end
        end
    end
    return true
end

function contract!(state, X)
    before = sum(width, X)
    for pass in 1:6
        sweep!(state, X, iseven(pass)) || return false
        after = sum(width, X)
        after >= 0.995*before && break
        before = after
    end
    return true
end

# One preconditioned interval Gauss-Seidel pass on C[J](X)(x-z) = -CF(z).
function gauss_seidel!(s::Isolator, X)
    @inbounds for i in eachindex(X)
        rhs, diag = zero(Interval), zero(Interval)
        for k in eachindex(X)
            rhs -= s.F[k]*s.C[i,k]
        end
        for j in eachindex(X)
            a = zero(Interval)
            for k in eachindex(X)
                a += s.J[k,j]*s.C[i,k]
            end
            if i == j
                diag = a
            else
                rhs -= a*(X[j]-s.point[j])
            end
        end
        if away(diag)
            X[i] = intersect_iv(X[i], s.point[i] + rhs/diag)
            isempty(X[i]) && return false
        elseif away(rhs-diag*(X[i]-s.point[i]))
            return false
        end
    end
    return true
end

function covered(state::SparseSearch, X)
    s = state.iso
    for index in length(s.records):-1:state.firstrecord
        U = s.records[index].outer
        all(i -> inside(X[i],U[s.chart.free[i]]), eachindex(X)) && return true
    end
    return false
end

function split_axis!(state::SparseSearch, X)
    s = state.iso
    h = width(X)
    s.z .= mid.(X)
    equations!(s.f, s.A, s.dq, s.chart, s.z)
    d, axis, best = length(X), 1, -1.0
    for k in eachindex(X)
        b = width(X[k])
        (b < h/64 || (b < h && b/2 <= state.threshold)) && continue
        impact = d*0.5*h*abs(s.dq[k])
        for term in s.chart.q, (i, e) in term.factors
            i == k && e >= 2 && (impact += 0.5*d*b*mag(term.c))
        end
        for i in eachindex(X)
            impact += abs(s.A[i,k])
        end
        score = b*(impact+1e-12)
        if score >= best
            axis, best = k, score
        end
    end
    return axis
end

function assess!(state::SparseSearch, depth::Int)
    X = state.layers[depth+1]
    s = state.iso
    contract!(state, X) || return :excluded, 0
    if width(X) <= 0.25
        covered(state, X) && return :covered, 0
        s.z .= mid.(X)
        if precondition!(s)
            krawczyk!(s, X) && return save!(s, X, s.image), 0
            intersect_box!(X, s.image) && gauss_seidel!(s, X) || return :excluded, 0
        end
        width(X) < 0.1 && nearby!(s, X, true) && return :root, 0
    end
    if width(X)/2 <= state.threshold
        op = cube_test!(s, X, depth)
        op !== :split && return op, 0
    end
    return :split, split_axis!(state, X)
end

function child!(state::SparseSearch, depth, k, right)
    layers = state.layers
    length(layers) == depth+1 && push!(layers, similar(layers[1]))
    Y = copyto!(layers[depth+2], layers[depth+1])
    x = Y[k]
    # Offset the first cut to avoid duplicating every coordinate-plane root.
    t = x.lo == -1 && x.hi == 1 ? 0.03125 : mid(x)
    x.lo < t < x.hi || throw(Unresolved("no representable interior midpoint"))
    Y[k] = right ? Interval(t,x.hi) : Interval(x.lo,t)
    return nothing
end
