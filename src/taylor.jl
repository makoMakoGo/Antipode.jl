# A graded total-degree basis. parent removes the last factor of a monomial
# and raise[k,i] appends variable i to term k. The first entry is 1.
struct TaylorIndex
    d::Int
    m::Int
    parent::Vector{Int}
    axis::Vector{Int}
    raise::Matrix{Int}
    gain::Matrix{Float64}
    repeat_p::Vector{Vector{Tuple{Int,Int}}}
    repeat_q::Vector{Vector{Tuple{Int,Int}}}
    P::Int  # number of terms of degree ≤ m-1
    Q::Int  # number of terms of degree ≤ m-2
    low::Int  # number of terms of degree ≤ 2
end

function TaylorIndex(d, m)
    L, P, Q = (binomial(d+r, r) for r in (m, m-1, m-2))
    parent = zeros(Int,L)
    axis = zeros(Int,L)
    raise = zeros(Int,P,d)
    gain = ones(P,d)
    count = 1
    first = 1
    for _ in 1:m
        level = first:count
        first = count+1
        for k in level, j in max(1,axis[k]):d
            count += 1
            raise[k,j] = count
            parent[count], axis[count] = k, j
        end
        for k in level, j in 1:d
            if j < axis[k]
                raise[k,j] = raise[raise[parent[k],j],axis[k]]
            end
            if k != 1
                gain[k,j] = gain[parent[k],j] + (axis[k] == j)
            end
        end
    end
    @assert count == L
    # Extra Pascal passes for terms containing repeated factors.
    steps(j, last) = [(k,raise[k,j]) for pass in 1:m-1 for k in last:-1:1 if gain[k,j] > pass]
    return TaylorIndex(d,m,parent,axis,raise,gain,
                       [steps(j,P) for j in 1:d], [steps(j,Q) for j in 1:d],
                       P,Q,binomial(d+2,2))
end

struct Jet{P}
    c::Vector{Float64}
    w::Vector{Float64}
    p::P  # scalar potential or one column per free output
    q::Box
end

function Jet(ix, f::Form, chart)
    p = zeros(Interval,length(ix.parent))
    q = zeros(Interval,ix.P)
    for t in f.terms
        k = 1
        for (i,j) in pairs(chart.free), _ in 1:t.powers[j]
            k = ix.raise[k,i]
        end
        p[k] = t.c
        b = t.powers[chart.pivot]
        b > 0 && (q[k] = t.c*Float64(b))
    end
    return Jet(zeros(ix.d), ones(ix.d), p, q)
end
function Jet(ix, f::TensorMap, chart)
    g = zeros(Interval,ix.P,ix.d)
    q = zeros(Interval,ix.P)
    function fill_component!(v,terms)
        for t in terms
            k = 1
            for (i,e) in t.factors, _ in 1:e
                k = ix.raise[k,i]
            end
            # With fixed degree the dropped pivot exponent is unique.
            v[k] = t.c
        end
    end
    for i in 1:ix.d
        fill_component!(view(g,:,i),chart.g[i])
    end
    fill_component!(q,chart.q)
    return Jet(zeros(ix.d),ones(ix.d),g,q)
end

@inline component(x::Jet{Box},ix,k,i) = x.p[ix.raise[k,i]]*ix.gain[k,i]
@inline component(x::Jet{Matrix{Interval}},ix,k,i) = x.p[k,i]

Base.copy(x::Jet) = Jet(copy(x.c), copy(x.w), copy(x.p), copy(x.q))

# Translation uses dyadic shifts. Every intermediate coefficient remains an
# enclosure. The top homogeneous part was copied once per depth and is fixed.
# For a finite binary64 t, eps*max(abs(t),floatmin) is at least
# the spacing to its next larger neighbor, even at zero. Fusing the
# addition makes this an outward bound without a separate tiny product.
@inline function inflate_ulp(t::Float64)
    a = abs(t)
    return fma(eps(Float64), ifelse(a > floatmin(Float64), a, floatmin(Float64)), t)
end

@inline function fused_iv(a::Interval, k::Float64, b::Interval)
    x = ifelse(k < 0, b.hi, b.lo)
    y = ifelse(k < 0, b.lo, b.hi)
    return Interval(-inflate_ulp(fma(-k, x, -a.lo)), inflate_ulp(fma(k, y, a.hi)))
end
@inline axpy_iv(a,k,b) = (iszero(b) || iszero(k)) ? a : fused_iv(a,k,b)

# A polynomial of degree m-1 uses the same Pascal passes as q.
@inline function shift_component!(y, x, ix, j, t)
    @inbounds for k in ix.Q:-1:1
        y[k] = axpy_iv(x[k], t, y[ix.raise[k,j]])
    end
    @inbounds for (i,k) in ix.repeat_q[j]
        y[i] = axpy_iv(y[i], t, y[k])
    end
end

function translate!(y::Jet, x::Jet, ix::TaylorIndex, j, right)
    copyto!(y.c, x.c)
    copyto!(y.w, x.w)
    y.w[j] *= 0.5
    t = right ? y.w[j] : -y.w[j]
    y.c[j] += t
    if x.p isa Box
        @inbounds for k in ix.P:-1:1
            y.p[k] = axpy_iv(x.p[k], t, y.p[ix.raise[k,j]])
        end
        @inbounds for (i,k) in ix.repeat_p[j]
            y.p[i] = axpy_iv(y.p[i], t, y.p[k])
        end
    else
        for i in 1:ix.d
            shift_component!(view(y.p,:,i),view(x.p,:,i),ix,j,t)
        end
    end
    shift_component!(y.q,x.q,ix,j,t)
    return nothing
end

# Bound the highest degree part of q once per width profile. The multilinear
# terms take their extrema at vertices. A Walsh transform evaluates all
# vertices at once. For many variables use a monomial bound instead.
struct PivotBound
    cache::Vector{Float64}
    vertex::Box
end
function PivotBound(ix::TaylorIndex, top::Jet)
    count = 0
    if ix.d <= 14 && ix.m-1 <= ix.d
        for k in ix.Q+1:ix.P
            iszero(top.q[k]) && continue
            mask = 0
            i = k
            while i > 1
                mask |= 1 << (ix.axis[i]-1)
                i = ix.parent[i]
            end
            count += count_ones(mask) == ix.m-1
        end
    end
    len = count >= 2 ? 1 << ix.d : 0
    return PivotBound(fill(-1.0,len), zeros(Interval,len))
end

function vertex_bound!(V, ix, q, profile)
    fill!(V, zero(Interval))
    rest = zero(Interval)
    for k in ix.Q+1:ix.P
        iszero(q[k]) && continue
        mask, parity, scale = 0, 0, 1.0
        j = k
        while j > 1
            bit = 1 << (ix.axis[j]-1)
            mask |= bit
            parity ⊻= bit
            (bit & profile) != 0 && (scale *= 0.5)
            j = ix.parent[j]
        end
        v = q[k]*scale
        if count_ones(mask) == ix.m-1
            V[mask+1] += v
        elseif parity == 0
            rest += Interval(min(0.0,v.lo), max(0.0,v.hi))
        else
            rest += Interval(-mag(v), mag(v))
        end
    end
    for bit in ix.d-1:-1:0
        step = 1 << bit
        for first in 1:2*step:length(V), i in first:first+step-1
            a, b = V[i], V[i+step]
            V[i], V[i+step] = a+b, a-b
        end
    end
    cap = 0.0
    for v in V
        cap = max(cap, mag(v+rest))
    end
    return cap
end

function top_bound!(p::PivotBound, ix, x::Jet, radii)
    if isempty(p.cache)
        r = 0.0
        @inbounds for k in ix.Q+1:ix.P
            r = up(r + up(mag(x.q[k])*radii[k]))
        end
        return r
    end
    h = maximum(x.w)
    profile = 0
    for i in eachindex(x.w)
        x.w[i] == h && continue
        @assert 2*x.w[i] == h
        profile |= 1 << (i-1)
    end
    if p.cache[profile+1] < 0.0
        p.cache[profile+1] = vertex_bound!(p.vertex, ix, x.q, profile)
    end
    r = p.cache[profile+1]
    for _ in 1:ix.m-1
        r = up(r*h)
    end
    return r
end
