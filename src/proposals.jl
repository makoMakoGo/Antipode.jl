# Floating-point proposals carry no logical weight. The integer direction
# they select must pass a fresh interval test for yᵀ(g - z q).
struct Proposal
    f::Vector{Float64}
    J::Matrix{Float64}
    y::Vector{Float64}
    h::Vector{Float64}
    inv::Vector{Float64}
    M::Matrix{Float64}
    reg::Float64
    guard::Float64
end
function Proposal(d, top)
    scale = sum(mag, top.p)
    reg = 0.5*(scale/length(top.p))^2
    Proposal(zeros(d), zeros(d,d), zeros(d), zeros(d), zeros(d), zeros(d,d),
             reg, 32768*(1e-14*scale + sum(width,top.p)))
end

@inline function column_dot(J, j, y)
    v = 0.0
    @inbounds @simd for i in eachindex(y)
        v += J[i,j]*y[i]
    end
    return v
end

function project!(p::Proposal, x::Jet, ix::TaylorIndex)
    f, J, y = p.f, p.J, p.y
    q0 = mid(x.q[1])
    @inbounds for j in eachindex(y)
        f[j] = mid(component(x,ix,1,j)) - x.c[j]*q0
        qj = mid(x.q[j+1])
        for i in eachindex(y)
            t = mid(component(x,ix,j+1,i))
            J[i,j] = (i == j ? t-q0 : t) - x.c[i]*qj
        end
        norm2 = 0.0
        @simd for i in eachindex(y)
            norm2 += J[i,j]^2
        end
        p.inv[j] = 1/(norm2 + 1e-260)
        p.h[j] = 0.0
        y[j] = f[j]
    end
    # Two projected coordinate sweeps on min ||F(c) + J(c) h|| with |h| ≤ w.
    @inbounds for pass in 1:2, k in eachindex(y)
        j = pass == 1 ? k : length(y)+1-k
        old = p.h[j]
        h = clamp(old-column_dot(J,j,y)*p.inv[j], -x.w[j], x.w[j])
        p.h[j] = h
        @simd for i in eachindex(y)
            y[i] = muladd(J[i,j], h-old, y[i])
        end
    end
    return nothing
end

# A second candidate for small boxes uses a regularized normal equation.
function regularize!(p::Proposal, x::Jet)
    J, M, y = p.J, p.M, p.y
    reg = p.reg*sum(abs2,x.w)^2 + 1e-250
    fill!(M, 0.0)
    d = length(y)
    @inbounds for k in 1:d
        w = x.w[k]^2
        for j in 1:d
            r = J[j,k]*w
            @simd for i in 1:d
                M[i,j] = muladd(r, J[i,k], M[i,j])
            end
        end
    end
    copyto!(y, p.f)
    @inbounds for i in 1:d
        p.inv[i] = 1/(M[i,i]+reg)
        for j in i+1:d
            r = p.inv[i]*M[j,i]
            y[j] -= r*y[i]
            for k in i+1:d
                M[j,k] -= r*M[i,k]
            end
        end
    end
    @inbounds for i in d:-1:1
        v = y[i]
        for j in i+1:d
            v -= M[i,j]*y[j]
        end
        y[i] = p.inv[i]*v
    end
    return nothing
end

# Reject unpromising candidates cheaply. A rejected proposal leads to
# another test or a split, never to exclusion.
function margin!(p::Proposal, x::Jet)
    y = p.y
    peak = maximum(abs,y)
    1e-240 < peak < 1e240 || return -Inf
    scale = 32767/peak
    value, cost = 0.0, 0.0
    @inbounds for i in eachindex(y)
        y[i] = round(y[i]*scale)
        value += y[i]*p.f[i]
    end
    @inbounds for j in eachindex(y)
        cost += abs(column_dot(p.J,j,y))*x.w[j]
    end
    return abs(value) - cost - p.guard
end

function longest_axis(p::Proposal, w)
    h, best, axis = maximum(w), -1.0, argmax(w)
    for i in eachindex(w)
        w[i] == h || continue
        score = abs(column_dot(p.J,i,p.f))
        if score > best
            best, axis = score, i
        end
    end
    return axis
end
