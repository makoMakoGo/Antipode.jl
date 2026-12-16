# Scratch space is reused for every box in a chart. Newton iterates give
# candidate centers only. The interval calculation below decides inclusion.
struct Isolator{S}
    chart::Chart
    system::S
    records::Vector{Isolation}
    tol::Float64
    z::Vector{Float64}
    f::Vector{Float64}
    dq::Vector{Float64}
    w::Vector{Float64}
    A::Matrix{Float64}
    C::Matrix{Float64}
    F::Box
    J::Matrix{Interval}
    aux::Box
    point::Box
    image::Box
    temp::Box
    outer::Box
    inner::Box
end
function Isolator(chart, records, tol, system=chart)
    d = length(chart.free)
    box() = zeros(Interval, d)
    Isolator(chart, system, records, tol, zeros(d), zeros(d), zeros(d), zeros(d),
             zeros(d,d), zeros(d,d), box(), zeros(Interval,d,d), box(),
             box(), box(), box(), box(), box())
end

# Small dense inverse with partial pivoting. Any finite preconditioner is
# permissible, since the subsequent bounds include the full residual I-CJ.
function precondition!(s::Isolator)
    A, C = s.A, s.C
    equations!(s.f, A, s.dq, s.system, s.z)
    fill!(C, 0.0)
    d = length(s.z)
    @inbounds for i in 1:d
        C[i,i] = 1.0
    end
    @inbounds for i in 1:d
        k = i
        for j in i+1:d
            abs(A[j,i]) > abs(A[k,i]) && (k = j)
        end
        r = 1.0/A[k,i]
        isfinite(r) || return false
        for j in 1:d
            if k != i
                A[i,j], A[k,j] = A[k,j], A[i,j]
                C[i,j], C[k,j] = C[k,j], C[i,j]
            end
            A[i,j] *= r
            C[i,j] *= r
        end
        for l in 1:d
            i == l && continue
            t = A[l,i]
            for j in 1:d
                A[l,j] -= t*A[i,j]
                C[l,j] -= t*C[i,j]
            end
        end
    end
    return all(isfinite, C)
end

function krawczyk!(s::Isolator, X::Box)
    # K(X) = z - C F(z) + (I - C [J](X)) (X - z).
    # z can be off-center. Take the larger radius in each coordinate.
    d = length(X)
    @inbounds for i in 1:d
        z = s.z[i]
        z in X[i] || throw(Unresolved("center outside test region"))
        s.point[i] = point(z)
        s.w[i] = up(max(z-X[i].lo, X[i].hi-z))
    end
    equations!(s.F, nothing, s.aux, s.system, s.point)
    equations!(nothing, s.J, s.aux, s.system, X)
    interior = true
    @inbounds for i in 1:d
        p = s.point[i]
        r = 0.0
        for j in 1:d
            p -= s.F[j]*s.C[i,j]
            b = point(Float64(i == j))
            for k in 1:d
                iszero(s.C[i,k]) || (b -= s.J[k,j]*s.C[i,k])
            end
            r = up(r + up(mag(b)*s.w[j]))
        end
        s.image[i] = p + Interval(-r,r)
        interior &= strict(s.image[i], X[i])
    end
    return interior
end

function intersect_box!(X, Y)
    for i in eachindex(X,Y)
        X[i] = intersect_iv(X[i], Y[i])
        isempty(X[i]) && return false
    end
    return true
end

function save!(s::Isolator, U::Box, I::Box)
    # Refinement changes only the enclosure, never the uniqueness region.
    Y = copy(I)
    last = width(Y)
    for _ in 1:12
        last <= min(2e-14, s.tol*0.01) && break
        s.z .= mid.(Y)
        precondition!(s) || break
        krawczyk!(s, Y)
        intersect_box!(Y, s.image) || throw(Unresolved("inconsistent root refinement"))
        now = width(Y)
        now >= 0.92*last && break
        last = now
    end
    inside(Y, U) || throw(Unresolved("inconsistent isolating region"))
    inner = fill(point(1.0), length(Y)+1)
    outer = copy(inner)
    inner[s.chart.free] = Y
    outer[s.chart.free] = U
    push!(s.records, Isolation(s.chart.pivot, inner, outer))
    return :root
end

function around!(X::Box, z, h)
    for i in eachindex(X)
        X[i] = Interval(down(z[i]-h), up(z[i]+h))
    end
end

function nearby!(s::Isolator, X::Box, inflate::Bool)
    z = s.z
    z .= mid.(X)
    s.w .= max.(0.75 .* width.(X), 2e-12)
    for _ in 1:12
        precondition!(s) || return false
        delta = 0.0
        @inbounds for i in eachindex(z)
            t = 0.0
            for j in eachindex(z)
                t += s.C[i,j]*s.f[j]
            end
            z[i] -= t
            abs(z[i]-mid(X[i])) <= s.w[i] || return false
            delta = max(delta, abs(t))
        end
        delta < 1e-14 && break
    end
    largest = 0.0
    for i in eachindex(X)
        t = max(2e-10, up(max(z[i]-X[i].lo, X[i].hi-z[i])))
        s.outer[i] = Interval(down(z[i]-t), up(z[i]+t))
        largest = max(largest, t)
    end
    inside(X, s.outer) && krawczyk!(s, s.outer) || return false
    copyto!(s.inner, s.image)
    for h in (1e-10, 1e-9, 4e-9)
        around!(s.temp, z, h)
        if inside(s.temp, s.outer) && krawczyk!(s, s.temp)
            intersect_box!(s.inner, s.image) || throw(Unresolved("inconsistent inclusions"))
            break
        end
    end
    if inflate && largest < 0.05
        for h in (max(2*largest, 0.001), max(4*largest, 0.01), 0.05)
            around!(s.temp, z, h)
            inside(s.outer, s.temp) && krawczyk!(s, s.temp) || break
            copyto!(s.outer, s.temp)
        end
    end
    save!(s, s.outer, s.inner)
    return true
end

function excludes_zero!(s, X)
    equations!(s.F, nothing, s.aux, s.system, X)
    return any(away, s.F)
end

# The small-box fallback tests a covering cube and its enlargement. A
# boundary zero can be strictly interior in the enlarged region.
function cube_test!(s, X, depth)
    h = min(1.0, up(0.5*width(X)))
    iszero(width(X)) && (h = ldexp(1.0, -min(50, 1+depth÷length(X))))
    h = max(h, eps(Float64))
    for i in eachindex(X)
        c = clamp(mid(X[i]), -1+h, 1-h)
        s.z[i] = c
        lo = max(-1.0, min(X[i].lo, down(c-h)))
        hi = min(1.0, max(X[i].hi, up(c+h)))
        s.temp[i] = Interval(lo, hi)
        t = up(2*max(c-lo, hi-c))
        s.outer[i] = Interval(down(c-t), up(c+t))
    end
    inside(X, s.temp) && inside(s.temp, s.outer) || throw(Unresolved("invalid covering cube"))
    excludes_zero!(s, s.temp) && return :excluded
    precondition!(s) || return :split
    krawczyk!(s, s.temp)
    any(i -> disjoint(s.temp[i], s.image[i]), eachindex(X)) && return :excluded
    krawczyk!(s, s.outer) || return :split
    return save!(s, s.outer, s.image)
end
