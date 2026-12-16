# Closed binary64 intervals for the projective solver. Every operation used in
# a proof rounds outwards. In particular the FMA in a translated Taylor jet
# is a single correctly rounded operation. Do not use @fastmath in this file.
struct Unresolved <: Exception
    reason::String
end

struct Interval
    lo::Float64
    hi::Float64
end
const Box = Vector{Interval}
point(x) = Interval(x, x)
Base.zero(::Type{Interval}) = point(0.0)
Base.iszero(x::Interval) = iszero(x.lo) & iszero(x.hi)
Base.show(io::IO, x::Interval) = print(io, '[', x.lo, ", ", x.hi, ']')
Base.in(t::Real, x::Interval) = x.lo <= t <= x.hi
mid(x::Interval) = x.lo + (x.hi - x.lo) * 0.5
width(x::Interval) = x.hi - x.lo
width(X::Box) = maximum(width, X)
mag(x::Interval) = max(abs(x.lo), abs(x.hi))
distance0(x::Interval) = max(0.0, x.lo, -x.hi)
away(x::Interval) = (x.lo > 0.0) | (x.hi < 0.0)
inside(x::Interval, y::Interval) = y.lo <= x.lo && x.hi <= y.hi
inside(X::Box, Y::Box) = all(i -> inside(X[i], Y[i]), eachindex(X, Y))
strict(x::Interval, y::Interval) = y.lo < x.lo && x.hi < y.hi
disjoint(x::Interval, y::Interval) = x.lo > y.hi || y.lo > x.hi
intersect_iv(x::Interval, y::Interval) = Interval(max(x.lo, y.lo), min(x.hi, y.hi))
Base.isempty(x::Interval) = x.lo > x.hi

# Both signed zeros have the same positive successor.
@inline function successor(x::Float64)
    bits = reinterpret(UInt64, x)
    step = UInt64(1) - ((bits >> 63) << 1)
    return reinterpret(Float64, ifelse(x == 0.0, UInt64(1), bits + step))
end
@inline function up(x::Float64)
    abs(x) < floatmax(Float64) || throw(Unresolved("interval overflow"))
    return successor(x)
end
down(x) = -up(-x)
Base.:-(a::Interval) = Interval(-a.hi, -a.lo)
@inline function Base.:+(a::Interval, b::Interval)
    iszero(a) && return b
    iszero(b) && return a
    return Interval(down(a.lo + b.lo), up(a.hi + b.hi))
end
@inline function Base.:-(a::Interval, b::Interval)
    iszero(a) && return -b
    iszero(b) && return a
    return Interval(down(a.lo - b.hi), up(a.hi - b.lo))
end
@inline function Base.:*(a::Interval, k::Float64)
    (iszero(k) || iszero(a)) && return zero(Interval)
    k == 1.0 && return a
    x, y = k > 0 ? (a.lo, a.hi) : (a.hi, a.lo)
    return Interval(down(x*k), up(y*k))
end
@inline function Base.:*(a::Interval, b::Interval)
    (iszero(a) || iszero(b)) && return zero(Interval)
    w, x, y, z = a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi
    return Interval(down(min(w,x,y,z)), up(max(w,x,y,z)))
end
@inline function Base.:/(a::Interval, b::Interval)
    away(b) || throw(DomainError(b, "division by an interval containing zero"))
    if b.hi < 0
        a, b = -a, -b
    end
    # Avoid forming a possibly infinite reciprocal for a subnormal divisor.
    lo = a.lo / (a.lo < 0 ? b.lo : b.hi)
    hi = a.hi / (a.hi > 0 ? b.lo : b.hi)
    return Interval(prevfloat(lo), nextfloat(hi))
end
@inline function square(x::Interval)
    iszero(x) && return x
    return Interval(max(0.0, down(distance0(x)^2)), up(mag(x)^2))
end
@inline function power(x::Interval, k::Int)
    k == 0 && return point(1.0)
    k == 1 && return x
    k == 2 && return square(x)
    acc = point(1.0)
    while k > 0
        isodd(k) && (acc = acc*x)
        k >>= 1
        k > 0 && (x = square(x))
    end
    return acc
end
@inline function power(x::Float64, k::Int)
    k == 1 && return x
    k == 2 && return x*x
    k == 3 && return x*x*x
    return x^k
end
