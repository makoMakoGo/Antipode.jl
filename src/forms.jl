struct Term
    c::Interval
    powers::Vector{Int}
end

"""
    Form(n, terms)
    Form(f, x)
    Form(A)

A nonzero real homogeneous form of order at least 3 in at least 2 variables.
Each entry of `terms` is a pair `(coefficient, exponents)` in the polynomial,
including multinomial factors. Like terms are summed exactly before conversion
to enclosing binary64 endpoints. Floating inputs denote their stored values.
The vector `x` specifies the order of the variables, even if some are absent.
A dense array `A` must be symmetric.
"""
struct Form
    n::Int
    m::Int
    terms::Vector{Term}
    function Form(n::Integer, terms)
        n >= 2 || throw(ArgumentError("at least two variables are required"))
        coeff = Dict{Vector{Int},Rational{BigInt}}()
        for (v, powers) in terms
            a = Int[p for p in powers]
            length(a) == n && all(>=(0), a) || throw(ArgumentError("invalid exponents"))
            v isa Union{Integer,Rational,AbstractFloat} && isfinite(v) ||
                throw(ArgumentError("expected finite integer, rational or floating coefficients"))
            coeff[a] = get(coeff, a, 0) + Rational{BigInt}(v)
        end
        ts = [Term(bracket(c), a) for (a,c) in coeff if !iszero(c)]
        isempty(ts) && throw(ArgumentError("the zero form has infinitely many directions"))
        sort!(ts, by = t -> t.powers)
        m = sum(widen, ts[1].powers)
        3 <= m <= min(Int64(2)^53, typemax(Int)) || throw(ArgumentError("unsupported order $m"))
        all(t -> sum(widen, t.powers) == m, ts) || throw(ArgumentError("expected a homogeneous form"))
        new(n, m, ts)
    end
end

function bracket(c::Rational{BigInt})
    v = Float64(c)
    isfinite(v) || throw(ArgumentError("coefficient outside binary64 range"))
    z = Rational{BigInt}(v)
    x = Interval(z > c ? prevfloat(v) : v, z < c ? nextfloat(v) : v)
    isfinite(mag(x)) && x.lo <= c <= x.hi || throw(ArgumentError("coefficient not enclosed"))
    return x
end

function Form(f::MP.AbstractPolynomialLike, x::AbstractVector)
    allunique(x) || throw(ArgumentError("duplicate variables"))
    function term(t)
        a = [MP.degree(t, v) for v in x]
        sum(a) == MP.degree(t) || throw(ArgumentError("a variable of the form is missing"))
        return MP.coefficient(t), a
    end
    return Form(length(x), (term(t) for t in MP.terms(f)))
end

function Form(A::AbstractArray{<:Real})
    Base.require_one_based_indexing(A)
    m = ndims(A)
    n = size(A, 1)
    m >= 3 && n >= 2 && all(==(n), size(A)) || throw(ArgumentError("expected an n × ⋯ × n tensor"))
    # Count permutations directly. This also checks symmetry without a tolerance.
    entries = Dict{Tuple{Vararg{Int}},Tuple{eltype(A),Int}}()
    a = zeros(Int, n)
    for index in CartesianIndices(A)
        fill!(a, 0)
        for i in Tuple(index)
            a[i] += 1
        end
        key = Tuple(a)
        c, count = get(entries, key, (A[index], 0))
        isfinite(c) || throw(ArgumentError("expected finite tensor entries"))
        c == A[index] || throw(ArgumentError("tensor must be symmetric"))
        entries[key] = (c, count + 1)
    end
    return Form(n, ((Rational{BigInt}(c)*r, powers) for (powers,(c,r)) in entries if !iszero(c)))
end

struct Isolation
    pivot::Int
    inner::Box
    outer::Box
end

struct Eigenpair
    value::Interval
    vector::Box
    record::Int
end

# The stacks, counters and records of each search job are private.
mutable struct SearchJob
    records::Vector{Isolation}
    nodes::Int
    splits::Int
    excluded::Int
    covered::Int
    depth::Int
    error::String
end
SearchJob() = SearchJob(Isolation[], 0, 0, 0, 0, 0, "")

struct Statistics
    method::Symbol
    nodes::Int
    splits::Int
    excluded::Int
    covered::Int
    depth::Int
    chartnodes::Vector{Int}
    workers::Int
end

struct Result
    status::Symbol
    reason::String
    roots::Vector{Eigenpair}
    records::Vector{Isolation}
    stats::Statistics
end

"""Whether every chart has been covered and all real directions have been identified."""
iscomplete(r::Result) = r.status === :COMPLETE

"""Return certified eigenpair intervals, one per real line. Raise on an unresolved search."""
function enclosures(r::Result)
    iscomplete(r) || throw(ArgumentError("no complete list available ($(r.reason))"))
    return r.roots
end

"""Midpoint eigenvalues for the representatives returned by `eigenvectors`."""
eigenvalues(r::Result) = [mid(v.value) for v in enclosures(r)]

"""Matrix of midpoint representatives. Each column corresponds to one eigenvalue."""
eigenvectors(r::Result) = stack(mid.(v.vector) for v in enclosures(r))

function Base.show(io::IO, r::Result)
    print(io, "Antipode ", r.status, " (", r.stats.nodes, " boxes, ", r.stats.method, ")")
    iscomplete(r) ? print(io, ", ", length(r.roots), " real eigendirections") : print(io, ", ", r.reason)
end
