# Set coordinate j to one and retain the others in their original order.
# The chart system is grad(p)(z) - z*q(z) where p = f|_{x_j=1}
# and q = (∂_j f)|_{x_j=1}. This is m times the normalized system.
struct Monomial
    c::Interval
    factors::Vector{Tuple{Int,Int}}
end

struct Chart
    pivot::Int
    free::Vector{Int}
    g::Vector{Vector{Monomial}}
    q::Vector{Monomial}
end

function Chart(f::Form, j::Int)
    free = [i for i in 1:f.n if i != j]
    g = [Monomial[] for _ in free]
    q = Monomial[]
    for t in f.terms
        a = t.powers
        factors = [(k, a[i]) for (k,i) in pairs(free) if a[i] > 0]
        if a[j] > 0
            push!(q, Monomial(t.c * Float64(a[j]), factors))
        end
        for (i,b) in factors
            rest = [(k, e - (k == i)) for (k,e) in factors if k != i || e > 1]
            push!(g[i], Monomial(t.c * Float64(b), rest))
        end
    end
    return Chart(j, free, g, q)
end

# Independent output polynomials for general tensors. No gradient is taken.
function Chart(f::TensorMap, j::Int)
    free = [i for i in 1:f.n if i != j]
    components = [Monomial[] for _ in 1:f.n]
    for t in f.terms
        factors = [(k,t.powers[i]) for (k,i) in pairs(free) if t.powers[i] > 0]
        push!(components[t.row], Monomial(t.c, factors))
    end
    return Chart(j, free, components[free], components[j])
end

coefficient(t::Monomial, ::Type{Float64}) = mid(t.c)
coefficient(t::Monomial, ::Type{Interval}) = t.c

@inline function monomial(t::Monomial, x::Vector{T}, derivative::Int) where T
    v = coefficient(t, T)
    @inbounds for (i,e) in t.factors
        if i == derivative
            v *= Float64(e)
            e -= 1
        end
        e == 0 || (v *= power(x[i], e))
    end
    return v
end

@inline function evaluate(g, x::Vector{T}, gradient=nothing) where T
    v = zero(T)
    for t in g
        v += monomial(t, x, 0)
        if gradient !== nothing
            @inbounds for (i,_) in t.factors
                gradient[i] += monomial(t, x, i)
            end
        end
    end
    return v
end

function equations!(F, J, dq, chart::Chart, x)
    if J !== nothing
        fill!(J, zero(eltype(x)))
        fill!(dq, zero(eltype(x)))
    end
    q = evaluate(chart.q, x, J === nothing ? nothing : dq)
    @inbounds for i in eachindex(x)
        gi = evaluate(chart.g[i], x, J === nothing ? nothing : view(J,i,:))
        F === nothing || (F[i] = gi - x[i]*q)
        if J !== nothing
            for k in eachindex(x)
                J[i,k] -= x[i]*dq[k]
            end
            J[i,i] -= q
        end
    end
    return nothing
end

# Two homogeneous representatives are distinct if a 2 × 2 minor excludes zero.
function separate(a::Isolation, b::Isolation)
    t = b.inner[a.pivot]
    return any(i -> disjoint(a.inner[i]*t, b.inner[i]), eachindex(a.inner))
end

# A coordinate change proves equality only in a certified uniqueness region.
function same(a::Isolation, b::Isolation)
    t = a.inner[b.pivot]
    away(t) || return false
    return all(i -> i == b.pivot || inside(a.inner[i]/t, b.outer[i]), eachindex(a.inner))
end

function recover(f, r::Isolation, index::Int, tol::Float64)
    norm2 = sum(square, r.inner)
    len = Interval(down(sqrt(norm2.lo)), up(sqrt(norm2.hi)))
    x = [v/len for v in r.inner]
    value = zero(Interval)
    for term in f.terms
        t = term.c
        for (k,p) in pairs(term.powers)
            p == 0 || (t *= power(x[k], p))
        end
        value += (term isa MapTerm ? x[term.row]*t : t)
    end
    up(max(width(value), width(x))) <= tol || throw(Unresolved("insufficient precision for tol"))
    return Eigenpair(value, x, index)
end

function identify(f, records, tol)
    roots = Eigenpair[]
    for (i,a) in pairs(records)
        seen = false
        for root in roots
            b = records[root.record]
            separate(a, b) && continue
            same(a, b) || same(b, a) || throw(Unresolved("ambiguous projective identification"))
            seen = true
            break
        end
        seen || push!(roots, recover(f, a, i, tol))
    end
    f isa Form && isempty(roots) && throw(Unresolved("no isolated direction"))
    return roots
end
