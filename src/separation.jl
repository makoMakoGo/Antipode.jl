# Enclose yᵀ F(c + w .* u) on [-1,1]^d. The test is independent of
# how y was found. Its entries are integers of magnitude at most 32767.
struct SignTest
    pivot::PivotBound
    b::Box
    radii::Vector{Float64}
    linear::Box
    fixed::Vector{Float64}
    spare::Vector{Float64}
end
function SignTest(ix, top)
    SignTest(PivotBound(ix,top), zeros(Interval,ix.P), ones(ix.P),
             zeros(Interval,ix.d), zeros(ix.d), zeros(ix.d))
end

function remainder_bound!(test, x, ix)
    r = test.radii
    @inbounds for k in 2:ix.P
        t = r[ix.parent[k]]*x.w[ix.axis[k]]
        # Degree-one and degree-two dyadic products are exact. Higher
        # degrees only enter an absolute bound and are rounded upwards.
        r[k] = k <= ix.low ? t : up(t)
    end
    return top_bound!(test.pivot, ix, x, r)
end

function sign_proof!(test::SignTest, y, x::Jet, ix::TaylorIndex, cap, margin, G)
    b = test.b
    yc, yw = zero(Interval), 0.0
    @inbounds for i in eachindex(y)
        yc = axpy_iv(yc, y[i], point(x.c[i]))
        yw = up(yw + up(abs(y[i])*x.w[i]))
    end
    margin > yw*cap || return false
    # Coefficients through degree m-1 of yᵀg - (yᵀc + yᵀt)q.
    # gain[k,i]*y[i] is an exactly representable integer.
    @inbounds for k in 1:ix.P
        b[k] = (-yc)*x.q[k]
    end
    @inbounds for i in eachindex(y)
        iszero(y[i]) && continue
        # The coefficients of degree m-1 in each component are fixed.
        # They are already enclosed and stored contiguously by column.
        for k in ix.Q+1:ix.P
            b[k] = fused_iv(b[k], y[i], G[k,i])
        end
        for k in 1:ix.Q
            if x.p isa Box
                b[k] = fused_iv(b[k], ix.gain[k,i]*y[i], x.p[ix.raise[k,i]])
            else
                b[k] = fused_iv(b[k], y[i], x.p[k,i])
            end
        end
        for k in 1:ix.Q
            j = ix.raise[k,i]
            b[j] = axpy_iv(b[j], -y[i], x.q[k])
        end
    end
    away(b[1]) || return false
    sign = b[1].hi < 0 ? -1.0 : 1.0
    @inbounds for k in 2:ix.P
        b[k] = b[k]*(sign*test.radii[k])
    end
    # The missing degree-m term is -(yᵀt) q_{m-1}(t).
    tail = up(yw*cap)
    @inbounds for k in ix.low+1:ix.P
        tail = up(tail + mag(b[k]))
    end
    base = down(distance0(b[1]) - tail)
    lower = base
    @inbounds for k in 2:ix.low
        if k > ix.d+1 && ix.parent[k] == ix.axis[k]+1
            lower = down(lower + min(0.0, b[k].lo))
        else
            lower = down(lower - mag(b[k]))
        end
    end
    return lower > 0.0 || face_proof!(test, ix, base)
end

function face_proof!(test, ix, base)
    b, fixed, linear, spare = test.b, test.fixed, test.linear, test.spare
    # Fix coordinates that are monotone for the quadratic part. The tail
    # bound in base still applies on the original box.
    @inbounds for i in 1:ix.d
        variation = 0.0
        for j in 1:ix.d
            v = mag(b[ix.raise[j+1,i]])
            variation = up(variation + (i == j ? 2*v : v))
        end
        linear[i] = b[i+1]
        fixed[i] = linear[i].lo > variation ? -1.0 : linear[i].hi < -variation ? 1.0 : 0.0
    end
    a = point(base)
    @inbounds for i in 1:ix.d
        fi = fixed[i]
        fi != 0 && (a = axpy_iv(a, fi, linear[i]))
        for j in i:ix.d
            fj = fixed[j]
            q = b[ix.raise[j+1,i]]
            if fi != 0 && fj != 0
                a = axpy_iv(a, fi*fj, q)
            elseif fj != 0
                linear[i] = axpy_iv(linear[i], fj, q)
            elseif fi != 0
                linear[j] = axpy_iv(linear[j], fi, q)
            elseif i == j
                a += Interval(min(0.0,q.lo), max(0.0,q.hi))
            else
                a += Interval(-mag(q),mag(q))
            end
        end
    end
    lower = a.lo
    @inbounds for i in 1:ix.d
        fixed[i] == 0 && (lower = down(lower - mag(linear[i])))
        spare[i] = fixed[i] == 0 ? distance0(linear[i]) : 0.0
    end
    lower > 0 && return true
    # For |u|,|v| ≤ 1, u + v + uv ≥ -1. Use only the portion of each
    # coefficient known to have the required sign. Never spend it twice.
    @inbounds for i in 1:ix.d
        spare[i] > 0 || continue
        for j in i+1:ix.d
            spare[j] > 0 || continue
            q = b[ix.raise[j+1,i]]
            equal = (linear[i].lo > 0) == (linear[j].lo > 0)
            amount = min(spare[i], spare[j], equal ? q.lo : -q.hi)
            amount > 0 || continue
            lower = down(lower + 2*amount)
            spare[i] = max(0.0, down(spare[i]-amount))
            spare[j] = max(0.0, down(spare[j]-amount))
            spare[i] == 0 && break
        end
    end
    return lower > 0
end

struct DenseSearch{J<:Jet}
    iso::Isolator{DenseSystem{J}}
    ix::TaylorIndex
    layers::Vector{J}
    proposal::Proposal
    test::SignTest
    box::Box
    threshold::Float64
end
function DenseSearch(s, ix, threshold)
    x = s.system.top
    DenseSearch(s, ix, [x], Proposal(ix.d,x), SignTest(ix,x), zeros(Interval,ix.d), threshold)
end

function assess!(state::DenseSearch, depth::Int)
    ix, p, s = state.ix, state.proposal, state.iso
    d = ix.d
    depth < d && return :split, depth+1
    x = state.layers[depth+1]
    project!(p, x, ix)
    cap = -1.0
    margin = margin!(p, x)
    if margin > 0
        cap = remainder_bound!(state.test, x, ix)
        sign_proof!(state.test, p.y, x, ix, cap, margin, s.system.coeffs) && return :excluded, 0
    end
    if depth > 5*d
        regularize!(p, x)
        margin = margin!(p, x)
        if margin > 0
            cap < 0 && (cap = remainder_bound!(state.test, x, ix))
            sign_proof!(state.test, p.y, x, ix, cap, margin, s.system.coeffs) && return :excluded, 0
        end
    end
    axis = longest_axis(p, x.w)
    if depth >= 7*d
        X = state.box
        for i in eachindex(X)
            X[i] = Interval(x.c[i]-x.w[i], x.c[i]+x.w[i])
        end
        if x.w[axis] <= state.threshold
            op = cube_test!(s, X, depth)
            op !== :split && return op, 0
        elseif depth >= 12*d && excludes_zero!(s, X)
            return :excluded, 0
        end
        nearby!(s, X, false) && return :root, 0
        x.w[axis] > eps(Float64) || throw(Unresolved("dyadic precision exhausted"))
    end
    return :split, axis
end

function child!(state::DenseSearch, depth, axis, right)
    layers = state.layers
    length(layers) == depth+1 && push!(layers, copy(layers[1]))
    translate!(layers[depth+2], layers[depth+1], state.ix, axis, right)
end
