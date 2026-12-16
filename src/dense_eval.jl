# Many Newton and Krawczyk evaluations use the same gradient polynomials.
# Form all monomials once per point or box and reuse them in every row.
struct DenseSystem
    index::TaylorIndex
    top::Jet
    coeffs::Matrix{Interval}
    approx::Matrix{Float64}
    values::Box
    centers::Vector{Float64}
end

function DenseSystem(ix, f, chart)
    top = Jet(ix,f,chart)
    G = zeros(Interval, ix.P, ix.d+1)
    for j in 1:ix.d, k in 1:ix.P
        G[k,j] = top.p[ix.raise[k,j]]*ix.gain[k,j]
    end
    G[:,end] .= top.q
    DenseSystem(ix, top, G, mid.(G), zeros(Interval,ix.P), zeros(ix.P))
end

function equations!(F, J, dq, system::DenseSystem, x::Vector{T}) where T
    ix = system.index
    d = ix.d
    G, v = T === Float64 ? (system.approx,system.centers) : (system.coeffs,system.values)
    v[1] = T === Float64 ? 1.0 : point(1.0)
    @inbounds for k in 2:ix.P
        v[k] = v[ix.parent[k]] * x[ix.axis[k]]
    end
    q = zero(T)
    @inbounds for k in 1:ix.P
        q += G[k,d+1]*v[k]
    end
    if F !== nothing
        @inbounds for i in 1:d
            t = zero(T)
            for k in 1:ix.P
                t += G[k,i]*v[k]
            end
            F[i] = t - x[i]*q
        end
    end
    if J !== nothing
        @inbounds for j in 1:d
            t = zero(T)
            for k in 1:ix.Q
                t += G[ix.raise[k,j],d+1] * ix.gain[k,j] * v[k]
            end
            dq[j] = t
            for i in 1:d
                a = zero(T)
                for k in 1:ix.Q
                    a += G[ix.raise[k,j],i] * ix.gain[k,j] * v[k]
                end
                J[i,j] = a - x[i]*t
            end
            J[j,j] -= q
        end
    end
    return nothing
end
