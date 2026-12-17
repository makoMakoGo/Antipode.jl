module AntipodeHomotopyContinuationExt

import Antipode
import HomotopyContinuation as HC

# Avoid promoting a mixture of rational and floating coefficients to
# Float64 before their individual outward enclosures have been constructed.
function Antipode.Form(f::HC.Expression, x::AbstractVector{HC.Variable})
    allunique(x) || throw(ArgumentError("duplicate variables"))
    powers, coeffs = HC.exponents_coefficients(f, x; unpack_coeffs=false)
    return Antipode.Form(length(x), ((HC.to_number(c), view(powers,:,k))
                                      for (k,c) in pairs(coeffs)))
end

function Antipode.TensorMap(g::AbstractVector, x::AbstractVector{HC.Variable})
    Base.require_one_based_indexing(g,x)
    length(g) == length(x) && allunique(x) || throw(ArgumentError("check variables and map dimension"))
    function terms(i)
        iszero(g[i]) && return ()
        powers, coeffs = HC.exponents_coefficients(g[i], x; unpack_coeffs=false)
        return ((i, HC.to_number(c), view(powers,:,k)) for (k,c) in pairs(coeffs))
    end
    return Antipode.TensorMap(length(x), (t for i in eachindex(g) for t in terms(i)))
end

function Antipode.zeig(f::HC.Expression, x::AbstractVector{HC.Variable}; kwargs...)
    return Antipode.zeig(Antipode.Form(f,x); kwargs...)
end

end
