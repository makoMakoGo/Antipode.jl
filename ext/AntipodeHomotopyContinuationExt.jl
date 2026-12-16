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

function Antipode.zeig(f::HC.Expression, x::AbstractVector{HC.Variable}; kwargs...)
    return Antipode.zeig(Antipode.Form(f,x); kwargs...)
end

end
