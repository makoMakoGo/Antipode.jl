module Antipode

using DynamicPolynomials: @polyvar as @var
import MultivariatePolynomials as MP

export @var, Form, TensorMap, zeig, iscomplete, eigenvalues, eigenvectors, enclosures

include("intervals.jl")
include("forms.jl")
include("charts.jl")
include("isolation.jl")
include("sparse.jl")
include("taylor.jl")
include("dense_eval.jl")
include("proposals.jl")
include("separation.jl")
include("search.jl")

precompile(zeig, (Form,))

end
