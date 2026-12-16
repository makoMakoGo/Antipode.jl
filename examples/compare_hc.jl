# Requires HomotopyContinuation.jl in the active environment.
using Antipode
import HomotopyContinuation as HC
using LinearAlgebra

HC.@var x[1:2] λ
f = x[1]^3 + 2*x[2]^3
r = zeig(f, x)
@assert iscomplete(r)
V = eachcol(eigenvectors(r))

eqs = [HC.differentiate(f,xi)/3 - λ*xi for xi in x]
F = HC.System([eqs; sum(x.^2)-1]; variables=[x;λ])
solutions = HC.real_solutions(HC.solve(F))
W = [normalize(w[1:2]) for w in solutions]
matches(v,w) = min(norm(v-w), norm(v+w)) <= 1e-3
@assert all(v -> any(w -> matches(v,w), W), V)
@assert all(w -> any(v -> matches(v,w), V), W)
println(length(V), " projective directions, ", length(W), " real normalized solutions")
