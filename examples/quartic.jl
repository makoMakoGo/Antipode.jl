using Antipode

@var x[1:3]
f = sum(x.^4)
r = zeig(f, x)
println(r)
@assert iscomplete(r)
@assert size(eigenvectors(r)) == (3, 13)

for (λ, v) in zip(eigenvalues(r), eachcol(eigenvectors(r)))
    println("λ = ", round(λ; digits=8), "    x = ", round.(v; digits=8))
end

# Repeated eigenvalues need not mean degenerate directions.
for j in 1:3
    k = count(p -> 1//j in p.value, enclosures(r))
    println("λ = ", 1//j, "    directions = ", k)
end
