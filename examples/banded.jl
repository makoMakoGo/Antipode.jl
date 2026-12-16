using Antipode

# The coefficient of x_i² x_{i+1} is 3 times the symmetric tensor entry.
function banded(n, c=10)
    @var x[1:n]
    f = sum(i*x[i]^3 for i in 1:n) + 3*c*sum(x[i]^2*x[i+1] for i in 1:n-1)
    return Form(f, x)
end

r = zeig(banded(10))
println(r)
@assert iscomplete(r) && length(enclosures(r)) == 19
println("Boxes by chart    ", r.stats.chartnodes)

# At n=2c the last coordinate axis is degenerate.
singular = zeig(banded(4,2); maxboxes=10_000)
println(singular)
@assert !iscomplete(singular)
