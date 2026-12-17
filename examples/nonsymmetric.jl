using Antipode

# First index free. The other two indices contribute x*y with total weight 2.
A = zeros(Int,3,3,3)
A[1,1,1] = A[2,2,2] = A[3,3,3] = 1
A[2,1,2] = 2
r = zeig(A)
@assert iscomplete(r) && length(enclosures(r)) == 7
println(r)

@var x y
# A quarter turn on the unit circle has no real eigenline.
s = zeig([-(x^2+y^2)*y,(x^2+y^2)*x], [x,y])
@assert iscomplete(s) && size(eigenvectors(s)) == (2,0)
println(s)
