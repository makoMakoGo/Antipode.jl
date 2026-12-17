# From a homogeneous map to a certified list

## Projective charts

Let $g(x)=A x^{m-1}$ with the first index free. For any real eigenline
choose an index $j$ of largest absolute coordinate and scale that
coordinate to one. Write $z$ for the remaining $n-1$ coordinates.
The $n$ closed cubes $[-1,1]^{n-1}$ cover every line, including ties.
Restrict $g$ to $x_j=1$, writing $q$ for output $j$ and $h$ for the
other outputs in coordinate order. The equations and their Jacobian are

$$
F(z)=h(z)-z q(z),\qquad
J(z)=Dh(z)-q(z)I-z\nabla q(z)^\mathsf{T}.
$$

The general path translates each polynomial in $h$ independently.
For symmetric forms the solver uses $m g=\nabla f$ and stores a single
potential $p=f|_{x_j=1}$ with $m h=\nabla p$ and $m q=\partial_j f|_{x_j=1}$.
This common scaling leaves the roots unchanged. For a unit representative
the eigenvalue is $x^\mathsf{T}g(x)$, equal to $f(x)$ in the symmetric case.

## What closes a box

Every node is either replaced by two closed children, excluded by a
rigorous bound, covered by a known uniqueness region, or associated
with a new isolation. The stack in [search.jl](../src/search.jl) implements
a depth-first traversal, retaining both children at a split. A completed
forest with $b$ splits has $2b+n$ nodes and $b+n$ leaves.

The [dense search](../src/separation.jl) maintains an outward-rounded
Taylor expansion of the component polynomials or the potential and pivot derivative at each box center. Bisection only changes
the center in one coordinate, so [translation](../src/taylor.jl) can reuse
the higher coefficients. The [proposal](../src/proposals.jl) fits a
bounded linearized residual and rounds its direction to a small integer
vector $y$. Only a strict sign of the interval bound on $y^\mathsf{T}F$
can exclude a box. This calculation combines like terms before bounding
them. It bounds the degree-three and higher remainder on the whole box
even when a monotone quadratic term is minimized on a face. For compatible
mixed terms it uses $u+v+uv\ge -1$ on $[-1,1]^2$.

The [sparse search](../src/sparse.jl) intersects the range of $q$ with
the available coordinate quotients. Division requires an interval excluding
zero. For each active coordinate $t$, collect the equation as
$a t^2+b t+c$ with interval coefficients. On $t\ge0$, a zero requires
the lower envelope to be nonpositive and the upper envelope to be
nonnegative. Repeat on the negative half by changing the sign of $t$.
The hull of the surviving intervals retains every possible zero.
A preconditioned interval Gauss-Seidel pass can narrow the box further.

The automatic choice depends on support size and a Taylor workspace
estimate. Large coefficient tables cause a switch to direct monomial
evaluation. The optional vertex cache for the top multilinear terms also
has a size limit and falls back to term bounds. Neither condition imposes
a maximum input dimension.

## Parallel execution

A single solve can keep several workers busy. Each sparse chart stays on
one worker because later boxes can reuse earlier uniqueness regions in
that chart. In the dense search the first $n-1$ levels always bisect a
prescribed sequence of coordinates. A worker can reconstruct the path
to any subtree in this prefix without consulting another worker. A shared
ancestor is counted only by the subtree reached by following its left
children. Thus every split counts once toward the global box limit.

Idle workers take the next job from a shared queue. Each job has its own
interval scratch space, search stack, counters and isolations. The Taylor
index is read-only. The merge follows chart order and then left-to-right
depth-first order, so completion order does not change the chosen
representatives. A failed job cancels pending work. Partial diagnostics
may differ when cancellation occurs, and no eigenpairs are returned.

## Existence, uniqueness and identification

For a point $z\in X$ and a floating-point preconditioner $C$,
[isolation.jl](../src/isolation.jl) evaluates

$$
K_C(X)=z-CF(z)+(I-C[J](X))(X-z)
$$

with interval enclosures. When $z$ is off-center, each radius is the
larger distance to the two endpoints, rounded upwards. Every zero in
$X$ belongs to the image. Disjointness excludes the box. Strict inclusion
in the interior proves existence and uniqueness. A Newton iterate only
suggests a center. A larger test region can put boundary zeros in its
interior, provided it contains the entire remaining search box.

An isolation stores the pivot, the uniqueness region and a smaller
root enclosure. Repeated intersections with the Krawczyk image refine
the inner enclosure while preserving the outer region. A small-box
fallback applies interval exclusion and strict inclusion on an enclosing
cube and an enlargement.

For two records, [charts.jl](../src/charts.jl) certifies distinctness
when a two-by-two minor excludes zero. To establish equality it divides
one representative by the coordinate corresponding to the other pivot
and checks inclusion of the whole transformed enclosure in the other
uniqueness region. If neither test succeeds the result is unresolved.
No distance tolerance is used to merge directions.

## Arithmetic and scope

[intervals.jl](../src/intervals.jl) uses binary64 with round-to-nearest
and gradual underflow. Ordinary endpoints are expanded by one representable
step. Taylor updates use a correctly rounded fused multiply-add followed
by an outward expansion. For a finite result $t$, the quantity
$2^{-52}\max(|t|,2^{-1022})$ is at least the distance to the next larger
binary64 number in the range used by the jets. A second fused multiply-add
performs that expansion, including at zero. Degree and coefficient
bounds restrict the Taylor representation. The alternative representation
works directly with the monomial supports.

A successful computation certifies completeness through the decisions
made during traversal. The stored records support separate checks of
the isolated zeros, projective identities and output enclosures.
They do not contain the arithmetic for every excluded box. The symmetric benchmarks
use an independent integer checker for the records.

The exact-arithmetic termination and box-count bounds for basic bisection
do not give a runtime guarantee for this implementation. The finite
precision, contractions and splitting heuristics matter. An unresolved
outcome leaves open whether a higher precision or a larger search budget
would suffice.
