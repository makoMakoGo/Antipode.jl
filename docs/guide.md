# Antipode.jl user guide

[Home](../README.md) · [Method](method.md) · [Examples](../examples/)

Antipode computes all real Z-eigendirections of a real tensor of
order `m ≥ 3` and dimension `n ≥ 2`. The solver is written in Julia. Its
search, interval arithmetic, root isolation and identification of repeated
directions run in the Julia process.

With the first tensor index free, each result encloses a pair satisfying

```math
g(x)=A x^{m-1} = \lambda x, \qquad x^\mathsf{T}x=1.
```

We report one representative per real line. Its opposite is
`((-1)^m λ, -x)`. Several different lines can have the same eigenvalue.

## Installation

For Julia 1.10 or later, install directly from GitHub.

```julia
import Pkg
Pkg.add(url="https://github.com/makoMakoGo/Antipode.jl")
```

To run and test a local checkout, use the following commands from the repository root.

```sh
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --threads=auto --project=. examples/quartic.jl
julia --project=. -e "using Pkg; Pkg.test()"
```

For use in another Julia environment, run `Pkg.develop(path="/path/to/Antipode.jl")`
after importing `Pkg`. The core solver runs entirely in Julia.

## Example

```julia
using Antipode

@var x[1:3]
f = sum(x.^4)
r = zeig(f, x)
@assert iscomplete(r)

V = eigenvectors(r)   # 3 × 13, one midpoint representative per column
λ = eigenvalues(r)    # 13 values, with repetitions
pairs = enclosures(r) # certified component and eigenvalue intervals
r.stats.chartnodes
```

For this quartic, the 13 directions come from 3 coordinate axes, 6 lines
with two nonzero coordinates and 4 lines with three. Their eigenvalues
are respectively 1, 1/2 and 1/3. For a pair `p`, the interval bounds are
`p.value.lo`, `p.value.hi`, `p.vector[i].lo` and `p.vector[i].hi`. Its
isolating record is `r.records[p.record]`. Julia indices start at one.

## Parallel search

Start Julia with `julia --threads=auto --project=.` or select a pool size
such as `--threads=4`. The default `zeig` call uses the available workers
to search a single tensor. A Julia session with only one worker runs
serially. The package leaves process-wide thread settings unchanged.

```julia
Threads.nthreads(:default)         # available Julia workers
r = zeig(f, x)                     # threading=true by default
r.stats.workers                    # number of search tasks scheduled
serial = zeig(f, x; threading=false)
```

The search distributes charts and independent dense subtrees among workers.
It merges the completed searches in a fixed order. The box and time limits
apply to the entire solve. The size of the search and the balance of work
between charts affect speedup. For tiny inputs or an outer threaded loop,
`threading=false` can reduce overhead.

## Input choices

```julia
# z₁³ + 3z₁z₂² + z₂³/10. Coefficients include multinomial factors.
p = Form(2, [(1,(3,0)), (3,(1,2)), (1//10,(0,3))])
r = zeig(p)

# The cubic 3z₁z₂² as a symmetric array. Its three directions include
# a zero eigenvalue.
A = zeros(2,2,2)
A[1,2,2] = A[2,1,2] = A[2,2,1] = 1
s = zeig(A)
```

Use `Form(f,x)` to prepare a polynomial once. The variable order is explicit.
Scalar forms and `Form(A)` describe symmetric tensors with `g = grad(f)/m`.
For general arrays `zeig(A)` contracts all indices except the first.
Only permutations of the last `m-1` indices can be combined. Passing
the scalar form `x' * g(x)` loses information for a nonsymmetric map.

```julia
@var a b
r = zeig([b^2, 3*a*b], [a,b])
map2 = TensorMap(2, [(1,1,(0,2)), (2,3,(1,1))])
s = zeig(map2; method=:taylor)
```

A vector of polynomials or a `TensorMap(n, terms)` avoids allocating
`n^m` entries. Each triple gives the output index, coefficient and
exponent vector of one component monomial. The common degree is `m-1`.
The zero map has infinitely many directions and is rejected.
Both search methods accept general maps. A certified empty list gives
an `n × 0` eigenvector matrix and no eigenvalues.

Integer and rational inputs are enclosed exactly or between adjacent
binary64 numbers. A floating input denotes the value already stored in the
array or polynomial. Use `1//10` to represent the exact rational number.
For a polynomial constructed elsewhere, rounding or overflow that occurred
during its construction cannot be undone.

## Completion and cost

```julia
r = zeig(p; tol=1e-8, maxboxes=100_000, timeout=60.0)
if iscomplete(r)
    println(length(enclosures(r)))
else
    println(r.reason)
end
```

- `:COMPLETE` means the search accounted for every chart, identified repeated
  directions and bounded all output interval widths by `tol`.
- `:UNRESOLVED` means no complete list is available. Causes include a singular
  root, insufficient precision or a budget limit. The accessors throw on this
  status. An unresolved search does not establish degeneracy.
- `maxboxes=0` and `timeout=Inf` are the defaults. The timeout is cooperative,
  checked every 1024 nodes. Use a separate process for a hard deadline.
- The default `method=:auto` selects Taylor subdivision or sparse interval
  contraction by input size and support. `:taylor` and `:sparse` can be selected
  explicitly. Both require round-to-nearest and gradual underflow. Leave
  floating-point reassociation and fast math disabled.

The method is especially useful when the order is high and the dimension is
modest. For a dense form, increasing the dimension can increase subdivision
cost sharply. See [the banded example](../examples/banded.jl) and
[the numerical comparison](../benchmark/README.md).

## Optional HomotopyContinuation input

The optional example environment uses this checkout and HC.jl 2.24.1.
From the repository root on Julia 1.11 or newer, run

```sh
julia --project=examples -e "using Pkg; Pkg.instantiate()"
julia --threads=auto --project=examples examples/compare_hc.jl
```

With both packages in the active environment, the two solvers can use
the same symbolic form. Qualify the macro to avoid an export conflict.

```julia
using Antipode
import HomotopyContinuation as HC
HC.@var z[1:2]
f = z[1]^3 + 2*z[2]^3
r = zeig(f, z)
s = zeig([z[2]^2, 3*z[1]*z[2]], z)
```

[The comparison example](../examples/compare_hc.jl) builds the normalized
system from this same form, solves it with HC.jl and compares both lists
up to sign. The extension converts input only. All certification is
performed by Antipode.

[MIT license](../LICENSE)
