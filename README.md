# Antipode.jl

**Antipode.jl** is a Julia package for computing all real Z-eigenpairs of real tensors, including nonsymmetric ones by subdivision in real projective space.

[User guide](docs/guide.md) · [Examples](examples/) · [Method](docs/method.md) · [中文](README_zh.md)

## Installation

Run the following in Julia 1.10 or later.

```julia
import Pkg
Pkg.add(url="https://github.com/makoMakoGo/Antipode.jl")
```

## Basic usage

Consider the symmetric tensor represented by the quartic $f(x) = x_1^4 + x_2^4 + x_3^4$.

```julia
using Antipode

@var x[1:3]
f = sum(x.^4)
result = zeig(f, x)
```

```text
Antipode COMPLETE (1053 boxes, taylor), 13 real eigendirections
```

The eigenvalues $1$, $1/2$, and $1/3$ correspond to 3, 6, and 4 eigendirections, respectively. Antipode counts $x$ and $-x$ as one direction.

```julia
V = eigenvectors(result)  # one column per eigendirection
λ = eigenvalues(result)   # λ[j] corresponds to V[:, j]
enclosures(result)        # certified intervals for each eigenpair
```

A `COMPLETE` result certifies that the list contains every real eigendirection exactly once. If the search returns `UNRESOLVED`, inspect `result.reason`.

For a general tensor call `zeig(A)` with the first index free, or supply the component polynomials directly as `zeig(g, x)`. A complete list may be empty. See the [nonsymmetric example](examples/nonsymmetric.jl).

See the [user guide](docs/guide.md) for tensor inputs, multithreading, and solver options.
