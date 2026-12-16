# Comparison with the Section 5 archives

The main solver and its tests use Julia alone. This optional comparison
reuses the original experiment driver's Python process timer, the
direction matcher, and the independent integer checker. It reads the
archived C++ and HC.jl runs without calling those solvers. The reference
checkout must contain `experiments/data/sec5*/raw.zip`, its checksums,
the experiment scripts, and `experiments/verify.py`.

For a new Section 5 run, place the two repositories side by side and use
`python experiments/run.py sec51` from PRISM. Its runner loads this package
and runs `benchmark/solve.jl` once per input. The commands below compare
Antipode alone against the frozen baseline measurements.

From the Antipode.jl root, with the reference checkout's Python environment
active, run

```sh
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=benchmark -e "using Pkg; Pkg.instantiate()"
python -B benchmark/compare.py /path/to/PRISM
```

Use `--sections sec51` for the 12 structured inputs. Without this option
the script also runs 150 random inputs and the 30 runs of Section 5.3,
including the degenerate control. Each response is checkpointed before
checking the returned isolations. Results go under `build/results` by
default. Use a separate `--out` directory when changing the solver.
A fingerprint of the package and Julia driver prevents mixing different
versions. Archived references are read with their original input hashes.

For the local recorded run the ZIPs and CSVs are in `benchmark/results`,
which is excluded from Git. To recheck those records without solving, use

```sh
python -B benchmark/compare.py /path/to/PRISM --out benchmark/results --check-only
```

## Timing

The driver starts a fresh single-threaded Julia process for each input,
prepares both forms, and calls `zeig` once on the quartic D. A ready file
starts the external 600-second wall-clock limit. The driver times one
`zeig(form; threading=false)` call and serializes the result afterwards. The archive format
uses zero-based indices to match the reference checker.

For a separate speed comparison, extract the archived input JSON files
to one directory and run the same command with `--threads=1`,
`--threads=4` and `--threads=auto`, using distinct output directories.
For example, from the repository root use

```sh
julia --threads=auto --project=. benchmark/threads.jl build/auto inputs/D.json inputs/r85_00.json inputs/r310_00.json
```

This script warms up once on D in each process and times one default
`zeig` call per input. The saved records include the pool size, worker
count, full intervals, per-chart box counts and elapsed seconds.
The paper driver stays single-threaded. A read-only audit uses the
fingerprint stored in the recorded run's `run.json` when available.

The archived C++ times include a Python request and reply through the
worker's JSON interface. HC.jl times include equation construction, the
default solve and real-solution extraction. The different interfaces and
residual compilation costs, particularly on tiny problems, affect the
comparison. These timings do not measure an intrinsic language speedup.

## Correctness

A direction matches when the normalized vectors satisfy
$\min(\|x-y\|_2,\|x+y\|_2)\le 10^{-3}$. Agreement requires a match for
each vector in both lists. A missing comparison means that at least one
solver did not return a complete list. Each successful Julia run also goes
through the independent rational/integer check of its isolations,
identifications, distinctness and normalized eigenpair enclosures. This
check does not replay the search's exclusions. The Julia tests separately
check every branch of two small examples with analytically known roots.

The generic process driver stores an unresolved search as `FAILED` in
the outer record and preserves `UNRESOLVED` in the native response and
the result CSV. It is never counted as a list with zero directions.
