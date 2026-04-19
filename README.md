# IntervalRootFindingBenchmarks.jl

Benchmarks, reference systems, and batch harnesses for
[IntervalRootFinding.jl](https://github.com/JuliaIntervals/IntervalRootFinding.jl).

Not a dependency of IRF — lives here so IRF's own test suite stays
unit-sized, and so contractor-level A/B experiments (Krawczyk vs
HansenSengupta vs BoxNarrow, ε-inflation on/off, contractor-diameter
cutoffs, wall-clock deadlines, ...) have a home separate from solver
development.

## What's inside

| Module | Purpose |
|---|---|
| `src/parser.jl` | Parse Xu et al.'s SDD `sys.txt` format (Maple-like `sys := [...]; vars := [...]; ibox := [...];`) into a callable `f` and initial box `X0`. Handles both the explicit `expr = 0` (non-parametric) and bare-expression (parametric) forms; skips inequality constraints; remaps Maple's `ln → log`, `arctan → atan`, etc.; rewrites `4.*x → 4.0*x` to sidestep Julia's `.*` broadcast parse. `f` is a `RuntimeGeneratedFunction` so no `invokelatest` is needed at the call site. |
| `src/harness.jl` | `run_solver`, `run_batch`, and directory walkers for SDD's non-parametric / parametric branches. Returns per-instance NamedTuples with timing, unique/unknown counts, and an outcome tag (`:agree`, `:timeout`, `:disagree`, `:skipped`, `:error`). |
| `src/verify.jl` | Containment-based verifier: "does every GT root lie inside one of our enclosures?" — a fairer metric than raw count matching when our tol is coarser than sub-root separations. |
| `src/systems/classics.jl` | Hand-coded classic systems (Broyden tri/banded, Powell singular, MGH trigonometric, Moré–Cosnard, Merlet kin1, Meintjes–Morgan neurophysiology and combustion, Caprasse). Useful for quick regression tests that don't require the SDD download. |
| `scripts/run_sdd.jl` | CLI: run IRF on a whole SDD subset (poly / non-poly / parametric family). Writes a report under `reports/`. |
| `scripts/ab_contractor.jl` | CLI: A/B two contractor settings on the same instances. |
| `test/runtests.jl` | Unit tests: parser round-trip, bare/equality forms, Maple numerics, coverage metric, classics registry. Does **not** require the SDD download. |

## Dataset

The SubDivision Dataset (SDD) is 273 MB zipped, 2.4 GB unpacked. Not
committed here. Get it from:

> Xu, Lai, Cheng, Yang, Chen. *A Dataset of Nonlinear Equations for
> Subdivision*. arXiv:2603.27499, Mar 2026.
> Dataset: <https://doi.org/10.57760/sciencedb.34211>

Expected layout after unzipping under `data/`:

```
data/
└── SDD/
    ├── readme.txt
    ├── non-parametric/
    │   ├── polynomial/{id}/{sys,info,output,solution}.txt
    │   └── non-polynomial/{id}/{sys,info,output,solution}.txt
    └── parametric/
        ├── KuramotoModel/instances/{id}/{sys,info,output,solution}.txt
        ├── StewartPlatform/instances/{id}/...
        └── ... (other families)
```

## Quick usage

```julia
julia> using IntervalRootFindingBenchmarks; import IntervalRootFinding as IRF

julia> inst = load_sdd_instance("data/SDD/non-parametric/polynomial/131")

julia> r = run_solver(inst, 10.0; contractor = IRF.Krawczyk);
       (r.unique_count, r.time)
(5, 7.41)

julia> r.unique_count == length(inst.gt_roots)
true
```

Or via the CLIs:

```
julia --project=. scripts/run_sdd.jl poly
julia --project=. scripts/ab_contractor.jl poly data/SDD 5 Krawczyk HansenSengupta
```

## Measured results

These numbers are a record of what `IntervalRootFinding.jl`
(patched with the HansenSengupta, BoxNarrow, ε-inflation,
cluster-hull post-pass, wall-clock deadline, and
contractor-diameter-cutoff PRs; see
[IRF#1–6](https://github.com/dpsanders/IntervalRootFinding.jl/pulls)
for the drafts) could do on this hardware, as of April 2026. They
aren't authoritative — rerun locally for up-to-date comparisons.

**Non-parametric polynomial** (451 systems, 10 s/instance budget,
≤ 10 vars, ≤ 50 roots filter):

| Contractor | ✓ (exact) | TO | ✗ | Mean ✓ time |
|---|---|---|---|---|
| Krawczyk | 134 | 120 | 25 | 0.89 s |
| HansenSengupta | 133 | 127 | 25 | 0.86 s |
| BoxNarrow | TBD | TBD | TBD | TBD |

**Parametric families** (300 instances each, 5 s budget):

| Family | ✓ exact | ✓+partial | Notes |
|---|---|---|---|
| KuramotoModel (n=10) | 165/166 | 165/166 | 99 %, mean 1.22 s |
| MultiJointRobot3D-A-3 | 109/111 | 109/111 | 98 %, sub-second |
| StewartPlatform (n=9) | 172/300 | 225/300 | 75 % with partial-TO credit |
| MultiJointRobot2D-A-10 | 1/93 | 3/93 | ~12 vars, mostly TO |
| FlashUnit (n=28) | 0 | 0 | Too large for 5 s budget |
| OrbitDetermination (n=14) | 0 | 0 | Needs longer budget |

Non-parametric raw reports: see `reports/` after running the CLIs.

## License

MIT (same as IntervalRootFinding.jl).
