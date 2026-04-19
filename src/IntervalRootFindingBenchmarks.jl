module IntervalRootFindingBenchmarks

using IntervalArithmetic
using ForwardDiff
using RuntimeGeneratedFunctions
using Printf
using Statistics

import IntervalRootFinding as IRF

RuntimeGeneratedFunctions.init(@__MODULE__)

# ----------------------------------------------------------------------
# Core API
# ----------------------------------------------------------------------

export parse_sdd_sys, parse_solutions
export BenchmarkInstance, load_sdd_instance
export run_solver, run_batch, BatchReport
export coverage_check, verify_batch
export classics

include("parser.jl")
include("harness.jl")
include("verify.jl")
include("systems/classics.jl")

end # module
