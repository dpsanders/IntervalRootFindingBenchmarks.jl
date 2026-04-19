#!/usr/bin/env julia
# Run IRF on the SDD non-parametric polynomial or non-polynomial set.
#
# Usage:
#   julia --project=. scripts/run_sdd.jl [poly|non-poly|family_name]
#       [sdd_root] [budget_s] [max_nvars] [max_roots] [contractor]
#
# Defaults: poly set, sdd_root=data/SDD, budget=10s, max_nvars=10,
# max_roots=50, contractor=Krawczyk.
#
# Writes the per-instance report to reports/sdd_<subset>.txt.

using IntervalRootFindingBenchmarks
const B = IntervalRootFindingBenchmarks
import IntervalRootFinding as IRF

function main(args)
    subset    = length(args) >= 1 ? args[1] : "poly"
    sdd_root  = length(args) >= 2 ? args[2] : joinpath(pwd(), "data", "SDD")
    budget    = length(args) >= 3 ? parse(Float64, args[3]) : 10.0
    max_nvars = length(args) >= 4 ? parse(Int,     args[4]) : 10
    max_roots = length(args) >= 5 ? parse(Int,     args[5]) : 50
    contractor_name = length(args) >= 6 ? args[6] : "Krawczyk"

    contractor = getfield(IRF, Symbol(contractor_name))

    dirs = if subset == "poly"
        B.sdd_poly_dirs(sdd_root)
    elseif subset == "non-poly"
        B.sdd_nonpoly_dirs(sdd_root)
    else
        B.sdd_parametric_dirs(sdd_root, subset)
    end
    isempty(dirs) && error("no instance dirs under $sdd_root for subset $subset")

    mkpath(joinpath(pwd(), "reports"))
    report = joinpath(pwd(), "reports", "sdd_$(replace(subset, "/" => "_")).txt")

    open(report, "w") do io
        @info "Running $subset on $(length(dirs)) instances, budget=$(budget)s, contractor=$(contractor_name)"
        println(io, "# SDD $subset  budget=$(budget)s  max_nvars=$max_nvars  max_roots=$max_roots  contractor=$(contractor_name)")
        B.run_batch(dirs, budget;
                    contractor = contractor,
                    max_nvars  = max_nvars,
                    max_roots  = max_roots,
                    io = io)
    end
    @info "Report written to $report"
end

main(ARGS)
