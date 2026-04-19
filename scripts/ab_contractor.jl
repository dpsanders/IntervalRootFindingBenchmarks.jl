#!/usr/bin/env julia
# A/B benchmark: compare two IRF contractor settings on the same
# set of SDD instances.  Measures wall-clock delta per instance.
#
# Usage:
#   julia --project=. scripts/ab_contractor.jl [subset=poly] [sdd_root] \
#       [budget=5] [A=Krawczyk] [B=HansenSengupta]
#
# Writes reports/ab_<A>_vs_<B>.txt.

using Printf
using IntervalRootFindingBenchmarks
const B = IntervalRootFindingBenchmarks
import IntervalRootFinding as IRF

function main(args)
    subset   = length(args) >= 1 ? args[1] : "poly"
    sdd_root = length(args) >= 2 ? args[2] : joinpath(pwd(), "data", "SDD")
    budget   = length(args) >= 3 ? parse(Float64, args[3]) : 5.0
    a_name   = length(args) >= 4 ? args[4] : "Krawczyk"
    b_name   = length(args) >= 5 ? args[5] : "HansenSengupta"

    A = getfield(IRF, Symbol(a_name))
    Bc = getfield(IRF, Symbol(b_name))

    dirs = if subset == "poly"
        B.sdd_poly_dirs(sdd_root)
    elseif subset == "non-poly"
        B.sdd_nonpoly_dirs(sdd_root)
    else
        B.sdd_parametric_dirs(sdd_root, subset)
    end
    # Cap to a tractable subset for interactive runs.
    dirs = first(dirs, 100)

    mkpath(joinpath(pwd(), "reports"))
    report = joinpath(pwd(), "reports", "ab_$(a_name)_vs_$(b_name).txt")
    open(report, "w") do io
        @printf(io, "# A/B: %s vs %s on %d %s instances, budget=%.1fs\n",
                a_name, b_name, length(dirs), subset, budget)
        @printf(io, "%-5s %-22s %3s  %-16s  %-16s  %s\n",
                "id", "name", "n", "$a_name (U ? t)", "$b_name (U ? t)", "Δt")
        println(io, "-"^90)

        wins_b = losses_b = ties = 0
        total_a = total_b = 0.0

        # Warmup each once so Julia compile time doesn't dominate.
        warm = B.load_sdd_instance(first(dirs))
        warm !== nothing && begin
            B.run_solver(warm, 0.5; contractor = A)
            B.run_solver(warm, 0.5; contractor = Bc)
        end

        for dir in dirs
            inst = B.load_sdd_instance(dir)
            inst === nothing && continue
            inst.nvars > 10 && continue
            r_a = B.run_solver(inst, budget; contractor = A)
            r_b = B.run_solver(inst, budget; contractor = Bc)
            total_a += r_a.time; total_b += r_b.time
            Δ = r_b.time - r_a.time
            Δ < -0.05 ? (wins_b   += 1) :
            Δ >  0.05 ? (losses_b += 1) : (ties += 1)
            @printf(io, "%-5s %-22s %3d  U=%-3d ?=%-3d %5.2fs  U=%-3d ?=%-3d %5.2fs  %+5.2fs\n",
                    basename(dir), first(inst.name, 22), inst.nvars,
                    r_a.unique_count, r_a.unknown_count, r_a.time,
                    r_b.unique_count, r_b.unknown_count, r_b.time, Δ)
            flush(io)
        end
        @printf(io, "\n%s wins=%d, %s wins=%d, ties=%d\n", b_name, wins_b, a_name, losses_b, ties)
        @printf(io, "Total time %s: %.1fs,  %s: %.1fs  (Δ = %+.1fs)\n",
                a_name, total_a, b_name, total_b, total_b - total_a)
    end
    @info "A/B report: $report"
end

main(ARGS)
