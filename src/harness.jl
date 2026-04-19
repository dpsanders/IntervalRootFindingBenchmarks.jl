# Batch harness: run IntervalRootFinding.jl's `roots` on a directory
# of SDD-format instances, compare against ground-truth counts from
# each instance's `solution.txt`.
#
# Supports any `contractor` that IRF exposes (Newton, Krawczyk,
# HansenSengupta, BoxNarrow, ...).  The harness is solver-agnostic:
# pass anything that implements `roots(f, X; contractor, kwargs...)`.

"""
    run_solver(inst, budget; contractor=IRF.Krawczyk, kwargs...)

Run `IRF.roots` on a single `BenchmarkInstance` with a wall-clock
budget.  Returns a NamedTuple with timing, enclosure counts, status.
"""
function run_solver(inst::BenchmarkInstance, budget::Float64;
                    contractor = IRF.Krawczyk, abstol = 1e-6, kwargs...)
    t0 = time()
    rts = try
        # Use IRF's `time_limit` keyword if present; else rely on
        # wall-clock check in the caller.
        has_time_limit = :time_limit in Base.propertynames(IRF.RootProblem(identity, inst.X0))
        if has_time_limit
            IRF.roots(inst.f, copy(inst.X0);
                      contractor = contractor, abstol = abstol,
                      time_limit = budget, kwargs...)
        else
            IRF.roots(inst.f, copy(inst.X0);
                      contractor = contractor, abstol = abstol, kwargs...)
        end
    catch err
        return (ok = false, error = sprint(showerror, err),
                unique_count = 0, unknown_count = 0,
                time = time() - t0, rts = Any[])
    end
    elapsed = time() - t0
    uniq = count(r -> IRF.root_status(r) == :unique,  rts)
    unk  = count(r -> IRF.root_status(r) == :unknown, rts)
    return (ok = true, error = nothing,
            unique_count = uniq, unknown_count = unk,
            time = elapsed, rts = rts)
end

"""
    BatchReport

Summary of a batch run: per-instance rows and aggregate stats.
"""
struct BatchReport
    rows::Vector{NamedTuple}
    agree::Int            # ✓ count: our unique_count == GT certified
    timeout::Int          # ✗ but was budget-hit; different from hard ✗
    disagree::Int         # hard ✗: finished under budget, wrong count
    skipped::Int
    parse_fail::Int
    total_time::Float64
end

"""
    run_batch(instance_dirs, budget; contractor, max_nvars, max_roots, kwargs...)

Run `run_solver` on every instance directory in `instance_dirs`.
Returns a `BatchReport`.  Instances with > `max_nvars` variables or
> `max_roots` GT roots are skipped (pass 0 / typemax(Int) to disable).

Writes one line per instance to `io` if provided (useful for live
monitoring of a long batch).
"""
function run_batch(instance_dirs::Vector{String}, budget::Float64;
                   contractor = IRF.Krawczyk,
                   abstol = 1e-6,
                   max_nvars::Int = typemax(Int),
                   max_roots::Int = typemax(Int),
                   io::Union{Nothing,IO} = nothing,
                   kwargs...)
    rows = NamedTuple[]
    agree = timeout = disagree = skipped = parse_fail = 0
    total_time = 0.0

    io !== nothing && @printf(io, "%-5s %-22s %4s %5s │ %-28s\n", "id", "name", "n", "GT", "ours (U/? time flag)")
    io !== nothing && println(io, "-"^78)

    for (k, dir) in enumerate(instance_dirs)
        id = basename(dir)
        inst = load_sdd_instance(dir)
        if inst === nothing
            parse_fail += 1
            push!(rows, (id = id, name = id, n = 0, gt = -1,
                         unique_count = 0, unknown_count = 0, time = 0.0,
                         tag = :parse_fail))
            io !== nothing && @printf(io, "%-5s %-22s PARSE FAIL\n", id, id)
            continue
        end

        gt = length(inst.gt_roots)
        if inst.nvars > max_nvars || (max_roots > 0 && gt > max_roots)
            skipped += 1
            push!(rows, (id = id, name = inst.name, n = inst.nvars, gt = gt,
                         unique_count = 0, unknown_count = 0, time = 0.0,
                         tag = :skipped))
            io !== nothing && @printf(io, "%-5s %-22s %4d %5d │ SKIP\n",
                                      id, first(inst.name, 22), inst.nvars, gt)
            continue
        end

        r = run_solver(inst, budget; contractor = contractor, abstol = abstol, kwargs...)
        total_time += r.time

        tag = if !r.ok
            :error
        elseif gt >= 0 && r.unique_count == gt && r.unknown_count == 0
            :agree
        elseif r.unknown_count > 0 && r.time >= budget * 0.9
            :timeout
        elseif gt >= 0
            :disagree
        else
            :unknown_gt
        end
        tag == :agree    && (agree    += 1)
        tag == :timeout  && (timeout  += 1)
        tag == :disagree && (disagree += 1)

        push!(rows, (id = id, name = inst.name, n = inst.nvars, gt = gt,
                     unique_count = r.unique_count, unknown_count = r.unknown_count,
                     time = r.time, tag = tag))

        if io !== nothing
            flag = tag == :agree ? "✓" : tag == :disagree ? "✗" :
                   tag == :timeout ? "TO" : tag == :error ? "ERR" : "?"
            @printf(io, "%-5s %-22s %4d %5d │ %3d/%-3d %6.2fs %s\n",
                    id, first(inst.name, 22), inst.nvars, gt,
                    r.unique_count, r.unknown_count, r.time, flag)
            flush(io)
        end
    end

    io !== nothing && @printf(io, "\nSummary: agree=%d timeout=%d disagree=%d skipped=%d parse_fail=%d total=%.1fs\n",
                              agree, timeout, disagree, skipped, parse_fail, total_time)
    return BatchReport(rows, agree, timeout, disagree, skipped, parse_fail, total_time)
end

# ----------------------------------------------------------------------
# Directory walkers
# ----------------------------------------------------------------------

"""
    sdd_poly_dirs(sdd_root) -> Vector{String}

Return the list of non-parametric/polynomial instance directories
under an unpacked SDD root.  Sorted numerically by folder name.
"""
sdd_poly_dirs(sdd_root::AbstractString) =
    _sorted_instance_dirs(joinpath(sdd_root, "non-parametric", "polynomial"))

sdd_nonpoly_dirs(sdd_root::AbstractString) =
    _sorted_instance_dirs(joinpath(sdd_root, "non-parametric", "non-polynomial"))

sdd_parametric_dirs(sdd_root::AbstractString, family::AbstractString) =
    _sorted_instance_dirs(joinpath(sdd_root, "parametric", family, "instances"))

function _sorted_instance_dirs(dir::AbstractString)
    isdir(dir) || return String[]
    ids = readdir(dir; join = false)
    # numeric sort if possible
    sort!(ids; by = s -> tryparse(Int, s) === nothing ? typemax(Int) : tryparse(Int, s))
    return [joinpath(dir, id) for id in ids
            if isdir(joinpath(dir, id)) && isfile(joinpath(dir, id, "sys.txt"))]
end
