# Containment-based verification: instead of "does the unique count
# match GT?" the better question is "does every GT root lie inside
# one of our enclosures?"  When tol is coarser than sub-root
# separations this distinguishes "correct coverage" from "count
# mismatch".

"""
    box_contains(outer, inner) -> Bool

True iff the n-dim box `inner ⊆ outer` coordinate-wise (inclusive).
"""
function box_contains(outer::AbstractVector{<:Interval},
                      inner::AbstractVector{<:Interval})
    length(outer) == length(inner) || return false
    for k in eachindex(outer)
        (inf(outer[k]) <= inf(inner[k]) && sup(outer[k]) >= sup(inner[k])) || return false
    end
    return true
end

"""
    box_overlaps(a, b) -> Bool

True iff two n-dim boxes share at least one point.
"""
function box_overlaps(a::AbstractVector{<:Interval},
                      b::AbstractVector{<:Interval})
    length(a) == length(b) || return false
    for k in eachindex(a)
        lo = max(inf(a[k]), inf(b[k]))
        hi = min(sup(a[k]), sup(b[k]))
        lo > hi && return false
    end
    return true
end

"""
    coverage_check(our_roots, gt_roots) -> NamedTuple

`our_roots` is a vector of IRF `Root`s (or vectors of intervals).
Returns `(covered, uncovered, orphan, gt_count, our_count)`:

  * `covered`   — # GT roots with at least one our-root overlap
  * `uncovered` — # GT roots no our-root overlaps (missing)
  * `orphan`    — # our-roots with no GT overlap (spurious)

An orphan > 0 is a correctness red flag.  An uncovered > 0 means
the solver missed some roots.
"""
function coverage_check(our_boxes::Vector{<:AbstractVector{<:Interval}},
                        gt_boxes::Vector{<:AbstractVector{<:Interval}})
    covered = 0
    uncovered = 0
    for gb in gt_boxes
        hit = any(ob -> box_overlaps(ob, gb), our_boxes)
        hit ? (covered += 1) : (uncovered += 1)
    end
    orphan = 0
    for ob in our_boxes
        any(gb -> box_overlaps(ob, gb), gt_boxes) || (orphan += 1)
    end
    (covered = covered, uncovered = uncovered, orphan = orphan,
     gt_count = length(gt_boxes), our_count = length(our_boxes))
end

"""
    verify_batch(instance_dirs, budget; kwargs...)

Walk instances, run the solver, and check containment of every GT
root box in one of our returned Roots.  Returns a vector of
per-instance NamedTuples plus aggregate statistics.
"""
function verify_batch(instance_dirs::Vector{String}, budget::Float64;
                      contractor = IRF.Krawczyk, abstol = 1e-6,
                      max_nvars::Int = typemax(Int),
                      max_roots::Int = typemax(Int),
                      io::Union{Nothing,IO} = nothing,
                      kwargs...)
    rows = NamedTuple[]
    full_cov = partial_cov = no_cov = 0
    total_gt = total_covered = total_orphan = 0
    io !== nothing && @printf(io, "%-5s %-22s %3s %4s %4s %4s %4s  %s\n",
                              "id", "name", "n", "GT", "our", "cov", "orph", "tag")
    io !== nothing && println(io, "-"^85)

    for dir in instance_dirs
        id = basename(dir)
        inst = load_sdd_instance(dir)
        inst === nothing && continue
        gt = length(inst.gt_roots)
        (inst.nvars > max_nvars || (max_roots > 0 && gt > max_roots)) && continue

        r = run_solver(inst, budget; contractor = contractor, abstol = abstol, kwargs...)
        our_boxes = [IRF.root_region(rt) for rt in r.rts]
        # Ensure AbstractVector{<:Interval}, even for 1-D Interval root_regions.
        our_boxes_vec = [b isa Interval ? [b] : collect(b) for b in our_boxes]
        gt_boxes_vec  = inst.gt_roots

        cov = coverage_check(our_boxes_vec, gt_boxes_vec)
        tag = gt == 0 ? :gt_empty :
              cov.uncovered == 0 ? :full :
              cov.covered > 0    ? :partial : :none
        tag == :full    && (full_cov    += 1)
        tag == :partial && (partial_cov += 1)
        tag == :none    && (no_cov      += 1)
        total_gt      += cov.gt_count
        total_covered += cov.covered
        total_orphan  += cov.orphan

        push!(rows, (id = id, name = inst.name, n = inst.nvars,
                     gt = cov.gt_count, our = cov.our_count,
                     covered = cov.covered, orphan = cov.orphan,
                     time = r.time, tag = tag))
        io !== nothing && @printf(io, "%-5s %-22s %3d %4d %4d %4d %4d  %s\n",
                                  id, first(inst.name, 22), inst.nvars,
                                  cov.gt_count, cov.our_count,
                                  cov.covered, cov.orphan, tag)
        io !== nothing && flush(io)
    end

    io !== nothing && @printf(io, "\nSummary: full=%d partial=%d none=%d  GT_covered=%d/%d  orphan=%d\n",
                              full_cov, partial_cov, no_cov,
                              total_covered, total_gt, total_orphan)
    return (rows = rows,
            full_cov = full_cov, partial_cov = partial_cov, no_cov = no_cov,
            gt_covered = total_covered, gt_total = total_gt, orphan = total_orphan)
end
