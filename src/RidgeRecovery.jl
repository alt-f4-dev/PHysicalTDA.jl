#-------------------------------------#
# Child-Ridge Recovery                #
#-------------------------------------#
# Recovers the individual ridges (child dispersions) inside connected parent supports: local
# peak candidates and their energy supports, parents as connected supports across momentum,
# a persistent child count per parent, tangent-aware tracking of each child, and the resulting
# ridge graph with split, merge and crossing points.
#
# Ported from the manuscript script ridge-dispersion-recovery.jl. With the default
# RidgeRecoveryParams() the results are identical to that script.

"""
    RidgeRecoveryParams(; kwargs...)
    RidgeRecoveryParams(ωs; max_slope, kwargs...)

Settings for [`find_ridge_candidates`](@ref) and [`recover_child_ridges`](@ref). Energies are in the
units of `ωs`, momenta in the units of `qs`, and slopes in energy per momentum unit.

The keyword constructor's defaults are the manuscript values (powder SEQUOIA data, 0.1 meV
energy bins).

The second constructor is a preset for coarse, resolution-matched grids, written in units of the
energy bin `Δω = mean(diff(ωs))`: half-maximum supports (`support_fraction = 0.5`),
`support_max_half_width = 2Δω`, `support_touch = Δω`, `prediction_scale = Δω`,
`fallback_window = Δω`, and `min_child_q_fraction = 0.15`. `max_slope` (the largest expected
`|dω/dq|`, with some margin) is required. Any keyword overrides the preset. This preset has been
checked only on simulated single-crystal data (Rb₂MnF₄ along (H, H, 0), 0.4 meV bins).

Fields:

| Field | Default | Meaning |
|---|---|---|
| `peak_smooth_radius` | 1 | energy smoothing radius (bins) for peak candidates |
| `min_prominence` | 0.005 | absolute prominence of a candidate peak |
| `relative_score_floor` | 0.0035 | candidate score floor relative to the strongest peak |
| `max_peaks_per_slice` | 16 | candidates kept per momentum slice |
| `include_energy_edges` | true | also accept a maximum in the first or last energy bin as a candidate |
| `support_fraction` | 0.95 | a support extends while the normalized intensity is ≥ this fraction of the peak |
| `support_min_level` | 0.001 | absolute floor of that threshold |
| `support_max_half_width` | 0.22 | largest support half-width (energy) |
| `support_touch` | 0.020 | supports closer than this (energy) are joined, within and across slices |
| `min_parent_q_fraction` | 0.035 | parents spanning a smaller fraction of the momentum axis are dropped |
| `min_child_q_fraction` | 0.025 | fraction of a parent's slices with ≥ k supports needed to count k children |
| `max_children` | 6 | largest number of children per parent |
| `extra_assignment_candidates` | 2 | candidates beyond the child count considered per slice |
| `max_slope` | 16 | slope scale (energy per momentum unit); larger slopes are penalized |
| `prediction_scale` | 0.05 | energy scale of the deviation from the predicted position |
| `curvature_weight` | 0.65 | weight of changes in slope |
| `score_weight` | 0.085 | weight of candidate intensity |
| `resolved_velocity_memory` | 0.35 | slope memory when all children are resolved |
| `unresolved_velocity_memory` | 0.97 | slope memory when children overlap |
| `fallback_window` | 0.05 | energy window searched when a child has no candidate |
| `fallback_shape_weight` | 0.50 | penalty on departing from the prediction inside that window |
| `min_significance` | Inf | with intensity errors `σ`, candidates this many errors above their surroundings bypass the score floor |
| `touch_crossings` | false | report order exchanges carried through rows where two tracks touch or are missing |
"""
Base.@kwdef struct RidgeRecoveryParams
    peak_smooth_radius::Int = 1
    min_prominence::Float64 = 0.005
    relative_score_floor::Float64 = 0.0035
    max_peaks_per_slice::Int = 16
    include_energy_edges::Bool = true
    support_fraction::Float32 = 0.95f0
    support_min_level::Float32 = 0.001f0
    support_max_half_width::Float32 = 0.22f0
    support_touch::Float32 = 0.020f0
    min_parent_q_fraction::Float32 = 0.035f0
    min_child_q_fraction::Float32 = 0.025f0
    max_children::Int = 6
    extra_assignment_candidates::Int = 2
    max_slope::Float32 = 16.0f0
    prediction_scale::Float32 = 0.05f0
    curvature_weight::Float32 = 0.65f0
    score_weight::Float32 = 0.085f0
    resolved_velocity_memory::Float32 = 0.35f0
    unresolved_velocity_memory::Float32 = 0.97f0
    fallback_window::Float32 = 0.05f0
    fallback_shape_weight::Float32 = 0.50f0
    min_significance::Float64 = Inf
    touch_crossings::Bool = false
end

function RidgeRecoveryParams(ωs::AbstractVector{<:Real}; max_slope::Real, kwargs...)
    Δω = Float32(mean(abs.(diff(Float64.(ωs)))))
    preset = (support_fraction=0.5f0, support_max_half_width=2Δω, support_touch=Δω,
              prediction_scale=Δω, fallback_window=Δω, min_child_q_fraction=0.15f0,
              max_slope=Float32(max_slope))
    return RidgeRecoveryParams(; preset..., kwargs...)
end

"""
    RidgeRecoveryParams(ωs, qs; max_slope, grid=:unrebinned, kwargs...)

Preset for a fine grid. Use the largest adjacent momentum spacing to set the support link tolerance `max_slope * Δq`. Widths and prediction windows also account for that displacement. Keywords override the preset.
"""
function RidgeRecoveryParams(ωs::AbstractVector{<:Real}, qs::AbstractVector{<:Real}; max_slope::Real, grid=:unrebinned, kwargs...)
    grid === :unrebinned || throw(ArgumentError("grid must be :unrebinned"))
    _ridge_axis(qs, "qs")
    _ridge_axis(ωs, "ωs")
    isfinite(max_slope) && max_slope > 0 || throw(ArgumentError("max_slope must be positive and finite"))
    Δω = mean(diff(ωs))
    displacement = max_slope * maximum(diff(qs))
    preset = (support_max_half_width=max(3Δω, displacement), support_touch=displacement,
              prediction_scale=max(Δω, displacement / 2), fallback_window=max(2Δω, displacement),
              min_prominence=0.1, relative_score_floor=0.1, include_energy_edges=true)
    return RidgeRecoveryParams(ωs; max_slope, preset..., kwargs...)
end

function _ridge_axis(x, name)
    length(x) >= 2 && all(isfinite, x) && all(i -> x[i] > x[i-1], 2:length(x)) ||
        throw(ArgumentError("$name must have at least two finite, strictly increasing coordinates"))
end

"""
    RidgeSupportGroup

Energy support `lo:hi` (bin indices) at momentum row `iq`, and the candidate node ids it contains.
"""
struct RidgeSupportGroup
    iq::Int32
    lo::Int32
    hi::Int32
    candidates::Vector{Int32}
end

"""
    RidgeCandidates

Result of [`find_ridge_candidates`](@ref).

Fields: `I` (input, `Float32`), `A` (energy-smoothed map normalized to [0, 1] per momentum row),
`q`, `ω`, `nodes` (candidate peaks as `RidgeNode`s), `byq` (node ids per row), `groups`
([`RidgeSupportGroup`](@ref)s), `groups_by_q` (group ids per row), and `params`.
"""
struct RidgeCandidates
    I::Matrix{Float32}
    A::Matrix{Float32}
    q::Vector{Float32}
    ω::Vector{Float32}
    nodes::Vector{RidgeNode}
    byq::Vector{Vector{Int32}}
    groups::Vector{RidgeSupportGroup}
    groups_by_q::Vector{Vector{Int32}}
    params::RidgeRecoveryParams
end

"""
    ChildRidgeResult

Result of [`recover_child_ridges`](@ref).

Fields:

- `candidates` :: the [`RidgeCandidates`](@ref) used;
- `group_parent` :: parent index of each support group (0 when its parent was dropped);
- `parent_groups` :: support-group ids of each parent, ordered by lowest energy;
- `local_multiplicity` :: `nparents × nq`, number of support groups of each parent per row;
- `global_children` :: number of children tracked in each parent;
- `tracks` :: per parent, a `children × nq` matrix of child energies (`NaN` outside the parent);
- `support_mask` :: union of all parent supports, on the candidate grid;
- `graph_nodes`, `graph_edges` :: ridge graph built from the tracks;
- `split_nodes`, `merge_nodes` :: graph nodes with out-degree > 1 (splits) or in-degree > 1 (merges);
- `crossing_points` :: `(q, ω)` where two children of a parent exchange order.
"""
struct ChildRidgeResult
    candidates::RidgeCandidates
    group_parent::Vector{Int32}
    parent_groups::Vector{Vector{Int32}}
    local_multiplicity::Matrix{Int16}
    global_children::Vector{Int16}
    tracks::Vector{Matrix{Float32}}
    support_mask::BitMatrix
    graph_nodes::Vector{RidgeNode}
    graph_edges::Vector{Tuple{Int,Int}}
    split_nodes::Vector{Int}
    merge_nodes::Vector{Int}
    crossing_points::Vector{NTuple{2,Float32}}
end

function Base.show(io::IO, r::ChildRidgeResult)
    print(io, "ChildRidgeResult($(length(r.parent_groups)) parents, children=$(Int.(r.global_children)), ",
          "$(length(r.split_nodes)) splits, $(length(r.merge_nodes)) merges, $(length(r.crossing_points)) crossings)")
end

# Energy smoothing (box filter) and per-row normalization to [0, 1].
function _ridge_smooth_normalize(I, r)
    nq, nω = size(I)
    A = Matrix{Float32}(undef, nq, nω)
    Threads.@threads for iq in 1:nq
        row = Vector{Float64}(undef, nω)
        moving_average_1d!(row, @view(I[iq, :]), r)
        normalize01!(row)
        @inbounds for j in 1:nω
            A[iq, j] = Float32(row[j])
        end
    end
    return A
end

"""
    find_ridge_candidates(I, qs, ωs; params=RidgeRecoveryParams(), periodic_q=false, valid=nothing) -> RidgeCandidates

Local peak candidates of each momentum row of `I` (`nq × nω`), found with
[`build_ridge_topology`](@ref), and their energy supports. By default only interior maxima count;
with `params.include_energy_edges = true` a maximum in the first or last energy bin is a candidate
too, which is needed when a dispersion minimum (or maximum) lies at the edge of a clipped energy
window. A support extends from a peak while
the normalized intensity stays above `max(support_min_level, support_fraction × peak)`, up to
`support_max_half_width`; supports within `support_touch` of each other are joined into one
[`RidgeSupportGroup`](@ref). Pass a Boolean `valid` mask to exclude unmeasured bins from smoothing, prominence, and supports.
"""
function find_ridge_candidates(Iqω::AbstractMatrix{<:Real}, qs, ωs;
                               params::RidgeRecoveryParams=RidgeRecoveryParams(), periodic_q::Bool=false, valid=nothing, σ=nothing)
    p = params
    size(Iqω) == (length(qs), length(ωs)) ||
        throw(DimensionMismatch("I is $(size(Iqω)); qs and ωs give $((length(qs), length(ωs)))."))
    I = Matrix{Float32}(Iqω); q = Float32.(qs); ω = Float32.(ωs)
    if valid !== nothing
        measured = _ridge_valid(I, valid)
        candidates, _ = _masked_ridge_candidates(I, q, ω, p, measured, (measured,); σ)
        return candidates
    end
    A = _ridge_smooth_normalize(I, p.peak_smooth_radius)
    seed = build_ridge_topology(I, q, ω; smooth_radius_ω=p.peak_smooth_radius,
                                include_energy_edges=p.include_energy_edges, min_prominence=p.min_prominence, max_peaks_per_slice=p.max_peaks_per_slice,
                                relative_score_floor=p.relative_score_floor, max_jump_bins=nothing, tube_radius_ω=1,
                                periodic_q=periodic_q, min_cycle_confidence=1.0)
    nodes = seed.nodes; nq, nω = size(I)
    byq = [Int32[] for _ in 1:nq]
    @inbounds for (id, n) in pairs(nodes)
        push!(byq[n.iq], Int32(id))
    end
    groups = RidgeSupportGroup[]; groups_by_q = [Int32[] for _ in 1:nq]
    Δω = mean(diff(ω))
    maxr = max(1, round(Int, p.support_max_half_width / Δω))
    touch = max(0, round(Int, p.support_touch / Δω))
    for iq in 1:nq
        ids = sort(byq[iq]; by=id -> nodes[id].iω)
        isempty(ids) && continue
        intervals = Tuple{Int,Int,Int32}[]
        @inbounds for id in ids
            j = nodes[id].iω
            τ = max(p.support_min_level, p.support_fraction * A[iq, j])
            lo = j; hi = j
            while lo > 1 && j - lo < maxr && A[iq, lo-1] >= τ; lo -= 1; end
            while hi < nω && hi - j < maxr && A[iq, hi+1] >= τ; hi += 1; end
            push!(intervals, (lo, hi, id))
        end
        lo, hi, id = intervals[1]; members = Int32[id]
        for k in 2:length(intervals)
            a, b, c = intervals[k]
            if a <= hi + touch
                hi = max(hi, b); push!(members, c)
            else
                push!(groups, RidgeSupportGroup(Int32(iq), Int32(lo), Int32(hi), members))
                push!(groups_by_q[iq], Int32(length(groups)))
                lo, hi, members = a, b, Int32[c]
            end
        end
        push!(groups, RidgeSupportGroup(Int32(iq), Int32(lo), Int32(hi), members))
        push!(groups_by_q[iq], Int32(length(groups)))
    end
    return RidgeCandidates(I, A, q, ω, nodes, byq, groups, groups_by_q, p)
end

# Best support-guided continuation near a predicted energy, for a child with no candidate.
function _ridge_support_candidate(c, parent_of_group, parent, iq, pred, domain=nothing)
    p = c.params
    if domain === nothing
        Δω = mean(diff(c.ω))
        j0 = clamp(round(Int, 1 + (pred - c.ω[1]) / Δω), 1, length(c.ω))
        r = max(1, round(Int, p.fallback_window / Δω))
        ilo, ihi = j0 - r, j0 + r
    else
        j0 = _nearest_ridge_bin(c.ω, pred)
        ilo = searchsortedfirst(c.ω, pred - p.fallback_window)
        ihi = searchsortedlast(c.ω, pred + p.fallback_window)
    end
    best = -Inf32; bestj = j0
    @inbounds for gid in c.groups_by_q[iq]
        parent_of_group[gid] == parent || continue
        g = c.groups[gid]
        lo = max(Int(g.lo), ilo); hi = min(Int(g.hi), ihi)
        lo <= hi || continue
        for j in lo:hi
            z = (c.ω[j] - pred) / p.fallback_window
            value = c.A[iq, j] - p.fallback_shape_weight * z * z
            value > best && (best = value; bestj = j)
        end
    end
    if !isfinite(best) && domain !== nothing
        for j in ilo:ihi
            domain[iq, j] || continue
            distance = abs(c.ω[j] - pred)
            distance <= p.fallback_window || continue
            score = c.A[iq, j] - p.fallback_shape_weight * (distance / p.fallback_window)^2
            score > best && (best = score; bestj = j)
        end
        isfinite(best) || return (NaN32, 0f0)
    end
    return c.ω[bestj], max(best, 0f0)
end

# Exhaustive tangent-aware assignment of m children to n candidates.
function _ridge_best_assignment(p, pred, prev, vel, E, S, dq, unique_candidates)
    m = length(pred); n = length(E)
    best = fill(1, m); trial = similar(best); bestcost = Inf32; total = n^m
    @inbounds for code in 0:total-1
        x = code; used = UInt64(0); cost = 0f0; valid = true
        for b in 1:m
            k = x % n + 1; x ÷= n; trial[b] = k
            if unique_candidates
                bit = UInt64(1) << (k - 1)
                (used & bit) != 0 && (valid = false; break)
                used |= bit
            end
            slope = (E[k] - prev[b]) / dq
            de = (E[k] - pred[b]) / p.prediction_scale
            dv = (slope - vel[b]) / p.max_slope
            cost += de * de + p.curvature_weight * dv * dv - p.score_weight * S[k]
            abs(slope) > p.max_slope && (cost += 4f0 * (abs(slope) / p.max_slope - 1f0)^2)
        end
        valid && cost < bestcost && (bestcost = cost; copyto!(best, trial))
    end
    return best
end

# For masked tracks, solve the rectangular assignment in polynomial time.
function _ridge_masked_assignment(p, pred, prev, vel, E, S, dq)
    m, n = length(pred), length(E)
    costs = Matrix{Float64}(undef, m, n)
    for k in 1:n, b in 1:m
        slope = (E[k] - prev[b]) / dq
        de = (E[k] - pred[b]) / p.prediction_scale
        dv = (slope - vel[b]) / p.max_slope
        overslope = max(0f0, abs(slope) / p.max_slope - 1f0)
        costs[b, k] = de^2 + p.curvature_weight * dv^2 - p.score_weight * S[k] + 4f0 * overslope^2
    end
    return _ridge_minimum_assignment(costs)
end

function _ridge_minimum_assignment(costs)
    m, n = size(costs)
    all(isfinite, costs) || throw(ArgumentError("ridge assignment costs must be finite"))
    n < m && return [argmin(@view costs[b, :]) for b in 1:m]
    u, v = zeros(m), zeros(n+1)
    matched, previous = zeros(Int, n+1), zeros(Int, n+1)
    slack, used = zeros(n+1), falses(n+1)
    # Column 1 is a sentinel representing the currently unmatched child.
    for child in 1:m
        matched[1] = child
        fill!(slack, Inf)
        fill!(used, false)
        current = 1
        while true
            used[current] = true
            b = matched[current]
            δ, next = Inf, 0
            for k in 2:n+1
                used[k] && continue
                reduced = costs[b, k-1] - u[b] - v[k]
                if reduced < slack[k]
                    slack[k], previous[k] = reduced, current
                end
                if slack[k] < δ
                    δ, next = slack[k], k
                end
            end
            for k in eachindex(used)
                if used[k]
                    u[matched[k]] += δ
                    v[k] -= δ
                else
                    slack[k] -= δ
                end
            end
            current = next
            matched[current] == 0 && break
        end
        while current != 1
            last = previous[current]
            matched[current] = matched[last]
            current = last
        end
    end
    assignment = zeros(Int, m)
    for k in 2:n+1
        matched[k] != 0 && (assignment[matched[k]] = k-1)
    end
    return assignment
end

# Tracks m children of one parent across momentum.
function _ridge_track_parent(c, parent_of_group, parent, groups, m, domain=nothing)
    p = c.params
    nq = length(c.q); ids_by_q = [Int32[] for _ in 1:nq]
    for gid in groups
        append!(ids_by_q[c.groups[gid].iq], c.groups[gid].candidates)
    end
    qinds = findall(x -> !isempty(x), ids_by_q); qlo, qhi = first(qinds), last(qinds)
    T = fill(Float32(NaN), m, nq); V = zeros(Float32, m)
    ids = ids_by_q[qlo]
    order = sort(ids; by=id -> c.nodes[id].score, rev=true)[1:min(length(ids), m)]
    E = sort(Float32[c.nodes[id].ω for id in order])
    @inbounds for b in 1:m
        T[b, qlo] = E[clamp(round(Int, 1 + (b - 1) * (length(E) - 1) / max(m - 1, 1)), 1, length(E))]
    end
    lastq = qlo
    for iq in qlo+1:qhi
        dq = max(c.q[iq] - c.q[lastq], eps(Float32)); prev = @view T[:, lastq]
        pred = Float32[prev[b] + V[b] * dq for b in 1:m]
        ids = ids_by_q[iq]; nobs = length(ids)
        if nobs > m + p.extra_assignment_candidates
            ids = sort(ids; by=id -> c.nodes[id].score, rev=true)[1:m+p.extra_assignment_candidates]
        end
        E = Float32[c.nodes[id].ω for id in ids]; S = Float32[c.nodes[id].score for id in ids]
        if nobs < m || isempty(E)
            for b in 1:m
                e, s = _ridge_support_candidate(c, parent_of_group, parent, iq, pred[b], domain)
                isfinite(e) || continue
                push!(E, e); push!(S, 0.5f0 * s)
            end
        end
        isempty(E) && continue
        assign = domain === nothing ? _ridge_best_assignment(p, pred, prev, V, E, S, dq, length(E) >= m) :
                 _ridge_masked_assignment(p, pred, prev, V, E, S, dq)
        memory = nobs < m ? p.unresolved_velocity_memory : p.resolved_velocity_memory
        @inbounds for b in 1:m
            e = E[assign[b]]; slope = (e - prev[b]) / dq
            T[b, iq] = e; V[b] = memory * V[b] + (1f0 - memory) * slope
        end
        lastq = iq
    end
    return T
end

"""
    recover_child_ridges(candidates::RidgeCandidates) -> ChildRidgeResult
    recover_child_ridges(I, qs, ωs; params=RidgeRecoveryParams(), periodic_q=false, parents=nothing, valid=nothing) -> ChildRidgeResult

Child ridges inside connected parent supports.

1. Support groups that overlap (within `support_touch`) in neighbouring momentum rows are joined
   into parents; parents spanning less than `min_parent_q_fraction` of the momentum axis are dropped.
2. A parent has `k` children when at least `min_child_q_fraction` of its rows contain ≥ `k`
   support groups (at most `max_children`).
3. The children are tracked across momentum by assigning candidates with a cost on the deviation
   from the predicted energy, the change in slope, slopes above `max_slope`, and candidate
   intensity. Where fewer candidates than children are found, the best point inside the parent's
   support near the prediction is used.
4. The tracks form a ridge graph whose split, merge and crossing points are reported.

Use [`child_ridge_dispersions`](@ref) for the tracks as variable-length segments. The second form
runs [`find_ridge_candidates`](@ref) first. Supply a segmentation result or a collection of disjoint Boolean parent masks to retain the physical parent order, including parents with zero candidates. A `valid` mask excludes unmeasured bins, and tracks may contain gaps where no eligible continuation exists. Masked connected-parent recovery bridges up to `max_gap_rows=2` missing candidate rows using the expected slope; set it to zero to require adjacency.

With the intensity errors `σ`, candidates whose prominence exceeds `params.min_significance` errors are kept
even below the relative score floor. `merge_touching=true` joins parents whose supports touch, so that two
branches crossing between energy-ordered parents are tracked in one parent. `edge_tracks=:drop` (or `:flag`)
applies [`prune_edge_tracks`](@ref) with `span = edge_span` to tracks pinned to the energy-window edge.
"""
function recover_child_ridges(Iqω::AbstractMatrix{<:Real}, qs, ωs;
                              params::RidgeRecoveryParams=RidgeRecoveryParams(), periodic_q::Bool=false,
                              parents=nothing, valid=nothing, σ=nothing, merge_touching::Bool=false,
                              edge_tracks::Symbol=:keep, edge_span=nothing, max_gap_rows::Integer=2)
    max_gap_rows >= 0 || throw(ArgumentError("max_gap_rows must be nonnegative"))
    edge_tracks in (:keep, :drop, :flag) || throw(ArgumentError("edge_tracks must be :keep, :drop or :flag"))
    if edge_tracks !== :keep
        r = recover_child_ridges(Iqω, qs, ωs; params, periodic_q, parents, valid, σ, merge_touching, max_gap_rows)
        edge_span === nothing && throw(ArgumentError("give edge_span, about half the energy resolution (FWHM)"))
        span = edge_span
        return prune_edge_tracks(r; σ, span, action=edge_tracks).result
    end
    if parents === nothing && valid === nothing && σ === nothing
        return recover_child_ridges(find_ridge_candidates(Iqω, qs, ωs; params, periodic_q))
    end
    size(Iqω) == (length(qs), length(ωs)) || throw(DimensionMismatch("axes must match I"))
    _ridge_axis(qs, "qs")
    _ridge_axis(ωs, "ωs")
    I, q, ω = Matrix{Float32}(Iqω), Float32.(qs), Float32.(ωs)
    measured = _ridge_valid(I, valid)
    if parents === nothing
        c, _ = _masked_ridge_candidates(I, q, ω, params, measured, (measured,); σ)
        groups = _connected_ridge_parents(c; max_gap_rows)
        return _child_ridge_result(c, groups, fill(measured, length(groups)))
    end
    domains = [_checked_ridge_mask(mask, size(I)) .& measured for mask in _ridge_parent_masks(parents, size(I))]
    _check_disjoint_ridge_masks(domains, size(I))
    merge_touching && (domains = _merge_touching_masks(domains, max(1, round(Int, params.support_touch / mean(diff(ω))))))
    c, groups = _masked_ridge_candidates(I, q, ω, params, measured, domains; σ)
    return _child_ridge_result(c, groups, domains)
end

recover_child_ridges(c::RidgeCandidates) = _child_ridge_result(c, _connected_ridge_parents(c), nothing)

function _connected_ridge_parents(c; max_gap_rows::Integer=0)
    p = c.params
    ng = length(c.groups); par = collect(1:ng); rank = zeros(Int, ng)
    touch = max(0, round(Int, p.support_touch / mean(diff(c.ω))))
    forward, backward = falses(ng), falses(ng)
    for iq in 1:length(c.q)-1
        A = c.groups_by_q[iq]; B = c.groups_by_q[iq+1]; ia = 1; ib = 1
        while ia <= length(A) && ib <= length(B)
            ga = c.groups[A[ia]]; gb = c.groups[B[ib]]
            if Int(ga.hi) + touch < Int(gb.lo)
                ia += 1
            elseif Int(gb.hi) + touch < Int(ga.lo)
                ib += 1
            else
                _uf_union!(par, rank, Int(A[ia]), Int(B[ib]))
                forward[A[ia]] = backward[B[ib]] = true
                Int(ga.hi) <= Int(gb.hi) ? (ia += 1) : (ib += 1)
            end
        end
    end
    # Only bridge interior candidates. Edge-pinned tracks require consecutive measured maxima for the curvature-based classification.
    function edge_side(g)
        all(id -> c.nodes[id].iω <= 2,g.candidates) && return -1
        all(id -> c.nodes[id].iω >= length(c.ω)-1,g.candidates) && return 1
        return 0
    end
    # Match disconnected endpoints only, across a bounded missing-candidate interval.
    # The maximum energy displacement is scaled by the actual elapsed momentum.
    for iq in 1:length(c.q), a in c.groups_by_q[iq]
        forward[a] && continue
        ga = c.groups[a]
        edge_side(ga) == 0 || continue
        ea = (c.ω[ga.lo]+c.ω[ga.hi])/2
        for jq in iq+2:min(length(c.q),iq+max_gap_rows+1)
            candidates = [(abs((c.ω[c.groups[b].lo]+c.ω[c.groups[b].hi])/2-ea),b)
                          for b in c.groups_by_q[jq] if !backward[b] && edge_side(c.groups[b]) == 0 &&
                          _uf_find!(par,Int(a)) != _uf_find!(par,Int(b))]
            isempty(candidates) && continue
            distance,b = minimum(candidates)
            distance <= p.max_slope*(c.q[jq]-c.q[iq]) || continue
            _uf_union!(par,rank,Int(a),Int(b))
            forward[a] = backward[b] = true
            break
        end
    end
    roots = Dict{Int,Vector{Int32}}()
    for gid in 1:ng
        push!(get!(roots, _uf_find!(par, gid), Int32[]), Int32(gid))
    end
    parent_groups = Vector{Vector{Int32}}()
    for gs in values(roots)
        iqs = Int[c.groups[g].iq for g in gs]
        (maximum(iqs) - minimum(iqs) + 1) / length(c.q) >= p.min_parent_q_fraction && push!(parent_groups, gs)
    end
    sort!(parent_groups; by=gs -> minimum(c.groups[g].lo for g in gs))
    return parent_groups
end

function _child_ridge_result(c, parent_groups, domains)
    p = c.params
    np = length(parent_groups); group_parent = zeros(Int32, length(c.groups))
    for (ip, gs) in pairs(parent_groups), g in gs
        group_parent[g] = Int32(ip)
    end
    local_multiplicity = zeros(Int16, np, length(c.q)); support = falses(size(c.I))
    children = zeros(Int16, np); tracks = Vector{Matrix{Float32}}(undef, np)
    for (ip, gs) in pairs(parent_groups)
        domain = domains === nothing ? nothing : domains[ip]
        if isempty(gs)
            tracks[ip] = Matrix{Float32}(undef, 0, length(c.q))
            continue
        end
        for gid in gs
            g = c.groups[gid]
            local_multiplicity[ip, g.iq] += Int16(1)
            @views support[g.iq, g.lo:g.hi] .= true
        end
        qactive = findall(>(0), @view local_multiplicity[ip, :]); span = length(qactive)
        m = 1
        for k in 2:p.max_children
            count(x -> x >= k, @view local_multiplicity[ip, qactive]) / span >= p.min_child_q_fraction && (m = k)
        end
        children[ip] = Int16(m)
        tracks[ip] = _ridge_track_parent(c, group_parent, Int32(ip), gs, m, domain)
    end
    graph_nodes = RidgeNode[]; edges = Set{Tuple{Int,Int}}(); key = Dict{NTuple{3,Int},Int}()
    Δω = mean(diff(c.ω))
    for ip in 1:np, b in axes(tracks[ip], 1)
        lastid = 0
        for iq in axes(tracks[ip], 2)
            e = tracks[ip][b, iq]
            if !isfinite(e)
                domains === nothing || (lastid = 0)
                continue
            end
            j = domains === nothing ? clamp(round(Int, 1 + (e - c.ω[1]) / Δω), 1, length(c.ω)) : _nearest_ridge_bin(c.ω, e)
            id = get!(key, (domains === nothing ? 0 : ip, iq, j)) do
                push!(graph_nodes, RidgeNode(iq, j, Float64(c.q[iq]), Float64(e), 1.0))
                length(graph_nodes)
            end
            lastid > 0 && push!(edges, (lastid, id)); lastid = id
        end
    end
    edgevec = sort!(collect(edges))
    indeg = zeros(Int, length(graph_nodes)); outdeg = zeros(Int, length(graph_nodes))
    for (a, b) in edgevec
        outdeg[a] += 1; indeg[b] += 1
    end
    splits = findall(i -> outdeg[i] > 1 && indeg[i] <= 1, eachindex(graph_nodes))
    merges = findall(i -> indeg[i] > 1 && outdeg[i] <= 1, eachindex(graph_nodes))
    crossings = NTuple{2,Float32}[]
    p.touch_crossings && _touching_crossings!(crossings, tracks, c.q, Δω / 2)
    for ip in 1:np, a in 1:(size(tracks[ip], 1)-1), b in (a+1):size(tracks[ip], 1), iq in 1:(length(c.q)-1)
        p.touch_crossings && break
        d1 = tracks[ip][a, iq] - tracks[ip][b, iq]; d2 = tracks[ip][a, iq+1] - tracks[ip][b, iq+1]
        if isfinite(d1) && isfinite(d2) && d1 * d2 < 0
            t = abs(d1) / (abs(d1) + abs(d2))
            push!(crossings, ((1f0 - t) * c.q[iq] + t * c.q[iq+1],
                              0.5f0 * ((1f0 - t) * (tracks[ip][a, iq] + tracks[ip][b, iq]) +
                                       t * (tracks[ip][a, iq+1] + tracks[ip][b, iq+1]))))
        end
    end
    return ChildRidgeResult(c, group_parent, parent_groups, local_multiplicity, children, tracks, support,
                            graph_nodes, edgevec, splits, merges, crossings)
end

"""
    child_ridge_dispersions(result::ChildRidgeResult)

The child tracks of [`recover_child_ridges`](@ref) as variable-length segments.

Returns `(segments, global_children, local_multiplicity, split_nodes, merge_nodes, crossing_points)`,
where each segment is `(parent, child, q, ω, local_multiplicity)` over the rows the child spans.
"""
function child_ridge_dispersions(t::ChildRidgeResult)
    segs = NamedTuple[]
    for ip in eachindex(t.tracks), b in axes(t.tracks[ip], 1)
        inds = findall(isfinite, @view(t.tracks[ip][b, :]))
        start = 1
        while start <= length(inds)
            stop = start
            while stop < length(inds) && inds[stop+1] == inds[stop] + 1
                stop += 1
            end
            rows = inds[start]:inds[stop]
            push!(segs, (parent=ip, child=b, q=t.candidates.q[rows], ω=t.tracks[ip][b, rows],
                         local_multiplicity=t.local_multiplicity[ip, rows]))
            start = stop + 1
        end
    end
    return (segments=segs, global_children=t.global_children, local_multiplicity=t.local_multiplicity,
            split_nodes=t.split_nodes, merge_nodes=t.merge_nodes, crossing_points=t.crossing_points)
end

# Order exchanges between two tracks of a parent, carried through rows where they touch (|Δ| ≤ tol) or are
# missing; the crossing is placed at the middle of the touching stretch.
function _touching_crossings!(crossings, tracks, q, tol)
    for T in tracks, a in 1:size(T, 1)-1, b in a+1:size(T, 1)
        last_sign, last_iq = 0, 0
        for iq in axes(T, 2)
            d = T[a, iq] - T[b, iq]
            isfinite(d) || continue
            abs(d) <= tol && continue
            s = d > 0 ? 1 : -1
            if last_sign != 0 && s != last_sign
                lo, hi = last_iq, iq
                mid = (q[lo] + q[hi]) / 2
                k = argmin(abs.(q .- mid))
                e = (T[a, k] + T[b, k]) / 2
                push!(crossings, (Float32(mid), Float32(isfinite(e) ? e : (T[a, lo] + T[b, lo] + T[a, hi] + T[b, hi]) / 4)))
            end
            last_sign, last_iq = s, iq
        end
    end
    return crossings
end

# Merge parent masks whose bins are adjacent within one momentum row and `jump` energy bins.
function _merge_touching_masks(masks, jump)
    n = length(masks)
    n <= 1 && return masks
    owner = zeros(Int, size(first(masks)))
    for (k, M) in enumerate(masks)
        owner[M] .= k
    end
    parent = collect(1:n)
    find!(x) = (while parent[x] != x; x = parent[x] = parent[parent[x]]; end; x)
    nq, nω = size(owner)
    for i in 1:nq, j in 1:nω
        a = owner[i, j]
        a == 0 && continue
        for di in 0:1, dj in -jump:jump
            (di == 0 && dj <= 0) && continue
            i2, j2 = i + di, j + dj
            1 <= i2 <= nq && 1 <= j2 <= nω || continue
            b = owner[i2, j2]
            b == 0 || b == a || (parent[find!(a)] = find!(b))
        end
    end
    roots = unique(find!.(1:n))
    return [reduce(.|, (masks[k] for k in 1:n if find!(k) == r)) for r in roots]
end

# Weighted quadratic a + b x + c x² over the bins within `span` of an energy edge, x = |ω − ω_edge|. Returns the
# curvature and its error; without σ the error is scaled by the fit residual.
function _edge_curvature(I, σ, ω, iq, side, span)
    e = side === :low ? first(ω) : last(ω)
    ks = [k for k in eachindex(ω) if abs(ω[k] - e) <= span && isfinite(I[iq, k]) && (σ === nothing || σ[iq, k] > 0)]
    length(ks) < 4 && return (NaN, Inf)
    x = abs.(Float64.(ω[ks]) .- e)
    w = σ === nothing ? ones(length(ks)) : 1 ./ Float64.(σ[iq, ks])
    X = [ones(length(ks)) x x .^ 2] .* w
    y = Float64.(I[iq, ks]) .* w
    θ = X \ y
    C = inv(X' * X)
    σ === nothing && (C .*= sum(abs2, y .- X * θ) / max(length(ks) - 3, 1))
    return θ[3], sqrt(max(C[3, 3], 0.0))
end

"""
    prune_edge_tracks(r::ChildRidgeResult; σ=nothing, span, nσ=3, action=:drop)
        -> (; result, dropped, at_edge, truncated)

Child tracks that never leave the first or last energy bin have no measured maximum when the intensity there is
a tail or a flank of a feature outside the window. Such a track is tested column by column with a quadratic fit
of the intensity over the `span` (meV) next to the edge: a Gaussian line is concave within one standard deviation
of its centre and convex beyond it, so a convex edge (curvature > `nσ` errors) places the maximum outside the
window, while a concave edge places it at the window. Tracks with more convex than concave columns are removed
(`action=:drop`) or only reported (`action=:flag`); the others are kept and listed in `at_edge`. Tracks that leave
the edge somewhere are kept, and their edge columns are listed in `truncated` (a mode running out of the window).
`span` of about half the energy resolution (FWHM) is appropriate; `σ` is the intensity error of the map.
"""
function prune_edge_tracks(r::ChildRidgeResult; σ=nothing, span::Real, nσ::Real=3.0, action::Symbol=:drop)
    action in (:drop, :flag) || throw(ArgumentError("action must be :drop or :flag"))
    span > 0 || throw(ArgumentError("span must be positive"))
    c = r.candidates
    I, ω = c.I, c.ω
    σ === nothing || size(σ) == size(I) || throw(DimensionMismatch("σ must match the intensity map"))
    tol = 1.01 * abs(ω[2] - ω[1])
    on_low(x) = isfinite(x) && abs(x - first(ω)) <= tol
    on_high(x) = isfinite(x) && abs(x - last(ω)) <= tol
    dropped = NamedTuple[]; at_edge = NamedTuple[]; truncated = NamedTuple[]
    tracks = similar(r.tracks); children = copy(r.global_children)
    for (ip, T) in enumerate(r.tracks)
        rows = Int[]
        for b in axes(T, 1)
            cols = findall(isfinite, @view T[b, :])
            npin = count(i -> on_low(T[b, i]) || on_high(T[b, i]), cols)
            if isempty(cols) || npin < length(cols)
                npin > 0 && push!(truncated, (; parent=ip, child=b, columns=npin))
                push!(rows, b)
                continue
            end
            curv = [_edge_curvature(I, σ, ω, i, on_low(T[b, i]) ? :low : :high, span) for i in cols]
            concave = count(((k, e),) -> k < -nσ * e, curv)
            convex = count(((k, e),) -> k > nσ * e, curv)
            rec = (; parent=ip, child=b, columns=length(cols), concave, convex,
                   q=(c.q[first(cols)], c.q[last(cols)]), ω=Float64(T[b, first(cols)]))
            if concave > convex
                push!(at_edge, rec); push!(rows, b)
            else
                push!(dropped, rec)
                action === :flag && push!(rows, b)
            end
        end
        tracks[ip] = T[rows, :]
        children[ip] = length(rows)
    end
    result = ChildRidgeResult(c, r.group_parent, r.parent_groups, r.local_multiplicity, children, tracks,
                              r.support_mask, r.graph_nodes, r.graph_edges, r.split_nodes, r.merge_nodes,
                              r.crossing_points)
    return (; result, dropped, at_edge, truncated)
end
