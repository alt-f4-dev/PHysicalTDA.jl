#=
Quantum Fisher information (QFI) from the dynamical structure factor.

Conventions (Supplemental Material, Sec. S2):

    F_Q^αα(q, T) = ∫₀^∞ K_T(ω) S^αα(q, ω) dω,
    K_T(ω)       = 4 tanh(βω/2) (1 − e^{−βω}),     β = 1/(k_B T),

with S^αα normalized so that ∫ S^αα(q, ω) dω = ⟨Ô_q† Ô_q⟩ and inversion symmetry
assumed. Summing over components, F_Q = Σ_α F_Q^αα and S_mag = Σ_α S^αα, and

    nQFI(q, T) = F_Q(q, T) / (4 n_c S² N),

with n_c = 3 components for the component-summed response (12 S² N); for sites of
different spin, S² N → Σ_n S_n² (see `qfi_bound`). nQFI > m certifies at least
(m + 1)-partite entanglement. Without inversion symmetry, S(q, ω) is replaced by
[S(q, ω) + S(−q, ω)]/2 (see `symmetrize_q`).

Band-resolved contributions restrict the ω > 0 integral to disjoint supports
C^(b) (Eq. S29); F_Q = Σ_b F_Q^(b) + F_Q^(res) holds exactly for the measured bins.
=#

"""
    KB_MEV_PER_K

Boltzmann constant in meV/K (CODATA, exact): `0.08617333262`.
"""
const KB_MEV_PER_K = 0.08617333262

#----------------#
# Kernel / grids #
#----------------#

"""
    qfi_kernel(ω, T; kB=KB_MEV_PER_K)

QFI kernel `K_T(ω) = 4 tanh(βω/2) (1 − e^{−βω})` with `β = 1/(kB*T)`.

`ω` is an energy transfer and `T` a temperature; with the default `kB` they are in
meV and K. The kernel is the positive-frequency form, so it returns `0` for
`ω ≤ 0`. It satisfies `0 ≤ K_T ≤ 4`, tends to `4` as `T → 0` (`T == 0` returns
exactly `4` for `ω > 0`), and behaves as `2(βω)²` for `βω ≪ 1`.
"""
function qfi_kernel(ω::Real, T::Real; kB::Real=KB_MEV_PER_K)
    T >= 0 || throw(ArgumentError("temperature must be non-negative; got T = $T."))
    kB > 0 || throw(ArgumentError("kB must be positive; got kB = $kB."))
    ω > 0 || return 0.0
    T == 0 && return 4.0
    x = Float64(ω) / (Float64(kB) * Float64(T))
    return 4.0 * tanh(x / 2) * (-expm1(-x))
end

"""
    energy_bin_widths(ωs)

Widths `Δω_j` of energy bins whose centres are `ωs` (strictly increasing).

Interior widths are `(ω_{j+1} − ω_{j−1})/2`; the first and last bins take the
spacing to their single neighbour. For a uniform grid every width equals the
spacing.
"""
function energy_bin_widths(ωs)
    n = length(ωs)
    n >= 2 || throw(ArgumentError("need at least two energy bins to infer widths."))
    w = Vector{Float64}(undef, n)
    @inbounds for j in 1:n-1
        ωs[j+1] > ωs[j] || throw(ArgumentError("energy centres must be strictly increasing."))
    end
    w[1] = ωs[2] - ωs[1]
    w[n] = ωs[n] - ωs[n-1]
    @inbounds for j in 2:n-1
        w[j] = (ωs[j+1] - ωs[j-1]) / 2
    end
    return w
end

function _energy_weights(ωs, Δω)
    if Δω === nothing
        return energy_bin_widths(ωs)
    elseif Δω isa Real
        Δω > 0 || throw(ArgumentError("Δω must be positive; got $Δω."))
        return fill(Float64(Δω), length(ωs))
    else
        length(Δω) == length(ωs) ||
            throw(DimensionMismatch("Δω has length $(length(Δω)); expected $(length(ωs))."))
        all(>(0), Δω) || throw(ArgumentError("all bin widths Δω must be positive."))
        return Float64.(collect(Δω))
    end
end

# Columns that enter the positive-frequency integral.
function _included_columns(ωs, ωrange)
    lo, hi = ωrange
    lo <= hi || throw(ArgumentError("ωrange must satisfy lo ≤ hi; got $ωrange."))
    return [ω > max(lo, 0) && ω <= hi for ω in ωs]
end

function _check_grid(S, ωs)
    size(S, 2) == length(ωs) ||
        throw(DimensionMismatch("S has $(size(S, 2)) energy columns but ωs has length $(length(ωs))."))
end

function _check_same_size(A, S, name)
    A === nothing && return nothing
    size(A) == size(S) ||
        throw(DimensionMismatch("$name has size $(size(A)); expected $(size(S))."))
    return nothing
end

"""
    qfi_density(S, ωs, T; kB=KB_MEV_PER_K)

QFI spectral density `ℵ_T(q, ω) = K_T(ω) S(q, ω)` for an `nq × nω` matrix `S` whose
columns are the energies `ωs`. Columns with `ω ≤ 0` are zero; `NaN` (unmeasured)
bins stay `NaN`.
"""
function qfi_density(S::AbstractMatrix{<:Real}, ωs, T::Real; kB::Real=KB_MEV_PER_K)
    _check_grid(S, ωs)
    K = [qfi_kernel(ω, T; kB=kB) for ω in ωs]
    out = Matrix{Float64}(undef, size(S))
    @inbounds for j in axes(S, 2), i in axes(S, 1)
        s = Float64(S[i, j])
        out[i, j] = isnan(s) ? NaN : K[j] * s
    end
    return out
end

#-----------#
# Total QFI #
#-----------#

"""
    QFIResult

Momentum-resolved QFI returned by [`qfi`](@ref).

- `FQ`    :: `F_Q(q_i, T)` for each row of `S`.
- `σFQ`   :: propagated one-standard-deviation uncertainty (zeros when no `σ` was given).
- `nbins` :: number of measured (non-`NaN`) bins entering each `F_Q(q_i, T)`.
- `T`     :: temperature used in the kernel.
- `σsys`  :: systematic uncertainty fully correlated across the energies of each row (zeros when no
             `σ_sys` was given); see [`qfi`](@ref).
"""
struct QFIResult
    FQ::Vector{Float64}
    σFQ::Vector{Float64}
    nbins::Vector{Int}
    T::Float64
    σsys::Vector{Float64}
    systematic_bound::Bool
end

QFIResult(FQ, σFQ, nbins, T, σsys) = QFIResult(FQ, σFQ, nbins, T, σsys, false)

QFIResult(FQ, σFQ, nbins, T) = QFIResult(FQ, σFQ, nbins, T, zeros(length(FQ)))

"""
    qfi(S, ωs, T; σ=nothing, mask=nothing, ωrange=(0, Inf), Δω=nothing, kB=KB_MEV_PER_K) -> QFIResult

Momentum-resolved QFI `F_Q(q_i, T) = Σ_j K_T(ω_j) S(q_i, ω_j) Δω_j` over the bins with
`ω_j > max(ωrange[1], 0)` and `ω_j ≤ ωrange[2]`.

- `S`      :: `nq × nω` dynamical structure factor; rows are momenta, columns the energies `ωs`.
              Pass the component-summed `S_mag` for the component-summed QFI.
- `σ`      :: optional `nq × nω` standard deviations of `S`; bins are treated as
              independent, so `σFQ² = Σ_j (K_T Δω_j σ_ij)²`.
- `mask`   :: optional `nq × nω` Bool matrix; only `true` bins are summed.
- `ωrange` :: energy window; set `ωrange[1]` above the elastic line to exclude it.
- `Δω`     :: bin widths (scalar or vector); inferred from `ωs` by default
              ([`energy_bin_widths`](@ref)).
- `σ_sys`  :: optional `nq × nω` systematic uncertainties fully correlated across the energies of a
              row; use the histogram/cut overload for background errors; `σsys_i = Σ_j K_T Δω_j σ_sys,ij`.

`covariance` holds unique off-diagonal `(i,j,value)` entries in column-major linear indexing, with `σ` supplying the diagonal. `systematic_bound=true` treats `σ_sys` as a bound under unknown correlations rather than an independent one-standard-deviation source. A bound on standard deviation is not a confidence interval.

Bins where `S` (or `σ`) is `NaN` are treated as unmeasured and skipped. Because
`K_T ≥ 0`, restricting the sum to measured bins of a non-negative magnetic response
gives a lower bound on the full integral; subtracted backgrounds that leave negative
bins are summed as they are.
"""
function qfi(S::AbstractMatrix{<:Real}, ωs, T::Real;
             σ::Union{Nothing,AbstractMatrix{<:Real}}=nothing,
             mask::Union{Nothing,AbstractMatrix{Bool}}=nothing,
             ωrange::Tuple{<:Real,<:Real}=(0, Inf),
             Δω=nothing,
             kB::Real=KB_MEV_PER_K,
             σ_sys::Union{Nothing,AbstractMatrix{<:Real}}=nothing, covariance=(), weights=nothing, systematic_bound::Bool=false)
    _check_grid(S, ωs)
    _check_same_size(σ, S, "σ")
    _check_same_size(mask, S, "mask")
    _check_same_size(σ_sys, S, "σ_sys")
    _check_same_size(weights, S, "weights")
    weights === nothing || all(x -> isfinite(x) && 0 <= x <= 1, weights) || throw(ArgumentError("weights must lie in [0,1]"))
    K = [qfi_kernel(ω, T; kB=kB) for ω in ωs]
    w = _energy_weights(ωs, Δω)
    cols = _included_columns(ωs, ωrange)
    nq = size(S, 1)
    FQ = zeros(Float64, nq); var = zeros(Float64, nq); nb = zeros(Int, nq); sys = zeros(Float64, nq)
    coefficients = isempty(covariance) ? nothing : zeros(size(S))
    @inbounds for (jj, j) in enumerate(axes(S, 2))
        cols[jj] || continue
        c = K[jj] * w[jj]
        for (ii, i) in enumerate(axes(S, 1))
            mask === nothing || mask[i, j] || continue
            s = Float64(S[i, j])
            isnan(s) && continue
            e = σ === nothing ? 0.0 : Float64(σ[i, j])
            isnan(e) && continue
            a = weights === nothing ? c : c * weights[i,j]
            weights !== nothing && iszero(weights[i,j]) && continue
            coefficients === nothing || (coefficients[ii,jj] = a)
            FQ[ii] += a * s
            var[ii] += (a * e)^2
            nb[ii] += 1
            if σ_sys !== nothing
                b = Float64(σ_sys[i, j])
                isfinite(b) && (sys[ii] += a * abs(b))
            end
        end
    end
    if coefficients !== nothing
        σ === nothing && throw(ArgumentError("covariance requires diagonal standard deviations σ"))
        for (i,j,v) in covariance
            1 <= i < j <= length(S) && isfinite(v) || throw(ArgumentError("invalid off-diagonal covariance entry"))
            r = mod1(i,nq)
            r == mod1(j,nq) || continue
            var[r] += 2 * coefficients[i] * coefficients[j] * v
        end
    end
    any(x -> x < -1e-10, var) && throw(ArgumentError("negative propagated variance"))
    return QFIResult(FQ, sqrt.(max.(var,0)), nb, Float64(T), sys, systematic_bound)
end

"""
    qfi_uncertainty(r::QFIResult; scale_σ=0, systematic=true)

Total one-standard-deviation uncertainty of `F_Q`: the statistical `σFQ`, the correlated systematic `σsys`
(with `systematic = true`) and a relative scale uncertainty `scale_σ · F_Q`, added in quadrature for independent sources. With `systematic_bound=true` in the result, all contributions are added linearly to bound arbitrary correlations.
"""
function qfi_uncertainty(r::QFIResult; scale_σ::Real=0, systematic::Bool=true)
    isfinite(scale_σ) && scale_σ >= 0 || throw(ArgumentError("scale_σ must be finite and non-negative; got $scale_σ."))
    if r.systematic_bound && systematic
        return r.σFQ .+ r.σsys .+ abs.(scale_σ .* r.FQ)
    end
    return sqrt.(r.σFQ .^ 2 .+ (systematic ? r.σsys .^ 2 : 0.0) .+ (scale_σ .* r.FQ) .^ 2)
end

#-------------------------#
# Normalization & witness #
#-------------------------#

"""
    qfi_bound(; S=nothing, N=nothing, spins=nothing, bound=nothing, ncomponents=3)

Separable (1-producible) bound `B` used to normalize the QFI, `nQFI = F_Q / B`.
Give exactly one of:

- `S` (and optionally `N`, default 1): `N` sites of equal spin `S`,
  `B = 4 n_c S² N` (`12 S² N` for the component-summed response, Eq. S28).
- `spins`: the spin of every site in the normalization volume, for systems with
  several magnetic species or spin sizes, `B = 4 n_c Σ_n S_n²`.
- `bound`: `B` itself, for local operators other than spin components.

`n_c = ncomponents` is the number of spin components summed in `S(q, ω)` (3 for
`S_mag`).

For local operators with ranges `Δ_n = o_max − o_min`, any `m`-producible state
satisfies `F_Q ≤ m Σ_n Δ_n²` (Cauchy–Schwarz on each block of at most `m` sites),
and `Δ_n² = 4 S_n²` for a spin component. Hence `nQFI > m` certifies at least
`(m + 1)`-partite entanglement; for equal spins this is the bound of Eq. S26.
"""
function qfi_bound(; S::Union{Nothing,Real}=nothing, N::Union{Nothing,Real}=nothing,
                   spins::Union{Nothing,AbstractVector{<:Real}}=nothing,
                   bound::Union{Nothing,Real}=nothing, ncomponents::Integer=3)
    count(!isnothing, (S, spins, bound)) == 1 ||
        throw(ArgumentError("give exactly one of `S`, `spins` or `bound`."))
    1 <= ncomponents <= 3 || throw(ArgumentError("ncomponents must be 1, 2 or 3; got $ncomponents."))
    if bound !== nothing
        N === nothing || throw(ArgumentError("`N` cannot be combined with an explicit `bound`."))
        bound > 0 || throw(ArgumentError("bound must be positive; got $bound."))
        return Float64(bound)
    elseif spins !== nothing
        N === nothing || throw(ArgumentError("`N` cannot be combined with `spins`; `spins` lists every site."))
        isempty(spins) && throw(ArgumentError("spins must not be empty."))
        all(>(0), spins) || throw(ArgumentError("all spins must be positive."))
        return 4 * ncomponents * sum(abs2, Float64.(spins))
    else
        Nv = N === nothing ? 1.0 : Float64(N)
        S > 0 || throw(ArgumentError("spin S must be positive; got $S."))
        Nv > 0 || throw(ArgumentError("N must be positive; got $N."))
        return 4 * ncomponents * Float64(S)^2 * Nv
    end
end

"""
    nqfi(FQ; S, N=1, ncomponents=3)
    nqfi(FQ; spins, ncomponents=3)
    nqfi(FQ; bound)
    nqfi(r::QFIResult; kwargs...)

Normalized QFI `F_Q / B` with the bound `B` from [`qfi_bound`](@ref). For equal spins
and the component-summed response this is `F_Q / (12 S² N)` (Eq. S28).

Use `N = 1` (or the spins of one formula unit's magnetic sites) when `S(q, ω)` is
normalized per magnetic ion (per formula unit); use the full site count when it is
normalized to the whole system.
"""
nqfi(FQ::AbstractVector{<:Real}; kwargs...) = Float64.(FQ) ./ qfi_bound(; kwargs...)
nqfi(r::QFIResult; kwargs...) = nqfi(r.FQ; kwargs...)

"""
    nqfi_lower_bound(r::QFIResult; nσ=2, scale_σ=0, systematic=true, bound_kwargs...)

Conservative normalized QFI `(F_Q − nσ σ_tot) / B`, with `B` from [`qfi_bound`](@ref)
(`S`/`N`, `spins` or `bound`, and `ncomponents`) and `σ_tot` from [`qfi_uncertainty`](@ref):
the statistical uncertainty, any correlated systematic `σsys`, and the relative scale
uncertainty `scale_σ` (for example `σ_κ/κ`), in quadrature. With the defaults and no `σ_sys`,
this is `(F_Q − nσ σ_FQ) / B`.
"""
function nqfi_lower_bound(r::QFIResult; nσ::Real=2, scale_σ::Real=0, systematic::Bool=true, kwargs...)
    nσ >= 0 || throw(ArgumentError("nσ must be non-negative; got $nσ."))
    return (r.FQ .- nσ .* qfi_uncertainty(r; scale_σ, systematic)) ./ qfi_bound(; kwargs...)
end

"""
    qfi_witness(r::QFIResult; m=1, nσ=2, scale_σ=0, systematic=true, bound_kwargs...)

Entanglement-witness criterion `G_m(q, T)` (Eq. S30). The normalization is given as
for [`qfi_bound`](@ref) (`S`/`N`, `spins` or `bound`, and `ncomponents`). Returns a
named tuple

- `nqfi_lb`   :: conservative normalized QFI ([`nqfi_lower_bound`](@ref)).
- `certified` :: `G_m = 1` (`true`) where `nqfi_lb > m`, i.e. at least
                 `(m + 1)`-partite entanglement is certified at that momentum.
- `m`         :: the depth threshold used.

`false` means only that entanglement was not certified.
"""
function qfi_witness(r::QFIResult; m::Integer=1, nσ::Real=2, scale_σ::Real=0, systematic::Bool=true, kwargs...)
    m >= 1 || throw(ArgumentError("m must be a positive integer; got $m."))
    lb = nqfi_lower_bound(r; nσ=nσ, scale_σ, systematic, kwargs...)
    return (nqfi_lb=lb, certified=BitVector(lb .> m), m=Int(m))
end

#---------------#
# Band supports #
#---------------#

"""
    band_supports(result, nq, nω; support=:components)
    band_supports(domains, nq, nω)

One `nq × nω` `BitMatrix` per parent band `b`, marking the support `C^(b)` used for
band-resolved QFI.

For an [`adaptive_autosplitbands2d`](@ref) result:

- `support = :components` (default): the union over `ℓ` of the retained connected
  components `C^(b,ℓ)` of parent `b` (exact pixel membership), as in Eq. S29.
- `support = :domains`: the q-first energy windows `result.qfirst.domains`.

A domain list is indexed as `domains[iq][b]`, an energy-index range for parent `b`
at momentum row `iq`.

    band_supports(result, rebin::RebinResult; support=:components)

Supports for a segmentation run on the rebinned grid of [`rebin_to_resolution`](@ref), mapped
back to the original grid with [`upsample_mask`](@ref), so that band-resolved QFI can be computed
at full resolution. Bins dropped by the rebinning (`remainder = :drop`) belong to no band and
enter the residual; use `remainder = :merge` to keep every bin.
"""
function band_supports(result, nq::Integer, nω::Integer; support::Symbol=:components)
    if support === :components
        nb = result.qfirst.nparents
        masks = [falses(nq, nω) for _ in 1:nb]
        for c in result.components
            1 <= c.parent_band <= nb || continue
            M = masks[c.parent_band]
            for li in c.linear_indices
                1 <= li <= nq * nω ||
                    throw(DimensionMismatch("component pixel $li lies outside an $nq × $nω grid; " *
                                            "S must be on the grid the segmentation was run on."))
                M[li] = true
            end
        end
        return masks
    elseif support === :domains
        return band_supports(result.qfirst.domains, nq, nω)
    else
        throw(ArgumentError("support must be :components or :domains; got $support."))
    end
end

function band_supports(result, rebin::RebinResult; support::Symbol=:components)
    mq, mω = size(rebin.I)
    return [upsample_mask(M, rebin) for M in band_supports(result, mq, mω; support=support)]
end

function band_supports(domains::AbstractVector, nq::Integer, nω::Integer)
    length(domains) == nq ||
        throw(DimensionMismatch("domains has $(length(domains)) rows; expected $nq."))
    nb = maximum((length(d) for d in domains); init=0)
    masks = [falses(nq, nω) for _ in 1:nb]
    for iq in 1:nq, (b, r) in enumerate(domains[iq])
        isempty(r) && continue
        (first(r) >= 1 && last(r) <= nω) ||
            throw(DimensionMismatch("domain range $r at row $iq lies outside 1:$nω."))
        masks[b][iq, r] .= true
    end
    return masks
end

#--------------------#
# Band-resolved QFI  #
#--------------------#

"""
    BandQFIResult

Band-resolved QFI returned by [`band_qfi`](@ref). With `nb` bands and `nq` momenta:

- `total` :: [`QFIResult`](@ref) over all included measured bins.
- `FQ`, `σFQ` :: `nb × nq` band contributions `F_Q^(b)(q, T)` and uncertainties.
- `FQres`, `σres` :: residual `F_Q^(res)` from included bins outside every support.
- `ξ`, `σξ` :: `nb × nq` relative contributions `F_Q^(b) / F_Q` (Eq. S31) and their
  uncertainties; `NaN` where `F_Q ≤ 0`. The denominator is the QFI over the
  measured domain, i.e. `ξ_b^obs` when only part of the spectrum was measured.
  `σξ` is statistical; additive systematics need not cancel; `σξ` conditions on their values. A common multiplicative scale cancels.
- `σsys` :: `nb × nq` correlated systematic uncertainty of each band (zeros without `σ_sys`).

`total.FQ == vec(sum(FQ; dims=1)) .+ FQres` up to rounding.
"""
struct BandQFIResult
    total::QFIResult
    FQ::Matrix{Float64}
    σFQ::Matrix{Float64}
    FQres::Vector{Float64}
    σres::Vector{Float64}
    ξ::Matrix{Float64}
    σξ::Matrix{Float64}
    σsys::Matrix{Float64}
end

BandQFIResult(total, FQ, σFQ, FQres, σres, ξ, σξ) = BandQFIResult(total, FQ, σFQ, FQres, σres, ξ, σξ, zeros(size(FQ)))

"""
    band_qfi(S, supports, ωs, T; σ=nothing, ωrange=(0, Inf), Δω=nothing, kB=KB_MEV_PER_K)
    band_qfi(S, result, ωs, T; support=:components, kwargs...)

Band-resolved QFI (Eq. S29) for disjoint supports `C^(b)`, given either as a vector
of `nq × nω` Boolean masks or fractional weights, or as an [`adaptive_autosplitbands2d`](@ref) result (see
[`band_supports`](@ref)). Keywords are as for [`qfi`](@ref).

The decomposition is linear in `S` for fixed supports and exact over the measured
bins: `F_Q = Σ_b F_Q^(b) + F_Q^(res)`. Boolean supports must be disjoint. Real-valued membership weights must be in [0,1] and sum to at most one per bin; the residual receives the complement. Weights are fixed for uncertainty propagation, and fractional allocations at unresolved junctions are model-dependent.

The supports must be on the grid of `S`. The segmentation itself is
data-dependent, so it is usually run on the intensity map and the supports are
then applied to the converted `S_mag` on the same grid.
"""
function band_qfi(S::AbstractMatrix{<:Real}, supports::AbstractVector{<:AbstractMatrix{<:Real}},
                  ωs, T::Real;
                  σ::Union{Nothing,AbstractMatrix{<:Real}}=nothing,
                  ωrange::Tuple{<:Real,<:Real}=(0, Inf),
                  Δω=nothing,
                  kB::Real=KB_MEV_PER_K,
                  σ_sys::Union{Nothing,AbstractMatrix{<:Real}}=nothing, covariance=(), systematic_bound::Bool=false)
    _check_grid(S, ωs)
    coverage = zeros(Float64, size(S))
    for (b, M) in enumerate(supports)
        size(M) == size(S) || throw(DimensionMismatch("support $b must match S"))
        all(x -> isfinite(x) && 0 <= x <= 1, M) || throw(ArgumentError("support weights must lie in [0,1]"))
        coverage .+= M
    end
    any(>(1 + 8eps(Float64)), coverage) && throw(ArgumentError("band supports overlap or weights sum above one"))
    kw = (;σ, ωrange, Δω, kB, σ_sys, covariance, systematic_bound)
    total = qfi(S, ωs, T; kw...)
    nb, nq = length(supports), size(S,1)
    FQ, σFQ, σsys = zeros(nb,nq), zeros(nb,nq), zeros(nb,nq)
    for (b,M) in enumerate(supports)
        rb = qfi(S, ωs, T; weights=M, kw...)
        FQ[b,:], σFQ[b,:], σsys[b,:] = rb.FQ, rb.σFQ, rb.σsys
    end
    rres = qfi(S, ωs, T; weights=max.(1 .- coverage,0), kw...)
    ξ, σξ = fill(NaN,nb,nq), fill(NaN,nb,nq)
    c = [qfi_kernel(ω,T;kB) for ω in ωs] .* _energy_weights(ωs,Δω) .* _included_columns(ωs,ωrange)
    for b in 1:nb
        gradient = zeros(size(S))
        for i in 1:nq
            F = total.FQ[i]
            F > 0 || continue
            ξ[b,i] = FQ[b,i]/F
            for j in eachindex(c)
                isnan(S[i,j]) && continue
                σ !== nothing && isnan(σ[i,j]) && continue
                gradient[i,j] = c[j]*(supports[b][i,j]-ξ[b,i])/F
            end
        end
        v = zeros(nq)
        if σ !== nothing
            for j in eachindex(c), i in 1:nq
                iszero(gradient[i,j]) && continue
                v[i] += (gradient[i,j]*σ[i,j])^2
            end
            for (i,j,x) in covariance
                r = mod1(i,nq)
                r == mod1(j,nq) || continue
                v[r] += 2gradient[i]*gradient[j]*x
            end
        end
        for i in 1:nq
            total.FQ[i] > 0 || continue
            σξ[b,i] = sqrt(max(v[i],0))
        end
    end
    return BandQFIResult(total,FQ,σFQ,rres.FQ,rres.σFQ,ξ,σξ,σsys)
end

function band_qfi(S::AbstractMatrix{<:Real}, result::NamedTuple, ωs, T::Real;
                  support::Symbol=:components, kwargs...)
    masks = band_supports(result, size(S, 1), size(S, 2); support=support)
    return band_qfi(S, masks, ωs, T; kwargs...)
end

"""
    band_dependence(br::BandQFIResult; m=1, nσ=2, bound_kwargs...)

Leave-one-band-out test of a certified witness. For each band `b`,

    nQFI_lb^(−b) = nQFI_lb − F_Q^(b) / B,

using the point estimate `F_Q^(b)` and the bound `B` from [`qfi_bound`](@ref)
(`S`/`N`, `spins` or `bound`, and `ncomponents`). Returns a named tuple

- `nqfi_lb`           :: `nQFI_lb(q)` of the full measured response.
- `certified`         :: `nqfi_lb .> m`.
- `nqfi_lb_without`   :: `nb × nq` values of `nQFI_lb^(−b)`.
- `certified_without` :: `nb × nq`, whether the certificate survives removing band `b`.

A certificate that is lost when `b` is removed depends on that band. This
attributes contribution, not an entanglement depth per band.
"""
function band_dependence(br::BandQFIResult; m::Integer=1, nσ::Real=2, scale_σ::Real=0, systematic::Bool=true,
                         kwargs...)
    w = qfi_witness(br.total; m=m, nσ=nσ, scale_σ, systematic, kwargs...)
    B = qfi_bound(; kwargs...)
    without = w.nqfi_lb' .- br.FQ ./ B
    return (nqfi_lb=w.nqfi_lb, certified=w.certified,
            nqfi_lb_without=Matrix(without), certified_without=BitMatrix(without .> m))
end

"""
    qfi_sensitivity(S, ωs, T; lower_limits, upper=Inf, m=1, nσ=2, scale_σ=0, systematic=true,
                    σ=nothing, σ_sys=nothing, mask=nothing, Δω=nothing, kB=KB_MEV_PER_K, bound_kwargs...)

`F_Q(q)` and the witness for each lower energy limit in `lower_limits` (the window `(E_min, upper)`), to show how
much of the certificate rests on low energies near the elastic line. Returns `(lower_limits, FQ, σFQ, σsys,
nqfi_lb, certified)`, with one row per limit and one column per momentum.
"""
function qfi_sensitivity(S::AbstractMatrix{<:Real}, ωs, T::Real; lower_limits, upper::Real=Inf, m::Integer=1,
                         nσ::Real=2, scale_σ::Real=0, systematic::Bool=true, σ=nothing, σ_sys=nothing, mask=nothing, covariance=(), systematic_bound::Bool=false,
                         Δω=nothing, kB::Real=KB_MEV_PER_K, kwargs...)
    limits = collect(Float64, lower_limits)
    isempty(limits) && throw(ArgumentError("supply at least one lower limit"))
    nq = size(S, 1)
    FQ, σFQ, σsys, lb = (zeros(length(limits), nq) for _ in 1:4)
    certified = falses(length(limits), nq)
    for (k, emin) in enumerate(limits)
        r = qfi(S, ωs, T; σ, σ_sys, mask, Δω, kB, covariance, systematic_bound, ωrange=(emin, upper))
        w = qfi_witness(r; m, nσ, scale_σ, systematic, kwargs...)
        FQ[k, :] .= r.FQ; σFQ[k, :] .= r.σFQ; σsys[k, :] .= r.σsys
        lb[k, :] .= w.nqfi_lb; certified[k, :] .= w.certified
    end
    return (lower_limits=limits, FQ, σFQ, σsys, nqfi_lb=lb, certified)
end

"""
    compare_band_qfi(a::BandQFIResult, b::BandQFIResult; nσ=2)

Compare the band fractions `ξ` of the same spectrum from two sets of supports (for example resolution-matched and
refined). Returns `(Δξ, σΔξ, ΔFQ, consistent)` with `Δξ = ξ_a − ξ_b`, `σΔξ = σξ_a + σξ_b` (an upper bound for unknown covariance) and `consistent = |Δξ| ≤ nσ σΔξ`, per band and momentum. The scale cancels in `ξ`. Pass `cross_covariance` for known paired fraction covariances or `independent=true` for separate independent data. Identical result objects have zero difference uncertainty.
"""
function compare_band_qfi(a::BandQFIResult, b::BandQFIResult; nσ::Real=2, cross_covariance=nothing, independent::Bool=false)
    size(a.ξ) == size(b.ξ) || throw(DimensionMismatch("band results must have the same bands and momenta"))
    nσ >= 0 || throw(ArgumentError("nσ must be non-negative; got $nσ."))
    Δξ = a.ξ .- b.ξ
    σΔξ = if cross_covariance !== nothing
        size(cross_covariance) == size(a.ξ) || throw(DimensionMismatch("cross covariance must match band fractions"))
        independent && throw(ArgumentError("choose covariance or independence"))
        all((abs.(cross_covariance) .<= a.σξ .* b.σξ .+ 1e-12) .| isnan.(a.σξ .* b.σξ)) || throw(ArgumentError("invalid cross covariance"))
        sqrt.(max.(a.σξ .^ 2 .+ b.σξ .^ 2 .- 2 .* cross_covariance,0))
    elseif a === b
        zero.(a.σξ)
    elseif independent
        hypot.(a.σξ,b.σξ)
    else
        a.σξ .+ b.σξ
    end
    return (Δξ=Δξ, σΔξ=σΔξ, ΔFQ=a.FQ .- b.FQ, consistent=BitMatrix(abs.(Δξ) .<= nσ .* σΔξ))
end

#------------------------------#
# Symmetrization over q and −q #
#------------------------------#

"""
    symmetrize_q(S, qs; σ=nothing, minus=q -> .-q, atol=1e-8) -> (S, σ, partner)

Symmetrize `S(q, ω)` over `q` and `−q`: row `i` becomes `[S(q_i, ω) + S(−q_i, ω)] / 2`.

The positive-frequency QFI of Eq. S25 assumes `S(q, ω) = S(−q, ω)`. In general the
momentum-resolved QFI, `F_Q[X̂_q] + F_Q[Ŷ_q]` with the Hermitian quadratures of `Ô_q`, is

    F_Q(q, T) = ∫₀^∞ K_T(ω) [S(q, ω) + S(−q, ω)] / 2 dω,

so applying [`qfi`](@ref) to the symmetrized `S` gives the QFI without assuming
inversion symmetry; for a symmetric response it changes nothing.

- `qs`    :: momenta of the rows, as numbers, tuples or vectors (e.g. `(h, k, l)`).
- `minus` :: map from `q` to the momentum paired with it, `−q` (`.-q`) by default. Supply an
             equivalent point (e.g. `−q + G` for a reciprocal-lattice vector `G`) when
             `−q` itself is not on the measured path and the response is periodic.
- `atol`  :: tolerance for matching `minus(q_i)` to a row, as a Euclidean distance.
- `σ`     :: optional uncertainties, combined as `√(σ_i² + σ_j²)/2` for `i ≠ j`.

Rows whose partner is not on the grid, and bins where either partner is `NaN`,
become `NaN` (unmeasured). `partner[i]` is the matched row index, or `0` when
there is none.
"""
function symmetrize_q(S::AbstractMatrix{<:Real}, qs;
                      σ::Union{Nothing,AbstractMatrix{<:Real}}=nothing,
                      minus=q -> .-q, atol::Real=1e-8)
    nq, nω = size(S)
    length(qs) == nq || throw(DimensionMismatch("qs has length $(length(qs)); expected $nq rows."))
    _check_same_size(σ, S, "σ")
    qv = [collect(Float64, q) for q in qs]
    partner = zeros(Int, nq)
    for i in 1:nq
        target = collect(Float64, minus(qs[i]))
        best, dbest = 0, Inf
        for j in 1:nq
            length(qv[j]) == length(target) ||
                throw(DimensionMismatch("minus(q) has dimension $(length(target)); q has $(length(qv[j]))."))
            d = sqrt(sum(abs2, qv[j] .- target))
            d < dbest && ((best, dbest) = (j, d))
        end
        partner[i] = dbest <= atol ? best : 0
    end
    Ssym = fill(NaN, nq, nω)
    σsym = σ === nothing ? nothing : fill(NaN, nq, nω)
    @inbounds for i in 1:nq
        j = partner[i]
        j == 0 && continue
        for k in 1:nω
            a, b = Float64(S[i, k]), Float64(S[j, k])
            (isnan(a) || isnan(b)) && continue
            Ssym[i, k] = (a + b) / 2
            if σ !== nothing
                ea, eb = Float64(σ[i, k]), Float64(σ[j, k])
                σsym[i, k] = i == j ? ea : sqrt(ea^2 + eb^2) / 2
            end
        end
    end
    return (Ssym, σsym, partner)
end

#--------------------------------------#
# Converting intensity to S_mag(q, ω)  #
#--------------------------------------#

"""
    MN2_J0

Dipole-approximation `⟨j₀⟩` coefficients `(A, a, B, b, C, c, D)` for Mn²⁺
(P. J. Brown, International Tables for Crystallography Vol. C, Sec. 4.4.5):
`(0.4220, 17.6840, 0.5948, 6.0050, 0.0043, -0.6090, -0.0219)`. Provided as a
convenience; no function uses it unless it is passed explicitly.
"""
const MN2_J0 = (0.4220, 17.6840, 0.5948, 6.0050, 0.0043, -0.6090, -0.0219)

"""
    magnetic_form_factor(Q, coeffs)

Dipole-approximation magnetic form factor
`⟨j₀⟩(s) = A e^{−a s²} + B e^{−b s²} + C e^{−c s²} + D` with `s = Q/(4π)` and `Q` in Å⁻¹,
for the ion described by `coeffs = (A, a, B, b, C, c, D)` (e.g. [`MN2_J0`](@ref), or a
row of the ⟨j₀⟩ tables of Brown, International Tables for Crystallography Vol. C).
"""
function magnetic_form_factor(Q::Real, coeffs)
    length(coeffs) == 7 ||
        throw(ArgumentError("form-factor coefficients must be (A, a, B, b, C, c, D); got $(length(coeffs)) values."))
    A, a, B, b, C, c, D = coeffs
    s2 = (Float64(Q) / (4π))^2
    return A * exp(-a * s2) + B * exp(-b * s2) + C * exp(-c * s2) + D
end

_form_factor_function(f::Function) = f
_form_factor_function(c::Union{Tuple,AbstractVector}) = Q -> magnetic_form_factor(Q, c)
_form_factor_function(x) =
    throw(ArgumentError("form_factor must be a function of |Q| or a coefficient tuple (A, a, B, b, C, c, D)."))

"""
    to_smag(I, Qmag; form_factor, σ=nothing, g=2, polarization=3/2, scale=1) -> (S, σ)

Convert a background-subtracted magnetic intensity `I(q, ω)` (`nq × nω`) into the
component-summed `S_mag(q, ω)`:

    S_mag = scale × polarization × I / ((g/2)² F(|Q|)²).

- `Qmag`         :: `|Q|` in Å⁻¹, either one value per row (`nq`) or one per bin (`nq × nω`).
- `form_factor`  :: required. The magnetic form factor of the ion, as a function of `|Q|`
                    or as `⟨j₀⟩` coefficients `(A, a, B, b, C, c, D)` (see
                    [`magnetic_form_factor`](@ref)). Pass `Q -> 1.0` to skip the correction.
- `g`            :: Landé g-factor (spin-only value 2 by default).
- `polarization` :: ratio of the component-summed response to the unpolarized cross
                    section. Unpolarized neutrons measure `Σ_α (1 − Q̂_α²) S^αα`; for an
                    isotropic response this is `2/3` of `S_mag`, hence the default `3/2`.
                    Supply the appropriate factor for an anisotropic response.
- `scale`        :: absolute-normalization factor. With the unpolarized magnetic cross
                    section `d²σ/dΩdE = (γr₀)² (k_f/k_i) [(g/2)F(Q)]² e^{−2W} Σ_αβ (δ_αβ − Q̂_αQ̂_β) S^αβ`,
                    `scale` converts `I` (in absolute units) to `S` per magnetic ion: divide by
                    `(γr₀)² ≈ 0.2905 b`, by `k_f/k_i` and `e^{−2W}` if not already removed, and by
                    the number of magnetic ions in the normalization volume.

Returns the converted `S` and, when `σ` is given, its uncertainties (scaled the same
way; the uncertainty of `scale` itself is not propagated). `NaN` bins stay `NaN`.
Applying the conversion is the caller's choice: none of the QFI functions apply it
implicitly.
"""
function to_smag(I::AbstractMatrix{<:Real}, Qmag;
                 form_factor,
                 σ::Union{Nothing,AbstractMatrix{<:Real}}=nothing,
                 g::Real=2, polarization::Real=3/2, scale::Real=1)
    _check_same_size(σ, I, "σ")
    F = _form_factor_function(form_factor)
    nq, nω = size(I)
    Qm = if Qmag isa AbstractVector
        length(Qmag) == nq || throw(DimensionMismatch("Qmag has length $(length(Qmag)); expected $nq."))
        repeat(Float64.(collect(Qmag)), 1, nω)
    else
        size(Qmag) == size(I) || throw(DimensionMismatch("Qmag has size $(size(Qmag)); expected $(size(I))."))
        Float64.(Qmag)
    end
    factor = similar(Qm)
    @inbounds for k in eachindex(Qm)
        Fk = F(Qm[k])
        factor[k] = scale * polarization / ((g / 2)^2 * Fk^2)
    end
    S = Float64.(I) .* factor
    σS = σ === nothing ? nothing : abs.(Float64.(σ) .* factor)
    return (S, σS)
end

# A histogram retains numerator covariance and the separate background bound through reductions.
function _histogram_qfi_inputs(h::NormalizedHistogram{2}, scale, background_model)
    energy_axis(h) == 2 || throw(ArgumentError("QFI requires momentum rows and energy columns"))
    isfinite(scale) && scale > 0 || throw(ArgumentError("scale must be finite and positive"))
    background_model in (:bound,:independent) || throw(ArgumentError("background_model must be :bound or :independent"))
    bound = background_model === :bound
    variance = bound ? get(h.meta,:counting_variance,h.D2) : h.D2
    entries = bound ? get(h.meta,:counting_covariance,_numerator_covariance(h)) : _numerator_covariance(h)
    σ = variance === nothing ? nothing : map((v,n) -> n>0 ? scale*sqrt(v)/n : NaN,variance,h.N)
    bg = bound ? get(h.meta,:background_bound,nothing) : nothing
    σ_sys = bg === nothing ? nothing : map((v,n) -> n>0 ? scale*v/n : NaN,bg,h.N)
    covariance = [(i,j,scale^2*v/(h.N[i]*h.N[j])) for (i,j,v) in entries if h.N[i]>0 && h.N[j]>0]
    return scale .* intensity(h), (;σ,σ_sys,covariance,systematic_bound=bg !== nothing && any(>(0),bg),Δω=diff(h.edges[2]))
end

"""
    qfi(h::NormalizedHistogram{2}, T; scale=1, background_model=:bound, kwargs...)
    qfi(cut::NamedTuple, T; kwargs...)

Integrate a magnetic histogram or `cut_path` result with its actual energy-bin widths and counting covariance. The default `:bound` propagates the background uncertainty separately as a marginal standard-deviation bound, allowing arbitrary correlations with counting and between background estimates. `:independent` instead uses the legacy independent-source background variance; these are alternative assumptions. `scale` converts the magnetic response to absolute units.
"""
function qfi(h::NormalizedHistogram{2}, T::Real; scale::Real=1, background_model::Symbol=:bound, kwargs...)
    S, kw = _histogram_qfi_inputs(h,scale,background_model)
    return qfi(S,h.centres[2],T;kw...,kwargs...)
end
qfi(cut::NamedTuple,T::Real;kwargs...) = qfi(cut_histogram(cut),T;kwargs...)

"""
    band_qfi(h::NormalizedHistogram{2}, supports, T; scale=1, background_model=:bound, kwargs...)

Apply disjoint or fractional supports to a magnetic histogram with the same uncertainty contract as `qfi(h,T)`.
"""
function band_qfi(h::NormalizedHistogram{2}, supports,T::Real;scale::Real=1,background_model::Symbol=:bound,kwargs...)
    S, kw = _histogram_qfi_inputs(h,scale,background_model)
    return band_qfi(S,supports,h.centres[2],T;kw...,kwargs...)
end
band_qfi(cut::NamedTuple,supports,T::Real;kwargs...) = band_qfi(cut_histogram(cut),supports,T;kwargs...)
