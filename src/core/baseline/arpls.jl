"""
    arpls(
        intensities::AbstractVector{<:Real};
        λ::Real=1e5,
        ratio::Real=1e-3,
        maxiter::Integer=10_000,
        nonnegative::Bool=false,
        variances=nothing,
        variancefloor::Real=1e-12,
        peakthreshold::Real=10.0,
        peakslope::Real=0.5,
        zerothreshold::Real=1e-8,
        zerofractionthreshold::Real=0.2,
        zeroweight::Real=0.01,
        positions=nothing
    ) -> Vector{Float64}

    arpls(msm::MassScanMatrix; spacing::Symbol=:index, keywords...) -> MassScanMatrix
    arpls(vmsm::AbstractVarianceMassScanMatrix; keywords...) -> MassScanMatrix

Estimate an arPLS baseline using asymmetrically reweighted penalized least-squares
smoothing, following the approach in Baek et al. (2015).

For a vector, `intensities` is treated as a signal sampled on an equally spaced grid
unless `positions` are given, and the fitted baseline is returned. For a
`MassScanMatrix`, one independent baseline is fitted for each m/z channel; retention
coordinates, axes, units, and metadata are copied to the returned matrix. The retention
coordinates are used in the estimate only with `spacing=:retention`.

The returned `MassScanMatrix` is a derived baseline estimate, not acquired signal data:
its intensity matrix contains fitted baseline values on the same retention-by-m/z grid as
the input, and the copied axes, units, MS level, and metadata are retained for source
compatibility and provenance. It does not copy `extras` and does not store measurement
variances, arPLS settings, source checksums, convergence status, or baseline-estimation
uncertainty. For
`AbstractVarianceMassScanMatrix` inputs, stored variances are used as fitting weights
only and are not attached to the returned baseline matrix.

Compared with the original implementation described by Baek et al. (2015), this
implementation:

- accepts optional per-point measurement variances through `variances`; the smoothing
  solve is precision-weighted, the residuals used for the logistic update are
  standardized, and precision weights are normalized so scaling all variances by
  the same factor does not change the result;
- can give zero/dropout points selected by `zerothreshold` a reduced fit weight
  using `zeroweight` and exclude them from the negative-residual noise estimate
  when they occur in at most `zerofractionthreshold` of the scans;
- can clip fitted baseline values to be nonnegative after each smoothing solve;
- exposes the logistic peak threshold and transition slope as keywords rather than
  fixing them in the weighting formula;
- can penalize the second derivative with respect to the scan positions instead of
  the second difference between consecutive scans, for unevenly spaced scans.

`λ` specifies the smoothness penalty, with higher values enforcing smoother baselines
and lower values allowing shorter-scale baseline drift. By default, the penalty is the
sum of squared second differences between consecutive points, so `λ` refers to the
scan index and its effect depends on how densely the signal is sampled.

`positions` specifies the coordinate of each point, as finite, strictly increasing
plain numbers (strip units first). The penalty then uses second divided differences,
which approximate the second derivative with respect to `positions`, so the baseline
bends according to distances along that coordinate rather than scan counts. This
matters for unevenly spaced scans, for example after a retention-index
transformation. `λ` then has the units of `positions` to the fourth power, and
`λ^(1/4)` is a smoothing length in those units; at unit fit weight, this length is
the same everywhere along the coordinate. Fit weights still shorten or lengthen it
locally by the factor `weight^(-1/4)`, which includes precision weights from
`variances`. For equally spaced positions with spacing `h`, `λ * h^4` with positions
gives the same baseline as `λ` without. For a `MassScanMatrix`, `spacing=:retention`
uses the raw retention values in the matrix's retention unit as positions, and the
default `spacing=:index` uses the scan index.

`ratio` specifies the relative weight-change tolerance for convergence. At each
iteration, the arPLS weights are updated from their previous values; the iteration
stops when the norm of this update, divided by the norm of the previous weights,
falls below `ratio`. Smaller values impose stricter convergence, which can matter
when late weight changes still affect peak areas or baseline shape; larger values
stop the iteration earlier. `maxiter` specifies the maximum number of reweighting
iterations; a warning is emitted if convergence is not reached.

`peakthreshold` and `peakslope` specify the logistic peak weighting. `peakthreshold` is
measured in the noise scale estimated from negative residuals; residuals are
variance-standardized when `variances` are provided. Higher values keep more positive
residuals baseline-like, and lower values reject peaks more aggressively. If the
estimated baseline follows the lower envelope of the noise floor, increasing
`peakthreshold` can make the fit less aggressive. `peakslope` specifies the steepness
of the transition between baseline-like and peak-like residuals.

`nonnegative` specifies whether negative fitted baseline values are clipped upward
to zero after each smoothing solve.

`variances` specifies optional per-point measurement variances for heteroscedastic noise,
and `variancefloor` specifies the lower bound used to avoid infinite precision for zero
or tiny variances.

`zerothreshold` specifies the threshold below which intensities are considered zero.
If the fraction of such points is at most `zerofractionthreshold`, they are treated
as sparse dropouts: fit weights are multiplied by `zeroweight`, and the points are
excluded from the negative-residual noise estimate. If the fraction is larger, zeros
are treated as real observations and are not downweighted.


# Examples
```julia
estimated_baseline = arpls(intensities; λ=1e5)
baseline_on_positions = arpls(intensities; λ=1e4, positions=retentionindices)
baseline_matrix = arpls(msm; variances=variance_matrix)
baseline_from_vmsm = arpls(vmsm)
baseline_on_retention = arpls(vmsm_ri; λ=1e4, spacing=:retention)
```

# References
Baek SJ, Park A, Ahn YJ, Choo J (2015): Baseline correction using asymmetrically
reweighted penalized least squares smoothing. Analyst 140: 250-257.
"""
function arpls(
    intensities::AbstractVector{<:Real};
    λ::T1=1e5,
    ratio::T2=1e-3,
    maxiter::T3=10_000,
    nonnegative::Bool=false,
    variances=nothing,
    variancefloor::Real=1e-12,
    peakthreshold::Real=10.0,
    peakslope::Real=0.5,
    zerothreshold::Real=1e-8,
    zerofractionthreshold::Real=0.2,
    zeroweight::Real=0.01,
    positions=nothing
    ) where {T1<:Real, T2<:Real, T3<:Integer}

    validatearplsargs(
        intensities, λ, ratio, maxiter, peakthreshold, peakslope,
        zerothreshold, zerofractionthreshold, zeroweight, variancefloor)
    validatearplspositions(positions, length(intensities))
    varianceweights = arplsvarianceweights(variances, length(intensities), variancefloor)
    penalty = isnothing(positions) ?
        arplspenalty(length(intensities)) : arplspenalty(positions)
    arplsfit(
        intensities, λ * penalty, ratio, maxiter,
        nonnegative, varianceweights.residualscales, varianceweights.precisionweights,
        peakthreshold, peakslope, zerothreshold, zerofractionthreshold, zeroweight)
end

function arpls(
    msm::MassScanMatrix;
    λ::T1=1e5,
    ratio::T2=1e-3,
    maxiter::T3=10_000,
    nonnegative::Bool=false,
    variances=nothing,
    variancefloor::Real=1e-12,
    peakthreshold::Real=10.0,
    peakslope::Real=0.5,
    zerothreshold::Real=1e-8,
    zerofractionthreshold::Real=0.2,
    zeroweight::Real=0.01,
    spacing::Symbol=:index
    ) where {T1<:Real, T2<:Real, T3<:Integer}

    baselines = zeros(Float64, scancount(msm), mzcount(msm))
    ints = rawintensities(msm)
    scancount(msm) ≥ 3 || throw(ArgumentError("Need at least three data points"))
    all(isfinite, ints) || throw(ArgumentError("All intensities must be finite"))
    validatearplssettings(
        λ, ratio, maxiter, peakthreshold, peakslope, zerothreshold,
        zerofractionthreshold, zeroweight, variancefloor)
    if !isnothing(variances)
        variances isa AbstractMatrix{<:Real} || throw(
            ArgumentError("variances must be a matrix matching intensities"))
        size(variances) == size(ints) || throw(
            ArgumentError("variances must have the same size as intensities"))
    end

    spacing in (:index, :retention) || throw(
        ArgumentError("spacing must be :index or :retention, got :$spacing"))
    penalty = if spacing == :index
        λ * arplspenalty(scancount(msm))
    else
        positions = rawretentions(msm)
        validatearplspositions(positions, scancount(msm))
        λ * arplspenalty(positions)
    end
    mzs = rawmzvalues(msm)
    @threads :dynamic for i in axes(ints, 2)
        varianceweights = isnothing(variances) ?
            (residualscales=nothing, precisionweights=nothing) :
            arplsvarianceweights(@view(variances[:, i]), scancount(msm), variancefloor)
        baselines[:, i] .= arplsfit(
            @view(ints[:, i]), penalty, ratio, maxiter, nonnegative,
            varianceweights.residualscales, varianceweights.precisionweights,
            peakthreshold, peakslope, zerothreshold, zerofractionthreshold, zeroweight,
            "m/z channel $i (m/z=$(mzs[i]))")
    end

    MassScanMatrix(
       deepcopy(rawretentions(msm)),
       deepcopy(retentionunit(msm)),
       deepcopy(rawmzvalues(msm)),
       deepcopy(mzunit(msm)),
       baselines,
       deepcopy(intensityunit(msm)),
       level=deepcopy(level(msm)),
       instrument=deepcopy(instrument(msm)),
       acquisition=deepcopy(acquisition(msm)),
       user=deepcopy(user(msm)),
       sample=deepcopy(sample(msm)),
       extras=Dict{String, Any}()
    )
end

function arpls(vmsm::AbstractVarianceMassScanMatrix; kwargs...)
    haskey((; kwargs...), :variances) && throw(ArgumentError(
        "do not pass variances when calling arpls on an AbstractVarianceMassScanMatrix"))

    arpls(parent(vmsm); variances=rawvariances(vmsm), kwargs...)
end

function arplspenalty(n::Integer)
    rows = Int[]
    cols = Int[]
    vals = Float64[]

    for i in 1:(n - 2)
        push!(rows, i); push!(cols, i); push!(vals, 1.0)
        push!(rows, i); push!(cols, i + 1); push!(vals, -2.0)
        push!(rows, i); push!(cols, i + 2); push!(vals, 1.0)
    end

    D = sparse(rows, cols, vals, n - 2, n)
    D' * D
end

function arplspenalty(positions::AbstractVector{<:Real})
    n = length(positions)
    x = Float64.(positions)
    rows = Int[]
    cols = Int[]
    vals = Float64[]

    for i in 1:(n - 2)
        left = x[i + 1] - x[i]
        right = x[i + 2] - x[i + 1]
        leftcoefficient = 2 / (left * (left + right))
        rightcoefficient = 2 / (right * (left + right))
        centrecoefficient = -(leftcoefficient + rightcoefficient)
        push!(rows, i); push!(cols, i); push!(vals, leftcoefficient)
        push!(rows, i); push!(cols, i + 1); push!(vals, centrecoefficient)
        push!(rows, i); push!(cols, i + 2); push!(vals, rightcoefficient)
    end

    D = sparse(rows, cols, vals, n - 2, n)
    D' * D
end

function validatearplspositions(positions, n::Integer)
    isnothing(positions) && return nothing

    positions isa AbstractVector{<:Real} || throw(ArgumentError(
        "positions must be a vector of plain real numbers (strip units first)"))
    length(positions) == n || throw(
        ArgumentError("positions must have the same length as intensities"))
    all(isfinite, positions) || throw(ArgumentError("All positions must be finite"))
    all(>(0), diff(positions)) ||
        throw(ArgumentError("positions must be strictly increasing"))
    nothing
end

function validatearplsargs(
    intensities, λ, ratio, maxiter, peakthreshold, peakslope, zerothreshold,
    zerofractionthreshold, zeroweight, variancefloor
    )

    length(intensities) ≥ 3 || throw(ArgumentError("Need at least three data points"))
    all(isfinite, intensities) || throw(ArgumentError("All intensities must be finite"))
    validatearplssettings(
        λ, ratio, maxiter, peakthreshold, peakslope, zerothreshold,
        zerofractionthreshold, zeroweight, variancefloor)
    nothing
end

function validatearplssettings(
    λ, ratio, maxiter, peakthreshold, peakslope, zerothreshold,
    zerofractionthreshold, zeroweight, variancefloor
    )

    λ > 0 || throw(ArgumentError("Smoothing parameter must be positive"))
    ratio > 0 || throw(ArgumentError("Stopping ratio must be positive"))
    maxiter > 0 || throw(ArgumentError("Maximum iteration count must be positive"))
    isfinite(peakthreshold) && peakthreshold > 0 ||
        throw(ArgumentError("Peak threshold must be finite and positive"))
    isfinite(peakslope) && peakslope > 0 ||
        throw(ArgumentError("Peak slope must be finite and positive"))
    isfinite(zerothreshold) && zerothreshold ≥ 0 ||
        throw(ArgumentError("Zero threshold must be finite and non-negative"))
    isfinite(zerofractionthreshold) && 0 ≤ zerofractionthreshold ≤ 1 ||
        throw(ArgumentError("Zero fraction threshold must be finite and in [0, 1]"))
    isfinite(zeroweight) && zeroweight > 0 ||
        throw(ArgumentError("Zero weight must be finite and positive"))
    isfinite(variancefloor) && variancefloor > 0 ||
        throw(ArgumentError("Variance floor must be finite and positive"))
    nothing
end

function arplsvarianceweights(variances, n::Integer, variancefloor::Real)
    isnothing(variances) && return (residualscales=nothing, precisionweights=nothing)

    variances isa AbstractVector{<:Real} || throw(
        ArgumentError("variances must be a vector with the same length as intensities"))
    length(variances) == n || throw(
        ArgumentError("variances must have the same length as intensities"))
    all(v -> isfinite(v) && v ≥ 0, variances) || throw(
        ArgumentError("All variances must be finite and non-negative"))

    variancefloor_eff = max(Float64(variancefloor), eps(Float64))
    variancevalues = max.(Float64.(variances), variancefloor_eff)
    precisionweights = @. 1 / variancevalues
    precisionweights ./= mean(precisionweights)
    residualscales = @. 1 / sqrt(precisionweights)
    (residualscales=residualscales, precisionweights=precisionweights)
end

function updatearplsweights!(
    nextweights,
    weightedresiduals,
    zeromask,
    peakthreshold::Real,
    peakslope::Real
    )

    negativeresiduals = weightedresiduals[(.!zeromask) .& (weightedresiduals .< 0)]
    length(negativeresiduals) ≥ 2 || return false

    m = mean(negativeresiduals)
    s = std(negativeresiduals)
    isfinite(s) && s > 0 || return false

    @. nextweights = 1 / (
        1 + exp(peakslope * (weightedresiduals - (peakthreshold * s - m)) / s))

    true
end

function arplsfit(
    intensities::AbstractVector{<:Real},
    penalty::AbstractMatrix{<:Real},
    ratio::Real,
    maxiter::Integer,
    nonnegative::Bool,
    residualscales,
    precisionweights,
    peakthreshold::Real,
    peakslope::Real,
    zerothreshold::Real,
    zerofractionthreshold::Real,
    zeroweight::Real,
    warncontext::Union{Nothing, String}=nothing
    )

    y = Float64.(intensities)
    n = length(y)
    weights = ones(Float64, n)
    nextweights = similar(weights)
    baseline = similar(y)
    residuals = similar(y)
    weightedresiduals = isnothing(residualscales) ? residuals : similar(y)
    fitweights = similar(weights)
    zeromask = y .< zerothreshold
    if count(zeromask) / n > zerofractionthreshold
        fill!(zeromask, false)
    end
    zerofactors = ones(Float64, n)
    zerofactors[zeromask] .= zeroweight
    rhs = similar(y)
    converged = false

    for _ in 1:maxiter
        @. fitweights = weights * zerofactors
        if !isnothing(precisionweights)
            @. fitweights = weights * precisionweights
            @. fitweights *= zerofactors
        end
        systemmatrix = penalty + Diagonal(fitweights)
        @. rhs = fitweights * y
        baseline .= cholesky(systemmatrix) \ rhs
        if nonnegative
            @. baseline = max(baseline, 0.0)
        end
        @. residuals = y - baseline
        if !isnothing(residualscales)
            @. weightedresiduals = residuals / residualscales
        end

        if !updatearplsweights!(
            nextweights, weightedresiduals, zeromask, peakthreshold, peakslope)

            converged = true
            break
        end

        if norm(weights - nextweights) / norm(weights) < ratio
            converged = true
            break
        end

        weights .= nextweights
    end

    if !converged
        context = isnothing(warncontext) ? "" : " for $warncontext"
        iterationnoun = maxiter == 1 ? "iteration" : "iterations"
        @warn "arPLS baseline estimation did not converge in $maxiter $iterationnoun$context."
    end

    baseline
end
