"""
    varpred(intensity, model::ProportionalIntensityVarianceModel;
        varfloor=0, extrapolation=:allow)

Evaluate the noise model (see [`ProportionalIntensityVarianceModel`](@ref)):

    variance = model.slope * g(intensity) * max(intensity, model.readingstep)

with the noise factor `g` interpolated from the level classes of the model. `intensity` may
be a scalar or array. `varfloor` is applied elementwise and can be unitful when the model is
unitful.

`model.intensity_min` and `model.intensity_max` store the calibrated intensity range.
`extrapolation` controls the reaction to finite values outside that range:

- `:allow` ignores the range and returns the prediction.
- `:warn` emits a warning and returns the prediction.
- `:throw` throws an `ArgumentError`.

See also [`rhopred`](@ref).
"""
@inline function varpred(
    intensity,
    model::ProportionalIntensityVarianceModel;
    varfloor::Number=0,
    extrapolation::Symbol=:allow,
)
    alkane_variance_check_extrapolation(intensity, model, extrapolation)
    floor = VarianceFloor(varfloor)
    @. apply_variance_floor(proportional_intensity_variance(intensity, model), floor)
end

@inline proportional_intensity_variance(
    intensity::Integer,
    model::ProportionalIntensityVarianceModel,
) = proportional_intensity_variance(float(intensity), model)
@inline function proportional_intensity_variance(
    intensity,
    model::ProportionalIntensityVarianceModel,
)
    floored = max(intensity, model.readingstep)
    ratio = variance_level_ratio(floored, model.readingstep)
    model.slope * variance_level_curve(model.noisefactor, model.levels, ratio) * floored
end

# Level in units of the reading step, as a plain number.
@inline variance_level_ratio(intensity, readingstep) = isunitful(readingstep) ?
    Float64(ustrip(Unitful.unit(readingstep), intensity) / ustrip(readingstep)) :
    Float64(intensity / readingstep)

# Value of a level curve (noise factor or lag-1 correlation) at `ratio` reading steps: linear
# in log2 of the level between the class centres `levels`, the outer values beyond them.
@inline function variance_level_curve(values, levels, ratio::Float64)
    n = length(levels)
    (n == 1 || !(ratio > levels[1])) && return values[1]
    ratio ≥ levels[n] && return values[n]
    k = searchsortedlast(levels, ratio)
    t = log2(ratio / levels[k]) / log2(levels[k + 1] / levels[k])
    values[k] + t * (values[k + 1] - values[k])
end

"""
    rhopred(intensity, model::ProportionalIntensityVarianceModel)
    rhopred(msm::AbstractMassScanMatrix, model::ProportionalIntensityVarianceModel)

Lag-1 correlation of the noise of a reading with the next scan of the same ion, from the
level curve `ρ` of `model` (see [`ProportionalIntensityVarianceModel`](@ref)).

For a scalar or array `intensity`, the correlation at that level (at least the reading step).
For a mass-scan matrix, a matrix of the same size whose entry `[k, j]` is the correlation
between scans `k` and `k + 1` of ion `j`, taken at the mean of the two readings (each at
least the reading step); the last row is zero. This matrix is the `rho` argument of
[`binretentions`](@ref). Compute it on the calibration scale, before transformations such
as [`applymap`](@ref) that change the intensities but keep the scans.
"""
rhopred(intensity::Number, model::ProportionalIntensityVarianceModel) = variance_level_curve(
    model.rho,
    model.levels,
    variance_level_ratio(max(intensity, model.readingstep), model.readingstep),
)

rhopred(intensities::AbstractArray, model::ProportionalIntensityVarianceModel) =
    map(intensity -> rhopred(intensity, model), intensities)

function rhopred(msm::AbstractMassScanMatrix, model::ProportionalIntensityVarianceModel)
    readings = rawintensities(msm)
    step = alkane_variance_raw_reading_step(msm, model)
    rho = zeros(Float64, size(readings))
    rows = axes(readings, 1)
    for j in axes(readings, 2), k in first(rows):(last(rows) - 1)
        level = (max(Float64(readings[k, j]), step) + max(Float64(readings[k + 1, j]), step)) / 2
        rho[k, j] = variance_level_curve(model.rho, model.levels, level / step)
    end

    rho
end

# The reading step of `model` in the raw intensity units of `msm`.
function alkane_variance_raw_reading_step(msm, model::ProportionalIntensityVarianceModel)
    isunitful(model.readingstep) || return Float64(model.readingstep)
    unit = intensityunit(msm)
    isnothing(unit) && throw(ArgumentError(
        "the model has intensity units but the mass-scan matrix has none"))

    Float64(ustrip(unit, model.readingstep))
end

# An intensity on the model's scale, for units and range checks.
alkane_variance_intensity_reference(model::ProportionalIntensityVarianceModel) =
    model.readingstep

alkane_variance_model_has_units(model::ProportionalIntensityVarianceModel) =
    isunitful(model.slope) || isunitful(model.readingstep)

@inline function varpred(
    intensity,
    fit::AlkaneVarianceFit;
    varfloor::Number=0,
    extrapolation::Symbol=:allow,
)
    isnothing(fit.model) && throw(ArgumentError(
        "cannot predict variances from an alkane variance fit without a fitted model"))
    varpred(
        intensity,
        fit.model;
        varfloor=varfloor,
        extrapolation=extrapolation,
    )
end

function alkane_variance_check_extrapolation(
    intensity,
    model::ProportionalIntensityVarianceModel,
    extrapolation::Symbol,
)
    extrapolation in (:allow, :warn, :throw) || throw(ArgumentError(
        "extrapolation must be :allow, :warn, or :throw"))
    extrapolation === :allow && return nothing

    values = alkane_variance_calibration_range_values(intensity, model)
    finite = Float64[value for value in values if isfinite(value)]
    isempty(finite) && return nothing

    lower = model.intensity_min
    upper = model.intensity_max
    below = count(<(lower), finite)
    above = count(>(upper), finite)
    below == 0 && above == 0 && return nothing

    observed_min = minimum(finite)
    observed_max = maximum(finite)
    message = string(
        "variance prediction uses intensities outside the calibrated range ",
        "[", lower, ", ", upper, "]; observed range is [",
        observed_min, ", ", observed_max, "]",
    )
    if extrapolation === :warn
        @warn message below above
        return nothing
    end

    throw(ArgumentError(message))
end

function alkane_variance_calibration_range_values(
    intensity::Number,
    model::ProportionalIntensityVarianceModel,
)
    value = alkane_variance_calibration_range_value(intensity, model)
    isfinite(value) ? Float64[value] : Float64[]
end

function alkane_variance_calibration_range_values(
    intensities,
    model::ProportionalIntensityVarianceModel,
)
    values = Float64[]
    for intensity in intensities
        value = alkane_variance_calibration_range_value(intensity, model)
        isfinite(value) && push!(values, value)
    end

    values
end

function alkane_variance_calibration_range_value(
    intensity,
    model::ProportionalIntensityVarianceModel,
)
    reference = alkane_variance_intensity_reference(model)
    if isunitful(intensity)
        if isunitful(reference)
            return Float64(ustrip(Unitful.unit(reference), intensity))
        else
            return NaN
        end
    end

    Float64(intensity)
end

struct VarianceFloor{T<:Number}
    value::T
end

Base.broadcastable(floor::VarianceFloor) = Ref(floor)

@inline function apply_variance_floor(val, floor::VarianceFloor)
    floor_adj = variance_floor_coerce(
        floor.value,
        val,
    )
    variance_floor_finite(val, floor_adj)
end

@inline function variance_floor_coerce(value, reference)
    if isunitful(reference)
        if isunitful(value)
            Unitful.dimension(value) == Unitful.dimension(reference) ||
                throw(Unitful.DimensionError(value, reference))
            value
        else
            value * Unitful.oneunit(reference)
        end
    else
        isunitful(value) && throw(ArgumentError(
            "varfloor has units but predicted variances are unitless"))
        value
    end
end

@inline function variance_floor_finite(
    val::T1,
    floor::T2
) where {T1<:Number, T2<:Number}
    T3 = promote_type(T1, T2)
    val_p = T3(val)
    floor_p = T3(floor)
    (isfinite(val) && val_p ≥ floor_p) ? val_p : floor_p
end

"""
    varpred(msm, model; varfloor=0, extrapolation=:allow)

Return a [`VarianceMassScanMatrix`](@ref JuChrom.VarianceMassScanMatrix) with variances predicted from
`rawintensities(msm)` using `model`, a [`ProportionalIntensityVarianceModel`](@ref).

This is the scan-matrix counterpart to `varpred(intensity, model)`. The model must be on
the same intensity scale as `msm`. Unitful models are evaluated after attaching
`intensityunit(msm)` to the numeric raw intensity matrix. `extrapolation` has the same
meaning as for scalar or array inputs.
"""
function varpred(
    msm::AbstractMassScanMatrix,
    model::ProportionalIntensityVarianceModel;
    varfloor::Number=0,
    extrapolation::Symbol=:allow,
)
    alkane_variance_matrix_varpred(msm, model, varfloor, extrapolation)
end

function alkane_variance_matrix_varpred(msm, model, varfloor, extrapolation)
    model_has_units = alkane_variance_model_has_units(model)
    intensity_unit = intensityunit(msm)
    intensities_for_model = if model_has_units && !isnothing(intensity_unit)
        rawintensities(msm) .* intensity_unit
    else
        rawintensities(msm)
    end

    predicted = varpred(
        intensities_for_model,
        model;
        varfloor=varfloor,
        extrapolation=extrapolation,
    )
    VarianceMassScanMatrix(msm, predicted)
end
