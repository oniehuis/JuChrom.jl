"""
    ProportionalIntensityVarianceModel(
        slope,
        readingstep,
        intensity_min,
        intensity_max,
        levels=[1.0],
        noisefactor=ones(length(levels)),
        rho=zeros(length(levels))
    )

Noise model of the readings, as calibrated by [`fitalkanevariancemodel`](@ref):

    variance(I) = slope * g(I) * max(I, readingstep)

`I` is the baseline-inclusive recorded intensity on the same preprocessing scale used
during calibration. `readingstep` is the smallest step of the readings (one count for count
data); it is a floor that keeps readings of zero at a finite variance, not a fitted base
noise.

The noise factor `g` and the lag-1 correlation `ρ` of the noise of a reading with the next
scan of the same ion depend on the level. `levels` are the centres of the level classes in
units of `readingstep` (strictly increasing); `noisefactor` and `rho` are the values measured
there. Between the centres both are interpolated linearly in `log2(max(I, readingstep) /
readingstep)`; beyond the outer centres the outer values are kept. The defaults give a plain
proportional model without correlation. `rho` must lie in `[-1/2, 1/2]`, the range possible
for a correlation that reaches only the next scan; see [`rhopred`](@ref).

`intensity_min` and `intensity_max` record the calibrated range used for extrapolation
checks.

The model can be unitless or unitful. For unitful models, `slope` and `readingstep` must
have intensity units; `intensity_min`, `intensity_max`, `levels`, `noisefactor` and `rho`
are unitless numbers.
"""
struct ProportionalIntensityVarianceModel{
    T1<:Number,
    T2<:Number,
    T3<:Real,
    T4<:Real,
}
    slope::T1
    readingstep::T2
    intensity_min::T3
    intensity_max::T4
    levels::Vector{Float64}
    noisefactor::Vector{Float64}
    rho::Vector{Float64}

    function ProportionalIntensityVarianceModel(
        slope::T1,
        readingstep::T2,
        intensity_min::T3,
        intensity_max::T4,
        levels::AbstractVector{<:Real}=[1.0],
        noisefactor::AbstractVector{<:Real}=ones(length(levels)),
        rho::AbstractVector{<:Real}=zeros(length(levels)),
    ) where {T1<:Number, T2<:Number, T3<:Real, T4<:Real}
        isunitful(slope) == isunitful(readingstep) || throw(
            Unitful.DimensionError(slope, readingstep))
        isunitful(slope) && Unitful.dimension(slope) != Unitful.dimension(readingstep) &&
            throw(Unitful.DimensionError(slope, readingstep))
        isfinite(slope) && slope ≥ zero(slope) || throw(ArgumentError(
            "slope must be finite and nonnegative"))
        isfinite(readingstep) && readingstep > zero(readingstep) || throw(ArgumentError(
            "readingstep must be finite and positive"))
        isfinite(intensity_min) || throw(ArgumentError("intensity_min must be finite"))
        isfinite(intensity_max) || throw(ArgumentError("intensity_max must be finite"))
        intensity_min ≤ intensity_max || throw(ArgumentError(
            "intensity_min must be less than or equal to intensity_max"))
        !isempty(levels) || throw(ArgumentError("levels must not be empty"))
        length(noisefactor) == length(levels) == length(rho) || throw(ArgumentError(
            "levels, noisefactor and rho must have the same length"))
        all(level -> isfinite(level) && level > 0, levels) || throw(ArgumentError(
            "levels must be finite and positive"))
        all(>(0), diff(levels)) || throw(ArgumentError("levels must be strictly increasing"))
        all(factor -> isfinite(factor) && factor > 0, noisefactor) || throw(ArgumentError(
            "noisefactor must be finite and positive"))
        all(value -> isfinite(value) && abs(value) ≤ 0.5, rho) || throw(ArgumentError(
            "rho must be finite and lie in [-1/2, 1/2]"))

        new{T1, T2, T3, T4}(
            slope,
            readingstep,
            intensity_min,
            intensity_max,
            Float64.(levels),
            Float64.(noisefactor),
            Float64.(rho),
        )
    end
end

Base.broadcastable(model::ProportionalIntensityVarianceModel) = Base.RefValue(model)

"""
    AlkaneVarianceFit

Result returned by [`fitalkanevariancemodel`](@ref). The fields expose the fitted model,
quality control, and peak-level calibration details directly; display is compact for REPL
use.
"""
struct AlkaneVarianceFit{
    TModel,
    TQC,
    TMSM,
    TResult,
    TSignal,
    TExcluded,
    TIncluded,
    TSettings,
    TSpectra,
    TFailures,
    TPeakInputs,
    TPeakInputFailures,
    TPeakFits,
    TPeakFitFailures,
    TPeakQC,
    TResidualRecords,
    TFlatRecords,
    TFlatQC,
    TVarianceFit,
}
    success::Bool
    status::Symbol
    model::TModel
    qc::TQC
    msm::TMSM
    result::TResult
    signal::TSignal
    excludeladdersteps::TExcluded
    includedladdersteps::TIncluded
    settings::TSettings
    spectra::TSpectra
    failures::TFailures
    peakinputs::TPeakInputs
    peakinputfailures::TPeakInputFailures
    peakfits::TPeakFits
    peakfitfailures::TPeakFitFailures
    peakqc::TPeakQC
    residualrecords::TResidualRecords
    flatrecords::TFlatRecords
    flatqc::TFlatQC
    variancefit::TVarianceFit
end

function Base.show(io::IO, model::ProportionalIntensityVarianceModel)
    print(io, "ProportionalIntensityVarianceModel(")
    print(io, "slope=", model.slope)
    print(io, ", readingstep=", model.readingstep)
    print(io, ", intensity_range=(", model.intensity_min, ", ", model.intensity_max, ")")
    print(io, ", levelclasses=", length(model.levels))
    print(io, ")")
end

function Base.show(
    io::IO,
    ::MIME"text/plain",
    model::ProportionalIntensityVarianceModel,
)
    println(io, "ProportionalIntensityVarianceModel")
    println(io, "  variance(I) = ", model.slope, " * g(I) * max(I, ", model.readingstep, ")")
    println(io, "  intensity range: [", model.intensity_min, ", ", model.intensity_max, "]")
    println(io, "  level classes: ", length(model.levels), " (centres ",
        alkane_variance_summary_significant(first(model.levels)), " to ",
        alkane_variance_summary_significant(last(model.levels)), " reading steps)")
    println(io, "  noise factor g: ", alkane_variance_summary_significant(minimum(model.noisefactor)),
        " to ", alkane_variance_summary_significant(maximum(model.noisefactor)))
    print(io, "  lag-1 correlation ρ: ", alkane_variance_summary_significant(minimum(model.rho)),
        " to ", alkane_variance_summary_significant(maximum(model.rho)))
end
