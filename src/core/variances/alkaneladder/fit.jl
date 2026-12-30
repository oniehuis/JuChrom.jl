# Conservative held-out-ion LOO choice for the apex-free peak envelope fit.
const ALKANE_VARIANCE_PEAK_SMOOTHNESS_FACTOR = 0.0007

function alkane_variance_summary_value(value, name::Symbol, default=nothing)
    hasproperty(value, name) ? getproperty(value, name) : default
end

function alkane_variance_summary_percent(value)
    isfinite(value) ? @sprintf("%.1f%%", 100 * Float64(value)) : "NaN"
end

function alkane_variance_summary_significant(value; sigdigits::Integer=4)
    if value isa Real && isfinite(value)
        x = Float64(value)
        iszero(x) && return "0"
        return string(round(x; sigdigits=sigdigits))
    end

    string(value)
end

function alkane_variance_summary_model_parameter(value)
    if value isa Real && isfinite(value)
        return @sprintf("%.1f", Float64(value))
    end

    string(value)
end

# Model correlations are validated finite reals.
alkane_variance_summary_correlation(value) = @sprintf("%.3f", Float64(value))

function alkane_variance_summary_steps(steps; limit::Integer=16)
    values = Int.(collect(steps))
    isempty(values) && return "none"
    shown = ["C$(step)" for step in values[1:min(length(values), limit)]]
    suffix = length(values) > limit ? ", ..." : ""

    join(shown, ", ") * suffix
end

function alkane_variance_summary_excluded_peak_reasons(rows; limit::Integer=10)
    excluded = [row for row in rows if row.exclude]
    isempty(excluded) && return "none"
    shown = String[]
    for row in excluded[1:min(length(excluded), limit)]
        push!(shown, "C$(row.ladderstep):$(row.reason)")
    end
    suffix = length(excluded) > limit ? ", ..." : ""

    join(shown, ", ") * suffix
end

function AlkaneVarianceFit(run)
    success = !isnothing(run.model) && run.varianceqc.accept
    status = success ? :ok : alkane_variance_summary_value(run.varianceqc, :status, :failed)
    AlkaneVarianceFit(
        success,
        status,
        run.model,
        run.varianceqc,
        run.msm,
        run.result,
        run.signal,
        run.excludeladdersteps,
        run.includedladdersteps,
        run.settings,
        run.spectra,
        run.failures,
        run.peakinputs,
        run.peakinputfailures,
        run.peakfits,
        run.peakfitfailures,
        run.peakqc,
        run.residualrecords,
        run.flatrecords,
        run.flatqc,
        run.variancefit,
    )
end

function Base.show(io::IO, fit::AlkaneVarianceFit)
    qc = fit.qc
    kept = alkane_variance_summary_value(qc, :keptpeakcount, length(fit.peakqc.includedladdersteps))
    excluded = alkane_variance_summary_value(qc, :excludedpeakcount, length(fit.peakqc.excludedladdersteps))
    print(io, "AlkaneVarianceFit(")
    print(io, "success=", fit.success)
    print(io, ", status=", fit.status)
    print(io, ", peaks=", kept, "/", kept + excluded)
    print(io, ", peakrecords=", alkane_variance_summary_value(qc, :peakrecordcount, length(fit.residualrecords)))
    print(io, ", differences=", alkane_variance_summary_value(qc, :differencecount, 0))
    if !isnothing(fit.model)
        print(io, ", model=")
        show(io, fit.model)
    else
        print(io, ", model=nothing")
    end
    print(io, ")")
end

function Base.show(io::IO, ::MIME"text/plain", fit::AlkaneVarianceFit)
    qc = fit.qc
    peakqc = fit.peakqc
    kept = alkane_variance_summary_value(qc, :keptpeakcount, length(peakqc.includedladdersteps))
    excluded = alkane_variance_summary_value(qc, :excludedpeakcount, length(peakqc.excludedladdersteps))
    total = kept + excluded
    peakrecords = alkane_variance_summary_value(qc, :peakrecordcount, length(fit.residualrecords))
    differences = alkane_variance_summary_value(qc, :differencecount, 0)
    readingstep = alkane_variance_summary_value(qc, :readingstep, NaN)
    replacements = sum(row.replacement_count for row in peakqc.rows)
    reasons = alkane_variance_summary_value(qc, :reasons, ())
    error = alkane_variance_summary_value(qc, :error, nothing)
    excludedreasons = alkane_variance_summary_excluded_peak_reasons(peakqc.rows)

    println(io, "AlkaneVarianceFit")
    println(io, "  success: ", fit.success)
    fit.success || println(io, "  status: ", fit.status)

    if !isnothing(fit.model)
        print(io, "  model: variance(I) = ")
        print(io, alkane_variance_summary_model_parameter(fit.model.slope))
        print(io, " * g(I) * max(I, ")
        print(io, alkane_variance_summary_model_parameter(fit.model.readingstep))
        println(io, ")")
        print(io, "  range: [")
        print(io, alkane_variance_summary_significant(fit.model.intensity_min))
        print(io, ", ")
        print(io, alkane_variance_summary_significant(fit.model.intensity_max))
        println(io, "]")
    else
        println(io, "  model: none")
    end

    println(io, "  data: peaks ", kept, "/", total,
        ", residual records ", peakrecords,
        ", differences ", differences,
        ", reading step ", alkane_variance_summary_significant(readingstep))
    proportional = alkane_variance_summary_value(qc, :proportionalrange, nothing)
    isnothing(proportional) || println(io, "  variance proportional to intensity in [",
        alkane_variance_summary_significant(proportional[1]), ", ",
        alkane_variance_summary_significant(proportional[2]), ")")
    if !isnothing(fit.model)
        model = fit.model
        println(io, "  level curves: ", length(model.levels), " classes (",
            alkane_variance_summary_value(qc, :levelcurvestatus, :unknown), "); noise factor g ",
            alkane_variance_summary_significant(minimum(model.noisefactor)), " to ",
            alkane_variance_summary_significant(maximum(model.noisefactor)), ", lag-1 rho ",
            alkane_variance_summary_correlation(minimum(model.rho)), " to ",
            alkane_variance_summary_correlation(maximum(model.rho)))
        check = alkane_variance_summary_value(qc, :longerlinkcheck, NaN)
        println(io, "  longer-link check U3/U2: ",
            alkane_variance_summary_significant(check; sigdigits=3),
            " (1 when no correlation reaches beyond the next scan)")
        low = alkane_variance_summary_value(qc, :lowlevelclasses, 0)
        low > 0 && println(io, "  low levels: ", low, " classes below ",
            alkane_variance_summary_significant(
                alkane_variance_summary_value(qc, :lowlevelupto, NaN)),
            " from the peak-free baseline")
    end
    println(io, "  diagnostics: robust slope CV ",
        alkane_variance_summary_percent(alkane_variance_summary_value(qc, :robustslope_cv, NaN)),
        ", replacements ", replacements)

    if excluded > 0 || excludedreasons != "none"
        println(io, "  exclusions: ",
            alkane_variance_summary_steps(peakqc.excludedladdersteps),
            " (", alkane_variance_summary_percent(
                alkane_variance_summary_value(qc, :excludedfraction, NaN)), "); ",
            excludedreasons)
    end
    peakqc.status === :ok || println(io, "  peak QC: ", peakqc.status)
    isempty(reasons) || println(io, "  reasons: ", join(string.(reasons), ", "))
    isnothing(error) || println(io, "  error: ", error)
end

"""
    fitalkanevariancemodel(msm, result; excludeladdersteps=(), fitioncount=5)

Entry point for fitting an alkane-ladder-based variance model.

`result` must be the [`AlkaneSeriesResult`](@ref) produced from `msm`. The function
validates that the mass-scan matrix and alkane-ladder result belong together before
fitting proceeds.

Ladder detection is never run implicitly.

The implementation fits one curvature-adaptive smooth nonnegative peak envelope per
ladder step using the selected fit ions and flags poor peak fits by within-run robust QC.
Peaks are fit on raw intensities with one ion-specific linear baseline over the peak
window. The baseline stored in `result` is used only as the source of a soft baseline
anchor, not as the final fitted baseline.

The returned [`AlkaneVarianceFit`](@ref) stores whether calibration succeeded in
`success`, the status in `status`, the fitted [`ProportionalIntensityVarianceModel`](@ref)
in `model` when available, final quality control in `qc`, and peak-level diagnostics
directly as fields. The model is calibrated as

    variance(I) = b * g(I) * max(I, q)

with `slope = b` and `readingstep = q`: the noise variance grows in proportion to the
baseline-inclusive intensity (counting noise), with a floor at the reading step `q`, the median
over ions of the smallest gap between distinct positive readings (one count for count data, also
when the acquisition cuts off readings below a threshold), so that readings of zero keep a
finite variance. `q` is not a fitted base noise. The noise factor `g(I)` and the lag-1
correlation `ρ(I)` of the noise with the next scan are measured per level class (see below),
so departures from proportional noise, at low levels and at the top, are part of the model.

`b` comes only from the residuals of the accepted ladder peak fits, so signals of other
compounds in the standard do not enter. Differences of consecutive scans of the residuals
remove the smooth part of any envelope misfit. Each one-scan and two-scan difference has a
predicted variance from the fitted intensities of its scans; dividing by its predicted
standard deviation for `b = 1` makes all differences comparable. Variances are robust
(median absolute deviation) estimates.

At low intensities the noise variance of an instrument can be smaller than in proportion to
the intensity. The range used for `b` is therefore found from the data: the differences are
grouped by their intensity in doubling ranges (`q`, `2q`, `4q`, ...), and the longest run of
at least three consecutive groups of at least 100 differences each whose variance per unit
intensity lies within 20 % of the run median is taken as the proportional range. `b` is the
median over equal-count intensity bins within this range of the variance of the divided
two-scan differences. Differences at the steepest quarter of the fitted peaks are left out.

The two level curves come from the same residuals, in classes of half a doubling of the fitted
level (at least `q`) of the centre reading: second differences `r[t - k] - 2r[t] + r[t + k]`
of each ion's residuals at spacings `k = 1, 2, 3`, each divided by `sqrt(I[t - k] + 4I[t] +
I[t + k])` with `I = max(fitted level, q)`, have robust variances `U_k`. A correlation that
reaches only the next scan leaves `U_2` and `U_3` unchanged and lowers `U_1` by the factor
`1 - ρ f`, with `f = 4(sqrt(I0 I1) + sqrt(I1 I2)) / (I0 + 4I1 + I2)` for the one-scan triple.
Hence `g = U_2 / b` and `ρ = (1 - U_1 / U_2) / mean(f)`, clamped to `[-1/2, 1/2]`; `U_3 / U_2`
near 1 shows that no correlation reaches further (`qc.longerlinkcheck` gives its mean over
the classes, weighted by their numbers of differences). Readings at the steepest quarter of the fitted peaks are left out. Classes with
fewer than 100 differences at any spacing are reported in `variancefit.levelcurves` but not
used; between the used class centres `g` and `ρ` are interpolated, beyond them the outer
values are kept. Without any usable class the model has `g = 1` and `ρ = 0`. The lag-1
correlations of a run's readings for [`binretentions`](@ref) come from [`rhopred`](@ref).

At a few reading steps the readings are discrete and their distribution is skewed: most lie
within a step or two of the level, while rare excursions of several steps carry much of the
variance. The median absolute deviation then measures only the core of the distribution, so the
lowest classes are taken from the peak-free baseline of the run instead: every reading is
compared with the mean of its 30 neighbours on either side (itself left out), readings within
30 scans of a peak (three consecutive readings more than three standard deviations
`sqrt(b max(level, q))` above their level) are left out, and per class of the level `g` is
the plain variance of the deviations divided by `sqrt(max(level, q))`, over `b` (corrected
for the noise of the mean), and `ρ` their lag-1 correlation (classes of at least 1000
readings). From the lowest class upward these values replace the curve as long as they
exceed it by more than 20 % and the class starts below the proportional range; from the
first class where both agree the curve from the peak residuals is kept (`qc.lowlevelclasses`
and `qc.lowlevelupto` report how many classes and up to which level).

The fields `flatrecords` and `flatqc` are no longer used and stay empty.
"""
function fitalkanevariancemodel(
    msm::MassScanMatrix,
    result::AlkaneSeriesResult;
    excludeladdersteps=(),
    fitioncount::Integer=5,
    kwargs...
)
    alkane_variance_reject_unimplemented_keywords(kwargs)
    alkane_variance_validate_fitioncount(fitioncount)
    global_exclusions = alkane_variance_ladder_step_vector(
        excludeladdersteps,
        "excludeladdersteps",
    )
    settings = (fitioncount=Int(fitioncount),)
    validated = merge(
        alkane_variance_validated_run(msm, result, global_exclusions),
        (settings=settings,),
    )
    AlkaneVarianceFit(alkane_variance_fit_run_variance_model(
        alkane_variance_prepare_peak_inputs(validated, 1)))
end

function alkane_variance_reject_unimplemented_keywords(kwargs)
    isempty(kwargs) && return nothing
    names = join(string.(collect(keys(kwargs))), ", ")
    throw(ArgumentError(
        "fitalkanevariancemodel does not accept keyword arguments yet: $names"))
end

function alkane_variance_validate_fitioncount(fitioncount::Integer)
    fitioncount ≥ 1 || throw(ArgumentError("fitioncount must be at least 1"))
    nothing
end

function alkane_variance_ladder_step_vector(value, name::AbstractString)
    if isnothing(value)
        return Int[]
    elseif value isa Integer
        return [Int(value)]
    end

    steps = Int[]
    for step in value
        step isa Integer || throw(ArgumentError("$name must contain integer ladder steps"))
        push!(steps, Int(step))
    end
    unique!(steps)
    sort!(steps)
    steps
end

function alkane_variance_validated_run(
    msm::MassScanMatrix,
    result::AlkaneSeriesResult,
    global_exclusions::AbstractVector{<:Integer},
)
    signal = alkane_ladder_extraction_signal(msm, result, true)
    excluded = Int.(global_exclusions)
    available = alkane_variance_available_laddersteps(result)
    included = alkane_variance_included_laddersteps(available, excluded)

    (
        msm=msm,
        result=result,
        signal=signal,
        excludeladdersteps=excluded,
        includedladdersteps=included,
    )
end

function alkane_variance_available_laddersteps(result::AlkaneSeriesResult)
    if isnothing(result.apexinfo) && isnothing(result.additioninfo)
        return Int[]
    end

    sort!([step.ladderstep for step in alkaneladdersteps(result)])
end

function alkane_variance_included_laddersteps(available, excluded)
    isempty(available) && throw(ArgumentError(
        "alkane series result contains no refined ladder steps"))
    missing = sort!(collect(setdiff(Set(excluded), Set(available))))
    isempty(missing) || throw(ArgumentError(
        "excluded ladder step(s) are not present in result: " *
        join("C" .* string.(missing), ", ")))

    included = sort!(collect(setdiff(Set(available), Set(excluded))))
    if !isempty(available) && isempty(included)
        throw(ArgumentError("excludeladdersteps removes all available ladder steps"))
    end

    included
end

function alkane_variance_prepare_peak_inputs(run, runindex::Integer)
    with_spectra = alkane_variance_extract_mass_spectra(run, runindex)
    peakinputs, peakinputfailures = alkane_variance_peak_inputs(with_spectra)
    peakfits, peakfitfailures = alkane_variance_peak_envelope_fits(peakinputs)
    peakqc = alkane_variance_peak_qc(runindex, peakinputs, peakfits)
    residualrecords = alkane_variance_residual_records(
        runindex,
        peakinputs,
        peakfits,
        peakqc,
    )

    merge(with_spectra, (
        peakinputs=peakinputs,
        peakinputfailures=peakinputfailures,
        peakfits=peakfits,
        peakfitfailures=peakfitfailures,
        peakqc=peakqc,
        residualrecords=residualrecords,
    ))
end

function alkane_variance_extract_mass_spectra(run, runindex::Integer)
    settings = alkane_ladder_mass_spectrum_settings(
        true,
        1.0,
        false,
        true,
        false,
        true,
        true,
        true,
    )
    stepmap = Dict(step.ladderstep => step for step in alkaneladdersteps(run.result))
    spectra = Dict{Int, AbstractMassSpectrum}()
    failures = Dict{Int, String}()

    for ladderstep in run.includedladdersteps
        step = stepmap[ladderstep]
        extraction = alkane_ladder_extract_step_mass_spectrum(
            run.signal,
            step,
            run.result.variances,
            settings,
            false,
        )
        if isnothing(extraction.failure)
            spectra[ladderstep] = extraction.spectrum
        else
            failures[ladderstep] = extraction.failure
        end
    end

    merge(run, (
        runindex=Int(runindex),
        spectra=spectra,
        failures=failures,
    ))
end

function alkane_variance_peak_inputs(run)
    stepmap = Dict(step.ladderstep => step for step in alkaneladdersteps(run.result))
    inputs = Dict{Int, NamedTuple}()
    failures = Dict{Int, String}()

    for ladderstep in run.includedladdersteps
        haskey(run.spectra, ladderstep) || continue
        try
            inputs[ladderstep] = alkane_variance_peak_input(
                run,
                stepmap[ladderstep],
                run.spectra[ladderstep],
            )
        catch err
            failures[ladderstep] = sprint(showerror, err)
        end
    end

    inputs, failures
end

function alkane_variance_peak_input(run, step::AlkaneLadderStep, spectrum)
    scanindices, abundancewindow = alkane_variance_peak_input_scanindices(
        run.signal,
        run.result,
        step,
    )
    mzindices, mzvalues, spectrumintensities, spectrumweights, fitionmask =
        alkane_variance_peak_input_ions(run.signal, spectrum, run.settings.fitioncount)
    observationretentions = alkane_variance_peak_observation_retentions(
        run.signal,
        run.result,
        step,
        scanindices,
        mzindices,
    )
    normalizedretentions, retentioncenter, retentionscale =
        alkane_variance_normalized_retentions(observationretentions)

    observed = permutedims(Float64.(rawintensities(run.signal)[scanindices, mzindices]))
    observedraw = permutedims(Float64.(rawintensities(run.msm)[scanindices, mzindices]))
    baseline = observedraw .- observed
    intensityscale = alkane_variance_intensity_scale(observed, observedraw)

    (
        ladderstep=step.ladderstep,
        scanindices=scanindices,
        abundancewindow=abundancewindow,
        mzindices=mzindices,
        mzvalues=mzvalues,
        spectrumintensities=spectrumintensities,
        spectrumweights=spectrumweights,
        fitionmask=fitionmask,
        fitionpositions=findall(fitionmask),
        observationretentions=observationretentions,
        normalizedretentions=normalizedretentions,
        retentioncenter=retentioncenter,
        retentionscale=retentionscale,
        observed=observed,
        observedraw=observedraw,
        baseline=baseline,
        normalizedobserved=observed ./ intensityscale,
        normalizedobservedraw=observedraw ./ intensityscale,
        normalizedbaseline=baseline ./ intensityscale,
        intensityscale=intensityscale,
    )
end

function alkane_variance_peak_input_scanindices(
    signal::MassScanMatrix,
    result::AlkaneSeriesResult,
    step::AlkaneLadderStep,
)
    result.abundanceinfo isa AlkaneAbundanceInfo || throw(ArgumentError(
        "alkane series result does not contain abundance windows"))
    haskey(result.abundanceinfo.windows, step.ladderstep) || throw(ArgumentError(
        "no abundance window is available for C$(step.ladderstep)"))
    windows = result.abundanceinfo.windows[step.ladderstep]
    !isempty(windows) || throw(ArgumentError(
        "no abundance window is available for C$(step.ladderstep)"))

    target = round(Int, step.apexscanindex)
    candidates = [
        index for index in eachindex(windows)
        if windows[index].leftindex ≤ target ≤ windows[index].rightindex
    ]
    isempty(candidates) && append!(candidates, eachindex(windows))
    distances = [abs(windows[index].apexindex - target) for index in candidates]
    window = windows[candidates[argmin(distances)]]
    left = clamp(window.leftindex, 1, scancount(signal))
    right = clamp(window.rightindex, 1, scancount(signal))
    left ≤ right || throw(ArgumentError(
        "abundance window has invalid scan boundaries for C$(step.ladderstep)"))

    collect(left:right), window
end

function alkane_variance_peak_input_ions(
    signal::MassScanMatrix,
    spectrum,
    fitioncount::Integer,
)
    msm_mzvalues = collect(rawmzvalues(signal))
    mzindices = Int[]
    mzvalues_selected = Float64[]
    spectrumintensities = Float64[]

    for (mz, intensity) in zip(spectrum.mzvalues, spectrum.intensities)
        mzindex = findfirst(==(mz), msm_mzvalues)
        isnothing(mzindex) && continue
        value = Float64(intensity)
        isfinite(value) && value > 0 || continue
        push!(mzindices, mzindex)
        push!(mzvalues_selected, Float64(msm_mzvalues[mzindex]))
        push!(spectrumintensities, value)
    end
    !isempty(mzindices) || throw(ArgumentError(
        "mass spectrum contains no positive ions on the signal m/z grid"))

    order = sortperm(spectrumintensities; rev=true)
    mzindices = mzindices[order]
    mzvalues_selected = mzvalues_selected[order]
    spectrumintensities = spectrumintensities[order]

    weights = spectrumintensities ./ maximum(spectrumintensities)
    fitionmask = falses(length(mzindices))
    fitionmask[1:min(fitioncount, length(fitionmask))] .= true

    mzindices, mzvalues_selected, spectrumintensities, weights, fitionmask
end

function alkane_variance_peak_observation_retentions(
    signal::MassScanMatrix,
    result::AlkaneSeriesResult,
    step::AlkaneLadderStep,
    scanindices::AbstractVector{<:Integer},
    mzindices::AbstractVector{<:Integer},
)
    raw_scan_retentions = collect(rawretentions(signal))
    mzkwargs = alkane_variance_peak_mzretention_kwargs(result, step)
    retentions = Matrix{Float64}(undef, length(mzindices), length(scanindices))
    for (i, mzindex) in pairs(mzindices)
        for (j, scanindex) in pairs(scanindices)
            retentions[i, j] = alkane_ladder_observation_retention(
                raw_scan_retentions,
                scanindex,
                mzindex,
                mzkwargs,
            )
        end
    end

    retentions
end

function alkane_variance_peak_mzretention_kwargs(
    result::AlkaneSeriesResult,
    step::AlkaneLadderStep,
)
    fitresult = step.apex.fit
    if !isnothing(fitresult) &&
            hasproperty(fitresult, :fit) &&
            hasproperty(fitresult.fit, :mzretentionkwargs)
        return fitresult.fit.mzretentionkwargs
    end
    if !isnothing(result.apexinfo) && !isnothing(result.apexinfo.settings.mzretentionkwargs)
        return result.apexinfo.settings.mzretentionkwargs
    end

    throw(ArgumentError(
        "m/z retention timing information is missing for C$(step.ladderstep)"))
end

function alkane_variance_normalized_retentions(
    retentions::AbstractMatrix{<:Real},
)
    finite = Float64[value for value in vec(retentions) if isfinite(value)]
    isempty(finite) && throw(ArgumentError(
        "retention normalization requires at least one finite retention"))
    left, right = extrema(finite)
    center = (left + right) / 2
    scale = maximum(abs.(finite .- center))
    isfinite(scale) && scale > 0 || throw(ArgumentError(
        "retention normalization scale must be finite and positive"))

    (retentions .- center) ./ scale, Float64(center), Float64(scale)
end

function alkane_variance_intensity_scale(observed, observedraw)
    signal_values = abs.(vec(observed))
    finite_signal = signal_values[isfinite.(signal_values)]
    signal_scale = isempty(finite_signal) ? 0.0 : maximum(finite_signal)
    signal_scale > 0 && return signal_scale

    raw_values = abs.(vec(observedraw))
    finite_raw = raw_values[isfinite.(raw_values)]
    raw_scale = isempty(finite_raw) ? 0.0 : maximum(finite_raw)
    raw_scale > 0 && return raw_scale

    1.0
end

function alkane_variance_peak_envelope_fits(peakinputs)
    fits = Dict{Int, NamedTuple}()
    failures = Dict{Int, String}()

    for ladderstep in sort!(collect(keys(peakinputs)))
        try
            fits[ladderstep] = alkane_variance_fit_peak_envelope(peakinputs[ladderstep])
        catch err
            failures[ladderstep] = sprint(showerror, err)
        end
    end

    fits, failures
end

function alkane_variance_peak_qc(runindex::Integer, peakinputs, peakfits)
    laddersteps = sort!(collect(intersect(Set(keys(peakinputs)), Set(keys(peakfits)))))
    rows = NamedTuple[]
    for ladderstep in laddersteps
        peakinput = peakinputs[ladderstep]
        peakfit = peakfits[ladderstep]
        initialcount = hasproperty(peakfit, :fitionpositions_initial) ?
            length(peakfit.fitionpositions_initial) :
            count(peakinput.fitionmask)
        replacementcount = hasproperty(peakfit, :replacementfitionpositions) ?
            length(peakfit.replacementfitionpositions) :
            0
        replacementfraction = initialcount == 0 ? 0.0 : replacementcount / initialcount
        push!(rows, (
            runindex=Int(runindex),
            ladderstep=Int(ladderstep),
            scan_count=length(peakinput.scanindices),
            ion_count=length(peakinput.mzindices),
            initial_fition_count=Int(initialcount),
            final_fition_count=hasproperty(peakfit, :fitionpositions) ?
                length(peakfit.fitionpositions) :
                count(peakinput.fitionmask),
            replacement_count=Int(replacementcount),
            replacement_fraction=Float64(replacementfraction),
            rmse=Float64(peakfit.rmse),
            normalizedrmse=Float64(peakfit.normalizedrmse),
            fitrmse=Float64(peakfit.fitrmse),
            normalizedfitrmse=Float64(peakfit.normalizedfitrmse),
        ))
    end

    fitrmses = [
        row.normalizedfitrmse for row in rows
        if isfinite(row.normalizedfitrmse)
    ]
    center, scale = alkane_variance_robust_center_scale(fitrmses)
    minpeakcount = 5
    robustzthreshold = 4.0
    robust_qc_active = length(fitrmses) ≥ minpeakcount
    qcrow = NamedTuple[]
    for row in rows
        z = isfinite(row.normalizedfitrmse) && isfinite(center) && scale > 0 ?
            (row.normalizedfitrmse - center) / scale :
            Inf
        reasons = Symbol[]
        isfinite(row.normalizedfitrmse) || push!(reasons, :nonfinite_fit_rmse)
        if robust_qc_active && z > robustzthreshold
            push!(reasons, :high_fit_rmse)
        end
        if row.replacement_fraction > 0.5
            push!(reasons, :many_fit_ion_replacements)
        end
        push!(qcrow, merge(row, (
            robustz=Float64(z),
            exclude=!isempty(reasons),
            reason=isempty(reasons) ? :none :
                length(reasons) == 1 ? first(reasons) : :multiple_qc_failures,
            reasons=Tuple(reasons),
        )))
    end

    excluded = sort!(Int[row.ladderstep for row in qcrow if row.exclude])
    included = sort!(Int[row.ladderstep for row in qcrow if !row.exclude])
    (
        status=isempty(qcrow) ? :empty :
            robust_qc_active ? :ok : :too_few_peaks_for_robust_qc,
        minpeakcount=minpeakcount,
        robustqcisactive=robust_qc_active,
        robustcenter=Float64(center),
        robustscale=Float64(scale),
        robustzthreshold=robustzthreshold,
        rows=qcrow,
        includedladdersteps=included,
        excludedladdersteps=excluded,
    )
end

function alkane_variance_robust_center_scale(values)
    finite = Float64[value for value in values if isfinite(value)]
    if isempty(finite)
        return NaN, NaN
    end

    center = median(finite)
    madscale = 1.4826 * median(abs.(finite .- center))
    iqrscale = if length(finite) ≥ 4
        (quantile(finite, 0.75) - quantile(finite, 0.25)) / 1.349
    else
        0.0
    end
    floor = sqrt(eps(Float64)) * max(abs(center), 1.0)
    scale = max(madscale, iqrscale, floor)

    Float64(center), Float64(scale)
end

function alkane_variance_residual_records(
    runindex::Integer,
    peakinputs,
    peakfits,
    peakqc,
)
    included = Set(Int.(peakqc.includedladdersteps))
    records = NamedTuple[]
    laddersteps = sort!(collect(intersect(Set(keys(peakinputs)), Set(keys(peakfits)))))
    for ladderstep in laddersteps
        ladderstep in included || continue
        append!(records, alkane_variance_peak_residual_records(
            runindex,
            peakinputs[ladderstep],
            peakfits[ladderstep],
        ))
    end

    records
end

function alkane_variance_peak_residual_records(runindex::Integer, peakinput, peakfit)
    records = NamedTuple[]
    fitionpositions = hasproperty(peakfit, :fitionpositions) ?
        Set(Int.(peakfit.fitionpositions)) :
        Set(Int.(findall(peakinput.fitionmask)))
    initialfitionpositions = hasproperty(peakfit, :fitionpositions_initial) ?
        Set(Int.(peakfit.fitionpositions_initial)) :
        Set(Int.(findall(peakinput.fitionmask)))

    for ionposition in axes(peakinput.observed, 1)
        spectrumweight = Float64(peakinput.spectrumweights[ionposition])
        for scanposition in axes(peakinput.observed, 2)
            fittedsignal = Float64(peakfit.fitted[ionposition, scanposition])
            baseline = Float64(
                hasproperty(peakfit, :baseline) ?
                    peakfit.baseline[ionposition, scanposition] :
                    peakinput.baseline[ionposition, scanposition]
            )
            fittedintensity = fittedsignal + baseline
            observedintensity = Float64(peakinput.observedraw[ionposition, scanposition])
            observedsignal = observedintensity - baseline
            residual = Float64(peakfit.residuals[ionposition, scanposition])
            normalizedfitted = Float64(peakfit.normalizedfitted[ionposition, scanposition])
            normalizedresidual =
                Float64(peakfit.normalizedresiduals[ionposition, scanposition])
            retention = Float64(peakinput.observationretentions[ionposition, scanposition])
            normalizedretention =
                Float64(peakinput.normalizedretentions[ionposition, scanposition])
            fittedsignalslope = alkane_variance_peak_fitted_signal_slope(
                peakinput,
                peakfit,
                ionposition,
                normalizedretention,
            )

            all(isfinite, (
                fittedsignal,
                baseline,
                fittedintensity,
                observedsignal,
                observedintensity,
                residual,
                normalizedfitted,
                normalizedresidual,
                retention,
                normalizedretention,
                spectrumweight,
            )) || continue

            push!(records, (
                runindex=Int(runindex),
                ladderstep=Int(peakinput.ladderstep),
                ionposition=Int(ionposition),
                mzindex=Int(peakinput.mzindices[ionposition]),
                mzvalue=Float64(peakinput.mzvalues[ionposition]),
                scanposition=Int(scanposition),
                scanindex=Int(peakinput.scanindices[scanposition]),
                retention=retention,
                normalizedretention=normalizedretention,
                spectrumweight=spectrumweight,
                isfition=Int(ionposition) in fitionpositions,
                isinitialfition=Int(ionposition) in initialfitionpositions,
                fittedsignal=fittedsignal,
                observedsignal=observedsignal,
                baseline=baseline,
                fittedintensity=fittedintensity,
                observedintensity=observedintensity,
                residual=residual,
                residual2=abs2(residual),
                normalizedfitted=normalizedfitted,
                normalizedresidual=normalizedresidual,
                fittedsignalslope=fittedsignalslope,
                fittedsignalslope2=abs2(fittedsignalslope),
            ))
        end
    end

    records
end

function alkane_variance_fit_run_variance_model(run)
    try
        readingstep = alkane_variance_reading_step(run.msm)
        peakdifferences = alkane_variance_peak_difference_records(run.residualrecords)
        usable = alkane_variance_usable_peak_differences(peakdifferences)
        proportional = alkane_variance_proportional_range(usable, readingstep)
        selection = alkane_variance_select_peak_differences(proportional.records)
        intensity_max = alkane_variance_calibration_intensity_max(run.residualrecords)
        variancefit = alkane_variance_fit_proportional_model(
            selection,
            readingstep;
            intensity_max=intensity_max,
        )
        curves = alkane_variance_low_level_curves(
            alkane_variance_level_curves(
                run.residualrecords,
                variancefit.model.slope,
                readingstep,
            ),
            alkane_variance_baseline_noise(run.msm, variancefit.model.slope, readingstep),
            proportional.lower,
        )
        model = ProportionalIntensityVarianceModel(
            variancefit.model.slope,
            readingstep,
            variancefit.model.intensity_min,
            variancefit.model.intensity_max,
            curves.levels,
            curves.noisefactor,
            curves.rho,
        )
        variancefit = merge(variancefit, (
            model=model,
            levelcurves=curves,
            proportionalrange=Base.structdiff(proportional, NamedTuple{(:records,)}),
            peakdifferences=peakdifferences,
        ))
        varianceqc = alkane_variance_run_qc(run, variancefit)

        merge(run, (
            flatrecords=NamedTuple[],
            flatqc=alkane_variance_unused_flat_qc(),
            variancefit=variancefit,
            model=model,
            varianceqc=varianceqc,
        ))
    catch err
        merge(run, (
            flatrecords=NamedTuple[],
            flatqc=alkane_variance_unused_flat_qc(),
            variancefit=nothing,
            model=nothing,
            varianceqc=(
                accept=false,
                status=:failed,
                reasons=(:variance_model_fit_failed,),
                error=sprint(showerror, err),
                peakrecordcount=length(run.residualrecords),
                keptpeakcount=length(run.peakqc.includedladdersteps),
                excludedpeakcount=length(run.peakqc.excludedladdersteps),
                excludedfraction=alkane_variance_excluded_peak_fraction(run.peakqc),
                intensity_min=NaN,
                intensity_max=NaN,
            ),
        ))
    end
end

# The calibration no longer uses regions outside the ladder peaks: the fields `flatrecords`
# and `flatqc` of `AlkaneVarianceFit` stay empty.
alkane_variance_unused_flat_qc() = (status=:unused, recordcount=0)

# Smallest step of the readings: for each ion the smallest gap between its distinct positive
# readings, the median over ions. For count data, whose readings are multiples of one count,
# this is one count, also when the acquisition cuts off readings below a threshold. Zeros are
# left out because the gap from zero to the smallest kept reading is then the threshold.
function alkane_variance_reading_step(msm)
    X = rawintensities(msm)
    gaps = Float64[]
    readings = Float64[]
    for j in axes(X, 2)
        empty!(readings)
        for value in @view X[:, j]
            reading = Float64(value)
            isfinite(reading) && reading > 0 && push!(readings, reading)
        end
        sort!(readings)
        smallest = Inf
        for k in 2:length(readings)
            gap = readings[k] - readings[k - 1]
            0 < gap < smallest && (smallest = gap)
        end
        isfinite(smallest) && push!(gaps, smallest)
    end
    !isempty(gaps) || throw(ArgumentError(
        "the run has no ion with two different positive readings to find the reading step"))

    median(gaps)
end

# One record per scan triple of the residuals of each ion of an accepted peak fit. Differences
# of the residuals remove the smooth part of any misfit of the peak envelope.
function alkane_variance_peak_difference_records(residualrecords)
    grouped = Dict{Tuple{Int, Int, Int}, Vector{Int}}()
    for (index, record) in pairs(residualrecords)
        key = (Int(record.runindex), Int(record.ladderstep), Int(record.ionposition))
        push!(get!(grouped, key, Int[]), index)
    end

    records = NamedTuple[]
    for key in sort!(collect(keys(grouped)))
        indices = sort(grouped[key]; by=index -> residualrecords[index].scanindex)
        for position in 2:(length(indices) - 1)
            left = residualrecords[indices[position - 1]]
            center = residualrecords[indices[position]]
            right = residualrecords[indices[position + 1]]
            left.scanindex + 1 == center.scanindex &&
                center.scanindex + 1 == right.scanindex || continue
            push!(records, (
                runindex=key[1],
                ladderstep=key[2],
                ionposition=key[3],
                mzindex=Int(center.mzindex),
                mzvalue=Float64(center.mzvalue),
                scanindex=Int(center.scanindex),
                retention=Float64(center.retention),
                isfition=center.isfition,
                level=(left.fittedintensity + center.fittedintensity +
                    right.fittedintensity) / 3,
                levels=(
                    Float64(left.fittedintensity),
                    Float64(center.fittedintensity),
                    Float64(right.fittedintensity),
                ),
                slope2=Float64(center.fittedsignalslope2),
                difference1=right.residual - center.residual,
                difference2=right.residual - 2 * center.residual + left.residual,
            ))
        end
    end

    records
end

# Differences with finite values at a positive fitted intensity and a finite fitted slope.
function alkane_variance_usable_peak_differences(records)
    usable = [
        record for record in records
        if isfinite(record.level) && record.level > 0 &&
            isfinite(record.slope2) && record.slope2 ≥ 0 &&
            isfinite(record.difference1) && isfinite(record.difference2) &&
            all(isfinite, record.levels)
    ]
    !isempty(usable) || throw(ArgumentError(
        "no finite positive-intensity peak residual differences are available"))

    usable
end

# The intensity range in which the noise variance grows in proportion to the intensity, found
# from the data: the differences are grouped by intensity in doublings of the reading step;
# per group the variance per unit intensity is the robust variance of the second differences,
# each divided by its standard deviation predicted for slope 1 (ρ = 0 here; only the ratios
# between groups matter). The range is the longest run of consecutive groups (each with at
# least `minrecords` differences) whose values all lie within `tolerance` of the run's median;
# ties go to the run with more differences.
function alkane_variance_proportional_range(
    records,
    readingstep::Real;
    tolerance::Real=0.2,
    mingroups::Integer=3,
    minrecords::Integer=100,
)
    step = Float64(readingstep)
    groups = Dict{Int, Vector{Int}}()
    for (index, record) in pairs(records)
        record.level ≥ step || continue
        push!(get!(groups, floor(Int, log2(record.level / step)), Int[]), index)
    end
    doublings = sort!([k for (k, indices) in groups if length(indices) ≥ minrecords])
    perunit = [
        alkane_variance_mad_variance(
            records[index].difference2 /
                sqrt(alkane_variance_difference_variances(records[index].levels, step)[2])
            for index in groups[k]
        )
        for k in doublings
    ]

    firstgroup, lastgroup, bestcount = 0, -1, 0
    for i in eachindex(doublings)
        for j in i:lastindex(doublings)
            j > i && doublings[j] != doublings[j - 1] + 1 && break
            center = median(@view perunit[i:j])
            center > 0 && all(value -> abs(value - center) ≤ tolerance * center,
                @view perunit[i:j]) || continue
            groupcount = sum(length(groups[doublings[m]]) for m in i:j)
            longer = j - i > lastgroup - firstgroup
            if longer || (j - i == lastgroup - firstgroup && groupcount > bestcount)
                firstgroup, lastgroup, bestcount = i, j, groupcount
            end
        end
    end
    lastgroup - firstgroup + 1 ≥ mingroups || throw(ArgumentError(
        "no run of at least $mingroups consecutive intensity doublings has a constant " *
        "variance per unit intensity"))
    lower = step * 2.0^doublings[firstgroup]
    upper = step * 2.0^(doublings[lastgroup] + 1)

    (
        records=[record for record in records if lower ≤ record.level < upper],
        lower=lower,
        upper=upper,
        groupstarts=step .* 2.0 .^ doublings,
        groupcounts=[length(groups[k]) for k in doublings],
        perunitvariance=perunit,
        chosen=firstgroup:lastgroup,
        tolerance=Float64(tolerance),
    )
end

# Leaves out the differences at the steepest part of the fitted peaks, where a small shift or
# misfit of the envelope matters most.
function alkane_variance_select_peak_differences(
    records;
    slope2_keep_quantile::Real=0.75,
)
    !isempty(records) || throw(ArgumentError("no peak residual differences to select from"))
    slope2 = Float64[record.slope2 for record in records]
    sq = clamp(Float64(slope2_keep_quantile), 0.05, 1.0)
    slope2_threshold = sq ≥ 1.0 ? Inf : quantile(slope2, sq)
    keep = slope2 .≤ slope2_threshold

    (
        records=records[keep],
        originalrecordcount=length(records),
        filteredrecordcount=count(keep),
        slope2_keep_quantile=sq,
        slope2_threshold=slope2_threshold,
    )
end

# The two level curves of the noise (see `fitalkanevariancemodel`): per class of `width`
# doublings of the reading step (by the fitted level, at least q, of the centre reading) the
# second differences of each ion's residuals at spacings 1, 2 and 3, each divided by
# sqrt(I0 + 4I1 + I2) with I = max(fitted level, q), have robust variances U1, U2, U3;
# g = U2 / b, ρ = (1 - U1 / U2) / mean(f) with the link factor
# f = 4(sqrt(I0 I1) + sqrt(I1 I2)) / (I0 + 4I1 + I2) of the one-scan triples, clamped to
# [-1/2, 1/2], and U3 / U2 is the check for longer correlation (`check`: mean over the used
# classes, weighted by their numbers of differences). Readings at the steepest quarter of the
# fitted peaks are left out; classes with fewer than `minrecords` differences at any spacing
# are not used. The division assumes the same noise factor for the three readings of a
# difference; where g changes steeply with the level and the peaks are narrow, differences on
# the flanks mix levels and the class values are less accurate.
function alkane_variance_level_curves(
    residualrecords,
    slope::Real,
    readingstep::Real;
    width::Real=0.5,
    minrecords::Integer=100,
    slope2_keep_quantile::Real=0.75,
)
    b = Float64(slope)
    q = Float64(readingstep)
    w = Float64(width)
    slopes = Float64[record.fittedsignalslope2 for record in residualrecords
        if isfinite(record.fittedsignalslope2)]
    slopecut = isempty(slopes) ? Inf :
        quantile(slopes, clamp(Float64(slope2_keep_quantile), 0.05, 1.0))
    grouped = Dict{Tuple{Int, Int, Int}, Vector{Int}}()
    for (index, record) in pairs(residualrecords)
        key = (Int(record.runindex), Int(record.ladderstep), Int(record.ionposition))
        push!(get!(grouped, key, Int[]), index)
    end

    differences = Dict{Int, NTuple{4, Vector{Float64}}}()
    for key in sort!(collect(keys(grouped)))
        indices = sort(grouped[key]; by=index -> residualrecords[index].scanindex)
        scans = [Int(residualrecords[index].scanindex) for index in indices]
        residuals = [Float64(residualrecords[index].residual) for index in indices]
        levels = [max(Float64(residualrecords[index].fittedintensity), q) for index in indices]
        slope2 = [Float64(residualrecords[index].fittedsignalslope2) for index in indices]
        n = length(indices)
        for c in 1:n
            slope2[c] ≤ slopecut && isfinite(levels[c]) || continue
            target = get!(() -> (Float64[], Float64[], Float64[], Float64[]), differences,
                floor(Int, log2(levels[c] / q) / w))
            for k in 1:3
                c - k ≥ 1 && c + k ≤ n && scans[c + k] - scans[c - k] == 2k || continue
                I0, I1, I2 = levels[c - k], levels[c], levels[c + k]
                d = residuals[c - k] - 2residuals[c] + residuals[c + k]
                isfinite(d) && isfinite(I0) && isfinite(I2) || continue
                push!(target[k], d / sqrt(I0 + 4I1 + I2))
                k == 1 && push!(target[4], 4(sqrt(I0 * I1) + sqrt(I1 * I2)) / (I0 + 4I1 + I2))
            end
        end
    end

    classes = NamedTuple[]
    for class in sort!(collect(keys(differences)))
        d1, d2, d3, f = differences[class]
        recordcount = min(length(d1), length(d2), length(d3))
        U1 = alkane_variance_mad_variance(d1)
        U2 = alkane_variance_mad_variance(d2)
        U3 = alkane_variance_mad_variance(d3)
        used = recordcount ≥ minrecords && b > 0 &&
            all(value -> isfinite(value) && value > 0, (U1, U2, U3))
        push!(classes, (
            lower=q * 2.0^(class * w),
            upper=q * 2.0^((class + 1) * w),
            centre=2.0^((class + 0.5) * w),
            count=recordcount,
            noisefactor=b > 0 ? U2 / b : NaN,
            rho=used ? clamp((1 - U1 / U2) / mean(f), -0.5, 0.5) : NaN,
            check=U2 > 0 ? U3 / U2 : NaN,
            used=used,
        ))
    end
    usedclasses = [class for class in classes if class.used]
    if isempty(usedclasses)
        return (status=:too_few_differences, levels=[1.0], noisefactor=[1.0], rho=[0.0],
            classes=classes, check=NaN, width=w, minrecords=Int(minrecords))
    end
    counts = [class.count for class in usedclasses]

    (
        status=:ok,
        levels=[class.centre for class in usedclasses],
        noisefactor=[class.noisefactor for class in usedclasses],
        rho=[class.rho for class in usedclasses],
        classes=classes,
        check=sum(counts .* [class.check for class in usedclasses]) / sum(counts),
        width=w,
        minrecords=Int(minrecords),
    )
end

# Noise at low levels from the peak-free baseline of the run. At a few reading steps the
# readings are discrete and their distribution is skewed: most lie within a step or two of
# the level, rare excursions of several steps carry much of the variance. The median absolute
# deviation of the level curves then measures only the core of the distribution, and the curve
# lies too low there. Each reading of every ion is compared with the mean of its `halfwidth`
# neighbours on either side (the reading itself left out); readings within `halfwidth` scans
# of a peak (three consecutive readings more than three standard deviations
# sqrt(b max(level, q)) above their level) are left out. Per class of `width` doublings of the
# level (at least q, as in `alkane_variance_level_curves`), with x = deviation /
# sqrt(max(level, q)): `noisefactor` = plain variance of x / b, corrected for the noise of the
# mean (factor 1 + 1/(2 halfwidth)), and `rho` = lag-1 correlation of x (pairs of consecutive
# kept readings, in the class of the first). Classes with fewer than `minrecords` readings are
# left out.
function alkane_variance_baseline_noise(
    msm,
    slope::Real,
    readingstep::Real;
    width::Real=0.5,
    halfwidth::Integer=30,
    minrecords::Integer=1000,
)
    X = rawintensities(msm)
    b = Float64(slope)
    q = Float64(readingstep)
    w = Float64(width)
    h = Int(halfwidth)
    n = size(X, 1)
    # per class: number, sum of x, sum of x², number of pairs, sum of x[t] x[t + 1]
    sums = Dict{Int, NTuple{5, Float64}}()
    level = zeros(n)
    x = zeros(n)
    kept = falses(n)
    for j in axes(X, 2)
        y = Float64.(view(X, :, j))
        total = [0.0; cumsum(y)]
        fill!(kept, false)
        peak = falses(n)
        above = 0
        for t in (h + 1):(n - h)
            level[t] = (total[t + h + 1] - total[t - h] - y[t]) / 2h
            above = y[t] > level[t] + 3sqrt(b * max(level[t], q)) ? above + 1 : 0
            above ≥ 3 && (peak[(t - 2):t] .= true)
        end
        nearpeak = [0; cumsum(peak)]
        for t in (h + 1):(n - h)
            nearpeak[min(t + h, n) + 1] - nearpeak[max(t - h, 1)] == 0 || continue
            kept[t] = true
            x[t] = (y[t] - level[t]) / sqrt(max(level[t], q))
        end
        for t in (h + 1):(n - h)
            kept[t] || continue
            class = floor(Int, log2(max(level[t], q) / q) / w)
            c, s, s2, p, sp = get(sums, class, (0.0, 0.0, 0.0, 0.0, 0.0))
            pair = t < n - h && kept[t + 1]
            sums[class] = (c + 1, s + x[t], s2 + x[t]^2, p + pair, sp + (pair ? x[t] * x[t + 1] : 0.0))
        end
    end
    classes = NamedTuple[]
    for class in sort!(collect(keys(sums)))
        c, s, s2, p, sp = sums[class]
        c ≥ minrecords && p > 0 || continue
        variance = (s2 / c - (s / c)^2) / (1 + 1 / 2h)
        push!(classes, (
            lower=q * 2.0^(class * w),
            upper=q * 2.0^((class + 1) * w),
            centre=2.0^((class + 0.5) * w),
            count=Int(c),
            noisefactor=variance / b,
            rho=clamp(sp / p / (s2 / c), -0.5, 0.5),
        ))
    end

    classes
end

# The level curves with their lowest classes from the peak-free baseline
# (`alkane_variance_baseline_noise`, in `baseline`): from the lowest baseline class upward, as
# long as its noise factor exceeds the curve's by more than `tolerance` (relative) and its
# lower edge lies below `upper` (the start of the proportional range); such a class replaces
# the curve's class with the same centre or is added below it. From the first class where the
# two agree the curve from the peak residuals is kept: above a few reading steps its median
# absolute deviation measures the variance, and it is free of slow drifts of the baseline.
# The variance does not fall with the level: a replaced class takes at most the variance of
# the class above it (a few gross excursions, single readings hundreds of counts above their
# level, can inflate the plain variance of a sparse class many times). `lowlevel` reports the
# baseline classes, the number of replaced classes and the upper edge of the last one (NaN if
# none).
function alkane_variance_low_level_curves(curves, baseline, upper::Real; tolerance::Real=0.2)
    none = merge(curves, (lowlevel=(classes=baseline, replaced=0, upto=NaN),))
    curves.status === :ok || return none
    taken = NamedTuple[]
    for class in baseline
        class.lower < upper || break
        g = variance_level_curve(curves.noisefactor, curves.levels, class.centre)
        class.noisefactor > (1 + tolerance) * g || break
        push!(taken, class)
    end
    isempty(taken) && return none
    top = last(taken).centre
    keep = findall(>(top), curves.levels)
    levels = [class.centre for class in taken]
    noisefactor = [class.noisefactor for class in taken]
    # variance in units of b q: noise factor times level (in reading steps)
    above = isempty(keep) ? Inf : curves.noisefactor[keep[1]] * curves.levels[keep[1]]
    for k in reverse(eachindex(noisefactor))
        noisefactor[k] = min(noisefactor[k], above / levels[k])
        above = noisefactor[k] * levels[k]
    end
    merge(curves, (
        levels=[levels; curves.levels[keep]],
        noisefactor=[noisefactor; curves.noisefactor[keep]],
        rho=[[class.rho for class in taken]; curves.rho[keep]],
        lowlevel=(classes=baseline, replaced=length(taken), upto=last(taken).upper),
    ))
end

# Largest fitted intensity of the ladder peaks.
function alkane_variance_calibration_intensity_max(peakrecords)
    intensities = Float64[
        record.fittedintensity for record in peakrecords if isfinite(record.fittedintensity)
    ]
    !isempty(intensities) || throw(ArgumentError(
        "no finite fitted intensities are available for the variance model range"))

    maximum(intensities)
end

# Variances, per unit of the slope b, of the one-scan difference y[t + 1] - y[t] and the
# two-scan difference y[t + 1] - 2y[t] + y[t - 1] of uncorrelated noise whose variance at scan
# i is b * max(I_i, q); `levels` are the fitted intensities at t - 1, t, t + 1. For a constant
# level I: 2I and 6I.
function alkane_variance_difference_variances(levels, readingstep::Real)
    q = Float64(readingstep)
    v0, v1, v2 = (max(Float64(level), q) for level in levels)

    v2 + v1, v2 + 4v1 + v0
end

const ALKANE_VARIANCE_MAD_NORMAL_SCALE = 1.482602218505602

# Robust variance of normally distributed values: the squared scaled median absolute deviation.
function alkane_variance_mad_variance(values)
    xs = Float64[value for value in values if isfinite(value)]
    isempty(xs) && return NaN
    center = median(xs)

    abs2(ALKANE_VARIANCE_MAD_NORMAL_SCALE * median(abs.(xs .- center)))
end

# variance(I) = b * max(I, q): `b` is the median over equal-count intensity bins of the robust
# variance of the standardized second differences; `q` is the reading step.
function alkane_variance_fit_proportional_model(
    selection,
    readingstep::Real;
    intensity_max::Real,
    nbins::Integer=24,
    minbins::Integer=5,
)
    records = selection.records
    recordcount = length(records)
    recordcount ≥ 3 || throw(ArgumentError(
        "at least three peak residual differences are required"))
    step = Float64(readingstep)
    isfinite(step) && step > 0 || throw(ArgumentError(
        "the reading step must be positive and finite"))

    adaptive_minbins = min(Int(minbins), max(3, recordcount ÷ 20))
    bins = alkane_variance_binned_difference_records(
        records,
        step;
        nbins=min(Int(nbins), max(adaptive_minbins, recordcount ÷ 20)),
    )
    finite_bins = isfinite.(bins.slope) .& (bins.slope .≥ 0)
    sum(finite_bins) ≥ adaptive_minbins || throw(ArgumentError(
        "too few finite intensity bins are available for the variance slope"))
    bin_slopes = bins.slope[finite_bins]
    slope = median(bin_slopes)
    robust_cv = slope > 0 ? median(abs.(bin_slopes .- slope)) / slope : NaN
    upper = Float64(intensity_max)
    isfinite(upper) || throw(ArgumentError(
        "the variance model range must have a finite upper intensity"))
    model = ProportionalIntensityVarianceModel(slope, step, 0.0, upper)

    (
        status=:ok,
        model=model,
        readingstep=step,
        robustslope=merge(
            Base.structdiff(selection, NamedTuple{(:records,)}),
            (
                status=:robust_bin_median,
                slope=slope,
                bins=bins,
                nbins=length(bin_slopes),
                bin_slopes=bin_slopes,
                b_q25=quantile(bin_slopes, 0.25),
                b_median=slope,
                b_q75=quantile(bin_slopes, 0.75),
                b_robust_cv=robust_cv,
            ),
        ),
        intensity_min=0.0,
        intensity_max=upper,
    )
end

# Equal-count intensity bins of peak residual differences. Per bin: the robust variance of the
# second differences, each divided by its standard deviation predicted for slope 1, i.e. the
# variance per unit intensity (`slope`); `variance` is that times the bin's mean of max(I, q).
function alkane_variance_binned_difference_records(
    records,
    readingstep::Real;
    nbins::Integer=24,
)
    indices = Int[
        index for index in eachindex(records)
        if isfinite(records[index].level) &&
            isfinite(records[index].slope2) &&
            isfinite(records[index].difference2) &&
            records[index].level ≥ 0
    ]
    isempty(indices) && return (
        intensity=Float64[],
        slope2=Float64[],
        slope=Float64[],
        variance=Float64[],
        n=Int[],
    )

    step = Float64(readingstep)
    sort!(indices; by=index -> records[index].level)
    bin_count = min(max(1, Int(nbins)), length(indices))
    edges = round.(Int, range(1, length(indices) + 1; length=bin_count + 1))
    intensity_bins = Float64[]
    slope2_bins = Float64[]
    slope_bins = Float64[]
    variance_bins = Float64[]
    n_bins = Int[]

    for bin in 1:bin_count
        lo = edges[bin]
        hi = edges[bin + 1] - 1
        hi < lo && continue
        rows = records[indices[lo:hi]]
        slope = alkane_variance_mad_variance(
            row.difference2 / sqrt(alkane_variance_difference_variances(row.levels, step)[2])
            for row in rows
        )
        push!(intensity_bins, mean(row.level for row in rows))
        push!(slope2_bins, mean(row.slope2 for row in rows))
        push!(slope_bins, slope)
        push!(variance_bins, slope * mean(max(row.level, step) for row in rows))
        push!(n_bins, length(rows))
    end

    (
        intensity=intensity_bins,
        slope2=slope2_bins,
        slope=slope_bins,
        variance=variance_bins,
        n=n_bins,
    )
end

function alkane_variance_run_qc(run, variancefit)
    reasons = Symbol[]
    keptpeakcount = length(run.peakqc.includedladdersteps)
    excludedpeakcount = length(run.peakqc.excludedladdersteps)
    peakrecordcount = length(run.residualrecords)
    keptpeakcount ≥ 1 || push!(reasons, :too_few_kept_peaks)
    peakrecordcount ≥ 3 || push!(reasons, :too_few_peak_records)
    alkane_variance_excluded_peak_fraction(run.peakqc) ≤ 0.50 ||
        push!(reasons, :too_many_excluded_peaks)
    model = variancefit.model
    isfinite(model.slope) && model.slope ≥ 0 ||
        push!(reasons, :invalid_slope)
    curves = variancefit.levelcurves

    (
        accept=isempty(reasons),
        status=isempty(reasons) ? :ok : :rejected,
        reasons=Tuple(reasons),
        error=nothing,
        peakrecordcount=peakrecordcount,
        differencecount=variancefit.robustslope.filteredrecordcount,
        keptpeakcount=keptpeakcount,
        excludedpeakcount=excludedpeakcount,
        excludedfraction=alkane_variance_excluded_peak_fraction(run.peakqc),
        intensity_min=model.intensity_min,
        intensity_max=model.intensity_max,
        readingstep=variancefit.readingstep,
        proportionalrange=(variancefit.proportionalrange.lower,
            variancefit.proportionalrange.upper),
        robustslope=model.slope,
        robustslope_q25=variancefit.robustslope.b_q25,
        robustslope_q75=variancefit.robustslope.b_q75,
        robustslope_cv=variancefit.robustslope.b_robust_cv,
        levelcurvestatus=curves.status,
        levelclasscount=length(model.levels),
        longerlinkcheck=curves.check,
        lowlevelclasses=curves.lowlevel.replaced,
        lowlevelupto=curves.lowlevel.upto,
    )
end

function alkane_variance_excluded_peak_fraction(peakqc)
    total = length(peakqc.includedladdersteps) + length(peakqc.excludedladdersteps)
    total == 0 ? 1.0 : length(peakqc.excludedladdersteps) / total
end

function alkane_variance_peak_fitted_signal_slope(
    peakinput,
    peakfit,
    ionposition::Integer,
    normalizedretention::Real,
)
    retentionscale = Float64(peakinput.retentionscale)
    if !(isfinite(retentionscale) && retentionscale > 0)
        return NaN
    end
    spectrumweight = Float64(peakinput.spectrumweights[ionposition])
    derivative = alkane_variance_envelope_derivative(
        peakfit.envelopegrid,
        peakfit.envelopevalues,
        normalizedretention,
    )

    peakinput.intensityscale * spectrumweight * derivative / retentionscale
end

function alkane_variance_envelope_derivative(
    grid::AbstractVector{<:Real},
    values::AbstractVector{<:Real},
    retention::Real,
)
    length(grid) == length(values) || throw(DimensionMismatch(
        "envelope grid and values must have the same length"))
    length(grid) ≥ 2 || return NaN
    value = Float64(retention)
    right = if value ≤ first(grid)
        2
    elseif value ≥ last(grid)
        length(grid)
    else
        searchsortedfirst(grid, value)
    end
    right = clamp(right, 2, length(grid))
    left = right - 1
    dx = Float64(grid[right] - grid[left])
    dx > 0 || return NaN

    (Float64(values[right]) - Float64(values[left])) / dx
end

function alkane_variance_fit_peak_envelope(peakinput)
    initial_fitrows = findall(peakinput.fitionmask)
    !isempty(initial_fitrows) || throw(ArgumentError(
        "peak envelope fitting requires at least one fit ion"))
    size(peakinput.normalizedretentions) == size(peakinput.normalizedobserved) ||
        throw(DimensionMismatch(
            "normalized retention and intensity matrices must have the same size"))
    length(peakinput.spectrumweights) == size(peakinput.normalizedobserved, 1) ||
        throw(DimensionMismatch(
            "spectrumweights length must match the number of extracted ions"))

    firstfit = alkane_variance_fit_peak_envelope_with_rows(peakinput, initial_fitrows)
    final_fitrows, excluded_fitrows, replacement_fitrows =
        alkane_variance_peak_replacement_fitrows(peakinput, firstfit, initial_fitrows)

    finalfit = if final_fitrows == initial_fitrows
        firstfit
    else
        alkane_variance_fit_peak_envelope_with_rows(peakinput, final_fitrows)
    end

    alkane_variance_annotate_peak_fit(
        finalfit,
        initial_fitrows,
        excluded_fitrows,
        replacement_fitrows,
        final_fitrows,
    )
end

function alkane_variance_fit_peak_envelope_with_rows(peakinput, fitrows)
    try
        alkane_variance_fit_peak_envelope_for_rows(
            peakinput,
            fitrows,
        )
    catch err
        throw(ArgumentError(
            "peak envelope optimization failed: " * sprint(showerror, err)))
    end
end

function alkane_variance_annotate_peak_fit(
    fit,
    initial_fitrows,
    excluded_fitrows,
    replacement_fitrows,
    final_fitrows,
)
    merge(fit, (
        fitionpositions_initial=Int.(initial_fitrows),
        fitionpositions=Int.(final_fitrows),
        excludedfitionpositions=Int.(excluded_fitrows),
        replacementfitionpositions=Int.(replacement_fitrows),
    ))
end

function alkane_variance_peak_replacement_fitrows(peakinput, fit, initial_fitrows)
    outliers = alkane_variance_peak_candidate_outlier_rows(peakinput, fit, initial_fitrows)
    isempty(outliers) && return Int.(initial_fitrows), Int[], Int[]

    current = Int.(initial_fitrows)
    excluded = Int[]
    replacements = Int[]
    candidates = [
        index for index in eachindex(peakinput.spectrumweights)
        if !(index in current) &&
            isfinite(peakinput.spectrumweights[index]) &&
            peakinput.spectrumweights[index] > 0
    ]
    minfitcount = min(3, length(initial_fitrows))

    for outlier in outliers
        outlier in current || continue
        replacement = isempty(candidates) ? nothing : popfirst!(candidates)
        if !isnothing(replacement)
            deleteat!(current, findfirst(==(outlier), current))
            push!(current, replacement)
            push!(excluded, outlier)
            push!(replacements, replacement)
        elseif length(current) > minfitcount
            deleteat!(current, findfirst(==(outlier), current))
            push!(excluded, outlier)
        end
    end

    sort!(current)
    current, excluded, replacements
end

function alkane_variance_peak_candidate_outlier_rows(peakinput, fit, fitrows)
    outliers = Int[]
    if hasproperty(peakinput, :normalizedobserved) &&
            hasproperty(peakinput, :spectrumweights)
        try
            append!(outliers, alkane_variance_peak_leave_one_ion_outlier_rows(
                peakinput,
                fitrows,
            ))
        catch
        end
    end

    append!(outliers, alkane_variance_peak_fit_outlier_rows(fit, fitrows))
    unique!(outliers)
    outlier_scores = alkane_variance_peak_fit_row_rmses(fit.normalizedresiduals, fitrows)
    sort!(outliers; by=row -> get(outlier_scores, row, -Inf), rev=true)
    Int.(outliers)
end

function alkane_variance_peak_leave_one_ion_outlier_rows(
    peakinput,
    fitrows,
)
    length(fitrows) ≥ 3 || return Int[]
    rowrmses = Dict{Int, Float64}()
    for heldout in fitrows
        trainrows = Int[row for row in fitrows if row != heldout]
        length(trainrows) ≥ 2 || continue
        fit = alkane_variance_fit_peak_envelope_for_rows(
            peakinput,
            trainrows,
        )
        spectrumweight = Float64(peakinput.spectrumweights[heldout])
        isfinite(spectrumweight) && spectrumweight > 0 || continue
        values = Float64[
            value / spectrumweight for value in fit.normalizedresiduals[heldout, :]
            if isfinite(value)
        ]
        isempty(values) && continue
        rowrmses[Int(heldout)] = sqrt(mean(abs2, values))
    end

    alkane_variance_peak_rmse_outlier_rows(rowrmses, fitrows)
end

function alkane_variance_peak_fit_outlier_rows(fit, fitrows)
    length(fitrows) ≥ 3 || return Int[]
    rowrmses = alkane_variance_peak_fit_row_rmses(fit.normalizedresiduals, fitrows)
    alkane_variance_peak_rmse_outlier_rows(rowrmses, fitrows)
end

function alkane_variance_peak_rmse_outlier_rows(rowrmses, fitrows)
    finite = [value for value in values(rowrmses) if isfinite(value)]
    length(finite) ≥ 3 || return Int[]

    center = median(finite)
    scale = 1.4826 * median(abs.(finite .- center))
    threshold = max(center + 3 * scale, 1.5 * center, center + sqrt(eps(Float64)))
    outliers = [
        row for row in fitrows
        if haskey(rowrmses, row) && rowrmses[row] > threshold
    ]
    sort!(outliers; by=row -> rowrmses[row], rev=true)
    Int.(outliers)
end

function alkane_variance_peak_fit_row_rmses(residuals, fitrows)
    rmses = Dict{Int, Float64}()
    for row in fitrows
        values = Float64[
            value for value in residuals[row, :]
            if isfinite(value)
        ]
        isempty(values) && continue
        rmses[Int(row)] = sqrt(mean(abs2, values))
    end

    rmses
end

function alkane_variance_fit_peak_envelope_for_rows(
    peakinput,
    fitrows,
    smoothnessfactor::Real=ALKANE_VARIANCE_PEAK_SMOOTHNESS_FACTOR,
)
    adjustedretentions = peakinput.normalizedretentions
    fitobservations = alkane_variance_peak_fit_observations(
        peakinput,
        fitrows,
        adjustedretentions,
    )
    grid, envelopevalues, envelopeknots, envelopecoefficients =
        alkane_variance_peak_direct_envelope_with_linear_baseline(
        peakinput,
        fitrows,
        adjustedretentions,
        fitobservations,
        smoothnessfactor,
    )
    normalizedfitted = alkane_variance_peak_envelope_predict(
        peakinput,
        adjustedretentions,
        grid,
        envelopevalues,
    )
    normalizedbaseline = alkane_variance_peak_fit_linear_baselines(
        peakinput,
        normalizedfitted,
    )
    normalizedfittedraw = normalizedfitted .+ normalizedbaseline
    normalizedresiduals = peakinput.normalizedobservedraw .- normalizedfittedraw
    fitted = normalizedfitted .* peakinput.intensityscale
    baseline = normalizedbaseline .* peakinput.intensityscale
    fittedraw = normalizedfittedraw .* peakinput.intensityscale
    residuals = peakinput.observedraw .- fittedraw
    fitrowmask = falses(size(residuals))
    fitrowmask[fitrows, :] .= true

    (
        ladderstep=peakinput.ladderstep,
        envelopegrid=grid,
        envelopevalues=envelopevalues,
        envelopeknots=envelopeknots,
        envelopecoefficients=envelopecoefficients,
        envelopemethod=:curvature_adaptive_penalized_kernel,
        smoothnessfactor=Float64(smoothnessfactor),
        baselinemodel=:linear,
        normalizedbaseline=normalizedbaseline,
        baseline=baseline,
        normalizedfitted=normalizedfitted,
        normalizedfittedraw=normalizedfittedraw,
        normalizedresiduals=normalizedresiduals,
        fitted=fitted,
        fittedraw=fittedraw,
        residuals=residuals,
        rmse=alkane_variance_rmse(residuals),
        normalizedrmse=alkane_variance_rmse(normalizedresiduals),
        fitrmse=alkane_variance_rmse(residuals[fitrowmask]),
        normalizedfitrmse=alkane_variance_rmse(normalizedresiduals[fitrowmask]),
        normalizedfitrss=sum(abs2, normalizedresiduals[fitrowmask]),
        observationcount=alkane_variance_finite_count(residuals),
        fitobservationcount=length(fitobservations),
        fitionpositions=Int.(fitrows),
    )
end

function alkane_variance_peak_direct_envelope_with_linear_baseline(
    peakinput,
    fitrows,
    adjustedretentions::AbstractMatrix{<:Real},
    fitobservations,
    smoothnessfactor::Real=ALKANE_VARIANCE_PEAK_SMOOTHNESS_FACTOR,
)
    signalobservations = alkane_variance_peak_fit_observations_from_response(
        peakinput,
        fitrows,
        adjustedretentions,
        alkane_variance_peak_signal_fit_response(peakinput),
    )
    profile_retention, profile_intensity, profile_scanindices =
        alkane_variance_peak_observation_profile(signalobservations)
    left = minimum(profile_retention)
    right = maximum(profile_retention)
    left < right || throw(ArgumentError(
        "peak envelope retention range must be nonzero"))

    envelopeknots = alkane_variance_peak_adaptive_envelope_grid(
        left,
        right,
        profile_retention,
        profile_intensity,
        profile_scanindices,
    )
    envelopecoefficients =
        alkane_variance_peak_adaptive_penalized_coefficients_with_linear_baseline(
            peakinput,
            adjustedretentions,
            fitrows,
            fitobservations,
            envelopeknots,
            smoothnessfactor,
        )
    grid = alkane_variance_peak_envelope_dense_grid(
        left,
        right,
        size(adjustedretentions, 2),
    )
    envelopevalues = alkane_variance_peak_kernel_values(
        envelopeknots,
        envelopecoefficients,
        grid,
    )

    grid, envelopevalues, envelopeknots, envelopecoefficients
end

function alkane_variance_peak_adaptive_envelope_grid(
    left::Real,
    right::Real,
    retentions::AbstractVector{<:Real},
    intensities::AbstractVector{<:Real},
    scanindices::AbstractVector{<:Integer},
)
    scan_count = length(unique(Int.(scanindices)))
    pilotgrid = alkane_variance_peak_envelope_dense_grid(left, right, scan_count)
    pilotvalues = alkane_variance_peak_pilot_envelope(
        pilotgrid,
        retentions,
        intensities,
        scanindices,
    )
    curvature = alkane_variance_peak_abs_curvature(pilotgrid, pilotvalues)
    density = alkane_variance_peak_curvature_density(curvature)
    gridcount = alkane_variance_peak_adaptive_grid_count(scan_count)
    grid = alkane_variance_peak_density_quantile_grid(pilotgrid, density, gridcount)

    alkane_variance_peak_unique_grid(vcat(Float64(left), grid, Float64(right)))
end

function alkane_variance_peak_pilot_envelope(
    grid::AbstractVector{<:Real},
    retentions::AbstractVector{<:Real},
    intensities::AbstractVector{<:Real},
    scanindices::AbstractVector{<:Integer},
)
    bandwidth = 1.75 * alkane_variance_peak_local_quadratic_bandwidth(
        retentions,
        scanindices,
    )

    [
        max(0.0, alkane_variance_peak_local_quadratic_value(
            Float64(point),
            retentions,
            intensities,
            bandwidth,
        ))
        for point in grid
    ]
end

function alkane_variance_peak_abs_curvature(grid, values)
    length(grid) == length(values) || throw(DimensionMismatch(
        "curvature grid and values must have the same length"))
    curvature = zeros(Float64, length(grid))
    length(grid) ≥ 3 || return curvature

    for index in 2:(length(grid) - 1)
        hleft = Float64(grid[index] - grid[index - 1])
        hright = Float64(grid[index + 1] - grid[index])
        hleft > 0 && hright > 0 || continue
        slopeleft = (Float64(values[index]) - Float64(values[index - 1])) / hleft
        sloperight = (Float64(values[index + 1]) - Float64(values[index])) / hright
        curvature[index] = abs(2 * (sloperight - slopeleft) / (hleft + hright))
    end
    curvature[1] = curvature[2]
    curvature[end] = curvature[end - 1]

    curvature
end

function alkane_variance_peak_curvature_density(curvature)
    finite = Float64[value for value in curvature if isfinite(value) && value ≥ 0]
    isempty(finite) && return ones(Float64, length(curvature))
    cap = quantile(finite, 0.9)
    scale = max(cap, median(finite), sqrt(eps(Float64)))
    adjusted = min.(max.(Float64.(curvature), 0.0), cap)

    1.0 .+ 4.0 .* sqrt.(adjusted ./ scale)
end

function alkane_variance_peak_adaptive_grid_count(scan_count::Integer)
    clamp(2 * Int(scan_count) + 5, 12, 45)
end

function alkane_variance_peak_density_quantile_grid(grid, density, gridcount::Integer)
    length(grid) == length(density) || throw(DimensionMismatch(
        "density grid and density values must have the same length"))
    length(grid) ≥ 2 || return Float64.(grid)
    cumulative = zeros(Float64, length(grid))
    for index in 2:length(grid)
        width = Float64(grid[index] - grid[index - 1])
        width > 0 || continue
        localdensity = 0.5 * (
            max(Float64(density[index - 1]), 0.0) +
            max(Float64(density[index]), 0.0)
        )
        cumulative[index] = cumulative[index - 1] + width * localdensity
    end
    total = last(cumulative)
    total > 0 || return collect(range(first(grid), last(grid); length=gridcount))

    targets = collect(range(0.0, total; length=gridcount))
    [
        alkane_variance_linear_interpolate(cumulative, grid, target)
        for target in targets
    ]
end

function alkane_variance_linear_interpolate(x, y, target::Real)
    length(x) == length(y) || throw(DimensionMismatch(
        "interpolation x and y vectors must have the same length"))
    value = Float64(target)
    value ≤ first(x) && return Float64(first(y))
    value ≥ last(x) && return Float64(last(y))

    right = searchsortedfirst(x, value)
    x[right] == value && return Float64(y[right])
    left = right - 1
    fraction = (value - x[left]) / (x[right] - x[left])

    (1 - fraction) * Float64(y[left]) + fraction * Float64(y[right])
end

function alkane_variance_peak_unique_grid(values)
    sorted = sort(Float64.(values))
    isempty(sorted) && return sorted
    tolerance = sqrt(eps(Float64)) * max(abs(first(sorted)), abs(last(sorted)), 1.0)
    grid = Float64[first(sorted)]
    for value in sorted[2:end]
        if value - last(grid) > tolerance
            push!(grid, value)
        end
    end

    grid
end

function alkane_variance_peak_adaptive_penalized_coefficients_with_linear_baseline(
    peakinput,
    adjustedretentions::AbstractMatrix{<:Real},
    fitrows,
    fitobservations,
    centers::AbstractVector{<:Real},
    smoothnessfactor::Real=ALKANE_VARIANCE_PEAK_SMOOTHNESS_FACTOR,
)
    length(centers) ≥ 3 || throw(ArgumentError(
        "peak envelope fitting requires at least three envelope centers"))
    length(fitobservations) ≥ 3 || throw(ArgumentError(
        "peak envelope fitting requires at least three fit observations"))

    envelope_design = alkane_variance_peak_kernel_matrix(
        [observation.retention for observation in fitobservations],
        centers,
    )
    envelope_design .*= reshape(
        [observation.spectrumweight for observation in fitobservations],
        :,
        1,
    )

    roughnessgrid = alkane_variance_peak_kernel_roughness_grid(centers)
    roughbasis = alkane_variance_peak_kernel_matrix(roughnessgrid, centers)
    roughness = alkane_variance_peak_spacing_aware_curvature_matrix(
        roughnessgrid,
    ) * roughbasis
    λ = alkane_variance_peak_scaled_smoothness_weight(
        envelope_design,
        roughness,
        smoothnessfactor,
    )

    design, y, envelope_column_count = alkane_variance_peak_raw_linear_baseline_design(
        peakinput,
        adjustedretentions,
        fitrows,
        fitobservations,
        centers,
    )
    roughness_with_baseline = hcat(
        roughness,
        zeros(Float64, size(roughness, 1), size(design, 2) - size(roughness, 2)),
    )
    coefficients = alkane_variance_peak_partly_nonnegative_penalized_solve(
        design,
        y,
        roughness_with_baseline,
        λ,
        envelope_column_count,
    )

    coefficients[1:envelope_column_count]
end

function alkane_variance_peak_raw_linear_baseline_design(
    peakinput,
    adjustedretentions::AbstractMatrix{<:Real},
    fitrows,
    fitobservations,
    centers::AbstractVector{<:Real},
)
    envelope_column_count = length(centers)
    baseline_column_count = 2 * length(fitrows)
    data_row_count = length(fitobservations)
    prior_row_count = 2 * length(fitrows)
    design = zeros(
        Float64,
        data_row_count + prior_row_count,
        envelope_column_count + baseline_column_count,
    )
    y = zeros(Float64, size(design, 1))
    fitrow_position = Dict(Int(row) => index for (index, row) in pairs(Int.(fitrows)))
    retention_points = [observation.retention for observation in fitobservations]
    envelope_design = alkane_variance_peak_kernel_matrix(retention_points, centers)

    for (rowindex, observation) in pairs(fitobservations)
        ionindex = Int(observation.ionindex)
        scanindex = Int(observation.scanindex)
        position = fitrow_position[ionindex]
        design[rowindex, 1:envelope_column_count] .=
            Float64(observation.spectrumweight) .* envelope_design[rowindex, :]
        baseline_col = envelope_column_count + 2 * (position - 1) + 1
        x = Float64(peakinput.normalizedretentions[ionindex, scanindex])
        design[rowindex, baseline_col] = 1.0
        design[rowindex, baseline_col + 1] = x
        y[rowindex] = Float64(observation.intensity)
    end

    priorweight = 1.0
    prior_scale = sqrt(priorweight)
    rowindex = data_row_count
    for (position, ionindex) in pairs(Int.(fitrows))
        intercept, slope = alkane_variance_peak_arpls_linear_baseline(
            peakinput,
            ionindex,
        )
        baseline_col = envelope_column_count + 2 * (position - 1) + 1

        rowindex += 1
        design[rowindex, baseline_col] = prior_scale
        y[rowindex] = prior_scale * intercept

        rowindex += 1
        design[rowindex, baseline_col + 1] = prior_scale
        y[rowindex] = prior_scale * slope
    end

    design, y, envelope_column_count
end

function alkane_variance_peak_kernel_values(centers, coefficients, grid)
    design = alkane_variance_peak_kernel_matrix(grid, centers)
    max.(0.0, design * Float64.(coefficients))
end

function alkane_variance_peak_kernel_matrix(points, centers)
    center_values = Float64.(centers)
    widths = alkane_variance_peak_kernel_widths(center_values)
    matrix = Matrix{Float64}(undef, length(points), length(center_values))
    for (row, point) in pairs(points)
        x = Float64(point)
        for column in eachindex(center_values)
            z = (x - center_values[column]) / widths[column]
            matrix[row, column] = exp(-0.5 * z^2)
        end
    end

    matrix
end

function alkane_variance_peak_kernel_widths(centers)
    length(centers) == 1 && return [1.0]
    spacings = diff(centers)
    finite_spacings = Float64[
        spacing for spacing in spacings
        if isfinite(spacing) && spacing > 0
    ]
    fallback = isempty(finite_spacings) ? 1.0 : median(finite_spacings)
    widths = similar(Float64.(centers))
    for index in eachindex(centers)
        left = index == firstindex(centers) ? fallback : centers[index] - centers[index - 1]
        right = index == lastindex(centers) ? fallback : centers[index + 1] - centers[index]
        localspacing = max(left, right, fallback)
        widths[index] = max(1.25 * localspacing, 0.5 * fallback, sqrt(eps(Float64)))
    end

    widths
end

function alkane_variance_peak_kernel_roughness_grid(centers)
    count = max(4 * length(centers), 60)
    collect(range(first(centers), last(centers); length=count))
end

function alkane_variance_peak_spacing_aware_curvature_matrix(grid)
    rows = max(length(grid) - 2, 0)
    matrix = zeros(Float64, rows, length(grid))
    for row in 1:rows
        index = row + 1
        hleft = Float64(grid[index] - grid[index - 1])
        hright = Float64(grid[index + 1] - grid[index])
        hleft > 0 && hright > 0 || continue
        weight = sqrt(2 / (hleft + hright))
        matrix[row, index - 1] = weight / hleft
        matrix[row, index] = -weight * (1 / hleft + 1 / hright)
        matrix[row, index + 1] = weight / hright
    end

    matrix
end

function alkane_variance_peak_scaled_smoothness_weight(
    design,
    roughness,
    smoothnessfactor::Real=ALKANE_VARIANCE_PEAK_SMOOTHNESS_FACTOR,
)
    isempty(roughness) && return 0.0
    isfinite(smoothnessfactor) && smoothnessfactor ≥ 0 || throw(ArgumentError(
        "smoothness factor must be finite and nonnegative"))
    datascale = sum(abs2, design) / max(size(design, 2), 1)
    roughnessscale = sum(abs2, roughness) / max(size(roughness, 1), 1)
    roughnessscale > 0 || return 0.0

    Float64(smoothnessfactor) * datascale / roughnessscale
end

function alkane_variance_peak_partly_nonnegative_penalized_solve(
    design,
    y,
    roughness,
    λ::Real,
    nonnegativecount::Integer,
)
    nonnegativecount ≥ 0 || throw(ArgumentError(
        "nonnegative coefficient count must be nonnegative"))
    nonnegativecount ≤ size(design, 2) || throw(ArgumentError(
        "nonnegative coefficient count cannot exceed coefficient count"))
    active = trues(nonnegativecount)
    values = zeros(Float64, size(design, 2))
    freecolumns = collect((nonnegativecount + 1):size(design, 2))
    tolerance = sqrt(eps(Float64))

    for _ in 1:max(nonnegativecount, 1)
        columns = vcat(findall(active), freecolumns)
        isempty(columns) && return values
        reduced_design = design[:, columns]
        reduced_roughness = roughness[:, columns]
        normal_matrix =
            reduced_design' * reduced_design +
            Float64(λ) * (reduced_roughness' * reduced_roughness)
        rhs = reduced_design' * y
        ridge = sqrt(eps(Float64)) * max(1.0, maximum(abs, normal_matrix))
        normal_matrix[diagind(normal_matrix)] .+= ridge
        solution = normal_matrix \ rhs
        values .= 0.0
        values[columns] .= solution

        negative = Int[
            column for (position, column) in pairs(columns)
            if column ≤ nonnegativecount && solution[position] < -tolerance
        ]
        isempty(negative) && return values
        active[negative] .= false
    end

    values[1:nonnegativecount] .= max.(0.0, values[1:nonnegativecount])
    values
end

function alkane_variance_peak_fit_linear_baselines(peakinput, normalizedfitted)
    size(normalizedfitted) == size(peakinput.normalizedobservedraw) ||
        throw(DimensionMismatch(
            "fitted peak signal and raw observed matrices must have the same size"))

    fittedbaseline = Matrix{Float64}(undef, size(normalizedfitted))
    for ionindex in axes(normalizedfitted, 1)
        target = peakinput.normalizedobservedraw[ionindex, :] .-
            normalizedfitted[ionindex, :]
        prior = alkane_variance_peak_arpls_linear_baseline(peakinput, ionindex)
        intercept, slope = alkane_variance_linear_baseline_coefficients(
            peakinput.normalizedretentions[ionindex, :],
            target;
            prior=prior,
            priorweight=1.0,
        )
        for scanindex in axes(normalizedfitted, 2)
            x = Float64(peakinput.normalizedretentions[ionindex, scanindex])
            fittedbaseline[ionindex, scanindex] = intercept + slope * x
        end
    end

    fittedbaseline
end

function alkane_variance_peak_arpls_linear_baseline(peakinput, ionindex::Integer)
    alkane_variance_linear_baseline_coefficients(
        peakinput.normalizedretentions[ionindex, :],
        peakinput.normalizedbaseline[ionindex, :],
    )
end

function alkane_variance_linear_baseline_coefficients(
    xvalues,
    yvalues;
    prior=nothing,
    priorweight::Real=0.0,
)
    rows = Tuple{Float64, Float64}[]
    for (x, y) in zip(xvalues, yvalues)
        xf = Float64(x)
        yf = Float64(y)
        isfinite(xf) && isfinite(yf) || continue
        push!(rows, (xf, yf))
    end

    priorweight = max(Float64(priorweight), 0.0)
    useprior = !isnothing(prior) && priorweight > 0
    rowcount = length(rows) + (useprior ? 2 : 0)
    if rowcount == 0
        return 0.0, 0.0
    end

    design = Matrix{Float64}(undef, rowcount, 2)
    y = Vector{Float64}(undef, rowcount)
    rowindex = 0
    for (x, value) in rows
        rowindex += 1
        design[rowindex, 1] = 1.0
        design[rowindex, 2] = x
        y[rowindex] = value
    end
    if useprior
        scale = sqrt(priorweight)
        rowindex += 1
        design[rowindex, 1] = scale
        design[rowindex, 2] = 0.0
        y[rowindex] = scale * Float64(prior[1])

        rowindex += 1
        design[rowindex, 1] = 0.0
        design[rowindex, 2] = scale
        y[rowindex] = scale * Float64(prior[2])
    end

    normal_matrix = design' * design
    rhs = design' * y
    ridge = sqrt(eps(Float64)) * max(1.0, maximum(abs, normal_matrix))
    normal_matrix[diagind(normal_matrix)] .+= ridge
    coefficients = normal_matrix \ rhs

    Float64(coefficients[1]), Float64(coefficients[2])
end

function alkane_variance_peak_observation_profile(fitobservations)
    retentions = Float64[]
    intensities = Float64[]
    scanindices = Int[]
    for observation in fitobservations
        retention = Float64(observation.retention)
        intensity = Float64(observation.intensity)
        spectrumweight = Float64(observation.spectrumweight)
        isfinite(retention) && isfinite(intensity) && isfinite(spectrumweight) ||
            continue
        spectrumweight > 0 || continue
        push!(retentions, retention)
        push!(intensities, intensity / spectrumweight)
        push!(scanindices, Int(observation.scanindex))
    end
    length(retentions) ≥ 3 || throw(ArgumentError(
        "peak envelope fitting requires at least three profile points"))

    order = sortperm(retentions)
    retentions[order], max.(0.0, intensities[order]), scanindices[order]
end

function alkane_variance_peak_local_quadratic_envelope(
    grid::AbstractVector{<:Real},
    retentions::AbstractVector{<:Real},
    intensities::AbstractVector{<:Real},
    scanindices::AbstractVector{<:Integer},
)
    length(retentions) == length(intensities) == length(scanindices) ||
        throw(DimensionMismatch(
            "peak profile retentions, intensities, and scanindices must have the same length"))
    length(retentions) ≥ 3 || throw(ArgumentError(
        "peak envelope fitting requires at least three profile points"))

    bandwidth = alkane_variance_peak_local_quadratic_bandwidth(retentions, scanindices)
    values = [
        max(0.0, alkane_variance_peak_local_quadratic_value(
            Float64(point),
            retentions,
            intensities,
            bandwidth,
        ))
        for point in grid
    ]
    values
end

function alkane_variance_peak_local_quadratic_bandwidth(retentions, scanindices)
    scanretentions = Dict{Int, Vector{Float64}}()
    for (retention, scanindex) in zip(retentions, scanindices)
        push!(get!(scanretentions, Int(scanindex), Float64[]), Float64(retention))
    end
    centers = sort!([
        mean(values) for values in values(scanretentions)
        if !isempty(values)
    ])
    if length(centers) ≥ 2
        spacings = [abs(value) for value in diff(centers) if isfinite(value) && value != 0]
        if !isempty(spacings)
            peakwidth = last(centers) - first(centers)
            scan_count = length(centers)
            if isfinite(peakwidth) && peakwidth > 0 && scan_count > 1
                width_scaled = 0.25 * peakwidth / sqrt(scan_count - 1)
                return max(width_scaled, 0.25 * median(spacings), sqrt(eps(Float64)))
            end

            return max(0.6 * median(spacings), sqrt(eps(Float64)))
        end
    end

    extent = maximum(retentions) - minimum(retentions)
    max(extent / 12, sqrt(eps(Float64)))
end

function alkane_variance_peak_local_quadratic_value(
    target::Float64,
    retentions,
    intensities,
    bandwidth::Float64,
)
    weighted_x0 = 0.0
    weighted_x1 = 0.0
    weighted_x2 = 0.0
    weighted_x3 = 0.0
    weighted_x4 = 0.0
    weighted_y0 = 0.0
    weighted_y1 = 0.0
    weighted_y2 = 0.0

    for (retention, intensity) in zip(retentions, intensities)
        x = (Float64(retention) - target) / bandwidth
        abs(x) ≤ 3.0 || continue
        weight = exp(-0.5 * x^2)
        y = Float64(intensity)
        weighted_x0 += weight
        weighted_x1 += weight * x
        weighted_x2 += weight * x^2
        weighted_x3 += weight * x^3
        weighted_x4 += weight * x^4
        weighted_y0 += weight * y
        weighted_y1 += weight * x * y
        weighted_y2 += weight * x^2 * y
    end

    weighted_x0 > 0 || return 0.0
    normal_matrix = [
        weighted_x0 weighted_x1 weighted_x2
        weighted_x1 weighted_x2 weighted_x3
        weighted_x2 weighted_x3 weighted_x4
    ]
    rhs = [weighted_y0, weighted_y1, weighted_y2]
    coefs = try
        normal_matrix \ rhs
    catch
        return weighted_y0 / weighted_x0
    end
    coefs[1]
end

function alkane_variance_peak_envelope_dense_grid(left::Real, right::Real, scan_count::Integer)
    collect(range(Float64(left), Float64(right); length=max(241, 16 * scan_count)))
end

function alkane_variance_peak_fit_observations(
    peakinput,
    fitrows,
    normalizedretentions,
    scanpositions=axes(peakinput.normalizedobserved, 2);
    minobservations::Integer=3,
)
    alkane_variance_peak_fit_observations_from_response(
        peakinput,
        fitrows,
        normalizedretentions,
        alkane_variance_peak_fit_response(peakinput),
        scanpositions;
        minobservations=minobservations,
    )
end

function alkane_variance_peak_fit_response(peakinput)
    peakinput.normalizedobservedraw
end

function alkane_variance_peak_signal_fit_response(peakinput)
    peakinput.normalizedobserved
end

function alkane_variance_peak_fit_observations_from_response(
    peakinput,
    fitrows,
    normalizedretentions,
    response,
    scanpositions=axes(response, 2);
    minobservations::Integer=3,
)
    size(response) == size(normalizedretentions) || throw(DimensionMismatch(
        "peak fit response and normalized retention matrices must have the same size"))
    observations = NamedTuple[]
    for ionindex in fitrows
        spectrumweight = Float64(peakinput.spectrumweights[ionindex])
        isfinite(spectrumweight) && spectrumweight > 0 || continue
        for scanindex in scanpositions
            retention = Float64(normalizedretentions[ionindex, scanindex])
            intensity = Float64(response[ionindex, scanindex])
            isfinite(retention) && isfinite(intensity) || continue
            push!(observations, (
                ionindex=ionindex,
                scanindex=scanindex,
                retention=retention,
                intensity=intensity,
                spectrumweight=spectrumweight,
            ))
        end
    end
    length(observations) ≥ minobservations || throw(ArgumentError(
        "peak envelope fitting requires at least $minobservations finite " *
        "fit-ion observation(s)"))

    observations
end

function alkane_variance_peak_envelope_predict(
    peakinput,
    normalizedretentions,
    grid,
    envelopevalues,
)
    normalizedfitted = Matrix{Float64}(undef, size(peakinput.normalizedobserved))
    for ionindex in axes(normalizedfitted, 1)
        spectrumweight = Float64(peakinput.spectrumweights[ionindex])
        for scanindex in axes(normalizedfitted, 2)
            retention = Float64(normalizedretentions[ionindex, scanindex])
            if isfinite(retention) && isfinite(spectrumweight)
                normalizedfitted[ionindex, scanindex] =
                    spectrumweight * alkane_variance_envelope_interpolate(
                        grid,
                        envelopevalues,
                        retention,
                    )
            else
                normalizedfitted[ionindex, scanindex] = NaN
            end
        end
    end

    normalizedfitted
end

function alkane_variance_envelope_interpolate(
    grid::AbstractVector{<:Real},
    values::AbstractVector{<:Real},
    retention::Real,
)
    length(grid) == length(values) || throw(DimensionMismatch(
        "envelope grid and values must have the same length"))
    value = Float64(retention)
    value ≤ first(grid) && return Float64(first(values))
    value ≥ last(grid) && return Float64(last(values))

    right = searchsortedfirst(grid, value)
    grid[right] == value && return Float64(values[right])
    left = right - 1
    fraction = (value - grid[left]) / (grid[right] - grid[left])

    max(0.0, (1 - fraction) * Float64(values[left]) +
        fraction * Float64(values[right]))
end

function alkane_variance_rmse(values)
    finite = Float64[value for value in vec(values) if isfinite(value)]
    isempty(finite) && return NaN
    sqrt(mean(abs2, finite))
end

function alkane_variance_finite_count(values)
    count(isfinite, vec(values))
end
