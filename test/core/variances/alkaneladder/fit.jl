using Test
using Random
using Statistics
using Unitful
using JuChrom

function alkanevarianceentrypointinputs()
    intensities = reshape([10.0, 20.0], 2, 1)
    msm = MassScanMatrix([1.0, 2.0], [57.0], intensities)
    variances = ones(2, 1)
    result = AlkaneSeriesResult(
        false,
        :missing_standard,
        nothing,
        variances,
        nothing,
        nothing,
        nothing,
        nothing,
        nothing,
        nothing,
        nothing,
        nothing,
        JuChrom.alkane_series_datainfo(msm, msm, variances),
        retentionunit(msm),
    )

    msm, result
end

# Residual records of `peakcount` synthetic single-ion peaks (41 scans each) whose noise
# variance is b * I from `knee` upward and b * I * (I / knee) below, so that low intensities
# have less variance than in proportion to the intensity. `rho` is the lag-1 correlation of the
# noise: reaching only the next scan (moving average of two innovations) or, with `ar=true`,
# an AR(1) correlation that also reaches further scans.
function alkanevariancesyntheticresiduals(
    rng;
    peakcount=10_000,
    b=8.0,
    knee=24.0,
    rho=0.0,
    ar=false,
    baseline=0.5,
)
    theta = iszero(rho) || ar ? 0.0 : (1 - sqrt(1 - 4rho^2)) / (2rho)
    profile = exp.(-0.5 .* abs2.(((1:41) .- 21) ./ 3))
    derivative = -(((1:41) .- 21) ./ 9) .* profile
    heights = exp.(range(log(100.0), log(100_000.0); length=peakcount))
    records = NamedTuple[]
    for (peak, height) in pairs(heights)
        z = randn(rng)
        previous = randn(rng)
        for scan in 1:41
            if ar
                scan > 1 && (z = rho * z + sqrt(1 - rho^2) * randn(rng))
            else
                innovation = randn(rng)
                z = (innovation + theta * previous) / sqrt(1 + theta^2)
                previous = innovation
            end
            level = baseline + height * profile[scan]
            variance = b * level * min(level / knee, 1.0)
            push!(records, (
                runindex=1,
                ladderstep=8,
                ionposition=peak,
                mzindex=1,
                mzvalue=100.0,
                scanindex=scan,
                retention=Float64(scan),
                isfition=true,
                fittedintensity=level,
                residual=sqrt(variance) * z,
                fittedsignalslope2=abs2(height * derivative[scan]),
            ))
        end
    end

    records
end

# Poisson-distributed count with mean λ (Knuth's method; small λ only).
function alkanevariancepoisson(rng, λ)
    limit = exp(-λ)
    k = 0
    p = rand(rng)
    while p > limit
        k += 1
        p *= rand(rng)
    end
    k
end

# Readings of a flat baseline at a few reading steps (one count): counts with mean 1.8 plus
# rare excursions of `pulse` counts (probability 0.02), so that the median absolute deviation
# sees only the core while the variance is 1.8 + 0.02 · 0.98 · pulse² (≈ 6.2 for 15).
function alkanevarianceskewedmsm(rng; scans=6000, ions=2, pulse=15.0)
    counts = [alkanevariancepoisson(rng, 1.8) + (rand(rng) < 0.02 ? pulse : 0.0)
        for _ in 1:scans, _ in 1:ions]
    MassScanMatrix(collect(1.0:scans), u"s", collect(100.0:(99.0 + ions)), nothing,
        Float64.(counts), nothing)
end

# Used level classes of a fit with at least `mincount` differences at every spacing.
alkanevariancewellfilled(fit, mincount) =
    [class for class in fit.variancefit.levelcurves.classes if class.used && class.count ≥ mincount]

# Intensities whose readings of every ion lie on a grid of `step`.
alkanevariancestepmsm(step; largest=4step) = MassScanMatrix(
    [1.0, 2.0, 3.0],
    u"s",
    [100.0, 101.0],
    nothing,
    [step 2step; 2step 3step; largest step],
    nothing,
)

function alkanevariancemassspectruminputs(; baseline=false)
    retentions = collect(1.0:41.0)
    mzs = [100.0, 101.0, 102.0, 103.0]
    truepeakretention = 21.25
    profile = exp.(-0.5 .* abs2.((retentions .- truepeakretention) ./ 1.0))
    heights = [100.0, 60.0, 30.0, -20.0]
    signal_intensities = profile * heights'
    signal = MassScanMatrix(retentions, u"s", mzs, nothing, signal_intensities, nothing)
    variances = ones(size(signal_intensities))
    abundance = profile .* sum(heights[1:3])
    window = AlkaneAbundanceWindow(
        8,
        18,
        21,
        24,
        abundance[18],
        abundance[21],
        abundance[24],
        0.0,
        :boundary,
        :boundary,
    )
    abundanceinfo = AlkaneAbundanceInfo(
        Dict(8 => abundance),
        Dict(8 => ones(length(retentions))),
        Dict(8 => [window]),
        NamedTuple(),
    )
    candidate = (
        ladderstep=8,
        scanindex=21,
        window=(leftindex=18, rightindex=24),
    )
    mzkwargs = (
        retentionref=:middle,
        scaninterval=1e-9,
        mzcount=length(mzs),
        order=:ascending,
        dwellref=:middle,
        dwell=:homogeneous,
    )
    settings = JuChrom.AlkaneLadderApexSettings(
        defaultalkanestandard(),
        2,
        1.0,
        1e-9,
        mzkwargs,
        :ascending,
        (),
        [100.0, 101.0, 102.0],
        0.1,
        3,
        3.0,
        0.25,
        3.0,
        6,
        3,
        3,
        1.25,
        3,
        14,
        5,
        8,
    )
    apex = alkaneladderapex(
        signal,
        variances,
        abundanceinfo,
        candidate,
        settings,
    )

    raw = signal
    baselineinfo = nothing
    if baseline
        baseline_intensities = fill(10.0, size(signal_intensities))
        baselines = MassScanMatrix(retentions, u"s", mzs, nothing, baseline_intensities, nothing)
        raw = MassScanMatrix(
            retentions,
            u"s",
            mzs,
            nothing,
            signal_intensities .+ baseline_intensities,
            nothing,
        )
        signal = subtractbaseline(raw, baselines)
        baselineinfo = JuChrom.AlkaneBaselineInfo(
            baselines,
            :test,
            1.0,
            true,
            10.0,
            0.5,
            1.0,
            0.2,
        )
    end

    apexinfo = JuChrom.AlkaneLadderApexInfo(
        :success,
        :success,
        [apex],
        Dict(apex.ladderstep => apex),
        settings,
        JuChrom.alkane_ladder_no_scan_order_info(:test),
        [apex.calibration_excluded],
        [apex.good_for_calibration],
        [apex.apex_fit_quality_score],
        [apex.apex_fit_quality_zscore],
    )
    additionsettings = JuChrom.AlkaneLadderAdditionSettings(
        5.0,
        0.15,
        0.05,
        100,
        false,
        0.85,
        0.03,
        6,
        5.0,
        0.2,
        0.9,
        0.03,
        3,
        0.1,
        1.0,
        2,
        1.0,
        1e-9,
        JuChrom.DEFAULT_ALKANE_APEX_EXCLUDED_MZVALUES,
        [100.0, 101.0, 102.0],
        0.1,
        3,
        mzkwargs,
        3.0,
        0.25,
        3.0,
        6,
        [8],
    )
    additioninfo = JuChrom.AlkaneLadderAdditionInfo(
        :empty,
        JuChrom.AlkaneLadderAddition[],
        JuChrom.AlkaneLadderAddition[],
        JuChrom.AlkaneLadderAddition[],
        JuChrom.AlkaneLadderAddition[],
        JuChrom.AlkaneLadderAdditionDiagnostics(
            JuChrom.AlkaneLadderAdditionDiagnostic[],
            JuChrom.AlkaneLadderAdditionDiagnostic[],
            JuChrom.AlkaneLadderAdditionDiagnostic[],
        ),
        additionsettings,
    )

    result = AlkaneSeriesResult(
        false,
        :missing_standard,
        nothing,
        variances,
        nothing,
        baselineinfo,
        nothing,
        abundanceinfo,
        nothing,
        nothing,
        apexinfo,
        additioninfo,
        JuChrom.alkane_series_datainfo(raw, signal, variances),
        retentionunit(signal),
    )

    raw, signal, result
end

struct AlkaneVarianceTestApex <: JuChrom.AbstractAlkaneLadderApex
    ladderstep::Int
    fit
    success::Bool
    apexscanindex::Float64
    apexretention::Float64
    mass_spectrum_cosine::Float64
    required_cosine::Float64
    good_for_calibration::Bool
end

function AlkaneVarianceTestApex(
    ladderstep::Integer,
    fit;
    success::Bool=true,
    good_for_calibration::Bool=true,
)
    AlkaneVarianceTestApex(
        Int(ladderstep),
        fit,
        success,
        21.0,
        21.0,
        1.0,
        0.0,
        good_for_calibration,
    )
end

@testset "low-level noise from the peak-free baseline" begin
    rng = Random.MersenneTwister(20261230)
    b = 8.0
    # Gaussian noise of variance b · 100 at a level of 100: g = 1, no correlation.
    gaussian = 100.0 .+ sqrt(800.0) .* randn(rng, 6000, 1)
    msm = MassScanMatrix(collect(1.0:6000), u"s", [100.0], nothing, gaussian, nothing)
    classes = JuChrom.alkane_variance_baseline_noise(msm, b, 1.0)
    main = classes[argmax([class.count for class in classes])]
    @test main.lower ≤ 100 < main.upper
    @test main.centre == 2.0^((floor(Int, 2log2(100)) + 0.5) / 2)
    @test isapprox(main.noisefactor, 1.0; rtol=0.1)
    @test abs(main.rho) ≤ 0.05
    @test sum(class.count for class in classes) ≤ 6000 - 60
    # A peak takes its readings and those within 30 scans of it out; the rest is unchanged.
    peaked = copy(gaussian)
    peaked[3001:3020, 1] .+= 5000 .* exp.(-0.5 .* abs2.(((1:20) .- 10.5) ./ 3))
    peakclasses = JuChrom.alkane_variance_baseline_noise(
        MassScanMatrix(collect(1.0:6000), u"s", [100.0], nothing, peaked, nothing), b, 1.0)
    @test sum(class.count for class in peakclasses) ≤ sum(class.count for class in classes) - 65
    peakmain = peakclasses[argmax([class.count for class in peakclasses])]
    @test isapprox(peakmain.noisefactor, main.noisefactor; rtol=0.05)
    # Skewed counts at about 2.1 reading steps: the plain variance (≈ 6.2) is recovered, far
    # above what the median absolute deviation gives.
    skewed = alkanevarianceskewedmsm(rng; ions=3)
    lowclasses = JuChrom.alkane_variance_baseline_noise(skewed, b, 1.0)
    level = mean(rawintensities(skewed))
    lowmain = lowclasses[argmax([class.count for class in lowclasses])]
    @test isapprox(lowmain.noisefactor * b * level, 6.2; rtol=0.2)
    deviations = vec(rawintensities(skewed)) .- level
    @test lowmain.noisefactor * b * level > 1.8JuChrom.alkane_variance_mad_variance(deviations)
    # Too few readings leave no class.
    @test isempty(JuChrom.alkane_variance_baseline_noise(msm, b, 1.0; minrecords=10_000))

    # Merging into the level curves: from the lowest class up while the baseline lies more
    # than 20 % above the curve, then the curve.
    centres = [2.0^((k + 0.5) / 2) for k in 0:4]
    baseline = [(lower=centres[k] / 2^0.25, upper=centres[k] * 2^0.25, centre=centres[k],
        count=2000, noisefactor=g, rho=-0.02) for (k, g) in enumerate((0.3, 0.3, 0.35, 0.52, 0.9))]
    curves = (status=:ok, levels=centres[2:5], noisefactor=[0.05, 0.1, 0.5, 0.6],
        rho=[0.0, 0.0, 0.1, 0.1], check=1.0)
    merged = JuChrom.alkane_variance_low_level_curves(curves, baseline, 100.0)
    @test merged.levels == centres
    @test merged.noisefactor == [0.3, 0.3, 0.35, 0.5, 0.6]
    @test merged.rho == [-0.02, -0.02, -0.02, 0.1, 0.1]
    @test merged.lowlevel.replaced == 3
    @test merged.lowlevel.upto == baseline[3].upper
    @test merged.lowlevel.classes === baseline
    @test merged.check == 1.0
    # Not beyond the start of the proportional range.
    capped = JuChrom.alkane_variance_low_level_curves(curves, baseline, baseline[2].lower)
    @test capped.lowlevel.replaced == 1
    @test capped.levels == [centres[1]; centres[2:5]]
    # ... and its variance at most that of the class above it.
    @test capped.noisefactor ≈ [0.05centres[2] / centres[1], 0.05, 0.1, 0.5, 0.6]
    # A class inflated by a few gross excursions is limited by the class above it, also
    # among the replaced classes.
    inflated = [merge(class, (noisefactor=g,))
        for (class, g) in zip(baseline, (40.0, 0.6, 0.35, 0.52, 0.9))]
    limited = JuChrom.alkane_variance_low_level_curves(curves, inflated, 100.0)
    @test limited.lowlevel.replaced == 3
    @test limited.noisefactor ≈
        [0.35centres[3] / centres[1], 0.35centres[3] / centres[2], 0.35, 0.5, 0.6]
    @test issorted(limited.noisefactor .* limited.levels)
    # Nothing to replace: agreement at the lowest class, no baseline, or no usable curve.
    agreeing = [merge(baseline[2], (noisefactor=0.055,))]
    for unchanged in (
        JuChrom.alkane_variance_low_level_curves(curves, agreeing, 100.0),
        JuChrom.alkane_variance_low_level_curves(curves, NamedTuple[], 100.0),
        JuChrom.alkane_variance_low_level_curves(merge(curves, (status=:too_few_differences,)),
            baseline, 100.0),
    )
        @test unchanged.levels == curves.levels
        @test unchanged.noisefactor == curves.noisefactor
        @test unchanged.lowlevel.replaced == 0
        @test isnan(unchanged.lowlevel.upto)
    end
end

@testset "fitalkanevariancemodel entry point" begin
    raw, signal, result = alkanevariancemassspectruminputs(; baseline=true)
    prepared = JuChrom.alkane_variance_prepare_peak_inputs(
        merge(
            JuChrom.alkane_variance_validated_run(raw, result, Int[]),
            (settings=(fitioncount=3,),),
        ),
        7,
    )
    @test prepared.runindex == 7
    @test Set(keys(prepared.spectra)) == Set([8])
    @test isempty(prepared.failures)
    @test Set(keys(prepared.peakinputs)) == Set([8])
    @test isempty(prepared.peakinputfailures)
    @test Set(keys(prepared.peakfits)) == Set([8])
    @test isempty(prepared.peakfitfailures)
    @test prepared.peakqc.includedladdersteps == [8]
    @test only(prepared.peakqc.rows).runindex == 7
    @test !isempty(prepared.residualrecords)
    @test all(record -> record.runindex == 7, prepared.residualrecords)
    @test all(record -> record.ladderstep == 8, prepared.residualrecords)

    # The single noiseless test peak has too few residual differences for the proportional
    # range: the model fit fails with a clear reason, the peak fits are kept.
    fit = fitalkanevariancemodel(raw, result)
    @test fit isa AlkaneVarianceFit
    @test !fit.success
    @test fit.status === :failed
    @test isnothing(fit.model)
    @test :variance_model_fit_failed in fit.qc.reasons
    @test occursin("consecutive intensity doublings", fit.qc.error)
    @test fit.settings == (fitioncount=5,)

    # Model fit on synthetic peak residuals with known noise (variance b * I from 32 reading
    # steps upward, less below; uncorrelated).
    rng = Random.MersenneTwister(20261229)
    trueb, truestep = 8.0, 0.75
    syntheticrun = merge(prepared, (
        msm=alkanevariancestepmsm(truestep; largest=120_000.0),
        residualrecords=alkanevariancesyntheticresiduals(rng; b=trueb, knee=32truestep),
    ))
    modelfit = AlkaneVarianceFit(JuChrom.alkane_variance_fit_run_variance_model(syntheticrun))
    @test modelfit.success
    @test modelfit.status === :ok
    @test modelfit.model isa ProportionalIntensityVarianceModel
    modeldisplay = sprint(io -> show(io, MIME"text/plain"(), modelfit.model))
    @test occursin("ProportionalIntensityVarianceModel", modeldisplay)
    @test occursin("variance(I)", modeldisplay)
    @test occursin("noise factor g", modeldisplay)
    @test occursin("lag-1 correlation", modeldisplay)
    fitdisplay = sprint(io -> show(io, MIME"text/plain"(), modelfit))
    @test occursin("AlkaneVarianceFit", fitdisplay)
    @test occursin("success: true", fitdisplay)
    @test !occursin("status: ok", fitdisplay)
    @test occursin("model:", fitdisplay)
    @test occursin("range:", fitdisplay)
    @test occursin("proportional to intensity in [", fitdisplay)
    @test occursin("data:", fitdisplay)
    @test occursin("diagnostics:", fitdisplay)
    @test occursin("level curves:", fitdisplay)
    @test occursin("longer-link check U3/U2", fitdisplay)
    @test !occursin("residualrecords", fitdisplay)
    @test occursin("AlkaneVarianceFit(", sprint(show, modelfit))
    @test isapprox(modelfit.model.slope, trueb; rtol=0.03)
    @test modelfit.model.readingstep == truestep
    @test modelfit.model.intensity_min == 0.0
    @test modelfit.model.intensity_max ≈
        maximum(record.fittedintensity for record in modelfit.residualrecords)
    # Level curves. The synthetic peaks are narrow and the noise below the knee grows with I²,
    # so differences on the flanks mix levels there (see `alkane_variance_level_curves`); the
    # values are checked from twice the knee upward, where g = 1 and ρ = 0.
    curves = modelfit.variancefit.levelcurves
    @test curves.status === :ok == modelfit.qc.levelcurvestatus
    @test modelfit.model.levels == [class.centre for class in curves.classes if class.used]
    @test modelfit.qc.levelclasscount == length(modelfit.model.levels) ≥ 20
    @test all(class -> 100 ≤ class.count, filter(class -> class.used, curves.classes))
    @test all(class -> !class.used, filter(class -> class.count < 100, curves.classes))
    above = [class for class in alkanevariancewellfilled(modelfit, 3000)
        if class.lower ≥ 64truestep]
    @test length(above) ≥ 6
    @test all(class -> abs(class.noisefactor - 1) ≤ 0.1, above)
    @test all(class -> abs(class.rho) ≤ 0.08, above)
    @test all(class -> abs(class.check - 1) ≤ 0.15, above)
    @test minimum(class.noisefactor for class in curves.classes if class.used) < 0.5
    @test isfinite(modelfit.qc.longerlinkcheck)
    @test varpred(1000truestep, modelfit) ≈
        modelfit.model.slope * 1000truestep * JuChrom.variance_level_curve(
            modelfit.model.noisefactor, modelfit.model.levels, 1000.0)
    proportionalrange = modelfit.variancefit.proportionalrange
    @test 16truestep ≤ proportionalrange.lower ≤ 32truestep
    @test proportionalrange.upper > 10_000
    @test modelfit.qc.proportionalrange == (proportionalrange.lower, proportionalrange.upper)
    @test all(level -> proportionalrange.lower ≤ level < proportionalrange.upper,
        modelfit.variancefit.robustslope.bins.intensity)
    predicted_variances = varpred(raw, modelfit.model)
    @test predicted_variances isa VarianceMassScanMatrix
    @test parent(predicted_variances) === raw
    @test rawvariances(predicted_variances) ≈ varpred(rawintensities(raw), modelfit.model)
    @test rawvariances(varpred(raw, modelfit)) ≈ rawvariances(predicted_variances)
    @test varpred(8.0, modelfit) == varpred(8.0, modelfit.model)
    @test size(rawvariances(predicted_variances)) == size(rawintensities(raw))
    @test modelfit.qc.status === :ok
    @test modelfit.qc.accept
    @test modelfit.qc.peakrecordcount == length(modelfit.residualrecords)
    @test modelfit.variancefit.model === modelfit.model
    @test modelfit.variancefit.readingstep == modelfit.model.readingstep ==
        modelfit.qc.readingstep
    @test modelfit.variancefit.robustslope.slope ≈ modelfit.model.slope
    @test modelfit.qc.differencecount == modelfit.variancefit.robustslope.filteredrecordcount
    @test modelfit.qc.differencecount ≤ length(modelfit.variancefit.peakdifferences)
    @test !isempty(modelfit.variancefit.peakdifferences)
    @test all(record -> record.ladderstep == 8, modelfit.variancefit.peakdifferences)
    residualat = Dict((record.ionposition, record.scanindex) => record.residual
        for record in modelfit.residualrecords)
    @test all(record -> record.difference2 ≈
        residualat[(record.ionposition, record.scanindex + 1)] -
        2 * residualat[(record.ionposition, record.scanindex)] +
        residualat[(record.ionposition, record.scanindex - 1)],
        modelfit.variancefit.peakdifferences)
    @test isempty(modelfit.flatrecords)
    @test modelfit.flatqc.status === :unused

    # A correlation that reaches only the next scan is recovered in every level class. The
    # slope b comes from one-scan differences and is lowered by the correlation; the noise
    # factor makes up for it, so the variance b * g stays right. Tolerances are about three
    # standard errors.
    linkedfit = AlkaneVarianceFit(JuChrom.alkane_variance_fit_run_variance_model(merge(
        syntheticrun,
        (residualrecords=alkanevariancesyntheticresiduals(rng; b=trueb, knee=32truestep,
            rho=0.3),),
    )))
    @test linkedfit.success
    linkedclasses = [class for class in alkanevariancewellfilled(linkedfit, 3000)
        if class.lower ≥ 64truestep]
    @test length(linkedclasses) ≥ 6
    @test all(class -> isapprox(class.rho, 0.3; atol=0.08), linkedclasses)
    @test all(class -> isapprox(linkedfit.model.slope * class.noisefactor, trueb; rtol=0.1),
        linkedclasses)
    @test all(class -> abs(class.check - 1) ≤ 0.15, linkedclasses)
    @test isapprox(rhopred(1000truestep, linkedfit.model), 0.3; atol=0.08)
    # An AR(1) correlation also reaches two and more scans: the check rises above 1.
    arfit = AlkaneVarianceFit(JuChrom.alkane_variance_fit_run_variance_model(merge(
        syntheticrun,
        (residualrecords=alkanevariancesyntheticresiduals(rng; b=trueb, knee=32truestep,
            rho=0.3, ar=true),),
    )))
    @test arfit.success
    arclasses = [class for class in alkanevariancewellfilled(arfit, 3000)
        if class.lower ≥ 64truestep]
    @test length(arclasses) ≥ 6
    @test sum(class.count * class.check for class in arclasses) /
        sum(class.count for class in arclasses) > 1.04

    # The tiny matrix of the synthetic run has no peak-free baseline: no low-level classes.
    @test modelfit.qc.lowlevelclasses == 0
    @test isnan(modelfit.qc.lowlevelupto)
    @test !occursin("low levels:", fitdisplay)
    # With a skewed low-level baseline in the run the lowest classes come from it: the curve
    # from the residuals (variance b · I · I / knee below the knee) is far too low there.
    lowfit = AlkaneVarianceFit(JuChrom.alkane_variance_fit_run_variance_model(merge(
        syntheticrun, (msm=alkanevarianceskewedmsm(rng; pulse=40.0),))))
    @test lowfit.success
    @test lowfit.qc.lowlevelclasses ≥ 1
    @test lowfit.qc.lowlevelupto == lowfit.variancefit.levelcurves.lowlevel.upto
    @test occursin("low levels:", sprint(io -> show(io, MIME"text/plain"(), lowfit)))
    @test isapprox(varpred(2.6, lowfit.model), 1.8 + 0.02 * 0.98 * 40^2; rtol=0.25)
    @test varpred(2.6, lowfit.model) > 2varpred(2.6, modelfit.model)
    @test varpred(1000.0, lowfit.model) ≈ lowfit.model.slope * 1000 *
        JuChrom.variance_level_curve(lowfit.model.noisefactor, lowfit.model.levels, 1000.0)

    # Without any class of enough differences the curves stay flat (g = 1, ρ = 0).
    flatcurves = JuChrom.alkane_variance_level_curves(
        syntheticrun.residualrecords[1:200], trueb, truestep)
    @test flatcurves.status === :too_few_differences
    @test flatcurves.levels == [1.0] && flatcurves.noisefactor == [1.0] && flatcurves.rho == [0.0]
    @test isnan(flatcurves.check)
    @test !isempty(flatcurves.classes)

    # Without residual differences at low intensities the range cannot be found.
    flatfit = AlkaneVarianceFit(JuChrom.alkane_variance_fit_run_variance_model(merge(
        syntheticrun,
        (residualrecords=filter(record -> record.fittedintensity < 2truestep,
            syntheticrun.residualrecords),),
    )))
    @test !flatfit.success
    @test occursin("consecutive intensity doublings", flatfit.qc.error)

    @test isempty(fit.flatrecords)
    @test fit.flatqc.status === :unused
    @test fit.excludeladdersteps == Int[]
    @test fit.includedladdersteps == [8]
    @test rawintensities(fit.signal) ≈ rawintensities(signal)
    @test Set(keys(fit.spectra)) == Set([8])
    @test isempty(fit.failures)
    @test attrs(fit.spectra[8]).ladderstep == 8
    @test Set(keys(fit.peakinputs)) == Set([8])
    @test isempty(fit.peakinputfailures)
    peakinput = fit.peakinputs[8]
    @test peakinput.ladderstep == 8
    @test Set(propertynames(peakinput)) == Set([
        :ladderstep,
        :scanindices,
        :abundancewindow,
        :mzindices,
        :mzvalues,
        :spectrumintensities,
        :spectrumweights,
        :fitionmask,
        :fitionpositions,
        :observationretentions,
        :normalizedretentions,
        :retentioncenter,
        :retentionscale,
        :observed,
        :observedraw,
        :baseline,
        :normalizedobserved,
        :normalizedobservedraw,
        :normalizedbaseline,
        :intensityscale,
    ])
    @test peakinput.scanindices == collect(18:24)
    @test peakinput.abundancewindow === result.abundanceinfo.windows[8][1]
    @test peakinput.fitionpositions == [1, 2, 3]
    @test peakinput.fitionmask == trues(3)
    @test peakinput.spectrumweights ≈ [1.0, 0.6, 0.3]
    @test peakinput.observedraw ≈ peakinput.observed .+ peakinput.baseline
    @test maximum(abs, peakinput.normalizedobserved) ≤ 1.0 + eps(Float64)
    finite_retentions = Float64[
        value for value in vec(peakinput.observationretentions)
        if isfinite(value)
    ]
    retention_left, retention_right = extrema(finite_retentions)
    @test peakinput.retentioncenter ≈ (retention_left + retention_right) / 2
    @test peakinput.retentionscale ≈
        maximum(abs.(finite_retentions .- peakinput.retentioncenter))
    @test maximum(abs, peakinput.normalizedretentions) ≤ 1.0 + eps(Float64)
    @test !hasproperty(peakinput, :knots)
    @test Set(keys(fit.peakfits)) == Set([8])
    @test isempty(fit.peakfitfailures)
    peakfit = fit.peakfits[8]
    @test peakfit.ladderstep == 8
    @test Set(propertynames(peakfit)) == Set([
        :ladderstep,
        :envelopegrid,
        :envelopevalues,
        :envelopeknots,
        :envelopecoefficients,
        :envelopemethod,
        :smoothnessfactor,
        :baselinemodel,
        :normalizedbaseline,
        :baseline,
        :normalizedfitted,
        :normalizedfittedraw,
        :normalizedresiduals,
        :fitted,
        :fittedraw,
        :residuals,
        :rmse,
        :normalizedrmse,
        :fitrmse,
        :normalizedfitrmse,
        :normalizedfitrss,
        :observationcount,
        :fitobservationcount,
        :fitionpositions,
        :fitionpositions_initial,
        :excludedfitionpositions,
        :replacementfitionpositions,
    ])
    @test peakfit.baselinemodel === :linear
    @test size(peakfit.fitted) == size(peakinput.observed)
    @test size(peakfit.residuals) == size(peakinput.observed)
    @test size(peakfit.normalizedfitted) == size(peakinput.observed)
    @test size(peakfit.baseline) == size(peakinput.observedraw)
    @test size(peakfit.fittedraw) == size(peakinput.observedraw)
    @test all(isfinite, peakfit.fitted)
    @test all(isfinite, peakfit.baseline)
    @test all(isfinite, peakfit.fittedraw)
    @test all(≥(0), peakfit.normalizedfitted)
    @test peakfit.fitted ≈ peakfit.normalizedfitted .* peakinput.intensityscale
    @test peakfit.fittedraw ≈ peakfit.fitted .+ peakfit.baseline
    @test peakfit.residuals ≈ peakinput.observedraw .- peakfit.fittedraw
    @test maximum(abs, peakfit.baseline .- 10.0) < 3.0
    @test peakfit.fitobservationcount == count(peakinput.fitionmask) * length(peakinput.scanindices)
    @test peakfit.observationcount == length(peakinput.observed)
    @test all(isfinite, peakfit.envelopevalues)
    @test all(≥(0), peakfit.envelopevalues)
    @test peakfit.envelopemethod === :curvature_adaptive_penalized_kernel
    @test peakfit.smoothnessfactor == JuChrom.ALKANE_VARIANCE_PEAK_SMOOTHNESS_FACTOR
    @test first(peakfit.envelopeknots) ≈ first(peakfit.envelopegrid)
    @test last(peakfit.envelopeknots) ≈ last(peakfit.envelopegrid)
    @test length(peakfit.envelopegrid) > length(peakfit.envelopeknots)
    @test all(>(0), diff(peakfit.envelopeknots))
    @test isfinite(peakfit.rmse)
    @test isfinite(peakfit.fitrmse)
    @test isfinite(peakfit.normalizedfitrss)
    @test peakfit.fitionpositions_initial == [1, 2, 3]
    @test peakfit.fitionpositions == [1, 2, 3]
    @test peakfit.excludedfitionpositions == Int[]
    @test peakfit.replacementfitionpositions == Int[]
    @test fit.peakqc.status === :too_few_peaks_for_robust_qc
    @test fit.peakqc.includedladdersteps == [8]
    @test fit.peakqc.excludedladdersteps == Int[]
    @test all(row -> Set(propertynames(row)) == Set([
        :runindex,
        :ladderstep,
        :scan_count,
        :ion_count,
        :initial_fition_count,
        :final_fition_count,
        :replacement_count,
        :replacement_fraction,
        :rmse,
        :normalizedrmse,
        :fitrmse,
        :normalizedfitrmse,
        :robustz,
        :exclude,
        :reason,
        :reasons,
    ]), fit.peakqc.rows)
    @test isfinite(fit.peakqc.robustcenter)
    @test isfinite(fit.peakqc.robustscale)
    peakqcrow = only(fit.peakqc.rows)
    @test peakqcrow.ladderstep == 8
    @test !peakqcrow.exclude
    @test peakqcrow.reason === :none
    @test peakqcrow.initial_fition_count == 3
    @test peakqcrow.final_fition_count == 3
    @test peakqcrow.replacement_fraction == 0.0
    @test length(fit.residualrecords) == length(peakinput.observed)
    @test all(record -> Set(propertynames(record)) == Set([
        :runindex,
        :ladderstep,
        :ionposition,
        :mzindex,
        :mzvalue,
        :scanposition,
        :scanindex,
        :retention,
        :normalizedretention,
        :spectrumweight,
        :isfition,
        :isinitialfition,
        :fittedsignal,
        :observedsignal,
        :baseline,
        :fittedintensity,
        :observedintensity,
        :residual,
        :residual2,
        :normalizedfitted,
        :normalizedresidual,
        :fittedsignalslope,
        :fittedsignalslope2,
    ]), fit.residualrecords)
    @test all(record -> record.ladderstep == 8, fit.residualrecords)
    @test all(record -> record.isfition, fit.residualrecords)
    @test all(record -> record.isinitialfition, fit.residualrecords)
    @test all(record -> record.fittedintensity ≈
        record.fittedsignal + record.baseline, fit.residualrecords)
    @test all(record -> record.observedintensity ≈
        record.observedsignal + record.baseline, fit.residualrecords)
    @test all(record -> record.residual ≈
        record.observedintensity - record.fittedintensity, fit.residualrecords)
    @test all(record -> record.residual2 ≈ abs2(record.residual), fit.residualrecords)
    @test all(record -> isfinite(record.fittedsignalslope), fit.residualrecords)

    failedfit = AlkaneVarianceFit(JuChrom.alkane_variance_fit_run_variance_model(
        merge(prepared, (residualrecords=NamedTuple[],))))
    @test failedfit isa AlkaneVarianceFit
    @test !failedfit.success
    @test failedfit.status === :failed
    @test isnothing(failedfit.model)
    @test failedfit.qc.accept === false
    @test :variance_model_fit_failed in failedfit.qc.reasons
    @test_throws ArgumentError varpred(8.0, failedfit)
    @test occursin("model=nothing", sprint(show, failedfit))
    faileddisplay = sprint(io -> show(io, MIME"text/plain"(), failedfit))
    @test occursin("success: false", faileddisplay)
    @test occursin("status: failed", faileddisplay)
    @test occursin("reasons:", faileddisplay)

    excludedrows = [
        (
            exclude=true,
            ladderstep=step,
            reason=:high_fit_rmse,
            replacement_count=0,
        )
        for step in 1:12
    ]
    displayfit = AlkaneVarianceFit(
        true,
        :ok,
        modelfit.model,
        (
            keptpeakcount=2,
            excludedpeakcount=12,
            peakrecordcount=0,
            differencecount=0,
            readingstep=NaN,
            robustslope_cv=NaN,
            excludedfraction=12 / 14,
            reasons=(),
            error=nothing,
        ),
        nothing,
        nothing,
        nothing,
        Int[],
        Int[],
        NamedTuple(),
        Dict{Int, AbstractMassSpectrum}(),
        Dict{Int, String}(),
        Dict{Int, NamedTuple}(),
        Dict{Int, String}(),
        Dict{Int, NamedTuple}(),
        Dict{Int, String}(),
        (
            includedladdersteps=[13, 14],
            excludedladdersteps=collect(1:12),
            rows=excludedrows,
            status=:ok,
        ),
        NamedTuple[],
        NamedTuple[],
        (status=:unused, recordcount=0),
        nothing,
    )
    displaytext = sprint(io -> show(io, MIME"text/plain"(), displayfit))
    @test occursin("exclusions: C1, C2", displaytext)
    @test occursin("...", displaytext)
    @test occursin("C1:high_fit_rmse", displaytext)

    @test JuChrom.alkane_variance_summary_significant(:notnumeric) == "notnumeric"
    @test JuChrom.alkane_variance_summary_model_parameter(:notnumeric) == "notnumeric"
    @test JuChrom.alkane_variance_summary_steps(Int[]) == "none"
    @test JuChrom.alkane_variance_ladder_step_vector(nothing, "steps") == Int[]
    @test JuChrom.alkane_variance_ladder_step_vector(8, "steps") == [8]

    msm, emptyresult = alkanevarianceentrypointinputs()
    teststep = JuChrom.AlkaneLadderStep(
        8,
        21.0,
        21.0,
        :test,
        1.0,
        0.0,
        true,
        AlkaneVarianceTestApex(8, nothing),
    )
    @test JuChrom.alkane_variance_peak_mzretention_kwargs(result, teststep) ===
        result.apexinfo.settings.mzretentionkwargs
    @test_throws ArgumentError JuChrom.alkane_variance_peak_mzretention_kwargs(
        emptyresult,
        teststep,
    )
    sourceapex = result.apexinfo.apexes[1]
    qualityapex = typeof(sourceapex)((
        field === :good_for_calibration ? false : getfield(sourceapex, field)
        for field in fieldnames(typeof(sourceapex))
    )...)
    qualityapexinfo = JuChrom.AlkaneLadderApexInfo(
        :success,
        :success,
        [qualityapex],
        Dict(8 => qualityapex),
        result.apexinfo.settings,
        JuChrom.alkane_ladder_no_scan_order_info(:test),
        [true],
        [false],
        [NaN],
        [NaN],
    )
    qualityresult = AlkaneSeriesResult(
        result.success,
        result.status,
        result.standard,
        result.variances,
        result.varianceinfo,
        result.baselineinfo,
        result.channelinfo,
        result.abundanceinfo,
        result.molecularioninfo,
        result.pathinfo,
        qualityapexinfo,
        result.additioninfo,
        result.datainfo,
        result.retentionunit,
    )
    qualityrun = JuChrom.alkane_variance_extract_mass_spectra(
        (
            result=qualityresult,
            signal=fit.signal,
            includedladdersteps=[8],
        ),
        1,
    )
    @test qualityrun.failures[8] ==
        "ladder step did not pass apex fit quality gate"

    rawfallback = JuChrom.alkane_variance_intensity_scale(
        [0.0 NaN],
        [0.0 5.0],
    )
    @test rawfallback == 5.0

    run_without_abundance = merge(
        (
            result=AlkaneSeriesResult(
                result.success,
                result.status,
                result.standard,
                result.variances,
                result.varianceinfo,
                result.baselineinfo,
                result.channelinfo,
                nothing,
                result.molecularioninfo,
                result.pathinfo,
                result.apexinfo,
                result.additioninfo,
                result.datainfo,
                result.retentionunit,
            ),
            signal=fit.signal,
            settings=(fitioncount=3,),
            spectra=fit.spectra,
            includedladdersteps=[8],
        ),
    )
    _, peakinputfailures = JuChrom.alkane_variance_peak_inputs(run_without_abundance)
    @test haskey(peakinputfailures, 8)

    badfitinput = merge(peakinput, (fitionmask=falses(length(peakinput.fitionmask)),))
    _, peakfitfailures = JuChrom.alkane_variance_peak_envelope_fits(Dict(8 => badfitinput))
    @test haskey(peakfitfailures, 8)

    qcinputs = Dict(
        step => (
            scanindices=1:3,
            mzindices=1:2,
            fitionmask=[true, true],
        )
        for step in 1:5
    )
    qcfits = Dict(
        step => (
            rmse=1.0,
            normalizedrmse=0.001,
            fitrmse=1.0,
            normalizedfitrmse=step == 5 ? 100.0 : 1.0,
            fitionpositions_initial=[1, 2],
            fitionpositions=[1, 2],
            replacementfitionpositions=step == 4 ? [3, 4] : Int[],
        )
        for step in 1:5
    )
    syntheticqc = JuChrom.alkane_variance_peak_qc(1, qcinputs, qcfits)
    @test :high_fit_rmse in syntheticqc.rows[end].reasons
    @test :many_fit_ion_replacements in syntheticqc.rows[4].reasons
    @test all(isnan, JuChrom.alkane_variance_robust_center_scale([NaN]))
    _, robustscale = JuChrom.alkane_variance_robust_center_scale([1.0, 2.0, 3.0, 100.0])
    @test robustscale > 0

    @test all(JuChrom.alkane_variance_difference_variances((4.0, 4.0, 4.0), 1.0) .≈
        (8.0, 24.0))
    @test all(JuChrom.alkane_variance_difference_variances((1.0, 4.0, 9.0), 1.0) .≈
        (13.0, 26.0))
    @test all(JuChrom.alkane_variance_difference_variances((0.0, 0.0, 0.0), 1.0) .≈
        (2.0, 6.0))
    @test isnan(JuChrom.alkane_variance_mad_variance(Float64[]))
    @test isnan(JuChrom.alkane_variance_mad_variance([NaN, Inf]))
    @test JuChrom.alkane_variance_mad_variance([1.0, 2.0, 3.0, 100.0]) ≈
        abs2(1.482602218505602)
    stepmsm = MassScanMatrix(
        [1.0, 2.0, 3.0, 4.0],
        u"s",
        [100.0, 101.0, 102.0, 103.0],
        nothing,
        [0.0 1.5 0.0 5.0; 0.75 3.0 0.0 0.0; 2.25 0.75 0.0 0.0; 3.0 2.25 0.0 0.0],
        nothing,
    )
    @test JuChrom.alkane_variance_reading_step(stepmsm) == 0.75
    # Readings cut off below a threshold of 20 or 40 counts: the step is still one count.
    thresholdmsm = MassScanMatrix(
        [1.0, 2.0, 3.0, 4.0],
        u"s",
        [100.0, 101.0],
        nothing,
        [0.0 40.0; 20.0 0.0; 21.0 41.0; 23.0 0.0],
        nothing,
    )
    @test JuChrom.alkane_variance_reading_step(thresholdmsm) == 1.0
    @test_throws ArgumentError JuChrom.alkane_variance_reading_step(MassScanMatrix(
        [1.0, 2.0], u"s", [100.0], nothing, zeros(2, 1), nothing))
    @test_throws ArgumentError JuChrom.alkane_variance_reading_step(MassScanMatrix(
        [1.0, 2.0], u"s", [100.0, 101.0], nothing, [3.0 0.0; 3.0 7.0], nothing))

    # Uncorrelated noise with variance b * max(I, q) along peaks of very different heights: the
    # estimators recover the proportional range and b.
    rng = Random.MersenneTwister(20261230)
    differencerecords(y, level) = [
        (
            level=(level[t - 1] + level[t] + level[t + 1]) / 3,
            levels=(level[t - 1], level[t], level[t + 1]),
            slope2=0.0,
            difference1=y[t + 1] - y[t],
            difference2=y[t + 1] - 2 * y[t] + y[t - 1],
        )
        for t in 2:(length(y) - 1)
    ]
    trueb, truestep = 8.0, 0.75
    profile = exp.(-0.5 .* abs2.(((1:41) .- 21) ./ 3))
    heights = exp.(range(log(100.0), log(100_000.0); length=20_000))
    peaklevel = 20.0 .+ vcat((height .* profile for height in heights)...)
    peaknoise = sqrt.(trueb .* max.(peaklevel, truestep)) .* randn(rng, length(peaklevel))
    syntheticpeaks = differencerecords(peaknoise, peaklevel)
    proportional = JuChrom.alkane_variance_proportional_range(syntheticpeaks, truestep)
    @test proportional.lower ≤ minimum(peaklevel)
    @test proportional.upper ≥ maximum(peaklevel) / 4
    @test length(proportional.records) ≥ 0.99 * length(syntheticpeaks)
    @test proportional.chosen == eachindex(proportional.groupstarts)
    @test all(value -> abs(value / median(proportional.perunitvariance) - 1) ≤ 0.2,
        proportional.perunitvariance)
    @test_throws ArgumentError JuChrom.alkane_variance_proportional_range(
        syntheticpeaks[1:50], truestep)
    @test_throws ArgumentError JuChrom.alkane_variance_proportional_range(
        [record for record in syntheticpeaks if record.level < 40.0], truestep)
    selection = JuChrom.alkane_variance_select_peak_differences(proportional.records)
    @test selection.filteredrecordcount == length(proportional.records)
    syntheticfit = JuChrom.alkane_variance_fit_proportional_model(
        selection,
        truestep;
        intensity_max=maximum(peaklevel),
    )
    @test isapprox(syntheticfit.model.slope, trueb; rtol=0.02)
    @test syntheticfit.model.readingstep == truestep
    @test syntheticfit.model.intensity_max == maximum(peaklevel)
    @test syntheticfit.robustslope.nbins == 24
    @test varpred(0.0, syntheticfit.model) ≈ syntheticfit.model.slope * truestep
    @test varpred(1000.0, syntheticfit.model) ≈ syntheticfit.model.slope * 1000
    @test_throws ArgumentError JuChrom.alkane_variance_fit_proportional_model(
        merge(selection, (records=selection.records[1:2],)),
        truestep;
        intensity_max=1.0,
    )
    @test_throws ArgumentError JuChrom.alkane_variance_fit_proportional_model(
        selection,
        0.0;
        intensity_max=1.0,
    )
    @test_throws ArgumentError JuChrom.alkane_variance_select_peak_differences(NamedTuple[])

    # Plain proportional model: b * max(I, q), no correlation.
    proportionalmodel = ProportionalIntensityVarianceModel(4.0, 0.5, 0.0, 100.0)
    @test proportionalmodel.levels == [1.0]
    @test proportionalmodel.noisefactor == [1.0]
    @test proportionalmodel.rho == [0.0]
    @test varpred(10.0, proportionalmodel) == 40.0
    @test varpred(0.25, proportionalmodel) == 2.0
    @test varpred(-1.0, proportionalmodel) == 2.0
    @test varpred(3, proportionalmodel) == 12.0
    @test varpred([0.0, 10.0], proportionalmodel) == [2.0, 40.0]
    @test varpred.([0.0, 10.0], proportionalmodel) == [2.0, 40.0]
    @test varpred(10.0, proportionalmodel; varfloor=50.0) == 50.0
    @test varpred(NaN, proportionalmodel; varfloor=1.0) == 1.0
    @test_throws ArgumentError varpred(101.0, proportionalmodel; extrapolation=:throw)
    @test_throws ArgumentError varpred([-1.0, 101.0], proportionalmodel; extrapolation=:throw)
    @test_throws ArgumentError varpred(8.0, proportionalmodel; extrapolation=:unknown)
    @test_logs (:warn, r"outside the calibrated range") varpred(
        101.0, proportionalmodel; extrapolation=:warn)
    @test isempty(JuChrom.alkane_variance_calibration_range_values([8.0u"pA"], proportionalmodel))
    @test rawvariances(varpred(alkanevariancestepmsm(0.75; largest=10.0), proportionalmodel)) ==
        [3.0 6.0; 6.0 9.0; 40.0 3.0]
    @test rhopred(10.0, proportionalmodel) == 0.0
    @test occursin("variance(I)", sprint(io -> show(io, MIME"text/plain"(), proportionalmodel)))
    @test occursin("levelclasses=1", sprint(show, proportionalmodel))

    # Level curves: g and ρ at the class centres (in reading steps), interpolated linearly in
    # log2 of the level between them and kept beyond the outer centres.
    curvemodel = ProportionalIntensityVarianceModel(
        4.0, 0.5, 0.0, 1000.0, [2.0, 8.0, 32.0], [0.5, 1.5, 1.0], [-0.1, 0.4, 0.0])
    @test varpred(0.0, curvemodel) == 4.0 * 0.5 * 0.5
    @test varpred(1.0, curvemodel) == 4.0 * 0.5 * 1.0
    @test varpred(2.0, curvemodel) ≈ 4.0 * (0.5 + 0.5 * 1.0) * 2.0
    @test varpred(4.0, curvemodel) ≈ 4.0 * 1.5 * 4.0
    @test varpred(8.0, curvemodel) ≈ 4.0 * 1.25 * 8.0
    @test varpred(16.0, curvemodel) == 4.0 * 1.0 * 16.0
    @test varpred(500.0, curvemodel) == 4.0 * 1.0 * 500.0
    @test rhopred(0.0, curvemodel) == -0.1
    @test rhopred(2.0, curvemodel) ≈ 0.15
    @test rhopred(4.0, curvemodel) ≈ 0.4
    @test rhopred([8.0, 100.0], curvemodel) ≈ [0.2, 0.0]
    @test rhopred(NaN, curvemodel) == -0.1
    curvemsm = MassScanMatrix([1.0, 2.0, 3.0], u"s", [100.0, 101.0], nothing,
        [1.0 4.0; 3.0 4.0; 100.0 4.0], nothing)
    curverho = rhopred(curvemsm, curvemodel)
    @test size(curverho) == (3, 2)
    @test curverho[:, 2] ≈ [0.4, 0.4, 0.0]
    @test curverho[1, 1] ≈ rhopred(2.0, curvemodel)
    @test curverho[2, 1] ≈ rhopred(51.5, curvemodel)
    @test curverho[3, 1] == 0.0
    @test rawvariances(varpred(curvemsm, curvemodel)) ≈ varpred(rawintensities(curvemsm), curvemodel)
    curvedisplay = sprint(io -> show(io, MIME"text/plain"(), curvemodel))
    @test occursin("level classes: 3", curvedisplay)
    @test occursin("noise factor g: 0.5 to 1.5", curvedisplay)
    @test occursin("lag-1 correlation ρ: -0.1 to 0.4", curvedisplay)

    @test_throws ArgumentError ProportionalIntensityVarianceModel(4.0, 0.0, 0.0, 100.0)
    @test_throws ArgumentError ProportionalIntensityVarianceModel(-4.0, 0.5, 0.0, 100.0)
    @test_throws ArgumentError ProportionalIntensityVarianceModel(4.0, 0.5, 10.0, 1.0)
    @test_throws ArgumentError ProportionalIntensityVarianceModel(4.0, 0.5, 0.0, Inf)
    @test_throws ArgumentError ProportionalIntensityVarianceModel(4.0, 0.5, 0.0, 100.0, Float64[])
    @test_throws ArgumentError ProportionalIntensityVarianceModel(
        4.0, 0.5, 0.0, 100.0, [1.0, 2.0], [1.0], [0.0, 0.0])
    @test_throws ArgumentError ProportionalIntensityVarianceModel(
        4.0, 0.5, 0.0, 100.0, [2.0, 1.0])
    @test_throws ArgumentError ProportionalIntensityVarianceModel(
        4.0, 0.5, 0.0, 100.0, [0.0, 1.0])
    @test_throws ArgumentError ProportionalIntensityVarianceModel(
        4.0, 0.5, 0.0, 100.0, [1.0], [0.0])
    @test_throws ArgumentError ProportionalIntensityVarianceModel(
        4.0, 0.5, 0.0, 100.0, [1.0], [1.0], [0.6])
    @test_throws ArgumentError ProportionalIntensityVarianceModel(
        4.0, 0.5, 0.0, 100.0, [1.0], [1.0], [NaN])

    unitproportionalmodel = ProportionalIntensityVarianceModel(
        4.0u"pA", 0.5u"pA", 0.0, 100.0, [2.0, 8.0], [0.5, 1.0], [0.0, 0.2])
    @test varpred(8.0u"pA", unitproportionalmodel) ≈ 4.0 * 1.0 * 8.0 * u"pA^2"
    @test varpred(0.1u"pA", unitproportionalmodel) == 4.0 * 0.5 * 0.5 * u"pA^2"
    @test varpred(8000.0u"fA", unitproportionalmodel) ≈ 4.0 * 1.0 * 8.0 * u"pA^2"
    @test rhopred(4.0u"pA", unitproportionalmodel) ≈ 0.2
    @test_throws ArgumentError varpred(101.0u"pA", unitproportionalmodel; extrapolation=:throw)
    @test varpred(0.1u"pA", unitproportionalmodel; varfloor=3.0) == 3.0u"pA^2"
    @test varpred(0.1u"pA", unitproportionalmodel; varfloor=3.0u"pA^2") == 3.0u"pA^2"
    @test_throws Unitful.DimensionError varpred(0.1u"pA", unitproportionalmodel; varfloor=3.0u"s")
    unitmsm = MassScanMatrix([1.0, 2.0]u"s", [100.0], reshape([8.0, 0.0], 2, 1)u"pA")
    @test rawvariances(varpred(unitmsm, ProportionalIntensityVarianceModel(
        4.0u"pA", 0.5u"pA", 0.0, 100.0))) == [32.0; 2.0;;]
    @test rhopred(unitmsm, unitproportionalmodel) ≈ [rhopred(4.25u"pA", unitproportionalmodel); 0.0;;]
    @test_throws ArgumentError rhopred(curvemsm, unitproportionalmodel)
    @test_throws Unitful.DimensionError ProportionalIntensityVarianceModel(
        4.0u"pA", 0.5, 0.0, 100.0)
    @test_throws Unitful.DimensionError ProportionalIntensityVarianceModel(
        4.0u"pA", 0.5u"s", 0.0, 100.0)

    @test isnan(JuChrom.alkane_variance_peak_fitted_signal_slope(
        merge(peakinput, (retentionscale=NaN,)),
        peakfit,
        1,
        0.0,
    ))
    @test_throws ArgumentError JuChrom.alkane_variance_fit_peak_envelope_with_rows(
        peakinput,
        Int[],
    )
    removalfit = (normalizedresiduals=[
        0.1 0.1 0.1
        0.1 0.1 0.1
        0.1 0.1 0.1
        9.0 9.0 9.0
    ],)
    removalinput = (spectrumweights=[1.0, 0.9, 0.8, 0.7],)
    removalrows, removalexcluded, removalreplacements =
        JuChrom.alkane_variance_peak_replacement_fitrows(
            removalinput,
            removalfit,
            [1, 2, 3, 4],
        )
    @test removalrows == [1, 2, 3]
    @test removalexcluded == [4]
    @test isempty(removalreplacements)
    catchinput = (normalizedobserved=zeros(3, 3), spectrumweights=ones(3),)
    catchfit = (normalizedresiduals=[
        0.1 0.1 0.1
        0.2 0.2 0.2
        0.3 0.3 0.3
    ],)
    @test JuChrom.alkane_variance_peak_candidate_outlier_rows(
        catchinput,
        catchfit,
        [1, 2, 3],
    ) == Int[]

    activefallback = JuChrom.alkane_variance_peak_partly_nonnegative_penalized_solve(
        ones(1, 1),
        [-1.0],
        zeros(0, 1),
        0.0,
        1,
    )
    @test activefallback == [0.0]
    @test JuChrom.alkane_variance_linear_baseline_coefficients([NaN], [NaN]) == (0.0, 0.0)
    @test_throws DimensionMismatch JuChrom.alkane_variance_peak_local_quadratic_envelope(
        [0.0],
        [0.0, 1.0, 2.0],
        [1.0, 2.0],
        [1, 2, 3],
    )
    @test_throws ArgumentError JuChrom.alkane_variance_peak_local_quadratic_envelope(
        [0.0],
        [0.0, 1.0],
        [1.0, 2.0],
        [1, 2],
    )
    envelope = JuChrom.alkane_variance_peak_local_quadratic_envelope(
        [0.0, 1.0, 2.0],
        [0.0, 1.0, 2.0],
        [0.0, 1.0, 0.0],
        [1, 2, 3],
    )
    @test length(envelope) == 3
    @test all(≥(0), envelope)
    @test envelope[2] > envelope[1]
    @test envelope[2] > envelope[3]
    @test JuChrom.alkane_variance_peak_local_quadratic_bandwidth(
        [0.0, 1.0, Inf],
        [1, 2, 3],
    ) ≈ 0.6
    @test JuChrom.alkane_variance_peak_local_quadratic_bandwidth(
        [1.0, 1.0, 1.0],
        [1, 2, 3],
    ) ≈ sqrt(eps(Float64))
    @test JuChrom.alkane_variance_peak_local_quadratic_value(
        0.0,
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 3.0],
        1.0,
    ) ≈ 2.0
    predictedwithnan = JuChrom.alkane_variance_peak_envelope_predict(
        merge(peakinput, (normalizedobserved=zeros(1, 1), spectrumweights=[NaN])),
        [0.0;;],
        [0.0, 1.0],
        [1.0, 2.0],
    )
    @test isnan(only(predictedwithnan))

    narrow_bandwidth = JuChrom.alkane_variance_peak_local_quadratic_bandwidth(
        [0.0, 1.0, 2.0],
        [1, 2, 3],
    )
    broad_bandwidth = JuChrom.alkane_variance_peak_local_quadratic_bandwidth(
        collect(0.0:1.0:8.0),
        collect(1:9),
    )
    @test broad_bandwidth > narrow_bandwidth

    twoionfit = fitalkanevariancemodel(raw, result; fitioncount=2)
    @test twoionfit.settings.fitioncount == 2
    twoioninput = twoionfit.peakinputs[8]
    @test twoioninput.fitionpositions == [1, 2]
    @test twoioninput.fitionmask == [true, true, false]
    @test twoionfit.peakfits[8].fitionpositions == [1, 2]
    @test twoionfit.peakfits[8].fitionpositions_initial == [1, 2]

    fakefit = (normalizedresiduals=[
        0.1 0.1 0.1
        0.1 0.1 0.1
        10.0 10.0 10.0
    ],)
    @test JuChrom.alkane_variance_peak_fit_outlier_rows(fakefit, [1, 2, 3]) == [3]
    fakepeakinput = (spectrumweights=[1.0, 0.8, 0.6, 0.4],)
    finalrows, excludedrows, replacementrows =
        JuChrom.alkane_variance_peak_replacement_fitrows(
            fakepeakinput,
            fakefit,
            [1, 2, 3],
        )
    @test finalrows == [1, 2, 4]
    @test excludedrows == [3]
    @test replacementrows == [4]

    badmsm = MassScanMatrix(
        rawretentions(raw),
        retentionunit(raw),
        rawmzvalues(raw),
        mzunit(raw),
        rawintensities(raw) .+ 1.0,
        intensityunit(raw),
    )
    @test_throws ArgumentError fitalkanevariancemodel(badmsm, result)

    @test_throws ArgumentError fitalkanevariancemodel(msm, emptyresult)
    @test_throws MethodError fitalkanevariancemodel([(raw, raw)])
    @test_throws MethodError fitalkanevariancemodel(
        Tuple{MassScanMatrix, AlkaneSeriesResult}[],
    )
    @test_throws ArgumentError fitalkanevariancemodel(raw, result; laddersteps=[8])
    @test_throws ArgumentError fitalkanevariancemodel(raw, result; excludeladdersteps=[8])
    @test_throws ArgumentError fitalkanevariancemodel(raw, result; excludeladdersteps=[9])
    @test_throws ArgumentError fitalkanevariancemodel(raw, result; excludeladdersteps=[8.0])
    @test_throws ArgumentError fitalkanevariancemodel(raw, result; fitioncount=0)
    @test_throws ArgumentError fitalkanevariancemodel(
        raw,
        result;
        peakbaselinemodel=:linear,
    )
    @test_throws MethodError fitalkanevariancemodel([
        (raw, result, (; laddersteps=[8])),
    ])
    badpeakinput = merge(peakinput, (fitionmask=falses(length(peakinput.fitionmask)),))
    @test_throws ArgumentError JuChrom.alkane_variance_fit_peak_envelope(badpeakinput)
end
