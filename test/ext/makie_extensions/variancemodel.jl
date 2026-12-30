module TestVarianceModelPlot

# ─────────────────────────────────────────────────────────────────────────────
# Unit tests for ./ext/makie_extensions/variancemodel.jl
# ─────────────────────────────────────────────────────────────────────────────

# ── External Dependencies ────────────────────────────────────────────────────

using Test
using CairoMakie
using Unitful

# ── Internal Project Imports ─────────────────────────────────────────────────

using JuChrom

CairoMakie.activate!()  # headless backend for tests

function makie_extension()
    ext = Base.get_extension(JuChrom, :MakieExtension)
    if ext === nothing
        Base.require_extension(JuChrom, :MakieExtension)
        ext = Base.get_extension(JuChrom, :MakieExtension)
    end
    ext
end

const LEVELS = [2.0, 8.0, 32.0, 128.0]
const NOISEFACTOR = [0.4, 0.9, 1.3, 1.0]
const RHO = [0.0, 0.05, 0.3, 0.1]

unitless_model() = ProportionalIntensityVarianceModel(8.6, 1.0, 0.0, 1.0e6, LEVELS,
    NOISEFACTOR, RHO)
unitful_model() = ProportionalIntensityVarianceModel(8.6u"pA", 1.0u"pA", 0.0, 1.0e6, LEVELS,
    NOISEFACTOR, RHO)

plotaxes(fig) = [c for c in fig.content if c isa Makie.Axis]
plotsof(ax, type) = [p for p in ax.scene.plots if p isa type]
xvalues(p) = Float64[point[1] for point in p.attributes[:positions][]]
yvalues(p) = Float64[point[2] for point in p.attributes[:positions][]]

@testset "variance model plot (unitless)" begin
    model = unitless_model()
    fig = Makie.plot(model; size=(400, 300))

    @test fig isa Makie.Figure
    axes = plotaxes(fig)
    @test length(axes) == 2
    gax, rhoax = axes
    @test startswith(gax.title[], "Noise factor g")
    @test occursin("b = 8.6,", gax.title[])
    @test occursin("q = 1.0", gax.title[])
    @test !occursin("[", gax.xlabel[])
    @test rhoax.title[] == "Lag-1 correlation ρ with the next scan of the same ion"
    @test gax.ylabel[] == "Noise factor g"
    @test rhoax.ylabel[] == "Correlation ρ"
    @test gax.xlabel[] == "Intensity"
    @test gax.xscale[] == log2
    @test rhoax.xscale[] == log2
end

@testset "variance model plot data" begin
    model = unitless_model()
    fig = Makie.plot(model; size=(400, 300))
    gax, rhoax = plotaxes(fig)

    for (ax, values, reference) in ((gax, NOISEFACTOR, 1.0), (rhoax, RHO, 0.0))
        scatters = plotsof(ax, Makie.Scatter)
        @test length(scatters) == 1
        @test xvalues(only(scatters)) ≈ LEVELS
        @test yvalues(only(scatters)) ≈ values

        lines = plotsof(ax, Makie.Lines)
        @test length(lines) == 1
        xs = xvalues(only(lines))
        ys = yvalues(only(lines))
        @test first(xs) ≈ first(LEVELS) / 2
        @test last(xs) ≈ last(LEVELS) * 2
        @test first(ys) ≈ first(values)
        @test last(ys) ≈ last(values)
        @test all(minimum(values) - 1e-12 .≤ ys .≤ maximum(values) + 1e-12)

        hlines = only(plotsof(ax, Makie.HLines))
        @test only(hlines[1][]) == reference
    end

    # the line follows the model's own curve
    gline = only(plotsof(gax, Makie.Lines))
    xs = xvalues(gline)
    ys = yvalues(gline)
    k = findfirst(>(20.0), xs)
    @test ys[k] ≈ varpred(xs[k], model) / (model.slope * xs[k]) rtol=1e-5
    rholine = only(plotsof(rhoax, Makie.Lines))
    @test yvalues(rholine)[k] ≈ rhopred(xs[k], model) rtol=1e-5
end

@testset "variance model plot styling" begin
    fig = Makie.plot(unitless_model(); size=(300, 200), linecolor=:red, linewidth=2.5,
        markersize=6.0, markercolor=:green)
    @test fig.scene.viewport[].widths == [300, 200]
    for ax in plotaxes(fig)
        line = only(plotsof(ax, Makie.Lines))
        @test Makie.to_color(line.color[]) == Makie.to_color(:red)
        @test all(Float64.(line.linewidth[]) .== 2.5)
        scatter = only(plotsof(ax, Makie.Scatter))
        @test all(Float64.(scatter.markersize[]) .== 6.0)
        @test Makie.to_color(scatter.color[]) == Makie.to_color(:green)
    end
end

@testset "variance model plot (unitful)" begin
    model = unitful_model()

    fig = Makie.plot(model; size=(400, 300))
    gax, rhoax = plotaxes(fig)
    @test occursin("b = 8.6 pA", gax.title[])
    @test occursin("q = 1.0 pA", gax.title[])
    @test gax.xlabel[] == "Intensity [pA]"
    @test rhoax.xlabel[] == "Intensity [pA]"
    @test xvalues(only(plotsof(gax, Makie.Scatter))) ≈ LEVELS

    fig = Makie.plot(model; size=(400, 300), intensityunit=u"fA")
    gax, rhoax = plotaxes(fig)
    @test occursin("b = 8600.0 fA", gax.title[])
    @test occursin("q = 1000.0 fA", gax.title[])
    @test gax.xlabel[] == "Intensity [fA]"
    @test xvalues(only(plotsof(gax, Makie.Scatter))) ≈ 1000 .* LEVELS
    @test xvalues(only(plotsof(rhoax, Makie.Scatter))) ≈ 1000 .* LEVELS
    @test yvalues(only(plotsof(rhoax, Makie.Scatter))) ≈ RHO
end

@testset "variance model plot unit checks" begin
    @test_throws ArgumentError Makie.plot(unitless_model(); intensityunit=u"pA")
    @test_throws ArgumentError Makie.plot(unitful_model(); intensityunit=nothing)
    @test_throws ArgumentError Makie.plot(unitful_model(); intensityunit=u"s")
end

@testset "variance model plot helpers" begin
    ext = makie_extension()
    @test ext !== nothing

    @test ext.validate_variance_model_unit(unitless_model(), nothing) === nothing
    @test ext.validate_variance_model_unit(unitful_model(), u"nA") === nothing

    @test ext.variance_model_value(8.6, nothing) === 8.6
    @test ext.variance_model_value(8.6u"pA", u"fA") ≈ 8600.0

    levels = ext.variance_model_fine_levels(unitless_model())
    @test length(levels) == ext.FINE_GRID_POINTS
    @test first(levels) ≈ 1.0
    @test last(levels) ≈ 256.0
    @test all(diff(log2.(levels)) .≈ 8 / (ext.FINE_GRID_POINTS - 1))

    single = ProportionalIntensityVarianceModel(8.6, 1.0, 0.0, 1.0e6, [4.0], [0.7], [0.2])
    fig = Makie.plot(single; size=(300, 200))
    gax, rhoax = plotaxes(fig)
    @test all(yvalues(only(plotsof(gax, Makie.Lines))) .≈ 0.7)
    @test all(yvalues(only(plotsof(rhoax, Makie.Lines))) .≈ 0.2)
    @test xvalues(only(plotsof(gax, Makie.Scatter))) ≈ [4.0]
end

end # module
