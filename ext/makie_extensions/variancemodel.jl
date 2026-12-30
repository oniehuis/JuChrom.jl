# Diagnostic plot of a ProportionalIntensityVarianceModel: the two level curves, the noise
# factor g and the lag-1 correlation ρ, against the intensity (log2 scale). The constants
# DEFAULT_LINE_COLOR, DEFAULT_LINE_WIDTH, DEFAULT_MARKER_SIZE, DEFAULT_MARKER_COLOR,
# FINE_GRID_POINTS and the helper format_unit_string come from retentionmapper.jl.

const DEFAULT_VARIANCE_MODEL_PLOT_SIZE = (900, 700)

# Check the display unit against the model: a unitful model needs an intensity unit of the
# same dimension, a unitless model takes none.
function validate_variance_model_unit(model, intensityunit)
    unitful = JuChrom.isunitful(model.readingstep)
    unitful && isnothing(intensityunit) && throw(ArgumentError(
        "the variance model has intensity units; intensityunit must be a Unitful unit"))
    !unitful && !isnothing(intensityunit) && throw(ArgumentError(
        "the variance model is unitless; intensityunit must be nothing"))
    unitful && Unitful.dimension(intensityunit) != Unitful.dimension(model.readingstep) &&
        throw(ArgumentError("intensityunit $intensityunit does not match the unit of the " *
            "variance model, $(Unitful.unit(model.readingstep))"))
    nothing
end

# A model quantity (slope or reading step) as a plain number in the display unit.
variance_model_value(value, ::Nothing) = Float64(value)
variance_model_value(value, unit::Unitful.Units) = Float64(ustrip(unit, value))

# Levels from half the lowest to twice the highest class centre, in reading steps, evenly
# spaced in log2: the curves beyond the outer centres keep the outer values.
function variance_model_fine_levels(model)
    lo = log2(first(model.levels) / 2)
    hi = log2(last(model.levels) * 2)
    exp2.(range(lo, hi; length=FINE_GRID_POINTS))
end

function add_variance_level_curve!(fig, position, model, values, step, finelevels, title,
                                   ylabel, xlabel, reference, linecolor, linewidth,
                                   markercolor, markersize)
    ax = Axis(fig[position...], title=title, xlabel=xlabel, ylabel=ylabel, xscale=log2)
    hlines!(ax, [reference], color=:gray50, linestyle=:dash, linewidth=1)
    curve = [JuChrom.variance_level_curve(values, model.levels, level) for level in finelevels]
    lines!(ax, finelevels .* step, curve, color=linecolor, linewidth=linewidth)
    scatter!(ax, model.levels .* step, values, color=markercolor, markersize=markersize,
        strokecolor=:black, strokewidth=0.5)
    ax
end

"""
    plot(
        model::ProportionalIntensityVarianceModel;
        size=(900, 700),
        linecolor=:blue,
        linewidth=1.0,
        markersize=10.0,
        markercolor=:orange,
        intensityunit=JuChrom.isunitful(model.readingstep) ?
                      Unitful.unit(model.readingstep) : nothing
    ) -> Makie.Figure

Plot the two level curves of a `ProportionalIntensityVarianceModel` against the intensity.

The upper panel shows the noise factor `g` of

    variance(I) = slope * g(I) * max(I, readingstep)

and names `slope` (`b`) and `readingstep` (`q`) in its title; a dashed line marks `g = 1`,
the plain proportional model. The lower panel shows the lag-1 correlation `ρ` of the noise
of a reading with the next scan of the same ion; a dashed line marks `ρ = 0`. In both
panels the markers are the values measured at the class centres stored in the model, and
the line is the curve the model uses between them: linear in `log2` of the level, with the
outer values kept beyond the outer centres. The intensity axis has a `log2` scale and runs
from half the lowest to twice the highest class centre.

Keyword arguments control figure layout, styling, and unit conversion:

- `size`: figure size passed to `Makie.Figure`.
- `linecolor`, `linewidth`: style for the level curves.
- `markersize`, `markercolor`: style for the class-centre markers.
- `intensityunit`: unit of the intensity axis and of `b` and `q` in the title. Defaults to
  the unit of `readingstep`.

`intensityunit` must be `nothing` for a unitless model and a compatible `Unitful.Units`
value for a unitful one; otherwise an `ArgumentError` is thrown.

See also
[`ProportionalIntensityVarianceModel`](@ref JuChrom.ProportionalIntensityVarianceModel),
[`fitalkanevariancemodel`](@ref JuChrom.fitalkanevariancemodel),
[`varpred`](@ref JuChrom.varpred),
[`rhopred`](@ref JuChrom.rhopred).

# Examples
```julia
using JuChrom
using CairoMakie

model = ProportionalIntensityVarianceModel(8.6, 1.0, 0.0, 1.0e6,
    [2.0, 8.0, 32.0, 128.0], [0.4, 0.9, 1.3, 1.0], [0.0, 0.05, 0.3, 0.1])
fig = plot(model; size=(800, 600))
```
"""
function Makie.plot(model::ProportionalIntensityVarianceModel;
    size=DEFAULT_VARIANCE_MODEL_PLOT_SIZE,
    linecolor=DEFAULT_LINE_COLOR,
    linewidth=DEFAULT_LINE_WIDTH,
    markersize=DEFAULT_MARKER_SIZE,
    markercolor=DEFAULT_MARKER_COLOR,
    intensityunit::T=JuChrom.isunitful(model.readingstep) ?
                     Unitful.unit(model.readingstep) : nothing
    ) where {T<:Union{Nothing, Unitful.Units}}

    validate_variance_model_unit(model, intensityunit)
    fig = Figure(; size=size)

    b = variance_model_value(model.slope, intensityunit)
    q = variance_model_value(model.readingstep, intensityunit)
    unitstring = isnothing(intensityunit) ? "" : " $intensityunit"
    xlabel = "Intensity" * format_unit_string(intensityunit)
    finelevels = variance_model_fine_levels(model)

    add_variance_level_curve!(fig, (1, 1), model, model.noisefactor, q, finelevels,
        "Noise factor g: variance(I) = b · g(I) · max(I, q), " *
        "b = $(JuChrom.alkane_variance_summary_significant(b))$unitstring, " *
        "q = $(JuChrom.alkane_variance_summary_significant(q))$unitstring",
        "Noise factor g", xlabel, 1.0, linecolor, linewidth, markercolor, markersize)
    add_variance_level_curve!(fig, (2, 1), model, model.rho, q, finelevels,
        "Lag-1 correlation ρ with the next scan of the same ion",
        "Correlation ρ", xlabel, 0.0, linecolor, linewidth, markercolor, markersize)

    return fig
end
