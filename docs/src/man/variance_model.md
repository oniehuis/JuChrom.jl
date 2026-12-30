# Variance estimation and modeling

## Count-based variance estimates

Use `countvariances` to estimate count-based variances directly from a
`MassScanMatrix` when replicate-based variance estimates are not available.

```@docs
CountVarianceEstimate
countvariances
```

## Alkane-ladder variance model

```@docs
ProportionalIntensityVarianceModel
AlkaneVarianceFit
fitalkanevariancemodel
varpred
rhopred
```

## Diagnostic plot

The plotting method is available after loading a Makie backend such as `CairoMakie`.

```julia
plot(
    model::ProportionalIntensityVarianceModel;
    size=(900, 700),
    linecolor=:blue,
    linewidth=1.0,
    markersize=10.0,
    markercolor=:orange,
    intensityunit=unit(model.readingstep),  # nothing for a unitless model
)
```

`plot(model)` returns a `Makie.Figure` with the two level curves of a
`ProportionalIntensityVarianceModel`, plotted against the intensity on a `log2` scale. The
upper panel shows the noise factor `g` of `variance(I) = b · g(I) · max(I, q)` and names
the slope `b` and the reading step `q` in its title; a dashed line marks `g = 1`, the plain
proportional model. The lower panel shows the lag-1 correlation `ρ` of the noise of a
reading with the next scan of the same ion; a dashed line marks `ρ = 0`. In both panels the
markers are the values measured at the class centres stored in the model, and the line is
the curve that [`varpred`](@ref) and [`rhopred`](@ref) use between them: linear in `log2`
of the level, with the outer values kept beyond the outer centres. The intensity axis runs
from half the lowest to twice the highest class centre.

Keyword arguments control figure layout, styling, and unit conversion:

- `size`: figure size passed to `Makie.Figure`.
- `linecolor`, `linewidth`: style for the level curves.
- `markersize`, `markercolor`: style for the class-centre markers.
- `intensityunit`: unit of the intensity axis and of `b` and `q` in the title. Defaults to
  the unit of `model.readingstep`.

`intensityunit` must be `nothing` for a unitless model and a `Unitful.Units` value of the
same dimension as the model's intensities for a unitful one; otherwise an `ArgumentError`
is thrown.

```julia
using JuChrom
using CairoMakie

fit = fitalkanevariancemodel(msm, result)
fig = plot(fit.model; size=(800, 600))
save("variance_model.pdf", fig)
```
