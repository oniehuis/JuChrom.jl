# Mass spectra

## AbstractMassSpectrum

```@docs
JuChrom.AbstractMassSpectrum
JuChrom.attrs(::JuChrom.AbstractMassSpectrum)
JuChrom.intensityunit(::JuChrom.AbstractMassSpectrum)
JuChrom.intensities(::JuChrom.AbstractMassSpectrum{<:Any, Nothing})
JuChrom.mzcount(::JuChrom.AbstractMassSpectrum)
JuChrom.mzunit(::JuChrom.AbstractMassSpectrum)
JuChrom.mzvalues(::JuChrom.AbstractMassSpectrum{Nothing, <:Any})
```

## MassSpectrum

```@docs
JuChrom.MassSpectrum
```

## Extraction from scans

```@docs
JuChrom.extractmassspectrum
```

## Plotting spectra

Load a Makie backend, such as CairoMakie or GLMakie, to enable spectrum plotting.

```@docs
JuChrom.massspectrum
JuChrom.massspectrum!
```

For an interactive view with a fixed intensity range, disable the recipe's
automatic Y limits. Labels can also be disabled to avoid their placement work
during frequent updates:

```julia
using GLMakie, JuChrom
using GLMakie: Makie

fig = Figure()
ax = Axis(fig[1, 1]; limits=(40, 300, 0, 100))
plot = massspectrum!(ax, [50.0, 100.0], [100.0, 20.0];
    autoylimits=false, show_mz_labels=false)

ylims!(ax, 0, 5)
Makie.update!(plot; arg1=[60.0, 90.0, 150.0], arg2=[2.0, 100.0, 1.0])
# The manual 0–5 Y range is retained.
```

### Comparing two spectra

Pass two spectra to draw a mirror plot, for example a measured spectrum above and a
library spectrum below the m/z axis. Both are scaled to a base peak of 100 % unless
`normalize=false` is given. Name the spectra in the axis title and subtitle, outside
the plot area, so that the names cannot collide with the mass labels. Like a single
spectrum, the mirror plot updates when an Observable spectrum or a plot option changes:

```julia
using CairoMakie, JuChrom

measured = MassSpectrum([43.0, 57.0, 71.0, 85.0], [60.0, 100.0, 55.0, 30.0])
hit = Observable(MassSpectrum([43.0, 57.0, 71.0, 85.0], [5500.0, 10000.0, 6000.0, 2500.0]))
fig, ax, plot = massspectrum(measured, hit;
    axis=(; title="Sample A (above)", subtitle="Library entry (below)"))

hit[] = MassSpectrum([41.0, 55.0, 69.0, 83.0], [10000.0, 8000.0, 3000.0, 500.0])
plot.normalize = false  # compare raw intensities
```
