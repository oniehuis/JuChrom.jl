# JuChrom.jl

JuChrom is a Julia package for loading, storing, and analyzing chromatographic data,
with an emphasis on gas chromatography-mass spectrometry (GC-MS). The core API is pure
Julia; some vendor-specific loaders are provided via optional extensions.

## Installation

Julia 1.12 or later is required. JuChrom is not registered in Julia's General
registry; install it from GitHub in your active Julia environment.

### Released version (recommended)

Use a tagged release for research analyses. The example below installs `v0.2.0`.
To install the latest published release, check the
[latest release page](https://github.com/oniehuis/JuChrom.jl/releases/latest) and
use its tag as `rev`:

```julia
using Pkg
Pkg.add(url="https://github.com/oniehuis/JuChrom.jl", rev="v0.2.0")
```

This selects that release and does not automatically switch to newer releases.
To switch releases, repeat the command with the desired tag.

### Development version

To try the latest development code, install the current commit on `main`:

```julia
using Pkg
Pkg.add(url="https://github.com/oniehuis/JuChrom.jl", rev="main")
```

`main` can contain changes made after the latest release. It is a moving branch,
not an alias for the latest release. To fetch subsequent changes for an installation
that tracks `main`, run:

```julia
using Pkg
Pkg.update("JuChrom")
```

Check which tag or branch your environment tracks with `Pkg.status(["JuChrom"])`.
Several development commits can share the same development version number.
Keep your analysis project's `Project.toml` and `Manifest.toml` to record its
package versions and exact source revisions.

Use the [stable documentation](https://oniehuis.github.io/JuChrom.jl/stable/) for
the latest release, the [v0.2.0 documentation](https://oniehuis.github.io/JuChrom.jl/v0.2.0/)
for that specific release, and the [dev documentation](https://oniehuis.github.io/JuChrom.jl/dev/)
for `main`. Documentation updates appear after a successful deployment.

Load the package with `using JuChrom`. If it was already loaded before updating
or switching versions, restart Julia first.

## Current capabilities

- Data structures for chromatographic scans, mass-spectral scans, scan series,
  mass-scan matrices, and variance-carrying matrices, including metadata. Retention
  times, intensities, and m/z values can carry
  [Unitful.jl](https://github.com/JuliaPhysics/Unitful.jl) units.
- Loaders for proprietary vendor formats, including Agilent MassHunter GC-MS,
  Agilent ChemStation MS, Agilent FID, and Shimadzu GC-MS data.
- Conversions between representations, including extracted-ion and total-ion
  chromatograms from MS scan series or matrices and conversion to mass-scan matrices.
- Preprocessing transformations such as retention and index trimming, m/z binning,
  retention binning and gridding, scan-timing correction, dwell normalization, TIC
  normalization, censored-value replacement, centered log-ratio transformation, and
  whitening.
- Automatic identification of n-alkane series in standard ladder runs for
  retention-index calibration, including ladder-step detection, calibration-point
  selection, and extraction of ladder mass spectra.
- Variance estimation and modeling, including count-based variance estimates and linear
  GC-MS intensity variance models fitted from n-alkane standards.
- Retention mapping for fitting continuous forward and inverse maps between retention
  coordinates and retention indices, including derivatives and Jacobian-aware intensity
  transformation.
- Baseline estimation for chromatographic traces, such as individual ion traces or TICs.
- Spectral similarity tools for cosine similarity and distance, plus a dynamic-programming
  alignment routine for matching spectra based on similarity scores.
- Deconvolution tools for chromatographic peak-shape fitting and PARAFAC2 decomposition
  across samples.
- Optional Makie plotting methods for TIC traces, mass spectra, retention mappers, and
  annotated n-alkane ladders.

## Quickstart

The example uses an n-alkane standard distributed with JuChrom, so no measurement
file of your own is needed. Install CairoMakie in the same environment for the plots:

```julia
using Pkg
Pkg.add("CairoMakie")
```

Then run the following in the Julia REPL:

```@example 1
# Load JuChrom and the Agilent ChemStation MS loader
using JuChrom
using JuChrom.ChemStationMSLoader

# Load a Makie backend for plotting
using CairoMakie

# Load an example n-alkane standard run
file = joinpath(JuChrom.agilent, "C7-C40_ChemStationMS.D", "data.ms")
mss = load(ChemStationMS(file; mode=:ms))

# Plot the raw total ion chromatogram (TIC); notice unitfree intensity
fig₁ = tictrace(
  mss; 
  retentionunit=u"minute", 
  figure=(; size=(1000, 350)),
  axis=(; xticks=0:1:40)
)
save("rt_tic.svg", fig₁)
nothing # hide
```

![](rt_tic.svg)

```@example 1
# Trim to the n-alkane ladder retention window
tmss = retentiontrim(mss; start=4.1u"minute", stop=29.7u"minute")

# Bin m/z values to a common nominal-mass axis
btmss = binmzvalues(tmss)

# Convert scans to a dense retention-by-m/z matrix
msm = mscanmatrix(btmss, 29:563)  # explicit nominal grid for this acquisition

# Use the recorded intensity scale; this example has no established dwell durations.

# Extract the trace of some ion of interest (e.g., m/z 104)
xic = mzchrom(msm, 104, warning=false)

# Plot the m/z 104 trace on the recorded intensity scale
fig₂ = tictrace(
  xic; 
  retentionunit=u"minute", 
  figure=(; size=(1000, 350)), 
  axis=(; xticks=0:1:40)
)
save("xic.svg", fig₂)
nothing # hide
```

![](xic.svg)

```@example 1
# Find the n-alkane ladder for retention-index calibration
asr = findalkanes(msm)
asr.success || throw(ArgumentError(
    "Failed to find a suitable ladder in standard file: $file"))

# Overlay detected ladder steps on the TIC
fig₃ = tictrace(
  msm,
  asr; 
  retentionunit=u"minute", 
  figure=(; size=(1000, 350))
)
save("ladder.svg", fig₃)
nothing # hide
```

![](ladder.svg)

```@example 1
# Extract spectra for the annotated ladder steps
mss = alkaneladdermassspectra(msm, asr)

# Select eicosane (C20), which must have been extracted
c_count = 20
haskey(mss, c_count) || throw(ArgumentError("No spectrum extracted for C$c_count"))
ms_c20 = mss[c_count]

# Plot the selected ladder spectrum
fig₄ = massspectrum(ms_c20, figure=(; size=(1000, 350)))
save("ms_c20.svg", fig₄)
nothing # hide
```

![](ms_c20.svg)

```@example 1
# Fit an intensity-variance model from the ladder peaks
avf = fitalkanevariancemodel(msm, asr)
avf.success || throw(ArgumentError(
    "Failed to infer a variance model from standard file: $file"))

# Attach predicted variances to the intensity matrix
vmsm = varpred(msm, avf)

# Fit a smooth map from retention time to Kováts retention index
mapper = fitmap(asr)

# Map retention times to indices and propagate intensities and variances
vmsm_ri = applymap(mapper, vmsm)

# Plot the retention-index TIC
fig₅ = tictrace(vmsm_ri; figure=(; size=(1000, 350)))
save("ri_tic.svg", fig₅)
nothing # hide
```

![](ri_tic.svg)

```@example 1
# Estimate a smooth baseline on the mapped data; the penalty follows the retention
# index, whose scans are unevenly spaced (smoothing length λ^(1/4) = 10 index units)
baseline = arpls(vmsm_ri; λ=1e4, spacing=:retention)

# Subtract the baseline from the mapped data
signal = subtractbaseline(vmsm_ri, baseline)

# Plot the baseline-corrected TIC
fig₆ = tictrace(signal; figure=(; size=(1000, 350)))
save("signal.svg", fig₆)
nothing # hide
```

![](signal.svg)

## Disclaimer

JuChrom is provided "as is," without warranty of any kind. Users are responsible for
independently validating all outputs and interpretations and for determining suitability
for their specific applications. The authors and contributors disclaim any liability for
errors, omissions, or any consequences arising from use of the software, including use
in regulated, clinical, or safety-critical contexts.
