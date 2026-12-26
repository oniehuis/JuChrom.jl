__precompile__()

module JuChrom

using Pkg.Artifacts
using Reexport: @reexport
using Unitful: @unit, AbstractQuantity, uconvert, ustrip
@reexport using Unitful

# Additional package dependencies
using BSplineKit: BSplineBasis, BSplineOrder, Derivative, Natural, RecombinedBSplineBasis,
    Spline, collocation_matrix
import HiGHS
using JuMP: Model, MOI, optimize!, set_silent, termination_status, value, @constraint,
    @objective, @variable
using LinearAlgebra: Diagonal, I, cholesky, dot, eigen, mul!, norm, svd, Symmetric,
    diagind, issuccess
using OSQP: OSQP
using Roots: Bisection, find_zero
using SHA: SHA256_CTX, bytes2hex, digest!, update!
using SparseArrays: SparseMatrixCSC, sparse, spdiagm, spzeros, nnz
using Statistics: cor, mean, median, quantile, std, var
import Base: show, summary
import Random
using Printf
using Base.Threads: @threads

const agilent = artifact"Agilent"
const andi = artifact"ANDI"
const calibration = artifact"calibration"
const shimadzu = artifact"Shimadzu"

include("core/core_containers/matrices.jl")
include("core/core_containers/variance_matrices.jl")
include("core/core_containers/retention_grid.jl")
include("core/core_containers/scans.jl")
include("core/core_containers/series.jl")
include("core/core_getters/utils.jl")
include("core/core_getters/matrices.jl")
include("core/core_getters/variance_matrices.jl")
include("core/core_getters/retention_grid.jl")
include("core/core_getters/scans.jl")
include("core/core_getters/series.jl")
include("core/retention_mapping/container.jl")
include("core/retention_mapping/error.jl")
include("core/retention_mapping/fit.jl")
include("core/retention_mapping/map.jl")
include("core/alignment/alignment.jl")
include("core/baseline/arpls.jl")
include("core/convert/mscanmatrix.jl")
include("core/convert/mzchrom.jl")
include("core/variances/countvariances.jl")
include("core/variances/serialcorrelation.jl")
include("core/variances/alkaneladder/containers.jl")
include("core/variances/alkaneladder/apply.jl")
include("core/scan_timing/mz_retention.jl")
include("core/transform/binning.jl")
include("core/transform/censoring.jl")
include("core/transform/clr.jl")
include("core/transform/gridding.jl")
include("core/transform/intensity_units.jl")
include("core/transform/mscanmatrix_ops.jl")
include("core/transform/series_ops.jl")
include("core/transform/tic_normalization.jl")
include("core/transform/whitening.jl")
include("core/utils/collections.jl")
include("core/utils/math.jl")
include("core/utils/units.jl")
include("core/deconvolution/unimodalfit.jl")
include("core/deconvolution/parafac2.jl")
include("core/massspectrum/massspectrum.jl")
include("core/massspectrum/extraction.jl")
include("core/ladder/alkane_reference_spectra.jl")
include("core/ladder/alkaneseries.jl")
include("core/ladder/abundances.jl")
include("core/ladder/molecular_ions.jl")
include("core/ladder/path.jl")
include("core/ladder/apexes.jl")
include("core/ladder/additions.jl")
include("core/ladder/mass_spectra.jl")
include("core/variances/alkaneladder/fit.jl")

export AbstractChromScan
export AbstractChromScanSeries
export AbstractMassScan
export AbstractMassScanSeries
export AbstractMassScanMatrix
export AbstractMassSpectrum
export AbstractScan
export AbstractScanSeries
export AbstractVarianceMassScanMatrix
export AlkaneAbundanceInfo
export AlkaneAbundanceWindow
export AlkaneChannelInfo
export AlkaneLadderCalibrationPoint
export AlkaneLadderStep
export AlkaneMolecularIonContrast
export AlkaneMolecularIonInfo
export AlkaneReferenceChannels
export AlkaneSeriesResult
export AlkaneStandard
export AlkaneVarianceFit
export ChromScan
export ChromScanSeries
export CensoredReplacementInfo
export CountVarianceEstimate
export MassScan
export MassScanMatrix
export MassScanSeries
export MassSpectrum
export OptimizationError
export Parafac2Fit
export RetentionMapper
export RetentionGrid
export VarianceMassScanMatrix

export attrs
export acquisition
export arpls
export applymap
export binedges
export binwidth
export binmzvalues
export binretentions
export clr
export cosdis
export cossim
export countvariances
export DENSE
export densestgrid
export derivinvmap
export derivmap
export dwellnormalize
export extractmassspectrum
export extras
export findalkanes
export findalkaneseries
export alkaneladdercalibrationpoints
export alkaneladdersteps
export alkaneladderpath
export alkaneladderapex
export alkaneladderapexes
export alkaneladderadditions
export alkaneladderscanorder
export alkaneladdermassspectrum
export alkaneladdermassspectra
export alkanereferencespectra
export alkanereferencespectrum
export defaultalkanestandard
export findclosest
export fitmap
export fitalkanevariancemodel
export LinearObservedIntensityVarianceModel
export gapalign
export indextrim
export indextrim!
export instrument
export integer
export intensities
export intensity
export intensityunit
export invmap
export invmapmax
export invmapmin
export ioncount
export ions
export level
export levels
export levelscans
export mapmin
export mapmax
export mscanmatrix
export mzchrom
export mzcount
export mzindex
export mzretention
export mzunit
export mzvalues
export overlapmax
export overlapmin
export sample
export scan
export scancount
export scans
export SPARSE
export subtractbaseline
export rawapplymap
export rawderivinvmap
export rawderivmap
export rawintensity
export rawintensities
export rawinvmap
export rawinvmapmax
export rawinvmapmin
export rawmapmax
export rawmapmin
export rawbinedges
export rawbinwidth
export rawmzvalues
export rawoverlapmax
export rawoverlapmin
export rawretention
export rawretentions
export rawretentions_A
export rawretentions_B
export rawtolerance
export replacecensored
export retention
export retentions
export retentions_A
export retentions_B
export retentiontrim
export retentiontrim!
export retentionunit
export retentionunit_A
export retentionunit_B
export ticnormalize
export tolerance
export typify
export unimodalfit
export unimodalfit_apexsearch
export uniquemzvalues
export user
export varpred
export varianceunit
export variances
export whiten
export withintensityunit
export rawvariances
export parafac2
export parafac2areas
export parafac2apexes
export parafac2fitpercent
export parafac2intensities
export parafac2loss
export parafac2profilediagnostics
export parafac2profileminima
export parafac2reconstruct
export parafac2residuals
export parafac2scores
export parafac2spectra

include("IO/InputOutput.jl")
using .InputOutput

export FileFormatError
export load
export set_verbosity

include("IO/Loaders/AgilentFIDLoader.jl")
include("IO/Loaders/ChemStationMSLoader.jl")
include("IO/Loaders/MassHunterMSLoader.jl")
include("IO/CompoundFiles.jl")
include("IO/Loaders/ShimadzuMSLoader.jl")

# Makie extension
export massspectrum
export massspectrum!
export tictrace
export tictrace!
"""
    massspectrum(mzvalues, intensities; autoylimits=true, show_mz_labels=true, kwargs...)
    massspectrum(spectrum::AbstractMassSpectrum; kwargs...)
    massspectrum(query::AbstractMassSpectrum, reference::AbstractMassSpectrum;
                 normalize=true, kwargs...)

Plot a stick mass spectrum with Makie. Load a Makie backend to enable this function.
Numeric and unitful vectors, and `AbstractMassSpectrum` containers, are supported, also
as Observables for live updates. Negative intensities are drawn below the m/z axis,
with their mass labels below the sticks, a zero line, and unsigned tick labels.

With two spectra, `massspectrum` draws a mirror plot for comparing spectra: `query`
above and `reference` below the m/z axis. The mirror plot is one plot with the options
and live updates of a single spectrum. By default both spectra are scaled so that their
base peaks are 100 % (`normalize=true`); with `normalize=false` the raw intensities are
compared, in the units of `query`. The m/z values, and without normalization also the
intensities, of the two spectra must agree in kind (both unitful or both unitless).
`linecolor` colors the sticks above the axis and `mirror_linecolor` (default `:red`)
those below. To name the spectra, use the axis title and subtitle, for example
`axis=(; title="Sample A", subtitle="Library entry")`; text inside the plot area could
collide with the mass labels.

By default, `autoylimits=true` fits the Y range to the data with room for mass
labels, including after data updates and resizing. Set `autoylimits=false` to leave
Y limits under Makie's ordinary axis controls; for a fixed range, supply
`axis=(; limits=(nothing, (0, 100)))` or use `ylims!` on the returned axis.
`show_mz_labels=false` skips mass-label placement and its extra headroom, useful for
rapidly updated spectra. Spectra sharing an axis share one automatic Y range, so
overlaid spectra stay fully visible.

Plot options can be changed on the returned plot, for example `plot.normalize = false`
or `plot.mz_label_fontsize = 12`, or passed as Observables. Axis labels follow the units
of the data unless set by the caller. Use `figure=(; ...)` and `axis=(; ...)` to
configure the figure and axis. Plot styles include `linecolor`, `mirror_linecolor`,
`linewidth`, `intensity_threshold` (the label threshold), and the `mz_label_*`
attributes.
"""
function massspectrum end

"""
    massspectrum!(axis, mzvalues, intensities; kwargs...)
    massspectrum!(axis, spectrum::AbstractMassSpectrum; kwargs...)
    massspectrum!(axis, query::AbstractMassSpectrum, reference::AbstractMassSpectrum;
                  kwargs...)

Add a mass spectrum, or a mirror plot of two spectra, to an existing Makie axis.
Supports the plot options of [`massspectrum`](@ref), including `autoylimits=false` to
preserve manual Y limits. Axis labels and tick formats already set on `axis` are kept.

To replace the data, update the Observables passed in, or use
`Makie.update!(plot; arg1=new_mzvalues, arg2=new_intensities)` on the returned plot
(for a mirror plot `arg1=new_query, arg2=new_reference`). Updating both arguments
together avoids an intermediate mismatched pair, for example of vectors with different
lengths.
"""
function massspectrum! end
function tictrace end
function tictrace! end

# Unitful extension
function __init__()
    Unitful.register(@__MODULE__)
    Unitful.register(JuChromUnits)
end

end
