module MakieExtension

using Makie
using JuChrom

const ROOT = joinpath(@__DIR__, "..")
include(joinpath(ROOT, "ext", "makie_extensions", "massspectrum.jl"))
include(joinpath(ROOT, "ext", "makie_extensions", "tictrace.jl"))
include(joinpath(ROOT, "ext", "makie_extensions", "retentionmapper.jl"))
include(joinpath(ROOT, "ext", "makie_extensions", "variancemodel.jl"))

end
