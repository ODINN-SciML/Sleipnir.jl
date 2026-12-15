__precompile__() # this module is safe to precompile
module Sleipnir

# ##############################################
# ###########       PACKAGES     ##############
# ##############################################

using Base: @kwdef
using Infiltrator
import Pkg
using Pkg.Artifacts
using JLD2
using Distributed
using Statistics, NaNStatistics
using CairoMakie
using Observables
import Contour
using HDF5
using ComponentArrays
using Rasters
using CSV
using CRC32c: crc32c # Checksum of the thickness_obs files
using DataFrames: DataFrame, subset, ByRow # Some of the exported bindings conflict with Rasters
using JSON
import NCDatasets
using Unitful: m, rad, °
using CoordRefSystems
using Dates, DateFormats
using DataStructures
using ImageCore
import XTermColors # Draws the glacier image in the terminal (we do not use ImageInTerminal, it breaks the Makie display)
using Printf
using CFTime
using MLStyle
using FFTW
using Missings
using Zygote # To skip some lines in Sleipnir/src/simulations/results/results_utils.jl that causes an error with SciMLSensitivity

# Local meshgrid replacement (formerly from GR)
meshgrid(x, y) = (repeat(x, 1, length(y)), repeat(y', length(x), 1))

##############################################
############    PARAMETERS     ###############
##############################################

const src_dir::String = dirname(@__FILE__)
const global root_dir::String = joinpath(src_dir, "..")
const doublePrec::Bool = parse(Bool, get(ENV, "ODINN_DOUBLE_PREC", "true"))
const Float = doublePrec ? Float64 : Float32
const Int = doublePrec ? Int64 : Int32
if !doublePrec
    @warn "Double precision is disabled"
end

##############################################
##########  SLEIPNIR LIBRARIES  ##############
##############################################

include(src_dir*"/setup/config.jl")

# Time utils shared across the package
include(src_dir*"/utils/dates_utils.jl")

# Anything related to managing glacier data used for data assimilation
include(src_dir*"/glaciers/data/Data.jl")

# All parameters needed for the models
include(src_dir*"/parameters/Parameters.jl")

# Anything related to managing glacier topographical and climate variables
include(src_dir*"/glaciers/glacier/Glacier.jl")

# The utils of surface velocity data, glaciers and climate need the struct to be already
# defined since they depend on each other. This is why we import them afterwards
include(src_dir*"/glaciers/data/SurfaceVelocityData_utils.jl")
include(src_dir*"/glaciers/data/SurfaceVelocityMapping_utils.jl")
include(src_dir*"/glaciers/glacier/glacier2D_topography.jl")
include(src_dir*"/glaciers/glacier/glacier2D_projection.jl")
include(src_dir*"/glaciers/glacier/glacier2D_geodata.jl")
include(src_dir*"/glaciers/glacier/glacier2D_utils.jl")
include(src_dir*"/glaciers/climate/climate2D_utils.jl")

# All structures and functions related to ODINN models
include(src_dir*"/models/Model.jl")

# Everything related to running simulations in ODINN
include(src_dir*"/simulations/Simulation.jl")
# Law interface and utils
include(src_dir*"/laws/GenInput.jl")
include(src_dir*"/laws/Inputs.jl")
include(src_dir*"/laws/Cache.jl")
include(src_dir*"/laws/AbstractLaw.jl")
include(src_dir*"/laws/VJP.jl")
include(src_dir*"/laws/Law.jl")

# Fake data used in the tests
include(src_dir*"/data/surface_velocity.jl")

# Abstract loss definition
include(src_dir*"/losses/Losses.jl")

##############################################
#######    PRE-LOADED VARIABLES     ##########
##############################################

end # module
