import Pkg
function is_included_in_repl()
    # Handle github CI
    if get(ENV, "CI_FAST", "false")=="true"
        return true
    end
    frames = StackTraces.stacktrace()
    # Handle manual include by the user in the REPL
    for frame in frames
        if occursin("start_repl_backend", string(frame.func))
            return true
        end
    end
    return false
end

Pkg.activate(dirname(Base.current_project()))
Pkg.instantiate() # Need this to setup the ODINN env for multiprocessing
if is_included_in_repl()
    # The Project.toml of the test environment to be used when running with include is in a subfolder to avoid that Julia uses this file in test mode
    Pkg.activate(dirname(Base.current_project())*"/test/test_env/")
    Pkg.resolve()
end

if !parse(Bool, get(ENV, "CI", "false"))
    using Revise
end
# Reading and resampling the `thickness_obs` observations needs the Rasters
# extension for ArchGDAL, a test dependency
import ArchGDAL
using Sleipnir
using Sleipnir: Parameters
using Test
using Distributed
using JLD2
using Infiltrator
using CairoMakie
using CSV
using JSON
using Rasters
import NCDatasets
using DimensionalData
using Dates
using DateFormats
using Statistics
using JET
using Aqua

include("iceflow_def.jl")
include("params_construction.jl")
include("glaciers_construction.jl")
include("thickness_construction.jl")
include("surface_velocity.jl")
include("climate.jl")
include("topography_and_inputs.jl")
include("plot_utils.jl")
include("results.jl")
include("laws.jl")
include("misc.jl")
include("Aqua.jl")

# Activate to avoid GKS backend Plot issues in the JupyterHub
ENV["GKSwstype"]="nul"

@testset "Run all tests" begin
    @testset "Constructors" begin
        @testset "Parameters constructors with specified values" params_constructor_specified(save_refs = false)
        @testset "Parameters constructors by default" params_constructor_default(save_refs = false)
        @testset "Glaciers 2D minimalistic constructors" glaciers2D_simple_constructor()
        @testset "Glaciers 2D constructors w/o glathida data" glaciers2D_constructor(
            use_glathida_data = false, save_refs = false)
        @testset "Glaciers 2D constructors w/ glathida data" glaciers2D_constructor(
            use_glathida_data = true, save_refs = false)
        @testset "Glaciers 2D constructors Farinotti19 ice thickness source" glaciers2D_thickness_source(:Farinotti19)
        @testset "Glaciers 2D constructors Millan22 ice thickness source" glaciers2D_thickness_source(:Millan22)
        @testset "Date of the RGI outline" outline_date_test()
        @testset "Dated DEMs of the glacier" surface_data_test()
        @testset "Surface velocity datacube" surface_velocity_data()
        @testset "Thickness data constructor" thickness_construction()
        @testset "Uncertainty of a glathida cell" glathida_sigma()
        @testset "Merge of thickness observations" merge_thickness_data()
        @testset "Thickness observations from thickness_obs" thickness_obs_loader()
        @testset "Thickness observations in initialize_glaciers" thickness_obs_integration()
        @testset "Surface data constructor" surface_construction()
        @testset "Results instantiation w/o velocity datacube" results_default(save_refs = false)
        @testset "Results instantiation w/ velocity datacube" results_default(
            save_refs = false, useDatacube = true)
    end

    @testset "Climate operations" begin
        @testset "Climate downscale (W5E5)" climate_downscale(
            save_refs = false, climate_data_source = :W5E5)
        @testset "Climate downscale (ERA5)" climate_downscale(
            save_refs = false, climate_data_source = :ERA5)
        @testset "Dummy climate" dummy_climate()
        @testset "Winter precipitation factor" winter_prcp_factor_test()
        @testset "Climate window precompute" climate_windows_precompute()
    end

    @testset "Topography and Inputs" begin
        @testset "Topographic inputs and surface computations" topography_and_inputs()
    end

    @testset "Misc" begin
        @testset "Helpers" helpers()
        @testset "Simulation utils" simulation_utils()
        @testset "Results utils" results_utils()
        @testset "Show vector of glaciers" glaciers_vector_show()
        @testset "Glacier grid downscaling" glacier_grid_downscaling()
        @testset "Operations on glacier mask" operations_glacier_mask()
    end

    @testset "Plotting functions" begin
        @testset "Glaciers 2D plots" glaciers2D_plots()
        @testset "Video plot test" make_thickness_video_test()
    end

    @testset "Law" begin
        generate_inputs_testset()
        normalize_law_inputs_testset()
        cache_testset()
        apply_law_testset()
        apply_vjp_law_testset()
    end

    @testset "Aqua" test_Aqua()
end
