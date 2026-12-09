
export Glacier2D, AbstractGlacier, Climate2D, glacier_tspan

"""
    AbstractGlacier

An abstract type representing a glacier. This serves as a base type for different glacier implementations in the `Sleipnir` package.
"""
abstract type AbstractGlacier end

include("../climate/Climate2D.jl")

"""
A mutable struct representing a 2D glacier. Notice that all fields can be empty by
providing `nothing` as the default value.

/!\\ WARNING /!\\ `Glacier` objects should not be constructed
manually, but rather through the `initialize_glaciers` function.

`Glacier2D{F <: AbstractFloat, I <: Integer, CLIM <: Climate2D, THICKDATA <: Union{<:ThicknessData, Nothing}, SURFVELDATA <: Union{<:SurfaceVelocityData, Nothing}, DHDTDATA <: Union{<:DhdtData, Nothing}, SURFELEVDATA <: Union{<:SurfaceElevationData, Nothing}} <: AbstractGlacier`

# Fields

  - `rgi_id::String`: The RGI (Randolph Glacier Inventory) identifier for the glacier.
  - `name::String`: The name of the glacier if available.
  - `climate::CLIM`: The climate data associated with the glacier.
  - `H₀::Matrix{F}`: Initial ice thickness matrix.
  - `H_glathida::Matrix{F}`: Ice thickness matrix from the GLATHIDA dataset.
  - `S::Matrix{F}`: Surface elevation matrix.
  - `B::Matrix{F}`: Bedrock elevation matrix.
  - `V::Matrix{F}`: Ice velocity magnitude matrix.
  - `Vx::Matrix{F}`: Ice velocity in the x-direction matrix.
  - `Vy::Matrix{F}`: Ice velocity in the y-direction matrix.
  - `A::F`: Flow law parameter.
  - `C::F`: Sliding law parameter.
  - `n::F`: Flow law exponent.
  - `p::F`: Power law exponent associated to Weertman sliding law (Power associated to basal drag).
  - `q::F`: Power law exponent associated to Weertman sliding law (Power associated to normal pressure).
  - `slope::Matrix{F}`: Surface slope matrix.
  - `dist_border::Matrix{F}`: Distance to the glacier border matrix.
  - `mask::BitMatrix`: Boolean matrix representing the glacier mask, where true values indicate regions constrained by the mask (i.e., no-ice zones)
  - `mask_loss::BitMatrix`: Boolean matrix representing mask for inversion. Losses used for inversions will only be evaluated withing the mask.
  - `Coords::Dict{String, Vector{Float64}}`: Coordinates dictionary with keys as coordinate names and values as vectors of coordinates.
  - `Δx::F`: Grid spacing in the x-direction.
  - `Δy::F`: Grid spacing in the y-direction.
  - `nx::I`: Number of grid points in the x-direction.
  - `ny::I`: Number of grid points in the y-direction.
  - `cenlon::F`: Longitude of the glacier center.
  - `cenlat::F`: Latitude of the glacier center.
  - `params_projection::Dict{String, Float64}`: Projection parameters that allows mapping the regional grid to global WGS84 coordinates.
  - `thicknessData::THICKDATA`: Thickness data structure that is used to store the reference values.
  - `velocityData::SURFVELDATA`: Surface velocity data structure that is used to store the reference values.
  - `dhdtData::DHDTDATA`: Structure that is used to store the reference values of the mean glacier surface elevation change. The `uncertainty` field on `DhdtData` carries the associated uncertainty (e.g. from Hugonnet et al. 2021).
  - `surfaceElevationData::SURFELEVDATA`: Dated DEMs, used as observations of the surface elevation.
"""
mutable struct Glacier2D{F <: AbstractFloat, I <: Integer, CLIM <: Climate2D,
    THICKDATA <: Union{<:ThicknessData, Nothing},
    SURFVELDATA <: Union{<:SurfaceVelocityData, Nothing},
    DHDTDATA <: Union{<:DhdtData, Nothing},
    SURFELEVDATA <: Union{<:SurfaceElevationData, Nothing}} <: AbstractGlacier
    rgi_id::String
    name::String
    climate::CLIM
    H₀::Matrix{F}
    H_glathida::Matrix{F}
    S::Matrix{F}
    B::Matrix{F}
    V::Matrix{F}
    Vx::Matrix{F}
    Vy::Matrix{F}
    A::F
    C::F
    n::F
    p::F
    q::F
    slope::Matrix{F}
    dist_border::Matrix{F}
    mask::BitMatrix
    mask_loss::BitMatrix
    Coords::Dict{String, Vector{Float64}}
    Δx::F
    Δy::F
    nx::I
    ny::I
    cenlon::F
    cenlat::F
    params_projection::Dict{String, Float64}
    thicknessData::THICKDATA
    velocityData::SURFVELDATA
    dhdtData::DHDTDATA
    surfaceElevationData::SURFELEVDATA
end

"""
    Glacier2D(;
        rgi_id::String = "",
        name::String = "",
        climate::Union{Climate2D, Nothing} = nothing,
        H₀::Matrix{F} = Matrix{Sleipnir.Float}([;;]),
        H_glathida::Matrix{F} = Matrix{Sleipnir.Float}([;;]),
        S::Matrix{F} = Matrix{Sleipnir.Float}([;;]),
        B::Matrix{F} = Matrix{Sleipnir.Float}([;;]),
        V::Matrix{F} = Matrix{Sleipnir.Float}([;;]),
        Vx::Matrix{F} = Matrix{Sleipnir.Float}([;;]),
        Vy::Matrix{F} = Matrix{Sleipnir.Float}([;;]),
        A::F = 0.0,
        C::F = 0.0,
        n::F = 0.0,
        p::F = 0.0,
        q::F = 0.0,
        slope::Matrix{F} = Matrix{Sleipnir.Float}([;;]),
        dist_border::Matrix{F} = Matrix{Sleipnir.Float}([;;]),
        mask::BitMatrix = BitMatrix([;;]),
        mask_loss::BitMatrix = BitMatrix([;;]),
        Coords::Dict{String, Vector{Float64}} = Dict{String, Vector{Float64}}("lon" => [], "lat" => []),
        Δx::F = 0.0,
        Δy::F = 0.0,
        nx::I = 0,
        ny::I = 0,
        cenlon::F = NaN,
        cenlat::F = NaN,
        params_projection::Dict{String, Float64} = Dict{String, Float64}(),
        thicknessData::THICKDATA = nothing,
        velocityData::SURFVELDATA = nothing,
        dhdtData::DHDTDATA = nothing,
        surfaceElevationData::SURFELEVDATA = nothing,
    ) where {
        F <: AbstractFloat,
        I <: Integer,
        THICKDATA <: Union{<: ThicknessData, Nothing},
        SURFVELDATA <: Union{<: SurfaceVelocityData, Nothing},
        DHDTDATA <: Union{<:DhdtData, Nothing},
        SURFELEVDATA <: Union{<:SurfaceElevationData, Nothing},
    }

Constructs a `Glacier2D` object with the given parameters, including default ones.

# Arguments

  - `rgi_id::String`: The RGI identifier for the glacier.
  - `name::String`: The name of the glacier if available.
  - `climate::Union{Climate2D, Nothing}`: The climate data associated with the glacier. Defaults to `nothing` which falls back to `DummyClimate2D()`.
  - `H₀::Matrix{F}`: Initial ice thickness matrix.
  - `H_glathida::Matrix{F}`: Ice thickness matrix from GLATHIDA.
  - `S::Matrix{F}`: Surface elevation matrix.
  - `B::Matrix{F}`: Bed elevation matrix.
  - `V::Matrix{F}`: Ice velocity magnitude matrix.
  - `Vx::Matrix{F}`: Ice velocity in the x-direction matrix.
  - `Vy::Matrix{F}`: Ice velocity in the y-direction matrix.
  - `A::F`: Flow law parameter.
  - `C::F`: Sliding law parameter.
  - `n::F`: Flow law exponent.
  - `p::F`: Power law exponent associated to Weertman sliding law (Power associated to basal drag).
  - `q::F`: Power law exponent associated to Weertman sliding law (Power associated to normal pressure).
  - `slope::Matrix{F}`: Slope matrix.
  - `dist_border::Matrix{F}`: Distance to border matrix.
  - `mask::BitMatrix`: Boolean matrix representing the glacier mask, where true values indicate regions constrained by the mask (i.e., no-ice zones)
  - `mask_loss::BitMatrix`: Boolean matrix representing mask for inversion. Losses used for inversions will only be evaluated withing the mask.
  - `Coords::Dict{String, Vector{Float64}}`: Coordinates dictionary with keys "lon" and "lat".
  - `Δx::F`: Grid spacing in the x-direction.
  - `Δy::F`: Grid spacing in the y-direction.
  - `nx::I`: Number of grid points in the x-direction.
  - `ny::I`: Number of grid points in the y-direction.
  - `cenlon::F`: Central longitude of the glacier.
  - `cenlat::F`: Central latitude of the glacier.
  - `params_projection::Dict{String, Float64}`: Projection parameters that allows mapping the regional grid to global WGS84 coordinates.
  - `thicknessData::THICKDATA`: Thickness data structure that is used to store the reference values.
  - `velocityData::SURFVELDATA`: Surface velocity data structure that is used to store the reference values.
  - `dhdtData::DHDTDATA`: Structure that is used to store the reference values of the mean glacier surface elevation change.
  - `surfaceElevationData::SURFELEVDATA`: Dated DEMs, used as observations of the surface elevation.

# Returns

  - A `Glacier2D` object with the specified parameters.
"""
function Glacier2D(;
        rgi_id::String = "",
        name::String = "",
        climate::Union{Climate2D, Nothing} = nothing,
        H₀::Matrix{F} = Matrix{Sleipnir.Float}(undef, 0, 0),
        H_glathida::Matrix{F} = Matrix{Sleipnir.Float}(undef, 0, 0),
        S::Matrix{F} = Matrix{Sleipnir.Float}(undef, 0, 0),
        B::Matrix{F} = Matrix{Sleipnir.Float}(undef, 0, 0),
        V::Matrix{F} = Matrix{Sleipnir.Float}(undef, 0, 0),
        Vx::Matrix{F} = Matrix{Sleipnir.Float}(undef, 0, 0),
        Vy::Matrix{F} = Matrix{Sleipnir.Float}(undef, 0, 0),
        A::F = 0.0,
        C::F = 0.0,
        n::F = 0.0,
        p::F = 0.0,
        q::F = 0.0,
        slope::Matrix{F} = Matrix{Sleipnir.Float}(undef, 0, 0),
        dist_border::Matrix{F} = Matrix{Sleipnir.Float}(undef, 0, 0),
        mask::BitMatrix = BitMatrix(undef, 0, 0),
        mask_loss::BitMatrix = BitMatrix(undef, 0, 0),
        Coords::Dict{String, Vector{Float64}} = Dict{String, Vector{Float64}}(
            "lon" => [], "lat" => []),
        Δx::F = 0.0,
        Δy::F = 0.0,
        nx::I = 0,
        ny::I = 0,
        cenlon::F = NaN,
        cenlat::F = NaN,
        params_projection::Dict{String, Float64} = Dict{String, Float64}(),
        thicknessData::THICKDATA = nothing,
        velocityData::SURFVELDATA = nothing,
        dhdtData::DHDTDATA = nothing,
        surfaceElevationData::SURFELEVDATA = nothing
) where {
        F <: AbstractFloat,
        I <: Integer,
        THICKDATA <: Union{<:ThicknessData, Nothing},
        SURFVELDATA <: Union{<:SurfaceVelocityData, Nothing},
        DHDTDATA <: Union{<:DhdtData, Nothing},
        SURFELEVDATA <: Union{<:SurfaceElevationData, Nothing}
}
    if isnothing(climate)
        climate = DummyClimate2D()
    end
    return Glacier2D{Sleipnir.Float, Sleipnir.Int, typeof(climate),
        typeof(thicknessData), typeof(velocityData), typeof(dhdtData), typeof(surfaceElevationData)}(
        rgi_id, name, climate, H₀, H_glathida,
        S, B, V, Vx, Vy, A, C, n, p, q,
        slope, dist_border, mask, mask_loss, Coords,
        Δx, Δy, nx, ny,
        cenlon, cenlat, params_projection,
        thicknessData, velocityData, dhdtData, surfaceElevationData
    )
end

"""
    Glacier2D(
        glacier::Glacier2D;
        thicknessData::Union{<: ThicknessData, Nothing} = nothing,
        velocityData::Union{<: SurfaceVelocityData, Nothing} = nothing,
        dhdtData::Union{<: DhdtData, Nothing} = nothing,
        surfaceElevationData::Union{<: SurfaceElevationData, Nothing} = nothing,
    )

Copies a `Glacier2D` object and updates the thickness, surface velocity, elevation change and/or surface elevation data.

# Arguments

  - `glacier::Glacier2D`: The original glacier struct.
  - `thicknessData::Union{<: ThicknessData, Nothing}`: Thickness data structure that is used to store the reference values. Default is `nothing` which keeps the existing thickness data.
  - `velocityData::Union{<: SurfaceVelocityData, Nothing}`: Surface velocity data structure that is used to store the reference values. Default is `nothing` which keeps the existing surface velocity data.
  - `dhdtData::Union{<: DhdtData, Nothing}`: Structure that is used to store the reference values of the mean glacier surface elevation change. Default is `nothing` which keeps the existing mean glacier surface elevation change.
  - `surfaceElevationData::Union{<: SurfaceElevationData, Nothing}`: Dated DEMs. Default is `nothing` which keeps the existing DEMs.

# Returns

  - A `Glacier2D` object that is a copy of the original one with the thickness, surface velocity, elevation change and/or surface elevation data updated.
"""
function Glacier2D(
        glacier::Glacier2D;
        thicknessData::Union{<:ThicknessData, Nothing} = nothing,
        velocityData::Union{<:SurfaceVelocityData, Nothing} = nothing,
        dhdtData::Union{<:DhdtData, Nothing} = nothing,
        surfaceElevationData::Union{<:SurfaceElevationData, Nothing} = nothing
)
    thicknessData = isnothing(thicknessData) ? glacier.thicknessData : thicknessData
    velocityData = isnothing(velocityData) ? glacier.velocityData : velocityData
    dhdtData = isnothing(dhdtData) ? glacier.dhdtData : dhdtData
    surfaceElevationData = isnothing(surfaceElevationData) ? glacier.surfaceElevationData :
                           surfaceElevationData
    return Glacier2D{
        Sleipnir.Float, Sleipnir.Int,
        typeof(glacier.climate), typeof(thicknessData), typeof(velocityData),
        typeof(dhdtData), typeof(surfaceElevationData)
    }(
        glacier.rgi_id, glacier.name, glacier.climate, glacier.H₀, glacier.H_glathida,
        glacier.S, glacier.B, glacier.V, glacier.Vx, glacier.Vy,
        glacier.A, glacier.C, glacier.n, glacier.p, glacier.q,
        glacier.slope, glacier.dist_border, glacier.mask, glacier.mask_loss, glacier.Coords,
        glacier.Δx, glacier.Δy, glacier.nx, glacier.ny,
        glacier.cenlon, glacier.cenlat, glacier.params_projection,
        thicknessData, velocityData, dhdtData, surfaceElevationData
    )
end

"""
    glacier_tspan(simulation, glacier_idx)
    glacier_tspan(params, glacier)

Time window `(t_start, t_end)` simulated for a glacier: the one set for its RGI ID in
`params.simulation.glacier_tspans`, otherwise the global `params.simulation.tspan`.
"""
function glacier_tspan(params::Parameters, glacier::AbstractGlacier)
    get(
        params.simulation.glacier_tspans, glacier.rgi_id, params.simulation.tspan)
end
function glacier_tspan(simulation, glacier_idx::Integer)
    get(
        simulation.parameters.simulation.glacier_tspans,
        simulation.glaciers[glacier_idx].rgi_id, simulation.parameters.simulation.tspan)
end

###############################################
################### UTILS #####################
###############################################

function Base.:(==)(a::Glacier2D, b::Glacier2D)
    a.rgi_id == b.rgi_id && a.name == b.name &&
        a.climate == b.climate &&
        a.H₀ == b.H₀ && a.H_glathida == b.H_glathida && a.S == b.S && a.B == b.B &&
        a.V == b.V &&
        a.A == b.A && a.C == b.C && a.n == b.n && a.p == b.p && a.q == b.q &&
        a.slope == b.slope && a.dist_border == b.dist_border &&
        a.mask == b.mask && a.mask_loss == b.mask_loss &&
        # Coords, cenlon and cenlat are projection-derived and vary slightly across platforms
        safe_approx(a.Coords, b.Coords; rtol = 1e-5) &&
        a.Δx == b.Δx && a.Δy == b.Δy && a.nx == b.nx &&
        a.ny == b.ny &&
        safe_approx(a.cenlon, b.cenlon; rtol = 1e-5) &&
        safe_approx(a.cenlat, b.cenlat; rtol = 1e-5) &&
        a.params_projection == b.params_projection &&
        a.thicknessData == b.thicknessData && a.velocityData == b.velocityData &&
        a.dhdtData == b.dhdtData && a.surfaceElevationData == b.surfaceElevationData
end

function Base.:(≈)(a::Glacier2D, b::Glacier2D)
    a.rgi_id == b.rgi_id && a.name == b.name &&
        a.climate == b.climate &&
        safe_approx(a.H₀, b.H₀) && safe_approx(a.H_glathida, b.H_glathida) &&
        safe_approx(a.S, b.S) && safe_approx(a.B, b.B) && safe_approx(a.V, b.V) &&
        a.A == b.A && a.C == b.C && a.n == b.n && a.p == b.p && a.q == b.q &&
        isapprox(a.slope, b.slope; rtol = 1e-3) &&
        safe_approx(a.dist_border, b.dist_border) &&
        a.mask == b.mask && a.mask_loss == b.mask_loss &&
        safe_approx(a.Coords, b.Coords; rtol = 1e-5) &&
        a.Δx == b.Δx && a.Δy == b.Δy &&
        a.nx == b.nx && a.ny == b.ny &&
        safe_approx(a.cenlon, b.cenlon; rtol = 1e-5) &&
        safe_approx(a.cenlat, b.cenlat; rtol = 1e-5) &&
        safe_approx(a.params_projection, b.params_projection) &&
        safe_approx(a.thicknessData, b.thicknessData) &&
        safe_approx(a.velocityData, b.velocityData) &&
        safe_approx(a.dhdtData, b.dhdtData) &&
        safe_approx(a.surfaceElevationData, b.surfaceElevationData)
end

function diffToDict(a::Glacier2D, b::Glacier2D)
    Dict{Symbol, Bool}(
        :rgi_id => a.rgi_id == b.rgi_id,
        :name => a.name == b.name,
        :climate => a.climate == b.climate,
        :H₀ => a.H₀ == b.H₀,
        :H_glathida => a.H_glathida == b.H_glathida,
        :S => a.S == b.S,
        :B => a.B == b.B,
        :V => a.V == b.V,
        :A => a.A == b.A,
        :C => a.C == b.C,
        :n => a.n == b.n,
        :p => a.p == b.p,
        :q => a.q == b.q,
        :slope => a.slope == b.slope,
        :dist_border => a.dist_border == b.dist_border,
        :mask => a.mask == b.mask,
        :mask_loss => a.mask_loss == b.mask_loss,
        :Coords => safe_approx(a.Coords, b.Coords; rtol = 1e-5),
        :Δx => a.Δx == b.Δx,
        :Δy => a.Δy == b.Δy,
        :nx => a.nx == b.nx,
        :ny => a.ny == b.ny,
        :cenlon => safe_approx(a.cenlon, b.cenlon; rtol = 1e-5),
        :cenlat => safe_approx(a.cenlat, b.cenlat; rtol = 1e-5),
        :params_projection => a.params_projection == b.params_projection,
        :thicknessData => a.thicknessData == b.thicknessData,
        :velocityData => a.velocityData == b.velocityData,
        :dhdtData => a.dhdtData == b.dhdtData,
        :surfaceElevationData => a.surfaceElevationData == b.surfaceElevationData
    )
end

# Display setup
Base.show(io::IO, type::MIME"text/plain", glacier::Glacier2D) = Base.show(io, glacier)
function Base.show(io::IO, glacier::Glacier2D)
    validGrid = !isnothing(glacier.H₀) && length(glacier.H₀) > 0
    # Draw an image of the glacier, only in terminals with colors
    if validGrid && get(io, :color, false)
        H = round.(255 * glacier.H₀ / maximum(glacier.H₀))
        colordepth = lowercase(get(ENV, "COLORTERM", "")) in ("24bit", "truecolor") ?
                     XTermColors.TermColor24bit() : XTermColors.TermColor8bit()
        # trail_nl: always end the image with a new line. Without it, XTermColors
        # skips the last new line when the image has an odd number of rows.
        XTermColors.ascii_show(io, Gray.(Int.(H') / 255), colordepth; trail_nl = true)
    end

    print(io, "Glacier2D ")
    strName = glacier.name == "" ? "" : " ($(glacier.name))"
    printstyled(io, "$(glacier.rgi_id)$(strName)"; color = :yellow)
    print(io, " with a ")
    printstyled(io, "$(glacier.nx)x$(glacier.ny)"; color = :red)
    print(io, " grid ")
    printstyled(io, "(Δx=$(glacier.Δx), Δy=$(glacier.Δy))"; color = :red)
    println(io, "")
    if !isnothing(glacier.cenlat) & !isnothing(glacier.cenlon)
        print(io, "at position ")
        printstyled(
            io, "($(round(glacier.cenlat;digits=6))°, $(round(glacier.cenlon;digits=6))°)";
            color = :green)
    else
        print(io, "at undefined location")
    end
    if size(glacier.H_glathida) == (0, 0)
        printstyled(io, "   w/o"; color = :red)
    else
        printstyled(io, "   w/"; color = :blue)
    end
    println(io, " glathida elevation")

    if validGrid
        print(io, "Min,mean,max bedrock elevation S : ")
        printstyled(io,
            "$(round(minimum(glacier.S[glacier.H₀.>0]);digits=1)) $(round(mean(glacier.S[glacier.H₀.>0]);digits=1)) $(round(maximum(glacier.S[glacier.H₀.>0]);digits=1))\n";
            color = :blue)
        print(io, "Mean,max ice thickness H₀ : ")
        printstyled(io,
            "$(round(mean(glacier.H₀[glacier.H₀.>0]);digits=1)) $(round(maximum(glacier.H₀[glacier.H₀.>0]);digits=1))\n";
            color = :blue)
    end

    print(io, "A = ")
    printstyled(io, @sprintf("%.3e", glacier.A); color = :blue)
    print(io, "  C = ")
    printstyled(io, glacier.C; color = :blue)
    print(io, "  n = ")
    printstyled(io, glacier.n; color = :blue)
    print(io, "  p = ")
    printstyled(io, glacier.p; color = :blue)
    print(io, "  q = ")
    printstyled(io, glacier.q; color = :blue)

    if isnothing(glacier.thicknessData)
        printstyled(io, "\nw/o"; color = :red)
    else
        printstyled(io, "\nw/"; color = :blue)
    end
    print(io, " thickness data  ")
    if isnothing(glacier.velocityData)
        printstyled(io, "   w/o"; color = :red)
    else
        printstyled(io, "   w/"; color = :blue)
    end
    print(io, " velocity data")
    if isnothing(glacier.dhdtData)
        printstyled(io, "   w/o"; color = :red)
    else
        printstyled(io, "   w/"; color = :blue)
    end
    print(io, " dhdt data")
    if isnothing(glacier.surfaceElevationData)
        printstyled(io, "   w/o"; color = :red)
    else
        printstyled(io, "   w/"; color = :blue)
    end
    print(io, " surface data")
end

# Vectorial form
# If you don't understand what's going on below, refer to https://discourse.julialang.org/t/improving-doc-for-display-print-show-repr/69124/3
function Base.show(io::IO, type::MIME"text/plain", glaciers::Vector{<:AbstractGlacier})
    Base.show(io, glaciers)
end
function Base.show(io::IO, glaciers::Vector{<:AbstractGlacier})
    len = length(glaciers)
    print(io, "$(len)-element Vector{$(Base.unwrap_unionall(eltype(glaciers)).name.wrapper)}")
    try
        regions = counter([split(split(glacier.rgi_id, "-")[2], ".")[1]
                           for glacier in glaciers])
        regionsFormatted = ["$(k[1]) (x$(k[2]))" for k in regions]
        println(io, " distributed over regions $(join(regionsFormatted, ", "))")
    catch
        println(io, " distributed over undefined regions")
    end
    if len > 5
        print(io, join([glacier.rgi_id for glacier in glaciers[1:2]], " "))
        print(io, " ... ")
        println(io, join([glacier.rgi_id for glacier in glaciers[(len - 1):len]], " "))
    else
        println(io, join([glacier.rgi_id for glacier in glaciers], " "))
    end
end
