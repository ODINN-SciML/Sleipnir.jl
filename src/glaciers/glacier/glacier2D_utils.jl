
export initialize_glaciers
export glacierName
export farinotti19_thickness, millan22_thickness, outline_date
export observations, align_start!, check_glacier_tspans

###############################################################
########  GLACIER INITIALIZATION  ############################
###############################################################

"""
    initialize_glaciers(
        rgi_ids::Vector{String},
        params::Parameters;
        velocityDatacubes::Union{Dict{String, String}, Dict{String, RasterStack}}=Dict(),
    )

Initialize glaciers based on provided RGI IDs and parameters.

# Arguments

  - `rgi_ids::Vector{String}`: A vector of RGI IDs representing the glaciers to be initialized.
  - `params::Parameters`: A `Parameters` object containing simulation parameters.
  - `velocityDatacubes::Union{Dict{String, String}, Dict{String, RasterStack}}`: A dictionary that provides for each RGI ID either the path to the datacube or the `RasterStack` with velocity data.

# Returns

  - `glaciers::Vector{Glacier2D}`: A vector of initialized `Glacier2D` objects.

# Description

This function performs the following steps:

 1. Generates a file for missing glaciers if it does not already exist.
 2. Filters out missing glaciers from the provided RGI IDs.
 3. Generates raw climate data for the glaciers if necessary.
 4. Initializes the glaciers using the provided RGI IDs and parameters.
 5. If `use_glathida_data` is enabled in the simulation parameters, assigns all the available ice thickness observations to the glaciers: the GlaThiDa dated survey campaigns and the `thickness_obs` observations, merged into `thicknessData` (one map and one date for each observation) and, for older code, the map of all the GlaThiDa dates averaged in `H_glathida`. The `thickness_obs` observations are read with `pmap`: with multiprocessing enabled, every worker must load ArchGDAL too, with `@everywhere import ArchGDAL`, because the Rasters extension loads only in the processes that import it.

# Errors

  - Throws an error if none of the provided RGI IDs have ice thickness observations (GlaThiDa data or `thickness_obs` observations).

# Warnings

  - Issues a warning if not all glaciers have ice thickness observations available.

# Example

```julia
# We declare a list of glaciers to be initialized with their RGI IDs
rgi_ids = ["RGI60-11.03638", "RGI60-11.01450", "RGI60-11.02346", "RGI60-08.00203"]
# We initialize those glaciers based on the RGI IDs and the parameters we previously specified
glaciers = initialize_glaciers(rgi_ids, params)
```
"""
function initialize_glaciers(
        rgi_ids::Vector{String},
        params::Parameters;
        velocityDatacubes::Union{
            Dict{String, String},
            Dict{String, Vector{String}},
            Dict{String, <:RasterStack},
            Dict{String, Vector{<:RasterStack}}
        } = Dict{String, String}(),
        velocityFlag::Union{String, <: RasterStack, Nothing} = nothing
)
    if params.simulation.catch_errors
        # Generate missing glaciers file
        missing_glaciers_path = joinpath(params.simulation.working_dir, "data")
        if !isdir(missing_glaciers_path)
            mkdir(missing_glaciers_path)
        end

        if !isfile(joinpath(params.simulation.working_dir, "data/missing_glaciers.jld2"))
            missing_glaciers = Vector([])
            jldsave(joinpath(params.simulation.working_dir, "data/missing_glaciers.jld2");
                missing_glaciers)
        end
    end
    filter_missing_glaciers!(rgi_ids, params)

    # Generate raw climate data if necessary
    if params.simulation.test_mode
        # Avoid GitHub CI issue
        map((rgi_id) -> generate_raw_climate_files(rgi_id, params.simulation), rgi_ids)
    else
        pmap((rgi_id) -> generate_raw_climate_files(rgi_id, params.simulation), rgi_ids)
    end

    glaciers = pmap(
        (rgi_id) -> initialize_glacier(
            rgi_id,
            params;
            velocityDatacubes = velocityDatacubes,
            velocityFlag = velocityFlag
        ),
        rgi_ids
    )

    if params.simulation.use_glathida_data

        # Observations of the `thickness_obs/` folder of each glacier (`nothing` if none)
        extra_obs = pmap(g -> thickness_obs_series(g, params), glaciers)
        extra = Dict(g.rgi_id => series for (g, series) in zip(glaciers, extra_obs))

        # Obtain H_glathida values for the valid RGI IDs. Only the glaciers with no
        # observation at all (GlaThiDa or `thickness_obs`) are removed
        H_glathida_values,
        valid_glaciers = get_glathida!(
            glaciers, params; keep_glacier = g -> !isnothing(extra[g.rgi_id]))
        valid_rgi_ids = [glacier.rgi_id for glacier in valid_glaciers]

        if isempty(valid_rgi_ids)
            error("None of the provided RGI IDs have ice thickness observations. Requested RGI IDs: $(rgi_ids). Check that the IDs have matching records in the GlaThiDa dataset or in a thickness_obs/ folder.")
        end

        if length(valid_rgi_ids) < length(rgi_ids)
            @warn "Not all glaciers have ice thickness observations available."
        end

        # Create a mapping from RGI ID to H_glathida value
        rgi_to_H_glathida = Dict(zip(valid_rgi_ids, H_glathida_values))

        # A glacier kept only for its `thickness_obs` has no GlaThiDa campaign, and
        # H_glathida keeps its default value
        glaciers = map(valid_glaciers) do glacier
            H_glathida = rgi_to_H_glathida[glacier.rgi_id]
            has_glathida = any(!=(0.0), H_glathida)
            if has_glathida
                glacier.H_glathida = H_glathida
            end
            series = has_glathida ? glathida_thickness_series(glacier, params) : nothing
            Glacier2D(glacier; thicknessData = _merge_thickness(series, extra[glacier.rgi_id]))
        end
    end

    return glaciers
end

"""
    initialize_glacier(rgi_id::String, parameters::Parameters; smoothing=false)

Initialize a glacier with the given RGI ID and parameters.

# Arguments

  - `rgi_id::String`: The RGI (Randolph Glacier Inventory) ID of the glacier.
  - `parameters::Parameters`: A struct containing various parameters required for initialization.
  - `smoothing::Bool`: Optional. If `true`, apply smoothing to the initial topography. Default is `false`.
  - `masking::Union{Int, Nothing, Matrix}`: Type of mask applied to the glacier to determine regions with no ice.
  - `velocityDatacubes::Union{Dict{String, String}, Dict{String, RasterStack}}`: A dictionary that provides for each RGI ID either the path to the datacube or the `RasterStack` with velocity data.

# Returns

  - `glacier`: An initialized glacier object containing the initial topography and climate data.
"""
function initialize_glacier(
        rgi_id::String,
        parameters::Parameters;
        smoothing::Bool = false,
        masking::Union{Int, Nothing, Matrix} = 2,
        velocityDatacubes::Union{
            Dict{String, String},
            Dict{String, Vector{String}},
            Dict{String, <: RasterStack},
            Dict{String, Vector{<:RasterStack}}
        } = Dict{String, String}(),
        velocityFlag::Union{String, <: RasterStack, Nothing} = nothing
)
    # Build glacier and its associated climate
    glacier = Glacier2D(rgi_id, parameters; masking = masking, smoothing = smoothing)

    if get(velocityDatacubes, glacier.rgi_id, "") != ""
        mapping = parameters.simulation.mapping
        datacubes = velocityDatacubes[glacier.rgi_id]
        refVelocity = if typeof(datacubes) <: Vector
            refVelocities = map(
                datacube -> initialize_surfacevelocitydata(
                    datacube;
                    glacier = glacier,
                    mapping = mapping,
                    flag = velocityFlag
                ),
                datacubes
            )
            # Combine velocity data with unique datetime
            combine_velocity_data(refVelocities; merge = true)
        else
            # Note: we don't merge data here based on unique date
            initialize_surfacevelocitydata(
                datacubes;
                glacier = glacier,
                mapping = mapping,
                flag = velocityFlag
            )
        end
        # Rebuild glacier since we cannot change type of `glacier.velocityData`
        glacier = Glacier2D(
            glacier,
            velocityData = refVelocity
        )
    end

    return glacier
end

function convertRasterStackToFloat64(rs::RasterStack)
    layerNames = names(rs)
    newlayers = [Missing <: eltype(rs[n].data) ?
                 rebuild(rs[n]; data = passmissing(Float64).(parent(rs[n])), missingval = missing) :
                 Float64.(rs[n])
                 for n in layerNames]
    return RasterStack(
        NamedTuple{Tuple(layerNames)}(newlayers),
        metadata = metadata(rs)
    )
end

# Millan22 layer on the glacier grid: masked to the glacier, and averaged by blocks when
# `gridScalingFactor > 1`
function _process_Millan22_layer(params, glacier_gd, layer::Symbol)
    data = replace(glacier_gd[layer].data, missing => 0.0)
    mask = glacier_gd.glacier_mask.data .== 1
    n = params.simulation.gridScalingFactor
    n > 1 && return block_average_pad_edge_masked(data, mask, n; empty_value = 0.0)
    data = ifelse.(mask, data, 0.0)
    fillNaN!(data)
    return data
end

function _process_Millan22_velocities(params, glacier_gd)
    Vx = _process_Millan22_layer(params, glacier_gd, :millan_vx)
    Vy = _process_Millan22_layer(params, glacier_gd, :millan_vy)
    V = params.simulation.gridScalingFactor > 1 ? (Vx .^ 2 + Vy .^ 2) .^ (0.5) :
        _process_Millan22_layer(params, glacier_gd, :millan_v)
    # Positive `vy` goes along the increasing matrix index (see `SurfaceVelocityData`), while
    # Millan22 is positive to the north: flip it when the y axis of the grid points south
    # (the x axis of the OGGM grids always increases, so `vx` needs no flip)
    y = dims(glacier_gd, 2).val
    if first(y) > last(y)
        Vy = .-Vy
    end
    return V, Vx, Vy
end

# Dated DEMs of `gridded_data.nc` (see Gungnir): `topo` when its date is known, and the
# Copernicus DEM on the cells measured by TanDEM-X (the other cells have no error, nor date)
function _surface_data(params, glacier_gd)
    n = params.simulation.gridScalingFactor
    # The cells without value (NaN) must not make NaN the whole block: average the valid ones
    function grid(a)
        n > 1 || return a
        valid = BitMatrix(isfinite.(a))
        return block_average_pad_edge_masked(ifelse.(valid, a, zero(eltype(a))), valid, n)
    end
    layer(name) = Matrix{Sleipnir.Float}(replace(glacier_gd[name].data, missing => NaN))
    t, S, σ = Sleipnir.Float[], Matrix{Sleipnir.Float}[], Matrix{Sleipnir.Float}[]
    date = get(metadata(glacier_gd[:topo]), "date", nothing)
    if !isnothing(date)
        push!(t, Sleipnir.Float(date))
        push!(S, grid(layer(:topo)))
        push!(σ, zero(S[end]))
    end
    if :topo_copdem90_date in keys(glacier_gd)
        dates = layer(:topo_copdem90_date)
        on_glacier = (glacier_gd.glacier_mask.data .== 1) .& isfinite.(dates)
        if any(on_glacier)
            σ_copdem = layer(:topo_copdem90_err)
            push!(t, mean(dates[on_glacier]))
            push!(S, grid(ifelse.(isfinite.(σ_copdem), layer(:topo_copdem90), NaN)))
            push!(σ, grid(σ_copdem))
        end
    end
    return isempty(t) ? nothing : SurfaceElevationData(; t, S, σ)
end

function _build_glacier(params, glacier_gd, masking, masking_loss, glacier_grid, H₀, rgi_id)
    # We filter glacier borders in high elevations to avoid overflow problems
    dist_border::Matrix{Sleipnir.Float} = glacier_gd.dis_from_border.data
    if params.simulation.gridScalingFactor > 1
        # Note: this is not mathematically correct and this should be fixed in the future, however since this option is used only in the tests it isn't critical
        dist_border = block_average_pad_edge(
            dist_border, params.simulation.gridScalingFactor)
    end

    # Define mask where ice is constrained to be zero
    mask = @match masking begin
        ::Nothing => falses(size(H₀)...)
        ::Int => is_in_glacier(H₀, -masking)
        ::BitMatrix => masking
    end

    # Define mask where losses used for inversion will be evaluated
    mask_loss = @match masking_loss begin
        ::Nothing => falses(size(H₀)...)
        ::Int => is_in_glacier(H₀, masking_loss)
        ::BitMatrix => masking_loss
    end

    nx, ny = params.simulation.gridScalingFactor > 1 ? size(H₀) : glacier_grid["nxny"]

    # Mercator Projection
    params_projection::Dict{String, Float64} = parse_proj(glacier_grid["proj"])
    transform(X,
        Y) = UTMercator(
        X, Y;
        k = params_projection["k"],
        cenlon = params_projection["lon_0"], cenlat = params_projection["lat_0"],
        x0 = params_projection["x_0"], y0 = params_projection["y_0"]
    )
    easting = dims(glacier_gd, 1).val
    northing = dims(glacier_gd, 2).val
    latitudes = map(x -> x.lat.val, transform.(Ref(mean(easting)), northing))
    longitudes = map(x -> x.lon.val, transform.(easting, Ref(mean(northing))))
    cenlon::Sleipnir.Float = longitudes[Int(round(nx/2))]
    cenlat::Sleipnir.Float = latitudes[Int(round(ny/2))]
    if maximum(abs.(latitudes)) > 80
        @warn "Mercator projection can fail in high-latitude regions. You glacier includes latitudes larger than 80°."
    end

    S::Matrix{Sleipnir.Float} = glacier_gd.topo.data
    if params.simulation.gridScalingFactor > 1
        S = block_average_pad_edge(S, params.simulation.gridScalingFactor)
        longitudes = longitudes[begin:params.simulation.gridScalingFactor:end]
        latitudes = latitudes[begin:params.simulation.gridScalingFactor:end]
    end
    B = S .- H₀ # bedrock

    Coords = Dict{String, Vector{Float64}}("lon" => longitudes, "lat" => latitudes)

    if params.simulation.use_velocities
        V, Vx, Vy = _process_Millan22_velocities(params, glacier_gd)
    else
        V = zeros(Sleipnir.Float, size(H₀))
        Vx = zeros(Sleipnir.Float, size(H₀))
        Vy = zeros(Sleipnir.Float, size(H₀))
    end
    loss_needs_Millan22 = if isnothing(params.UDE)
        false
    else
        velocityProduct(params.UDE.empirical_loss_function) == :Millan22
    end
    if params.simulation.velocity_product == :Millan22 || loss_needs_Millan22
        MILLAN22_DATE1 = Dates.DateTime(2017, 1, 1)
        MILLAN22_DATE2 = Dates.DateTime(2018, 1, 1)

        delta = MILLAN22_DATE2 - MILLAN22_DATE1
        date_mean = MILLAN22_DATE1 + Dates.Millisecond(div(Dates.value(delta), 2))

        # `vabs_error` has one value per acquisition: the mean error over the ice. The error
        # layers are only in `gridded_data.nc` files made with `add_error = True`
        has_error = params.simulation.use_velocities &&
                    :millan_err_vx in keys(glacier_gd) &&
                    :millan_err_vy in keys(glacier_gd)
        vabs_error = if has_error
            err_V = hypot.(_process_Millan22_layer(params, glacier_gd, :millan_err_vx),
                _process_Millan22_layer(params, glacier_gd, :millan_err_vy))
            [mean(filter(isfinite, err_V[H₀ .> 0]))]
        else
            nothing
        end

        velocityData = SurfaceVelocityData(
            date = [date_mean],
            date1 = [MILLAN22_DATE1],
            date2 = [MILLAN22_DATE2],
            vx = [Vx],
            vy = [Vy],
            vabs = [V],
            vabs_error = vabs_error,
            isGridGlacierAligned = true
        )
    else
        velocityData = nothing
    end
    Δx::Sleipnir.Float = abs.(glacier_grid["dxdy"][1])
    Δy::Sleipnir.Float = abs.(glacier_grid["dxdy"][2])
    if params.simulation.gridScalingFactor > 1
        Δx *= params.simulation.gridScalingFactor
        Δy *= params.simulation.gridScalingFactor
    end
    # Local slope based on smoothed topography
    slope::Matrix{Sleipnir.Float} = glacier_gd.slope.data
    name = get(get_rgi_names(), rgi_id, "")

    # Initialize glacier climate
    climate = Climate2D(rgi_id, params, S, Coords)
    dhdt_data = _default_hugonnet_dhdt(rgi_id)

    return Glacier2D(
        rgi_id = rgi_id,
        name = name,
        climate = climate,
        H₀ = H₀, S = S, B = B, V = V, Vx = Vx, Vy = Vy,
        A = Sleipnir.Float(4e-17), C = Sleipnir.Float(0.0),
        n = Sleipnir.Float(3.0), p = Sleipnir.Float(3.0), q = Sleipnir.Float(2.0),
        slope = slope, dist_border = dist_border,
        mask = mask, mask_loss = mask_loss,
        Coords = Coords, Δx = Δx, Δy = Δy, nx = nx, ny = ny,
        cenlon = cenlon, cenlat = cenlat,
        params_projection = params_projection,
        velocityData = velocityData,
        dhdtData = dhdt_data,
        surfaceElevationData = _surface_data(params, glacier_gd)
    )
end

function farinotti19_thickness(rgi_id::String, params::Parameters)
    rgi_path = joinpath(prepro_dir(), params.simulation.rgi_paths[rgi_id])
    glacier_gd = RasterStack(joinpath(rgi_path, "gridded_data.nc"))
    if Sleipnir.doublePrec
        glacier_gd = convertRasterStackToFloat64(glacier_gd)
    end
    return farinotti19_thickness(glacier_gd)
end
function farinotti19_thickness(glacier_gd::RasterStack)
    return Sleipnir.Float.(ifelse.(
        glacier_gd.glacier_mask.data .== 1, replace(glacier_gd.consensus_ice_thickness.data, missing => 0.0), 0.0))
end
function millan22_thickness(rgi_id::String, params::Parameters)
    rgi_path = joinpath(prepro_dir(), params.simulation.rgi_paths[rgi_id])
    glacier_gd = RasterStack(joinpath(rgi_path, "gridded_data.nc"))
    if Sleipnir.doublePrec
        glacier_gd = convertRasterStackToFloat64(glacier_gd)
    end
    return millan22_thickness(glacier_gd)
end
function millan22_thickness(glacier_gd::RasterStack)
    return Sleipnir.Float.(ifelse.(
        glacier_gd.glacier_mask.data .== 1, replace(glacier_gd.millan_ice_thickness.data, missing => 0.0), 0.0))
end

"""
    outline_date(rgi_id::String, params::Parameters)
    outline_date(glacier_gd::RasterStack)

Date (decimal year) of the RGI outline of a glacier, or `nothing` if it is not known. Gungnir
writes it as the attribute `date` of `glacier_mask` in `gridded_data.nc`. The RGI ID must be in
`params.simulation.rgi_paths`.
"""
function outline_date(rgi_id::String, params::Parameters)
    rgi_path = joinpath(prepro_dir(), params.simulation.rgi_paths[rgi_id])
    return outline_date(RasterStack(joinpath(rgi_path, "gridded_data.nc")))
end
function outline_date(glacier_gd::RasterStack)
    date = get(metadata(glacier_gd[:glacier_mask]), "date", nothing)
    return isnothing(date) ? nothing : Sleipnir.Float(date)
end

"""
    Glacier2D(
        rgi_id::String,
        params::Parameters;
        masking::Union{Int, Nothing, BitMatrix} = 2,
        smoothing=false
    )

Build glacier object for a given RGI ID and parameters.

# Arguments

  - `rgi_id::String`: The RGI ID of the glacier.

  - `params::Parameters`: A `Parameters` object containing simulation parameters.

  - `masking::Union{Int, Nothing, BitMatrix}`: Type of mask applied to the glacier to determine regions with no ice.

      + When `masking` is an `Int`, the mask is based on the initial ice thickness `H₀` and it is set to true for
        pixels outside at a distance of the glacier borders greater than the value of `masking`.
      + When `masking` is set to `nothing`, the mask is set to a `BitMatrix` full of falses.
      + When `masking` is a `BitMatrix`, this matrix is used for the mask.
        Defaults to `2`.

  - `smoothing::Bool=false`: Optional; whether to apply smoothing to the initial ice thickness. Default is `false`.

  - `test::Bool=false`: Optional; test flag. Default is `false`.

# Returns

  - `glacier::Glacier2D`: A `Glacier2D` object initialized with the glacier data.

# Description

This function loads and initializes the glacier data for a given RGI ID. It retrieves the initial ice thickness conditions based on the specified source in the parameters, applies optional smoothing, and initializes the glacier's topographical and velocity data. The function also handles Mercator projection for the glacier coordinates and filters glacier borders in high elevations to avoid overflow problems.

# Notes

  - The function reverses the matrices for ice thickness, bedrock, and other data to match the required orientation.
  - If the Mercator projection includes latitudes larger than 80°, a warning is issued.
  - If the glacier data is missing, the function updates a list of missing glaciers and issues a warning.
"""
function Glacier2D(
        rgi_id::String,
        params::Parameters;
        masking::Union{Int, Nothing, BitMatrix} = 2,
        masking_loss::Union{Int, Nothing, BitMatrix} = 0,
        smoothing = false
)

    # Load glacier gridded data
    F = Sleipnir.Float
    rgi_path = joinpath(prepro_dir(), params.simulation.rgi_paths[rgi_id])
    glacier_gd = RasterStack(joinpath(rgi_path, "gridded_data.nc"))
    if Sleipnir.doublePrec
        glacier_gd = convertRasterStackToFloat64(glacier_gd)
    end
    glacier_grid = JSON.parsefile(joinpath(rgi_path, "glacier_grid.json"))
    # Retrieve initial conditions from OGGM
    # initial ice thickness conditions for forward model
    if params.simulation.ice_thickness_source == :Millan22 &&
       params.simulation.use_velocities
        H₀ = millan22_thickness(glacier_gd)
    elseif params.simulation.ice_thickness_source == :Farinotti19
        H₀ = farinotti19_thickness(glacier_gd)
    end
    fillNaN!(H₀) # Fill NaNs with 0s to have real boundary conditions
    if smoothing
        println("Smoothing is being applied to initial condition.")
        smooth!(H₀)  # Smooth initial ice thickness to help the solver
    end
    if params.simulation.gridScalingFactor > 1
        H₀ = block_average_pad_edge(H₀, params.simulation.gridScalingFactor)
    end

    if params.simulation.catch_errors
        try
            return _build_glacier(
                params, glacier_gd, masking, masking_loss, glacier_grid, H₀, rgi_id)

        catch error
            @show error
            missing_glaciers = load(joinpath(
                params.simulation.working_dir, "data/missing_glaciers.jld2"))["missing_glaciers"]
            push!(missing_glaciers, rgi_id)
            jldsave(joinpath(params.simulation.working_dir, "data/missing_glaciers.jld2");
                missing_glaciers)
            @warn "Glacier without data: $rgi_id. Updating list of missing glaciers. Please try again."
        end
    else
        return _build_glacier(
            params, glacier_gd, masking, masking_loss, glacier_grid, H₀, rgi_id)
    end
end

"""
    filter_missing_glaciers!(rgi_ids::Vector{String}, params::Parameters)

Filter out glaciers that cannot be processed from the given list of RGI IDs.

# Arguments

  - `rgi_ids::Vector{String}`: A vector of RGI IDs representing glaciers.
  - `params::Parameters`: A `Parameters` object containing simulation parameters.

# Description

This function filters out glaciers from the provided `rgi_ids` list based on two criteria:

 1. Glaciers that are marked as level 2 in the RGI statistics CSV file.
 2. Glaciers listed in the `missing_glaciers.jld2` file located in the `params.simulation.working_dir` directory.

# Notes

# TODO: see if this is necessary, otherwise remove

  - The RGI statistics CSV file is downloaded from a remote server.
  - If the `missing_glaciers.jld2` file is not available, a warning is logged and the function skips this filtering step.    # Check which glaciers we can actually process # TODO: see if this is necessary, otherwise remove
"""
function filter_missing_glaciers!(rgi_ids::Vector{String}, params::Parameters) # TODO: see if this is necessary, otherwise remove

    # Check which glaciers we can actually process
    pathCsv = joinpath(artifact"rgi62_stats", "rgi62_stats.csv")
    rgi_stats = CSV.File(pathCsv)

    # Remove level 2 glaciers
    for rgi_id in rgi_ids
        if rgi_stats.Connect[rgi_stats.RGIId .== rgi_id] == 2
            @warn "Filtering glacier $rgi_id..."
            deleteat!(rgi_ids, rgi_ids .== rgi_id)
        end
    end

    if params.simulation.catch_errors
        try
            missing_glaciers = load(joinpath(
                params.simulation.working_dir, "data/missing_glaciers.jld2"))["missing_glaciers"]
            for missing_glacier in missing_glaciers
                deleteat!(rgi_ids, findall(x->x == missing_glacier, rgi_ids))
            end
            if length(missing_glaciers) > 0
                @info "Filtering out these glaciers from RGI ID list: $missing_glaciers"
            end
        catch error
            @warn "$error: No missing_glaciers.jld file available. Skipping..."
        end
    end
end

"""
    glacierName(rgi_id::String)
    glacierName(rgi_ids::Vector{String})

Returns the name(s) of one or multiple glaciers based the given RGI ID(s).
It uses the `rgi62_stats.csv` file from OGGM.
"""
function glacierName(rgi_id::String)
    return glacierName([rgi_id])[1]
end
function glacierName(rgi_ids::Vector{String})
    pathCsv = joinpath(artifact"rgi62_stats", "rgi62_stats.csv")
    rgi_stats = CSV.File(pathCsv)
    return [glacierName(rgi_id, rgi_stats) for rgi_id in rgi_ids]
end
function glacierName(rgi_id::String, rgi_stats)
    name = rgi_stats.Name[rgi_stats.RGIId .== rgi_id]
    name = replace(name, missing => "")
    if length(name)==0
        @warn "RGI ID $(rgi_id) has no corresponding entry in rgi62_stats."
        name = [""]
    elseif length(name)>1
        @warn "RGI ID $(rgi_id) has multiple corresponding entries in rgi62_stats."
    end
    return name[1]
end

"""
    fillNaN!(A::AbstractArray, fill::Number=zero(eltype(A)))

Replace all `NaN` values in the array `A` with the specified `fill` value.

# Arguments

  - `A::AbstractArray`: The array in which `NaN` values will be replaced.
  - `fill::Number`: The value to replace `NaN` with. Defaults to `zero(eltype(A))`.
"""
function fillNaN!(A, fill = zero(eltype(A)))
    for i in eachindex(A)
        @inbounds A[i] = ifelse(isnan(A[i]), fill, A[i])
    end
end

"""
    fillNaN(A::AbstractArray, fill::Number=zero(eltype(A)))

Replace all NaN values in the array `A` with the specified `fill` value.
If no `fill` value is provided, it defaults to the zero value of the element type of `A`.

# Arguments

  - `A::AbstractArray`: The input array that may contain NaN values.
  - `fill::Number`: The value to replace NaNs with. Defaults to `zero(eltype(A))`.

# Returns

  - An array of the same type and shape as `A`, with all NaN values replaced by `fill`.
"""
function fillNaN(A, fill = zero(eltype(A)))
    return @. ifelse(isnan(A), fill, A)
end

"""
    fillZeros!(A::AbstractArray, fill::Number=NaN)

Replace all zero elements in the array `A` with the specified `fill` value.

# Arguments

  - `A::AbstractArray`: The array in which to replace zero elements.
  - `fill::Number`: The value to replace zero elements with. Defaults to `NaN`.
"""
function fillZeros!(A, fill = NaN)
    for i in eachindex(A)
        @inbounds A[i] = ifelse(iszero(A[i]), fill, A[i])
    end
end

"""
    fillZeros(A::AbstractArray, fill::Number=NaN) -> AbstractArray

Replace all zero elements in the array `A` with the specified `fill` value.

# Arguments

  - `A::AbstractArray`: The input array in which zero elements are to be replaced.
  - `fill::Number`: The value to replace zero elements with. Defaults to `NaN`.

# Returns

  - `AbstractArray`: A new array with zero elements replaced by the `fill` value.
"""
function fillZeros(A, fill = NaN)
    return @. ifelse(iszero(A), fill, A)
end

"""
    smooth!(A)

Smooths the interior of a 2D array `A` using a simple averaging method. The function modifies the array `A` in place.

# Arguments

  - `A::AbstractMatrix`: A 2D array to be smoothed.

# Details

The function updates the interior elements of `A` (excluding the boundary elements) by adding a weighted average of the second differences along both dimensions. The boundary elements are then set to the values of their nearest interior neighbors to maintain the boundary conditions.
"""
@views function smooth!(A)
    A[2:(end - 1),
    2:(end - 1)] .= A[2:(end - 1), 2:(end - 1)] .+
                                   1.0 ./ 4.1 .*
                                   (diff(diff(A[:, 2:(end - 1)], dims = 1), dims = 1) .+
                                    diff(diff(A[2:(end - 1), :], dims = 2), dims = 2))
    A[1, :]=A[2, :];
    A[end, :]=A[end - 1, :];
    A[:, 1]=A[:, 2];
    A[:, end]=A[:, end - 1]
end

# function smooth(A)
#     A_smooth = A[2:end-1,2:end-1] .+ 1.0./4.1.*(diff(diff(A[:,2:end-1], dims=1), dims=1) .+ diff(diff(A[2:end-1,:], dims=2), dims=2))
#     @tullio A_smooth_pad[i,j] := A_smooth[pad(i-1,1,1),pad(j-1,1,1)] # Fill borders 
#     return A_smooth_pad
# end

"""
    block_average_pad_edge_masked(
        mat::Matrix{F},
        mask::BitMatrix,
        n::Int;
        empty_value::F = F(NaN),
    ) where {F <: AbstractFloat}

Downsamples a matrix by averaging `n x n` blocks intersecting with a mask, using
edge-replication padding when the matrix dimensions are not divisible by `n`.
Edge padding replicates the last row/column values to expand the matrix so that both
dimensions are divisible by `n`.
Returns a matrix of averaged values with size `(ceil(Int, X/n), ceil(Int, Y/n))`.
The average discards values where mask is false.
If the mask is full of falses for a given block, the average is replaced by the
prescribed empty value.

Arguments

  - `mat::Matrix{F}`: Input 2D matrix.
  - `mask::BitMatrix`: Mask of valid data to average.
  - `n::Int`: Block size for downsampling.
  - `empty_value::F`: Fallback value for blocks that do not have valid values. Defaults to NaN.
"""
function block_average_pad_edge_masked(
        mat::Matrix{F},
        mask::BitMatrix,
        n::Int;
        empty_value::F = F(NaN)
) where {F <: AbstractFloat}
    @assert size(mat) == size(mask) "mat and mask must have the same size. Received size(mat)=$(size(mat)) and size(mask)=$(size(mask))."

    mask_F = F.(mask)

    sum_values = block_average_pad_edge(mat .* mask_F, n)
    valid_frac = block_average_pad_edge(mask_F, n)

    out = sum_values ./ valid_frac

    out[valid_frac .== 0] .= empty_value

    return out
end

const Observation = @NamedTuple{rgi_id::String, kind::Symbol, t::Float64,
    t_start::Float64, t_end::Float64, npixels::Int}

"""
    observations(glacier::Glacier2D)
    observations(glaciers::Vector{<:Glacier2D})

All the observations available for one or several glaciers, one row per observation and
sorted in time for each glacier. Each row is a named tuple `(rgi_id, kind, t, t_start, t_end, npixels)`:

  - `kind`: `:H` for an ice thickness survey, `:V` for a surface velocity map, `:S` for a
    DEM and `:dhdt` for the glacier-wide surface elevation change.
  - `t`: Date of the observation, in decimal years. For the velocity it is the middle of the
    acquisition window `(t_start, t_end)`, and for `:dhdt` the middle of its period.
  - `npixels`: Number of observed pixels (0 for glacier-wide values).

Use it to choose the time window of a simulation, for example to start an inversion on the
first ice thickness survey. The rows can be turned into a `DataFrame`.
"""
function observations(glacier::Glacier2D)
    rows = Observation[]
    H_obs = isnothing(glacier.thicknessData) ? [] : something(glacier.thicknessData.H, [])
    for (t, H) in zip(tdata(glacier.thicknessData), H_obs)
        push!(rows,
            (; rgi_id = glacier.rgi_id, kind = :H, t, t_start = t, t_end = t,
                npixels = count(H .> 0)))
    end
    velocity = glacier.velocityData
    if !isnothing(velocity) && !isnothing(velocity.date)
        for (i, date) in enumerate(velocity.date)
            t = datetime_to_floatyear(date)
            t_start = isnothing(velocity.date1) ? t :
                      datetime_to_floatyear(velocity.date1[i])
            t_end = isnothing(velocity.date2) ? t : datetime_to_floatyear(velocity.date2[i])
            npixels = isnothing(velocity.vabs) ? 0 : count(velocity.vabs[i] .> 0)
            push!(rows, (; rgi_id = glacier.rgi_id, kind = :V, t, t_start, t_end, npixels))
        end
    end
    if !isnothing(glacier.surfaceElevationData)
        for (t, S) in zip(glacier.surfaceElevationData.t, glacier.surfaceElevationData.S)
            push!(rows,
                (; rgi_id = glacier.rgi_id, kind = :S, t, t_start = t, t_end = t,
                    npixels = count(isfinite, S[glacier.H₀ .> 0])))
        end
    end
    if !isnothing(glacier.dhdtData)
        t_start, t_end = glacier.dhdtData.t
        push!(rows,
            (; rgi_id = glacier.rgi_id, kind = :dhdt, t = (t_start + t_end) / 2,
                t_start, t_end, npixels = 0))
    end
    return sort(rows; by = row -> row.t)
end
function observations(glaciers::Vector{<:Glacier2D})
    return reduce(vcat, observations.(glaciers); init = Observation[])
end

"""
    align_start!(params, glaciers; within = Inf, apply = true)

Start each glacier on its first observation, so that the trajectory is as long as possible and
the initial state of the simulation is compared with an observation. The first observation is the
earliest of the ice thickness surveys, the DEMs and the surface velocity maps (the start of their
period) of the glacier, see [`observations`](@ref). The glacier-wide `:dhdt` is not one of them.
The new windows are written in `params.simulation.glacier_tspans`, and the end of each window is
kept.

Only the observations inside the time window of the glacier (one at its end is not used), and at
most `within` years after its start, are considered. An observation before the window cannot be
used, because the climate data is loaded for `tspan`. By default `within = Inf`: the start moves to
the first observation however late it is.

With `apply = false`, nothing is changed and a warning is shown for each glacier whose
first observation is not on the start.
"""
function align_start!(params::Parameters, glaciers; within = Inf, apply = true)
    kind_names = Dict(:H => "ice thickness survey", :S => "DEM", :V => "surface velocity map")
    for glacier in glaciers
        t₀, t₁ = glacier_tspan(params, glacier)
        candidates = [(o.t_start, o.kind)
                      for o in observations(glacier)
                      if haskey(kind_names, o.kind) && t₀ <= o.t_start < t₁ &&
                         o.t_start - t₀ <= within]
        (isempty(candidates) || minimum(first, candidates) == t₀) && continue
        t_first, kind = first(sort(candidates; by = first))
        if apply
            params.simulation.glacier_tspans[glacier.rgi_id] = (t_first, t₁)
            @info "$(glacier.rgi_id) starts on its first observation ($(kind_names[kind])), at $(t_first) instead of $(t₀)."
        else
            @warn "$(glacier.rgi_id): the first observation ($(kind_names[kind])) is at $(t_first) and the start at $(t₀). Use `align_start!(params, glaciers; within = $(within))` to start on it."
        end
    end
    return params
end

"""
    check_glacier_tspans(params, glaciers)

Check the windows in `params.simulation.glacier_tspans`: they must be inside the global
`tspan` (the climate data is loaded for it), and there must be a glacier for each RGI ID.
"""
function check_glacier_tspans(params::Parameters, glaciers)
    t₀, t₁ = params.simulation.tspan
    rgi_ids = [glacier.rgi_id for glacier in glaciers]
    for (id, t) in params.simulation.glacier_tspans
        id in rgi_ids ||
            @warn "There is a time window for $(id) but no glacier with this RGI ID."
        t₀ <= t[1] < t[2] <= t₁ || throw(ArgumentError(
            "The time window $(t) of $(id) is not inside tspan = $((t₀, t₁))."))
    end
end
