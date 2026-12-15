
function thickness_construction()
    rgi_paths = get_rgi_paths()
    rgi_ids = ["RGI60-07.00042"]

    params = Parameters(
        simulation = SimulationParameters(
        use_velocities = false,
        use_glathida_data = true,
        working_dir = Sleipnir.root_dir,
        test_mode = true,
        rgi_paths = rgi_paths
    )
    )

    glacier = initialize_glaciers(rgi_ids, params)[1]
    t = [2010.0, 2010.1]
    H = [randn(glacier.nx, glacier.ny), randn(glacier.nx, glacier.ny)]

    thickness_data = ThicknessData(t, H)
    JET.@test_opt target_modules=(Sleipnir,) ThicknessData(t, H)

    glacier_with_thickness_data = Glacier2D(glacier, thicknessData = thickness_data)
    JET.@test_opt target_modules=(Sleipnir,) Glacier2D(
        glacier, thicknessData = thickness_data)

    @test thickness_data==glacier_with_thickness_data.thicknessData
    @test isnothing(thickness_data.σ)
    σ = [fill(10.0, size(Hk)) for Hk in H]
    @test ThicknessData(t = t, H = H, σ = σ) != thickness_data
    @test ThicknessData(t = t, H = H, σ = σ) ≈ ThicknessData(t = t, H = H, σ = deepcopy(σ))

    # The dates can be given as `Date` or `DateTime`: they are decimal years inside
    dates = [Date(2010, 1, 1), Date(2010, 2, 5)]
    @test Sleipnir.to_floatyear.(dates) ≈ [2010.0, 2010 + 35 / 365]
    @test Sleipnir.to_floatyear.(DateTime.(dates)) == Sleipnir.to_floatyear.(dates)
    @test Sleipnir.to_floatyear(2010.5) == 2010.5
    @test ThicknessData(dates, H).t == Sleipnir.to_floatyear.(dates)
    @test ThicknessData(t = DateTime.(dates), H = H, σ = σ) ==
          ThicknessData(t = Sleipnir.to_floatyear.(dates), H = H, σ = σ)
    # and the conversion is type stable
    @inferred Sleipnir.to_floatyear(dates[1])
    @inferred Sleipnir.to_floatyear(DateTime(2010, 2, 5))
    @inferred Sleipnir.to_floatyear(2010.5)
    @inferred ThicknessData(dates, H)
    JET.@test_opt target_modules=(Sleipnir,) ThicknessData(dates, H)
    JET.@test_opt target_modules=(Sleipnir,) ThicknessData(t = dates, H = H, σ = σ)
end

function merge_thickness_data()
    H = [fill(10.0, 4, 4), fill(20.0, 4, 4), fill(30.0, 4, 4)]
    σ = [fill(1.0, 4, 4), fill(2.0, 4, 4), fill(3.0, 4, 4)]
    a = ThicknessData(t = [2010.2, 2020.5], H = [H[1], H[2]], σ = [σ[1], σ[2]])
    b = ThicknessData(t = [2015.0], H = [H[3]], σ = [σ[3]])

    # The merged series is sorted chronologically, the maps follow their date
    merged = merge(a, b)
    @test merged.t == [2010.2, 2015.0, 2020.5]
    @test merged.H == [H[1], H[3], H[2]]
    @test merged.σ == [σ[1], σ[3], σ[2]]

    # Without uncertainty on either side the result has none, and dates can be `Date`s
    plain = merge(ThicknessData([2010.2, 2020.5], [H[1], H[2]]),
        ThicknessData([Date(2015, 1, 1)], [H[3]]))
    @test isnothing(plain.σ)
    @test plain.t == [2010.2, 2015.0, 2020.5]

    # A series with uncertainty cannot merge with one without
    @test_throws ArgumentError merge(a, ThicknessData([2015.0], [H[3]]))

    # Two observations less than a day apart are ambiguous: a warning is issued
    @test_logs (:warn, r"share the date") merge(
        ThicknessData(t = [2010.0], H = [H[1]], σ = [σ[1]]),
        ThicknessData(t = [2010.0005], H = [H[3]], σ = [σ[3]]))

    # An empty series is skipped; dates without maps (or the reverse) are an error
    @test merge(ThicknessData(), a) == a
    @test merge(a, ThicknessData()) == a
    @test_throws ArgumentError merge(
        ThicknessData(t = nothing, H = [H[1]], σ = [σ[1]]), b)
    @test_throws ArgumentError merge(a, ThicknessData(t = [2015.0]))
end

function thickness_obs_loader()
    crs = Rasters.EPSG(25831)
    target = Raster(fill(2000.0, 10, 10), (X(100.0:100.0:1000.0), Y(100.0:100.0:1000.0));
        crs = crs)
    # A finer raster covering part of the glacier, like a ground radar map
    src(offset) = Raster([100.0 + 10i + j for i in 1:4, j in 1:4],
        (X((250.0 + offset):100.0:(550.0 + offset)),
            Y((250.0 + offset):100.0:(550.0 + offset))); crs = crs)

    write_index(dir; kwargs...) = CSV.write(joinpath(dir, "index.csv"), NamedTuple(kwargs))

    dir = mktempdir()
    write(joinpath(dir, "gpr2011.nc"), src(0.0))
    write(joinpath(dir, "gpr2020.nc"), src(10.0))
    # An ISO date and a decimal year, in reverse order: the loader sorts them
    write_index(dir; file = ["gpr2020.nc", "gpr2011.nc"], date = ["2020-07-20", 2011.55],
        sigma = [5.0, 2.0], crs = ["EPSG:25831", ""])

    series = Sleipnir._thickness_obs_from_dir(dir, target, 1)
    @test series.t == [2011.55, Sleipnir.to_floatyear(Date(2020, 7, 20))]
    @test series.H[1] != series.H[2]
    for (H, σ, sigma) in zip(series.H, series.σ, [2.0, 5.0])
        @test size(H) == (10, 10)
        measured = H .> 0.0
        @test count(measured) > 0
        @test all(σ[measured] .== sigma)
        @test all(σ[.!measured] .== 0.0)
        @test all(H[.!measured] .== 0.0)
    end

    # The cache is served while nothing changes (the file is not written again)
    cache = joinpath(dir, "thickness_obs.h5")
    cache_time = mtime(cache)
    @test Sleipnir._thickness_obs_from_dir(dir, target, 1) == series
    @test mtime(cache) == cache_time

    # A change of the index, of a raster or of the glacier grid builds it again
    write_index(dir; file = ["gpr2020.nc", "gpr2011.nc"], date = ["2020-07-20", 2011.55],
        sigma = [1.0, 2.0], crs = ["EPSG:25831", ""])
    changed = Sleipnir._thickness_obs_from_dir(dir, target, 1)
    @test changed.H == series.H
    @test all(changed.σ[2][changed.σ[2] .> 0] .== 1.0)
    write(joinpath(dir, "gpr2020.nc"), src(20.0); force = true)
    renewed = Sleipnir._thickness_obs_from_dir(dir, target, 1)
    @test renewed.H != changed.H
    fine = Raster(fill(2000.0, 20, 20), (X(100.0:50.0:1050.0), Y(100.0:50.0:1050.0));
        crs = crs)
    @test all(size(H) == (20, 20) for H in Sleipnir._thickness_obs_from_dir(dir, fine, 1).H)

    # A damaged cache is built again, and `gridScalingFactor` is applied after the cache
    write(cache, "not an HDF5 file")
    @test !isnothing(Sleipnir._thickness_obs_from_dir(dir, fine, 1))
    coarse = Sleipnir._thickness_obs_from_dir(dir, target, 2)
    @test all(size(H) == (5, 5) for H in coarse.H)
    @test all(size(σ) == (5, 5) for σ in coarse.σ)

    # Index errors: a missing column, a missing file, a bad date, sigma, crs or error map
    dir₂ = mktempdir()
    write(joinpath(dir₂, "gpr.nc"), src(0.0))
    write(joinpath(dir₂, "err_bad.nc"),
        Raster(fill(-1.0, 4, 4), (X(250.0:100.0:550.0), Y(250.0:100.0:550.0)); crs = crs))
    good = (file = ["gpr.nc"], date = ["2020-07-20"], sigma = [5.0])
    for bad in (
        (file = ["gpr.nc"], date = ["2020-07-20"]),
        merge(good, (file = ["gone.nc"],)),
        merge(good, (sigma_file = ["gone.nc"],)),
        merge(good, (date = ["July 2020"],)),
        merge(good, (sigma = [0.0],)),
        merge(good, (crs = ["UTM31N"],)),
        merge(good, (sigma_file = ["err_bad.nc"],)))
        write_index(dir₂; bad...)
        @test_throws ArgumentError Sleipnir._thickness_obs_from_dir(dir₂, target, 1)
    end

    # Without index there is no observation; an observation outside the grid is ignored
    @test isnothing(Sleipnir._thickness_obs_from_dir(mktempdir(), target, 1))
    dir₃ = mktempdir()
    write(joinpath(dir₃, "far.nc"),
        Raster(fill(50.0, 4, 4), (X(10000.0:100.0:10300.0), Y(10000.0:100.0:10300.0));
            crs = crs))
    write_index(dir₃; file = ["far.nc"], date = ["2020-07-20"], sigma = [5.0],
        crs = ["EPSG:25831"])
    result = @test_logs (:warn, r"no cell on the glacier grid") Sleipnir._thickness_obs_from_dir(
        dir₃, target, 1)
    @test isnothing(result)

    # A `sigma_file` has one error per cell, and `sigma` is used where it has no value
    dir₄ = mktempdir()
    write(joinpath(dir₄, "gpr.nc"), src(0.0))
    error_map(n) = Raster([2.0 + 10i + j for i in 1:n, j in 1:n],
        (X(250.0:100.0:(250.0 + 100.0 * (n - 1))),
            Y(250.0:100.0:(250.0 + 100.0 * (n - 1))));
        crs = crs)
    write(joinpath(dir₄, "err.nc"), error_map(4))
    write(joinpath(dir₄, "err_partial.nc"), error_map(3))
    write_index(dir₄; file = fill("gpr.nc", 3),
        date = ["2011-07-01", "2012-07-01", "2013-07-01"], sigma = fill(5.0, 3),
        sigma_file = ["err.nc", "err_partial.nc", missing])
    series₄ = Sleipnir._thickness_obs_from_dir(dir₄, target, 1)
    σ₁, σ₂, σ₃ = series₄.σ
    @test all(σ₁[σ₁ .> 0] .!= 5.0)
    @test any(σ₂ .== 5.0) && any(σ₂ .> 5.0)
    @test all(σ₃ .∈ Ref((0.0, 5.0)))
    @test Sleipnir._thickness_obs_from_dir(dir₄, target, 1) == series₄

    # A file in another projection, given only in the index, is reprojected. The WGS84
    # box covers the target grid (100-1000 m in EPSG:25831), so every cell is observed
    dir₆ = mktempdir()
    wgs = Raster(fill(50.0, 50, 50),
        (X(range(-1.4895, -1.4785; length = 50)), Y(range(0.0004, 0.0096; length = 50))))
    write(joinpath(dir₆, "gps.nc"), wgs)
    write_index(dir₆; file = ["gps.nc"], date = ["2020-08-01"], sigma = [5.0],
        crs = ["EPSG:4326"])
    series₆ = Sleipnir._thickness_obs_from_dir(dir₆, target, 1)
    @test series₆.t == [Sleipnir.to_floatyear(Date(2020, 8, 1))]
    @test all(series₆.H[1] .≈ 50.0)
    @test all(series₆.σ[1] .== 5.0)
end

"""
    thickness_obs_integration()

`initialize_glaciers` merges the GlaThiDa campaigns and the `thickness_obs/` folder into
`thicknessData`, and keeps a glacier that only has `thickness_obs/`. It runs on a copy of
the preprocessed glacier folder.
"""
function thickness_obs_integration()
    rgi_id = "RGI60-07.00042"
    dir = joinpath(mktempdir(), "glacier")
    cp(joinpath(Sleipnir.prepro_dir(), get_rgi_paths()[rgi_id]), dir)
    params = Parameters(
        simulation = SimulationParameters(
        use_velocities = false,
        use_glathida_data = true,
        working_dir = Sleipnir.root_dir,
        test_mode = true,
        rgi_paths = Dict(rgi_id => dir)
    )
    )

    # `initialize_glaciers` reads the observations on the workers too, and the Rasters
    # extension loads only in the processes that import ArchGDAL
    eval(:(@everywhere import ArchGDAL))

    # One observation on the DEM grid, with a pixel-wise error of 2 m
    obs_dir = joinpath(dir, "thickness_obs")
    mkpath(obs_dir)
    dem = Raster(joinpath(dir, "dem.tif"))
    write(joinpath(obs_dir, "gpr.nc"), dem[begin:2:end, begin:2:end] .+ 10.0)
    write(joinpath(obs_dir, "err.nc"), dem[begin:2:end, begin:2:end] .* 0.0 .+ 2.0)
    CSV.write(joinpath(obs_dir, "index.csv"),
        (file = ["gpr.nc"], date = ["2005-06-15"], sigma = [7.0], sigma_file = ["err.nc"]))

    # The observation is merged with the GlaThiDa campaigns, sorted by date
    glacier = initialize_glaciers([rgi_id], params)[1]
    glathida = glathida_thickness_series(glacier, params)
    merged = glacier.thicknessData
    @test issorted(merged.t)
    @test length(merged.t) == length(glathida.t) + 1
    k = findfirst(==(Sleipnir.to_floatyear(Date(2005, 6, 15))), merged.t)
    @test !isnothing(k)
    @test all(merged.σ[k] .∈ Ref((0.0, 2.0)))

    # Without GlaThiDa data the glacier is kept, with the observations of the folder alone
    rm(joinpath(dir, "glathida_data.csv"); force = true)
    rm(joinpath(dir, "glathida.h5"); force = true)
    glaciers = initialize_glaciers([rgi_id], params)
    @test length(glaciers) == 1
    @test glaciers[1].thicknessData == Sleipnir.thickness_obs_series(glaciers[1], params)
    @test isempty(glaciers[1].H_glathida)
end

"""
    glathida_sigma()

The uncertainty of a glathida cell has three independent parts, added in quadrature: the
picking error of the radar (5 m), its velocity error (3% of H), and 1.5 times the spread of
the measurements inside the cell. The cells without measurement get 0. The coefficients are
keywords.
"""
function glathida_sigma()
    # Native grid of 4x4 cells: one cell with the measurements 90 and 110, one with 100
    # three times, one with a single measurement of 200
    grid = zeros(4, 4)
    count = zeros(4, 4)
    sumsq = zeros(4, 4)
    for (i, j, values) in ((1, 1, [90.0, 110.0, 100.0]), (2, 2, [100.0, 100.0, 100.0]),
        (4, 4, [200.0]))
        grid[i, j] = sum(values) / length(values)
        count[i, j] = length(values)
        sumsq[i, j] = sum(abs2, values)
    end
    σ = Sleipnir.glathida_cell_σ(grid, grid, count, sumsq, 1)
    radar(H) = sqrt(5.0^2 + (0.03H)^2)
    @test σ[1, 1] ≈ sqrt(radar(100.0)^2 + (1.5 * 10.0)^2)
    @test σ[2, 2] ≈ radar(100.0)
    # Fewer than 3 measurements: the median spread of the other cells (0 and 10)
    @test σ[4, 4] ≈ sqrt(radar(200.0)^2 + (1.5 * 5.0)^2)
    @test σ[3, 3] == 0.0

    # By blocks of 2: the measurements of the upper left block are 90, 110, 100 (x4)
    H = Sleipnir._coarsen_glathida(grid, 2)
    σ₂ = Sleipnir.glathida_cell_σ(H, grid, count, sumsq, 2)
    values = [90.0, 110.0, 100.0, 100.0, 100.0, 100.0]
    @test σ₂[1, 1] ≈ sqrt(radar(H[1, 1])^2 + (1.5 * std(values))^2)
    @test σ₂[1, 2] == 0.0

    # No cell with 3 measurements: the spread is not known, and it is 12 m and not 0, so that
    # the uncertainty is not the radar error alone
    grid₁ = zeros(4, 4)
    count₁ = zeros(4, 4)
    sumsq₁ = zeros(4, 4)
    grid₁[1, 1], count₁[1, 1], sumsq₁[1, 1] = 100.0, 1.0, 100.0^2
    σ₃ = Sleipnir.glathida_cell_σ(grid₁, grid₁, count₁, sumsq₁, 1)
    @test σ₃[1, 1] ≈ sqrt(radar(100.0)^2 + (1.5 * 12.0)^2)

    # The coefficients are keywords: other values give other uncertainties
    σ₄ = Sleipnir.glathida_cell_σ(grid, grid, count, sumsq, 1; σ_picking = 10.0,
        σ_velocity = 0.05, representation_factor = 2.0, σ_spread = 20.0, min_points = 2)
    @test σ₄[2, 2] ≈ sqrt(10.0^2 + (0.05 * 100.0)^2)
    @test σ₄[1, 1] ≈ sqrt(10.0^2 + (0.05 * 100.0)^2 + (2.0 * 10.0)^2)
    @test σ₄[4, 4] ≈ sqrt(10.0^2 + (0.05 * 200.0)^2 + (2.0 * 5.0)^2)
    σ₅ = Sleipnir.glathida_cell_σ(grid₁, grid₁, count₁, sumsq₁, 1; σ_spread = 20.0)
    @test σ₅[1, 1] ≈ sqrt(radar(100.0)^2 + (1.5 * 20.0)^2)
    @test_throws ArgumentError Sleipnir.glathida_cell_σ(grid, grid, count, sumsq, 1;
        min_points = 1)
end

function surface_construction()
    rgi_paths = get_rgi_paths()
    rgi_ids = ["RGI60-07.00042"]

    params = Parameters(
        simulation = SimulationParameters(
        use_velocities = false,
        working_dir = Sleipnir.root_dir,
        test_mode = true,
        rgi_paths = rgi_paths
    )
    )

    glacier = initialize_glaciers(rgi_ids, params)[1]
    # A cell without value is NaN, and two equal maps with NaN are equal
    S₂ = glacier.S .+ 1.0
    S₂[1, 1] = NaN
    surface_data = SurfaceElevationData(t = [2000.1, 2012.8], S = [glacier.S, S₂],
        σ = [zero(glacier.S), fill(2.0, size(S₂))])
    glacier_with_surface_data = Glacier2D(glacier, surfaceElevationData = surface_data)

    @test glacier_with_surface_data.surfaceElevationData == deepcopy(surface_data)
    @test glacier_with_surface_data.surfaceElevationData ≈ deepcopy(surface_data)
    @test tdata(surface_data) == [2000.1, 2012.8]
    # Each DEM is an observation
    @test count(row -> row.kind == :S, observations(glacier_with_surface_data)) == 2

    # The dates of the maps can be `Date`s, they are decimal years inside
    dem_dates = [Date(2000, 2, 15), Date(2012, 10, 1)]
    surface_dates = SurfaceElevationData(t = dem_dates, S = [glacier.S, S₂],
        σ = [zero(glacier.S), fill(2.0, size(S₂))])
    @test tdata(surface_dates) == Sleipnir.to_floatyear.(dem_dates)
    JET.@test_opt target_modules=(Sleipnir,) SurfaceElevationData(
        t = dem_dates, S = [glacier.S, S₂],
        σ = [zero(glacier.S), fill(2.0, size(S₂))])
end
