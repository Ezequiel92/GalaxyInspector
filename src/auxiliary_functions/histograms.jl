####################################################################################################
# Profiles
####################################################################################################

"""
    computeProfile(
        positions::Matrix{<:Number},
        quantity::Vector{<:Number},
        grid::LinearGrid;
        <keyword arguments>
    )::Vector{<:Number}

Compute a profile of `quantity`, using an 1D histogram.

# Arguments

  - `positions::Matrix{<:Number}`: Positions of the cells/particles. Each column is a cell/particle and each row a dimension.
  - `quantity::Vector{<:Number}`: The profile will be of this quantity.
  - `grid::LinearGrid`: Linear grid.
  - `norm::Vector{<:Number}=Number[]`: The value of `quantity` in each bin will be divided by the corresponding value of `norm`.
  - `norm_positions::Matrix{<:Unitful.Length}=Matrix{Unitful.Length}(undef, 0, 0)`: Positions of the values of `norm`. Each column is a cell/particle and each row a dimension. If empty, the positions of `quantity` will be used.
  - `flat::Bool=true`: If the profile will be 2D (rings), or 3D (spherical shells).
  - `total::Bool=true`: If the sum (default) or the mean of `quantity` will be computed for each bin.
  - `cumulative::Bool=false`: If the profile will be accumulated.
  - `density::Bool=false`: If the profile will be of the density of `quantity`.
  - `empty_nan::Bool=true`: If empty bins will be set to NaN. 0 is used otherwise. Notice that if `empty_nan` = true and `cumulative` = true, every bin after the first NaN will be set to NaN.

# Returns

  - Vector with the values of the profile.
"""
function computeProfile(
    positions::Matrix{<:Number},
    quantity::Vector{<:Number},
    grid::LinearGrid;
    norm::Vector{<:Number}=Number[],
    norm_positions::Matrix{<:Unitful.Length}=Matrix{Unitful.Length}(undef, 0, 0),
    flat::Bool=true,
    total::Bool=true,
    cumulative::Bool=false,
    density::Bool=false,
    empty_nan::Bool=true,
)::Vector{<:Number}

    if isempty(quantity)
        (
            LOGGING[] &&
            @warn("computeProfile: `quantity` is empty. The profile will be filled with NaNs")
        )
        return fill(NaN, grid.n_bins)
    end

    (
        grid.x_axis[1] < zero(grid.x_axis[1]) &&
        throw(ArgumentError("computeProfile: The linear grid cannot have negative bins, \\
        at least the first bin center is negative"))
    )

    # Compute the histogram of `quantity`
    if isempty(norm)

        # Compute the distances of the cells/particles to the origin of the grid
        if flat
            distances = colwise(Euclidean(), positions[1:2, :], grid.origin[1:2])
        else
            distances = colwise(Euclidean(), positions, grid.origin)
        end

        profile = histogram1D(distances, quantity, grid; total, empty_nan)

    else

        if isempty(norm_positions)
            norm_positions = positions
        end

        # Compute the distances of the cells/particles to the origin of the grid
        if flat
            distances = colwise(Euclidean(), positions[1:2, :], grid.origin[1:2])
            norm_distances = colwise(Euclidean(), norm_positions[1:2, :], grid.origin[1:2])
        else
            distances = colwise(Euclidean(), positions, grid.origin)
            norm_distances = colwise(Euclidean(), norm_positions[1:2, :], grid.origin[1:2])
        end

        quantity_histogram = histogram1D(distances, quantity, grid; total, empty_nan)
        norm_histogram = histogram1D(norm_distances, norm, grid; total, empty_nan=false)

        replace!(x -> iszero(x) ? oneunit(x) : x, norm_histogram)

        profile = quantity_histogram ./ norm_histogram

    end

    # Compute the correct physical areas and volumes
    # for grids with their first bin partially negative
    if grid.x_edges[1] < zero(grid.x_edges[1])
        edges = [zero(grid.x_edges[1]), grid.x_edges[2:end]...]
    else
        edges = grid.x_edges
    end

    if flat
        region = [area(edges[i + 1]) - area(edges[i]) for i in 1:grid.n_bins]
    else
        region = [volume(edges[i + 1]) - volume(edges[i]) for i in 1:grid.n_bins]
    end

    if cumulative
        return density ? cumsum(profile) ./ cumsum(region) : cumsum(profile)
    end

    return density ? profile ./ region : profile

end

"""
    computeBandProfile(
        positions::Matrix{<:Unitful.Length},
        quantity::Vector{<:Number},
        grid::LinearGrid;
        <keyword arguments>
    )::NTuple{3,Vector{<:Number}}

Compute a profile of `quantity`, using an 1D histogram and three given aggregator functions.

Each aggregator functions with the signature:

    `agg_func(::Vector{<:Number}) -> ::Number`

will be used to accumulate the values of `quantity` within each bin.

# Arguments

  - `positions::Matrix{<:Unitful.Length}`: Positions of the cells/particles. Each column is a cell/particle and each row a dimension.
  - `quantity::Vector{<:Number}`: The profile will be of this quantity.
  - `grid::LinearGrid`: Linear grid.
  - `flat::Bool=true`: If the profile will be 2D, using rings, or 3D, using spherical shells.
  - `density::Bool=false`: If the profile will be of the density of `quantity`.
  - `center_func::Function=x->quantile(x, 0.5)`: Aggregator function for the central value.
  - `low_func::Function=x->quantile(x, 0.25)`: Aggregator function for the low value.
  - `high_func::Function=x->quantile(x, 0.75)`: Aggregator function for the high value.

# Returns

  - A tuple with three elements:

      + A vector with the central value for each bin.
      + A vector with the low value for each bin.
      + A vector with the high value for each bin.
"""
function computeBandProfile(
    positions::Matrix{<:Unitful.Length},
    quantity::Vector{<:Number},
    grid::LinearGrid;
    flat::Bool=true,
    density::Bool=false,
    center_func::Function=x->quantile(x, 0.5),
    low_func::Function=x->quantile(x, 0.25),
    high_func::Function=x->quantile(x, 0.75),
)::NTuple{3,Vector{<:Number}}

    if isempty(quantity)
        (
            LOGGING[] &&
            @warn("computeBandProfile: `quantity` is empty. The profile will be filled with NaNs")
        )
        return fill(NaN, grid.n_bins)
    end

    (
        grid.x_axis[1] < zero(grid.x_axis[1]) &&
        throw(ArgumentError("computeBandProfile: The linear grid cannot have negative bins, \\
        at least the first bin center is negative"))
    )

    # Compute the distances of the cells/particles to the origin of the grid
    if flat
        distances = colwise(Euclidean(), positions[1:2, :], grid.origin[1:2])
    else
        distances = colwise(Euclidean(), positions, grid.origin)
    end

    # Compute the histogram of `quantity`
    histogram = listHistogram1D(distances, quantity, grid)

    # Compute the correct physical areas and volumes
    # for grids with their first bin partially negative
    if grid.x_edges[1] < zero(grid.x_edges[1])
        edges = [zero(grid.x_edges[1]), grid.x_edges[2:end]...]
    else
        edges = grid.x_edges
    end

    if flat
        region = [area(edges[i + 1]) - area(edges[i]) for i in 1:grid.n_bins]
    else
        region = [volume(edges[i + 1]) - volume(edges[i]) for i in 1:grid.n_bins]
    end

    if density
        center = center_func.(histogram) ./ region
        low    = low_func.(histogram) ./ region
        high   = high_func.(histogram) ./ region
    else
        center = center_func.(histogram)
        low    = low_func.(histogram)
        high   = high_func.(histogram)
    end

    return center, low, high

end

@doc raw"""
    computeR25(
        data_dict::Dict;
        <keyword arguments>
    )::Unitful.Length

Estimate R25 (radius at which the B-band surface brightness falls to 25 mag * arcsec^−2).

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
  - `bulge_cut::Unitful.Length=BULGE_R[]`: Bulge radius. For the exponential fit we will ignore the bulge which follows a different law (``\log(\Sigma / \Sigma_0) \propto r^{-1/4}``)

# Returns

  - R25. It returns NaN if any of the input arrays are empty.
"""
function computeR25(
    data_dict::Dict;
    bulge_cut::Unitful.Length=BULGE_R[],
)::Unitful.Length

    (
        haskey(data_dict, :stellar) ||
        throw(ArgumentError("computeR25: The stellar field in the data dictionary is missing, \
        and I need it to compute R25"))
    )

    (
        (haskey(data_dict[:stellar], "POS ") && haskey(data_dict[:stellar], "MASS")) ||
        throw(ArgumentError("computeR25: The \"POS \" and/or \"MASS\" fields in the data dictionary \
        are missing, and I need them to compute R25"))
    )

    return computeR25(data_dict[:stellar]["POS "], data_dict[:stellar]["MASS"]; bulge_cut)

end

@doc raw"""
    computeR25(
        positions::Matrix{<:Unitful.Length},
        masses::Vector{<:Unitful.Mass};
        <keyword arguments>
    )::Unitful.Length

Estimate R25 (radius at which the B-band surface brightness falls to 25 mag * arcsec^−2).

R25 is estimated as ``4 \, R_\mathrm{d}``, where ``R_\mathrm{d}`` is the scale length of the stellar disc, obtained by fitting the face-on stellar surface density profile with an exponential law, ``\Sigma_\star(r) = \Sigma_0 \exp(-r / R_\mathrm{d})``. The fit goes from `bulge_cut` (to ignore the bulge) to the radius that encloses 95% of the stellar mass (to ignore the outskirts of the disc and the stellar halo). For small galaxies, where `bulge_cut` is not well inside that radius, the inner limit is reduced to a third of it.

# Arguments

  - `positions::Matrix{<:Unitful.Length}`: Positions of the stellar particles. Each column is a cell/particle and each row a dimension.
  - `masses::Vector{<:Unitful.Mass}`: Masses of the stellar particles.
  - `bulge_cut::Unitful.Length=BULGE_R[]`: Bulge radius. For the exponential fit we will ignore the bulge which follows a different law (``\log(\Sigma / \Sigma_0) \propto r^{-1/4}``)

# Returns

  - R25. It returns NaN if any of the input arrays are empty, or if there are too few non-empty bins for the fit.
"""
function computeR25(
    positions::Matrix{<:Unitful.Length},
    masses::Vector{<:Unitful.Mass};
    bulge_cut::Unitful.Length=BULGE_R[],
)::Unitful.Length

    if isempty(positions) || isempty(masses)
        (
            LOGGING[] &&
            @warn("computeR25: The stellar positions or masses are empty, I will return NaN")
        )
        return NaN * u"kpc"
    end

    # Fraction of the stellar mass enclosed by the outer limit of the fit
    mass_fraction = 0.95

    # Number of radial bins for the fit
    n_bins = 60

    # Minimum number of non-empty bins for the fit
    min_bins = 5

    # Projected (face-on) distance of each stellar particle to the origin
    distances = colwise(Euclidean(), positions[1:2, :], zeros(eltype(positions), 2))

    # Outer limit of the fit: face-on radius enclosing `mass_fraction` of the stellar mass
    order    = sortperm(distances)
    cum_mass = cumsum(masses[order])
    r_out    = distances[order[searchsortedfirst(cum_mass, mass_fraction * cum_mass[end])]]

    # Inner limit of the fit: the bulge radius, unless the galaxy is too small for it
    r_in = min(bulge_cut, r_out / 3.0)

    grid = LinearGrid(r_in, r_out, n_bins)

    # Compute the stellar density profile
    profile = histogram1D(distances, masses, grid; empty_nan=false) ./ grid.bin_size_2D

    r  = ustrip.(u"kpc", grid.x_axis)
    Σs = ustrip.(u"Msun * kpc^-2", profile)

    # Leave out the empty bins, as the exponential fit works with log(Σs)
    non_empty = Σs .> 0.0

    if count(non_empty) < min_bins
        (
            LOGGING[] &&
            @warn("computeR25: There are only $(count(non_empty)) non-empty bins between \
            $(r_in) and $(r_out), too few for the fit, I will return NaN")
        )
        return NaN * u"kpc"
    end

    # Fit the density profile to Σs = Σ0 * exp(- r / Rd)
    # Rd: stellar disc scale length
    # Σ0: central surface density
    prob = CurveFitProblem(r[non_empty], Σs[non_empty])
    # Use y = b * exp(a * x) for the fitting
    # sol.u[1] = a = -1.0 / Rd
    # sol.u[2] = b = Σ0
    sol = CurveFit.solve(prob, ExpCurveFitAlgorithm())

    # Stellar disc scale length
    # Section 5.4 of Galaxies and galactic structure - ISBN: 9780137792320 by Elmegreen (1998)
    Rd = -1.0u"kpc" / sol.u[1]

    # Estimate R25 as 4 * Rd
    # Section 5.4 of Galaxies and galactic structure - ISBN: 9780137792320 by Elmegreen (1998)
    R25 = 4.0 * Rd

    if R25 < 0.0u"kpc"
        error("computeR25: R25 should be positive, but I got $(R25), something went wrong!")
    end

    return R25

end

"""
    computeR25(
        simulation_paths::Vector{String},
        slices::Vector{Int};
        <keyword arguments>
    )::Vector{<:Unitful.Length}

Compute the R25 of each simulation.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`.
  - `slices::Vector{Int}`: Selects which snapshots to compute the R25 for each simulation, starts at 1 and is independent of the number in the file name. If every snapshot is present, the relation is `slice` = (number in filename) + 1.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).

# Returns

  - A vector with the R25 of each simulation.
"""
function computeR25(
    simulation_paths::Vector{String},
    slices::Vector{Int};
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
)::Vector{<:Unitful.Length}

    (
        length(simulation_paths) == length(slices) ||
        throw(ArgumentError("computeR25s: `simulation_paths` and `slices` must have the same length"))
    )

    translation, rotation, trans_request = selectTransformation(
        trans_mode,
        Dict(:stellar => ["POS ", "MASS"]),
    )

    filter_function, request = selectFilter(filter_mode, trans_request)

    return map(zip(simulation_paths, slices)) do (sp, slice)
        dd = makeDataDict(sp, slice, request)
        translateData!(dd, translation...)
        rotateData!(dd, rotation...)
        filterData!(dd; filter_function)
        computeR25(dd)
    end

end

"""
    stellarScaleLength(
        x::AbstractVector{<:Number},
        log_Σ_star::AbstractVector{<:Number},
        r25::Number,
        fit_range::Tuple{<:Number,<:Number},
    )::Number

Compute the scale length R⋆ of the stellar disc, from a least-squares fit of an exponential to the
stellar surface density profile over `fit_range`.

# Arguments

  - `x::AbstractVector{<:Number}`: The radial positions of the stellar surface density profile, in units of r25.
  - `log_Σ_star::AbstractVector{<:Number}`: The logarithm of the stellar surface density profile.
  - `r25::Number`: The radius at which the B-band surface brightness falls to 25 mag * arcsec^−2.
  - `fit_range::Tuple{<:Number,<:Number}`: The range of `x` over which the exponential will be fitted.

# Returns

  - The scale length R⋆ of the stellar disc, in units of r25.
"""
function stellarScaleLength(
    x::AbstractVector{<:Number},
    log_Σ_star::AbstractVector{<:Number},
    r25::Number,
    fit_range::Tuple{<:Number,<:Number},
)::Number

    in_fit = (fit_range[1] .<= x .<= fit_range[2]) .& isfinite.(log_Σ_star)

    r = x[in_fit] .* r25
    y = log_Σ_star[in_fit]

    # log10 Σ⋆ = a - r / (R⋆ ln 10)
    slope = sum((r .- mean(r)) .* (y .- mean(y))) / sum((r .- mean(r)) .^ 2)

    (
        slope < zero(slope) ||
        throw(ArgumentError("stellarScaleLength: The stellar profile does not decrease over \
        `fit_range`."))
    )

    return -1.0 / (slope * log(10))

end

####################################################################################################
# 1D histograms
####################################################################################################

"""
    listHistogram1D(
        positions::Vector{<:Number},
        values::Vector{<:Number},
        edges::Vector{<:Number},
    )::Vector{Vector{<:Number}}

Compute a 1D histogram of `values`, returning the full list of `values` within each bin.

# Arguments

  - `positions::Vector{<:Number}`: The positions of `values` within a 1D axis.
  - `values::Vector{<:Number}`: The values that will be sorted, according to their `positions`.
  - `edges::Vector{<:Number}`: A list of bin edges.

# Returns

    - A vector with the lists of `values` within each bin.
"""
function listHistogram1D(
    positions::Vector{<:Number},
    values::Vector{<:Number},
    edges::Vector{<:Number},
)::Vector{Vector{<:Number}}

    (
        length(values) == length(positions) ||
        throw(ArgumentError("listHistogram1D: `values` must have as many elements as \
        `positions`, but I got length(`values`) = $(length(values)) and \
        length(`positions`) = $(length(positions))"))
    )

    issorted(edges) || sort!(edges)

    n_bins = length(edges) - 1

    p_min = first(edges)
    p_max = last(edges)

    histogram = [runtimeType(values)[] for _ in 1:n_bins]

    # Compute the histogram, ignoring NaNs and positions outside the grid
    for (position, value) in zip(positions, values)

        if isnan(position) || isnan(value)
            continue
        elseif position < p_min || p_max < position
            continue
        elseif position == p_min
            idx = 1
        else
            idx = searchsortedfirst(edges, position) - 1
        end

        push!(histogram[idx], value)

    end

    return histogram

end

"""
    listHistogram1D(
        positions::Vector{<:Number},
        values::Vector{<:Number},
        grid::LinearGrid,
    )::Vector{Vector{<:Number}}

Compute a 1D histogram of `values`, returning the full list of `values` within each bin.

# Arguments

  - `positions::Vector{<:Number}`: The positions of `values` within a 1D axis.
  - `values::Vector{<:Number}`: The values that will be sorted, according to their `positions`.
  - `grid::LinearGrid`: A linear grid.

# Returns

    - A vector with the lists of `values` within each bin.
"""
function listHistogram1D(
    positions::Vector{<:Number},
    values::Vector{<:Number},
    grid::LinearGrid,
)::Vector{Vector{<:Number}}

    return listHistogram1D(positions, values, grid.x_edges)

end

"""
    histogram1D(
        positions::Vector{<:Number},
        values::Vector{<:Number},
        edges::Vector{<:Number};
        <keyword arguments>
    )::Vector{<:Number}

Compute a 1D histogram of `values`.

# Arguments

  - `positions::Vector{<:Number}`: Positions of the `values` within a 1D axis.
  - `values::Vector{<:Number}`: The values that will be added up in each bin, according to their `positions`.
  - `edges::Vector{<:Number}`: A list of bin edges.
  - `total::Bool=true`: If the sum (`total` = true) or the mean (`total` = false) of `values` will be computed for each bin.
  - `empty_nan::Bool=true`: If NaN will be put into empty bins, 0 is used otherwise.

# Returns

  - A vector with the histogram values.
"""
function histogram1D(
    positions::Vector{<:Number},
    values::Vector{<:Number},
    edges::Vector{<:Number};
    total::Bool=true,
    empty_nan::Bool=true,
)::Vector{<:Number}

    (
        length(values) == length(positions) ||
        throw(ArgumentError("histogram1D: `values` must have as many elements as \
        `positions`, but I got length(`values`) = $(length(values)) and \
        length(`positions`) = $(length(positions))"))
    )

    issorted(edges) || sort!(edges)

    n_bins = length(edges) - 1

    p_min = first(edges)
    p_max = last(edges)

    histogram = zeros(runtimeType(values), n_bins)
    counts = zeros(Int, n_bins)

    # Compute the histogram, ignoring NaNs and positions outside the range
    for (position, value) in zip(positions, values)

        if isnan(position) || isnan(value)
            continue
        elseif position < p_min || p_max < position
            continue
        elseif position == p_min
            idx = 1
        else
            idx = searchsortedfirst(edges, position) - 1
        end

        histogram[idx] += value
        counts[idx] += 1

    end

    if empty_nan
        # Set empty bins to NaN
        nan = NaN * unit(first(values))
        Threads.@threads for i in eachindex(counts)
            if iszero(counts[i])
                histogram[i] = nan
            end
        end
    end

    if !total
        # Compute the mean value instead of just the sum for each bin
        Threads.@threads for i in eachindex(counts)
            if !iszero(counts[i])
                histogram[i] /= counts[i]
            end
        end
    end

    return histogram

end

"""
    histogram1D(
        positions::Vector{<:Number},
        values::Vector{<:Number},
        grid::LinearGrid;
        <keyword arguments>
    )::Vector{<:Number}

Compute a 1D histogram of `values`.

# Arguments

  - `positions::Vector{<:Number}`: Positions of the `values` within a 1D axis.
  - `values::Vector{<:Number}`: The values that will be added up to each bin, according to their `positions`.
  - `grid::LinearGrid`: A linear grid.
  - `total::Bool=true`: If the sum (`total` = true) or the mean (`total` = false) of `values` will be computed for each bin.
  - `empty_nan::Bool=true`: If NaN will be put into empty bins, 0 is used otherwise.

# Returns

  - A vector with the histogram values.
"""
function histogram1D(
    positions::Vector{<:Number},
    values::Vector{<:Number},
    grid::LinearGrid;
    total::Bool=true,
    empty_nan::Bool=true,
)::Vector{<:Number}

    return histogram1D(positions, values, grid.x_edges; total, empty_nan)

end

"""
    histogram1D(
        positions::Vector{<:Number},
        edges::Vector{<:Number};
        <keyword arguments>
    )::Vector{Float64}

Compute a 1D histogram of `positions`.

# Arguments

  - `positions::Vector{<:Number}`: Values for which the histogram will be constructed.
  - `edges::Vector{<:Number}`: A list of bin edges.
  - `empty_nan::Bool=true`: If NaN will be put into empty bins, 0 is used otherwise.

# Returns

  - A vector with the counts.
"""
function histogram1D(
    positions::Vector{<:Number},
    edges::Vector{<:Number};
    empty_nan::Bool=true,
)::Vector{Float64}

    issorted(edges) || sort!(edges)

    n_bins = length(edges) - 1

    p_min = first(edges)
    p_max = last(edges)

    histogram = zeros(Float64, n_bins)

    # Compute the histogram, ignoring NaNs and positions outside the range
    for position in positions

        if isnan(position)
            continue
        elseif position < p_min || p_max < position
            continue
        elseif position == p_min
            idx = 1
        else
            idx = searchsortedfirst(edges, position) - 1
        end

        histogram[idx] += 1.0

    end

    empty_nan && replace!(x -> iszero(x) ? NaN : x, histogram)

    return histogram

end

"""
    histogram1D(
        positions::Vector{<:Number},
        grid::LinearGrid;
        <keyword arguments>
    )::Vector{Float64}

Compute a 1D histogram of `positions`.

# Arguments

  - `positions::Vector{<:Number}`: Values for which the histogram will be constructed.
  - `grid::LinearGrid`: A linear grid.
  - `empty_nan::Bool=true`: If NaN will be put into empty bins, 0 is used otherwise.

# Returns

  - A vector with the counts.
"""
function histogram1D(
    positions::Vector{<:Number},
    grid::LinearGrid;
    empty_nan::Bool=true,
)::Vector{Float64}

    return histogram1D(positions, grid.x_edges; empty_nan)

end

####################################################################################################
# 2D histograms
####################################################################################################

"""
    histogram2D(
        positions::Matrix{<:Number},
        values::Vector{<:Number},
        x_edges::Vector{<:Number},
        y_edges::Vector{<:Number};
        <keyword arguments>
    )::Matrix{<:Number}

Compute a 2D histogram of `values`.

# Arguments

  - `positions::Matrix{<:Number}`: Positions of the values in the grid. Each column corresponds to a value and each row is a dimension.
  - `values::Vector{<:Number}`: The values that will be added up in each square bin, according to their `positions`.
  - `x_edges::Vector{<:Number}`: A list of bin edges for the x axis.
  - `y_edges::Vector{<:Number}`: A list of bin edges for the y axis.
  - `total::Bool=true`: If the sum (`total` = true) or the mean (`total` = false) of `values` will be computed for each bin.
  - `empty_nan::Bool=true`: If NaN will be put into empty bins, 0 is used otherwise.

# Returns

  - A matrix with the histogram values.
"""
function histogram2D(
    positions::Matrix{<:Number},
    values::Vector{<:Number},
    x_edges::Vector{<:Number},
    y_edges::Vector{<:Number};
    total::Bool=true,
    empty_nan::Bool=true,
)::Matrix{<:Number}

    (
        length(values) == size(positions, 2) ||
        throw(ArgumentError("histogram2D: `values` must have as many elements as `positions` \
        has columns, but I got length(`values`) = $(length(values)) and size(`positions`, 2) = \
        $(size(positions, 2))"))
    )

    issorted(x_edges) || sort!(x_edges)
    issorted(y_edges) || sort!(y_edges)

    n_x_bins = length(x_edges) - 1
    n_y_bins = length(y_edges) - 1

    x_borders = (first(x_edges), last(x_edges))
    y_borders = (first(y_edges), last(y_edges))

    histogram = zeros(runtimeType(values), (n_x_bins, n_y_bins))
    counts = zeros(Int, (n_x_bins, n_y_bins))

    # Compute the histogram, ignoring NaNs and positions outside the range
    for (i, point) in pairs(eachcol(positions))

        !isnan(values[i]) || continue
        !any(isnan, point) || continue

        x = point[1]
        y = point[2]

        !(x > x_borders[2] || x < x_borders[1]) || continue
        !(y > y_borders[2] || y < y_borders[1]) || continue

        if x == x_borders[1]
            idx_x = 1
        else
            idx_x = searchsortedfirst(x_edges, x) - 1
        end

        if y == y_borders[1]
            idx_y = 1
        else
            idx_y = searchsortedfirst(y_edges, y) - 1
        end

        histogram[idx_x, idx_y] += values[i]
        counts[idx_x, idx_y] += 1

    end

    if empty_nan
        # Set empty bins to NaN
        nan = NaN * unit(first(values))
        Threads.@threads for i in eachindex(histogram)
            if iszero(counts[i])
                histogram[i] = nan
            end
        end
    end

    if !total
        # Compute the mean value instead of just the sum for each bin
        Threads.@threads for i in eachindex(histogram)
            if !iszero(counts[i])
                histogram[i] /= counts[i]
            end
        end
    end

    return histogram

end

"""
    histogram2D(
        positions::Matrix{<:Number},
        values::Vector{<:Number},
        grid::SquareGrid;
        <keyword arguments>
    )::Matrix{<:Number}

Compute a 2D histogram of `values`.

# Arguments

  - `positions::Matrix{<:Number}`: Positions of the values in the grid. Each column corresponds to a value and each row is a dimension.
  - `values::Vector{<:Number}`: The values that will be added up in each square bin, according to their `positions`.
  - `grid::SquareGrid`: A square grid.
  - `total::Bool=true`: If the sum (`total` = true) or the mean (`total` = false) of `values` will be computed for each bin.
  - `empty_nan::Bool=true`: If NaN will be put into empty bins, 0 is used otherwise.

# Returns

  - A matrix with the histogram values.
"""
function histogram2D(
    positions::Matrix{<:Number},
    values::Vector{<:Number},
    grid::SquareGrid;
    total::Bool=true,
    empty_nan::Bool=true,
)::Matrix{<:Number}

    (
        length(values) == size(positions, 2) ||
        throw(ArgumentError("histogram2D: `values` must have as many elements as `positions` \
        has columns, but I got length(`values`) = $(length(values)) and size(`positions`, 2) = \
        $(size(positions, 2))"))
    )

    return histogram2D(positions, values, grid.x_edges, grid.y_edges; total, empty_nan)

end

"""
    histogram2D(
        positions::Matrix{<:Number},
        x_edges::Vector{<:Number},
        y_edges::Vector{<:Number};
        <keyword arguments>
    )::Matrix{Float64}

Compute a 2D histogram of `positions`.

# Arguments

  - `positions::Matrix{<:Number}`: Values for which the histogram will be constructed. Each column corresponds to a value and each row is a dimension.
  - `x_edges::Vector{<:Number}`: A list of bin edges for the x axis.
  - `y_edges::Vector{<:Number}`: A list of bin edges for the y axis.
  - `empty_nan::Bool=true`: If NaN will be put into empty bins, 0 is used otherwise.

# Returns

  - A matrix with the counts.
"""
function histogram2D(
    positions::Matrix{<:Number},
    x_edges::Vector{<:Number},
    y_edges::Vector{<:Number};
    empty_nan::Bool=true,
)::Matrix{Float64}

    issorted(x_edges) || sort!(x_edges)
    issorted(y_edges) || sort!(y_edges)

    n_x_bins = length(x_edges) - 1
    n_y_bins = length(y_edges) - 1

    x_borders = (first(x_edges), last(x_edges))
    y_borders = (first(y_edges), last(y_edges))

    histogram = zeros(Float64, (n_x_bins, n_y_bins))

    # Compute the histogram, ignoring NaNs and positions outside the range
    for point in eachcol(positions)

        !any(isnan, point) || continue

        x = point[1]
        y = point[2]

        !(x > x_borders[2] || x < x_borders[1]) || continue
        !(y > y_borders[2] || y < y_borders[1]) || continue

        if x == x_borders[1]
            idx_x = 1
        else
            idx_x = searchsortedfirst(x_edges, x) - 1
        end

        if y == y_borders[1]
            idx_y = 1
        else
            idx_y = searchsortedfirst(y_edges, y) - 1
        end

        histogram[idx_x, idx_y] += 1.0

    end

    empty_nan && replace!(x -> iszero(x) ? NaN : x, histogram)

    return histogram

end

"""
    findIn2DGrid(
        positions::Matrix{<:Number},
        grid::SquareGrid;
        <keyword arguments>
    )::VecOrMat{Int}

Compute the linear or cartesian index of the pixel where each of the `positions` is located.

!!! note

    For `positions` outside the grid 0 is returned.

# Arguments

  - `positions::Matrix{<:Number}`: Target coordinates to be located in the grid. Each column corresponds to a value and each row is a dimension.
  - `grid::SquareGrid`: A square grid.
  - `cartesian::Bool=false`: If the resulting indices will be cartesian or linear.

# Returns

  - A vector with the linear indices or a matrix with cartesian indices.
"""
function findIn2DGrid(
    positions::Matrix{<:Number},
    grid::SquareGrid;
    cartesian::Bool=false,
)::VecOrMat{Int}

    # Compute the physical position of the grid borders
    x_borders = (first(grid.x_edges), last(grid.x_edges))
    y_borders = (first(grid.y_edges), last(grid.y_edges))

    if cartesian
        coordinates = zeros(Int, (2, size(positions, 2)))
    else
        coordinates = zeros(Int, size(positions, 2))
    end

    grid_linear_indices = LinearIndices(grid.n_bins)

    # Compute the linear indices, ignoring NaNs and positions outside the grid
    Threads.@threads for (idx, point) in collect(pairs(eachcol(positions)))

        !any(isnan, point) || continue

        x = point[1]
        y = point[2]

        !(x > x_borders[2] || x < x_borders[1]) || continue
        !(y > y_borders[2] || y < y_borders[1]) || continue

        if x == x_borders[1]
            idx_x = 1
        else
            idx_x = searchsortedfirst(grid.x_edges, x) - 1
        end

        if y == y_borders[1]
            idx_y = 1
        else
            idx_y = searchsortedfirst(grid.y_edges, y) - 1
        end

        if cartesian
            coordinates[:, idx] .= (idx_x, idx_y)
        else
            coordinates[idx] = grid_linear_indices[idx_x, idx_y]
        end

    end

    return coordinates

end

####################################################################################################
# 3D histograms
####################################################################################################

"""
    listHistogram3D(positions::Matrix{<:Number}, grid::CubicGrid)::Array{Vector{Int},3}

Compute a 3D histogram of `positions`, returning the list of indices that fall within each bin.

# Arguments

  - `positions::Matrix{<:Number}`: Positions of the points. Each column corresponds to a point and each row is a dimension.
  - `grid::CubicGrid`: A cubic grid.

# Returns

    - A tensor with the indices of the points within each bin.
"""
function listHistogram3D(
    positions::Matrix{<:Number},
    grid::CubicGrid,
)::Array{Vector{Int},3}

    # Compute the physical position of the grid borders
    x_borders =  (first(grid.x_edges), last(grid.x_edges))
    y_borders =  (first(grid.y_edges), last(grid.y_edges))
    z_borders =  (first(grid.z_edges), last(grid.z_edges))

    histogram = Array{Vector{Int}}(undef, grid.n_bins)
    for i in eachindex(histogram)
        histogram[i] = Int[]
    end

    # Compute the histogram, ignoring NaNs and positions outside the grid
    for (idx, point) in pairs(eachcol(positions))

        !any(isnan, point) || continue

        x = point[1]
        y = point[2]
        z = point[3]

        !(x > x_borders[2] || x < x_borders[1]) || continue
        !(y > y_borders[2] || y < y_borders[1]) || continue
        !(z > z_borders[2] || z < z_borders[1]) || continue

        if x == x_borders[1]
            idx_x = 1
        else
            idx_x = searchsortedfirst(grid.x_edges, x) - 1
        end

        if y == y_borders[1]
            idx_y = 1
        else
            idx_y = searchsortedfirst(grid.y_edges, y) - 1
        end

        if z == z_borders[1]
            idx_z = 1
        else
            idx_z = searchsortedfirst(grid.z_edges, z) - 1
        end

        push!(histogram[idx_x, idx_y, idx_z], idx)

    end

    return histogram

end

"""
    findIn3DGrid(
        positions::Matrix{<:Number},
        grid::CubicGrid;
        <keyword arguments>
    )::VecOrMat{Int}

Compute the linear or cartesian index of the voxel where each of the `positions` is located.

!!! note

    For `positions` outside the grid 0 is returned.

# Arguments

  - `positions::Matrix{<:Number}`: Target coordinates to be located in the grid. Each column corresponds to a value and each row is a dimension.
  - `grid::CubicGrid`: A cubic grid.
  - `cartesian::Bool=false`: If the resulting indices will be cartesian or linear.

# Returns

  - A vector with the linear indices or a matrix with cartesian indices.
"""
function findIn3DGrid(
    positions::Matrix{<:Number},
    grid::CubicGrid;
    cartesian::Bool=false,
)::VecOrMat{Int}

    # Compute the physical position of the grid borders
    x_borders =  (first(grid.x_edges), last(grid.x_edges))
    y_borders =  (first(grid.y_edges), last(grid.y_edges))
    z_borders =  (first(grid.z_edges), last(grid.z_edges))

    if cartesian
        coordinates = zeros(Int, (3, size(positions, 2)))
    else
        coordinates = zeros(Int, size(positions, 2))
    end

    grid_linear_indices = LinearIndices(grid.n_bins)

    # Compute the histogram, ignoring NaNs and positions outside the grid
    Threads.@threads for (idx, point) in collect(pairs(eachcol(positions)))

        !any(isnan, point) || continue

        x = point[1]
        y = point[2]
        z = point[3]

        !(x > x_borders[2] || x < x_borders[1]) || continue
        !(y > y_borders[2] || y < y_borders[1]) || continue
        !(z > z_borders[2] || z < z_borders[1]) || continue

        if x == x_borders[1]
            idx_x = 1
        else
            idx_x = searchsortedfirst(grid.x_edges, x) - 1
        end

        if y == y_borders[1]
            idx_y = 1
        else
            idx_y = searchsortedfirst(grid.y_edges, y) - 1
        end

        if z == z_borders[1]
            idx_z = 1
        else
            idx_z = searchsortedfirst(grid.z_edges, z) - 1
        end

        if cartesian
            coordinates[:, idx] .= (idx_x, idx_y, idx_z)
        else
            coordinates[idx] = grid_linear_indices[idx_x, idx_y, idx_z]
        end

    end

    return coordinates

end

"""
    histogram3D(
        positions::Matrix{<:Number},
        values::Vector{<:Number},
        grid::CubicGrid;
        <keyword arguments>
    )::Array{<:Number,3}

Compute a 3D histogram of `values`.

# Arguments

  - `positions::Matrix{<:Number}`: Positions of the values in the grid. Each column corresponds to a value and each row is a dimension.
  - `values::Vector{<:Number}`: The values that will be added up in each square bin, according to their `positions`.
  - `grid::CubicGrid`: A cubic grid.
  - `total::Bool=true`: If the sum (`total` = true) or the mean (`total` = false) of `values` will be computed for each bin.
  - `empty_nan::Bool=true`: If NaN will be put into empty bins, 0 is used otherwise.

# Returns

  - A 3D tensor with the histogram values.
"""
function histogram3D(
    positions::Matrix{<:Number},
    values::Vector{<:Number},
    grid::CubicGrid;
    total::Bool=true,
    empty_nan::Bool=true,
)::Array{<:Number,3}

    (
        length(values) == size(positions, 2) ||
        throw(ArgumentError("histogram3D: `values` must have as many elements as `positions` \
        has columns, but I got length(`values`) = $(length(values)) and size(`positions`, 2) = \
        $(size(positions, 2))"))
    )

    # Compute the physical position of the grid borders
    x_borders =  (first(grid.x_edges), last(grid.x_edges))
    y_borders =  (first(grid.y_edges), last(grid.y_edges))
    z_borders =  (first(grid.z_edges), last(grid.z_edges))

    histogram = zeros(runtimeType(values), grid.n_bins)
    counts = zeros(Int, grid.n_bins)

    # Compute the histogram, ignoring NaNs and positions outside the grid
    for (i, point) in pairs(eachcol(positions))

        !isnan(values[i]) || continue
        !any(isnan, point) || continue

        x = point[1]
        y = point[2]
        z = point[3]

        !(x > x_borders[2] || x < x_borders[1]) || continue
        !(y > y_borders[2] || y < y_borders[1]) || continue
        !(z > z_borders[2] || z < z_borders[1]) || continue

        if x == x_borders[1]
            idx_x = 1
        else
            idx_x = searchsortedfirst(grid.x_edges, x) - 1
        end

        if y == y_borders[1]
            idx_y = 1
        else
            idx_y = searchsortedfirst(grid.y_edges, y) - 1
        end

        if z == z_borders[1]
            idx_z = 1
        else
            idx_z = searchsortedfirst(grid.z_edges, z) - 1
        end

        histogram[idx_x, idx_y, idx_z] += values[i]
        counts[idx_x, idx_y, idx_z] += 1

    end

    if empty_nan
        println("BIEN")
        # Set empty bins to NaN
        nan = NaN * unit(first(values))
        Threads.@threads for i in eachindex(histogram)
            if iszero(counts[i])
                histogram[i] = nan
            end
        end
    end

    if !total
        # Compute the mean value instead of just the sum for each bin
        Threads.@threads for i in eachindex(histogram)
            if !iszero(counts[i])
                histogram[i] /= counts[i]
            end
        end
    end

    return histogram

end
