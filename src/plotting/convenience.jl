####################################################################################################
# Opinionated convenience functions
####################################################################################################

"""
    scatterPlot(
        simulation_paths::Vector{String},
        slice::IndexType,
        x_quantity::Symbol,
        y_quantity::Symbol;
        <keyword arguments>
    )::Nothing

Plot two quantities as a scatter plot, one marker for every cell/particle.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `x_quantity::Symbol`: Quantity for the x axis. It can be any of the valid quantities of [`scatterQty`](@ref).
  - `y_quantity::Symbol`: Quantity for the y axis. It can be any of the valid quantities of [`scatterQty`](@ref).
  - `xlog::Bool=false`: If true, sets the x axis to ``\\log_{10}``(`x_quantity`).
  - `ylog::Bool=false`: If true, sets the y axis to ``\\log_{10}``(`y_quantity`).
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daScatterGalaxy`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function scatterPlot(
    simulation_paths::Vector{String},
    slice::IndexType,
    x_quantity::Symbol,
    y_quantity::Symbol;
    xlog::Bool=false,
    ylog::Bool=false,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    title::Union{Symbol,<:AbstractString}="",
    theme::Attributes=Theme(),
)::Nothing

    x_plot_params = getLabelArgs(x_quantity; log=xlog)
    y_plot_params = getLabelArgs(y_quantity; log=ylog)

    base_request = mergeRequests(x_plot_params.request, y_plot_params.request, ff_request)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    for (i, simulation_path) in pairs(simulation_paths)

        plotSnapshot(
            [simulation_path],
            request,
            [scatter!];
            pf_kwargs=[(; markersize=3)],
            output_path,
            base_filename="$(basename(simulation_path))_$(y_quantity)_vs_$(x_quantity)",
            slice,
            transform_box=true,
            translation,
            rotation,
            filter_function,
            da_functions=[daScatterGalaxy],
            da_args=[(x_quantity, y_quantity)],
            da_kwargs=[
                (;
                    x_log=x_plot_params.log_unit,
                    y_log=y_plot_params.log_unit,
                    filter_function=extra_filter,
                    ic_gen=ring(ic_gens, i),
                ),
            ],
            x_unit=x_plot_params.unit,
            y_unit=y_plot_params.unit,
            x_exp_factor=x_plot_params.exp_factor,
            y_exp_factor=y_plot_params.exp_factor,
            xaxis_qty_label=x_plot_params.qty_label,
            yaxis_qty_label=y_plot_params.qty_label,
            xaxis_label=x_plot_params.label,
            yaxis_label=y_plot_params.label,
            theme,
            title,
        )

    end

    return nothing

end

"""
    scatterDensityMap(
        simulation_paths::Vector{String},
        slice::IndexType,
        x_quantity::Union{Symbol,AbstractPlotQuantity},
        y_quantity::Union{Symbol,AbstractPlotQuantity};
        <keyword arguments>
    )::Nothing

Plot two quantities as a density scatter plot (2D histogram).

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `x_quantity::Union{Symbol,AbstractPlotQuantity}`: Quantity for the x axis. It can be any of the valid quantities of [`scatterQty`](@ref).
  - `y_quantity::Union{Symbol,AbstractPlotQuantity}`: Quantity for the y axis. It can be any of the valid quantities of [`scatterQty`](@ref).
  - `x_range::Union{NTuple{2,<:Number},Nothing}=nothing`: x axis range. If set to `nothing`, the extrema of the values will be used.
  - `y_range::Union{NTuple{2,<:Number},Nothing}=nothing`: y axis range. If set to `nothing`, the extrema of the values will be used.
  - `xlog::Bool=false`: If true, sets everything so the x axis is ``\\log_{10}``(`x_quantity`).
  - `ylog::Bool=false`: If true, sets everything so the y axis is ``\\log_{10}``(`y_quantity`).
  - `n_bins::Int=100`: Number of bins per side of the grid.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daScatterDensity`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `colorbar::Bool=false`: If a colorbar will be added.
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function scatterDensityMap(
    simulation_paths::Vector{String},
    slice::IndexType,
    x_quantity::Union{Symbol,AbstractPlotQuantity},
    y_quantity::Union{Symbol,AbstractPlotQuantity};
    x_range::Union{NTuple{2,<:Number},Nothing}=nothing,
    y_range::Union{NTuple{2,<:Number},Nothing}=nothing,
    xlog::Bool=false,
    ylog::Bool=false,
    n_bins::Int=100,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    colorbar::Bool=false,
    title::Union{Symbol,<:AbstractString}="",
    theme::Attributes=Theme(),
)::Nothing

    x_plot_params = getLabelArgs(x_quantity; log=xlog)
    y_plot_params = getLabelArgs(y_quantity; log=ylog)

    base_request = mergeRequests(x_plot_params.request, y_plot_params.request, ff_request)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    xname = getQuantityName(x_quantity)
    yname = getQuantityName(y_quantity)

    for (i, simulation_path) in pairs(simulation_paths)

        plotSnapshot(
            [simulation_path],
            request,
            [heatmap!];
            output_path,
            base_filename="$(basename(simulation_path))_$(yname)_vs_$(xname)",
            slice,
            transform_box=true,
            translation,
            rotation,
            filter_function,
            da_functions=[daScatterDensity],
            da_args=[(x_quantity, y_quantity)],
            da_kwargs=[
                (;
                    x_range,
                    y_range,
                    x_log=x_plot_params.log_unit,
                    y_log=y_plot_params.log_unit,
                    n_bins,
                    filter_function=extra_filter,
                    ic_gen=ring(ic_gens, i),
                ),
            ],
            x_unit=x_plot_params.unit,
            y_unit=y_plot_params.unit,
            x_exp_factor=x_plot_params.exp_factor,
            y_exp_factor=y_plot_params.exp_factor,
            xaxis_qty_label=x_plot_params.qty_label,
            yaxis_qty_label=y_plot_params.qty_label,
            xaxis_label=x_plot_params.label,
            yaxis_label=y_plot_params.label,
            theme=merge(theme, Theme(size=(880, 720), Colorbar=(label=L"\log_{10} \, #",))),
            title,
            colorbar,
        )

    end

    return nothing

end

"""
    scatterDensityMap(
        simulation_paths::Vector{String},
        slice::IndexType,
        x_quantity::Union{Symbol,AbstractPlotQuantity},
        y_quantity::Union{Symbol,AbstractPlotQuantity},
        z_quantity::Union{Symbol,AbstractPlotQuantity};
        <keyword arguments>
    )::Nothing

Plot two quantities as a density scatter plot (2D histogram), weighted by `z_quantity`.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `x_quantity::Union{Symbol,AbstractPlotQuantity}`: Quantity for the x axis. It can be any of the valid quantities of [`scatterQty`](@ref).
  - `y_quantity::Union{Symbol,AbstractPlotQuantity}`: Quantity for the y axis. It can be any of the valid quantities of [`scatterQty`](@ref).
  - `z_quantity::Union{Symbol,AbstractPlotQuantity}`: Quantity for the weights. It can be any of the valid quantities of [`scatterQty`](@ref).
  - `x_range::Union{NTuple{2,<:Number},Nothing}=nothing`: x axis range. If set to `nothing`, the extrema of the values will be used.
  - `y_range::Union{NTuple{2,<:Number},Nothing}=nothing`: y axis range. If set to `nothing`, the extrema of the values will be used.
  - `xlog::Bool=false`: If true, sets everything so the x axis is ``\\log_{10}``(`x_quantity`).
  - `ylog::Bool=false`: If true, sets everything so the y axis is ``\\log_{10}``(`y_quantity`).
  - `total::Bool=true`: If the sum (default) or the mean of `z_quantity` will be used as the value of each bin.
  - `n_bins::Int=100`: Number of bins per side of the grid.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daScatterWeightedDensity`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `colorbar::Bool=false`: If a colorbar will be added.
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function scatterDensityMap(
    simulation_paths::Vector{String},
    slice::IndexType,
    x_quantity::Union{Symbol,AbstractPlotQuantity},
    y_quantity::Union{Symbol,AbstractPlotQuantity},
    z_quantity::Union{Symbol,AbstractPlotQuantity};
    x_range::Union{NTuple{2,<:Number},Nothing}=nothing,
    y_range::Union{NTuple{2,<:Number},Nothing}=nothing,
    xlog::Bool=false,
    ylog::Bool=false,
    total::Bool=true,
    n_bins::Int=100,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    colorbar::Bool=false,
    title::Union{Symbol,<:AbstractString}="",
    theme::Attributes=Theme(),
)::Nothing

    x_plot_params = getLabelArgs(x_quantity; log=xlog)
    y_plot_params = getLabelArgs(y_quantity; log=ylog)
    z_plot_params = getLabelArgs(z_quantity; log=true)

    base_request = mergeRequests(
        x_plot_params.request,
        y_plot_params.request,
        z_plot_params.request,
        ff_request,
    )

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    xname = getQuantityName(x_quantity)
    yname = getQuantityName(y_quantity)

    for (i, simulation_path) in pairs(simulation_paths)

        plotSnapshot(
            [simulation_path],
            request,
            [heatmap!];
            output_path,
            base_filename="$(basename(simulation_path))_$(yname)_vs_$(xname)",
            slice,
            transform_box=true,
            translation,
            rotation,
            filter_function,
            da_functions=[daScatterWeightedDensity],
            da_args=[(x_quantity, y_quantity, z_quantity)],
            da_kwargs=[
                (;
                    x_range,
                    y_range,
                    x_log=x_plot_params.log_unit,
                    y_log=y_plot_params.log_unit,
                    total,
                    n_bins,
                    filter_function=extra_filter,
                    ic_gen=ring(ic_gens, i),
                ),
            ],
            x_unit=x_plot_params.unit,
            y_unit=y_plot_params.unit,
            x_exp_factor=x_plot_params.exp_factor,
            y_exp_factor=y_plot_params.exp_factor,
            xaxis_qty_label=x_plot_params.qty_label,
            yaxis_qty_label=y_plot_params.qty_label,
            xaxis_label=x_plot_params.label,
            yaxis_label=y_plot_params.label,
            theme=merge(theme, Theme(size=(880, 720), Colorbar=(label=z_plot_params.label,))),
            title,
            colorbar,
        )

    end

    return nothing

end

"""
    vtkFiles(
        simulation_paths::Vector{String},
        slice::IndexType,
        quantity::Symbol;
        <keyword arguments>
    )::Nothing

Write files in the VTK format with the ``\\log_{10}`` of a given `quantity` at each bin of a cubic grid.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `quantity::Symbol`: Target quantity. It can only be a quantity valid for [`scatterQty`](@ref).
  - `field_type::Symbol`: If the field is made up of `:particles` or Voronoi `:cells`.
  - `density::Bool=false`: If the projection will be of the volume density of `quantity`, or just `quantity`.
  - `l_unit::Unitful.Units=u"pc"`: Length unit.
  - `box_size::Unitful.Length=BOX_L[]`: Physical side length of the cubic grid
  - `resolution::Int=150`: Number of bins per side of the cubic grid.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`quantity3DProjection`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
"""
function vtkFiles(
    simulation_paths::Vector{String},
    slice::IndexType,
    quantity::Symbol;
    field_type::Symbol=:cells,
    density::Bool=false,
    l_unit::Unitful.Units=u"pc",
    box_size::Unitful.Length=BOX_L[],
    resolution::Int=150,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
)::Nothing

    plot_params = QTY_REGISTRY[quantity]

    if field_type == :cells
        extra_request = Dict(plot_params.cp_type => ["POS ", "RHO "])
    else
        extra_request = Dict(plot_params.cp_type => ["POS "])
    end

    base_request = mergeRequests(plot_params.request, ff_request, extra_request)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    # Set up the grid
    grid = CubicGrid(box_size, resolution)

    x_edges = ustrip.(l_unit, grid.x_edges)
    y_edges = ustrip.(l_unit, grid.y_edges)
    z_edges = ustrip.(l_unit, grid.z_edges)

    temp_folder = joinpath(output_path, "_vtk_files")

    plotSnapshot(
        simulation_paths,
        request,
        [scatter!];
        output_path=temp_folder,
        base_filename="$(quantity)",
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[quantity3DProjection],
        da_args=[(grid, quantity, field_type)],
        da_kwargs=[
            (;
                density=density ? l_unit : nothing,
                filter_function=extra_filter,
                ic_gen=ring(ic_gens, i),
            ) for i in eachindex(simulation_paths)
        ],
        save_figures=false,
        backup_raw_results=true,
    )

    jldopen(joinpath(temp_folder, "$(quantity)_raw.jld2"), "r") do jld_file

        snaps = keys(jld_file)

        for snap in snaps

            for simulation_path in simulation_paths

                dataset_key = "$(snap)/$(basename(simulation_path))"

                filename = joinpath(
                    output_path,
                    "$(basename(simulation_path))_$(snap)_$(quantity)",
                )

                vtk_grid(filename, x_edges, y_edges, z_edges) do vtk
                    vtk["density"] = jld_file[dataset_key]
                end

            end

        end

    end

    rm(temp_folder; recursive=true)

    return nothing

end

"""
    radialProfile(
        simulation_paths::Vector{String},
        slice::IndexType,
        quantity::Symbol;
        <keyword arguments>
    )::Nothing

Plot a radial profile.

!!! note

    This method plots one quantity for several simulations in one figure.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). It works over the longest simulation. Starts at 1 and out of bounds indices are ignored.
  - `quantity::Symbol`: Target quantity. It can be any of the valid quantities of [`scatterQty`](@ref).
  - `norm::Union{Symbol,Nothing}=nothing`: The value of `quantity` in each bin will be divided by the corresponding value of `norm`. It can be any of the valid quantities of [`scatterQty`](@ref). If set to `nothing`, no operation is applied.
  - `radius::Number=DISK_R[]`: Radius of the profile.
  - `shift::Number=zero(radius)`: Distance of the first bin edge to the center.
  - `n_bins::Int=60`: Number of bins.
  - `ylog::Bool=false`: If true, returns the profile of ``\\log_{10}``(`quantity`) (after dividing by `norm`).
  - `r25::Bool=false`: Set the x axis (radial distances) to units of R25 (radius at which the B-band surface brightness falls to 25 mag * arcsec^−2). The `radius` should be dimensionless accordingly.
  - `flat::Bool=true`: If the profile will be 2D (rings), or 3D (spherical shells).
  - `total::Bool=true`: If the sum (default) or the mean of `quantity` will be computed for each bin. This affects the values of `norm` too.
  - `cumulative::Bool=false`: If the profile will be accumulated (after dividing by `norm`).
  - `density::Bool=true`: If the profile will be of the density of `quantity` (after dividing by `norm`).
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daProfile`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function radialProfile(
    simulation_paths::Vector{String},
    slice::IndexType,
    quantity::Symbol;
    norm::Union{Symbol,Nothing}=nothing,
    radius::Number=DISK_R[],
    shift::Number=zero(radius),
    n_bins::Int=60,
    ylog::Bool=false,
    r25::Bool=false,
    flat::Bool=true,
    total::Bool=true,
    cumulative::Bool=false,
    density::Bool=true,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    title::Union{Symbol,<:AbstractString}="",
    theme::Attributes=Theme(),
)::Nothing

    plot_params = QTY_REGISTRY[quantity]

    # Compute the unit and request of the norm
    if isnothing(norm)
        qty_label     = plot_params.qty_label
        u_norm       = Unitful.NoUnits
        norm_request = Dict{Symbol,Vector{String}}()
    else
        n_plot_params = QTY_REGISTRY[norm]
        qty_label     = LaTeXString(plot_params.qty_label * L"\, / \," * n_plot_params.qty_label)
        u_norm        = n_plot_params.unit
        norm_request  = n_plot_params.request
    end

    # Compute the unit of the bins
    if density
        u_bin = flat ? u"kpc"^2 : u"kpc"^3
    else
        u_bin = Unitful.NoUnits
    end

    # Compute the unit of the y axis
    yunit = plot_params.unit / u_norm / u_bin

    # Compute the label of the y axis
    ylabel = getLabel(qty_label, 0, yunit)

    if ylog
        yaxis_label  = L"\log_{10} \, " * ylabel
        y_log        = yunit
    else
        yaxis_label  = ylabel
        y_log        = nothing
    end

    base_request = mergeRequests(
        plot_params.request,
        norm_request,
        ff_request,
        Dict(plot_params.cp_type=>["POS "]),
    )

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    grid = LinearGrid(shift, radius, n_bins)

    if isone(length(simulation_paths))
        base_filename = "$(basename(simulation_paths[1]))_$(quantity)_radial_profile"
    else
        base_filename = "$(quantity)_radial_profile"
    end

    plotSnapshot(
        simulation_paths,
        request,
        [lines!];
        output_path,
        base_filename,
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[daProfile],
        da_args=[(quantity, grid)],
        da_kwargs=[
            (;
                norm,
                y_log,
                r25,
                flat,
                total,
                cumulative,
                density,
                filter_function=extra_filter,
                ic_gen=ring(ic_gens, i),
            ) for i in eachindex(simulation_paths)
        ],
        x_unit=r25 ? Unitful.NoUnits : u"kpc",
        y_unit=ylog ? Unitful.NoUnits : yunit,
        yaxis_label,
        xaxis_qty_label=r25 ? L"R \, / \, \text{R}_{25}" : L"R",
        theme=merge(
            theme,
            Theme(
                size=(1200, 880),
                Axis=(aspect=nothing,),
                Legend=(valign=:top, nbanks=1, margin=(0, 2, 0, 2)),
            ),
        ),
        sim_labels,
        title,
    )

    return nothing

end

"""
    radialProfile(
        simulation_paths::Vector{String},
        slice::IndexType,
        quantities::Vector{Symbol},
        ylabel::AbstractString;
        <keyword arguments>
    )::Nothing

Plot a density profile.

!!! note

    This method plots several quantities for one simulations in one figure.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `quantities::Vector{Symbol}`: Target quantities. They can be any of the valid quantities of [`scatterQty`](@ref).
  - `q_var_name::AbstractString`: Name of the variable for the y axis.
  - `q_unit::Unitful.Units=Unitful.NoUnits`: Unit of `quantities`. All must have the same units.
  - `norm::Union{Symbol,Nothing}=nothing`: The value of `quantity` in each bin will be divided by the corresponding value of `norm`. It can be any of the valid quantities of [`scatterQty`](@ref). If set to `nothing`, no operation is applied.
  - `radius::Number=DISK_R[]`: Radius of the profile.
  - `n_bins::Int=60`: Number of bins.
  - `ylog::Bool=false`: If true, returns the profile of ``\\log_{10}``(`quantity`) (after dividing by `norm`).
  - `r25::Bool=false`: Set the x axis (radial distances) to units of R25 (radius at which the B-band surface brightness falls to 25 mag * arcsec^−2). The `radius` should be dimensionless accordingly.
  - `flat::Bool=true`: If the profile will be 2D (rings), or 3D (spherical shells).
  - `total::Bool=true`: If the sum (default) or the mean of `quantity` will be computed for each bin. This affects the values of `norm` too.
  - `cumulative::Bool=false`: If the profile will be accumulated (after dividing by `norm`).
  - `density::Bool=true`: If the profile will be of the density of `quantity` (after dividing by `norm`).
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daProfile`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function radialProfile(
    simulation_paths::Vector{String},
    slice::IndexType,
    quantities::Vector{Symbol},
    q_qty_label::AbstractString;
    q_unit::Unitful.Units=Unitful.NoUnits,
    norm::Union{Symbol,Nothing}=nothing,
    radius::Number=DISK_R[],
    n_bins::Int=60,
    ylog::Bool=false,
    r25::Bool=false,
    flat::Bool=true,
    total::Bool=true,
    cumulative::Bool=false,
    density::Bool=true,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    title::Union{Symbol,<:AbstractString}="",
    theme::Attributes=Theme(),
)::Nothing

    # Compute the unit and request of the norm
    if isnothing(norm)
        qty_label    = q_qty_label
        u_norm       = Unitful.NoUnits
        norm_request = Dict{Symbol,Vector{String}}()
    else
        n_plot_params = QTY_REGISTRY[norm]
        qty_label     = LaTeXString(q_qty_label * L"\, / \," * n_plot_params.qty_label)
        u_norm        = n_plot_params.unit
        norm_request  = n_plot_params.request
    end

    # Compute the unit of the bins
    if density
        u_bin = flat ? u"kpc"^2 : u"kpc"^3
    else
        u_bin = Unitful.NoUnits
    end

    # Compute the unit of the y axis
    yunit = q_unit / u_norm / u_bin

    # Compute the label of the y axis
    ylabel = getLabel(qty_label, 0, yunit)

    if ylog
        yaxis_label = L"\log_{10} \, " * ylabel
        y_log       = yunit
    else
        yaxis_label = ylabel
        y_log       = nothing
    end

    base_request = mergeRequests(
        norm_request,
        ff_request,
        Dict(QTY_REGISTRY[quantity].cp_type => ["POS "] for quantity in quantities),
        [QTY_REGISTRY[quantity].request for quantity in quantities]...,
    )

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    grid = LinearGrid(zero(radius), radius, n_bins)

    for (i, simulation_path) in pairs(simulation_paths)

        plotSnapshot(
            fill(simulation_path, length(quantities)),
            request,
            [lines!];
            output_path,
            base_filename="$(basename(simulation_path))_radial_profile",
            slice,
            transform_box=true,
            translation,
            rotation,
            filter_function,
            da_functions=[daProfile],
            da_args=[(quantity, grid) for quantity in quantities],
            da_kwargs=[
                (;
                    norm,
                    y_log,
                    r25,
                    flat,
                    total,
                    cumulative,
                    density,
                    filter_function=extra_filter,
                    ic_gen=ring(ic_gens, i),
                ),
            ],
            x_unit=r25 ? Unitful.NoUnits : u"kpc",
            y_unit=ylog ? Unitful.NoUnits : yunit,
            yaxis_label,
            xaxis_qty_label=r25 ? L"R \, / \, \text{R}_{25}" : L"R",
            theme=merge(
                theme,
                Theme(
                    size=(1200, 880),
                    Axis=(aspect=nothing,),
                    Legend=(valign=:top, nbanks=1, margin=(0, 2, 0, 2)),
                ),
            ),
            sim_labels=string.(quantities),
            title,
        )

    end

    return nothing

end

"""
    stellarHistory(
        simulation_paths::Vector{String},
        slice::IndexType,
        quantity::Symbol;
        <keyword arguments>
    )::Nothing

Plot the evolution of a given stellar `quantity` using the stellar ages at a given instant in time.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). It works over the longest simulation. Starts at 1 and out of bounds indices are ignored.
  - `quantity::Symbol=:sfr`: Target quantity. The options are:

      + `:sfr`                 -> Star formation rate.
      + `:ssfr`                -> The specific star formation rate.
      + `:stellar_mass`        -> Stellar mass.
      + `:stellar_metallicity` -> Mass fraction of all elements above He in the stars (solar units).
  - `n_bins::Int=100`: Number of bins.
  - `ylog::Bool=false`: If true, returns the profile of ``\\log_{10}``(`quantity`) (after dividing by `norm`).
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daStellarHistory`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function stellarHistory(
    simulation_paths::Vector{String},
    slice::IndexType;
    quantity::Symbol=:sfr,
    n_bins::Int=100,
    ylog::Bool=false,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    theme::Attributes=Theme(),
)::Nothing

    x_plot_params = getLabelArgs(:physical_time; log=false)
    y_plot_params = getLabelArgs(quantity; log=ylog)

    base_request = mergeRequests(
        Dict(:stellar => ["GAGE", "MASS"]),
        y_plot_params.request,
        ff_request,
    )

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    if isone(length(simulation_paths))
        base_filename = "$(basename(simulation_paths[1]))_$(quantity)_history"
    else
        base_filename = "$(quantity)_history"
    end

    plotSnapshot(
        simulation_paths,
        request,
        [lines!];
        output_path,
        base_filename,
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[daStellarHistory],
        da_kwargs=[(; quantity, n_bins, ylog, filter_function=extra_filter)],
        x_unit=x_plot_params.unit,
        y_unit=y_plot_params.unit,
        x_exp_factor=x_plot_params.exp_factor,
        y_exp_factor=y_plot_params.exp_factor,
        xaxis_qty_label=x_plot_params.qty_label,
        yaxis_qty_label=y_plot_params.qty_label,
        xaxis_label=x_plot_params.label,
        yaxis_label=y_plot_params.label,
        theme=merge(
            theme,
            Theme(
                size=(1200, 880),
                Axis=(aspect=nothing,),
                Legend=(valign=:top, nbanks=1, margin=(0, 2, 0, 2)),
            ),
        ),
        sim_labels,
    )

    return nothing

end

"""
    histogram(
        simulation_paths::Vector{String},
        slice::IndexType,
        quantity::Symbol,
        range::NTuple{2,<:Number};
        <keyword arguments>
    )::Nothing

Plot a histogram of `quantity`.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). It works over the longest simulation. Starts at 1 and out of bounds indices are ignored.
  - `quantity::Symbol`: Target quantity. It can be any of the valid quantities of [`scatterQty`](@ref).
  - `n_bins::Int=100`: Number of bins.
  - `line::Bool=true`: If the histogram will be plotted with a line or with bars.
  - `norm::Int=0`: Number of count that will be use to normalize the histogram. If left as 0, the histogram will be normalize with the maximum bin count.
  - `range::Union{NTuple{2,<:Number},Nothing}=nothing,`: Range of values for the histogram. If set to `nothing`, the extrema of the values will be used.
  - `xlog::Bool=false`: If the histogram bins will be logarithmic.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daHistogram`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.ç
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function histogram(
    simulation_paths::Vector{String},
    slice::IndexType,
    quantity::Symbol;
    n_bins::Int=100,
    line::Bool=true,
    norm::Int=0,
    range::Union{NTuple{2,<:Number},Nothing}=nothing,
    xlog::Bool=false,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    title::Union{Symbol,<:AbstractString}="",
    theme::Attributes=Theme(),
)::Nothing

    plot_params = getLabelArgs(quantity; log=xlog)

    base_request = mergeRequests(plot_params.request, ff_request)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    if isnothing(range)
        da_args = [(quantity, n_bins)]
    else
        grid    = LinearGrid(range..., n_bins; log=xlog)
        da_args = [(quantity, grid)]
    end

    if isPositive(norm)
        yaxis_qty_label = L"\mathrm{Counts \, / \, %$(norm)}"
    else
        yaxis_qty_label = L"\mathrm{Counts \, / \, \max(Counts)}"
    end

    if isone(length(simulation_paths))
        base_filename = "$(basename(simulation_paths[1]))_$(quantity)_histogram"
    else
        base_filename = "$(quantity)_histogram"
    end

    plotSnapshot(
        simulation_paths,
        request,
        line ? [lines!] : [barplot!];
        output_path,
        base_filename,
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[daHistogram],
        da_args,
        da_kwargs=[
            (;
                log=xlog,
                norm,
                filter_function=extra_filter,
                ic_gen=ring(ic_gens, i),
            ) for i in eachindex(simulation_paths)
        ],
        x_unit=plot_params.unit,
        x_exp_factor=plot_params.exp_factor,
        xaxis_qty_label=plot_params.qty_label,
        yaxis_qty_label,
        xaxis_label=plot_params.label,
        theme=merge(theme, Theme(Legend=(nbanks=1, valign=:top, margin=(0, 10, 0, 0)),)),
        sim_labels,
        title,
    )

    return nothing

end

"""
    rotationCurve(
        simulation_paths::Vector{String},
        slice::IndexType;
        <keyword arguments>
    )::Nothing

Plot the rotation curve of several simulations.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). It works over the longest simulation. Starts at 1 and out of bounds indices are ignored.
  - `R::Unitful.Length=DISK_R[]`: Maximum radial distance for the rotation curve.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daRotationCurve`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function rotationCurve(
    simulation_paths::Vector{String},
    slice::IndexType;
    R::Unitful.Length=DISK_R[],
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    title::Union{Symbol,<:AbstractString}="",
    theme::Attributes=Theme(),
)::Nothing

    x_plot_params = QTY_REGISTRY[:stellar_radial_distance]
    y_plot_params = QTY_REGISTRY[:stellar_circular_velocity]

    base_request = mergeRequests(x_plot_params.request, y_plot_params.request, ff_request)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    if isone(length(simulation_paths))
        base_filename = "$(basename(simulation_paths[1]))_rotation_curve"
    else
        base_filename = "rotation_curve"
    end

    plotSnapshot(
        simulation_paths,
        request,
        [lines!];
        output_path,
        base_filename,
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[daRotationCurve],
        da_kwargs=[(; R, filter_function=extra_filter)],
        smooth=2,
        x_unit=x_plot_params.unit,
        y_unit=y_plot_params.unit,
        x_exp_factor=x_plot_params.exp_factor,
        y_exp_factor=y_plot_params.exp_factor,
        x_scale_func=identity,
        y_scale_func=identity,
        xaxis_qty_label=x_plot_params.qty_label,
        yaxis_qty_label=y_plot_params.qty_label,
        theme=merge(theme, Theme(size=(1200, 880), Axis=(aspect=nothing,))),
        sim_labels,
        title,
    )

    return nothing

end

"""
    gasBarPlot(
        simulation_paths::Vector{String},
        slice::IndexType,
        quantity::Symbol,
        edges::Vector{<:Number};
        <keyword arguments>
    )::Nothing

Plot a bar plot of the gas fractions, where the bins are a given gas `quantity`.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `quantity::Symbol`: Target quantity. It can be any of the valid quantities of [`scatterQty`](@ref) with the cell/particle type `:gas`.
  - `edges::Vector{<:Number}`: A list of bin edges for `quantity`.
  - `components::Vector{Symbol}=[:ode_ionized, :ode_atomic, :ode_molecular_stellar]`: List of gas components to be considered. The fractions will be normalized to this list of components. See [`COMPONENTS`](@ref) for options.
  - `ylog::Bool=false`: If true, sets everything so the y axis is ``\\log_{10}``(`quantity`).
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daBarGasFractions`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function gasBarPlot(
    simulation_paths::Vector{String},
    slice::IndexType,
    quantity::Symbol,
    edges::Vector{<:Number};
    components::Vector{Symbol}=[:ode_ionized, :ode_atomic, :ode_molecular_stellar],
    ylog::Bool=false,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    title::Union{Symbol,<:AbstractString}="",
    theme::Attributes=Theme(),
)::Nothing

    plot_params = getLabelArgs(quantity; log=ylog)

    gas_requests = [QTY_REGISTRY[Symbol(component, :_mass)].request for component in components]

    base_request = mergeRequests(plot_params.request, ff_request, gas_requests...)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    # Set arguments for the y axis
    ticks = ustrip.(plot_params.unit, edges)
    y_ticks = ylog ? log10.(ticks) : ticks

    # Compute the number of bins
    n_bins  = length(edges) - 1

    # Compute the number of bars per bin
    n_bars = length(components)

    # Compute the dodge argument for `barplot!`
    dodge = repeat(1:n_bars, outer=n_bins)

    # Compute the axis ticks
    ticks = [string(round((y_ticks[i] + y_ticks[i + 1]) / 2, sigdigits=2)) for i in 1:n_bins]

    current_theme = merge(
        theme,
        Theme(
            size=(1200, 880),
            Legend=(nbanks=1, valign=:top),
            Axis=(
                aspect=nothing,
                limits=(nothing, 105, nothing, nothing),
                xticks=[0, 25, 50, 75, 100],
                yticks=(1:n_bins, ticks),
            ),
            BarPlot=(
                flip_labels_at=10,
                label_formatter=barPlotLabelFormater,
                label_size=35,
            ),
        ),
        DEFAULT_THEME,
        theme_latexfonts(),
    )

    # Set the color list
    colors = safeSlice(current_theme[:palette][:color][], dodge)

    for (i, simulation_path) in pairs(simulation_paths)

        plotSnapshot(
            [simulation_path],
            request,
            [barplot!];
            pf_kwargs=[(; dodge, color=colors, direction=:x, bar_labels=:y)],
            output_path,
            base_filename="$(basename(simulation_path))_$(quantity)_vs_mass_fractions",
            slice,
            transform_box=true,
            translation,
            rotation,
            filter_function,
            da_functions=[daBarGasFractions],
            da_args=[(quantity, LinearGrid(edges; log=ylog))],
            da_kwargs=[(; components, filter_function=extra_filter, ic_gen=ring(ic_gens, i))],
            post_processing=ppBarPlotLabels,
            pp_args=(reverse(components),),
            pp_kwargs=(; colors=reverse(colors)),
            y_unit=plot_params.unit,
            y_exp_factor=plot_params.exp_factor,
            yaxis_qty_label=plot_params.qty_label,
            xaxis_label=L"\text{Mass fraction} \,\, [%]",
            yaxis_label=plot_params.label,
            theme=current_theme,
            title,
        )

    end

    return nothing

end

"""
    compareMolla2015(
        simulation_paths::Vector{String},
        slice::IndexType,
        quantity::Symbol;
        <keyword arguments>
    )::Nothing

Plot a profile with the corresponding experimental values of the Milky Way from Mollá et al. (2015).

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). It works over the longest simulation. Starts at 1 and out of bounds indices are ignored.
  - `quantity::Symbol`: Quantity for the y axis. The options are:

      + `:stellar_area_density`               -> Stellar mass surface density.
      + `:sfr_area_density`                   -> Star formation rate surface density.
      + `:ode_molecular_area_density`         -> Molecular mass surface density.
      + `:ode_cold_area_density`              -> Cold mass (everything but ionized and atomic) surface density.
      + `:ode_molecular_stellar_area_density` -> Molecular + stellar mass surface density.
      + `:br_molecular_area_density`          -> Molecular mass surface density, computed using the pressure relation in Blitz et al. (2006).
      + `:ode_atomic_area_density`            -> Atomic mass surface density.
      + `:br_atomic_area_density`             -> Atomic mass surface density, computed using the pressure relation in Blitz et al. (2006).
      + `:O_stellar_abundance`                -> Stellar abundance of oxygen, as ``12 + \\log_{10}(\\mathrm{O \\, / \\, H})``.
      + `:N_stellar_abundance`                -> Stellar abundance of nitrogen, as ``12 + \\log_{10}(\\mathrm{N \\, / \\, H})``.
      + `:C_stellar_abundance`                -> Stellar abundance of carbon, as ``12 + \\log_{10}(\\mathrm{C \\, / \\, H})``.
      + `:mu_mol`                             -> Molecular gas fraction, as ``\\mu_\\mathrm{mol} = \\Sigma_\\mathrm{H2} / \\Sigma_\\star``.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daMolla2015`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).

# References

L. Blitz et al. (2006). *The Role of Pressure in GMC Formation II: The H2-Pressure Relation*. The Astrophysical Journal, **650(2)**, 933. [doi:10.1086/505417](https://doi.org/10.1086/505417)

M. Mollá et al. (2015). *Galactic chemical evolution: stellar yields and the initial mass function*. Monthly Notices of the Royal Astronomical Society, **451(4)**, 3693–3708. [doi:10.1093/mnras/stv1102](https://doi.org/10.1093/mnras/stv1102)
"""
function compareMolla2015(
    simulation_paths::Vector{String},
    slice::IndexType,
    quantity::Symbol;
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    theme::Attributes=Theme(),
)::Nothing

    if quantity ∈ (:O_stellar_abundance, :N_stellar_abundance, :C_stellar_abundance)
        extra_request = Dict(:stellar => ["POS "])
        plot_params   = getLabelArgs(quantity; log=false)
        y_unit        = plot_params.unit
    else
        extra_request = Dict{Symbol,Vector{String}}()
        plot_params   = getLabelArgs(quantity; log=true)
        y_unit        = plot_params.log_unit
    end

    base_request = mergeRequests(plot_params.request, extra_request, ff_request)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    # Select the correct grid acording to the available data from M. Mollá et al. (2015)
    if quantity ∈ (:stellar_area_density, :mu_mol)

        grid = LinearGrid(2.5u"kpc", 16.5u"kpc", 14)

    elseif quantity ∈ (
        :ode_molecular_area_density,
        :ode_molecular_stellar_area_density,
        :br_molecular_area_density,
        :ode_cold_area_density,
        :sfr_area_density,
    )

        grid = LinearGrid(-0.5u"kpc", 19.5u"kpc", 20)

    elseif quantity ∈ (:ode_atomic_area_density, :br_atomic_area_density)

        grid = LinearGrid(-0.5u"kpc", 20.5u"kpc", 21)

    elseif quantity == :O_stellar_abundance

        grid = LinearGrid(-0.5u"kpc", 18.5u"kpc", 19)

    elseif quantity == :N_stellar_abundance

        grid = LinearGrid(-0.5u"kpc", 17.5u"kpc", 18)

    elseif quantity == :C_stellar_abundance

        grid = LinearGrid(-0.5u"kpc", 15.5u"kpc", 16)

    else

        throw(ArgumentError("compareMolla2015: I don't recognize the quantity :$(quantity) for \
        Mollá et al. (2015)"))

    end

    if isone(length(simulation_paths))
        base_filename = "$(basename(simulation_paths[1]))_$(quantity)_profile_Molla2015"
    else
        base_filename = "$(quantity)_profile_Molla2015"
    end

    current_theme = merge(
        theme,
        Theme(
            size=(1200, 880),
            figure_padding=(10, 15, 5, 15),
            palette=(linestyle=[:solid],),
            Axis=(aspect=nothing,),
            Legend=(halign=:left, nbanks=1),
        ),
        DEFAULT_THEME,
        theme_latexfonts(),
    )

    # Set the style for ppMolla2015! according to the current theme and the number of simulations
    color     = ring(current_theme[:palette][:color][], length(simulation_paths) + 1)
    linestyle = ring(current_theme[:palette][:linestyle][], length(simulation_paths) + 1)
    marker    = ring(current_theme[:palette][:marker][], length(simulation_paths) + 1)

    plotSnapshot(
        simulation_paths,
        request,
        [scatterlines!];
        output_path,
        base_filename,
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[daMolla2015],
        da_args=[(grid, quantity)],
        da_kwargs=[
            (;
                y_unit,
                filter_function=extra_filter,
                ic_gen=ring(ic_gens, i),
            ) for i in eachindex(simulation_paths)
        ],
        post_processing=ppMolla2015!,
        pp_args=(quantity,),
        pp_kwargs=(; y_unit, color, linestyle, marker),
        x_unit=u"kpc",
        xaxis_qty_label=L"R",
        yaxis_qty_label=plot_params.qty_label,
        yaxis_label=plot_params.label,
        theme=current_theme,
        sim_labels,
    )

    return nothing

end

"""
    compareAgertz2021(
        simulation_paths::Vector{String},
        slice::IndexType;
        <keyword arguments>
    )::Nothing

Plot a stellar density profile with the corresponding experimental values of the Milky Way from Agertz et al. (2021).

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). It works over the longest simulation. Starts at 1 and out of bounds indices are ignored.
  - `ylog::Bool=true`: If true, sets the y axis as ``\\log_{10} \\Sigma_\\star``.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daProfile`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).

# References

O. Agertz et al. (2021). *VINTERGATAN – I. The origins of chemically, kinematically, and structurally distinct discs in a simulated Milky Way-mass galaxy*. Monthly Notices of the Royal Astronomical Society. **503(4), 5826–5845. [doi:10.1093/mnras/stab322](https://doi.org/10.1093/mnras/stab322)

A. K. Leroy et al. (2008). *THE STAR FORMATION EFFICIENCY IN NEARBY GALAXIES: MEASURING WHERE GAS FORMS STARS EFFECTIVELY*. The Astronomical Journal **136(6)**, 2782–2845. [doi:10.1088/0004-6256/136/6/2782](https://doi.org/10.1088/0004-6256/136/6/2782)

P. J. McMillan (2011). *Mass models of the Milky Way*. Monthly Notices of the Royal Astronomical Society, **414(3)**, 2446–2457. [doi:10.1111/j.1365-2966.2011.18564.x](https://doi.org/10.1111/j.1365-2966.2011.18564.x)
"""
function compareAgertz2021(
    simulation_paths::Vector{String},
    slice::IndexType;
    ylog::Bool=true,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    theme::Attributes=Theme(),
)::Nothing

    plot_params = getLabelArgs(:stellar_area_density; log=ylog)

    base_request = mergeRequests(plot_params.request, ff_request)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    grid = LinearGrid(0.0u"kpc", 25.0u"kpc", 25)

    if isone(length(simulation_paths))
        base_filename = "$(basename(simulation_paths[1]))_stellar_mass_density_profile_Agertz2021"
    else
        base_filename = "stellar_mass_density_profile_Agertz2021"
    end

    plotSnapshot(
        simulation_paths,
        request,
        [lines!];
        output_path,
        base_filename,
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[daProfile],
        da_args=[(:stellar_mass, grid)],
        da_kwargs=[(; y_log=plot_params.log_unit, density=true, filter_function=extra_filter)],
        post_processing=ppAgertz2021!,
        pp_kwargs=(;
            galaxies=[:all, "MW"],
            colors=[WONG_PINK, WONG_BLUE],
            linestyle=:dash,
            y_unit=ylog ? plot_params.log_unit : plot_params.unit,
        ),
        x_unit=u"kpc",
        y_unit=plot_params.unit,
        xaxis_qty_label=L"R",
        yaxis_qty_label=plot_params.qty_label,
        yaxis_label=plot_params.label,
        theme=merge(
            theme,
            Theme(
                size=(1200, 880),
                figure_padding=(5, 10, 5, 10),
                palette=(linestyle=[:solid], color=[WONG_ORANGE]),
                Legend=(nbanks=1, valign=:top, margin=(0, 10, 0, 10)),
                Axis=(aspect=nothing, xticks=0:5:25),
                Lines=(linewidth=3,),
                Scatter=(markersize=20,),
                Band=(alpha=0.6,),
            ),
        ),
        sim_labels,
    )

end

"""
    densityMap(
        simulation_paths::Vector{String},
        slice::IndexType;
        <keyword arguments>
    )::Nothing

Plot a 2D projection of the `component` mass density.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `components::Vector{Symbol}=[:gas]`: Target components. It can be any of the elements of [`COMPONENTS`](@ref).
  - `field_types::Vector{Symbol}=[:cells]`: If the field, of each of the `components`, is made up of `:particles` or Voronoi `:cells`.
  - `projection_planes::Vector{Symbol}=[:xy]`: Projection planes. The options are `:xy`, `:xz`, and `:yz`.
  - `box_size::Unitful.Length=100u"kpc"`: Physical side length of the plot window.
  - `pixel_length::Unitful.Length=0.1u"kpc"`: Side length of each bin.
  - `reduce_factor::Int=1`: Factor by which the resolution of the result will be reduced. This will be applied after the density projection, averaging the value of neighboring pixels. It has to divide the size of `grid` exactly.
  - `m_unit::Unitful.Units=u"Msun"`: Mass unit.
  - `l_unit::Unitful.Units=u"pc"`: Length unit.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daDensity2DProjection`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `annotation::AbstractString=""`: Text to be added into the top left corner of the plot. If left empty, nothing is printed.
  - `colorbar::Bool=false`: If a colorbar will be added.
  - `colorrange::Union{Nothing,Tuple{<:Real,<:Real}}=nothing`: Sets the start and end points of the colormap. Use `nothing` to use the extrema of the density values.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function densityMap(
    simulation_paths::Vector{String},
    slice::IndexType;
    components::Vector{Symbol}=[:gas],
    field_types::Vector{Symbol}=[:cells],
    projection_planes::Vector{Symbol}=[:xy],
    box_size::Unitful.Length=100u"kpc",
    pixel_length::Unitful.Length=0.1u"kpc",
    reduce_factor::Int=1,
    m_unit::Unitful.Units=u"Msun",
    l_unit::Unitful.Units=u"pc",
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    title::Union{Symbol,<:AbstractString}="",
    annotation::AbstractString="",
    colorbar::Bool=false,
    colorrange::Union{Nothing,Tuple{<:Real,<:Real}}=nothing,
    theme::Attributes=Theme(),
)::Nothing

    # Compute the axes limits, to avoid white padding around the heatmap grid
    limit = ustrip(u"kpc", box_size / 2.0)

    # Compute number of pixel per side
    resolution = round(Int, box_size / pixel_length)

    # Set up the grid
    grid = CubicGrid(box_size, resolution)

    for (i, component) in pairs(components)

        plot_params = QTY_REGISTRY[Symbol(component, :_mass)]

        field_type = ring(field_types, i)

        if field_type == :cells
            extra_request = Dict(plot_params.cp_type => ["MASS", "RHO ", "POS "])
        elseif field_type == :particles
            extra_request = Dict(plot_params.cp_type => ["POS "])
        end

        base_request = mergeRequests(plot_params.request, extra_request, ff_request)

        translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
        filter_function, request = selectFilter(filter_mode, trans_request)

        colorbar_pp = QTY_REGISTRY[Symbol(component, :_area_density)]

        # Label for the colorbar
        colorbar_label = LaTeXString(
            L"\log_{10} \," * getLabel(colorbar_pp.qty_label, 0, m_unit * l_unit^-2)
        )

        for (j, simulation_path) in pairs(simulation_paths)

            # Get the simulation name as a string
            sim_name = basename(simulation_path)

            for projection_plane in projection_planes

                # Construct the file name
                base_filename = "$(sim_name)_$(component)_$(projection_plane)_density_map"

                plotSnapshot(
                    [simulation_path],
                    request,
                    [heatmap!];
                    pf_kwargs=isnothing(colorrange) ? [(;)] : [(; colorrange)],
                    output_path,
                    base_filename,
                    slice,
                    transform_box=true,
                    translation,
                    rotation,
                    filter_function,
                    da_functions=[daDensity2DProjection],
                    da_args=[(grid, component, field_type)],
                    da_kwargs=[
                        (;
                            projection_plane,
                            reduce_factor,
                            m_unit,
                            l_unit,
                            filter_function=extra_filter,
                            ic_gen=ring(ic_gens, j),
                        ),
                    ],
                    post_processing=isempty(annotation) ? getNothing : ppAnnotation!,
                    pp_args=(annotation,),
                    pp_kwargs=(; color=:white),
                    x_unit=u"kpc",
                    y_unit=u"kpc",
                    xaxis_qty_label=string(projection_plane)[1:1],
                    yaxis_qty_label=string(projection_plane)[2:2],
                    theme=merge(
                        theme,
                        Theme(
                            size=colorbar ? (880, 740) : (880, 880),
                            figure_padding=(5, 20, 20, 10),
                            Axis=(limits=(-limit, limit, -limit, limit),),
                            Colorbar=(label=colorbar_label,),
                        ),
                    ),
                    title,
                    colorbar,
                )

            end

        end

    end

    return nothing

end

"""
    densityMapVelField(
        simulation_paths::Vector{String},
        slice::IndexType;
        <keyword arguments>
    )::Nothing

Plot a 2D projection of the mass density of `component`, with the velocity field.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `components::Vector{Symbol}=[:gas]`: Target components. It can only be one of the elements of [`COMPONENTS`](@ref).
  - `field_types::Vector{Symbol}=[:cells]`: If the field, of each of the `components`, is made up of `:particles` or Voronoi `:cells`.
  - `projection_planes::Vector{Symbol}=[:xy]`: Projection planes. The options are `:xy`, `:xz`, and `:yz`.
  - `box_size::Unitful.Length=100u"kpc"`: Physical side length of the plot window.
  - `pixel_length::Unitful.Length=0.1u"kpc"`: Side length of each bin for the mass density, the velocity field is fixed at 20 bins per side.
  - `reduce_factor::Int=1`: Factor by which the resolution of the result will be reduced. This will be applied after the density projection, averaging the value of neighboring pixels. It has to divide the size of `grid` exactly.
  - `m_unit::Unitful.Units=u"Msun"`: Mass unit.
  - `l_unit::Unitful.Units=u"pc"`: Length unit.
  - `v_unit::Unitful.Units=u"km * s^-1",`: Velocity unit
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daDensity2DProjection`](@ref) and [`daVelocityField`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `annotation::AbstractString=""`: Text to be added into the top left corner of the plot. If left empty, nothing is printed.
  - `colorbar::Bool=false`: If a colorbar will be added.
  - `colorrange::Union{Nothing,Tuple{<:Real,<:Real}}=nothing`: Sets the start and end points of the colormap. Use `nothing` to use the extrema of the density values.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function densityMapVelField(
  simulation_paths::Vector{String},
  slice::IndexType;
  components::Vector{Symbol}=[:gas],
  field_types::Vector{Symbol}=[:cells],
  projection_planes::Vector{Symbol}=[:xy],
  box_size::Unitful.Length=100u"kpc",
  pixel_length::Unitful.Length=0.1u"kpc",
  reduce_factor::Int=1,
  m_unit::Unitful.Units=u"Msun",
  l_unit::Unitful.Units=u"pc",
  v_unit::Unitful.Units=u"km * s^-1",
  output_path::String=".",
  trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
  filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
  extra_filter::Function=filterNothing,
  ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
  ic_gens::Vector{<:Function}=[initialConditionFunction],
  title::Union{Symbol,<:AbstractString}="",
  annotation::AbstractString="",
  colorbar::Bool=false,
  colorrange::Union{Nothing,Tuple{<:Real,<:Real}}=nothing,
  theme::Attributes=Theme(),
)::Nothing

    # Compute the axes limits, to avoid white padding around the heatmap grid
    limit = ustrip(u"kpc", box_size / 2.0)

    # Compute number of pixel per side
    resolution = round(Int, box_size / pixel_length)

    # Set up the grid for the heatmap
    grid_hm = CubicGrid(box_size, resolution)

    # Set up the grid for the velocity field
    grid_vf = SquareGrid(box_size, 20)

    for (i, component) in pairs(components)

        plot_params = QTY_REGISTRY[Symbol(component, :_mass)]

        field_type = ring(field_types, i)

        if field_type == :cells
            extra_request = Dict(plot_params.cp_type => ["MASS", "RHO ", "POS ", "VEL "])
        elseif field_type == :particles
            extra_request = Dict(plot_params.cp_type => ["POS ", "VEL "])
        end

        base_request = mergeRequests(plot_params.request, extra_request, ff_request)

        translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
        filter_function, request = selectFilter(filter_mode, trans_request)

        colorbar_pp = QTY_REGISTRY[Symbol(component, :_area_density)]

        # Label for the colorbar
        colorbar_label = LaTeXString(
            L"\log_{10} \," * getLabel(colorbar_pp.qty_label, 0, m_unit * l_unit^-2)
        )

        for (j, simulation_path) in pairs(simulation_paths)

            # Get the simulation name as a string
            sim_name = basename(simulation_path)

            for projection_plane in projection_planes

                # Construct the file name
                base_filename = "$(sim_name)_$(component)_$(projection_plane)_density_map"

                plotSnapshot(
                    [simulation_path, simulation_path],
                    request,
                    [heatmap!, arrows2d!];
                    pf_kwargs=isnothing(colorrange) ? [(;), (;)] : [(; colorrange), (;)],
                    output_path,
                    base_filename,
                    slice,
                    transform_box=true,
                    translation,
                    rotation,
                    filter_function,
                    da_functions=[daDensity2DProjection, daVelocityField],
                    da_args=[(grid_hm, component, field_type), (grid_vf, component)],
                    da_kwargs=[
                        (;
                            projection_plane,
                            reduce_factor,
                            m_unit,
                            l_unit,
                            filter_function=extra_filter,
                            ic_gen=ring(ic_gens, j),
                        ),
                        (; projection_plane, v_unit, filter_function=extra_filter)
                    ],
                    post_processing=isempty(annotation) ? getNothing : ppAnnotation!,
                    pp_args=(annotation,),
                    pp_kwargs=(; color=:white),
                    x_unit=u"kpc",
                    y_unit=u"kpc",
                    xaxis_qty_label=string(projection_plane)[1:1],
                    yaxis_qty_label=string(projection_plane)[2:2],
                    theme=merge(
                        theme,
                        Theme(
                            size=colorbar ? (880, 740) : (880, 880),
                            figure_padding=(5, 20, 20, 10),
                            Axis=(limits=(-limit, limit, -limit, limit),),
                            Colorbar=(label=colorbar_label,),
                        ),
                    ),
                    title,
                    colorbar,
                )

            end

        end

    end

    return nothing

end

"""
    gasSFRMap(
        simulation_paths::Vector{String},
        slice::IndexType;
        <keyword arguments>
    )::Nothing

Plot a 2D projection of the gas SFR.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `field_type::Symbol=:cells,`: If the field is made up of `:particles` or Voronoi `:cells`.
  - `projection_planes::Vector{Symbol}=[:xy]`: Projection planes. The options are `:xy`, `:xz`, and `:yz`.
  - `box_size::Unitful.Length=100u"kpc"`: Physical side length of the plot window.
  - `pixel_length::Unitful.Length=0.1u"kpc"`: Side length of each bin.
  - `reduce_factor::Int=1`: Factor by which the resolution of the result will be reduced. This will be applied after the density projection, averaging the value of neighboring pixels. It has to divide the size of `grid` exactly.
  - `m_unit::Unitful.Units=u"Msun"`: Mass unit.
  - `t_unit::Unitful.Units=u"yr"`: Time unit.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daGasSFR2DProjection`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `annotation::AbstractString=""`: Text to be added into the top left corner of the plot. If left empty, nothing is printed.
  - `colorbar::Bool=false`: If a colorbar will be added.
  - `colorrange::Union{Nothing,Tuple{<:Real,<:Real}}=nothing`: Sets the start and end points of the colormap. Use `nothing` to use the extrema of the density values.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function gasSFRMap(
    simulation_paths::Vector{String},
    slice::IndexType;
    field_type::Symbol=:cells,
    projection_planes::Vector{Symbol}=[:xy],
    box_size::Unitful.Length=100u"kpc",
    pixel_length::Unitful.Length=0.1u"kpc",
    reduce_factor::Int=1,
    m_unit::Unitful.Units=u"Msun",
    t_unit::Unitful.Units=u"yr",
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    title::Union{Symbol,<:AbstractString}="",
    annotation::AbstractString="",
    colorbar::Bool=false,
    colorrange::Union{Nothing,Tuple{<:Real,<:Real}}=nothing,
    theme::Attributes=Theme(),
)::Nothing

    # Compute the axes limits, to avoid white padding around the heatmap grid
    limit = ustrip(u"kpc", box_size / 2.0)

    # Compute number of pixel per side
    resolution = round(Int, box_size / pixel_length)

    # Set up the grid
    grid = CubicGrid(box_size, resolution)

    plot_params = QTY_REGISTRY[:gas_sfr]

    if field_type == :cells
        extra_request = Dict(:gas => ["MASS", "RHO ", "POS "])
    elseif field_type == :particles
        extra_request = Dict(:gas => ["POS "])
    end

    base_request = mergeRequests(plot_params.request, extra_request, ff_request)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    # Label for the colorbar
    colorbar_label = LaTeXString(
        L"\log_{10} \," * getLabel(plot_params.qty_label, 0, m_unit * t_unit^-1)
    )

    for simulation_path in simulation_paths

        # Get the simulation name as a string
        sim_name = basename(simulation_path)

        for projection_plane in projection_planes

            # Construct the file name
            base_filename = "$(sim_name)_$(projection_plane)_gas_sfr_map"

            plotSnapshot(
                [simulation_path],
                request,
                [heatmap!];
                pf_kwargs=isnothing(colorrange) ? [(;)] : [(; colorrange)],
                output_path,
                base_filename,
                slice,
                transform_box=true,
                translation,
                rotation,
                filter_function,
                da_functions=[daGasSFR2DProjection],
                da_args=[(grid, field_type)],
                da_kwargs=[
                    (;
                        projection_plane,
                        reduce_factor,
                        m_unit,
                        t_unit,
                        filter_function=extra_filter,
                    ),
                ],
                post_processing=isempty(annotation) ? getNothing : ppAnnotation!,
                pp_args=(annotation,),
                pp_kwargs=(; color=:white),
                x_unit=u"kpc",
                y_unit=u"kpc",
                xaxis_qty_label=string(projection_plane)[1:1],
                yaxis_qty_label=string(projection_plane)[2:2],
                theme=merge(
                    theme,
                    Theme(
                        size=colorbar ? (880, 740) : (880, 880),
                        figure_padding=(5, 20, 20, 10),
                        Axis=(limits=(-limit, limit, -limit, limit),),
                        Colorbar=(label=colorbar_label,),
                    ),
                ),
                title,
                colorbar,
            )

        end

    end

    return nothing

end

"""
    metallicityMap(
        simulation_paths::Vector{String},
        slice::IndexType;
        <keyword arguments>
    )::Nothing

Plot a 2D projection of the metallicity.

!!! note

    If if `element` = :all, the total metallicity (in solar units) is computed. If `element` = :X, the abundance of element X is computed, [`ABUNDANCE_SHIFT`](@ref) + ``\\log_{10}(X/H). In both cases the total value of the column given by the  line of sight of each pixel is computed.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `components::Vector{Symbol}=[:gas]`: Target component. It can be either `:stellar` or `:gas`.
  - `field_types::Vector{Symbol}=[:cells]`: If the field, of each of the `components`, is made up of `:particles` or Voronoi `:cells`.
  - `element::Symbol=:all`: Target element. The possibilities are the keys of [`ELEMENT_INDEX`](@ref). Set it to :all if you want the total metallicity.
  - `projection_planes::Vector{Symbol}=[:xy]`: Projection planes. The options are `:xy`, `:xz`, and `:yz`.
  - `box_size::Unitful.Length=100u"kpc"`: Physical side length of the plot window.
  - `pixel_length::Unitful.Length=0.1u"kpc"`: Side length of each bin.
  - `reduce_factor::Int=1`: Factor by which the resolution of the result will be reduced. This will be applied after the density projection, averaging the value of neighboring pixels. It has to divide the size of `grid` exactly.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daMetallicity2DProjection`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `annotation::AbstractString=""`: Text to be added into the top left corner of the plot. If left empty, nothing is printed.
  - `colorbar::Bool=false`: If a colorbar will be added.
  - `colorrange::Union{Nothing,Tuple{<:Real,<:Real}}=nothing`: Sets the start and end points of the colormap. Use `nothing` to use the extrema of the density values.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function metallicityMap(
    simulation_paths::Vector{String},
    slice::IndexType;
    components::Vector{Symbol}=[:gas],
    field_types::Vector{Symbol}=[:cells],
    element::Symbol=:all,
    projection_planes::Vector{Symbol}=[:xy],
    box_size::Unitful.Length=100u"kpc",
    pixel_length::Unitful.Length=0.1u"kpc",
    reduce_factor::Int=1,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    title::Union{Symbol,<:AbstractString}="",
    annotation::AbstractString="",
    colorbar::Bool=false,
    colorrange::Union{Nothing,Tuple{<:Real,<:Real}}=nothing,
    theme::Attributes=Theme(),
)::Nothing

    # Compute the axes limits, to avoid white padding around the heatmap grid
    limit = ustrip(u"kpc", box_size / 2.0)

    # Compute number of pixel per side
    resolution = round(Int, box_size / pixel_length)

    # Set up the grid
    grid = CubicGrid(box_size, resolution)

    for (i, component) in pairs(components)

        # Label for the colorbar
        if element == :all

            quantity       = Symbol(component, :_metallicity)
            colorbar_label = getLabel(quantity; log=true)

        elseif haskey(ELEMENT_INDEX, element)

            quantity       = Symbol(element, :_, component, :_abundance)
            colorbar_label = getLabel(quantity)

        else

            throw(ArgumentError("metallicityMap: The argument `element` can only be :all or one of \
            the keys of `ELEMENT_INDEX` (see `./src/globals/globals.jl`), but I got :$(element)"))

        end

        field_type = ring(field_types, i)

        if field_type == :cells
            extra_request = Dict(component => ["RHO ", "POS ", "MASS"])
        elseif field_type == :particles
            extra_request = Dict(component => ["POS ", "MASS"])
        end

        base_request = mergeRequests(QTY_REGISTRY[quantity].request, extra_request, ff_request)

        translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
        filter_function, request = selectFilter(filter_mode, trans_request)

        for simulation_path in simulation_paths

            # Get the simulation name as a string
            sim_name = basename(simulation_path)

            for projection_plane in projection_planes

                # Construct the file name
                base_filename = "$(sim_name)_$(component)_$(projection_plane)_$(element)_metallicity_map"

                plotSnapshot(
                    [simulation_path],
                    request,
                    [heatmap!];
                    pf_kwargs=isnothing(colorrange) ? [(;)] : [(; colorrange)],
                    output_path,
                    base_filename,
                    slice,
                    transform_box=true,
                    translation,
                    rotation,
                    filter_function,
                    da_functions=[daMetallicity2DProjection],
                    da_args=[(grid, component, field_type)],
                    da_kwargs=[
                        (;
                            element,
                            projection_plane,
                            reduce_factor,
                            filter_function=extra_filter,
                        ),
                    ],
                    post_processing=isempty(annotation) ? getNothing : ppAnnotation!,
                    pp_args=(annotation,),
                    pp_kwargs=(; color=:white),
                    x_unit=u"kpc",
                    y_unit=u"kpc",
                    xaxis_qty_label=string(projection_plane)[1:1],
                    yaxis_qty_label=string(projection_plane)[2:2],
                    theme=merge(
                        theme,
                        Theme(
                            size=colorbar ? (880, 740) : (880, 880),
                            figure_padding=(5, 20, 20, 10),
                            Axis=(limits=(-limit, limit, -limit, limit),),
                            Colorbar=(label=colorbar_label,),
                        ),
                    ),
                    title,
                    colorbar,
                )

            end

        end

    end

    return nothing

end

"""
    timeSeries(
        simulation_paths::Vector{String},
        x_quantity::Symbol,
        y_quantity::Symbol;
        <keyword arguments>
    )::Nothing

Plot a time series.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `x_quantity::Symbol`: Quantity for the x axis. It can be any of the quantities valid for [`integrateQty`](@ref).
  - `y_quantity::Symbol`: Quantity for the y axis. It can be any of the quantities valid for [`integrateQty`](@ref).
  - `slice::IndexType=(:)`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). It works over the longest simulation. Starts at 1 and out of bounds indices are ignored.
  - `xlog::Bool=false`: If the x axis is will have a ``\\log_{10}`` scale.
  - `ylog::Bool=false`: If the y axis is will have a ``\\log_{10}`` scale.
  - `x_agg_func::Union{Function,Symbol}=:default`: If `x_quantity` is well defined for each cell/particle, you can pass an `x_agg_func` to accumulate the values calculated with [`scatterQty`](@ref). If `x_agg_func` is left as `:default` [`integrateQty`](@ref) will try to compute the most reasonable global value for `x_quantity`.
  - `y_agg_func::Union{Function,Symbol}=:default`: If `y_quantity` is well defined for each cell/particle, you can pass an `y_agg_func` to accumulate the values calculated with [`scatterQty`](@ref). If `y_agg_func` is left as `:default` [`integrateQty`](@ref) will try to compute the most reasonable global value for `y_quantity`.
  - `cumulative::Bool=false`: If the `y_quantity` will be accumulated or not.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daEvolution`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `smooth::Int=0`: The result of [`integrateQty`](@ref) will be smoothed out using `smooth` bins. Set it to 0 if you want no smoothing.
  - `backup_results::Bool=false`: If the values to be plotted will be saved in a [JLD2](https://github.com/JuliaIO/JLD2.jl) file.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
  - `sim_labels::Union{Vector{<:Union{AbstractString,Nothing}},Nothing}=nothing`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
"""
function timeSeries(
    simulation_paths::Vector{String},
    x_quantity::Symbol,
    y_quantity::Symbol;
    slice::IndexType=(:),
    xlog::Bool=false,
    ylog::Bool=false,
    x_agg_func::Union{Function,Symbol}=:default,
    y_agg_func::Union{Function,Symbol}=:default,
    cumulative::Bool=false,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    smooth::Int=0,
    backup_results::Bool=false,
    theme::Attributes=Theme(),
    sim_labels::Union{Vector{<:Union{AbstractString,Nothing}},Nothing}=nothing,
)::Nothing

    integration_functions = [
        (
            dd->integrateQty(dd, x_quantity; agg_function=x_agg_func, ic_gen=ring(ic_gens, i)),
            dd->integrateQty(dd, y_quantity; agg_function=y_agg_func, ic_gen=ring(ic_gens, i)),
        ) for i in eachindex(simulation_paths)
    ]

    timeSeries(
        simulation_paths,
        getLabelArgs(x_quantity; log=xlog),
        getLabelArgs(y_quantity; log=ylog),
        integration_functions;
        slice,
        cumulative,
        file_name="$(y_quantity)_vs_$(x_quantity)",
        output_path,
        trans_mode,
        filter_mode,
        extra_filter,
        ff_request,
        smooth,
        backup_results,
        theme,
        sim_labels,
    )

    return nothing

end

"""
    timeSeries(
        simulation_paths::Vector{String},
        x_plot_params::NamedTuple,
        y_plot_params::NamedTuple,
        integration_functions::NTuple{2,Function};
        <keyword arguments>
    )::Nothing

Plot a time series.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `x_plot_params::NamedTuple`: Plot parameters for the x axis, from [`getLabelArgs`](@ref).
  - `y_plot_params::NamedTuple`: Plot parameters for the y axis, from [`getLabelArgs`](@ref).
  - `integration_functions::Vector{<:NTuple{2,Function}}`: Functions (one pair per simulation) to compute the integral value of the x and y quantities at a given time. The functions must have the signature:

    `integration_functions(data_dict::Dict)::Number`

    where

      + `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
  - `slice::IndexType=(:)`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). It works over the longest simulation. Starts at 1 and out of bounds indices are ignored.
  - `cumulative::Bool=false`: If the `y_quantity` will be accumulated or not.
  - `file_name::String="time_series"`: Name of the output file (without extension).
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daEvolution`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `smooth::Int=0`: The result of [`integrateQty`](@ref) will be smoothed out using `smooth` bins. Set it to 0 if you want no smoothing.
  - `backup_results::Bool=false`: If the values to be plotted will be saved in a [JLD2](https://github.com/JuliaIO/JLD2.jl) file.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
  - `sim_labels::Union{Vector{<:Union{AbstractString,Nothing}},Nothing}=nothing`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
"""
function timeSeries(
    simulation_paths::Vector{String},
    x_plot_params::NamedTuple,
    y_plot_params::NamedTuple,
    integration_functions::Vector{<:NTuple{2,Function}};
    slice::IndexType=(:),
    cumulative::Bool=false,
    file_name::String="time_series",
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    smooth::Int=0,
    backup_results::Bool=false,
    theme::Attributes=Theme(),
    sim_labels::Union{Vector{<:Union{AbstractString,Nothing}},Nothing}=nothing,
)::Nothing

    qty_request = mergeRequests(x_plot_params.request, y_plot_params.request)

    if isone(length(simulation_paths))
        filename = "$(basename(simulation_paths[1]))_$(file_name)"
    else
        filename = file_name
    end

    plotTimeSeries(
        simulation_paths,
        [lines!];
        output_path,
        filename,
        slice,
        da_functions=[daEvolution],
        da_args=[
            (qty_request, integration_function) for integration_function in integration_functions
        ],
        da_kwargs=[
            (;
                trans_mode,
                filter_mode,
                extra_filter,
                ff_request,
                x_log=x_plot_params.log_unit,
                y_log=y_plot_params.log_unit,
                smooth,
                cumulative,
            )
        ],
        x_unit=x_plot_params.unit,
        y_unit=y_plot_params.unit,
        x_exp_factor=x_plot_params.exp_factor,
        y_exp_factor=y_plot_params.exp_factor,
        xaxis_qty_label=x_plot_params.qty_label,
        yaxis_qty_label=y_plot_params.qty_label,
        xaxis_label=x_plot_params.label,
        yaxis_label=y_plot_params.label,
        save_figures=!backup_results,
        backup_results,
        theme,
        sim_labels,
    )

    return nothing

end

"""
    statisticsEvolution(
        simulation_paths::Vector{String},
        x_quantity::Symbol,
        y_quantity::Symbol;
        <keyword arguments>
    )::Nothing

Plot a time series of the statistics of `y_quantity` (25th, 50th, 75th percentails, and maximum and minimum).

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `x_quantity::Symbol`: Quantity for the x axis. It can be any of the time quantities valid for [`integrateQty`](@ref), namely

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `y_quantity::Symbol`: Quantity for the y axis. It can be any of the quantities valid for [`integrateQty`](@ref).
  - `slice::IndexType=(:)`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). It works over the longest simulation. Starts at 1 and out of bounds indices are ignored.
  - `xlog::Bool=false`: If the x axis is will have a ``\\log_{10}`` scale.
  - `ylog::Bool=false`: If the y axis is will have a ``\\log_{10}`` scale.
  - `cumulative::Bool=false`: If the `y_quantity` will be accumulated or not.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daEvolution`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `smooth::Int=0`: The result of [`integrateQty`](@ref) will be smoothed out using `smooth` bins. Set it to 0 if you want no smoothing.
  - `backup_results::Bool=false`: If the values to be plotted will be saved in a [JLD2](https://github.com/JuliaIO/JLD2.jl) file.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function statisticsEvolution(
    simulation_paths::Vector{String},
    x_quantity::Symbol,
    y_quantity::Symbol;
    slice::IndexType=(:),
    xlog::Bool=false,
    ylog::Bool=false,
    cumulative::Bool=false,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    smooth::Int=0,
    backup_results::Bool=false,
    theme::Attributes=Theme(),
)::Nothing

    (
        x_quantity ∈ [:scale_factor, :redshift, :physical_time, :lookback_time] ) ||
        throw(ArgumentError("statisticsEvolution: The argument `x_quantity` has to be \
        :scale_factor, :redshift, :physical_time or :lookback_time, but I got :$(x_quantity)")
    )

    y_plot_params = getLabelArgs(y_quantity; log=ylog)

    statisticsEvolution(
        simulation_paths,
        x_quantity,
        y_plot_params,
        [
            dd -> scatterQty(dd, y_quantity; ic_gen=ring(ic_gens, i))
            for i in eachindex(simulation_paths)
        ];
        slice,
        xlog,
        cumulative,
        file_name="$(y_quantity)_vs_$(x_quantity)",
        output_path,
        trans_mode,
        filter_mode,
        extra_filter,
        ff_request,
        smooth,
        backup_results,
        theme,
    )

    return nothing

end

"""
    statisticsEvolution(
        simulation_paths::Vector{String},
        x_quantity::Symbol,
        y_plot_params::NamedTuple,
        scatter_functions::Vector{<:Function};
        <keyword arguments>
    )::Nothing

Plot a time series of the statistics of the results of `scatter_functions` (25th, 50th, 75th percentails, and maximum and minimum).

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `x_quantity::Symbol`: Quantity for the x axis. It can be any of the time quantities valid for [`integrateQty`](@ref), namely

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `y_plot_params::NamedTuple`: Plot parameters for the y axis, from [`getLabelArgs`](@ref).
  - `scatter_functions::Vector{<:Function}`: Functions to compute the scattered values of the y quantity at a given time (one per simulation). The functions must have the signature:

    `scatter_function(data_dict::Dict)::Vector{Number}`

    where

      + `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
  - `slice::IndexType=(:)`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). It works over the longest simulation. Starts at 1 and out of bounds indices are ignored.
  - `xlog::Bool=false`: If the x axis is will have a ``\\log_{10}`` scale.
  - `cumulative::Bool=false`: If the `y_quantity` will be accumulated or not.
  - `file_name::String="statistics_time_series"`: Name of the output file (without extension).
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daEvolution`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `smooth::Int=0`: The result of [`integrateQty`](@ref) will be smoothed out using `smooth` bins. Set it to 0 if you want no smoothing.
  - `backup_results::Bool=false`: If the values to be plotted will be saved in a [JLD2](https://github.com/JuliaIO/JLD2.jl) file.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function statisticsEvolution(
    simulation_paths::Vector{String},
    x_quantity::Symbol,
    y_plot_params::NamedTuple,
    scatter_functions::Vector{<:Function};
    slice::IndexType=(:),
    xlog::Bool=false,
    cumulative::Bool=false,
    file_name::String="statistics_time_series",
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    smooth::Int=0,
    backup_results::Bool=false,
    theme::Attributes=Theme(),
)::Nothing

    (
        x_quantity ∈ [:scale_factor, :redshift, :physical_time, :lookback_time] ) ||
        throw(ArgumentError("statisticsEvolution: The argument `x_quantity` has to be \
        :scale_factor, :redshift, :physical_time or :lookback_time, but I got :$(x_quantity)")
    )

    x_plot_params = getLabelArgs(x_quantity; log=xlog)

    aggregators = [x->percentile(x, 25), median, x->percentile(x, 75), minimum, maximum]
    labels      = ["25th Percentile", "50th Percentile", "75th Percentile", "Minimum", "Maximum"]
    linestyles  = [:solid, :solid, :solid, :dash, :dash]
    colors      = [WONG_BLUE, WONG_GREEN, WONG_RED, :black, :black]
    request     = mergeRequests(x_plot_params.request, y_plot_params.request)

    for (i, simulation_path) in pairs(simulation_paths)

        plotTimeSeries(
            fill(simulation_path, 5),
            [lines!];
            output_path,
            filename="$(basename(simulation_paths[1]))_$(file_name)",
            slice,
            da_functions=fill(daEvolution, 5),
            da_args=[
                (
                    request,
                    (
                        dd->integrateQty(dd, x_quantity),
                        dd->applyIntegrator(
                            dd,
                            scatter_function=scatter_functions[i],
                            aggregator,
                            y_plot_params.log_unit,
                        ),
                    ),
                )
                for aggregator in aggregators
            ],
            da_kwargs=[
                (;
                    trans_mode,
                    filter_mode,
                    extra_filter,
                    ff_request,
                    x_log=x_plot_params.log_unit,
                    smooth,
                    cumulative,
                ),
            ],
            x_unit=x_plot_params.unit,
            y_unit=y_plot_params.unit,
            x_exp_factor=x_plot_params.exp_factor,
            y_exp_factor=y_plot_params.exp_factor,
            xaxis_qty_label=x_plot_params.qty_label,
            yaxis_qty_label=y_plot_params.qty_label,
            xaxis_label=x_plot_params.label,
            yaxis_label=y_plot_params.label,
            save_figures=!backup_results,
            backup_results,
            theme=merge(
                theme,
                Theme(
                    size=(1200, 880),
                    figure_padding=(10, 15, 5, 15),
                    palette=(linestyle=linestyles, color=colors),
                    Axis=(aspect=nothing,),
                    Lines=(linewidth=3,),
                    Legend=(nbanks=1,),
                ),
            ),
            sim_labels=labels,
        )

    end

    return nothing

end

"""
    gasEvolution(
        simulation_paths::Vector{String};
        <keyword arguments>
    )::Nothing

Plot a time series of the gas components. Either their masses or their fractions.

!!! note

    The molecular component includes the molecular and stellar fractions from our star formation model.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `fractions::Bool=true`: If the fractions (default), or the masses, will be plotted.
  - `slice::IndexType=(:)`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `ylog::Bool=false`: If the y axis is will have a ``\\log_{10}`` scale.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daEvolution`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `smooth::Int=0`: The result of [`integrateQty`](@ref) will be smoothed out using `smooth` bins. Set it to 0 if you want no smoothing.
  - `backup_results::Bool=false`: If the values to be plotted will be saved in a [JLD2](https://github.com/JuliaIO/JLD2.jl) file.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function gasEvolution(
    simulation_paths::Vector{String};
    fractions::Bool=true,
    slice::IndexType=(:),
    ylog::Bool=false,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    smooth::Int=0,
    backup_results::Bool=false,
    theme::Attributes=Theme(),
)::Nothing

    quantity = fractions ? :fraction : :mass

    x_plot_params = getLabelArgs(:physical_time; log=false)
    y_plot_params = getLabelArgs(Symbol(:generic, :_, quantity); log=ylog)

    quantities = Symbol.(
        [:ode_ionized, :ode_atomic, :ode_molecular_stellar, :ode_metals, :ode_dust],
        :_,
        quantity,
    )

    sim_labels = ["Ionized ", "Atomic ", "Molecular + stars ", "Metal ", "Dust "] .* string(quantity)

    for (i, simulation_path) in pairs(simulation_paths)

        if fractions
            filename = "gas_fractions_vs_physical_time_$(basename(simulation_path))"
        else
            filename = "gas_masses_vs_physical_time_$(basename(simulation_path))"
        end

        plotTimeSeries(
            fill(simulation_path, length(quantities)),
            [lines!];
            output_path,
            filename,
            slice,
            da_functions=[daEvolution],
            da_args=[(:physical_time, quantity) for quantity in quantities],
            da_kwargs=[
                (;
                    trans_mode,
                    filter_mode,
                    extra_filter,
                    ff_request,
                    ic_gen=ring(ic_gens, i),
                    y_log=y_plot_params.log_unit,
                    smooth,
                ),
            ],
            x_unit=x_plot_params.unit,
            y_unit=y_plot_params.unit,
            x_exp_factor=x_plot_params.exp_factor,
            y_exp_factor=y_plot_params.exp_factor,
            xaxis_qty_label=x_plot_params.qty_label,
            yaxis_qty_label=y_plot_params.qty_label,
            xaxis_label=x_plot_params.label,
            yaxis_label=y_plot_params.label,
            save_figures=!backup_results,
            backup_results,
            theme=merge(
                theme,
                Theme(
                    size=(1200, 880),
                    figure_padding=(10, 15, 5, 15),
                    palette=(linestyle=[:solid],),
                    Axis=(aspect=nothing, xticks=0:14),
                ),
            ),
            sim_labels,
        )

    end

    return nothing

end

"""
    gasFractionsEvolution(
        simulation_paths::Vector{String};
        <keyword arguments>
    )::Nothing

Plot time evolution of the masses and fractions of the gas components, in two panels.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType=(:)`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `output_path::String="."`: Path to the output folder.
  - `mass_limits::NTuple{2,Float64}=(-4.2, 1.2)`: Limits for the masses, ``\\log_{10} M \\mathrm{[M_\\odot}``.
  - `fraction_limits::NTuple{2,Float64}=(-5.2, 0.2)`: Limits for fractions, ``\\log_{10} f``.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daDensity2DProjection`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function gasFractionsEvolution(
    simulation_paths::Vector{String};
    slice::IndexType=(:),
    output_path::String=".",
    mass_limits::NTuple{2,Float64}=(5.8, 11.2),
    fraction_limits::NTuple{2,Float64}=(-5.2, 0.2),
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    theme::Attributes=Theme(),
)::Nothing

    for (i, simulation_path) in pairs(simulation_paths)

        if isSimSFM(simulation_path)
            quantities = [:ode_ionized, :ode_atomic, :ode_molecular_stellar, :ode_metals, :ode_dust]
            labels = ["ODE HII", "ODE HI", "ODE H2 + stars", "ODE Z", "ODE dust"]
        else
            quantities = [:ionized, :br_atomic, :br_molecular, :Z_gas, :dust_gas]
            labels = ["HII", "BR HI", "BR H2", "Z", "Zd"]
        end

        colors = [WONG_BLUE, WONG_PINK, WONG_GREEN, WONG_CELESTE, WONG_RED]

        x_plot_params = QTY_REGISTRY[:physical_time]
        y_plot_params = QTY_REGISTRY[:generic_fraction]

        temp_folder = joinpath(output_path, "_gas_evolution")

        plotTimeSeries(
            fill(simulation_path, length(quantities)),
            [lines!];
            output_path=temp_folder,
            slice,
            filename="fraction_evolution",
            da_functions=[daEvolution],
            da_args=[(:physical_time, Symbol(quantity, :_fraction)) for quantity in quantities],
            da_kwargs=[
                (; trans_mode, filter_mode, extra_filter, ff_request, ic_gen=ring(ic_gens, i)),
            ],
            x_unit=x_plot_params.unit,
            y_unit=y_plot_params.unit,
            x_exp_factor=x_plot_params.exp_factor,
            y_exp_factor=0,
            save_figures=false,
            backup_results=true,
            sim_labels=string.(quantities),
        )

        fraction_label = getLabel(:generic_fraction; log=true)

        y_plot_params = QTY_REGISTRY[:generic_mass]

        plotTimeSeries(
            fill(simulation_path, length(quantities)),
            [lines!];
            output_path=temp_folder,
            slice,
            filename="mass_evolution",
            da_functions=[daEvolution],
            da_args=[(:physical_time, Symbol(quantity, :_mass)) for quantity in quantities],
            da_kwargs=[
                (; trans_mode, filter_mode, extra_filter, ff_request, ic_gen=ring(ic_gens, i)),
            ],
            x_unit=x_plot_params.unit,
            y_unit=y_plot_params.unit,
            x_exp_factor=x_plot_params.exp_factor,
            y_exp_factor=0,
            save_figures=false,
            backup_results=true,
            sim_labels=string.(quantities),
        )

        mass_label = getLabel(:generic_mass; log=true)

        jld2_paths = joinpath.(temp_folder, ["mass_evolution.jld2", "fraction_evolution.jld2"])

        current_theme = merge(
            theme,
            Theme(
                size=(880, 1650),
                figure_padding=(5, 10, 5, 10),
                palette=(linestyle=[:solid],),
                Axis=(xticks=0:14,),
            ),
            DEFAULT_THEME,
            theme_latexfonts(),
        )

        with_theme(current_theme) do

            f = Figure()

            ax_1 = CairoMakie.Axis(
                f[1, 1];
                xlabel=L"t \, [\mathrm{Gyr}]",
                ylabel=mass_label,
                xlabelvisible=false,
                xticklabelsvisible=false,
                limits=(-0.1, nothing, mass_limits...),
            )

            jldopen(jld2_paths[1], "r") do mass_evolution

                for (quantity, color) in zip(quantities, colors)

                    x, y = mass_evolution["mass_evolution"][string(quantity)]

                    lines!(ax_1, x, log10.(y); color)

                end

            end

            ax_2 = CairoMakie.Axis(
                f[2, 1];
                xlabel=L"t \, [\mathrm{Gyr}]",
                ylabel=fraction_label,
                aspect=nothing,
                limits=(-0.1, nothing, fraction_limits...),
            )

            jldopen(jld2_paths[2], "r") do fraction_evolution

                for (quantity, color, label) in zip(quantities, colors, labels)

                    x, y = fraction_evolution["fraction_evolution"][string(quantity)]

                    lines!(ax_2, x, log10.(y); color, label)

                end

            end

            axislegend(
                ax_2;
                position=(current_theme.Legend.halign[], current_theme.Legend.valign[]),
                nbanks=current_theme.Legend.nbanks[],
            )

            linkxaxes!(ax_1, ax_2)

            save(joinpath(output_path, "$(basename(simulation_path))_gas_evolution.png"), f)

        end

        rm(temp_folder; recursive=true)

    end

    return nothing

end

"""
    sfrTXT(
        simulation_paths::Vector{String},
        x_quantity::Symbol,
        y_quantity::Symbol;
        <keyword arguments>
    )::Nothing

Plot a time series of the data in the `sfr.txt` file.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `x_quantity::Symbol`: Quantity for the x axis. The options are:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor.
      + `:redshift`      -> Redshift.
  - `y_quantity::Symbol`: Quantity for the y axis. The options are:

      + `:stellar_mass` -> Cumulative stellar mass.
      + `:sfr`          -> Star formation rate.
  - `smooth::Int=0`: The result will be smoothed out using `smooth` bins. Set it to 0 if you want no smoothing.
  - `output_path::String="."`: Path to the output folder.
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function sfrTXT(
    simulation_paths::Vector{String},
    x_quantity::Symbol,
    y_quantity::Symbol;
    smooth::Int=0,
    output_path::String=".",
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    theme::Attributes=Theme(),
)::Nothing

    x_plot_params = QTY_REGISTRY[x_quantity]
    y_plot_params = QTY_REGISTRY[y_quantity]

    if isone(length(simulation_paths))
        filename = "$(basename(simulation_paths[1]))_$(y_quantity)_vs_$(x_quantity)"
    else
        filename = "$(y_quantity)_vs_$(x_quantity)"
    end

    plotTimeSeries(
        simulation_paths,
        [lines!];
        output_path,
        filename,
        da_functions=[daSFRtxt],
        da_args=[(x_quantity, y_quantity)],
        da_kwargs=[(; smooth)],
        x_unit=x_plot_params.unit,
        y_unit=y_plot_params.unit,
        x_exp_factor=x_plot_params.exp_factor,
        y_exp_factor=y_plot_params.exp_factor,
        xaxis_qty_label=x_plot_params.qty_label,
        yaxis_qty_label=y_plot_params.qty_label,
        theme=merge(
            theme,
            Theme(
                size=(1200, 880),
                figure_padding=(10, 15, 5, 15),
                palette=(linestyle=[:solid],),
                Axis=(aspect=nothing, xticks=0:14),
                Legend=(halign=:left, valign=:top, nbanks=1, margin=(0, 10, 0, 0)),
            ),
        ),
        sim_labels,
    )

    return nothing

end

"""
    cpuTXT(
        simulation_paths::Vector{String},
        target::String,
        x_quantity::Symbol,
        y_quantity::Symbol;
        <keyword arguments>
    )::Nothing

Plot a time series of the data in the `cpu.txt` file.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `target::String`: Target process (e.g. "total").
  - `x_quantity::Symbol`: Quantity for the x axis. The options are:

      + `:time_step`              -> Time step.
      + `:physical_time`          -> Physical time since the Big Bang.
      + `:clock_time_s`           -> Clock time duration of the time step in seconds.
      + `:clock_time_percent`     -> Clock time duration of the time step as a percentage.
      + `:tot_clock_time_s`       -> Total clock time in seconds.
      + `:tot_clock_time_percent` -> Total clock time as a percentage.
  - `y_quantity::Symbol`: Quantity for the y axis. The options are:

      + `:time_step`              -> Time step.
      + `:physical_time`          -> Physical time since the Big Bang.
      + `:clock_time_s`           -> Clock time duration of the time step in seconds.
      + `:clock_time_percent`     -> Clock time duration of the time step as a percentage.
      + `:tot_clock_time_s`       -> Total clock time in seconds.
      + `:tot_clock_time_percent` -> Total clock time as a percentage.
  - `smooth::Int=0`: The result will be smoothed out using `smooth` bins. Set it to 0 if you want no smoothing.
  - `ylog::Bool=false`: If the y axis is will have a ``\\log_{10}`` scale.
  - `x_trim::NTuple{2,<:Real}=(-Inf, Inf)`: The data will be trim down so the x coordinates fit within `x_trim`.
  - `y_trim::NTuple{2,<:Real}=(-Inf, Inf)`: The data will be trim down so the y coordinates fit within `y_trim`.
  - `output_path::String="."`: Path to the output folder.
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function cpuTXT(
    simulation_paths::Vector{String},
    target::String,
    x_quantity::Symbol,
    y_quantity::Symbol;
    smooth::Int=0,
    ylog::Bool=false,
    x_trim::NTuple{2,<:Real}=(-Inf, Inf),
    y_trim::NTuple{2,<:Real}=(-Inf, Inf),
    output_path::String=".",
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    theme::Attributes=Theme(),
)::Nothing

    x_plot_params = getLabelArgs(x_quantity; log=false)
    y_plot_params = getLabelArgs(y_quantity; log=ylog)

    safe_str_target = replace(target, "/" => "-", "_" => "-")

    if isone(length(simulation_paths))
        filename = "$(basename(simulation_paths[1]))_$(y_quantity)_vs_$(x_quantity)_for_$(safe_str_target)"
    else
        filename = "$(y_quantity)_vs_$(x_quantity)_for_$(safe_str_target)"
    end

    plotTimeSeries(
        simulation_paths,
        [lines!];
        output_path,
        filename,
        da_functions=[daCPUtxt],
        da_args=[(target, x_quantity, y_quantity)],
        da_kwargs=[(; y_log=y_plot_params.log_unit, smooth)],
        x_unit=x_plot_params.unit,
        y_unit=y_plot_params.unit,
        x_trim,
        y_trim,
        xaxis_qty_label=x_plot_params.qty_label,
        yaxis_qty_label=y_plot_params.qty_label,
        xaxis_label=x_plot_params.label,
        yaxis_label=y_plot_params.label,
        theme=merge(
            theme,
            Theme(
                size=(1200, 880),
                figure_padding=(10, 15, 5, 15),
                palette=(linestyle=[:solid],),
                Axis=(aspect=nothing,),
                Legend=(halign=:left, valign=:top, nbanks=1),
            ),
        ),
        sim_labels,
        title=L"\mathrm{Process: \,\, %$(safe_str_target)}",
    )

    return nothing

end

"""
    kennicuttSchmidtLaw(
        simulation_paths::Vector{String},
        slice::IndexType;
        <keyword arguments>
    )::Nothing

Plot the Kennicutt-Schmidt law.

!!! note

    Only stars younger than `age_limit` are considered. The star formation area density is the stellar mass area density divided by `age_limit`.

!!! note

    This function uses physical units regardless of the [`PHYSICAL_UNITS`](@ref) global setting.

!!! note

    For our model, the neutral component includes the molecular, atomic, and stellar fractions. And the molecular component includes the molecular and stellar fractions.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slice::IndexType`: Slice of the simulations, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored. All the selected snapshots will be plotted together.
  - `quantity::Symbol=:molecular`: Quantity for the x axis. The options are:

      + `:gas`       -> Total gas mass area density.
      + `:molecular` -> Molecular mass area density.
      + `:atomic`    -> Atomic mass area density.
      + `:neutral`   -> Neutral mass area density.
  - `gas_type::Symbol=:cells`: If the gas area density will be calculated assuming the gas is made up of `:particles` or Voronoi `:cells`.
  - `reduce_grid::Symbol=:square`: Grid for the density projection. The options are:

      + `:square`   -> The gas and stellar distributions will be projected into a regular cubic grid first and then into a flat square one, to emulate the way the area densities are measured in observations.
      + `:circular` -> The gas and stellar distributions will be projected into a regular cubic grid first, then into a flat square one, and finally into a flat circular grid, formed by a series of concentric rings. This emulates the traditional way the Kennicutt-Schmidt law is measured in simulations. The number fo bins will be `grid_size` /  (2 * `bin_size`).
      + `:log_circular` ->  The gas and stellar distributions will be projected into a regular cubic grid first, then into a flat square one, and finally into a flat circular grid, formed by a series of concentric logarithmic rings. The first bin starts at 1e-3 of the radius. The number fo bins will be `grid_size` /  (2 * `bin_size`).
  - `grid_size::Unitful.Length=BOX_L[]`: Physical side length of the cubic and square grids, if `reduce_grid` = :square, and diameter of the circular grid if `reduce_grid` = :circular. This limits which cells/particles will be consider. As a reference, Bigiel et al. (2008) uses measurements up to the optical radius r25 (where the B-band magnitude drops below 25 mag arcsec^−2).
  - `bin_size::Unitful.Length=PXSIZE_BIGIEL2008`: Target bin size for the grids. If `reduce_grid` = :square, it is the physical side length of the pixels in the final square grid. If `reduce_grid` = :circular, it is the ring width for the final circular grid. In both cases of `reduce_grid`, the result will only be exact if `bin_size` divides `grid_size` exactly, otherwise `grid_size` will take priority and the final sizes will only approximate `bin_size`.
  - `age_limit::Unitful.Time=AGE_RESOLUTION[]`: Maximum age of the stars to consider for the star formation area density.
  - `plot_type::Symbol=:scatter`: If the plot will be a `:scatter` plot, a `:scatter_xwindow` plot or a `:heatmap`. Heatmaps will not show legends or several simulations at once. Scatter plots show one mark per pixel, `:scatter_xwindow` show the median and a measure of uncertanty for 10 binned windows of the x-axis, and heatmaps show a 2D histogram for the number of pixel in each bin.
  - `integrated::Bool=false`: If the integrated (one mark per galaxy) or resolved (several marks per galaxy) Kennicutt-Schmidt law will be plotted. `integrated` = true only works with `plot_type` = `:scatter`.
  - `sfr_density::Bool=true`: If the quantity for the y axis will be the SFR area density or, if `sfr_density` = false, the stellar mass area density.
  - `gas_weights::Union{Symbol,Nothing}=nothing`: If `plot_type` = `:scatter`, each point (a bin in the 2D grid) can be weighted by a gas quantity. If `integrated` = true, this option is ignored. If `integrated` = false, each point will have a color given by the weight. The possible weights are:

      + `:gas_area_density` -> Gas mass area density of each bin. See the documentation for the function [`daDensity2DProjection`](@ref).
      + `:gas_sfr`          -> The total gas SFR of the column associated with each bin. See the documentation for the function [`daGasSFR2DProjection`](@ref).
      + `:gas_metallicity`  -> The total metallicity of the column associated with each bin. See the documentation for the function [`daMetallicity2DProjection`](@ref).
  - `post_processing::Function=getNothing`: Post processing function. It can only be [`getNothing`](@ref), [`ppBigiel2008!`](@ref), [`ppBigiel2010!`](@ref), [`ppKennicutt1998!`](@ref), [`ppSun2023!`](@ref), [`ppdelosReyes2019!`](@ref) or [`ppLeroy2008!`](@ref). The default units will be force into the post processing function.
  - `pp_args::Tuple=()`: Positional arguments for the post processing function.
  - `pp_kwargs::NamedTuple=(;)`: Keyword arguments for the post processing function.
  - `fit::Bool=false`: If the simulation data will be fitted with a power law. The fit will be plotted as a line. This option is only valid if `integrated` = false and `plot_type` = `:scatter`, otherwise it will be ignored.
  - `x_range::Union{NTuple{2,<:Number},Nothing}=nothing`: x axis range for the heatmap grid. If set to `nothing`, the extrema of the x values will be used. Only relevant if `plot_type` = :heatmap.
  - `y_range::Union{NTuple{2,<:Number},Nothing}=nothing`: y axis range for the heatmap grid. If set to `nothing`, the extrema of the y values will be used. Only relevant if `plot_type` = :heatmap.
  - `n_bins::Int=100`: Number of bins per side of the heatmap grid. Only relevant if `plot_type` = `:heatmap`.
  - `colorbar::Bool=false`: If a colorbar will be added.
  - `output_file::String="./kennicutt_schmidt_law.png"`: Path to the output file.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).

# References

R. C. Kennicutt (1998). *The Global Schmidt Law in Star-forming Galaxies*. The Astrophysical Journal, **498(2)**, 541-552. [doi:10.1086/305588](https://doi.org/10.1086/305588)

F. Bigiel et al. (2008). *THE STAR FORMATION LAW IN NEARBY GALAXIES ON SUB-KPC SCALES*. The Astrophysical Journal, **136(6)**, 2846. [doi:10.1088/0004-6256/136/6/2846](https://doi.org/10.1088/0004-6256/136/6/2846)

J. Sun et al. (2023). *Star Formation Laws and Efficiencies across 80 Nearby Galaxies*. The Astrophysical Journal Letters, **945(2)**, L19. [doi:10.3847/2041-8213/acbd9c](https://doi.org/10.3847/2041-8213/acbd9c)
"""
function kennicuttSchmidtLaw(
    simulation_paths::Vector{String},
    slice::IndexType;
    quantity::Symbol=:molecular,
    gas_type::Symbol=:cells,
    reduce_grid::Symbol=:square,
    grid_size::Unitful.Length=BOX_L[],
    bin_size::Unitful.Length=PXSIZE_BIGIEL2008,
    age_limit::Unitful.Time=AGE_RESOLUTION[],
    plot_type::Symbol=:scatter,
    integrated::Bool=false,
    sfr_density::Bool=true,
    gas_weights::Union{Symbol,Nothing}=nothing,
    post_processing::Function=getNothing,
    pp_args::Tuple=(),
    pp_kwargs::NamedTuple=(;),
    fit::Bool=false,
    x_range::Union{NTuple{2,<:Number},Nothing}=nothing,
    y_range::Union{NTuple{2,<:Number},Nothing}=nothing,
    n_bins::Int=100,
    colorbar::Bool=false,
    output_file::String="./kennicutt_schmidt_law.png",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    theme::Attributes=Theme(),
)::Nothing

    # Compute the number of simulations
    ns = length(simulation_paths)

    ################################################################################################
    # Default values
    ################################################################################################

    # Default high resolution voxel side length
    voxel_size = 150.0u"pc"

    # Default units for the gas area density
    Σg_m_unit = u"Msun"
    Σg_l_unit = u"pc"
    Σg_unit   = Σg_m_unit * Σg_l_unit^-2

    # Default units for the stellar/sfr area density
    Σs_m_unit = u"Msun"
    Σs_l_unit = u"kpc"
    Σs_t_unit = u"yr"
    if sfr_density
        Σs_unit = Σs_m_unit * Σs_t_unit^-1 * Σs_l_unit^-2
    else
        Σs_unit = Σs_m_unit * Σs_l_unit^-2
    end

    ################################################################################################
    # Physical units
    ################################################################################################

    # Save the origial value of the global `PHYSICAL_UNITS`
    og_pu_value = PHYSICAL_UNITS[]

    if !og_pu_value && LOGGING[]

        @warn("kennicuttSchmidtLaw: The global `PHYSICAL_UNITS` is set to false, \
        but Kennicutt-Schmidt law plots must be in physical units, so the global \
        setting will be ignored and default to true just for this function")

    end

    # Kennicutt-Schmidt law plots must be in physical units even for cosmological simulations
    PHYSICAL_UNITS[] = true

    ################################################################################################
    # Check arguments
    ################################################################################################

    (
        quantity ∈ (:gas, :molecular, :atomic, :neutral) ||
        throw(ArgumentError("kennicuttSchmidtLaw: `quantity` can only be :gas, :molecular, \
        :atomic or :neutral, but I got :$(quantity)"))
    )

    (
        plot_type ∈ (:scatter, :scatter_xwindow, :heatmap) ||
        throw(ArgumentError("kennicuttSchmidtLaw: `plot_type` can only be :scatter, \
        :scatter_xwindow or :heatmap, but I got :$(plot_type)"))
    )

    (
        reduce_grid ∈ (:square, :circular, :log_circular) ||
        throw(ArgumentError("kennicuttSchmidtLaw: `reduce_grid` can only be :square, :circular or \
        :log_circular, but I got :$(reduce_grid)"))
    )

    if integrated

        if plot_type ∈ (:scatter_xwindow, :heatmap)

            (
                LOGGING[] &&
                @warn("kennicuttSchmidtLaw: If `integrated` is set to true, `plot_type` = :heatmap \
                or `plot_type` = :scatter_xwindow will be ignored and default to :scatter")
            )

            plot_type = :scatter

        end

        if fit

            (
                LOGGING[] &&
                @warn("kennicuttSchmidtLaw: `integrated` is set to true, so `fit` = true will be \
                ignored and default to false")
            )

            fit = false

        end

        if !isnothing(gas_weights)

            (
                LOGGING[] &&
                @warn("kennicuttSchmidtLaw: `integrated` is set to true, so `gas_weights` will be \
                ignored and default to `nothing`")
            )

            gas_weights = nothing

        end

        if reduce_grid != :square

            (
                LOGGING[] &&
                @warn("kennicuttSchmidtLaw: `integrated` is set to true, so `reduce_grid` = \
                $(reduce_grid) will be ignored and default to :square")
            )

            reduce_grid = :square

        end

        if bin_size != voxel_size

            (
                LOGGING[] &&
                @warn("kennicuttSchmidtLaw: `integrated` is set to true, so `bin_size` = \
                $(bin_size) will be ignored and default to $(voxel_size)")
            )

            bin_size = voxel_size

        end

    end

    if bin_size < voxel_size

        (
            LOGGING[] &&
            @warn("kennicuttSchmidtLaw: `bin_size` is set to a value lower than $(voxel_size). \
            This is not allowed. `bin_size` will be ignored and default to $(voxel_size)")
        )

        bin_size = voxel_size

    end

    if bin_size > grid_size / 2.0

        (
            LOGGING[] &&
            @warn("kennicuttSchmidtLaw: `bin_size` is set to a value larger than \
            `grid_size` / 2 = $(grid_size / 2.0). This makes no sense. `bin_size` \
            will be ignored and default to `PXSIZE_BIGIEL2008` = $(PXSIZE_BIGIEL2008)")
        )

        bin_size = PXSIZE_BIGIEL2008

    end

    if !isnothing(sim_labels)

        # Compute the number of labels
        nl = length(sim_labels)

        (
            ns == nl ||
            throw(ArgumentError("kennicuttSchmidtLaw: `sim_labels` must have as many elements as \
            `simulation_paths`, but I got length(simulation_paths) = $(ns) \
            != length(sim_labels) = $(nl)"))
        )

    end

    if plot_type ∈ (:scatter_xwindow, :heatmap)

        if !isnothing(gas_weights)

            (
                LOGGING[] &&
                @warn("kennicuttSchmidtLaw: `plot_type` is set to :heatmap or :scatter_xwindow, \
                so `gas_weights` = :$(gas_weights) will be ignored and default to nothing")
            )

            gas_weights = nothing

        end

        if fit

            (
                LOGGING[] &&
                @warn("kennicuttSchmidtLaw: `plot_type` is set to :heatmap or :scatter_xwindow, \
                so `fit` = true will be ignored and default to false")
            )

            fit = false

        end

    end

    if plot_type == :heatmap

        if ns > 1

            (
                LOGGING[] && @warn("kennicuttSchmidtLaw: `plot_type` is set to :heatmap, so only \
                one simulation at a time can be plotted, but I got length(simulation_paths) = \
                $(ns) > 1. `plot_type` = :heatmap will be ignored and default to :scatter")
            )

            plot_type = :scatter

        end

        if reduce_grid ∈ (:circular, :log_circular) && LOGGING[]

            @warn("kennicuttSchmidtLaw: `plot_type` is set to :heatmap and `reduce_grid` to \
            :circular or :log_circular. Are you sure you want this?")

        end

        if post_processing != getNothing

            (
                LOGGING[] &&
                @warn("kennicuttSchmidtLaw: `plot_type` is set to :heatmap, so `post_processing` \
                will be ignored and default to getNothing")
            )

            post_processing = getNothing

        end

    end

    if colorbar && (
        (plot_type == :scatter_xwindow) ||
        (plot_type == :scatter && isnothing(gas_weights)) ||
        integrated
    )

        (
            LOGGING[] &&
            @warn("kennicuttSchmidtLaw: `colorbar` is set to true, but there is no color range in \
            the plot: either `plot_type` = :scatter and `gas_weights` = nothing or `integrated` = \
            true or `plot_type` = :scatter_xwindow. \
            `colorbar` = true will be ignored and default to false")
        )

        colorbar = false

    end

    if post_processing ∉ [
        getNothing,
        ppBigiel2008!,
        ppBigiel2010!,
        ppKennicutt1998!,
        ppSun2023!,
        ppdelosReyes2019!,
        ppLeroy2008!,
        ppCologni2026!,
        ppLin2019!,
        ppQuerejeta2021!,
    ]

        (
            LOGGING[] &&
            @warn("kennicuttSchmidtLaw: `post_processing` can only be getNothing, ppBigiel2008!, \
            ppBigiel2010!, ppKennicutt1998!, ppSun2023!, ppdelosReyes2019! or ppLeroy2008!, but I \
            got $(post_processing) which will be ignored and default to getNothing")
        )

        post_processing = getNothing

    end

    if !sfr_density && post_processing != getNothing

        (
            LOGGING[] &&
            @warn("kennicuttSchmidtLaw: `post_processing` can only be getNothing when `sfr_density` \
            is false, but I got $(post_processing) which will be ignored and default to getNothing")
        )

        post_processing = getNothing

    end

    ################################################################################################
    # Compute the grids
    ################################################################################################

    # Compute the number of bins for the high resolution grids
    hr_n_bins = round(Int, uconvert(Unitful.NoUnits, grid_size / voxel_size))

    if reduce_grid == :square

        if bin_size != voxel_size

            # Compute the number of bins for the low resolution grids
            lr_n_bins = round(Int, uconvert(Unitful.NoUnits, grid_size / bin_size))

            (
                lr_n_bins >= 2 ||
                throw(ArgumentError("kennicuttSchmidtLaw: lr_n_bins = $(lr_n_bins) < 2 for \
                reduce_grid = :square, this should be imposible!"))
            )

            # Compute the interger factor between the high resolution grids (`hr_n_bins`px)
            # and the low resolution grids (`lr_n_bins`px)
            reduce_factor = hr_n_bins ÷ lr_n_bins

        else

            # If the bin_size is equal to the voxel_size, there is no need to reduce the grid
            lr_n_bins     = hr_n_bins
            reduce_factor = 1

        end

        stellar_grid = CubicGrid(grid_size, reduce_factor * lr_n_bins)
        gas_grid     = CubicGrid(grid_size, reduce_factor * lr_n_bins)

    else

        stellar_grid = CubicGrid(grid_size, hr_n_bins)
        gas_grid     = CubicGrid(grid_size, hr_n_bins)

        # Compute the number of rings for the circular grid
        # This will be used for linear and logarithmic circular grids
        reduce_factor = round(Int, uconvert(Unitful.NoUnits, (grid_size / 2.0) / bin_size))

        (
            reduce_factor > 1 ||
            throw(ArgumentError("kennicuttSchmidtLaw: reduce_factor = $(reduce_factor) <= 1 for \
            reduce_grid = :$(reduce_grid), this should be imposible!"))
        )

    end

    ################################################################################################
    # Compute the density maps and save them as JLD2 files
    ################################################################################################

    # Set a folder for the JLD2 files
    temp_folder = joinpath(dirname(output_file), "_temp_jld2")

    ##########################
    # Compute the stellar map
    ##########################

    base_request = Dict(:stellar => ["MASS", "POS ", "GAGE"])

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    plotSnapshot(
        simulation_paths,
        request,
        [heatmap!];
        output_path=temp_folder,
        base_filename="stellar_mass",
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[daDensity2DProjection],
        da_args=[(stellar_grid, :stellar, :particles)],
        da_kwargs=[
            (;
                reduce_grid,
                reduce_factor,
                m_unit=Σs_m_unit,
                l_unit=Σs_l_unit,
                filter_function=dd->filterByStellarAge(dd),
                ic_gen=ring(ic_gens, i),
            ) for i in eachindex(simulation_paths)
        ],
        x_unit=u"kpc",
        y_unit=u"kpc",
        save_figures=false,
        backup_results=true,
    )

    #############################
    # Compute the `quantity` map
    #############################

    if quantity == :gas

        da_args=[(gas_grid, :gas, gas_type)]

    elseif quantity == :molecular

        da_args = Vector{Tuple}(undef, length(simulation_paths))

        for (i, simulation_path) in pairs(simulation_paths)
            if isSimSFM(simulation_path)
                da_args[i] = (gas_grid, :ode_molecular_stellar, gas_type)
            else
                da_args[i] = (gas_grid, :br_molecular, gas_type)
            end
        end

    elseif quantity == :atomic

        da_args = Vector{Tuple}(undef, length(simulation_paths))

        for (i, simulation_path) in pairs(simulation_paths)
            if isSimSFM(simulation_path)
                da_args[i] = (gas_grid, :ode_atomic, gas_type)
            else
                da_args[i] = (gas_grid, :br_atomic, gas_type)
            end
        end

    elseif quantity == :neutral

        da_args = Vector{Tuple}(undef, length(simulation_paths))

        for (i, simulation_path) in pairs(simulation_paths)
            if isSimSFM(simulation_path)
                da_args[i] = (gas_grid, :ode_neutral, gas_type)
            else
                da_args[i] = (gas_grid, :neutral, gas_type)
            end
        end

    end

    base_request = mergeRequests(QTY_REGISTRY[:generic_mass].request, Dict(:gas => ["POS ", "RHO "]))

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    plotSnapshot(
        simulation_paths,
        request,
        [heatmap!];
        output_path=temp_folder,
        base_filename=string(quantity),
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[daDensity2DProjection],
        da_args,
        da_kwargs=[
            (;
                reduce_grid,
                reduce_factor,
                m_unit=Σg_m_unit,
                l_unit=Σg_l_unit,
                ic_gen=ring(ic_gens, i),
            ) for i in eachindex(simulation_paths)
        ],
        x_unit=u"kpc",
        y_unit=u"kpc",
        save_figures=false,
        backup_results=true,
    )

    ##########################
    # Compute the weights map
    ##########################

    if !isnothing(gas_weights)

        if gas_weights == :gas_area_density

            da_function = daDensity2DProjection
            da_args     = [(gas_grid, :gas, gas_type)]
            m_unit      = Σg_m_unit
            l_unit      = Σg_l_unit
            c_unit      = Σg_unit
            da_kwargs   = [
                (;
                    reduce_grid,
                    reduce_factor,
                    m_unit,
                    l_unit,
                    ic_gen=ring(ic_gens, i),
                ) for i in eachindex(simulation_paths)
            ]

        elseif gas_weights == :gas_sfr

            da_function = daGasSFR2DProjection
            da_args     = [(gas_grid, gas_type)]
            m_unit      = Σg_m_unit
            t_unit      = u"yr"
            c_unit      = m_unit * t_unit^-1
            da_kwargs   = [(; reduce_grid, reduce_factor, m_unit, t_unit)]

        elseif gas_weights == :gas_metallicity

            da_function = daMetallicity2DProjection
            da_args     = [(gas_grid, :gas, gas_type)]
            c_unit      = Unitful.NoUnits
            da_kwargs   = [(; reduce_grid, reduce_factor)]

        else

            throw(ArgumentError("kennicuttSchmidtLaw: `gas_weights` can only be \
            :gas_area_density, :gas_sfr, :gas_metallicity or :temperature, but I got \
            :$(gas_weights)"))

        end

        c_label = getLabel(gas_weights; log=true)

        base_request = mergeRequests(
            QTY_REGISTRY[gas_weights].request,
            Dict(:gas => ["MASS", "POS ", "RHO "]),
        )

        translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
        filter_function, request = selectFilter(filter_mode, trans_request)

        plotSnapshot(
            simulation_paths,
            request,
            [heatmap!];
            output_path=temp_folder,
            base_filename="gas_weights",
            slice,
            transform_box=true,
            translation,
            rotation,
            filter_function,
            da_functions=[da_function],
            da_args,
            da_kwargs,
            x_unit=u"kpc",
            y_unit=u"kpc",
            save_figures=false,
            backup_results=true,
        )

    end

    ################################################################################################
    # Set the axis labels
    ################################################################################################

    if quantity == :gas

        x_label = getLabel(QTY_REGISTRY[:gas_area_density].qty_label, 0, Σg_unit)

    elseif quantity == :molecular

        x_label = getLabel(L"\Sigma_\text{H2}", 0, Σg_unit)

    elseif quantity == :atomic

        x_label = getLabel(L"\Sigma_\text{HI}", 0, Σg_unit)

    elseif quantity == :neutral

        x_label = getLabel(QTY_REGISTRY[:neutral_area_density].qty_label, 0, Σg_unit)

    end

    if sfr_density

        y_label = getLabel(QTY_REGISTRY[:sfr_area_density].qty_label, 0, Σs_unit)

    else

        y_label = getLabel(QTY_REGISTRY[:stellar_area_density].qty_label, 0, Σs_unit)

    end

    ################################################################################################
    # Read and plot the data in the JLD2 files
    ################################################################################################

    if sfr_density
        # Factor to go from stellar area density to SFR area density
        # log10(Σsfr) = log10(Σ*) - log10Δt
        log10Δt = log10(ustrip(Σs_t_unit, age_limit))
    end

    # Set the plot theme
    if integrated || reduce_grid ∈ (:circular, :log_circular)
        markersize = 20
    elseif plot_type == :scatter_xwindow
        markersize = 18
    else
        markersize = 6
    end

    current_theme = merge(
        theme,
        Theme(
            size=colorbar ? (880, 720) : (880, 880),
            fontsize=colorbar ? 28 : 32,
            Legend=(
                nbanks=1,
                halign=:left,
                valign=:top,
                margin=(15, 0, 0, 10),
                labelsize=colorbar ? 28 : 32,
                markersize=20,
            ),
            Scatter=(; markersize, colormap=:nipy_spectral),
            Heatmap=(; colormap=:nipy_spectral),
            Colorbar=(; colormap=:nipy_spectral),
        ),
        DEFAULT_THEME,
        theme_latexfonts(),
    )

    with_theme(current_theme) do

        figure = Figure()

        ax = CairoMakie.Axis(
            figure[1, 1];
            xlabel=LaTeXString(L"\log_{10} \, " * x_label),
            ylabel=LaTeXString(L"\log_{10} \, " * y_label),
        )

        colors    = current_theme[:palette][:color][]
        markers   = current_theme[:palette][:marker][]
        fit_color = :gray20
        pp_color  = :darkgoldenrod3

        for (sim_idx, simulation) in pairs(simulation_paths)

            # Make a dataframe for the simulation with the following columns:
            #  - DataFrame index         -> :row_id
            #  - Number in the file name -> :numbers
            #  - Scale factor            -> :scale_factors
            #  - Redshift                -> :redshifts
            #  - Physical time           -> :physical_times
            #  - Lookback time           -> :lookback_times
            #  - Snapshot path           -> :snapshot_paths
            #  - Group catalog path      -> :groupcat_paths
            simulation_table = DataFrame(makeSimulationTable(simulation)[slice, :])

            sim_name         = basename(simulation)
            snapshot_numbers = simulation_table[!, :numbers]

            # For heatmaps we need to accumulate the values for every snapshot before plotting
            if plot_type == :heatmap
                x_heatmap = Float64[]
                y_heatmap = Float64[]
            end

            for snapshot_number in snapshot_numbers

                ############################################
                # Read the JLD2 files and sanitize the data
                ############################################

                ##############
                # Gas density
                ##############

                x_address = "$(SNAP_BASENAME[])_$(snapshot_number)/$(sim_name)"
                x_file    = jldopen(joinpath(temp_folder, "$(string(quantity)).jld2"), "r")

                if reduce_grid == :square
                    x_data = vec(x_file[x_address][3])
                else
                    x_data = x_file[x_address][3]
                end

                x_idxs = map(isnan, x_data)

                ##############
                # SFR density
                ##############

                y_address = "$(SNAP_BASENAME[])_$(snapshot_number)/$(sim_name)"
                y_file    = jldopen(joinpath(temp_folder, "stellar_mass.jld2"), "r")

                if reduce_grid == :square
                    y_data = vec(y_file[y_address][3])
                else
                    y_data = y_file[y_address][3]
                end

                y_idxs = map(isnan, y_data)

                delete_idxs = x_idxs ∪ y_idxs

                ##########
                # Weights
                ##########

                if !isnothing(gas_weights)

                    z_address = "$(SNAP_BASENAME[])_$(snapshot_number)/$(sim_name)"
                    z_file    = jldopen(joinpath(temp_folder, "gas_weights.jld2"), "r")

                    if reduce_grid == :square
                        z_data = vec(z_file[z_address][3])
                    else
                        z_data = z_file[z_address][3]
                    end

                    z_idxs = map(isnan, z_data)

                    delete_idxs = delete_idxs ∪ z_idxs

                    deleteat!(z_data, delete_idxs)

                end

                deleteat!(x_data, delete_idxs)
                deleteat!(y_data, delete_idxs)

                if sfr_density
                    y_data .-= log10Δt
                end

                # For the integrated Kennicutt-Schmidt law, compute the total gas and stellar densities
                # Since the area of each pixel is the same, the total density is the mean of the densities
                if integrated

                    x_data = [log10(mean(exp10.(x_data)))]
                    y_data = [log10(mean(exp10.(y_data)))]

                end

                if plot_type == :heatmap

                    append!(x_heatmap, x_data)
                    append!(y_heatmap, y_data)

                end

                close(x_file)
                close(y_file)
                isnothing(gas_weights) || close(z_file)

                #################################
                # Plot the Kennicutt-Schmidt law
                #################################

                if  plot_type == :scatter

                    if isnothing(gas_weights)
                        color = ring(colors, sim_idx)
                    else
                        color = z_data
                    end

                    scatter!(ax, x_data, y_data; color)

                elseif plot_type == :scatter_xwindow

                    edges = collect(range(extrema(x_data)...; length=11))

                    x_lists = listHistogram1D(x_data, x_data, edges)
                    y_lists = listHistogram1D(x_data, y_data, edges)

                    for i in eachindex(x_lists)

                        x_bin = x_lists[i]
                        y_bin = y_lists[i]

                        if length(x_bin) > 0

                            x_median = median(x_bin)
                            y_median = median(y_bin)

                            x_16 = quantile(x_bin, 0.16)
                            x_84 = quantile(x_bin, 0.84)

                            y_16 = quantile(y_bin, 0.16)
                            y_84 = quantile(y_bin, 0.84)

                            color = ring(colors, sim_idx)

                            scatter!(
                                ax,
                                [x_median],
                                [y_median];
                                color,
                                marker=ring(markers, sim_idx),
                            )

                            errorbars!(
                                ax,
                                [x_median],
                                [y_median],
                                x_median - x_16,
                                x_84 - x_median;
                                color,
                            )

                            errorbars!(
                                ax,
                                [x_median],
                                [y_median],
                                y_median - y_16,
                                y_84 - y_median;
                                color,
                                direction = :x,
                            )

                        end

                    end

                end

            end

            if plot_type == :heatmap

                # If there is no specified range, use the extrema of the x values
                if isnothing(x_range)
                    xrange = extrema(x_heatmap)
                else
                    xrange = x_range
                end

                # If there is no specified range, use the extrema of the y values
                if isnothing(y_range)
                    yrange = extrema(y_heatmap)
                else
                    yrange = y_range
                end

                # Compute the bin half width for each axis
                x_bin_h_width = 0.5 * (xrange[2] - xrange[1]) / n_bins
                y_bin_h_width = 0.5 * (yrange[2] - yrange[1]) / n_bins

                # Compute the center value of each bin for each axis
                x_axis = collect(
                    range(xrange[1] + x_bin_h_width; length=n_bins, step=2*x_bin_h_width),
                )
                y_axis = collect(
                    range(yrange[1] + y_bin_h_width; length=n_bins, step=2*y_bin_h_width),
                )

                # Compute the 2D histogram (number of pixels in each bin)
                values = histogram2D(
                    permutedims(hcat(x_heatmap, y_heatmap), (2, 1)),
                    collect(range(xrange[1], xrange[2]; length=n_bins + 1)),
                    collect(range(yrange[1], yrange[2]; length=n_bins + 1));
                )

                heatmap!(ax, x_axis, y_axis, values)

                if LOGGING[]

                    z = copyArray(values)

                    @info(
                        "\nCount range (KS Law) \
                        \n  Simulation: $(basename(simulation)) \
                        \n  Quantity:   $(quantity) \
                        \n  Min - Max:  $(nanextrema(values)) \
                        \n  Mean:       $(nanmean(values)) \
                        \n  Median:     $(nanmedian!(z))"
                    )

                end

            end

        end

        ############################################################################################
        # Apply the post processing function
        ############################################################################################

        scatter_legend = (!isnothing(sim_labels) && plot_type ∈ (:scatter, :scatter_x_window))

        if fit
            fit_legend = ppFitLine!(
                figure;
                text_position=(0.98, 0.12),
                text_align=(:right, :bottom),
                color=fit_color,
            )
        end

        if scatter_legend

            if !isnothing(gas_weights) && !integrated

                marker_elements = [
                    MarkerElement(; color=first(colors), marker=first(markers))
                    for _ in eachindex(sim_labels)
                ]

            else

                marker_elements = [
                    MarkerElement(; color=ring(colors, i), marker=ring(markers, i)) for i in 1:ns
                ]

            end

        end

        # Force consistent units and colors
        pp_kwargs = merge((; x_unit=Σg_unit, y_unit=Σs_unit, color=pp_color), pp_kwargs)
        pp_legend = post_processing(figure, pp_args...; pp_kwargs...)

        if scatter_legend && !isnothing(pp_legend)

            marker_elements = vcat(marker_elements, pp_legend[1])
            sim_labels      = vcat(sim_labels, pp_legend[2])

        end

        if scatter_legend && fit && !isnothing(fit_legend)

            marker_elements = vcat(marker_elements, fit_legend[1])
            sim_labels      = vcat(sim_labels, fit_legend[2])

        end

        if scatter_legend

            Makie.Legend(figure[1, 1], marker_elements, sim_labels)

        end

        if !isnothing(sim_labels) && plot_type == :heatmap

            ppAnnotation!(figure, sim_labels[1]; color=:white, fontsize=30)

        end

        ############################################################################################
        # Print the colorbar
        ############################################################################################

        if colorbar

            if plot_type == :heatmap
                Colorbar(figure[1, 2], figure.content[1].scene.plots[1]; label=L"\mathrm{Counts}")
            else
                Colorbar(figure[1, 2], figure.content[1].scene.plots[1]; label=c_label)
            end

            rowsize!(figure.layout, 1, Auto(1.0))

        end

        ############################################################################################
        # Save the plot
        ############################################################################################

        Makie.save(output_file, figure)

    end

    rm(temp_folder; recursive=true)

    # Restore the original value of `PHYSICAL_UNITS`
    PHYSICAL_UNITS[] = og_pu_value

    return nothing

end

"""
    stellarBirthHalos(
        simulation_paths::Vector{String},
        snapshot_n::Int;
        <keyword arguments>
    )::Nothing

Write, to a pair of CSV files, in which halo and subhalo every star in snapshot `snapshot_n` was born.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be in a different file.
  - `snapshot_n::Int`: Selects the target snapshot. Starts at 1 and is independent of the number in the file name. If every snapshot is present, the relation is snapshot_n = (number in filename) + 1.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
"""
function stellarBirthHalos(
    simulation_paths::Vector{String},
    snapshot_n::Int;
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
)::Nothing

    # Create the output folder if it doesn't exist
    mkpath(output_path)

    base_request = Dict(:stellar=>["GAGE", "ID  ", "MASS"])

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    for simulation_path in simulation_paths

        # Read the relevant data of the snapshot
        data_dict = makeDataDict(simulation_path, snapshot_n, request)

        # Translate the data
        translateData!(data_dict, translation...)

        # Rotate the data
        rotateData!(data_dict, rotation...)

        # Filter the data
        filterData!(data_dict; filter_function)

        # Find the birth time of every star
        birth_time = ustrip.(u"Gyr", computeStellarBirthTime(data_dict))

        if isempty(birth_time)
            (
                LOGGING[] &&
                @info("stellarBirthHalos: There are no stars in snapshot $(snapshot_n) \
                of simulation $(basename(simulation_path)) after applying the filter")
            )
            continue
        end

        # Read the stellar masses
        mass = ustrip.(u"Msun", data_dict[:stellar]["MASS"])

        # Read the stellar IDs
        star_id = data_dict[:stellar]["ID  "]

        # Find the birth place of every star
        birth_halo, birth_subhalo = locateStellarBirthPlace(data_dict)

        if any(isempty, [birth_halo, birth_subhalo])
            (
                LOGGING[] &&
                @info("stellarBirthHalos: I couldn't find the birth halos and/or subhalos for the \
                stars in snapshot $(snapshot_n) of simulation $(basename(simulation_path))")
            )
            birth_halo    = fill(-1, length(masses))
            birth_subhalo = fill(-1, length(masses))
        end

        CSV.write(
            joinpath(output_path, "$(basename(simulation_path))_stellar_birth.csv.gz"),
            DataFrame(; star_id, birth_halo, birth_subhalo, mass, birth_time);
            compress=true,
        )

    end

    return nothing

end

"""
    atomicMolecularTransition(
        simulation_paths::Vector{String},
        slice::IndexType,
        ranges::Vector{<:Tuple{<:Real,<:Real}};
        <keyword arguments>
    )::Nothing

Plot the atomic to molecular gas transition for a set of metallicity ranges.

!!! note

    For our model, the neutral component includes the molecular, atomic, and stellar fractions. And the molecular component includes the molecular and stellar fractions.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be in a different file.
  - `slice::IndexType`: Slice of the simulations, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `ranges::Vector{<:Tuple{<:Real,<:Real}}`: Metallicity (in solar units) ranges.
  - `plot_type::Symbol=:heatmap`: Type of plot. The options are:

      + `:heatmap` -> Heatmap. One figure per range will be produced.
      + `:scatter` -> Scatter plot. A single figure with every range will be produced.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).

# References

C. Christensen et al. (2012). *Implementing molecular hydrogen in hydrodynamic simulations of galaxy formation*. Monthly Notices of the Royal Astronomical Society, **425(4)**, 3058–3076. [doi:10.1111/j.1365-2966.2012.21628.x](https://doi.org/10.1111/j.1365-2966.2012.21628.x)

N. Y. Gnedin et al. (2011). *ENVIRONMENTAL DEPENDENCE OF THE KENNICUTT-SCHMIDT RELATION IN GALAXIES*. The Astrophysical Journal, **728(2)**, 88. [doi:10.1088/0004-637x/728/2/88](https://doi.org/10.1088/0004-637x/728/2/88)

"""
function atomicMolecularTransition(
    simulation_paths::Vector{String},
    slice::IndexType,
    ranges::Vector{<:Tuple{<:Real,<:Real}};
    plot_type::Symbol=:heatmap,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    theme::Attributes=Theme(),
)::Nothing

    for (i, simulation_path) in pairs(simulation_paths)

        # Set some plotting parameters
        # See Fig. 2 and 3 of Christensen et al. (2012)
        # See Fig. 1 of Gnedin et al. (2011)
        if isSimSFM(simulation_path)

            x_quantity = :gas_number_density
            y_quantity = :ode_molecular_stellar_fraction

        else

            x_quantity = :gas_number_density
            y_quantity = :br_molecular_fraction

        end

        x_plot_params = getLabelArgs(x_quantity; log=true)
        y_plot_params = getLabelArgs(y_quantity; log=true)

        base_request = mergeRequests(
            x_plot_params.request,
            y_plot_params.request,
            Dict(:gas => ["GZ  "]),
        )

        translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
        filter_function, request = selectFilter(filter_mode, trans_request)

        filename = "$(basename(simulation_path))_$(y_quantity)_vs_$(x_quantity)"

        if plot_type == :heatmap

            for range in ranges

                plotSnapshot(
                    fill(simulation_path, length(ranges)),
                    request,
                    [heatmap!];
                    output_path,
                    base_filename="$(filename)_$(range[1])_Z_$(range[2])",
                    slice,
                    transform_box=true,
                    translation,
                    rotation,
                    filter_function,
                    da_functions=[daScatterDensity],
                    da_args=[(x_quantity, y_quantity)],
                    da_kwargs=[
                        (;
                            x_log=x_plot_params.log_unit,
                            y_log=y_plot_params.log_unit,
                            filter_function=dd -> filterByQuantity(
                                dd,
                                :gas_metallicity,
                                range[1],
                                range[2],
                            ),
                            ic_gen=ring(ic_gens, i),
                        )
                    ],
                    xaxis_qty_label=x_plot_params.qty_label,
                    yaxis_qty_label=y_plot_params.qty_label,
                    xaxis_label=x_plot_params.label,
                    yaxis_label=y_plot_params.label,
                    theme,
                    title=L"%$(range[1]) \, < \, Z_\mathrm{gas} \, [\mathrm{Z_\odot}] \, < \, %$(range[2])",
                )

            end

        elseif plot_type == :scatter

            plotSnapshot(
                fill(simulation_path, length(ranges)),
                request,
                [scatter!];
                pf_kwargs=[(; markersize=4)],
                output_path,
                base_filename=filename,
                slice,
                transform_box=true,
                translation,
                rotation,
                filter_function,
                da_functions=[daScatterGalaxy],
                da_args=[(x_quantity, y_quantity)],
                da_kwargs = [
                    (;
                        x_log=x_plot_params.log_unit,
                        y_log=y_plot_params.log_unit,
                        filter_function=dd -> filterByQuantity(
                            dd,
                            :gas_metallicity,
                            range[1],
                            range[2],
                        ),
                        ic_gen=ring(ic_gens, i),
                    ) for range in ranges
                ],
                xaxis_qty_label=x_plot_params.qty_label,
                yaxis_qty_label=y_plot_params.qty_label,
                xaxis_label=x_plot_params.label,
                yaxis_label=y_plot_params.label,
                theme=merge(
                    theme,
                    Theme(
                        size=(1000, 880),
                        Axis=(aspect=nothing,),
                        Legend=(nbanks=1, margin=(0, 10, 10, 0)),
                    ),
                ),
                sim_labels= [
                    L"%$(range[1]) \, < \, Z_\mathrm{gas} \, [\mathrm{Z_\odot}] \, < \, %$(range[2])"
                    for range in ranges
                ],
            )

        else

            throw(ArgumentError("atomicMolecularTransition: `plot_type` can only be :heatmap or \
            :scatter, but I got :$(plot_type)"))

        end

    end

    return nothing

end

"""
    massProfile(
        simulation_paths::Vector{String},
        slice::IndexType,
        components::Vector{Symbol};
        <keyword arguments>
    )::Nothing

Plot a mass profile.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `components::Vector{Symbol}`: Target components. It can only be one of the elements of [`COMPONENTS`](@ref). All the components will be plotted together.
  - `cumulative::Bool=false`: If the profile will be accumulated or not.
  - `density::Bool=false`: If the profile will be of the density of `components`.
  - `ylog::Bool=false`: If the y axis is will have a ``\\log_{10}`` scale.
  - `r25::Bool=false`: Set the x axis (radial distances) to units of R25 (radius at which the B-band surface brightness falls to 25 mag * arcsec^−2). The `radius` should be dimensionless accordingly.
  - `radius::Number=DISK_R[]`: Radius of the profile.
  - `n_bins::Int=100`: Number of bins.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daProfile`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `component_labels::Union{Vector{<:Union{AbstractString,Nothing}},Nothing}=nothing`: Labels for the different mass components. If set to `nothing`, automatic labels are used.
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function massProfile(
    simulation_paths::Vector{String},
    slice::IndexType,
    components::Vector{Symbol};
    cumulative::Bool=false,
    density::Bool=false,
    ylog::Bool=false,
    r25::Bool=false,
    radius::Number=DISK_R[],
    n_bins::Int=100,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    component_labels::Union{Vector{<:Union{AbstractString,Nothing}},Nothing}=nothing,
    title::Union{Symbol,<:AbstractString}="",
    theme::Attributes=Theme(),
)::Nothing

    if density
        quantity = :generic_area_density
    else
        quantity = :generic_mass
    end

    plot_params = getLabelArgs(quantity; log=ylog)
    base_request = mergeRequests(
        plot_params.request,
        ff_request,
        Dict(component => ["POS "] for component in [:gas, :stellar, :dark_matter, :black_hole]),
    )

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    grid = LinearGrid(zero(radius), radius, n_bins)

    n_sims = length(simulation_paths)

    if isnothing(component_labels)
        if density
            sim_labels = [
                QTY_REGISTRY[Symbol(component, :_area_density)].qty_label
                for component in components
            ]
        else
            sim_labels = [
                QTY_REGISTRY[Symbol(component, :_mass)].qty_label for component in components
            ]
        end
    else
        (
            length(component_labels) == length(components) ||
            throw(ArgumentError("massProfile: The number of labels ($(length(component_labels))) \
            and the number of components ($(length(components))) are not the same"))
        )
        sim_labels = component_labels
    end

    for (i, simulation_path) in pairs(simulation_paths)

        sim_name = basename(simulation_path)

        if isone(n_sims)
            if cumulative
                base_filename = "mass_profiles_cumulative"
            else
                base_filename = "mass_profiles"
            end
        else
            if cumulative
                base_filename = "$(sim_name)_mass_profiles_cumulative"
            else
                base_filename = "$(sim_name)_mass_profiles"
            end
        end

        plotSnapshot(
            fill(simulation_path, length(components)),
            request,
            [lines!];
            output_path,
            base_filename,
            slice,
            transform_box=true,
            translation,
            rotation,
            filter_function,
            da_functions=[daProfile],
            da_args=[(Symbol(component, :_mass), grid) for component in components],
            da_kwargs=[
                (;
                    y_log=plot_params.log_unit,
                    r25,
                    cumulative,
                    density,
                    filter_function=extra_filter,
                    ic_gen=ring(ic_gens, i),
                ),
            ],
            x_unit=r25 ? Unitful.NoUnits : u"kpc",
            y_unit=plot_params.unit,
            y_exp_factor=plot_params.exp_factor,
            xaxis_qty_label=r25 ? L"R \, / \, \text{R}_{25}" : L"R",
            yaxis_qty_label=plot_params.qty_label,
            yaxis_label=plot_params.label,
            theme=merge(
                theme,
                Theme(
                    size=(1200, 880),
                    figure_padding=(10, 15, 5, 15),
                    palette=(linestyle=[:solid],),
                    Axis=(aspect=nothing,),
                    Legend=(halign=:left, valign=:top, nbanks=1, margin=(15, 0, 0, 10)),
                ),
            ),
            sim_labels,
            title,
        )

    end

    return nothing

end

"""
    velocityProfile(
        simulation_paths::Vector{String},
        slice::IndexType,
        velocity::Symbol;
        <keyword arguments>
    )::Nothing

Plot a velocity profile.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `velocity::Symbol`: Target velocity component. The options are:

      + `:stellar_radial_velocity`     -> Component of the stellar velocity in the radial direction (``v_r``).
      + `:stellar_tangential_velocity` -> Component of the stellar velocity in the tangential direction (``v_\\theta``).
      + `:stellar_zstar_velocity`      -> Component of the stellar velocity in the z direction , computed as ``v_z \\, \\mathrm{sign}(z)``.
  - `radius::Number=DISK_R[]`: Radius of the profile.
  - `n_bins::Int=40`: Number of bins.
  - `r25::Bool=false`: Set the x axis (radial distances) to units of R25 (radius at which the B-band surface brightness falls to 25 mag * arcsec^−2). The `radius` should be dimensionless accordingly.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daProfile`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function velocityProfile(
    simulation_paths::Vector{String},
    slice::IndexType,
    velocity::Symbol;
    radius::Number=DISK_R[],
    n_bins::Int=40,
    r25::Bool=false,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    title::Union{Symbol,<:AbstractString}="",
    theme::Attributes=Theme(),
)::Nothing

    plot_params = QTY_REGISTRY[velocity]
    base_request = mergeRequests(plot_params.request, ff_request)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    grid = LinearGrid(zero(radius), radius, n_bins)

    if isone(length(simulation_paths))
        base_filename = "$(basename(simulation_paths[1]))_$(velocity)_profile"
    else
        base_filename = "$(velocity)_profile"
    end

    plotSnapshot(
        simulation_paths,
        request,
        [lines!];
        output_path,
        base_filename,
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[daProfile],
        da_args=[(velocity, grid)],
        da_kwargs=[(; r25, total=false, filter_function=extra_filter)],
        x_unit=r25 ? Unitful.NoUnits : u"kpc",
        y_unit=plot_params.unit,
        y_exp_factor=plot_params.exp_factor,
        xaxis_qty_label=r25 ? L"R \, / \, \text{R}_{25}" : L"R",
        yaxis_qty_label=plot_params.qty_label,
        theme=merge(
            theme,
            Theme(
                size=(1200, 880),
                figure_padding=(10, 15, 5, 15),
                palette=(linestyle=[:solid],),
                Axis=(aspect=nothing,),
                Legend=(halign=:left, valign=:top, nbanks=1, margin=(15, 0, 0, 10)),
            ),
        ),
        sim_labels,
        title,
    )

    return nothing

end

"""
    compareFeldmann2020(
        simulation_paths::Vector{String},
        x_component::Symbol,
        y_component::Symbol;
        <keyword arguments>
    )::Nothing

Plot a time series plus the corresponding experimental results from Feldmann (2020).

!!! note

    For our model, the molecular component includes the molecular and stellar fractions.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `x_component::Symbol`: Component for the x axis. The options are:

      + `:stellar`   -> Stellar mass.
      + `:molecular` -> Molecular hydrogen (``\\mathrm{H_2}``) mass.
      + `:atomic`    -> Atomic hydrogen (``\\mathrm{HI}``) mass.
      + `:sfr`       -> Star formation rate of the last `AGE_RESOLUTION[]`.
  - `y_component::Symbol`: Component for the y axis. The options are:

      + `:stellar`   -> Stellar mass.
      + `:molecular` -> Molecular hydrogen (``\\mathrm{H_2}``) mass.
      + `:atomic`    -> Atomic hydrogen (``\\mathrm{HI}``) mass.
      + `:sfr`       -> Star formation rate of the last `AGE_RESOLUTION[]`.
  - `slice::IndexType=(:)`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `scatter::Bool=false`: If the data will be presented as a line plot with error bands (default), or a scatter plot.
  - `xlog::Bool=true`: If true, sets the x axis to ``\\log_{10}``(`x_quantity`).
  - `ylog::Bool=true`: If true, sets the y axis to ``\\log_{10}``(`y_quantity`).
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daEvolution`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).

# References

R. Feldmann (2020). *The link between star formation and gas in nearby galaxies*. Communications Physics **3(226)**. [doi:10.1038/s42005-020-00493-0](https://doi.org/10.1038/s42005-020-00493-0)
"""
function compareFeldmann2020(
    simulation_paths::Vector{String},
    x_component::Symbol,
    y_component::Symbol;
    slice::IndexType=(:),
    scatter::Bool=false,
    xlog::Bool=true,
    ylog::Bool=true,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    theme::Attributes=Theme(),
)::Nothing

    n_sims = length(simulation_paths)

    if x_component == :sfr

        x_quantities  = fill(:observational_sfr, n_sims)
        x_plot_params = getLabelArgs(:observational_sfr; log=xlog)
        x_label       = x_plot_params.label

    elseif x_component == :stellar

        x_quantities  = fill(:stellar_mass, n_sims)
        x_plot_params = getLabelArgs(:stellar_mass; log=xlog)
        x_label       = x_plot_params.label

    elseif x_component  == :molecular

        x_quantities = Vector{Symbol}(undef, n_sims)

        for (i, simulation_path) in enumerate(simulation_paths)
            if isSimSFM(simulation_path)
                x_quantities[i] = :ode_molecular_stellar_mass
            else
                x_quantities[i] = :br_molecular_mass
            end
        end

        x_plot_params = getLabelArgs(:generic_mass; log=xlog)
        x_label       = L"\log_{10} \, M_\mathrm{H2} \, [\mathrm{M_\odot}]"

    elseif x_component == :atomic

        x_quantities = Vector{Symbol}(undef, n_sims)

        for (i, simulation_path) in enumerate(simulation_paths)
            if isSimSFM(simulation_path)
                x_quantities[i] = :ode_atomic_mass
            else
                x_quantities[i] = :br_atomic_mass
            end
        end

        x_plot_params = getLabelArgs(:generic_mass; log=xlog)
        x_label       = L"\log_{10} \, M_\mathrm{HI} \, [\mathrm{M_\odot}]"

    else

        throw(ArgumentError("compareFeldmann2020!: `x_component` can only be :stellar, \
        :molecular, :atomic or :sfr, but I got :$(x_component)"))

    end

    if y_component == :sfr

        y_quantities  = fill(:observational_sfr, n_sims)
        y_plot_params = getLabelArgs(:observational_sfr; log=ylog)
        y_label       = y_plot_params.label

    elseif y_component == :stellar

        y_quantities  = fill(:stellar_mass, n_sims)
        y_plot_params = getLabelArgs(:stellar_mass)
        y_label       = y_plot_params.label

    elseif y_component  == :molecular

        y_quantities = Vector{Symbol}(undef, n_sims)

        for (i, simulation_path) in enumerate(simulation_paths)
            if isSimSFM(simulation_path)
                y_quantities[i] = :ode_molecular_stellar_mass
            else
                y_quantities[i] = :br_molecular_mass
            end
        end

        y_plot_params = getLabelArgs(:generic_mass; log=ylog)
        y_label       = L"\log_{10} \, M_\mathrm{H2} \, [\mathrm{M_\odot}]"

    elseif y_component == :atomic

        y_quantities = Vector{Symbol}(undef, n_sims)

        for (i, simulation_path) in enumerate(simulation_paths)
            if isSimSFM(simulation_path)
                y_quantities[i] = :ode_atomic_mass
            else
                y_quantities[i] = :br_atomic_mass
            end
        end

        y_plot_params = getLabelArgs(:generic_mass; log=ylog)
        y_label       = L"\log_{10} \, M_\mathrm{HI} \, [\mathrm{M_\odot}]"

    else

        throw(ArgumentError("compareFeldmann2020!: `y_component` can only be :stellar, \
        :molecular, :atomic or :sfr, but I got :$(y_component)"))

    end

    if isone(n_sims)
        filename = "$(basename(simulation_paths[1]))_$(x_component)_vs_$(y_component)_Feldmann2020"
    else
        filename = "$(x_component)_vs_$(y_component)_Feldmann2020"
    end

    plotTimeSeries(
        simulation_paths,
        [scatter!];
        output_path,
        filename,
        slice,
        da_functions=[daEvolution],
        da_args=[(x_qty, y_qty) for (x_qty, y_qty) in zip(x_quantities, y_quantities)],
        da_kwargs=[
            (;
                trans_mode,
                filter_mode,
                extra_filter,
                ff_request,
                ic_gen=ring(ic_gens, i),
                x_log=x_plot_params.log_unit,
                y_log=y_plot_params.log_unit,
            ) for i in eachindex(simulation_paths)
        ],
        post_processing=ppFeldmann2020!,
        pp_args=(x_component, y_component),
        pp_kwargs=(; scatter, xlog, ylog),
        x_unit=x_plot_params.unit,
        y_unit=y_plot_params.unit,
        xaxis_label=x_label,
        yaxis_label=y_label,
        theme=merge(
            theme,
            Theme(
                size=(1200, 880),
                figure_padding=(10, 15, 5, 15),
                Axis=(aspect=nothing,),
                Legend=(halign=:left, valign=:top, nbanks=1, margin=(10, 0, 0, 10)),
            ),
        ),
        sim_labels,
    )

    return nothing

end

"""
    massMetallicityRelation(
        simulation_paths::Vector{String},
        slice::IndexType;
        <keyword arguments>
    )::Nothing

Plot the resolved mass-metallicity relation. This method plots the M-Z relation at a fix moment in time.

!!! note

    Only stars younger than `age_limit` are considered.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `element::Symbol=:all`: Which metals to consider. The options are:

      + `:all` -> Total metallicity in solar units.
      + `:X`   -> Abundance of element ``\\mathrm{X}``, as ``12 + \\log_{10}(\\mathrm{X \\, / \\, H})``. The possibilities are the keys of [`ELEMENT_INDEX`](@ref).
  - `grid::CubicGrid=CubicGrid(BOX_L[], 400)`: Cubic grid. Size and resolution of the grid where the densities will be projected.
  - `age_limit::Unitful.Time=AGE_RESOLUTION[]`: Maximum age of the stars to consider.
  - `mass::Bool=true`: If the x axis will be the stellar mass density (default) or the SFR density.
  - `reduce_factor::Int=1`: Factor by which the resolution of the result will be reduced. This will be applied after the density projection, averaging the value of neighboring pixels. It has to divide the size of `grid` exactly.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daDensity2DProjection`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function massMetallicityRelation(
    simulation_paths::Vector{String},
    slice::IndexType;
    element::Symbol=:all,
    grid::CubicGrid=CubicGrid(BOX_L[], 400),
    age_limit::Unitful.Time=AGE_RESOLUTION[],
    mass::Bool=true,
    reduce_factor::Int=1,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    theme::Attributes=Theme(),
)::Nothing

    (
        element ∈ [:all, keys(ELEMENT_INDEX)...] ||
        throw(ArgumentError("massMetallicityRelation: `quantity` can only be :all or any \
        of the keys of `ELEMENT_INDEX` (see `./src/globals/globals.jl`), but I got :$(quantity)"))
    )

    temp_folder = joinpath(output_path, "_temp_jld2")

    ################################################################################################
    # Stellar mass density
    ################################################################################################

    base_request = mergeRequests(
        QTY_REGISTRY[:stellar_mass].request,
        Dict(:stellar => ["GAGE", "POS "]),
    )

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    plotSnapshot(
        simulation_paths,
        request,
        [heatmap!];
        output_path=temp_folder,
        base_filename="stellar_mass",
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[daDensity2DProjection],
        da_args=[(grid, :stellar, :particles)],
        da_kwargs=[
            (; reduce_factor, filter_function=dd->filterByStellarAge(dd)),
        ],
        x_unit=u"kpc",
        y_unit=u"kpc",
        save_figures=false,
        backup_results=true,
    )

    ################################################################################################
    # Gas metallicity
    ################################################################################################

    if element == :all
        metal_request = QTY_REGISTRY[:Z_gas_mass].request
    else
        metal_request = QTY_REGISTRY[Symbol(element, "_gas_abundance")].request
    end

    base_request = mergeRequests(metal_request, Dict(:gas => ["RHO ", "POS "]))

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    plotSnapshot(
        simulation_paths,
        request,
        [heatmap!];
        output_path=temp_folder,
        base_filename="gas_metallicity",
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[daMetallicity2DProjection],
        da_args=[(grid, :gas, :cells)],
        da_kwargs=[(; element, reduce_factor)],
        x_unit=u"kpc",
        y_unit=u"kpc",
        save_figures=false,
        backup_results=true,
    )

    ################################################################################################
    # Plotting
    ################################################################################################

    # Set the x label
    if mass
        x_plot_param = getLabelArgs(:stellar_area_density; log=true)
    else
        x_plot_param = getLabelArgs(:sfr_area_density; log=true)
    end

    # Set the y label
    if element == :all
        y_plot_param = getLabelArgs(:gas_metallicity; log=true)
    else
        y_plot_param = getLabelArgs(Symbol(element, "_gas_abundance"); log=false)
    end

    if !mass
        # Factor to go from stellar area density to SFR area density
        # log10(Σsfr) = log10(Σ*) - log10Δt
        log10Δt = log10(ustrip(u"yr", age_limit))
    end

    with_theme(merge(theme, DEFAULT_THEME, theme_latexfonts())) do

        for (sim_idx, simulation) in pairs(simulation_paths)

            # Make a dataframe for the simulation with the following columns:
            #  - DataFrame index         -> :row_id
            #  - Number in the file name -> :numbers
            #  - Scale factor            -> :scale_factors
            #  - Redshift                -> :redshifts
            #  - Physical time           -> :physical_times
            #  - Lookback time           -> :lookback_times
            #  - Snapshot path           -> :snapshot_paths
            #  - Group catalog path      -> :groupcat_paths
            simulation_table = DataFrame(makeSimulationTable(simulation)[slice, :])

            sim_name         = basename(simulation)
            snapshot_numbers = simulation_table[!, :numbers]

            path = mkpath(joinpath(output_path, sim_name))

            for snapshot_number in snapshot_numbers

                f = Figure()

                ax = CairoMakie.Axis(f[1, 1]; xlabel=x_plot_param.label, ylabel=y_plot_param.label)

                x_address = "$(SNAP_BASENAME[])_$(snapshot_number)/$(sim_name)"
                y_address = "$(SNAP_BASENAME[])_$(snapshot_number)/$(sim_name)"

                jldopen(joinpath(temp_folder, "stellar_mass.jld2"), "r") do x_file

                    jldopen(joinpath(temp_folder, "gas_metallicity.jld2"), "r") do y_file

                        # Read the JLD2 files
                        x_data = vec(x_file[x_address][3])
                        y_data = vec(y_file[y_address][3])

                        # Delete 0s and NaNs in the data vectors
                        x_idxs = map(x -> isnan(x) || iszero(x), x_data)
                        y_idxs = map(x -> isnan(x) || iszero(x), y_data)

                        deleteat!(x_data, x_idxs ∪ y_idxs)
                        deleteat!(y_data, x_idxs ∪ y_idxs)

                        if mass
                            x_axis = x_data
                        else
                            x_axis = x_data .- log10Δt
                        end

                        scatter!(ax, x_axis, y_data; markersize=6, color=WONG_RED)

                    end

                end

                Makie.save(joinpath(path, "$(snapshot_number).png"), f)

            end

        end

    end

    rm(temp_folder; recursive=true)

    return nothing

end

"""
    gasVelocityCubes(
        simulation_paths::Vector{String},
        slice::ReducedIndexType;
        <keyword arguments>
    )::Nothing

Create a HDF5 file with the position, gas mass, velocity, and velocity dispersion of each voxel in a rectangular 3D grid.

The metadata for each snapshot in the HDF5 file includes the physical time in Gyr, the scale factor, and the redshift of that snapshot.

By default, the grid is centered at coordinates (0, 0, 0), has 300x300x300 voxels, and has a side length of [`BOX_L`](@ref). There are as many rows as there are voxels (27000000 by default).

The quantities in the HDF5 file for each voxel are:

Column 01: x coordinate [`l_unit`]
Column 02: y coordinate [`l_unit`]
Column 03: z coordinate [`l_unit`]
Column 04: Ionized hydrogen mass [`m_unit`]
Column 05: Atomic hydrogen mass [`m_unit`]
Column 06: Molecular hydrogen + stars mass [`m_unit`]
Column 07: Metals mass [`m_unit`]
Column 08: Dust mass [`m_unit`]
Column 09: Gas velocity in the x direction [`v_unit`]
Column 10: Gas velocity in the y direction [`v_unit`]
Column 11: Gas velocity in the z direction [`v_unit`]
Column 12: Gas velocity dispersion in the x direction [`v_unit`]
Column 13: Gas velocity dispersion in the y direction [`v_unit`]
Column 14: Gas velocity dispersion in the z direction [`v_unit`]

For simulations with the gas represented by Voronoi cells (e.g. Arepo):

The mass is the mass of cold, atomic or ionized gas intersecting the voxel, so it only considers the cell that is closest to the center of the voxel. The velocity is given by the weighted mean of the velocities of the `n_neighbors` nearest cells. And the velocity dispersion, by the weighted standard deviation.

Notice that for Voronoi cells, the mass will be sample at a high sub-cell resolution (as long as voxel size < cell size), while the velocities are sample at a locally lower resolution (as long as `n_neighbors` > 1). The weights are given by the distance (in kpc) to each neighbor, using a Gaussian kernel.

For simulations with the gas represented by particles (e.g. SPH codes):

The mass is the accumulated mass of the particles within each voxel. The velocity is the mean of the velocities of those particles, and the velocity dispersion is the corresponding standard deviation.

If there are no particles, the mass is 0, and the velocity and velocity dispersion are set to NaN. If there is only one particle, the mass and velocity are the ones from that particle, and the velocity dispersion is set to NaN.

By default (`trans_mode` = :all_box and `filter_mode` = :all) we use the following reference system:

  - The origin is the global center of mass of the simulation.
  - The x, y, and z axis form a right-handed cartesian reference system (x × y = z), where the z axis has the orientation of the global angular momentum, and the x and y axis are roughly in the direction of the global principal axis.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be written to the same file.
  - `slice::ReducedIndexType`: Slice of the simulations, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13) or an `StepRange` (e.g. 5:2:13). Starts at 1 and out of bounds indices are ignored.
  - `gas_type::Symbol=:cells`: If the gas density will be calculated assuming the gas is in `:particles` or in Voronoi `:cells`.
  - `n_neighbors::Int=32`: Number of neighbors for the mean and standard deviation of the velocity. Setting this value to 1 maximizes the resolution for the velocity, and sets the standard deviation (columns 8, 9, and 10) to NaN. This is only relevant for simulations where gas is represented by Voronoi cells (`type` = :cells).
  - `grid::CubicGrid=CubicGrid(BOX_L[], 300)`: Cubic grid.
  - `row_major_order::Bool=true`: Store the results in row-major order (as used in C and Python) instead of column-major order (used in Julia, Fortran, and MATLAB). See [Row- and column-major order](https://en.wikipedia.org/wiki/Row-_and_column-major_order).
  - `m_unit::Unitful.Units=u"Msun"`: Mass unit
  - `l_unit::Unitful.Units=u"kpc"`: Length unit.
  - `v_unit::Unitful.Units=u"km * s^-1"`: Velocity unit.
  - `output_file::String="./gas_velocity_cube.hdf5"`: Path to the output file.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `show_progress::Bool=true`: If a progress bar will be shown.
"""
function gasVelocityCubes(
    simulation_paths::Vector{String},
    slice::ReducedIndexType;
    gas_type::Symbol=:cells,
    n_neighbors::Int=32,
    grid::CubicGrid=CubicGrid(BOX_L[], 300),
    row_major_order::Bool=true,
    m_unit::Unitful.Units=u"Msun",
    l_unit::Unitful.Units=u"kpc",
    v_unit::Unitful.Units=u"km * s^-1",
    output_file::String="./gas_velocity_cube.hdf5",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    show_progress::Bool=true,
)::Nothing

    folder = dirname(output_file)

    # Create the output folder
    mkpath(folder)

    # Create the output HDF5 file
    hdf5_file = h5open(output_file, "w")

    # Set the number of columns and rows
    n_rows = grid.n_voxels
    n_cols = 14

    base_request = mergeRequests(
        QTY_REGISTRY[:generic_mass].request,
        Dict(:gas => ["POS ", "VEL "]),
    )

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    # For gas cells, reshape the grid to conform to the way `knn` expect the matrix to be structured
    physical_grid = gridToJuliaMatrix(grid, l_unit)

    for (i, simulation_path) in pairs(simulation_paths)

        simulation_name = basename(simulation_path)

        prog_bar = Progress(
            length(slice),
            dt=0.5,
            desc="Writing the velocity cube for simulation $(simulation_name)... ",
            color=:blue,
            barglyphs=BarGlyphs("|#  |"),
            enabled=show_progress,
        )

        # Create an HDF5 group for each simulation
        hdf5_group = create_group(hdf5_file, simulation_name)

        for snap_n in slice

            data_dict = makeDataDict(simulation_path, snap_n, request)

            snapshot_number = lpad(string(data_dict[:snap_data].global_index), 3, "0")

            # Translate the data
            translateData!(data_dict, translation...)

            # Rotate the data
            rotateData!(data_dict, rotation...)

            # Filter the data
            filterData!(data_dict; filter_function)

            # Load the gas quantities
            gd = data_dict[:gas]

            # Load the cell/particle positions
            positions = gd["POS "]

            # Load the cell/particle velocities
            velocities = ustrip.(v_unit, gd["VEL "])

            # Compute the mass of cold, atomic, and ionized gas in each cell
            if isSimSFM(simulation_path)

                ic_gen = ring(ic_gens, i)

                ion_masses  = scatterQty(data_dict, :ode_ionized_mass; ic_gen)
                ato_masses  = scatterQty(data_dict, :ode_atomic_mass; ic_gen)
                mol_masses  = scatterQty(data_dict, :ode_molecular_stellar_mass; ic_gen)
                Z_masses    = scatterQty(data_dict, :ode_metals_mass; ic_gen)
                dust_masses = scatterQty(data_dict, :ode_dust_mass; ic_gen)

            else

                ion_masses  = scatterQty(data_dict, :ionized_mass)
                ato_masses  = scatterQty(data_dict, :br_atomic_mass)
                mol_masses  = scatterQty(data_dict, :br_molecular_mass)
                Z_masses    = scatterQty(data_dict, :Z_gas_mass)
                dust_masses = scatterQty(data_dict, :dust_gas_mass)

            end

            if any(isempty, [mol_masses, ato_masses, ion_masses, Z_masses, dust_masses, velocities, positions])
                throw(ArgumentError("gasVelocityCubes: Some data is missing (there appears to be \
                no gas in the snapshot), so I cannot construct the velocity cube"))
            end

            # Alocate memory for:
            # Column 01: x coordinate [l_unit]
            # Column 02: y coordinate [l_unit]
            # Column 03: z coordinate [l_unit]
            # Column 04: Ionized hydrogen mass [m_unit]
            # Column 05: Atomic hydrogen mass [m_unit]
            # Column 06: Molecular hydrogen + stars mass [m_unit]
            # Column 07: Metals mass [m_unit]
            # Column 08: Dust mass [m_unit]
            # Column 09: Gas velocity in the x direction [v_unit]
            # Column 10: Gas velocity in the y direction [v_unit]
            # Column 11: Gas velocity in the z direction [v_unit]
            # Column 12: Gas velocity dispersion in the x direction [v_unit]
            # Column 13: Gas velocity dispersion in the y direction [v_unit]
            # Column 14: Gas velocity dispersion in the z direction [v_unit]
            data_matrix = Matrix{Float64}(undef, n_rows, n_cols)

            if gas_type == :cells

                # Compute the volume of each cell
                cell_volumes = gd["MASS"] ./ gd["RHO "]

                # Compute the gas densities
                ion_densities  = ustrip.(m_unit * l_unit^-3, ion_masses ./ cell_volumes)
                ato_densities  = ustrip.(m_unit * l_unit^-3, ato_masses ./ cell_volumes)
                mol_densities  = ustrip.(m_unit * l_unit^-3, mol_masses ./ cell_volumes)
                Z_densities    = ustrip.(m_unit * l_unit^-3, Z_masses ./ cell_volumes)
                dust_densities = ustrip.(m_unit * l_unit^-3, dust_masses ./ cell_volumes)

                # Load the volume of the voxels
                voxel_volume = ustrip(l_unit^3, grid.bin_size_3D)

                # Compute the tree for a nearest neighbor search
                kdtree = KDTree(ustrip.(l_unit, positions))

                # Find the `n_neighbors` nearest cells to each voxel
                idxs, dists = knn(kdtree, physical_grid, n_neighbors, true)

                Threads.@threads for i in LinearIndices(grid.n_bins)

                    # Physical coordinates of the voxel [l_unit]
                    data_matrix[i, 1] = physical_grid[1, i]
                    data_matrix[i, 2] = physical_grid[2, i]
                    data_matrix[i, 3] = physical_grid[3, i]

                    # Ionized hydrogen mass [m_unit]
                    data_matrix[i, 4] = ion_densities[idxs[i][1]] * voxel_volume
                    # Atomic hydrogen mass [m_unit]
                    data_matrix[i, 5] = ato_densities[idxs[i][1]] * voxel_volume
                    # Molecular hydrogen + stars mass [m_unit]
                    data_matrix[i, 6] = mol_densities[idxs[i][1]] * voxel_volume
                    # Metals mass [m_unit]
                    data_matrix[i, 7] = Z_densities[idxs[i][1]] * voxel_volume
                    # Dust mass [m_unit]
                    data_matrix[i, 8] = dust_densities[idxs[i][1]] * voxel_volume

                    if isone(n_neighbors)

                        # Neighbor velocity in the x direction [v_unit]
                        data_matrix[i, 9]  = velocities[1, idxs[i]]
                        # Neighbor velocity in the y direction [v_unit]
                        data_matrix[i, 10] = velocities[2, idxs[i]]
                        # Neighbor velocity in the z direction [v_unit]
                        data_matrix[i, 11] = velocities[3, idxs[i]]

                        # For the case of only one neighbor, set the standard deviations to NaN
                        data_matrix[i, 12] = NaN
                        data_matrix[i, 13] = NaN
                        data_matrix[i, 14] = NaN

                    else

                        # Compute the analytic weights using a Gaussian kernel
                        neighbor_weights = aweights(evaluateNormal(dists[i]))

                        # Neighbor velocities in the x direction [v_unit]
                        vxs = velocities[1, idxs[i]]
                        # Neighbor velocities in the y direction [v_unit]
                        vys = velocities[2, idxs[i]]
                        # Neighbor velocities in the z direction [v_unit]
                        vzs = velocities[3, idxs[i]]

                        # Mean and standard deviation of the neighbor velocities in the x direction [v_unit]
                        data_matrix[i, 9], data_matrix[i, 12]  = mean_and_std(vxs, neighbor_weights)
                        # Mean and standard deviation of the neighbor velocities in the y direction [v_unit]
                        data_matrix[i, 10], data_matrix[i, 13] = mean_and_std(vys, neighbor_weights)
                        # Mean and standard deviation of the neighbor velocities in the z direction [v_unit]
                        data_matrix[i, 11], data_matrix[i, 14] = mean_and_std(vzs, neighbor_weights)

                    end

                end

            elseif gas_type == :particles

                # Find which particles are within each voxel
                idxs = listHistogram3D(positions, grid)

                Threads.@threads for i in LinearIndices(grid.n_bins)

                    # Physical coordinates of the voxel [l_unit]
                    data_matrix[i, 1] = physical_grid[1, i]
                    data_matrix[i, 2] = physical_grid[2, i]
                    data_matrix[i, 3] = physical_grid[3, i]

                    # Ionized hydrogen mass [m_unit]
                    data_matrix[i, 4] = ustrip(m_unit, sum(ion_masses[idxs[i]]; init=0.0*m_unit))
                    # Atomic hydrogen mass [m_unit]
                    data_matrix[i, 5] = ustrip(m_unit, sum(ato_masses[idxs[i]]; init=0.0*m_unit))
                    # Molecular hydrogen + stars mass [m_unit]
                    data_matrix[i, 6] = ustrip(m_unit, sum(mol_masses[idxs[i]]; init=0.0*m_unit))
                    # Metals mass [m_unit]
                    data_matrix[i, 7] = ustrip(m_unit, sum(Z_masses[idxs[i]]; init=0.0*m_unit))
                    # Dust mass [m_unit]
                    data_matrix[i, 8] = ustrip(m_unit, sum(dust_masses[idxs[i]]; init=0.0*m_unit))

                    if isempty(idxs[i])

                        # If the voxel has no particles set the velocity to NaN
                        data_matrix[i, 9]  = NaN
                        data_matrix[i, 10] = NaN
                        data_matrix[i, 11] = NaN

                        # If the voxel has no particles set the velocity dispersion to NaN
                        data_matrix[i, 12] = NaN
                        data_matrix[i, 13] = NaN
                        data_matrix[i, 14] = NaN

                    elseif isone(length(idxs[i]))

                        # Velocity in the x direction [v_unit]
                        data_matrix[i, 9]  = velocities[1, idxs[i][1]]
                        # Velocity in the y direction [v_unit]
                        data_matrix[i, 10] = velocities[2, idxs[i][1]]
                        # Velocity in the z direction [v_unit]
                        data_matrix[i, 11] = velocities[3, idxs[i][1]]

                        # If the voxel has a single particle set the velocity dispersion to NaN
                        data_matrix[i, 12] = NaN
                        data_matrix[i, 13] = NaN
                        data_matrix[i, 14] = NaN

                    else

                        # Velocities in the x direction of the particles within the voxel [v_unit]
                        vxs = velocities[1, idxs[i]]
                        # Velocities in the y direction of the particles within the voxel [v_unit]
                        vys = velocities[2, idxs[i]]
                        # Velocities in the z direction of the particles within the voxel [v_unit]
                        vzs = velocities[3, idxs[i]]

                        # Mean and standard deviation of the velocities in the x direction [v_unit]
                        data_matrix[i, 9], data_matrix[i, 12]  = mean_and_std(vxs)
                        # Mean and standard deviation of the velocities in the y direction [v_unit]
                        data_matrix[i, 10], data_matrix[i, 13] = mean_and_std(vys)
                        # Mean and standard deviation of the velocities in the z direction [v_unit]
                        data_matrix[i, 11], data_matrix[i, 14] = mean_and_std(vzs)

                    end

                end

            else

                throw(ArgumentError("gasVelocityCubes: The argument `gas_type` must be :cells or \
                :particles, but I got :$(gas_type)"))

            end

            if row_major_order
                # Go from column-major order (used in Julia, MATLAB, and Fortran) to
                # row-major order (used in Python and C), for interoperability
                hdf5_group["$(SNAP_BASENAME[])_$(snapshot_number)", shuffle=(), deflate=5] = permutedims(
                    data_matrix,
                    reverse(1:ndims(data_matrix)),
                )
            else
                # Stay in column-major order
                hdf5_group["$(SNAP_BASENAME[])_$(snapshot_number)", shuffle=(), deflate=5] = data_matrix
            end

            # Read the time, scale factor, and redshift
            pt = ustrip.(u"Gyr", data_dict[:snap_data].physical_time)
            sf = data_dict[:snap_data].scale_factor
            rs = data_dict[:snap_data].redshift

            ########################################################################################
            # Write the metadata
            ########################################################################################

            attributes = attrs(hdf5_group["$(SNAP_BASENAME[])_$(snapshot_number)"])

            # Write the time metadata
            attributes["Time [Gyr]"]   = pt
            attributes["Scale factor"] = sf
            attributes["Redshift"]     = rs

            # Write the unit metadata
            attributes["Mass unit"]     = string(m_unit)
            attributes["Length unit"]   = string(l_unit)
            attributes["Velocity unit"] = string(v_unit)

            # Write the grid metadata
            attributes["Grid size [length unit]"] = ustrip.(l_unit, grid.size)
            attributes["Grid size [# voxels]"]    = collect(grid.n_bins)

            # Write the column names
            attributes["Columns"] = [
                "x",     # Column 01: x coordinate [l_unit]
                "y",     # Column 02: y coordinate [l_unit]
                "z",     # Column 03: z coordinate [l_unit]
                "MHII",  # Column 04: Ionized hydrogen mass [m_unit]
                "MHI",   # Column 05: Atomic hydrogen mass [m_unit]
                "MH2",   # Column 06: Molecular hydrogen + stars mass [m_unit]
                "MZ",    # Column 07: Metals mass [m_unit]
                "Mdust", # Column 08: Dust mass [m_unit]
                "Vx",    # Column 09: Gas velocity in the x direction [v_unit]
                "Vy",    # Column 10: Gas velocity in the y direction [v_unit]
                "Vz",    # Column 11: Gas velocity in the z direction [v_unit]
                "Sx",    # Column 12: Gas velocity dispersion in the x direction [v_unit]
                "Sy",    # Column 13: Gas velocity dispersion in the y direction [v_unit]
                "Sz",    # Column 14: Gas velocity dispersion in the z direction [v_unit]
            ]

            next!(prog_bar)

        end

    end

    close(hdf5_file)

    return nothing

end

"""
    stellarVelocityCubes(
        simulation_paths::Vector{String},
        slice::ReducedIndexType;
        <keyword arguments>
    )::Nothing

Create a HDF5 file with the position, stellar mass, velocity, and velocity dispersion of each voxel in a rectangular 3D grid.

The metadata for each snapshot in the HDF5 file includes the physical time in Gyr, the scale factor, and the redshift of that snapshot.

By default, the grid is centered at coordinates (0, 0, 0), has 100x100x100 voxels, and has a side length of [`BOX_L`](@ref). There are as many rows as there are voxels (1000000 by default).

The quantities in the HDF5 file for each voxel are:

Column 01: x coordinate [`l_unit`]
Column 02: y coordinate [`l_unit`]
Column 03: z coordinate [`l_unit`]
Column 04: Stellar mass [`m_unit`]
Column 05: Stellar velocity in the x direction [`v_unit`]
Column 06: Stellar velocity in the y direction [`v_unit`]
Column 07: Stellar velocity in the z direction [`v_unit`]
Column 08: Stellar velocity dispersion in the x direction [`v_unit`]
Column 09: Stellar velocity dispersion in the y direction [`v_unit`]
Column 10: Stellar velocity dispersion in the z direction [`v_unit`]

The mass is the accumulated mass of the particles within each voxel. The velocity is the mean of the velocities of those particles, and the velocity dispersion is the corresponding standard deviation.

If there are no particles, the mass is 0, and the velocity and velocity dispersion are set to NaN. If there is only one particle, the mass and velocity are the ones from that particle, and the velocity dispersion is set to NaN.

By default (`trans_mode` = :all_box and `filter_mode` = :all) we use the following reference system:

  - The origin is the global center of mass of the simulation.
  - The x, y, and z axis form a right-handed cartesian reference system (x × y = z), where the z axis has the orientation of the global angular momentum, and the x and y axis are roughly in the direction of the global principal axis.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be written to the same file.
  - `slice::ReducedIndexType`: Slice of the simulations, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13) or an `StepRange` (e.g. 5:2:13). Starts at 1 and out of bounds indices are ignored.
  - `grid::CubicGrid=CubicGrid(BOX_L[], 300)`: Cubic grid.
  - `row_major_order::Bool=true`: Store the results in row-major order (as used in C and Python) instead of column-major order (used in Julia, Fortran, and MATLAB). See [Row- and column-major order](https://en.wikipedia.org/wiki/Row-_and_column-major_order).
  - `m_unit::Unitful.Units=u"Msun"`: Mass unit
  - `l_unit::Unitful.Units=u"kpc"`: Length unit.
  - `v_unit::Unitful.Units=u"km * s^-1"`: Velocity unit.
  - `output_file::String="./stellar_velocity_cube.hdf5"`: Path to the output file.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `show_progress::Bool=true`: If a progress bar will be shown.
"""
function stellarVelocityCubes(
    simulation_paths::Vector{String},
    slice::ReducedIndexType;
    grid::CubicGrid=CubicGrid(BOX_L[], 300),
    row_major_order::Bool=true,
    m_unit::Unitful.Units=u"Msun",
    l_unit::Unitful.Units=u"kpc",
    v_unit::Unitful.Units=u"km * s^-1",
    output_file::String="./stellar_velocity_cube.hdf5",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    show_progress::Bool=true,
)::Nothing

    folder = dirname(output_file)

    # Create the output folder
    mkpath(folder)

    # Create the output HDF5 file
    hdf5_file = h5open(output_file, "w")

    # Set the number of columns and rows
    n_rows = grid.n_voxels
    n_cols = 10

    base_request = Dict(:stellar => ["MASS", "POS ", "VEL "])

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    physical_grid = gridToJuliaMatrix(grid, l_unit)

    for simulation_path in simulation_paths

        simulation_name = basename(simulation_path)

        prog_bar = Progress(
            length(slice),
            dt=0.5,
            desc="Writing the velocity cube for simulation $(simulation_name)... ",
            color=:blue,
            barglyphs=BarGlyphs("|#  |"),
            enabled=show_progress,
        )

        # Create an HDF5 group for each simulation
        hdf5_group = create_group(hdf5_file, simulation_name)

        for snap_n in slice

            data_dict = makeDataDict(simulation_path, snap_n, request)

            snapshot_number = lpad(string(data_dict[:snap_data].global_index), 3, "0")

            # Translate the data
            translateData!(data_dict, translation...)

            # Rotate the data
            rotateData!(data_dict, rotation...)

            # Filter the data
            filterData!(data_dict; filter_function)

            # Load the particle positions
            positions = data_dict[:stellar]["POS "]

            # Load the stellar velocities
            velocities = ustrip.(v_unit, data_dict[:stellar]["VEL "])

            # Compute the stellar mass in each cell
            masses = scatterQty(data_dict, :stellar_mass)

            if any(isempty, [masses, velocities, positions])
                throw(ArgumentError("stellarVelocityCubes: Some data is missing (there appears to \
                be no stars in the snapshot), so I cannot construct the velocity cube"))
            end

            # Alocate memory for:
            # Column 01: x coordinate [l_unit]
            # Column 02: y coordinate [l_unit]
            # Column 03: z coordinate [l_unit]
            # Column 04: Stellar mass [m_unit]
            # Column 05: Stellar velocity in the x direction [v_unit]
            # Column 06: Stellar velocity in the y direction [v_unit]
            # Column 07: Stellar velocity in the z direction [v_unit]
            # Column 08: Stellar velocity dispersion in the x direction [v_unit]
            # Column 09: Stellar velocity dispersion in the y direction [v_unit]
            # Column 10: Stellar velocity dispersion in the z direction [v_unit]
            data_matrix = Matrix{Float64}(undef, n_rows, n_cols)

            # Find which particles are within each voxel
            idxs = listHistogram3D(positions, grid)

            Threads.@threads for i in LinearIndices(grid.n_bins)

                # Physical coordinates of the voxel [l_unit]
                data_matrix[i, 1] = physical_grid[1, i]
                data_matrix[i, 2] = physical_grid[1, i]
                data_matrix[i, 3] = physical_grid[1, i]

                # Stellar mass [m_unit]
                data_matrix[i, 4] = ustrip(m_unit, sum(masses[idxs[i]]; init=0.0*m_unit))

                if isempty(idxs[i])

                    # If the voxel has no particles set the velocity to NaN
                    data_matrix[i, 5] = NaN
                    data_matrix[i, 6] = NaN
                    data_matrix[i, 7] = NaN

                    # If the voxel has no particles set the velocity dispersion to NaN
                    data_matrix[i, 8]  = NaN
                    data_matrix[i, 9]  = NaN
                    data_matrix[i, 10] = NaN

                elseif isone(length(idxs[i]))

                    # Velocity in the x direction [v_unit]
                    data_matrix[i, 5] = velocities[1, idxs[i][1]]
                    # Velocity in the y direction [v_unit]
                    data_matrix[i, 6] = velocities[2, idxs[i][1]]
                    # Velocity in the z direction [v_unit]
                    data_matrix[i, 7] = velocities[3, idxs[i][1]]

                    # If the voxel has a single particle set the velocity dispersion to NaN
                    data_matrix[i, 8]  = NaN
                    data_matrix[i, 9]  = NaN
                    data_matrix[i, 10] = NaN

                else

                    # Velocities in the x direction of the particles within the voxel [v_unit]
                    vxs = velocities[1, idxs[i]]
                    # Velocities in the y direction of the particles within the voxel [v_unit]
                    vys = velocities[2, idxs[i]]
                    # Velocities in the z direction of the particles within the voxel [v_unit]
                    vzs = velocities[3, idxs[i]]

                    # Mean and standard deviation of the velocities in the x direction [v_unit]
                    data_matrix[i, 5], data_matrix[i, 8] = mean_and_std(vxs)
                    # Mean and standard deviation of the velocities in the y direction [v_unit]
                    data_matrix[i, 6], data_matrix[i, 9] = mean_and_std(vys)
                    # Mean and standard deviation of the velocities in the z direction [v_unit]
                    data_matrix[i, 7], data_matrix[i, 10] = mean_and_std(vzs)

                end

            end

            if row_major_order
                # Go from column-major order (used in Julia, MATLAB, and Fortran) to
                # row-major order (used in Python and C), for interoperability
                hdf5_group["$(SNAP_BASENAME[])_$(snapshot_number)", shuffle=(), deflate=5] = permutedims(
                    data_matrix,
                    reverse(1:ndims(data_matrix)),
                )
            else
                # Stay in column-major order
                hdf5_group["$(SNAP_BASENAME[])_$(snapshot_number)", shuffle=(), deflate=5] = data_matrix
            end

            ########################################################################################
            # Write the metadata
            ########################################################################################

            attributes = attrs(hdf5_group["$(SNAP_BASENAME[])_$(snapshot_number)"])

            # Read the time, scale factor, and redshift
            pt = ustrip.(u"Gyr", data_dict[:snap_data].physical_time)
            sf = data_dict[:snap_data].scale_factor
            rs = data_dict[:snap_data].redshift

            # Write the time metadata
            attributes["Time [Gyr]"]   = pt
            attributes["Scale factor"] = sf
            attributes["Redshift"]     = rs

            # Write the unit metadata
            attributes["Mass unit"]     = string(m_unit)
            attributes["Length unit"]   = string(l_unit)
            attributes["Velocity unit"] = string(v_unit)

            # Write the grid metadata
            attributes["Grid size [length unit]"] = ustrip.(l_unit, grid.size)
            attributes["Grid size [# voxels]"]    = collect(grid.n_bins)

            # Write the column names
            attributes["Columns"] = [
                "x",  # Column 01: x coordinate [l_unit]
                "y",  # Column 02: y coordinate [l_unit]
                "z",  # Column 03: z coordinate [l_unit]
                "M*", # Column 04: Stellar mass [m_unit]
                "Vx", # Column 05: Stellar velocity in the x direction [v_unit]
                "Vy", # Column 06: Stellar velocity in the y direction [v_unit]
                "Vz", # Column 07: Stellar velocity in the z direction [v_unit]
                "Sx", # Column 08: Stellar velocity dispersion in the x direction [v_unit]
                "Sy", # Column 09: Stellar velocity dispersion in the y direction [v_unit]
                "Sz", # Column 10: Stellar velocity dispersion in the z direction [v_unit]
            ]

            next!(prog_bar)

        end

    end

    close(hdf5_file)

    return nothing

end

"""
    virialAccretionEvolution(
        simulation_paths::Vector{String};
        <keyword arguments>
    )::Nothing

Plot a time series of the integrated mass flux into a sphere with the virial radius.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slice::IndexType=(:)`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `flux_direction::Symbol=:net`: What flux direction will be plotted. The options are:

      + `:net`     -> Net accreted mass.
      + `:inflow`  -> Inflow mass only.
      + `:outflow` -> Outflow mass only.
  - `halo_idx::Int=1`: Index of the target halo (FoF group). Starts at 1.
  - `component::Symbol=:all`: Component to compute the accreted mass for. The options are:

      + `:dark_matter` -> Dark matter.
      + `:black_hole`  -> Black holes.
      + `:gas`         -> Gas.
      + `:stellar`     -> Stars.
      + `:all`         -> All the matter.
  - `trace::Symbol=:automatic`: How to trace the mass. The option are:

      + `:automatic` -> Automatically decide whether to use tracers or not. It will use tracers for the :gas component, and the particles for every other component.
      + `:tracers`   -> Use tracers to compute the mass flux.
      + `:particles` -> Use the particles/cells directly to compute the mass flux.
  - `ylog::Bool=false`: If true, sets the y axis to the ``\\log_{10}`` of the mass flux.
  - `smooth::Int=0`: The time series will be smoothed out using `smooth` bins. Set it to 0 if you want no smoothing.
  - `output_path::String="."`: Path to the output folder.
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=nothing`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function virialAccretionEvolution(
    simulation_paths::Vector{String};
    slice::IndexType=(:),
    flux_direction::Symbol=:net,
    halo_idx::Int=1,
    component::Symbol=:all,
    trace::Symbol=:automatic,
    ylog::Bool=false,
    smooth::Int=0,
    output_path::String=".",
    sim_labels::Union{Vector{<:AbstractString},Nothing}=nothing,
    theme::Attributes=Theme(),
)::Nothing

    x_plot_params = QTY_REGISTRY[:physical_time]
    y_plot_params = getLabelArgs(:mass_accretion; log=ylog)

    if component == :stellar

        c_label = "\\star, \\,\\,"

    elseif component == :dark_matter

        c_label = "\\text{DM, }"

    elseif component == :black_hole

        c_label = "\\text{BH, }"

    elseif component == :gas

        c_label = "\\text{gas, }"

    elseif component == :all

        c_label = ""

    else

        throw(ArgumentError("virialAccretionEvolution: `component` can only be :gas, :stellar, \
        :dark_matter, :black_hole or :all, but I got :$(component)"))

    end

    if flux_direction == :net

        yaxis_qty_label = L"\dot{M}_{%$(c_label)\text{net}}^\text{R200}"

    elseif flux_direction == :inflow

        yaxis_qty_label = L"\dot{M}_{%$(c_label)\text{inflow}}^\text{R200}"

    elseif flux_direction == :outflow

        yaxis_qty_label = L"\dot{M}_{%$(c_label)\text{outflow}}^\text{R200}"

    else

        throw(ArgumentError("virialAccretionEvolution: `flux_direction` can only be :net, \
        :inflow or :outflow, but I got :$(flux_direction)"))

    end

    if ylog
        post_processing = getNothing
        pp_args         = ()
        pp_kwargs       = (;)
    else
        post_processing = ppHorizontalFlags!
        pp_args         = ([0.0],)
        pp_kwargs       = (; colors=[:gray65], line_styles=[:solid])
    end

    if trace ∈ [:tracers, :particles]
        filename="$(component)_$(flux_direction)_virial_accretion_with_$(trace)"
    else
        filename="$(component)_$(flux_direction)_virial_accretion"
    end

    plotTimeSeries(
        simulation_paths,
        [lines!];
        output_path,
        filename,
        slice,
        da_functions=[daVirialAccretion],
        da_args=[(component,)],
        da_kwargs=[(; flux_direction, halo_idx, trace, y_log=y_plot_params.log_unit, smooth)],
        post_processing,
        pp_args,
        pp_kwargs,
        x_unit=x_plot_params.unit,
        y_unit=y_plot_params.unit,
        x_exp_factor=x_plot_params.exp_factor,
        y_exp_factor=y_plot_params.exp_factor,
        xaxis_qty_label=x_plot_params.qty_label,
        yaxis_qty_label,
        yaxis_label=y_plot_params.label,
        theme=merge(
            theme,
            Theme(
                size=(1200, 880),
                figure_padding=(10, 15, 5, 15),
                palette=(linestyle=[:solid],),
                Axis=(aspect=nothing, xticks=0:14),
            ),
        ),
        sim_labels,
    )

    return nothing

end

"""
    diskAccretionEvolution(
        simulation_paths::Vector{String};
        <keyword arguments>
    )::Nothing

Plot a time series of the integrated mass flux into a given disk.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slice::IndexType=(:)`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `flux_direction::Symbol=:net`: What flux direction will be plotted. The options are:

      + `:net`     -> Net accreted mass.
      + `:inflow`  -> Inflow mass only.
      + `:outflow` -> Outflow mass only.
  - `max_r::Unitful.Length=DISK_R[]`: Radius of the disk.
  - `max_z::Unitful.Length=5.0u"kpc"`: Half height of the disk.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles. For options see [`selectTransformation`](@ref).
  - `component::Symbol=:all`: Component to compute the accreted mass for. The options are:

      + `:dark_matter` -> Dark matter.
      + `:black_hole`  -> Black holes.
      + `:gas`         -> Gas.
      + `:stellar`     -> Stars.
      + `:all`         -> All the matter.
  - `trace::Symbol=:automatic`: How to trace the mass. The option are:

      + `:automatic` -> Automatically decide whether to use tracers or not. It will use tracers for the :gas component, and the particles for every other component.
      + `:tracers`   -> Use tracers to compute the mass flux.
      + `:particles` -> Use the particles/cells directly to compute the mass flux.
  - `ylog::Bool=false`: If true, sets the y axis to the ``\\log_{10}`` of the mass flux.
  - `smooth::Int=0`: The time series will be smoothed out using `smooth` bins. Set it to 0 if you want no smoothing.
  - `output_path::String="."`: Path to the output folder.
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=nothing`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function diskAccretionEvolution(
    simulation_paths::Vector{String};
    slice::IndexType=(:),
    flux_direction::Symbol=:net,
    max_r::Unitful.Length=DISK_R[],
    max_z::Unitful.Length=5.0u"kpc",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    component::Symbol=:all,
    trace::Symbol=:automatic,
    ylog::Bool=false,
    smooth::Int=0,
    output_path::String=".",
    sim_labels::Union{Vector{<:AbstractString},Nothing}=nothing,
    theme::Attributes=Theme(),
)::Nothing

    x_plot_params = QTY_REGISTRY[:physical_time]
    y_plot_params = getLabelArgs(:mass_accretion; log=ylog)

    if component == :stellar

        c_label = "\\star, \\,\\,"

    elseif component == :dark_matter

        c_label = "\\text{DM, }"

    elseif component == :black_hole

        c_label = "\\text{BH, }"

    elseif component == :gas

        c_label = "\\text{gas, }"

    elseif component == :all

        c_label = ""

    else

        throw(ArgumentError("diskAccretionEvolution: `component` can only be :gas, :stellar, \
        :dark_matter, :black_hole or :all, but I got :$(component)"))

    end

    if flux_direction == :net

        yaxis_qty_label = L"\dot{M}_{%$(c_label)\text{net}}^\text{disk}"

    elseif flux_direction == :inflow

        yaxis_qty_label = L"\dot{M}_{%$(c_label)\text{inflow}}^\text{disk}"

    elseif flux_direction == :outflow

        yaxis_qty_label = L"\dot{M}_{%$(c_label)\text{outflow}}^\text{disk}"

    else

        throw(ArgumentError("diskAccretionEvolution: `flux_direction` can only be :net, \
        :inflow or :outflow, but I got :$(flux_direction)"))

    end

    if ylog
        post_processing = getNothing
        pp_args         = ()
        pp_kwargs       = (;)
    else
        post_processing = ppHorizontalFlags!
        pp_args         = ([0.0],)
        pp_kwargs       = (; colors=[:gray65], line_styles=[:solid])
    end

    if trace ∈ [:tracers, :particles]
        filename="$(component)_$(flux_direction)_disk_accretion_with_$(trace)"
    else
        filename="$(component)_$(flux_direction)_disk_accretion"
    end

    plotTimeSeries(
        simulation_paths,
        [lines!];
        output_path,
        filename,
        slice,
        da_functions=[daDiskAccretion],
        da_args=[(component,)],
        da_kwargs=[
            (;
                flux_direction,
                max_r,
                max_z,
                trans_mode,
                trace,
                y_log=y_plot_params.log_unit,
                smooth,
            ),
        ],
        post_processing,
        pp_args,
        pp_kwargs,
        x_unit=x_plot_params.unit,
        y_unit=y_plot_params.unit,
        x_exp_factor=x_plot_params.exp_factor,
        y_exp_factor=y_plot_params.exp_factor,
        xaxis_qty_label=x_plot_params.qty_label,
        yaxis_qty_label,
        yaxis_label=y_plot_params.label,
        theme=merge(
            theme,
            Theme(
                size=(1200, 880),
                figure_padding=(10, 15, 5, 15),
                palette=(linestyle=[:solid],),
                Axis=(aspect=nothing, xticks=0:14),
            ),
        ),
        sim_labels,
    )

    return nothing

end

"""
    fitVSFLaw(
        simulation_paths::Vector{String},
        slice::IndexType,
        component::Symbol;
        <keyword arguments>
    )::Nothing

Plot the resolved volumetric star formation (VSF) law with an optional linear fit.

!!! note

    Only stars younger than [`AGE_RESOLUTION`](@ref) are considered.

!!! note

    The star formation surface density is just the stellar mass surface density divided by [`AGE_RESOLUTION`](@ref).

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `component::Symbol`: Target component. It can only be one of the elements of [`COMPONENTS`](@ref).
  - `field_type::Symbol=:cells`: If the gas surface density will be calculated assuming the gas is in `:particles` or in Voronoi `:cells`.
  - `fit::Bool=true`: If a fit of the plotted values will be added on top of the scatter plot.
  - `box_size::Unitful.Length=BOX_L[]`: Physical side length for the grids.
  - `x_range::NTuple{2,<:Real}=(-Inf, Inf)`: Only the data withing this range (for the x coordinates) will be fitted.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function fitVSFLaw(
    simulation_paths::Vector{String},
    slice::IndexType,
    component::Symbol;
    field_type::Symbol=:cells,
    fit::Bool=true,
    box_size::Unitful.Length=BOX_L[],
    x_range::NTuple{2,<:Real}=(-Inf, Inf),
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    theme::Attributes=Theme(),
)::Nothing

    grid = CubicGrid(box_size, 400)

    x_plot_params = QTY_REGISTRY[Symbol(component, :_mass_density)]
    y_plot_params = QTY_REGISTRY[:sfr_density]

    base_request = mergeRequests(x_plot_params.request, y_plot_params.request, Dict(:gas=>["POS "]))

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    # Fix the units
    m_unit         = u"Msun"
    t_unit         = u"yr"
    l_gas_unit     = u"pc"
    l_stellar_unit = u"kpc"

    ρ_gas_unit = m_unit * l_gas_unit^-3
    ρ_sfr_unit = m_unit * l_stellar_unit^-3 * t_unit^-1

    # Set the labels
    xaxis_label = LaTeXString(
        L"\log_{10} \, " * getLabel(x_plot_params.qty_label, 0, ρ_gas_unit)
    )
    yaxis_label = LaTeXString(
        L"\log_{10} \, " * getLabel(y_plot_params.qty_label, 0, ρ_sfr_unit)
    )

    for (i, simulation_path) in pairs(simulation_paths)

        plotSnapshot(
            [simulation_path],
            request,
            [scatter!];
            pf_kwargs=[(; color=WONG_BLUE, markersize=6, marker=:circle)],
            output_path,
            base_filename="$(basename(simulation_path))_$(component)_vsf_law",
            slice,
            transform_box=true,
            translation,
            rotation,
            filter_function,
            da_functions=[daVSFLaw],
            da_args=[(grid, component)],
            da_kwargs=[
                (;
                    field_type,
                    stellar_ff=filterByStellarAge,
                    m_unit,
                    t_unit,
                    l_gas_unit,
                    l_stellar_unit,
                    ic_gen=ring(ic_gens, i),
                ),
            ],
            post_processing=fit ? ppFitLine! : getNothing,
            x_trim=x_range,
            xaxis_label,
            yaxis_label,
            theme=merge(theme, Theme(Legend=(nbanks=1, margin=(0, 10, 10, 0)),)),
            sim_labels=[basename(simulation_path)],
        )

    end

    return nothing

end

"""
    clumpingFactor(
        simulation_paths::Vector{String},
        slice::IndexType,
        component::Symbol;
        <keyword arguments>
    )::Nothing

Plot the clumping factor of `component` for different volume scales.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `component::Symbol`: Target component. It can only be one of the elements of [`COMPONENTS`](@ref) with cell/partcile type :gas.
  - `n_neighbors::Int=32`: Number of neighbors.
  - `smooth::Int=0`: The result will be average out using `smooth` bins for the volume. Set it to 0 if you want no smoothing.
  - `xlog::Bool=false`: If true, sets the x axis to the ``\\log_{10}`` of the volume.
  - `ylog::Bool=false`: If true, sets the y axis to the ``\\log_{10}`` of the clumping factor.
  - `l_unit::Unitful.Units=u"kpc"`: Lenght unit for the volume.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daClumpingFactor`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=nothing`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function clumpingFactor(
    simulation_paths::Vector{String},
    slice::IndexType,
    component::Symbol;
    n_neighbors::Int=32,
    smooth::Int=0,
    xlog::Bool=false,
    ylog::Bool=false,
    l_unit::Unitful.Units=u"kpc",
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    sim_labels::Union{Vector{<:AbstractString},Nothing}=nothing,
    title::Union{Symbol,<:AbstractString}="",
    theme::Attributes=Theme(),
)::Nothing

    plot_params = getLabelArgs(Symbol(component, :_clumping_factor); log=ylog)

    base_request = mergeRequests(plot_params.request, Dict(:gas => ["POS "]), ff_request)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    if isone(length(simulation_paths))
        base_filename = "$(basename(first(simulation_paths)))_$(component)_clumping_factor"
    else
        base_filename = "$(component)_clumping_factor"
    end

    # Set arguments for the x axis
    if xlog
        x_log       = l_unit^3
        x_unit      = Unitful.NoUnits
        xaxis_label = L"\log_{10} \, " * getLabel(L"\bar{V}", 0, l_unit^3)
    else
        x_log       = nothing
        x_unit      = l_unit^3
        xaxis_label = getLabel(L"\bar{V}", 0, l_unit^3)
    end

    plotSnapshot(
        simulation_paths,
        request,
        [scatter!];
        pf_kwargs=[(; markersize=3)],
        output_path,
        base_filename,
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[daClumpingFactor],
        da_args=[(component,)],
        da_kwargs=[
            (;
                n_neighbors,
                filter_function=extra_filter,
                ic_gen=ring(ic_gens, i),
                x_log,
                y_log=plot_params.log_unit,
            ) for i in eachindex(simulation_paths)
        ],
        smooth,
        x_unit,
        y_unit=plot_params.unit,
        y_exp_factor=plot_params.exp_factor,
        xaxis_label,
        yaxis_label=plot_params.label,
        xaxis_qty_label=L"\bar{V}",
        yaxis_qty_label=plot_params.qty_label,
        theme,
        sim_labels,
        title,
    )

    return nothing

end

"""
    circularityHistogram(
        simulation_paths::Vector{String},
        slice::IndexType;
        <keyword arguments>
    )::Nothing

Plot three stellar circularity histograms for each simulation. One for the stars within `R_out`, another for the stars within `R_in`, and another for the stars between `R_in` and `R_out`.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `R_in::Unitful.Length=2.0u"kpc"`: Internal radius.
  - `R_out::Unitful.Length=DISK_R[]`: External radius.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function circularityHistogram(
    simulation_paths::Vector{String},
    slice::IndexType;
    R_in::Unitful.Length=2.0u"kpc",
    R_out::Unitful.Length=DISK_R[],
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    theme::Attributes=Theme(),
)::Nothing

    translation, rotation, trans_request = selectTransformation(
        trans_mode,
        QTY_REGISTRY[:stellar_circularity].request,
    )
    filter_function, request = selectFilter(filter_mode, trans_request)

    grid = LinearGrid(-2.0, 2.0, 200)

    l_unit = u"kpc"

    R_out_label = string(round(Int, ustrip(l_unit, R_out))) * "\\, \\mathrm{$(l_unit)}"
    R_in_label  = string(round(Int, ustrip(l_unit, R_in))) * "\\, \\mathrm{$(l_unit)}"

    extra_filter = [
        dd -> filterBySphere(dd, 0.0 * l_unit, R_out, :zero),
        dd -> filterBySphere(dd, 0.0 * l_unit, R_in, :zero),
        dd -> filterBySphere(dd, R_in, R_out, :zero),
    ]

    for simulation_path in simulation_paths

        plotSnapshot(
            [simulation_path, simulation_path, simulation_path],
            request,
            [lines!];
            output_path,
            base_filename="circularity_histogram",
            slice,
            transform_box=true,
            translation,
            rotation,
            filter_function,
            da_functions=[daHistogram],
            da_args=[(:stellar_circularity, grid)],
            da_kwargs=[
                (; norm=1, filter_function=extra_filter[1]),
                (; norm=1, filter_function=extra_filter[2]),
                (; norm=1, filter_function=extra_filter[3]),
            ],
            save_figures=false,
            backup_results=true,
            sim_labels=["simulation_1", "simulation_2", "simulation_3"],
        )

        current_theme = merge(
            theme,
            Theme(
                palette=(color=[:gray65, :orangered2, :navy], linestyle=[:solid]),
                Legend=(nbanks=1, margin=(15, 0, 0, 10), halign=:left, valign=:top),
            ),
            DEFAULT_THEME,
            theme_latexfonts(),
        )

        with_theme(current_theme) do

            f = Figure()

            ax = CairoMakie.Axis(
                f[1, 1];
                xlabel=getLabel(:stellar_circularity),
                ylabel=L"\mathrm{Normalized \,\, counts}",
            )

            labels = [
                L"r \,\, \le \,\, %$(R_out_label)",
                L"r \,\, \le \,\, %$(R_in_label)",
                L"%$(R_in_label) \,\, < \,\, r \,\, \le \,\, %$(R_out_label)",
            ]

            jld2_path = joinpath(output_path, "circularity_histogram.jld2")

            jldopen(jld2_path, "r") do jld2_file

                snaps = keys(jld2_file)

                for snap in snaps

                    x, y1 = jld2_file[snap]["simulation_1"]
                    _, y2 = jld2_file[snap]["simulation_2"]
                    _, y3 = jld2_file[snap]["simulation_3"]

                    norm = maximum(y1)

                    lines!(ax, x, y1 ./ norm; label=labels[1])
                    lines!(ax, x, y2 ./ norm; label=labels[2])
                    lines!(ax, x, y3 ./ norm; label=labels[3])

                    axislegend(
                        ax;
                        position=(current_theme.Legend.halign[], current_theme.Legend.valign[]),
                        nbanks=current_theme.Legend.nbanks[],
                    )

                    filename = "$(basename(simulation_path))_circularity_histogram_$(snap).png"

                    save(joinpath(output_path, filename), f)

                end

            end

            rm(jld2_path)

        end

    end

    return nothing

end

"""
    efficiencyHistogram(
        simulation_paths::Vector{String},
        slice::IndexType;
        <keyword arguments>
    )::Nothing

Plot two histogram of the efficiency per free-fall time, for each simulation. One for the progenitors of the stars and the other for the gas.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `component::Symbol`: Target component. It can only be one of the elements of [`COMPONENTS`](@ref).
  - `range::NTuple{2,Float64}=(1.0e-4, 1.0)`: Range for the efficiency per free-fall time (x axis).
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `stellar_ff::Function=filterNothing`: Filter function to be applied to the stellar histogram after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `gas_ff::Function=filterNothing`: Filter function to be applied to the gas histogram after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `stellar_ff` and `gas_ff`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `labels::Vector{<:AbstractString}=["Stars", "Gas"]`: Legend for the stellar and gas histograms, respectively.
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function efficiencyHistogram(
    simulation_paths::Vector{String},
    slice::IndexType;
    component::Symbol=:gas,
    range::NTuple{2,Float64}=(1.0e-4, 1.0),
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    stellar_ff::Function=filterNothing,
    gas_ff::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    labels::Vector{<:AbstractString}=["Stars", "Gas"],
    title::Union{Symbol,<:AbstractString}="",
    theme::Attributes=Theme(),
)::Nothing

    plot_params = getLabelArgs(:generic_eff; log=true)

    base_request = mergeRequests(plot_params.request, ff_request)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    grid = LinearGrid(range..., 100; log=true)

    # Set nice margins for the legend
    l_margin = isempty(title) ? 10 : 25
    t_margin = isempty(title) ? 5 : 10

    for (i, simulation_path) in pairs(simulation_paths)

        plotSnapshot(
            [simulation_path, simulation_path],
            request,
            [lines!];
            output_path,
            base_filename="$(basename(simulation_path))_eff_histogram",
            slice,
            transform_box=true,
            translation,
            rotation,
            filter_function,
            da_functions=[daHistogram, daHistogram],
            da_args=[(:stellar_eff, grid), (Symbol(component, :_eff), grid)],
            da_kwargs=[
                (; log=true, filter_function=stellar_ff),
                (; log=true, filter_function=gas_ff, ic_gen=ring(ic_gens, i)),
            ],
            post_processing=ppLee2016!,
            xaxis_label=plot_params.label,
            yaxis_qty_label=L"\mathrm{Normalized \,\, counts}",
            theme=merge(
                theme,
                Theme(
                    palette=(linestyle=[:solid], color=[WONG_ORANGE, :black]),
                    Legend=(nbanks=1, halign=:left, valign=:top, margin=(l_margin, 0, 0, t_margin)),
                ),
            ),
            sim_labels=labels,
            title,
        )

    end

end

"""
    stellarDensityMaps(
        simulation_paths::Vector{String},
        slice::IndexType;
        <keyword arguments>
    )::Nothing

Plot the stellar density maps for the xy and xz projections, in two panels.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `box_size::Unitful.Length=BOX_L[]`: Size of the plotting box (x and y coordinates).
  - `box_height::Unitful.Length=12.0u"kpc"`: Size of the plotting box (z coordinate).
  - `velocity_field::Bool=true`: If true, the velocity field will be plotted on top of the density maps.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daDensity2DProjection`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function stellarDensityMaps(
    simulation_paths::Vector{String},
    slice::IndexType;
    box_size::Unitful.Length=BOX_L[],
    box_height::Unitful.Length=12.0u"kpc",
    velocity_field::Bool=true,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    theme::Attributes=Theme(),
)::Nothing

    projection_planes = [:xy, :xz]
    m_unit = u"Msun"
    l_unit = u"kpc"
    v_unit = u"km * s^-1"

    grid     = CubicGrid(box_size, 400)
    half_box = ustrip(l_unit, box_size) / 2.0

    # Set up the grid for the velocity field
    grid_vf = SquareGrid(box_size, 20)

    # Maximun tick for the axes
    tick = floor(half_box; sigdigits=1)

    x_limits = half_box
    y_limits = [half_box, ustrip(l_unit, box_height)]

    x_label = getLabel("x", 0, l_unit)
    y_label = getLabel("y", 0, l_unit)
    z_label = getLabel("z", 0, l_unit)

    plot_params = QTY_REGISTRY[:stellar_area_density]

    # Label for the colorbar
    colorbar_label = LaTeXString(
        L"\log_{10} \, " * getLabel(plot_params.qty_label, 0, m_unit * l_unit^-2)
    )

    base_request = mergeRequests(plot_params.request, ff_request)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    current_theme = merge(
        theme,
        Theme(
            size=(880, 1300),
            figure_padding=(5, 25, 0, 0),
            Axis=(aspect=DataAspect(),),
            Colorbar=(ticklabelsize=28, vertical=false, ticks=WilkinsonTicks(5)),
        ),
        DEFAULT_THEME,
        theme_latexfonts(),
    )

    for simulation_path in simulation_paths

        temp_folder = joinpath(output_path, "_stellar_density_maps")

        for projection_plane in projection_planes

            plotSnapshot(
                [simulation_path, simulation_path],
                request,
                [heatmap!, arrows2d!];
                output_path=temp_folder,
                base_filename="stellar_mass_$(projection_plane)",
                slice,
                transform_box=true,
                translation,
                rotation,
                filter_function,
                da_functions=[daDensity2DProjection, daVelocityField],
                da_args=[(grid, :stellar, :particles), (grid_vf, :stellar)],
                da_kwargs=[
                    (;
                        projection_plane,
                        m_unit,
                        l_unit,
                        filter_function=extra_filter,
                    ),
                    (; projection_plane, v_unit, filter_function=extra_filter)
                ],
                x_unit=l_unit,
                y_unit=l_unit,
                save_figures=false,
                backup_results=true,
                sim_labels=["density", "velocity"],
            )

        end

        jld2_paths = [joinpath(temp_folder, "stellar_mass_$(pp).jld2") for pp in projection_planes]

        # Load the density and velocity data in separate dictionaries, one per projection plane
        jld2_data = load.(jld2_paths)

        density = [
            Dict(String(first(split(k, '/'))) => v for (k, v) in data if endswith(k, "/density"))
            for data in jld2_data
        ]
        velocity = [
            Dict(String(first(split(k, '/'))) => v for (k, v) in data if endswith(k, "/velocity"))
            for data in jld2_data
        ]

        iterator = zip(density[1], density[2], velocity[1], velocity[2])

        with_theme(current_theme) do

            f = Figure()

            for ((snap, xy_ρ_data), (_, xz_ρ_data), (_, xy_v_data), (_, xz_v_data)) in iterator

                min_color = Inf
                max_color = -Inf

                # Compute a good color range
                for (_, _, z) in [xy_ρ_data, xz_ρ_data]

                    if !all(isnan, z)

                        min_Σ, max_Σ = extrema(filter(!isnan, z))

                        floor_Σ = round(min_Σ)
                        ceil_Σ  = round(max_Σ)

                        if floor_Σ < min_color
                            min_color = floor_Σ
                        end
                        if ceil_Σ > max_color
                            max_color = ceil_Σ
                        end

                    end

                end

                for (row, ((x, y, z), (xv, yv, uv, vv), arrows_kwarg)) in pairs(
                    [
                        [xy_ρ_data, xy_v_data, (; lengthscale=0.015, tipwidth=6)],
                        [xz_ρ_data, xz_v_data, (; lengthscale=0.13, tipwidth=6)],
                    ]
                )

                    xaxis_v = row == 2

                    ax = CairoMakie.Axis(
                        f[row+1, 1];
                        xlabel=x_label,
                        ylabel=(row == 1 ? y_label : z_label),
                        xminorticksvisible=xaxis_v,
                        xticksvisible=xaxis_v,
                        xlabelvisible=xaxis_v,
                        xticklabelsvisible=xaxis_v,
                        xticks=-tick:10:tick,
                        yticks=-tick:10:tick,
                        limits=(-x_limits, x_limits, -y_limits[row], y_limits[row]),
                    )

                    pf = heatmap!(ax, x, y, z; colorrange=(min_color, max_color))

                    if row == 1
                        Colorbar(f[row, 1], pf; label=colorbar_label)
                    end

                    if velocity_field
                        arrows2d!(ax, xv, yv, uv, vv; arrows_kwarg...)
                    end

                end

                rowsize!(f.layout, 3, Relative(0.3f0))

                filename = "$(basename(simulation_path))_stellar_density_maps_$(snap).png"

                save(joinpath(output_path, filename), f)

            end

        end

        rm(temp_folder; recursive=true)

    end

    return nothing

end

"""
    gasDensityMaps(
        simulation_paths::Vector{String},
        slice::IndexType;
        <keyword arguments>
    )::Nothing

Plot the density map of five gas components for the xy and xz projections, in several panels.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `box_size::Unitful.Length=BOX_L[]`: Size of the plotting box.
  - `output_path::String="."`: Path to the output folder.
  - `density_range::NTuple{2,Float64}=(NaN,NaN)`: Area density range in ``\\log_{10} \\mathrm{[M_\\odot \\, kpc^{-2}]``. If set to NaN a value is chosen automatically.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daDensity2DProjection`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
"""
function gasDensityMaps(
    simulation_paths::Vector{String},
    slice::IndexType;
    box_size::Unitful.Length=BOX_L[],
    output_path::String=".",
    density_range::NTuple{2,Float64}=(NaN,NaN),
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    theme::Attributes=Theme(),
)::Nothing

    projection_planes = [:xy, :xz]
    m_unit = u"Msun"
    l_unit = u"kpc"

    grid     = CubicGrid(box_size, 400)
    half_box = ustrip(l_unit, box_size) / 2.0

    # Maximun tick for the axes
    tick = floor(half_box; sigdigits=1)

    x_label = getLabel("x", 0, l_unit)
    y_label = getLabel("y", 0, l_unit)
    z_label = getLabel("z", 0, l_unit)

    for (k, simulation_path) in pairs(simulation_paths)

        temp_folder = joinpath(output_path, "_gas_density_maps")

        if isSimSFM(simulation_path)

            quantities = [
                :gas,
                :ode_ionized,
                :ode_atomic,
                :ode_molecular_stellar,
                :ode_metals,
                :ode_dust,
            ]

        else

            quantities = [:gas, :ionized, :br_atomic, :br_molecular, :Z_gas, :dust_gas]

        end

        size = (2600, 1020)

        n_rows = length(projection_planes)
        n_cols = length(quantities)

        jld2_paths = Vector{String}(undef, n_rows * n_cols)
        colorbar_labels = Vector{LaTeXString}(undef, n_cols)

        for (i, quantity) in pairs(quantities)

            plot_params = QTY_REGISTRY[Symbol(quantity, :_area_density)]

            colorbar_labels[i] = LaTeXString(
                L"\log_{10} \, " * getLabel(plot_params.qty_label, 0, m_unit * l_unit^-2)
            )

            base_request = mergeRequests(plot_params.request, ff_request)

            translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
            filter_function, request = selectFilter(filter_mode, trans_request)

            for (j, projection_plane) in pairs(projection_planes)

                plotSnapshot(
                    [simulation_path],
                    request,
                    [heatmap!];
                    output_path=temp_folder,
                    base_filename="$(quantity)_$(projection_plane)",
                    slice,
                    transform_box=true,
                    translation,
                    rotation,
                    filter_function,
                    da_functions=[daDensity2DProjection],
                    da_args=[(grid, quantity, :cells)],
                    da_kwargs=[
                        (;
                            projection_plane,
                            m_unit,
                            l_unit,
                            filter_function=extra_filter,
                            ic_gen=ring(ic_gens, k),
                        ),
                    ],
                    x_unit=l_unit,
                    y_unit=l_unit,
                    save_figures=false,
                    backup_results=true,
                )

                jld2_paths[i + n_cols * (j - 1)] = joinpath(
                    temp_folder,
                    "$(quantity)_$(projection_plane).jld2",
                )

            end

        end

        jld2_data = load.(jld2_paths)

        current_theme = merge(
            theme,
            Theme(;
                size,
                figure_padding=(5, 10, 5, 0),
                Axis=(xticklabelsize=28, yticklabelsize=28),
                Colorbar=(ticklabelsize=23, vertical=false, ticks=WilkinsonTicks(5)),
            ),
            DEFAULT_THEME,
            theme_latexfonts(),
        )

        for data_dicts in zip(jld2_data...)

            with_theme(current_theme) do

                f = Figure()

                min_color = Inf
                max_color = -Inf

                # Compute a good color range
                for (_, (_, _, z)) in data_dicts

                    if !all(isnan, z)

                        min_Σ, max_Σ = extrema(filter(!isnan, z))

                        floor_Σ = round(min_Σ)
                        ceil_Σ  = round(max_Σ)

                        if floor_Σ < min_color
                            min_color = floor_Σ
                        end
                        if ceil_Σ > max_color
                            max_color = ceil_Σ
                        end

                    end

                end

                if !isnan(density_range[1])
                    min_color = density_range[1]
                end

                if !isnan(density_range[2])
                    max_color = density_range[2]
                end

                for (idx, (_, (x, y, z))) in pairs(data_dicts)

                    row = ceil(Int, idx / n_cols)
                    col = mod1(idx, n_cols)

                    xaxis_v = row == 2
                    yaxis_v = col == 1

                    ax = CairoMakie.Axis(
                        f[row+1, col];
                        xlabel=x_label,
                        ylabel=(row == 1 ? y_label : z_label),
                        xminorticksvisible=xaxis_v,
                        xticksvisible=xaxis_v,
                        xlabelvisible=xaxis_v,
                        xticklabelsvisible=xaxis_v,
                        yminorticksvisible=yaxis_v,
                        yticksvisible=yaxis_v,
                        ylabelvisible=yaxis_v,
                        yticklabelsvisible=yaxis_v,
                        xticks=-tick:10:tick,
                        yticks=-tick:10:tick,
                        limits=(-half_box, half_box, -half_box, half_box),
                    )

                    pf = heatmap!(ax, x, y, z; colorrange=(min_color, max_color))

                    if row == 1

                        Colorbar(f[row, col], pf, label=colorbar_labels[col])

                    end

                end

                colgap!(f.layout, 30)

                snap = first(first(data_dicts))

                filename = "$(basename(snap))_gas_density_maps_$(dirname(snap)).png"

                save(joinpath(output_path, filename), f)

            end

        end

        rm(temp_folder; recursive=true)

    end

    return nothing

end

@doc raw"""
    molecularFractionEvolution(
        simulation_paths::Vector{String};
        <keyword arguments>
    )::Nothing

Plot the gas mass fraction evolution, according to the definition in Scoville et al. (2016):

```math
f_\mathrm{H_2} = \frac{M_\mathrm{H_2}}{M_\mathrm{H_2} + M_\star} \, ,
```

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure if `measurements` = true, and together in a single figure is `measurements` = false.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `x_quantity::Symbol=:physical_time`: Quantity for the x axis. The options are:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `measurements::Bool=false`: If the experimental fits from Scoville et al. (2016) will be added to the plot. If set to `true`, each simulation will have its own figure because the fits have to be calibrated to each of them.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generate initial condition functions for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `smooth::Int=0`: The result of [`integrateQty`](@ref) will be smoothed out using `smooth` bins. Set it to 0 if you want no smoothing.
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `extra_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Extra request dictionary.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).

# References

N. Scoville et al. (2016). *ISM MASSES AND THE STAR FORMATION LAW AT Z = 1 TO 6: ALMA OBSERVATIONS OF DUST CONTINUUM IN 145 GALAXIES IN THE COSMOS SURVEY FIELD*. The Astrophysical Journal, **820(2)**, 83. [doi:10.3847/0004-637X/820/2/83](https://doi.org/10.3847/0004-637X/820/2/83)
"""
function molecularFractionEvolution(
    simulation_paths::Vector{String};
    slice::IndexType=(:),
    x_quantity::Symbol=:physical_time,
    measurements::Bool=false,
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    smooth::Int=0,
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    theme::Attributes=Theme(),
)::Nothing

    (
        x_quantity ∈ [:scale_factor, :redshift, :physical_time, :lookback_time] ) ||
        throw(ArgumentError("molecularFractionEvolution: The argument `x_quantity` has to \
        be :scale_factor, :redshift, :physical_time or :lookback_time, but I got :$(x_quantity)")
    )

    x_plot_params = getLabelArgs(x_quantity; log=true)

    ylabel = L"\log_{10} \, M_\mathrm{H2} / (M_\mathrm{H2} + M_\star)"

    current_theme = merge(
        theme,
        Theme(
            size=(1200, 880),
            figure_padding=(10, 15, 5, 15),
            palette=(linestyle=[:solid],),
            Axis=(aspect=nothing,),
            Legend=(nbanks=1, halign=:left, margin=(10, 0, 0, 0)),
        ),
        DEFAULT_THEME,
        theme_latexfonts(),
    )

    if measurements

        for (i, (simulation, label)) in pairs(collect(zip(simulation_paths, sim_labels)))

            if !isSimCosmological(simulation)

                (
                    LOGGING[] &&
                    @warn("molecularFractionEvolution: The simulation $(simulation) is not \
                    cosmological, so it cannot be plotted with `measurements` = true")
                )

                continue

            end

            if isSimSFM(simulation)
                mol_mass_qty = :ode_molecular_stellar_mass
            else
                mol_mass_qty = :br_molecular_mass
            end

            y_quantity = mol_mass_qty / (mol_mass_qty + :stellar_mass)

            y_plot_params = getLabelArgs(y_quantity; log=true)

            temp_folder = joinpath(output_path, "_gas_fraction_evolution")

            plotTimeSeries(
                [simulation],
                [lines!];
                output_path=temp_folder,
                slice,
                filename="gas_mass_fraction",
                da_functions=[daEvolution],
                da_args=[(x_quantity, y_quantity)],
                da_kwargs=[
                    (;
                        trans_mode,
                        filter_mode,
                        extra_filter,
                        ff_request,
                        ic_gen=ring(ic_gens, i),
                        y_log=y_plot_params.log_unit,
                        smooth,
                    ),
                ],
                x_unit=x_plot_params.log_unit,
                save_figures=false,
                backup_results=true,
            )

            plotTimeSeries(
                [simulation],
                [lines!];
                output_path=temp_folder,
                slice,
                filename="scoville_2016",
                da_functions=[daScoville2016],
                da_kwargs=[
                    (;
                        x_quantity,
                        trans_mode,
                        filter_mode,
                        extra_filter,
                        ff_request,
                        log=true,
                    ),
                ],
                x_unit=x_plot_params.log_unit,
                save_figures=false,
                backup_results=true,
            )

            with_theme(current_theme) do

                f = Figure()

                ax = CairoMakie.Axis(
                    f[1, 1];
                    xlabel=x_plot_params.label,
                    ylabel,
                )

                jldopen(joinpath(temp_folder, "gas_mass_fraction.jld2"), "r") do jld2_file

                    x, y = jld2_file["gas_mass_fraction"][basename(simulation)]

                    lines!(ax, x, y; label, color=WONG_BLUE)

                end

                jldopen(joinpath(temp_folder, "scoville_2016.jld2"), "r") do jld2_file

                    x, y = jld2_file["scoville_2016"][basename(simulation)]

                    scoville_mean = Measurements.value.(y)
                    scoville_std  = Measurements.uncertainty.(y)

                    band!(
                        ax,
                        x,
                        scoville_mean .- scoville_std,
                        scoville_mean .+ scoville_std;
                        color=(WONG_RED, 0.3),
                    )

                    lines!(
                        ax,
                        x,
                        scoville_mean;
                        label="Scoville et al. (2016)",
                        color=WONG_RED,
                        linewidth=3,
                    )

                end

                axislegend(
                    ax;
                    position=(current_theme.Legend.halign[], current_theme.Legend.valign[]),
                    nbanks=current_theme.Legend.nbanks[],
                )

                filename = "$(basename(simulation))_gas_mass_fraction_evolution.png"

                save(joinpath(output_path, filename), f)

            end

            rm(temp_folder; recursive=true)

        end

    else

        n_sims = length(simulation_paths)

        y_quantities = Vector{GalaxyInspector.BinaryQuantity}(undef, n_sims)

        for (i, simulation) in pairs(simulation_paths)

            if isSimSFM(simulation)
                mol_mass_qty = :ode_molecular_stellar_mass
            else
                mol_mass_qty = :br_molecular_mass
            end

            y_quantities[i] = mol_mass_qty / (mol_mass_qty + :stellar_mass)

        end

        plotTimeSeries(
            simulation_paths,
            [lines!];
            output_path,
            slice,
            filename="gas_mass_fraction_evolution",
            da_functions=fill(daEvolution, n_sims),
            da_args=[(x_quantity, y_quantity) for y_quantity in y_quantities],
            da_kwargs=[
                (;
                    trans_mode,
                    filter_mode,
                    extra_filter,
                    ff_request,
                    ic_gen=ring(ic_gens, i),
                    y_log=Unitful.NoUnits,
                    smooth,
                ) for i in 1:n_sims
            ],
            x_unit=x_plot_params.log_unit,
            xaxis_label=x_plot_params.label,
            yaxis_label=ylabel,
            theme=current_theme,
            sim_labels,
        )

    end

    return nothing

end

"""
    evolutionVideo(
        simulation_paths::Vector{String},
        component::Symbol;
        <keyword arguments>
    )::Nothing

Make a video of how the projected density (xy and xz planes) evolves through time, for the stars, gas, and a given gas `component`.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will have a different video.
  - `component::Symbol`: Target gas component. See [`COMPONENTS`](@ref) for options.
  - `slice::IndexType=(:)`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `field_type::Symbol=cells`: If the gas field is made up of `:particles` or Voronoi `:cells`.
  - `box_size::Unitful.Length=BOX_L[]`: Size of the plotting box.
  - `output_path::String="."`: Path to the output folder.
  - `density_range::NTuple{2,Float64}=(NaN,NaN)`: Area density range in ``\\log_{10} \\mathrm{[M_\\odot \\, kpc^{-2}]`` for the `component` and gas. If set to NaN a value is chosen automatically.
  - `framerate::Int64=20`: Video framerate.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daDensity2DProjection`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
  - `show_progress::Bool=true`: If a progress bar will be shown.
  - `save_data::Bool=false`: If the density maps data will be saved in JLD2 files.
"""
function evolutionVideo(
    simulation_paths::Vector{String},
    component::Symbol;
    slice::IndexType=(:),
    field_type::Symbol=:cells,
    box_size::Unitful.Length=BOX_L[],
    output_path::String=".",
    density_range::NTuple{2,Float64}=(NaN,NaN),
    framerate::Int64=20,
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    theme::Attributes=Theme(),
    show_progress::Bool=true,
    save_data::Bool=false,
)::Nothing

    ################################################################################################
    # Constants and parameters
    ################################################################################################

    projection_planes = [:xy, :xz]
    m_unit = u"Msun"
    l_unit = u"kpc"
    Σ_unit = m_unit * l_unit^-2

    grid     = CubicGrid(box_size, 400)
    half_box = ustrip(l_unit, box_size) / 2.0

    # Maximun tick for the axes
    tick = floor(half_box; sigdigits=1)

    x_label = getLabel("x", 0, l_unit)
    y_label = getLabel("y", 0, l_unit)
    z_label = getLabel("z", 0, l_unit)

    x_limits = half_box
    y_limits = [half_box, 12]

    plot_params = QTY_REGISTRY[Symbol(component, :_area_density)]
    quantities  = [:gas, component, :stellar]

    labels = LaTeXString.(
        [
            L"\log_{10} \," * getLabel(QTY_REGISTRY[:gas_area_density].qty_label, 0, Σ_unit),
            L"\log_{10} \," * getLabel(plot_params.qty_label, 0, Σ_unit),
            L"\log_{10} \," * getLabel(QTY_REGISTRY[:stellar_area_density].qty_label, 0, Σ_unit),
        ]
    )
    field_types = [field_type, field_type, :particles]

    base_request = mergeRequests(QTY_REGISTRY[:generic_area_density].request, ff_request)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    for (i, simulation_path) in pairs(simulation_paths)

        ############################################################################################
        # Compute the last coordinate trasformation
        ############################################################################################

        simulation_table = makeSimulationTable(simulation_path)

        numbers = safeSlice(simulation_table[!, :numbers], slice)
        times   = safeSlice(simulation_table[!, :physical_times], slice)

        last_address = "$(SNAP_BASENAME[])_$(last(numbers))/$(basename(simulation_path))"

        # Read the last snapshot
        last_dd = makeDataDict(
            simulation_path,
            parse(Int, last(numbers)),
            request,
            simulation_table,
        )

        # Compute the translation for the last snapshot
        last_origin = computeCenter(last_dd, translation...)
        last_vcm    = computeVcm(last_dd, translation...)
        translateData!(last_dd, last_origin, last_vcm)

        # Compute the rotation for the last snapshot
        rotation_matrix = computeRotation(last_dd, rotation...)

        cosmological = last_dd[:sim_data].cosmological

        ############################################################################################
        # Compute the area densities
        ############################################################################################

        temp_folder = joinpath(output_path, "_density_maps_video")

        for (quantity, field_type) in zip(quantities, field_types)

            for projection_plane in projection_planes

                if save_data

                    jld2_file = joinpath(temp_folder, "$(quantity)_$(projection_plane).jld2")

                    isfile(jld2_file) && continue

                end

                plotSnapshot(
                    [simulation_path],
                    request,
                    [heatmap!];
                    slice,
                    output_path=temp_folder,
                    base_filename="$(quantity)_$(projection_plane)",
                    show_progress,
                    transform_box=true,
                    # For cosmological simulatios only use the rotation of the last snapshot
                    # In cosmological simulations the center of mass of the main subhalo can change
                    # significantly through time (100s of kpc)
                    translation=cosmological ? translation : (last_origin, last_vcm),
                    rotation=(rotation_matrix,),
                    filter_function,
                    da_functions=[daDensity2DProjection],
                    da_args=[(grid, quantity, field_type)],
                    da_kwargs=[
                        (;
                            projection_plane,
                            m_unit,
                            l_unit,
                            filter_function=extra_filter,
                            ic_gen=ring(ic_gens, i),
                        ),
                    ],
                    x_unit=l_unit,
                    y_unit=l_unit,
                    save_figures=false,
                    backup_results=true,
                )

            end

        end

        ############################################################################################
        # Compute a good stellar color range
        ############################################################################################

        min_color = Inf
        max_color = -Inf

        for projection_plane in projection_planes

            jld2_path = joinpath(temp_folder, "stellar_$(projection_plane).jld2")

            jld2_data = load(jld2_path)

            _, _, z = jld2_data[last_address]

            if !all(isnan, z)

                min_Σ, max_Σ = extrema(filter(!isnan, z))

                floor_Σ = round(min_Σ)
                ceil_Σ  = round(max_Σ)

                if floor_Σ < min_color
                    min_color = floor_Σ
                end
                if ceil_Σ > max_color
                    max_color = ceil_Σ
                end

            end

        end

        if any(isinf, [min_color, max_color])

            stellar_colorrange = (0.0, 1.0)

        else

            stellar_colorrange = (min_color, max_color)

        end

        ############################################################################################
        # Compute a good component and gas color range
        ############################################################################################

        min_color = Inf
        max_color = -Inf

        # Compute a good color range
        for projection_plane in projection_planes

            jld2_path = joinpath(temp_folder, "$(component)_$(projection_plane).jld2")

            jld2_data = load(jld2_path)

            _, _, z = jld2_data[last_address]

            if !all(isnan, z)

                min_Σ, max_Σ = extrema(filter(!isnan, z))

                floor_Σ = round(min_Σ)
                ceil_Σ  = round(max_Σ)

                if floor_Σ < min_color
                    min_color = floor_Σ
                end
                if ceil_Σ > max_color
                    max_color = ceil_Σ
                end

            end

        end

        if !isnan(density_range[1])
            min_color = density_range[1]
        end

        if !isnan(density_range[2])
            max_color = density_range[2]
        end

        if any(isinf, [min_color, max_color])

            gas_colorrange = (0.0, 1.0)

        else

            gas_colorrange = (min_color, max_color)

        end

        colorranges = [gas_colorrange, gas_colorrange, stellar_colorrange]

        ############################################################################################
        # Generate the video
        ############################################################################################

        prog_bar = Progress(
            length(times),
            dt=0.5,
            desc="Analyzing and plotting the data... ",
            color=:blue,
            barglyphs=BarGlyphs("|#  |"),
            enabled=show_progress,
        )

        current_theme = merge(
            theme,
            Theme(
                size=(2400, 1300),
                figure_padding=(5, 25, 0, 0),
                Axis=(aspect=DataAspect(),),
                Colorbar=(ticklabelsize=28, ticks=WilkinsonTicks(5), vertical=false),
                Text=(color=:white, fontsize=40),
            ),
            DEFAULT_THEME,
            theme_latexfonts(),
        )

        with_theme(current_theme) do

            f = Figure()

            # Initialize the animation stream
            vs = VideoStream(f; format="mkv", framerate)

            col_iterator = enumerate(zip(quantities, labels, colorranges))

            for (snap_n, time) in zip(numbers, times)

                for (col, (quantity, label, colorrange)) in col_iterator

                    for (row, projection_plane) in pairs(projection_planes)

                        xaxis_v = row == 2
                        yaxis_v = col == 1

                        ax = CairoMakie.Axis(
                            f[row+1, col];
                            xlabel=x_label,
                            ylabel=(row == 1 ? y_label : z_label),
                            xminorticksvisible=xaxis_v,
                            xticksvisible=xaxis_v,
                            xlabelvisible=xaxis_v,
                            xticklabelsvisible=xaxis_v,
                            yminorticksvisible=yaxis_v,
                            yticksvisible=yaxis_v,
                            ylabelvisible=yaxis_v,
                            yticklabelsvisible=yaxis_v,
                            xticks=-tick:10:tick,
                            yticks=-tick:10:tick,
                            limits=(-x_limits, x_limits, -y_limits[row], y_limits[row]),
                        )

                        address = "$(SNAP_BASENAME[])_$(snap_n)/$(basename(simulation_path))"
                        path = joinpath(temp_folder, "$(quantity)_$(projection_plane).jld2")

                        jldopen(path, "r") do jld2_file

                            x, y, z = jld2_file[address]

                            pf = heatmap!(ax, x, y, z; colorrange)

                            if row == 1

                                Colorbar(f[row, col], pf; label)

                                c_t = ustrip(u"Gyr", time)

                                if c_t < 1.0
                                    time_stamp = round(c_t; digits=2)
                                else
                                    time_stamp = round(c_t; sigdigits=3)
                                end

                                text!(
                                    ax,
                                    0.68,
                                    0.98;
                                    text=L"t = %$(rpad(time_stamp, 4, '0')) \, \text{Gyr}",
                                    align=(:left, :top),
                                    space=:relative,
                                )

                            end

                        end

                    end

                    rowsize!(f.layout, 3, Relative(0.3f0))

                end

                colgap!(f.layout, 70)

                # Add the figure as a frame to the animation stream
                recordframe!(vs)

                cleanPlot!(f)

                next!(prog_bar)

            end

            save(joinpath(output_path, "$(basename(simulation_path))_density_evolution.mkv"), vs)

        end

        if !save_data
            rm(temp_folder; recursive=true)
        end

    end

    return nothing

end

"""
    SDSSMockup(
        simulation_paths::Vector{String},
        slice::IndexType;
        <keyword arguments>
    )::Nothing

Make a mockup image emulating an SDSS observation.

!!! note

    We use the stellar magnitudes (AB system of SDSS) from Millán-Irigoyen et al. (2025).

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `box_size::Unitful.Length=BOX_L[]`: Size of the plotting box.
  - `output_path::String="."`: Path to the output folder.
  - `resolution::Int=800`: Number of bins per side of the cubic grid.
  - `projection_plane::Symbol=:xy`: Projection plane. The options are `:xy`, `:xz`, and `:yz`.
  - `smooth::Bool=false`: If gaussian smooththing will be applied to the whole image.
  - `extinction::Union{Symbol,Nothing}=nothing`: Type of extinction. The options are:

      + `:nothing` -> No extinction.
      + `:neutral` -> Neutral gass extinction.
      + `:dust`    -> Dust mass extinction.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daDensity2DProjection`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).
  - `show_progress::Bool=true`: If a progress bar will be shown.

# References

I. Millán-Irigoyen et al. (2025). *HR-pyPopStar II: high spectral resolution evolutionary synthesis models low metallicity expansion and the properties of the stellar populations of dwarf galaxies*. arXiv. [doi:10.48550/arxiv.2510.02886](https://doi.org/10.48550/arxiv.2510.02886)
"""
function SDSSMockup(
    simulation_paths::Vector{String},
    slice::IndexType;
    box_size::Unitful.Length=BOX_L[],
    output_path::String=".",
    resolution::Int=800,
    projection_plane::Symbol=:xy,
    smooth::Bool=false,
    extinction::Union{Symbol,Nothing}=nothing,
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    theme::Attributes=Theme(),
    show_progress::Bool=true,
)::Nothing

    if isnothing(extinction)

        extinction_request = Dict{Symbol,Vector{String}}()

    elseif extinction == :neutral

        extinction_request = mergeRequests(
            QTY_REGISTRY[:ode_neutral_mass].request,
            QTY_REGISTRY[:neutral_mass].request,
        )

    elseif extinction == :dust

        extinction_request = QTY_REGISTRY[:ode_dust_mass].request

    else

        throw(ArgumentError("SDSSMockup: The argument `extinction` can only be `nothing`, :neutral \
        or :dust, but I got :$(extinction)"))

    end

    base_request = mergeRequests(
        QTY_REGISTRY[:stellar_age].request,
        QTY_REGISTRY[:stellar_metallicity].request,
        QTY_REGISTRY[:stellar_mass].request,
        Dict(:stellar=>["POS "], :gas=>["POS "]),
        extinction_request,
        ff_request,
    )

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    # Set up the grid
    grid = CubicGrid(box_size, resolution)

    temp_folder = joinpath(output_path, "_sdss_mockups")

    plotSnapshot(
        simulation_paths,
        request,
        [heatmap!];
        output_path=temp_folder,
        base_filename="sdss_mockup",
        show_progress,
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[daSDSSMockup],
        da_args=[(grid,)],
        da_kwargs=[
            (;
                projection_plane,
                smooth,
                extinction,
                filter_function=extra_filter,
                ic_gen=ring(ic_gens, i),
            ) for i in eachindex(simulation_paths)
        ],
        save_figures=false,
        backup_results=false,
        backup_raw_results=true,
    )

    jld2_path = joinpath(temp_folder, "sdss_mockup_raw.jld2")

    l_unit = u"kpc"
    limit  = ustrip(l_unit, box_size / 2.0)
    x_axis = extrema(ustrip.(l_unit, grid.x_axis))
    y_axis = extrema(ustrip.(l_unit, grid.y_axis))

    pp_string = string(projection_plane)
    xlabel    = getLabel(pp_string[1:1], 0, l_unit)
    ylabel    = getLabel(pp_string[2:2], 0, l_unit)

    current_theme = merge(
        theme,
        Theme(
            size=(880, 870),
            figure_padding=(5, 10, 0, 0),
            Axis=(aspect=DataAspect(), limits=(-limit, limit, -limit, limit)),
            Text=(color=:white, fontsize=FONT_SIZE),
        ),
        DEFAULT_THEME,
        theme_latexfonts(),
    )

    with_theme(current_theme) do

        jldopen(jld2_path, "r") do jld2_file

            for simulation_path in simulation_paths

                simulation_table = makeSimulationTable(simulation_path)

                times = safeSlice(simulation_table[!, :physical_times], slice)

                for (snap, time) in zip(keys(jld2_file), times)

                    dataset_key = "$(snap)/$(basename(simulation_path))"

                    f = Figure()

                    ax = CairoMakie.Axis(f[1, 1]; xlabel, ylabel)

                    image!(ax, x_axis, y_axis, jld2_file[dataset_key])

                    c_t = ustrip(u"Gyr", time)

                    if c_t < 1.0
                        time_stamp = round(c_t; digits=2)
                    else
                        time_stamp = round(c_t; sigdigits=3)
                    end

                    text!(
                        ax,
                        0.5,
                        0.98;
                        text=L"t = %$(rpad(time_stamp, 4, '0')) \, \text{Gyr}",
                        align=(:center, :top),
                        space=:relative,
                    )

                    output_file = "$(basename(simulation_path))_$(snap)_sdss_mockup_$(pp_string).png"

                    Makie.save(joinpath(output_path, output_file), f)

                end

            end

        end

    end

    rm(temp_folder; recursive=true)

    return nothing

end

"""
    compareGiannetti2017(
        simulation_paths::Vector{String},
        slice::IndexType;
        <keyword arguments>
    )::Nothing

Plot the molecular gas-to-dust ratio (``\\gamma``) profile, comparing with the fiducial fit from Giannetti et al. (2017) (Section 3, Equation 2).

!!! note

    This method plots one quantity for several simulations in one figure.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). It works over the longest simulation. Starts at 1 and out of bounds indices are ignored.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daProfile`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).

# References

A. Giannetti et al. (2017). *Galactocentric variation of the gas-to-dust ratio and its relation with metallicity*. Astronomy and Astrophysics, **606**, L12. [doi:10.1051/0004-6361/201731728](https://doi.org/10.1051/0004-6361/201731728)
"""
function compareGiannetti2017(
    simulation_paths::Vector{String},
    slice::IndexType;
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    title::Union{Symbol,<:AbstractString}="",
    theme::Attributes=Theme(),
)::Nothing

    plot_params = QTY_REGISTRY[:ode_molecular_stellar_mass]

    # Compute the unit and request of the norm
    n_plot_params = QTY_REGISTRY[:ode_dust_mass]
    u_norm        = n_plot_params.unit
    norm_request  = n_plot_params.request

    base_request = mergeRequests(
        plot_params.request,
        norm_request,
        ff_request,
        Dict(plot_params.cp_type=>["POS "]),
    )

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    grid = LinearGrid(0.0u"kpc", 25.0u"kpc", 50)

    if isone(length(simulation_paths))
        base_filename = "$(basename(simulation_paths[1]))_Giannetti2017_radial_profile"
    else
        base_filename = "Giannetti2017_radial_profile"
    end

    plotSnapshot(
        simulation_paths,
        request,
        [lines!];
        output_path,
        base_filename,
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[daProfile],
        da_args=[(:ode_molecular_stellar_mass, grid)],
        da_kwargs=[
            (;
                norm=:ode_dust_mass,
                y_log=plot_params.unit / u_norm,
                filter_function=extra_filter,
                ic_gen=ring(ic_gens, i),
            ) for i in eachindex(simulation_paths)
        ],
        post_processing=ppGiannetti2017!,
        x_unit=u"kpc",
        yaxis_label=L"\log_{10} \, \gamma",
        xaxis_qty_label=L"R",
        theme=merge(
            theme,
            Theme(
                size=(1200, 880),
                Axis=(aspect=nothing, xticks=0:5:25),
                Legend=(halign=:left, valign=:top, nbanks=1, margin=(5, 0, 0, 2)),
            ),
        ),
        sim_labels,
        title,
    )

    return nothing

end

"""
    compareCasey2026(
        simulation_paths::Vector{String};
        <keyword arguments>
    )::Nothing

Plot the gas-to-stellar ratio evolution, comparing with the measurements from Casey et al. (2026).

!!! note

    This method plots one simulation per figure.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. Each simulation will be plotted in a different figure.
  - `slice::IndexType=(:)`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). It works over the longest simulation. Starts at 1 and out of bounds indices are ignored.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daProfile`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
  - `colors::Vector{<:ColorType}=[WONG_RED, WONG_BLUE]`: Colors for the plot lines. The first color is used for the simulation and the second for the Casey et al. (2026) data.
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).

# References

C. M. Casey et al. (2026). *Dust in the Average Galaxy: Attenuation, Emission, and Opacity from 0<z<7*. The Open Journal of Astrophysics, **9**. [doi:10.33232/001c.167549](https://doi.org/10.33232/001c.167549)
"""
function compareCasey2026(
    simulation_paths::Vector{String};
    slice::IndexType=(:),
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    colors::Vector{<:ColorType}=[WONG_RED, WONG_BLUE],
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    theme::Attributes=Theme(),
)::Nothing

    base_request = mergeRequests(
        QTY_REGISTRY[:stellar_mass].request,
        QTY_REGISTRY[:ode_dust_mass].request,
        ff_request,
    )

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    for (i, (simulation_path, label)) in pairs(collect(zip(simulation_paths, sim_labels)))

        temp_folder = joinpath(output_path, "_casey2026")

        plotTimeSeries(
            [simulation_path],
            [lines!];
            output_path=temp_folder,
            filename="stars",
            slice,
            da_functions=[daEvolution],
            da_args=[(:redshift, :stellar_mass)],
            da_kwargs=[
                (;
                    trans_mode,
                    filter_mode,
                    extra_filter,
                    ff_request,
                )
            ],
            y_unit=u"Msun",
            save_figures=false,
            backup_results=true,
        )

        plotTimeSeries(
            [simulation_path],
            [lines!];
            output_path=temp_folder,
            filename="dust",
            slice,
            da_functions=[daEvolution],
            da_args=[(:redshift, :ode_dust_mass)],
            da_kwargs=[
                (;
                    trans_mode,
                    filter_mode,
                    extra_filter,
                    ff_request,
                    ic_gen=ring(ic_gens, i),
                )
            ],
            y_unit=u"Msun",
            save_figures=false,
            backup_results=true,
        )

        current_theme = merge(
            theme,
            Theme(
                size=(1200, 880),
                Axis=(aspect=nothing, xticks=0:10),
                Lines=(linewidth=3,),
                Scatter=(strokewidth=2, strokecolor=:black, markersize=18),
            ),
            DEFAULT_THEME,
            theme_latexfonts(),
        )

        with_theme(current_theme) do

            f = Figure()

            ax = CairoMakie.Axis(
                f[1, 1];
                xlabel=L"z",
                ylabel=L"\log_{10} \, M_\text{dust} \, / \, M_\star",
            )

            jldopen(joinpath(temp_folder, "dust.jld2"), "r") do dust_mass

                jldopen(joinpath(temp_folder, "stars.jld2"), "r") do stars_mass

                    z, Ms = stars_mass["stars"][basename(simulation_path)]
                    _, Md = dust_mass["dust"][basename(simulation_path)]

                    dts = log10.(Md ./ Ms)

                    idxs = map(!isinf, dts)

                    x, y = smoothMovingWindow(z[idxs], dts[idxs]; window_radius=1)

                    lines!(ax, x, y; color=colors[1], label)
                    ppCasey2026!(f, z, Ms; color=colors[2])

                end

            end

            axislegend(
                ax;
                position=(current_theme.Legend.halign[], current_theme.Legend.valign[]),
                nbanks=current_theme.Legend.nbanks[],
            )

            save(joinpath(output_path, "$(basename(simulation_path))_Casey2026.png"), f)

        end

        rm(temp_folder; recursive=true)

    end

    return nothing

end

"""
    compareSun2022Profiles(
        simulation_paths::Vector{String},
        slices::Vector{Int};
        <keyword arguments>
    )::Nothing

Plot four radial profiles in a 2x2 figure, comparing with the measurements from Sun et al. (2022) and Sun et al. (2023):

  - Molecular-to-atomic ratio, ``R_\\mathrm{mol} = \\Sigma_\\mathrm{H2} / \\Sigma_\\mathrm{HI}`` (Sun et al. 2022).
  - Molecular depletion time, ``\\tau_\\mathrm{dep} = \\Sigma_\\mathrm{H2} / \\Sigma_\\mathrm{SFR}`` (Sun et al. 2022).
  - Stellar surface density, ``\\Sigma_\\star`` (Sun et al. 2022).
  - Feedback yield, ``\\Upsilon_\\mathrm{fb} = P_\\mathrm{DE} / \\Sigma_\\mathrm{SFR}`` (Sun et al. 2023). See [`feedbackYield`](@ref).

The profiles go from `R25_RANGE_SUN2022[1]` to `R25_RANGE_SUN2022[2]` (in units of ``R_{25}``), in bins of `RADIAL_BIN_SUN2022`, as the observations. Both gas masses include helium, as in Sun et al. (2022). For the feedback yield, the scale length of the stellar disc is fitted to ``\\Sigma_\\star`` between 0.3 and 0.95 ``R_{25}`` (beyond the bulge, see [`stellarScaleLength`](@ref)).

!!! note

    This method plots several simulations in one figure, `sun2022_profiles.png`.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slices::Vector{Int}`: Selects which snapshot to plot for each simulation, starts at 1 and is independent of the number in the file name. If every snapshot is present, the relation is `slice` = (number in filename) + 1.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daProfile`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example.
  - `r25s::Union{Vector{<:Unitful.Length},Nothing}=nothing`: R25 radius for each simulation. If set to `nothing`, it will be computed with [`computeR25`](@ref).
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend for the simulations.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).

# References

J. Sun et al. (2022). *Molecular Cloud Populations in the Context of Their Host Galaxy Environments: A Multiwavelength Perspective*. The Astronomical Journal, **164(2)**, 43. [doi:10.3847/1538-3881/ac74bd](https://doi.org/10.3847/1538-3881/ac74bd)

J. Sun et al. (2023). *Star Formation Laws and Efficiencies across 80 Nearby Galaxies*. The Astrophysical Journal Letters, **945(2)**, L19. [doi:10.3847/2041-8213/acbd9c](https://doi.org/10.3847/2041-8213/acbd9c)
"""
function compareSun2022Profiles(
    simulation_paths::Vector{String},
    slices::Vector{Int};
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    r25s::Union{Vector{<:Unitful.Length},Nothing}=nothing,
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    theme::Attributes=Theme(),
)::Nothing

    mkpath(output_path)

    if isnothing(r25s)
        r25s = computeR25(simulation_paths, slices; trans_mode, filter_mode)
    end

    ################################################################################################
    # Profiles of the simulations
    ################################################################################################

    # Simulation quantity for each profile
    # Both gas masses include helium, as in Sun et al. (2022)
    quantities = [
        :HI  => :ode_atomic_mass,
        :H2  => :ode_molecular_mass,
        :St  => :stellar_mass,
        :SFR => :observational_sfr,
    ]

    r_min, r_max = R25_RANGE_SUN2022

    grids = [
        LinearGrid(r_min * r25, r_max * r25, ceil(Int, (r_max - r_min) * r25 / RADIAL_BIN_SUN2022))
        for r25 in r25s
    ]

    temp_folder = joinpath(output_path, "_sun2022_profiles")
    rm(temp_folder; force=true, recursive=true)
    mkpath(temp_folder)

    # log10 profile of each quantity (in M⊙ pc^-2 or M⊙ yr^-1 pc^-2), for each simulation
    raw_profiles = Dict(
        name => computeProfiles(
            simulation_paths,
            slices,
            quantity,
            mergeRequests(QTY_REGISTRY[quantity].request, ff_request),
            grids,
            temp_folder;
            trans_mode,
            filter_mode,
            da_kwargs=[
                (;
                    y_log=QTY_REGISTRY[quantity].unit / u"pc"^2,
                    r25=true,
                    flat=true,
                    total=true,
                    cumulative=false,
                    density=true,
                    filter_function=extra_filter,
                    ic_gen=ring(ic_gens, i),
                ) for i in eachindex(simulation_paths)
            ],
        ) for (name, quantity) in quantities
    )

    rm(temp_folder; recursive=true)

    # R / R25 of each simulation (every profile of a simulation has the same grid)
    radii = [first(profile) for profile in raw_profiles[:St]]

    # log10 profiles of each simulation
    profiles = [
        Dict(name => last(raw_profiles[name][i]) for name in first.(quantities))
        for i in eachindex(simulation_paths)
    ]

    for (x, profile, r25) in zip(radii, profiles, r25s)

        # Surface densities, from the log10 profiles
        Σ_atomic    = exp10.(profile[:HI]) .* u"Msun * pc^-2"
        Σ_molecular = exp10.(profile[:H2]) .* u"Msun * pc^-2"
        Σ_star      = exp10.(profile[:St]) .* u"Msun * pc^-2"
        Σ_sfr       = exp10.(profile[:SFR]) .* u"Msun * yr^-1 * pc^-2"

        # Scale length of the stellar disc, fitted beyond the bulge, as in the 3.6 μm bulge-disc
        # decompositions used by Sun et al. (2023)
        R_star = stellarScaleLength(x, profile[:St], r25, (0.3, 0.95))

        Υ_fb = feedbackYield(x .* r25, Σ_atomic, Σ_molecular, Σ_star, Σ_sfr, R_star)

        # log10 R_mol, log10 τ_dep [Gyr], and log10 Υ_fb [km s^-1]
        profile[:Rmol] = profile[:H2] .- profile[:HI]
        profile[:tdep] = profile[:H2] .- profile[:SFR] .- 9.0
        profile[:Ufb]  = finiteLog10.(ustrip.(u"km * s^-1", Υ_fb))

    end

    ################################################################################################
    # Figure
    ################################################################################################

    # (profile, y label) for each panel
    panels = [
        (:Rmol, L"\log_{10} \, \Sigma_\mathrm{H2} \, / \, \Sigma_\mathrm{HI}"),
        (:tdep, L"\log_{10} \, \tau_\mathrm{dep} \, / \, \mathrm{Gyr}"),
        (:St, L"\log_{10} \, \Sigma_\star \, / \, \mathrm{M_\odot \, pc^{-2}}"),
        (:Ufb, L"\log_{10} \, (P_\mathrm{DE} \, / \, \Sigma_\mathrm{SFR}) \, / \, \mathrm{km \, s^{-1}}"),
    ]

    # Makie's default colors, without the first one (close to the black of the observations),
    # so each simulation has the same color in every panel
    colors = Makie.wong_colors()[2:end]

    linewidth = 4

    current_theme = merge(
        theme,
        Theme(
            size=(1700, 1500),
            figure_padding=(5, 25, 5, 10),
            palette=(linestyle=[:solid],),
            Axis=(aspect=nothing,),
            Legend=(nbanks=1, halign=:right, valign=:top, labelsize=35, patchsize=(50, 50)),
            Lines=(; linewidth),
        ),
        DEFAULT_THEME,
        theme_latexfonts(),
    )

    with_theme(current_theme) do

        f = Figure()

        for (i, (quantity, ylabel)) in pairs(panels)

            row, col = cld(i, 2), mod1(i, 2)

            # Only the bottom row shows the x axis
            show_x = row == 2

            ax = CairoMakie.Axis(
                f[row, col];
                xlabel=L"R \, / \, R_{25}",
                ylabel,
                limits=(0.0, 1.0, nothing, nothing),
                xticks=0.0:0.2:1.0,
                xminorticksvisible=show_x,
                xticksvisible=show_x,
                xlabelvisible=show_x,
                xticklabelsvisible=show_x,
            )

            if quantity == :Ufb
                pp_legend = ppSun2023FeedbackYield!(f; linewidth, label="Sun+23")
            else
                pp_legend = ppSun2022Band!(f, quantity; linewidth, label="Sun+22")
            end

            sim_lines = [
                lines!(ax, x, profile[quantity]; color=ring(colors, j))
                for (j, (x, profile)) in enumerate(zip(radii, profiles))
            ]

            # Every panel names its observations, and the third one also the simulations
            if i == 3 && !isnothing(sim_labels)
                Makie.Legend(f[row, col], [pp_legend[1]..., sim_lines...], [pp_legend[2]..., sim_labels...])
            else
                Makie.Legend(f[row, col], pp_legend...)
            end

        end

        save(joinpath(output_path, "sun2022_profiles.png"), f)

    end

    return nothing

end

"""
    compareSun2022Rmol(
        simulation_paths::Vector{String},
        slices::Vector{Int};
        <keyword arguments>
    )::Nothing

Plot the molecular-to-atomic ratio, ``R_\\mathrm{mol} = \\Sigma_\\mathrm{H2} / \\Sigma_\\mathrm{HI}``, as a function of the stellar surface density, ``\\Sigma_\\star``, comparing with the measurements from Sun et al. (2022), and with the HI-to-H2 transition from Leroy et al. (2008).

Each radial bin of the profiles is one point. The profiles go from `R25_RANGE_SUN2022[1]` to `R25_RANGE_SUN2022[2]` (in units of ``R_{25}``), in bins of `RADIAL_BIN_SUN2022`, as the observations. Both gas masses include helium, as in Sun et al. (2022). The x axis covers the range of ``\\Sigma_\\star`` of the observations, and the points of the simulations outside of it are left out.

!!! note

    This method plots several simulations in one figure, `sun2022_rmol_vs_stellar_density.png`.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slices::Vector{Int}`: Selects which snapshot to plot for each simulation, starts at 1 and is independent of the number in the file name. If every snapshot is present, the relation is `slice` = (number in filename) + 1.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daProfile`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example.
  - `r25s::Union{Vector{<:Unitful.Length},Nothing}=nothing`: R25 radius for each simulation. If set to `nothing`, it will be computed with [`computeR25`](@ref).
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend for the simulations.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).

# References

A. K. Leroy et al. (2008). *THE STAR FORMATION EFFICIENCY IN NEARBY GALAXIES: MEASURING WHERE GAS FORMS STARS EFFECTIVELY*. The Astronomical Journal, **136(6)**, 2782. [doi:10.1088/0004-6256/136/6/2782](https://doi.org/10.1088/0004-6256/136/6/2782)

J. Sun et al. (2022). *Molecular Cloud Populations in the Context of Their Host Galaxy Environments: A Multiwavelength Perspective*. The Astronomical Journal, **164(2)**, 43. [doi:10.3847/1538-3881/ac74bd](https://doi.org/10.3847/1538-3881/ac74bd)
"""
function compareSun2022Rmol(
    simulation_paths::Vector{String},
    slices::Vector{Int};
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    r25s::Union{Vector{<:Unitful.Length},Nothing}=nothing,
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    theme::Attributes=Theme(),
)::Nothing

    mkpath(output_path)

    if isnothing(r25s)
        r25s = computeR25(simulation_paths, slices; trans_mode, filter_mode)
    end

    ################################################################################################
    # Profiles of the simulations
    ################################################################################################

    # Simulation quantity for each profile
    # Both gas masses include helium, as in Sun et al. (2022)
    quantities = [:HI => :ode_atomic_mass, :H2 => :ode_molecular_mass, :St => :stellar_mass]

    r_min, r_max = R25_RANGE_SUN2022

    grids = [
        LinearGrid(r_min * r25, r_max * r25, ceil(Int, (r_max - r_min) * r25 / RADIAL_BIN_SUN2022))
        for r25 in r25s
    ]

    temp_folder = joinpath(output_path, "_sun2022_rmol")
    rm(temp_folder; force=true, recursive=true)
    mkpath(temp_folder)

    # log10 profile of each quantity (in M⊙ pc^-2), for each simulation
    raw_profiles = Dict(
        name => computeProfiles(
            simulation_paths,
            slices,
            quantity,
            mergeRequests(QTY_REGISTRY[quantity].request, ff_request),
            grids,
            temp_folder;
            trans_mode,
            filter_mode,
            da_kwargs=[
                (;
                    y_log=QTY_REGISTRY[quantity].unit / u"pc"^2,
                    r25=true,
                    flat=true,
                    total=true,
                    cumulative=false,
                    density=true,
                    filter_function=extra_filter,
                    ic_gen=ring(ic_gens, i),
                ) for i in eachindex(simulation_paths)
            ],
        ) for (name, quantity) in quantities
    )

    rm(temp_folder; recursive=true)

    # Range of log10 Σ⋆ of the observations, which are in bins of 0.1 dex
    log_St = load(SUN2022_DATA_PATH, "Rmol_vs_St")[!, :log_St]
    x_limits = (minimum(log_St) - 0.05, maximum(log_St) + 0.05)

    # (log10 Σ⋆, log10 R_mol) for each simulation, sorted by Σ⋆ (so the lines do not zigzag where
    # Σ⋆ is not monotonic with radius), and without the points outside of the x axis
    points = map(eachindex(simulation_paths)) do i

        log_Σ_star = last(raw_profiles[:St][i])
        log_R_mol  = last(raw_profiles[:H2][i]) .- last(raw_profiles[:HI][i])

        idxs = sortperm(log_Σ_star)
        x    = log_Σ_star[idxs]
        y    = ifelse.(x_limits[1] .<= x .<= x_limits[2], log_R_mol[idxs], NaN)

        (x, y)

    end

    ################################################################################################
    # Figure
    ################################################################################################

    # Makie's default colors, without the first one (close to the black of the observations)
    colors = Makie.wong_colors()[2:end]

    linewidth = 4

    current_theme = merge(
        theme,
        Theme(
            size=(880, 800),
            figure_padding=(5, 25, 5, 10),
            palette=(linestyle=[:solid],),
            Axis=(aspect=nothing,),
            Legend=(nbanks=2, halign=:left, valign=:top, labelsize=35, patchsize=(50, 50)),
            Lines=(; linewidth),
        ),
        DEFAULT_THEME,
        theme_latexfonts(),
    )

    with_theme(current_theme) do

        f = Figure()

        ax = CairoMakie.Axis(
            f[1, 1];
            xlabel=L"\log_{10} \, \Sigma_\star \, / \, \mathrm{M_\odot \, pc^{-2}}",
            ylabel=L"\log_{10} \, \Sigma_\mathrm{H2} \, / \, \Sigma_\mathrm{HI}",
            limits=(x_limits..., nothing, nothing),
            xminorticksvisible=true,
        )

        leroy_legend = ppLeroy2008Transition!(f; linewidth, label="Leroy+08")
        sun_legend   = ppSun2022Band!(f, :Rmol_vs_St; linewidth, label="Sun+22")

        sim_lines = [lines!(ax, x, y; color=ring(colors, i)) for (i, (x, y)) in enumerate(points)]

        legend_elements = [sun_legend[1]..., leroy_legend[1]...]
        legend_labels   = [sun_legend[2]..., leroy_legend[2]...]

        if isnothing(sim_labels)
            Makie.Legend(f[1, 1], legend_elements, legend_labels)
        else
            Makie.Legend(f[1, 1], [legend_elements..., sim_lines...], [legend_labels..., sim_labels...])
        end

        save(joinpath(output_path, "sun2022_rmol_vs_stellar_density.png"), f)

    end

    return nothing

end

"""
    compareMunozMateos2009(
        simulation_paths::Vector{String},
        slices::Vector{Int};
        <keyword arguments>
    )::Nothing

Plot the dust-to-gas ratio, as a radial profile (top panel) and as a function of the oxygen abundance (bottom panel), comparing with Muñoz-Mateos et al. (2009).

  - Top panel: The profiles go from 0 to 1.1 ``R_{25}``, in bins of 0.01 ``R_{25}``, smoothed with a running window of 0.15 ``R_{25}`` (the resolution of the observed profiles, see [`smoothProfile`](@ref)). The surface densities are smoothed before taking their ratio, so it is the ratio of the masses within the window. It is compared with the median profile of Muñoz-Mateos et al. (2009).
  - Bottom panel: The radial bins of each simulation, up to the largest radius of the observed profiles, are grouped in bins of 0.05 dex of their own ``12 + \\log_{10}(\\mathrm{O/H})`` (without smoothing), and both ratios of each O/H bin are ratios of the total masses of its radial bins. The oxygen abundance is from all the gas, including the oxygen locked in dust. It is compared with the scaling for a constant dust-to-metals ratio of Muñoz-Mateos et al. (2009) (Section 4.3.6, Equation 6).

The gas is the neutral gas (atomic + molecular), including helium.

!!! note

    This method plots several simulations in one figure, `munozmateos2009_dust_to_gas.png`.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slices::Vector{Int}`: Selects which snapshot to plot for each simulation, starts at 1 and is independent of the number in the file name. If every snapshot is present, the relation is `slice` = (number in filename) + 1.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daProfile`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example.
  - `r25s::Union{Vector{<:Unitful.Length},Nothing}=nothing`: R25 radius for each simulation. If set to `nothing`, it will be computed with [`computeR25`](@ref).
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend for the simulations.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).

# References

J. Muñoz-Mateos et al. (2009). *RADIAL DISTRIBUTION OF STARS, GAS, AND DUST IN SINGS GALAXIES. II. DERIVED DUST PROPERTIES*. The Astrophysical Journal, **701(2)**, 1965. [doi:10.1088/0004-637X/701/2/1965](https://doi.org/10.1088/0004-637X/701/2/1965)
"""
function compareMunozMateos2009(
    simulation_paths::Vector{String},
    slices::Vector{Int};
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    r25s::Union{Vector{<:Unitful.Length},Nothing}=nothing,
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    theme::Attributes=Theme(),
)::Nothing

    mkpath(output_path)

    if isnothing(r25s)
        r25s = computeR25(simulation_paths, slices; trans_mode, filter_mode)
    end

    ################################################################################################
    # Profiles of the simulations
    ################################################################################################

    # From 0 to 1.1 R25 (beyond the observed profiles, so the running window is complete up to the
    # edge of the plot), in bins of 0.01 R25
    grids = [LinearGrid(0.0 * r25, 1.1 * r25, 110) for r25 in r25s]

    # Request for each pair of profiles
    dg_request = mergeRequests(
        QTY_REGISTRY[:ode_dust_mass].request,
        QTY_REGISTRY[:ode_neutral_mass].request,
        ff_request,
    )
    oh_request = mergeRequests(
        QTY_REGISTRY[:O_gas_mass].request,
        QTY_REGISTRY[:H_gas_mass].request,
        ff_request,
    )

    temp_folder = joinpath(output_path, "_munozmateos2009_dust_to_gas")
    rm(temp_folder; force=true, recursive=true)
    mkpath(temp_folder)

    # Profile of each quantity [M⊙ kpc^-2], for each simulation. The oxygen and hydrogen masses come
    # from the GMET block, which is the metallicity of gas and dust together
    dust, gas, oxygen, hydrogen = map(
        [
            (:ode_dust_mass, dg_request),
            (:ode_neutral_mass, dg_request),
            (:O_gas_mass, oh_request),
            (:H_gas_mass, oh_request),
        ],
    ) do (quantity, request)
        computeProfiles(
            simulation_paths,
            slices,
            quantity,
            request,
            grids,
            temp_folder;
            trans_mode,
            filter_mode,
            da_kwargs=[
                (;
                    r25=true,
                    flat=true,
                    total=true,
                    cumulative=false,
                    density=true,
                    filter_function=extra_filter,
                    ic_gen=ring(ic_gens, i),
                ) for i in eachindex(simulation_paths)
            ],
            y_unit=u"Msun * kpc^-2",
        )
    end

    rm(temp_folder; recursive=true)

    # (R / R25, log10 dust-to-gas ratio) for each simulation
    dg_profiles = map(zip(dust, gas)) do ((x, Σ_dust), (_, Σ_gas))
        log_dust = finiteLog10.(smoothProfile(x, Σ_dust, 0.15))
        log_gas  = finiteLog10.(smoothProfile(x, Σ_gas, 0.15))
        (x, log_dust .- log_gas)
    end

    # Edges of the bins of 12 + log10(O/H)
    oh_range = (8.7, 9.6)
    oh_edges = oh_range[1]:0.05:oh_range[2]

    # Largest radius of the observed profiles [R25]
    r_max = maximum(load(MUNOZMATEOS2009_DATA_PATH, "R25"))

    # O/H is the number ratio of oxygen to hydrogen atoms: (M_O / A_O) / (M_H / A_H)
    log_mass_to_number = log10(uconvert(Unitful.NoUnits, ATOMIC_WEIGHTS[:H] / ATOMIC_WEIGHTS[:O]))

    # (12 + log10(O/H), log10 dust-to-gas ratio) per O/H bin, for each simulation. The radial bins
    # have the same width, so the mass of each one is ∝ Σ R. Empty O/H bins are left as gaps (NaN)
    dg_vs_oh = map(zip(dust, gas, oxygen, hydrogen)) do ((x, Σ_dust), (_, Σ_gas), (_, Σ_O), (_, Σ_H))

        oh = 12.0 .+ finiteLog10.(Σ_O ./ Σ_H) .+ log_mass_to_number

        oh_bins = fill(NaN, length(oh_edges) - 1)
        dg_bins = fill(NaN, length(oh_edges) - 1)

        for i in eachindex(oh_bins)

            idxs = (oh_edges[i] .<= oh .< oh_edges[i + 1]) .& (x .<= r_max)

            any(idxs) || continue

            M_dust, M_gas, M_O, M_H = (sum(x[idxs] .* Σ[idxs]) for Σ in (Σ_dust, Σ_gas, Σ_O, Σ_H))

            oh_bins[i] = 12.0 + finiteLog10(M_O / M_H) + log_mass_to_number
            dg_bins[i] = finiteLog10(M_dust / M_gas)

        end

        (oh_bins, dg_bins)

    end

    ################################################################################################
    # Figure
    ################################################################################################

    ylabel = L"\log_{10} \, \Sigma_\mathrm{dust} \, / \, \Sigma_\mathrm{HI + H2}"

    # Makie's default colors, without the first one (close to the black of the observations),
    # so each simulation has the same color in both panels
    colors = Makie.wong_colors()[2:end]

    linewidth = 4

    current_theme = merge(
        theme,
        Theme(
            size=(880, 1600),
            figure_padding=(5, 25, 5, 10),
            palette=(linestyle=[:solid],),
            Axis=(aspect=nothing,),
            Legend=(nbanks=1, halign=:right, valign=:top, labelsize=35, patchsize=(50, 50)),
            Lines=(; linewidth),
        ),
        DEFAULT_THEME,
        theme_latexfonts(),
    )

    with_theme(current_theme) do

        f = Figure()

        ############################################################################################
        # Dust-to-gas ratio profile
        ############################################################################################

        ax_1 = CairoMakie.Axis(
            f[1, 1];
            xlabel=L"R \, / \, R_{25}",
            ylabel,
            limits=(0.0, 1.0, nothing, nothing),
            xticks=0.0:0.2:1.0,
            xminorticksvisible=true,
        )

        pp_legend = ppMunozMateos2009Band!(f, :Dtot; linewidth, label="Muñoz-Mateos+09")

        sim_lines = [lines!(ax_1, x, y; color=ring(colors, i)) for (i, (x, y)) in enumerate(dg_profiles)]

        if isnothing(sim_labels)
            Makie.Legend(f[1, 1], pp_legend...)
        else
            Makie.Legend(f[1, 1], [pp_legend[1]..., sim_lines...], [pp_legend[2]..., sim_labels...])
        end

        ############################################################################################
        # Dust-to-gas ratio vs. oxygen abundance
        ############################################################################################

        ax_2 = CairoMakie.Axis(
            f[2, 1];
            xlabel=L"12 + \log_{10}(\mathrm{O/H})",
            ylabel,
            limits=(oh_range..., nothing, nothing),
            xminorticksvisible=true,
        )

        pp_legend = ppMunozMateos2009Scaling!(f; x_range=oh_range, linewidth, label="MM09 MW scaling")

        # The simulations are already in the legend of the top panel
        for (i, (oh_bins, dg_bins)) in enumerate(dg_vs_oh)
            lines!(ax_2, oh_bins, dg_bins; color=ring(colors, i))
        end

        Makie.Legend(f[2, 1], pp_legend...; halign=:left)

        save(joinpath(output_path, "munozmateos2009_dust_to_gas.png"), f)

    end

    return nothing

end

"""
    compareEibensteiner2024(
        simulation_paths::Vector{String},
        slice::IndexType;
        <keyword arguments>
    )::Nothing

Plot the molecular-to-atomic ratio (``R_\\mathrm{mol}``) profile, comparing with the fiducial fit from Eibensteiner et al. (2024) (Section 5.2, Equation 16).

!!! note

    This method plots one quantity for several simulations in one figure.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slice::IndexType`: Slice of the simulation, i.e. which snapshots will be plotted. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). It works over the longest simulation. Starts at 1 and out of bounds indices are ignored.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daProfile`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :H2).
  - `r25s::Vector{<:Unitful.Length}=[25.0u"kpc"]`: R25 radius for each simulation.
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend.
  - `title::Union{Symbol,<:AbstractString}=""`: Title for the figure. If left empty, no title is printed. It can also be set to one of the following options:

      + `:physical_time` -> Physical time since the Big Bang.
      + `:lookback_time` -> Physical time left to reach the last snapshot.
      + `:scale_factor`  -> Scale factor (only relevant for cosmological simulations).
      + `:redshift`      -> Redshift (only relevant for cosmological simulations).
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).

# References

C. Eibensteiner et al. (2024). *PHANGS-MeerKAT and MHONGOOSE HI observations of nearby spiral galaxies: Physical drivers of the molecular gas fraction, Rmol*. Astronomy and Astrophysics, *691**, A163. [doi:10.1051/0004-6361/202449944](https://doi.org/10.1051/0004-6361/202449944)
"""
function compareEibensteiner2024(
    simulation_paths::Vector{String},
    slice::IndexType;
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    r25s::Vector{<:Unitful.Length}=[25.0u"kpc"],
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    title::Union{Symbol,<:AbstractString}="",
    theme::Attributes=Theme(),
)::Nothing

    base_request = mergeRequests(
        QTY_REGISTRY[:ode_molecular_stellar_mass].request,
        QTY_REGISTRY[:ode_atomic_mass].request,
        ff_request,
    )

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    grids = [GalaxyInspector.LinearGrid(0.0u"kpc", 1.0 * r25, 15) for r25 in r25s]

    if isone(length(simulation_paths))
        base_filename = "$(basename(simulation_paths[1]))_Eibensteiner2024_Rmol_profile"
    else
        base_filename = "Eibensteiner2024_Rmol_profile"
    end

    plotSnapshot(
        simulation_paths,
        request,
        [lines!];
        output_path,
        base_filename,
        slice,
        transform_box=true,
        translation,
        rotation,
        filter_function,
        da_functions=[daProfile],
        da_args=[(:ode_molecular_stellar_mass, ring(grids, i)) for i in eachindex(simulation_paths)],
        da_kwargs=[
            (;
                norm=:ode_atomic_mass,
                y_log=Unitful.NoUnits,
                r25=true,
                flat=true,
                total=true,
                cumulative=false,
                density=false,
                filter_function=extra_filter,
                ic_gen=ring(ic_gens, i),
            ) for i in eachindex(simulation_paths)
        ],
        post_processing=ppEibensteiner2024!,
        yaxis_label=L"\log_{10} \, R_\mathrm{mol}",
        xaxis_qty_label=L"R \, / \, R_{25}",
        theme=merge(
            theme,
            Theme(
                size=(1200, 880),
                Axis=(aspect=nothing, xticks=0:0.2:1),
                Legend=(halign=:left, valign=:bottom, nbanks=1),
            ),
        ),
        sim_labels,
        title,
    )

    return nothing

end

"""
    fractionChange(simulation_paths::Vector{String}, snapshot_n::Int; <keyword arguments>)::Nothing

Write a text file with the relative change in the ODE fractions.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `snapshot_n::Int`: Selects the target snapshot. Starts at 1 and is independent of the number in the file name. If every snapshot is present, the relation is `snapshot_n` = (number in filename) + 1.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daProfile`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example.
  - `components_list::Vector{Vector{Symbol}}=[[:ode_ionized, :ode_atomic, :ode_metals, :ode_dust]]`: List of ODE components to analyze.
"""
function fractionChange(
    simulation_paths::Vector{String},
    snapshot_n::Int;
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    components_list::Vector{Vector{Symbol}}=[[:ode_ionized, :ode_atomic, :ode_metals, :ode_dust]],
)::Nothing

    base_request = mergeRequests(QTY_REGISTRY[:generic_fraction].request, ff_request)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    for (i, simulation_path) in pairs(simulation_paths)

        # Create the output file
        file = open(joinpath(output_path, "fraction_change_for_$(basename(simulation_path)).txt"), "w")

        # Create the data dictionary
        data_dict = makeDataDict(simulation_path, snapshot_n, request)

        translateData!(data_dict, translation...)
        rotateData!(data_dict, rotation...)
        filterData!(data_dict; filter_function)
        filterData!(data_dict; filter_function=extra_filter)

        ic_gen = ring(ic_gens, i)
        components = ring(components_list, i)

        for component in components

            ode_ic = ic_gen(data_dict, component)

            isnothing(ode_ic) && continue

            change, Δm = computeFractionChange(data_dict, component, ode_ic)
            M = computeMass(data_dict, component; ic_gen)

            filter!(!isnan, change)
            filter!(!isnan, Δm)

            (isempty(change) || isempty(Δm) || isempty(M)) && continue

            println(file, "$(component):\n")

            m_ch = round(median(change) * 100.0; sigdigits=3)
            p16_ch = round(quantile(change, 0.16) * 100.0; sigdigits=3)
            p84_ch = round(quantile(change, 0.84) * 100.0; sigdigits=3)
            mx_ch = round(maximum(change) * 100.0; sigdigits=3)
            mn_ch = round(minimum(change) * 100.0; sigdigits=3)

            println(file, "\tMedian change:   $(m_ch) %")
            println(file, "\t16th percentile: $(p16_ch) %")
            println(file, "\t84th percentile: $(p84_ch) %")
            println(file, "\tMaximum change:  $(mx_ch) %")
            println(file, "\tMinimum change:  $(mn_ch) %\n")

            Mch  = sum(Δm)
            Mtot = sum(M)
            fMch = uconvert(Unitful.NoUnits, Mch / Mtot)

            net_mass_change = round(ustrip(u"Msun", Mch); sigdigits=3)
            frac_mass_change = round(fMch * 100.0; sigdigits=3)

            println(file, "\tNet mass change:        $(net_mass_change) M⊙")
            println(file, "\tFractional mass change: $(frac_mass_change) %\n")

        end

        close(file)

    end

    return nothing

end

"""
    cellState(simulation_paths::Vector{String}, snapshot_n::Int; <keyword arguments>)::Nothing

Write a text file with the fraction of cell in different states of star formation.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `snapshot_n::Int`: Selects the target snapshot. Starts at 1 and is independent of the number in the file name. If every snapshot is present, the relation is `snapshot_n` = (number in filename) + 1.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daProfile`](@ref) after `trans_mode` and `filter_mode` are applied. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
"""
function cellState(
    simulation_paths::Vector{String},
    snapshot_n::Int;
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
)::Nothing

    base_request = mergeRequests(Dict(:gas =>["MASS", "FRAC", "RHO "]), ff_request)

    translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    for (i, simulation_path) in pairs(simulation_paths)

        # Create the output file
        file = open(joinpath(output_path, "cell_state_for_$(basename(simulation_path)).txt"), "w")

        println(file, "$(basename(simulation_path)):\n")

        # Create the data dictionary
        data_dict = makeDataDict(simulation_path, snapshot_n, request)

        translateData!(data_dict, translation...)
        rotateData!(data_dict, rotation...)
        filterData!(data_dict; filter_function)
        filterData!(data_dict; filter_function=extra_filter)

        masses    = data_dict[:gas]["MASS"]
        fractions = data_dict[:gas]["FRAC"]
        densities = data_dict[:gas]["RHO "]

        n_cells   = length(masses)
        n_ρ_high  = count(>=(THRESHOLD_DENSITY), densities)
        n_non_nan = count(!isnan, fractions[1, :])

        n_non_nan_f = round((n_non_nan / n_cells) * 100.0; sigdigits=3)
        n_ρ_high_f  = round((n_ρ_high / n_cells) * 100.0; sigdigits=3)

        n_star_forming = 0
        n_old_data     = 0
        n_inconsistent = 0
        for i in eachindex(densities)

            if (densities[i] >= THRESHOLD_DENSITY) && !isnan(fractions[1, i])
                n_star_forming += 1
            end

            if (densities[i] < THRESHOLD_DENSITY) && !isnan(fractions[1, i])
                n_old_data += 1
            end

            if (densities[i] >= THRESHOLD_DENSITY) && isnan(fractions[1, i])
                n_inconsistent += 1
            end

        end

        n_star_forming_f = round((n_star_forming / n_cells) * 100.0; sigdigits=3)
        n_old_data_f     = round((n_old_data / n_cells) * 100.0; sigdigits=3)
        n_inconsistent_f = round((n_inconsistent / n_cells) * 100.0; sigdigits=3)

        println(file, "\tNumber of cells:                        $(n_cells)")
        println(file, "\tNumber of cells with ODE data:          $(n_non_nan) ($(n_non_nan_f) %)")
        println(file, "\tNumber of dense cells (ρ >= 0.19cm^-3): $(n_ρ_high) ($(n_ρ_high_f) %)")
        println(file, "\tNumber of star forming cells:           $(n_star_forming) ($(n_star_forming_f) %)\n")

        println(file, "\tNumber of non star forming cells (due to low density):  $(n_old_data) ($(n_old_data_f) %)")
        println(file, "\tNumber of non star forming cells (due to nan):  $(n_inconsistent) ($(n_inconsistent_f) %)\n")

        close(file)

    end

    return nothing

end

"""
    simulationReport(simulation_paths::Vector{String}; <keyword arguments>)::Nothing

Write a text file with information about a given simulation.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. One text file will be written for each simulation.
  - `output_path::String="."`: Path to the output folder.
"""
function simulationReport(simulation_paths::Vector{String}; output_path::String=".")::Nothing

    for simulation_path in simulation_paths

        # Make a dataframe for the simulation with the following columns:
        #  - DataFrame index         -> :row_id
        #  - Number in the file name -> :numbers
        #  - Scale factor            -> :scale_factors
        #  - Redshift                -> :redshifts
        #  - Physical time           -> :physical_times
        #  - Lookback time           -> :lookback_times
        #  - Snapshot path           -> :snapshot_paths
        #  - Group catalog path      -> :groupcat_paths
        simulation_table = makeSimulationTable(simulation_path)

        # Compute the number of snapshots in the folder
        snapshot_n = count(!ismissing, simulation_table[!, :snapshot_paths])

        # Check that there is at least one snapshot
        (
            !iszero(snapshot_n) ||
            throw(ArgumentError("simulationReport: There are no snapshots in $(simulation_path)"))
        )

        # Compute the number of group catalog files in the folder
        groupcat_n = count(!ismissing, simulation_table[!, :groupcat_paths])

        # Check if the simulation is cosmological
        cosmological = isSimCosmological(simulation_path)

        # cpu.txt file path
        cpu_txt_path = joinpath(simulation_path, CPU_REL_PATH)

        ############################################################################################
        # Print the report header
        ############################################################################################

        mkpath(output_path)

        # Create the output file
        file = open(joinpath(output_path, "report_for_$(basename(simulation_path)).txt"), "w")

        println(file, "#"^100)
        println(file, "\nSimulation name:  $(basename(simulation_path))")
        println(file, "Simulation path:  $(simulation_path)")

        if cosmological
            println(file, "Cosmological:     Yes")
        else
            println(file, "Cosmological:     No")
        end

        if !PHYSICAL_UNITS[] && cosmological
            println(file, "Lenght units:     Comoving\n")
        else
            println(file, "Lenght units:     Physical\n")
        end

        println(file, "#"^100)
        println(file, "\nNumber of snapshots:       $(snapshot_n)")
        println(file, "Number of group catalogs:  $(groupcat_n)\n")
        println(file, "#"^100)

        println(file)

        ############################################################################################
        # Print the time ranges
        ############################################################################################

        if snapshot_n > 1

            min_t, max_t = round.(
                ustrip.(u"Gyr", extrema(simulation_table[!, :physical_times])),
                digits=2,
            )

            println(file, "Time ranges:\n")

            println(file, "Physical time:  $(min_t) - $(max_t) Gyr")

            if cosmological

                # For cosmological simulations print the scale factor and the redshift
                min_a, max_a = round.(extrema(simulation_table[!, :scale_factors]), digits=3)
                min_z, max_z = round.(extrema(simulation_table[!, :redshifts]), digits=3)

                println(file, "Scale factor:   $(min_a) - $(max_a)")
                println(file, "Redshift:       $(max_z) - $(min_z)")

            end

        else

            t = round(ustrip(u"Gyr", simulation_table[1, :physical_times]), digits=2)

            println(file, "Physical time:             $(t) Gyr")

            if cosmological

                # For cosmological simulations print the scale factor and the redshift
                a = round(simulation_table[1, :scale_factors], digits=3)
                z = round(simulation_table[1, :redshifts], digits=3)

                println(file, "Scale factor:              $(a)")
                println(file, "Redshift:                  $(z)")

            end

        end

        # Read the run time from the cpu.txt file
        if isfile(cpu_txt_path)
            cpu_txt_data = readCpuFile(cpu_txt_path, ["total"])["total"]
            run_time     = cpu_txt_data[end, 5]
            println(file, "Run time:       $(formatSeconds(run_time))")
        else
            println(file, "Run time:       Missing cpu.txt file!")
        end

        println(file)

        ############################################################################################
        # Print the first instance of stars and subhalos
        ############################################################################################

        # Set flags to print only the first instance of each condition
        first_star_flag            = false
        first_subhalo_flag         = false
        first_star_in_subhalo_flag = false

        for snapshot_row in eachrow(simulation_table)

            snapshot_path = snapshot_row[:snapshot_paths]

            # Skip this row if there is no snapshot
            !ismissing(snapshot_path) || continue

            # Read the group catalog path
            groupcat_path = snapshot_row[:groupcat_paths]

            # Read the times
            physical_time = round(ustrip(u"Gyr", snapshot_row[:physical_times]), digits=2)
            if cosmological
                # For cosmological simulations read the scale factor and the redshift
                scale_factor = round(snapshot_row[:scale_factors], digits=3)
                redshift = round(snapshot_row[:redshifts], digits=3)
            end

            # Count how many stars there are in this snapshot
            star_number = countStars(snapshot_path)

            # Check if there is subfind information in the group catalog file
            subfind_active = isSubfindActive(groupcat_path)

            if subfind_active

                # Read the number of halos
                n_groups_total = readGroupCatHeader(groupcat_path).n_groups_total

                # Read the group catalog file
                gc_data = readGroupCatalog(
                    groupcat_path,
                    snapshot_path,
                    Dict(:subhalo => ["S_LenType", "S_CM", "S_Pos"]),
                )

                # Load the group catalog data for the main subhalo
                s_cm       = gc_data[:subhalo]["S_CM"][:, 1]
                s_pos      = gc_data[:subhalo]["S_Pos"][:, 1]
                s_len_type = gc_data[:subhalo]["S_LenType"][:, 1]

                str_scm    = round.(ustrip.(u"Mpc", s_cm), sigdigits=4)
                str_spos   = round.(ustrip.(u"Mpc", s_pos), sigdigits=4)

                s_len_stellar = s_len_type[PARTICLE_INDEX[:stellar] + 1]

                if s_len_stellar >= 1

                    real_stars        = findRealStars(snapshot_path)
                    stellar_n_subhalo = count(real_stars[1:s_len_stellar])

                else

                    stellar_n_subhalo = 0

                end

            end

            function subhaloReport(header::String)::Bool

                println(file, "#"^100)
                println(file, header)
                println(file, "#"^100)

                println(file, "\nSnapshot:               $(basename(snapshot_path))")

                println(file, "Physical time:          $(physical_time) Gyr")
                if cosmological
                    # For cosmological simulations print the scale factor and the redshift
                    println(file, "Scale factor:           $(scale_factor)")
                    println(file, "Redshift:               $(redshift)")
                end

                println(file, "Total number of stars:  $(star_number)")

                if subfind_active

                    println(file, "Number of halos:        $(n_groups_total)")

                    println(file, "\nMain subhalo properties:")

                    println(file, "\n\tNumber of stars:\n\n\t\t$(stellar_n_subhalo)\n")

                    println(file, "\tCenter of mass:\n\n\t\t$(str_scm) $(u"Mpc")\n")
                    println(
                        file,
                        "\tPosition of the particle with the minimum gravitational potential energy: \
                        \n\n\t\t$(str_spos) $(u"Mpc")\n",
                    )

                    println(file, "\t", "#"^62)
                    println(file, "\tNOTE: The number of stellar particles includes wind particles.")
                    println(file, "\t", "#"^62)

                    println(file, "\n\tCell/particle number:\n")

                    for (i, len) in pairs(s_len_type)

                        component = PARTICLE_NAMES[INDEX_PARTICLE[i - 1]]
                        println(file, "\t\t$(component):$(" "^(21 - length(component))) $(len)")

                    end

                else
                    println(file, "\n" * "#"^51)
                    println(file, "There is no subfind information for this snapshot!")
                    println(file, "#"^51 * "\n")
                end

                println(file)

                return true

            end

            ##############
            # First stars
            ##############

            if star_number > 0 && !first_star_flag

                first_star_flag = subhaloReport("First snapshot with star formation:")

            end

            #################
            # First subhalos
            #################

            if subfind_active && !first_subhalo_flag

                first_subhalo_flag = subhaloReport("First snapshot with subfind information:")

            end

            ##################################
            # First stars in the main subhalo
            ##################################

            if subfind_active && !first_star_in_subhalo_flag && stellar_n_subhalo > 0

                first_star_in_subhalo_flag = subhaloReport(
                    "First snapshot with star formation in the main subhalo:"
                )

            end

            # End the loop when all the conditions have been met
            if first_star_flag && first_subhalo_flag && first_star_in_subhalo_flag
                break
            end

        end

        close(file)

    end

    return nothing

end

"""
    snapshotReport(
        simulation_paths::Vector{String},
        slices::Vector{Int};
        <keyword arguments>
    )::Nothing

Write a text file with information about a given snapshot.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. One text file will be written for each simulation.
  - `slices::Vector{Int}`: Selects which snapshots to plot for each simulation, starts at 1 and is independent of the number in the file name. If every snapshot is present, the relation is `slice` = (number in filename) + 1.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be considered in the "filtered" section of the report. For options see [`selectFilter`](@ref).
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
"""
function snapshotReport(
    simulation_paths::Vector{String},
    slices::Vector{Int};
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    ic_gens::Vector{<:Function}=[initialConditionFunction],
)::Nothing

    for (i, simulation_path) in pairs(simulation_paths)

        ############################################################################################
        # Load the relevant values and check for missing files
        ############################################################################################

        # Make a dataframe for the simulation with the following columns:
        #  - DataFrame index         -> :row_id
        #  - Number in the file name -> :numbers
        #  - Scale factor            -> :scale_factors
        #  - Redshift                -> :redshifts
        #  - Physical time           -> :physical_times
        #  - Lookback time           -> :lookback_times
        #  - Snapshot path           -> :snapshot_paths
        #  - Group catalog path      -> :groupcat_paths
        simulation_table = makeSimulationTable(simulation_path)

        # Select the slice for the `i`-th simulation
        slice = ring(slices, i)

        # Get the number in the filename
        snap_number = safeSelect(simulation_table[!, :numbers], slice)

        # Check that the snapshot for `slice` exist
        (
            !isempty(snap_number) ||
            throw(ArgumentError("snapshotReport: There are no snapshots for the slice \
            $(slice), for the simulation $(simulation_path)"))
        )

        # Find the target row
        snapshot_row = simulation_table[slice, :]

        # Read the path to the target snapshot
        snapshot_path = snapshot_row[:snapshot_paths]

        # Check if the snapshot path is missing
        snapshot_filename = "$(SNAP_BASENAME[])_$(lpad(snap_number, 3, "0"))"
        (
            !ismissing(snapshot_path) ||
            throw(ArgumentError("snapshotReport: The snapshot $(snapshot_filename).hdf5 is \
            missing, for the simulation $(simulation_path)"))
        )

        # Read the path to the target group catalog file
        groupcat_path = snapshot_row[:groupcat_paths]

        # Check if the simulation is cosmological
        cosmological = isSnapCosmological(snapshot_path)

        # Read the physical time since the Big Bang
        physical_time = round(ustrip(u"Gyr", snapshot_row[:physical_times]), digits=2)

        # Compute the number of snapshots in the folder
        snapshot_length = count(!ismissing, simulation_table[!, :snapshot_paths])

        # Compute the number of group catalog files in the folder
        groupcat_length = count(!ismissing, simulation_table[!, :groupcat_paths])

        ############################################################################################
        # Read the data in the snapshot and group catalog file
        ############################################################################################

        # Select one snapshot file
        if isfile(snapshot_path)
            file_path = snapshot_path
        else
            file_path = minimum(glob("$(SNAP_BASENAME[])_*.*.hdf5", snapshot_path))
        end

        physical_components = [:gas, :dark_matter, :stellar, :black_hole]

        # Detect which of the main physical components are present in the snapshot
        component_list = h5open(file_path, "r") do snapshot

            cp_types_in_snap = [get(PARTICLE_TYPE, key, nothing) for key in keys(snapshot)]

            filter!(in(physical_components), cp_types_in_snap)

            cp_types_in_snap

        end

        # Select the filter function, translation, rotation, and request dictionary
        base_request = mergeRequests(
            Dict(component => ["POS ", "MASS", "VEL "] for component in component_list),
            Dict(
                :gas => [
                    "NHP ",
                    "NH  ",
                    "PRES",
                    "GZ  ",
                    "GDZ ",
                    "GMET",
                    "RHO ",
                    "ID  ",
                    "ODIT",
                    "PARU",
                    "PARL",
                    "TAUS",
                    "RHOC",
                    "PARZ",
                    "PARH",
                    "ETAD",
                    "ETAI",
                    "PARR",
                    "PAZN",
                    "COLF",
                    "FRAC",
                    "SFFL",
                ],
                :stellar => [
                    "GAGE",
                    "ODIT",
                    "PARU",
                    "PARL",
                    "TAUS",
                    "RHOC",
                    "PARZ",
                    "PARH",
                    "ETAD",
                    "ETAI",
                    "PARR",
                    "PAZN",
                    "COLF",
                    "GMAS",
                    "GSFR",
                    "GPRE",
                    "ID  ",
                ],
            ),
        )

        translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
        filter_function, request = selectFilter(filter_mode, trans_request)

        # Create the data dictionary
        data_dict = makeDataDict(simulation_path, slice, request, simulation_table)

        ############################################################################################
        # Global properties function
        ############################################################################################

        function printGlobalProperties(dd::Dict, box_string::String)::Nothing

            println(file, "\nGlobal properties ($(box_string)):")

            ##############################################################
            # Print the total number of cells/particles in each component
            ##############################################################

            println(file, "\n\tCell/particle number ($(box_string)):\n")

            total_count = 0

            for component in component_list

                count       = length(dd[component]["MASS"])
                title       = rpad("$(PARTICLE_NAMES[component]):", 25)
                total_count += count

                println(file, "\t\t$(title)$(count)")

            end

            println(file, "\n\t\tTotal count:             $(total_count)\n")

            #########################################
            # Print the total mass of each component
            #########################################

            println(file, "\tMasses ($(box_string)):\n")

            total_mass = 0.0u"Msun"

            for component in component_list

                mass       = integrateQty(dd, Symbol(component, :_mass))
                total_mass += mass
                title      = rpad("$(PARTICLE_NAMES[component]):", 25)

                println(file, "\t\t$(title)$(round(mass, sigdigits=3))")

            end

            str_total_mass = round(total_mass, sigdigits=3)

            println(file, "\n\t\tTotal mass:              $(str_total_mass)\n")

            if :gas ∈ component_list

                #######################################
                # Print the mass of each gas component
                #######################################

                println(file, "\tGas component masses ($(box_string)):\n")

                if isSimSFM(simulation_path)

                    gas_components = [
                        :ode_ionized,
                        :ode_atomic,
                        :ode_molecular,
                        :ode_stellar,
                        :ode_metals,
                        :ode_dust,
                        :ode_molecular_stellar,
                        :ode_neutral,
                        :ode_cold,
                    ]

                    gas_labels = [
                        "ODE ionized",
                        "ODE atomic",
                        "ODE molecular",
                        "ODE stellar",
                        "ODE metals",
                        "ODE dust",
                        "ODE molecular + stellar",
                        "ODE neutral",
                        "ODE cold",
                    ]

                    r_pad = 30

                else

                    gas_components = [
                        :ionized,
                        :br_atomic,
                        :br_molecular,
                        :neutral,
                        :Z_gas,
                        :dust_gas,
                    ]

                    gas_labels = [
                        "Ionized",
                        "BR atomic",
                        "BR molecular",
                        "Neutral",
                        "Metals",
                        "Dust",
                    ]

                    r_pad = 25

                end

                gas_mass = integrateQty(dd, :gas_mass)

                for (gas_component, gas_label) in zip(gas_components, gas_labels)

                    mass = integrateQty(
                        dd,
                        Symbol(gas_component, :_mass);
                        ic_gen=ring(ic_gens, i),
                    )
                    percent  = round((mass / gas_mass) * 100, sigdigits=4)
                    str_mass = round(mass, sigdigits=3)
                    title    = rpad("$(gas_label) mass:", r_pad)

                    println(file, "\t\t$(title)$(str_mass ) ($(percent)% of the total gas mass)")

                end

                ###################################################################
                # Print the fraction of gas cells that have entered the SF routine
                ###################################################################

                sffl = dd[:gas]["SFFL"]

                if !isempty(sffl)

                    println(
                        file,
                        "\n\tFraction of gas cells that have entered the SF routine ($(box_string)):\n"
                    )

                    gas_masses = scatterQty(dd, :gas_mass)

                    total_number       = length(gas_masses)
                    stellar_gas_number = count(isone, sffl)
                    fraction           = (stellar_gas_number / total_number) * 100

                    stellar_gas_mass = sum(gas_masses[Bool[sffl...]])
                    mass_fraction    = (stellar_gas_mass / sum(gas_masses)) * 100

                    println(file, "\t\t$(round(fraction, sigdigits=3))% of the cells")
                    println(file, "\t\t$(round(mass_fraction, sigdigits=3))% of the mass\n")

                end

            end

            ##################
            # ODEs parameters
            ##################

            sfm_quantities = [
                :integration_time,
                :parameter_uvb,
                :parameter_lwb,
                :tau_s,
                :parameter_cell_density,
                :parameter_metallicity,
                :parameter_column_height,
                :parameter_eta_d,
                :parameter_eta_i,
                :parameter_r,
                :parameter_zsn,
                :gas_mass,
                :gas_sfr,
                :gas_pressure,
            ]

            sfm_labels = [
                "Integration time",
                "UVB",
                "LWB",
                "τ_S",
                "Cell density",
                "Initial metallicity",
                "Column height",
                "η_diss",
                "η_ion",
                "Mass recycling parameter (R)",
                "Metallicity of the supernova ejecta (Zsn)",
                "Parent gas cell mass",
                "Parent gas cell SFR",
                "Parent gas cell pressure",
            ]

            sfm_units = [
                u"Myr",
                u"Myr^-1",
                u"Myr^-1",
                u"Myr",
                u"cm^-3",
                Unitful.NoUnits,
                u"pc",
                Unitful.NoUnits,
                Unitful.NoUnits,
                Unitful.NoUnits,
                Unitful.NoUnits,
                u"Msun",
                u"Msun * yr^-1",
                u"dyn * cm^-2",
            ]

            ##############################################################
            # Print the ODEs parameters for the gas that has formed stars
            ##############################################################

            println(file, "\tProperties of the gas that has formed stars ($(box_string)):\n")

            iterator = zip(sfm_quantities, sfm_labels, sfm_units)

            for (quantity, label, unit) in collect(iterator)

                qty_symbol = Symbol(:ode_stellar_, quantity)

                values = filter(!isnan, ustrip.(unit, scatterQty(dd, qty_symbol)))

                println(file, "\t\t$(label):\n")

                if isempty(values)
                    println(file, "\t\t\tNot present!\n")
                    continue
                end

                if quantity == :parameter_metallicity
                    values = values ./ SOLAR_METALLICITY[]
                    unit = "Z⊙"
                end

                qty_p50 = round(median(values), sigdigits=4)
                qty_min = round(minimum(values), sigdigits=4)
                qty_max = round(maximum(values), sigdigits=4)

                println(file, "\t\t\tMedian:  $(qty_p50) $(unit)")
                println(file, "\t\t\tMinimum: $(qty_min) $(unit)")
                println(file, "\t\t\tMaximum: $(qty_max) $(unit)\n")

            end

            ##############################################
            # Print the ODEs parameters for the gas cells
            ##############################################

            gas_sfm_idxs = 1:11

            println(file, "\tODE parameters for the gas cells ($(box_string)):\n")

            iterator = zip(sfm_quantities, sfm_labels, sfm_units)

            for (quantity, label, unit) in collect(iterator)[gas_sfm_idxs]

                qty_symbol = Symbol(:ode_gas_, quantity)

                values = filter(!isnan, ustrip.(unit, scatterQty(dd, qty_symbol)))

                println(file, "\t\t$(label):\n")

                if isempty(values)
                    println(file, "\t\t\tNot present!\n")
                    continue
                end

                if quantity == :parameter_metallicity
                    values = values ./ SOLAR_METALLICITY[]
                    unit = "Z⊙"
                end

                qty_p50 = round(median(values), sigdigits=4)
                qty_min = round(minimum(values), sigdigits=4)
                qty_max = round(maximum(values), sigdigits=4)

                println(file, "\t\t\tMedian:  $(qty_p50) $(unit)")
                println(file, "\t\t\tMinimum: $(qty_min) $(unit)")
                println(file, "\t\t\tMaximum: $(qty_max) $(unit)\n")

            end

            return nothing

        end

        ############################################################################################
        # Print the report header
        ############################################################################################

        # Create the output file
        filename = "$(snapshot_filename)_of_$(basename(simulation_path))"
        file = open(joinpath(mkpath(output_path), "report_for_$(filename).txt"), "w")

        println(file, "#"^100)
        println(file, "\nSimulation name:     $(basename(simulation_path))")

        println(file, "Snapshot path:       $(snapshot_path)")
        println(file, "Snapshot number:     $(slice) (of $(snapshot_length))\n")

        if isSubfindActive(groupcat_path)

            n_groups_total = readGroupCatHeader(groupcat_path).n_groups_total
            gc_data        = readGroupCatalog(groupcat_path, snapshot_path, Dict(:group => ["G_Nsubs"]))
            n_subfinds     = gc_data[:group]["G_Nsubs"][1]

            println(file, "Subfind path:        $(groupcat_path)")
            println(file, "Subfind number:      $(slice) (of $(groupcat_length))\n")

            println(file, "Number of halos:     $(n_groups_total)")
            println(file, "Number of subhalos:  $(n_subfinds) (in the main halo)\n")

        end

        println(file, "#"^100)
        println(file)

        if cosmological
            # For cosmological simulations print the scale factor and the redshift
            scale_factor = round(snapshot_row[:scale_factors], digits=3)
            redshift     = round(snapshot_row[:redshifts], digits=3)
            println(file, "Cosmological:        Yes")
            println(file, "Scale factor:        $(scale_factor)")
            println(file, "Redshift:            $(redshift)")
        else
            println(file, "Cosmological:        No")
        end

        println(file, "Physical time:       $(physical_time) Gyr")

        if !PHYSICAL_UNITS[] && cosmological
            println(file, "Lenght units:        Comoving\n")
        else
            println(file, "Lenght units:        Physical\n")
        end

        ######################################
        # Print the fraction of in-situ stars
        ######################################

        if snapshot_length >= 2 && isSubfindActive(groupcat_path)

            insitu_idx = filterByBirthPlace(data_dict, :exsitu)[:stellar]

            iMs = sum(data_dict[:stellar]["MASS"][insitu_idx]; init=0.0u"Msun")
            tMs = sum(data_dict[:stellar]["MASS"]; init=0.0u"Msun")
            insitu_fraction = round(uconvert.(Unitful.NoUnits, (iMs / tMs) * 100); sigdigits=2)


            println(file, "#"^100)

            println(
                file,
                "\nFraction of in-situ stars in the main subhalo:\t$(insitu_fraction)%\n"
            )

        end

        ############################################################################################
        # Print the global properties of the full simulation box
        ############################################################################################

        println(file, "#"^100)
        println(file, "Full simulation box")
        println(file, "#"^100)

        printGlobalProperties(data_dict, "full simulation box")

        ############################################################################################
        # Print the global properties of the filtered simulation box
        ############################################################################################

        translateData!(data_dict, translation...)
        rotateData!(data_dict, rotation...)
        filterData!(data_dict; filter_function)

        println(file, "#"^100)
        println(file, "Filtered box with:\n")

        println(file, "\tTranslation: $(translation)")
        println(file, "\tRotation:    $(rotation[1:2])")

        if filter_mode isa Symbol
            println(file, "\tFilter mode: :$(filter_mode)")
        else
            println(file, "\tFilter function: $(String(Symbol(filter_function)))")
        end

        println(file, "#"^100)

        printGlobalProperties(data_dict, "filtered box")

        ############################################################################################
        # Print some characteristic radii
        ############################################################################################

        if :gas in component_list

            if isSimSFM(simulation_path)

                components = [
                    :stellar,
                    :gas,
                    :ode_ionized,
                    :ode_atomic,
                    :ode_molecular,
                    :ode_stellar,
                    :ode_metals,
                    :ode_dust,
                    :ode_molecular_stellar,
                    :ode_neutral,
                    :ode_cold,
                ]

                labels = [
                    "stellar",
                    "total gas",
                    "ODE ionized gas",
                    "ODE atomic gas",
                    "ODE molecular gas",
                    "ODE stellar gas",
                    "ODE metals",
                    "ODE dust",
                    "ODE molecular + stellar",
                    "ODE neutral",
                    "ODE cold",
                ]

            else

                components = [
                    :stellar,
                    :gas,
                    :ionized,
                    :br_atomic,
                    :br_molecular,
                    :neutral,
                    :Z_gas,
                    :dust_gas,
                ]

                labels = [
                    "stellar",
                    "total gas",
                    "ionized gas",
                    "BR atomic gas",
                    "BR molecular gas",
                    "neutral gas",
                    "metals",
                    "dust",
                ]

            end

            disc_idxs = filterBySphere(data_dict, 0.0u"kpc", DISK_R[], :zero)

            println(file, "Characteristic radii (filtered box):\n")

            ############
            # Print R25
            ############

            R25 = ustrip(u"kpc", computeR25(data_dict))

            println(file, "\tR25 = $(round(R25, sigdigits=4)) kpc\n")

            for (component, label) in zip(components, labels)

                masses = scatterQty(data_dict, Symbol(component, :_mass); ic_gen=ring(ic_gens, i))

                if !isempty(masses)

                    if component == :stellar
                        mass_inside = masses[disc_idxs[:stellar]]
                        pos_inside  = data_dict[:stellar]["POS "][:, disc_idxs[:stellar]]
                    else
                        mass_inside = masses[disc_idxs[:gas]]
                        pos_inside  = data_dict[:gas]["POS "][:, disc_idxs[:gas]]
                    end

                    mass_radius_90 = computeMassRadius(pos_inside, mass_inside)
                    mass_radius_95 = computeMassRadius(pos_inside, mass_inside; percent=95.0)

                    mass_radius_90_str = round(ustrip(u"kpc", mass_radius_90), sigdigits=4)
                    mass_radius_95_str = round(ustrip(u"kpc", mass_radius_95), sigdigits=4)

                    println(file, "\tRadius containing X% of the $(label) mass (r < $(DISK_R[])):\n")
                    println(file, "\t\t$(mass_radius_90_str) $(u"kpc") (90%)")
                    println(file, "\t\t$(mass_radius_95_str) $(u"kpc") (95%)\n")

                end

            end

        end

        close(file)

    end

    return nothing

end

"""
    quantityReport(
        simulation_paths::Vector{String},
        quantity::Symbol;
        <keyword arguments>
    )::Nothing

Write a text file with information about a given `quantity`.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. One text file will be written for each simulation.
  - `quantity::Symbol`: Target quantity. Has to be one of the valid quantities of [`scatterQty`](@ref).
  - `slice::IndexType=(:)`: Slice of the simulation, i.e. which snapshots will be analyzed. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).
"""
function quantityReport(
    simulation_paths::Vector{String},
    quantity::Symbol;
    slice::IndexType=(:),
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    ic_gens::Vector{<:Function}=[initialConditionFunction],
)::Nothing

    plot_params = QTY_REGISTRY[quantity]

    da_functions = [
        dd -> uconvert.(plot_params.unit, scatterQty(dd, quantity; ic_gen=ring(ic_gens, i)))
        for i in eachindex(simulation_paths)
    ]

    return quantityReport(
        simulation_paths,
        plot_params.request;
        da_functions,
        slice,
        output_path,
        label=string(quantity),
        trans_mode,
        filter_mode,
    )

end

"""
    quantityReport(
        simulation_paths::Vector{String},
        base_request::Dict{Symbol,Vector{String}};
        <keyword arguments>
    )::Nothing

Write a text file with information about a the results of applying `da_function` to each snapshot.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. One text file will be written for each simulation.
  - `base_request::Dict{Symbol,Vector{String}}`: Dictionary with the shape `cell/particle type` -> [`block`, `block`, ...], where the possible types are the keys of [`PARTICLE_INDEX`](@ref), and the possible quantities are the keys of [`QUANTITIES`](@ref). Which data blocks are needed depends on `da_function`.
  - `da_functions::Vector{<:Function}=[getNothing]`: Data analysis functions (one per simulation). Each must have the same signature as the examples in `./src/analysis/data_analysis.jl`, but they should only return an Array.
  - `da_arg::Tuple=()`: Psitional arguments for the data analysis function.
  - `da_kwarg::NamedTuple=(;)`: Keyword arguments for the data analysis function.
  - `slice::IndexType=(:)`: Slice of the simulation, i.e. which snapshots will be analyzed. It can be an integer (a single snapshot), a vector of integers (several snapshots), an `UnitRange` (e.g. 5:13), an `StepRange` (e.g. 5:2:13) or (:) (all snapshots). Starts at 1 and out of bounds indices are ignored.
  - `output_path::String="."`: Path to the output folder.
  - `label::Union{String,Nothing}=nothing``: Label for the output filename. If set to `nothing`, it will be `"quantity"`.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `show_progress::Bool=true`: If a progress bar will be shown.
"""
function quantityReport(
    simulation_paths::Vector{String},
    base_request::Dict{Symbol,Vector{String}};
    da_functions::Vector{<:Function}=[getNothing],
    da_arg::Tuple=(),
    da_kwarg::NamedTuple=(;),
    slice::IndexType=(:),
    output_path::String=".",
    label::Union{String,Nothing}=nothing,
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    show_progress::Bool=true,
)::Nothing

    for (i, simulation_path) in pairs(simulation_paths)

        simulation_name = basename(simulation_path)
        cosmological    = isSimCosmological(simulation_path)
        da_function     = ring(da_functions, i)

        ############################################################################################
        # Load the relevant values and check for missing files
        ############################################################################################

        # Make a dataframe for the simulation with the following columns:
        #  - DataFrame index         -> :row_id
        #  - Number in the file name -> :numbers
        #  - Scale factor            -> :scale_factors
        #  - Redshift                -> :redshifts
        #  - Physical time           -> :physical_times
        #  - Lookback time           -> :lookback_times
        #  - Snapshot path           -> :snapshot_paths
        #  - Group catalog path      -> :groupcat_paths
        simulation_table = makeSimulationTable(simulation_path)

        # Compute the number of snapshots in the folder
        snapshot_n = count(!ismissing, simulation_table[!, :snapshot_paths])

        # Check that there is at least one snapshot
        (
            !iszero(snapshot_n) ||
            throw(ArgumentError("quantityReport: There are no snapshots in $(simulation_path)"))
        )

        # Compute the number of group catalog files in the folder
        groupcat_n = count(!ismissing, simulation_table[!, :groupcat_paths])

        # Get the snapshot paths
        snapshot_paths = safeSlice(simulation_table[!, :snapshot_paths], slice)

        # Check that the snapshots for `slice` exist
        (
            !isempty(snapshot_paths) ||
            throw(ArgumentError("quantityReport: There are no snapshots for the slice \
            $(slice), for the simulation $(simulation_path)"))
        )

        # Get the snapshot paths
        global_indices = safeSlice(simulation_table[!, :row_id], slice)

        # Get the number in the filename
        snapshot_numbers = safeSlice(simulation_table[!, :numbers], slice)

        # Get the times and redshifts
        physical_times = safeSlice(simulation_table[!, :physical_times], slice)
        redshifts      = safeSlice(simulation_table[!, :redshifts], slice)

        if isnothing(label)
            qty_str = "quantity"
        else
            qty_str = label
        end

        # Create the output file
        file = open(
            joinpath(mkpath(output_path),
            "$(qty_str)_report_for_$(simulation_name).txt"),
            "w",
        )

        # Select the filter function, translation, rotation, and request dictionary
        translation, rotation, trans_request = selectTransformation(trans_mode, base_request)
        filter_function, request = selectFilter(filter_mode, trans_request)

        ############################################################################################
        # Print the header
        ############################################################################################

        println(file, "#"^100)
        println(file, "\nSimulation name:  $(simulation_name)")

        println(file, "\nNumber of snapshots:       $(snapshot_n)")
        println(file, "Number of group catalogs:  $(groupcat_n)\n")

        println(file, "#"^100)

        println(file, "\nTranslation:   $(translation)")
        println(file, "Rotation:      $(rotation[1:2])")

        if filter_mode isa Symbol
            println(file, "Filter mode:   :$(filter_mode)")
        else
            println(file, "Filter function:  $(String(Symbol(filter_function)))")
        end

        if !PHYSICAL_UNITS[] && cosmological
            println(file, "Lenght units:  Comoving\n")
        else
            println(file, "Lenght units:  Physical\n")
        end

        println(file, "#"^100)

        println(file)

        ############################################################################################
        # Print statistics of `quantity` for every snapshot
        ############################################################################################

        iterator = zip(snapshot_paths, global_indices, snapshot_numbers, physical_times, redshifts)

        prog_bar = Progress(
            length(iterator),
            dt=0.5,
            desc="Writing the quantity report for simulation $(simulation_name)... ",
            color=:blue,
            barglyphs=BarGlyphs("|#  |"),
            enabled=show_progress,
        )

        for (snapshot_path, global_index, snapshot_number, physical_time, redshift) in iterator

            if ismissing(snapshot_path)
                println(file, "Snapshot:  snap_$(lpad(snapshot_number, 3, '0')).hdf5 is missing!\n")
                next!(prog_bar)
                continue
            else
                println(file, "Snapshot:       $(snapshot_path)")
                println(file, "Physical time:  $(round(ustrip(u"Gyr", physical_time); sigdigits=3)) Gyr")
                println(file, "Redshift:       $(round(redshift; sigdigits=3))\n")
            end

            # Create the data dictionary
            data_dict = makeDataDict(simulation_path, global_index, request, simulation_table)

            # Translate, rotate, and filter the data
            translateData!(data_dict, translation...)
            rotateData!(data_dict, rotation...)
            filterData!(data_dict; filter_function)

            # Apply the data analysis function
            quantity_values = da_function(data_dict; da_arg..., da_kwarg...)

            if isnothing(quantity_values)
                println(file, "\tThe data analysis function returned `nothing`!\n")
                next!(prog_bar)
                continue
            end

            (
                isa(quantity_values, AbstractArray) ||
                throw(ArgumentError("quantityReport: `da_functions` must return an array, but I got \
                $(typeof(quantity_values)) instead."))
            )

            # Ignore NaN and Inf values
            filter!(!isnan, quantity_values)
            filter!(!isinf, quantity_values)

            if !isempty(quantity_values)

                println(file, "\tNumber of particles/cells:  $(length(quantity_values))\n")

                mean_qty  = mean(quantity_values)
                std_qty   = std(quantity_values)
                extre_qty = extrema(quantity_values)

                println(file, "\tMean:             $(round(mean_qty; digits=2))")
                println(file, "\tSTD:              $(round(std_qty; digits=2))")
                println(file, "\tMinimum:          $(round(extre_qty[1]; digits=2))")
                println(file, "\tMaximum:          $(round(extre_qty[2]; digits=2))\n")

                for p in [10, 25, 50, 75, 90]
                    percentile_qty = percentile(quantity_values, p)
                    println(file, "\tPercentile $(p)%:   $(round(percentile_qty; digits=2))")
                end

            else

                println(file, "\tThere are no valid data point in this snapshot!")

            end

            println(file)

            next!(prog_bar)

        end

        close(file)

    end

    return nothing

end

"""
    compareGasObservations(
        simulation_paths::Vector{String},
        slices::Vector{Int};
        <keyword arguments>
    )::Nothing

Compare the gas of the simulations with observations of nearby disc galaxies, in a 2x2 figure:

  - Top left: radial profile of the molecular-to-atomic ratio, ``R_\\mathrm{mol} = \\Sigma_\\mathrm{H2} / \\Sigma_\\mathrm{HI}`` (Sun et al. 2022).
  - Top right: radial profile of the molecular depletion time, ``\\tau_\\mathrm{dep} = \\Sigma_\\mathrm{H2} / \\Sigma_\\mathrm{SFR}`` (Sun et al. 2022).
  - Bottom left: ``R_\\mathrm{mol}`` as a function of the stellar surface density, ``\\Sigma_\\star`` (Sun et al. 2022), with the HI-to-H2 transition from Leroy et al. (2008).
  - Bottom right: resolved molecular Kennicutt-Schmidt law (Sun et al. 2023).

The profiles go from `R25_RANGE_SUN2022[1]` to `R25_RANGE_SUN2022[2]` (in units of ``R_{25}``), in bins of `RADIAL_BIN_SUN2022`, as the observations. Both gas masses include helium, as in Sun et al. (2022). In the bottom left panel, each radial bin of the profiles is one point, and the x axis covers the range of ``\\Sigma_\\star`` of the observations (the points of the simulations outside of it are left out).

The Kennicutt-Schmidt law is computed as in [`kennicuttSchmidtLaw`](@ref) with `quantity` = :molecular, `reduce_grid` = :square, and `plot_type` = :scatter: the face-on projection of a cube of side `ks_grid_size`, in pixels of side `ks_bin_size`, in physical units, with the SFR given by the stars younger than `age_limit`. As in that function, `extra_filter` is not applied to the Kennicutt-Schmidt law (the cube already limits the volume).

!!! note

    This method plots several simulations in one figure, `gas_observations.png`.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`. All the simulations will be plotted together.
  - `slices::Vector{Int}`: Selects which snapshot to plot for each simulation, starts at 1 and is independent of the number in the file name. If every snapshot is present, the relation is `slice` = (number in filename) + 1.
  - `output_path::String="."`: Path to the output folder.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `extra_filter::Function=filterNothing`: Filter function to be applied within [`daProfile`](@ref) after `trans_mode` and `filter_mode` are applied, for the profiles only. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}()`: Request dictionary for `extra_filter`.
  - `ic_gens::Vector{<:Function}=[initialConditionFunction]`: Functions that generates a initial condition function for each of the ode components. Each must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example.
  - `r25s::Union{Vector{<:Unitful.Length},Nothing}=nothing`: R25 radius for each simulation. If set to `nothing`, it will be computed with [`computeR25`](@ref).
  - `ks_grid_size::Unitful.Length=30.0u"kpc"`: Physical side length of the grid for the Kennicutt-Schmidt law.
  - `ks_bin_size::Unitful.Length=1.5u"kpc"`: Physical side length of the pixels for the Kennicutt-Schmidt law. It should divide `ks_grid_size` exactly, and be a multiple of 150 pc.
  - `age_limit::Unitful.Time=AGE_RESOLUTION[]`: Maximum age of the stars for the SFR surface density of the Kennicutt-Schmidt law.
  - `ks_limits::NTuple{4,<:Real}=(-2.5, 3.5, -4.5, 0.5)`: Axis limits of the Kennicutt-Schmidt panel, (x_min, x_max, y_min, y_max).
  - `ks_pp_kwargs::NamedTuple=(; color=(:gray40, 0.5))`: Keyword arguments for [`ppSun2023!`](@ref). The units are always set to M⊙ pc^-2 and M⊙ yr^-1 kpc^-2.
  - `sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths)`: Labels for the plot legend, one per simulation. Set it to `nothing` if you don't want a legend for the simulations.
  - `colors::Vector{<:ColorType}=Makie.wong_colors()[2:end]`: List of colors for the simulations.
  - `theme::Attributes=Theme()`: Plot theme that will take precedence over [`DEFAULT_THEME`](@ref).

# References

A. K. Leroy et al. (2008). *THE STAR FORMATION EFFICIENCY IN NEARBY GALAXIES: MEASURING WHERE GAS FORMS STARS EFFECTIVELY*. The Astronomical Journal, **136(6)**, 2782. [doi:10.1088/0004-6256/136/6/2782](https://doi.org/10.1088/0004-6256/136/6/2782)

J. Sun et al. (2022). *Molecular Cloud Populations in the Context of Their Host Galaxy Environments: A Multiwavelength Perspective*. The Astronomical Journal, **164(2)**, 43. [doi:10.3847/1538-3881/ac74bd](https://doi.org/10.3847/1538-3881/ac74bd)

J. Sun et al. (2023). *Star Formation Laws and Efficiencies across 80 Nearby Galaxies*. The Astrophysical Journal Letters, **945(2)**, L19. [doi:10.3847/2041-8213/acbd9c](https://doi.org/10.3847/2041-8213/acbd9c)
"""
function compareGasObservations(
    simulation_paths::Vector{String},
    slices::Vector{Int};
    output_path::String=".",
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    extra_filter::Function=filterNothing,
    ff_request::Dict{Symbol,Vector{String}}=Dict{Symbol,Vector{String}}(),
    ic_gens::Vector{<:Function}=[initialConditionFunction],
    r25s::Union{Vector{<:Unitful.Length},Nothing}=nothing,
    ks_grid_size::Unitful.Length=30.0u"kpc",
    ks_bin_size::Unitful.Length=1.5u"kpc",
    age_limit::Unitful.Time=AGE_RESOLUTION[],
    ks_limits::NTuple{4,<:Real}=(-2.5, 3.5, -4.5, 0.5),
    ks_pp_kwargs::NamedTuple=(; color=(:gray40, 0.5)),
    sim_labels::Union{Vector{<:AbstractString},Nothing}=basename.(simulation_paths),
    colors::Vector{<:ColorType}=Makie.wong_colors()[2:end],
    theme::Attributes=Theme(),
)::Nothing

    mkpath(output_path)

    if isnothing(r25s)
        r25s = computeR25(simulation_paths, slices; trans_mode, filter_mode)
    end

    ################################################################################################
    # Profiles of the simulations
    ################################################################################################

    # Simulation quantity for each profile
    # Both gas masses include helium, as in Sun et al. (2022)
    # Σ⋆ is not plotted as a profile, but it is the x axis of the R_mol vs Σ⋆ panel
    quantities = [
        :HI  => :ode_atomic_mass,
        :H2  => :ode_molecular_mass,
        :St  => :stellar_mass,
        :SFR => :observational_sfr,
    ]

    r_min, r_max = R25_RANGE_SUN2022

    grids = [
        LinearGrid(r_min * r25, r_max * r25, ceil(Int, (r_max - r_min) * r25 / RADIAL_BIN_SUN2022))
        for r25 in r25s
    ]

    temp_folder = joinpath(output_path, "_gas_observations")
    rm(temp_folder; force=true, recursive=true)
    mkpath(temp_folder)

    # log10 profile of each quantity (in M⊙ pc^-2 or M⊙ yr^-1 pc^-2), for each simulation
    raw_profiles = Dict(
        name => computeProfiles(
            simulation_paths,
            slices,
            quantity,
            mergeRequests(QTY_REGISTRY[quantity].request, ff_request),
            grids,
            temp_folder;
            trans_mode,
            filter_mode,
            da_kwargs=[
                (;
                    y_log=QTY_REGISTRY[quantity].unit / u"pc"^2,
                    r25=true,
                    flat=true,
                    total=true,
                    cumulative=false,
                    density=true,
                    filter_function=extra_filter,
                    ic_gen=ring(ic_gens, i),
                ) for i in eachindex(simulation_paths)
            ],
        ) for (name, quantity) in quantities
    )

    rm(temp_folder; recursive=true)

    # R / R25 of each simulation (every profile of a simulation has the same grid)
    radii = [first(profile) for profile in raw_profiles[:St]]

    # log10 profiles of each simulation
    profiles = [
        Dict(name => last(raw_profiles[name][i]) for name in first.(quantities))
        for i in eachindex(simulation_paths)
    ]

    for profile in profiles
        # log10 R_mol and log10 τ_dep [Gyr]
        profile[:Rmol] = profile[:H2] .- profile[:HI]
        profile[:tdep] = profile[:H2] .- profile[:SFR] .- 9.0
    end

    ################################################################################################
    # R_mol vs Σ⋆ of the simulations
    ################################################################################################

    # Range of log10 Σ⋆ of the observations, which are in bins of 0.1 dex
    log_St = load(SUN2022_DATA_PATH, "Rmol_vs_St")[!, :log_St]
    rmol_x_limits = (minimum(log_St) - 0.05, maximum(log_St) + 0.05)

    # (log10 Σ⋆, log10 R_mol) for each simulation, sorted by Σ⋆ (so the lines do not zigzag where
    # Σ⋆ is not monotonic with radius), and without the points outside of the x axis
    rmol_points = map(profiles) do profile

        idxs = sortperm(profile[:St])
        x    = profile[:St][idxs]
        y    = ifelse.(rmol_x_limits[1] .<= x .<= rmol_x_limits[2], profile[:Rmol][idxs], NaN)

        (x, y)

    end

    ################################################################################################
    # Resolved molecular Kennicutt-Schmidt law of the simulations (as in kennicuttSchmidtLaw)
    ################################################################################################

    # High resolution voxels, later reduced to pixels of side `ks_bin_size`
    voxel_size    = 150.0u"pc"
    hr_n_bins     = round(Int, uconvert(Unitful.NoUnits, ks_grid_size / voxel_size))
    lr_n_bins     = round(Int, uconvert(Unitful.NoUnits, ks_grid_size / ks_bin_size))
    reduce_factor = hr_n_bins ÷ lr_n_bins
    ks_grid       = CubicGrid(ks_grid_size, reduce_factor * lr_n_bins)

    # log10 of the time to go from the stellar surface density to the SFR surface density
    log10Δt = log10(ustrip(u"yr", age_limit))

    temp_folder = joinpath(output_path, "_gas_observations_ks")
    rm(temp_folder; force=true, recursive=true)
    mkpath(temp_folder)

    # Requests, transformations, and filters for the stellar and molecular maps
    st_translation, st_rotation, st_trans_request = selectTransformation(
        trans_mode,
        Dict(:stellar => ["MASS", "POS ", "GAGE"]),
    )
    st_filter_function, st_request = selectFilter(filter_mode, st_trans_request)

    gas_translation, gas_rotation, gas_trans_request = selectTransformation(
        trans_mode,
        mergeRequests(QTY_REGISTRY[:generic_mass].request, Dict(:gas => ["POS ", "RHO "])),
    )
    gas_filter_function, gas_request = selectFilter(filter_mode, gas_trans_request)

    # Kennicutt-Schmidt maps must be in physical units even for cosmological simulations
    og_pu_value = PHYSICAL_UNITS[]
    PHYSICAL_UNITS[] = true

    # (log10 Σ_H2 [M⊙ pc^-2], log10 Σ_SFR [M⊙ yr^-1 kpc^-2]) of the pixels, for each simulation
    ks_points = try

        map(eachindex(simulation_paths)) do i

            simulation_path = simulation_paths[i]
            slice           = slices[i]
            ic_gen          = ring(ic_gens, i)

            # Stellar mass of the stars younger than `age_limit`, in M⊙ kpc^-2
            plotSnapshot(
                [simulation_path],
                st_request,
                [heatmap!];
                output_path=temp_folder,
                base_filename="stellar_mass",
                slice,
                transform_box=true,
                translation=st_translation,
                rotation=st_rotation,
                filter_function=st_filter_function,
                da_functions=[daDensity2DProjection],
                da_args=[(ks_grid, :stellar, :particles)],
                da_kwargs=[
                    (;
                        reduce_grid=:square,
                        reduce_factor,
                        m_unit=u"Msun",
                        l_unit=u"kpc",
                        filter_function=dd->filterByStellarAge(dd; max_age=age_limit),
                        ic_gen,
                    ),
                ],
                x_unit=u"kpc",
                y_unit=u"kpc",
                save_figures=false,
                backup_results=true,
            )

            # Molecular mass (including the stellar fraction of our model, as in
            # kennicuttSchmidtLaw), in M⊙ pc^-2
            if isSimSFM(simulation_path)
                component = :ode_molecular_stellar
            else
                component = :br_molecular
            end

            plotSnapshot(
                [simulation_path],
                gas_request,
                [heatmap!];
                output_path=temp_folder,
                base_filename="molecular",
                slice,
                transform_box=true,
                translation=gas_translation,
                rotation=gas_rotation,
                filter_function=gas_filter_function,
                da_functions=[daDensity2DProjection],
                da_args=[(ks_grid, component, :cells)],
                da_kwargs=[
                    (;
                        reduce_grid=:square,
                        reduce_factor,
                        m_unit=u"Msun",
                        l_unit=u"pc",
                        ic_gen,
                    ),
                ],
                x_unit=u"kpc",
                y_unit=u"kpc",
                save_figures=false,
                backup_results=true,
            )

            snapshot_number = makeSimulationTable(simulation_path)[slice, :numbers]
            address         = "$(SNAP_BASENAME[])_$(snapshot_number)/$(basename(simulation_path))"

            x = vec(jldopen(file -> file[address][3], joinpath(temp_folder, "molecular.jld2"), "r"))
            y = vec(jldopen(file -> file[address][3], joinpath(temp_folder, "stellar_mass.jld2"), "r"))

            # Pixels without molecular gas or young stars are not shown
            keep = isfinite.(x) .& isfinite.(y)

            (x[keep], y[keep] .- log10Δt)

        end

    finally

        # Restore the original value of `PHYSICAL_UNITS`
        PHYSICAL_UNITS[] = og_pu_value

        rm(temp_folder; force=true, recursive=true)

    end

    ################################################################################################
    # Figure
    ################################################################################################

    # (profile, y label) for each panel of the top row
    profile_panels = [
        (:Rmol, L"\log_{10} \, \Sigma_\mathrm{H2} \, / \, \Sigma_\mathrm{HI}"),
        (:tdep, L"\log_{10} \, \tau_\mathrm{dep} \, / \, \mathrm{Gyr}"),
    ]

    linewidth = 4

    current_theme = merge(
        theme,
        Theme(
            size=(1700, 1500),
            figure_padding=(5, 25, 5, 10),
            palette=(linestyle=[:solid],),
            Axis=(aspect=nothing,),
            Legend=(nbanks=1, halign=:right, valign=:top, labelsize=35, patchsize=(50, 50)),
            Lines=(; linewidth),
            Scatter=(markersize=11,),
        ),
        DEFAULT_THEME,
        theme_latexfonts(),
    )

    with_theme(current_theme) do

        f = Figure()

        markers = current_theme[:palette][:marker][]

        ############################################################################################
        # Top row: radial profiles of R_mol and τ_dep
        ############################################################################################

        for (col, (quantity, ylabel)) in pairs(profile_panels)

            ax = CairoMakie.Axis(
                f[1, col];
                xlabel=L"R \, / \, R_{25}",
                ylabel,
                limits=(0.0, 1.0, nothing, nothing),
                xticks=0.0:0.2:1.0,
            )

            pp_legend = ppSun2022Band!(f, quantity; linewidth, label="Sun+22")

            sim_lines = [
                lines!(ax, x, profile[quantity]; color=ring(colors, j))
                for (j, (x, profile)) in enumerate(zip(radii, profiles))
            ]

            # Every panel names its observations, and the first one also the simulations
            if col == 1 && !isnothing(sim_labels)
                Makie.Legend(f[1, col], [pp_legend[1]..., sim_lines...], [pp_legend[2]..., sim_labels...])
            else
                Makie.Legend(f[1, col], pp_legend...)
            end

        end

        ############################################################################################
        # Bottom left: R_mol vs Σ⋆
        ############################################################################################

        ax = CairoMakie.Axis(
            f[2, 1];
            xlabel=L"\log_{10} \, \Sigma_\star \, / \, \mathrm{M_\odot \, pc^{-2}}",
            ylabel=L"\log_{10} \, \Sigma_\mathrm{H2} \, / \, \Sigma_\mathrm{HI}",
            limits=(rmol_x_limits..., nothing, nothing),
            xminorticksvisible=true,
        )

        leroy_legend = ppLeroy2008Transition!(f; linewidth, label="Leroy+08")
        sun22_legend = ppSun2022Band!(f, :Rmol_vs_St; linewidth, label="Sun+22")

        for (j, (x, y)) in enumerate(rmol_points)
            lines!(ax, x, y; color=ring(colors, j))
        end

        Makie.Legend(
            f[2, 1],
            [sun22_legend[1]..., leroy_legend[1]...],
            [sun22_legend[2]..., leroy_legend[2]...];
            nbanks=1,
            halign=:left,
        )

        ############################################################################################
        # Bottom right: resolved molecular Kennicutt-Schmidt law
        ############################################################################################

        ax = CairoMakie.Axis(
            f[2, 2];
            xlabel=L"\log_{10} \, \Sigma_\mathrm{H2} \, / \, \mathrm{M_\odot \, pc^{-2}}",
            ylabel=L"\log_{10} \, \Sigma_\mathrm{SFR} \, / \, \mathrm{M_\odot \, yr^{-1} \, kpc^{-2}}",
            limits=ks_limits,
            xticks=ceil(Int, ks_limits[1]):floor(Int, ks_limits[2]),
            yticks=ceil(Int, ks_limits[3]):floor(Int, ks_limits[4]),
        )

        for (j, (x, y)) in enumerate(ks_points)
            scatter!(ax, x, y; color=ring(colors, j), marker=ring(markers, j))
        end

        sun23_legend = ppSun2023!(
            f;
            merge((; x_unit=u"Msun * pc^-2", y_unit=u"Msun * yr^-1 * kpc^-2"), ks_pp_kwargs)...,
        )

        # Same label style as the other panels
        ks_elements = [sun23_legend[1]...]
        ks_labels   = ["Sun+23"]

        if !isnothing(sim_labels)

            sim_markers = [
                MarkerElement(; color=ring(colors, j), marker=ring(markers, j), markersize=20)
                for j in eachindex(simulation_paths)
            ]

            ks_elements = [sim_markers..., ks_elements...]
            ks_labels   = [sim_labels..., ks_labels...]

        end

        Makie.Legend(f[2, 2], ks_elements, ks_labels; halign=:left)

        save(joinpath(output_path, "gas_observations.png"), f)

    end

    return nothing

end
