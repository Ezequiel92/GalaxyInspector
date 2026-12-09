####################################################################################################
# Utilities to manage AbstractPlotQuantity
####################################################################################################

"""
Convenience entry point for quantity retrieval. If the input is already an AbstractPlotQuantity, it is returned as is. If the input is a Symbol, it is looked up in `QTY_REGISTRY` and the corresponding BaseQuantity is returned.
"""
Q(x::AbstractPlotQuantity) = x
Q(x::Symbol)::BaseQuantity = QTY_REGISTRY[x]

# New methods for the standard operators to be used with AbstractPlotQuantity.
for (op, label) in (
    (:+, "+"),
    (:-, "-"),
    (:*, "\\cdot"),
    (:/, "/"),
)
    @eval begin
        Base.$op(
            a::Union{Symbol,AbstractPlotQuantity},
            b::Union{Symbol,AbstractPlotQuantity},
        ) = BinaryQuantity($op, $label, Q(a), Q(b))
    end
end

"""
Read the label of a [`BaseQuantity`](@ref).
"""
getQuantityLabel(q::BaseQuantity)::AbstractString = q.qty_label

"""
    getQuantityLabel(q::BinaryQuantity)::LaTeXString

Construct the label of a [`BinaryQuantity`](@ref).

# Arguments

  - `q::BinaryQuantity`: Target quantity.

# Returns

  - The label of `q`.
"""
function getQuantityLabel(q::BinaryQuantity)::LaTeXString

    left_label  = getQuantityLabel(q.left)
    right_label = getQuantityLabel(q.right)

    return LaTeXString(left_label * L"\," * q.op_label * L"\," * right_label)

end

"""
Read the units of a [`BaseQuantity`](@ref).
"""
getQuantityUnit(q::BaseQuantity)::Unitful.Units = q.unit

"""
    getQuantityUnit(q::BinaryQuantity)::Unitful.Units

Construct the units of a [`BinaryQuantity`](@ref).

# Arguments

  - `q::BinaryQuantity`: Target quantity.

# Returns

  - The units of `q`.
"""
function getQuantityUnit(q::BinaryQuantity)::Unitful.Units

    unit_l = getQuantityUnit(q.left)
    unit_r = getQuantityUnit(q.right)

    # Addition/subtraction logic
    if q.op == (+) || q.op == (-)

        if Unitful.dimension(unit_l) == Unitful.dimension(unit_r)
            return unit_r
        else
            throw(ArgumentError("getQuantityUnit: Dimension mismatch for $(q.op): \
            $(unit_l) and $(unit_r)"))
        end

    # Multiplication/division logic
    else

        return q.op(unit_l, unit_r)

    end

end

"""
Read the request dictionary of a [`BaseQuantity`](@ref).
"""
getQuantityRequest(q::BaseQuantity)::Dict{Symbol,Vector{String}} = q.request

"""
    getQuantityRequest(q::BinaryQuantity)::Dict{Symbol,Vector{String}}

Construct the request dictionary of a [`BinaryQuantity`](@ref).

# Arguments

  - `q::BinaryQuantity`: Target quantity.

# Returns

  - The request dictionary of `q`.
"""
function getQuantityRequest(q::BinaryQuantity)::Dict{Symbol,Vector{String}}
    return mergeRequests(getQuantityRequest(q.left), getQuantityRequest(q.right))
end

"""
Read the exponential factor of a [`BaseQuantity`](@ref).
"""
getQuantityExpFactor(q::BaseQuantity)::Int = q.exp_factor

"""
For [`BinaryQuantity`](@ref) the exponential factor is always 0.
"""
getQuantityExpFactor(q::BinaryQuantity)::Int = 0

"""
Read the name of a quantity. For a [`BaseQuantity`](@ref) it is just its `id`. For a [`BinaryQuantity`](@ref) it is a Symbol with the names of the left and right quantities and the operator in between.
"""
getQuantityName(q::Symbol)::Symbol = q
getQuantityName(q::BaseQuantity)::Symbol = q.id
getQuantityName(q::BinaryQuantity)::Symbol = Symbol(
    "$(getQuantityName(q.left))_op_$(getQuantityName(q.right))"
)

"""
    scatterQty(
        data_dict::Dict,
        quantity::Symbol;
        <keyword arguments>
    )::Vector{<:Number}

Convenience entry point for [`scatterQty`](@ref).

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
  - `quantity::Symbol`: Target quantity. See the keys of [`QTY_REGISTRY`](@ref) for options.
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The value of `quantity` for every cell/particle.
"""
function scatterQty(
    data_dict::Dict,
    quantity::Symbol;
    ic_gen::Function=initialConditionFunction,
)::Vector{<:Number}

    (
        haskey(QTY_REGISTRY, quantity) ||
        throw(ArgumentError("scatterQty: I don't recognize the quantity :$(quantity). \
        It is not a key of QTY_REGISTRY"))
    )

    return scatterQty(data_dict, QTY_REGISTRY[quantity]; ic_gen)

end

"""
    scatterQty(
        data_dict::Dict,
        quantity::BaseQuantity;
        <keyword arguments>
    )::Vector{<:Number}

Compute `quantity` for each cell/particle in `data_dict`.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
  - `quantity::BaseQuantity`: Target base quantity. See the values of [`QTY_REGISTRY`](@ref) for options.
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The value of `quantity` for every cell/particle. If `quantity` is not well defined for each cell/particle, an empty vector is returned.
"""
function scatterQty(
    data_dict::Dict,
    quantity::BaseQuantity;
    ic_gen::Function=initialConditionFunction,
)::Vector{<:Number}

    if applicable(quantity.scatter_func, data_dict, ic_gen)
        scatter_qty = quantity.scatter_func(data_dict, ic_gen)
    else
        scatter_qty = quantity.scatter_func(data_dict)
    end

    if isnothing(scatter_qty)

        LOGGING[] && @warn("scatterQty: :$(quantity) is not well defined for each cell/particle")

        return typeof(1.0 * quantity.unit)[]

    end

    return scatter_qty

end

"""
    scatterQty(
        data_dict::Dict,
        quantity::BinaryQuantity;
        <keyword arguments>
    )::Vector{<:Number}

Compute `quantity` for each cell/particle in `data_dict`.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
  - `quantity::BinaryQuantity`: Target binary quantity.
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The value of `quantity` for every cell/particle. If `quantity` is not well defined for each cell/particle, an empty vector is returned.
"""
function scatterQty(
    data_dict::Dict,
    quantity::BinaryQuantity;
    ic_gen::Function=initialConditionFunction,
)::Vector{<:Number}

    scatter_left  = scatterQty(data_dict, quantity.left; ic_gen)
    scatter_right = scatterQty(data_dict, quantity.right; ic_gen)

    if length(scatter_left) != length(scatter_right)
        throw(ArgumentError("scatterQty: Binary quantity :$(quantity) has an unequal number of \
        cells/particles on each side of its operation: # left = $(length(scatter_left)) != \
        # right = $(length(scatter_right)). Remember that for scatterQty() the sides of a binary \
        quantity should be of the same cell/particle type."))
    end

    unit_l = getQuantityUnit(quantity.left)
    unit_r = getQuantityUnit(quantity.right)

    op = quantity.op

    if (op == (+) || op == (-)) && (Unitful.dimension(unit_l) != Unitful.dimension(unit_r))
        throw(ArgumentError("scatterQty: Dimension mismatch for $(op): $(unit_l) and $(unit_r)"))
    end

    return op.(scatter_left, scatter_right)

end

"""
    integrateQty(
        data_dict::Dict,
        quantity::Symbol;
        <keyword arguments>
    )::Number

Convenience entry point for [`integrateQty`](@ref).

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
  - `quantity::Symbol`: Target quantity. See the keys of [`QTY_REGISTRY`](@ref) for options.
  - `agg_function::Union{Function,Symbol}=:default`: If `quantity` is well defined for each cell/particle, you can pass an `agg_function` to accumulate the values calculated with [`scatterQty`](@ref). If `agg_function` is left as `:default` [`integrateQty`](@ref) will try to compute the most reasonable global value for `quantity`.
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The value of `quantity` for the whole system of cell/particles in `data_dict`. If `quantity` is not a well defined global quantity, NaN is returned.
"""
function integrateQty(
    data_dict::Dict,
    quantity::Symbol;
    agg_function::Union{Function,Symbol}=:default,
    ic_gen::Function=initialConditionFunction,
)::Number

    (
        haskey(QTY_REGISTRY, quantity) ||
        throw(ArgumentError("integrateQty: I don't recognize the quantity :$(quantity). \
        It is not a key of QTY_REGISTRY"))
    )

    return integrateQty(data_dict, QTY_REGISTRY[quantity]; agg_function, ic_gen)

end

"""
    integrateQty(
        data_dict::Dict,
        quantity::BaseQuantity;
        <keyword arguments>
    )::Number

Compute `quantity` for the whole system of cell/particles in `data_dict`.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
  - `quantity::BaseQuantity`: Target base quantity. See the values of [`QTY_REGISTRY`](@ref) for options.
  - `agg_function::Union{Function,Symbol}=:default`: If `quantity` is well defined for each cell/particle, you can pass an `agg_function` to accumulate the values calculated with [`scatterQty`](@ref). If `agg_function` is left as `:default` [`integrateQty`](@ref) will try to compute the most reasonable global value for `quantity`.
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The value of `quantity` for the whole system of cell/particles in `data_dict`. If `quantity` is not a well defined global quantity, NaN is returned.
"""
function integrateQty(
    data_dict::Dict,
    quantity::BaseQuantity;
    agg_function::Union{Function,Symbol}=:default,
    ic_gen::Function=initialConditionFunction,
)::Number

    if agg_function == :default

        if applicable(quantity.integrate_func, data_dict, ic_gen)
            integrated_qty = quantity.integrate_func(data_dict, ic_gen)
        else
            integrated_qty = quantity.integrate_func(data_dict)
        end

        if isnothing(integrated_qty)

            LOGGING[] && @warn("integrateQty: :$(quantity) is not a well defined global quantity")

            return NaN * quantity.unit

        end

        return integrated_qty

    else

        return agg_function(scatterQty(data_dict, quantity; ic_gen))

    end

end

"""
    integrateQty(
        data_dict::Dict,
        quantity::BinaryQuantity;
        <keyword arguments>
    )::Number

Compute `quantity` for the whole system of cell/particles in `data_dict`.

!!! note

    The binary operations are applied after computing [`integrateQty`](@ref) on each of the base quantities involved.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
  - `quantity::BinaryQuantity`: Target binary quantity.
  - `agg_function::Union{Function,Symbol}=:default`: If `quantity` is well defined for each cell/particle, you can pass an `agg_function` to accumulate the values calculated with [`scatterQty`](@ref). If `agg_function` is left as `:default` [`integrateQty`](@ref) will try to compute the most reasonable global value for `quantity`.
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The value of `quantity` for the whole system of cell/particles in `data_dict`. If `quantity` is not a well defined global quantity, NaN is returned.
"""
function integrateQty(
    data_dict::Dict,
    quantity::BinaryQuantity;
    agg_function::Union{Function,Symbol}=:default,
    ic_gen::Function=initialConditionFunction,
)::Number

    int_left  = integrateQty(data_dict, quantity.left; agg_function, ic_gen)
    int_right = integrateQty(data_dict, quantity.right; agg_function, ic_gen)

    unit_l = getQuantityUnit(quantity.left)
    unit_r = getQuantityUnit(quantity.right)

    op = quantity.op

    if (op == (+) || op == (-)) && (Unitful.dimension(unit_l) != Unitful.dimension(unit_r))
        throw(ArgumentError("integrateQty: Dimension mismatch for $(op): $(unit_l) and $(unit_r)"))
    end

    return op(int_left, int_right)

end

"""
    applyIntegrator(
        data_dict::Dict,
        scatter_function::Function,
        agg_function::Function,
        log::Union{Unitful.Units,Nothing},
    )::Number

Compute an integrated value from the results of `scatter_function` using `agg_function`. Optionally apply a log10 transformation.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
  - `scatter_function::Function`: Function that computes a quantity for each cell/particle.
  - `agg_function::Function`: Function that aggregates the scattered values.
  - `log::Union{Unitful.Units,Nothing}`: If not `nothing`, apply log10 to the scattered values after removing the units.

# Returns

  - The aggregated value of the scattered quantity.
"""
function applyIntegrator(
    data_dict::Dict,
    scatter_function::Function,
    agg_function::Function,
    log::Union{Unitful.Units,Nothing},
)::Number

    vals = scatter_function(data_dict)

    if !isnothing(log)
        vals = ustrip.(log, vals)
        filter_func = x -> !isinf(x) && isPositive(x)
    else
        filter_func = x -> !isinf(x)
    end

    filter!(filter_func, vals)

    if !isnothing(log)
        vals = log10.(vals)
    end

    isempty(vals) && return NaN

    return agg_function(vals)

end

"""
    cleanMetallicity(Z::Real)::Float64

Clean the metallicity of a gas cell from numerical noise.

# Arguments

  - `Z::Real`: Metallicity (gas + dust).

# Returns

  - The metallicity, set to 0 if it is negative or below `AREPO_SFM.Zfloor` (pristine gas).
"""
function cleanMetallicity(Z::Real)::Float64

    z = setPositive(Z)

    return z < AREPO_SFM.Zfloor ? 0.0 : Float64(z)

end

"""
    cleanAbundances(Z::Real, X_Si::Real, X_C::Real)::NTuple{3,Float64}

Clean the metallicity and the mass fractions of Si and C of a gas cell from numerical noise.

# Arguments

  - `Z::Real`: Metallicity (gas + dust).
  - `X_Si::Real`: Mass fraction of Si (gas + dust).
  - `X_C::Real`: Mass fraction of C (gas + dust).

# Returns

  - A tuple with the clean values of (Z, X_Si, X_C):

      + Negative values are set to 0.
      + If Z < `AREPO_SFM.Zfloor` (pristine gas) all three are set to 0.
      + If X_Si + X_C > Z, X_Si and X_C are rescaled so that X_Si + X_C = Z.
"""
function cleanAbundances(Z::Real, X_Si::Real, X_C::Real)::NTuple{3,Float64}

    z = cleanMetallicity(Z)

    if iszero(z)
        return 0.0, 0.0, 0.0
    end

    x_si = Float64(setPositive(X_Si))
    x_c  = Float64(setPositive(X_C))

    # Si and C cannot be more than all the metals
    if x_si + x_c > z
        x_scale = z / (x_si + x_c)
        x_si   *= x_scale
        x_c    *= x_scale
    end

    return z, x_si, x_c

end

"""
    smoothProfile(
        r::AbstractVector{<:Number},
        y::AbstractVector{<:Number},
        width::Number,
    )::Vector{<:Number}

Smooth a radial profile with a running mean over a window of `width`, weighting each bin by the area of its annulus.

The bins are assumed to have the same width, so the area of each annulus is ∝ `r`. For a surface density profile, each value of the result is the mass within the window divided by its area. Empty bins (NaN values of `y`) are taken as 0.

# Arguments

  - `r::AbstractVector{<:Number}`: Bin centers of the profile (radial distances).
  - `y::AbstractVector{<:Number}`: Values of the profile.
  - `width::Number`: Full width of the running window, in the same units as `r`. A window narrower than the separation between bins leaves the profile unchanged (apart from empty bins, which are set to 0).

# Returns

  - The smoothed profile.
"""
function smoothProfile(
    r::AbstractVector{<:Number},
    y::AbstractVector{<:Number},
    width::Number,
)::Vector{<:Number}

    (
        length(r) == length(y) ||
        throw(ArgumentError("smoothProfile: `r` and `y` must have the same length, but I got \
        length(`r`) = $(length(r)) and length(`y`) = $(length(y))"))
    )

    # Empty bins have no mass
    y_filled = map(x -> isnan(x) ? zero(x) : x, y)

    return map(r) do r_i
        window = abs.(r .- r_i) .<= width / 2
        sum(r[window] .* y_filled[window]) / sum(r[window])
    end

end

"""
    computeProfiles(
        simulation_paths::Vector{String},
        slices::Vector{Int},
        quantity::Symbol,
        request::Dict{Symbol,Vector{String}},
        grids::Vector{<:LinearGrid},
        output_path::String;
        <keyword arguments>
    )::Vector{<:Vector{<:VecOrMat}}

Compute the profile of `quantity` for each simulation, using [`daProfile`](@ref).

The profiles are computed with [`plotSnapshot`](@ref), saved in `<output_path>/<base_filename>.jld2`, and read back from there.

!!! note

    The profiles are appended to `<output_path>/<base_filename>.jld2`, so that file should not exist beforehand.

# Arguments

  - `simulation_paths::Vector{String}`: Paths to the simulation directories, set in the code variable `OutputDir`.
  - `slices::Vector{Int}`: Selects which snapshot to use for each simulation, starts at 1 and is independent of the number in the file name. If every snapshot is present, the relation is `slice` = (number in filename) + 1.
  - `quantity::Symbol`: Quantity for the profile. For options see [`daProfile`](@ref).
  - `request::Dict{Symbol,Vector{String}}`: Dictionary with the shape `cell/particle type` -> [`block`, `block`, `block`], with the data needed to compute `quantity`.
  - `grids::Vector{<:LinearGrid}`: Linear grid for the profile of each simulation.
  - `output_path::String`: Path to the folder where the profiles will be saved.
  - `trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box`: How to translate and rotate the cells/particles, before filtering with `filter_mode`. For options see [`selectTransformation`](@ref).
  - `filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all`: Which cells/particles will be selected. For options see [`selectFilter`](@ref).
  - `da_kwargs::Union{NamedTuple,Vector{<:NamedTuple}}=(;)`: Keyword arguments for [`daProfile`](@ref). It can be a single named tuple, used for every simulation, or a vector with one named tuple for each simulation.
  - `base_filename::String="<quantity>_profile"`: Name of the JLD2 file, without the extension.
  - `kwargs...`: Extra keyword arguments for [`plotSnapshot`](@ref).

# Returns

  - A vector with the profile of each simulation, as a tuple with two vectors: the bin centers and the values of the profile.
"""
function computeProfiles(
    simulation_paths::Vector{String},
    slices::Vector{Int},
    quantity::Symbol,
    request::Dict{Symbol,Vector{String}},
    grids::Vector{<:LinearGrid},
    output_path::String;
    trans_mode::Union{Symbol,Tuple{TranslationType,RotationType,Dict{Symbol,Vector{String}}}}=:all_box,
    filter_mode::Union{Symbol,Tuple{Function,Dict{Symbol,Vector{String}}}}=:all,
    da_kwargs::Union{NamedTuple,Vector{<:NamedTuple}}=(;),
    base_filename::String="$(quantity)_profile",
    kwargs...,
)::Vector{<:Vector{<:VecOrMat}}

    n_sims = length(simulation_paths)

    (
        length(slices) == length(grids) == n_sims ||
        throw(ArgumentError("computeProfiles: `simulation_paths`, `slices` and `grids` must have \
        the same length, but I got $(n_sims), $(length(slices)) and $(length(grids))"))
    )

    if da_kwargs isa NamedTuple
        da_kwargs_list = fill(da_kwargs, n_sims)
    else
        (
            length(da_kwargs) == n_sims ||
            throw(ArgumentError("computeProfiles: `da_kwargs` must have one element for each \
            simulation, but I got $(length(da_kwargs)) for $(n_sims) simulations"))
        )
        da_kwargs_list = da_kwargs
    end

    translation, rotation, trans_request = selectTransformation(trans_mode, request)
    filter_function, request = selectFilter(filter_mode, trans_request)

    for (simulation_path, slice, grid, da_kw) in zip(simulation_paths, slices, grids, da_kwargs_list)

        plotSnapshot(
            [simulation_path],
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
            da_kwargs=[da_kw],
            save_figures=false,
            backup_results=true,
            kwargs...,
        )

    end

    # Read the profiles back, saved by `plotSnapshot` as "<snapshot>/<simulation>"
    return jldopen(joinpath(output_path, "$(base_filename).jld2"), "r") do file

        map(zip(simulation_paths, slices)) do (simulation_path, slice)

            snapshot_number = makeSimulationTable(simulation_path)[slice, :numbers]
            file["$(SNAP_BASENAME[])_$(snapshot_number)/$(basename(simulation_path))"]

        end

    end

end
