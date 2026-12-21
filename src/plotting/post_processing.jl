####################################################################################################
# Post-processing functions
####################################################################################################
#
# A post-processing function must take a Makie figure, add something to it, and return how to label
# the additions (or `nothing` when no new labels should be drawn).
#
# Expected signature:
#
#   post_processing(figure, args...; kwargs...) -> ([marker, ...], [label, ...]) or `nothing`
#
# where:
#
#   - figure::Makie.Figure
#   - marker::LegendElement
#   - label::AbstractString
#
####################################################################################################

"""
    ppVerticalFlags!(
        figure::Makie.Figure,
        positions::Vector{<:Real};
        <keyword arguments>
    )::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

Draw vertical lines.

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `positions::Vector{<:Real}`: The x coordinates of the lines.
  - `colors::Vector{<:ColorType}=[WONG_RED]`: Colors of the lines.
  - `line_styles::Vector{<:LineStyleType}=[:solid]`: Styles of the lines.
  - `labels::Union{Vector{<:AbstractString},Nothing}=nothing`: Labels for the lines. If set to `nothing` no label is printed.

# Returns

  - A tuple with the elements for the legend:

      + `LineElement`s to be used as the marker.
      + The labels.
"""
function ppVerticalFlags!(
    figure::Makie.Figure,
    positions::Vector{<:Real};
    colors::Vector{<:ColorType}=[WONG_RED],
    line_styles::Vector{<:LineStyleType}=[:solid],
    labels::Union{Vector{<:AbstractString},Nothing}=nothing,
)::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

    # Filter out values outside the range of the original plot
    rangeCut!(positions, xlimits!(figure); keep_edges=false)

    if isempty(positions)

        # Don't draw anything if all the flags are outside the original plot window
        LOGGING[] && @warn("ppVerticalFlags!: All vertical lines lie outside the plot range")

        return nothing

    else

        # Draw the vertical lines
        for (i, position) in pairs(positions)

            color     = ring(colors, i)
            linestyle = ring(line_styles, i)

            if isnothing(labels)
                vl = vlines!(figure.current_axis.x, position; color, linestyle)
            else
                label = ring(labels, i)
                vl    = vlines!(figure.current_axis.x, position; color, linestyle, label)
            end

            translate!(Accum, vl, 0, 0, -10)

        end

    end

    isnothing(labels) && return nothing

    return (
        [
            LineElement(; color=ring(colors, i), linestyle=ring(line_styles, i)) for
            i in eachindex(labels)
        ],
        labels,
    )

end

"""
    ppHorizontalFlags!(
        figure::Makie.Figure,
        positions::Vector{<:Real};
        <keyword arguments>
    )::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

Draw horizontal lines.

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `positions::Vector{<:Real}`: The y coordinates of the lines.
  - `colors::Vector{<:ColorType}=[WONG_RED]`: Colors of the lines.
  - `line_styles::Vector{<:LineStyleType}=[:solid]`: Styles of the lines.
  - `labels::Union{Vector{<:AbstractString},Nothing}=nothing`: Labels for the lines. If set to `nothing` no label is printed.

# Returns

  - A tuple with the elements for the legend:

      + `LineElement`s to be used as the marker.
      + The labels.
"""
function ppHorizontalFlags!(
    figure::Makie.Figure,
    positions::Vector{<:Real};
    colors::Vector{<:ColorType}=[WONG_RED],
    line_styles::Vector{<:LineStyleType}=[:solid],
    labels::Union{Vector{<:AbstractString},Nothing}=nothing,
)::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

    # Filter out values outside the range of the original plot
    rangeCut!(positions, ylimits!(figure); keep_edges=false)

    if isempty(positions)

        # Don't draw anything if all the flags are outside the original plot window
        LOGGING[] && @warn("ppHorizontalFlags!: All horizontal lines lie outside the plot range")

        return nothing

    else

        # Draw the horizontal lines
        for (i, position) in pairs(positions)

            color     = ring(colors, i)
            linestyle = ring(line_styles, i)

            if isnothing(labels)
                hl = hlines!(figure.current_axis.x, position; color, linestyle)
            else
                label = ring(labels, i)
                hl    = hlines!(figure.current_axis.x, position; color, linestyle, label)
            end

            translate!(Accum, hl, 0, 0, -10)

        end

    end

    isnothing(labels) && return nothing

    return (
        [
            LineElement(; color=ring(colors, i), linestyle=ring(line_styles, i)) for
            i in eachindex(labels)
        ],
        labels,
    )

end

"""
    ppCross!(
        figure::Makie.Figure,
        cross_point::Tuple{<:Real,<:Real};
        <keyword arguments>
    )::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

Draw two lines, one horizontal and one vertical.

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `cross_point::Tuple{<:Real,<:Real}`: Crossing point of the lines.
  - `color::ColorType=WONG_RED`: Color of the lines.
  - `linestyle::LineStyleType=:solid`: Style of the lines.
  - `label::Union{AbstractString,Nothing}=nothing`: Label for the lines. If set to `nothing` no label is printed.

# Returns

  - A tuple with the elements for the legend:

      + A `LineElement` to be used as the marker.
      + The label.
"""
function ppCross!(
    figure::Makie.Figure,
    cross_point::Tuple{<:Real,<:Real};
    color::ColorType=WONG_RED,
    linestyle::LineStyleType=:solid,
    label::Union{AbstractString,Nothing}=nothing,
)::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

    x_limits = xlimits!(figure)
    y_limits = ylimits!(figure)

    # Draw the vertical line
    if x_limits[1] < cross_point[1] < x_limits[2]

        vl = vlines!(figure.current_axis.x, cross_point[1]; color, linestyle)

        translate!(Accum, vl, 0, 0, -10)

    else

        LOGGING[] && @warn("ppCross!: The vertical line lies outside the plot range")

    end

    # Draw the horizontal line
    if y_limits[1] < cross_point[2] < y_limits[2]

        if isnothing(label)
            hl = hlines!(figure.current_axis.x, cross_point[2]; color, linestyle)
        else
            hl = hlines!(figure.current_axis.x, cross_point[2]; color, linestyle, label)
        end

        translate!(Accum, hl, 0, 0, -10)

    else

        LOGGING[] && @warn("ppCross!: The horizontal line lies outside the plot range")

    end

    isnothing(label) && return nothing

    return [LineElement(; color, linestyle)], [label]

end

"""
    ppABFlags!(
        figure::Makie.Figure,
        slopes::Vector{<:Real}
        intercepts::Vector{<:Real};
        <keyword arguments>
    )::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

Draw lines defined by f(x) = slope * x + intercept.

# Arguments

  - `figure::Makie.Figure`: Makie figure to be drawn over.
  - `slopes::Vector{<:Real}`: List of slopes.
  - `intercepts::Vector{<:Real}`: List of intercepts.
  - `colors::Vector{<:ColorType}=[:red]`: Colors of the lines.
  - `line_styles::Vector{<:LineStyleType}=[:solid]`: Styles of the lines.
  - `labels::Union{Vector{<:AbstractString},Nothing}=nothing`: Labels for the lines. If set to `nothing` no label is printed.

# Returns

  - A tuple with the elements for the legend:

      + `LineElement`s to be used as the marker.
      + The labels.
"""
function ppABFlags!(
    figure::Makie.Figure,
    slopes::Vector{<:Real},
    intercepts::Vector{<:Real};
    colors::Vector{<:ColorType}=[:red],
    line_styles::Vector{<:LineStyleType}=[:solid],
    labels::Union{Vector{<:AbstractString},Nothing}=nothing,
)::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

    x_limits = xlimits!(figure)
    y_limits = ylimits!(figure)

    for (i, (slope, intercept)) in enumerate(zip(slopes, intercepts))

        y_low = slope * x_limits[1] + intercept
        y_high = slope * x_limits[2] + intercept

        if min(y_low, y_high) > y_limits[2] || max(y_low, y_high) < y_limits[1]
            (
                LOGGING[] &&
                @warn("ppABFlags!: The line y = $(slope) * x + $(intercept) lies outside the plot \
                range")
            )
            continue
        end

        color     = ring(colors, i)
        linestyle = ring(line_styles, i)

        if isnothing(labels)
            abl = ablines!(figure.current_axis.x, intercept, slope; color, linestyle)
        else
            label = ring(labels, i)
            abl   = ablines!(figure.current_axis.x, intercept, slope; color, linestyle, label)
        end

        translate!(Accum, abl, 0, 0, -10)

    end

    isnothing(labels) && return nothing

    return (
        [
            LineElement(; color=ring(colors, i), linestyle=ring(line_styles, i)) for
            i in eachindex(labels)
        ],
        labels,
    )

end

"""
    ppFillBelowLine!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

Fill the space below a line plot with a solid `color` down to a `lower_limit`.

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `lower_limit::Number=0.0`: Lower bound.
  - `color::ColorType=WONG_RED`: Color.
  - `alpha::Float64=0.3`: Level of transparency. 1.0 is completely opaque and 0.0 is completely transparent.
  - `label::Union{AbstractString,Nothing}=nothing`: Label for the shaded region. If set to `nothing` no label is printed.

# Returns

  - A tuple with the elements for the legend:

      + A `MarkerElement` to be used as the marker.
      + The label.
"""
function ppFillBelowLine!(
    figure::Makie.Figure;
    lower_limit::Number=0.0,
    color::ColorType=WONG_RED,
    alpha::Float64=0.3,
    label::Union{AbstractString,Nothing}=nothing,
)::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

    # Read the data points in the plot
    points = pointData(figure)

    if isempty(points)
        LOGGING[] && @warn("ppFillBelowLine!: There are no points in the figure")
        return nothing
    end

    xs = Vector{Float64}(undef, length(points))
    ys = Vector{Float64}(undef, length(points))

    for (i, point) in pairs(points)
        xs[i] = point[1]
        ys[i] = point[2]
    end

    ys_low = fill(lower_limit, length(xs))

    if isnothing(label)
        bp = band!(figure.current_axis.x, xs, ys_low, ys; color, alpha)
    else
        bp = band!(figure.current_axis.x, xs, ys_low, ys; color, alpha, label)
    end

    translate!(Accum, bp, 0, 0, -10)

    isnothing(label) && return nothing

    return [MarkerElement(; color, alpha, marker=:rect)], [label]

end

"""
    ppArrows!(
        figure::Makie.Figure,
        positions::Vector{NTuple{4,Float64}};
        <keyword arguments>
    )::Nothing

Draw arrows.

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `positions::Vector{NTuple{4,Float64}}`: The x, y, u, and v coordinates of the arrows. x and y indicate the position of the tails, and u and v the position of the point of the arrows.
  - `colors::Vector{<:ColorType}=[WONG_RED]`: Colors of the arrows.
"""
function ppArrows!(
    figure::Makie.Figure,
    positions::Vector{NTuple{4,Float64}};
    colors::Vector{<:ColorType}=[WONG_RED],
)::Nothing

    for (i, position) in pairs(positions)

        x, y, u, v = position
        color = ring(colors, i)

        # Draw the arrows
        arrows2d!(figure.current_axis.x, [x], [y], [u], [v]; color)

    end

    return nothing

end

"""
    ppAnnotation!(figure::Makie.Figure, text::AbstractString; <keyword arguments>)::Nothing

Add an annotation to the plot.

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `text::AbstractString`: Text to be written.
  - `position::Tuple{<:Real,<:Real}=(0.04, 0.98)`: Relative position of the top left corner of the text box.
  - `color=:black`: Text color.
  - `fontsize::Int=FONT_SIZE`: Font size.
"""
function ppAnnotation!(
    figure::Makie.Figure,
    text::AbstractString;
    position::Tuple{<:Real,<:Real}=(0.04, 0.98),
    color=:black,
    fontsize::Int=FONT_SIZE,
)::Nothing

    text!(
        figure.current_axis.x,
        position[1],
        position[2];
        text,
        align=(:left, :top),
        color,
        space=:relative,
        fontsize,
    )

    return nothing

end

"""
    ppBarPlotLabels(
        ::Makie.Figure,
        components::Vector{Symbol};
        <keyword arguments>
    )::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

Return the legend elements for the plot made by [`gasBarPlot`](@ref).

# Arguments

  - `::Makie.Figure`: Makie figure.
  - `components::Vector{Symbol}`: List of gas components to be considered. See [`COMPONENTS`](@ref) for options.
  - `colors=Makie.wong_colors()`: Colors of the bars.

# Returns

  - A tuple with the elements for the legend:

      + `PolyElement`s to be used in the legend.
      + The label strings.
"""
function ppBarPlotLabels(
    ::Makie.Figure,
    components::Vector{Symbol};
    colors=Makie.wong_colors(),
)::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

    labels = [QTY_REGISTRY[Symbol(component, :_fraction)].qty_label for component in components]

    return [PolyElement(polycolor=colors[i]) for i in 1:length(labels)], labels

end

@doc raw"""
    ppFitLine!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

Draw a linear fit for the data in `figure`.

An annotation with the equation $y = a \, x + b$, and the fitted values for $a$ and $b$, will be positioned in the upper right corner of the plot.

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `text_position::Tuple{<:Real,<:Real}=(0.04, 0.98)`: Relative position of the top left corner of the text box.
  - `text_align::NTuple{2,Symbol}=(:left, :top)`: Corner of the legend box whose positions is set with `text_position`.
  - `weights::Union{Vector{Float64},Nothing}=nothing`: Weights for the fits. Set to `nothing` for a non-weighted fit.
  - `error_formating::Symbol=:std_error`: Error format for the annotation. The options are:

      + `:std_error`     -> mean ± standard_error.
      + `:conf_interval` -> mean ± max(upper$_{95\%}$ - mean, mean - lower$_{95\%}$).
  - `interval::Symbol=:prediction`: Type of prediction band for the linear fit. The options are:

      + `:confidence`: Confidence interval.
      + `:prediction`: Prediction interval.
  - `color::ColorType=WONG_RED`: Color of the line.
  - `linestyle::LineStyleType=:solid`: Style of the line.
  - `linewidth::Int=3`: Line width.

# Returns

  - A tuple with the elements for the legend:

      + A `LineElement` to be used as the marker.
      + The label.
"""
function ppFitLine!(
    figure::Makie.Figure;
    text_position::Tuple{<:Real,<:Real}=(0.04, 0.98),
    text_align::NTuple{2,Symbol}=(:left, :top),
    weights::Union{Vector{Float64},Nothing}=nothing,
    error_formating::Symbol=:std_error,
    interval::Symbol=:prediction,
    color::ColorType=WONG_RED,
    linestyle::LineStyleType=:solid,
    linewidth::Int=3,
)::Union{Tuple{Vector{Vector{<:LegendElement}},Vector{<:AbstractString}},Nothing}

    # Read the data points in the plot
    points = pointData(figure)

    if isempty(points)

        LOGGING[] && @warn("ppFitLine!: There are no points in the figure")

        return nothing

    end

    sort!(points; by=x -> x[1])

    # Get the scaling of each axis
    x_scaling = xscale(figure)
    y_scaling = yscale(figure)

    ################################################################################################
    # Linear fit
    ################################################################################################

    # Get the x coordinates of the points
    x_points = x_scaling.(Float64[point[1] for point in points])

    # Get the y coordinates of the points
    y_points = y_scaling.(Float64[point[2] for point in points])

    # Find NaN points
    xnan_idxs = map(isnan, x_points)
    ynan_idxs = map(isnan, y_points)

    nan_idxs = xnan_idxs ∪ ynan_idxs

    # Delete NaN points
    deleteat!(x_points, nan_idxs)
    deleteat!(y_points, nan_idxs)

    # Compute the linear fit
    X = [ones(length(x_points)) x_points]

    if isnothing(weights)
        linear_model = lm(X, y_points)
    else
        linear_model = lm(X, y_points; weights)
    end

    # Read the fitted coeficients
    coeff = coef(linear_model)
    intercept_mean = coeff[1]
    slope_mean = coeff[2]

    y_limits = [extrema(y_points)...]
    x_limits = @. (y_limits - intercept_mean) / slope_mean

    # Values to sample the linear model and compute the uncertainty bands
    x_band = range(x_limits..., 100)
    X_band = [ones(length(x_band)) x_band]

    # Compute the prediction of the linear model
    central, low, upper = predict(linear_model, X_band; interval, level=0.95)

    # Plot the linear fit
    lp = lines!(
        figure.current_axis.x,
        Makie.inverse_transform(x_scaling).(x_band),
        Makie.inverse_transform(y_scaling).(central);
        color,
        linestyle,
        linewidth,
    )

    ################################################################################################
    # Band
    ################################################################################################

    # Draw the uncertainty band
    bp = band!(
        figure.current_axis.x,
        Makie.inverse_transform(x_scaling).(x_band),
        Makie.inverse_transform(y_scaling).(low),
        Makie.inverse_transform(y_scaling).(upper);
        color,
        label=L"95\% \,\, \text{confidence band}",
    )

    translate!(Accum, lp, 0, 0, -9)
    translate!(Accum, bp, 0, 0, -10)

    ################################################################################################
    # Annotation
    ################################################################################################

    # Compute the fitting errors
    if error_formating == :conf_interval

        conf_int = confint(linear_model)
        intercept_error = max(conf_int[1, 2] - intercept_mean, intercept_mean - conf_int[1, 1])
        slope_error = max(conf_int[2, 2] - slope_mean, slope_mean - conf_int[2, 1])

    elseif error_formating == :std_error

        intercept_error, slope_error = stderror(linear_model)

    else

        throw(ArgumentError("ppFitLine!: `error_formating` can only be :conf_interval or \
        :std_error, but I got :$(error_formating)"))

    end

    # Format the mean and error values
    intercept, δintercept = formatError(intercept_mean, intercept_error)
    slope, δslope = formatError(slope_mean, slope_error)

    # Set the position of the selected top corner of the legend box
    x_tp = text_position[1]
    y_tp = text_position[2]

    # Draw the annotation
    text!(
        figure.current_axis.x,
        [(x_tp, y_tp), (x_tp, y_tp - 0.05), (x_tp, y_tp - 0.1)];
        text=[L"y = a \, x + b", L"a = %$slope \pm %$δslope", L"b = %$intercept \pm %$δintercept"],
        align=text_align,
        color,
        space=:relative,
    )

    return (
        [
            [
                PolyElement(; color=(color, Makie.current_default_theme().Band.alpha)),
                LineElement(; color, linestyle),
            ]
        ],
        [L"95\% \,\, \text{confidence band}"],
    )

end

###############
# Observations
###############

"""
    ppKennicutt1998!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

Draw a line plot with the fit for the Kennicutt-Schmidt relation from Kennicutt (1998).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `x_unit::Unitful.Units=u"Msun * pc^-2"`: Unit for the area density of gas used in `figure`.
  - `y_unit::Unitful.Units=u"Msun * yr^-1 * kpc^-2"`: Unit for the area density of star formation rate used in `figure`.
  - `x_log::Bool=true`: If the x axis is ``\\log_{10}(\\Sigma_\\mathrm{HI + H_2})`` (`x_log` = true) or just ``\\Sigma_\\mathrm{HI + H_2}`` (`x_log` = false).
  - `y_log::Bool=true`: If the y axis is ``\\log_{10}(\\Sigma_\\mathrm{SFR})`` (`y_log` = true) or just ``\\Sigma_\\mathrm{SFR}`` (`y_log` = false).
  - `extend::Float64=0.0`: By default the y axis limits of the line will be the vertical range of points in the plot. This can be extended by the fraction `extend` of the vertical range.
  - `color::ColorType=WONG_RED`: Color for the line.
  - `linestyles::Vector{<:LineStyleType}=[:solid, :dash],`: Styles for the lines. The first style will indicate the range for which there are experimental data, and the second one will be for the extrapolation.
  - `linewidth::Int=3`: Line width.

# Returns

  - A tuple with the elements for the legend:

      + A `LineElement` to be used as the marker.
      + The label.

# References

R. C. Kennicutt (1998). *The Global Schmidt Law in Star-forming Galaxies*. The Astrophysical Journal, **498(2)**, 541-552. [doi:10.1086/305588](https://doi.org/10.1086/305588)
"""
function ppKennicutt1998!(
    figure::Makie.Figure;
    x_unit::Unitful.Units=u"Msun * pc^-2",
    y_unit::Unitful.Units=u"Msun * yr^-1 * kpc^-2",
    x_log::Bool=true,
    y_log::Bool=true,
    extend::Float64=0.0,
    color::ColorType=WONG_RED,
    linestyles::Vector{<:LineStyleType}=[:solid, :dash],
    linewidth::Int=3,
)::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

    # Read the data points in the plot
    points = pointData(figure)

    if isempty(points)
        LOGGING[] && @warn("ppKennicutt1998!: There are no points in the figure")
        return nothing
    end

    ################################################################################################
    # Range of Σsfr in the plot
    ################################################################################################

    # Get the extrema of the y coordinates
    y_limits = [extrema(Float64[point[2] for point in points])...]

    # Compute the vertical range, and if it is too small extend it
    y_range = y_limits[2] - y_limits[1]

    if iszero(extend) && (abs(y_range / y_limits[1]) < 0.1)
        extend = 0.4 / abs(y_range / y_limits[1])
    end

    # Extend the y limits the required amount
    if extend > 0.0

        extension = y_range * extend

        y_limits[1] -= extension
        y_limits[2] += extension

    end

    ################################################################################################
    # Range of Σsfr in Kennicutt (1998)
    ################################################################################################

    # Set the correct unit and scale for the range of experimental values
    if y_log
        kennicutt_range = log10.(ustrip.(y_unit, SFR_RANGE_KS98))
    else
        kennicutt_range = ustrip.(y_unit, SFR_RANGE_KS98)
    end

    # Set the y ranges to be plotted
    y_ranges = [kennicutt_range]

    # If there is extrapolation add new ranges
    if y_limits[2] > kennicutt_range[2]
        push!(y_ranges, [kennicutt_range[2], y_limits[2]])
    end
    if y_limits[1] < kennicutt_range[1]
        push!(y_ranges, [y_limits[1], kennicutt_range[1]])
    end

    ################################################################################################
    # Plot the fit from Kennicutt (1998)
    ################################################################################################

    for (y_zone, linestyle) in zip(y_ranges, [linestyles..., linestyles[2]])

        # Compute the extrema of the star formation area density
        if y_log
            Σsfr = @. exp10(y_zone) * y_unit
        else
            Σsfr = @. y_zone * y_unit
        end

        # Compute the extrema of the gas mass area density
        Σgas     = invKSLawKennicutt1998(Σsfr; log_output=false)
        x_limits = Measurements.value.(Σgas)

        # Compute the values for the x axis
        x_points = collect(range(x_limits[1], x_limits[2], 100))

        if x_log
            x_axis = @. log10(ustrip(x_unit, x_points))
        else
            x_axis = @. ustrip(x_unit, x_points)
        end

        # Compute the values for the y axis
        y_points = KSLawKennicutt1998(x_points; log_output=false)

        if y_log
            y_axis = @. log10(ustrip(y_unit, y_points))
        else
            y_axis = @. ustrip(y_unit, y_points)
        end

        values        = Measurements.value.(y_axis)
        uncertainties = Measurements.uncertainty.(y_axis)

        bp = band!(
            figure.current_axis.x,
            x_axis,
            values .- uncertainties,
            values .+ uncertainties;
            color,
        )

        lp = lines!(
            figure.current_axis.x,
            x_axis,
            values;
            color,
            linestyle,
            linewidth,
            label="Kennicutt (1998)",
        )

        # Put the post processing elements at the back of the plot
        translate!(Accum, lp, 0, 0, -9)
        translate!(Accum, bp, 0, 0, -10)

    end

    return [LineElement(; color, linestyle=linestyles[1], linewidth)], ["Kennicutt (1998)"]

end

"""
    ppBigiel2008!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

Draw a line plot with the fit for the Kennicutt-Schmidt relation from Bigiel et al. (2008).

!!! note

    The resolution used in Bigiel et al. (2008) is 750 pc (see Section 1).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `molecular::Bool=true`: If the x axis will be the area mass density of molecular hydrogen, or, if set to `false`, the area mass density of neutral hydrogen.
  - `x_unit::Unitful.Units=u"Msun * pc^-2"`: Unit for the area density of gas used in `figure`.
  - `y_unit::Unitful.Units=u"Msun * yr^-1 * kpc^-2"`: Unit for the area density of star formation rate used in `figure`.
  - `x_log::Bool=true`: If the x axis is ``\\log_{10}(\\Sigma_\\mathrm{H})`` (`x_log` = true) or just ``\\Sigma_\\mathrm{H}`` (`x_log` = false).
  - `y_log::Bool=true`: If the y axis is ``\\log_{10}(\\Sigma_\\mathrm{SFR})`` (`y_log` = true) or just ``\\Sigma_\\mathrm{SFR}`` (`y_log` = false).
  - `extend::Float64=0.0`: By default the y axis limits will be the vertical range of the points in the plot. This can be extended by the multiplicative factor `extend` of the vertical range.
  - `color::ColorType=WONG_RED`: Color for the line.
  - `linestyles::Vector{<:LineStyleType}=[:solid, :dash],`: Styles for the lines. The first style will indicate the range for which there are experimental data, and the second one will be for the extrapolation.
  - `linewidth::Int=3`: Line width.

# Returns

  - A tuple with the elements for the legend:

      + A `LineElement` to be used as the marker.
      + The label.

# References

F. Bigiel et al. (2008). *THE STAR FORMATION LAW IN NEARBY GALAXIES ON SUB-KPC SCALES*. The Astrophysical Journal, **136(6)**, 2846. [doi:10.1088/0004-6256/136/6/2846](https://doi.org/10.1088/0004-6256/136/6/2846)
"""
function ppBigiel2008!(
    figure::Makie.Figure;
    molecular::Bool=true,
    x_unit::Unitful.Units=u"Msun * pc^-2",
    y_unit::Unitful.Units=u"Msun * yr^-1 * kpc^-2",
    x_log::Bool=true,
    y_log::Bool=true,
    extend::Float64=0.0,
    color::ColorType=WONG_RED,
    linestyles::Vector{<:LineStyleType}=[:solid, :dash],
    linewidth::Int=3,
)::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

    # Read the data points in the plot
    points = pointData(figure)

    if isempty(points)
        LOGGING[] && @warn("ppBigiel2008!: There are no points in the figure")
        return nothing
    end

    ################################################################################################
    # Range of Σsfr in the plot
    ################################################################################################

    # Get the extrema of the y coordinates
    y_limits = [extrema(Float64[point[2] for point in points])...]

    # Compute the vertical range, and if it is too small extend it
    y_range = y_limits[2] - y_limits[1]

    if iszero(extend) && (abs(y_range / y_limits[1]) < 0.1)
        extend = 0.4 / abs(y_range / y_limits[1])
    end

    # Extend the y limits the required amount
    if extend > 0.0

        extension = y_range * extend

        y_limits[1] -= extension
        y_limits[2] += extension

    end

    ################################################################################################
    # Range of Σsfr in Bigiel et al. (2008)
    ################################################################################################

    # Set the correct unit and scale for the range of experimental values
    if y_log
        bigiel_range = log10.(ustrip.(y_unit, SFR_RANGE_BIGIEL2008))
    else
        bigiel_range = ustrip.(y_unit, SFR_RANGE_BIGIEL2008)
    end

    # Set the y ranges to be plotted
    y_ranges = [bigiel_range]

    # If there is extrapolation add new ranges
    if y_limits[2] > bigiel_range[2]
        push!(y_ranges, [bigiel_range[2], y_limits[2]])
    end
    if y_limits[1] < bigiel_range[1]
        push!(y_ranges, [y_limits[1], bigiel_range[1]])
    end

    ################################################################################################
    # Plot the fit from Bigiel et al. (2008)
    ################################################################################################

    for (y_zone, linestyle) in zip(y_ranges, [linestyles..., linestyles[2]])

        # Compute the extrema of the star formation area density
        if y_log
            Σsfr = @. exp10(y_zone) * y_unit
        else
            Σsfr = @. y_zone * y_unit
        end

        # Compute the extrema of the gas mass area density
        ΣH       = invKSLawBigiel2008(Σsfr; molecular, log_output=false)
        x_limits = Measurements.value.(ΣH)

        # Compute the values for the x axis
        x_points = collect(range(x_limits[1], x_limits[2], 100))

        if x_log
            x_axis = @. log10(ustrip(x_unit, x_points))
        else
            x_axis = @. ustrip(x_unit, x_points)
        end

        # Compute the values for the y axis
        y_points = KSLawBigiel2008(x_points; molecular, log_output=false)

        if y_log
            y_axis = @. log10(ustrip(y_unit, y_points))
        else
            y_axis = @. ustrip(y_unit, y_points)
        end

        values        = Measurements.value.(y_axis)
        uncertainties = Measurements.uncertainty.(y_axis)

        bp = band!(
            figure.current_axis.x,
            x_axis,
            values .- uncertainties,
            values .+ uncertainties;
            color,
        )

        lp = lines!(
            figure.current_axis.x,
            x_axis,
            values;
            color,
            linestyle,
            linewidth,
            label="Bigiel et al. (2008)",
        )

        # Put the post processing elements at the back of the plot
        translate!(Accum, lp, 0, 0, -9)
        translate!(Accum, bp, 0, 0, -10)

    end

    return [LineElement(; color, linestyle=linestyles[1], linewidth)], ["Bigiel et al. (2008)"]

end

"""
    ppCologni2026!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

Draw a line plot with the fit for the Kennicutt-Schmidt relation from Cologni et al. (2026).

!!! note

    The resolution used in Cologni et al. (2026) is 3.0 kpc (see Section 3.2).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `x_unit::Unitful.Units=u"Msun * pc^-2"`: Unit for the area density of gas used in `figure`.
  - `y_unit::Unitful.Units=u"Msun * yr^-1 * kpc^-2"`: Unit for the area density of star formation rate used in `figure`.
  - `x_log::Bool=true`: If the x axis is ``\\log_{10}(\\Sigma_\\mathrm{H})`` (`x_log` = true) or just ``\\Sigma_\\mathrm{H}`` (`x_log` = false).
  - `y_log::Bool=true`: If the y axis is ``\\log_{10}(\\Sigma_\\mathrm{SFR})`` (`y_log` = true) or just ``\\Sigma_\\mathrm{SFR}`` (`y_log` = false).
  - `extend::Float64=0.0`: By default the y axis limits will be the vertical range of the points in the plot. This can be extended by the multiplicative factor `extend` of the vertical range.
  - `color::ColorType=WONG_RED`: Color for the line.
  - `linestyles::Vector{<:LineStyleType}=[:solid, :dash],`: Styles for the lines. The first style will indicate the range for which there are experimental data, and the second one will be for the extrapolation.
  - `linewidth::Int=3`: Line width.

# Returns

  - A tuple with the elements for the legend:

      + A `LineElement` to be used as the marker.
      + The label.

# References

R. Cologni et al. (2026). *Resolved molecular gas and star formation in massive unquenched spirals*. Astronomy and Astrophysics, **709**, A148. [doi:10.1051/0004-6361/202558486](https://doi.org/10.1051/0004-6361/202558486)
"""
function ppCologni2026!(
    figure::Makie.Figure;
    x_unit::Unitful.Units=u"Msun * pc^-2",
    y_unit::Unitful.Units=u"Msun * yr^-1 * kpc^-2",
    x_log::Bool=true,
    y_log::Bool=true,
    extend::Float64=0.0,
    color::ColorType=WONG_RED,
    linestyles::Vector{<:LineStyleType}=[:solid, :dash],
    linewidth::Int=3,
)::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

    # Read the data points in the plot
    points = pointData(figure)

    if isempty(points)
        LOGGING[] && @warn("ppCologni2026!: There are no points in the figure")
        return nothing
    end

    ################################################################################################
    # Range of Σsfr in the plot
    ################################################################################################

    # Get the extrema of the y coordinates
    y_limits = [extrema(Float64[point[2] for point in points])...]

    # Compute the vertical range, and if it is too small extend it
    y_range = y_limits[2] - y_limits[1]

    if iszero(extend) && (abs(y_range / y_limits[1]) < 0.1)
        extend = 0.4 / abs(y_range / y_limits[1])
    end

    # Extend the y limits the required amount
    if extend > 0.0

        extension = y_range * extend

        y_limits[1] -= extension
        y_limits[2] += extension

    end

    ################################################################################################
    # Range of Σsfr in Cologni et al. (2026)
    ################################################################################################

    # Set the correct unit and scale for the range of experimental values
    if y_log
        cologni_range = log10.(ustrip.(y_unit, SFR_RANGE_COLOGNI2026))
    else
        cologni_range = ustrip.(y_unit, SFR_RANGE_COLOGNI2026)
    end

    # Set the y ranges to be plotted
    y_ranges = [cologni_range]

    # If there is extrapolation add new ranges
    if y_limits[2] > cologni_range[2]
        push!(y_ranges, [cologni_range[2], y_limits[2]])
    end
    if y_limits[1] < cologni_range[1]
        push!(y_ranges, [y_limits[1], cologni_range[1]])
    end

    ################################################################################################
    # Plot the fit from Cologni et al. (2026)
    ################################################################################################

    for (i, (y_zone, linestyle)) in enumerate(zip(y_ranges, [linestyles..., linestyles[2]]))

        # Compute the extrema of the star formation area density
        if y_log
            Σsfr = @. exp10(y_zone) * y_unit
        else
            Σsfr = @. y_zone * y_unit
        end

        # Compute the extrema of the gas mass area density
        ΣH       = invKSLawCologni2026(Σsfr; log_output=false)
        x_limits = Measurements.value.(ΣH)

        # Compute the values for the x axis
        x_points = collect(range(x_limits[1], x_limits[2], 100))

        if x_log
            x_axis = @. log10(ustrip(x_unit, x_points))
        else
            x_axis = @. ustrip(x_unit, x_points)
        end

        # Compute the values for the y axis
        y_points = KSLawCologni2026(x_points; log_output=false)

        if y_log
            y_axis = @. log10(ustrip(y_unit, y_points))
        else
            y_axis = @. ustrip(y_unit, y_points)
        end

        values        = Measurements.value.(y_axis)
        uncertainties = Measurements.uncertainty.(y_axis)

        bp = band!(
            figure.current_axis.x,
            x_axis,
            values .- uncertainties,
            values .+ uncertainties;
            color,
        )

        lp = lines!(
            figure.current_axis.x,
            x_axis,
            values;
            color,
            linestyle,
            linewidth,
            label="Cologni et al. (2026)",
        )

        # Put the post processing elements at the back of the plot
        translate!(Accum, lp, 0, 0, -9)
        translate!(Accum, bp, 0, 0, -10)

    end

    return [LineElement(; color, linestyle=linestyles[1], linewidth)], ["Cologni et al. (2026)"]

end

"""
    ppLin2019!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

Draw a line plot with the fit for the Kennicutt-Schmidt relation from Lin et al. (2019).

!!! note

    The resolution used in Lin et al. (2019) is 1.0 kpc (see Section 4).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `x_unit::Unitful.Units=u"Msun * pc^-2"`: Unit for the area density of gas used in `figure`.
  - `y_unit::Unitful.Units=u"Msun * yr^-1 * kpc^-2"`: Unit for the area density of star formation rate used in `figure`.
  - `x_log::Bool=true`: If the x axis is ``\\log_{10}(\\Sigma_\\mathrm{H})`` (`x_log` = true) or just ``\\Sigma_\\mathrm{H}`` (`x_log` = false).
  - `y_log::Bool=true`: If the y axis is ``\\log_{10}(\\Sigma_\\mathrm{SFR})`` (`y_log` = true) or just ``\\Sigma_\\mathrm{SFR}`` (`y_log` = false).
  - `extend::Float64=0.0`: By default the y axis limits will be the vertical range of the points in the plot. This can be extended by the multiplicative factor `extend` of the vertical range.
  - `color::ColorType=WONG_RED`: Color for the line.
  - `linestyles::Vector{<:LineStyleType}=[:solid, :dash],`: Styles for the lines. The first style will indicate the range for which there are experimental data, and the second one will be for the extrapolation.
  - `linewidth::Int=3`: Line width.

# Returns

  - A tuple with the elements for the legend:

      + A `LineElement` to be used as the marker.
      + The label.

# References

L. Lin et al. (2019). *The ALMaQUEST Survey: The Molecular Gas Main Sequence and the Origin of the Star-forming Main Sequence*. The Astrophysical Journal Letters, **884(2)**, L33. [doi:10.3847/2041-8213/ab4815](https://doi.org/10.3847/2041-8213/ab4815)
"""
function ppLin2019!(
    figure::Makie.Figure;
    x_unit::Unitful.Units=u"Msun * pc^-2",
    y_unit::Unitful.Units=u"Msun * yr^-1 * kpc^-2",
    x_log::Bool=true,
    y_log::Bool=true,
    extend::Float64=0.0,
    color::ColorType=WONG_RED,
    linestyles::Vector{<:LineStyleType}=[:solid, :dash],
    linewidth::Int=3,
)::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

    # Read the data points in the plot
    points = pointData(figure)

    if isempty(points)
        LOGGING[] && @warn("ppLin2019!: There are no points in the figure")
        return nothing
    end

    ################################################################################################
    # Range of Σsfr in the plot
    ################################################################################################

    # Get the extrema of the y coordinates
    y_limits = [extrema(Float64[point[2] for point in points])...]

    # Compute the vertical range, and if it is too small extend it
    y_range = y_limits[2] - y_limits[1]

    if iszero(extend) && (abs(y_range / y_limits[1]) < 0.1)
        extend = 0.4 / abs(y_range / y_limits[1])
    end

    # Extend the y limits the required amount
    if extend > 0.0

        extension = y_range * extend

        y_limits[1] -= extension
        y_limits[2] += extension

    end

    ################################################################################################
    # Range of Σsfr in Lin et al. (2019)
    ################################################################################################

    # Set the correct unit and scale for the range of experimental values
    if y_log
        lin_range = log10.(ustrip.(y_unit, SFR_RANGE_LIN2019))
    else
        lin_range = ustrip.(y_unit, SFR_RANGE_LIN2019)
    end

    # Set the y ranges to be plotted
    y_ranges = [lin_range]

    # If there is extrapolation add new ranges
    if y_limits[2] > lin_range[2]
        push!(y_ranges, [lin_range[2], y_limits[2]])
    end
    if y_limits[1] < lin_range[1]
        push!(y_ranges, [y_limits[1], lin_range[1]])
    end

    ################################################################################################
    # Plot the fit from Lin et al. (2019)
    ################################################################################################

    for (y_zone, linestyle) in zip(y_ranges, [linestyles..., linestyles[2]])

        # Compute the extrema of the star formation area density
        if y_log
            Σsfr = @. exp10(y_zone) * y_unit
        else
            Σsfr = @. y_zone * y_unit
        end

        # Compute the extrema of the gas mass area density
        ΣH       = invKSLawLin2019(Σsfr; log_output=false)
        x_limits = Measurements.value.(ΣH)

        # Compute the values for the x axis
        x_points = collect(range(x_limits[1], x_limits[2], 100))

        if x_log
            x_axis = @. log10(ustrip(x_unit, x_points))
        else
            x_axis = @. ustrip(x_unit, x_points)
        end

        # Compute the values for the y axis
        y_points = KSLawLin2019(x_points; log_output=false)

        if y_log
            y_axis = @. log10(ustrip(y_unit, y_points))
        else
            y_axis = @. ustrip(y_unit, y_points)
        end

        values        = Measurements.value.(y_axis)
        uncertainties = Measurements.uncertainty.(y_axis)

        bp = band!(
            figure.current_axis.x,
            x_axis,
            values .- uncertainties,
            values .+ uncertainties;
            color,
        )

        lp = lines!(
            figure.current_axis.x,
            x_axis,
            values;
            color,
            linestyle,
            linewidth,
            label="Lin et al. (2019)",
        )

        # Put the post processing elements at the back of the plot
        translate!(Accum, lp, 0, 0, -9)
        translate!(Accum, bp, 0, 0, -10)

    end

    return [LineElement(; color, linestyle=linestyles[1], linewidth)], ["Lin et al. (2019)"]

end

"""
    ppQuerejeta2021!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

Draw a line plot with the fit for the Kennicutt-Schmidt relation from Querejeta et al. (2021).

!!! note

    The resolution used in Querejeta et al. (2021) is 1.5 kpc (see Section 2.3).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `x_unit::Unitful.Units=u"Msun * pc^-2"`: Unit for the area density of gas used in `figure`.
  - `y_unit::Unitful.Units=u"Msun * yr^-1 * kpc^-2"`: Unit for the area density of star formation rate used in `figure`.
  - `x_log::Bool=true`: If the x axis is ``\\log_{10}(\\Sigma_\\mathrm{H})`` (`x_log` = true) or just ``\\Sigma_\\mathrm{H}`` (`x_log` = false).
  - `y_log::Bool=true`: If the y axis is ``\\log_{10}(\\Sigma_\\mathrm{SFR})`` (`y_log` = true) or just ``\\Sigma_\\mathrm{SFR}`` (`y_log` = false).
  - `extend::Float64=0.0`: By default the y axis limits will be the vertical range of the points in the plot. This can be extended by the multiplicative factor `extend` of the vertical range.
  - `color::ColorType=WONG_RED`: Color for the line.
  - `linestyles::Vector{<:LineStyleType}=[:solid, :dash],`: Styles for the lines. The first style will indicate the range for which there are experimental data, and the second one will be for the extrapolation.
  - `linewidth::Int=3`: Line width.

# Returns

  - A tuple with the elements for the legend:

      + A `LineElement` to be used as the marker.
      + The label.

# References

M. Querejeta et al. (2021). *Stellar structures, molecular gas, and star formation across the PHANGS sample of nearby galaxies*. Astronomy and Astrophysics, **656**, A133. [doi:10.1051/0004-6361/202140695](https://doi.org/10.1051/0004-6361/202140695)
"""
function ppQuerejeta2021!(
    figure::Makie.Figure;
    x_unit::Unitful.Units=u"Msun * pc^-2",
    y_unit::Unitful.Units=u"Msun * yr^-1 * kpc^-2",
    x_log::Bool=true,
    y_log::Bool=true,
    extend::Float64=0.0,
    color::ColorType=WONG_RED,
    linestyles::Vector{<:LineStyleType}=[:solid, :dash],
    linewidth::Int=3,
)::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

    # Read the data points in the plot
    points = pointData(figure)

    if isempty(points)
        LOGGING[] && @warn("ppQuerejeta2021!: There are no points in the figure")
        return nothing
    end

    ################################################################################################
    # Range of Σsfr in the plot
    ################################################################################################

    # Get the extrema of the y coordinates
    y_limits = [extrema(Float64[point[2] for point in points])...]

    # Compute the vertical range, and if it is too small extend it
    y_range = y_limits[2] - y_limits[1]

    if iszero(extend) && (abs(y_range / y_limits[1]) < 0.1)
        extend = 0.4 / abs(y_range / y_limits[1])
    end

    # Extend the y limits the required amount
    if extend > 0.0

        extension = y_range * extend

        y_limits[1] -= extension
        y_limits[2] += extension

    end

    ################################################################################################
    # Range of Σsfr in Querejeta et al. (2021)
    ################################################################################################

    # Set the correct unit and scale for the range of experimental values
    if y_log
        querejeta_range = log10.(ustrip.(y_unit, SFR_RANGE_QUEREJETA2021))
    else
        querejeta_range = ustrip.(y_unit, SFR_RANGE_QUEREJETA2021)
    end

    # Set the y ranges to be plotted
    y_ranges = [querejeta_range]

    # If there is extrapolation add new ranges
    if y_limits[2] > querejeta_range[2]
        push!(y_ranges, [querejeta_range[2], y_limits[2]])
    end
    if y_limits[1] < querejeta_range[1]
        push!(y_ranges, [y_limits[1], querejeta_range[1]])
    end

    ################################################################################################
    # Plot the fit from Querejeta et al. (2021)
    ################################################################################################

    for (y_zone, linestyle) in zip(y_ranges, [linestyles..., linestyles[2]])

        # Compute the extrema of the star formation area density
        if y_log
            Σsfr = @. exp10(y_zone) * y_unit
        else
            Σsfr = @. y_zone * y_unit
        end

        # Compute the extrema of the gas mass area density
        ΣH       = invKSLawQuerejeta2021(Σsfr; log_output=false)
        x_limits = Measurements.value.(ΣH)

        # Compute the values for the x axis
        x_points = collect(range(x_limits[1], x_limits[2], 100))

        if x_log
            x_axis = @. log10(ustrip(x_unit, x_points))
        else
            x_axis = @. ustrip(x_unit, x_points)
        end

        # Compute the values for the y axis
        y_points = KSLawQuerejeta2021(x_points; log_output=false)

        if y_log
            y_axis = @. log10(ustrip(y_unit, y_points))
        else
            y_axis = @. ustrip(y_unit, y_points)
        end

        values        = Measurements.value.(y_axis)
        uncertainties = Measurements.uncertainty.(y_axis)

        bp = band!(
            figure.current_axis.x,
            x_axis,
            values .- uncertainties,
            values .+ uncertainties;
            color,
        )

        lp = lines!(
            figure.current_axis.x,
            x_axis,
            values;
            color,
            linestyle,
            linewidth,
            label="Querejeta et al. (2021)",
        )

        # Put the post processing elements at the back of the plot
        translate!(Accum, lp, 0, 0, -9)
        translate!(Accum, bp, 0, 0, -10)

    end

    return [LineElement(; color, linestyle=linestyles[1], linewidth)], ["Querejeta et al. (2021)"]

end

"""
    ppBigiel2010!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

Draw a scatter plot of the SFR surface density vs. gas surface density (Kennicutt-Schmidt law) for a given galaxy, using the data from Bigiel et al. (2010).

!!! note

    The resolution used in Bigiel et al. (2010) is 600 pc (see Section 2).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `galaxy::Union{String,Symbol}="NGC 628"`: Target galaxy. The options are:

      + With molecular and and atomic data (Table 2): "NGC 628", "NGC 3184", "NGC 3521", "NGC 4736", "NGC 5055", "NGC 5194", "NGC 6946".
      + With only atomic data (Table 3): "NGC 925", "NGC 2403", "NGC 2841", "NGC 2903", "NGC 3198", "NGC 3351", "NGC 3621", "NGC 3627", "NGC 5236", "NGC 5457", "NGC 7331", "NGC 7793".
      + :all: Every galaxy that is available for the given `quantity`. For more information on each galaxy see Bigiel et al. (2010).
  - `quantity::Symbol=:molecular`: Gas quantity for the x axis. The options are:

      + `:molecular` -> Surface density of molecular gas.
      + `:neutral`   -> Surface density of neutral gas.
      + `:atomic`    -> Surface density of atomic gas.
  - `x_unit::Unitful.Units=u"Msun * pc^-2"`: Unit for the area density of gas used in `figure`.
  - `y_unit::Unitful.Units=u"Msun * yr^-1 * kpc^-2"`: Unit for the area density of star formation rate used in `figure`.
  - `x_log::Bool=true`: If the x axis will be plotted as the ``\\log_{10}`` of the gas surface density.
  - `y_log::Bool=true`: If the y axis will be plotted as the ``\\log_{10}`` of the SFR surface density.
  - `color::ColorType=WONG_RED`: Color of the markers.

# Returns

  - A tuple with the elements for the legend:

      + A `MarkerElement` to be used as the marker.
      + The label.

# References

F. Bigiel et al. (2010). *EXTREMELY INEFFICIENT STAR FORMATION IN THE OUTER DISKS OF NEARBY GALAXIES*. The Astrophysical Journal, **140(5)**, 1194. [doi:10.1088/0004-6256/140/5/1194](https://doi.org/10.1088/0004-6256/140/5/1194)
"""
function ppBigiel2010!(
    figure::Makie.Figure;
    galaxy::Union{String,Symbol}="NGC 628",
    quantity::Symbol=:molecular,
    x_unit::Unitful.Units=u"Msun * pc^-2",
    y_unit::Unitful.Units=u"Msun * yr^-1 *  kpc^-2",
    x_log::Bool=true,
    y_log::Bool=true,
    color::ColorType=WONG_RED,
)::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

    ################################################################################################
    # Load table 2 from Bigiel et al. 2010
    ################################################################################################

    raw_data_2 = CSV.read(
        BIGIEL2010_TABLE_2,
        DataFrame;
        delim='\t',
        skipto=50,
        header=false,
        ignorerepeated=true,
        on_error=:collect,
    )

    table_2 = DataFrame(
        gtype=String[],
        name=String[],
        HI=Union{Quantity,Missing}[],
        H2=Union{Quantity,Missing}[],
        SFR=Union{Quantity,Missing}[],
    )

    for row in eachrow(raw_data_2)

        data = row[1]

        gtype = strip(data[1:13])
        name  = strip(data[14:24])
        HI    = exp10(parseString(data[26:29])) * u"Msun * pc^-2"
        H2    = exp10(parseString(data[36:39])) * u"Msun * pc^-2"
        SFR   = exp10(parseString(data[46:50])) * u"Msun * yr^-1 * kpc^-2"

        push!(table_2, [gtype name HI H2 SFR])

    end

    spirals_2 = filter(:gtype => isequal("Spirals"), table_2)

    ################################################################################################
    # Load table 3 from Bigiel et al. 2010
    ################################################################################################

    raw_data_3 = CSV.read(
        BIGIEL2010_TABLE_3,
        DataFrame;
        delim='\t',
        skipto=48,
        header=false,
        ignorerepeated=true,
        on_error=:collect,
    )

    table_3 = DataFrame(
        gtype=String[],
        name=String[],
        HI=Union{Quantity,Missing}[],
        SFR=Union{Quantity,Missing}[],
    )

    for row in eachrow(raw_data_3)

        data = row[1]

        gtype = strip(data[1:8])
        name  = strip(data[9:19])
        HI    = exp10(parseString(data[21:25])) * u"Msun * pc^-2"
        SFR   = parseString(data[32:37]) * exp10(-5.0) * u"Msun * yr^-1 * kpc^-2"

        push!(table_3, [gtype name HI SFR])

    end

    spirals_3 = filter(:gtype => isequal("Spirals"), table_3)

    ################################################################################################
    # Find the target galaxy and read its values
    ################################################################################################

    if quantity == :molecular

        if galaxy == :all
            target_galaxy = spirals_2
        else
            target_galaxy = filter(:name => isequal(galaxy), spirals_2)
        end

        (
            isempty(target_galaxy) &&
            throw(ArgumentError("ppBigiel2010!: `galaxy` = $(galaxy) is not a spiral galaxy in \
            Table 2 of Bigiel et al. 2010 (notice that you have `quantity` = $(quantity))."))
        )

        Σg   = target_galaxy[!, :H2]
        Σsfr = target_galaxy[!, :SFR]

    elseif quantity == :neutral

        if galaxy == :all
            target_galaxy = spirals_2
        else
            target_galaxy = filter(:name => isequal(galaxy), spirals_2)
        end

        (
            isempty(target_galaxy) &&
            throw(ArgumentError("ppBigiel2010!: `galaxy` = $(galaxy) is not a spiral galaxy in \
            Table 2 of Bigiel et al. 2010 (notice that you have `quantity` = $(quantity))."))
        )

        ΣH2 = target_galaxy[!, :H2]
        ΣHI = target_galaxy[!, :HI]

        Σg   = ΣH2 .+ ΣHI
        Σsfr = target_galaxy[!, :SFR]

    elseif quantity == :atomic

        if galaxy == :all

            # Find the galaxies that are exclusive to table 3
            galaxies_t3 = setdiff(unique(spirals_3[!, :name]), unique(spirals_2[!, :name]))

            # Join the data in table 2 and table 3, ignoring repeated galaxies
            target_galaxy = vcat(
                spirals_2[!, [:HI, :SFR]],
                filter(:name => in(galaxies_t3), spirals_3)[!, [:HI, :SFR]],
            )

        else

            target_galaxy = filter(:name => isequal(galaxy), spirals_2)

        end

        if isempty(target_galaxy)

            target_galaxy = filter(:name => isequal(galaxy), spirals_3)

            (
                isempty(target_galaxy) &&
                throw(ArgumentError("ppBigiel2010!: `galaxy` $(galaxy) is not a spiral galaxy in \
                Table 2 or 3 of Bigiel et al. 2010."))
            )

        end

        Σg   = target_galaxy[!, :HI]
        Σsfr = target_galaxy[!, :SFR]

    else

        throw(ArgumentError("ppBigiel2010!: `quantity` can only be :molecular, :neutral or \
        :atomic, but I got :$(quantity)."))

    end

    # Delete missing data
    idxs = map(ismissing, Σg) ∪ map(ismissing, Σsfr)

    deleteat!(Σg, idxs)
    deleteat!(Σsfr, idxs)

    # Set the correct scale and units
    if x_log
        Σg = log10.(ustrip.(x_unit, Σg))
    else
        Σg = ustrip.(x_unit, Σg)
    end

    if y_log
        Σsfr = log10.(ustrip.(y_unit, Σsfr))
    else
        Σsfr = ustrip.(y_unit, Σsfr)
    end

    ################################################################################################
    # Plot the galactic data
    ################################################################################################

    if galaxy == :all
        label = "Bigiel et al. 2010"
    else
        label = "$(galaxy) - Bigiel et al. 2010"
    end

    sp = scatter!(
        figure.current_axis.x,
        Σg,
        Σsfr;
        color=(color, 0.5),
        marker=:star4,
        markersize=10,
        label,
    )

    translate!(Accum, sp, 0, 0, -10)

    return ([MarkerElement(; color, marker=:star4)], [label])

end

@doc raw"""
    ppSun2023!(
	    figure::Makie.Figure;
        <keyword arguments>
    )::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

Draw a scatter plot of the SFR surface density vs. molecular surface density (molecular Kennicutt-Schmidt law) for a given galaxy, using the data from Sun et al. (2023).

!!! note
    The resolution used in Sun et al. (2023) is 1.5 kpc (see Section 2).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `galaxy::Union{String,Symbol}=:main`: Target galaxy. The options are:

      + One of the 80 galaxies in the dataset, e.g. "ESO097-013", "IC1954", "IC5273", "NGC1546", "NGC1559", "NGC1566", etc. For a full list see the reference below.
      + :main: Every galaxy with $-2.0 < \log_{10}(t_\mathrm{dep} \, / \, \mathrm{Gyr}) < 2.0$, where $t_\mathrm{dep} = \Sigma_\mathrm{H_2} / \Sigma_\mathrm{SFR}$ is the depletion time.
      + :all: All 80 galaxies in the dataset. For more information on each galaxy see Sun et al. (2023).
  - `sfr_calibration::Symbol=:Halpha`: SFR calibration for combining UV, optical, and/or IR data. The options are: `:Halpha`, `:FUV`, and `:AV_corrected_Halpha`. For an explanation of each one see section 2 of Sun et al. (2023).
  - `h2_prescription::Symbol=:S20`: Prescription for the CO-to-H₂ conversion factor. The options are: `:S20`, `:Mw`, `:B13`, and `:G20`. For an explanation of each one see section 2 of Sun et al. (2023).
  - `x_unit::Unitful.Units=u"Msun * pc^-2"`: Unit for the area density of gas used in `figure`.
  - `y_unit::Unitful.Units=u"Msun * yr^-1 * kpc^-2"`: Unit for the area density of star formation rate used in `figure`.
  - `x_log::Bool=true`: If the x axis will be plotted as the ``\\log_{10}`` of the gas surface density.
  - `y_log::Bool=true`: If the y axis will be plotted as the ``\\log_{10}`` of the SFR surface density.
  - `color::ColorType=WONG_RED`: Color of the markers.

# Returns

  - A tuple with the elements for the legend:

      + A `MarkerElement` to be used as the marker.
      + The label.

# References

J. Sun et al. (2023). *Star Formation Laws and Efficiencies across 80 Nearby Galaxies*. The Astrophysical Journal Letters, **945(2)**, L19. [doi:10.3847/2041-8213/acbd9c](https://doi.org/10.3847/2041-8213/acbd9c)
"""
function ppSun2023!(
    figure::Makie.Figure;
    galaxy::Union{String,Symbol}=:main,
    sfr_calibration::Symbol=:Halpha,
    h2_prescription::Symbol=:S20,
    x_unit::Unitful.Units=u"Msun * pc^-2",
    y_unit::Unitful.Units=u"Msun * yr^-1 *  kpc^-2",
    x_log::Bool=true,
    y_log::Bool=true,
    color::ColorType=WONG_RED,
)::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

    ################################################################################################
    # Load table A1 from Sun et al. 2023
    ################################################################################################

    lines = readlines(SUN2023_DATA_PATH)

    # The table is fixed-width with blanks for missing values, so it has to be read using
    # the byte ranges listed in its header (lines 16 to 56). The data starts at line 58
    ranges = [parse(Int, line[1:4]):parse(Int, line[6:8]) for line in lines[16:56]]

    # The first column is the galaxy name, the rest are numbers (missing values are set to Inf)
    clean_data = DataFrame(:Column1 => [strip(line[ranges[1]]) for line in lines[58:end]])
    for (i, range) in enumerate(ranges[2:end])
        clean_data[!, "Column$(i + 1)"] = [
            something(tryparse(Float64, line[range]), Inf) for line in lines[58:end]
        ]
    end

    # Shift in the column indices correspondig to each SFR calibration
    sfr_calibrations = Dict(:Halpha => 0, :FUV => 2, :AV_corrected_Halpha => 4)

    # Shift in the column indices correspondig to each CO-to-H₂ prescription
    h2_prescriptions = Dict(:S20 => 0, :Mw => 2, :B13 => 4, :G20 => 6)

    # List of available galaxies
    galaxies = unique(clean_data[:, 1])

    ################################################################################################
    # Find the target galaxy and read its values
    ################################################################################################

    if isa(galaxy, String)

        (
            galaxy ∈ galaxies ||
            throw(ArgumentError("ppSun2023!: `galaxy` = $(galaxy) is not a valid galaxy"))
        )

        data = filter(:Column1 => isequal(galaxy), clean_data)

    else

        (
            galaxy ∈ [:main, :all] ||
            throw(ArgumentError("ppSun2023!: `galaxy` can only be :main or :all but I got \
            :$(galaxy)"))
        )

        data = clean_data

    end

    Σsfr = data[:, 4 + sfr_calibrations[sfr_calibration]] .* u"Msun * yr^-1 * kpc^-2"
    Σh2  = data[:, 10 + h2_prescriptions[h2_prescription]] .* u"Msun * pc^-2"

    # Set the correct scale and units
    if x_log
        x_data = @. log10(ustrip(x_unit, Σh2))
    else
        x_data = @. ustrip(x_unit, Σh2)
    end

    if y_log
        y_data = @. log10(ustrip(y_unit, Σsfr))
    else
        y_data = @. ustrip(y_unit, Σsfr)
    end

    # Delete missing data
    invalid = x -> isnan(x) || isinf(x)
    idxs    = map(invalid, x_data) ∪ map(invalid, y_data)

    if galaxy == :main
        # Compute the depletion time
        tdep = @. log10(ustrip(u"Gyr", Σh2 ./ Σsfr))

        # Filter galaxies with a depletion time outside the range [-2.0, 2.0]
        # to reproduce Fig. 1 of Sun et al. (2023)
        tdep_filter = x -> isnan(x) || isinf(x) || x < -2.0 || x > 2.0

        idxs = idxs ∪ map(tdep_filter, tdep)
    end

    deleteat!(x_data, idxs)
    deleteat!(y_data, idxs)

    ################################################################################################
    # Plot the galactic data
    ################################################################################################

    if isa(galaxy, String)
        label = "$(galaxy) - Sun et al. (2023)"
    else
        label = "Sun et al. (2023)"
    end

    sp = scatter!(
        figure.current_axis.x,
        x_data,
        y_data;
        color=(color, 0.5),
        marker=:star4,
        markersize=10,
        label,
    )

    # Put the post processing elements at the back of the plot
    translate!(Accum, sp, 0, 0, -10)

    return ([MarkerElement(; color, marker=:star4)], [label])

end

"""
    ppLeroy2008!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

Draw a scatter plot of the SFR surface density vs. gas surface density (Kennicutt-Schmidt law) for a given galaxy, using the data from Leroy et al. (2008).

!!! note

    The resolution used in Leroy et al. (2008) is 800 pc for spirals and 400 pc for dwarf galaxies (Section 3.1).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `quantity::Symbol=:molecular`: Gas quantity for the x axis. The options are:

      + `:molecular` -> Surface density of molecular gas.
      + `:neutral`   -> Surface density of neutral gas.
      + `:atomic`    -> Surface density of atomic gas.
  - `galaxies::Vector=["MW"]`: Target galaxies. The options are:

      + One of the 23 galaxies in Leroy et al. (2008), e.g. "DDO154", "HOI", "HOII", "IC2574", "NGC0628", "NGC0925", etc. For a full list see Leroy et al. (2008).
      + :all: All 23 galaxies in Leroy et al. (2008).
  - `x_unit::Unitful.Units=u"Msun * pc^-2"`: Unit for the area density of gas used in `figure`.
  - `y_unit::Unitful.Units=u"Msun * yr^-1 * kpc^-2"`: Unit for the area density of star formation rate used in `figure`.
  - `x_log::Bool=true`: If the x axis will be plotted as the ``\\log_{10}`` of the gas surface density.
  - `y_log::Bool=true`: If the y axis will be plotted as the ``\\log_{10}`` of the SFR surface density.
  - `error_bars::Bool=false`: If error bars will be plotted.
  - `color::ColorType=WONG_RED,`: Color for the markers.

# Returns

  - A tuple with the elements for the legend:

      + A `MarkerElement` to be used as the marker.
      + The label.

# References

A. K. Leroy et al. (2008). *THE STAR FORMATION EFFICIENCY IN NEARBY GALAXIES: MEASURING WHERE GAS FORMS STARS EFFECTIVELY*. The Astronomical Journal **136(6)**, 2782–2845. [doi:10.1088/0004-6256/136/6/2782](https://doi.org/10.1088/0004-6256/136/6/2782)
"""
function ppLeroy2008!(
    figure::Makie.Figure;
    quantity::Symbol=:molecular,
    galaxies::Vector{<:Union{Symbol,String}}=[:all],
    x_unit::Unitful.Units=u"Msun * pc^-2",
    y_unit::Unitful.Units=u"Msun * kpc^-2 * yr^-1",
    x_log::Bool=true,
    y_log::Bool=true,
    error_bars::Bool=false,
    color::ColorType=WONG_RED,
)::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

    ################################################################################################
    # Load the data from Leroy et al. (2008)
    ################################################################################################

    leroy2008 = load(LEROY2008_DATA_PATH)["dataframe"]

    # List of available galaxies in Leroy et al. (2008)
    leroy_galaxies = unique(leroy2008[!, "Name"])

    ################################################################################################
    # Find the target galaxies and read their values
    ################################################################################################

    legend_elements = Vector{LegendElement}(undef, length(galaxies))
    labels = Vector{String}(undef, length(galaxies))

    for galaxy in galaxies

        if galaxy ∈ leroy_galaxies

            leroy_data = filter(:Name => isequal(galaxy), leroy2008)

        elseif galaxy == :all

            leroy_data = leroy2008

        else

            throw(ArgumentError("ppLeroy2008!: $(galaxy) is not a valid argument for a galaxy"))

        end

        Σsfr = leroy_data[!, "FUV+24"] .± leroy_data[!, "e_FUV+24"]
        ΣH2  = leroy_data[!, "SigmaH2"] .± leroy_data[!, "e_SigmaH2"]
        ΣHI  = leroy_data[!, "SigmaHI"] .± leroy_data[!, "e_SigmaHI"]

        if quantity == :molecular

            Σgas = ΣH2

        elseif quantity == :atomic

            Σgas = ΣHI

        elseif quantity == :neutral

            Σgas = ΣH2 .+ ΣHI

        else

            throw(ArgumentError("ppLeroy2008!: `quantity` can only be :molecular, :atomic or \
            :neutral, but I got :$(quantity)"))

        end

        # Set the correct scale and units for the x axis
        if x_log
            x_data  = @. Measurements.value(log10(ustrip(x_unit, Σgas)))
            x_error = @. Measurements.uncertainty(log10(ustrip(x_unit, Σgas)))
        else
            x_data  = @. Measurements.value(ustrip(x_unit, Σgas))
            x_error = @. Measurements.uncertainty(ustrip(x_unit, Σgas))
        end

        # Set the correct scale and units for the y axis
        if y_log
            y_data  = @. Measurements.value(log10(ustrip(y_unit, Σsfr)))
            y_error = @. Measurements.uncertainty(log10(ustrip(y_unit, Σsfr)))
        else
            y_data  = @. Measurements.value(ustrip(y_unit, Σsfr))
            y_error = @. Measurements.uncertainty(ustrip(y_unit, Σsfr))
        end

        ############################################################################################
        # Plot the galactic data
        ############################################################################################

        sp = scatter!(
            figure.current_axis.x,
            x_data,
            y_data;
            color=(color, 0.7),
            marker=:star4,
            markersize=10,
        )

        translate!(Accum, sp, 0, 0, -9)

        if error_bars

            xerr = errorbars!(
                figure.current_axis.x,
                x_data,
                y_data,
                x_error,
                direction=:x;
                color=(color, 0.7),
            )

            yerr = errorbars!(figure.current_axis.x, x_data, y_data, y_error; color=(color, 0.7))

            translate!(Accum, xerr, 0, 0, -10)
            translate!(Accum, yerr, 0, 0, -10)

        end

    end

    return [MarkerElement(; color, marker=:star4)], ["Leroy et al. (2008)"]

end

"""
    ppdelosReyes2019!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

Draw a scatter plot of the SFR surface density vs. gas surface density (Kennicutt-Schmidt law), using the data from de los Reyes et al. (2019).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `quantity::Symbol=:molecular`: Gas quantity for the x axis. The options are:

      + `:molecular` -> Surface density of molecular gas.
      + `:neutral`   -> Surface density of neutral gas.
      + `:atomic`    -> Surface density of atomic gas.
  - `x_unit::Unitful.Units=u"Msun * pc^-2"`: Unit for the area density of gas used in `figure`.
  - `y_unit::Unitful.Units=u"Msun * yr^-1 * kpc^-2"`: Unit for the area density of star formation rate used in `figure`.
  - `x_log::Bool=true`: If the x axis will be plotted as the ``\\log_{10}`` of the gas surface density.
  - `y_log::Bool=true`: If the y axis will be plotted as the ``\\log_{10}`` of the SFR surface density.
  - `color::ColorType=WONG_RED,`: Color for the markers.

# Returns

  - A tuple with the elements for the legend:

      + A `MarkerElement` to be used as the marker.
      + The label.

# References

M. A. C. de los Reyes et al. (2019). *Revisiting the Integrated Star Formation Law. I. Non-starbursting Galaxies*. The Astrophysical Journal, **872(1)**, 16. [doi:10.3847/1538-4357/aafa82)](https://doi.org/10.3847/1538-4357/aafa82)

M. A. C. de los Reyes et al. (2019). *Erratum: “Revisiting the Integrated Star Formation Law. I. Non-starbursting Galaxies” (2019 ApJ, 872, 16)*. The Astrophysical Journal, **878(1)**, 74. [doi:10.3847/1538-4357/ab22af)](https://doi.org/10.3847/1538-4357/ab22af)
"""
function ppdelosReyes2019!(
    figure::Makie.Figure;
    quantity::Symbol=:molecular,
    x_unit::Unitful.Units=u"Msun * pc^-2",
    y_unit::Unitful.Units=u"Msun * yr^-1 *  kpc^-2",
    x_log::Bool=true,
    y_log::Bool=true,
    color::ColorType=WONG_RED,
)::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

    ################################################################################################
    # Load table 4 (corrected) from de los Reyes et al. (2019)
    ################################################################################################

    # Byte ranges
    ranges = (
        logSigSFRcorr = 54:58, # [log10(M⊙ * yr⁻¹ * kpc⁻²)]
        logSigHI      = 60:64, # [log10(M⊙ * pc⁻²)]
        logSigH2      = 80:84, # [log10(M⊙ * pc⁻²)]
    )

    logSigSFRcorr = Union{Float64}[]
    logSigHI      = Union{Float64}[]
    logSigH2      = Union{Float64}[]

    open(DELOSREYES2019_DATA_PATH, "r") do io
        for (i, line) in enumerate(eachline(io))
            if i < 152
                continue
            end

            # Ensure line is long enough (pad if needed)
            line = rpad(line, 84)

            push!(logSigSFRcorr, parseString(line[ranges.logSigSFRcorr]; empty=:nan))
            push!(logSigHI,      parseString(line[ranges.logSigHI]; empty=:nan))
            push!(logSigH2,      parseString(line[ranges.logSigH2]; empty=:nan))
        end
    end

    table_04 = DataFrame(; logSigSFRcorr, logSigHI, logSigH2)

    logΣH2  = table_04[!, :logSigH2]
    logΣHI  = table_04[!, :logSigHI]
    logΣsfr = table_04[!, :logSigSFRcorr]

    ΣH2  = exp10.(logΣH2) .* u"Msun * pc^-2"
    ΣHI  = exp10.(logΣHI) .* u"Msun * pc^-2"
    Σsfr = exp10.(logΣsfr) .* u"Msun * yr^-1 *  kpc^-2"

    if quantity == :molecular

        Σgas = ΣH2

    elseif quantity == :atomic

        Σgas = ΣHI

    elseif quantity == :neutral

        Σgas = ΣH2 .+ ΣHI

    else

        throw(ArgumentError("ppdelosReyes2019!: `quantity` can only be :molecular, :atomic or \
        :neutral, but I got :$(quantity)"))

    end

    # Set the correct scale and units
    if x_log
        Σg = log10.(ustrip.(x_unit, Σgas))
    else
        Σg = ustrip.(x_unit, Σgas)
    end

    if y_log
        Σsf = logΣsfr .+ ustrip(y_unit, 1.0u"Msun * yr^-1 *  kpc^-2")
    else
        Σsf = ustrip.(y_unit, Σsfr)
    end

    ################################################################################################
    # Plot the galactic data
    ################################################################################################

    sp = scatter!(
        figure.current_axis.x,
        Σg,
        Σsf;
        color=(color, 0.5),
        marker=:star4,
        markersize=10,
        label="de los Reyes et al. 2019",
    )

    translate!(Accum, sp, 0, 0, -10)

    return ([MarkerElement(; color, marker=:star4)], ["de los Reyes et al. 2019"])

end

"""
    ppMolla2015!(
        figure::Makie.Figure,
        quantity::Symbol,
        <keyword arguments>
    )::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

Draw a profile for the Milky Way using the data compiled by Mollá et al. (2015).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `quantity::Symbol`: Quantity for the y axis. See [`compareMolla2015`](@ref) for options.
  - `y_unit::Unitful.Units=Unitful.NoUnits`: Target unit for `quantity`.
  - `color::ColorType=WONG_RED`: Color of the line.
  - `linestyle::LineStyleType=:solid`: Style of the line.
  - `marker::Symbol=:utriangle`: Marker for the points.
  - `error_bars::Bool=true`: If the error bars will be plotted.

# Returns

  - A tuple with the elements for the legend:

      + A `MarkerElement` to be used as the marker.
      + The label.

# References

M. Mollá et al. (2015). *Galactic chemical evolution: stellar yields and the initial mass function*. Monthly Notices of the Royal Astronomical Society, **451(4)**, 3693–3708. [doi:10.1093/mnras/stv1102](https://doi.org/10.1093/mnras/stv1102)
"""
function ppMolla2015!(
    figure::Makie.Figure,
    quantity::Symbol;
    y_unit::Unitful.Units=Unitful.NoUnits,
    color::ColorType=WONG_RED,
    linestyle::LineStyleType=:solid,
    marker::Symbol=:utriangle,
    error_bars::Bool=true,
)::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

    ################################################################################################
    # Load the data from Mollá et al. (2015)
    ################################################################################################

    raw = CSV.read(
        MOLLA2015_DATA_PATH,
        DataFrame;
        header=[
            "R",
            "ΣHI",
            "ΣHI error",
            "ΣH2",
            "ΣH2 error",
            "logΣ*",
            "logΣ* error",
            "logΣsfr",
            "logΣsfr error",
            "C/H",
            "ΔC/H",
            "N/H",
            "ΔN/H",
            "O/H",
            "ΔO/H",
        ],
    )

    x_values = raw[!, "R"]

    ################################################################################################
    # Select the quantity for the y axis
    ################################################################################################

    if quantity == :O_stellar_abundance

        # Dimensionless
        y_data = @. (raw[!, "O/H"] - 12.0 + ABUNDANCE_SHIFT[][:O]) ± raw[!, "ΔO/H"]

    elseif quantity == :N_stellar_abundance

        # Dimensionless
        y_data = @. (raw[!, "N/H"] - 12.0 + ABUNDANCE_SHIFT[][:N]) ± raw[!, "ΔN/H"]

    elseif quantity == :C_stellar_abundance

        # Dimensionless
        y_data = @. (raw[!, "C/H"] - 12.0 + ABUNDANCE_SHIFT[][:C]) ± raw[!, "ΔC/H"]

    elseif quantity == :sfr_area_density

        # M⊙ pc^-2 Gyr^-1
        factor = log10(ustrip(y_unit, 1.0u"Msun * pc^-2 * Gyr^-1"))
        y_data = (raw[!, "logΣsfr"] .± raw[!, "logΣsfr error"]) .+ factor

    elseif quantity == :mu_mol

        # M⊙ pc^-2
        logΣH2 = log10.(raw[!, "ΣH2"] .± raw[!, "ΣH2 error"])

        # M⊙ pc^-2
        logΣs = raw[!, "logΣ*"] .± raw[!, "logΣ* error"]

        y_data = logΣH2 .- logΣs

    else

        component = Symbol(replace(string(quantity), "_area_density" => ""))

        if component == :stellar

            # M⊙ pc^-2
            factor = log10(ustrip(y_unit, 1.0u"Msun * pc^-2"))
            y_data = (raw[!, "logΣ*"] .± raw[!, "logΣ* error"]) .+ factor

        elseif component ∈ [:ode_molecular, :ode_molecular_stellar, :br_molecular, :ode_cold]

            # M⊙ pc^-2
            factor = ustrip(y_unit, 1.0u"Msun * pc^-2")
            y_data = log10.((raw[!, "ΣH2"] .± raw[!, "ΣH2 error"]) .* factor)

        elseif component ∈ [:ode_atomic, :br_atomic]

            # M⊙ pc^-2
            factor = ustrip(y_unit, 1.0u"Msun * pc^-2")
            y_data = log10.((raw[!, "ΣHI"] .± raw[!, "ΣHI error"]) .* factor)

        else

            throw(ArgumentError("ppMolla2015: `x_quantity` can only be :stellar_area_density, \
            :ode_molecular_area_density, :ode_molecular_stellar_area_density, \
            :br_molecular_area_density, :ode_cold_area_density, :ode_atomic_area_density, \
            :br_atomic_area_density, :sfr_area_density, :O_stellar_abundance, :N_stellar_abundance \
            or :C_stellar_abundance, but I got :$(quantity)"))

        end

    end

    y_values = Measurements.value.(y_data)
    y_uncertainties = Measurements.uncertainty.(y_data)

    ################################################################################################
    # Plot the galactic profiles
    ################################################################################################

    # Plot the mean values
    slp = scatterlines!(
        figure.current_axis.x,
        x_values,
        y_values;
        color,
        linestyle,
        marker,
        label="Mollá et al. (2015)",
    )

    translate!(Accum, slp, 0, 0, -9)
    if error_bars
        # Plot the error bars
        ep = errorbars!(figure.current_axis.x, x_values, y_values, y_uncertainties; color)
        translate!(Accum, ep, 0, 0, -10)
    end

    return [MarkerElement(; color, marker)], ["Mollá et al. (2015)"]

end

"""
    ppAgertz2021!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

Draw the stellar density profiles from McMillan (2011) and Leroy et al. (2008), show in Agertz et al. (2021).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `galaxies::Vector=["MW"]`: Target galaxies. The options are:

      + One of the 23 galaxies in Leroy et al. (2008), e.g. "DDO154", "HOI", "HOII", "IC2574", "NGC0628", "NGC0925", etc. For a full list see Agertz et al. (2021).
      + :all: All 23 galaxies in the dataset of Leroy et al. (2008) (this options will plot the data as an scatter plot with transparency instead of a line plot).
      + "MW": The Milky Way fits from McMillan (2011).
  - `x_unit::Unitful.Units=u"kpc"`: Unit for the x axis in `figure`.
  - `y_unit::Unitful.Units=u"Msun * kpc^-2"`: Unit for the y axis in `figure`.
  - `x_log::Bool=false`: If the x axis will be plotted as the ``\\log_{10}`` of the galactocentric radius.
  - `y_log::Bool=true`: If the y axis will be plotted as the ``\\log_{10}`` of the stellar surface density.
  - `error_band::Bool=true`: If the error band will be plotted.
  - `colors::Vector{<:ColorType}=[WONG_RED]`: Colors for stellar profiles.
  - `linestyle::LineStyleType=:solid`: Style of the line.
  - `linewidth::Int=3`: Width of the lines.

# Returns

  - A tuple with the elements for the legend:

      + A `LineElement` to be used as the marker.
      + The label.

# References

O. Agertz et al. (2021). *VINTERGATAN – I. The origins of chemically, kinematically, and structurally distinct discs in a simulated Milky Way-mass galaxy*. Monthly Notices of the Royal Astronomical Society. **503(4), 5826–5845. [doi:10.1093/mnras/stab322](https://doi.org/10.1093/mnras/stab322)

A. K. Leroy et al. (2008). *THE STAR FORMATION EFFICIENCY IN NEARBY GALAXIES: MEASURING WHERE GAS FORMS STARS EFFECTIVELY*. The Astronomical Journal **136(6)**, 2782–2845. [doi:10.1088/0004-6256/136/6/2782](https://doi.org/10.1088/0004-6256/136/6/2782)

P. J. McMillan (2011). *Mass models of the Milky Way*. Monthly Notices of the Royal Astronomical Society, **414(3)**, 2446–2457. [doi:10.1111/j.1365-2966.2011.18564.x](https://doi.org/10.1111/j.1365-2966.2011.18564.x)
"""
function ppAgertz2021!(
    figure::Makie.Figure;
    galaxies::Vector=["MW"],
    x_unit::Unitful.Units=u"kpc",
    y_unit::Unitful.Units=u"Msun * kpc^-2",
    x_log::Bool=false,
    y_log::Bool=true,
    error_band::Bool=true,
    colors::Vector{<:ColorType}=[WONG_RED],
    linestyle::LineStyleType=:solid,
    linewidth::Int=3,
)::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

    ################################################################################################
    # Load the data from McMillan (2011) and Leroy et al. (2008)
    ################################################################################################

    mcmillan2011 = load(MCMILLAN2011_DATA_PATH)["dataframe"]
    leroy2008 = load(LEROY2008_DATA_PATH)["dataframe"]

    # List of available galaxies in Leroy et al. (2008)
    leroy_galaxies = unique(leroy2008[!, "Name"])

    ################################################################################################
    # Find the target galaxies and read its values
    ################################################################################################

    legend_elements = Vector{LegendElement}(undef, length(galaxies))
    labels = Vector{String}(undef, length(galaxies))

    for (i, galaxy) in pairs(galaxies)

        if galaxy ∈ leroy_galaxies

            leroy_data = filter(:Name => isequal(galaxy), leroy2008)
            r  = leroy_data[!, "Rad"]
            Σs = leroy_data[!, "Sigma*"] .± leroy_data[!, "e_Sigma*"]

        elseif galaxy == :all

            r  = leroy2008[!, "Rad"]
            Σs = leroy2008[!, "Sigma*"] .± leroy2008[!, "e_Sigma*"]

        elseif galaxy == "MW"

            r  = mcmillan2011[!, :r]
            Σs = mcmillan2011[!, :Sigma]

        else

            throw(ArgumentError("ppAgertz2021!: $(galaxy) is not a valid argument for a galaxy"))

        end

        # Set the correct scale and units for the x axis
        if x_log
            x_data = @. log10(ustrip(x_unit, r))
        else
            x_data = @. ustrip(x_unit, r)
        end

        # Set the correct scale and units for the y axis
        if y_log
            y_data  = @. Measurements.value(log10(ustrip(y_unit, Σs)))
            y_error = @. Measurements.uncertainty(log10(ustrip(y_unit, Σs)))
        else
            y_data  = @. Measurements.value(ustrip(y_unit, Σs))
            y_error = @. Measurements.uncertainty(ustrip(y_unit, Σs))
        end

        color = ring(colors, i)

        ############################################################################################
        # Plot the stellar profiles
        ############################################################################################

        if galaxy == :all

            sp = scatter!(
                figure.current_axis.x,
                x_data,
                y_data;
                color=(color, 0.4),
                label="Agertz et al. (2021)",
            )

            # Put the post processing elements at the back of the plot
            translate!(Accum, sp, 0, 0, -9)

            legend_elements[i] = MarkerElement(; color, marker=:circle)
            labels[i] = "Agertz et al. (2021)"

        else

            if error_band
                bp = band!(
                    figure.current_axis.x,
                    x_data,
                    y_data .- y_error,
                    y_data .+ y_error;
                    color,
                )
            end

            lp = lines!(
                figure.current_axis.x,
                x_data,
                y_data;
                color,
                linestyle,
                linewidth,
                label="$(galaxy) - Agertz et al. (2021)",
            )

            # Put the post processing elements at the back of the plot
            translate!(Accum, lp, 0, 0, -9)
            if error_band
                translate!(Accum, bp, 0, 0, -10)
            end

            legend_elements[i] = LineElement(; color, linestyle, linewidth)
            labels[i] = "$(galaxy) - Agertz et al. (2021)"

        end

    end

    return legend_elements, labels

end

"""
    ppFeldmann2020!(
        figure::Makie.Figure,
        x_quantity::Symbol,
        y_quantity::Symbol;
        <keyword arguments>
    )::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

Draw the experimental data from xGASS and xCOLD GASS, compiled by Feldmann (2020), as a line or scatter plot.

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `x_quantity::Symbol`: Quantity for the x axis. The options are:

      + `:stellar`   -> Stellar mass.
      + `:molecular` -> Molecular mass.
      + `:atomic`    -> Atomic mass.
      + `:sfr`       -> Star formation rate of the last `AGE_RESOLUTION`.
  - `y_quantity::Symbol`: Quantity for the y axis. The options are:

      + `:stellar`   -> Stellar mass.
      + `:molecular` -> Molecular mass.
      + `:atomic`    -> Atomic mass.
      + `:sfr`       -> Star formation rate of the last `AGE_RESOLUTION`.
  - `scatter::Bool=false`: If the data will be presented as a line plot with error bands (default), or alternatively, a scatter plot.
  - `xlog::Bool=true`: If the x axis will be plotted as the ``\\log_{10}`` of the x quantity.
  - `ylog::Bool=true`: If the y axis will be plotted as the ``\\log_{10}`` of the y quantity.

# Returns

  - A tuple with the elements for the legend:

      + A `MarkerElement` to be used as the marker.
      + The label.

# References

R. Feldmann (2020). *The link between star formation and gas in nearby galaxies*. Communications Physics **3(226)**. [doi:10.1038/s42005-020-00493-0](https://doi.org/10.1038/s42005-020-00493-0)
"""
function ppFeldmann2020!(
    figure::Makie.Figure,
    x_quantity::Symbol,
    y_quantity::Symbol;
    scatter::Bool=false,
    xlog::Bool=true,
    ylog::Bool=true,
)::Tuple{Vector{<:LegendElement},Vector{<:AbstractString}}

    ################################################################################################
    # Load the data from McMillan (2011) and Feldmann (2020)
    ################################################################################################

    raw = CSV.read(FELDMANN2020_DATA_PATH, DataFrame, comment="#")

    ################################################################################################
    # Select the quantity for the x axis
    ################################################################################################

    if x_quantity == :stellar

        x_data = exp10.(raw[!, "lgMstar"])

    elseif x_quantity == :molecular

        x_data = raw[!, "MH2"]

    elseif x_quantity == :atomic

        x_data = raw[!, "MHI"]

    elseif x_quantity == :sfr

        x_data = raw[!, "SFR"]

    else

        throw(ArgumentError("ppFeldmann2020!: `x_quantity` can only be :stellar, \
        :molecular, :atomic or :sfr, but I got :$(x_quantity)"))

    end

    ################################################################################################
    # Select the quantity for the y axis, with its uncertainty
    ################################################################################################

    if y_quantity == :stellar

        # Compute the mean "error" for the stellar mass
        err_low  = raw[!, "lgMstar"] .- raw[!, "lgMstar_p16"]
        err_high = raw[!, "lgMstar_p84"] .- raw[!, "lgMstar"]
        err_mean = @. (err_low + err_high) / 2.0

        y_data = exp10.(raw[!, "lgMstar"] .± err_mean)

    elseif y_quantity == :molecular

        y_data = raw[!, "MH2"] .± raw[!, "e_MH2"]

    elseif y_quantity == :atomic

        y_data = raw[!, "MHI"] .± raw[!, "e_MHI"]

    elseif y_quantity == :sfr

        y_data = raw[!, "SFR"] .± raw[!, "e_SFR"]

    else

        throw(ArgumentError("ppFeldmann2020!: `y_quantity` can only be :stellar_mass, \
        :molecular_mass, :br_molecular_mass, :atomic_mass, or :observational_sfr, \
        but I got :$(y_quantity)"))

    end

    ################################################################################################
    # Delete missing data
    ################################################################################################

    missing_idxs = map(ismissing, x_data) .| map(ismissing, y_data)
    deleteat!(x_data, missing_idxs)
    deleteat!(y_data, missing_idxs)

    ################################################################################################
    # Get the scaling of each axis
    ################################################################################################

    if xlog
        x_scale = log10
    else
        x_scale = identity
    end

    if ylog
        y_scale = log10
    else
        y_scale = identity
    end

    ################################################################################################
    # Plot the galactic data as a scatter plot
    ################################################################################################

    if scatter

        y_mean_values = Measurements.value.(y_data)

        sp = scatter!(
            figure.current_axis.x,
            x_scale.(x_data),
            y_scale.(y_mean_values);
            color=WONG_RED,
            marker=:star4,
            markersize=12,
            strokewidth=0,
            label="Feldmann (2020)",
        )

        translate!(Accum, sp, 0, 0, -10)

        return [MarkerElement(; color=WONG_RED, marker=:star4)], ["Feldmann (2020)"]

    end

    ################################################################################################
    # Plot the galactic data as a line plot
    ################################################################################################

    # Scale the raw data
    scaled_xs = x_scale.(x_data)
    scaled_ys = y_scale.(y_data)

    # Set up the grid
    x_min, x_max = extrema(scaled_xs)
    grid         = LinearGrid(x_min, x_max, 50)
    bin_width    = (x_max - x_min) / grid.n_bins

    histogram = [Int[] for _ in 1:grid.n_bins]

    # Compute the indices that fall within each bin,
    # ignoring missings and values outside the grid range
    for (x_idx, x_value) in pairs(scaled_xs)

        if x_value < x_min || x_max < x_value
            continue
        elseif x_value == x_min
            hist_idx = 1
        elseif x_value == x_max
            hist_idx = grid.n_bins
        else
            hist_idx = ceil(Int, (x_value - x_min) / bin_width)
        end

        push!(histogram[hist_idx], x_idx)

    end

    ################################################################################################
    # Values for the y axis
    ################################################################################################

    y_axis = Vector{Union{Measurement{Float64},Missing}}(undef, grid.n_bins)

    for (i, hist_idxs) in pairs(histogram)

        # For each bin select the corresponding y measurements
        binned_y_measurements = scaled_ys[hist_idxs]

        if isempty(binned_y_measurements)

            y_axis[i] = missing

        else

            # Compute the weighted mean of all the y measurements in this bin
            weighted_mean = weightedmean(binned_y_measurements)

            # Compute the mean
            y_mean = Measurements.value(weighted_mean)

            # Compute the uncertainty
            spread = std(Measurements.value.(binned_y_measurements); corrected=false)
            stderr = Measurements.uncertainty(weighted_mean)
            y_err  = sqrt(spread^2 + stderr^2)

            y_axis[i] = y_mean ± y_err

        end

    end

    # Find the empty bins
    missing_idxs = map(ismissing, y_axis)

    # Delete the empty bins
    deleteat!(y_axis, missing_idxs)

    ################################################################################################
    # Values for the x axis
    ################################################################################################

    x_axis = copy(grid.x_axis)

    # Delete the empty bins
    deleteat!(x_axis, missing_idxs)

    ################################################################################################
    # Line and band plots
    ################################################################################################

    y_axis_value       = Measurements.value.(y_axis)
    y_axis_uncertainty = Measurements.uncertainty.(y_axis)

    # Plot the central line
    lp = lines!(
        figure.current_axis.x,
        x_axis,
        y_axis_value;
        color=(WONG_RED, 0.6),
    )

    # Construct the 1σ band
    yupper_1σ = y_axis_value .+ y_axis_uncertainty
    ylower_1σ = y_axis_value .- y_axis_uncertainty

    # Plot the 1σ band
    bp1 = band!(
        figure.current_axis.x,
        x_axis,
        ylower_1σ,
        yupper_1σ;
        color=WONG_RED,
        label=L"\mathrm{Feldmann \,\, (2020)} \,\, 1\sigma",
    )

    # Construct the 2σ upper band
    yupper_2σ = y_axis_value .+ 2 * y_axis_uncertainty

    # Plot the 2σ upper band
    bp2u = band!(
        figure.current_axis.x,
        x_axis,
        yupper_1σ,
        yupper_2σ;
        color=WONG_ORANGE,
        label=L"\mathrm{Feldmann \,\, (2020)} \,\, 2\sigma",
    )

    # Construct the 2σ lower band
    ylower_2σ = y_axis_value .- 2 * y_axis_uncertainty

    # Plot the 2σ lower band
    bp2l = band!(figure.current_axis.x, x_axis, ylower_2σ, ylower_1σ; color=WONG_ORANGE)

    # Put the post processing elements at the back of the plot
    translate!(Accum, lp, 0, 0, -9)
    translate!(Accum, bp1, 0, 0, -10)
    translate!(Accum, bp2u, 0, 0, -10)
    translate!(Accum, bp2l, 0, 0, -10)

    return (
        [PolyElement(; color=(WONG_RED, 0.5)), PolyElement(; color=(WONG_ORANGE, 0.5))],
        [
            L"\mathrm{Feldmann \,\, (2020)} \,\, 1\sigma",
            L"\mathrm{Feldmann \,\, (2020)} \,\, 2\sigma",
        ],
    )

end

"""
    ppLee2016!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Tuple{Vector{Vector{<:LegendElement}},Vector{<:AbstractString}}

Draw the measurements of the star formation efficiency per free-fall time, from Lee et al. (2016).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `eff_axis::Symbol=:x`: Axis in the original plot with the ϵff:

      + `:x` -> x axis.
      + `:y` -> y axis.
  - `log::Bool=true`: If the quantity in the `eff_axis` axis is  ``\\log_{10} \\, \\epsilon_\\text{ff}``.

# Returns

  - A tuple with the elements for the legend:

      + A `MarkerElement` to be used as the marker.
      + The label.

# References

E. J. Lee et al. (2016). *OBSERVATIONAL EVIDENCE OF DYNAMIC STAR FORMATION RATE IN MILKY WAY GIANT MOLECULAR CLOUDS*. The Astrophysical Journal, **833(2)**, 229. [doi:10.3847/1538-4357/833/2/229](https://doi.org/10.3847/1538-4357/833/2/229)
"""
function ppLee2016!(
    figure::Makie.Figure;
    eff_axis::Symbol=:x,
    log::Bool=true,
)::Tuple{Vector{Vector{<:LegendElement}},Vector{<:AbstractString}}

    if log
        lee_2016 = log10(LEE2016_ϵff)
    else
        lee_2016 = LEE2016_ϵff
    end

    # Median of ϵff
    p50 = Measurements.value(lee_2016)

    # Plot function for the median value
    if eff_axis == :x
        line_func = vlines!
        band_func = vspan!
    elseif eff_axis == :y
        line_func = hlines!
        band_func = band!
    else
        throw(ArgumentError("ppLee2016Evans2014!: `eff_axis` can only be :x or :y, \
        but I got :$(eff_axis)"))
    end

    lp = line_func(
        figure.current_axis.x,
        p50;
        color=WONG_BLUE,
        linewidth=2,
        label="Lee et al. (2016)",
    )

    # Standar deviation of ϵff
    σ = Measurements.uncertainty(lee_2016)

    bp = band_func(figure.current_axis.x, [p50 - σ], [p50 + σ], color=[(WONG_BLUE,0.3)])

    translate!(Accum, lp, 0, 0, -9)
    translate!(Accum, bp, 0, 0, -10)

    return (
        [
            [
                PolyElement(; color=(WONG_BLUE, 0.3)),
                LineElement(; color=WONG_BLUE),
            ],
        ],
        ["Lee et al. (2016)"],
    )

end

"""
    ppGiannetti2017!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

Draw a line plot with the fiducial fit for the molecular gas-to-dust ratio (``\\gamma``) profile from Giannetti et al. (2017) (Section 3, Equation 2).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `x_unit::Unitful.Units=u"kpc"`: Unit for the galactocentric distance used in `figure`.
  - `y_log::Bool=true`: If the y axis is ``\\log_{10}(\\gamma)`` (`y_log` = true) or just ``\\gamma`` (`y_log` = false).
  - `color::ColorType=WONG_RED`: Color for the line.
  - `linestyles::Vector{<:LineStyleType}=[:solid, :dash]`: Styles for the lines. The first style will indicate the range for which there are experimental data, and the second one will be for the extrapolation.
  - `linewidth::Int=5`: Line width.

# Returns

  - A tuple with the elements for the legend:

      + A `LineElement` to be used as the marker.
      + The label.

# References

A. Giannetti et al. (2017). *Galactocentric variation of the gas-to-dust ratio and its relation with metallicity*. Astronomy and Astrophysics, **606**, L12. [doi:10.1051/0004-6361/201731728](https://doi.org/10.1051/0004-6361/201731728)
"""
function ppGiannetti2017!(
    figure::Makie.Figure;
    x_unit::Unitful.Units=u"kpc",
    y_log::Bool=true,
    color::ColorType=WONG_RED,
    linestyles::Vector{<:LineStyleType}=[:solid, :dash],
    linewidth::Int=5,
)::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

    # Read the data points in the plot
    points = pointData(figure)

    if isempty(points)
        LOGGING[] && @warn("ppGiannetti2017!: There are no points in the figure")
        return nothing
    end

    # Get the extrema of the x coordinates
    x_limits = [extrema(Float64[point[1] for point in points])...]

    ################################################################################################
    # Range of RGC in Giannetti et al. (2017)
    ################################################################################################

    # Set the correct unit for the range of experimental values
    giannetti_range = ustrip.(x_unit, RGC_RANGE_GIANNETTI2017)

    # Set the main x range to be plotted
    x_ranges = [giannetti_range]

    # If there is extrapolation add new ranges
    if x_limits[2] > giannetti_range[2]
        push!(x_ranges, [giannetti_range[2], x_limits[2]])
    end
    if x_limits[1] < giannetti_range[1]
        push!(x_ranges, [x_limits[1], giannetti_range[1]])
    end

    ################################################################################################
    # Plot the fit from Giannetti et al. (2017)
    ################################################################################################

    for (x_zone, linestyle) in zip(x_ranges, [linestyles..., linestyles[2]])

        # Compute the values for the x axis
        x_axis = collect(range(x_zone[1], x_zone[2], 5))

        slope = ustrip(x_unit^-1, A_GIANNETTI2017_EQ2)

        # Compute the values for the y axis
        y_points = slope .* x_axis .+ N_GIANNETTI2017_EQ2

        if y_log
            y_axis = y_points
            y_low  = y_axis .- SCATTER_GIANNETTI2017_EQ2
            y_high = y_axis .+ SCATTER_GIANNETTI2017_EQ2
        else
            y_axis = exp10.(y_points)
            y_low  = exp10.(y_axis .- SCATTER_GIANNETTI2017_EQ2)
            y_high = exp10.(y_axis .+ SCATTER_GIANNETTI2017_EQ2)
        end

        bp = band!(
            figure.current_axis.x,
            x_axis,
            y_low,
            y_high;
            color,
        )

        lp = lines!(figure.current_axis.x, x_axis, y_axis; color, linestyle, linewidth)

        # Put the post processing elements at the back of the plot
        translate!(Accum, lp, 0, 0, -9)
        translate!(Accum, bp, 0, 0, -10)

    end

    return [LineElement(; color, linestyle=linestyles[1], linewidth)], ["Giannetti et al. (2017)"]

end

"""
    ppCasey2026!(
        figure::Makie.Figure,
        redshift::Vector{Float64},
        stellar_mass::Vector{Float64};
        <keyword arguments>
    )::Nothing

Draw a line plot and a scatter plot with the gas-to-stellar (DTS) ratio evolution from Casey et al. (2026).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `redshift::Vector{Float64}`: List of redshifts.
  - `stellar_mass::Vector{Float64}`: List of stellar masses at each of the redshifts.
  - `color::ColorType=WONG_RED`: Color for the line.
  - `linestyle::LineStyleType=:solid`: Style for the line.

# References

C. M. Casey et al. (2026). *Dust in the Average Galaxy: Attenuation, Emission, and Opacity from 0<z<7*. The Open Journal of Astrophysics, **9**. [doi:10.33232/001c.167549](https://doi.org/10.33232/001c.167549)
"""
function ppCasey2026!(
    figure::Makie.Figure,
    redshift::Vector{Float64},
    stellar_mass::Vector{Float64};
    color::ColorType=WONG_RED,
    linestyle::LineStyleType=:solid,
)::Nothing

    (
        length(redshift) == length(stellar_mass) ||
        throw(ArgumentError("ppCasey2026!: `redshift` and `stellar_mass` must have the same length"))
    )

    # Plot axis
    ax = figure.current_axis.x

    ############################################
	# Fit for the DTS, from Casey et al. (2026)
	############################################

    idxs = findall(!iszero, stellar_mass)

	M = log10.(stellar_mass[idxs])
    z = redshift[idxs]

	A  = -3.237 ± 0.036
	η0 = −0.296 ± 0.023
	η1 = 1.364 ± 0.066

    # Compute the DTS values for the given redshifts and stellar masses
    dts = @. A + η0 * (M - 10.0) + η1 * log10(1 + z)

    # Consider 2σ for the uncertainty
	err_vals  = Measurements.uncertainty.(dts) .* 2.0
    mean_vals = Measurements.value.(dts)

	high_vals = mean_vals .+ err_vals
	low_vals  = mean_vals .- err_vals

	bp = band!(ax, z, low_vals, high_vals; color, alpha=0.3)
	lp = lines!(ax, z, mean_vals; color, linestyle, alpha=0.6)

	#########################################################
	# Mean of all the measurements, from Casey et al. (2026)
	#########################################################

	df_mean = CSV.read(joinpath(CASEY2026_DATA_PATH, "mean_vals_fig_13.csv"), DataFrame)
	df_low  = CSV.read(joinpath(CASEY2026_DATA_PATH, "low_vals_fig_13.csv"), DataFrame)
	df_high = CSV.read(joinpath(CASEY2026_DATA_PATH, "high_vals_fig_13.csv"), DataFrame)

	sort!(df_high, [:x])
    sort!(df_low, [:x])

	mean_z   = df_mean[!, 1]
	mean_dtg = df_mean[!, 2]

	low_dtg  = df_low[!, 2]
	high_dtg = df_high[!, 2]

	ep = errorbars!(ax, mean_z, mean_dtg, mean_dtg .- low_dtg, high_dtg .- mean_dtg; color)
	sp = scatter!(ax, mean_z, mean_dtg; color, label="Casey et al. (2026)")

    # Put the post processing elements at the back of the plot
    translate!(Accum, lp, 0, 0, -10)
    translate!(Accum, bp, 0, 0, -10)
    translate!(Accum, ep, 0, 0, -9)
    translate!(Accum, sp, 0, 0, -9)

    return nothing

end

"""
    ppSun2022Band!(
        figure::Makie.Figure,
        quantity::Symbol;
        <keyword arguments>
    )::Tuple{Vector{Vector{<:LegendElement}},Vector{<:AbstractString}}

Draw the median and the ``1\\sigma`` band of a quantity, from the 80 galaxies in Sun et al. (2022), with a single legend entry for both.

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `quantity::Symbol`: Target quantity. The options are:

      + `:HI`         -> ``\\log_{10} \\, \\Sigma_\\mathrm{HI} \\, / \\, \\mathrm{M_\\odot \\, pc^{-2}}`` profile.
      + `:H2`         -> ``\\log_{10} \\, \\Sigma_\\mathrm{H2} \\, / \\, \\mathrm{M_\\odot \\, pc^{-2}}`` profile.
      + `:St`         -> ``\\log_{10} \\, \\Sigma_\\star \\, / \\, \\mathrm{M_\\odot \\, pc^{-2}}`` profile.
      + `:SFR`        -> ``\\log_{10} \\, \\Sigma_\\mathrm{SFR} \\, / \\, \\mathrm{M_\\odot \\, yr^{-1} \\, kpc^{-2}}`` profile.
      + `:Rmol`       -> ``\\log_{10} \\, \\Sigma_\\mathrm{H2} \\, / \\, \\Sigma_\\mathrm{HI}`` profile.
      + `:tdep`       -> ``\\log_{10} \\, \\tau_\\mathrm{dep} \\, / \\, \\mathrm{Gyr}`` profile.
      + `:Rmol_vs_St` -> ``\\log_{10} \\, \\Sigma_\\mathrm{H2} \\, / \\, \\Sigma_\\mathrm{HI}`` as a function of ``\\log_{10} \\, \\Sigma_\\star \\, / \\, \\mathrm{M_\\odot \\, pc^{-2}}``, in bins of 0.1 dex.

    The profiles are a function of ``R \\, / \\, R_{25}``.
  - `color::ColorType=:black`: Color of the median line.
  - `linestyle::LineStyleType=:dash`: Style of the median line.
  - `linewidth::Int=3`: Width of the median line.
  - `band_color::ColorType=:gray50`: Color of the ``1\\sigma`` band.
  - `alpha::Float64=0.3`: Level of transparency of the ``1\\sigma`` band. 1.0 is completely opaque and 0.0 is completely transparent.
  - `label::AbstractString="Sun et al. (2022)"`: Label for the legend.

# Returns

  - A tuple with the elements for the legend:

      + A `PolyElement` and a `LineElement`, to be used together as the marker.
      + The label.

# References

J. Sun et al. (2022). *Molecular Cloud Populations in the Context of Their Host Galaxy Environments: A Multiwavelength Perspective*. The Astronomical Journal, **164(2)**, 43. [doi:10.3847/1538-3881/ac74bd](https://doi.org/10.3847/1538-3881/ac74bd)
"""
function ppSun2022Band!(
    figure::Makie.Figure,
    quantity::Symbol;
    color::ColorType=:black,
    linestyle::LineStyleType=:dash,
    linewidth::Int=3,
    band_color::ColorType=:gray50,
    alpha::Float64=0.3,
    label::AbstractString="Sun et al. (2022)",
)::Tuple{Vector{Vector{<:LegendElement}},Vector{<:AbstractString}}

    if quantity == :Rmol_vs_St

        stats = load(SUN2022_DATA_PATH, "Rmol_vs_St")
        x     = stats[!, :log_St]

    else

        stats_profiles, x = load(SUN2022_DATA_PATH, "stats_profiles", "R25")

        (
            haskey(stats_profiles, quantity) ||
            throw(ArgumentError("ppSun2022Band!: `quantity` can only be :Rmol_vs_St or one of \
            $(keys(stats_profiles)), but I got :$(quantity)"))
        )

        stats = stats_profiles[quantity]

    end

    bp = band!(
        figure.current_axis.x,
        x,
        stats[!, :low1],
        stats[!, :up1];
        color=(band_color, alpha),
    )

    lp = lines!(figure.current_axis.x, x, stats[!, :median]; color, linestyle, linewidth)

    # Put the post processing elements at the back of the plot
    translate!(Accum, lp, 0, 0, -9)
    translate!(Accum, bp, 0, 0, -10)

    return (
        [
            [
                PolyElement(; color=(band_color, alpha), strokewidth=0),
                LineElement(; color, linestyle, linewidth),
            ],
        ],
        [label],
    )

end

@doc raw"""
    ppSun2023FeedbackYield!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Tuple{Vector{Vector{<:LegendElement}},Vector{<:AbstractString}}

Draw the median and the 16th–84th percentiles of the feedback yield, ``\Upsilon_\mathrm{fb} = P_\mathrm{DE} / \Sigma_\mathrm{SFR}``, from Sun et al. (2023) (see [`FEEDBACK_YIELD_SUN2023`](@ref)), as a horizontal line and band across the whole plot.

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `y_unit::Unitful.Units=u"km * s^-1"`: Unit for the feedback yield used in `figure`.
  - `y_log::Bool=true`: If the y axis is ``\log_{10}(\Upsilon_\mathrm{fb})`` (`y_log` = true) or just ``\Upsilon_\mathrm{fb}`` (`y_log` = false).
  - `color::ColorType=:black`: Color of the median line.
  - `linestyle::LineStyleType=:dash`: Style of the median line.
  - `linewidth::Int=3`: Width of the median line.
  - `band_color::ColorType=:gray50`: Color of the band.
  - `alpha::Float64=0.3`: Level of transparency of the band. 1.0 is completely opaque and 0.0 is completely transparent.
  - `label::AbstractString="Sun et al. (2023)"`: Label for the legend.

# Returns

  - A tuple with the elements for the legend:

      + A `PolyElement` and a `LineElement`, to be used together as the marker.
      + The label.

# References

J. Sun et al. (2023). *Star Formation Laws and Efficiencies across 80 Nearby Galaxies*. The Astrophysical Journal Letters, **945(2)**, L19. [doi:10.3847/2041-8213/acbd9c](https://doi.org/10.3847/2041-8213/acbd9c)
"""
function ppSun2023FeedbackYield!(
    figure::Makie.Figure;
    y_unit::Unitful.Units=u"km * s^-1",
    y_log::Bool=true,
    color::ColorType=:black,
    linestyle::LineStyleType=:dash,
    linewidth::Int=3,
    band_color::ColorType=:gray50,
    alpha::Float64=0.3,
    label::AbstractString="Sun et al. (2023)",
)::Tuple{Vector{Vector{<:LegendElement}},Vector{<:AbstractString}}

    # Set the correct scale and units
    if y_log
        median, low1, up1 = (log10(ustrip(y_unit, v)) for v in FEEDBACK_YIELD_SUN2023)
    else
        median, low1, up1 = (ustrip(y_unit, v) for v in FEEDBACK_YIELD_SUN2023)
    end

    bp = hspan!(figure.current_axis.x, low1, up1; color=(band_color, alpha))
    lp = hlines!(figure.current_axis.x, median; color, linestyle, linewidth)

    # Put the post processing elements at the back of the plot
    translate!(Accum, lp, 0, 0, -9)
    translate!(Accum, bp, 0, 0, -10)

    return (
        [
            [
                PolyElement(; color=(band_color, alpha), strokewidth=0),
                LineElement(; color, linestyle, linewidth),
            ],
        ],
        [label],
    )

end

@doc raw"""
    ppLeroy2008Transition!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Tuple{Vector{Vector{<:LegendElement}},Vector{<:AbstractString}}

Draw the HI-to-H2 transition in a plot of ``R_\mathrm{mol} = \Sigma_\mathrm{H2} / \Sigma_\mathrm{HI}`` vs. ``\Sigma_\star``: a horizontal line at ``R_\mathrm{mol} = 1``, and a vertical band with the mean ``\pm 1\sigma`` of the stellar surface density at the transition in nearby spirals, from Leroy et al. (2008) (see [`ST_TRANSITION_LEROY2008`](@ref)).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `x_unit::Unitful.Units=u"Msun * pc^-2"`: Unit for the stellar surface density used in `figure`.
  - `x_log::Bool=true`: If the x axis is ``\log_{10}(\Sigma_\star)`` (`x_log` = true) or just ``\Sigma_\star`` (`x_log` = false).
  - `y_log::Bool=true`: If the y axis is ``\log_{10}(R_\mathrm{mol})`` (`y_log` = true) or just ``R_\mathrm{mol}`` (`y_log` = false).
  - `color::ColorType=:mediumpurple`: Color of the line and the band.
  - `linestyle::LineStyleType=:dot`: Style of the line.
  - `linewidth::Int=3`: Width of the line.
  - `alpha::Float64=0.45`: Level of transparency of the band. 1.0 is completely opaque and 0.0 is completely transparent.
  - `label::AbstractString="Leroy et al. (2008)"`: Label for the legend.

# Returns

  - A tuple with the elements for the legend:

      + A `PolyElement` and a `LineElement`, to be used together as the marker.
      + The label.

# References

A. K. Leroy et al. (2008). *THE STAR FORMATION EFFICIENCY IN NEARBY GALAXIES: MEASURING WHERE GAS FORMS STARS EFFECTIVELY*. The Astronomical Journal, **136(6)**, 2782. [doi:10.1088/0004-6256/136/6/2782](https://doi.org/10.1088/0004-6256/136/6/2782)
"""
function ppLeroy2008Transition!(
    figure::Makie.Figure;
    x_unit::Unitful.Units=u"Msun * pc^-2",
    x_log::Bool=true,
    y_log::Bool=true,
    color::ColorType=:mediumpurple,
    linestyle::LineStyleType=:dot,
    linewidth::Int=3,
    alpha::Float64=0.45,
    label::AbstractString="Leroy et al. (2008)",
)::Tuple{Vector{Vector{<:LegendElement}},Vector{<:AbstractString}}

    Σ_tr = ustrip(x_unit, ST_TRANSITION_LEROY2008)
    μ    = Measurements.value(Σ_tr)
    σ    = Measurements.uncertainty(Σ_tr)

    # Set the correct scale for the band of Σ⋆ and the line of R_mol = 1
    x_band = x_log ? log10.((μ - σ, μ + σ)) : (μ - σ, μ + σ)
    y_line = y_log ? 0.0 : 1.0

    bp = vspan!(figure.current_axis.x, x_band...; color=(color, alpha))
    lp = hlines!(figure.current_axis.x, y_line; color, linestyle, linewidth)

    # Put the post processing elements at the back of the plot
    translate!(Accum, lp, 0, 0, -9)
    translate!(Accum, bp, 0, 0, -10)

    return (
        [
            [
                PolyElement(; color=(color, alpha), strokewidth=0),
                LineElement(; color, linestyle, linewidth),
            ],
        ],
        [label],
    )

end

"""
    ppMunozMateos2009Band!(
        figure::Makie.Figure,
        quantity::Symbol;
        <keyword arguments>
    )::Tuple{Vector{Vector{<:LegendElement}},Vector{<:AbstractString}}

Draw the median and the ``1\\sigma`` band of a profile, from the 56 galaxies in Muñoz-Mateos et al. (2009), with a single legend entry for both.

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `quantity::Symbol`: Target quantity. The options are:

      + `:Mdust` -> ``\\log_{10} \\, \\Sigma_\\mathrm{dust}`` profile.
      + `:Dtot`  -> ``\\log_{10}`` of the dust-to-gas ratio profile. Where the gas is defined as ``M_\\text{gas} = 1.36 \\, (M_\\text{HI} + M_\\text{H2})``.

    The profiles are a function of ``R \\, / \\, R_{25}``.
  - `color::ColorType=:black`: Color of the median line.
  - `linestyle::LineStyleType=:dash`: Style of the median line.
  - `linewidth::Int=3`: Width of the median line.
  - `band_color::ColorType=:gray50`: Color of the ``1\\sigma`` band.
  - `alpha::Float64=0.3`: Level of transparency of the ``1\\sigma`` band. 1.0 is completely opaque and 0.0 is completely transparent.
  - `label::AbstractString="Muñoz-Mateos et al. (2009)"`: Label for the legend.

# Returns

  - A tuple with the elements for the legend:

      + A `PolyElement` and a `LineElement`, to be used together as the marker.
      + The label.

# References

J. Muñoz-Mateos et al. (2009). *RADIAL DISTRIBUTION OF STARS, GAS, AND DUST IN SINGS GALAXIES. II. DERIVED DUST PROPERTIES*. The Astrophysical Journal, **701(2)**, 1965. [doi:10.1088/0004-637X/701/2/1965](https://doi.org/10.1088/0004-637X/701/2/1965)
"""
function ppMunozMateos2009Band!(
    figure::Makie.Figure,
    quantity::Symbol;
    color::ColorType=:black,
    linestyle::LineStyleType=:dash,
    linewidth::Int=3,
    band_color::ColorType=:gray50,
    alpha::Float64=0.3,
    label::AbstractString="Muñoz-Mateos et al. (2009)",
)::Tuple{Vector{Vector{<:LegendElement}},Vector{<:AbstractString}}

    stats_profiles, R25 = load(MUNOZMATEOS2009_DATA_PATH, "stats_profiles", "R25")

    if quantity == :Mdust
        stats = stats_profiles[:logMdust]
    elseif quantity == :Dtot
        stats = stats_profiles[:logDtot]
    else
        throw(ArgumentError("ppMunozMateos2009Band!: `quantity` can only be :Mdust or :Dtot, \
        but I got :$(quantity)"))
    end

    bp = band!(figure.current_axis.x, R25, stats[!, :low1], stats[!, :up1]; color=(band_color, alpha))
    lp = lines!(figure.current_axis.x, R25, stats[!, :median]; color, linestyle, linewidth)

    # Put the post processing elements at the back of the plot
    translate!(Accum, lp, 0, 0, -9)
    translate!(Accum, bp, 0, 0, -10)

    return (
        [
            [
                PolyElement(; color=(band_color, alpha), strokewidth=0),
                LineElement(; color, linestyle, linewidth),
            ],
        ],
        [label],
    )

end

@doc raw"""
    ppMunozMateos2009Scaling!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Tuple{Vector{Vector{<:LegendElement}},Vector{<:AbstractString}}

Draw the scaling of the dust-to-gas ratio with the oxygen abundance for a constant dust-to-metals ratio, normalised to the Milky Way, from Muñoz-Mateos et al. (2009) (Section 4.3.6, Equation 6), with a band of a factor of ∼2 around it, within which the SINGS galaxies lie.

The x axis must be the total (gas + dust) ``12 + \log_{10}(\mathrm{O/H})``, on the same scale as the solar abundances of Asplund et al. (2009), as for the simulated abundances. See [`DG_MW_MUNOZMATEOS2009_EQ6`](@ref) and [`SCATTER_MUNOZMATEOS2009_EQ6`](@ref).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `x_range::Tuple{<:Real,<:Real}=(8.0, 9.6)`: Range of ``12 + \log_{10}(\mathrm{O/H})`` for the line and the band.
  - `y_log::Bool=true`: If the y axis is the ``\log_{10}`` of the dust-to-gas ratio (`y_log` = true) or just the dust-to-gas ratio (`y_log` = false).
  - `color::ColorType=:black`: Color of the line.
  - `linestyle::LineStyleType=:dot`: Style of the line.
  - `linewidth::Int=3`: Width of the line.
  - `band_color::ColorType=:gray50`: Color of the band.
  - `alpha::Float64=0.3`: Level of transparency of the band. 1.0 is completely opaque and 0.0 is completely transparent.
  - `label::AbstractString="Muñoz-Mateos et al. (2009)"`: Label for the legend.

# Returns

  - A tuple with the elements for the legend:

      + A `PolyElement` and a `LineElement`, to be used together as the marker.
      + The label.

# References

M. Asplund et al. (2009). *The Chemical Composition of the Sun*. Annual Review of Astronomy and Astrophysics, **47**, 481. [doi:10.1146/annurev.astro.46.060407.145222](https://doi.org/10.1146/annurev.astro.46.060407.145222)

J. Muñoz-Mateos et al. (2009). *RADIAL DISTRIBUTION OF STARS, GAS, AND DUST IN SINGS GALAXIES. II. DERIVED DUST PROPERTIES*. The Astrophysical Journal, **701(2)**, 1965. [doi:10.1088/0004-637X/701/2/1965](https://doi.org/10.1088/0004-637X/701/2/1965)
"""
function ppMunozMateos2009Scaling!(
    figure::Makie.Figure;
    x_range::Tuple{<:Real,<:Real}=(8.0, 9.6),
    y_log::Bool=true,
    color::ColorType=:black,
    linestyle::LineStyleType=:dot,
    linewidth::Int=3,
    band_color::ColorType=:gray50,
    alpha::Float64=0.3,
    label::AbstractString="Muñoz-Mateos et al. (2009)",
)::Tuple{Vector{Vector{<:LegendElement}},Vector{<:AbstractString}}

    x_axis = range(x_range..., 101)

    # log10 of the dust-to-gas ratio, anchored at the total (gas + dust) oxygen
    # abundance of the Milky Way, and the factor of 2 around it
    y_axis = log10(DG_MW_MUNOZMATEOS2009_EQ6) .+ (x_axis .- OH_MW_MUNOZMATEOS2009_EQ6)
    y_low  = y_axis .- SCATTER_MUNOZMATEOS2009_EQ6
    y_high = y_axis .+ SCATTER_MUNOZMATEOS2009_EQ6

    # Set the correct scale
    if !y_log
        y_axis = exp10.(y_axis)
        y_low  = exp10.(y_low)
        y_high = exp10.(y_high)
    end

    bp = band!(figure.current_axis.x, x_axis, y_low, y_high; color=band_color, alpha)
    lp = lines!(figure.current_axis.x, x_axis, y_axis; color, linestyle, linewidth)

    # Put the post processing elements at the back of the plot
    translate!(Accum, lp, 0, 0, -9)
    translate!(Accum, bp, 0, 0, -10)

    return (
        [
            [
                PolyElement(; color=(band_color, alpha), strokewidth=0),
                LineElement(; color, linestyle, linewidth),
            ],
        ],
        [label],
    )

end

"""
    ppEibensteiner2024!(
        figure::Makie.Figure;
        <keyword arguments>
    )::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

Draw a line plot with the fiducial fit for the molecular-to-atomic ratio (``R_\\mathrm{mol}``) profile from Eibensteiner et al. (2024) (Section 5.2, Equation 16).

# Arguments

  - `figure::Makie.Figure`: Makie figure.
  - `y_log::Bool=true`: If the y axis is ``\\log_{10}(R_\\mathrm{mol})`` (`y_log` = true) or just ``R_\\mathrm{mol}`` (`y_log` = false).
  - `color::ColorType=WONG_RED`: Color for the line.
  - `linestyles::Vector{<:LineStyleType}=[:solid, :dash]`: Styles for the lines. The first style will indicate the range for which there are experimental data, and the second one will be for the extrapolation.
  - `linewidth::Int=5`: Line width.

# Returns

  - A tuple with the elements for the legend:

      + A `LineElement` to be used as the marker.
      + The label.

# References

C. Eibensteiner et al. (2024). *PHANGS-MeerKAT and MHONGOOSE HI observations of nearby spiral galaxies: Physical drivers of the molecular gas fraction, Rmol*. Astronomy and Astrophysics, *691**, A163. [doi:10.1051/0004-6361/202449944](https://doi.org/10.1051/0004-6361/202449944)
"""
function ppEibensteiner2024!(
    figure::Makie.Figure;
    y_log::Bool=true,
    color::ColorType=WONG_RED,
    linestyles::Vector{<:LineStyleType}=[:solid, :dash],
    linewidth::Int=5,
)::Union{Tuple{Vector{<:LegendElement},Vector{<:AbstractString}},Nothing}

    # Read the data points in the plot
    points = pointData(figure)

    if isempty(points)
        LOGGING[] && @warn("ppEibensteiner2024!: There are no points in the figure")
        return nothing
    end

    # Get the extrema of the x coordinates
    x_limits = [extrema(Float64[point[1] for point in points])...]

    ################################################################################################
    # Range of RGC in Eibensteiner et al. (2024)
    ################################################################################################

    # Set the main x range to be plotted
    x_ranges = [R25_RANGE_EIBENSTEINER2024]

    # If there is extrapolation add new ranges
    if x_limits[2] > R25_RANGE_EIBENSTEINER2024[2]
        push!(x_ranges, [R25_RANGE_EIBENSTEINER2024[2], x_limits[2]])
    end
    if x_limits[1] < R25_RANGE_EIBENSTEINER2024[1]
        push!(x_ranges, [x_limits[1], R25_RANGE_EIBENSTEINER2024[1]])
    end

    ################################################################################################
    # Plot the fit from Giannetti et al. (2017)
    ################################################################################################

    for (x_zone, linestyle) in zip(x_ranges, [linestyles..., linestyles[2]])

        # Compute the values for the x axis
        x_axis = collect(range(x_zone[1], x_zone[2], 5))

        # Compute the values for the y axis
        y_points = A_EIBENSTEINER2024 .* x_axis .+ N_EIBENSTEINER2024

        if y_log
            y_axis = y_points
            y_low  = y_axis .- SCATTER_EIBENSTEINER2024
            y_high = y_axis .+ SCATTER_EIBENSTEINER2024
        else
            y_axis = exp10.(y_points)
            y_low  = exp10.(y_axis .- SCATTER_EIBENSTEINER2024)
            y_high = exp10.(y_axis .+ SCATTER_EIBENSTEINER2024)
        end

        bp = band!(
            figure.current_axis.x,
            x_axis,
            y_low,
            y_high;
            color,
        )

        lp = lines!(figure.current_axis.x, x_axis, y_axis; color, linestyle, linewidth)

        # Put the post processing elements at the back of the plot
        translate!(Accum, lp, 0, 0, -9)
        translate!(Accum, bp, 0, 0, -10)

    end

    return [
        LineElement(; color, linestyle=linestyles[1], linewidth)],
        ["Eibensteiner et al. (2024)",
    ]

end
