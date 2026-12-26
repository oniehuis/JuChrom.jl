import JuChrom: massspectrum, massspectrum!
using Unitful

@recipe(MassSpectrum, mzvalues, intensities) do scene
    Theme(
        mz_label_font = Makie.defaultfont(),
        mz_label_fontsize = 10,
        mz_label_offset = (0, 5),
        mz_label_padding = 1,
        mz_label_top_padding_factor = 1.5,
        mz_label_color = :black,
        linecolor = :blue,
        mirror_linecolor = :red,
        linewidth = 1.0,
        intensity_threshold = 0.0,
        autoylimits = true,
        show_mz_labels = true
    )
end

argument_names(::Type{<:MassSpectrum}) = (:mzvalues, :intensities)

function massspectrum(
    mzvalues::AbstractVector{<:Unitful.AbstractQuantity},
    intensities::AbstractVector{<:Unitful.AbstractQuantity};
    figure::NamedTuple=NamedTuple(),
    axis::NamedTuple=NamedTuple(),
    kwargs...
)
    massspectrum_unitful_vectors(mzvalues, intensities, figure, axis; kwargs...)
end

function massspectrum(
    mzvalues::AbstractVector{<:Unitful.AbstractQuantity},
    intensities::AbstractVector;
    figure::NamedTuple=NamedTuple(),
    axis::NamedTuple=NamedTuple(),
    kwargs...
)
    massspectrum_unitful_vectors(mzvalues, intensities, figure, axis; kwargs...)
end

function massspectrum(
    mzvalues::AbstractVector,
    intensities::AbstractVector{<:Unitful.AbstractQuantity};
    figure::NamedTuple=NamedTuple(),
    axis::NamedTuple=NamedTuple(),
    kwargs...
)
    massspectrum_unitful_vectors(mzvalues, intensities, figure, axis; kwargs...)
end

function massspectrum!(
    ax::Axis,
    mzvalues::AbstractVector{<:Unitful.AbstractQuantity},
    intensities::AbstractVector{<:Unitful.AbstractQuantity};
    kwargs...
)
    massspectrum_unitful_vectors!(ax, mzvalues, intensities; kwargs...)
end

function massspectrum!(
    ax::Axis,
    mzvalues::AbstractVector{<:Unitful.AbstractQuantity},
    intensities::AbstractVector;
    kwargs...
)
    massspectrum_unitful_vectors!(ax, mzvalues, intensities; kwargs...)
end

function massspectrum!(
    ax::Axis,
    mzvalues::AbstractVector,
    intensities::AbstractVector{<:Unitful.AbstractQuantity};
    kwargs...
)
    massspectrum_unitful_vectors!(ax, mzvalues, intensities; kwargs...)
end

# ── Mirror plots: query above, reference below the m/z axis ─────────────────
# Two spectra are converted into one stick list, the reference with negated intensities.
# The conversion runs inside the plot, so Observable spectra and `normalize` stay live.

Makie.used_attributes(::Type{<:MassSpectrum}, ::JuChrom.AbstractMassSpectrum,
    ::JuChrom.AbstractMassSpectrum) = (:normalize,)

const MirrorSpectrum = Union{JuChrom.AbstractMassSpectrum,
    Makie.Observables.AbstractObservable{<:JuChrom.AbstractMassSpectrum}}

# Makie fixes a conversion option that is not given at its initial `nothing`, so that it
# could not be changed on the plot later; these methods always pass `normalize`.
for f in (:massspectrum, :massspectrum!)
    @eval begin
        $f(query::MirrorSpectrum, reference::MirrorSpectrum; normalize=true, kwargs...) =
            invoke($f, Tuple{Any, Any}, query, reference; normalize=normalize, kwargs...)
        $f(target, query::MirrorSpectrum, reference::MirrorSpectrum; normalize=true,
                kwargs...) =
            invoke($f, Tuple{Any, Any, Any}, target, query, reference;
                normalize=normalize, kwargs...)
    end
end

function Makie.convert_arguments(
    ::Type{<:MassSpectrum},
    query::JuChrom.AbstractMassSpectrum,
    reference::JuChrom.AbstractMassSpectrum;
    normalize::Bool=true
)
    qmz, rmz = massspectrum_mirror_values(query, reference, JuChrom.mzvalues,
        JuChrom.mzunit, "m/z values")
    qint, rint = if normalize
        massspectrum_percent(JuChrom.intensities(query)),
            massspectrum_percent(JuChrom.intensities(reference))
    else
        massspectrum_mirror_values(query, reference, JuChrom.intensities,
            JuChrom.intensityunit, "intensities")
    end

    # Untyped, so that switching `normalize` can change the unit: Makie would otherwise
    # convert raw values into the percent type of a first normalized plot (60 → 6000 %)
    (vcat(qmz, rmz), Vector{Any}(vcat(qint, -rint)))
end

# Values of query and reference, the reference in the query's unit
function massspectrum_mirror_values(query, reference, getter, unitgetter, what)
    unit = unitgetter(query)
    isnothing(unit) == isnothing(unitgetter(reference)) || throw(ArgumentError(
        "query and reference $what must both be unitful or both unitless"))
    isnothing(unit) && return getter(query), getter(reference)

    getter(query), getter(reference; unit=unit)
end

# Intensities in percent of the base peak; ratios do not depend on the unit
massspectrum_percent(values) = massspectrum_relative(Unitful.ustrip.(values)) .* Unitful.percent

# Intensities relative to the base peak (100); all-zero spectra stay zero
function massspectrum_relative(values)
    peak = isempty(values) ? 0.0 : Float64(maximum(abs, values))
    isfinite(peak) && peak > 0 ? 100 .* values ./ peak : float.(values)
end

# Tick labels without sign, so both halves of a mirror plot read as intensities
massspectrum_mirror_ticklabels(values) = Makie.get_ticklabels(Makie.automatic, abs.(values))

# Sticks below the axis take `mirror_linecolor`; a color vector is used as given
function massspectrum_stick_colors(intensities, linecolor, mirror_linecolor)
    linecolor isa AbstractVector && return linecolor
    above, below = Makie.to_color(linecolor), Makie.to_color(mirror_linecolor)
    colors = typeof(above)[]
    for intensity in intensities
        color = intensity < 0 ? below : above
        push!(colors, color, color)
    end

    colors
end

# ── Target axis ──────────────────────────────────────────────────────────────
# Limits and labels belong to the axis the plot is added to, which need not be the
# current axis.

const MASSSPECTRUM_TARGET_AXIS = Ref{Union{Nothing, Axis}}(nothing)

function Makie.plot!(ax::Axis, ms::MassSpectrum)
    previous = MASSSPECTRUM_TARGET_AXIS[]
    MASSSPECTRUM_TARGET_AXIS[] = ax
    try
        invoke(Makie.plot!, Tuple{Makie.AbstractAxis, Makie.AbstractPlot}, ax, ms)
    finally
        MASSSPECTRUM_TARGET_AXIS[] = previous
    end
end

function massspectrum_target_axis()
    ax = MASSSPECTRUM_TARGET_AXIS[]
    isnothing(ax) ? current_axis() : ax
end

function Makie.convert_arguments(
    ::Type{<:MassSpectrum},
    mzvalues::AbstractVector,
    intensities::AbstractVector
)
    (mzvalues, intensities)
end

function Makie.convert_arguments(
    ::Type{<:MassSpectrum},
    spectrum::JuChrom.AbstractMassSpectrum
)
    (JuChrom.mzvalues(spectrum), JuChrom.intensities(spectrum))
end

function Makie.plot!(ms::MassSpectrum)
    ax = massspectrum_target_axis()

    Makie.add_input!(ms.attributes, :viewport_obs, ax.scene.viewport)
    Makie.add_input!(ms.attributes, :limits_obs, ax.finallimits)

    massspectrum_register_limit_updates!(ax, ms)

    input_nodes = [
        :mzvalues,
        :intensities,
        :mz_label_font,
        :mz_label_fontsize,
        :mz_label_offset,
        :mz_label_padding,
        :mz_label_top_padding_factor,
        :intensity_threshold,
        :show_mz_labels,
        :viewport_obs,
        :limits_obs
    ]
    output_nodes = [:linesegments, :mz_label_positions, :mz_labels, :mz_label_aligns,
        :mz_label_offsets]

    map!(ms.attributes, input_nodes, output_nodes) do mzvalues, intensities, _label_font,
            _label_fontsize, label_offset, _label_padding, _label_top_padding_factor,
            _intensity_threshold, show_mz_labels, viewport, limits
        mz_values, _ = massspectrum_numeric_values(mzvalues)
        intensity_values, intensity_unit = massspectrum_numeric_values(intensities)
        plotlimits = ax.finallimits[]

        mz_label_positions, mz_labels = if show_mz_labels
            calculate_visible_labels(
                ax,
                ms,
                mz_values,
                intensity_values,
                intensity_unit,
                viewport,
                plotlimits
            )
        else
            (Point2f[], String[])
        end

        # Labels sit above positive sticks and below negative (mirrored) sticks
        offset = Vec2f(label_offset)
        below = [position[2] < 0 for position in mz_label_positions]
        mz_label_aligns = Tuple{Symbol, Symbol}[b ? (:center, :top) : (:center, :bottom)
            for b in below]
        mz_label_offsets = Vec2f[b ? Vec2f(offset[1], -offset[2]) : offset for b in below]

        linesegments = Point2f[]
        for (mz, intensity) in zip(mz_values, intensity_values)
            push!(linesegments, Point2f(mz, 0.0))
            push!(linesegments, Point2f(mz, intensity))
        end
        return (linesegments, mz_label_positions, mz_labels, mz_label_aligns,
            mz_label_offsets)
    end

    map!(ms.attributes, :intensities, :mirrored) do intensities
        any(<(0), first(massspectrum_numeric_values(intensities)))
    end
    map!(ms.attributes, [:intensities, :linecolor, :mirror_linecolor],
            :stick_colors) do intensities, linecolor, mirror_linecolor
        massspectrum_stick_colors(first(massspectrum_numeric_values(intensities)),
            linecolor, mirror_linecolor)
    end
    # Axis labels follow the units of the data, unless set by the user or another plot
    Makie.Observables.onany(ms, ms.mzvalues, ms.intensities; update=true) do mz, intensities
        massspectrum_set_axis_labels!(ax, last(massspectrum_numeric_values(mz)),
            last(massspectrum_numeric_values(intensities)), ms)
        nothing
    end
    # Sticks below the axis get unsigned tick labels, unless the axis has its own format
    Makie.Observables.on(ms, ms.mirrored; update=true) do mirrored
        mirrored && ax.ytickformat[] isa Makie.Automatic &&
            (ax.ytickformat[] = massspectrum_mirror_ticklabels)
        nothing
    end

    hlines!(ms, 0.0; color=:black, linewidth=0.75, visible=ms.mirrored)
    linesegments!(ms, ms.linesegments; color=ms.stick_colors, linewidth=ms.linewidth)
    text!(ms, ms.mz_label_positions;
            text = ms.mz_labels,
            font = ms.mz_label_font,
            fontsize = ms.mz_label_fontsize,
            color = ms.mz_label_color,
            align = ms.mz_label_aligns,
            offset = ms.mz_label_offsets
        )

    return ms
end

function massspectrum_register_limit_updates!(ax::Axis, ms::MassSpectrum)
    # The Y limits depend on the viewport height only. New limits change the width of the
    # tick labels and thereby the viewport width; reacting to that would let spectra
    # sharing an axis reset each other's limits without end.
    viewportheight = Observable(massspectrum_viewport_height(ax.scene.viewport[]))
    Makie.Observables.on(ms, ax.scene.viewport) do viewport
        height = massspectrum_viewport_height(viewport)
        height == viewportheight[] || (viewportheight[] = height)
        nothing
    end

    Makie.Observables.onany(
        ms,
        ms.mzvalues,
        ms.intensities,
        ms.mz_label_font,
        ms.mz_label_fontsize,
        ms.mz_label_offset,
        ms.mz_label_padding,
        ms.mz_label_top_padding_factor,
        ms.intensity_threshold,
        ms.autoylimits,
        ms.show_mz_labels,
        viewportheight;
        update=true
    ) do mzvalues, intensities, _label_font, _label_fontsize, _label_offset,
            _label_padding, _label_top_padding_factor, _intensity_threshold,
            autoylimits, _show_mz_labels, _viewportheight
        autoylimits || return nothing
        massspectrum_set_limits!(ax, ms, ax.scene.viewport[])
        nothing
    end

    ms
end

# Mass spectra of `ax` whose Y range is set automatically, including `ms` while it is
# being added to the axis
function massspectrum_autoscaled_plots(ax::Axis, ms::MassSpectrum)
    plots = MassSpectrum[p for p in ax.scene.plots if p isa MassSpectrum && p.autoylimits[]]
    any(p -> p === ms, plots) || push!(plots, ms)
    plots
end

function calculate_visible_labels(
    ax,
    ms,
    mzvalues,
    intensities,
    intensity_unit,
    viewport,
    limits
)
    threshold = massspectrum_threshold_value(ms.intensity_threshold[], intensity_unit)
    # Label candidates, largest peaks first; negative intensities are mirrored peaks
    label_candidates = [(mz=mz, intensity=intensity, label=string(mz)) for (mz, intensity)
        in zip(mzvalues, intensities) if abs(intensity) ≥ threshold]
    sort!(label_candidates, by=x -> abs(x.intensity), rev=true)

    visible_labels = String[]
    visible_positions = Point2f[]

    # Pixel boxes (x0, x1, y0, y1) already taken: the sticks, then each placed label
    occupied_regions = NTuple{4, Float64}[]
    for (mz, int) in zip(mzvalues, intensities)
        x0, y0 = data2pixel(ax, viewport, limits, mz, 0)
        x1, y1 = data2pixel(ax, viewport, limits, mz, int)
        push!(occupied_regions, (x0, x1, min(y0, y1), max(y0, y1)))
    end

    minint = onepixelhight(viewport, limits)
    for label in label_candidates
        abs(label.intensity) > minint || continue
        x0p, x1p, y0p, y1p = covered_pixel_area(ax, ms, viewport, limits, label.label,
            label.mz, label.intensity)
        overlaps = any(occupied_regions) do (x0, x1, y0, y1)
            x0p ≤ x1 && x0 ≤ x1p && y0p ≤ y1 && y0 ≤ y1p
        end
        overlaps && continue
        massspectrum_yspan_inside_viewport(y0p, y1p, viewport) || continue

        push!(visible_labels, label.label)
        push!(visible_positions, Point2f(label.mz, label.intensity))
        push!(occupied_regions, (x0p, x1p, y0p, y1p))
    end

    visible_positions, visible_labels
end

function data2pixel(ax::Axis, viewport, limits, x::Real, y::Real)
    # Calculate pixels per data unit
    ppd_x = viewport.widths[1] / limits.widths[1]
    ppd_y = viewport.widths[2] / limits.widths[2]
    
    # Transform: (data - data_origin) * scale + pixel_origin
    x_pixel = (x - limits.origin[1]) * ppd_x
    y_pixel = (y - limits.origin[2]) * ppd_y
    
    # Return the pixel coordinates
    (x_pixel, y_pixel)
end

function covered_pixel_area(ax, ms, viewport, limits, label, x_data, y_data)
    border = ms.mz_label_padding[]
    offset = ms.mz_label_offset[]
    box = Makie.text_bb(label, ms.mz_label_font[], ms.mz_label_fontsize[])
    width, height = box.widths[1], box.widths[2]
    x_pixel, y_pixel = data2pixel(ax, viewport, limits, x_data, y_data)
    x0 = x_pixel + offset[1] - border - width/2
    x1 = x_pixel + offset[1] + border + width/2
    if y_data ≥ 0  # label above the stick
        y0 = y_pixel + offset[2] - border
        y1 = y_pixel + offset[2] + border + height
    else           # label below a mirrored stick
        y0 = y_pixel - offset[2] - border - height
        y1 = y_pixel - offset[2] + border
    end
    (x0, x1, y0, y1)
end

onepixelhight(viewport, limits) = limits.widths[2] / viewport.widths[2]

# One Y range for all autoscaled spectra of the axis, so that spectra sharing an axis
# (overlaid or mirrored) are all visible and do not reset each other's range
function massspectrum_set_limits!(ax::Axis, ms::MassSpectrum, viewport)
    top = bottom = 0.0             # data extent above and below zero
    toproom = bottomroom = 0.0     # label room in pixels above and below the data
    for p in massspectrum_autoscaled_plots(ax, ms)
        mzvalues, _ = massspectrum_numeric_values(p.mzvalues[])
        intensities, intensity_unit = massspectrum_numeric_values(p.intensities[])
        top = max(top, massspectrum_ymax(intensities))
        bottom = min(bottom, -massspectrum_ymax(-intensities))
        toproom = max(toproom,
            massspectrum_label_headroom_pixels(p, mzvalues, intensities, intensity_unit))
        bottomroom = max(bottomroom,
            massspectrum_label_headroom_pixels(p, mzvalues, -intensities, intensity_unit))
    end
    ylims!(ax, massspectrum_ylimits(top, bottom, toproom, bottomroom, viewport)...)

    ax
end

# Y limits that show `bottom`…`top` and leave the label room in pixels
function massspectrum_ylimits(top, bottom, toproom, bottomroom, viewport)
    top ≤ 0 && bottom ≥ 0 && return (0.0, 1.0)
    usable = massspectrum_viewport_height(viewport) - toproom - bottomroom
    usable > 0 || return (1.1 * bottom, 1.1 * top)
    perpixel = (top - bottom) / usable
    (bottom - bottomroom * perpixel, top + toproom * perpixel)
end

function massspectrum_ymax(intensities)
    isempty(intensities) && return 0.0
    ymax = maximum(intensities)

    isfinite(ymax) && ymax > 0 ? ymax : 0.0
end

function massspectrum_viewport_height(viewport)
    isnothing(viewport) && return 0.0
    viewportheight = Float64(viewport.widths[2])
    isfinite(viewportheight) && viewportheight > 0 ? viewportheight : 0.0
end

function massspectrum_label_headroom_pixels(ms, mzvalues, intensities, intensity_unit)
    ms.show_mz_labels[] || return 0.0
    isempty(mzvalues) && return 0.0
    isempty(intensities) && return 0.0

    threshold = massspectrum_threshold_value(ms.intensity_threshold[], intensity_unit)
    labelindex = massspectrum_highest_label_index(intensities, threshold)
    isnothing(labelindex) && return 0.0

    offset = ms.mz_label_offset[]
    offset_y = length(offset) ≥ 2 ? Float64(offset[2]) : 0.0
    padding = max(0.0, Float64(ms.mz_label_padding[]))
    top_gap = massspectrum_label_top_gap_pixels(ms, offset_y, padding)
    box = Makie.text_bb(
        string(mzvalues[labelindex]),
        massspectrum_measurement_font(ms.mz_label_font[]),
        ms.mz_label_fontsize[]
    )
    labelheight = Float64(box.widths[2])

    max(0.0, offset_y + labelheight + top_gap)
end

function massspectrum_label_top_gap_pixels(ms, offset_y::Real, padding::Real)
    top_gap_factor = max(0.0, Float64(ms.mz_label_top_padding_factor[]))
    visible_lower_gap = max(0.0, Float64(offset_y))

    max(Float64(padding), top_gap_factor * visible_lower_gap)
end

function massspectrum_highest_label_index(intensities, threshold)
    bestindex = nothing
    bestintensity = -Inf
    for index in eachindex(intensities)
        intensity = intensities[index]
        intensity > 0 && intensity ≥ threshold || continue
        intensity > bestintensity || continue
        bestindex = index
        bestintensity = intensity
    end

    bestindex
end

function massspectrum_yspan_inside_viewport(y0::Real, y1::Real, viewport)
    viewportheight = Float64(viewport.widths[2])
    isfinite(viewportheight) && viewportheight > 0 || return false
    0 ≤ y0 && y1 ≤ viewportheight
end

function massspectrum_unitful_vectors(
    mzvalues::AbstractVector,
    intensities::AbstractVector,
    figure::NamedTuple,
    axis::NamedTuple;
    kwargs...
)
    mz_values, mz_unit = massspectrum_numeric_values(mzvalues)
    intensity_values, intensity_unit = massspectrum_numeric_values(intensities)
    plot_kwargs = massspectrum_numeric_plot_kwargs((; kwargs...), intensity_unit)
    axis_attributes = merge(massspectrum_axis_attributes(mz_unit, intensity_unit), axis)

    massspectrum(
        mz_values,
        intensity_values;
        figure=figure,
        axis=axis_attributes,
        plot_kwargs...
    )
end

function massspectrum_unitful_vectors!(
    ax::Axis,
    mzvalues::AbstractVector,
    intensities::AbstractVector;
    kwargs...
)
    mz_values, mz_unit = massspectrum_numeric_values(mzvalues)
    intensity_values, intensity_unit = massspectrum_numeric_values(intensities)
    plot_kwargs = massspectrum_numeric_plot_kwargs((; kwargs...), intensity_unit)
    massspectrum_set_axis_labels!(ax, mz_unit, intensity_unit)

    massspectrum!(ax, mz_values, intensity_values; plot_kwargs...)
end

function massspectrum_numeric_values(values)
    isempty(values) && return values, nothing
    firstvalue = first(values)
    firstvalue isa Unitful.AbstractQuantity || return values, nothing

    value_unit = Unitful.unit(firstvalue)
    Unitful.ustrip.(Ref(value_unit), values), value_unit
end

function massspectrum_threshold_value(threshold, intensity_unit)
    threshold isa Unitful.AbstractQuantity || return threshold
    isnothing(intensity_unit) && throw(ArgumentError(
        "unitful intensity_threshold requires unitful intensities"))

    Unitful.ustrip(intensity_unit, threshold)
end

function massspectrum_numeric_plot_kwargs(kwargs::NamedTuple, intensity_unit)
    :intensity_threshold in keys(kwargs) || return kwargs
    threshold = massspectrum_threshold_value(kwargs.intensity_threshold, intensity_unit)

    merge(kwargs, (; intensity_threshold=threshold))
end

function massspectrum_unit_suffix(unit; unitless::Bool=false)
    isnothing(unit) ? (unitless ? " [unitless]" : "") : " [$unit]"
end

function massspectrum_axis_attributes(mz_unit, intensity_unit)
    quantity = intensity_unit == Unitful.percent ? "Relative intensity" : "Intensity"
    (
        xlabel="m/z" * massspectrum_unit_suffix(mz_unit),
        ylabel=quantity * massspectrum_unit_suffix(intensity_unit; unitless=true)
    )
end

function massspectrum_set_axis_labels!(ax::Axis, mz_unit, intensity_unit, owner=nothing)
    attributes = massspectrum_axis_attributes(mz_unit, intensity_unit)
    massspectrum_set_axis_label!(ax, :xlabel, attributes.xlabel, owner)
    massspectrum_set_axis_label!(ax, :ylabel, attributes.ylabel, owner)

    ax
end

# Axis labels set by a plot, with that plot. The plot keeps its labels in step with its
# units (e.g. when `normalize` changes); labels set by the user or another plot are kept.
const MASSSPECTRUM_AXIS_LABELS = WeakKeyDict{Axis, Dict{Symbol, Tuple{WeakRef, Any}}}()

function massspectrum_set_axis_label!(ax::Axis, name::Symbol, default::AbstractString,
        owner=nothing)
    label = getproperty(ax, name)
    labels = get!(Dict{Symbol, Tuple{WeakRef, Any}}, MASSSPECTRUM_AXIS_LABELS, ax)
    setter, text = get(labels, name, (WeakRef(nothing), nothing))
    owned = !isnothing(owner) && setter.value === owner && isequal(text, label[])
    if isempty(label[]) || owned
        label[] == default || (label[] = default)
        isnothing(owner) || (labels[name] = (WeakRef(owner), default))
    end

    label
end

function massspectrum_measurement_font(font::Symbol)
    Makie.to_font(Makie.MAKIE_DEFAULT_THEME.fonts, font)
end

function massspectrum_measurement_font(font)
    Makie.to_font(font)
end
