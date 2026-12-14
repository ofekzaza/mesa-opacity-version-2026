# Time–temperature projection of the Kippenhahn data. The winning reaction
# channel and the mixing masks are rasterized at each time from Lagrangian mass
# coordinates onto the observed log T, then labeled mass-coordinate tracks are
# overlaid. Disconnected mass intervals stay disconnected in temperature; when
# several intervals overlap in the projection, the largest specific channel
# heating rate determines the single category shown in that pixel.

function _logT_cell_extent(logT, i, j)
    temperature = logT[i, j]
    isfinite(temperature) || return (NaN, NaN)
    inner = j > 1 ? logT[i, j - 1] : NaN
    outer = j < size(logT, 2) ? logT[i, j + 1] : NaN
    # Each cell occupies the temperature interval between the midpoints to its
    # finite mass neighbors. At a run boundary this leaves the half-cell gap
    # next to an unselected or unsupported neighbor empty instead of filling
    # across it or snapping the value to an axis edge.
    lo = isfinite(inner) ? (inner + temperature) / 2 : temperature
    hi = isfinite(outer) ? (temperature + outer) / 2 : temperature
    return minimum((lo, hi, temperature)), maximum((lo, hi, temperature))
end

function _logT_bin_range(ygrid, lo, hi)
    lo, hi = minmax(lo, hi)
    k0 = searchsortedfirst(ygrid, lo)
    k1 = searchsortedlast(ygrid, hi)
    k0 <= k1 && return k0, k1
    # A cell whose projected interval is narrower than the bin spacing still
    # needs one bin.  Snap only intervals that lie inside the sampled axis; an
    # interval outside the temperature range remains unrepresented rather than
    # being clamped onto an edge bin.
    mid = (lo + hi) / 2
    (first(ygrid) <= mid <= last(ygrid)) || return 1, 0
    binstep = (last(ygrid) - first(ygrid)) / max(length(ygrid) - 1, 1)
    binstep > 0 || return 1, 0
    k = clamp(round(Int, (mid - first(ygrid)) / binstep) + 1, 1, length(ygrid))
    return k, k
end

function _logT_channel_rate(grid, i, j, k)
    rate = grid.reaction_rates[i, j, k]
    return isfinite(rate) ? Float64(rate) : 0.0
end

function _logT_project_categories(grid, ygrid)
    categories = display_reaction_categories(grid)
    projected = zeros(Int, length(grid.xgrid), length(ygrid))
    strongest = fill(-Inf, size(projected))
    for i in axes(categories, 1), j in axes(categories, 2)
        k = categories[i, j]
        k > 0 || continue
        lo, hi = _logT_cell_extent(grid.logT, i, j)
        (isfinite(lo) && isfinite(hi)) || continue
        rate = _logT_channel_rate(grid, i, j, k)
        k0, k1 = _logT_bin_range(ygrid, lo, hi)
        for ky in k0:k1
            if rate > strongest[i, ky]
                strongest[i, ky] = rate
                projected[i, ky] = k
            end
        end
    end
    return projected
end

function _logT_project_mask(grid, field, ygrid)
    projected = zeros(Float64, length(grid.xgrid), length(ygrid))
    for i in axes(field, 1), j in axes(field, 2)
        value = field[i, j]
        (isfinite(value) && value > 0.5) || continue
        lo, hi = _logT_cell_extent(grid.logT, i, j)
        (isfinite(lo) && isfinite(hi)) || continue
        k0, k1 = _logT_bin_range(ygrid, lo, hi)
        for k in k0:k1
            projected[i, k] = 1.0
        end
    end
    return projected
end

function logT_surface_temperatures(grid)
    result = fill(NaN, length(grid.xgrid))
    stored = hasproperty(grid, :surface_logT) ? grid.surface_logT : nothing
    for i in eachindex(grid.xgrid)
        if stored !== nothing && i <= length(stored) && isfinite(stored[i])
            result[i] = stored[i]
            continue
        end
        j = findlast(isfinite, view(grid.logT, i, :))
        j === nothing || (result[i] = grid.logT[i, j])
    end
    return result
end

function logT_at_mass(grid, mass)
    result = fill(NaN, length(grid.xgrid))
    j = searchsortedlast(grid.mass_grid, mass)
    for i in eachindex(grid.xgrid)
        isfinite(grid.surface[i]) && mass <= grid.surface[i] || continue
        if j <= 0
            result[i] = grid.logT[i, 1]
        elseif j >= length(grid.mass_grid)
            result[i] = grid.logT[i, end]
        else
            m0, m1 = grid.mass_grid[j], grid.mass_grid[j + 1]
            t0, t1 = grid.logT[i, j], grid.logT[i, j + 1]
            (isfinite(t0) && isfinite(t1)) || continue
            f = m1 == m0 ? 0.0 : (mass - m0) / (m1 - m0)
            result[i] = (1 - f) * t0 + f * t1
        end
    end
    return result
end

function plot_logT_diagram(grid; output_basename, caption_text, initial_mass, mass_lines)
    surface_temps = logT_surface_temperatures(grid)
    allT = filter(isfinite, vcat(vec(grid.logT), surface_temps))
    ymin, ymax = minimum(allT) - 0.05, maximum(allT) + 0.1
    ygrid = range(ymin, ymax; length=length(grid.mass_grid))
    fig = Figure(; size=(2200, 1150), fontsize=18)
    ax = Axis(fig[1, 1]; xlabel="Star time to live [yr]", ylabel="log₁₀ T [K]")

    category = _logT_project_categories(grid, ygrid)
    conv = _logT_project_mask(grid, grid.convective_fraction, ygrid)
    por = _logT_project_mask(grid, grid.porosity_fraction, ygrid)
    draw_reaction_category_image!(ax, grid.xgrid, ygrid, category, conv, por)

    # Convection and porosity overlays, same style as the Kippenhahn panel.
    contour!(
        ax, grid.xgrid, ygrid, conv; levels=[0.5], color=(:gray38, 0.60), linewidth=0.8
    )
    draw_convective_swirls!(
        ax,
        grid.xgrid,
        ygrid,
        conv .> 0.5;
        xspan=maximum(grid.xgrid) - minimum(grid.xgrid),
        yspan=ymax - ymin,
        color=RGBf(0.40, 0.40, 0.40),
        alpha=0.35,
        linewidth=0.55,
        target=1500,
    )
    contour!(
        ax,
        grid.xgrid,
        ygrid,
        por;
        levels=[0.5],
        color=(POROSITY_COLOR, 0.85),
        linestyle=:dash,
        linewidth=1.0,
    )
    draw_porosity_snakes!(ax, grid.xgrid, ygrid, por)

    finite_surface = findall(isfinite, grid.surface)
    xleft = maximum(grid.xgrid)
    xright =
        isempty(finite_surface) ? minimum(grid.xgrid) : minimum(grid.xgrid[finite_surface])
    visible_columns = findall(x -> xright <= x <= xleft, grid.xgrid)
    visible_category = category[visible_columns, :]
    present = sort!(unique(visible_category[visible_category .> 0]))

    # Lagrangian mass-coordinate tracks.
    track_color = RGBf(0.10, 0.10, 0.10)
    track_labels = Tuple{Float64,Float64,Float64,Float64,Float64}[]
    for mass in mass_lines
        temps = logT_at_mass(grid, mass)
        lines!(ax, grid.xgrid, temps; color=track_color, linewidth=0.9, alpha=0.85)
    end
    lines!(ax, grid.xgrid, surface_temps; color=:red, linewidth=1.8, linestyle=:dash)

    zams = findfirst(grid.history["center_h1"] .< 0.699)
    if !isnothing(zams)
        age = grid.history["star_age"]
        zams_x = log10(max(maximum(age) - age[zams], 1.0))
        vlines!(ax, [zams_x]; color=(:black, 0.65), linestyle=:dot, linewidth=1)
    end

    xlims!(ax, xleft, xright)
    ylims!(ax, ymin, ymax)
    ax.xticks = 0:1:ceil(Int, maximum(grid.xgrid))
    ax.xtickformat = values -> ["10^$(round(Int, v))" for v in values]

    # Direct track labels are inset from the time edges and never extend
    # outside the axes.
    x_span = abs(xleft - xright)
    x_span > 0 || (x_span = 1.0)
    y_span = ymax - ymin
    x_margin = 0.015 * x_span
    y_margin = 0.03 * y_span
    for mass in mass_lines
        temps = logT_at_mass(grid, mass)
        finite = findall(isfinite, temps)
        isempty(finite) && continue
        visible = [i for i in finite if xright <= grid.xgrid[i] <= xleft]
        isempty(visible) && continue
        # One label per track, at its latest surviving endpoint. Earlier
        # central tracks have nearly equal temperatures and crowded labels.
        endpoints = [(first(visible), :right)]
        for (i, align) in endpoints
            x = clamp(grid.xgrid[i], xright + x_margin, xleft - x_margin)
            y = clamp(temps[i], ymin + y_margin, ymax - y_margin)
            push!(track_labels, (Float64(mass), x, y, temps[i], grid.xgrid[i]))
        end
    end
    placed_tracks = Tuple{Float64,Float64}[]
    for (mass, x, target_y, true_y, anchor_x) in sort(track_labels; by=t -> t[3], rev=true)
        y = target_y
        for (xp, yp) in placed_tracks
            abs(x - xp) < 0.04 * x_span || continue
            y = min(y, yp - 0.02 * y_span)
        end
        y = max(y, ymin + y_margin)
        if abs(y - true_y) > 0.008 * y_span
            lines!(ax, [anchor_x, x], [true_y, y]; color=(:black, 0.6), linewidth=0.5)
        end
        text!(
            ax,
            x,
            y;
            text="$(mass)",
            fontsize=11,
            color=:black,
            align=(:right, :center),
            strokecolor=(:white, 0.9),
            strokewidth=0.25,
        )
        push!(placed_tracks, (x, y))
    end

    if !isempty(present) && !isempty(visible_columns)
        label_reaction_regions!(
            ax,
            grid.xgrid[visible_columns],
            ygrid,
            visible_category,
            present;
            ylimits=(ymin, ymax),
        )
    end

    # Legend is external to the axes.  Each reaction entry carries clear,
    # convective, and porous swatches so the shading is shown once, not as
    # duplicated per-mass labels.
    elements, labels = reaction_legend_elements(present)
    push!(
        elements, PolyElement(; color=(RGBf(0.40, 0.40, 0.40), 0.7), strokecolor=:black)
    )
    push!(labels, "Convection")
    push!(
        elements, PolyElement(; color=(POROSITY_COLOR, 0.8), strokecolor=:black)
    )
    push!(labels, "Porosity reduction")
    push!(elements, LineElement(; color=track_color, linewidth=0.9))
    push!(labels, "Enclosed mass [M☉]")
    push!(elements, LineElement(; color=:red, linestyle=:dash, linewidth=1.8))
    push!(labels, "Stellar surface")
    if !isnothing(zams)
        push!(elements, LineElement(; color=:black, linestyle=:dot, linewidth=1))
        push!(labels, "ZAMS H threshold")
    end
    Legend(
        fig[1, 2],
        elements,
        labels,
        "Clear | Conv. | Porous";
        framevisible=true,
        labelsize=12,
        patchsize=(60, 18),
        titlesize=13,
        valign=:top,
    )

    path = joinpath(OUTDIR, output_basename)
    save(path * ".png", fig)
    save(path * ".pdf", fig)
    isempty(caption_text) || write_figure_caption(path, caption_text)
    return fig
end
