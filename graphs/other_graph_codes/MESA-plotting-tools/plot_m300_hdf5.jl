#!/usr/bin/env julia
#
# Plot the M300 run directly from the trimmed HDF5 archive.
#
# Usage:
#   julia --project=@. plot_m300_hdf5.jl [stride]
#
# stride controls how many HDF5 profiles are read for the Kippenhahn map.
# The default is 2 (about 4,600 profiles).  Use 1 for every profile.
#
# Requires: HDF5, CairoMakie, Interpolations.
#
# Outputs:
#   julia_plots/M300_logRho_vs_logT_ZAMS_last.png
#   julia_plots/M300_kippenhahn_hdf5.png

using HDF5
using CairoMakie
using Printf
using Interpolations
using Random
using SHA

const ROOT = joinpath(@__DIR__, "archive_hdf5", "300m-ours_reduction", "LOGS")
const OUTDIR = joinpath(@__DIR__, "julia_plots")
const HDF5_MAGIC = UInt8[0x89, 0x48, 0x44, 0x46, 0x0d, 0x0a, 0x1a, 0x0a]

is_hdf5(path) = open(path, "r") do io
    return read(io, 8) == HDF5_MAGIC
end

struct MesaProfile
    header_names::Vector{String}
    header_values::Vector{String}
    names::Vector{String}
    data::Matrix{Float64}
end

function read_h5_profile(path)
    h5open(path, "r") do h5
        header_names = String.(read(h5["header_names"]))
        header_values = String.(read(h5["header_values"]))
        names = String.(read(h5["data_names"]))
        # HDF5.jl exposes the (num_zones, num_columns) dataset transposed.
        data = permutedims(Float64.(read(h5["data_vals"])))
        return MesaProfile(header_names, header_values, names, data)
    end
end

function header_value(profile::MesaProfile, name)
    i = findfirst(==(name), profile.header_names)
    i === nothing && return nothing
    return profile.header_values[i]
end

function header_float(profile::MesaProfile, name)
    value = header_value(profile, name)
    value === nothing && return NaN
    return parse(Float64, value)
end

function column(profile::MesaProfile, name)
    i = findfirst(==(name), profile.names)
    i === nothing && error("column '$name' is not present in $(profile.names)")
    return @view profile.data[:, i]
end

function read_profiles_index(path)
    lines = readlines(path)
    models = Int[]
    profiles = Int[]
    for line in lines[2:end]
        parts = split(line)
        length(parts) < 3 && continue
        push!(models, parse(Int, parts[1]))
        push!(profiles, parse(Int, parts[3]))
    end
    return models, profiles
end

function read_history(path)
    lines = readlines(path)
    header_names = split(lines[2])
    header_values = split(lines[3])
    header = Dict(name => value for (name, value) in zip(header_names, header_values))

    names = split(lines[6])
    index = Dict(name => i for (i, name) in enumerate(names))
    wanted = [
        "model_number",
        "star_age",
        "star_mass",
        "center_h1",
        "he_core_mass",
        "co_core_mass",
        "one_core_mass",
    ]
    available = [name for name in wanted if haskey(index, name)]
    use = [index[name] for name in available]

    rows = Vector{Vector{Float64}}()
    for line in lines[7:end]
        isempty(strip(line)) && continue
        parts = split(line)
        push!(rows, [parse(Float64, parts[j]) for j in use])
    end

    # Keep the last occurrence of each model number (history restarts append
    # superseded rows).
    last = Dict{Float64,Int}()
    for (i, row) in enumerate(rows)
        last[row[1]] = i
    end
    order = sort(collect(values(last)))
    data = Matrix{Float64}(undef, length(order), length(available))
    for (k, i) in enumerate(order)
        data[k, :] = rows[i]
    end

    history = Dict(name => data[:, j] for (j, name) in enumerate(available))
    burn_min1 = haskey(header, "burn_min1") ? parse(Float64, header["burn_min1"]) : 50.0
    return history, burn_min1
end

function nearest_hdf5_profile(models, paths, is_h5, target)
    best_i = 0
    best_d = Inf
    for i in eachindex(models)
        is_h5[i] || continue
        d = abs(Float64(models[i]) - target)
        if d < best_d
            best_d = d
            best_i = i
        end
    end
    return best_i
end

# ---------------------------------------------------------------------------
# log rho vs log T at ZAMS and at the last snapshot
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Calculated EOS regions and reference opacity contours
# ---------------------------------------------------------------------------

include(joinpath(@__DIR__, "microphysics", "rhot_plot.jl"))

# ---------------------------------------------------------------------------
# Kippenhahn diagram from HDF5 profiles
# ---------------------------------------------------------------------------

function profile_burning_rates(profile; include_other=false)
    rates = hcat(
        column(profile, "pp") .+ column(profile, "cno"),
        column(profile, "tri_alpha"),
        column(profile, "c_alpha"),
        column(profile, "ne_alpha"),
    )
    include_other || return rates
    # The residual has a deliberately generic label; the archive does not
    # separately resolve every advanced-burning contribution.
    residual = max.(column(profile, "eps_nuc") .- vec(sum(rates; dims=2)), 0.0)
    return hcat(rates, residual)
end

function build_kippenhahn(;
    root=ROOT,
    stride=2,
    nmass=320,
    nx=900,
    burn_floor=1e-4,
    fill_empty=:previous,
    include_other_burning=false,
)
    stride > 0 || error("stride must be positive")
    models, profiles = read_profiles_index(joinpath(root, "profiles.index"))
    paths = [joinpath(root, "profile$(p).data") for p in profiles]
    is_h5 = [is_hdf5(p) for p in paths]
    history, burn_min1 = read_history(joinpath(root, "history.data"))

    age = history["star_age"]
    t_end = maximum(age)
    xmax = log10(max(t_end - minimum(age), 1.0))
    xgrid = range(0.0, xmax; length=nx)
    mass_grid = range(0.0, maximum(history["star_mass"]); length=nmass)

    category = zeros(Int, nx, nmass)
    convective = falses(nx, nmass)
    porous = falses(nx, nmass)
    inversion = falses(nx, nmass)
    surface = fill(NaN, nx)
    occupied = falses(nx)

    h5_indices = findall(is_h5)
    selected = h5_indices[1:stride:end]
    last(h5_indices) != last(selected) && push!(selected, last(h5_indices))

    @info "Kippenhahn: reading $(length(selected)) HDF5 profiles from $(length(h5_indices))"
    for (count, i) in enumerate(selected)
        profile = read_h5_profile(paths[i])
        profile_age = header_float(profile, "star_age")
        ttl = max(t_end - profile_age, 1.0)
        ix = clamp(searchsortedlast(xgrid, log10(ttl)), 1, nx)

        mass = column(profile, "mass")
        eps = column(profile, "eps_nuc")
        rates = profile_burning_rates(profile; include_other=include_other_burning)
        zone_category = [argmax(rates[k, :]) for k in axes(rates, 1)]
        zone_category[eps .<= burn_floor] .= 0

        zone_conv = column(profile, "mix_type") .== 1
        zone_por = abs.(column(profile, "extra_opacity_factor") .- 1.0) .> 1e-6
        zone_inv = column(profile, "gradT") .< 0

        for k in 1:(length(mass) - 1)
            m_inner = mass[k + 1]
            m_outer = mass[k]
            lo = searchsortedfirst(mass_grid, m_inner)
            hi = searchsortedlast(mass_grid, m_outer)
            lo > hi && continue
            category[ix, lo:hi] .= zone_category[k]
            convective[ix, lo:hi] .= zone_conv[k]
            porous[ix, lo:hi] .= zone_por[k]
            inversion[ix, lo:hi] .= zone_inv[k]
        end
        surface[ix] = mass[1]
        occupied[ix] = true

        count % 500 == 0 && @info "  $(count)/$(length(selected))"
    end

    if fill_empty == :nearest
        # Used for new run plots: distinguish an empty time bin from a valid
        # snapshot with no burning/mixing, and interpolate only the former.
        saved = findall(occupied)
        isempty(saved) && error("No profiles populated the Kippenhahn grid")
        for ix in first(saved):last(saved)
            occupied[ix] && continue
            source = saved[argmin(abs.(saved .- ix))]
            category[ix, :] .= category[source, :]
            convective[ix, :] .= convective[source, :]
            porous[ix, :] .= porous[source, :]
            inversion[ix, :] .= inversion[source, :]
            surface[ix] = surface[source]
        end
    elseif fill_empty == :previous
        # Preserve the established M300 behavior for its existing driver.
        for ix in 2:nx
            if all(category[ix, :] .== 0) &&
                all(.!convective[ix, :]) &&
                all(.!porous[ix, :])
                category[ix, :] .= category[ix - 1, :]
                convective[ix, :] .= convective[ix - 1, :]
                porous[ix, :] .= porous[ix - 1, :]
                inversion[ix, :] .= inversion[ix - 1, :]
                surface[ix] = surface[ix - 1]
            end
        end
    else
        error("fill_empty must be :nearest or :previous")
    end

    return xgrid,
    mass_grid, category, convective, porous, inversion, surface, history,
    burn_floor
end

function convective_components(conv::AbstractMatrix{Bool})
    nx, ny = size(conv)
    visited = falses(nx, ny)
    components = Vector{Vector{Tuple{Int,Int}}}()
    for j in 1:ny, i in 1:nx
        (conv[i, j] && !visited[i, j]) || continue
        cells = Tuple{Int,Int}[]
        stack = [(i, j)]
        visited[i, j] = true
        while !isempty(stack)
            ci, cj = pop!(stack)
            push!(cells, (ci, cj))
            for dj in -1:1, di in -1:1
                (di == 0 && dj == 0) && continue
                ni, nj = ci + di, cj + dj
                (1 <= ni <= nx && 1 <= nj <= ny) || continue
                if conv[ni, nj] && !visited[ni, nj]
                    visited[ni, nj] = true
                    push!(stack, (ni, nj))
                end
            end
        end
        push!(components, cells)
    end
    return components
end

function draw_convective_swirls!(
    ax,
    xgrid,
    mass_grid,
    convective;
    xspan,
    yspan,
    color=RGBf(0.30, 0.0, 0.0),
    linewidth=0.70,
    alpha=1.0,
    target=2200,
    radius=5.0,
    gap=1.5,
    seed=42,
)
    # Place fixed-size spirals randomly inside the convective mask.  The
    # radius is in display pixels, so every swirl is the same size and stays
    # circular on the final axes.  Only the opening angle is random.
    nx, ny = size(convective)
    W, H = 1600.0, 950.0
    dx = W / (nx - 1)
    dy = H / (ny - 1)

    cell_x(i) = (i - 1) * dx
    cell_y(j) = (j - 1) * dy

    function inside(x, y)
        i = clamp(round(Int, x / dx) + 1, 1, nx)
        j = clamp(round(Int, y / dy) + 1, 1, ny)
        return convective[i, j]
    end

    function fits(x, y; margin=1.0)
        inside(x, y) || return false
        rr = radius + margin
        for k in 0:31
            angle = 2π * k / 32
            inside(x + rr * cos(angle), y + rr * sin(angle)) || return false
        end
        return true
    end

    components = [
        cells for cells in convective_components(convective) if length(cells) >= 4
    ]
    isempty(components) && return nothing
    rng = MersenneTwister(seed)
    accepted = Tuple{Float64,Float64,Float64}[]

    function no_overlap(x, y, r)
        for (xa, ya, ra) in accepted
            (x - xa)^2 + (y - ya)^2 < (r + ra + gap)^2 && return false
        end
        return true
    end

    # First pass: guarantee at least one swirl in each component that can
    # accommodate the fixed size.
    for cells in components
        placed = false
        ntry = min(length(cells), 60)
        for _ in 1:ntry
            i, j = cells[rand(rng, 1:length(cells))]
            x, y = cell_x(i), cell_y(j)
            fits(x, y) || continue
            no_overlap(x, y, radius) || continue
            push!(accepted, (x, y, radius))
            placed = true
            break
        end
        placed || @debug "convective component too narrow for a $(radius)px swirl"
    end

    # Second pass: random filling, weighted by component area.
    weights = length.(components)
    cumulative = cumsum(weights)
    total_weight = cumulative[end]
    attempts = 0
    while length(accepted) < target && attempts < 300_000
        attempts += 1
        k = rand(rng, 1:total_weight)
        ci = searchsortedfirst(cumulative, k)
        cells = components[ci]
        i, j = cells[rand(rng, 1:length(cells))]
        x, y = cell_x(i), cell_y(j)
        fits(x, y) || continue
        no_overlap(x, y, radius) || continue
        push!(accepted, (x, y, radius))
    end

    @info "convective swirls: $(length(accepted)) in $(length(components)) components, radius=$(radius)px"
    θ = range(0, 3π; length=56)
    rr = range(0.15, 1.0; length=56)
    xr = radius / W * xspan
    yr = radius / H * yspan
    for (x, y, _) in accepted
        x0 = minimum(xgrid) + x / W * xspan
        y0 = minimum(mass_grid) + y / H * yspan
        phi = 2π * rand(rng)
        xs = x0 .+ xr .* rr .* cos.(θ .+ phi)
        ys = y0 .+ yr .* rr .* sin.(θ .+ phi)
        lines!(ax, xs, ys; color=color, linewidth=linewidth, alpha=alpha)
    end
end

function plot_kippenhahn(
    xgrid,
    mass_grid,
    category,
    convective,
    porous,
    inversion,
    surface,
    history,
    burn_floor;
    output_basename="M300_kippenhahn_hdf5",
    caption_text=kippenhahn_caption(burn_floor),
    burning_labels=("H burning", "He burning", "C burning", "Ne burning"),
)
    colors = [
        RGBf(1.0, 1.0, 1.0),
        RGBf(0.25, 0.45, 0.75),
        RGBf(0.90, 0.55, 0.20),
        RGBf(0.20, 0.60, 0.30),
        RGBf(0.55, 0.40, 0.70),
    ]
    length(burning_labels) == 5 && push!(colors, RGBf(0.72, 0.48, 0.12))
    length(colors) == length(burning_labels) + 1 || error("Unsupported burning categories")

    fig = Figure(; size=(1900, 1150), fontsize=18)
    ax = Axis(fig[1, 1]; xlabel="Star time to live [yr]", ylabel="Enclosed mass Mᵣ [M☉]")

    heatmap!(
        ax,
        xgrid,
        mass_grid,
        category;
        colormap=colors,
        colorrange=(0, length(burning_labels)),
        interpolate=false,
    )

    contour!(
        ax,
        xgrid,
        mass_grid,
        Float64.(convective);
        levels=[0.5],
        color=RGBf(0.45, 0, 0),
        linewidth=0.6,
        alpha=0.9,
    )
    draw_convective_swirls!(
        ax,
        xgrid,
        mass_grid,
        convective;
        xspan=maximum(xgrid) - minimum(xgrid),
        yspan=maximum(mass_grid) - minimum(mass_grid),
    )

    heatmap!(
        ax,
        xgrid,
        mass_grid,
        Float64.(porous);
        colormap=[RGBAf(0, 0, 0, 0), RGBAf(0.15, 0.15, 0.15, 0.35)],
        colorrange=(0, 1),
        interpolate=false,
    )
    contour!(
        ax,
        xgrid,
        mass_grid,
        Float64.(porous);
        levels=[0.5],
        color=RGBf(0.15, 0.15, 0.15),
        linewidth=0.8,
        linestyle=:dash,
        alpha=0.8,
    )

    if any(inversion)
        heatmap!(
            ax,
            xgrid,
            mass_grid,
            Float64.(inversion);
            colormap=[RGBAf(0, 0, 1, 0), RGBAf(0, 0, 1, 0.20)],
            colorrange=(0, 1),
            interpolate=false,
        )
        contour!(
            ax,
            xgrid,
            mass_grid,
            Float64.(inversion);
            levels=[0.5],
            color=:blue,
            linewidth=0.6,
            alpha=0.7,
        )
    end

    # Porosity reduction is usually only the outermost cell; emphasize it.
    porous_surface = [porous[ix, end] ? surface[ix] : NaN for ix in eachindex(xgrid)]
    lines!(ax, xgrid, porous_surface; color=RGBf(0.15, 0.15, 0.15), linewidth=5, alpha=0.35)

    lines!(ax, xgrid, surface; color=:red, linewidth=2.2, linestyle=:dash)

    # Core boundaries, when they exist.
    age = history["star_age"]
    t_end = maximum(age)
    core_elements = LineElement[]
    core_labels = String[]
    for (name, color, label) in [
        ("he_core_mass", RGBf(0.9, 0.5, 0.0), "He core"),
        ("co_core_mass", RGBf(0.1, 0.6, 0.1), "C/O core"),
        ("one_core_mass", RGBf(0.5, 0.2, 0.6), "O/Ne core"),
    ]
        haskey(history, name) || continue
        values = history[name]
        maximum(values) <= 0 && continue
        ttl = max.(t_end .- age, 1.0)
        lines!(ax, log10.(ttl), values; color=color, linewidth=1.4, linestyle=:dash)
        push!(core_elements, LineElement(; color, linewidth=1.4, linestyle=:dash))
        push!(core_labels, label)
    end

    x_right = minimum(xgrid[.!isnan.(surface)])
    xlims!(ax, maximum(xgrid), x_right)
    ylims!(ax, 0, maximum(mass_grid))
    ax.xticks = 0:1:ceil(Int, maximum(xgrid))
    ax.xtickformat = values -> ["10^$(round(Int, v))" for v in values]

    elements = [
        [PolyElement(; color, strokecolor=:transparent) for color in colors[2:end]]...,
        LineElement(; color=RGBf(0.60, 0, 0), linewidth=1.2),
        PolyElement(;
            color=RGBAf(0.15, 0.15, 0.15, 0.35), strokecolor=RGBf(0.15, 0.15, 0.15)
        ),
        LineElement(; color=:red, linestyle=:dash, linewidth=2),
    ]
    labels = [
        burning_labels...,
        "Convective (swirls)",
        "Porosity reduction",
        "Star boundary",
        core_labels...,
    ]
    append!(elements, core_elements)
    axislegend(ax, elements, labels; position=:rt, framevisible=true, labelsize=14)
    path = joinpath(OUTDIR, output_basename)
    save(path * ".png", fig)
    save(path * ".pdf", fig)
    write_figure_caption(path, caption_text)
    return fig
end

include(joinpath(@__DIR__, "microphysics", "kippenhahn_v2.jl"))
include(joinpath(@__DIR__, "microphysics", "kippenhahn_logT.jl"))

function main()
    mkpath(OUTDIR)
    if "--help" in ARGS
        println("Usage: julia plot_m300_hdf5.jl [stride] [--rho-only]")
        println(
            "Build the microphysics cache first: python3 microphysics/compute_regions.py"
        )
        return nothing
    end
    positional = filter(a -> !startswith(a, "--"), ARGS)
    stride = isempty(positional) ? 2 : parse(Int, first(positional))
    stride > 0 || error("stride must be positive")

    models, profiles = read_profiles_index(joinpath(ROOT, "profiles.index"))
    paths = [joinpath(ROOT, "profile$(p).data") for p in profiles]
    is_h5 = [is_hdf5(p) for p in paths]
    history, _ = read_history(joinpath(ROOT, "history.data"))

    age = history["star_age"]
    center_h1 = history["center_h1"]
    zams_index = findfirst(center_h1 .< 0.699)
    zams_model = if zams_index === nothing
        first(history["model_number"])
    else
        history["model_number"][zams_index]
    end
    last_model = history["model_number"][end]

    iz = nearest_hdf5_profile(models, paths, is_h5, zams_model)
    il = nearest_hdf5_profile(models, paths, is_h5, last_model)
    pz = read_h5_profile(paths[iz])
    pl = read_h5_profile(paths[il])

    @info "ZAMS: profile $(profiles[iz]) (model $(models[iz]))"
    @info "Last: profile $(profiles[il]) (model $(models[il]))"

    plot_rho_t(
        pz,
        pl,
        models[iz],
        models[il],
        header_float(pz, "star_age"),
        header_float(pl, "star_age"),
    )
    @info "wrote $(joinpath(OUTDIR, "M300_logRho_vs_logT_ZAMS_last.png"))"

    "--rho-only" in ARGS && return nothing

    xgrid, mass_grid, category, convective, porous, inversion, surface, hist2, burn_floor = build_kippenhahn(;
        stride=stride
    )
    @info "burning floor = $(burn_floor) erg/g/s"
    plot_kippenhahn(
        xgrid,
        mass_grid,
        category,
        convective,
        porous,
        inversion,
        surface,
        hist2,
        burn_floor,
    )
    @info "wrote $(joinpath(OUTDIR, "M300_kippenhahn_hdf5.png"))"
end

abspath(PROGRAM_FILE) == (@__FILE__) && main()
