#!/usr/bin/env julia
"""Kippenhahn plot with a 20%-height, logarithmic surface-depth strip."""
module M100SurfaceStrip

include(joinpath(@__DIR__, "plot_m100_density_inversions.jl"))
using CairoMakie
using HDF5
using Random
using SHA
using TOML
using Dates

const D = M100DensityInversions
const P = D.P
const BUILD = joinpath(D.BUILD, "surface_strip")
const STEM = "M100_kippenhahn_surface_strip"
const LOGDEPTH_LIMITS = (-8.0, 1.0)

"""Native contiguous flagged cells, expressed as mass below the outermost zone."""
function flagged_depth_intervals(mass, flagged)
    length(mass) == length(flagged) || throw(DimensionMismatch())
    all(diff(mass) .< 0) || error("Expected outer-to-inner native mass ordering")
    intervals = Tuple{Float64,Float64}[]
    first_zone = 0
    for k in 1:length(mass)
        active = k < length(mass) && flagged[k]
        if active && first_zone == 0
            first_zone = k
        elseif !active && first_zone > 0
            push!(intervals, (mass[1] - mass[first_zone], mass[1] - mass[k]))
            first_zone = 0
        end
    end
    return intervals
end

"""Coverage in displayed log-depth bins, preserving the native physical bounds."""
function logdepth_coverage(logedges, intervals)
    lower, upper = 10.0^first(logedges), 10.0^last(logedges)
    logged = Tuple{Float64,Float64}[]
    for (a, b) in intervals
        b >= a >= 0 || error("Invalid surface-depth interval")
        lo, hi = max(a, lower), min(b, upper)
        hi > lo && push!(logged, (log10(lo), log10(hi)))
    end
    return D.interval_coverage(logedges, logged)
end

function time_interpolate(xs, fields, xgrid)
    all(diff(xs) .> 0) || error("Nonmonotonic native time coordinates")
    result = fill(NaN, length(xgrid), size(fields, 2))
    for (i, x) in enumerate(xgrid)
        first(xs) <= x <= last(xs) || continue
        j = min(searchsortedlast(xs, x), length(xs) - 1)
        weight = (x - xs[j]) / (xs[j + 1] - xs[j])
        result[i, :] .= (1 - weight) .* fields[j, :] .+ weight .* fields[j + 1, :]
    end
    return result
end

function build_surface_grid(grid; root=D.ROOT, ndepth=360)
    logdepth = collect(range(LOGDEPTH_LIMITS...; length=ndepth))
    edges = D.mass_edges(logdepth)
    models, numbers = P.read_profiles_index(joinpath(root, "profiles.index"))
    final_model = maximum(grid.history["model_number"])
    t_end = maximum(grid.history["star_age"])
    xs = Float64[]
    conv, porous, inverted = Vector{Float64}[], Vector{Float64}[], Vector{Float64}[]
    records = NamedTuple[]
    for (model, number) in zip(models, numbers)
        model <= final_model || continue
        path = joinpath(root, "profile$(number).data")
        P.is_hdf5(path) || continue
        profile = P.read_h5_profile(path)
        mass = P.column(profile, "mass")
        native = D.native_density_intervals(profile)
        density_depths = [(mass[1] - b, mass[1] - a) for (a, b) in native.bounds]
        cmask = P.column(profile, "mix_type") .== 1
        pmask = abs.(P.column(profile, "extra_opacity_factor") .- 1) .> 1e-6
        push!(conv, logdepth_coverage(edges, flagged_depth_intervals(mass, cmask)))
        push!(porous, logdepth_coverage(edges, flagged_depth_intervals(mass, pmask)))
        push!(inverted, logdepth_coverage(edges, density_depths))
        age = P.header_float(profile, "star_age")
        x = log10(max(t_end - age, 1.0))
        push!(xs, x)
        push!(
            records,
            (
                profile=number,
                model=round(Int, P.header_float(profile, "model_number")),
                age_yr=age,
                logtime=x,
                center_h1=P.header_float(profile, "center_h1"),
                porosity_depth_bins=count(>(0.5), last(porous)),
                inversion_depth_bins=count(>(0.5), last(inverted)),
                source_sha256=bytes2hex(sha256(read(path))),
            ),
        )
    end
    order = sortperm(xs)
    assemble(values) =
        time_interpolate(xs[order], permutedims(reduce(hcat, values))[order, :], grid.xgrid)
    return (;
        logdepth,
        convection=assemble(conv),
        porosity=assemble(porous),
        density=assemble(inverted),
        records,
    )
end

function set_background!(ax, categories, convection, porosity, density)
    images = filter(plot -> plot isa CairoMakie.Makie.Image, ax.scene.plots)
    length(images) == 1 || error("Expected one background image")
    return images[1][3][] = [
        D.density_composite(
            P.nuclear_display_color(categories[i, j], convection[i, j], porosity[i, j]),
            density[i, j],
        ) for i in axes(categories, 1), j in axes(categories, 2)
    ]
end

"""Small region markers using the actual strip viewport, without stretched glyphs."""
function surface_markers!(ax, xgrid, ygrid, field; kind=:porosity, target=240, seed=85)
    mask = field .> 0.5
    cells = findall(mask)
    isempty(cells) && return 0
    viewport = ax.scene.viewport[]
    width, height = Float64.(viewport.widths)
    xspan, yspan = last(xgrid) - first(xgrid), last(ygrid) - first(ygrid)
    rng = MersenneTwister(seed)
    accepted = Tuple{Float64,Float64}[]
    radius = kind == :porosity ? 3.0 : 3.5
    inside(px, py) = begin
        0 <= px <= width && 0 <= py <= height || return false
        i = clamp(round(Int, px / width * (length(xgrid) - 1)) + 1, 1, length(xgrid))
        j = clamp(round(Int, py / height * (length(ygrid) - 1)) + 1, 1, length(ygrid))
        mask[i, j]
    end
    for _ in 1:15000
        length(accepted) >= target && break
        i, j = Tuple(rand(rng, cells))
        px = (i - 1) / (length(xgrid) - 1) * width
        py = (j - 1) / (length(ygrid) - 1) * height
        all(
            inside(px + radius * cos(t), py + radius * sin(t)) for
            t in range(0, 2π; length=16)
        ) || continue
        all((px - a)^2 + (py - b)^2 > (2 * radius + 2)^2 for (a, b) in accepted) || continue
        push!(accepted, (px, py))
        if kind == :porosity
            t = range(-1, 1; length=24)
            gx = px .+ 1.1 .* sin.(3π .* t)
            gy = py .+ radius .* t
            color, alpha = RGBf(0.20, 0.20, 0.20), 0.55
        else
            t = range(0, 3π; length=36)
            rr = radius .* t ./ last(t)
            angle = 2π * rand(rng)
            gx, gy = px .+ rr .* cos.(t .+ angle), py .+ rr .* sin.(t .+ angle)
            color, alpha = RGBf(0.40, 0.40, 0.40), 0.35
        end
        lines!(
            ax,
            first(xgrid) .+ gx ./ width .* xspan,
            first(ygrid) .+ gy ./ height .* yspan;
            color,
            alpha,
            linewidth=0.5,
        )
    end
    return length(accepted)
end

function main(;
    initial_mass=100,
    root=joinpath(D.BASE, "archive_hdf5", "$(initial_mass)m-ours_reduction", "LOGS"),
    output_dir=D.OUTPUT,
    stem="M$(initial_mass)_kippenhahn_surface_strip",
    build=initial_mass == 100 ? BUILD : joinpath(D.BUILD, "surface_strip_M$(initial_mass)"),
)
    mkpath(build)
    mkpath(output_dir)
    grid = P.build_kippenhahn_v2(; root, stride=1, nmass=400, nx=1200)
    density = D.build_density_field(grid; root)
    surface = build_surface_grid(grid; root)
    caption = """
Kippenhahn diagram of the archived initially $(initial_mass)-M☉ porosity model. The upper
strip uses approximately 20% of the plotting height and resolves the outer
envelope on a logarithmic mass-depth coordinate, Δm = M_surface − Mᵣ, from
10⁻⁸ to 10 M☉ below the outermost saved zone. The lower 80% retains the full-star
enclosed-mass diagram. Both panels use the same time coordinate, measured before
the final history model; this endpoint is not a predicted stellar death time.

Light-gray convection, darker gray porosity, and pale amber density inversions
use the same colors in both panels. Swirls mark convection and short snakes
mark porosity. Porosity requires |fκ − 1| > 10⁻⁶. Density inversions are measured
directly from outwardly increasing density, requiring at least two rising native
edges and 0.001 dex total contrast. The strip is built from native zone intervals,
not magnified from the coarse full-star grid; fractional coverage is calculated
in its logarithmic depth bins. Coverage is interpolated between saved structures
in log time, without extrapolation or artificial widening of physical layers.

The main panel retains the existing 5%-of-surface-luminosity reaction-channel
selection, 99%-positive-power intervals, convection, core-boundary curves, and
surface curve. The upper strip displays envelope convection, porosity, and
density inversion only. The strip resolves native layers too thin to appear
on the full-star mass grid; absent native regions remain blank. Sparse late profiles limit the temporal
interpretation of interpolated features.
"""
    fig = P.plot_kippenhahn_v2(
        grid;
        output_basename=relpath(
            joinpath(output_dir, stem), joinpath(D.BASE, "julia_plots")
        ),
        caption_text=caption,
        initial_mass,
    )
    ax = content(fig[1, 1])
    set_background!(
        ax,
        P.display_reaction_categories(grid),
        grid.convective_fraction,
        grid.porosity_fraction,
        density.field,
    )
    fig[2, 1] = ax
    for legend in filter(block -> block isa Legend, fig.content)
        fig[1:2, 2] = legend
    end
    strip = Axis(
        fig[1, 1];
        ylabel="Mass below surface [M☉]",
        yreversed=true,
        xgridvisible=false,
        ygridvisible=false,
    )
    blank = zeros(Int, size(surface.convection))
    P.draw_reaction_category_image!(
        strip, grid.xgrid, surface.logdepth, blank, surface.convection, surface.porosity
    )
    set_background!(strip, blank, surface.convection, surface.porosity, surface.density)
    contour!(
        strip,
        grid.xgrid,
        surface.logdepth,
        surface.porosity;
        levels=[0.5],
        color=(:gray20, 0.55),
        linestyle=:dash,
        linewidth=0.6,
    )
    contour!(
        strip,
        grid.xgrid,
        surface.logdepth,
        surface.convection;
        levels=[0.5],
        color=(:gray45, 0.4),
        linewidth=0.5,
    )
    strip.yticks = ([-8.0, -5.0, -2.0, 1.0], ["10⁻⁸", "10⁻⁵", "10⁻²", "10¹"])
    ylims!(strip, last(LOGDEPTH_LIMITS), first(LOGDEPTH_LIMITS))
    linkxaxes!(strip, ax)
    # Linking numerical limits does not link Makie's axis-direction flags.
    strip.xreversed = true
    ax.xreversed = true
    supported = findall(isfinite, grid.surface)
    xlims!(ax, maximum(grid.xgrid), minimum(grid.xgrid[supported]))
    hidexdecorations!(strip)
    rowsize!(fig.layout, 1, Relative(0.2))
    rowsize!(fig.layout, 2, Relative(0.8))
    rowgap!(fig.layout, 8)
    resize!(fig.scene, (1900, 1450))
    zams = findfirst(grid.history["center_h1"] .< 0.699)
    if !isnothing(zams)
        zx = log10(
            max(maximum(grid.history["star_age"]) - grid.history["star_age"][zams], 1.0)
        )
        vlines!(strip, [zx]; color=(:black, 0.65), linestyle=:dot, linewidth=1)
    end
    Legend(
        fig[1:2, 2],
        [PolyElement(; color=(D.DENSITY_COLOR, D.DENSITY_ALPHA), strokecolor=:transparent)],
        ["Density inversion\n(dρ/dr > 0)"];
        valign=:bottom,
        labelsize=12,
        patchsize=(38, 18),
        framevisible=true,
    )
    markers = Dict(
        "porosity" =>
            surface_markers!(strip, grid.xgrid, surface.logdepth, surface.porosity),
        "convection" => surface_markers!(
            strip,
            grid.xgrid,
            surface.logdepth,
            surface.convection;
            kind=:convection,
            target=180,
            seed=41,
        ),
    )
    path = joinpath(output_dir, stem)
    save(path * ".png", fig)
    save(path * ".pdf", fig)
    @assert strip.xreversed[] && ax.xreversed[] && strip.yreversed[]
    @assert strip.finallimits[].origin[1] == ax.finallimits[].origin[1]
    @assert strip.finallimits[].widths[1] == ax.finallimits[].widths[1]
    h5open(joinpath(build, "surface_grid.h5"), "w") do h
        h["logtime"] = collect(grid.xgrid)
        h["log_mass_depth_Msun"] = surface.logdepth
        h["convective_fraction"] = surface.convection
        h["porosity_fraction"] = surface.porosity
        h["density_inversion_fraction"] = surface.density
        h["full_mass_grid"] = collect(grid.mass_grid)
        h["full_density_inversion_fraction"] = density.field
        h["full_surface"] = grid.surface
        return HDF5.attributes(h)["run"] = basename(dirname(root))
    end
    open(joinpath(build, "native_surface_samples.csv"), "w") do io
        println(io, join(string.(keys(first(surface.records))), ","))
        for record in surface.records
            println(io, join(string.(values(record)), ","))
        end
    end
    strip_height = strip.scene.viewport[].widths[2]
    mass_height = ax.scene.viewport[].widths[2]
    metadata = Dict(
        "session" => get(ENV, "OPENCODE_SESSION_ID", "unavailable"),
        "created_utc" => string(now(UTC)),
        "run" => basename(dirname(root)),
        "initial_mass_Msun" => initial_mass,
        "output_basename" => relpath(path, D.BASE),
        "surface_height_fraction" => strip_height / (strip_height + mass_height),
        "surface_height_px" => strip_height,
        "surface_x_reversed" => strip.xreversed[],
        "main_x_reversed" => ax.xreversed[],
        "surface_y_reversed" => strip.yreversed[],
        "surface_logtime_limits" => [
            strip.finallimits[].origin[1],
            strip.finallimits[].origin[1] + strip.finallimits[].widths[1],
        ],
        "main_logtime_limits" => [
            ax.finallimits[].origin[1],
            ax.finallimits[].origin[1] + ax.finallimits[].widths[1],
        ],
        "main_height_px" => mass_height,
        "log_mass_depth_limits_Msun" => collect(LOGDEPTH_LIMITS),
        "native_profiles" => length(surface.records),
        "surface_markers" => markers,
        "inputs" => Dict(
            relpath(p, D.BASE) => bytes2hex(sha256(read(p))) for p in [
                @__FILE__,
                joinpath(@__DIR__, "plot_m100_density_inversions.jl"),
                joinpath(D.BASE, "microphysics", "kippenhahn_v2.jl"),
                joinpath(D.BASE, "microphysics", "paper_profile_figures.jl"),
                joinpath(D.BASE, "plot_m300_hdf5.jl"),
                joinpath(root, "history.data"),
                joinpath(root, "profiles.index"),
            ]
        ),
    )
    open(joinpath(build, "summary.toml"), "w") do io
        return TOML.print(io, metadata)
    end
    write(
        path * "_meta.md",
        """
# M$(initial_mass) Kippenhahn with logarithmic surface strip

- Session: `$(metadata["session"])`; UTC $(metadata["created_utc"]).
- Generator: `microphysics/density_inversion_variant/plot_m100_surface_strip.jl`.
- Saved archived run `$(metadata["run"])`; HDF5-only profile analysis, no new evolution.
- Current-source association confirmed by the author:
  `https://github.com/ofekzaza/mesa-opacity-version-2026`,
  commit `23d39620eb7dd20d3a7fd3169fe029327cde9917`.
- Actual panel viewport heights: surface $(strip_height) px, main $(mass_height) px;
  surface fraction $(metadata["surface_height_fraction"]).
- The upper ordinate is log₁₀[(M_surface − Mᵣ)/M☉], increasing inward, not enclosed
  mass. Native convection, porosity and density-inversion intervals are projected
  directly onto it. Its displayed range is 10⁻⁸–10 M☉ below the outermost zone.
- Full-star data/selection rules are unchanged from the previous variant.
- Native diagnostics, numeric grids, source hashes and validation: `$(relpath(build, D.BASE))`.
- All earlier figures and shared plotting sources are preserved.
""",
    )
    @info "Surface-strip figure written" path metadata
    return (; grid, density, surface, fig, strip, ax)
end

end

if abspath(PROGRAM_FILE) == (@__FILE__)
    if isempty(ARGS)
        M100SurfaceStrip.main()
    else
        for mass in parse.(Int, ARGS)
            mass in (20, 100) || error("Supported masses: 20, 100")
            M100SurfaceStrip.main(;
                initial_mass=mass,
                output_dir=joinpath(M100SurfaceStrip.D.OUTPUT, "surface_strip_20_100"),
                build=joinpath(M100SurfaceStrip.D.BUILD, "surface_strip_M$(mass)"),
            )
            GC.gc()
        end
    end
end
