#!/usr/bin/env julia
"""Separate M100 Kippenhahn variant with a transparent density-inversion fill."""
module M100DensityInversions

include(joinpath(@__DIR__, "..", "paper_profile_figures.jl"))
using CairoMakie
using HDF5
using SHA
using TOML
using Dates

const P = PaperProfiles
const BASE = normpath(joinpath(@__DIR__, "..", ".."))
const RUN = "100m-ours_reduction"
const ROOT = joinpath(BASE, "archive_hdf5", RUN, "LOGS")
const OUTPUT = joinpath(BASE, "julia_plots", "density_inversions")
const BUILD = joinpath(@__DIR__, "build")
const STEM = "M100_kippenhahn_density_inversions"
const DENSITY_COLOR = RGBf(0.98, 0.70, 0.12)
# Maximum overlay opacity, reduced 30% from the original 0.24 for a sparser,
# less aggressive density-inversion marking.
const DENSITY_ALPHA = 0.168

function mass_edges(centers)
    length(centers) >= 2 || error("Need at least two mass coordinates")
    all(diff(centers) .> 0) || error("Mass coordinates must increase")
    return vcat(
        first(centers), (centers[1:(end - 1)] .+ centers[2:end]) ./ 2, last(centers)
    )
end

"""Fraction of each mass bin covered by native positive-density-gradient intervals."""
function interval_coverage(edges, intervals)
    result = zeros(length(edges) - 1)
    for (lower, upper) in intervals
        upper >= lower || error("Reversed density-inversion mass interval")
        for j in eachindex(result)
            overlap = max(0.0, min(upper, edges[j + 1]) - max(lower, edges[j]))
            result[j] += overlap / (edges[j + 1] - edges[j])
        end
    end
    return clamp.(result, 0.0, 1.0)
end

function native_density_intervals(profile)
    order = sortperm(P.column(profile, "logR"))
    radius = 10.0 .^ P.column(profile, "logR")[order]
    logrho = P.column(profile, "logRho")[order]
    mass = P.column(profile, "mass")[order]
    all(diff(radius) .> 0) || error("Invalid native radial order")
    all(diff(mass) .>= 0) || error("Nonmonotonic enclosed mass")
    segments = P.inversion_intervals(radius, logrho; min_contrast=1e-3, min_edges=2)
    bounds = [(mass[first(s)], mass[last(s)]) for s in segments]
    contrast = maximum((logrho[last(s)] - logrho[first(s)] for s in segments); init=0.0)
    return (; bounds, contrast, surface=last(mass))
end

"""Interpolate coverage in the same log-time coordinate as the base diagram."""
function interpolate_coverage(xs, snapshots, surface, xgrid, masses)
    length(xs) == size(snapshots, 1) == length(surface) || error("Snapshot dimensions")
    all(diff(xs) .> 0) || error("Snapshot time coordinates must increase")
    result = fill(NaN, length(xgrid), length(masses))
    for (i, x) in enumerate(xgrid)
        first(xs) <= x <= last(xs) || continue
        j = min(searchsortedlast(xs, x), length(xs) - 1)
        weight = (x - xs[j]) / (xs[j + 1] - xs[j])
        star_mass = (1 - weight) * surface[j] + weight * surface[j + 1]
        for k in eachindex(masses)
            masses[k] <= star_mass || continue
            result[i, k] = (1 - weight) * snapshots[j, k] + weight * snapshots[j + 1, k]
        end
    end
    return result
end

function build_density_field(grid; root=ROOT)
    models, numbers = P.read_profiles_index(joinpath(root, "profiles.index"))
    final_model = maximum(grid.history["model_number"])
    edges = mass_edges(collect(grid.mass_grid))
    xs = Float64[]
    surfaces = Float64[]
    snapshots = Vector{Float64}[]
    records = NamedTuple[]
    for (model, number) in zip(models, numbers)
        model <= final_model || continue
        path = joinpath(root, "profile$(number).data")
        P.is_hdf5(path) || continue
        profile = P.read_h5_profile(path)
        age = P.header_float(profile, "star_age")
        native = native_density_intervals(profile)
        x = log10(max(maximum(grid.history["star_age"]) - age, 1.0))
        push!(xs, x)
        push!(surfaces, native.surface)
        push!(snapshots, interval_coverage(edges, native.bounds))
        push!(
            records,
            (
                profile=number,
                model=round(Int, P.header_float(profile, "model_number")),
                age_yr=age,
                logtime=x,
                intervals=length(native.bounds),
                contrast_dex=native.contrast,
                inverted_mass_Msun=sum((b - a for (a, b) in native.bounds); init=0.0),
                source_sha256=bytes2hex(sha256(read(path))),
            ),
        )
    end
    order = sortperm(xs)
    field = interpolate_coverage(
        xs[order],
        permutedims(reduce(hcat, snapshots))[order, :],
        surfaces[order],
        grid.xgrid,
        grid.mass_grid,
    )
    return (; field, records)
end

function density_composite(base, fraction)
    alpha = isfinite(fraction) ? DENSITY_ALPHA * clamp(fraction, 0, 1) : 0.0
    return RGBf(
        (1 - alpha) * base.r + alpha * DENSITY_COLOR.r,
        (1 - alpha) * base.g + alpha * DENSITY_COLOR.g,
        (1 - alpha) * base.b + alpha * DENSITY_COLOR.b,
    )
end

function main()
    mkpath(OUTPUT)
    mkpath(BUILD)
    grid = P.build_kippenhahn_v2(; root=ROOT, stride=1, nmass=400, nx=1200)
    density = build_density_field(grid)
    original_caption = read(
        joinpath(BASE, "julia_plots", "M100_kippenhahn_hdf5.caption.md"), String
    )
    caption = original_caption * """

Pale amber shading marks density inversions, defined directly by outwardly
increasing density (dρ/dr > 0). Native contiguous intervals require at least two
consecutive rising radial edges and a total log₁₀ density increase of 0.001 dex.
This diagnostic is separate from a negative temperature gradient. The fill uses
17% maximum opacity (reduced 30% from the original 24%), scaled by each mass
bin's inverted fraction, with linear interpolation between saved structures in
log time. No inversion layer is artificially thickened; very thin main-sequence
envelope layers may be unresolved on the full-star mass axis. Convection,
burning, porosity, and core boundaries retain their original plotting rules.
"""
    basename = joinpath("density_inversions", STEM)
    fig = P.plot_kippenhahn_v2(
        grid; output_basename=basename, caption_text=caption, initial_mass=100
    )
    ax = content(fig[1, 1])
    images = filter(plot -> plot isa CairoMakie.Makie.Image, ax.scene.plots)
    length(images) == 1 || error("Expected one base reaction/mixing image")
    categories = P.display_reaction_categories(grid)
    colors = [
        density_composite(
            P.nuclear_display_color(
                categories[i, j],
                grid.convective_fraction[i, j],
                grid.porosity_fraction[i, j],
            ),
            density.field[i, j],
        ) for i in axes(categories, 1), j in axes(categories, 2)
    ]
    # Update the background image only, keeping every line and annotation above it.
    images[1][3][] = colors
    Legend(
        fig[1, 2],
        [PolyElement(; color=(DENSITY_COLOR, DENSITY_ALPHA), strokecolor=:transparent)],
        ["Density inversion\n(dρ/dr > 0)"];
        valign=:bottom,
        labelsize=12,
        patchsize=(38, 18),
        framevisible=true,
    )
    path = joinpath(OUTPUT, STEM)
    save(path * ".png", fig)
    save(path * ".pdf", fig)
    open(joinpath(BUILD, "native_density_inversions.csv"), "w") do io
        println(io, join(string.(keys(first(density.records))), ","))
        for record in density.records
            println(io, join(string.(values(record)), ","))
        end
    end
    h5open(joinpath(BUILD, "density_inversion_grid.h5"), "w") do h
        h["logtime"] = collect(grid.xgrid)
        h["mass"] = collect(grid.mass_grid)
        h["density_inversion_fraction"] = density.field
        h["surface"] = grid.surface
        HDF5.attributes(h)["criterion"] = "drho/dr > 0; >=2 native edges; >=0.001 dex contrast"
        return HDF5.attributes(h)["max_overlay_alpha"] = DENSITY_ALPHA
    end
    summary = Dict(
        "created_utc" => string(now(UTC)),
        "session" => get(ENV, "OPENCODE_SESSION_ID", "unavailable"),
        "run" => RUN,
        "profiles" => length(density.records),
        "profiles_with_inversions" => count(r -> r.intervals > 0, density.records),
        "maximum_inverted_mass_Msun" =>
            maximum(r.inverted_mass_Msun for r in density.records),
        "maximum_density_contrast_dex" => maximum(r.contrast_dex for r in density.records),
        "alpha" => DENSITY_ALPHA,
        "inputs" => Dict(
            relpath(p, BASE) => bytes2hex(sha256(read(p))) for p in [
                @__FILE__,
                joinpath(BASE, "microphysics", "paper_profile_figures.jl"),
                joinpath(BASE, "microphysics", "kippenhahn_v2.jl"),
                joinpath(BASE, "plot_m300_hdf5.jl"),
                joinpath(ROOT, "history.data"),
                joinpath(ROOT, "profiles.index"),
            ]
        ),
    )
    open(joinpath(BUILD, "summary.toml"), "w") do io
        return TOML.print(io, summary)
    end
    write(
        path * "_meta.md",
        """
# M100 density-inversion Kippenhahn variant

- Session: `$(summary["session"])`; created UTC $(summary["created_utc"]).
- Source run: `$(RUN)`; saved-profile analysis only, no new evolution.
- Generator: `microphysics/density_inversion_variant/plot_m100_density_inversions.jl`.
- The shared plotting sources and previous figure files are not modified.
- The existing `inversion_fraction` in the v2 engine denotes negative `gradT`.
  It is deliberately not used or relabeled as density inversion.
- Density inversions use native radius/density, at least two rising edges and
  0.001 dex total contrast. Mass-bin overlap fractions are interpolated in log time.
- The amber fill is composited into the background at maximum alpha 0.168
  (reduced 30% from 0.24), below all existing annotations, swirls, and boundary
  lines. No physical layer is widened.
- Native diagnostics, profile hashes, numeric grid, and dependency hashes:
  `microphysics/density_inversion_variant/build/`.
- Archive/source/workbook epochs remain subject to the main session's provenance
  audit. This image shows the existing archived M100 sequence only.
""",
    )
    @info "Density-inversion figure written" path summary
    return (; grid, density, fig)
end

end # module

abspath(PROGRAM_FILE) == (@__FILE__) && M100DensityInversions.main()
