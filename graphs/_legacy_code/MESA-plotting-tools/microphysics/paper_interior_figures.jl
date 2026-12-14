# Paper figures F8 and F9: paired Kippenhahn diagrams over a common
# core-hydrogen-burning interval, and central core thermodynamics.
#
# Run from the workspace root:
#   julia --startup-file=no microphysics/paper_interior_figures.jl [--f8|--f9]
#
# All stellar profiles are HDF5. The preserved ASCII restart checkpoints are
# never opened as profile data. Nothing here re-runs MESA and no archived input
# is modified. Outputs are written to julia_plots/paper_v2 and
# microphysics/build/paper_v2/interior; the earlier paper/ directories are left
# untouched.

using Dates
using Printf
using SHA
using TOML

const PAPER_ROOT = normpath(joinpath(@__DIR__, ".."))
const PAPER_FIGURE_DIR = joinpath(PAPER_ROOT, "julia_plots", "paper_v2")
const PAPER_BUILD_DIR = joinpath(@__DIR__, "build", "paper_v2", "interior")

# Current author-supplied inputs. The source manifest is the pinned snapshot of
# https://github.com/ofekzaza/mesa-opacity-version-2026; the workbook values are
# the read-only export of runs_summary.xlsx. Both are local, immutable inputs
# for this figure pass.
const SOURCE_REPO = "https://github.com/ofekzaza/mesa-opacity-version-2026"
const SOURCE_COMMIT = "23d39620eb7dd20d3a7fd3169fe029327cde9917"
const SOURCE_AUDIT_DIR = joinpath(PAPER_ROOT, "source_audit_20261118")
const SOURCE_MANIFEST_PATH = joinpath(SOURCE_AUDIT_DIR, "source_manifest.json")
const WORKBOOK_PATH = joinpath(PAPER_ROOT, "runs_summary.xlsx")
const WORKBOOK_VALUES_PATH = joinpath(SOURCE_AUDIT_DIR, "workbook_values.json")
const WORKBOOK_SHA256 = "936f09081c0ca1d4319437e586da7c61c5eddafe4c540b9c9e047004ec55abf4"

# Readers, reaction-channel inventory, the v2 Kippenhahn primitives, and the
# CairoMakie helpers. The M300 driver guards its main function, so including it
# only defines functions and constants. It also includes rhot_plot.jl (and
# figure_captions.jl), kippenhahn_v2.jl, and kippenhahn_logT.jl.
include(joinpath(PAPER_ROOT, "plot_m300_hdf5.jl"))

const F8_RUNS = ["100m-ours_reduction", "100m-supereduction_a=2_reduction"]
const F8_LABELS = ["(a) Porosity", "(b) Implicit reduction"]
const F8_HC_HIGH = 0.65
const F8_HC_LOW = 0.10
const F8_NPHASE = 261
const F8_NMASS = 400

const F9_MASSES = [10, 30, 80, 100, 300]
const F9_RUNS = ["$(m)m-ours_reduction" for m in F9_MASSES]
const F9_LATE_TTL_MAX = 5000.0
const M100_ENDPOINT_PROFILE = joinpath(
    PAPER_ROOT,
    "microphysics",
    "build",
    "paper_v2",
    "full_profiles",
    "100m-ours_reduction",
    "profile1392.data.h5",
)

# ---------------------------------------------------------------------------
# Small, testable helpers
# ---------------------------------------------------------------------------

"""
Read one trimmed-profile header without touching `data_vals`.
"""
function read_profile_header(path)
    return h5open(path, "r") do h5
        names = String.(read(h5["header_names"]))
        values = String.(read(h5["header_values"]))
        return Dict(zip(names, values))
    end
end

function header_number(header, name; default=NaN)
    haskey(header, name) || return default
    return parse(Float64, header[name])
end

file_sha256(path) = bytes2hex(SHA.sha256(read(path)))

"""
One regular-grid record from the read-only workbook export. The export stores
each record as a short JSON object; the six leading strings are folder, start,
stop, duration, termination code, and status.
"""
function workbook_record(folder; path=WORKBOOK_VALUES_PATH)
    isfile(path) || error("Workbook export not found: $path")
    text = read(path, String)
    match = findfirst("\"$folder\"", text)
    isnothing(match) && error("Folder $folder is absent from $path")
    block = text[first(match):min(lastindex(text), first(match) + 600)]
    fields = [String(only(m.captures)) for m in eachmatch(r"\"([^\"]*)\"", block)]
    length(fields) >= 6 || error("Incomplete workbook record for $folder")
    return (
        folder=fields[1],
        start=fields[2],
        stop=fields[3],
        duration=fields[4],
        termination=fields[5],
        status=fields[6],
    )
end

convective_mask(mix_type) = mix_type .== 1

"""
Porosity mask used by the v2 Kippenhahn display: the saved multiplier differs
from unity by more than `tolerance` (strictly).
"""
function porosity_mask(factor; tolerance=1e-6)
    return abs.(factor .- 1.0) .> tolerance
end

"""
Age at which the central hydrogen mass fraction linearly crosses `target`.
`ages` must increase and `h1` must not increase. Returns `NaN` when `target`
lies outside the saved range; no value is extrapolated.
"""
function central_hydrogen_age(ages, h1, target)
    length(ages) == length(h1) || throw(DimensionMismatch("age and X_H inventories"))
    length(ages) >= 2 || error("At least two history rows are required")
    issorted(ages) || error("history ages must be nondecreasing")
    all(diff(h1) .<= 0) || error("central X_H must be nonincreasing")
    (target > first(h1) || target < last(h1)) && return NaN
    j = findlast(x -> x >= target, h1)
    isnothing(j) && return NaN
    j >= length(h1) && return Float64(ages[end])
    h0, h1v = h1[j], h1[j + 1]
    h0 == h1v && return Float64(ages[j])
    f = (h0 - target) / (h0 - h1v)
    return Float64(ages[j] + f * (ages[j + 1] - ages[j]))
end

"""
Bracketing snapshot indices and log-time weights for a monotone increasing
phase coordinate. Targets must lie inside the sampled range.
"""
function phase_column_weights(coordinates, targets)
    length(coordinates) >= 2 || error("At least two snapshots are required")
    issorted(coordinates) || error("phase coordinates must be sorted")
    lower, upper = first(coordinates), last(coordinates)
    any(t -> t < lower || t > upper, targets) &&
        error("phase target outside the sampled coordinate range")
    indices = Vector{Int}(undef, length(targets))
    fractions = Vector{Float64}(undef, length(targets))
    for (k, t) in enumerate(targets)
        j = searchsortedlast(coordinates, t)
        if j >= length(coordinates)
            j = length(coordinates) - 1
            fractions[k] = 1.0
        elseif j == 0
            j = 1
            fractions[k] = 0.0
        else
            span = coordinates[j + 1] - coordinates[j]
            fractions[k] = span > 0 ? (t - coordinates[j]) / span : 0.0
        end
        indices[k] = j
    end
    return indices, fractions
end

"""
Linear interpolation of `values(ages)` at `target`; returns `NaN` outside the
saved age range.
"""
function interpolate_history(ages, values, target)
    length(ages) == length(values) || throw(DimensionMismatch("history columns"))
    issorted(ages) || error("history ages must be nondecreasing")
    (target < first(ages) || target > last(ages)) && return NaN
    j = searchsortedlast(ages, target)
    j <= 0 && return Float64(values[1])
    j >= length(ages) && return Float64(values[end])
    a, b = ages[j], ages[j + 1]
    b == a && return Float64(values[j])
    f = (target - a) / (b - a)
    return Float64((1 - f) * values[j] + f * values[j + 1])
end

"""
Interpolate a value that may be missing (`NaN`). A single finite neighbour is
kept; two missing neighbours stay missing. This is the rule the v2 grid uses
for temperature when a mass row is outside the star at one time.
"""
@inline function interpolate_present(a, b, f)
    if isfinite(a) && isfinite(b)
        return (1 - f) * a + f * b
    elseif isfinite(a)
        return a
    elseif isfinite(b)
        return b
    else
        return NaN
    end
end

"""
Full-column history reader. The shared `read_history` keeps only a small set of
columns, while these figures need central T, rho, and composition histories.
"""
function read_history_columns(path, wanted)
    lines = readlines(path)
    names = split(lines[6])
    index = Dict(name => i for (i, name) in enumerate(names))
    missing = filter(name -> !haskey(index, name), wanted)
    isempty(missing) || error("history lacks $(join(missing, ", "))")
    use = [index[name] for name in wanted]
    model_column = index["model_number"]
    rows = Vector{Vector{Float64}}()
    for line in lines[7:end]
        isempty(strip(line)) && continue
        parts = split(line)
        push!(rows, [parse(Float64, parts[j]) for j in use])
    end
    # Keep the last occurrence of each model number (restart bookkeeping).
    last_row = Dict{Float64,Int}()
    for (i, row) in enumerate(rows)
        last_row[row[model_column]] = i
    end
    order = sort(collect(values(last_row)); by=i -> rows[i][model_column])
    data = Matrix{Float64}(undef, length(order), length(wanted))
    for (k, i) in enumerate(order)
        data[k, :] = rows[i]
    end
    return Dict(name => view(data, :, j) for (j, name) in enumerate(wanted)), data
end

# ---------------------------------------------------------------------------
# F8: phase-limited paired Kippenhahn grid
# ---------------------------------------------------------------------------

"""
Central X(H) from a profile header, falling back to the history row with the
same model number when the header value is absent.
"""
function profile_center_h1(header, history, model)
    hc = header_number(header, "center_h1")
    isfinite(hc) && return hc
    ih = findfirst(==(Float64(model)), collect(history["model_number"]))
    isnothing(ih) && error("No central X_H header or matching history row for model $model")
    return Float64(history["center_h1"][ih])
end

"""
Count native HDF5 and skipped non-HDF5 entries in a run's profile index. The
non-HDF5 entries are preserved ASCII restart checkpoints; they are never read
as profile data.
"""
function profile_index_format_counts(root)
    _, profiles = read_profiles_index(joinpath(root, "profiles.index"))
    native = count(p -> is_hdf5(joinpath(root, "profile$(p).data")), profiles)
    return (; total=length(profiles), hdf5=native, non_hdf5=length(profiles) - native)
end

function phase_snapshot_catalog(root; hc_high=F8_HC_HIGH, hc_low=F8_HC_LOW, margin=0.03)
    history, _ = read_history_columns(
        joinpath(root, "history.data"),
        ["model_number", "star_age", "star_mass", "he_core_mass", "center_h1"],
    )
    final_model = maximum(history["model_number"])
    models, profiles = read_profiles_index(joinpath(root, "profiles.index"))
    records = NamedTuple[]
    for (model, number) in zip(models, profiles)
        model <= final_model || continue
        path = joinpath(root, "profile$(number).data")
        is_hdf5(path) || continue
        header = read_profile_header(path)
        hc = profile_center_h1(header, history, model)
        (hc_low - margin <= hc <= hc_high + margin) || continue
        push!(records, (; path, number, model, hc, age=header_number(header, "star_age")))
    end
    sort!(records; by=r -> r.age)
    length(records) >= 2 || error("Fewer than two in-phase HDF5 profiles in $root")
    maximum(r.hc for r in records) >= hc_high ||
        error("Run does not reach central X_H = $hc_high")
    minimum(r.hc for r in records) <= hc_low ||
        error("Run does not reach central X_H = $hc_low")
    all(diff([r.hc for r in records]) .<= 1e-12) || error("Central X_H is not monotone within the selected phase")
    return records, history
end

"""
Build a v2-rule Kippenhahn grid limited to a central-hydrogen interval and
resampled onto evenly spaced central X_H columns (ascending, so the plotting
axis must be reversed).

The per-snapshot quantities follow `build_kippenhahn_v2`: 24 separate positive
reaction channels, 99% production intervals, convection from `mix_type == 1`,
porosity from `abs(extra_opacity_factor - 1) > 1e-6`, and the same 3x3 smoothing.
Snapshots are interpolated linearly in log10(time-to-endpoint) at the time where
the bracketing snapshots cross the requested central X_H. No extrapolation is
performed and sub-grid zones are not filled.
"""
function build_phase_grid(
    root;
    hc_high=F8_HC_HIGH,
    hc_low=F8_HC_LOW,
    nphase=F8_NPHASE,
    nmass=F8_NMASS,
    burn_floor=1e-4,
    channels=REACTION_CHANNELS,
)
    records, history = phase_snapshot_catalog(root; hc_high, hc_low)
    t_end = maximum(history["star_age"])
    ns = length(records)
    nch = length(channels)
    mass_grid = collect(range(0.0, maximum(history["star_mass"]); length=nmass))

    snap_heat = zeros(Float32, ns, nmass, nch)
    snap_rates = zeros(Float32, ns, nmass, nch)
    snap_logeps = fill(-Inf32, ns, nmass)
    snap_logT = fill(NaN32, ns, nmass)
    snap_conv = zeros(Float64, ns, nmass)
    snap_por = zeros(Float64, ns, nmass)
    snap_inv = zeros(Float64, ns, nmass)
    snap_surface = fill(NaN, ns)
    snap_surface_logT = fill(NaN, ns)
    snap_por_inner = fill(NaN, ns)
    snap_por_rmin = fill(NaN, ns)
    snap_por_rmax = fill(NaN, ns)
    snap_por_active = falses(ns)
    snap_boundary_inner = fill(NaN, ns, nch)
    snap_boundary_outer = fill(NaN, ns, nch)
    snap_channel_luminosity = zeros(Float64, ns, nch)
    snap_luminosity = fill(NaN, ns)

    @info "F8 phase grid: reading $ns HDF5 profiles from $(basename(dirname(root)))"
    for (s, record) in enumerate(records)
        profile = read_h5_profile(record.path)
        mass = column(profile, "mass")
        dm = column(profile, "dm")
        logT = column(profile, "logT")
        logR = column(profile, "logR")
        eps = max.(column(profile, "eps_nuc"), 0.0)
        rates = reaction_power_matrix(profile; channels)
        fractions = rates ./ max.(eps, 1e-300)
        mass_asc = reverse(mass)
        dm_asc = reverse(dm)
        conv = convective_mask(column(profile, "mix_type"))
        por = porosity_mask(column(profile, "extra_opacity_factor"))
        inv = column(profile, "gradT") .< 0
        snap_surface[s] = mass[1]
        snap_surface_logT[s] = logT[1]
        snap_luminosity[s] =
            header_float(profile, "photosphere_L") * header_float(profile, "lsun")
        snap_luminosity[s] > 0 || error("Invalid surface luminosity in $(record.path)")
        if any(por)
            snap_por_active[s] = true
            snap_por_inner[s] = minimum(mass[por])
            snap_por_rmin[s] = 10^minimum(logR[por])
            snap_por_rmax[s] = 10^maximum(logR[por])
        end
        for k in 1:nch
            rate_asc = reverse(view(rates, :, k))
            lower, upper = mass_weighted_interval(mass_asc, dm_asc, rate_asc)
            if lower < 0.02 * mass[1]
                lower = 0.0
                upper = cumulative_mass_boundary(mass_asc, dm_asc, rate_asc; fraction=0.99)
            end
            snap_boundary_inner[s, k] = lower
            snap_boundary_outer[s, k] = upper
            snap_channel_luminosity[s, k] = sum(max.(rate_asc, 0.0) .* dm_asc)
        end
        for k in 1:(length(mass) - 1)
            m_inner = mass[k + 1]
            m_outer = mass[k]
            lo = searchsortedfirst(mass_grid, m_inner)
            hi = searchsortedlast(mass_grid, m_outer)
            lo > hi && continue
            _bin_zone_values!(view(snap_heat, s, :, :), lo, hi, fractions[k, :])
            _bin_zone_values!(view(snap_rates, s, :, :), lo, hi, max.(rates[k, :], 0))
            snap_logeps[s, lo:hi] .= eps[k] > 0 ? log10(eps[k]) : -Inf32
            snap_logT[s, lo:hi] .= logT[k]
            snap_conv[s, lo:hi] .= conv[k]
            snap_por[s, lo:hi] .= por[k]
            snap_inv[s, lo:hi] .= inv[k]
        end
        # The archived innermost coordinate is a zone center slightly above
        # zero mass; extend that zone to the center, as in the v2 builder.
        snap_heat[s, 1, :] .= fractions[end, :]
        snap_rates[s, 1, :] .= max.(rates[end, :], 0)
        snap_logeps[s, 1] = eps[end] > 0 ? log10(eps[end]) : -Inf32
        snap_logT[s, 1] = logT[end]
        snap_conv[s, 1] = conv[end]
        snap_por[s, 1] = por[end]
        snap_inv[s, 1] = inv[end]
    end

    hc = [r.hc for r in records]
    ages = [r.age for r in records]
    order = sortperm(hc)

    targets = collect(range(hc_low, hc_high; length=nphase))
    indices, weights = phase_column_weights(hc[order], targets)

    heat = fill(NaN32, nphase, nmass, nch)
    reaction_rates = fill(NaN32, nphase, nmass, nch)
    logeps = fill(-Inf32, nphase, nmass)
    logT_field = fill(NaN32, nphase, nmass)
    conv_frac = zeros(Float64, nphase, nmass)
    por_frac = zeros(Float64, nphase, nmass)
    inv_frac = zeros(Float64, nphase, nmass)
    surface = fill(NaN, nphase)
    surface_logT = fill(NaN, nphase)
    boundary_inner = fill(NaN, nphase, nch)
    boundary_outer = fill(NaN, nphase, nch)
    reaction_luminosity = fill(NaN, nphase, nch)
    stellar_luminosity = fill(NaN, nphase)
    porous_inner = fill(NaN, nphase)
    porous_rmin = fill(NaN, nphase)
    porous_rmax = fill(NaN, nphase)
    target_age = fill(NaN, nphase)
    porous_active = falses(nphase)

    for k in 1:nphase
        a = order[indices[k]]
        b = order[min(indices[k] + 1, ns)]
        f = weights[k]
        for j in 1:nmass, c in 1:nch
            heat[k, j, c] = (1 - f) * snap_heat[a, j, c] + f * snap_heat[b, j, c]
            reaction_rates[k, j, c] =
                (1 - f) * snap_rates[a, j, c] + f * snap_rates[b, j, c]
        end
        logeps[k, :] .= (1 - f) .* snap_logeps[a, :] .+ f .* snap_logeps[b, :]
        for j in 1:nmass
            logT_field[k, j] = interpolate_present(snap_logT[a, j], snap_logT[b, j], f)
        end
        conv_frac[k, :] .= (1 - f) .* snap_conv[a, :] .+ f .* snap_conv[b, :]
        por_frac[k, :] .= (1 - f) .* snap_por[a, :] .+ f .* snap_por[b, :]
        inv_frac[k, :] .= (1 - f) .* snap_inv[a, :] .+ f .* snap_inv[b, :]
        surface[k] = (1 - f) * snap_surface[a] + f * snap_surface[b]
        surface_logT[k] = (1 - f) * snap_surface_logT[a] + f * snap_surface_logT[b]
        stellar_luminosity[k] = (1 - f) * snap_luminosity[a] + f * snap_luminosity[b]
        porous_inner[k] = interpolate_present(snap_por_inner[a], snap_por_inner[b], f)
        porous_rmin[k] = interpolate_present(snap_por_rmin[a], snap_por_rmin[b], f)
        porous_rmax[k] = interpolate_present(snap_por_rmax[a], snap_por_rmax[b], f)
        porous_active[k] = snap_por_active[a] || snap_por_active[b]
        xa = log10(max(t_end - ages[a], 1.0))
        xb = log10(max(t_end - ages[b], 1.0))
        target_age[k] = t_end - 10^((1 - f) * xa + f * xb)
        for c in 1:nch
            boundary_inner[k, c] = interpolate_present(
                snap_boundary_inner[a, c], snap_boundary_inner[b, c], f
            )
            boundary_outer[k, c] = interpolate_present(
                snap_boundary_outer[a, c], snap_boundary_outer[b, c], f
            )
            reaction_luminosity[k, c] =
                (1 - f) * snap_channel_luminosity[a, c] + f * snap_channel_luminosity[b, c]
        end
    end

    conv_frac .= smooth_fraction_field(conv_frac)
    por_frac .= smooth_fraction_field(por_frac)
    inv_frac .= smooth_fraction_field(inv_frac)
    for k in eachindex(targets)
        isfinite(surface[k]) || continue
        outside = mass_grid .> surface[k]
        conv_frac[k, outside] .= NaN
        por_frac[k, outside] .= NaN
        inv_frac[k, outside] .= NaN
        logT_field[k, outside] .= NaN
    end

    burning = isfinite.(logeps) .& (logeps .>= log10(burn_floor))
    category = zeros(Int, nphase, nmass)
    for j in 1:nmass, k in 1:nphase
        burning[k, j] || continue
        category[k, j] = argmax(view(heat, k, j, :))
    end

    history_age = collect(history["star_age"])
    he_core_mass = [
        interpolate_history(history_age, collect(history["he_core_mass"]), t) for
        t in target_age
    ]

    return (
        xgrid=targets,
        mass_grid=mass_grid,
        heat=heat,
        reaction_rates=reaction_rates,
        logeps=logeps,
        logT=logT_field,
        burning=burning,
        category=category,
        he_core_mass=he_core_mass,
        convective_fraction=conv_frac,
        porosity_fraction=por_frac,
        inversion_fraction=inv_frac,
        surface=surface,
        surface_logT=surface_logT,
        boundary99_inner=boundary_inner,
        boundary99_outer=boundary_outer,
        reaction_luminosity=reaction_luminosity,
        stellar_luminosity=stellar_luminosity,
        porous_inner=porous_inner,
        porous_rmin=porous_rmin,
        porous_rmax=porous_rmax,
        porous_active=porous_active,
        target_age=target_age,
        channels=collect(channels),
        hc_low=hc_low,
        hc_high=hc_high,
        burn_floor=burn_floor,
        records=records,
        t_end=t_end,
        history=history,
    )
end

# ---------------------------------------------------------------------------
# F8 figure
# ---------------------------------------------------------------------------

function plot_f8_pair(panels; output_basename="F8_kippenhahn_pair_M100", caption_text="")
    mkpath(PAPER_FIGURE_DIR)
    fig = Figure(; size=(1950, 2250), fontsize=18)
    axes = [Axis(fig[row, 1]; ylabel="Enclosed mass Mᵣ [M☉]") for row in 1:length(panels)]
    ymax = maximum(maximum(panel.grid.mass_grid) for panel in panels)
    present = Int[]

    for (row, panel) in enumerate(panels)
        ax = axes[row]
        grid = panel.grid
        categories = display_reaction_categories(grid)
        append!(present, filter(>(0), vec(categories)))
        conv = grid.convective_fraction
        por = grid.porosity_fraction
        draw_reaction_category_image!(ax, grid.xgrid, grid.mass_grid, categories, conv, por)
        contour!(
            ax,
            grid.xgrid,
            grid.mass_grid,
            conv;
            levels=[0.5],
            color=(:gray45, 0.45),
            linewidth=0.6,
        )
        draw_convective_swirls!(
            ax,
            grid.xgrid,
            grid.mass_grid,
            conv .> 0.5;
            xspan=maximum(grid.xgrid) - minimum(grid.xgrid),
            yspan=maximum(grid.mass_grid) - minimum(grid.mass_grid),
            color=RGBf(0.40, 0.40, 0.40),
            alpha=0.35,
            linewidth=0.55,
            target=1800,
        )
        if any(>(0.5), filter(isfinite, por))
            contour!(
                ax,
                grid.xgrid,
                grid.mass_grid,
                por;
                levels=[0.5],
                color=(:gray20, 0.65),
                linewidth=0.7,
                linestyle=:dash,
            )
            draw_porosity_snakes!(ax, grid.xgrid, grid.mass_grid, por)
        end
        # The saved multiplier is active only in the outermost ~10^-3 M☉ here,
        # below one mass-grid row. Mark that layer with a dark underlay instead
        # of exaggerating a filled region.
        active = findall(isfinite, grid.porous_inner)
        if !isempty(active)
            lines!(
                ax,
                grid.xgrid[active],
                grid.porous_inner[active];
                color=RGBf(0.22, 0.22, 0.22),
                linewidth=3.6,
                alpha=0.55,
            )
        end
        lines!(ax, grid.xgrid, grid.surface; color=:red, linewidth=1.9, linestyle=:dash)
        visible = findall(isfinite, grid.surface)
        label_reaction_regions!(
            ax, grid.xgrid[visible], grid.mass_grid, categories[visible, :], unique(present)
        )
        xlims!(ax, F8_HC_HIGH, F8_HC_LOW)
        ylims!(ax, 0, ymax)
        ax.yticks = 0:20:ceil(Int, ymax)
        ax.xticks = 0.1:0.1:0.6
        ax.xtickformat = values -> [@sprintf("%.1f", v) for v in values]
        text!(
            ax,
            F8_HC_HIGH - 0.004,
            0.90 * ymax;
            text=panel.label,
            fontsize=15,
            color=(:gray20, 1.0),
            align=(:left, :center),
        )
        row > 1 && (ax.xlabel = "Central hydrogen mass fraction X_H (decreasing →)")
    end
    axes[1].xlabel = ""
    hidexdecorations!(axes[1]; grid=false)
    linkxaxes!(axes...)

    elements = Any[]
    labels = String[]
    reaction_elements, reaction_labels = reaction_legend_elements(
        sort(unique(filter(>(0), present)))
    )
    append!(elements, reaction_elements)
    append!(labels, reaction_labels)
    push!(
        elements, PolyElement(; color=nuclear_display_color(0, 1, 0), strokecolor=:gray45)
    )
    push!(labels, "Convection (swirls)")
    push!(elements, LineElement(; color=RGBf(0.22, 0.22, 0.22), linewidth=3.6, alpha=0.55))
    push!(labels, "Porosity in outermost zones")
    push!(elements, LineElement(; color=:red, linestyle=:dash, linewidth=1.9))
    push!(labels, "Stellar surface")
    Legend(
        fig[3, 1],
        elements,
        labels,
        "Clear | Conv. | Porous";
        orientation=:horizontal,
        nbanks=4,
        framevisible=true,
        labelsize=13,
        patchsize=(60, 18),
        titlesize=14,
    )

    path = joinpath(PAPER_FIGURE_DIR, output_basename)
    save(path * ".png", fig)
    save(path * ".pdf", fig)
    isempty(caption_text) || write_figure_caption(path, caption_text)
    return fig
end

function f8_panels(; nphase=F8_NPHASE, nmass=F8_NMASS)
    panels = NamedTuple[]
    for (run, label) in zip(F8_RUNS, F8_LABELS)
        root = joinpath(PAPER_ROOT, "archive_hdf5", run, "LOGS")
        grid = build_phase_grid(root; nphase, nmass)
        push!(panels, (; run, label, grid))
    end
    return panels
end

function f8_caption(panels)
    grids = [panel.grid for panel in panels]
    eligible = Int[]
    for grid in grids
        append!(eligible, filter(>(0), vec(display_reaction_categories(grid))))
    end
    eligible_names = join(unique(REACTION_LABELS[sort(unique(eligible))]), ", ")
    eligible_names == "CNO" ||
        error("Expected CNO as the only eligible channel, obtained $eligible_names")
    porous_presence = [any(grid.porous_active) for grid in grids]
    porous_presence == [true, false] ||
        error("Expected porosity only in the first run, obtained $porous_presence")
    porous_index = findfirst(grid -> any(isfinite, grid.porous_rmax), grids)
    radius_note = if isnothing(porous_index)
        ""
    else
        grid = grids[porous_index]
        @sprintf(
            " At X(H)=0.10 the layer extends over roughly %.0f–%.0f R☉ (about %.0f R☉ radially), so its small mass thickness reflects the inflated envelope rather than a negligible radial extent.",
            grid.porous_rmin[1],
            grid.porous_rmax[1],
            grid.porous_rmax[1] - grid.porous_rmin[1],
        )
    end
    timing = join(
        [
            @sprintf(
                "%s crosses X(H)=0.65 at %.0f yr and X(H)=0.10 at %.0f yr; its surface mass falls from %.2f to %.2f M☉",
                run,
                grid.target_age[end],
                grid.target_age[1],
                last(grid.surface),
                first(grid.surface),
            ) for (run, grid) in zip(F8_RUNS, grids)
        ],
        ". ",
    )
    porous_record = workbook_record(F8_RUNS[1])
    implicit_record = workbook_record(F8_RUNS[2])
    endpoint_note = """
The current workbook records termination code $(porous_record.termination) (status $(porous_record.status)) for $(porous_record.folder) and $(implicit_record.termination) (status $(implicit_record.status)) for $(implicit_record.folder). MESA's phase test in `star_utils` triggers the Si-burning label when the integrated `si_alpha` luminosity exceeds 100 L☉; the M100 endpoint profile crosses that channel threshold, with only a minor Si-alpha power. The code is a metadata phase flag and does not establish advanced core silicon burning, silicon exhaustion, core collapse, or a modeled death. The two runs end on different criteria, so their total durations are not a matched-work timing comparison.
"""
    return """
Paired Kippenhahn diagrams for two 100 M☉ treatments over their common core-hydrogen-burning interval, from central X(H) = 0.65 at the left edge to 0.10 at the right. Both calculations reach both endpoints. The horizontal coordinate is the central hydrogen mass fraction; each plotted column is linearly interpolated between the two saved profiles that bracket the requested value, so the panels are aligned in fuel burned rather than in elapsed time; the vertical coordinate is enclosed Lagrangian mass. (a) Porosity reduction. (b) Implicit superadiabatic reduction. The red dashed curve is the instantaneous stellar surface; the dark underlay in panel (a) marks where the saved multiplier differs from unity. The MESA helium core mass is zero until the final columns of this interval, where central H approaches 0.10, so no helium core boundary is drawn.

Reaction colors use the same rules as the single-run diagrams: all 24 saved heating channels enter the power budget; a channel is eligible only when its integrated positive heating is strictly greater than 5% of the instantaneous photospheric surface luminosity; its full 99%-production interval is displayed (0–99% for central burning, 0.5–99.5% for shell burning); where eligible intervals overlap, the largest local specific heating rate selects one color, and only one color is drawn per location. CNO is the only eligible channel throughout this interval in both runs; the colored core region is therefore the CNO 99% interval, which is not a convective boundary. Nonzero trace channels remain in the budget but are below the display threshold.

Light-gray shading and gray swirls mark convection (mixing type 1), with a 50% boundary. In the porosity-reduction run, the saved opacity multiplier differs from unity by more than 10⁻⁶ only within the outermost ≈10⁻³ M☉ during this interval; the superadiabatic run has no such multiplier. That layer is thinner than one mass-grid row, so it is marked by the dark underlay on the surface curve rather than by an enlarged filled region; no artificial thickness is introduced.$(radius_note) $(timing). At the pinned source snapshot the two inputs differ in the active implicit-reduction block and in `use_other_opacity_factor`; the comparison is matched in central X(H), not in elapsed time. The source opacity hook triggers on `abs(gradT)` and sets the saved multiplier; the convection and porosity masks themselves use only `mix_type` and the saved multiplier, so no signed heating partition enters them. $(endpoint_note)
"""
end

# ---------------------------------------------------------------------------
# F9: central tracks and late M100 core energetics
# ---------------------------------------------------------------------------

function load_history_track(run)
    root = joinpath(PAPER_ROOT, "archive_hdf5", run, "LOGS")
    history, _ = read_history_columns(
        joinpath(root, "history.data"),
        [
            "model_number",
            "star_age",
            "star_mass",
            "center_h1",
            "center_he4",
            "log_center_T",
            "log_center_Rho",
        ],
    )
    h1 = collect(history["center_h1"])
    zams = findfirst(x -> x < 0.699, h1)
    isnothing(zams) && error("$run never meets the post-ZAMS selection")
    selection = zams:length(h1)
    return (
        run=run,
        age=collect(history["star_age"])[selection],
        model=collect(history["model_number"])[selection],
        mass=collect(history["star_mass"])[selection],
        h1=h1[selection],
        he4=collect(history["center_he4"])[selection],
        logT=collect(history["log_center_T"])[selection],
        logRho=collect(history["log_center_Rho"])[selection],
        zams_model=history["model_number"][zams],
        zams_age=history["star_age"][zams],
        final_age=maximum(history["star_age"]),
        final_model=maximum(history["model_number"]),
    )
end

"""
First history row below `threshold`, or `nothing` when the run does not reach it.
"""
function exhaustion_milestone(age, values, threshold)
    index = findfirst(v -> v < threshold, values)
    isnothing(index) && return nothing
    return (; index, age=age[index], value=values[index])
end

"""
Read the lossless HDF5 copy of the exact final M100 profile. The copy retains
all 214 columns, including central `si28`, `fe56`, and the `si_alpha` channel,
which the trimmed archive omits. The header model and age must match the
archived history endpoint.
"""
function read_endpoint_profile(path, t_end, final_model)
    isfile(path) || error("Exact endpoint profile not found: $path")
    profile = read_h5_profile(path)
    model = header_float(profile, "model_number")
    age = header_float(profile, "star_age")
    isapprox(model, final_model; atol=0.5) ||
        error("Endpoint model $model does not match history model $final_model")
    isapprox(age, t_end; rtol=1e-12) ||
        error("Endpoint age $age does not match history age $t_end")
    lsun = header_float(profile, "lsun")
    dm = column(profile, "dm")
    channel_power(name) = sum(max.(column(profile, name), 0.0) .* dm) / lsun
    si_alpha_power = channel_power("si_alpha")
    c12_c12_power = channel_power("c12_c12")
    o16_o16_power = channel_power("o16_o16")
    return (
        ttl=0.0,
        age,
        model,
        profile=basename(path),
        logT=last(column(profile, "logT")),
        logRho=last(column(profile, "logRho")),
        he4=last(column(profile, "he4")),
        eps_nuc=last(column(profile, "eps_nuc")),
        non_nuc_neu=last(column(profile, "non_nuc_neu")),
        eps_grav=last(column(profile, "eps_grav")),
        c12_c12=last(column(profile, "c12_c12")),
        c12=last(column(profile, "c12")),
        o16=last(column(profile, "o16")),
        ne20=last(column(profile, "ne20")),
        mg24=last(column(profile, "mg24")),
        si28=last(column(profile, "si28")),
        fe56=last(column(profile, "fe56")),
        si_alpha_power_lsun=si_alpha_power,
        c12_c12_power_lsun=c12_c12_power,
        o16_o16_power_lsun=o16_o16_power,
        source=relpath(path, PAPER_ROOT),
    )
end

function late_core_series(root; ttl_max=F9_LATE_TTL_MAX, endpoint_profile=nothing)
    history, _ = read_history_columns(
        joinpath(root, "history.data"), ["model_number", "star_age", "center_he4"]
    )
    t_end = maximum(history["star_age"])
    final_model = maximum(history["model_number"])
    he_age = history["star_age"][findfirst(x -> x < 1e-8, history["center_he4"])]
    models, profiles = read_profiles_index(joinpath(root, "profiles.index"))
    rows = NamedTuple[]
    for (model, number) in zip(models, profiles)
        model <= final_model || continue
        path = joinpath(root, "profile$(number).data")
        is_hdf5(path) || continue
        header = read_profile_header(path)
        age = header_number(header, "star_age")
        ttl = t_end - age
        (0 <= ttl <= ttl_max) || continue
        profile = read_h5_profile(path)
        push!(
            rows,
            (;
                ttl,
                age,
                model,
                profile=number,
                logT=last(column(profile, "logT")),
                logRho=last(column(profile, "logRho")),
                he4=last(column(profile, "he4")),
                eps_nuc=last(column(profile, "eps_nuc")),
                non_nuc_neu=last(column(profile, "non_nuc_neu")),
                eps_grav=last(column(profile, "eps_grav")),
                c12_c12=last(column(profile, "c12_c12")),
            ),
        )
    end
    sort!(rows; by=r -> r.ttl, rev=true)
    endpoint = if isnothing(endpoint_profile)
        nothing
    else
        read_endpoint_profile(endpoint_profile, t_end, final_model)
    end
    return (;
        rows,
        endpoint,
        t_end,
        final_model,
        he_exhaustion_ttl=isnothing(he_age) ? NaN : t_end - he_age,
        index_total=length(profiles),
        ascii_skipped=count(
            !is_hdf5, [joinpath(root, "profile$(p).data") for p in profiles]
        ),
    )
end

function plot_f9(tracks, late; output_basename="F9_core_thermodynamics", caption_text="")
    mkpath(PAPER_FIGURE_DIR)
    fig = Figure(; size=(2000, 980), fontsize=18)
    ax1 = Axis(
        fig[1, 1];
        xlabel="log₁₀ central temperature [K]",
        ylabel="log₁₀ central density [g cm⁻³]",
    )
    ax2 = Axis(
        fig[1, 2];
        xlabel="Time before history endpoint [yr]",
        ylabel="Central energy rate [erg g⁻¹ s⁻¹]",
    )
    colors = [
        RGBf(0.03, 0.19, 0.42),
        RGBf(0.13, 0.44, 0.71),
        RGBf(0.25, 0.67, 0.36),
        RGBf(0.95, 0.41, 0.08),
        RGBf(0.65, 0.06, 0.08),
    ]
    track_elements = Any[]
    track_labels = String[]
    for (k, track) in enumerate(tracks)
        color = colors[k]
        lines!(ax1, track.logT, track.logRho; color, linewidth=2.2)
        push!(track_elements, LineElement(; color, linewidth=2.2))
        push!(track_labels, "$(track.run[1:findfirst('m', track.run)-1]) M☉")
        h = exhaustion_milestone(track.age, track.h1, 1e-6)
        he = exhaustion_milestone(track.age, track.he4, 1e-6)
        if !isnothing(h)
            i = h.index
            scatter!(
                ax1,
                [track.logT[i]],
                [track.logRho[i]];
                marker=:circle,
                markersize=13,
                color=:white,
                strokecolor=color,
                strokewidth=2.0,
            )
        end
        if !isnothing(he)
            i = he.index
            scatter!(
                ax1,
                [track.logT[i]],
                [track.logRho[i]];
                marker=:circle,
                markersize=10,
                color,
            )
        end
    end
    push!(
        track_elements,
        MarkerElement(; marker=:circle, color=:white, strokecolor=:gray30, strokewidth=2),
    )
    push!(track_labels, "central H < 10⁻⁶")
    push!(track_elements, MarkerElement(; marker=:circle, color=:gray30))
    push!(track_labels, "central He < 10⁻⁶")
    axislegend(
        ax1,
        track_elements,
        track_labels,
        "Central trajectory";
        position=:rb,
        framevisible=true,
        labelsize=12,
        titlesize=13,
        backgroundcolor=(:white, 0.88),
    )
    m300 = tracks[end]
    text!(
        ax1,
        m300.logT[end] + 0.06,
        m300.logRho[end] - 0.28;
        text="300 M☉: core H only",
        fontsize=12,
        color=(:gray20, 1.0),
        align=(:left, :center),
    )
    xlims!(ax1, 7.35, 9.12)
    ylims!(ax1, -0.45, 6.7)
    text!(
        ax1, 7.38, 6.62; text="(a)", fontsize=17, color=(:gray20, 1.0), align=(:left, :top)
    )

    rows = late.rows
    ttl = [row.ttl for row in rows]
    x = log10.(ttl)
    eps = log10.(max.([row.eps_nuc for row in rows], 1e-30))
    neu = log10.(max.([row.non_nuc_neu for row in rows], 1e-30))
    lines!(ax2, x, eps; color=RGBf(0.05, 0.42, 0.70), linewidth=1.6, alpha=0.55)
    scatter!(
        ax2,
        x,
        eps;
        color=RGBf(0.05, 0.42, 0.70),
        markersize=9,
        label="nuclear heating ε_nuc",
    )
    lines!(ax2, x, neu; color=RGBf(0.55, 0.20, 0.60), linewidth=1.6, alpha=0.55)
    scatter!(
        ax2,
        x,
        neu;
        color=RGBf(0.55, 0.20, 0.60),
        markersize=9,
        marker=:rect,
        label="thermal neutrinos",
    )
    if isfinite(late.he_exhaustion_ttl)
        he_x = log10(late.he_exhaustion_ttl)
        vlines!(ax2, [he_x]; color=(:gray30, 0.7), linestyle=:dot, linewidth=1.2)
        text!(
            ax2,
            he_x - 0.03,
            8.95;
            text="central He < 10⁻⁸",
            fontsize=12,
            color=(:gray15, 1.0),
            align=(:left, :top),
        )
    end
    last_row = rows[end]
    scatter!(
        ax2,
        [log10(last_row.ttl)],
        [log10(last_row.eps_nuc)];
        marker=:xcross,
        markersize=15,
        color=:black,
        strokewidth=2,
    )
    if !isnothing(late.endpoint)
        ep = late.endpoint
        table_text = @sprintf(
            "endpoint: X(C)=%.4f  X(O)=%.3f\n          X(Si)=%.2e  X(Fe)=%.1e\n          L_siα=%.1f L☉",
            ep.c12,
            ep.o16,
            ep.si28,
            ep.fe56,
            ep.si_alpha_power_lsun,
        )
        text!(
            ax2,
            2.18,
            9.18;
            text=table_text,
            fontsize=12,
            font="DejaVu Sans Mono",
            color=(:gray15, 1.0),
            align=(:left, :top),
        )
    end
    axislegend(
        ax2; position=:rb, framevisible=true, labelsize=12, backgroundcolor=(:white, 0.88)
    )
    xlims!(ax2, log10(maximum(ttl)), log10(1.4))
    ax2.xticks = 0:1:3
    ax2.xtickformat = values -> ["10^$(round(Int, v))" for v in values]
    ax2.yticks = -4:2:8
    ax2.ytickformat = values -> ["10^$(round(Int, v))" for v in values]
    ylims!(ax2, -5.2, 9.3)
    text!(
        ax2, 3.65, 9.26; text="(b)", fontsize=17, color=(:gray20, 1.0), align=(:left, :top)
    )

    path = joinpath(PAPER_FIGURE_DIR, output_basename)
    save(path * ".png", fig)
    save(path * ".pdf", fig)
    isempty(caption_text) || write_figure_caption(path, caption_text)
    return fig
end

function f9_caption(tracks, late)
    rows = late.rows
    after = filter(row -> row.he4 < 1e-8, rows)
    before = filter(row -> row.he4 >= 1e-8, rows)
    last = rows[end]
    penultimate = rows[end - 1]
    gap = penultimate.ttl - last.ttl
    track_notes = join(
        [
            @sprintf(
                "%d M☉ ends at model %d, age %.4g Myr, central X(H)=%.3f, X(He)=%.3f",
                parse(Int, track.run[1:(findfirst('m', track.run) - 1)]),
                round(Int, track.final_model),
                track.final_age / 1e6,
                track.h1[end],
                track.he4[end],
            ) for track in tracks
        ],
        "; ",
    )
    m100 = workbook_record("100m-ours_reduction")
    m100_implicit = workbook_record("100m-supereduction_a=2_reduction")
    endpoint_note = if isnothing(late.endpoint)
        ""
    else
        ep = late.endpoint
        @sprintf(
            "The exact lossless endpoint profile (model %d, age %.10g yr, zero offset from the history endpoint) gives central X(C12)=%.5f, X(O16)=%.5f, X(Si28)=%.3e, X(Fe56)=%.2e, integrated si_alpha luminosity %.2f L☉, and integrated c12_c12 luminosity %.2e L☉. MESA's phase test in `star_utils` triggers the Si-burning label when that integrated si_alpha luminosity exceeds 100 L☉; this profile crosses that channel threshold, but the Si-alpha power is minor compared with the carbon-burning channel. It is not advanced core silicon burning, silicon exhaustion, core collapse, or a modeled death. Reaching later stages would require a new calculation, which was not run. Because the endpoint is at zero time before the endpoint, it is not placed on the logarithmic axis; its values are listed in the inset and in `F9_endpoint_composition.csv`.",
            round(Int, ep.model),
            ep.age,
            ep.c12,
            ep.o16,
            ep.si28,
            ep.fe56,
            ep.si_alpha_power_lsun,
            ep.c12_c12_power_lsun,
        )
    end
    return """
Central thermodynamic evolution of the five porosity-reduction calculations. (a) Central density–temperature trajectory from the first history model with central X(H) < 0.699 (a hydrogen-depletion ZAMS proxy) to the last archived history model. Open circles mark the first history row with central X(H) < 10⁻⁶ and filled circles the first with central X(4He) < 10⁻⁶; these are reporting thresholds, not physical discontinuities. The five runs end as follows: $(track_notes). The ancillary 300 M☉ calculation (no workbook row; outside the regular grid) never reaches central H or He exhaustion; its short segment covers central X(H) 0.70 to 0.27 and is core-H-burning only. The other tracks reach hydrogen and helium exhaustion and continue beyond them; the M100 late phase is shown in panel (b).

(b) Central nuclear heating ε_nuc and thermal-neutrino cooling for the $(length(rows)) native HDF5 profiles within $(round(Int, maximum(row.ttl for row in rows))) yr of the M100 history endpoint. Markers are native samples; the thin connecting lines only join them and add no physical interpolation. Every one of the $(length(after)) trimmed samples with central X(4He) < 10⁻⁸ has thermal-neutrino cooling above nuclear heating; the $(length(before)) earlier trimmed samples still have nuclear heating above neutrino cooling. The exact endpoint also has thermal-neutrino cooling above nuclear heating. The large drop in central nuclear heating between 3406.7 and 2654.2 yr remaining coincides with the final helium depletion and is not resolved by the available samples. The last two trimmed profiles are $(round(penultimate.ttl, digits=2)) and $(round(last.ttl, digits=2)) yr before the endpoint, a gap of $(round(gap, digits=1)) yr with no saved structure; the exact endpoint profile supplies the zero-offset point after them.

The black cross marks the last profile in the trimmed archive. The saved eps_grav is identically zero in the late trimmed profiles and in the exact endpoint profile and is not converted into a contraction luminosity; it neither establishes such a luminosity nor implies the absence of contraction. The structural evidence is the central temperature and density evolution. Carbon burning is present in the final samples but is not resolved as a thermonuclear runaway. The current workbook records termination code $(m100.termination) (status $(m100.status)) for $(m100.folder); that is a metadata phase flag, not silicon exhaustion, core collapse, or a modeled death. The companion $(m100_implicit.folder) record ends with $(m100_implicit.termination) (status $(m100_implicit.status)) and is not part of this run set. $(endpoint_note)
"""
end

# ---------------------------------------------------------------------------
# Provenance files and driver
# ---------------------------------------------------------------------------

function write_f8_meta(panels)
    root = PAPER_BUILD_DIR
    mkpath(root)
    summary = Dict{String,Any}()
    thicknesses = Float64[]
    inner_radii = Float64[]
    outer_radii = Float64[]
    format_counts = Dict{String,Any}()
    for panel in panels
        grid = panel.grid
        records = grid.records
        counts = profile_index_format_counts(
            joinpath(PAPER_ROOT, "archive_hdf5", panel.run, "LOGS")
        )
        format_counts[panel.run] = counts
        record = workbook_record(panel.run)
        append!(thicknesses, filter(isfinite, collect(grid.surface .- grid.porous_inner)))
        append!(inner_radii, filter(isfinite, collect(grid.porous_rmin)))
        append!(outer_radii, filter(isfinite, collect(grid.porous_rmax)))
        summary[panel.run] = Dict(
            "phase" => "central X_H $(grid.hc_high) to $(grid.hc_low)",
            "workbook_termination" => record.termination,
            "workbook_status" => record.status,
            "profile_index_total" => counts.total,
            "profile_index_hdf5" => counts.hdf5,
            "profile_index_non_hdf5_skipped" => counts.non_hdf5,
            "bracket_snapshot_count" => length(records),
            "bracket_first_model" => records[1].model,
            "bracket_first_profile" => records[1].number,
            "bracket_first_center_h1" => records[1].hc,
            "bracket_first_age_yr" => records[1].age,
            "bracket_last_model" => records[end].model,
            "bracket_last_profile" => records[end].number,
            "bracket_last_center_h1" => records[end].hc,
            "bracket_last_age_yr" => records[end].age,
            "phase_start_age_yr_at_XH_high" => grid.target_age[end],
            "phase_end_age_yr_at_XH_low" => grid.target_age[1],
            "max_bracket_age_gap_yr" => maximum(diff([r.age for r in records])),
            "max_bracket_center_h1_gap" => maximum(-diff([r.hc for r in records])),
            "nphase" => length(grid.xgrid),
            "nmass" => length(grid.mass_grid),
            "surface_mass_range_Msun" => collect(extrema(grid.surface)),
            "eligible_channels" => unique(
                REACTION_CHANNELS[filter(>(0), vec(display_reaction_categories(grid)))]
            ),
            "porosity_layer_thickness_Msun" =>
                if isempty(filter(isfinite, collect(grid.surface .- grid.porous_inner)))
                    "not active"
                else
                    collect(
                        extrema(
                            filter(isfinite, collect(grid.surface .- grid.porous_inner))
                        ),
                    )
                end,
            "porosity_radius_range_Rsun" =>
                if isempty(filter(isfinite, collect(grid.porous_rmax)))
                    "not active"
                else
                    [
                        minimum(filter(isfinite, collect(grid.porous_rmin))),
                        maximum(filter(isfinite, collect(grid.porous_rmax))),
                    ]
                end,
        )
    end
    open(joinpath(root, "F8_phase_selection.toml"), "w") do io
        return TOML.print(
            io,
            Dict(
                "figure" => "F8",
                "source_repository" => SOURCE_REPO,
                "source_commit" => SOURCE_COMMIT,
                "workbook" => "runs_summary.xlsx",
                "workbook_sha256" => file_sha256(WORKBOOK_PATH),
                "workbook_values" => relpath(WORKBOOK_VALUES_PATH, PAPER_ROOT),
                "runs" => summary,
            ),
        )
    end
    native_note = join(
        [
            "$(panel.run): $(format_counts[panel.run].hdf5) native HDF5 of $(format_counts[panel.run].total) index entries, $(format_counts[panel.run].non_hdf5) ASCII checkpoints skipped"
            for panel in panels
        ],
        "; ",
    )
    porous_record = workbook_record(F8_RUNS[1])
    implicit_record = workbook_record(F8_RUNS[2])
    text = """
# F8 paired Kippenhahn figure provenance

- Date: $(Dates.today()); session `$(get(ENV, "OPENCODE_SESSION_ID", "unknown"))`.
- Working directory: `$(PAPER_ROOT)`.
- Command: `julia --startup-file=no microphysics/paper_interior_figures.jl --f8`.
- Source and workbook linkage: current repository <$(SOURCE_REPO)>, pinned
  commit `$(SOURCE_COMMIT)`; source snapshot in
  `source_audit_20261118/snapshot/` with manifest
  `source_audit_20261118/source_manifest.json`. Run records are taken from
  `runs_summary.xlsx` (SHA-256 `$(file_sha256(WORKBOOK_PATH))`) through the
  read-only export `source_audit_20261118/workbook_values.json`. The archive
  folders are linked to the author's current run records under the accepted
  source/workbook mapping; that mapping is recorded here for provenance.
- Workbook endpoints: `$(porous_record.folder)` records
  `$(porous_record.termination)` (status `$(porous_record.status)`);
  `$(implicit_record.folder)` records `$(implicit_record.termination)`
  (status `$(implicit_record.status)`). MESA's phase test in `star_utils`
  triggers the Si-burning label when the integrated `si_alpha` luminosity
  exceeds 100 L☉; the exact M100 endpoint profile crosses that channel
  threshold with only a minor Si-alpha power. The code is a metadata phase
  flag, not advanced core silicon burning, silicon exhaustion, core collapse,
  or a modeled death. The endpoints differ, so total run durations are not
  matched-work timings.
- Inputs: `archive_hdf5/100m-ours_reduction/LOGS` and
  `archive_hdf5/100m-supereduction_a=2_reduction/LOGS`, native HDF5 profiles
  and `history.data` only. Format audit: $(native_note). ASCII restart
  checkpoints are skipped by the `is_hdf5` magic-byte test and never parsed.
  No archive file is written.
- Phase: both runs are cropped to central X(H) = $(F8_HC_HIGH) down to
  $(@sprintf("%.2f", F8_HC_LOW)), read from the trimmed profile header
  (`center_h1`). The
  bracket includes the nearest profile on each side (0.68 and 0.07) solely as
  interpolation endpoints; nothing outside 0.65–0.10 is plotted. The
  horizontal coordinate is the central hydrogen mass fraction, ascending in the
  stored arrays and reversed for display so fuel decreases to the right. This
  aligns the runs in fuel burned, not in elapsed time.
- Source comparison: at the pinned commit the two active project inputs differ
  in the implicit-reduction block; the outer inlists differ by
  `use_other_opacity_factor`. The F8 interval is matched in central X(H). It
  makes no claim about which run reaches a later endpoint first.
- Grid: $(F8_NPHASE) phase columns × $(F8_NMASS) mass coordinates. The phase
  brackets contain $(join(["$(panel.run): $(length(panel.grid.records))" for panel in panels], " and "))
  profiles; profiles outside each bracket are not read. Each field is linearly
  interpolated between the two snapshots bracketing the requested central X_H,
  i.e. with the same two-point weight the v2 builder applies in
  log10(time to endpoint). No value is extrapolated beyond the sampled phase.
- Physics selection: 24 positive reaction channels; 99% production intervals
  (0–99% central, 0.5–99.5% shell); eligibility strictly
  `L_channel > 0.05 L_surface`; one local winner per pixel. Convection is
  `mix_type == 1`; porosity is `abs(extra_opacity_factor - 1) > 1e-6`. Both
  fields receive two normalized 3×3 binomial passes and a 50% contour, matching
  `kippenhahn_v2.jl`.
- Source hook: `other_opacity_factor` triggers on `abs(gradT)` with relaxation
  coefficient 0.1 and writes the saved multiplier. The convection mask uses
  only `mix_type`; the porosity mask uses only the saved multiplier. Neither
  mask uses a signed heating partition, so the hook's absolute gradient does
  not change either mask definition.
- Porosity display: where active, the saved multiplier differs from unity only
  in the outermost $(round(minimum(thicknesses); sigdigits=2))–$(round(maximum(thicknesses); sigdigits=2)) M☉
  of this phase (porosity-reduction run only), while spanning
  $(round(minimum(inner_radii)))–$(round(maximum(outer_radii))) R☉ radially
  because the envelope is inflated. The mass layer is below one mass-grid row,
  so it is drawn as a dark underlay on the surface curve and not as an enlarged
  filled region. No artificial thickness or extrapolation is used.
- Outputs: `julia_plots/paper_v2/F8_kippenhahn_pair_M100.{png,pdf,caption.md,_meta.md}`;
  `microphysics/build/paper_v2/interior/F8_phase_selection.toml`.
- No overall figure title, axis titles, explanatory footer paragraph, or HDF5
  dataset label is drawn; the panel identifiers (a)/(b) are inside-axis
  annotations.
- Implementation check: `julia --startup-file=no microphysics/test_paper_interior.jl`.

The two calculations are separate executions of the pinned source pair. The
figure compares their common central-X(H) interval and claims no endpoint phase
completion.
"""
    write(joinpath(PAPER_FIGURE_DIR, "F8_kippenhahn_pair_M100_meta.md"), strip(text) * "\n")
    return summary
end

function write_f9_outputs(tracks, late)
    mkpath(PAPER_BUILD_DIR)
    milestones = Dict{String,Any}()
    for track in tracks
        h = exhaustion_milestone(track.age, track.h1, 1e-6)
        he = exhaustion_milestone(track.age, track.he4, 1e-6)
        record = if track.run == "300m-ours_reduction"
            (; termination="not in current workbook", status="outside regular grid")
        else
            workbook_record(track.run)
        end
        milestones[track.run] = Dict(
            "final_model" => track.final_model,
            "final_age_yr" => track.final_age,
            "final_center_h1" => track.h1[end],
            "final_center_he4" => track.he4[end],
            "hydrogen_threshold_reached" => !isnothing(h),
            "hydrogen_threshold_age_yr" => isnothing(h) ? NaN : h.age,
            "helium_threshold_reached" => !isnothing(he),
            "helium_threshold_age_yr" => isnothing(he) ? NaN : he.age,
            "workbook_termination" => record.termination,
            "workbook_status" => record.status,
        )
    end
    open(joinpath(PAPER_BUILD_DIR, "F9_core_milestones.toml"), "w") do io
        endpoint = if isnothing(late.endpoint)
            Dict{String,Any}()
        else
            ep = late.endpoint
            Dict(
                "model" => ep.model,
                "age_yr" => ep.age,
                "ttl_yr" => ep.ttl,
                "profile" => ep.profile,
                "source" => ep.source,
                "central_c12" => ep.c12,
                "central_o16" => ep.o16,
                "central_ne20" => ep.ne20,
                "central_mg24" => ep.mg24,
                "central_si28" => ep.si28,
                "central_fe56" => ep.fe56,
                "si_alpha_power_Lsun" => ep.si_alpha_power_lsun,
                "c12_c12_power_Lsun" => ep.c12_c12_power_lsun,
                "o16_o16_power_Lsun" => ep.o16_o16_power_lsun,
                "eps_nuc" => ep.eps_nuc,
                "non_nuc_neu" => ep.non_nuc_neu,
                "eps_grav" => ep.eps_grav,
            )
        end
        return TOML.print(
            io,
            Dict(
                "figure" => "F9",
                "run_set" => "porosity reduction",
                "exhaustion_threshold" => 1.0e-6,
                "source_repository" => SOURCE_REPO,
                "source_commit" => SOURCE_COMMIT,
                "workbook" => "runs_summary.xlsx",
                "workbook_sha256" => file_sha256(WORKBOOK_PATH),
                "workbook_values" => relpath(WORKBOOK_VALUES_PATH, PAPER_ROOT),
                "exact_endpoint" => endpoint,
                "runs" => milestones,
            ),
        )
    end
    csv = joinpath(PAPER_BUILD_DIR, "F9_late_core_samples.csv")
    open(csv, "w") do io
        println(
            io,
            "ttl_yr,age_yr,model_number,profile,logT,logRho,he4,eps_nuc,non_nuc_neu,eps_grav,c12_c12",
        )
        for row in late.rows
            @printf(
                io,
                "%.10g,%.10g,%d,%d,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n",
                row.ttl,
                row.age,
                row.model,
                row.profile,
                row.logT,
                row.logRho,
                row.he4,
                row.eps_nuc,
                row.non_nuc_neu,
                row.eps_grav,
                row.c12_c12,
            )
        end
    end
    if !isnothing(late.endpoint)
        ep = late.endpoint
        endpoint_csv = joinpath(PAPER_BUILD_DIR, "F9_endpoint_composition.csv")
        open(endpoint_csv, "w") do io
            println(
                io,
                "ttl_yr,age_yr,model_number,profile,logT,logRho,he4,eps_nuc,non_nuc_neu,eps_grav,c12_c12,c12,o16,ne20,mg24,si28,fe56,si_alpha_power_Lsun,c12_c12_power_Lsun,o16_o16_power_Lsun,source",
            )
            @printf(
                io,
                "%.10g,%.10g,%d,%s,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%s\n",
                ep.ttl,
                ep.age,
                ep.model,
                ep.profile,
                ep.logT,
                ep.logRho,
                ep.he4,
                ep.eps_nuc,
                ep.non_nuc_neu,
                ep.eps_grav,
                ep.c12_c12,
                ep.c12,
                ep.o16,
                ep.ne20,
                ep.mg24,
                ep.si28,
                ep.fe56,
                ep.si_alpha_power_lsun,
                ep.c12_c12_power_lsun,
                ep.o16_o16_power_lsun,
                ep.source,
            )
        end
    end
    return milestones
end

function write_f9_meta(tracks, late)
    m100 = workbook_record("100m-ours_reduction")
    m100_implicit = workbook_record("100m-supereduction_a=2_reduction")
    ep = late.endpoint
    isnothing(ep) && error("F9 provenance requires the exact endpoint profile")
    ep_c12 = @sprintf("%.6f", ep.c12)
    ep_o16 = @sprintf("%.6f", ep.o16)
    ep_si28 = @sprintf("%.4e", ep.si28)
    ep_fe56 = @sprintf("%.2e", ep.fe56)
    ep_si_power = @sprintf("%.6f", ep.si_alpha_power_lsun)
    ep_c12_power = @sprintf("%.3e", ep.c12_c12_power_lsun)
    text = """
# F9 core thermodynamics figure provenance

- Date: $(Dates.today()); session `$(get(ENV, "OPENCODE_SESSION_ID", "unknown"))`.
- Working directory: `$(PAPER_ROOT)`.
- Command: `julia --startup-file=no microphysics/paper_interior_figures.jl --f9`.
- Source and workbook linkage: current repository <$(SOURCE_REPO)>, pinned
  commit `$(SOURCE_COMMIT)`; source snapshot in
  `source_audit_20261118/snapshot/` with manifest
  `source_audit_20261118/source_manifest.json`. Run records are taken from
  `runs_summary.xlsx` (SHA-256 `$(file_sha256(WORKBOOK_PATH))`) through the
  read-only export `source_audit_20261118/workbook_values.json`. The archive
  folders are linked to the author's current run records under the accepted
  source/workbook mapping; that mapping is recorded here for provenance.
- Panel (a) inputs: `history.data` for the porosity-reduction runs
  $(join(F9_RUNS, ", ")). Columns used: `star_age`,
  `model_number`, `log_center_T`, `log_center_Rho`, `center_h1`, `center_he4`.
  The plotted
  segment starts at the first row with central X(H) < 0.699 (post-ZAMS
  selection) and ends at the last archived history row. No profiles are used
  for this panel. The 300 M☉ folder is present in the current pinned source
  repository and its archive is current, but it has no row in the regular-grid
  workbook. It is therefore labeled ancillary 300 M☉ (no workbook row) and is
  outside the regular grid; it is shown only as an ancillary core-H track.
- Milestones: first history row with central X(H) < 10⁻⁶ (open circle) and
  central X(4He) < 10⁻⁶ (filled circle). The 300 M☉ run reaches neither.
  Thresholds are reporting conventions, not physical discontinuities.
- Panel (b) inputs: all HDF5 profiles in
  `archive_hdf5/100m-ours_reduction/LOGS` with 0 ≤ time-to-endpoint ≤
  $(Int(F9_LATE_TTL_MAX)) yr: $(length(late.rows)) trimmed native profiles,
  read from the profile file only. The M100 index contains
  $(late.index_total) entries, of which
  $(late.index_total - late.ascii_skipped) are HDF5 and
  $(late.ascii_skipped) are non-HDF5 ASCII checkpoints. Central values
  are the innermost zone of each profile: `eps_nuc`, `non_nuc_neu`,
  `eps_grav`, `he4`, `logT`, `logRho`, `c12_c12`. One additional lossless
  HDF5 endpoint profile at zero offset supplies the composition and
  `si_alpha` context; it is not one of the $(length(late.rows)) logarithmic
  samples.
- Cross-check: the same 12 samples and central values are recorded by
  `microphysics/audit_m100_core.py` in `microphysics/build/M100_core_audit.json`
  (history endpoint $(round(late.t_end, digits=3)) yr; last sample
  $(round(late.rows[end].ttl, digits=6)) yr before it). This figure does not
  rerun the audit and adds no MESA physics.
- Workbook endpoints: `$(m100.folder)` records `$(m100.termination)` (status
  `$(m100.status)`); its implicit-reduction counterpart
  `$(m100_implicit.folder)` records `$(m100_implicit.termination)` (status
  `$(m100_implicit.status)`). MESA's phase test in `star_utils` triggers the
  Si-burning label when the integrated `si_alpha` luminosity exceeds 100 L☉;
  the exact M100 endpoint profile has 108.26 L☉ in that channel, minor
  compared with the carbon-burning channel. The code is a metadata phase flag,
  not advanced core silicon burning, silicon exhaustion, core collapse, or a
  modeled death. The implicit run is not part of panel (a) or (b). Different
  termination criteria mean total durations are not matched-work timings.
- Exact endpoint sample: the lossless HDF5 copy
  `microphysics/build/paper_v2/full_profiles/100m-ours_reduction/profile1392.data.h5`
  is model 69598 at the history age $(round(late.t_end, digits=6)) yr, zero
  offset from the endpoint. It retains 214 columns, including central `si28`,
  `fe56`, and `si_alpha`, which the trimmed archive omits. Its central values
  are X(C12)=$(ep_c12), X(O16)=$(ep_o16), X(Si28)=$(ep_si28),
  X(Fe56)=$(ep_fe56), with integrated `si_alpha` luminosity
  $(ep_si_power) L☉ and integrated `c12_c12` luminosity
  $(ep_c12_power) L☉. The endpoint is recorded in
  `F9_endpoint_composition.csv` and in the panel (b) inset instead of being
  placed on the logarithmic time axis.
- Late sampling: the last two trimmed native samples are
  $(round(late.rows[end-1].ttl, digits=6)) and
  $(round(late.rows[end].ttl, digits=6)) yr before the endpoint
  ($(round(late.rows[end-1].ttl - late.rows[end].ttl, digits=2)) yr apart).
  Connecting lines are visual only. The exact endpoint profile is at zero
  offset and is kept separate from that trimmed gap. The archive does not
  resolve a precise carbon-ignition time, and no phase completion or death
  time is inferred.
- `eps_grav` is identically zero in all $(length(late.rows)) trimmed late
  samples and in the exact endpoint profile. It is not converted into a
  contraction luminosity and is not used as evidence for or against
  contraction.
- Outputs: `julia_plots/paper_v2/F9_core_thermodynamics.{png,pdf,caption.md,_meta.md}`;
  `microphysics/build/paper_v2/interior/F9_core_milestones.toml`;
  `microphysics/build/paper_v2/interior/F9_late_core_samples.csv`;
  `microphysics/build/paper_v2/interior/F9_endpoint_composition.csv`.
- No overall figure title, axis titles, explanatory footer paragraph, or HDF5
  dataset label is drawn; the panel identifiers (a)/(b) are inside-axis
  annotations.
- Implementation check: `julia --startup-file=no microphysics/test_paper_interior.jl`.
"""
    write(joinpath(PAPER_FIGURE_DIR, "F9_core_thermodynamics_meta.md"), strip(text) * "\n")
    return nothing
end

function render_f8(; nphase=F8_NPHASE, nmass=F8_NMASS)
    panels = f8_panels(; nphase, nmass)
    caption = f8_caption(panels)
    plot_f8_pair(panels; caption_text=caption)
    write_f8_meta(panels)
    @info "F8 written" path=joinpath(PAPER_FIGURE_DIR, "F8_kippenhahn_pair_M100.png")
    return panels
end

function render_f9()
    tracks = [load_history_track(run) for run in F9_RUNS]
    late = late_core_series(
        joinpath(PAPER_ROOT, "archive_hdf5", "100m-ours_reduction", "LOGS");
        endpoint_profile=M100_ENDPOINT_PROFILE,
    )
    caption = f9_caption(tracks, late)
    plot_f9(tracks, late; caption_text=caption)
    write_f9_outputs(tracks, late)
    write_f9_meta(tracks, late)
    @info "F9 written" path=joinpath(PAPER_FIGURE_DIR, "F9_core_thermodynamics.png")
    return tracks, late
end

function paper_interior_main(; which=:all)
    mkpath(PAPER_FIGURE_DIR)
    mkpath(PAPER_BUILD_DIR)
    which in (:all, :f8) && render_f8()
    which in (:all, :f9) && render_f9()
    return nothing
end

function paper_interior_cli()
    which = "--f8" in ARGS ? :f8 : ("--f9" in ARGS ? :f9 : :all)
    paper_interior_main(; which)
    return nothing
end

abspath(PROGRAM_FILE) == (@__FILE__) && paper_interior_cli()
