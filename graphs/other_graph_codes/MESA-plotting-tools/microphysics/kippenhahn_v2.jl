# Interpolated Kippenhahn diagram using the complete MESA reaction-channel
# inventory retained by trim_mesa_archive.py schema version 2.
#
# Each snapshot keeps every reaction heating channel separately.  Convective
# and porosity masks are time-interpolated as fractions, so their boundaries
# move continuously between saved profiles.

const REACTION_CHANNELS = [
    "pp",
    "cno",
    "tri_alpha",
    "c_alpha",
    "n_alpha",
    "o_alpha",
    "ne_alpha",
    "na_alpha",
    "mg_alpha",
    "si_alpha",
    "s_alpha",
    "ar_alpha",
    "ca_alpha",
    "ti_alpha",
    "cr_alpha",
    "fe_co_ni",
    "c12_c12",
    "c12_o16",
    "o16_o16",
    "pnhe4",
    "photo",
    "ni56_co56",
    "co56_fe56",
    "other",
]

const REACTION_LABELS = [
    "p + p",
    "CNO",
    "3α",
    "¹²C + α",
    "¹⁴N + α",
    "¹⁶O + α",
    "²⁰Ne + α",
    "²³Na + α",
    "²⁴Mg + α",
    "²⁸Si + α",
    "³²S + α",
    "³⁶Ar + α",
    "⁴⁰Ca + α",
    "⁴⁴Ti + α",
    "⁴⁸Cr + α",
    "Fe/Co/Ni + α",
    "¹²C + ¹²C",
    "¹²C + ¹⁶O",
    "¹⁶O + ¹⁶O",
    "p + n → ⁴He",
    "photodisintegration",
    "⁵⁶Ni → ⁵⁶Co",
    "⁵⁶Co → ⁵⁶Fe",
    "other",
]

const REACTION_PATCH_ALPHA = 0.16
const REACTION_MIN_SURFACE_LUMINOSITY_RATIO = 0.05
const CONVECTION_ALPHA = 0.10
const POROSITY_ALPHA = 0.20

# Single source of truth for the porosity marker color, used by the
# Kippenhahn, time–logT, and density-inversion variant figures so the symbols
# always match the legend and the composited background shading.
const POROSITY_COLOR = RGBf(0.20, 0.20, 0.20)

const REACTION_COLORS = [
    RGBf(0.15, 0.48, 0.82),
    RGBf(0.05, 0.68, 0.88),
    RGBf(0.96, 0.55, 0.12),
    RGBf(0.18, 0.68, 0.32),
    RGBf(0.00, 0.60, 0.55),
    RGBf(0.88, 0.24, 0.22),
    RGBf(0.55, 0.32, 0.78),
    RGBf(0.82, 0.28, 0.62),
    RGBf(0.62, 0.63, 0.14),
    RGBf(0.62, 0.39, 0.18),
    RGBf(0.12, 0.62, 0.75),
    RGBf(0.34, 0.35, 0.80),
    RGBf(0.90, 0.48, 0.62),
    RGBf(0.82, 0.65, 0.08),
    RGBf(0.42, 0.72, 0.20),
    RGBf(0.74, 0.18, 0.33),
    RGBf(0.12, 0.50, 0.25),
    RGBf(0.80, 0.42, 0.10),
    RGBf(0.68, 0.16, 0.16),
    RGBf(0.40, 0.40, 0.40),
    RGBf(0.56, 0.20, 0.55),
    RGBf(0.20, 0.40, 0.68),
    RGBf(0.48, 0.28, 0.72),
    RGBf(0.20, 0.20, 0.20),
]

function reaction_power_matrix(profile; channels=REACTION_CHANNELS)
    missing = filter(name -> !(name in profile.names), channels)
    isempty(missing) || error(
        "Snapshot lacks reaction columns $(join(missing, ", ")). " *
        "Rebuild the archive with trim_mesa_archive.py schema version 2.",
    )
    rates = Matrix{Float64}(undef, size(profile.data, 1), length(channels))
    for (j, name) in enumerate(channels)
        rates[:, j] .= column(profile, name)
    end
    return rates
end

function cumulative_mass_boundary(mass_asc, dm_asc, rate_asc; fraction=0.99)
    power = max.(rate_asc .* dm_asc, 0.0)
    total = sum(power)
    total > 0 || return NaN
    cumulative = cumsum(power)
    target = fraction * total
    j = searchsortedfirst(cumulative, target)
    j <= 1 && return mass_asc[1]
    j > length(mass_asc) && return mass_asc[end]
    c0, c1 = cumulative[j - 1], cumulative[j]
    c1 == c0 && return mass_asc[j]
    f = (target - c0) / (c1 - c0)
    return mass_asc[j - 1] + f * (mass_asc[j] - mass_asc[j - 1])
end

function mass_weighted_interval(mass_asc, dm_asc, rate_asc; coverage=0.99)
    # Symmetric tails give the inner and outer boundaries that enclose the
    # requested fraction of the channel's mass-integrated reaction power.
    0 < coverage < 1 || error("coverage must lie strictly between zero and one")
    tail = (1 - coverage) / 2
    lower = cumulative_mass_boundary(mass_asc, dm_asc, rate_asc; fraction=tail)
    upper = cumulative_mass_boundary(mass_asc, dm_asc, rate_asc; fraction=1 - tail)
    return lower, upper
end

function smooth_fraction_field(field; iterations=2)
    # A short normalized 3x3 binomial smoothing removes zone-mesh stair steps
    # without letting gaps leak back into the unsampled regions.
    result = copy(field)
    supported = isfinite.(field)
    for _ in 1:iterations
        weighted = zeros(size(result))
        weights = zeros(size(result))
        for di in -1:1, dj in -1:1
            weight = (3 - abs(di)) * (3 - abs(dj))
            for j in axes(result, 2), i in axes(result, 1)
                ii, jj = i + di, j + dj
                (1 <= ii <= size(result, 1) && 1 <= jj <= size(result, 2)) || continue
                value = result[ii, jj]
                isfinite(value) || continue
                weighted[i, j] += weight * value
                weights[i, j] += weight
            end
        end
        result .= ifelse.(weights .> 0, weighted ./ max.(weights, eps(Float64)), NaN)
        result[.!supported] .= NaN
    end
    return result
end

function _bin_zone_values!(destination, lo, hi, values)
    lo > hi && return nothing
    destination[lo:hi, :] .= reshape(values, 1, :)
    return nothing
end

function build_kippenhahn_v2(;
    root=ROOT, stride=1, nmass=400, nx=1200, burn_floor=1e-4, channels=REACTION_CHANNELS
)
    stride > 0 || error("stride must be positive")
    models, profiles = read_profiles_index(joinpath(root, "profiles.index"))
    paths = [joinpath(root, "profile$(p).data") for p in profiles]
    is_h5 = [is_hdf5(p) for p in paths]
    history, _ = read_history(joinpath(root, "history.data"))
    age = history["star_age"]
    t_end = maximum(age)
    xmax = log10(max(t_end - minimum(age), 1.0))
    xgrid = range(0.0, xmax; length=nx)
    mass_grid = range(0.0, maximum(history["star_mass"]); length=nmass)

    final_model = maximum(history["model_number"])
    h5_indices = findall(i -> is_h5[i] && models[i] <= final_model, eachindex(models))
    length(h5_indices) >= 2 || error("Need at least two in-sequence snapshots")
    selected = h5_indices[1:stride:end]
    last(h5_indices) != last(selected) && push!(selected, last(h5_indices))
    ns = length(selected)
    nch = length(channels)
    @info "Kippenhahn v2: reading $(ns) HDF5 profiles with $(nch) reaction channels"

    snap_x = fill(NaN, ns)
    snap_heat = zeros(Float32, ns, nmass, nch)
    snap_rates = zeros(Float32, ns, nmass, nch)
    snap_logeps = fill(-Inf32, ns, nmass)
    snap_logT = fill(NaN32, ns, nmass)
    snap_conv = zeros(Float64, ns, nmass)
    snap_por = zeros(Float64, ns, nmass)
    snap_inv = zeros(Float64, ns, nmass)
    snap_surface = fill(NaN, ns)
    snap_surface_logT = fill(NaN, ns)
    snap_boundary_inner = fill(NaN, ns, nch)
    snap_boundary_outer = fill(NaN, ns, nch)
    snap_power_share = zeros(Float64, ns, nch)
    snap_reaction_luminosity = zeros(Float64, ns, nch)
    snap_stellar_luminosity = fill(NaN, ns)

    for (s, i) in enumerate(selected)
        profile = read_h5_profile(paths[i])
        profile_age = header_float(profile, "star_age")
        ttl = max(t_end - profile_age, 1.0)
        snap_x[s] = log10(ttl)

        mass = column(profile, "mass")
        dm = column(profile, "dm")
        logT = column(profile, "logT")
        eps = max.(column(profile, "eps_nuc"), 0.0)
        rates = reaction_power_matrix(profile; channels)
        fractions = rates ./ max.(eps, 1e-300)
        mass_asc = reverse(mass)
        dm_asc = reverse(dm)
        # Heating display excludes cooling channels; net eps_nuc remains stored
        # separately and is never reconstructed from this positive-power budget.
        total_nuclear_power = sum(max.(rates, 0.0) .* reshape(dm, :, 1))
        snap_stellar_luminosity[s] =
            header_float(profile, "photosphere_L") * header_float(profile, "lsun")
        snap_stellar_luminosity[s] > 0 || error("Invalid surface luminosity")
        surface_mass = mass[1]
        for k in 1:nch
            rate_asc = reverse(view(rates, :, k))
            lower, upper = mass_weighted_interval(mass_asc, dm_asc, rate_asc)
            if lower < 0.02 * surface_mass
                # Core burning uses the full center-to-99% range; shell burning
                # uses symmetric 0.5-99.5 percentile tails.
                lower = 0.0
                upper = cumulative_mass_boundary(mass_asc, dm_asc, rate_asc; fraction=0.99)
            end
            snap_boundary_inner[s, k] = lower
            snap_boundary_outer[s, k] = upper
            snap_reaction_luminosity[s, k] = sum(max.(rate_asc, 0.0) .* dm_asc)
            snap_power_share[s, k] = if total_nuclear_power > 0
                snap_reaction_luminosity[s, k] / total_nuclear_power
            else
                0.0
            end
        end
        conv = column(profile, "mix_type") .== 1
        por = abs.(column(profile, "extra_opacity_factor") .- 1.0) .> 1e-6
        inv = column(profile, "gradT") .< 0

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
        snap_surface[s] = mass[1]
        snap_surface_logT[s] = logT[1]
        # The archived innermost coordinate is a zone center, slightly above
        # zero mass. Extend that zone's values to the center.
        snap_heat[s, 1, :] .= fractions[end, :]
        snap_rates[s, 1, :] .= max.(rates[end, :], 0)
        snap_logeps[s, 1] = eps[end] > 0 ? log10(eps[end]) : -Inf32
        snap_logT[s, 1] = logT[end]
        snap_conv[s, 1] = conv[end]
        snap_por[s, 1] = por[end]
        snap_inv[s, 1] = inv[end]
        s % 500 == 0 && @info "  $(s)/$(ns)"
    end

    order = sortperm(snap_x)
    xs = snap_x[order]
    heat = fill(NaN32, nx, nmass, nch)
    reaction_rates = fill(NaN32, nx, nmass, nch)
    logeps = fill(NaN32, nx, nmass)
    logT_field = fill(NaN32, nx, nmass)
    conv_frac = fill(NaN, nx, nmass)
    por_frac = fill(NaN, nx, nmass)
    inv_frac = fill(NaN, nx, nmass)
    surface = fill(NaN, nx)
    surface_logT = fill(NaN, nx)
    boundary_inner = fill(NaN, nx, nch)
    boundary_outer = fill(NaN, nx, nch)
    power_share = fill(NaN, nx, nch)
    reaction_luminosity = fill(NaN, nx, nch)
    stellar_luminosity = fill(NaN, nx)

    # Linear interpolation in log10(time-to-endpoint) between neighboring
    # snapshots.  Values outside the saved time range remain NaN.
    for (i, x) in enumerate(xgrid)
        x < xs[1] - 1e-12 && continue
        x > xs[end] + 1e-12 && continue
        j = searchsortedlast(xs, x)
        if j == 0
            j, f = 1, 0.0
        elseif j >= ns
            j, f = ns - 1, 1.0
        else
            f = (x - xs[j]) / (xs[j + 1] - xs[j])
        end
        a, b = order[j], order[j + 1]
        heat[i, :, :] .= (1 - f) .* snap_heat[a, :, :] .+ f .* snap_heat[b, :, :]
        reaction_rates[i, :, :] .=
            (1 - f) .* snap_rates[a, :, :] .+ f .* snap_rates[b, :, :]
        reaction_luminosity[i, :] .=
            (1 - f) .* snap_reaction_luminosity[a, :] .+ f .* snap_reaction_luminosity[b, :]
        stellar_luminosity[i] =
            (1 - f) * snap_stellar_luminosity[a] + f * snap_stellar_luminosity[b]
        logeps[i, :] .= (1 - f) .* snap_logeps[a, :] .+ f .* snap_logeps[b, :]
        for j in 1:nmass
            ta, tb = snap_logT[a, j], snap_logT[b, j]
            if isfinite(ta) && isfinite(tb)
                logT_field[i, j] = (1 - f) * ta + f * tb
            elseif isfinite(ta)
                logT_field[i, j] = ta
            elseif isfinite(tb)
                logT_field[i, j] = tb
            end
        end
        conv_frac[i, :] .= (1 - f) .* snap_conv[a, :] .+ f .* snap_conv[b, :]
        por_frac[i, :] .= (1 - f) .* snap_por[a, :] .+ f .* snap_por[b, :]
        inv_frac[i, :] .= (1 - f) .* snap_inv[a, :] .+ f .* snap_inv[b, :]
        surface[i] = (1 - f) * snap_surface[a] + f * snap_surface[b]
        surface_logT[i] = (1 - f) * snap_surface_logT[a] + f * snap_surface_logT[b]
        for k in 1:nch
            for (destination, source) in (
                (boundary_inner, snap_boundary_inner),
                (boundary_outer, snap_boundary_outer),
                (power_share, snap_power_share),
            )
                ba, bb = source[a, k], source[b, k]
                if isfinite(ba) && isfinite(bb)
                    destination[i, k] = (1 - f) * ba + f * bb
                elseif isfinite(ba)
                    destination[i, k] = ba
                elseif isfinite(bb)
                    destination[i, k] = bb
                end
            end
        end
    end
    conv_frac .= smooth_fraction_field(conv_frac)
    por_frac .= smooth_fraction_field(por_frac)
    inv_frac .= smooth_fraction_field(inv_frac)
    # Smoothing must not paint mixed material beyond the instantaneous stellar
    # surface, nor into unsampled time columns.
    for i in eachindex(xgrid)
        isfinite(surface[i]) || continue
        outside = mass_grid .> surface[i]
        conv_frac[i, outside] .= NaN
        por_frac[i, outside] .= NaN
        inv_frac[i, outside] .= NaN
        logT_field[i, outside] .= NaN
    end

    burning = isfinite.(logeps) .& (logeps .>= log10(burn_floor))
    category = zeros(Int, nx, nmass)
    for j in 1:nmass, i in 1:nx
        burning[i, j] || continue
        category[i, j] = argmax(view(heat, i, j, :))
    end
    return (;
        xgrid,
        mass_grid,
        heat,
        reaction_rates,
        reaction_luminosity,
        stellar_luminosity,
        logeps,
        logT=logT_field,
        burning,
        category,
        convective_fraction=conv_frac,
        porosity_fraction=por_frac,
        inversion_fraction=inv_frac,
        surface,
        surface_logT,
        boundary99=boundary_outer,
        boundary99_inner=boundary_inner,
        boundary99_outer=boundary_outer,
        boundary99_share=power_share,
        history,
        burn_floor,
        channels=collect(channels),
    )
end

function reaction_interval_mask(grid, k)
    inner = grid.boundary99_inner[:, k]
    outer = grid.boundary99_outer[:, k]
    valid = reshape(isfinite.(inner) .& isfinite.(outer), 1, :)
    mass = reshape(grid.mass_grid, :, 1)
    mass_ok = (mass .>= reshape(inner, 1, :)) .& (mass .<= reshape(outer, 1, :))
    in_star = reshape(isfinite.(grid.surface), 1, :)
    return permutedims(valid .& mass_ok .& in_star)
end

function display_reaction_categories(
    grid; min_luminosity_ratio=REACTION_MIN_SURFACE_LUMINOSITY_RATIO
)
    # Select channels by absolute luminosity relative to the stellar surface,
    # then display their complete percentile intervals. Resolve overlaps only
    # among eligible intervals; an excluded source cannot punch holes in them.
    categories = zeros(Int, size(grid.burning))
    strongest = fill(-Inf, size(categories))
    for k in eachindex(grid.channels)
        interval = reaction_interval_mask(grid, k)
        for j in axes(categories, 2), i in axes(categories, 1)
            interval[i, j] || continue
            grid.mass_grid[j] <= grid.surface[i] || continue
            grid.reaction_luminosity[i, k] >
            min_luminosity_ratio * grid.stellar_luminosity[i] || continue
            rate = grid.reaction_rates[i, j, k]
            isfinite(rate) || continue
            if rate > strongest[i, j]
                strongest[i, j] = rate
                categories[i, j] = k
            end
        end
    end
    return categories
end

reaction_region_mask(grid, k) = Float64.(display_reaction_categories(grid) .== k)

function nuclear_display_color(k, conv=0.0, por=0.0)
    c = isfinite(conv) ? clamp(conv, 0, 1) : 0.0
    p = isfinite(por) ? clamp(por, 0, 1) : 0.0
    background = 1 - CONVECTION_ALPHA * c * (1 - 0.55)
    color = if k == 0
        RGBf(background, background, background)
    else
        RGBf(
            (1 - REACTION_PATCH_ALPHA) * background +
            REACTION_PATCH_ALPHA * REACTION_COLORS[k].r,
            (1 - REACTION_PATCH_ALPHA) * background +
            REACTION_PATCH_ALPHA * REACTION_COLORS[k].g,
            (1 - REACTION_PATCH_ALPHA) * background +
            REACTION_PATCH_ALPHA * REACTION_COLORS[k].b,
        )
    end
    a = POROSITY_ALPHA * p
    return RGBf(
        (1 - a) * color.r + a * 0.25,
        (1 - a) * color.g + a * 0.25,
        (1 - a) * color.b + a * 0.25,
    )
end

function draw_reaction_category_image!(ax, x, y, category, conv, por)
    colors = [
        nuclear_display_color(category[i, j], conv[i, j], por[i, j]) for
        i in axes(category, 1), j in axes(category, 2)
    ]
    # One precomposited image prevents both reaction overlays and color blending
    # from interpolating between different categorical channels.
    dx = length(x) > 1 ? (last(x) - first(x)) / (length(x) - 1) : 1.0
    dy = length(y) > 1 ? (last(y) - first(y)) / (length(y) - 1) : 1.0
    image!(
        ax,
        (first(x) - dx / 2, last(x) + dx / 2),
        (first(y) - dy / 2, last(y) + dy / 2),
        colors;
        interpolate=false,
    )
    return colors
end

function reaction_legend_elements(present)
    elements = Any[]
    labels = String[]
    for k in present
        swatches = PolyElement[]
        for (n, (conv, por)) in enumerate(((0.0, 0.0), (1.0, 0.0), (0.0, 1.0)))
            left, right = (n - 1) / 3 + 0.02, n / 3 - 0.02
            push!(
                swatches,
                PolyElement(;
                    color=nuclear_display_color(k, conv, por),
                    strokecolor=:transparent,
                    points=Point2f[(left, 0), (right, 0), (right, 1), (left, 1)],
                ),
            )
        end
        push!(elements, swatches)
        push!(labels, REACTION_LABELS[k])
    end
    return elements, labels
end

function label_reaction_regions!(
    ax, xgrid, ygrid, categories, present; ylimits=(minimum(ygrid), maximum(ygrid))
)
    # Work in approximate display pixels, including the complete label width.
    # Search actual displayed regions rather than the unconstrained percentile
    # interval, which may now belong to a different dominant reaction.
    xmin, xmax = extrema(xgrid)
    ymin, ymax = ylimits
    W, H = 1450.0, 950.0
    dx, dy = (xmax - xmin) / W, (ymax - ymin) / H
    placed = Tuple{Float64,Float64}[]
    locations = Tuple{Int,Float64,Float64}[]
    for k in sort(collect(present); by=k -> count(==(k), categories), rev=true)
        halfwidth = max(22.0, 4.2 * length(REACTION_LABELS[k]) + 8)
        best_score = -Inf
        best = nothing
        for i in axes(categories, 1)
            x = xgrid[i]
            min(x - xmin, xmax - x) > halfwidth * dx || continue
            j = 1
            while j <= length(ygrid)
                if categories[i, j] != k
                    j += 1
                    continue
                end
                lo = j
                while j < length(ygrid) && categories[i, j + 1] == k
                    j += 1
                end
                hi = j
                y = (ygrid[lo] + ygrid[hi]) / 2
                j += 1
                min(y - ymin, ymax - y) > 14 * dy || continue
                all(
                    abs(x - xp) > (halfwidth + 50) * dx || abs(y - yp) > 28 * dy for
                    (xp, yp) in placed
                ) || continue
                # Prefer a broad patch with horizontal room on both sides.
                a = searchsortedfirst(xgrid, x - halfwidth * dx)
                b = searchsortedlast(xgrid, x + halfwidth * dx)
                mid = (lo + hi) ÷ 2
                all(categories[a:b, mid] .== k) || continue
                score =
                    (ygrid[hi] - ygrid[lo]) / dy +
                    20 * min(x - xmin, xmax - x) / (xmax - xmin)
                if score > best_score
                    best_score = score
                    best = (x, y)
                end
            end
        end
        isnothing(best) && continue
        x, y = best
        dark = REACTION_COLORS[k]
        text!(
            ax,
            x,
            y;
            text=REACTION_LABELS[k],
            color=RGBf(0.35 * dark.r, 0.35 * dark.g, 0.35 * dark.b),
            fontsize=15,
            align=(:center, :center),
            strokecolor=(:white, 0.9),
            strokewidth=0.3,
        )
        push!(placed, (x, y))
        push!(locations, (k, x, y))
    end
    return locations
end

function draw_porosity_snakes!(
    ax,
    xgrid,
    mass_grid,
    porous_fraction;
    target=700,
    height_px=10.0,
    amplitude_px=1.3,
    color=POROSITY_COLOR,
    linewidth=0.85,
    alpha=0.80,
    gap_px=2.5,
    seed=73,
)
    mask = porous_fraction .> 0.5
    any(mask) || return nothing
    nx, ny = size(mask)
    W, H = 1600.0, 950.0
    dx, dy = W / (nx - 1), H / (ny - 1)
    rng = MersenneTwister(seed)
    accepted = Tuple{Float64,Float64}[]

    inside(x, y) = begin
        i = clamp(round(Int, x / dx) + 1, 1, nx)
        j = clamp(round(Int, y / dy) + 1, 1, ny)
        mask[i, j]
    end
    function fits(x, y)
        inside(x, y) || return false
        half = height_px / 2
        for k in 0:12
            yy = y - half + height_px * k / 12
            inside(x - amplitude_px, yy) && inside(x + amplitude_px, yy) || return false
        end
        return true
    end
    cells = findall(mask)
    attempts = 0
    while length(accepted) < target && attempts < 100_000
        attempts += 1
        i, j = Tuple(rand(rng, cells))
        x, y = (i - 1) * dx, (j - 1) * dy
        fits(x, y) || continue
        all((x - xa)^2 + (y - ya)^2 > (height_px + gap_px)^2 for (xa, ya) in accepted) ||
            continue
        push!(accepted, (x, y))
    end

    xspan = maximum(xgrid) - minimum(xgrid)
    yspan = maximum(mass_grid) - minimum(mass_grid)
    xr = amplitude_px / W * xspan
    yr = height_px / H * yspan
    θ = range(-0.5, 0.5; length=25)
    for (x, y) in accepted
        x0 = minimum(xgrid) + x / W * xspan
        y0 = minimum(mass_grid) + y / H * yspan
        phase = 2π * rand(rng)
        xs = x0 .+ xr .* sin.(6π .* θ .+ phase)
        ys = y0 .+ yr .* θ
        # White halo keeps the markers legible over any reaction/burning color.
        lines!(ax, xs, ys; color=(:white, 0.9), linewidth=linewidth + 1.4)
        lines!(ax, xs, ys; color, linewidth, alpha)
    end
    @info "porosity snakes: $(length(accepted))"
    return nothing
end

function plot_kippenhahn_v2(
    grid; output_basename="M100_kippenhahn_hdf5", caption_text="", initial_mass=100
)
    fig = Figure(; size=(1900, 1180), fontsize=18)
    ax = Axis(fig[1, 1]; xlabel="Star time to live [yr]", ylabel="Enclosed mass Mᵣ [M☉]")

    categories = display_reaction_categories(grid)
    present = filter(>(0), sort(unique(vec(categories))))
    conv = copy(grid.convective_fraction)
    por = copy(grid.porosity_fraction)
    draw_reaction_category_image!(ax, grid.xgrid, grid.mass_grid, categories, conv, por)
    contour!(
        ax,
        grid.xgrid,
        grid.mass_grid,
        conv;
        levels=[0.5],
        color=(:gray38, 0.60),
        linewidth=0.8,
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

    contour!(
        ax,
        grid.xgrid,
        grid.mass_grid,
        por;
        levels=[0.5],
        color=(POROSITY_COLOR, 0.85),
        linewidth=1.0,
        linestyle=:dash,
    )
    draw_porosity_snakes!(ax, grid.xgrid, grid.mass_grid, por)
    visible_columns = findall(isfinite, grid.surface)
    label_reaction_regions!(
        ax,
        grid.xgrid[visible_columns],
        grid.mass_grid,
        categories[visible_columns, :],
        present,
    )

    lines!(ax, grid.xgrid, grid.surface; color=:red, linewidth=2.0, linestyle=:dash)

    age = grid.history["star_age"]
    t_end = maximum(age)
    core_elements = LineElement[]
    core_labels = String[]
    for (name, color, label) in [
        ("he_core_mass", RGBf(0.9, 0.5, 0.0), "He core"),
        ("co_core_mass", RGBf(0.1, 0.6, 0.1), "C/O core"),
        ("one_core_mass", RGBf(0.5, 0.2, 0.6), "O/Ne core"),
    ]
        haskey(grid.history, name) || continue
        values = grid.history[name]
        maximum(values) <= 0 && continue
        lines!(
            ax,
            log10.(max.(t_end .- age, 1.0)),
            values;
            color,
            linewidth=1.3,
            linestyle=:dash,
        )
        push!(core_elements, LineElement(; color, linewidth=1.3, linestyle=:dash))
        push!(core_labels, label)
    end

    finite_surface = findall(isfinite, grid.surface)
    xlims!(ax, maximum(grid.xgrid), minimum(grid.xgrid[finite_surface]))
    ylims!(ax, 0, maximum(grid.mass_grid))
    ax.xticks = 0:1:ceil(Int, maximum(grid.xgrid))
    ax.xtickformat = values -> ["10^$(round(Int, v))" for v in values]

    elements, labels = reaction_legend_elements(present)
    append!(
        elements,
        Any[
            PolyElement(; color=(RGBf(0.40, 0.40, 0.40), 0.7), strokecolor=:black),
            PolyElement(; color=(POROSITY_COLOR, 0.8), strokecolor=:black),
            LineElement(; color=:red, linestyle=:dash, linewidth=2),
        ],
    )
    append!(labels, ["Convection (swirls)", "Porosity (snakes)", "Stellar surface"])
    zams = findfirst(grid.history["center_h1"] .< 0.699)
    if !isnothing(zams)
        zx = log10(max(t_end - age[zams], 1.0))
        vlines!(ax, [zx]; color=(:black, 0.65), linestyle=:dot, linewidth=1)
        push!(elements, LineElement(; color=:black, linestyle=:dot, linewidth=1))
        push!(labels, "ZAMS H threshold")
    end
    append!(elements, core_elements)
    append!(labels, core_labels)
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
