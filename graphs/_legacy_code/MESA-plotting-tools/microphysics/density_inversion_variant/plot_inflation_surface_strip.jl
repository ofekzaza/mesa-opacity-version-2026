#!/usr/bin/env julia
"""Add the Sanyal et al. (2015, section 4) inflation base to the surface strip."""
module InflationSurfaceStrip

include(joinpath(@__DIR__, "plot_m100_surface_strip.jl"))
using CairoMakie
using HDF5
using SHA
using TOML
using Dates

const S = M100SurfaceStrip
const P = S.P
const BETA_THRESHOLD = 0.15
const H_DEPLETION = 1e-4
const COLOR = RGBf(0.05, 0.30, 0.78)
const REFERENCE = "https://arxiv.org/abs/1506.02997"
const OUTPUT = joinpath(S.D.OUTPUT, "surface_strip_inflation")

function empty_crossing(status)
    return (;
        status,
        radius_Rsun=NaN,
        mass_Msun=NaN,
        depth_Msun=NaN,
        extension=NaN,
        inner_index=0,
        outer_index=0,
        fraction=NaN,
    )
end

"""First outward beta < 0.15 crossing; radius is interpolated logarithmically."""
function first_crossing(radius, mass, beta, rphoto; threshold=BETA_THRESHOLD)
    length(radius) == length(mass) == length(beta) || throw(DimensionMismatch())
    length(radius) >= 2 || return empty_crossing("insufficient_zones")
    all(isfinite, radius) && all(radius .> 0) && all(diff(radius) .> 0) ||
        return empty_crossing("invalid_radius")
    isfinite(rphoto) && rphoto > first(radius) ||
        return empty_crossing("invalid_photosphere")
    all(isfinite, mass) && all(diff(mass) .>= 0) || return empty_crossing("invalid_mass")
    # Do not let atmosphere-only values invalidate the subphotospheric search.
    k = min(searchsortedfirst(radius, rphoto), length(radius))
    b = beta[1:k]
    all(isfinite, b) && all(0 .< b .<= 1) || return empty_crossing("invalid_beta")
    first(b) < threshold && return empty_crossing("center_below_threshold")
    j = findfirst(<(threshold), b)
    isnothing(j) && return empty_crossing("no_crossing")
    f = (threshold - b[j - 1]) / (b[j] - b[j - 1])
    rb = exp(log(radius[j - 1]) + f * log(radius[j] / radius[j - 1]))
    rb < rphoto || return empty_crossing("crossing_outside_photosphere")
    mb = (1 - f) * mass[j - 1] + f * mass[j]
    depth = last(mass) - mb
    depth > 0 || return empty_crossing("nonpositive_depth")
    return (;
        status="inflated",
        radius_Rsun=rb,
        mass_Msun=mb,
        depth_Msun=depth,
        extension=rphoto / rb - 1,
        inner_index=j - 1,
        outer_index=j,
        fraction=f,
    )
end

function phase_bounds(history)
    zams = findfirst(history["center_h1"] .< 0.699)
    isnothing(zams) && return (; zams_model=Inf, depletion_model=Inf)
    depletion = findfirst(
        i -> i >= zams && history["center_h1"][i] <= H_DEPLETION,
        eachindex(history["center_h1"]),
    )
    return (;
        zams_model=history["model_number"][zams],
        depletion_model=isnothing(depletion) ? Inf : history["model_number"][depletion],
    )
end

function native_diagnostics(records, root, history)
    phase = phase_bounds(history)
    result = NamedTuple[]
    for record in records
        profile = P.read_h5_profile(joinpath(root, "profile$(record.profile).data"))
        order = sortperm(P.column(profile, "logR"))
        radius = 10.0 .^ P.column(profile, "logR")[order]
        mass = P.column(profile, "mass")[order]
        beta =
            1 .-
            (P.ARAD / 3) .*
            10.0 .^
            (4 .* P.column(profile, "logT")[order] .- P.column(profile, "logP")[order])
        rphoto = P.header_float(profile, "photosphere_r")
        in_phase =
            phase.zams_model <= record.model < phase.depletion_model &&
            record.center_h1 > H_DEPLETION
        crossing = if in_phase
            first_crossing(radius, mass, beta, rphoto)
        else
            empty_crossing("outside_core_H_burning")
        end
        push!(
            result,
            merge(
                record,
                crossing,
                (;
                    photosphere_Rsun=rphoto,
                    minimum_beta=minimum(beta),
                    core_H_burning=in_phase,
                ),
            ),
        )
    end
    return (; records=result, phase)
end

function main(initial_mass=100)
    initial_mass in (20, 100) || error("Supported masses: 20, 100")
    build = joinpath(S.D.BUILD, "inflation_M$(initial_mass)")
    root = joinpath(S.D.BASE, "archive_hdf5", "$(initial_mass)m-ours_reduction", "LOGS")
    stem = "M$(initial_mass)_kippenhahn_surface_strip_inflation"
    result = S.main(; initial_mass, root, output_dir=OUTPUT, build, stem)
    native = native_diagnostics(result.surface.records, root, result.grid.history)
    records = native.records
    order = sortperm([r.logtime for r in records])
    xs = [records[i].logtime for i in order]
    depths = [
        records[i].status == "inflated" ? log10(records[i].depth_Msun) : NaN for i in order
    ]
    # Native points include NaNs for every absent/ineligible profile, so the line
    # cannot bridge non-inflated intervals or continue into later burning phases.
    if any(isfinite, depths)
        lines!(result.strip, xs, depths; color=COLOR, linestyle=:dash, linewidth=1.5)
    end
    Legend(
        result.fig[1:2, 2],
        [LineElement(; color=COLOR, linestyle=:dash, linewidth=1.5)],
        ["Inflation base\n(β = 0.15)"];
        valign=:center,
        labelsize=12,
        patchsize=(38, 18),
        framevisible=true,
    )
    path = joinpath(OUTPUT, stem)
    save(path * ".png", result.fig)
    save(path * ".pdf", result.fig)
    open(joinpath(build, "native_inflation.csv"), "w") do io
        println(io, join(string.(keys(first(records))), ","))
        for record in records
            println(io, join(string.(values(record)), ","))
        end
    end
    h5open(joinpath(build, "surface_grid.h5"), "r+") do h
        g = create_group(h, "inflation")
        g["native_logtime"] = xs
        g["native_log_mass_depth_Msun"] = depths
        g["native_radius_Rsun"] = [records[i].radius_Rsun for i in order]
        g["native_fractional_radial_extension"] = [records[i].extension for i in order]
        HDF5.attributes(g)["beta_threshold"] = BETA_THRESHOLD
        return HDF5.attributes(g)["reference"] = REFERENCE
    end
    summary_path = joinpath(build, "summary.toml")
    summary = TOML.parsefile(summary_path)
    summary["inflation_beta_threshold"] = BETA_THRESHOLD
    summary["inflation_reference"] = REFERENCE
    summary["core_H_depletion_threshold"] = H_DEPLETION
    summary["zams_model"] = native.phase.zams_model
    summary["core_H_depletion_model"] = native.phase.depletion_model
    summary["core_H_profiles"] = count(r -> r.core_H_burning, records)
    summary["inflated_profiles"] = count(r -> r.status == "inflated", records)
    summary["native_visible_inflation_points"] = count(
        y -> isfinite(y) && first(S.LOGDEPTH_LIMITS) <= y <= last(S.LOGDEPTH_LIMITS), depths
    )
    for file in [
        @__FILE__,
        joinpath(@__DIR__, "test_inflation_surface_strip.jl"),
        joinpath(@__DIR__, "verify_inflation_surface_strip.py"),
    ]
        summary["inputs"][relpath(file, S.D.BASE)] = bytes2hex(sha256(read(file)))
    end
    open(summary_path, "w") do io
        return TOML.print(io, summary)
    end
    write(
        path * ".caption.md",
        """
Kippenhahn diagram for our initially $(initial_mass)-M☉ porosity model. The upper
panel occupies approximately 20% of the plotting height and shows mass depth
below the instantaneous surface, Δm = M_surface − Mᵣ, on a logarithmic scale from
10⁻⁸ to 10 M☉, increasing downward. The lower panel shows enclosed mass throughout
the star. Both panels share the remaining-time coordinate relative to the final
computed model; this endpoint is not a predicted time of stellar death.

Light-gray regions and swirls denote convection; darker gray regions and snakes
denote porosity, with |fκ − 1| > 10⁻⁶. Pale amber shading denotes outward density
increases spanning at least two consecutive radial edges and 0.001 dex total
density contrast. Burning colors identify reaction channels meeting the
5%-of-surface-luminosity display criterion; their mass intervals contain 99%
of their positive nuclear power for core burning, or the central 99% for shells.
The red dashed curve is the stellar surface; other core boundaries follow the
legend. The surface panel resolves thin layers directly in mass depth.

The blue dashed curve in the upper panel marks the inflation base following
[Sanyal et al. (2015), §4](https://arxiv.org/abs/1506.02997): r_core is the first
outward crossing below β = P_gas/(P_gas + P_rad) = 0.15 inside the photosphere.
The inflated envelope extends from r_core to the photosphere, with fractional
radial extension (R_ph − r_core)/r_core. The curve gives its base in mass depth,
not its radial extension. It is restricted to core hydrogen burning, from the
marked ZAMS hydrogen threshold to central hydrogen mass fraction 10⁻⁴.
$(summary["inflated_profiles"] == 0 ?
  "No such crossing occurs in the sampled core-hydrogen-burning structures of this model; no blue curve is drawn." :
  "The envelope lies above the blue curve in the surface panel.")

The β threshold is an operational definition rather than a first-principles
boundary. Neither a density inversion nor a super-Eddington layer is required
as an additional selection condition. The diagnostic is not extended to
post-main-sequence giant expansion. Lines connect adjacent qualifying structures
without bridging an absent crossing or a different burning phase. Finite spatial
resolution and temporal sampling limit boundary precision; interpolated fills
do not establish short-lived structure between samples.
""",
    )
    # New figures use the current .meta.md convention. Only our newly generated
    # temporary sidecar is renamed; existing publication sidecars are untouched.
    mv(path * "_meta.md", path * ".meta.md"; force=true)
    open(path * ".meta.md", "a") do io
        return println(
            io,
            """

## Inflation diagnostic added $(Dates.today())

- This is a new diagnostic calculation on existing structures, followed by a
  rerender. No MESA evolution was performed.
- Wrapper: `microphysics/density_inversion_variant/plot_inflation_surface_strip.jl`.
- Reproduce: `julia --startup-file=no microphysics/density_inversion_variant/plot_inflation_surface_strip.jl $(initial_mass)`.
- Verify: `python3 microphysics/density_inversion_variant/verify_inflation_surface_strip.py $(initial_mass)`.
- Scientific source: Sanyal et al. (2015), section 4; $(REFERENCE).
- β = 1 − a_rad T⁴/(3 P_eos), a_rad = $(P.ARAD) erg cm⁻³ K⁻⁴;
  MESA logP is log₁₀(P_eos), P_eos = P_gas + P_rad. Pressure convention was
  previously verified against official MESA 26.4.1; see
  `microphysics/build/paper_profiles_review.md`. No opacity multiplier enters β.
- Search in native center-to-surface radial order. Interpolate β linearly,
  radius logarithmically, and mass linearly across the first crossing bracket.
  Reject crossings outside R_ph, invalid pressure ratios, or a central β already
  below the threshold. Such undefined cases are retained as explicit statuses.
- Phase gate: model ≥ $(native.phase.zams_model), model < $(native.phase.depletion_model),
  and center_h1 > $(H_DEPLETION); ZAMS is the established center_h1 < 0.699 marker.
  The gate is our plotting convention, not an extra criterion from Sanyal et al.
- Native lines are connected in log remaining time with NaNs at every gap;
  no extrapolation, smoothing, or artificial layer widening.
- Qualifying core-H structures: $(summary["core_H_profiles"]);
  inflated: $(summary["inflated_profiles"]);
  points inside the displayed surface-depth range: $(summary["native_visible_inflation_points"]).
- Native diagnostic CSV and HDF5 inflation group, dependency hashes, and checks:
  `$(relpath(build, S.D.BASE))`. Radii in R☉; masses/depths in M☉;
  fractional radial extensions are dimensionless.
- Session: `$(summary["session"])`. Actual panel heights and source hashes
  remain in `summary.toml`; previous figure hashes are in `preserved_before.json`.
""",
        )
    end
    @info "Inflation overlay written" path summary["inflated_profiles"]
    return (; result, native, summary)
end

end

if abspath(PROGRAM_FILE) == (@__FILE__)
    for mass in (isempty(ARGS) ? [20, 100] : parse.(Int, ARGS))
        InflationSurfaceStrip.main(mass)
        GC.gc()
    end
end
