#!/usr/bin/env julia
# The 100-Msun counterpart of the established M300 plots. All stellar snapshots
# read by this driver are HDF5; full ASCII restart files are deliberately skipped.
include(joinpath(@__DIR__, "plot_m300_hdf5.jl"))
using TOML

const M100_ROOT = joinpath(@__DIR__, "archive_hdf5", "100m-ours_reduction", "LOGS")

function hdf5_snapshot_indices(models, is_h5, zams_model; final_model=Inf)
    length(models) == length(is_h5) || throw(DimensionMismatch("profile inventory"))
    iz = findfirst(i -> is_h5[i] && models[i] >= zams_model, eachindex(models))
    candidates = findall(i -> is_h5[i] && models[i] <= final_model, eachindex(models))
    isnothing(iz) && error("No HDF5 profile at or after the ZAMS threshold")
    isempty(candidates) && error("No HDF5 profiles consistent with the history endpoint")
    il = last(candidates)
    il >= iz || error("No HDF5 final snapshot after the ZAMS threshold")
    return (Int(iz), Int(il))
end

function m100_snapshots(; root=M100_ROOT)
    models, profiles = read_profiles_index(joinpath(root, "profiles.index"))
    paths = [joinpath(root, "profile$p.data") for p in profiles]
    is_h5 = is_hdf5.(paths)
    history, _ = read_history(joinpath(root, "history.data"))
    z = findfirst(history["center_h1"] .< 0.699)
    isnothing(z) && error("The selected run never meets the ZAMS criterion")
    zams_model = history["model_number"][z]
    final_model = maximum(history["model_number"])
    iz, il = hdf5_snapshot_indices(models, is_h5, zams_model; final_model)
    pz, pl = read_h5_profile(paths[iz]), read_h5_profile(paths[il])
    return (; models, profiles, paths, is_h5, history, zams_model, iz, il, pz, pl)
end

function m100_profile_info(profile, number)
    return Dict(
        "profile" => number,
        "model" => round(Int, header_float(profile, "model_number")),
        "age_yr" => header_float(profile, "star_age"),
        "mass_Msun" => header_float(profile, "star_mass"),
        "central_logT" => last(column(profile, "logT")),
        "central_logrho" => last(column(profile, "logRho")),
        "central_h1" => last(column(profile, "h1")),
        "central_he4" => last(column(profile, "he4")),
        "central_c12" => last(column(profile, "c12")),
        "central_o16" => last(column(profile, "o16")),
        "gamma1_min" => minimum(column(profile, "gamma1")),
        "gamma1_max" => maximum(column(profile, "gamma1")),
        "zones" => size(profile.data, 1),
        "convective_zones" => count(==(1), column(profile, "mix_type")),
    )
end

function m100_main()
    positional = filter(a -> !startswith(a, "--"), ARGS)
    stride = isempty(positional) ? 1 : parse(Int, first(positional))
    stride > 0 || error("stride must be positive")
    mkpath(OUTDIR)
    s = m100_snapshots()
    z, lastp = m100_profile_info(s.pz, s.profiles[s.iz]),
    m100_profile_info(s.pl, s.profiles[s.il])
    t_end = maximum(s.history["star_age"])
    gap = t_end - lastp["age_yr"]
    @info "M100 selected profiles" ZAMS=z last=lastp
    evolution = "The last plotted snapshot has exhausted central H and He and has an oxygen-rich post–helium-burning core; its evolved core composition differs substantially from the reference backgrounds."
    note = @sprintf(
        "The ZAMS curve uses the first plotted snapshot after central H falls below 0.699 (model %d, age %.6f Myr). The last curve is model %d at %.6f Myr, %.3f yr before the calculation endpoint; its mass is %.3f M☉. Its central mass fractions are X(H)=%.3g, X(He)=%.3g, X(C)=%.4f, and X(O)=%.4f. The expanded envelope and Γ₁ views include the cool surface and the evolved core.",
        z["model"],
        z["age_yr"]/1e6,
        lastp["model"],
        lastp["age_yr"]/1e6,
        gap,
        lastp["mass_Msun"],
        lastp["central_h1"],
        lastp["central_he4"],
        lastp["central_c12"],
        lastp["central_o16"]
    )
    caption = rhot_caption(;
        initial_mass=100,
        last_description="last plotted snapshot",
        evolution_note=evolution,
        snapshot_note=note,
    )
    plot_rho_t(
        s.pz,
        s.pl,
        z["model"],
        lastp["model"],
        z["age_yr"],
        lastp["age_yr"];
        output_basename="M100_logRho_vs_logT_ZAMS_last",
        caption_text=caption,
        last_label="Last plotted snapshot",
        overview_xlim=(3.5, 10.05),
        envelope_xlim=(3.5, 6.5),
        gamma_xlim=(3.5, 9.1),
        gamma_ylim=(1.05, 1.70),
        gamma_ticks=1.1:0.1:1.7,
    )
    diag = Dict(
        "run" => "100m-ours_reduction",
        "zams" => z,
        "last" => lastp,
        "history_final_model" => round(Int, last(s.history["model_number"])),
        "history_final_age_yr" => t_end,
        "last_profile_gap_yr" => gap,
        "zams_threshold_model" => round(Int, s.zams_model),
        "hdf5_profiles" => count(s.is_h5),
        "stride" => stride,
    )
    build = joinpath(@__DIR__, "microphysics", "build")
    mkpath(build)
    open(joinpath(build, "M100_selection.toml"), "w") do io
        return TOML.print(io, diag)
    end
    "--rho-only" in ARGS && return nothing
    grid = build_kippenhahn_v2(; root=M100_ROOT, stride, nmass=400, nx=1200)
    timeline_note = @sprintf(
        "The last plotted snapshot is model %d at %.6f Myr and %.3f M☉, %.3f yr before the history endpoint. The sampled time range is not extrapolated to that endpoint.",
        lastp["model"],
        lastp["age_yr"]/1e6,
        lastp["mass_Msun"],
        gap
    )
    core_note = "The uncolored central region around 1,000–37 yr before the calculation endpoint contains weak carbon burning below the surface-luminosity display cutoff. At the saved snapshot 37.44 yr before the endpoint, central nuclear heating is 2.854×10⁴ erg g⁻¹ s⁻¹ and thermal-neutrino cooling is 2.755×10⁷ erg g⁻¹ s⁻¹. The C/O core contracts and heats while neutrino losses dominate; uncolored does not mean zero reactions or no evolution. The last two sampled structures are at 37.44 and 1.98 yr remaining, so the late crossing of the display cutoff is interpolated and its physical timing is unresolved."
    diagnostic_note =
        reaction_display_caption() *
        "At the selected ZAMS snapshot, CNO contributes 99.9834% and pp 0.0166% of the whole star's nuclear heating. Their separate center-to-99% power boundaries are 30.27 and 55.73 M☉; the latter does not indicate significant pp luminosity. The 99% CNO power boundary is not the convective-core boundary. Convective and porosity fractions receive two normalized 3×3 smoothing passes; swirls mark mixing type 1. " *
        timeline_note *
        " " *
        core_note
    cap = kippenhahn_caption(
        grid.burn_floor; initial_mass=100, evolution_note=evolution, diagnostic_note
    )
    plot_kippenhahn_v2(
        grid; output_basename="M100_kippenhahn_hdf5", caption_text=cap, initial_mass=100
    )
    h5open(joinpath(build, "M100_kippenhahn_grid.h5"), "w") do h
        h["logtime"] = collect(grid.xgrid)
        h["mass"] = collect(grid.mass_grid)
        h["category"] = grid.category
        h["display_category"] = display_reaction_categories(grid)
        h["burning"] = UInt8.(grid.burning)
        h["log_eps_nuc"] = grid.logeps
        h["log_temperature"] = grid.logT
        h["reaction_fraction"] = grid.heat
        h["reaction_specific_heating"] = grid.reaction_rates
        h["reaction_luminosity"] = grid.reaction_luminosity
        h["stellar_surface_luminosity"] = grid.stellar_luminosity
        h["reaction_names"] = collect(grid.channels)
        h["reaction_boundary99_mass"] = grid.boundary99_outer
        h["reaction_boundary99_inner_mass"] = grid.boundary99_inner
        h["reaction_boundary99_outer_mass"] = grid.boundary99_outer
        h["reaction_power_share"] = grid.boundary99_share
        h["convective_fraction"] = grid.convective_fraction
        h["porosity_fraction"] = grid.porosity_fraction
        h["inversion_fraction"] = grid.inversion_fraction
        h["surface"] = grid.surface
        h["surface_log_temperature"] = grid.surface_logT
        HDF5.attributes(h)["run"] = "100m-ours_reduction"
        HDF5.attributes(h)["time_endpoint_yr"] = t_end
        HDF5.attributes(h)["interpolation"] = "linear in log10(time to endpoint), fractions in mass"
        HDF5.attributes(h)["burning_boundary"] = "0-99% central or 0.5-99.5% shell positive channel-power interval"
        HDF5.attributes(h)["display_min_surface_luminosity_ratio"] =
            REACTION_MIN_SURFACE_LUMINOSITY_RATIO
        HDF5.attributes(h)["luminosity_units"] = "erg/s"
        HDF5.attributes(h)["display_rule"] = "channel positive heating >5% stellar surface luminosity; full 99% production interval; strongest eligible interval wins overlaps"
        HDF5.attributes(h)["convective_smoothing"] = "two normalized 3x3 binomial passes; unsampled gaps preserved"
        return HDF5.attributes(h)["reaction_closure"] = "reaction channels sum exactly to eps_nuc for positive heating zones"
    end
    plot_logT_diagram(
        grid;
        output_basename="M100_logT_vs_time",
        caption_text=logT_caption(;
                         initial_mass=100, mass_lines=[1, 5, 10, 20, 40, 60, 80]
                     ) *
                     "\n\n" *
                     core_note,
        initial_mass=100,
        mass_lines=[1, 5, 10, 20, 40, 60, 80],
    )
    @info "M100 rho–T, Kippenhahn and time–logT PNG/PDF/captions written"
    return nothing
end

abspath(PROGRAM_FILE) == (@__FILE__) && m100_main()
