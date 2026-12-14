#!/usr/bin/env julia
# Generic driver for the "ours" (POR) MESA native-HDF5 runs, and their
# _default / _suite variants.  Reads MESA's native HDF5 LOGS directly
# (profileN.h5 / history.h5) via symlinks under archive_hdf5/<run>/LOGS.
#
# Usage:
#   julia --project=. plot_run_hdf5.jl <run> <mass> [stride]
#
# Examples:
#   julia --project=. plot_run_hdf5.jl 60m-ours_reduction 60
#   julia --project=. plot_run_hdf5.jl 30m-ours_reduction_default 30
#   julia --project=. plot_run_hdf5.jl 20m-ours_reduction_suite 20
#
# Output basenames for the standard <mass>m-ours_reduction runs keep the
# established M<mass>_... convention; other runs get a tag, e.g.
# M30_default_... or M20_suite_...
include(joinpath(@__DIR__, "plot_m300_hdf5.jl"))
using TOML

const LSUN_CGS = 3.828e33  # erg/s

function run_tag(run, mass)
    run == "$(mass)m-ours_reduction" && return ""
    m = match(r"^\d+m-(.*)$", run)
    return isnothing(m) ? "_" * replace(run, r"[^A-Za-z0-9]" => "_") : "_" * m.captures[1]
end

# ---------------------------------------------------------------------------
# Native MESA HDF5 readers (override the trimmed-schema versions in
# plot_m300_hdf5.jl).
# ---------------------------------------------------------------------------

function read_h5_profile(path)
    h5open(path, "r") do h
        names = String.(read(h["column_names"]))
        data = permutedims(Float64.(read(h["data"])))  # (nzones, ncol)
        header_names = String[]
        header_values = String[]
        for k in sort!(collect(keys(attrs(h))))
            push!(header_names, String(k))
            push!(header_values, string(attrs(h)[k]))
        end
        # build_kippenhahn_v2 needs photosphere_L and lsun for the surface
        # luminosity; derive photosphere_L from the outermost-zone luminosity
        # column (in Lsun) and supply the standard solar luminosity in erg/s.
        i_lum = findfirst(==("luminosity"), names)
        surface_lsun = i_lum === nothing ? NaN : data[1, i_lum]
        push!(header_names, "photosphere_L")
        push!(header_values, string(surface_lsun))
        push!(header_names, "lsun")
        push!(header_values, string(LSUN_CGS))
        return MesaProfile(header_names, header_values, names, data)
    end
end

function read_history(path)
    h5open(path, "r") do h
        names = String.(read(h["column_names"]))
        data = Float64.(read(h["data"]))  # (ncol, nrows)
        wanted = [
            "model_number",
            "star_age",
            "star_mass",
            "center_h1",
            "he_core_mass",
            "co_core_mass",
            "one_core_mass",
        ]
        hist = Dict{String,Vector{Float64}}()
        for (j, nm) in enumerate(names)
            nm in wanted && (hist[nm] = data[j, :])
        end
        return hist, 50.0
    end
end

function snapshots(; root)
    models, profiles = read_profiles_index(joinpath(root, "profiles.index"))
    paths = [joinpath(root, "profile$p.data") for p in profiles]
    is_h5 = is_hdf5.(paths)
    history, _ = read_history(joinpath(root, "history.data"))
    z = findfirst(history["center_h1"] .< 0.699)
    isnothing(z) && error("The selected run never meets the ZAMS criterion")
    zams_model = history["model_number"][z]
    final_model = maximum(history["model_number"])
    candidates = findall(i -> is_h5[i] && models[i] >= zams_model && models[i] <= final_model,
                         eachindex(models))
    isempty(candidates) && error("No HDF5 profiles at or after the ZAMS threshold")
    iz, il = first(candidates), last(candidates)
    pz, pl = read_h5_profile(paths[iz]), read_h5_profile(paths[il])
    return (; models, profiles, paths, is_h5, history, zams_model, iz, il, pz, pl)
end

function profile_info(profile, number)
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
        "central_eps_nuc" => last(column(profile, "eps_nuc")),
        "central_non_nuc_neu" => last(column(profile, "non_nuc_neu")),
        "gamma1_min" => minimum(column(profile, "gamma1")),
        "gamma1_max" => maximum(column(profile, "gamma1")),
        "zones" => size(profile.data, 1),
        "convective_zones" => count(==(1), column(profile, "mix_type")),
    )
end

function zams_channel_stats(profile)
    mass = column(profile, "mass")
    dm = column(profile, "dm")
    pp = max.(column(profile, "pp"), 0.0)
    cno = max.(column(profile, "cno"), 0.0)
    total = sum((pp .+ cno) .* dm)
    total > 0 || return (; cno_share=NaN, cno_boundary=NaN)
    cno_share = sum(cno .* dm) / total
    mass_asc = reverse(mass)
    dm_asc = reverse(dm)
    cno_asc = reverse(cno)
    cno_boundary = cumulative_mass_boundary(mass_asc, dm_asc, cno_asc; fraction=0.99)
    return (; cno_share, cno_boundary)
end

function mass_lines_for(mass)
    cand = [1, 2, 3, 5, 8, 10, 15, 20, 30, 40, 50, 60, 70, 80, 90]
    lines = [m for m in cand if m < mass]
    isempty(lines) && return [0.5, 1.0, 2.0, 5.0, 8.0]
    length(lines) > 7 && (lines = lines[1:7])
    return lines
end

function run_main()
    positional = filter(a -> !startswith(a, "--"), ARGS)
    length(positional) >= 2 || error("usage: plot_run_hdf5.jl <run> <mass> [stride]")
    run_name = positional[1]
    mass = parse(Int, positional[2])
    stride = length(positional) >= 3 ? parse(Int, positional[3]) : 1
    stride > 0 || error("stride must be positive")

    root = joinpath(@__DIR__, "archive_hdf5", run_name, "LOGS")
    isdir(root) || error("archive not found: $root")
    isfile(joinpath(root, "history.data")) || error("missing history.data in $root")

    tag = run_tag(run_name, mass)
    stem = "M$(mass)$(tag)"
    mkpath(OUTDIR)
    s = snapshots(; root)
    z, lastp = profile_info(s.pz, s.profiles[s.iz]),
    profile_info(s.pl, s.profiles[s.il])
    t_end = maximum(s.history["star_age"])
    gap = t_end - lastp["age_yr"]
    @info "$toggle selected profiles" run=run_name ZAMS=z last=lastp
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
        initial_mass=mass,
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
        output_basename="$(stem)_logRho_vs_logT_ZAMS_last",
        caption_text=caption,
        last_label="Last plotted snapshot",
        overview_xlim=(3.5, 10.05),
        envelope_xlim=(3.5, 6.5),
        gamma_xlim=(3.5, 9.1),
        gamma_ylim=(1.05, 1.70),
        gamma_ticks=1.1:0.1:1.7,
    )
    stats = zams_channel_stats(s.pz)
    diag = Dict(
        "run" => run_name,
        "zams" => z,
        "last" => lastp,
        "zams_cno_share" => stats.cno_share,
        "zams_cno_99_boundary_Msun" => stats.cno_boundary,
        "history_final_model" => round(Int, last(s.history["model_number"])),
        "history_final_age_yr" => t_end,
        "last_profile_gap_yr" => gap,
        "hdf5_profiles" => count(s.is_h5),
        "stride" => stride,
    )
    build = joinpath(@__DIR__, "microphysics", "build")
    mkpath(build)
    open(joinpath(build, "$(stem)_selection.toml"), "w") do io
        return TOML.print(io, diag)
    end
    "--rho-only" in ARGS && return nothing
    grid = build_kippenhahn_v2(; root, stride, nmass=400, nx=1200)
    timeline_note = @sprintf(
        "The last plotted snapshot is model %d at %.6f Myr and %.3f M☉, %.3f yr before the history endpoint. The sampled time range is not extrapolated to that endpoint.",
        lastp["model"],
        lastp["age_yr"]/1e6,
        lastp["mass_Msun"],
        gap
    )
    core_note = @sprintf(
        "The uncolored central region near the end of the calculation contains weak carbon burning below the surface-luminosity display cutoff. At the saved snapshot %.2f yr before the endpoint, central nuclear heating is %.3g erg g⁻¹ s⁻¹ and thermal-neutrino cooling is %.3g erg g⁻¹ s⁻¹. The C/O core contracts and heats while neutrino losses dominate; uncolored does not mean zero reactions or no evolution.",
        gap, lastp["central_eps_nuc"], lastp["central_non_nuc_neu"]
    )
    diagnostic_note =
        reaction_display_caption() *
        @sprintf(
            "At the selected ZAMS snapshot, CNO contributes %.4f%% of the whole star's hydrogen-burning nuclear heating and pp the remaining %.4f%%; the 99%% CNO power boundary lies at %.2f M☉ and is not the convective-core boundary. Convective and porosity fractions receive two normalized 3×3 smoothing passes; swirls mark mixing type 1. ",
            100.0 * stats.cno_share, 100.0 * (1 - stats.cno_share), stats.cno_boundary
        ) *
        timeline_note *
        " " *
        core_note
    cap = kippenhahn_caption(
        grid.burn_floor; initial_mass=mass, evolution_note=evolution, diagnostic_note
    )
    plot_kippenhahn_v2(
        grid; output_basename="$(stem)_kippenhahn_hdf5", caption_text=cap, initial_mass=mass
    )
    h5open(joinpath(build, "$(stem)_kippenhahn_grid.h5"), "w") do h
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
        HDF5.attributes(h)["run"] = run_name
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
    lines = mass_lines_for(mass)
    plot_logT_diagram(
        grid;
        output_basename="$(stem)_logT_vs_time",
        caption_text=logT_caption(;
                         initial_mass=mass, mass_lines=lines
                     ) *
                     "\n\n" *
                     core_note,
        initial_mass=mass,
        mass_lines=lines,
    )
    @info "$stem rho–T, Kippenhahn and time–logT PNG/PDF/captions written"
    return nothing
end

abspath(PROGRAM_FILE) == (@__FILE__) && run_main()
