#!/usr/bin/env julia
"""Saved-profile diagnostics and paper figures F1, F4, F5, and F10.

No evolution calculations are performed. Stellar profiles are HDF5-only.
Run: julia --startup-file=no microphysics/paper_profile_figures.jl
Outputs are written to julia_plots/paper_v2 and microphysics/build/paper_v2/profiles;
the earlier paper/ and paper_profiles/ products are left unchanged.
"""
module PaperProfiles

include(joinpath(@__DIR__, "..", "plot_m300_hdf5.jl"))
using Statistics
using TOML
using Dates

const BASE = normpath(joinpath(@__DIR__, ".."))
const PAPER = joinpath(BASE, "julia_plots", "paper_v2")
const BUILD = joinpath(@__DIR__, "build", "paper_v2", "profiles")
const ARAD = 7.5657e-15
const KGAS = 1.380649e-16 / 1.66053906660e-24
const POR_COLOR = RGBf(0.48, 0.20, 0.62)
const SUPER_COLOR = RGBf(0.05, 0.34, 0.65)
const METHOD_COLORS = [POR_COLOR, SUPER_COLOR]
const METHODS = ["Porosity", "Implicit reduction"]
const BETA_LEVELS = [0.10, 0.15, 0.20]
const SCAN_RUNS = [
    "30m-normal_reduction",
    "30m-mlt++_reduction",
    "30m-ours_reduction",
    "30m-supereduction_a=2_reduction",
    "80m-ours_reduction",
    "80m-supereduction_a=2_reduction",
    "100m-ours_reduction",
    "100m-supereduction_a=2_reduction",
]

"""Keep the final restart branch, discarding superseded models and ages."""
function branch_indices(models, ages)
    length(models) == length(ages) || throw(DimensionMismatch())
    keep = Int[]
    next_model, next_age = Inf, Inf
    for i in reverse(eachindex(models))
        if isfinite(models[i]) &&
            isfinite(ages[i]) &&
            models[i] < next_model &&
            ages[i] < next_age
            push!(keep, i)
            next_model, next_age = models[i], ages[i]
        end
    end
    return reverse!(keep)
end

function full_history(path)
    lines = readlines(path)
    names = String.(split(lines[6]))
    rows = [parse.(Float64, split(s)) for s in lines[7:end] if !isempty(strip(s))]
    data = permutedims(reduce(hcat, rows))
    im, it = findfirst(==("model_number"), names), findfirst(==("star_age"), names)
    keep = branch_indices(data[:, im], data[:, it])
    return Dict(name => data[keep, j] for (j, name) in enumerate(names))
end

"""Return contiguous positive density rises, with a native-data contrast gate."""
function inversion_intervals(radius, logrho; min_contrast=1e-3, min_edges=2)
    length(radius) == length(logrho) || throw(DimensionMismatch())
    segments = UnitRange{Int}[]
    start = 0
    n = length(radius)
    for j in 1:n
        rising =
            j < n &&
            isfinite(radius[j]) &&
            isfinite(radius[j + 1]) &&
            isfinite(logrho[j]) &&
            isfinite(logrho[j + 1]) &&
            radius[j + 1] > radius[j] &&
            logrho[j + 1] > logrho[j]
        if rising && start == 0
            start = j
        elseif !rising && start > 0
            if j - start >= min_edges && logrho[j] - logrho[start] >= min_contrast
                push!(segments, start:j)
            end
            start = 0
        end
    end
    return segments
end

"""First outward beta crossing; NaN means invalid/undefined, Inf means absent."""
function inflation_base(radius, beta, threshold)
    length(radius) == length(beta) || throw(DimensionMismatch())
    all(diff(radius) .> 0) || return NaN
    all(isfinite, beta) || return NaN
    all(0 .< beta .<= 1.001) || return NaN
    beta[1] < threshold && return NaN
    j = findfirst(<(threshold), beta)
    j === nothing && return Inf
    j == 1 && return NaN
    fraction = (threshold - beta[j - 1]) / (beta[j] - beta[j - 1])
    return exp(log(radius[j - 1]) + fraction * log(radius[j] / radius[j - 1]))
end

"""
Magnitude of the saved gradient-based support.

The archived `L_div_Ledd_effective` column is signed because it is built from
the signed `gradT`; the current opacity hook triggers on `abs(gradT)`.
"""
support_magnitude(q) = abs(q)

"""
Multiplier from one opacity-factor call at saved support `q`.

The hook resets its memory target to unity on every call, so the saved factor
is algebraic rather than a persistent relaxation:
`f = 1 - alpha + alpha / (1 + max(|q| - 0.8, 0))`.
"""
function closure_multiplier(q, alpha)
    return 1 - alpha + alpha / (1 + max(support_magnitude(q) - 0.8, 0.0))
end

struct Envelope
    run::String
    path::String
    model::Int
    age::Float64
    hcenter::Float64
    hecenter::Float64
    rstar::Float64
    radius::Vector{Float64}
    logrho::Vector{Float64}
    logtemp::Vector{Float64}
    mass::Vector{Float64}
    beta::Vector{Float64}
    beta_ideal::Vector{Float64}
    support::Vector{Float64}
    support_physical::Vector{Float64}
    factor::Vector{Float64}
    opacity::Vector{Float64}
    convection::BitVector
    inversions::Vector{UnitRange{Int}}
    bases::Vector{Float64}
end

function envelope(run, path)
    is_hdf5(path) || error("Non-HDF5 stellar profile refused: $path")
    p = read_h5_profile(path)
    # Sort in physical outward order; all derived gradients use this ordering.
    order = sortperm(column(p, "logR"))
    getcol(name) = Vector{Float64}(column(p, name)[order])
    radius = 10.0 .^ getcol("logR")
    logrho, logtemp, logpressure = getcol("logRho"), getcol("logT"), getcol("logP")
    beta = 1 .- (ARAD / 3) .* 10.0 .^ (4 .* logtemp .- logpressure)
    ideal = KGAS .* 10.0 .^ (logrho .+ logtemp .- logpressure) ./ getcol("mu")
    support = getcol("L_div_Ledd_effective")  # signed: built from signed gradT
    support_physical = 4 .* (1 .- beta) .* getcol("gradT")
    bases = [inflation_base(radius, beta, threshold) for threshold in BETA_LEVELS]
    return Envelope(
        run,
        path,
        round(Int, header_float(p, "model_number")),
        header_float(p, "star_age"),
        header_float(p, "center_h1"),
        header_float(p, "center_he4"),
        header_float(p, "photosphere_r"),
        radius,
        logrho,
        logtemp,
        getcol("mass"),
        beta,
        ideal,
        support,
        support_physical,
        getcol("extra_opacity_factor"),
        10.0 .^ getcol("log_opacity"),
        BitVector(getcol("mix_type") .== 1),
        inversion_intervals(radius, logrho),
        bases,
    )
end

struct ProfileRecord
    run::String
    profile::Int
    model::Int
    age::Float64
    hcenter::Float64
    hecenter::Float64
    rstar::Float64
    bases::Vector{Float64}
    inflation::Vector{Float64}
    inversion_amplitude::Float64
    inversion_mass::Float64
    factor_min::Float64
    alpha_median::Float64
    alpha_p05::Float64
    alpha_p95::Float64
    closure_max_error::Float64
    support_max::Float64
    beta_min::Float64
    pressure_ratio_median::Float64
end

function record(e::Envelope, number)
    inflation = [
        if isinf(b)
            0.0
        elseif isfinite(b) && b > 0
            max(0.0, e.rstar / b - 1)
        else
            NaN
        end for b in e.bases
    ]
    amplitude = maximum(
        (e.logrho[last(s)] - e.logrho[first(s)] for s in e.inversions); init=0.0
    )
    inverted_mass = sum(
        (e.mass[last(s)] - e.mass[first(s)] for s in e.inversions); init=0.0
    )
    target = 1 ./ (1 .+ max.(support_magnitude.(e.support) .- 0.8, 0.0))
    active =
        isfinite.(e.support) .& (support_magnitude.(e.support) .> 0.85) .&
        (e.factor .< 1 - 1e-6)
    alpha = (1 .- e.factor[active]) ./ (1 .- target[active])
    aa = isempty(alpha) ? fill(NaN, 3) : quantile(alpha, [0.5, 0.05, 0.95])
    prediction = closure_multiplier.(e.support, 0.10)
    # Ideal-gas pressure is a consistency check in hot, H-rich envelope zones,
    # not a replacement for EOS pressure in the main diagnostic.
    hot =
        (e.logtemp .> 4.5) .& (e.logtemp .< 6.5) .& (e.beta .> 0) .&
        isfinite.(e.beta_ideal) .& (e.beta_ideal .> 0)
    ratio = any(hot) ? median(e.beta[hot] ./ e.beta_ideal[hot]) : NaN
    return ProfileRecord(
        e.run,
        number,
        e.model,
        e.age,
        e.hcenter,
        e.hecenter,
        e.rstar,
        e.bases,
        inflation,
        amplitude,
        inverted_mass,
        minimum(e.factor),
        aa...,
        maximum(abs.(e.factor .- prediction)),
        maximum(support_magnitude.(e.support)),
        minimum(e.beta),
        ratio,
    )
end

function scan_run(run)
    logs = joinpath(BASE, "archive_hdf5", run, "LOGS")
    history = full_history(joinpath(logs, "history.data"))
    allowed = Set(round.(Int, history["model_number"]))
    models, numbers = read_profiles_index(joinpath(logs, "profiles.index"))
    records = ProfileRecord[]
    for (model, number) in zip(models, numbers)
        model in allowed || continue
        path = joinpath(logs, "profile$number.data")
        is_hdf5(path) || continue
        e = envelope(run, path)
        e.age <= last(history["star_age"]) || continue
        push!(records, record(e, number))
    end
    sort!(records; by=r -> r.age)
    return records, history
end

function write_records(records)
    path = joinpath(BUILD, "profile_diagnostics.csv")
    open(path, "w") do io
        println(
            io,
            join(
                [
                    "run",
                    "profile",
                    "model",
                    "age_yr",
                    "center_h1",
                    "center_he4",
                    "photosphere_Rsun",
                    "rbase_beta010_Rsun",
                    "rbase_beta015_Rsun",
                    "rbase_beta020_Rsun",
                    "inflation_beta010",
                    "inflation_beta015",
                    "inflation_beta020",
                    "inversion_log10_contrast",
                    "inversion_mass_Msun",
                    "factor_min",
                    "alpha_median",
                    "alpha_p05",
                    "alpha_p95",
                    "closure_alpha010_max_error",
                    "support_max",
                    "beta_min",
                    "pressure_ratio_hot_envelope",
                    "profile_sha256",
                ],
                ",",
            ),
        )
        for r in records
            println(
                io,
                join(
                    [
                        r.run,
                        r.profile,
                        r.model,
                        r.age,
                        r.hcenter,
                        r.hecenter,
                        r.rstar,
                        r.bases...,
                        r.inflation...,
                        r.inversion_amplitude,
                        r.inversion_mass,
                        r.factor_min,
                        r.alpha_median,
                        r.alpha_p05,
                        r.alpha_p95,
                        r.closure_max_error,
                        r.support_max,
                        r.beta_min,
                        r.pressure_ratio_median,
                        bytes2hex(
                            sha256(
                                read(
                                    joinpath(
                                        BASE,
                                        "archive_hdf5",
                                        r.run,
                                        "LOGS",
                                        "profile$(r.profile).data",
                                    ),
                                ),
                            ),
                        ),
                    ],
                    ",",
                ),
            )
        end
    end
    return path
end

function matched_envelope(records, run; htarget=0.30)
    rr = filter(r -> r.run == run && r.hcenter > 0.01, records)
    isempty(rr) && error("No H-burning profiles for $run")
    r = rr[argmin(abs.([r.hcenter for r in rr] .- htarget))]
    abs(r.hcenter - htarget) < 0.025 ||
        error("No phase-matched profile near Hc=$htarget for $run")
    path = joinpath(BASE, "archive_hdf5", run, "LOGS", "profile$(r.profile).data")
    return envelope(run, path)
end

"""Midpoint support for classified samples, never crossing declared large gaps."""
function episode_intervals(times, inflated; maxgap=Inf)
    length(times) == length(inflated) || throw(DimensionMismatch())
    result = Tuple{Float64,Float64}[]
    for i in eachindex(times)
        inflated[i] || continue
        left = if i > 1 && times[i] - times[i - 1] <= maxgap
            (times[i] + times[i - 1]) / 2
        else
            times[i]
        end
        right = if i < length(times) && times[i + 1] - times[i] <= maxgap
            (times[i] + times[i + 1]) / 2
        else
            times[i]
        end
        push!(result, (left, right))
    end
    return result
end

function style_axis(fig, position; kwargs...)
    return Axis(
        fig[position...];
        xgridvisible=false,
        ygridvisible=false,
        xticklabelsize=15,
        yticklabelsize=15,
        xlabelsize=18,
        ylabelsize=18,
        kwargs...,
    )
end

function panel!(ax::Axis, label)
    return text!(
        ax,
        0.015,
        0.97;
        text=label,
        space=:relative,
        fontsize=16,
        font=:bold,
        align=(:left, :top),
    )
end

function save_figure(fig, stem, caption; inputs=String[], extra=Dict())
    mkpath(PAPER)
    save(joinpath(PAPER, "$stem.png"), fig; px_per_unit=1.5)
    save(joinpath(PAPER, "$stem.pdf"), fig)
    normalized_caption = join(strip.(split(strip(caption), '\n')), "\n")
    write(joinpath(PAPER, "$stem.caption.md"), normalized_caption * "\n")
    meta = Dict{String,Any}(
        "date" => string(Dates.today()),
        "generator" => "microphysics/paper_profile_figures.jl",
        "generator_sha256" => bytes2hex(sha256(read(@__FILE__))),
        "julia_version" => string(VERSION),
        "package_versions" => Dict(
            "HDF5" => string(Base.pkgversion(HDF5)),
            "CairoMakie" => string(Base.pkgversion(CairoMakie)),
            "Interpolations" => string(Base.pkgversion(Interpolations)),
        ),
        "included_dependencies" => [
            Dict("path" => relpath(p, BASE), "sha256" => bytes2hex(sha256(read(p)))) for
            p in [
                joinpath(BASE, "plot_m300_hdf5.jl"),
                joinpath(@__DIR__, "rhot_plot.jl"),
                joinpath(@__DIR__, "figure_captions.jl"),
                joinpath(@__DIR__, "kippenhahn_v2.jl"),
                joinpath(@__DIR__, "kippenhahn_logT.jl"),
            ]
        ],
        "diagnostics_sha256" =>
            bytes2hex(sha256(read(joinpath(BUILD, "profile_diagnostics.csv")))),
        "run_provenance_inputs" => [
            Dict("path" => relpath(p, BASE), "sha256" => bytes2hex(sha256(read(p)))) for
            run in SCAN_RUNS for p in [
                joinpath(BASE, "archive_hdf5", run, "LOGS", "history.data"),
                joinpath(BASE, "archive_hdf5", run, "LOGS", "profiles.index"),
                joinpath(BASE, "archive_hdf5", run, "trim_manifest.json"),
            ]
        ],
        "source_profiles" => [
            Dict("path" => relpath(p, BASE), "sha256" => bytes2hex(sha256(read(p)))) for
            p in unique(inputs)
        ],
        "details" => extra,
    )
    open(joinpath(BUILD, "$stem.toml"), "w") do io
        return TOML.print(io, meta)
    end
    write(
        joinpath(PAPER, "$(stem)_meta.md"),
        """
# Figure provenance

- Generated $(Dates.today()) using Julia $(VERSION).
- Script: `microphysics/paper_profile_figures.jl`.
- Reproduce: `julia --startup-file=no microphysics/paper_profile_figures.jl`.
- Source hashes, selected inputs, and settings: `$(relpath(BUILD, BASE))/$stem.toml`.
- Numeric per-profile diagnostics: `$(relpath(BUILD, BASE))/profile_diagnostics.csv`.
- Stellar archive and previous figure artifacts are unchanged.
""",
    )
    return println("Wrote $stem")
end

function plot_f1(records)
    selected = [
        matched_envelope(records, "30m-ours_reduction"),
        matched_envelope(records, "80m-ours_reduction"),
        matched_envelope(records, "100m-ours_reduction"),
    ]
    fig = Figure(; size=(1280, 800), figure_padding=(18, 25, 15, 18))
    ax = style_axis(
        fig, (1, 1); xlabel="|q| (gradient-based support)", ylabel="Opacity multiplier"
    )
    q = collect(range(0.6, 2.5; length=400))
    for (alpha, color, label) in zip(
        [0.05, 0.10, 0.33],
        [:gray50, POR_COLOR, :darkorange3],
        ["α = 0.05", "α = 0.10 (inspected source)", "α = 0.33"],
    )
        lines!(
            ax,
            q,
            1 .- alpha .+ alpha ./ (1 .+ max.(q .- 0.8, 0));
            color,
            linewidth=2.2,
            label,
        )
    end
    vlines!(ax, [0.8]; color=:gray45, linestyle=:dot)
    axislegend(ax; position=:lb, labelsize=14)
    ax2 = style_axis(fig, (1, 2); xlabel="|q| (saved profile)", ylabel="Saved multiplier")
    for (e, color, label) in
        zip(selected, [:gray45, SUPER_COLOR, POR_COLOR], ["30 M☉", "80 M☉", "100 M☉"])
        qabs = support_magnitude.(e.support)
        keep = (e.logtemp .< 6.5) .& (qabs .> 0.75)
        scatter!(ax2, qabs[keep], e.factor[keep]; color=(color, 0.6), markersize=4, label)
    end
    qq = collect(range(0.75, 1.15; length=200))
    lines!(
        ax2,
        qq,
        0.9 .+ 0.1 ./ (1 .+ max.(qq .- 0.8, 0));
        color=:black,
        linestyle=:dash,
        linewidth=1.5,
        label="α = 0.10 diagnostic",
    )
    axislegend(ax2; position=:lb, labelsize=13)
    e = last(selected)
    ax3 = style_axis(fig, (2, 1); xlabel="log₁₀(T / K)", ylabel="log₁₀(κ / cm² g⁻¹)")
    ax4 = style_axis(fig, (2, 2); xlabel="log₁₀(T / K)", ylabel="Gradient-based support")
    sel = (e.logtemp .>= 4.3) .& (e.logtemp .<= 6.3)
    lines!(ax3, e.logtemp[sel], log10.(e.opacity[sel]); color=POR_COLOR, linewidth=2)
    lines!(
        ax4,
        e.logtemp[sel],
        e.support[sel];
        color=POR_COLOR,
        linewidth=2,
        label="Signed q (saved)",
    )
    lines!(
        ax4,
        e.logtemp[sel],
        e.support[sel] ./ e.factor[sel];
        color=:gray35,
        linestyle=:dash,
        linewidth=1.7,
        label="Signed q / f (fixed structure)",
    )
    hlines!(ax4, [1]; color=:black, linestyle=:dot)
    axislegend(ax4; position=:lb, labelsize=12)
    for (axis, text) in zip([ax, ax2, ax3, ax4], ["(a)", "(b)", "(c)", "(d)"])
        panel!(axis, text)
    end
    return save_figure(
        fig,
        "F1_porosity_mechanism",
        """
**Local opacity modification and its archived signature.** (a) The algebraic
multiplier f = 1 − α + α/[1 + max(|q| − 0.8, 0)] for three coefficients. The
α = 0.10 curve is the coefficient in the inspected current source; the other
two are illustrative. The hook resets its saved memory target to unity on every
call, so the archived multiplier is this algebraic function and is not a
persistent relaxation. The trigger uses |∇T|. (b) Native envelope zones near
central H = 0.30 in the local 30-, 80-, and 100-M☉ porosity runs, compared with
the α = 0.10 reconstruction evaluated at the saved |q|. The source snapshot and
its mapping to these archive runs are author-confirmed; the residuals are a
saved-state consistency check, not an independent source-identity proof.
(c) Saved opacity through the local 100-M☉ envelope at model $(e.model), central
H = $(round(e.hcenter; digits=5)). (d) Its gradient-based support diagnostics.
The saved q is signed with ∇T, so its sign carries the force direction, while
the multiplier uses |q|; q/f is the original-opacity coupling on the same fixed
structure, not a separately evolved standard model. The saved q uses the
extras' radiation constant a = 7.5646×10⁻¹⁵ erg cm⁻³ K⁻⁴;
reconstructing it with 7.5657×10⁻¹⁵ changes it by 1.45×10⁻⁴ fractionally.
How the solution-dependent multiplier enters MESA's opacity derivatives is not
verified, so the archived states test the multiplier algebra rather than a
proven differentiable closure. The comparison does not measure clump statistics
or establish a unique first-principles porosity law.
""";
        inputs=[e.path for e in selected],
    )
end

function plot_f4(records)
    fig = Figure(; size=(1330, 1120), figure_padding=(18, 25, 18, 20))
    inputs = String[]
    for (col, mass) in enumerate([80, 100])
        es = [
            matched_envelope(records, "$(mass)m-$suffix") for
            suffix in ["ours_reduction", "supereduction_a=2_reduction"]
        ]
        axs = [
            style_axis(
                fig,
                (row, col);
                xlabel=row == 4 ? "Radius / R☉" : "",
                ylabel=[
                    "log₁₀(ρ / g cm⁻³)",
                    "Pgas / Ptotal",
                    "Radiative support",
                    "Opacity multiplier",
                ][row],
            ) for row in 1:4
        ]
        for (i, e) in enumerate(es)
            push!(inputs, e.path)
            mask = (e.logtemp .< 6.3) .& (e.radius .< 1.02 * e.rstar)
            color = METHOD_COLORS[i]
            label = @sprintf("%s; Hc = %.4f", METHODS[i], e.hcenter)
            for (ax, y) in zip(axs, [e.logrho, e.beta, e.support_physical, e.factor])
                lines!(ax, e.radius[mask], y[mask]; color, linewidth=2, label)
                if isfinite(e.bases[2]) && e.bases[2] < e.rstar
                    vlines!(
                        ax, [e.bases[2]]; color=(color, 0.75), linestyle=:dash, linewidth=1
                    )
                end
            end
            for interval in e.inversions
                any(mask[interval]) || continue
                lines!(axs[1], e.radius[interval], e.logrho[interval]; color, linewidth=5)
            end
            ginvert = 4 .* (1 .- e.beta) ./ (4 .- 3 .* e.beta)
            lines!(
                axs[3],
                e.radius[mask],
                ginvert[mask];
                color=(color, 0.65),
                linestyle=:dash,
                linewidth=1,
            )
        end
        hlines!(axs[2], [0.15]; color=:gray35, linestyle=:dot)
        hlines!(axs[3], [1.0]; color=:gray35, linestyle=:dot)
        axislegend(axs[1]; position=:rt, labelsize=12)
        Label(fig[0, col], "$mass M☉"; fontsize=20, tellwidth=false)
        for row in 1:4
            panel!(axs[row], "($(Char('a' + (col - 1) * 4 + row - 1)))")
        end
    end
    return save_figure(
        fig,
        "F4_matched_envelopes",
        """
**Matched H-burning envelopes at 80 and 100 M☉.** Saved profiles nearest
central H = 0.30 are used independently for each configuration, with actual
abundances in the legends. Radii are absolute. Heavy density segments identify
contiguous outward density rises of at least two native zone edges and
0.001 dex total contrast; the unaltered density trace remains visible.
Dashed vertical lines mark first outward Pgas/Ptotal = 0.15 crossings.
Gas pressure is reconstructed as EOS pressure minus aT⁴/3 with
a = 7.5657×10⁻¹⁵ erg cm⁻³ K⁻⁴; invalid profiles would remain unclassified.
The radiative-support panel uses 4(1−β)∇T, assuming hydrostatic diffusion.
Colored dashed support curves show the ideal-gas/radiation, constant-
composition density-inversion threshold 4(1−β)/(4−3β), not a general EOS
instability boundary. The opacity multiplier remains unity in the saved
implicit-reduction profiles. Source-level closure is established for the 60-
and 100-M☉ pairs (identical extras; active differences limited to the opacity
hook and the superadiabatic-reduction controls); the 80-M☉ pair is shown as an
archived comparison. The figures alone do not isolate every archived-state
difference to a single switch.
""";
        inputs,
    )
end

function plot_f5(records, histories)
    fig = Figure(; size=(1300, 1130), figure_padding=(20, 26, 16, 20))
    axs = [
        style_axis(
            fig,
            (row, 1);
            xlabel=row == 5 ? "Age / Myr" : "",
            ylabel=[
                "Radius / R☉",
                "(R − rbase) / rbase",
                "Inversion / dex",
                "log₁₀(|Ṁ| / M☉ yr⁻¹)",
                "log₁₀(Δt / yr)",
            ][row],
        ) for row in 1:5
    ]
    for (i, suffix) in enumerate(["ours_reduction", "supereduction_a=2_reduction"])
        run = "100m-$suffix"
        rr = filter(r -> r.run == run && 0.01 < r.hcenter < 0.699, records)
        age = [r.age / 1e6 for r in rr]
        inflated = [isfinite(r.inflation[2]) && r.inflation[2] > 0.05 for r in rr]
        # Explicit 0.05-Myr cap; classification never bridges larger sample gaps.
        intervals = episode_intervals(age, inflated; maxgap=0.05)
        for (left, right) in intervals
            for ax in axs
                vspan!(ax, left, right; color=(METHOD_COLORS[i], 0.035))
            end
        end
        lines!(
            axs[1],
            age,
            [r.rstar for r in rr];
            color=METHOD_COLORS[i],
            linewidth=2,
            label=METHODS[i],
        )
        lines!(
            axs[1],
            age,
            [isfinite(r.bases[2]) ? r.bases[2] : NaN for r in rr];
            color=METHOD_COLORS[i],
            linestyle=:dash,
            linewidth=1.5,
        )
        lines!(
            axs[2], age, [r.inflation[2] for r in rr]; color=METHOD_COLORS[i], linewidth=1.7
        )
        scatter!(
            axs[2],
            age,
            [r.inflation[2] for r in rr];
            color=(METHOD_COLORS[i], 0.5),
            markersize=2.5,
        )
        lines!(
            axs[3],
            age,
            [r.inversion_amplitude for r in rr];
            color=METHOD_COLORS[i],
            linewidth=1.7,
        )
        h = histories[run]
        sel = (h["center_h1"] .< 0.699) .& (h["center_h1"] .> 0.01)
        winds = copy(h["log_abs_mdot"][sel])
        winds[winds .<= -90] .= NaN
        lines!(
            axs[4], h["star_age"][sel] ./ 1e6, winds; color=METHOD_COLORS[i], linewidth=1.3
        )
        lines!(
            axs[5],
            h["star_age"][sel] ./ 1e6,
            h["log_dt"][sel];
            color=METHOD_COLORS[i],
            linewidth=1.3,
        )
        open(joinpath(BUILD, "$(run)_inflated_samples.csv"), "w") do io
            println(io, "age_Myr,left_midpoint_Myr,right_midpoint_Myr")
            k = 0
            for j in eachindex(rr)
                inflated[j] || continue
                k += 1
                println(io, "$(age[j]),$(intervals[k][1]),$(intervals[k][2])")
            end
        end
    end
    hlines!(axs[2], [0.05]; color=:gray40, linestyle=:dot)
    for (j, ax) in enumerate(axs)
        xlims!(ax, 0, 2.8)
        panel!(ax, "($(Char('a' + j - 1)))")
    end
    # Keep potentially extreme late-time radius changes from obscuring H-burning.
    axs[1].yscale = log10
    axs[1].ylabel = "Radius / R☉ (log scale)"
    axislegend(axs[1]; position=(0.50, 1.0), labelsize=14)
    return save_figure(
        fig,
        "F5_inflation_episodes",
        """
**Inflation during core-H burning and the numerical/wind context in the two
100-M☉ configurations.** Only 0.01 < central H < 0.699 is shown, excluding
ordinary post-main-sequence expansion from this primary inflation diagnostic.
Solid radius curves are photospheric radii; dashed curves locate the first
outward β = 0.15 crossing where one exists. Inflation is I = (R−rbase)/rbase
and is classified at I > 0.05. Points in the inflation panel are native profile
samples. Pale bands show midpoint-supported classifications, separately colored
by treatment; they are sampling-based interval estimates, not exact
onset/ending times. No band extends across a profile gap exceeding 0.05 Myr.
Density-inversion strength is the largest contiguous native outward rise in
log₁₀ρ with the F4 contrast gate. Wind and timestep curves use the cleaned
native histories; a recorded log mass-loss sentinel of −99 is excluded from
logarithmic wind lines. Each curve ends at its own last archived state. The
author-supplied workbook records phase_Si_Burn for the 100-M☉ porosity run and
min_timestep_limit for the implicit run; a phase-entry stop is not silicon
depletion or a demonstrated collapse, and the timestep-limit termination is not
by itself evidence for an inflation mechanism. The sampled H-burning M100
structures satisfy this inflation criterion throughout the shown coverage; the
figure does not invent an inflation onset or ending within that interval.
Inflation, density inversion, and a nonunity multiplier are distinct
diagnostics. Their shared timing with wind proxies and shortened timesteps does
not establish a causal wind-launching or solver-failure mechanism.
""";
        extra=Dict(
            "beta_threshold" => 0.15,
            "inflation_threshold" => 0.05,
            "maximum_episode_gap_Myr" => 0.05,
        ),
    )
end

function plot_f10(records)
    fig = Figure(; size=(1350, 830), figure_padding=(20, 25, 18, 18))
    ax1 = style_axis(
        fig, (1, 1); xlabel="Age / Myr", ylabel="Inflation index (100 M☉ porosity)"
    )
    rr = filter(r -> r.run == "100m-ours_reduction" && 0.01 < r.hcenter < 0.699, records)
    age = [r.age / 1e6 for r in rr]
    for (j, color) in enumerate([:gray40, POR_COLOR, SUPER_COLOR])
        lines!(
            ax1,
            age,
            [r.inflation[j] for r in rr];
            color,
            linewidth=1.5,
            label=@sprintf("β threshold = %.2f", BETA_LEVELS[j])
        )
    end
    axislegend(ax1; position=(0.50, 1.0), labelsize=12)
    ax2 = style_axis(fig, (1, 2); xlabel="Age / Myr", ylabel="10⁶ × (inferred α − 0.10)")
    ax3 = style_axis(
        fig, (2, 1); xlabel="Age / Myr", ylabel="Max |saved f − fα=0.10|", yscale=log10
    )
    for (mass, color) in zip([30, 80, 100], [:gray40, SUPER_COLOR, POR_COLOR])
        rs = filter(
            r ->
                r.run == "$(mass)m-ours_reduction" &&
                r.hcenter < 0.699 &&
                isfinite(r.alpha_median),
            records,
        )
        t = [r.age / 1e6 for r in rs]
        delta_alpha = 1e6 .* ([r.alpha_median for r in rs] .- 0.1)
        lines!(ax2, t, delta_alpha; color, linewidth=1.3, label="$mass M☉")
        scatter!(ax2, t, delta_alpha; color, markersize=2)
        lines!(ax3, t, max.([r.closure_max_error for r in rs], 1e-10); color, linewidth=1.3)
    end
    hlines!(ax2, [0.0]; color=:black, linestyle=:dash)
    axislegend(ax2; position=(0.50, 1.0), labelsize=12)
    ax4 = style_axis(
        fig,
        (2, 2);
        xlabel="Inflation index (β = 0.15)",
        ylabel="Largest density inversion / dex",
    )
    for (suffix, color, label) in
        zip(["ours_reduction", "supereduction_a=2_reduction"], METHOD_COLORS, METHODS)
        rs = filter(
            r ->
                r.run == "100m-$suffix" &&
                0.01 < r.hcenter < 0.699 &&
                isfinite(r.inflation[2]),
            records,
        )
        scatter!(
            ax4,
            [r.inflation[2] for r in rs],
            [r.inversion_amplitude for r in rs];
            color=(color, 0.45),
            markersize=4,
            label,
        )
    end
    axislegend(ax4; position=(0.50, 1.0), labelsize=12)
    for (axis, text) in zip([ax1, ax2, ax3, ax4], ["(a)", "(b)", "(c)", "(d)"])
        panel!(axis, text)
    end
    return save_figure(
        fig,
        "F10_diagnostic_audit",
        """
**Analysis sensitivity and closure consistency.** (a) Inflation during
core-H burning in the 100-M☉ porosity configuration for three pressure-ratio
thresholds, excluding post-MS expansion. Undefined crossings remain
unclassified; no crossing means zero inflation by that threshold. (b) Median
zonewise α, displayed as 10⁶(α−0.10), inferred from
(1−f)/[1−1/(1+max(|q|−0.8,0))] in active zones with |q| > 0.85. (c) Maximum
native-zone multiplier residual against the α = 0.10 algebraic rule evaluated
at |q| for the porosity configurations; the implicit configuration is absent
because its saved multiplier is unity. Deviations can reveal evaluation lag,
parameter-history differences, or residual numerical state effects; the plot
does not prove which. (d) Inflation versus direct inversion strength in native
core-H-burning 100-M☉ snapshots (0.01 < central H < 0.699). Points are
snapshots, not time-weighted population measurements. All treatment curves use
their full available post-proxy coverage, which differs. These are sensitivity
and implementation checks; they do not establish evolution-code resolution
convergence or multidimensional physical accuracy.
""";
        extra=Dict(
            "beta_thresholds" => BETA_LEVELS,
            "alpha_fit_minimum_q" => 0.85,
            "closure_test_alpha" => 0.10,
        ),
    )
end

function write_summary(records, selections)
    data = Dict{String,Any}()
    for run in SCAN_RUNS
        rr = filter(r -> r.run == run, records)
        post = filter(r -> r.hcenter < 0.699, rr)
        active = filter(r -> isfinite(r.alpha_median), post)
        data[run] = Dict(
            "profiles" => length(rr),
            "post_proxy_profiles" => length(post),
            "invalid_beta015_profiles" => count(r -> isnan(r.inflation[2]), post),
            "inflated_beta015_profiles" => count(r -> r.inflation[2] > 0.05, post),
            "inverted_profiles" => count(r -> r.inversion_amplitude > 0, post),
            "maximum_inflation" => maximum(
                [r.inflation[2] for r in post if isfinite(r.inflation[2])]; init=0.0
            ),
            "maximum_inversion_dex" =>
                maximum([r.inversion_amplitude for r in post]; init=0.0),
            "minimum_factor" => minimum([r.factor_min for r in rr]),
            "active_alpha_profile_median" =>
                isempty(active) ? NaN : median([r.alpha_median for r in active]),
            "median_hot_pressure_ratio" =>
                median(filter(isfinite, [r.pressure_ratio_median for r in post])),
        )
    end
    data["matched_profiles"] = [
        Dict(
            "run" => e.run,
            "model" => e.model,
            "path" => relpath(e.path, BASE),
            "Hc" => e.hcenter,
            "radius_Rsun" => e.rstar,
            "rbase_beta015_Rsun" => e.bases[2],
            "inflation" => record(e, 0).inflation[2],
            "inversion_dex" => record(e, 0).inversion_amplitude,
        ) for e in selections
    ]
    open(joinpath(BUILD, "summary.toml"), "w") do io
        return TOML.print(io, data)
    end
end

function main()
    mkpath(BUILD)
    records = ProfileRecord[]
    histories = Dict{String,Dict{String,Vector{Float64}}}()
    for run in SCAN_RUNS
        println("Scanning $run")
        rr, hist = scan_run(run)
        append!(records, rr)
        histories[run] = hist
    end
    write_records(records)
    selections = [
        matched_envelope(records, "$(mass)m-$suffix") for mass in [80, 100] for
        suffix in ["ours_reduction", "supereduction_a=2_reduction"]
    ]
    write_summary(records, selections)
    plot_f1(records)
    plot_f4(records)
    plot_f5(records, histories)
    plot_f10(records)
    return println("Analyzed $(length(records)) HDF5 profiles.")
end

end # module

abspath(PROGRAM_FILE) == (@__FILE__) && PaperProfiles.main()
