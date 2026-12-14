# Captions are scientific figure text; provenance belongs in the *_meta.md files.
function write_figure_caption(base, caption)
    write(base * ".caption.md", strip(caption) * "\n")
    return nothing
end

function rhot_caption(;
    initial_mass=300,
    last_description="final saved structure",
    evolution_note="Both plotted stellar structures remain core-H-burning.",
    snapshot_note="",
)
    return """
Density–temperature structure of the $(initial_mass) M☉ model at ZAMS (solid blue) and at the $(last_description) (dashed orange). The large panel gives the full reference plane; the upper-right panel enlarges the envelope, and the lower-right panel shows Γ₁ along the actual profiles. Heavy portions of each profile identify convective zones (mixing type 1); boundaries are drawn halfway between neighboring zone centers. Thin profile portions are nonconvective. Short dark squiggles over the curves in the density–temperature panels mark porosity, where the saved opacity multiplier differs from unity by more than 10⁻⁶. These are annotations on the unchanged structure curves; they do not modify the intrinsic-radiative opacity contours. Dots identify actual zones with Γ₁ < 4/3.

Gray shading distinguishes degenerate and relativistically degenerate electrons, using η > 1 and p_F/(m_e c) > 1. Unsupported cold, dense electron states use fully ionized MESA HELM electrons, or the strongly degenerate relativistic Fermi-energy limit where HELM is also off-table, solely for these electron-regime guides; no Γ₁ or instability values are filled across unsupported EOS regions. Cyan/blue shows total-mixture ionization softening, mainly H and He, for X = 0.70, Y = 0.28, Z = 0.02; the darker subset has Γ₁ < 4/3 − 10⁻⁴. Gold bands are approximate trace-Fe Saha charge-change guides, not different Fe isotopes or Fe-only Γ₁ contours. Purple marks the pure-He pair-production region with Γ₁ < 4/3 − 10⁻⁴. The red dissociation region is calculated from reduced ⁵⁶Fe ⇌ 13α + 4n equilibrium with HELM and binding-energy derivatives; it is an approximation to full nuclear statistical equilibrium. Local Γ₁ < 4/3 alone does not establish global stellar instability.

Green dashed and brown dash-dotted contours mark log₁₀(κ/[cm² g⁻¹]) = 1 and 2, respectively, for the intrinsic radiative Rosseland opacity of the solar-like GS98 reference mixture, excluding electron conduction, porosity, and the stellar run's opacity-reduction factor. Unsupported opacity regions are left unfilled. Background reference compositions can differ from the evolved composition of each profile zone.

Thin gray burning strips invert unscreened REACLIB fuel-depletion rates, with factor-two timescale widths and stage-specific fuels. Reference times are 10¹⁰ yr (H), 10⁸ yr (He), 10³ yr (C), 1 yr (Ne, O, Mg), and 1 day (Si). Ne and Si are one-body photodestruction proxies and are consequently vertical; these are not universal ignition or heating–cooling boundaries. C/O use single fusion branches and Mg is an alpha-capture diagnostic. $(evolution_note)

$(snapshot_note)
"""
end

function gamma1_caption()
    return """
Contours of the MESA adiabatic exponent Γ₁ = (∂ ln P/∂ ln ρ)ₛ in the density–temperature plane for fixed X = 0.70, Y = 0.28, Z = 0.02. Ionization and electron–positron physics are included; nuclear photodisintegration equilibrium is absent from this fixed-composition map. The red contour is Γ₁ = 4/3 − 10⁻⁴, with the numerical margin excluding radiation-limit roundoff contours; the white dashed contour marks Γ₁ = 5/3. Other contour labels give Γ₁, and the color scale extends beyond 0.9–2.0.

Solid blue and dashed orange curves show the ZAMS and final saved structure of the 300 M☉ model. Their heavy portions identify convective zones (mixing type 1), with boundaries halfway between adjacent zone centers. The tracks show locations, not Γ₁ evaluated at their evolved local compositions. Gray masks failed/electron-free fallback EOS cells and cells whose absolute Γ₁ derivative-identity residual exceeds 0.02; no Γ₁ values are filled across these gaps. Local Γ₁ < 4/3 is insufficient to demonstrate global dynamical instability.
"""
end

function opacity_caption()
    return """
Intrinsic radiative Rosseland-mean opacity in the density–temperature plane for X = 0.70, Y = 0.28, Z = 0.02 with GS98 scaled-solar opacity-table metals. The left panel shows the full reference plane and the right panel enlarges the envelope; their independently labeled color scales and contour labels give log₁₀(κ/[cm² g⁻¹]). MESA combines GS98 OPAL Type-1 and Ferguson low-temperature tables with its Poutanen Compton-scattering extension. Electron conduction, porosity, and the stellar run's opacity-reduction factor are excluded.

Solid blue and dashed orange curves mark the ZAMS and final saved structure of the 300 M☉ model. Heavy portions indicate convective zones (mixing type 1), with boundaries halfway between neighboring zone centers. These trajectories show positions; the stellar zones' evolved compositions and reduced opacities can differ from the reference background.

Gray denotes unsupported EOS states, table-edge extrapolation, or temperatures above the implemented scattering fit's upper limit of 300 keV (3.48 × 10⁹ K). Tabulated contributions are restricted to their native temperature range and −8 ≤ log R ≤ 1, where log R = log₁₀ρ − 3 log₁₀T + 18 in cgs units; pure Compton regions may extend outside this rectangle. Electron/positron inputs use the default MESA EOS below 10⁸ K and HELM above it. No opacity values are filled across missing regions. The plotted scalar opacities have been checked independently; a documented interpolation mismatch in high-temperature returned derivatives is not used to construct this map.
"""
end

function reaction_display_caption()
    return """
All saved reaction-heating channels enter the power budget and sum to ε_nuc, including terms too weak to display. A channel is selected only when its integrated positive heating exceeds 5% of the stellar surface luminosity, L_channel > 0.05 L_surface; the denominator is the emergent stellar luminosity, not total nuclear heating. The full 99%-production interval of each selected channel is then shown (0–99% for central burning, 0.5–99.5% for shell burning), without an additional local heating cutoff. Where selected intervals overlap, the largest local specific heating rate among those intervals determines the color. Only one reaction color is drawn per location. The union of the selected intervals is retained; overlap portions of a particular channel may carry another channel's color. Color opacity does not encode luminosity. Legend swatches show the actual composited colors on clear, convective, and porous backgrounds, respectively; convective and porous shading can coexist. Direct labels are placed inside the axes where space permits.

Specific reaction rates, integrated channel luminosities, surface luminosity, percentile boundaries, and mixing fractions are linearly interpolated in log time between saved snapshots without extrapolation. The timeline includes pre–main-sequence snapshots. The dotted vertical line marks the first history model with central X(H) < 0.699, a hydrogen-depletion ZAMS proxy rather than a thermal-equilibrium definition. Nonzero trace reactions do not establish a new burning stage. Dominance of a tiny pre-ZAMS nuclear luminosity does not satisfy the surface-luminosity display criterion.
"""
end

function logT_caption(; initial_mass, mass_lines)
    mass_text = join(string.(mass_lines), ", ")
    return """
Time–temperature projection of the $(initial_mass) M☉ model. The horizontal axis is logarithmic time remaining to the final history model, decreasing to the right, as in the corresponding Kippenhahn diagram. The vertical axis is log₁₀ T at each Lagrangian mass coordinate. Thin black curves trace selected enclosed-mass coordinates ($(mass_text) M☉), directly labeled in solar masses. Light gray marks convection, darker gray marks porosity reduction, and the red dashed curve follows the actual outermost-zone temperature. Reaction fractions, temperatures, mixing fractions, and the surface are linearly interpolated in log time between saved snapshots; no values are extrapolated beyond the sampled range. Disconnected mass regions are projected separately, preserving temperature gaps. Where different mass zones project onto the same temperature bin, the largest local specific reaction-heating rate selects a single color; no reaction colors overlap. A fixed Lagrangian mass coordinate is not a fixed radius.

$(reaction_display_caption())
"""
end

function kippenhahn_caption(
    burn_floor;
    initial_mass=300,
    evolution_note="The final saved structure remains core-H-burning.",
    diagnostic_note="",
)
    color_selection = if isempty(diagnostic_note)
        "where ε_nuc > $(burn_floor) erg g⁻¹ s⁻¹"
    else
        "selected by integrated luminosity and their 99%-production intervals"
    end
    return """
Kippenhahn diagram of the $(initial_mass) M☉ model, showing enclosed mass against the time remaining to the final history model (logarithmic axis, decreasing to the right). Semi-transparent colors identify nuclear-heating reaction channels $(color_selection). Light gray shading marks convective regions, with randomly oriented, equal-size nonoverlapping swirls and a 50% boundary contour. Darker gray shading identifies porosity reduction, with short vertical snakes and a dashed boundary; the red dashed curve marks the stellar surface. Available core-mass boundaries are overlaid as dashed curves. $(evolution_note) The time-to-live coordinate is referenced to the end of this calculation, not a prediction of the star's physical death time.

$(diagnostic_note)
"""
end
