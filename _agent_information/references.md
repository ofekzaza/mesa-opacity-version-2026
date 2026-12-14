# Foundational Articles — the bibliography of this research

The papers this research is based on, grouped by role. Each entry gives the
full citation (as used in the article draft) and a one-line note on why it
matters here. Titles are included where verified; for entries quoted
verbatim from the draft's bibliography, identifiers (DOI/arXiv) are the
authoritative retrieval key.

Two source bibliographies exist in the repo, both consistent:
`articles/POR/apj_draft/references.tex` (21 entries) and
`articles/POR/apj_por_skeleton/references.tex` (same + 6 verified additions,
marked `ADDED` there).

---

## A. Foundation: porosity & super-Eddington physics (the core idea)

- **Shaviv (1998)**, ApJ 494, L193.
  *The Eddington Luminosity Limit for Multiphased Media.* DOI 10.1086/311182.
  The theoretical anchor: in an inhomogeneous medium the mean radiative force
  per unit mass is reduced, so the mean luminosity can exceed the classical
  Eddington limit; acoustic modes grow and set a new effective limit.

- **Shaviv (2000)**, ApJ 532, L137.
  *The Porous Atmosphere of η Carinae.* DOI 10.1086/312585.
  Application to the η Car outburst: a "porous" atmosphere lets more radiation
  escape with less force, resolving the predicted-vs-observed mass-loss
  inconsistency.

- **Shaviv (2001a)**, ApJ 549, 1093.
  *The Nature of the Radiative Hydrodynamic Instabilities in Radiatively
  Supported Thomson Atmospheres.* DOI 10.1086/319428.
  The instability mechanism that generates the structure near the Eddington
  limit (the "instability-induced opacity reduction" behind our prescription).

- **Shaviv (2001b)**, MNRAS 326, 126.
  *The Theory of Steady-State Super-Eddington Winds and its Application to
  Novae.* DOI 10.1046/j.1365-8711.2001.04574.x.
  Steady super-Eddington wind theory; basis for the SEW context (not
  implemented in the current runs).

- **Owocki, Gayley & Shaviv (2004)**, ApJ 616, 525.
  *A Porosity-Length Formalism for Photon-Tiring-limited Mass Loss from Stars
  above the Eddington Limit.* DOI 10.1086/424910 / arXiv:astro-ph/0409573.
  The porosity-length formalism: a simple scaling for the reduced effective
  opacity in a structured medium — the quantitative backdrop for an opacity
  multiplier.

## B. 3D radiation-hydrodynamic simulations of massive-star envelopes

- **Jiang, Cantiello, Bildsten, Quataert & Blaes (2015)**, ApJ 813, 74.
  *Local Radiation Hydrodynamic Simulations of Massive Star Envelopes at the
  Iron Opacity Peak.* DOI 10.1088/0004-637X/813/1/74.
  Shows flux escaping preferentially through low-density regions when
  convection is inefficient near the iron opacity peak, with a modest mean
  density inversion surviving — direct 3D support for the porosity picture.

- **Jiang et al. (2017)**, ApJ 843, 68.
  *The Effects of Magnetic Fields on the Dynamics of Radiation
  Pressure–dominated Massive Star Envelopes.* DOI 10.3847/1538-4357/aa77b0.
  Magnetic fields enhance density contrasts; not required for the
  hydrodynamic effect, but strengthens it.

- **Jiang et al. (2018)**, Nature 561, 498.
  *Three-Dimensional Radiation Hydrodynamic Simulations of Massive Star
  Envelopes.* DOI 10.1038/s41586-018-0525-0. *(ADDED in skeleton)*
  Global 3D simulations that reproduce observed LBV properties; turbulence
  support near the Eddington limit.

- **Schultz, Bildsten & Jiang (2020)**, ApJ 902, 67.
  *Convectively Driven Three Dimensional Turbulence in Massive Star Envelopes:
  I. A 1D Implementation of Diffusive Radiative Transport.*
  DOI 10.3847/1538-4357/abb405.
  Uses 3D correlations to correct the 1D radiative pressure gradient — the
  closest published analogue to what a 1D opacity/force closure should do.

- **Schultz, Bildsten & Jiang (2023)**, ApJL 951, L42.
  *Turbulence-supported Massive Star Envelopes.* DOI 10.3847/2041-8213/acdf50.
  *(ADDED in skeleton)* Turbulent pressure support in massive-star envelopes.

## C. Massive-star envelope context (inflation, inversions, HD limit)

- **Humphreys & Davidson (1979)**, ApJ 232, 409.
  *Studies of Luminous Stars in Nearby Galaxies. III. Comparisons with the
  Evolutionary Tracks and Comments on the H-R Diagram of Massive Stars.*
  DOI 10.1086/157301.
  The empirical Humphreys–Davidson limit (upper envelope of observed luminous
  stars), used in the HR comparison plots.

- **Sanyal, Grassitelli, Langer & Bestenlehner (2015)**, A&A 580, A20.
  *Massive Main-Sequence Stars Evolving at the Eddington Limit.*
  DOI 10.1051/0004-6361/201525945.
  Stars ≳ 40 M☉ locally exceed the Eddington limit in partial-ionization
  zones (Fe, He, H), producing envelope inflation, density inversions, and
  potential pulsations.

- **Sanyal, Langer, Szécsi, Yoon & Grassitelli (2017)**, A&A 597, A71.
  *Metallicity Dependence of Envelope Inflation in Massive Stars.*
  DOI 10.1051/0004-6361/201629612.
  Inflation at all metallicities; limits as a function of T_eff.

## D. MESA and numerical methods

- **Paxton et al. (2013)**, ApJS 208, 4.
  *Modules for Experiments in Stellar Astrophysics (MESA): Planets,
  Oscillations, Rotation, and Massive Stars.* DOI 10.1088/0067-0049/208/1/4.
  The MESA instrument paper (MLT++ introduced here).

- **Jermyn et al. (2023)**, ApJS 265, 15.
  *Modules for Experiments in Stellar Astrophysics (MESA): Time-Dependent
  Convection, Energy Conservation, Automatic Differentiation, and
  Infrastructure.* arXiv:2208.03651.
  MESA's implicit superadiabatic treatment — the modern comparison baseline
  for our POR scheme (see their HR figure, p. 33).

## E. Mass loss / winds

- **Vink, de Koter & Lamers (2001)**, A&A 369, 574.
  *Mass-loss Predictions for O and B Stars as a Function of Metallicity.*
  DOI 10.1051/0004-6361:20010127.
  Standard O/B star wind recipe (basis for the hot Dutch winds used).

- **Nugis & Lamers (2000)**, A&A 360, 227.
  *Mass-loss Rates of Wolf-Rayet Stars as a Function of Stellar Parameters.*
  *(ADDED in skeleton)*
  WR wind recipe — relevant to the H-rich WR outcome discussed for the 300
  M☉ models.

- **Sabhahit, Vink, Higgins & Sander (2022)**, MNRAS 514, 3736.
  *Mass-loss Implementation and Temperature Evolution of Very Massive Stars.*
  DOI 10.1093/mnras/stac1410 / arXiv:2205.09125.
  VMS main-sequence evolution with the new mass-loss recipe (optically-thin O
  → optically-thick WR transition); the qualitative comparison for our 300
  M☉ results.

## F. Massive-star evolution grids & models (context/reference)

- **Farmer et al. (2016)**, ApJS 227, 22.
  *The Uncertain Future of Massive Stars.* DOI 10.3847/1538-4365/227/2/22.
  MESA massive-star grid exploring model uncertainties.

- **Agrawal, Stevenson, Szécsi & Hurley (2022)**, A&A 668, A90.
  DOI 10.1051/0004-6361/202244044.
  Massive-star grid / binary-fate uncertainties.

- **Higgins, Vink, Hirschi, Laird & Sabhahit (2023)**, MNRAS 526, 534.
  DOI 10.1093/mnras/stad2537.
  Very-massive-star evolution / mass-loss implementation.

- **Volpato et al. (2023)**, ApJ 944, 40.
  DOI 10.3847/1538-4357/acac91.
  Massive-star evolution or nucleosynthesis modeling.

- **Shepherd et al. (2025)**, A&A 701, A126.
  DOI 10.1051/0004-6361/202555467.
  Recent related massive-star modeling (included as cited in the draft).

- **Romagnolo et al. (2026)**, arXiv:2607.26147.
  Cited in the draft as 2026; treat as an in-draft reference (verify before
  relying on it).

- **Glebbeek et al. (2009)**, A&A 497, 255.
  DOI 10.1051/0004-6361/200810425. *(ADDED in skeleton)*
  Stellar evolution / grid context.

---

## Notes for agents

- The **Shaviv 1998/2000/2001a** trio + **Owocki et al. 2004** are the
  *scientific basis* of the porosity idea; cite them whenever explaining the
  motivation.
- **Jiang et al. 2015/2017**, **Schultz et al. 2020** are the observational/
  numerical evidence that the effect is real in 3D.
- **Sanyal et al. 2015/2017** frame the *problem* (local Eddington excess,
  inflation, inversions) that POR addresses.
- **Jermyn et al. 2023** and **Paxton et al. 2013** ground the MESA
  implementation and comparison schemes.
- If a citation's title is missing here, look it up via its DOI/arXiv before
  using it in prose.
