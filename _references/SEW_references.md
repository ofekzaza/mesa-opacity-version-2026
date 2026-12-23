# SEW references

Literature for the Super-Eddington Winds area. The anchor is Shaviv 2001b (PDF
in this folder). The list covers the works it builds on and the later papers
that cite, extend, test or compete with it. The literature shared by all areas
is in [`references.md`](references.md).

**Status: candidate list, not yet curated.** It comes from an automated
literature search (December 2026), not from reading the papers.

- Entries were checked against arXiv and Crossref metadata. NASA ADS was not
  queried, so there are no ADS bibcodes here.
- The one-line notes are mostly written from titles and abstracts. Only Cheng
  et al. 2024, Schillemans et al. 2026, Pauli et al. 2026, Santarelli et al.
  2026 and Denissenkov et al. 2013 were actually read. Read a paper before
  relying on its note.
- `[core]` marks a paper that is already in `references.md`.
- `[check]` marks a detail that was not confirmed; the note says which.

## Read first

1. Owocki, Gayley & Shaviv 2004: the porosity-length formalism with the
   photon-tiring cap.
2. van Marle, Owocki & Shaviv 2008 and 2009: what the wind does numerically,
   and what happens above the tiring limit. Bears on how a 1D recipe should cap
   the rate.
3. Dotan & Shaviv 2011 and 2012: porous atmosphere plus wind attached to a 1D
   structure.
4. Quataert et al. 2016 and Owocki, Townsend & Quataert 2017: the MESA-based
   energy-deposition alternative, and its reconciliation with the porosity
   picture.
5. Cheng et al. 2024 and Pauli et al. 2026: the two published MESA mass-loss
   prescriptions for this regime, so the likely comparison baselines.
6. Santarelli et al. 2026 (MESA-QUEST): an existing public MESA implementation
   of a Dotan/Shaviv-type porous wind.
7. Schillemans et al. 2026: multi-D radiation hydrodynamics of super-Eddington
   outflows with photon tiring.
8. Kato, Saio & Hachisu 2022 and Shen & Quataert 2022: the competing nova
   pictures, relevant if novae calibrate the wind parameter as in Shaviv 2001b.

## MESA's built-in super-Eddington wind

Checked in the local install (`mesa_26_04_1`), `star/private/winds.f90`,
routine `eval_super_eddington_wind`.

- The controls are `super_eddington_scaling_factor` (default 0, off) and
  `super_eddington_wind_Ledd_factor`.
- The mass-loss rate is the scaling factor times the luminosity above
  Eddington, divided by half the escape speed squared. The Eddington luminosity
  is mass-averaged down to optical depth `surf_avg_tau`.
- In words: all the excess luminosity goes into lifting mass out of the
  potential well. This is the photon-tiring maximum rate with an efficiency
  knob.
- Shaviv 2001b is different: the rate is set at the sonic point and scales as
  the wind parameter times the excess luminosity, divided by the speed of light
  times the sound speed.
- The same formula is written out in Denissenkov et al. 2013 (their eq. 1).
  Which MESA instrument paper documents the control was not established.

## 1. Shaviv and collaborators

- **Shaviv 1998** `[core]`, ApJ 494, L193, doi:10.1086/311182.
  *The Eddington Luminosity Limit for Multiphased Media.*
  Effective opacity of an inhomogeneous medium; the starting point.
- **Shaviv 1999**, Phys. Rep. 311, 177, doi:10.1016/S0370-1573(98)00098-2.
  *The instability of radiative flows: from the early universe to the Eddington
  luminosity limit.*
  Early statement of the instability-to-porosity argument.
- **Shaviv 2000** `[core]`, ApJ 532, L137, arXiv:astro-ph/0002212.
  *The Porous Atmosphere of η Carinae.*
  The Great Eruption: observed mass loss is far below the naive super-Eddington
  estimate.
- **Shaviv 2001a** `[core]`, ApJ 549, 1093, arXiv:astro-ph/0010425.
  *The Nature of the Radiative Hydrodynamic Instabilities in Radiatively
  Supported Thomson Atmospheres.*
  The instabilities that set in below the Eddington limit; when porosity
  switches on.
- **Shaviv 2001b** `[core]`, MNRAS 326, 126, arXiv:astro-ph/0008489.
  *The Theory of Steady-State Super-Eddington Winds and its Application to
  Novae.*
  The anchor.
- **Shaviv 2000 (proceedings)** `[check]`, arXiv:astro-ph/0010426.
  *Super Eddington Atmospheres and their Winds.*
  Short summary of the wind model. Possibly ASP Conf. Ser. 260, 195; volume and
  page not confirmed.
- **Shaviv 2002**, AIP Conf. Proc. 637, 259, arXiv:astro-ph/0207639,
  doi:10.1063/1.1518210.
  *Classical Novae as Super-Eddington Objects.*
  Compact statement of the wind parameter fitted to novae.
- **Shaviv 2005** `[check]`, ASP Conf. Ser. 332 (*The Fate of the Most Massive
  Stars*).
  *Exceeding the Eddington Limit.*
  Review of the porous-atmosphere picture for LBVs and η Carinae. Page (183?)
  not confirmed; no arXiv version found.
- **Owocki, Gayley & Shaviv 2004** `[core]`, ApJ 616, 525,
  arXiv:astro-ph/0409573.
  *A Porosity-Length Formalism for Photon-Tiring-limited Mass Loss from Stars
  above the Eddington Limit.*
  Power-law porosity gives the mass-loss rate and the tiring limit.
- **van Marle, Owocki & Shaviv 2008**, MNRAS 389, 1353, arXiv:0806.4536.
  *Numerical simulations of continuum-driven winds of super-Eddington stars.*
  1D hydrodynamic tests of the porosity-moderated wind below the tiring limit.
- **van Marle, Owocki & Shaviv 2009**, MNRAS 394, 595, arXiv:0812.0242.
  *On the behaviour of stellar winds that exceed the photon-tiring limit.*
  Above the tiring limit the flow stagnates and falls back, giving a
  time-dependent layered outflow.
- **van Marle, Owocki & Shaviv 2008 (proceedings)**, AIP Conf. Proc. 990, 250,
  arXiv:0708.4207.
  *Continuum driven winds from super-Eddington stars. A tale of two limits.*
  Short version of the two above.
- **Dotan & Shaviv 2011**, MNRAS 413, 1623, arXiv:1004.1797.
  *Super-Eddington slim accretion discs with winds.*
  Porous atmosphere plus wind as a boundary layer on a 1D structure model.
- **Dotan, Rossi & Shaviv 2011**, MNRAS 417, 3035, arXiv:1107.3562.
  *A lower limit on the halo mass to form supermassive black holes.*
  Porous winds on quasi-stars; the recipe MESA-QUEST implemented.
- **Dotan & Shaviv 2012**, MNRAS 427, 3071, arXiv:1203.4372.
  *The super-Eddington nature of supermassive stars.*
  Hydrostatic interior, porous atmosphere and wind; how the wind sets the
  evolution.
- **Shacham & Shaviv 2012**, ApJ 757, 191, arXiv:1206.6078.
  *On continuum driven winds from rotating stars.*
  Extends the wind theory to rotation.
- **Owocki & Shaviv 2012**, in *Eta Carinae and the Supernova Impostors*
  (ASSL), p. 275, doi:10.1007/978-1-4614-2275-4_12.
  *Instability & Mass Loss near the Eddington Limit.*
  Joint review chapter by the two originators.
- **Idan, Shaviv & Shaviv 2013**, MNRAS 433, 2884, doi:10.1093/mnras/stt908.
  *The fate of a WD accreting H-rich material at high accretion rates.*
  Evolution calculation of accreting white dwarfs that cites the wind theory
  (how it is used was not checked).
- **Ofek et al. 2014**, ApJ 789, 104, doi:10.1088/0004-637X/789/2/104.
  *Precursors prior to Type IIn supernova explosions are common.*
  Observational test: precursor luminosity against ejected mass.
- **Ofek et al. 2016**, ApJ 824, 6, arXiv:1605.02450.
  *PTF13efv — an outburst 500 days prior to the SNHunt 275 explosion and its
  radiative efficiency.*
  Radiative efficiency of a precursor compared with super-Eddington wind
  predictions.
- **Owocki & Shaviv 2016**, MNRAS 462, 345, arXiv:1606.03681.
  *The spectral temperature of optically thick outflows with application to
  light echo spectra from η Carinae's giant eruption.*
  Effective temperature of an optically thick wind; relevant to the outer
  boundary and the HR position.

## 2. Porosity-moderated and continuum-driven wind theory

- **Owocki & Gayley 1997** `[check]`, ASP Conf. Ser. 120, 121.
  *The Physics of Stellar Winds Near the Eddington Limit.*
  Origin of the photon-tiring concept. Seen only in the reference lists of
  Shaviv 2001b and Dotan & Shaviv 2012.
- **Owocki, Townsend & Quataert 2017**, MNRAS 472, 3749, arXiv:1708.07790.
  *Super-Eddington stellar winds: unifying radiative-enthalpy versus
  flux-driven models.*
  Reconciles the Quataert et al. 2016 winds with the porosity and tiring
  picture; analytic rate scalings.
- **Owocki & van Marle 2008**, IAU Symp. 250, 71, arXiv:0801.2519.
  *Luminous Blue Variables & Mass Loss near the Eddington Limit.*
  Review linking porosity winds to LBV eruptions.
- **Smith & Owocki 2006**, ApJ 645, L45, arXiv:astro-ph/0606174.
  *On the role of continuum-driven eruptions in the evolution of very massive
  stars and Population III stars.*
  Argues eruptive continuum-driven loss dominates over line winds.
- **Owocki 2015**, in *Very Massive Stars in the Local Universe* (ASSL),
  p. 113, arXiv:1403.6745.
  *Instabilities in the Envelopes and Winds of Very Massive Stars.*
  Pedagogical review including porosity and tiring.
- **Owocki, Hirai, Podsiadlowski & Schneider 2019**, MNRAS 485, 988,
  arXiv:1902.06220.
  *Hydrodynamical simulations and similarity relations for eruptive mass-loss
  from massive stars.*
  Mass loss from sudden energy addition; the explosive alternative to a steady
  wind.
- **Owocki 2025**, Galaxies 13, 91, doi:10.3390/galaxies13040091.
  *Wind and Eruptive Mass Loss near the Eddington Limit.*
  Most recent review by Owocki.
- **Ruszkowski & Begelman 2003**, ApJ 586, 384, arXiv:astro-ph/0204256.
  *Eddington Limit and Radiative Transfer in Highly Inhomogeneous Atmospheres.*
  Independent test of the reduced effective opacity in clumpy media.
- **Begelman 2001**, ApJ 551, 897, arXiv:astro-ph/0012360.
  *Super-Eddington Atmospheres That Do Not Blow Away.*
  Photon bubbles as another route to bound super-Eddington atmospheres.
- **Quinn & Paczyński 1985**, ApJ 289, 634, doi:10.1086/162927.
  *Stellar winds driven by super-Eddington luminosities.*
  Classical optically thick wind solution without porosity.
- **Paczyński & Prószyński 1986**, ApJ 302, 519, doi:10.1086/164012.
  *Models of radiation-driven winds from general relativistic neutron stars.*
  Classical steady super-Eddington wind structure (X-ray bursts).
- **Joss, Salpeter & Ostriker 1973**, ApJ 181, 429, doi:10.1086/152060.
  *On the "critical luminosity" in stellar interiors and stellar surface
  boundary conditions.*
  Convection keeps interiors sub-Eddington; the problem is at the surface.
- **Fukue 2025–2026** `[check]`, PASJ, e.g. doi:10.1093/pasj/psaf120, psaf160,
  psag012.
  *Clumpy-gas radiation hydrodynamics* (series).
  Formal treatment of radiative transfer in clumpy gas. Seen in a citation
  index only.
- **Fryer et al. 2025**, ApJ 991, 22, doi:10.3847/1538-4357/adf6b4.
  *Radiation-hydrodynamics Effects in an Inhomogeneous Medium.*
  Radiation flow in an inhomogeneous medium (not read).

## 3. Instabilities and multi-D radiation hydrodynamics

- **Arons 1992**, ApJ 388, 561, doi:10.1086/171174.
  *Photon bubbles — Overstability in a magnetized atmosphere.*
  First photon-bubble instability.
- **Spiegel & Tao 1999**, Phys. Rep. 311, 163,
  doi:10.1016/S0370-1573(98)00097-0.
  *Photofluid instabilities of hot stellar envelopes.*
  Unmagnetized radiative instabilities in hot envelopes.
- **Gammie 1998**, MNRAS 297, 929, arXiv:astro-ph/9802226.
  *Photon bubbles in accretion discs.*
- **Blaes & Socrates 2001**, ApJ 553, 987, arXiv:astro-ph/0011097.
  *Local Dynamical Instabilities in Magnetized, Radiation Pressure–supported
  Accretion Disks.*
  Linear theory.
- **Blaes & Socrates 2003**, ApJ 596, 509, arXiv:astro-ph/0304348.
  *Local Radiative Hydrodynamic and Magnetohydrodynamic Instabilities in
  Optically Thick Media.*
  General linear analysis; includes the Shaviv 2001a modes as a limit.
- **Begelman 2002**, ApJ 568, L97, arXiv:astro-ph/0203030.
  *Super-Eddington Fluxes from Thin Accretion Disks?*
  Nonlinear photon bubbles allow fluxes well above Eddington.
- **Turner, Blaes, Socrates, Begelman & Davis 2005**, ApJ 624, 267,
  arXiv:astro-ph/0501198.
  *The Effects of Photon Bubble Instability in Radiation-dominated Accretion
  Disks.*
  Numerical nonlinear development.
- **Begelman 2006**, ApJ 636, 995, arXiv:astro-ph/0509357.
  *Nonlinear Photon Bubbles Driven by Buoyancy.*
- **Glatzel & Kiriakidis 1993a, b**, MNRAS 262, 85 and MNRAS 263, 375.
  *The stability of massive main-sequence stars* and *Stability of massive
  stars and the Humphreys–Davidson limit.*
  Strange-mode instabilities near the Eddington limit.
- **Krumholz & Thompson 2012**, ApJ 760, 155, arXiv:1203.2926.
  *Direct Numerical Simulation of Radiation Pressure-driven Turbulence and
  Winds…*
  Whether a super-Eddington flux drives a wind or only turbulence.
- **Jiang, Davis & Stone 2013**, ApJ 763, 102,
  doi:10.1088/0004-637X/763/2/102.
  *Nonlinear evolution of Rayleigh–Taylor instability in a radiation-supported
  atmosphere.*
  Nonlinear porosity in a radiation-supported atmosphere.
- **Takeuchi, Ohsuga & Mineshige 2013**, PASJ 65, 88,
  doi:10.1093/pasj/65.4.88.
  *Clumpy Outflows from Supercritical Accretion Flow.*
  Simulated clumpy super-Eddington outflow.
- **Jiang et al. 2015** `[core]`, ApJ 813, 74, arXiv:1509.05417.
  Local 3D simulations at the iron opacity peak.
- **Jiang et al. 2017**, ApJ 843, 68, arXiv:1612.06434.
  *The Effects of Magnetic Fields on the Dynamics of Radiation
  Pressure–dominated Massive Star Envelopes.*
  Magnetic fields change the porosity and the transport.
- **Jiang et al. 2018** `[core]`, Nature 561, 498, arXiv:1809.10187.
  *Outbursts of luminous blue variable stars from variations in the helium
  opacity* (arXiv title: *Three Dimensional Radiation Hydrodynamic Simulations
  of Massive Star Envelopes*).
  Global 3D; helium opacity drives outbursts and mass loss.
- **Jiang 2023**, Galaxies 11, 105, arXiv:2310.07829.
  *Three Dimensional Natures of Massive Star Envelopes.*
  Review of the 3D results.
- **Schultz, Bildsten & Jiang 2020** `[core]`, ApJ 902, 67, arXiv:2009.01238.
  1D implementation of 3D transport corrections.
- **Schultz, Bildsten & Jiang 2023**, ApJL 951, L42, arXiv:2306.08034.
  *Turbulence-supported Massive Star Envelopes.*
  Turbulent pressure support in 3D envelopes.
- **Moens et al. 2022a**, A&A 657, A81, arXiv:2104.03968.
  *Radiation-hydrodynamics with MPI-AMRVAC: Flux-limited diffusion.*
  Method paper for the Leuven simulations.
- **Moens et al. 2022b**, A&A 665, A42, arXiv:2203.01108.
  *First 3D radiation-hydrodynamic simulations of Wolf-Rayet winds.*
  3D optically thick winds launched from the iron bump.
- **Schillemans et al. 2026** `[check]`, arXiv:2603.22168.
  *Simulations of massive star atmospheres and winds during giant eruptive and
  quiescent luminous blue variable phases.*
  1D and 2D radiation hydrodynamics with photon tiring and radiative enthalpy;
  super-Eddington models give 0.1–1 solar masses per year at 400–500 km/s.
  Submitted to A&A; journal reference not confirmed.
- **Goldberg, Jiang & Bildsten 2022**, ApJ 929, 156, arXiv:2110.03261.
  *Numerical Simulations of Convective Three-dimensional Red Supergiant
  Envelopes.*
- **Goldberg, Jiang, Bildsten & Cantiello 2025** `[check]`, arXiv:2508.12486.
  *Type IIb Supernova Progenitors in 3D: Variability and Episodic Mass Loss
  revealed by Radiation-Hydrodynamics Simulations.*
  Episodic mass loss emerging in 3D. Possibly ApJL 2026; not confirmed.
- **Ma, Bildsten & Jiang 2026**, arXiv:2609.28656 (preprint).
  *3D Radiation Hydrodynamics of Blue Supergiant Envelopes.*
- **Suárez-Madrigal, Krumholz & Ramirez-Ruiz 2013** `[check]`,
  arXiv:1304.2317.
  *Local Radiation-Driven Instabilities in Post-Main Sequence Massive Stars.*
  Preprint; no journal version found.

## 4. Applications and observational tests

### Novae

- **Bath & Shaviv 1976**, MNRAS 175, 305, doi:10.1093/mnras/175.2.305.
  *Classical Novae — A Steady State, Constant Luminosity, Continuous Ejection
  Model.*
  The steady continuous-ejection picture the anchor builds on.
- **Kato & Hachisu 1994**, ApJ 437, 802, doi:10.1086/175041.
  *Optically thick winds in nova outbursts.*
  The competing picture: a wind driven at the iron opacity bump, no porosity.
- **Kato & Hachisu 2005**, ApJ 633, L117, arXiv:astro-ph/0510021.
  *A Modeling of the Super-Eddington Luminosity in Nova Outbursts: V1974
  Cygni.*
  Adopts a porosity-style opacity reduction inside their own wind models.
- **Kato & Hachisu 2007**, ApJ 657, 1004, arXiv:astro-ph/0611594.
  *Modeling of the Super-Eddington Phase for Classical Novae: Five IUE Novae.*
- **Kato & Hachisu 2009**, ApJ 699, 1293, arXiv:0905.1474.
  *Multiplicity of Nova Envelope Solutions and Occurrence of Optically Thick
  Winds.*
  When wind and static solutions exist.
- **Kato, Saio & Hachisu 2017**, ApJ 838, 153, arXiv:1701.01825.
  *A Self-consistent Model for a Full Cycle of Recurrent Novae — Wind Mass-loss
  Rate and X-Ray Luminosity.*
  A wind matched consistently to an evolution code.
- **Kato, Saio & Hachisu 2022**, PASJ 74, 1005, arXiv:2206.03136.
  *Physics of nova outbursts: A theoretical model of classical nova outbursts
  with self-consistent wind mass loss.*
  Follow-ups: arXiv:2404.11237, arXiv:2511.16946.
- **Friedjung 2011**, A&A 536, A97.
  *Do novae have optically thick winds during outburst with large deviations
  from spherical symmetry?*
  Observational critique of spherical thick winds.
- **Shen & Quataert 2022**, ApJ 938, 31, arXiv:2205.06283.
  *Binary Interaction Dominates Mass Ejection in Classical Novae.*
  Competing claim: the companion, not a radiative wind, ejects most of the
  mass.
- **Chomiuk, Metzger & Shen 2021**, ARA&A 59, 391, arXiv:2011.08751.
  *New Insights into Classical Novae.*
  Current review of the ejection mechanisms.
- **Aydi et al. 2020**, Nature Astronomy 4, 776,
  doi:10.1038/s41550-020-1070-y.
  *Direct evidence for shock-powered optical emission in a nova.*
  Part of the apparent super-Eddington luminosity may be shock-powered; a
  caveat for using novae as calibrators.

### LBV giant eruptions and η Carinae

- **Humphreys & Davidson 1994**, PASP 106, 1025.
  *The luminous blue variables: Astrophysical geysers.*
  Classic LBV review.
- **Davidson & Humphreys 1997**, ARA&A 35, 1.
  *Eta Carinae and its environment.*
- **Rest et al. 2012**, Nature 482, 375.
  *Light echoes reveal an unexpectedly cool η Carinae during its
  nineteenth-century Great Eruption.*
  A temperature constraint that challenged the steady-wind picture; answered in
  Owocki & Shaviv 2016.
- **Smith 2014**, ARA&A 52, 487, arXiv:1402.1237.
  *Mass Loss: Its Effect on the Evolution and Fate of High-Mass Stars.*
  Review arguing eruptive loss matters as much as steady winds.
- **Kashi, Davidson & Humphreys 2016**, ApJ 817, 66, arXiv:1510.06428.
  *Recovery from Giant Eruptions in Very Massive Stars.*
  Evolution experiments removing mass at eruption rates.
- **Smith 2025**, Encyclopedia of Astrophysics vol. 2, p. 508,
  arXiv:2509.22990.
  *Luminous Blue Variables.*
  Latest review.

### Supernova precursors and energy-deposition winds

- **Quataert & Shiode 2012** `[check]`, MNRAS Letters, arXiv:1202.5036.
  *Wave-driven mass loss in the last year of stellar evolution…*
  Wave energy deposited in the envelope drives super-Eddington outflows.
  Volume and page (423, L92?) not confirmed.
- **Shiode & Quataert 2014**, ApJ 780, 96, arXiv:1308.5978.
  *Setting the Stage for Circumstellar Interaction in Core-Collapse Supernovae.
  II. Wave-driven Mass Loss in Supernova Progenitors.*
- **Quataert, Fernández, Kasen, Klion & Paxton 2016**, MNRAS 458, 1214,
  arXiv:1509.06370.
  *Super-Eddington stellar winds driven by near-surface energy deposition.*
  MESA hydro models; the rate is set by where the energy is deposited, and
  tiring limits it. The main non-porosity alternative for the same regime.
- **Dessart, Livne & Waldman 2010** `[check]`, MNRAS, arXiv:0910.3655.
  *Shock-heating of stellar envelopes: a possible common mechanism at the
  origin of explosions and eruptions in massive stars.*
  Volume and page (405, 2113?) not confirmed.
- **Ofek et al. 2013**, Nature 494, 65.
  *An outburst from a massive star 40 days before a supernova explosion.*
  Key precursor observation.
- **Strotjohann et al. 2021**, ApJ 907, 99.
  *Bright, Months-long Stellar Outbursts Announce the Explosion of
  Interaction-powered Supernovae.*
  Precursor statistics.
- **Fuller 2017**, MNRAS 470, 1642, arXiv:1704.08696.
  *Pre-supernova outbursts via wave heating in massive stars – I. Red
  supergiants.*
  MESA hydro of wave heating.
- **Fuller & Ro 2018**, MNRAS 476, 1853, arXiv:1710.04251.
  *Pre-supernova outbursts via wave heating in massive stars – II. Hydrogen-poor
  stars.*
  Uses MESA with a super-Eddington wind for stripped stars.
- **Wu & Fuller 2021**, ApJ 906, 3, arXiv:2011.05453.
  *A Diversity of Wave-driven Presupernova Outbursts.*
- **Leung & Fuller 2020**, ApJ 900, 99, arXiv:2007.11712.
  *Hydrodynamic Simulations of Pre-supernova Outbursts in Red Supergiants:
  Asphericity and Mass Loss.*
- **Kuriyama & Shigeyama 2020**, A&A 635, A127, arXiv:1912.09738.
  *Radiation hydrodynamical simulations of eruptive mass loss from progenitors
  of Type Ibn/IIn supernovae.*
- **Tsang, Kasen & Bildsten 2022**, ApJ 936, 28, arXiv:2207.13090.
  *3D Hydrodynamics of Pre-supernova Outbursts in Convective Red Supergiant
  Envelopes.*
- **Corso & Lai 2024**, ApJ 967, 33.
  *Mass Ejection Driven by Sudden Energy Deposition in Stellar Envelopes.*
  Analytic and numerical scalings.

### Very massive stars near the Eddington limit (line-driven, Γ-dependent recipes)

- **Gräfener & Hamann 2008**, A&A 482, 945, arXiv:0803.0866.
  *Mass loss from late-type WN stars and its Z-dependence.*
  Γ-dependent optically thick line-driven winds.
- **Vink et al. 2011**, A&A 531, A132, arXiv:1105.0556.
  *Wind modelling of very massive stars up to 300 solar masses.*
  The "kink": mass loss steepens at high Γ.
- **Gräfener, Vink, de Koter & Langer 2011**, A&A 535, A56, arXiv:1106.5361.
  *The Eddington factor as the key to understand the winds of the most massive
  stars.*
  Empirical Γ-dependence.
- **Vink & Gräfener 2012**, ApJ 751, L34, arXiv:1205.0394.
  *The transition mass-loss rate…*
  Model-independent calibration point.
- **Gräfener, Owocki & Vink 2012**, A&A 538, A40, arXiv:1112.1910.
  *Stellar envelope inflation near the Eddington limit.*
  Links inflation, the iron bump and winds; mass loss can suppress inflation.
- **Gräfener & Vink 2013**, A&A 560, A6, arXiv:1309.6236.
  *Stellar mass-loss near the Eddington limit. Tracing the sub-photospheric
  layers of classical Wolf-Rayet stars.*
  Sonic-point conditions at the iron bump.
- **Bestenlehner et al. 2014**, A&A 570, A38, arXiv:1407.1837.
  *The VLT-FLAMES Tarantula Survey XVII…*
  Observed kink in mass loss against Γ in 30 Doradus.
- **Bestenlehner 2020**, MNRAS 493, 3938, arXiv:2002.05168.
  *Mass loss and the Eddington parameter: a new mass-loss recipe for hot and
  massive stars.*
- **Gräfener 2021**, A&A 647, A13, arXiv:2101.03837.
  *Physics and evolution of the most massive stars in 30 Doradus.*
  Evolution models with Γ-dependent loss and inflation.
- **Sabhahit et al. 2022** `[core]`, MNRAS 514, 3736, arXiv:2205.09125.
  MESA implementation of Γ-dependent loss.
- **Sabhahit et al. 2023**, MNRAS 524, 1529, arXiv:2306.11785.
  *Very massive stars and pair-instability supernovae: mass-loss framework for
  low metallicity.*
- **Sabhahit & Vink 2025**, A&A 693, A10, arXiv:2410.22403.
  *Stellar expansion or inflation?*
  Distinguishes inflation from expansion; relevant to POR as well.
- **Lefever et al. 2025**, A&A 700, A2, arXiv:2506.13582.
  *Near-Eddington mass loss of hydrogen-rich Wolf-Rayet stars.*
- **Sabhahit, Vink & Sander 2025–2026** `[check]`, arXiv:2512.13782 and
  arXiv:2607.28012.
  *Hydrodynamical mass-loss rates for Very Massive Stars* I and II.
  Preprints; journal not confirmed.
- **McKeown, Furey, Sabhahit & Vink 2026**, A&A 715, L1, arXiv:2610.01953.
  *Wolf-Rayet formation through L/M-dependent superwinds.*
- **Krtička & Kubát 2026**, A&A 715, A481.
  *Mass loss in AF supergiants: At the verge of the Eddington limit and still
  with weak line-driven winds.*
  Line driving stays weak near the Eddington limit in cool supergiants, leaving
  room for continuum driving.
- **Sanyal, Langer et al. 2017**, A&A 597, A71.
  *Metallicity dependence of envelope inflation in massive stars.*
  Companion to Sanyal et al. 2015 (in `references.md`).

## 5. Implementations in 1D stellar evolution codes

- **Paxton et al. 2011**, ApJS 192, 3, arXiv:1009.1622. MESA instrument
  paper I.
- **Paxton et al. 2013** `[core]`, ApJS 208, 4, arXiv:1301.0319. MLT++;
  massive stars.
- **Paxton et al. 2015**, ApJS 220, 15, arXiv:1506.03146. Instrument paper III.
- **Paxton et al. 2018** `[check]`, ApJS 234, 34,
  doi:10.3847/1538-4365/aaa5a8, arXiv:1710.08424. Instrument paper IV. DOI
  verified; volume and page from memory.
- **Paxton et al. 2019** `[check]`, ApJS 243, 10,
  doi:10.3847/1538-4365/ab2241, arXiv:1903.01426. Instrument paper V. DOI
  verified; volume and page from memory.
- **Denissenkov, Herwig, Bildsten & Paxton 2013**, ApJ 762, 8,
  arXiv:1210.5209.
  *MESA Models of Classical Nova Outbursts: The Multicycle Evolution and
  Effects of Convective Boundary Mixing.*
  Writes out the MESA super-Eddington wind formula (their eq. 1).
- **Wolf, Bildsten, Brooks & Paxton 2013**, ApJ 777, 136, arXiv:1309.3375.
  *Hydrogen Burning on Accreting White Dwarfs…*
  MESA nova and accreting white dwarf models (mass-loss treatment not checked).
- **Ma et al. 2013**, ApJ 778, L32, arXiv:1307.7730.
  *A Super-Eddington Wind Scenario for the Progenitors of Type Ia Supernovae.*
  MESA accreting white dwarfs where a super-Eddington wind sets the retained
  mass. Follow-up: Wang et al. 2015, A&A 584, A37, arXiv:1510.03485.
- **Ro & Matzner 2016**, ApJ 821, 109, arXiv:1602.07318.
  *On the Launching and Structure of Radiatively Driven Winds in Wolf–Rayet
  Stars.*
  Steady wind solutions matched to interiors; winds remove inflation and
  density inversions.
- **Ro 2019**, ApJ 873, 76, arXiv:1904.01703.
  *The Wolf–Rayet Stellar Response to the Iron Opacity Bump: Envelope
  Inflation, Winds, and Microturbulence.*
  The same question with MESA hydro.
- **Grassitelli et al. 2018**, A&A 614, A86, arXiv:1803.03033.
  *Subsonic structure and optically thick winds from Wolf–Rayet stars.*
  Sonic-point boundary condition tied to the iron bump in an evolution code.
- **Gräfener, Owocki, Grassitelli & Langer 2017**, A&A 608, A34,
  arXiv:1710.04543.
  *On the optically thick winds of Wolf-Rayet stars.*
  Sonic-point analysis that fixes the mass-loss rate from interior conditions;
  structurally analogous to the SEW sonic-point condition.
- **Nugis & Lamers 2002**, A&A 389, 162.
  *The mass-loss rates of Wolf–Rayet stars explained by optically thick
  radiation driven wind models.*
  Origin of the critical-point-at-opacity-bump method.
- **Poniatowski et al. 2021**, A&A 647, A151, arXiv:2012.05823.
  *Dynamically inflated wind models of classical Wolf-Rayet stars.*
  Steady 1D wind models launched from the iron bump.
- **Marchant et al. 2019**, ApJ 882, 36, arXiv:1810.13412.
  *Pulsational Pair-instability Supernovae in Very Close Binaries.*
  MESA hydro treatment of removing unbound layers.
- **Agrawal et al. 2022**, MNRAS 512, 5717, arXiv:2112.02800.
  *Explaining the differences in massive star models from various simulations.*
  How each code handles the Eddington limit and what that does to the tracks.
- **Mukhija & Kashi 2024**, ApJ 974, 124, arXiv:2408.01718.
  *Giant Eruptions in Massive Stars and their Effect on the Stellar Structure.*
  MESA models with eruptive mass loss.
- **Mukhija & Kashi 2026a, b**, ApJ 997, 66, arXiv:2511.12312 and ApJ 999,
  123, arXiv:2602.00546.
  *Presupernova Multiple Giant Eruptions in Massive Stars* and *Envelope
  Inflation and Outflow Driven by Energy Deposition in Massive Stars.*
- **Cheng, Goldberg, Cantiello, Bauer, Renzo & Conroy 2024**, ApJ 974, 270,
  arXiv:2405.12274.
  *A Model for Eruptive Mass Loss in Massive Stars.*
  MESA recipe: where locally super-Eddington energy exceeds the binding energy
  of the overlying layers, they are removed. Rates up to about 0.01 solar
  masses per year; stars above about 20 solar masses avoid the red-supergiant
  phase.
- **Cheng, Conroy & Goldberg 2026**, ApJ 1005, 115, arXiv:2603.00231.
  *Calibrating Eruptive Mass Loss in Red Supergiants with Local Group Data.*
- **Pauli, Langer et al. 2026**, A&A 707, A11, arXiv:2601.08822.
  *The drastic impact of Eddington-limit induced mass ejections on massive star
  populations.*
  MESA prescription that removes mass when models inflate at the Eddington
  limit; reproduces the HD limit in Magellanic Cloud populations.
- **Santarelli et al. 2026** `[check]`, ApJ (accepted), arXiv:2510.11772.
  *MESA-QUEST: Tracing the Formation of Direct Collapse Black Hole Seeds via
  Quasi-stars.*
  Implements the Dotan, Rossi & Shaviv 2011 porous wind and the Fiacconi &
  Rossi variant as MESA wind options; code stated to be public. Volume and page
  not confirmed.
- **Fiacconi & Rossi 2016**, MNRAS, doi:10.1093/mnras/stv2237,
  arXiv:1509.07511.
  *Bright vigorous winds as signposts of supermassive black hole birth.*
  Per MESA-QUEST, adds an advection term to the Dotan et al. 2011 wind that
  weakens it considerably.
- **Hassan et al. 2026**, ApJ 998, 65, arXiv:2510.18301.
  *The Growth of the Central Black Holes in Quasi-stars.*
  Another MESA quasi-star study citing the porosity wind literature.
- **Dittmann & Cantiello 2025, 2026**, ApJ 979, 245 and ApJ 1010, 113.
  *A Semi-analytical Model for Stellar Evolution in AGN Disks* and *The Effects
  of Accretion Feedback on Stellar Evolution in AGN Disks.*
  Use super-Eddington mass loss in stellar-evolution models.
- **Lau, Hirai, Mandel & Tout 2024**, ApJL 966, L7.
  *Expansion of Accreting Main-sequence Stars during Rapid Mass Transfer.*
  Cites the anchor (how was not checked).
- **Cehula & Pejcha 2026**, MNRAS 546, stag014, arXiv:2505.10616.
  *On the effects of radiation on mass transfer in binary stars.*
  Photon tiring appears in the abstract.
- **Yu & Weinberg 2018**, ApJ 863, 53, arXiv:1806.00164.
  *Super-Eddington Winds from Type I X-Ray Bursts.*
  MESA hydro of super-Eddington winds in another regime; useful for technique.
- **Guichandut et al. 2021**, ApJ 914, 49, arXiv:2103.08476.
  *Expanded Atmospheres and Winds in Type I X-Ray Bursts…*
  Steady-wind treatment of the same regime.

## Looked for, not found or not listed

- A Shaviv & Dotan nova-specific proceedings paper: not found.
- Ruggles & Bath 1979 (supercritical winds from novae) and Żytkow 1972
  (stationary mass outflow): no match in Crossref, so left out.
- Kaaz, Quataert et al. 2026, arXiv:2609.20920, *Little Red Dots As
  Super-Eddington Fountain Flows*: preprint outside stellar physics that uses
  the tiring and fountain idea.
- The nova observation and nova-evolution papers cited by Shaviv 2001b itself
  (e.g. Prialnik & Kovetz 1995, Starrfield 1999, Schwarz et al. 1998 and 2001,
  Livio 1992) are not listed here; see the reference list in the PDF.
