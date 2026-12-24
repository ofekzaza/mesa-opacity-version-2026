# Core references

This is the literature shared by all research areas. Each entry has one line on
why it matters, as a memory aid; read the paper before relying on it. Each
paper's own bibliography is in its `articles/<AREA>/.../references.tex`.

PDFs in this folder (arXiv preprints, named `Author_year_topic.pdf`): Shaviv
2000, 2001a and 2001b; Owocki, Gayley & Shaviv 2004; Jiang et al. 2015, 2017
and 2018; Schultz, Bildsten & Jiang 2020 and 2023; Sanyal et al. 2015 and 2017;
Paxton et al. 2013; Jermyn et al. 2023. Shaviv 1998 is not on arXiv, so it has
no PDF here yet.

## Porosity and super-Eddington physics (the foundation)

- **Shaviv 1998**, ApJ 494, L193, doi:10.1086/311182.
  *The Eddington Luminosity Limit for Multiphased Media.*
  In an inhomogeneous medium the mean radiative force is reduced, so the
  luminosity can exceed the classical Eddington limit.
- **Shaviv 2000**, ApJ 532, L137, doi:10.1086/312585.
  *The Porous Atmosphere of η Carinae.*
  Applies the porosity idea to η Carinae's super-Eddington eruption.
- **Shaviv 2001a**, ApJ 549, 1093, doi:10.1086/319428.
  *The Nature of the Radiative Hydrodynamic Instabilities in Radiatively
  Supported Thomson Atmospheres.*
  The instabilities that make these layers inhomogeneous.
- **Shaviv 2001b**, MNRAS 326, 126, doi:10.1046/j.1365-8711.2001.04574.x.
  *The Theory of Steady-State Super-Eddington Winds and its Application to Novae.*
  Steady winds from a porous super-Eddington atmosphere, and the mass-loss
  rates they give.
- **Owocki, Gayley & Shaviv 2004**, ApJ 616, 525, doi:10.1086/424910.
  *A Porosity-Length Formalism for Photon-Tiring-limited Mass Loss from Stars
  above the Eddington Limit.*
  A simple scaling for the effective opacity of a porous medium and the mass
  loss it allows.

## 3D simulations of radiation-dominated envelopes

- **Jiang et al. 2015**, ApJ 813, 74. Local 3D radiation hydrodynamics at the
  iron opacity peak: radiation escapes through low-density regions.
- **Jiang et al. 2018**, Nature 561, 498. Global 3D radiation hydrodynamics of
  massive-star envelopes.
- **Schultz, Bildsten & Jiang 2020**, ApJ 902, 67. Uses 3D results to correct
  1D radiative transport, which is close in spirit to what we do.

## The 1D problem

- **Sanyal et al. 2015**, A&A 580, A20. Massive stars locally exceed the
  Eddington limit, which leads to inflation and density inversions.
- **Humphreys & Davidson 1979**, ApJ 232, 409. The empirical upper limit of
  luminous stars.

## MESA

- **Paxton et al. 2013**, ApJS 208, 4. MESA for massive stars; introduces MLT++.
- **Jermyn et al. 2023**, ApJS 265, 15. Time-dependent convection and
  superadiabatic reduction (SAR).

## Mass loss

- **Vink, de Koter & Lamers 2001**, A&A 369, 574. The hot-star wind recipe
  behind MESA's "Dutch" hot winds.
- **Björklund et al. 2023**, A&A 676, A109, arXiv:2203.08218 (PDF here). Newer
  hot-star rates, about 3 times below Vink for O stars and with no jump near
  25,000 K. MESA's `Bjorklund` scheme; used in POR's `winds_test` model.
- **Romagnolo et al. 2026**, *The Stellar Winds Atlas I*, arXiv:2601.02263 (PDF
  here). Compares the hot, Wolf–Rayet and cool wind recipes in use, with their
  valid ranges.
- **Nugis & Lamers 2000**, A&A 360, 227. Wolf–Rayet winds.
- **Sabhahit et al. 2022**, MNRAS 514, 3736. Mass loss and evolution of very
  massive stars.
