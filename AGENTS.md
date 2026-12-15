# AGENTS.md

This is the research workspace of Ofek Eshet and Prof. Nir J. Shaviv (Racah
Institute of Physics, Hebrew University of Jerusalem). We study stars whose
luminosity approaches or exceeds the Eddington limit. We build physically
motivated treatments of that regime into the 1D stellar evolution code MESA,
run them on grids of stars, and publish the results.

The work is split into **research areas**. Each area has its own runs, plots
and paper, in folders named after it:

| Area | Topic | Status |
|---|---|---|
| `POR` | Porosity-motivated Opacity Reduction (inside the star) | runs done, paper in draft |
| `SEW` | Super-Eddington Winds (mass loss from the star) | planned next |

This file is context, not a rulebook. For physics and results, the code, the
inlists, the data and the papers are the source of truth. If this file
disagrees with them, trust the source and tell us so we can fix the file.
Workflow is the exception: the guides below describe how we intend to work, and
the scripts don't fully follow it yet. Where a script and a guide disagree,
point out the gap instead of copying the script.

**Guides for hands-on work.** This file is enough for discussion and analysis.
Each kind of hands-on work has a guide in the folder where that work happens.
Some tools load it on their own when you open a file there; if yours didn't,
read it before you start.

| Work | Guide |
|---|---|
| Simulations: physics hooks, inlists, runs on fornax, and `run_scripts/` | [`runs/AGENTS.md`](runs/AGENTS.md) |
| Plots and the plotting code | [`graphs/AGENTS.md`](graphs/AGENTS.md) |
| Literature | [`_references/references.md`](_references/references.md) (PDFs of key papers next to it) |

## How we'd like you to think

- Use your own judgment. This file explains *why* we work the way we do; reason
  from that when a case isn't covered.
- Question anything, including our physics, code, framing, and the claims in
  the drafts. If you think something is wrong or there is a better way, say so
  and explain why. Reasoned disagreement is worth more to us than agreement.
- Form your own view from the data and the literature rather than repeating ours.
- Say what you checked and what you assumed.

---

# The research

## The problem

Massive stars live close to the Eddington limit, where the push of radiation on
the gas balances gravity. In radiation-dominated envelope layers, especially
near opacity peaks (iron, helium and hydrogen ionization), the local radiative
luminosity can approach or exceed the local Eddington luminosity.

Standard 1D stellar evolution treats every shell as smooth and homogeneous, and
it handles these layers badly: envelopes inflate, density inversions appear,
timesteps collapse and runs stall. The usual fixes are numerical devices that
change convective transport (in MESA: MLT++ and superadiabatic reduction, SAR),
or controls tuned case by case until each star gets through.

## The physical picture we build on

A real layer near the Eddington limit does not stay homogeneous. Radiative
hydrodynamic instabilities make it clumpy, or *porous*. Radiation escapes
through the low-density channels, so the average radiative force per unit mass
on the gas is lower than in a smooth layer. Two consequences follow:

- **Inside the star**, a porous layer can carry more than the classical
  Eddington luminosity and still stay bound. The effective Eddington limit is
  higher.
- **Further out**, the density falls, the clumps become optically thin, and the
  reduction fades. The excess radiative force then drives an optically thick,
  continuum-driven wind (a super-Eddington wind). Where this happens sets the
  mass-loss rate.

The picture comes from Shaviv (1998, 2000, 2001a, 2001b) and Owocki, Gayley &
Shaviv (2004). 3D radiation-hydrodynamic simulations (e.g. Jiang et al. 2015,
2018) show radiation escaping through low-density regions.

## What we do

Every research area goes through the same loop:

1. **Take one piece of the physical picture** and express it as the simplest
   1D prescription that captures it.
2. **Implement it as a MESA extension:** hooks in each run folder's
   `src/run_star_extras.f90`, switched on from `inlist_project`. MESA itself is
   not modified.
3. **Run a grid of stars** (a range of masses, started at PMS or ZAMS) with
   near-default MESA settings, and run the same stars with baselines: default
   MESA and the existing remedies.
4. **Compare** how far and how stably each scheme evolves the stars, what it
   predicts (HR tracks, structure, inflation and inversions, mass loss), and
   what it costs in run time.
5. **Write the paper:** present the physical idea and its literature, describe
   the implementation exactly, show the comparison, and state the limitations.

**Why near-default settings (KISS).** We claim that a physically motivated
scheme works without case-by-case tuning. A run that only works after tuning
weakens that claim, so we change as little as possible. This is a scientific
argument, not a ban: if you think a setting should change for a physical
reason, make the case.

## Research areas

An area uses the same folder name under `runs/`, `articles/` and
`graphs/plots/`. To add one, create `runs/<AREA>/` and `articles/<AREA>/`, then
add a row to the table at the top and a section here.

### POR: Porosity-motivated Opacity Reduction

This is the interior side of the picture. Where the local Eddington ratio Γ is
high, POR lowers the opacity slightly, standing in for porosity that a 1D model
cannot resolve. It is compared with default MESA, MLT++ and SAR.
Implementation: the `other_opacity_factor` hook in `src/run_star_extras.f90`.
Paper: `articles/POR/`.

### SEW: Super-Eddington Winds (planned)

This is the mass-loss side of the picture: the winds that super-Eddington
layers drive. The current runs use only standard wind recipes, so this mass
loss is missing from them, most noticeably in the most massive stars. Earlier
standalone work, a Julia solver for the structure of an optically thick
super-Eddington wind, is in `../Full-Wind-Solution-Reorganized/` (outside this
repo).

## Papers

Each area's paper is in `articles/<AREA>/`. Next to a draft you will usually
find notes (e.g. `points.md`) and the bibliography
(`references.tex`). Claims and citations specific to an area belong there.

Papers are work in progress, so read with caution. 

## Terms

| Term | Meaning |
|---|---|
| Γ | Local Eddington ratio L_rad / L_Edd. It uses the *radiative* luminosity only, because only the radiative flux pushes the gas. |
| Eddington limit | The luminosity at which the radiative force on the gas balances gravity |
| Porosity | Inhomogeneity that lets radiation escape through low-density channels, lowering the effective opacity |
| Inflation | An extended, low-density outer envelope near the Eddington limit |
| Density inversion | Density increasing outward in a layer |
| PMS / ZAMS | Run starts at the pre-main sequence / at the zero-age main sequence |
| MLT, TDC | Mixing-length theory; MESA's time-dependent convection option |
| MLT++, SAR | MESA's built-in remedies for these layers; both act on convective transport |
| HD limit | Humphreys–Davidson limit: the observed upper bound of luminous stars on the HR diagram |

---

# Where things are

| Path | Contents |
|---|---|
| `runs/<AREA>/<mass>m/<model>/<PMS\|ZAMS>/<scheme>/` | One MESA run per folder. `runs/OTHER/` holds one-offs. |
| `articles/<AREA>/` | Paper drafts (git-ignored, so they have no version history). |
| `graphs/code/`, `graphs/plots/` | Plotting code and its output. |
| `run_scripts/` | Scripts that run, resume and clean the grid. |
| `common/binary_logs/` | Log-format tools. |
| `_references/` | The literature list and PDFs of key papers. |
| `*.zip`, `tmp.json` (root) | Large archives, git-ignored. |

**The runs.** The run folder's name is the scheme. The baselines are
`normal` (default MESA), `mlt++`, and `SAR_2` / `SAR_5` (superadiabatic
reduction with scale 2 or 5). An area's own scheme uses the area name (e.g.
`POR`). The folder above PMS/ZAMS is the model, the variant the run belongs
to: `base` for the main grid, and `cold`, `default`, `memtest`, `suite` (and
e.g. `wd_nova_burst` under SEW) for the others. Runs are compared with the
other schemes of the same model. A run's
`inlist_project` defines what it actually is (physics, scheme, winds, stopping
condition), so read it rather than trusting the name. If the two disagree,
point it out.

**The data.** Each run's output is in its `LOGS/` folder as HDF5
(`history.h5`, `profile<N>.h5`). Read it with `graphs/code/mesa_h5.py`, a
drop-in for `mesa_reader`. Most of the grid's logs are on this machine. Format
details are in `graphs/AGENTS.md`.

## Ground rules

- **Data is evidence.** Never edit simulation output to make a result or a
  figure look better. Fix the plotting, or report what you found.
- **Don't start, restart or clean runs unless asked.** They take days to months
  of machine time.
- **Ask before deleting** anything. Runs and outputs were curated by hand.
- **Git needs manual approval.** Work on the branch that is checked out
  (usually `master`). Never create or switch branches, and never run a git
  command that changes anything (commit, add, stash, merge, rebase, reset,
  checkout/switch, push, pull, ...), unless Ofek approves that exact command
  first. Read-only commands (`status`, `diff`, `log`, `show`) are fine. If a
  tool or prompt suggests a new branch, ask Ofek instead of following it.
- **Ask and talk** free and self thinking is encouraged, just talk about your thoughts before big implemendations and changes. 
