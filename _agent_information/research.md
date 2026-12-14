# Context & Science Background (orientation, not authority)

This file gives an agent enough context to work in the repository without
misreading it: what the project is about, what the models are, what was run,
and where the real details live. It deliberately does **not** explain the
implementation or state scientific conclusions — for those, read the **code**
and the **paper drafts** (`articles/POR/`). See the *Neutrality note* at the
end.

---

## 1. What this project is

A research codebase for a stellar-evolution project (Ofek Eshet & Nir J.
Shaviv, Racah Institute of Physics, Hebrew University of Jerusalem). It has
three parts:

1. **MESA simulations** — a grid of massive-star runs (mostly 10–300 M☉)
   under `runs/POR/`.
2. **Plotting pipeline** — `graphs/main.py` + per-plot modules (output:
   `plotted_results/`).
3. **Paper drafts** — `articles/POR/apj_draft/` (main) and
   `articles/POR/apj_por_skeleton/` (skeleton/notes).

## 2. The research topic (context)

Massive-star envelopes can approach the **Eddington limit** — the point where
the outward radiation force balances gravity. Near this limit, energy
transport in radiation-dominated envelopes is a key modeling question, and
different 1D treatments exist (modifying convection, modifying the opacity,
etc.). This project studies and compares such treatments as implemented in
MESA, with a focus on a treatment that reduces the **opacity** locally, an
idea motivated by the physics of porous (inhomogeneous) envelopes near the
Eddington limit (see `references.md` for the underlying literature).


## 3. The models that exist (facts)

Run folders live under `runs/POR/<mass>m/<PMS|ZAMS>/`:

| Folder name | What it is | Why it exists |
|---|---|---|
| `POR` | the opacity-reduction model studied in this project | the main object of study |
| `normal` | default MESA transport | baseline comparison |
| `mlt++` | MESA's MLT++ (predictive convection) | comparison scheme |
| `SAR_2`, `SAR_5` | MESA's built-in superadiabatic reduction (scale 2 / 5) | comparison scheme |
| `_cold`, `_default`, `_memtest` and more suffixes | are for variances of the models.

How each scheme is configured is in the run folders' `inlist_project` files —
the code, not this doc, is the source of truth.
use mesa source code ($MESA_DIR) for documentation what fields mean, you can also use the mesa vs code extension

## 4. The grid (facts)

run information find inside `inlist_project`
folder path its the name of the run,
inlist_project and the path should match

PMS - pre main sequence
ZAMS - zero age main sequence

## 5. Where the implementation lives (pointers, not explanations)

- **The model physics:** implemented as a MESA function extension enabled via
  `use_other_opacity_factor = .true.` in `inlist_project`; the subroutine
  lives in `src/run_star_extras.f90` in each run folder. Extra history/profile
  columns are also defined there. MESA itself is not modified.
- **Logging:** HDF5 history/profiles are written by `src/hdf5_logs.f90` instead of .data ascii mesa default.
- **Plotting:** `graphs/*.py`; `plotstyle.py` centralizes styling.
- If you need to *understand* the implementation, read these files — do not rely on summaries in this folder.

## 6. Terminology

| Term | Meaning |
|---|---|
| POR | Porosity-motivated Opacity Reduction (this project's model) |
| SAR | SuperAdiabatic Reduction (MESA built-in) |
| MLT++ | MESA's predictive-convection gradient reduction |
| Γ (gamma) | the Eddington ratio L/Ledd (radiative luminosity) |
| SEW | Super-Eddington Winds (not implemented in the runs; discussed in the draft) |
| HD limit | Humphreys–Davidson limit (empirical upper envelope of luminous stars) |
| PMS / ZAMS | pre-main-sequence / zero-age main-sequence start |
| `extra_opacity_factor` | the profile/history quantity holding the applied opacity multiplier |
| density inversion / inflation | structural features discussed in the massive-star literature (see `references.md`) |

## 7. Neutrality note (please read)

These markdown files are **orientation only**. They are not the authority on:

- the scientific findings (read the draft, the data, and the outputs), or ask the user.
- the implementation (read the code).

Do not adopt conclusions — positive or negative — from this briefing. If you
are asked to summarize or evaluate results, derive them yourself from the
data (`runs/.../LOGS/`), the code, and the paper drafts. Question the framing
here the same way you would question any source.
