# Agent Information — start here

This folder is the shared briefing for AI agents working in this repository.
If you are an agent (or a human onboarding into this codebase), read this file
first, then the one(s) relevant to your task.

## What this project is

A research codebase for a stellar-evolution project by Ofek Eshet & Nir J.
Shaviv (Racah Institute of Physics, Hebrew University of Jerusalem): MESA
simulations of massive stars (10–300 M☉), a plotting pipeline, and paper
drafts. The research topic and the models are described at a high level in
`research.md`; the implementation lives in the code, not in these files.

## Files in this folder

| File | What it is for |
|---|---|
| `basic.md` | **How we work**: environment, commands, repo map, conventions, and pitfalls. Read this before touching anything. |
| `research.md` | **Context**: what the research is about, the models that exist, the grid, and where the implementation lives. Orientation only — no conclusions. |
| `references.md` | **The literature**: the papers the research is based on (or related), annotated with why each is relevant. |

## Quick repo map (top level of `new_version/`)

| Path | Contents |
|---|---|
| `runs/POR/<mass>m/<PMS\|ZAMS>/` | The MESA run grid (model folders). Primary data source. |
| `run_scripts/` | `run.sh`, `watchdog.sh`, `rerun_from_photo.sh`, `clean.sh` (on PATH via `.bashrc`/`.zshrc`). |
| `graphs/` | Python plotting pipeline (`main.py` + per-plot modules). Outputs go to `plotted_results/`. |
| `graphs/_legacy_code/` | Superseded Julia plotting system (`julia_plots/`) and a Python fork; kept for reference, not extended. |
| `articles/POR/` | Paper drafts: `apj_draft/` (main paper), `apj_por_skeleton/` (skeleton/notes). |
| `common/binary_logs/` | HDF5 log I/O (`mesa_h5.py` front end, `log_tools/` Fortran converters). |
| `mesa_logs_binary.zip`, `plotted_results.zip`, `tmp.json` | Large artifacts (git-ignored); do not move/commit. |

## Ground rules (the short version)

- **Scientific correctness first.** Never modify simulation data or physics
  results to make a plot look better; change the *plotting* instead.
- **Minimal, general changes.** The project deliberately uses near-default MESA
  configs (KISS). Don't overfit physics or configs case-by-case.
- **The markdown files here are orientation, not authority.** For the
  implementation read the code; for scientific claims read the drafts and the
  data. Don't let this briefing bias your analysis (see the Neutrality note in
  `research.md`).
- **Verify on small/fast runs first** (e.g. the 10 M☉ models) before touching
  anything slow or long (the 300 M☉ runs are very expensive and fragile).
- **The full run grid is a long, serial, machine-hours job.** Never casually
  restart it; use the filters in `run.sh`/`graphs/main.py`.
- Ask before deleting anything; the figure outputs have been curated once and
  junk/duplicate cleanup is a known minefield (see `basic.md`).
