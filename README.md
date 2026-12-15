# Intro

Research code base for the porosity-reduction extension to MESA, by Ofek Eshet, under the guidance of Prof. Nir Shaviv.

In order to simulate massive and supermassive stars with MESA, we add an opacity (porosity) reduction algorithm, which is a 1D approximation of the real 3D effect inside massive stars.

With this code base we managed to simulate stars up to 100 solar masses, from creation up to Si burning (the 10 solar mass models stop at C burning instead, since they never ignite Si).

## Model logic

- **Target**: reduce the effective Eddington ratio (gamma = L / L_Edd) to about 0.8.
- **Trigger**: whenever gamma exceeds 0.8, the opacity is reduced by a few percent.
- **Rate**: the reduction is applied slowly, in small steps, until gamma reaches the target.

The reduction percentage is computed from the current gamma, the previously applied reduction factor, and a smoothing factor (`alpha = 0.1`). This makes the descent slower and the derivatives more continuous, which ensures a smooth MESA run.

In practice, the model is implemented as an opacity multiplier (`extra_opacity_factor`) that is written into the stellar structure and read back by MESA when the opacity is evaluated.

# Running it yourself

## Requirements

- MESA 26.4.1
- MESA SDK 26.3.2
- [uv](https://docs.astral.sh/uv/getting-started/installation/)
- Run `uv sync` to create the Python environment used by the plotting scripts.

## Folder naming convention

Folder names follow the format `{mass}m-{model}_{options}`.

Options:

- `_reduction` — the run includes mass loss (Dutch winds, `Dutch_scaling_factor = 0.66`).
- `_post` — the star is evolved starting from the main sequence instead of from core formation (`create_pre_main_sequence_model = .false.`).

Models:

- `ours` — the porosity-reduction model described above.
- `normal` — the default MESA model, with no opacity reduction.
- `mlt++` — the default MESA model with MESA's MLT++ (predictive convection) treatment enabled, i.e. `okay_to_reduce_gradT_excess = .true.` with `gradT_excess_max_change = 0.01`.
- `supereduction_a=2` / `supereduction_a=5` — MESA's built-in superadiabatic reduction, with a scale factor of 2 or 5.

Masses range from 10 to 100 solar masses, with both pre-main-sequence and post-main-sequence runs for every model. The 300 solar mass star is run with the `ours` model only.

## How to run

All run scripts live in `run_scripts/`. `new_version/.bashrc` and `new_version/.zshrc` add that folder to `PATH` (sourced from your `~/.bashrc` / `~/.zshrc`), so you can call the scripts as commands from any directory — no need to be at the repo root:

```sh
run.sh          # or: clean.sh, watchdog.sh, rerun_from_photo.sh
```

`run.sh` **auto-discovers** every run folder under `runs/<AREA>/<mass>m/<model>/<PMS|ZAMS>/` and runs each one in turn: clears `photos/`, runs `./mk`, then `watchdog.sh` (which launches MESA and automatically restarts it from the last photo on transient failures). Metadata for every step is appended to `run_log.txt`.

The full grid takes about a week, plus another week for the 300 M☉ `ours` run.

### Filters

| Flag/argument | Meaning | Example |
|---|---|---|
| *(positional)* | Only run folders whose **exact name** matches | `run.sh POR SAR_2` |
| `-M, --model LIST` | Models (the folder between mass and PMS/ZAMS: `base`, `cold`, `default`, `memtest`, `suite`, ...), comma-separated | `run.sh -M cold,memtest` |
| `-t, --type LIST` | Run-folder names (the scheme), comma-separated | `run.sh -t POR,SAR_2` |
| `-m, --mass SPEC` | Mass values or ranges (comma-separated) | `run.sh -m 40-100` |
| `-l, --like STR` | Keep folders whose **path contains** STR — repeatable / comma-separated, OR semantics | `run.sh --like cold` |
| `-n, --dry-run` | Only print the matching folders, don't run | `run.sh -n` |
| `-h, --help` | Show full usage | `run.sh --help` |

Different filter kinds combine with **AND**; multiple values within one kind combine with **OR**. Examples:

```sh
run.sh                                   # every folder in every research area
run.sh POR                               # everything under the POR research area
run.sh -m 40-100                         # only masses 40..100 M☉
run.sh -m 60                             # only 60 M☉
run.sh -t POR,SAR_2                      # only these schemes
run.sh -M cold                           # only the cold model
run.sh -t POR,SAR_2 -m 10-100            # combined filters
run.sh --like cold                        # only paths containing "cold"
run.sh --like cold --like memtest         # cold OR memtest
run.sh -m 30 --like cold                  # 30 M☉ cold runs only
run.sh -n -m 10-100                       # preview before running
```

### Other scripts

The old per-purpose run scripts (`run-rest.sh`, `run_cold.sh`, `run_memtest.sh`, `run-a_5.sh`, `run_one.sh`) have been **removed** — their jobs are covered by `run.sh` filters (see above). Two scripts remain, with unique behavior:

- `rerun_from_photo.sh` — recompile and resume runs from their last photo (`./mk` + `./re`); useful after an interrupted grid. Accepts the same filters as `run.sh` (including research areas as positional arguments, plus `--from FOLDER` to resume from a specific folder). Excludes the 300 M☉ runs by default:
  ```sh
  rerun_from_photo.sh                  # all folders except 300 M☉
  rerun_from_photo.sh POR              # everything under the POR research area
  rerun_from_photo.sh -m 30 --like cold
  rerun_from_photo.sh --from runs/POR/30m/cold/PMS/POR
  ```
- `clean.sh` — removes MESA temp caches (`./clean` per folder) across the run tree; accepts the same filters:
  ```sh
  clean.sh                              # clean every run folder
  clean.sh POR                          # everything under the POR research area
  clean.sh -m 30 --like cold
  clean.sh -n                           # preview only
  ```
- `run_pipeline.sh` — the full workflow in one command (same filters as `run.sh`): runs the grid, writes a Markdown summary of results/timing, plots the succeeded runs with `graphs/code/main.py`, and archives everything into `run_report_<ts>.zip` (summary + `run_log.txt` + per-run logs + succeeded runs' `LOGS/` + new plots), preserving paths relative to the git root so the zip can be unpacked on another machine:
  ```sh
  run_pipeline.sh -m 40-100             # run, summarize, plot, archive
  run_pipeline.sh POR --no-logs         # skip the heavy LOGS/ data
  run_pipeline.sh --resume              # continue after an interruption
  run_pipeline.sh -n                    # preview only
  ```

  `--resume` continues the last pipeline from where it stopped: runs that
  already completed are skipped, and the remaining ones are resumed from
  their last photo (`rerun_from_photo.sh`, `./mk` + `./re`). If the run step
  dies (e.g. disk full), the pipeline stops before plotting/archiving,
  prints `--resume` guidance, and saves its state in `tmp/pipeline_state.json`;
  the archive step also checks for free space before writing the zip.

If a freshly spawned shell doesn't see the commands (e.g. you use a different shell), source the relevant file once: `source new_version/.bashrc` (bash) or `source new_version/.zshrc` (zsh), or start a new terminal.

Run logs are written to `run_log.txt`; read it to check the state of a run. Each folder also keeps its own `watchdog.log`.

### watchdog.sh

If a run fails for a reason that is not a MESA failure, the watchdog restarts it automatically using the `re` command, resuming from the last saved photo.

Usage: `watchdog.sh [--re] [run_dir] [idle_minutes]`. Pass `--re` to always start with `./re` (resume from the last photo) and never `./rn`, e.g. `../watchdog.sh --re`.

### HDF5 logs

Every run folder writes its history and profiles as HDF5 instead of MESA's ASCII: `LOGS/history.h5`, `LOGS/profile<N>.h5` and `profile_final.h5`. `LOGS/profiles.index` stays ASCII, as in MESA. This is done by `src/hdf5_logs.f90` (called from `run_star_extras.f90`, built via `make/makefile`); MESA itself is not modified.

The values come from MESA's own history/profile routines, and the rows/profiles written are exactly the ones MESA would write in ASCII, including restarts from photos (which append, as MESA does). Each file holds `data` (float64, rows x columns), `column_names`, `column_is_int`, and the MESA header items as root attributes, e.g. in python `h5py.File('LOGS/history.h5')['data'][:, j]`.

The mode is set in `inlist_project` with `x_character_ctrl(1)`: `'hdf5'` (default), `'hdf5+ascii'` (both, for validation) or `'ascii'` (stock MESA).

`10m-bintest` is the validation folder (a short `10m-ours_reduction` run in `'hdf5+ascii'` mode): `./mk && ./rn && ./check` compares every HDF5 file with its ASCII twin, value by value.

All existing LOGS are in this format. The plotting scripts read them through `mesa_h5.py`, a drop-in for `mesa_reader` (`import mesa_h5 as mr`): paths like `LOGS/history.data` are read from `LOGS/history.h5`, and folders that still have ASCII logs are read with `mesa_reader` as before.

`log_tools/` (Fortran; build with `log_tools/build`) converts old logs:

- `log_tools/convert_ascii_run <folder>` converts `<folder>/LOGS` from ASCII, checks every file against the ASCII value by value, and only then deletes the ASCII.
- `log_tools/legacy_h5_to_hdf5 <LOGS>` converts logs written by the older `mesa-logs-binary-v1` converter (`mesa_logs_binary.zip`). That converter dropped the profile headers; `model_number` is restored from `profiles.index`, and `num_zones`, `star_age`, `time_step`, `star_mass`, `he/co/fe/neutron_rich_core_mass`, `kh_timescale` and `center_h1/he4/c12/o16/ne20` from the history row of the same model (MESA writes those from the same variables). The other header items are not available for those runs.

# Creating graphs

Once simulations are finished, run `uv run graphs/code/main.py` (from the repo root) to generate the graphs. It **discovers run folders the same way `run.sh` does** — `runs/<AREA>/<mass>m/<model>/<PMS|ZAMS>/` — and accepts the same filters:

```sh
uv run graphs/code/main.py                      # every folder in every research area
uv run graphs/code/main.py POR                  # everything under the POR research area
uv run graphs/code/main.py -m 10-100            # only masses 10..100 M☉
uv run graphs/code/main.py -m 60                # only 60 M☉
uv run graphs/code/main.py -t POR,SAR_2         # only these schemes
uv run graphs/code/main.py -M cold              # only the cold model
uv run graphs/code/main.py -t POR,SAR_2 -m 10-100  # combined filters
uv run graphs/code/main.py --like cold          # only paths containing "cold"
uv run graphs/code/main.py -n                   # preview matching folders, don't plot
```

Flags: `-m/--mass` (values/ranges, comma-separated), `-M/--model` (comma-separated models), `-t/--type` (comma-separated run-folder names / schemes), `-l/--like` (path substring, repeatable), `-n/--dry-run`. The positional arguments select **research areas** (top-level folders under `runs/`, e.g. `POR`); default is all research areas. Outputs go to `graphs/plots/` (gitignored) and mirror the runs layout: `graphs/plots/<AREA>/<mass>m/<model>/<PMS|ZAMS>/...`. Comparison plots compare the schemes within one model, mass and phase. Cross-mass HR and radius-time comparison figures (base-model POR runs) are generated unless type/like filters (`-t`/`-l`) are used or a model filter leaves out `base`.

Kippenhahn diagrams are generated per run by `kippenhahn_plot.py` and are included in the normal `main.py` pass. They show enclosed mass versus star time to live, with nuclear burning by fuel type, mixing regions (convection, overshoot, semiconvection, thermohaline, ...), temperature inversions (`gradT < 0`), density inversions in the outer envelope (where `logRho` increases outwards), and porosity-reduction regions (`extra_opacity_factor < 1`). Overlapping density-inversion and porosity zones keep both fills; their shared border is drawn as a slightly wider amber line beneath the dark porosity outline, so both colours remain visible without hiding each other. The red star-boundary line is lifted slightly above the surface and drawn in the background layer, so it does not cover the density-inversion and porosity-reduction outlines either. To make one directly:

```sh
uv run graphs/code/kippenhahn_plot.py 10 POR --phase PMS
```

# Adding the porosity-reduction model to your own project

## Mixing length

First, we recommend using `MLT_option = 'TDC'` in `inlist_project`. This increases the stability of MESA significantly.

## Required changes

The opacity reduction is implemented as a MESA function extension, enabled with `use_other_opacity_factor = .true.` in the inlist file.

Then copy the `other_opacity_factor` subroutine and the `extra_opacity_factor_memory_target` variable declaration into your own `run_star_extras.f90`. If you do not have this file, copy ours into your project.

### Data

If you also want the extra columns that we added, you need to declare them in the history and profile output functions — see the `run_star_extras.f90` file for an example.

# issues

## mac

most of the runs were done on mac.

1. we add issue with mac with null type of numbers (doubles i think), we add to add some env vars to change the way fortran looks at numbers in mac.

export FFLAGS="-O2 -fno-range-check -fopenmp"

2. long executions - after 4 days of running the same model we used to get deadlock, this is why we created the watchdog, should not happen on linux but it is statistics. some bug in openmp lib i think.