# How I Work — operating rules for agents

Practical guide to this repository: environment, commands, conventions,
and gotchas. Written for AI agents that will run commands and edit files here.

---

## 1. Environment

| Thing | What it is |
|---|---|
| MESA | 26.4.1 (Fortran), built with MESA SDK 26.3.2 |
| Python | `uv`-managed venv at `.venv/` (run `uv sync` after cloning) |
| Plotting | matplotlib, headless `Agg` backend (set before importing pyplot) |
| Shell | bash/zsh; `new_version/.bashrc` & `.zshrc` add `run_scripts/` to `PATH` |
| Julia | only the legacy plotting system under `graphs/_legacy_code/julia_plots/` — superseded, do not extend |

The `run.sh`-style commands are just scripts in `run_scripts/`; if a fresh
shell can't find them, `source new_version/.bashrc` (bash) or
`source new_version/.zshrc` (zsh).

## 2. The run grid (data)

Runs live at `runs/POR/<mass>m/<PMS|ZAMS>/<model>`. **Mass** = 10, 20, 30,
40, 50, 60, 70, 80, 90, 100, 300 (plus 1.1 in `runs/OTHER`). **Phase**:
`PMS` (pre-main-sequence start) or `ZAMS` (post-main-sequence start).

Model folder names:

| Name | Meaning |
|---|---|
| `POR` | the porosity-reduction model (this paper's model) |
| `normal` | default MESA, no opacity reduction |
| `mlt++` | MESA MLT++ (predictive convection), `okay_to_reduce_gradT_excess = .true.`, `gradT_excess_max_change = 0.01` |
| `SAR_2`, `SAR_5` | MESA built-in superadiabatic reduction, scale factor 2 / 5 |
| `_cold` | variant with cold winds |
| `_default` | variant with default settings |
| `_memtest` | variant used for memory testing |

(Some older folder names use `{mass}m-{model}_{options}` with `_reduction`
= Dutch winds mass loss with `Dutch_scaling_factor = 0.66`, and `_post` =
post-MS start.)

Each run folder contains a MESA project: `inlist`, `inlist_project`,
`inlist_pgstar`, `make/`, `src/` (with `run_star_extras.f90`,
`hdf5_logs.f90`), `mk`, `rn`, `re`, `clean`, and `LOGS/`.

### Logs are HDF5, not ASCII

- `LOGS/history.h5`, `LOGS/profile<N>.h5`, `LOGS/profile_final.h5`
  — datasets `data` (float64, rows×cols), `column_names`, `column_is_int`;
  MESA header items are **root attributes** (e.g. `star_age` is an
  attribute, *not* a column).
- `LOGS/profiles.index` stays ASCII (as in stock MESA).
- Read them with `mesa_h5.py` (a drop-in for `mesa_reader`):
  `import mesa_h5 as mr; h = mr.MesaData("LOGS/history.data")` maps to the
  `.h5` files automatically.
- Format chosen via `x_character_ctrl(1)` in `inlist_project`:
  `'hdf5'` (default), `'hdf5+ascii'` (both), `'ascii'` (stock).
- `10m-bintest` is the validation folder (`./check` compares HDF5 vs ASCII).
- `common/binary_logs/log_tools/` (Fortran) converts legacy/ASCII logs.

## 3. Commands

### Simulations

```sh
run.sh                          # all folders in the grid (auto-discovers runs/POR/<mass>m/<PMS|ZAMS>/)
run.sh -t POR,SAR_2             # only these model types
run.sh -m 40-100                # mass range
run.sh --like cold              # paths containing "cold" (OR with repeats)
run.sh -m 30 --like cold        # AND between filters
run.sh -n                       # dry run: just list matching folders
watchdog.sh [--re] [run_dir] [idle_minutes]   # auto-restarts failed runs from last photo
rerun_from_photo.sh -m 30       # ./mk + ./re (resume from photo); excludes 300 M☉ by default
clean.sh -m 30                  # remove MESA temp caches (./clean per folder)
```

- `run.sh` runs each folder: clears `photos/`, `./mk`, then `watchdog.sh`
  (launches MESA, auto-restarts from last photo on transient failures).
- Metadata for every step is appended to `run_log.txt` (repo root); each
  run folder also has its own `watchdog.log`.
- **Full grid ≈ a week of machine time** (+ another week for the 300 M☉
  `POR` run). Never launch this casually.

### Graphs

```sh
uv run graphs/main.py            # all graphs; same filter CLI as run.sh (-m/-t/-l/-n)
uv run graphs/kippenhahn_plot.py 10 POR --phase PMS
```

- Outputs go to `plotted_results/`, mirroring the runs layout:
  `plotted_results/POR/<mass>m/<PMS|ZAMS>/...`.
- Individual plot modules live in `graphs/` (e.g. `HEAT_MAP.py`,
  `evolution_graph.py`, `hr_diagram_script.py`, `logT_logRho_plot.py`,
  `material_composition_plot.py`, `por_prescription_plot.py`,
  `stellar_regimes.py`, `plotstyle.py`). `plotstyle.py` centralizes styling.
- Kippenhahn diagrams (`kippenhahn_plot.py`) show enclosed mass vs time-to-live,
  nuclear burning by fuel, mixing regions (convection/overshoot/semiconvection/
  thermohaline), temperature inversions (`gradT < 0`), density inversions in
  the outer envelope (`logRho` increasing outwards), and porosity-reduction
  regions (`extra_opacity_factor < 1`).

## 4. Conventions & rules

1. **Minimal changes; KISS.** The whole point of the project is that *basic,
   near-default configurations* work. Don't add physics knobs or config
   overfitting per case.
2. **Scientific correctness first.** Figures must be correct before they are
   pretty. Never "fix" a result by altering data or the simulation; fix the
   plotting.
3. **Reproducible & documented.** Keep commands runnable from the repo root;
   keep outputs deterministic; record decisions in logs/READMEs.
4. **Verification:** prefer the **10 M☉** models (fast) for any quick check;
   use single phases (`--phases pre_ms`) and `--formats png` for throwaway
   runs. Do long/full runs only when explicitly asked.
5. **Don't touch** the huge artifacts: `mesa_logs_binary.zip` (~18 GB),
   `plotted_results.zip`, `tmp.json` — they are git-ignored and heavy.
6. **git** is used; commit focused changes with meaningful messages. Behavior
   changes need verification output, not just a commit.
7. **Deletions are sensitive.** Figure outputs were curated once (junk and
   duplicates removed, an index README added). Before deleting files, ask;
   if you do clean up, prefer keeping canonical variants (see READMEs).

## 5. Pitfalls & gotchas

- **Server restarts kill background jobs.** Long Julia/Python render runs and
  MESA runs may not survive. Resume with small batches (filtered runs), never
  assume a background process is alive.
- **The 300 M☉ `POR` run is very slow and fragile.** It becomes prohibitively
  slow around ~1 Myr when gas pressure falls below 1% of total pressure —
  expected and documented, not a bug. Use it to inspect, not to iterate.
- **Profile fallback bugs.** Reading profiles requires fetching header
  attributes (e.g. `star_age`) via attribute access, not as columns; history
  `mass` is stored as `star_mass` (M/M☉). Profile column `mass` is the
  *enclosed mass* M_r (center = 0), not the stellar mass.
- **Heatmaps:** the `L_div_Ledd_effective` heatmap uses a **log** color
  scale (values ≤ 0 → NaN); other heatmaps are regular. Keep this distinction
  when regenerating.
- **macOS-only issues** (historical): Fortran `FFLAGS="-O2 -fno-range-check
  -fopenmp"` was needed; OpenMP deadlocks after ~4 days motivated the
  watchdog. Not expected on Linux.
- **Name collisions:** `graphs/main.py` and `run.sh` share the same filter
  interface — don't assume one accepts flags the other doesn't.

## 6. If you are asked to "regenerate figures"

Use `graphs/main.py` with filters (`-m`, `-t`, `--phases`, `--formats`).
For a *quick* check, render to a scratch output dir and inspect with Python
(PIL/numpy) rather than re-rendering everything. The legacy Julia pipeline
cannot produce the current figure set — use the Python one.
