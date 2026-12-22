# Graph development guide

How we work on plots and the plotting code. The root `AGENTS.md` covers the
research, the layout and how runs are named.

## The code

| Path | Contents |
|---|---|
| `graphs/code/main.py` | The entry point. It takes the same filters as `run.sh` (area, `-m`, `-M`, `-t`, `-l`, `-n`); see its `--help`. |
| `graphs/code/<plot>.py` | One module per plot. Some also run on their own. |
| `graphs/code/plotstyle.py` | Shared style (model colors and the like). Change the style here, not in each plot. |
| `graphs/code/utils.py` | Paths, run lookup, naming. |
| `graphs/plots/<AREA>/<mass>m/<model>/<PMS\|ZAMS>/` | Output, laid out like `runs/` (git-ignored). |
| `graphs/_legacy_code/` | The old Julia pipeline, superseded. |

Python 3.12 via `uv`: set up with `uv sync`, run with `uv run <script>`. Plots
use the headless `Agg` backend.

**Speed.** Each figure is saved as PNG and PDF; `PLOT_FORMATS=png` skips the
PDFs while iterating. In the PDFs the heatmap and Kippenhahn colour maps are
stored as 300-dpi images (`rasterized=True`), because a vector cell per zone
per profile takes minutes to write; lines, axes and text stay vector. The
Kippenhahn region search is compiled with `numba` (without it the plots are
the same, only slower). `HEATMAP_DEBUG_JSON=1` dumps each heatmap matrix to
`./tmp.json`.

**Publication style.** The figures are meant to go into a two-column journal
paper as they are. `plotstyle.py` holds what they share:

- *Print size.* A figure is drawn at the size it is printed at:
  `plotstyle.COLUMN_WIDTH` (3.4 in, one column) or `plotstyle.FULL_WIDTH`
  (7.1 in, both columns). Text is 8 to 9 pt at that size, so include a figure
  in the paper at its natural size (`\columnwidth` or `\textwidth`); scaling
  it down makes the text too small to read. One-column figures: the profile
  comparisons, per-mass HR diagram, evolution plots, heatmaps, composition
  plots and the prescription figure. Full width: the cross-mass HR and
  radius-time figures, the Kippenhahn diagram and the logT-logRho diagram.
- *Font.* STIX (Times-like, ships with matplotlib), embedded in the PDFs as
  TrueType.
- *Schemes.* Each scheme has a colour (`MODEL_COLORS`) and a dash pattern
  (`MODEL_LINESTYLES`), so curves can be told apart without colour. A new
  scheme needs an entry in both.
- *Markers.* The open circle and filled square at the ends of a curve are
  named in the legend (surface/centre for profiles, start/end for tracks);
  convective stretches of a profile get a soft band behind the line.
- *Names.* Axis labels come from `utils.pretty_axises`. `L_div_Ledd_effective`
  is written as Gamma_eff, the opacity factor as f_kappa, and the reversed
  time axis as "Time left to the end of the run", as in the paper.
- *Fixed ranges.* The Eddington-ratio axes and the Gamma_eff heatmap use a
  fixed range (0 to 2, centred on 1 in the heatmap), so that a few extreme
  zones don't flatten the plot and two runs can be compared panel to panel.
  The data is not changed: curves run off the frame, the colour bar shows an
  arrow, and the comparison plots print the full span of the data.
- *POR strength.* The opacity factor has two heatmaps: the factor itself
  (`extra_opacity_factor`) and the reduction, one minus the factor, on a
  logarithmic scale fixed at 0.01 to 100 per cent (`opacity_reduction`), with
  zones that have no reduction in grey. The Kippenhahn diagram shades POR
  zones in three bands (below 1, 1 to 10, above 10 per cent).
- *Thresholds.* The Gamma_eff heatmap outlines where the ratio crosses 1 and,
  for a POR run, the run's own threshold. `utils.por_threshold` reads that
  from the run (inlist `x_ctrl(1)`, or the `threshold` parameter of the old
  hook). An outline shorter than 4 pt on the page (a crossing in one or two
  cells) is not drawn.
- *Density inversions in the heatmaps.* The maps place each zone by its
  density. In a density inversion the star reaches one density in several
  layers, and the map has room for one value there: it keeps the strongest
  (highest Gamma_eff, strongest reduction; `HEAT_MAP._on_grid`). Sorting the
  zones by density instead interleaves the layers and draws stripes.
- *Log time axis.* On "time left" heatmaps the border between two profiles'
  columns is half way between them on the log axis. The last profile (zero
  time left) is not on the axis.

**Run lookup.** The plot modules find a run with `utils.run_dir(mass, name)`
and know nothing about the folder layout. `main.py` sets the area, model and
phase of each group with `utils.run_group(...)`. Run on their own, the modules
default to POR, the `base` model, and PMS before ZAMS.

## Reading the data

- Logs are `LOGS/history.h5`, `LOGS/profile<N>.h5` and
  `LOGS/profile_final.h5`. Each holds the datasets `data` (rows × columns,
  float64), `column_names` and `column_is_int`.
- MESA's header items are **root attributes**, not columns. For example,
  `star_age` in a profile is an attribute.
- `LOGS/profiles.index` stays ASCII, as in stock MESA.
- `graphs/code/mesa_h5.py` is a drop-in for `mesa_reader`:
  `mr.MesaData("LOGS/history.data")` reads `history.h5`. Folders that still have
  ASCII logs are read with `mesa_reader`.
- Watch the column names. In profiles, `mass` is the *enclosed* mass M_r (0 at
  the center). In history, the star's mass is `star_mass`.
- The POR opacity factor is in a different column per scheme: `POR` logs it
  as MESA's `extra_opacity_factor`; `POR_instant` and `POR_relax` log it as
  `por_f`, and their `extra_opacity_factor` is 1 everywhere. Read it with
  `utils.opacity_factor(prof)`, which picks the right one.

## Testing on local data

Most of the grid's logs are on this machine, so develop and test plots locally.

- **Usually test on the fast PMS 10 M☉ runs** (`-m 10 -like PMS`). Their logs are small and
  quick to plot.
- **Sometimes the 10 M☉ runs don't show what the plot is about.** Then test on
  a run that does, such as `runs/POR/20m/suite/PMS/POR` or another run chosen
  by what its data contains.
- **Check the data first.** Some folders hold only one or two log files
  (failed or unfinished runs).
- **Look at the result.** Open the image and check it; a script that ran
  without errors can still draw the wrong thing.
- **Regenerate every plot only when asked,** since the full grid takes a long
  time.

## How a change goes

1. **Decide together.** Ofek and the AI agree on what the plot should show.
2. **Implement and test on local data,** as above.
3. **Review and commit.** Ofek reviews the change and commits it by hand; the
   AI doesn't commit. Show the plots that came out of the test.

On fornax, `run_pipeline.sh` plots new runs as part of the pipeline.

If a plot looks wrong, find out whether the cause is the plotting or the data
before changing anything.
