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

From the repository root, `uv run graphs <args>` runs `main.py` with those
arguments (`graphs/__main__.py` hands them on), and so does `./plot.sh <args>`,
which also works from any other folder.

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
- *HD limit.* Every HR diagram shows the Humphreys-Davidson limit as a grey
  dashed line behind the tracks (`hr_mass_comparison.draw_hd_limit`). The
  tracks set the frame and the line never changes it, so a diagram whose
  frame does not reach the limit (10 to 30 Msun) has no line and no legend
  entry.
- *Fixed ranges.* The Eddington-ratio axes and the Gamma_eff heatmap use a
  fixed range (0 to 2, centred on 1 in the heatmap), so that a few extreme
  zones don't flatten the plot and two runs can be compared panel to panel.
  The data is not changed: curves run off the frame, the colour bar shows an
  arrow, and the comparison plots print the full span of the data.
- *POR strength.* The opacity factor has two heatmaps, and both draw the
  zones POR leaves alone (factor 1) in a very pale cool tint and share one
  warm colour scale (darker is a stronger reduction), so every coloured cell is
  a zone where the opacity is lowered. `extra_opacity_factor` shows the
  factor on a linear scale that ends at 100 per cent and starts at a round
  value below the run's lowest factor (90 when it never goes under 90).
  `opacity_reduction` shows one minus the factor on a logarithmic scale fixed
  at 0.01 to 100 per cent, which separates the weak reductions that all look
  alike on the linear scale. The Kippenhahn diagram shades POR zones in
  three bands (below 1, 1 to 10, above 10 per cent).
- *Heatmap layout.* Maps against density have the surface at the top and
  the centre at the bottom (the density axis is turned). Heatmaps and
  Kippenhahn diagrams go in one folder per model, like the composition
  plots: `heatmap/<model>/<quantity>_vs_density_and_<age|time_left>.png`,
  `kippenhahn/<model>/kippenhahn_vs_mass_xstar_age.png`.
- *Thresholds.* For a POR run, the Gamma_eff heatmap outlines where the ratio
  crosses the run's own threshold. `utils.por_threshold` reads that
  from the run (inlist `x_ctrl(1)`, or the `threshold` parameter of the old
  hook). An outline shorter than 4 pt on the page (a crossing in one or two
  cells) is not drawn.
- *Density inversions in the heatmaps.* The maps place each zone by its
  density. In a density inversion the star reaches one density in several
  layers, and the map has room for one value there: it keeps the strongest
  (highest Gamma_eff, strongest reduction; `HEAT_MAP._on_grid`). Sorting the
  zones by density instead interleaves the layers and draws stripes.
- *POR regions too small to see.* On the two POR maps, a region of reduced
  zones narrower or shorter than 0.7 pt on the page (a few zones in one
  profile, or late profiles that the linear age axis squeezes into less than
  a pixel) is drawn again at its own place and in its own colours, stretched
  to that same 0.7 pt (never larger than a region left as it is) in the direction in which it is too thin
  (`HEAT_MAP._thicken_small_regions`). Such features are therefore not to
  scale; say so in a caption.
- *Heatmap time axes.* Every heatmap is drawn twice: against the star's age
  on a linear axis (`..._and_age.png`), which shows the long phases
  in proportion, and against the time left to the end of the run on a log
  axis (`..._and_time_left.png`), which opens up the short late phases. On the
  log axis the border between two profiles' columns is half way between them
  on that axis, and the last profile (zero time left) is not on the axis.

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
