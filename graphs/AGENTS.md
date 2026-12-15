# Graph development guide

How we work on plots and the plotting code. The root `AGENTS.md` covers the
research, the layout and how runs are named.

## The code

| Path | Contents |
|---|---|
| `graphs/code/main.py` | The entry point. It takes the same filters as `run.sh` (area, `-m`, `-t`, `-l`, `-n`); see its `--help`. |
| `graphs/code/<plot>.py` | One module per plot. Some also run on their own. |
| `graphs/code/plotstyle.py` | Shared style (model colors and the like). Change the style here, not in each plot. |
| `graphs/code/utils.py` | Paths, run lookup, naming. |
| `graphs/plots/<AREA>/<mass>m/<PMS\|ZAMS>/` | Output, laid out like `runs/` (git-ignored). |
| `graphs/_legacy_code/` | The old Julia pipeline, superseded. |

Python 3.12 via `uv`: set up with `uv sync`, run with `uv run <script>`. Plots
use the headless `Agg` backend.

**Known limitation:** `utils.py` still fixes the area to POR
(`RESEARCH = "POR"`) for run lookup and output folders. A new area such as SEW
will need that generalized.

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

## Testing on local data

Most of the grid's logs are on this machine, so develop and test plots locally.

- **Usually test on the fast 10 M☉ runs** (`-m 10`). Their logs are small and
  quick to plot.
- **Sometimes the 10 M☉ runs don't show what the plot is about.** Then test on
  a run that does, such as `runs/POR/20m/PMS/POR_suite` or another run chosen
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
