# MESA plotting and profile conversion

Unzip `MESA-plotting-tools.zip` and run the commands below from the extracted
`MESA-plotting-tools/` directory. Keep the folder structure: the Julia scripts
load their helpers and reference grids by relative paths.

## Julia plots

The scripts were checked with Julia 1.12.7. Install the project dependencies:

```sh
julia --project=. --startup-file=no -e 'using Pkg; Pkg.instantiate()'
```

Put the converted runs beneath `archive_hdf5/`, or symlink that directory to
your existing converted archive. The 100- and 300-M☉ drivers expect:

```text
archive_hdf5/100m-ours_reduction/LOGS/
archive_hdf5/300m-ours_reduction/LOGS/
```

Each `LOGS` directory needs `history.data`, `profiles.index`, and binary
`profileN.data` files. If your run names differ, adjust `M100_ROOT` in
`plot_m100_hdf5.jl` or `ROOT` in `plot_m300_hdf5.jl`. The drivers' filenames
and caption text describe the original mass and tracks; revise them if you
use another run.

```sh
julia --project=. --startup-file=no plot_m100_hdf5.jl
julia --project=. --startup-file=no plot_m300_hdf5.jl

# For just the log-density–log-temperature panels:
julia --project=. --startup-file=no plot_m100_hdf5.jl --rho-only
```

An optional positive integer argument is the profile stride. Use `1` for all
eligible profiles or a larger number for a quick preview. Figures go under
`julia_plots/`. The bundled `microphysics/cache/` grids supply the reference
physics overlays without a local MESA build.

### Where to change the figures

- `microphysics/kippenhahn_v2.jl`: mass-coordinate Kippenhahn panels, reaction
  colors, mixing patterns, and legends. The 100-M☉ driver uses this renderer.
  The 300-M☉ driver uses its own `plot_kippenhahn` function in
  `plot_m300_hdf5.jl`.
- `microphysics/rhot_plot.jl`: density–temperature panels, reference overlays,
  and profile styling. `microphysics/kippenhahn_logT.jl` handles the separate
  temperature–time view.
- `microphysics/density_inversion_variant/plot_inflation_surface_strip.jl`:
  Kippenhahn variant with an enlarged surface strip and inflation diagnostic.
  Run it with a mass argument, e.g.
  `julia --project=. microphysics/density_inversion_variant/plot_inflation_surface_strip.jl 100`.
- `microphysics/paper_interior_figures.jl`: the paper's paired 100-M☉
  Kippenhahn figure (`--f8`) and central density–temperature evolution (`--f9`).
  Run with the same `julia --project=.` prefix. For exact reproduction, `--f8`
  also needs `archive_hdf5/100m-supereduction_a=2_reduction/LOGS/`.
  Both options use the project run registry at `runs_summary.xlsx` and
  `source_audit_20261118/workbook_values.json`. `--f9` also needs the 10-, 30-,
  and 80-M☉ porosity histories and the original full 100-M☉ endpoint converted
  to `microphysics/build/paper_v2/full_profiles/100m-ours_reduction/profile1392.data.h5`.
  These run inputs are separate from this scripts package.

Keep panel titles and explanatory prose in the captions. Adapt the colors,
layout, and axis labels in the plotting code before altering any numerical
threshold. Rerunning writes new caption text beside the figures.

## Reduce MESA logs and convert profiles to HDF5

Use Python 3.10 or later:

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Point `--src` to the **parent of the run directories**, each containing a
`LOGS/` directory. For example, if your input is
`/path/to/mesa_runs/100m-ours_reduction/LOGS/`:

```sh
python trim_mesa_archive.py --src /path/to/mesa_runs \
  --dst archive_hdf5 --format hdf5 --only '100m-*' --dry-run

python trim_mesa_archive.py --src /path/to/mesa_runs \
  --dst archive_hdf5 --format hdf5 --only '100m-*' --jobs 4
```

Omit `--only` to process all runs. `--format ascii` just reduces the profile
columns; `--format hdf5` does both steps, using lossless gzip compression
unless you explicitly select a lossy scale offset. Use the default 59-column
selection for the supplied plots, and check the manifest for columns absent
from the input. `history.data` stays in text format; the converter writes one
binary file per trimmed profile and leaves selected full snapshots as text.
It preserves the original run directories. See `python trim_mesa_archive.py
--help` for options or run `python -m unittest -v test_conversion` for a
synthetic smoke test.

The optional `mesa_h5.py` reader supports both formats when installed alongside
`mesa-reader` (`python -m pip install mesa-reader`). No simulation archive is
included in this attachment.
