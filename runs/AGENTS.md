# MESA development guide

How we work on simulations: physics hooks, inlists, the run scripts in
`run_scripts/`, and runs on fornax. The root `AGENTS.md` covers the research,
the layout and how runs are named.

The run scripts were written before this workflow was settled and don't fully
follow it yet. This guide describes the intent. Where a script does something
different, point out the gap instead of quietly working around it.

## Tools

| Tool | Notes |
|---|---|
| MESA 26.4.1, SDK 26.3.2 | Locally installed in `~/Documents/mesa/mesa_26_04_1` and `~/Documents/mesa/mesasdk_26_3_2`. Every inlist control is documented in the MESA source, in `star/defaults/*.defaults`. |
| Run scripts | `.bashrc` / `.zshrc` in the repo root put `run_scripts/` on `PATH`. If a shell can't find `run.sh`, source one of them. |

## A run folder

Each run folder is a standard MESA work directory:

- `inlist_project` defines the run: the physics, which scheme is on, the winds,
  the stopping condition.
- `src/run_star_extras.f90` holds our extensions: the area's physics hooks
  (e.g. `other_opacity_factor` for POR) and extra history/profile columns.
- `src/hdf5_logs.f90` writes the logs as HDF5 instead of MESA's ASCII.
  `x_character_ctrl(1)` in `inlist_project` selects `'hdf5'` (the default),
  `'hdf5+ascii'` or `'ascii'`.
- `LOGS/` holds the output and `photos/` holds restart checkpoints.
- `./mk` builds, `./rn` runs from the start, `./re` resumes from the last
  photo, and `./clean` removes build files.

**Every folder has its own copy of `src/`.** There are no shared sources or
symlinks, so a change to the physics has to be copied to every folder that
should get it. The copies of `run_star_extras.f90` have also drifted: there are
several distinct versions across the grid. Before comparing runs, or copying
code from one folder to another, check which version each folder has.

## Machines

- **Local** (this machine): development and quick tests only. Full runs are
  never done here.
- **fornax**, the remote server (`ssh ofekeshet@fornax.phys.huji.ac.il`, or
  `ssh fornax`): full runs and the pipeline run there.

## How a change goes

1. **Decide together.** Ofek and the AI talk through what to change, often over
   a whole conversation, before any code is written.
2. **Implement and test locally.** The AI makes the change here and checks that
   the basics work: it builds, and, where useful, a short run on one fast model
   (e.g. 10 M☉) starts and behaves. Even short runs take dozens of minutes, so
   test more models only when the change needs it.
3. **Review and commit.** Ofek reviews the change and commits it by hand; the
   AI doesn't commit. Keep changes small and focused so they're easy to review,
   and show the evidence that a change works (a check, a plot, the output).
4. **Sync and run on fornax.** After the sync, the AI usually runs the pipeline
   on fornax over ssh (`run_pipeline.sh` with filters). Runs last days to
   months, so start them detached from the ssh session (e.g. `nohup`, `tmux`
   or `screen`). `run_pipeline.sh` packs the results into
   `run_report_<ts>.zip`, which keeps repo-relative paths and unzips in place
   on another machine.

## Commands

The run scripts share one filter interface: the area as a positional argument,
`-m` mass, `-t` model, `-l` path substring, and `-n` dry run. The scripts are
changing, so check what a script does and which flags it takes in its `--help`
rather than relying on a description:

    run.sh -n -m 10            # preview which folders match
    run_pipeline.sh -m 10      # run, summarize, plot and archive

Progress goes to `run_log.txt` (repo root) and to each folder's `watchdog.log`.

## Pitfalls

- **Runs are slow.** A grid takes days to weeks, and a single very massive star
  can take months (the 300 M☉ POR run took about two months). Use dry runs
  (`-n`) and filters.
- **Background jobs don't survive** reboots, server restarts, or a closed ssh
  session unless they were detached. Don't assume a long job is still alive;
  check the logs.
- **Very massive stars slow down sharply** once radiation pressure dominates.
  For example, the 300 M☉ POR run crawls from about 1 Myr, when gas pressure
  drops below about 1% of the total. This is known and documented.
