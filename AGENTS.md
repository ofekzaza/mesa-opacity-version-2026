# AGENTS.md — for AI agents working in this repository

This is a research codebase for a stellar-evolution paper (Eshet & Shaviv,
Racah Institute, HUJI): a porosity-motivated opacity-reduction prescription
for MESA, used to evolve massive stars (10–300 M☉).

**Read these before doing anything:**

1. [`_agent_information/README.md`](_agent_information/README.md) — index and ground rules
2. [`_agent_information/basic.md`](_agent_information/basic.md) — how the user works: environment, commands, conventions, pitfalls
3. [`_agent_information/research.md`](_agent_information/research.md) — the research point and the physics
4. [`_agent_information/references.md`](_agent_information/references.md) — the foundational articles

## Quick facts

- **Runs/data:** `runs/POR/<mass>m/<PMS|ZAMS>/<model>` — models: `POR`
  (ours), `normal`, `mlt++`, `SAR_2`, `SAR_5` (+ variants). Logs are HDF5
  (`LOGS/history.h5`, `profileN.h5`; headers are root attributes).
- **Run scripts:** `run_scripts/run.sh`, `watchdog.sh`, `rerun_from_photo.sh`,
  `clean.sh` — shared filter CLI (`-m`, `-t`, `-l`, `-n`); on PATH via
  `.bashrc`/`.zshrc`.
- **Graphs:** `uv run graphs/main.py` (same filters), output to
  `plotted_results/`. Legacy Julia pipeline at `graphs/_legacy_code/` —
  superseded, do not extend.
- **Paper drafts:** `articles/POR/apj_draft/` (main) and
  `articles/POR/apj_por_skeleton/` (skeleton).
- **Golden rule:** scientific correctness first; minimal, near-default
  configurations (KISS); never fake or alter data to make plots look better;
  verify on the fast 10 M☉ runs before touching slow/long ones (the 300 M☉
  run is very expensive and fragile).
