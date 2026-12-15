#!/bin/bash
#
# run_pipeline.sh — run the grid, summarize, plot, and archive.
#
# Accepts the same filters as run.sh and executes the full workflow:
#   1. run.sh  — run every selected run folder (./mk + watchdog)
#   2. summary  — write run_summary_<ts>.md (success/failure/timing)
#   3. main.py  — generate graphs for the runs that succeeded
#   4. archive  — zip the summary, run logs, the successful runs' LOGS/,
#                  and the plots newly produced in this invocation.
#
# The archive preserves each file's path relative to the git root
# (e.g. runs/POR/30m/cold/PMS/POR/LOGS/...), so unzipping it on another
# machine/server lays everything out in the same tree.
#
# --resume: continue a previous (possibly interrupted) pipeline from where
# it stopped.  Completed runs are skipped; the remaining ones are resumed
# from their last photo via rerun_from_photo.sh (./mk + ./re).  State is
# kept in tmp/pipeline_state.json.

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RUN_SH="${PIPELINE_RUN_SH:-$ROOT/run_scripts/run.sh}"
RERUN_SH="${PIPELINE_RERUN_OVERRIDE:-$ROOT/run_scripts/rerun_from_photo.sh}"
MAIN_PY="$ROOT/graphs/code/main.py"
PY="$ROOT/.venv/bin/python"
SCRATCH="$ROOT/tmp"
STATE="$SCRATCH/pipeline_state.json"
mkdir -p "$SCRATCH"

FWD_ARGS=()
INCLUDE_LOGS=1
WRAP_DRY=0
RESUME=0

usage() {
    cat <<EOF
run_pipeline.sh — run the grid, summarize, plot, and archive.

Usage:
  ./run_pipeline.sh [options] [RESEARCH ...]
  ./run_pipeline.sh --resume [--no-logs]

Arguments:
  RESEARCH              Run only runs under these top-level research folders in
                       runs/ (e.g. "POR").  Default: all research areas.

Options:
  -m, --mass SPEC      Mass filter: comma-separated values or ranges, e.g.
                       "60", "10-100", "10-100,1.1".
  -M, --model LIST     Comma-separated models (the level between mass and
                       PMS/ZAMS), e.g. "base", "cold,memtest".
  -t, --type LIST      Comma-separated run-folder names (the scheme), e.g.
                       "POR,SAR_2".
  -l, --like STR       Substring filter on the folder path (repeatable,
                       comma-separated; any match passes).
  --resume             Continue the last pipeline from where it stopped:
                       skip runs that already completed, resume the rest from
                       their last photo (./re).  Filters are taken from the
                       saved state; other filter args are ignored.
  --no-logs            Do NOT include the runs' LOGS/ simulation data in the
                       archive (only run logs + plots + summary).
  -n, --dry-run        Preview the selected folders and steps, run nothing.
  -h, --help           Show this help.

Outputs (in the repo root):
  run_summary_<ts>.md   run report
  run_report_<ts>.zip   archive: summary + run_log.txt + per-run logs +
                        successful runs' LOGS/ + newly created plots
                        (paths kept relative to the git root)
EOF
}

while [ $# -gt 0 ]; do
    case "$1" in
        -m|--mass)
            [ $# -ge 2 ] || { echo "run_pipeline.sh: $1 needs a value" >&2; exit 2; }
            FWD_ARGS+=("-m" "$2")
            shift 2
            ;;
        -M|--model)
            [ $# -ge 2 ] || { echo "run_pipeline.sh: $1 needs a value" >&2; exit 2; }
            FWD_ARGS+=("-M" "$2")
            shift 2
            ;;
        -t|--type)
            [ $# -ge 2 ] || { echo "run_pipeline.sh: $1 needs a value" >&2; exit 2; }
            FWD_ARGS+=("-t" "$2")
            shift 2
            ;;
        -l|--like)
            [ $# -ge 2 ] || { echo "run_pipeline.sh: $1 needs a value" >&2; exit 2; }
            FWD_ARGS+=("-l" "$2")
            shift 2
            ;;
        --resume)
            RESUME=1
            shift
            ;;
        --no-logs)
            INCLUDE_LOGS=0
            shift
            ;;
        -n|--dry-run)
            WRAP_DRY=1
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        -*)
            echo "run_pipeline.sh: unknown option: $1" >&2
            usage >&2
            exit 1
            ;;
        *)
            FWD_ARGS+=("$1")
            shift
            ;;
    esac
done

# ---------------------------------------------------------------------------
# State (campaign identity + resume bookkeeping)
# ---------------------------------------------------------------------------
save_state() {
    "$PY" - "$STATE" "$TS" "$FILTERS_DESC" "$START_LOG_LINES" "$REPORT" "$ZIP" <<'PYEOF'
import json, shlex, sys
path, ts, filt, off, report, zip_path = sys.argv[1:7]
json.dump({"campaign": ts, "filters": shlex.split(filt), "log_offset": int(off),
           "report": report, "zip": zip_path},
          open(path, "w"), indent=2)
PYEOF
}

load_state() {
    [ -f "$STATE" ] || { echo "run_pipeline.sh: no saved state to resume (run without --resume first)." >&2; exit 1; }
    eval "$("$PY" - "$STATE" <<'PYEOF'
import json, shlex, sys
d = json.load(open(sys.argv[1]))
for k in ("campaign", "filters", "log_offset", "report", "zip"):
    v = d[k]
    if isinstance(v, list):
        v = " ".join(shlex.quote(x) for x in v)
    print(f"STATE_{k.upper()}={shlex.quote(str(v))}")
PYEOF
)"
    TS="$STATE_CAMPAIGN"
    REPORT="$STATE_REPORT"
    ZIP="$STATE_ZIP"
    START_LOG_LINES="$STATE_LOG_OFFSET"
    FWD_ARGS=()
    # shellcheck disable=SC2206
    FWD_ARGS=($STATE_FILTERS)
}

if [ "$RESUME" -eq 1 ]; then
    load_state
    if [ ${#FWD_ARGS[@]} -gt 0 ] && [ "$WRAP_DRY" -eq 0 ]; then
        echo "run_pipeline.sh: resuming with the saved filters: ${FWD_ARGS[*]}"
    fi
else
    TS=$(date +%Y%m%d_%H%M%S)
    REPORT="$ROOT/run_summary_$TS.md"
    ZIP="$ROOT/run_report_$TS.zip"
    FILTERS_DESC="${FWD_ARGS[*]:-all}"
    START_LOG_LINES=0
    if [ -f "$ROOT/run_log.txt" ]; then
        START_LOG_LINES=$(wc -l < "$ROOT/run_log.txt")
    fi
    # The state is saved below, after the dry-run exit, so a preview never
    # overwrites the state an interrupted campaign needs for --resume.
fi

START_DATE=$(date "+%Y-%m-%d %H:%M:%S")

if [ "$WRAP_DRY" -eq 1 ]; then
    if [ "$RESUME" -eq 1 ]; then
        echo "run_pipeline.sh: dry run (resume) — state campaign $TS, filters: ${FWD_ARGS[*]}"
    fi
    echo "run_pipeline.sh: dry run — selected folders:"
    if [ "$RESUME" -eq 1 ]; then
        "$RERUN_SH" -n "${FWD_ARGS[@]}"
    else
        "$RUN_SH" -n "${FWD_ARGS[@]}"
    fi
    echo
    echo "Steps that would run:"
    if [ "$RESUME" -eq 1 ]; then
        echo "  1. rerun_from_photo.sh ${FWD_ARGS[*]} (resume from photos, skip completed)"
    else
        echo "  1. run.sh ${FWD_ARGS[*]}"
    fi
    echo "  2. write run_summary_<ts>.md"
    echo "  3. graphs/code/main.py --paths <succeeded runs>"
    if [ "$INCLUDE_LOGS" -eq 1 ]; then
        echo "  4. zip (incl. full LOGS/) -> run_report_<ts>.zip"
    else
        echo "  4. zip (run logs only, no LOGS/) -> run_report_<ts>.zip"
    fi
    exit 0
fi

# A new campaign: record it so --resume can continue it.
[ "$RESUME" -eq 1 ] || save_state

# ---------------------------------------------------------------------------
# Step 1: run (fresh: run.sh / resume: skip completed + rerun from photos)
# ---------------------------------------------------------------------------
if [ "$RESUME" -eq 1 ]; then
    # Which runs already completed successfully since the campaign started?
    "$PY" - "$ROOT/run_log.txt" "$START_LOG_LINES" "$SCRATCH/completed.txt" <<'PYEOF'
import os, re, sys
log, offset, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
FOLDER_RE = re.compile(
    r"^Folder: (.+), Command: ([^,]+), Start: ([^,]*), End: ([^,]*), "
    r"TotalTime: ([^,]*), ExitCode: ([0-9]+)(?:, TermCode: (.*))?$"
)
rows, cur = [], None
with open(log, encoding="utf-8", errors="replace") as f:
    for i, line in enumerate(f, 1):
        if i <= offset:
            continue
        m = FOLDER_RE.match(line.rstrip("\n"))
        if m and m.group(2).strip() == "./mk":
            rows.append((m.group(1), int(m.group(6))))
        elif m:
            rows.append((m.group(1), int(m.group(6))))
by = {}
for d, ec in rows:
    by.setdefault(d, []).append(ec)
done = [d for d, ecs in by.items() if ecs and ecs[-1] == 0 and len(ecs) >= 2 and ecs[-2] == 0]
with open(out, "w") as f:
    f.write("\n".join(sorted(done)) + ("\n" if done else ""))
print(f"      completed before resume: {len(done)}")
PYEOF
    SKIPFILE="$SCRATCH/skip_$TS.txt"
    cp "$SCRATCH/completed.txt" "$SKIPFILE"

    PLAN=$("$RERUN_SH" -n --skip "$SKIPFILE" "${FWD_ARGS[@]}")
    PLAN_RC=$?
    if [ "$PLAN_RC" -ne 0 ] || [ -z "$PLAN" ]; then
        echo "run_pipeline.sh: could not compute remaining runs (rerun exited $PLAN_RC)." >&2
        exit 1
    fi
    REMAIN=$(printf '%s\n' "$PLAN" | tail -1 | grep -oE '^[0-9]+' || echo 0)

    if [ "$REMAIN" -eq 0 ]; then
        echo "[1/4] Resume: all runs already complete — skipping rerun"
        RUN_SH_EXIT=0
    else
        echo "[1/4] Resume: $REMAIN runs remaining — rerun_from_photo.sh ${FWD_ARGS[*]}"
        "$RERUN_SH" --skip "$SKIPFILE" "${FWD_ARGS[@]}"
        RUN_SH_EXIT=$?
        echo "      rerun_from_photo.sh finished (exit $RUN_SH_EXIT)"
    fi
else
    echo "[1/4] Running: $RUN_SH ${FWD_ARGS[*]}"
    "$RUN_SH" "${FWD_ARGS[@]}"
    RUN_SH_EXIT=$?
    echo "      run.sh finished (exit $RUN_SH_EXIT)"
fi

# ---------------------------------------------------------------------------
# Step 2: summarize (always attempted — shows where things stand)
# ---------------------------------------------------------------------------
echo "[2/4] Writing summary -> $(basename "$REPORT")"
FILTERS_DESC="${FWD_ARGS[*]:-all}"
LOG_PATH="$ROOT/run_log.txt" LOG_OFFSET="$START_LOG_LINES" \
REPORT="$REPORT" SCRATCH="$SCRATCH" FILTERS_DESC="$FILTERS_DESC" \
"$PY" - <<'PYEOF'
import os
import re

log = os.environ["LOG_PATH"]
offset = int(os.environ["LOG_OFFSET"])
report = os.environ["REPORT"]
scratch = os.environ["SCRATCH"]
filters = os.environ.get("FILTERS_DESC", "")

FOLDER_RE = re.compile(
    r"^Folder: (.+), Command: ([^,]+), Start: ([^,]*), End: ([^,]*), "
    r"TotalTime: ([^,]*), ExitCode: ([0-9]+)(?:, TermCode: (.*))?$"
)
SKIP_RE = re.compile(r"^Folder: (.+), Command: ([^,]+), Start: [^,]*, End: [^,]*, Status: (.*)$")

rows = []
cur = None
try:
    f = open(log, encoding="utf-8", errors="replace")
except OSError:
    f = None
if f is not None:
    with f:
        for i, line in enumerate(f, 1):
            if i <= offset:
                continue
            s = line.rstrip("\n")
            m = FOLDER_RE.match(s)
            if m:
                d, cmd, st, et, tt, ec, term = m.groups()
                rows.append({
                    "dir": d, "cmd": cmd, "start": st, "end": et,
                    "total": tt, "exit": int(ec),
                    "term": (term or "").strip(), "warn": False, "status": "",
                })
                cur = rows[-1]
                continue
            m = SKIP_RE.match(s)
            if m:
                rows.append({
                    "dir": m.group(1), "cmd": m.group(2),
                    "start": "-", "end": "-", "total": "-", "exit": "SKIP",
                    "term": "", "warn": False, "status": m.group(3),
                })
                cur = rows[-1]
                continue
            if s.strip() == "===WARNING===" and cur is not None:
                cur["warn"] = True

by_dir: dict[str, dict] = {}
for r in rows:
    d = by_dir.setdefault(r["dir"], {"mk": None, "wd": None, "term": "", "warn": False})
    if r["cmd"].strip() == "./mk":
        d["mk"] = r
    else:
        d["wd"] = r
    if r["term"]:
        d["term"] = r["term"]
    if r["warn"]:
        d["warn"] = True

def status(d):
    mk = d["mk"]; wd = d["wd"]
    if mk is None:
        return "unknown"
    if mk["exit"] != 0:
        return "failed (mk)"
    if wd is None or wd["exit"] != 0:
        return "failed (watchdog)"
    return "succeeded"

succeeded, failed = [], []
for d, info in by_dir.items():
    (succeeded if status(info) == "succeeded" else failed).append(d)

with open(report, "w", encoding="utf-8") as f:
    f.write("# Run summary\n\n")
    f.write(f"- Generated: {__import__('datetime').datetime.now():%Y-%m-%d %H:%M:%S}\n")
    f.write(f"- Filters: `{filters}`\n")
    f.write(f"- Attempted runs: {len(by_dir)}\n")
    f.write(f"- Succeeded: {len(succeeded)}\n")
    f.write(f"- Failed: {len(failed)}\n\n")
    f.write("## Results\n\n")
    f.write("| Folder | mk exit | mk time | watchdog exit | total time | termination | status |\n")
    f.write("|---|---|---|---|---|---|---|\n")
    for d in sorted(by_dir):
        info = by_dir[d]
        mk, wd = info["mk"], info["wd"]
        mk_exit = mk["exit"] if mk else "-"
        mk_time = mk["total"] if mk else "-"
        wd_exit = wd["exit"] if wd else "-"
        wd_time = wd["total"] if wd else "-"
        term = info["term"] or "-"
        st = status(info) + (" ⚠" if info["warn"] else "")
        f.write(f"| `{d}` | {mk_exit} | {mk_time} | {wd_exit} | {wd_time} | {term} | {st} |\n")
    if failed:
        f.write("\n## Failed\n\n")
        for d in sorted(failed):
            info = by_dir[d]
            f.write(f"- `{d}` — {status(info)}\n")
            if info["mk"] is not None and info["mk"]["exit"] != 0:
                f.write(f"  - mk failed (exit {info['mk']['exit']}), see `{d}/mk.out`\n")
            elif info["wd"] is None:
                f.write("  - watchdog was never run\n")
            else:
                f.write(f"  - watchdog exit {info['wd']['exit']}"
                        f"{', termination: ' + info['term'] if info['term'] else ''}\n")
    warned = [d for d, info in by_dir.items() if info["warn"]]
    if warned:
        f.write("\n## Warnings (suspiciously short runs)\n\n")
        for d in sorted(warned):
            f.write(f"- `{d}`\n")

with open(os.path.join(scratch, "succeeded.txt"), "w") as f:
    f.write("\n".join(sorted(succeeded)) + ("\n" if succeeded else ""))
with open(os.path.join(scratch, "failed.txt"), "w") as f:
    f.write("\n".join(sorted(failed)) + ("\n" if failed else ""))

print(f"      attempted={len(by_dir)} succeeded={len(succeeded)} failed={len(failed)}")
PYEOF
SUM_EXIT=$?

# If the run phase failed (e.g. disk full, crash), stop here — the state is
# saved, so a later --resume continues from the last completed run.
if [ "$RUN_SH_EXIT" -ne 0 ]; then
    echo
    echo "[!] The run step stopped with exit $RUN_SH_EXIT (e.g. disk full or crash)."
    echo "    Skipping plots and archive. Free space / fix the cause, then:"
    echo "    ./run_scripts/run_pipeline.sh --resume"
    exit "$RUN_SH_EXIT"
fi

# ---------------------------------------------------------------------------
# Step 3: graphs for the succeeded runs
# ---------------------------------------------------------------------------
SUCC=()
if [ -s "$SCRATCH/succeeded.txt" ]; then
    # (a read loop, not mapfile: fornax has only macOS's bash 3.2)
    while IFS= read -r _dir; do
        SUCC+=("$_dir")
    done < "$SCRATCH/succeeded.txt"
fi

if [ ${#SUCC[@]} -eq 0 ]; then
    echo "[3/4] No succeeded runs — skipping graphs"
else
    echo "[3/4] Generating graphs for ${#SUCC[@]} succeeded runs"
    "$PY" "$MAIN_PY" --paths "${SUCC[@]}"
    MAIN_EXIT=$?
    echo "      main.py finished (exit ${MAIN_EXIT:-?})"
fi

# ---------------------------------------------------------------------------
# Step 4: archive
# ---------------------------------------------------------------------------
echo "[4/4] Building archive -> $(basename "$ZIP")"

MANIFEST="$SCRATCH/manifest_$TS.txt"
: > "$MANIFEST"

# summary + master run log
[ -f "$REPORT" ] && echo "${REPORT#$ROOT/}" >> "$MANIFEST"
[ -f "$ROOT/run_log.txt" ] && echo "run_log.txt" >> "$MANIFEST"

# per-run artifacts (attempted runs) + full LOGS on demand
cat "$SCRATCH/succeeded.txt" "$SCRATCH/failed.txt" 2>/dev/null | sort -u | while read -r d; do
    [ -n "$d" ] || continue
    rel="${d#$ROOT/}"
    for extra in watchdog.log mk.out re.out; do
        [ -f "$d/$extra" ] && echo "$rel/$extra" >> "$MANIFEST"
    done
    if [ "$INCLUDE_LOGS" -eq 1 ] && [ -d "$d/LOGS" ]; then
        find "$d/LOGS" -type f | sed "s|^$ROOT/||" >> "$MANIFEST"
    fi
done

# newly created plots (created after this invocation started)
if [ -d "$ROOT/graphs/plots" ]; then
    find "$ROOT/graphs/plots" -type f -newermt "$START_DATE" | sed "s|^$ROOT/||" >> "$MANIFEST"
fi

# archive readme
ARCHIVE_README="$SCRATCH/README_archive_$TS.txt"
{
    echo "This archive is laid out relative to the git root of the project."
    echo "Unzip it wherever you like; paths (runs/..., graphs/plots/...) will"
    echo "match the source tree. The summary is run_summary_<ts>.md."
    echo "Per-run logs: <run>/watchdog.log, mk.out, re.out (if present)."
    echo "Plots: graphs/plots/... (created by the run that produced this archive)."
} > "$ARCHIVE_README"
echo "README_archive.txt" >> "$MANIFEST"

# dedupe manifest
sort -u "$MANIFEST" -o "$MANIFEST"

if [ ! -s "$MANIFEST" ]; then
    echo "      nothing to archive."
    exit 0
fi

# free-space guard before writing the archive
NEEDED_KB=0
while IFS= read -r rel; do
    [ -f "$ROOT/$rel" ] || continue
    sz=$(stat -c%s "$ROOT/$rel" 2>/dev/null || echo 0)
    NEEDED_KB=$((NEEDED_KB + sz / 1024))
done < "$MANIFEST"
FREE_KB=$(df -kP "$ROOT" | awk 'NR==2 {print $4}')
if [ "$NEEDED_KB" -gt "$FREE_KB" ]; then
    echo "      ERROR: archive needs ~${NEEDED_KB} KB but only ${FREE_KB} KB free on"
    echo "      $(df -kP "$ROOT" | awk 'NR==2 {print $6}'). Archive skipped."
    exit 1
fi

"$PY" - "$ZIP" "$ROOT" "$MANIFEST" "$ARCHIVE_README" <<'PYEOF'
import os
import sys
import zipfile

zip_path, root, manifest, readme = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
root = os.path.abspath(root)
added = set()
with open(manifest, encoding="utf-8") as f:
    rels = [ln.strip() for ln in f if ln.strip()]

with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as z:
    z.write(readme, "README_archive.txt")
    for rel in rels:
        src = os.path.join(root, rel)
        if not os.path.isfile(src):
            continue
        if rel in added:
            continue
        added.add(rel)
        z.write(src, rel)

print(f"      {len(added)} files, {os.path.getsize(zip_path)/1e6:.1f} MB -> {zip_path}")
PYEOF
ZIP_EXIT=$?

if [ -s "$SCRATCH/succeeded.txt" ]; then
    rm -f "$SCRATCH/succeeded.txt" "$SCRATCH/failed.txt"
fi
rm -f "$MANIFEST" "$ARCHIVE_README"

echo
echo "Pipeline complete."
echo "  summary: $REPORT"
echo "  archive: $ZIP"
