#!/bin/bash
#
# run.sh — run the MESA grid.
#
# Discovers every run folder under runs/<research>/<mass>m/<model>/<PMS|ZAMS>/ and
# runs it: clears photos, runs ./mk, then the watchdog.  Arguments filter
# which folders are executed; the mechanics are identical for every folder,
# so new runs are picked up automatically without editing this script.

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
LOG_FILE="$ROOT/run_log.txt"
RUNS_ROOT="$ROOT/runs"

MASS_FILTER=""
RESEARCH_NAMES=()
TYPE_NAMES=()
MODEL_NAMES=()
LIKE_PATTERNS=()
SKIP_FILES=()
DRY_RUN=0

usage() {
    cat <<EOF
run.sh — run the MESA grid.

Usage:
  ./run.sh [options] [RESEARCH ...]

Arguments:
  RESEARCH              Run only runs under these top-level research folders in
                       runs/ (e.g. "POR").  Default: all research areas.

Options:
  -m, --mass SPEC      Mass filter: comma-separated values or ranges, e.g.
                       "60", "10-100", "10,20,30", "10-100,1.1".
  -M, --model LIST     Comma-separated models (the level between mass and
                       PMS/ZAMS), e.g. "base", "cold,memtest".
  -t, --type LIST      Comma-separated run-folder names (the scheme), e.g.
                       "POR,SAR_2".
  -l, --like STR       Substring filter: keep only folders whose path contains
                       STR (e.g. "cold", "memtest").  Repeatable, comma-
                       separated lists allowed; any match passes.
  --skip FILE          Skip the run folders listed in FILE (one absolute path
                       per line).  Repeatable.
  -n, --dry-run        Only print the folders that would run; don't run them.
  -h, --help           Show this help.

Examples:
  ./run.sh                          # every folder in every research area
  ./run.sh POR                      # everything under the POR research area
  ./run.sh -t POR,SAR_2             # only the POR and SAR_2 schemes
  ./run.sh -m 60                    # only 60 M_sun runs
  ./run.sh -m 10-100                # masses 10..100 M_sun
  ./run.sh -m 10-100 --type POR     # combined filters
  ./run.sh --like cold              # only folders with "cold" in the path
  ./run.sh --like cold,memtest      # "cold" OR "memtest" in the path
  ./run.sh -M cold                  # only the "cold" model
  ./run.sh -M base -m 30-100        # the base model, 30..100 M_sun
EOF
}

# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------
while [ $# -gt 0 ]; do
    case "$1" in
        -m|--mass)
            if [ $# -lt 2 ] || [[ "${2:-}" == -* ]]; then
                echo "run.sh: option $1 requires a value (e.g. -m 10-100)" >&2
                exit 2
            fi
            MASS_FILTER="$2"
            shift 2
            ;;
        -M|--model)
            if [ $# -lt 2 ] || [[ "${2:-}" == -* ]]; then
                echo "run.sh: option $1 requires a value (e.g. -M cold,memtest)" >&2
                exit 2
            fi
            IFS=',' read -ra _models <<< "$2"
            MODEL_NAMES+=("${_models[@]}")
            shift 2
            ;;
        -t|--type)
            if [ $# -lt 2 ] || [[ "${2:-}" == -* ]]; then
                echo "run.sh: option $1 requires a value (e.g. -t POR,SAR_2)" >&2
                exit 2
            fi
            IFS=',' read -ra _types <<< "$2"
            TYPE_NAMES+=("${_types[@]}")
            shift 2
            ;;
        -l|--like)
            if [ $# -lt 2 ] || [[ "${2:-}" == -* ]]; then
                echo "run.sh: option $1 requires a value (e.g. -l cold)" >&2
                exit 2
            fi
            IFS=',' read -ra _patterns <<< "$2"
            LIKE_PATTERNS+=("${_patterns[@]}")
            shift 2
            ;;
        --skip)
            if [ $# -lt 2 ] || [ ! -f "$2" ]; then
                echo "run.sh: option --skip requires an existing file" >&2
                exit 2
            fi
            SKIP_FILES+=("$2")
            shift 2
            ;;
        -n|--dry-run)
            DRY_RUN=1
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        -*)
            echo "run.sh: unknown option: $1" >&2
            usage >&2
            exit 1
            ;;
        *)
            RESEARCH_NAMES+=("$1")
            shift
            ;;
    esac
done

# ---------------------------------------------------------------------------
# Filters
# ---------------------------------------------------------------------------

# mass_of_dir <run-dir> -> "10" | "1.1" | ...
mass_of_dir() {
    local d="$1" mass_dir
    mass_dir=$(basename "$(dirname "$(dirname "$(dirname "$d")")")")
    printf '%s' "${mass_dir%m}"
}

# mass_in_filter <mass> <spec>: true if the mass matches the comma-separated
# value/range spec (empty spec matches everything).
mass_in_filter() {
    local mass="$1" spec="$2" tok lo hi
    [ -z "$spec" ] && return 0
    local IFS=','
    for tok in $spec; do
        if [[ "$tok" == *-* ]]; then
            lo="${tok%-*}"; hi="${tok#*-}"
            if awk -v m="$mass" -v a="$lo" -v b="$hi" \
                'BEGIN{exit !(m>=a && m<=b)}'; then
                return 0
            fi
        else
            if awk -v m="$mass" -v t="$tok" \
                'BEGIN{exit !(m==t)}'; then
                return 0
            fi
        fi
    done
    return 1
}

# type_selected <folder-name>: true if the folder passed the type filter
# (no filter set -> everything).
type_selected() {
    local fldr="$1" t
    [ ${#TYPE_NAMES[@]} -eq 0 ] && return 0
    for t in "${TYPE_NAMES[@]}"; do
        [ "$fldr" = "$t" ] && return 0
    done
    return 1
}

# model_selected <run-dir>: true if the folder's model (the level between
# mass and PMS/ZAMS) passed the model filter (no filter -> everything).
model_selected() {
    local model t
    [ ${#MODEL_NAMES[@]} -eq 0 ] && return 0
    model=$(basename "$(dirname "$(dirname "$1")")")
    for t in "${MODEL_NAMES[@]}"; do
        [ "$model" = "$t" ] && return 0
    done
    return 1
}

# like_matches <run-dir>: true if the folder path contains any of the
# substring patterns (no patterns set -> everything).
like_matches() {
    local dir="$1" pat
    [ ${#LIKE_PATTERNS[@]} -eq 0 ] && return 0
    for pat in "${LIKE_PATTERNS[@]}"; do
        [[ "$dir" == *"$pat"* ]] && return 0
    done
    return 1
}

# research_selected <run-dir>: true if the folder belongs to one of the
# requested research areas (no research filter -> everything).
research_selected() {
    local dir="$1" res
    [ ${#RESEARCH_NAMES[@]} -eq 0 ] && return 0
    res=$(basename "$(dirname "$(dirname "$(dirname "$(dirname "$dir")")")")")
    for r in "${RESEARCH_NAMES[@]}"; do
        [ "$res" = "$r" ] && return 0
    done
    return 1
}

# ---------------------------------------------------------------------------
# Discover and select run folders
# ---------------------------------------------------------------------------
SKIP_SET=()
for _sf in "${SKIP_FILES[@]}"; do
    while IFS= read -r _p; do
        [ -n "$_p" ] && SKIP_SET+=("$_p")
    done < "$_sf"
done

# Run folders sit at runs/<research>/<mass>m/<model>/<PMS|ZAMS>/<folder>.
# The awk filter keeps only folders whose parent is PMS or ZAMS, so a stray
# folder left in the old layout (one level shallower) is never picked up.
# (a read loop, not mapfile: fornax has only macOS's bash 3.2)
ALL_DIRS=()
while IFS= read -r _dir; do
    ALL_DIRS+=("$_dir")
done < <(find "$RUNS_ROOT" -mindepth 5 -maxdepth 5 -type d 2>/dev/null \
    | awk -F/ '$(NF-1) == "PMS" || $(NF-1) == "ZAMS"' | sort)

SELECTED=()
for dir in "${ALL_DIRS[@]}"; do
    mass=$(mass_of_dir "$dir")
    fldr=$(basename "$dir")
    research_selected "$dir" || continue
    mass_in_filter "$mass" "$MASS_FILTER" || continue
    type_selected "$fldr" || continue
    model_selected "$dir" || continue
    like_matches "$dir" || continue
    for s in "${SKIP_SET[@]}"; do
        [ "$dir" = "$s" ] && continue 2
    done
    SELECTED+=("$dir")
done

if [ ${#SELECTED[@]} -eq 0 ]; then
    echo "run.sh: no run folders matched the given filters." >&2
    exit 1
fi

if [ "$DRY_RUN" -eq 1 ]; then
    printf '%s\n' "${SELECTED[@]}"
    echo
    echo "${#SELECTED[@]} folders would run."
    exit 0
fi

# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------
echo "Starting run at $(date)" >> "$LOG_FILE"
{
    echo "Matching folders: ${#SELECTED[@]}"
    echo "  research filter: ${RESEARCH_NAMES[*]:-all}"
    echo "  mass filter: ${MASS_FILTER:-all}"
    echo "  model filter: ${MODEL_NAMES[*]:-all}"
    echo "  type filter: ${TYPE_NAMES[*]:-all}"
    echo "  like filter: ${LIKE_PATTERNS[*]:-none}"
} >> "$LOG_FILE"

for dir in "${SELECTED[@]}"; do
    echo "Entering $dir" >> "$LOG_FILE"
    cd "$dir" || continue

    rm -rf photos/*
    rm -f restart_photo
    echo "Cleared photos in $dir" >> "$LOG_FILE"

    CMD="./mk"
    START_TIME=$(date "+%Y-%m-%d %H:%M:%S")
    START_EPOCH=$(date +%s)
    echo "Running $dir $CMD..." >> "$LOG_FILE"
    $CMD
    MK_EXIT_CODE=$?
    END_EPOCH=$(date +%s)
    END_TIME=$(date "+%Y-%m-%d %H:%M:%S")
    TOTAL_SEC=$((END_EPOCH - START_EPOCH))
    TOTAL_TIME=$(printf "%02d:%02d:%02d" $((TOTAL_SEC/3600)) $((TOTAL_SEC%3600/60)) $((TOTAL_SEC%60)))
    echo "Folder: $dir, Command: $CMD, Start: $START_TIME, End: $END_TIME, TotalTime: $TOTAL_TIME, ExitCode: $MK_EXIT_CODE" >> "$LOG_FILE"

    if [ $MK_EXIT_CODE -eq 0 ]; then
        CMD="$ROOT/run_scripts/watchdog.sh"
        START_TIME=$(date "+%Y-%m-%d %H:%M:%S")
        START_EPOCH=$(date +%s)
        echo "Running $dir $CMD..." >> "$LOG_FILE"
        TMP_FILE=$(mktemp)
        $CMD 2>&1 | tee "$TMP_FILE"
        RN_EXIT_CODE=${PIPESTATUS[0]}
        END_EPOCH=$(date +%s)
        END_TIME=$(date "+%Y-%m-%d %H:%M:%S")
        TOTAL_SEC=$((END_EPOCH - START_EPOCH))
        TOTAL_TIME=$(printf "%02d:%02d:%02d" $((TOTAL_SEC/3600)) $((TOTAL_SEC%3600/60)) $((TOTAL_SEC%60)))
        TERM_CODE=$(grep -o 'termination code:.*' "watchdog.log" 2>/dev/null | tail -1 | sed 's/termination code: *//')
        rm -f "$TMP_FILE"
        echo "Folder: $dir, Command: $CMD, Start: $START_TIME, End: $END_TIME, TotalTime: $TOTAL_TIME, ExitCode: $RN_EXIT_CODE, TermCode: $TERM_CODE" >> "$LOG_FILE"
        [ $TOTAL_SEC -lt 1200 ] && echo "===WARNING===" >> "$LOG_FILE"
    else
        echo "Skipping watchdog.sh because ./mk failed in $dir" >> "$LOG_FILE"
        echo "Folder: $dir, Command: watchdog.sh, Start: -, End: -, Status: SKIPPED (mk failed)" >> "$LOG_FILE"
    fi

    cd "$ROOT"
done
