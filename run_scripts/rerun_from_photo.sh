#!/bin/bash
# Rerun runs from their last photo: recompile with ./mk, then resume with
# ./re from the newest photo. Afterwards, verify every folder has non-empty
# photos. Works with the nested run tree
# runs/<research>/<mass>m/<model>/<PMS|ZAMS>/<folder>.
#
# Usage:
#   ./rerun_from_photo.sh                          # all folders except 300 M☉
#   ./rerun_from_photo.sh POR                      # everything under the POR research area
#   ./rerun_from_photo.sh -m 10-100                # only masses 10..100 M☉
#   ./rerun_from_photo.sh --like cold              # only cold runs
#   ./rerun_from_photo.sh -m 30 -t POR             # combined filters
#   ./rerun_from_photo.sh -M cold                  # only the "cold" model
#   ./rerun_from_photo.sh --from runs/POR/30m/cold/PMS/POR  # resume at folder
set -u

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RUNS_ROOT="$ROOT/runs"
LOG_FILE="$ROOT/rerun_from_photo_log.txt"
: > "$LOG_FILE"

# ---------------------------------------------------------------------------
# Arguments
# ---------------------------------------------------------------------------
MASS_FILTER=""
RESEARCH_NAMES=()
TYPE_NAMES=()
MODEL_NAMES=()
LIKE_PATTERNS=()
SKIP_FILES=()
START_AT=""
DRY_RUN=0

usage() {
    cat <<EOF
rerun_from_photo.sh — resume runs from their last photo (./mk + ./re).

Usage:
  ./rerun_from_photo.sh [options] [RESEARCH ...]
  ./rerun_from_photo.sh --from FOLDER [options]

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
  --skip FILE          Skip the run folders listed in FILE (one absolute path
                       per line).  Repeatable.
  -n, --dry-run        Only print the folders that would be processed.
  --from FOLDER        Resume the (filtered) sequence starting at FOLDER — a
                       run path (absolute or relative to the repo root, e.g.
                       runs/POR/30m/cold/PMS/POR).  A bare folder name also
                       works, but names repeat across models and phases, so
                       it picks the first match.
  -h, --help           Show this help.
EOF
}

while [ $# -gt 0 ]; do
    case "$1" in
        --from)
            START_AT="${2:-}"
            shift 2
            ;;
        -m|--mass)
            [ $# -ge 2 ] || { echo "rerun_from_photo.sh: $1 needs a value" >&2; exit 2; }
            MASS_FILTER="$2"
            shift 2
            ;;
        -M|--model)
            [ $# -ge 2 ] || { echo "rerun_from_photo.sh: $1 needs a value" >&2; exit 2; }
            IFS=',' read -ra _models <<< "$2"
            MODEL_NAMES+=("${_models[@]}")
            shift 2
            ;;
        -t|--type)
            [ $# -ge 2 ] || { echo "rerun_from_photo.sh: $1 needs a value" >&2; exit 2; }
            IFS=',' read -ra _types <<< "$2"
            TYPE_NAMES+=("${_types[@]}")
            shift 2
            ;;
        -l|--like)
            [ $# -ge 2 ] || { echo "rerun_from_photo.sh: $1 needs a value" >&2; exit 2; }
            IFS=',' read -ra _patterns <<< "$2"
            LIKE_PATTERNS+=("${_patterns[@]}")
            shift 2
            ;;
        --skip)
            [ $# -ge 2 ] && [ -f "$2" ] || { echo "rerun_from_photo.sh: --skip needs an existing file" >&2; exit 2; }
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
            echo "rerun_from_photo.sh: unknown option: $1" >&2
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
# Filters (same semantics as run.sh)
# ---------------------------------------------------------------------------
mass_of_dir() {
    local d="$1" mass_dir
    mass_dir=$(basename "$(dirname "$(dirname "$(dirname "$d")")")")
    printf '%s' "${mass_dir%m}"
}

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
# Discover and select run folders (excluding the 300 M☉ runs)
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
    | awk -F/ '$(NF-1) == "PMS" || $(NF-1) == "ZAMS"' \
    | grep -v '/300m/' | sort)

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

# --from FOLDER: keep only the sequence starting at FOLDER.
if [ -n "$START_AT" ]; then
    from=""
    if [ -d "$ROOT/$START_AT" ]; then
        from=$(cd "$ROOT/$START_AT" && pwd)
    elif [ -d "$START_AT" ]; then
        from=$(cd "$START_AT" && pwd)
    else
        for dir in "${SELECTED[@]}"; do
            [ "$(basename "$dir")" = "$START_AT" ] && { from="$dir"; break; }
        done
    fi
    if [ -z "$from" ]; then
        echo "rerun_from_photo.sh: --from '$START_AT' is not among the selected folders" >&2
        exit 1
    fi
    NEW=()
    skipping=1
    for dir in "${SELECTED[@]}"; do
        if [ "$skipping" = 1 ]; then
            [ "$dir" = "$from" ] && skipping=0
            [ "$skipping" = 1 ] && continue
        fi
        NEW+=("$dir")
    done
    SELECTED=("${NEW[@]}")
fi

if [ ${#SELECTED[@]} -eq 0 ]; then
    echo "rerun_from_photo.sh: no run folders matched the given filters." >&2
    exit 1
fi

if [ "$DRY_RUN" -eq 1 ]; then
    printf '%s\n' "${SELECTED[@]}"
    echo
    echo "${#SELECTED[@]} folders would be processed."
    exit 0
fi

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
photo_count() {  # $1 = folder
    find "$1/photos" -maxdepth 1 -type f -size +0c 2>/dev/null | wc -l
}

# ---------------------------------------------------------------------------
# Rerun
# ---------------------------------------------------------------------------
echo "Starting rerun (mk + re) at $(date)" >> "$LOG_FILE"
echo "Folders: ${#SELECTED[@]}" >> "$LOG_FILE"

for dir in "${SELECTED[@]}"; do
    cd "$dir" || continue

    np=$(photo_count "$PWD")
    if [ "$np" -eq 0 ]; then
        echo "[SKIP] $dir has no non-empty photos -> cannot ./re" >> "$LOG_FILE"
        cd "$ROOT"
        continue
    fi

    # Pick the newest photo by name (model number).  This is passed to
    # ./re explicitly, because `re` chooses its own photo via `ls -tp`,
    # which tie-breaks to the OLDEST numeric photo (1000) when all photos
    # share one mtime.
    PHOTO=$(ls photos/ 2>/dev/null | awk '/^[0-9]+$/ {n=$1+0; if (n>max) {max=n; name=$1}} END {print name}')
    if [ -z "$PHOTO" ]; then
        PHOTO=$(ls -t photos/* 2>/dev/null | head -1 | xargs basename)
    fi
    if [ -z "$PHOTO" ]; then
        echo "[SKIP] $dir could not determine a photo to resume from" >> "$LOG_FILE"
        cd "$ROOT"
        continue
    fi

    echo "[RUN] $dir ./mk" >> "$LOG_FILE"
    START=$(date "+%Y-%m-%d %H:%M:%S")
    ./mk > mk.out 2>&1
    MK=$?
    END=$(date "+%Y-%m-%d %H:%M:%S")
    echo "  mk start=$START end=$END exit=$MK" >> "$LOG_FILE"
    if [ "$MK" -ne 0 ]; then
        echo "  SKIP ./re because ./mk failed (see $dir/mk.out)" >> "$LOG_FILE"
        cd "$ROOT"
        continue
    fi

    echo "[RUN] $dir ./re $PHOTO (resume from last photo)" >> "$LOG_FILE"
    START=$(date "+%Y-%m-%d %H:%M:%S")
    ./re "$PHOTO" > re.out 2>&1
    RE=$?
    END=$(date "+%Y-%m-%d %H:%M:%S")
    echo "  re start=$START end=$END exit=$RE (see $dir/re.out)" >> "$LOG_FILE"
    cd "$ROOT"
done

echo "" >> "$LOG_FILE"
echo "=== photo verification ===" >> "$LOG_FILE"
FAIL=0
for dir in "${SELECTED[@]}"; do
    np=$(photo_count "$dir")
    if [ -f "$dir/restart_photo" ] && [ -s "$dir/restart_photo" ]; then
        rp=yes
    else
        rp=no
    fi
    if [ "$np" -eq 0 ]; then
        FAIL=$((FAIL+1))
        echo "[FAIL] $dir nonzero_photos=$np restart_photo=$rp" >> "$LOG_FILE"
    else
        echo "[OK]   $dir nonzero_photos=$np restart_photo=$rp" >> "$LOG_FILE"
    fi
done
echo "" >> "$LOG_FILE"
echo "photos check failures: $FAIL" >> "$LOG_FILE"
echo "Done at $(date)" >> "$LOG_FILE"
