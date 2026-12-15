#!/bin/bash
# clean.sh — remove MESA temp caches and run every run folder's `clean` script.
#
# Walks runs/<research>/<mass>m/<model>/<PMS|ZAMS>/<folder> and, for every selected run
# folder, removes any .mesa_temp_cache and runs ./clean if present.  Accepts
# the same filters as run.sh.
#
# Usage:
#   ./clean.sh                                   # clean every run folder
#   ./clean.sh POR                               # everything under the POR research area
#   ./clean.sh -m 30 --like cold                 # only 30 M☉ cold runs
#   ./clean.sh -n                                # preview what would be cleaned
#   ./clean.sh -M memtest                        # only the "memtest" model
set -u

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RUNS_ROOT="$ROOT/runs"

MASS_FILTER=""
RESEARCH_NAMES=()
TYPE_NAMES=()
MODEL_NAMES=()
LIKE_PATTERNS=()
DRY_RUN=0

usage() {
    cat <<EOF
clean.sh — remove MESA temp caches and run each run folder's clean script.

Usage:
  ./clean.sh [options] [RESEARCH ...]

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
  -n, --dry-run        Only print what would be cleaned, don't touch anything.
  -h, --help           Show this help.
EOF
}

while [ $# -gt 0 ]; do
    case "$1" in
        -m|--mass)
            [ $# -ge 2 ] || { echo "clean.sh: $1 needs a value" >&2; exit 2; }
            MASS_FILTER="$2"
            shift 2
            ;;
        -M|--model)
            [ $# -ge 2 ] || { echo "clean.sh: $1 needs a value" >&2; exit 2; }
            IFS=',' read -ra _models <<< "$2"
            MODEL_NAMES+=("${_models[@]}")
            shift 2
            ;;
        -t|--type)
            [ $# -ge 2 ] || { echo "clean.sh: $1 needs a value" >&2; exit 2; }
            IFS=',' read -ra _types <<< "$2"
            TYPE_NAMES+=("${_types[@]}")
            shift 2
            ;;
        -l|--like)
            [ $# -ge 2 ] || { echo "clean.sh: $1 needs a value" >&2; exit 2; }
            IFS=',' read -ra _patterns <<< "$2"
            LIKE_PATTERNS+=("${_patterns[@]}")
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
            echo "clean.sh: unknown option: $1" >&2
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
# Discover and select run folders
# ---------------------------------------------------------------------------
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
    SELECTED+=("$dir")
done

if [ ${#SELECTED[@]} -eq 0 ]; then
    echo "clean.sh: no run folders matched the given filters." >&2
    exit 1
fi

if [ "$DRY_RUN" -eq 1 ]; then
    printf '%s\n' "${SELECTED[@]}"
    echo
    echo "${#SELECTED[@]} folders would be cleaned."
    exit 0
fi

# ---------------------------------------------------------------------------
# Clean
# ---------------------------------------------------------------------------
FAIL=0
for dir in "${SELECTED[@]}"; do
    if [ -d "$dir/.mesa_temp_cache" ]; then
        echo "Removing $dir/.mesa_temp_cache"
        rm -rf "$dir/.mesa_temp_cache"
    fi
    if [ -x "$dir/clean" ]; then
        echo "Running ./clean in $dir"
        (cd "$dir" && ./clean) || FAIL=$((FAIL+1))
    elif [ -f "$dir/clean" ]; then
        echo "Running bash clean in $dir"
        (cd "$dir" && bash clean) || FAIL=$((FAIL+1))
    fi
done

echo
echo "clean done, failures: $FAIL"
exit "$FAIL"
