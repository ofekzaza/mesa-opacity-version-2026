#!/bin/bash
#
# migrate_runs_layout.sh — move run folders from the old layout
#
#     runs/<AREA>/<mass>m/<PMS|ZAMS>/<scheme>[_<model>]
#
# to the model layout
#
#     runs/<AREA>/<mass>m/<model>/<PMS|ZAMS>/<scheme>
#
# The model is the folder-name suffix (_cold, _default, _memtest, _suite);
# folders without one go to the model "base".  A few folders are mapped by
# hand (see map_one).
#
# Dry run by default: prints the mapping.  Pass --apply to move.  Safe to
# re-run: folders already in the new layout are left alone.
#
# If a destination already exists (e.g. `git pull` already created the
# tracked files there), the old folder's remaining files (LOGS/, photos/,
# build output) are merged into it file by file.  A file that exists on both
# sides with different contents is left in the old folder and reported.

set -u

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RUNS_ROOT="$ROOT/runs"
SUFFIXES=(cold default memtest suite)

APPLY=0
FORCE=0
for a in "$@"; do
    case "$a" in
        --apply) APPLY=1 ;;
        --force) FORCE=1 ;;
        -h|--help)
            sed -n '2,21p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
            echo "Options: --apply (move), --force (move even if MESA is running)"
            exit 0
            ;;
        *) echo "migrate_runs_layout.sh: unknown argument: $a" >&2; exit 2 ;;
    esac
done

# map_one AREA/MASS/PHASE/NAME -> prints the new path relative to runs/,
# or "SKIP <reason>".
map_one() {
    local area mass phase name s
    IFS=/ read -r area mass phase name <<< "$1"
    case "$area/$mass/$phase/$name" in
        # Removed from the grid (moved to the trash on the local machine).
        POR/30m/PMS/POR_cold_memtest|POR/300m/PMS/POR_30)
            echo "SKIP removed from the grid; delete or archive it by hand"
            return ;;
        POR/20m/PMS/POR_suite_memtest)
            echo "POR/20m/suite/PMS/POR_memtest"; return ;;
        POR/1.1m/ZAMS/wd_nova_burst)
            echo "SEW/1.1m/wd_nova_burst/ZAMS/normal"; return ;;
        POR/1.1m/ZAMS/wd_nova_burst_POR)
            echo "SEW/1.1m/wd_nova_burst/ZAMS/POR"; return ;;
        # Bare "memtest" folders are POR runs with the memtest sources.
        POR/*/*/memtest)
            echo "$area/$mass/memtest/$phase/POR"; return ;;
    esac
    for s in "${SUFFIXES[@]}"; do
        if [[ "$name" == *_"$s" ]]; then
            echo "$area/$mass/$s/$phase/${name%_"$s"}"
            return
        fi
    done
    echo "$area/$mass/base/$phase/$name"
}

# merge_into SRC DST: move SRC's files into the existing DST (see header).
# Returns the number of conflicts.
merge_into() {
    local src="$1" dst="$2" f rel conflicts=0
    while IFS= read -r -d '' f; do
        rel="${f#"$src"/}"
        if [ -e "$dst/$rel" ] || [ -L "$dst/$rel" ]; then
            if cmp -s "$f" "$dst/$rel"; then
                rm -f "$f"
            else
                echo "    CONFLICT: $rel differs; left in the old folder"
                conflicts=$((conflicts + 1))
            fi
        else
            mkdir -p "$(dirname "$dst/$rel")" && mv "$f" "$dst/$rel"
        fi
    done < <(find "$src" -mindepth 1 \( -type f -o -type l \) -print0)
    # Old folder: drop the directories that are now empty.
    find "$src" -depth -type d -empty -delete 2>/dev/null
    return "$conflicts"
}

# ---------------------------------------------------------------------------
# Plan
# ---------------------------------------------------------------------------
# (a read loop, not mapfile: fornax has only macOS's bash 3.2)
OLD=()
while IFS= read -r _dir; do
    OLD+=("$_dir")
done < <(
    cd "$RUNS_ROOT" && find . -mindepth 4 -maxdepth 4 -type d \
        | sed 's|^\./||' | awk -F/ '$3 == "PMS" || $3 == "ZAMS"' | sort
)

if [ ${#OLD[@]} -eq 0 ]; then
    echo "Nothing to migrate: no runs/<AREA>/<mass>m/<PMS|ZAMS>/<folder> left."
    exit 0
fi

SRC=(); DST=(); SKIPPED=()
for rel in "${OLD[@]}"; do
    new=$(map_one "$rel")
    if [[ "$new" == SKIP* ]]; then
        SKIPPED+=("$rel  (${new#SKIP })")
    else
        SRC+=("$rel"); DST+=("$new")
    fi
done

# Two old folders must never land in the same place.
dups=$(printf '%s\n' "${DST[@]}" | sort | uniq -d)
if [ -n "$dups" ]; then
    echo "migrate_runs_layout.sh: two folders map to the same destination:" >&2
    printf '  %s\n' $dups >&2
    exit 1
fi

for i in "${!SRC[@]}"; do
    tag="move "
    [ -e "$RUNS_ROOT/${DST[$i]}" ] && tag="merge"
    printf '%s  runs/%s -> runs/%s\n' "$tag" "${SRC[$i]}" "${DST[$i]}"
done
for s in "${SKIPPED[@]}"; do
    printf 'skip   runs/%s\n' "$s"
done
echo
echo "${#SRC[@]} folders to move, ${#SKIPPED[@]} skipped."

if [ "$APPLY" -eq 0 ]; then
    echo "Dry run. Pass --apply to move."
    exit 0
fi

# Moving a folder under a running grid would make run.sh skip the rest of
# its list (it cd's into the old paths), so refuse unless forced.
if [ "$FORCE" -eq 0 ] && pgrep -f 'watchdog\.sh|(^|/)star( |$)' >/dev/null 2>&1; then
    echo "migrate_runs_layout.sh: MESA or watchdog.sh is running; refusing to move." >&2
    echo "Wait for the runs to finish, or pass --force." >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# Apply
# ---------------------------------------------------------------------------
CONFLICTS=0
for i in "${!SRC[@]}"; do
    src="$RUNS_ROOT/${SRC[$i]}"
    dst="$RUNS_ROOT/${DST[$i]}"
    if [ -e "$dst" ]; then
        echo "merge runs/${SRC[$i]} -> runs/${DST[$i]}"
        merge_into "$src" "$dst"
        CONFLICTS=$((CONFLICTS + $?))
    else
        mkdir -p "$(dirname "$dst")"
        mv "$src" "$dst" || { echo "  FAILED: mv $src $dst" >&2; CONFLICTS=$((CONFLICTS + 1)); }
    fi
    # Remove the old <PMS|ZAMS> and <mass>m levels once they are empty.
    rmdir "$(dirname "$src")" 2>/dev/null
    rmdir "$(dirname "$(dirname "$src")")" 2>/dev/null
done

echo
echo "Done: ${#SRC[@]} folders processed, $CONFLICTS problems."
[ ${#SKIPPED[@]} -gt 0 ] && echo "Skipped (left in place): ${#SKIPPED[@]}"
exit $(( CONFLICTS > 0 ))
