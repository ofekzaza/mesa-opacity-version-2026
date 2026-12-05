#!/bin/bash
# Runs all *_memtest folders (two-array opacity memory) in groups:
#   1. pre + suite
#   2. cold
#   3. post
# Separate folders: never touches the original runs' logs.
# Same flow as run-rest.sh: clear photos, ./mk, then ../watchdog.sh.

LOG_FILE="$(pwd)/run_log_memtest.txt"

echo "Starting memtest run at $(date)" >> "$LOG_FILE"

PRE_SUITE=(
    10m-ours_reduction_memtest
    20m-ours_reduction_memtest
    40m-ours_reduction_memtest
    60m-ours_reduction_memtest
    80m-ours_reduction_memtest
    20m-ours_reduction_suite_memtest
    100m-ours_reduction_memtest
    30m-ours_reduction_memtest
    50m-ours_reduction_memtest
    70m-ours_reduction_memtest
    90m-ours_reduction_memtest
)

COLD=(
    30m-ours_reduction_cold_memtest
)

POST=(
    100m-ours_reduction_post_memtest
    10m-ours_reduction_post_memtest
    20m-ours_reduction_post_memtest
    30m-ours_reduction_post_memtest
    40m-ours_reduction_post_memtest
    50m-ours_reduction_post_memtest
    60m-ours_reduction_post_memtest
    70m-ours_reduction_post_memtest
    80m-ours_reduction_post_memtest
    90m-ours_reduction_post_memtest
    300m-ours_reduction_memtest
)

run_group() {
    local label="$1"; shift
    for dir in "$@"; do
        if [ -d "$dir" ]; then
            echo "Entering [$label] $dir" >> "$LOG_FILE"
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
                CMD="../watchdog.sh"
                START_TIME=$(date "+%Y-%m-%d %H:%M:%S")
                START_EPOCH=$(date +%s)
                echo "Running $dir $CMD..." >> "$LOG_FILE"
                $CMD 2>&1 | tee /dev/null
                RN_EXIT_CODE=${PIPESTATUS[0]}
                END_EPOCH=$(date +%s)
                END_TIME=$(date "+%Y-%m-%d %H:%M:%S")
                TOTAL_SEC=$((END_EPOCH - START_EPOCH))
                TOTAL_TIME=$(printf "%02d:%02d:%02d" $((TOTAL_SEC/3600)) $((TOTAL_SEC%3600/60)) $((TOTAL_SEC%60)))
                TERM_CODE=$(grep -o "termination code:.*" "watchdog.log" 2>/dev/null | tail -1 | sed "s/termination code: *//")
                echo "Folder: $dir, Command: $CMD, Start: $START_TIME, End: $END_TIME, TotalTime: $TOTAL_TIME, ExitCode: $RN_EXIT_CODE, TermCode: $TERM_CODE" >> "$LOG_FILE"
                [ $TOTAL_SEC -lt 1200 ] && echo "===WARNING===" >> "$LOG_FILE"
            else
                echo "Skipping ../watchdog.sh because ./mk failed in $dir" >> "$LOG_FILE"
                echo "Folder: $dir, Command: ../watchdog.sh, Start: -, End: -, Status: SKIPPED (mk failed)" >> "$LOG_FILE"
            fi
            cd ..
        else
            echo "Folder not found, skipping: $dir" >> "$LOG_FILE"
        fi
    done
}

echo "--- group: pre+suite ---" >> "$LOG_FILE"
run_group pre_suite "${PRE_SUITE[@]}"

echo "--- group: cold ---" >> "$LOG_FILE"
run_group cold "${COLD[@]}"

echo "--- group: post ---" >> "$LOG_FILE"
run_group post "${POST[@]}"

echo "Finished memtest run at $(date)" >> "$LOG_FILE"
