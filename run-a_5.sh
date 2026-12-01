#!/bin/bash
# Runs all supereduction a=5 folders (copied from a=2, Gamma scale 2->5).
# Same flow as run-rest.sh: clear photos, ./mk, then ../watchdog.sh.

LOG_FILE="$(pwd)/run_log_a_5.txt"

echo "Starting run at $(date)" >> "$LOG_FILE"

DIRS=(
    100m-supereduction_a=5_reduction
    100m-supereduction_a=5_reduction_post
    100m-supereduction_a=5_reduction_suite
    10m-supereduction_a=5_reduction
    10m-supereduction_a=5_reduction_post
    20m-supereduction_a=5_reduction
    20m-supereduction_a=5_reduction_post
    30m-supereduction_a=5_reduction
    30m-supereduction_a=5_reduction_cold
    30m-supereduction_a=5_reduction_default
    30m-supereduction_a=5_reduction_post
    30m-supereduction_a=5_reduction_post_default
    40m-supereduction_a=5_reduction
    40m-supereduction_a=5_reduction_post
    50m-supereduction_a=5_reduction
    50m-supereduction_a=5_reduction_post
    60m-supereduction_a=5_reduction
    60m-supereduction_a=5_reduction_post
    70m-supereduction_a=5_reduction
    70m-supereduction_a=5_reduction_post
    80m-supereduction_a=5
    80m-supereduction_a=5_post
    80m-supereduction_a=5_reduction
    80m-supereduction_a=5_reduction_post
    90m-supereduction_a=5_reduction
    90m-supereduction_a=5_reduction_post
)

if [ $# -gt 0 ]; then
    DIRS=("$@")
fi

for dir in "${DIRS[@]}"; do
    if [ -d "$dir" ]; then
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

echo "Finished run at $(date)" >> "$LOG_FILE"
