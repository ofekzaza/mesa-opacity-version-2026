#!/bin/bash

LOG_FILE="$(pwd)/run_log.txt"

#export OMP_NUM_THREADS=16 # didnt worked

echo "Starting run at $(date)" >> "$LOG_FILE"

DIRS=(
    100m-ours_reduction
    100m-ours_reduction_post
    100m-supereduction_a=2_reduction
    100m-supereduction_a=2_reduction_post
    10m-ours_reduction
    10m-ours_reduction_post
    10m-supereduction_a=2_reduction
    10m-supereduction_a=2_reduction_post
    20m-ours_reduction
    20m-ours_reduction_post
    20m-supereduction_a=2_reduction
    20m-supereduction_a=2_reduction_post
    30m-mlt++_reduction
    30m-mlt++_reduction_post
    30m-normal_reduction
    30m-normal_reduction_post
    30m-ours_reduction
    30m-ours_reduction_post
    30m-supereduction_a=2_reduction
    30m-supereduction_a=2_reduction_post
    40m-ours_reduction
    40m-ours_reduction_post
    40m-supereduction_a=2_reduction
    40m-supereduction_a=2_reduction_post
    50m-ours_reduction
    50m-ours_reduction_post
    50m-supereduction_a=2_reduction
    50m-supereduction_a=2_reduction_post
    60m-ours_reduction
    60m-ours_reduction_post
    60m-supereduction_a=2_reduction
    60m-supereduction_a=2_reduction_post
    70m-ours_reduction
    70m-ours_reduction_post
    70m-supereduction_a=2_reduction
    70m-supereduction_a=2_reduction_post
    80m-ours_reduction
    80m-ours_reduction_post
    80m-supereduction_a=2_reduction
    80m-supereduction_a=2_reduction_post
    90m-ours_reduction
    90m-ours_reduction_post
    90m-supereduction_a=2_reduction
    90m-supereduction_a=2_reduction_post
    30m-mlt++_reduction_default
    30m-mlt++_reduction_post_default
    30m-normal_reduction_default
    30m-normal_reduction_post_default
    30m-ours_reduction_default
    30m-ours_reduction_post_default
    30m-supereduction_a=2_reduction_default
    30m-supereduction_a=2_reduction_post_default
    20m-ours_reduction_suite
    40m-normal_reduction
    40m-normal_reduction_post
    40m-mlt++_reduction
    40m-mlt++_reduction_post
    50m-normal_reduction
    50m-normal_reduction_post
    50m-mlt++_reduction
    50m-mlt++_reduction_post
    60m-normal_reduction
    60m-normal_reduction_post
    60m-mlt++_reduction
    60m-mlt++_reduction_post
    70m-normal_reduction
    70m-normal_reduction_post
    70m-mlt++_reduction
    70m-mlt++_reduction_post
    80m-normal_reduction
    80m-normal_reduction_post
    80m-mlt++_reduction
    80m-mlt++_reduction_post
    90m-normal_reduction
    90m-normal_reduction_post
    90m-mlt++_reduction
    90m-mlt++_reduction_post
    100m-normal_reduction
    100m-normal_reduction_post
    100m-mlt++_reduction
    100m-mlt++_reduction_post
)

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
            echo "Skipping ../watchdog.sh because ./mk failed in $dir" >> "$LOG_FILE"
            echo "Folder: $dir, Command: ../watchdog.sh, Start: -, End: -, Status: SKIPPED (mk failed)" >> "$LOG_FILE"
        fi

        cd ..
    fi
done
