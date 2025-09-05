#!/bin/bash
# Pure bash script for pipeline logging

PROCESS_NAME="$1"
WORK_DIR="${2:-.}"
LOG_FILE="/scratch1/fs1/d.goldfarb/Vivian/Nextflow/work/log.txt"

# Create log directory if it doesn't exist
mkdir -p "$(dirname "$LOG_FILE")"

# Extract messages from command files
ERRORS=""
WARNINGS=""
DEBUG=""

for cmd_file in "$WORK_DIR/.command.log" "$WORK_DIR/.command.out" "$WORK_DIR/.command.err"; do
    if [ -f "$cmd_file" ]; then
        # Extract errors
        if grep -qi "error" "$cmd_file"; then
            ERRORS="$ERRORS$(grep -i "error" "$cmd_file" | sort -u)"$'\n'
        fi
        
        # Extract warnings
        if grep -qi "warning" "$cmd_file"; then
            WARNINGS="$WARNINGS$(grep -i "warning" "$cmd_file" | sort -u)"$'\n'
        fi
        
        # Extract debug
        if grep -qi "debug" "$cmd_file"; then
            DEBUG="$DEBUG$(grep -i "debug" "$cmd_file" | sort -u)"$'\n'
        fi
    fi
done

# Only update log if we found messages
if [ -n "$ERRORS" ] || [ -n "$WARNINGS" ] || [ -n "$DEBUG" ]; then
    # Use file locking to prevent concurrent writes
    (
        flock -x 200
        
        echo "================================" >> "$LOG_FILE"
        echo "PROCESS: $PROCESS_NAME" >> "$LOG_FILE"
        echo "TIME: $(date '+%Y-%m-%d %H:%M:%S')" >> "$LOG_FILE"
        echo "================================" >> "$LOG_FILE"
        
        if [ -n "$ERRORS" ]; then
            echo "" >> "$LOG_FILE"
            echo "ERRORS:" >> "$LOG_FILE"
            echo "-------" >> "$LOG_FILE"
            echo "$ERRORS" | grep -v '^$' >> "$LOG_FILE"
        fi
        
        if [ -n "$WARNINGS" ]; then
            echo "" >> "$LOG_FILE"
            echo "WARNINGS:" >> "$LOG_FILE"
            echo "---------" >> "$LOG_FILE"
            echo "$WARNINGS" | grep -v '^$' >> "$LOG_FILE"
        fi
        
        if [ -n "$DEBUG" ]; then
            echo "" >> "$LOG_FILE"
            echo "DEBUG:" >> "$LOG_FILE"
            echo "------" >> "$LOG_FILE"
            echo "$DEBUG" | grep -v '^$' >> "$LOG_FILE"
        fi
        
        echo "" >> "$LOG_FILE"
        
    ) 200>"${LOG_FILE}.lock"
    
    echo "Log updated for process: $PROCESS_NAME"
else
    echo "No messages found for process: $PROCESS_NAME"
fi