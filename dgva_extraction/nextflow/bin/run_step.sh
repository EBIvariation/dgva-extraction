#!/usr/bin/env bash
# Run one pipeline step and write its status row (dgva-extraction step-status) into status.tsv, and its state into
# the STATE file, so that a failed study is recorded and the run goes on.
#
#   run_step.sh <step> <study> <assembly or -> <attempt> <max attempts> <stats glob or -> <command> [arguments...]
#
# Environment: DGVA_EXTRACTION (the dgva-extraction executable), TASK_MINUTES (the task's time from the executor, 0 when
# it has none). The command gets 10 minutes less (half under 20 minutes), so that a silent database hang ends and is recorded before the
# executor kills the task; 6 hours when the task has no time.
# Exit codes: 0 once the status is written; with tries left, 75 for a database or network error, a time-out or an
# out-of-memory kill (later tries get more time and memory), and 76 when the database is out of temporary space
# (ORA-01652, from other sessions' load), which the pipeline retries after a longer pause. The status is written on the
# last try only.
set -uo pipefail
step=$1 study=$2 assembly=$3 attempt=$4 max_attempts=$5 stats=$6
shift 6
[ "$study" = "-" ] && study=""
[ "$assembly" = "-" ] && assembly=""
[ "$stats" = "-" ] && stats=""

minutes=${TASK_MINUTES:-0}
if [ "$minutes" -gt 0 ]; then
    limit=$(( minutes > 20 ? minutes - 10 : minutes / 2 + 1 ))m
else
    limit=6h
fi

timeout "$limit" "$@" > step.log 2>&1
rc=$?

if [ $rc -ne 0 ] && [ "$attempt" -lt "$max_attempts" ]; then
    if [ $rc -eq 124 ] || [ $rc -eq 137 ]; then
        echo "$step $study $assembly: exit $rc (time limit $limit or out of memory), try $attempt of $max_attempts" >&2
        exit 75
    fi
    if grep -q 'ORA-01652' step.log; then
        echo "$step $study $assembly: database out of temporary space, try $attempt of $max_attempts" >&2
        exit 76
    fi
    if grep -qE 'DPY-(1001|4011|6005)|gaierror|ORA-03113|ORA-03135|ORA-12170|URLError|ConnectionError' step.log; then
        echo "$step $study $assembly: database or network error, try $attempt of $max_attempts" >&2
        exit 75
    fi
fi

"${DGVA_EXTRACTION}" step-status --study "$study" --assembly "$assembly" --step "$step" --exit-code $rc \
    --log step.log ${stats:+--stats "$stats"} --output status.tsv > /dev/null
tail -n +2 status.tsv | cut -f4 > STATE
cat status.tsv >&2
exit 0
