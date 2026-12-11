#!/bin/sh
# wait until no other Monte Carlo batch is running, then run a job file (detached driver)
cd "$(dirname "$0")/.."
while pgrep -f "run_jobs.sh data/(multicritical|stiffness)" >/dev/null || pgrep -x mc >/dev/null; do sleep 20; done
scripts/run_split.sh "$@"
echo finished > "data/.$(basename "$1").done"
