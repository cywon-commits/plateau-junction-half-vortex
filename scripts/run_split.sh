#!/bin/sh
# usage: run_split.sh jobs.txt out.dat [ncores]
#   job line: mc arguments (L h T ntherm nmeas nblock seed [start [tau]]).
#   With out.dat = "-split", a job with start = 1 appends to the file named by $VSTART_OUT and the
#   others to $RANDOM_OUT (block lines do not record the start state, so they go to separate files).
cd "$(dirname "$0")/.."
if [ "$2" = "-split" ]; then
    cat "$1" | xargs -P "${3:-4}" -L 1 sh -c 'if [ "$8" = 1 ]; then o="$VSTART_OUT"; else o="$RANDOM_OUT"; fi; ./mc "$@" >> "$o"' sh
else
    cat "$1" | xargs -P "${3:-4}" -L 1 sh -c './mc "$@"' sh >> "$2"
fi
