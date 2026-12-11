#!/bin/sh
# usage: run_jobs.sh jobs.txt out.dat [ncores]   (each job line: mc arguments)
cat "$1" | xargs -P "${3:-4}" -L 1 sh -c './mc "$@"' sh >> "$2"
