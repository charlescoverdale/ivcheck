#!/bin/bash
# run_all.sh <script.R> [shards]: runs a script in nine-minute batches until every design is finished.
n=${2:-3}; d=$(cd "$(dirname "$0")" && pwd)
for s in $(seq 1 "$n"); do
  ( until Rscript "$d/$1" "$s" "$n" 9 | grep -q done; do sleep 1; done ) &
done
wait; echo "$1 finished"
