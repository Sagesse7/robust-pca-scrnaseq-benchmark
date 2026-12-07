#!/usr/bin/env bash
# Runs the 10 background_mid0 tasks, 5 at a time, each single-threaded.
# Exits with a non-zero status if any task fails.
cd "$(dirname "$0")" || exit 1
echo "START $(date '+%Y-%m-%d %H:%M:%S')" >> run_all_status.log
if seq 1 10 | xargs -P 5 -I{} bash -c 'Rscript run_task.R --task-index={} > task_{}.log 2>&1; rc=$?; echo "task {} exit $rc" >> run_all_status.log; exit $rc'; then
  echo "ALL_DONE $(date '+%Y-%m-%d %H:%M:%S')" >> run_all_status.log
else
  echo "FAILED $(date '+%Y-%m-%d %H:%M:%S')" >> run_all_status.log
  exit 1
fi
