#!/usr/bin/env bash

run_copy_workers() {
  local source="$1" destination="$2" work="$3" workers="$4" i pid failed=0
  local -a pids=()
  for ((i=0; i<workers; i++)); do
    [[ -s "$work/files.$i" ]] || continue
    (
      echo "Worker $((i+1))/$workers: copying $(wc -l < "$work/count.$i") files."
      if ! rsync --recursive --whole-file --info=progress2 --from0 --files-from="$work/files.$i" \
        -- "$source/" "$destination/"; then
        echo "ERROR: worker $((i+1)) failed." >&2
        exit 1
      fi
      echo "Worker $((i+1))/$workers: finished."
    ) &
    pids+=("$!")
  done
  for pid in "${pids[@]}"; do
    if ! wait "$pid"; then failed=1; fi
  done
  (( failed == 0 ))
}
