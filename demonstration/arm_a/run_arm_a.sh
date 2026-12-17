#!/usr/bin/env bash
# =============================================================================
# Arm A -- the bridging arm: launch 02_arm_a_fit.R detached, with a .pid.
# -----------------------------------------------------------------------------
#   bash run_arm_a.sh                 # detach, using the default dataset
#   bash run_arm_a.sh <dataset.rds>   # detach, using another extraction
#   bash run_arm_a.sh --status        # is it alive? where is its log?
#   bash run_arm_a.sh --fg            # run in the foreground instead
#
# ⚠️ THIS RUN TAKES UNDER TWO SECONDS. MEASURED ON THE REAL RUN, 2026-12-17:
# load + derive 0.5 s, 25 models 0.9 s, total 1.4 s. (A pre-run probe that timed
# glm + summary together on a cold session predicted ~5 s: 3x too slow. Quote
# the real run, never the probe.) It is
# single-threaded base R -- no cmdstan, no brms, no parallelism, no cores to
# contend for. The wrapper exists because this repo's CLAUDE.md says a run is
# launched through a run_*.sh that writes a .pid, and because a uniform way in
# is worth more than the seconds it saves; it is NOT evidence that the job is
# long. Nothing here needs a timed full-wave pilot: a full wave IS the run.
#
# ⚠️ `validation/phase1/run_status.sh` WILL NOT SEE THIS RUN. That script cds to
# its own directory and reads `validation/phase1/logs/*.pid`; this run's pid
# lives in `demonstration/arm_a/logs/`. Use `bash run_arm_a.sh --status`, which
# answers the same question the same way -- `kill -0` on the recorded pid, never
# `pgrep -f` (see run_status.sh's header for why pgrep deadlocks sibling waiters).
#
# ⚠️ DATA PROTECTION (the manuscript folder's CLAUDE.md, RULE 1). The log holds
# only what 02_arm_a_fit.R prints: model-level summaries and aggregate counts.
# No participant-level value is written here or anywhere else by this run.
#
# Written 2026-12-17 (to-do F1).
# =============================================================================
set -uo pipefail

SELF="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"
cd "$(dirname "$SELF")"

DEFAULT_DSN="/Users/fabre/Library/CloudStorage/Dropbox-NIES-JECS/00-NIES/00-Publication/FY2026/04-Working/Nakayama-pipeline/analysis/data/20261124_n104043.rds"
TAG="${OUT_TAG:-arm_a}"

# --- --status: kill -0 on the recorded pid, exactly as run_status.sh does ----
if [[ "${1:-}" == "--status" ]]; then
  shopt -s nullglob
  PIDFILES=(logs/*.pid)
  if [[ ${#PIDFILES[@]} -eq 0 ]]; then
    echo "No .pid files in demonstration/arm_a/logs/ -- arm A has never been started here."
    exit 0
  fi
  printf "%-28s %8s  %-7s  %-19s  %s\n" "RUN" "PID" "STATE" "LOG LAST WRITTEN" "LOG"
  for pf in "${PIDFILES[@]}"; do
    base="$(basename "$pf" .pid)"
    pid="$(tr -d '[:space:]' < "$pf" 2>/dev/null)"
    log="logs/${base}.log"
    if [[ -n "$pid" ]] && kill -0 "$pid" 2>/dev/null; then state="ALIVE"; else state="done"; fi
    if [[ -f "$log" ]]; then
      mtime="$(date -r "$log" '+%Y-%m-%d %H:%M:%S' 2>/dev/null || echo '?')"
    else mtime="(no log)"; log="-"; fi
    printf "%-28s %8s  %-7s  %-19s  %s\n" "$base" "${pid:-?}" "$state" "$mtime" "$log"
  done
  echo
  echo "A five-second job will almost always read 'done'. If one reads ALIVE and its"
  echo "log has not moved, suspect a recycled PID rather than a working job."
  exit 0
fi

FG=0
if [[ "${1:-}" == "--fg" ]]; then FG=1; shift; fi
DSN="${1:-$DEFAULT_DSN}"
[[ -f "$DSN" ]] || { echo "dataset not found: $DSN" >&2; exit 2; }

# --- foreground: no detachment, output straight to the terminal --------------
if [[ "$FG" == "1" ]]; then
  exec Rscript 02_arm_a_fit.R "$DSN"
fi

# --- detach, then re-enter this script as the worker -------------------------
if [[ "${ARM_A_DETACHED:-0}" != "1" ]]; then
  mkdir -p logs
  export ARM_A_STAMP="$(date +%Y%m%d-%H%M%S)"
  export ARM_A_DSN="$DSN" OUT_TAG="$TAG"
  # True detachment. `nohup ... &` only IGNORES SIGHUP and leaves the job in the
  # launching shell's PROCESS GROUP -- that is how V35 was lost on 2026-10-26.
  # macOS ships no setsid(1); python3 is used only to make the syscall.
  if command -v python3 >/dev/null 2>&1; then
    ARM_A_DETACHED=1 nohup python3 -c 'import os,sys; os.setsid(); os.execvp("bash",["bash"]+sys.argv[1:])' "$SELF" >/dev/null 2>&1 &
  else
    echo "WARNING: no python3; falling back to nohup, which does NOT survive a session teardown." >&2
    ARM_A_DETACHED=1 nohup bash "$SELF" >/dev/null 2>&1 &
  fi
  PID=$!
  echo "$PID" > "logs/${TAG}_${ARM_A_STAMP}.pid"
  echo "Arm A detached.  PID ${PID}   (expect it to finish in about 5 seconds)"
  echo "Log:    demonstration/arm_a/logs/${TAG}_${ARM_A_STAMP}.log"
  echo "Read:   cat demonstration/arm_a/logs/${TAG}_${ARM_A_STAMP}.log"
  echo "CSV:    demonstration/arm_a/logs/${TAG}_${ARM_A_STAMP}.csv   (one row per model)"
  echo "Alive?  bash demonstration/arm_a/run_arm_a.sh --status"
  echo "Stop:   kill \$(cat demonstration/arm_a/logs/${TAG}_${ARM_A_STAMP}.pid)"
  exit 0
fi

# --- the worker --------------------------------------------------------------
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
STAMP="${ARM_A_STAMP:-$(date +%Y%m%d-%H%M%S)}"
LOG="logs/${TAG}_${STAMP}.log"
CSV="logs/${TAG}_${STAMP}.csv"

{
  echo "==========================================================="
  echo "ARM A -- the bridging arm   [$(date '+%F %T')]"
  echo "  dataset: $(basename "$ARM_A_DSN")"
  echo "  25 complete-case logistic models, alpha = 0.00125 (theirs)"
  echo "  registered: manuscript ver1 S1 \`s1:bridge\`, registration 2026-12-17"
  echo "  ARM A IS THE ENDPOINT OF NO CONTRAST."
  echo "==========================================================="
} > "$LOG"

Rscript 02_arm_a_fit.R "$ARM_A_DSN" --csv "$CSV" >> "$LOG" 2>&1 &
RPID=$!
# The WORKER pid, not this wrapper's -- --status tests it with kill -0.
printf '%s\n' "$RPID" > "logs/${TAG}_${STAMP}.pid"
wait "$RPID"; rc=$?

echo "" >> "$LOG"
echo "[$(date '+%F %T')] arm A finished rc=$rc" >> "$LOG"
exit $rc
