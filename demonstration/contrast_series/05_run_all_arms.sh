#!/usr/bin/env bash
# =============================================================================
# 05_run_all_arms.sh -- run all 15 arm x domain combinations, ONE AT A TIME.
# -----------------------------------------------------------------------------
#   bash 05_run_all_arms.sh            # detach and work through all 15
#   bash 05_run_all_arms.sh --status   # where is it up to?
#   bash 05_run_all_arms.sh --resume   # skip combinations already finished rc=0
#
# ⚠️ SEQUENTIAL, DELIBERATELY. One run alone saturates the 24 cores
# (fit_workers 6 x cores_per_fit 4). Running two would not halve the wall clock,
# it would make every timing meaningless -- which is how this project came by
# its 3x, 8x and 13x extrapolation errors. This script therefore detaches ONCE
# and then runs the combinations back to back in its own process.
#
# MEASURED COST (full-wave pilot, 2026-12-17, arm B x communication, rc = 0):
#   198 s at m = 6 -> ~12 min per arm x domain at m = 30 -> ~3 h for all 15.
# Arm B is the worst case (most interval-valued rows; arm S has none), so the
# total should come in under that rather than over.
#
# DISK: ~600 MB per run at m = 30, so ~9 GB for all 15, under runs/.
#
# ORDER: B0, then B, then S -- to-do F2's order. It also front-loads the two
# arms whose difference IS C1b, so a failure late in S still leaves the
# information-effect contrast computable.
#
# ⚠️ `validation/phase1/run_status.sh` cannot see this. Use --status here.
#
# Written 2026-12-17 (to-do F2).
# =============================================================================
set -uo pipefail

SELF="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"
HERE="$(dirname "$SELF")"
cd "$HERE"

ARMS=(B0 B S)
DOMAINS=(communication gross_motor fine_motor problem_solving personal_social)

if [[ "${1:-}" == "--status" ]]; then
  if [[ -f logs/sequence.pid ]]; then
    pid="$(tr -d '[:space:]' < logs/sequence.pid)"
    if kill -0 "$pid" 2>/dev/null; then echo "SEQUENCE ALIVE   pid ${pid}"
    else echo "SEQUENCE done (or dead)   pid ${pid}"; fi
  else
    echo "No logs/sequence.pid -- the sequence has never been started."
  fi
  echo
  printf "%-28s %-8s %10s\n" "RUN" "RESULT" "ELAPSED"
  for a in "${ARMS[@]}"; do for d in "${DOMAINS[@]}"; do
    f="logs/seq_${a}_${d}.done"
    if [[ -f "$f" ]]; then printf "%-28s %s\n" "${a}_${d}" "$(cat "$f")"
    else printf "%-28s %-8s\n" "${a}_${d}" "pending"; fi
  done; done
  echo
  echo "Follow the run in flight:  tail -f demonstration/contrast_series/logs/run_*_*.log"
  exit 0
fi

RESUME=0
[[ "${1:-}" == "--resume" ]] && RESUME=1

if [[ "${SEQ_DETACHED:-0}" != "1" ]]; then
  mkdir -p logs
  export RESUME
  if command -v python3 >/dev/null 2>&1; then
    SEQ_DETACHED=1 nohup python3 -c 'import os,sys; os.setsid(); os.execvp("bash",["bash"]+sys.argv[1:])' "$SELF" >/dev/null 2>&1 &
  else
    echo "WARNING: no python3; falling back to nohup, which does NOT survive a session teardown." >&2
    SEQ_DETACHED=1 nohup bash "$SELF" >/dev/null 2>&1 &
  fi
  PID=$!
  echo "$PID" > logs/sequence.pid
  command -v caffeinate >/dev/null 2>&1 && nohup caffeinate -i -w "$PID" >/dev/null 2>&1 &
  echo "Contrast series: all 15 runs detached, SEQUENTIALLY.  PID ${PID}"
  echo "Expect roughly 3 hours."
  echo "Progress: bash demonstration/contrast_series/05_run_all_arms.sh --status"
  echo "Overall:  demonstration/contrast_series/logs/sequence.log"
  echo "Stop:     kill \$(cat demonstration/contrast_series/logs/sequence.pid)"
  exit 0
fi

# --- the sequencer ------------------------------------------------------------
SEQLOG="${HERE}/logs/sequence.log"
{
  echo "==========================================================="
  echo "CONTRAST SERIES -- all 15 runs, sequential   [$(date '+%F %T')]"
  echo "  order: ${ARMS[*]} x ${DOMAINS[*]}"
  echo "  m = 30, n = 25,050; ~12 min each, ~3 h in all"
  echo "  resume: ${RESUME}"
  echo "==========================================================="
} >> "$SEQLOG"

T_ALL=$(date +%s)
nok=0; nfail=0
for a in "${ARMS[@]}"; do
  for d in "${DOMAINS[@]}"; do
    marker="${HERE}/logs/seq_${a}_${d}.done"
    if [[ "$RESUME" == "1" && -f "$marker" ]] && grep -q '^rc=0' "$marker"; then
      echo "[$(date '+%F %T')] skip ${a} x ${d} (already rc=0)" >> "$SEQLOG"
      nok=$((nok+1)); continue
    fi
    echo "[$(date '+%F %T')] START ${a} x ${d}" >> "$SEQLOG"
    T0=$(date +%s)
    # The worker path of 04_run_arm.sh runs the pipeline synchronously and
    # waits, so calling it with CS_DETACHED=1 keeps this loop strictly serial.
    CS_DETACHED=1 CS_STAMP="$(date +%Y%m%d-%H%M%S)" PILOT=0 \
      TAG="run_${a}_${d}" bash "${HERE}/04_run_arm.sh" "$a" "$d"
    rc=$?
    T1=$(date +%s)
    printf 'rc=%d  %ds\n' "$rc" "$((T1-T0))" > "$marker"
    if [[ $rc -eq 0 ]]; then nok=$((nok+1)); else nfail=$((nfail+1)); fi
    echo "[$(date '+%F %T')] END   ${a} x ${d}  rc=${rc}  $((T1-T0)) s" >> "$SEQLOG"
    # A failure does NOT stop the sequence: the remaining combinations are
    # independent runs, and stopping would waste the hours already spent. The
    # marker files record what failed; --resume re-runs only those.
  done
done
T_END=$(date +%s)
{
  echo ""
  echo "[$(date '+%F %T')] SEQUENCE FINISHED"
  echo "  ok ${nok}, failed ${nfail}, of $(( ${#ARMS[@]} * ${#DOMAINS[@]} ))"
  echo "  total $(( (T_END-T_ALL)/60 )) min"
  [[ $nfail -gt 0 ]] && echo "  re-run the failures with: bash 05_run_all_arms.sh --resume"
} >> "$SEQLOG"
exit 0
