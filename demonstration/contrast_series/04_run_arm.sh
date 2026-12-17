#!/usr/bin/env bash
# =============================================================================
# 04_run_arm.sh -- run one arm x domain of the contrast series, detached.
# -----------------------------------------------------------------------------
#   PILOT=1 bash 04_run_arm.sh B communication   # TIMED FULL-WAVE PILOT
#   bash 04_run_arm.sh B communication           # the real run, m = 30
#   bash 04_run_arm.sh --status
#
# ⚠️ PILOT FIRST, AND A FULL WAVE. This repo quotes no duration that did not
# come from a timed pilot of reps = worker count, because extrapolations from
# smaller pilots have been wrong here by 3x, 8x and 13x. A full wave is
# CS_FIT_WORKERS = 6 imputations, at the REAL n, the REAL model and the REAL
# parallel settings -- only `m` is reduced. PILOT=1 does exactly that, and
# disables the m-increment stability loop so the wave is not silently extended.
#
# ISOLATION. Each run gets its own project copy under runs/<tag>_<stamp>/project,
# the same pattern test/ uses, so root-level objects/ fits/ results/ are never
# touched and two arms can never overwrite each other's fits.
#
# DETACHMENT. `nohup ... &` only ignores SIGHUP and leaves the job in the
# launching shell's process group -- that is how V35 died 1.6 h into an 11 h
# run. This script setsid(2)s itself (macOS ships no setsid(1), so python3
# makes the syscall) and records the WORKER pid.
#
# ⚠️ `validation/phase1/run_status.sh` CANNOT SEE THIS RUN: it reads only
# validation/phase1/logs/*.pid. Use `bash 04_run_arm.sh --status`, which answers
# the same question the same way -- kill -0 on the recorded pid, never pgrep -f.
#
# ⚠️ DATA PROTECTION (RULE 1). The log holds pipeline progress and model
# summaries. No participant-level value is printed by these scripts; do not add
# one.
#
# MEASURED COST -- full-wave pilot, arm B x communication, 2026-12-17, 24 cores,
# m = 6 (= fit_workers), real n = 25,050, real model, rc = 0:
#
#   steps 1-2  validate + prepare        3 s
#   step 3     imputation (m = 6)       42 s
#   step 4     fitting (6 models)      115 s   (smoke 27 s + a wave of 5 in 74 s)
#   steps 5-12 diagnostics + reports    35 s
#   TOTAL                              198 s
#
# Extrapolated to the real m = 30, stating the assumptions:
#   imputation scales ~linearly in m      42 x 5  = 210 s
#   fitting is 5 waves of 6, plus smoke   5 x 80 + 27 ~ 430 s
#   reporting grows modestly with m                ~  60 s
#   => ~700 s (12 min) per arm x domain, ~3 h for all 15, run one at a time.
#
# Two things that estimate depends on, both worth re-checking if it is wrong:
#   * Arm B is the WORST case -- it has the most interval-valued rows. Arm S has
#     none at all, so its imputation block is far cheaper. 3 h is conservative.
#   * The wave of 5 took 74 s while a lone fit took 27 s: at fit_workers x
#     cores_per_fit = 24 the chains contend. That is already in the figure.
#
# ⚠️ Do NOT run arms concurrently. Each one alone saturates the 24 cores, and
# two at once would make every timing above meaningless -- which is how this
# project came by its 3x, 8x and 13x extrapolation errors.
#
# Written 2026-12-17 (to-do F2).
# =============================================================================
set -uo pipefail

SELF="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"
HERE="$(dirname "$SELF")"
ROOT="$(cd "$HERE/../.." && pwd)"

# Where the generated configs and prepared data live, and where logs/ and runs/
# are written. Both default to this directory, so an unflagged call is exactly
# the F2 contrast series. E2 part two (gate D1) overrides them to run its own
# two arms THROUGH THIS RUNNER rather than through a copy of it.
ARMS_DIR="${CS_ARMS_DIR:-${HERE}/arms}"
WORK_DIR="${CS_WORK_DIR:-${HERE}}"
cd "$WORK_DIR"

# --- --status ----------------------------------------------------------------
if [[ "${1:-}" == "--status" ]]; then
  shopt -s nullglob
  PIDFILES=(logs/*.pid)
  if [[ ${#PIDFILES[@]} -eq 0 ]]; then
    echo "No .pid files in ${WORK_DIR}/logs/ -- nothing started here."
    exit 0
  fi
  printf "%-34s %8s  %-7s  %-19s  %s\n" "RUN" "PID" "STATE" "LOG LAST WRITTEN" "LOG"
  alive=0
  for pf in "${PIDFILES[@]}"; do
    base="$(basename "$pf" .pid)"; pid="$(tr -d '[:space:]' < "$pf" 2>/dev/null)"
    log="logs/${base}.log"
    if [[ -n "$pid" ]] && kill -0 "$pid" 2>/dev/null; then state="ALIVE"; alive=$((alive+1)); else state="done"; fi
    if [[ -f "$log" ]]; then mtime="$(date -r "$log" '+%Y-%m-%d %H:%M:%S' 2>/dev/null || echo '?')"
    else mtime="(no log)"; log="-"; fi
    printf "%-34s %8s  %-7s  %-19s  %s\n" "$base" "${pid:-?}" "$state" "$mtime" "$log"
  done
  echo
  if [[ $alive -eq 0 ]]; then echo "Nothing running."
  else
    echo "$alive run(s) alive.  Follow one with: tail -f ${WORK_DIR}/logs/<run>.log"
    echo "If a run is ALIVE but its log has not moved, suspect a recycled PID."
  fi
  exit 0
fi

ARM="${1:-B}"; DOMAIN="${2:-communication}"
CFG_DIR="${ARMS_DIR}/${ARM}_${DOMAIN}"
[[ -d "$CFG_DIR" ]] || { echo "no config for ${ARM} x ${DOMAIN} in ${ARMS_DIR}; run 01_make_arm_configs.R" >&2; exit 2; }
[[ -f "${ARMS_DIR}/data_${ARM}.rds" ]] || { echo "no prepared data for ${ARM} in ${ARMS_DIR}" >&2; exit 2; }

PILOT="${PILOT:-0}"
TAG="${OUT_TAG:-$( [[ "$PILOT" == "1" ]] && echo "pilot" || echo "run" )_${ARM}_${DOMAIN}}"

# --- detach -------------------------------------------------------------------
if [[ "${CS_DETACHED:-0}" != "1" ]]; then
  mkdir -p logs
  export CS_STAMP="$(date +%Y%m%d-%H%M%S)"
  export ARM DOMAIN PILOT TAG ARMS_DIR WORK_DIR CS_ARMS_DIR CS_WORK_DIR
  if command -v python3 >/dev/null 2>&1; then
    CS_DETACHED=1 nohup python3 -c 'import os,sys; os.setsid(); os.execvp("bash",["bash"]+sys.argv[1:])' "$SELF" "$ARM" "$DOMAIN" >/dev/null 2>&1 &
  else
    echo "WARNING: no python3; falling back to nohup, which does NOT survive a session teardown." >&2
    CS_DETACHED=1 nohup bash "$SELF" "$ARM" "$DOMAIN" >/dev/null 2>&1 &
  fi
  PID=$!
  echo "$PID" > "logs/${TAG}_${CS_STAMP}.pid"
  command -v caffeinate >/dev/null 2>&1 && nohup caffeinate -i -w "$PID" >/dev/null 2>&1 &
  echo "Contrast-series ${ARM} x ${DOMAIN} detached.  PID ${PID}"
  [[ "$PILOT" == "1" ]] && echo "*** TIMED FULL-WAVE PILOT -- measuring cost, not producing results ***"
  echo "Log:    ${WORK_DIR}/logs/${TAG}_${CS_STAMP}.log"
  echo "Watch:  tail -f ${WORK_DIR}/logs/${TAG}_${CS_STAMP}.log"
  echo "Alive?  CS_WORK_DIR=${WORK_DIR} bash ${SELF} --status"
  echo "Stop:   kill \$(cat ${WORK_DIR}/logs/${TAG}_${CS_STAMP}.pid)"
  exit 0
fi

# --- the worker ---------------------------------------------------------------
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
STAMP="${CS_STAMP:-$(date +%Y%m%d-%H%M%S)}"
LOG="${WORK_DIR}/logs/${TAG}_${STAMP}.log"
RUN_DIR="${WORK_DIR}/runs/${TAG}_${STAMP}"
PROJ="${RUN_DIR}/project"
mkdir -p "$PROJ"

# Isolated project copy: the root scripts only, as test/ does.
for f in 00_common_functions.R 00_censored_exposure.R 00_censoring_policy.R \
         00_config.R 00_variable_dictionary.csv \
         01_validate_config.R 02_prepare_data.R 03_impute.R 04_fit_models.R \
         05_diagnostics.R 06_posterior_summary.R 07_posterior_prediction.R \
         08_publication_results.R 09_check_mo_parameter_columns.R \
         10_publication_mo_results.R 11_check_imputation_stability.R \
         12_export_draws.R fit_single_imputation.R run_all.R \
         99_clean_fitting_results.sh 99_cleanall.sh; do
  [[ -f "${ROOT}/${f}" ]] && cp "${ROOT}/${f}" "${PROJ}/${f}"
done

# The arm's generated config replaces the root one wholesale, as the repo's
# example/test pattern requires.
cp "${CFG_DIR}/00_config.R"                 "${PROJ}/00_config.R"
cp "${CFG_DIR}/00_variable_dictionary.csv"  "${PROJ}/00_variable_dictionary.csv"

if [[ "$PILOT" == "1" ]]; then
  # Reduce ONLY m, to exactly one full wave, and stop the stability loop from
  # extending it. Everything else stays at the real configuration.
  WAVE="$(Rscript -e 'source("'"${HERE}"'/00_contrast_spec.R"); cat(CS_FIT_WORKERS)')"
  cat >> "${PROJ}/00_config.R" <<EOF

## >>> TIMED FULL-WAVE PILOT -- appended by 04_run_arm.sh, not part of the spec
analysis_spec\$imputation\$m <- ${WAVE}L
analysis_spec\$mi_stability\$auto_increment <- FALSE
## <<< PILOT
EOF
fi

{
  echo "==========================================================="
  echo "CONTRAST SERIES -- ${ARM} x ${DOMAIN}   [$(date '+%F %T')]"
  echo "  mode:    $( [[ "$PILOT" == "1" ]] && echo "TIMED FULL-WAVE PILOT (m = one wave)" || echo "real run (m = 30)" )"
  echo "  project: ${PROJ}"
  echo "  data:    ${ARMS_DIR}/data_${ARM}.rds"
  echo "  engine:  $(cd "$ROOT" && git rev-parse --short HEAD 2>/dev/null || echo '(not a git checkout)')"
  echo "==========================================================="
} > "$LOG"

T0=$(date +%s)
( cd "$PROJ" && Rscript run_all.R ) >> "$LOG" 2>&1 &
RPID=$!
printf '%s\n' "$RPID" > "${WORK_DIR}/logs/${TAG}_${STAMP}.pid"   # the WORKER pid
wait "$RPID"; rc=$?
T1=$(date +%s)

{
  echo ""
  echo "[$(date '+%F %T')] finished rc=${rc}  elapsed $((T1-T0)) s"
  if [[ "$PILOT" == "1" ]]; then
    echo ""
    echo "FULL-WAVE PILOT RESULT"
    echo "  one wave (m = ${WAVE:-?}) took $((T1-T0)) s."
    echo "  Extrapolate with care and state the assumption: m = 30 is 30/${WAVE:-?} waves"
    echo "  per arm x domain, over 15 arm x domain combinations."
    echo "  Imputation DOES scale roughly linearly in m (it produces m datasets),"
    echo "  so do not treat it as a fixed cost. Fitting scales by WAVES, and a wave"
    echo "  costs more than one fit because the workers contend -- see the header."
  fi
} >> "$LOG"
exit $rc
