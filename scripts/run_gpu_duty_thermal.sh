#!/bin/bash
# Thermal-guarded GPU/CPU runner for the gene-correlation recomputation.
# Rules:
#  - wait before start until Tctl < 65 C (max wait START_MAX_WAIT s)
#  - duty cycle: 1.2 s on / 3.0 s off (process SIGSTOP while resting)
#  - Tctl > 90 C: throttle (hold stopped, extended cool) until <= 85 C
#  - Tctl >= 95 C: SIGKILL (hard stop)
# Usage: run_gpu_duty_thermal.sh <logfile> <cmd...>
LOG="$1"; shift
TLOG="${LOG}.thermal.tsv"
ON="${DUTY_ON:-1.2}"
OFF="${DUTY_OFF:-3.0}"
START_MAX_C="${START_MAX_C:-65.0}"
START_MAX_WAIT="${START_MAX_WAIT:-1800}"
tctl() { sensors 2>/dev/null | awk '/Tctl:/{gsub(/[+°C]/,"",$2); print $2}' | head -1; }
echo -e "ts\tTctl_C\tmode" > "$TLOG"

# 1) start gate: wait for Tctl < 65 C
waited=0
while :; do
  t=$(tctl)
  if [ -n "$t" ] && awk -v t="$t" -v m="$START_MAX_C" 'BEGIN{exit !(t<m)}'; then
    echo -e "$(date +%FT%T%z)\t${t}\tstart_gate_ok(wait=${waited}s)" >> "$TLOG"
    break
  fi
  echo -e "$(date +%FT%T%z)\t${t:-NA}\twait_start_gate(wait=${waited}s)" >> "$TLOG"
  if [ "$waited" -ge "$START_MAX_WAIT" ]; then
    echo "START_GATE_TIMEOUT Tctl=${t:-NA} >= ${START_MAX_C}C after ${waited}s" | tee -a "$TLOG"
    exit 3
  fi
  sleep 5
  waited=$((waited+5))
done

t0=$(date +%s)
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
  taskset -c 0,1 "$@" > "$LOG" 2>&1 &
pid=$!
kill -STOP "$pid" 2>/dev/null
max=0
mode="normal"
while :; do
  st=$(awk '{print $3}' /proc/$pid/stat 2>/dev/null)
  if [ -z "$st" ] || [ "$st" = "Z" ]; then break; fi
  kill -CONT "$pid" 2>/dev/null
  sleep "$ON"
  st=$(awk '{print $3}' /proc/$pid/stat 2>/dev/null)
  if [ -z "$st" ] || [ "$st" = "Z" ]; then break; fi
  kill -STOP "$pid" 2>/dev/null
  t=$(tctl)
  if [ -n "$t" ]; then
    if awk -v t="$t" -v m="$max" 'BEGIN{exit !(t>m)}'; then max=$t; fi
    if awk -v t="$t" 'BEGIN{exit !(t>=95.0)}'; then
      echo -e "$(date +%FT%T%z)\t${t}\tHARD_STOP>=95C" >> "$TLOG"
      kill -KILL "$pid" 2>/dev/null
      mode="hard_stop"
      break
    elif awk -v t="$t" 'BEGIN{exit !(t>90.0)}'; then
      mode="throttle>90C"
      echo -e "$(date +%FT%T%z)\t${t}\t${mode}" >> "$TLOG"
      # hold stopped until <=85 C (max 60 s), then continue with extended off
      for i in $(seq 1 30); do
        sleep 2
        tt=$(tctl)
        if [ -n "$tt" ] && awk -v x="$tt" 'BEGIN{exit !(x<=85.0)}'; then break; fi
      done
      sleep 3.0
      continue
    elif awk -v t="$t" 'BEGIN{exit !(t>=85.0)}'; then
      mode="cool>=85C"
      echo -e "$(date +%FT%T%z)\t${t}\t${mode}" >> "$TLOG"
      sleep 4.0
      continue
    else
      mode="normal"
      echo -e "$(date +%FT%T%z)\t${t}\t${mode}" >> "$TLOG"
      sleep "$OFF"
    fi
  else
    sleep "$OFF"
  fi
done
wait "$pid"; rc=$?
t1=$(date +%s)
echo -e "$(date +%FT%T%z)\t$(tctl)\tend" >> "$TLOG"
echo "RC=$rc MAX_TCTL=$max WALL=$((t1-t0))s MODE=$mode" | tee -a "$TLOG"
exit $rc
