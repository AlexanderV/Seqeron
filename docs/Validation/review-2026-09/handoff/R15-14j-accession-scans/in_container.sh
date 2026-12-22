#!/usr/bin/env bash
# Runs inside the image (started by run.sh): the pre-flight (fails fast), then the scans. Whatever happens, out/ stays readable (state files are written one pair at a time).
#   ACCSCAN_PREFLIGHT_ONLY=1   only the pre-flight / self-test
set -uo pipefail
cd /work
mkdir -p out/state
python3 -I preflight.py 2>&1 | tee out/preflight.log
if [ "${PIPESTATUS[0]}" -ne 0 ]; then echo "pre-flight failed: nothing was scanned" | tee -a out/preflight.log; exit 2; fi
[ "${ACCSCAN_PREFLIGHT_ONLY:-0}" = 1 ] && exit 0
python3 scan_all.py 2>&1 | tee -a out/run_console.log
if [ -n "${ACCSCAN_UID:-}" ]; then chown -R "$ACCSCAN_UID:${ACCSCAN_GID:-$ACCSCAN_UID}" out 2> /dev/null || true; fi
