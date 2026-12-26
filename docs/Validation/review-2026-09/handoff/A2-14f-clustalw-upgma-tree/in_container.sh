#!/usr/bin/env bash
# Diagnostic by design: never aborts; every failure leaves its trace in ./out.
cd /work
{ echo "date: $(date -u)"; echo "uname -m: $(uname -m)"; echo "base: $(grep PRETTY /etc/os-release)"; echo "binaries:"; cat /opt/cw/binaries.sha256; ls /opt/cw; } > out/ENV.txt
cp /opt/cw/build_*.log /opt/cw/fetch_src.sha256 out/ 2>/dev/null
if [ ! -x /opt/cw/clustalw_O0 ]; then
  echo "CLUSTALW O0 BUILD FAILED - see out/build_O0.log" | tee out/run.log
else
  PROBE=""; [ -x /opt/cw/clustalw_O2 ] && PROBE="--probe-bin /opt/cw/clustalw_O2"
  python3 -I run_cases.py --bin /opt/cw/clustalw_O0 $PROBE 2>&1 | tee out/run.log
fi
chown -R "${HOST_UID:-0}:${HOST_GID:-0}" out 2>/dev/null || true
exit 0
