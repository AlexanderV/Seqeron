#!/usr/bin/env bash
# Runs inside the image: writes the inputs, runs every case, records the versions. The output directory /work/out belongs to the host user afterwards.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
mkdir -p /work/out
python3 /work/make_inputs.py /tmp/cases.jsonl
python3 /work/run_cases.py /tmp/cases.jsonl /work/out/results.jsonl --bin /opt/bin
{
  cat /opt/src/pins.sha256
  sha256sum /opt/bin/*
  gcc --version | head -1
  java -version 2>&1 | head -1
  uname -m
} > /work/out/versions.txt
chown -R "${HOST_UID:-0}:${HOST_GID:-0}" /work/out
