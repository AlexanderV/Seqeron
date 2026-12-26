#!/usr/bin/env python3
"""Fail-fast pre-flight and network-free self-test of the package (runs in the image, `docker run --network none`): the program is BLAST+ 2.12.0, python3 is recent, the disk has room, the driver writes and reads its state,
and the scan of six small ranges (boundaries of the table included) gives exactly what the audit machine measured (inputs/selftest_expected.json). Exit code 0 only when every check passed; nothing is scanned otherwise."""
import json
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import scan_lib  # noqa: E402  (the driver; it keeps only PATH and LC_ALL in the environment of the reference program)


def fail(msg):
    print("PREFLIGHT FAILED: " + msg, flush=True)
    sys.exit(2)


def main():
    if sys.version_info < (3, 8):
        fail("python3 >= 3.8 needed, found %s" % sys.version)
    out = subprocess.run(["blastp", "-version"], capture_output=True, text=True, env=scan_lib.PROGRAM_ENV)
    if out.returncode != 0 or "blastp: 2.12.0+" not in out.stdout:
        fail("blastp 2.12.0+ not found: %r %r" % (out.stdout[:200], out.stderr[:200]))
    free = shutil.disk_usage(HERE).free
    if free < 2 * 1024 ** 3:
        fail("less than 2 GiB free in the work directory (%d bytes)" % free)
    probe = os.path.join(HERE, "out")
    os.makedirs(probe, exist_ok=True)
    with open(os.path.join(probe, "preflight.tmp"), "w") as f:
        f.write("ok")
    os.remove(os.path.join(probe, "preflight.tmp"))
    jobs = scan_lib.read_jobs(os.path.join(HERE, "inputs", "jobs.tsv"))
    if len(jobs) < 30000 or jobs[0][0] != "A":
        fail("inputs/jobs.tsv is not the job list of the package (%d jobs)" % len(jobs))
    expected = json.load(open(os.path.join(HERE, "inputs", "selftest_expected.json")))
    bad = 0
    for key, want in expected.items():
        prefix, digits, a, b = key.split("_")
        got = scan_lib.scan_range(prefix, int(digits), int(a), int(b))
        if got != want:
            bad += 1
            print("SELFTEST DIFFERENCE %s: got %s want %s" % (key, got, want), flush=True)
        else:
            print("selftest ok %s (%d runs)" % (key, len(got)), flush=True)
    if bad:
        fail("%d of %d self-test ranges differ from the audit machine: this is not the reference program (or its inputs changed)" % (bad, len(expected)))
    print("PREFLIGHT OK: blastp 2.12.0+, %d jobs, %d self-test ranges equal" % (len(jobs), len(expected)), flush=True)


if __name__ == "__main__":
    main()
