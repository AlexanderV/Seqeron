#!/usr/bin/env python3
"""Runs the exhaustive type scans of inputs/jobs.tsv inside the image. Resumable: a pair with a state file is skipped. Settings (environment names of this package only):
  ACCSCAN_GROUPS=A,B,C,D,E   the job groups to run (A 1+5 letters/digits, B 2+6, C 3+5, D 3+7 with head C, E 3+7 with another head); default A,B,C,D
  ACCSCAN_SHARD=K/N          this machine takes the jobs whose number is K modulo N (several machines or containers share the list); default 0/1
  ACCSCAN_MAX_HOURS=H        stop after the job that is running when H hours have passed (default: no limit)
  ACCSCAN_LIMIT=N            at most N jobs (a trial run)
Writes out/state/PREFIX_DIGITS.json (segments [first number, type]) and out/progress.tsv (job, seconds, number of segments)."""
import os
import sys
import time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
SETTINGS = {k: os.environ.get(k, "") for k in ("ACCSCAN_GROUPS", "ACCSCAN_SHARD", "ACCSCAN_MAX_HOURS", "ACCSCAN_LIMIT", "ACCSCAN_OUT")}
sys.path.insert(0, HERE)
import scan_lib  # noqa: E402  (clears the environment: the settings were read above)


def main():
    groups = (SETTINGS["ACCSCAN_GROUPS"] or "A,B,C,D").split(",")
    k, n = (int(x) for x in (SETTINGS["ACCSCAN_SHARD"] or "0/1").split("/"))
    limit = int(SETTINGS["ACCSCAN_LIMIT"] or 0)
    max_hours = float(SETTINGS["ACCSCAN_MAX_HOURS"] or 0)
    out = SETTINGS["ACCSCAN_OUT"] or os.path.join(HERE, "out")
    os.makedirs(os.path.join(out, "state"), exist_ok=True)
    jobs = [j for i, j in enumerate(scan_lib.read_jobs(os.path.join(HERE, "inputs", "jobs.tsv"))) if i % n == k and j[0] in groups]
    started, done = time.time(), 0
    with Pool(4) as pool, open(os.path.join(out, "progress.tsv"), "a") as log:
        for g, p, d in jobs:
            path = scan_lib.state_path(out, p, d)
            if os.path.exists(path):
                continue
            t0 = time.time()
            segs = scan_lib.scan_job(pool, p, d)
            scan_lib.write_state(path, segs)
            log.write("%s\t%s\t%d\t%.0f\t%d\n" % (g, p, d, time.time() - t0, len(segs)))
            log.flush()
            print("scanned %s %s %d: %d segments, %.0f s" % (g, p, d, len(segs), time.time() - t0), flush=True)
            done += 1
            if limit and done >= limit:
                break
            if max_hours and time.time() - started > max_hours * 3600:
                print("ACCSCAN_MAX_HOURS reached: stopping after this job (run again to continue)", flush=True)
                break
    left = sum(1 for g, p, d in jobs if not os.path.exists(scan_lib.state_path(out, p, d)))
    print("jobs of this shard left: %d" % left, flush=True)


if __name__ == "__main__":
    main()
