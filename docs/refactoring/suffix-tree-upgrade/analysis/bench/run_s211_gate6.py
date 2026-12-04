#!/usr/bin/env python3
"""Gate 6 of work package S2.11: the FASTA build at 5 x 10^8 symbols (60 columns, 3 records, made by gen_fasta.py from the text of 5 x 10^8 symbols) against the 5 x 10^8 container of the head's builder.

  run_s211_gate6.py <bench build directory> <FASTA file> <work directory> <out file>

Three builds (four threads, PSI on, `--keep true`), the output of each deleted before the next (a container of this size is 6.6 GB):
  1. `--format fasta --no-record-table`: the SHA-256 of the whole container must be that of the head's builder (the container of the text file: the reference below);
  2. `--format fasta` (the record table): ruling 8 against the container of build 1 (ruling8_compare.py), which is the text container by 1;
  3. `--format fasta --no-record-table --stream true --chunk 1048576`: the file is read as a stream, spooled to a file of the work directory and built as text: SHA-256 equal to the reference.
Every build must keep RssAnon at or under 320 MB (the gate A1: the Bench's verdict `Within`); the timers and the RssAnon of every build are written as `#timing` lines; the last line of the out file is the verdict."""
import hashlib
import os
import shutil
import subprocess
import sys
import time

REFERENCE = "ab8da4b17cbf71226784d6214cd1707a03073fdbc33531c4f33e5c8358c6cfed"
HERE = os.path.dirname(os.path.abspath(__file__))


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(1 << 24)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def main():
    bench, fasta, work, out = sys.argv[1:5]
    dll = os.path.join(bench, "SuffixTree.Esa.Bench.dll")
    env = dict(os.environ, DOTNET_CLI_TELEMETRY_OPTOUT="1", DOTNET_NOLOGO="1")
    log = open(out, "w")
    failures = []

    def say(line):
        print(line, flush=True)
        log.write(line + "\n")
        log.flush()

    def build(label, extra):
        shutil.rmtree(work, ignore_errors=True)
        os.makedirs(work)
        t = time.time()
        p = subprocess.run(["dotnet", dll, "sesa", "build", "--input", fasta, "--work", work, "--threads", "4", "--keep", "true", "--label", label, "--format", "fasta"] + extra, env=env, capture_output=True, text=True)
        rows = {}
        verdict = ""
        for line in p.stdout.splitlines():
            f = line.split("\t")
            if len(f) >= 4 and f[0] == "R" and f[1] == "sesa":
                rows[f[2]] = f[3]
                if f[2] == "rssanon_peak_mb":
                    verdict = line
        if p.returncode != 0:
            say("FAIL  %s: the build failed (%d): %s" % (label, p.returncode, (p.stdout + p.stderr)[-400:]))
            failures.append(label)
            return None
        peak = float(rows.get("rssanon_peak_mb", "nan"))
        within = peak <= 320.0 and "Within" in verdict
        say("%s  %s: RssAnon peak %.1f MB (the gate A1: at most 320 MB; the Bench's verdict is in: %s)" % ("ok   " if within else "FAIL ", label, peak, "Within" in verdict))
        if not within:
            failures.append(label + " A1")
        say("#timing %s: wall %.1f s, total %s, scan %s, pack %s, ph0 fraction %s, rssanon ph0/ph1/ph23/ph45/ph6 %s/%s/%s/%s/%s MB, scratch_peak %s, spool_bytes %s, file_size %s" % (
            label, time.time() - t, rows.get("total_s"), rows.get("scan_s"), rows.get("pack_s"), rows.get("ph0_fraction"), rows.get("rssanon_ph0_mb"), rows.get("rssanon_ph1_mb"), rows.get("rssanon_ph23_mb"), rows.get("rssanon_ph45_mb"),
            rows.get("rssanon_ph6_mb"), rows.get("scratch_peak"), rows.get("spool_bytes"), rows.get("file_size")))
        return os.path.join(work, "out.sesa")

    saved = os.path.join(work + "_keep", "plain.sesa")
    os.makedirs(os.path.dirname(saved), exist_ok=True)
    c = build("5e8 fasta no-record-table", ["--no-record-table"])
    if c is not None:
        d = sha(c)
        ok = d == REFERENCE
        say("%s  5e8 fasta without the record table: SHA-256 %s %s the 5 x 10^8 container of the head's builder" % ("ok   " if ok else "FAIL ", d, "equals" if ok else "DIFFERS FROM"))
        if not ok:
            failures.append("5e8 no table")
        shutil.move(c, saved)
    c = build("5e8 fasta with the record table", [])
    if c is not None and os.path.exists(saved):
        p = subprocess.run([sys.executable, os.path.join(HERE, "ruling8_compare.py"), saved, c], capture_output=True, text=True)
        ok = p.returncode == 0 and "RESULT: PASS" in p.stdout
        say("%s  5e8 fasta with the record table: ruling 8 against the container of the head's builder (ruling8_compare.py)" % ("ok   " if ok else "FAIL "))
        for line in p.stdout.splitlines():
            if line.startswith("ok") or line.startswith("FAIL"):
                say("      " + line)
        if not ok:
            failures.append("5e8 ruling 8")
    shutil.rmtree(work, ignore_errors=True)
    if os.path.exists(saved):
        os.remove(saved)
    c = build("5e8 fasta stream no-record-table", ["--no-record-table", "--stream", "true", "--chunk", "1048576"])
    if c is not None:
        d = sha(c)
        ok = d == REFERENCE
        say("%s  5e8 fasta through a stream without the record table: SHA-256 %s %s the reference" % ("ok   " if ok else "FAIL ", d, "equals" if ok else "DIFFERS FROM"))
        if not ok:
            failures.append("5e8 stream")
    shutil.rmtree(work, ignore_errors=True)
    shutil.rmtree(os.path.dirname(saved), ignore_errors=True)
    say("RESULT: " + ("FAIL: " + "; ".join(failures) if failures else "PASS"))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
