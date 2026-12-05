#!/usr/bin/env python3
"""The identity gates of work package S2.11 on real builds (the Bench, `sesa build`, four threads, PSI on, --keep true): the container built from a FASTA against the container built from the cleaned text, at 10^6, 10^7 and 10^8 symbols.

  run_s211_identity.py <bench build directory> <data directory (data/NAME.txt, data/NAME.VARIANT.fa)> <work directory> <out file> [case ...]

A case is NAME or NAME:VARIANT[,VARIANT...] (default: dna_1m:fa60,fa70,fa80,lower,crlf,blank dna_10m:fa60,lower,crlf rep_10m:fa60 prot_1m dna_100m:fa60). For every NAME the text container is built (and its SHA-256 compared with the reference hash of the head's builder
where the brief names one: dna_10m, rep_10m, prot_1m, dna_100m); for every variant the FASTA is built without the record table (`--no-record-table`: the container must be, the whole file, the text container: SHA-256 equal) and with it (ruling 8: ruling8_compare.py, which reads
both containers by the layout of ADR-003 / ADR-005 7.2.2 and nothing else); for dna_10m:fa60 also through a stream (`--stream true --chunk 4093`: with the table the container must be that of the file). Each line of the out file is one check; the last line is the verdict.
The phase timers of every FASTA build (scan, pack, total, the fraction of PH0, RssAnon) are written as `#timing` lines."""
import hashlib
import os
import shutil
import subprocess
import sys
import time

REFERENCE = {
    "dna_10m": "21718e29fe670d499912bb8d0ab2f823c2357174c9307d8143a44a5d9de60026",
    "rep_10m": "924545d61c412898f0bae579ff20e76798c459afe7317c1aae3a7b20523c9021",
    "prot_1m": "e48fc4ce430b7e0975d94e2e870cd8cfebc4b06b26c4345dac2c266e4b4491d5",
    "dna_100m": "d6717e642c1b1a1e51118b1d3c91154f0f1a61fcac89eb150b728c52b719b916",
    "dna_500m": "ab8da4b17cbf71226784d6214cd1707a03073fdbc33531c4f33e5c8358c6cfed",
}
DEFAULT = ["dna_1m:fa60,fa70,fa80,lower,crlf,blank", "dna_10m:fa60,lower,crlf", "rep_10m:fa60", "prot_1m", "dna_100m:fa60"]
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
    bench, data, work, out = sys.argv[1:5]
    cases = sys.argv[5:] or DEFAULT
    env = dict(os.environ, DOTNET_CLI_TELEMETRY_OPTOUT="1", DOTNET_NOLOGO="1")  # dotnet is on the PATH of the caller
    dll = os.path.join(bench, "SuffixTree.Esa.Bench.dll")
    os.makedirs(work, exist_ok=True)
    log = open(out, "w")
    failures = []

    def say(line):
        print(line, flush=True)
        log.write(line + "\n")
        log.flush()

    def build(label, input_path, extra):
        shutil.rmtree(work, ignore_errors=True)
        os.makedirs(work)
        t = time.time()
        p = subprocess.run(["dotnet", dll, "sesa", "build", "--input", input_path, "--work", work, "--threads", "4", "--keep", "true", "--label", label] + extra, env=env, capture_output=True, text=True)
        if p.returncode != 0:
            say("FAIL  %s: the build failed (%d): %s" % (label, p.returncode, (p.stdout + p.stderr)[-400:]))
            failures.append(label)
            return None, {}
        rows = {}
        for line in p.stdout.splitlines():
            f = line.split("\t")
            if len(f) >= 4 and f[0] == "R" and f[1] == "sesa":
                rows[f[2]] = f[3]
        say("#timing %s: wall %.1f s, total %s, scan %s, pack %s, ph0 fraction %s, rssanon_peak_mb %s" % (label, time.time() - t, rows.get("total_s"), rows.get("scan_s"), rows.get("pack_s"), rows.get("ph0_fraction"), rows.get("rssanon_peak_mb")))
        return os.path.join(work, "out.sesa"), rows

    for spec in cases:
        name, _, variants = spec.partition(":")
        text = os.path.join(data, "data", name + ".txt")
        saved = os.path.join(work + "_text", "out.sesa")
        os.makedirs(work + "_text", exist_ok=True)
        container, _ = build(name + " text", text, [])
        if container is None:
            continue
        shutil.move(container, saved)
        digest = sha(saved)
        ref = REFERENCE.get(name)
        if ref is not None:
            ok = digest == ref
            say("%s  %s text: SHA-256 %s %s the reference of the head's builder" % ("ok   " if ok else "FAIL ", name, digest, "equals" if ok else "DIFFERS FROM"))
            if not ok:
                failures.append(name + " text")
        else:
            say("ok     %s text: SHA-256 %s (no reference hash in the brief: the first build is the reference)" % (name, digest))
        for variant in [v for v in variants.split(",") if v]:
            fa = os.path.join(data, "data", "%s.%s.fa" % (name, variant))
            reference = saved
            if variant == "nrec":
                continue
            c, _ = build("%s %s no-record-table" % (name, variant), fa, ["--format", "fasta", "--no-record-table"])
            if c is not None:
                d = sha(c)
                ok = d == digest
                say("%s  %s %s without the record table: SHA-256 %s the text container" % ("ok   " if ok else "FAIL ", name, variant, "equals" if ok else "DIFFERS FROM"))
                if not ok:
                    failures.append("%s %s no table" % (name, variant))
            c, _ = build("%s %s with the record table" % (name, variant), fa, ["--format", "fasta"])
            if c is not None:
                tabled = os.path.join(work + "_text", "tabled.sesa")  # outside the work directory: every build empties that one
                shutil.move(c, tabled)
                p = subprocess.run([sys.executable, os.path.join(HERE, "ruling8_compare.py"), reference, tabled], capture_output=True, text=True)
                ok = p.returncode == 0 and "RESULT: PASS" in p.stdout
                say("%s  %s %s with the record table: ruling 8 (ruling8_compare.py: %d checks)" % ("ok   " if ok else "FAIL ", name, variant, p.stdout.count("\nok") + (1 if p.stdout.startswith("ok") else 0)))
                if not ok:
                    failures.append("%s %s ruling 8" % (name, variant))
                    say(p.stdout[-1500:])
                if name == "dna_10m" and variant == "fa60":
                    s, _ = build("%s %s stream in pieces of 4093 bytes" % (name, variant), fa, ["--format", "fasta", "--stream", "true", "--chunk", "4093"])
                    if s is not None:
                        same = sha(s) == sha(tabled)
                        say("%s  %s %s through a stream in pieces of 4093 bytes: the container is that of the file (with the record table)" % ("ok   " if same else "FAIL ", name, variant))
                        if not same:
                            failures.append("%s stream" % name)
                os.remove(tabled)
        shutil.rmtree(work + "_text", ignore_errors=True)
    shutil.rmtree(work, ignore_errors=True)
    say("RESULT: " + ("FAIL: " + "; ".join(failures) if failures else "PASS"))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
