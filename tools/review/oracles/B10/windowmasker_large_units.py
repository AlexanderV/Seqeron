#!/usr/bin/env python3
"""Differential check of the WindowMasker counts pipeline for units 13..16 and -smem up to 4096 against the
installed windowmasker (BLAST+ 2.12.0): -mk_counts in four formats, -convert of the optimised formats into four
formats, -ustat masking, and the hash parameters chosen for large -smem (key length up to 29 bits; 30 with --huge).
usage: windowmasker_large_units.py <harness.dll> <empty work dir> [--huge]"""
import hashlib, os, random, subprocess, sys

dll, work = sys.argv[1], sys.argv[2]
os.chdir(work)


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def run(*a):
    return subprocess.run(a, check=True, capture_output=True, text=True).stdout


def ours(*a):
    return run("dotnet", dll, *a).strip()


rng = random.Random(7)
rep = "".join(rng.choice("ACGT") for _ in range(300))
with open("g.fa", "w") as out:
    for i in range(6):
        s = "".join(rng.choice("ACGT") for _ in range(3000)) + rep * (i + 1) + "CAG" * 100
        out.write(f">s{i}\n{s}\n")

FORMATS = ("ascii", "binary", "oascii", "obinary")
checks = failures = 0


def check(label, ok):
    global checks, failures
    checks += 1
    failures += not ok
    print(("ok   " if ok else "FAIL ") + label, flush=True)


for unit in (13, 14, 15, 16):
    for fmt in FORMATS:
        run("windowmasker", "-mk_counts", "-in", "g.fa", "-unit", str(unit), "-sformat", fmt, "-out", f"u{unit}.{fmt}")
        check(f"mk_counts unit {unit} {fmt}", ours("mk", "g.fa", str(unit), "512", fmt) == sha(f"u{unit}.{fmt}"))
    for src in ("oascii", "obinary"):
        for fmt in FORMATS:
            run("windowmasker", "-convert", "-in", f"u{unit}.{src}", "-sformat", fmt, "-out", "conv")
            check(f"convert unit {unit} {src} -> {fmt}", ours("convert", "g.fa", f"u{unit}.{src}", "512", fmt) == sha("conv"))
    for src in FORMATS:
        real = run("windowmasker", "-ustat", f"u{unit}.{src}", "-in", "g.fa").strip()
        mine = ours("mask", "g.fa", f"u{unit}.{src}")
        check(f"ustat unit {unit} {src} ({real.count(' - ')} intervals)", real == mine)
    for fmt in FORMATS:
        os.remove(f"u{unit}.{fmt}")

large = [(14, 2048), (15, 2048), (15, 4096), (16, 2048), (16, 4096), (16, 66048)]
if "--huge" in sys.argv:
    large.append((16, 8192))
for unit, smem in large:
    for fmt in ("oascii", "obinary"):
        if smem == 8192 and fmt == "oascii":
            continue
        run("windowmasker", "-mk_counts", "-in", "g.fa", "-unit", str(unit), "-smem", str(smem), "-sformat", fmt, "-out", "big")
        with open("big", "rb") as f:
            head = f.read(600)
        check(f"mk_counts unit {unit} smem {smem} {fmt} {os.path.getsize('big')} bytes",
              ours("mk", "g.fa", str(unit), str(smem), fmt) == sha("big"))
        if smem == 4096:
            real = run("windowmasker", "-ustat", "big", "-in", "g.fa").strip()
            check(f"ustat unit {unit} smem {smem} {fmt}", real == ours("mask", "g.fa", "big"))
        os.remove("big")

print(f"{checks} checks, {failures} failures")
sys.exit(1 if failures else 0)
