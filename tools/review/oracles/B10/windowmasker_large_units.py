#!/usr/bin/env python3
"""Differential check of the WindowMasker counts pipeline for units 13..16 and -smem up to 4096 against the
installed windowmasker (BLAST+ 2.12.0): -mk_counts in four formats, -convert of the optimised formats into four
formats, -ustat masking, the hash parameters chosen for large -smem (key length up to 29 bits), and unit-16 tables
whose offset + key length is 32 bits (F4150). --huge adds keys of 30 and 31 bits: run nothing else beside it (tables of
4 and 8 GiB, peak 8.5 GiB per process, one process at a time; files up to 9.2 GB in the work dir).
usage: windowmasker_large_units.py <harness.dll> <empty work dir> [--huge | --huge-only]"""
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


def corpus(path, tail):
    rng = random.Random(7)
    repeat = "".join(rng.choice("ACGT") for _ in range(300))
    with open(path, "w") as out:
        for i in range(6):
            s = "".join(rng.choice("ACGT") for _ in range(3000)) + repeat * (i + 1) + tail
            out.write(f">s{i}\n{s}\n")


def offset_corpus(path, quad):
    """Units differing only in bits that every offset below 32 - k drops, so the writer picks roff = 32 - k."""
    r = random.Random(5)
    body = lambda n: "".join(r.choice("ACGT") for _ in range(n))
    mid = body(14)
    units = ["A" + mid + "A", "G" + mid + "A"] + (["C" + mid + "A", "A" + mid + "C"] if quad else [])
    with open(path, "w") as out:
        out.write(">s0\n" + body(600) + "\n>s1\n" + "N".join(u for u in units for _ in range(3)) + "\n")


corpus("g.fa", "CAG" * 100)
corpus("nocag.fa", "")  # no colliding units at 31 key bits, so the file has 1 collision bit and can be read
offset_corpus("pair.fa", False)
offset_corpus("quad.fa", True)
huge_only = "--huge-only" in sys.argv
huge = huge_only or "--huge" in sys.argv

FORMATS = ("ascii", "binary", "oascii", "obinary")
checks = failures = 0


def check(label, ok):
    global checks, failures
    checks += 1
    failures += not ok
    print(("ok   " if ok else "FAIL ") + label, flush=True)


def parameters(path):
    """(M, k, roff, bc) of an optimised counts file."""
    with open(path, "rb") as f:
        head = f.read(4096)
    if head[:4] == (3).to_bytes(4, "little"):
        at = 8 + int.from_bytes(head[4:8], "little")
        return tuple(int.from_bytes(head[at + 4 * i:at + 4 * i + 4], "little") for i in (2, 3, 4, 5))
    lines = head[head.index(b"\nAAAA\n") + 6:].split(b"\n")
    return tuple(int(x) for x in lines[1].split())


def masked(fa, counts):
    return run("windowmasker", "-ustat", counts, "-in", fa).strip() == ours("mask", fa, counts)


def mk(fa, unit, smem, fmt, out):
    run("windowmasker", "-mk_counts", "-in", fa, "-unit", str(unit), "-smem", str(smem), "-sformat", fmt, "-out", out)
    m, k, roff, bc = parameters(out)
    check(f"mk_counts {fa} unit {unit} smem {smem} {fmt} (M={m} k={k} roff={roff} bc={bc}, {os.path.getsize(out)} bytes)",
          ours("mk", fa, str(unit), str(smem), fmt) == sha(out))
    return k, roff, bc


if not huge_only:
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

    large = [(14, 2048), (15, 2048), (15, 4096), (16, 2048), (16, 4096)]
    for unit, smem in large:
        for fmt in ("oascii", "obinary"):
            mk("g.fa", unit, smem, fmt, "big")
            if smem == 4096:
                check(f"ustat unit {unit} smem {smem} {fmt}", masked("g.fa", "big"))
            os.remove("big")

    # roff + k = 32 (the toolkit shifts a 32-bit unit by 32): pair at the default -smem, quad with collision buckets.
    for fa, smem in (("pair.fa", 512), ("quad.fa", 129)):
        for src in ("oascii", "obinary"):
            k, roff, _ = mk(fa, 16, smem, src, "big")
            check(f"{fa} has offset + key = 32", k + roff == 32)
            check(f"ustat {fa} smem {smem} {src}", masked(fa, "big"))
            for fmt in ("ascii", "binary"):
                run("windowmasker", "-convert", "-in", "big", "-sformat", fmt, "-out", "conv")
                check(f"convert {fa} {src} -> {fmt}", ours("convert", fa, "big", "512", fmt) == sha("conv"))
            os.remove("big")

if huge:
    k, _, _ = mk("g.fa", 16, 4097, "obinary", "big")
    check("key of 30 bits", k == 30)
    check("ustat 30-bit obinary", masked("g.fa", "big"))
    os.remove("big")
    for fmt in ("obinary", "oascii"):
        k, _, bc = mk("nocag.fa", 16, 8192, fmt, "big")
        check(f"key of 31 bits, 1 collision bit ({fmt})", (k, bc) == (31, 1))
        check(f"ustat 31-bit {fmt}", masked("nocag.fa", "big"))
        if fmt == "obinary":
            for out in ("ascii", "binary"):
                run("windowmasker", "-convert", "-in", "big", "-sformat", out, "-out", "conv")
                check(f"convert 31-bit obinary -> {out}", ours("convert", "nocag.fa", "big", "512", out) == sha("conv"))
            # 31 bits -> 31 bits: the toolkit holds both 8 GiB tables (about 13.5 GiB resident: give a 16 GB machine some
            # swap), ours releases the input first. The tool's output goes through a pipe, so no second 9 GB file.
            os.environ["DOTNET_TieredCompilation"] = "0"
            for out in ("obinary", "oascii"):
                os.mkfifo("pipe")
                real = subprocess.Popen(("sha256sum", "pipe"), stdout=subprocess.PIPE, text=True)
                run("windowmasker", "-convert", "-in", "big", "-sformat", out, "-smem", "8192", "-out", "pipe")
                expected = real.communicate()[0].split()[0]
                os.remove("pipe")
                check(f"convert 31-bit obinary -> {out} at 31 bits", ours("convert", "nocag.fa", "big", "8192", out) == expected)
            del os.environ["DOTNET_TieredCompilation"]
        os.remove("big")
    # 31 key bits and 2 collision bits: the toolkit writes the file and its own reader rejects it, as ours does.
    k, _, bc = mk("g.fa", 16, 8200, "obinary", "big")
    real = subprocess.run(("windowmasker", "-ustat", "big", "-in", "g.fa"), capture_output=True, text=True)
    mine = subprocess.run(("dotnet", dll, "mask", "g.fa", "big"), capture_output=True, text=True)
    check("31 bits with 2 collision bits is rejected by both readers",
          (k, bc) == (31, 2) and real.returncode != 0 and mine.returncode != 0
          and "shift must be in [1, 32 - hash_key_size]" in real.stderr and "Shift must be in" in mine.stderr)
    os.remove("big")

print(f"{checks} checks, {failures} failures")
sys.exit(1 if failures else 0)
