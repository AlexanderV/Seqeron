"""Deterministic synthetic profiles shared by the oracle generators and the C# tests (R5-A7).
beta(cpg, s) = ((fnv1a32(cpg + "|" + s) * 2654435761) mod 2^32) / 2^32  -- exact in double arithmetic."""
import csv, gzip, os

def fnv1a(s: str) -> int:
    h = 2166136261
    for b in s.encode("ascii"):
        h ^= b
        h = (h * 16777619) & 0xFFFFFFFF
    return h

def beta(cpg: str, s: int) -> float:
    return ((fnv1a(f"{cpg}|{s}") * 2654435761) & 0xFFFFFFFF) / 4294967296.0

def read_clock_tables(path):
    t = {}
    for r in csv.reader(l for l in open(path, encoding="ascii") if not l.startswith("#")):
        if r[0] == "clock":
            continue
        t.setdefault(r[0], {})[r[1]] = float(r[2])
    return t

def read_medians(path):
    return {r[0]: float(r[1]) for r in csv.reader(l for l in open(path) if not l.startswith("#")) if r[0] != "Probe_ID"}

# missing-CpG rule of the "miss" cases: absent when h % 4 == 0, NaN when h % 4 == 1
def miss_kind(cpg: str) -> str:
    m = fnv1a(cpg) % 4
    return "absent" if m == 0 else ("nan" if m == 1 else "present")
