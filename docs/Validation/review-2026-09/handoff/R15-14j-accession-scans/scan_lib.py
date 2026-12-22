"""The driver of the package: reads the job list, scans every number of a (prefix, digits) pair with the program (the functions of generate_blast_accession_table.py, copied into lib/ by run.sh) and keeps the segments of
the type in `out/state/PREFIX_DIGITS.json` (the file format `generate_blast_accession_table.py --merge-state` reads). The reference program gets an environment of PATH and LC_ALL only (no HOME, no MODE, no other name of the host)."""
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
# the environment of every program that is started (the children of the worker pool inherit os.environ): only these two names
os.environ.clear()
os.environ.update({"PATH": "/usr/local/bin:/usr/bin:/bin:/opt/ncbi-blast-2.12.0+/bin", "LC_ALL": "C"})
PROGRAM_ENV = dict(os.environ)

_spec = importlib.util.spec_from_file_location("acc", os.path.join(HERE, "lib", "generate_blast_accession_table.py"))
acc = importlib.util.module_from_spec(_spec)
sys.modules["acc"] = acc  # the worker processes pickle the functions of the module by its name
_spec.loader.exec_module(acc)


def read_jobs(path):
    rows = [line.rstrip("\n").split("\t") for line in open(path)][1:]
    return [(g, p, int(d)) for g, p, d in rows if g]


def scan_range(prefix, digits, start, stop):
    """the segments [first number, type] of the numbers start .. stop - 1 (one program call per 25 000 numbers)"""
    segs, prev = [], None
    for lo in range(start, stop, 25000):
        for v, t in acc._scan_job((prefix, digits, lo, min(stop, lo + 25000))):
            if t != prev:
                segs.append([v, t])
                prev = t
    return segs


def scan_job(pool, prefix, digits):
    return [[a, b] for a, b in acc.scan_prefix(pool, prefix, digits)]


def state_path(out, prefix, digits):
    return os.path.join(out, "state", "%s_%d.json" % (prefix, digits))


def write_state(path, segs):
    tmp = path + ".part"
    with open(tmp, "w") as f:
        json.dump(segs, f)
    os.replace(tmp, path)
