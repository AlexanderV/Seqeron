#!/usr/bin/env python3
"""B09 WP114i: valgrind classification of the cases of the blastp oracles of generate_blastp_unified_oracle.py (and of generate_blastp_more_oracle.py / generate_blastp_identifier_oracle.py).
Re-runs selected cases of a `*_cases.tsv.gz` file with `blastp` under `valgrind --error-exitcode=9 -q` (the same makeblastdb + blastp command line as the generator, -db or -subject) and
classifies each: `clean` (no valgrind report, same stdout as the plain run), `refusal-clean` (the program refuses and valgrind reports no memory error: a rule, not undefined behaviour),
`crash` (the program ends with a signal under the plain run: a segmentation fault is a refusal, valgrind shows where), `valgrind-error` (a report is printed: the case is undefined behaviour of
the program and must be refused or removed), `output-differs` (valgrind-run stdout differs from the plain run), and for `-comp_based_stats <n>u` `ub-last-context`: every report is an invalid read of
4 bytes behind the array of query contexts (the block of BlastQueryInfoNew) = the proof of the undefined behaviour that the oracle of WP114i excludes (the output of the LAST query of such a run is undefined, the iterations before
it are the same under valgrind and plain).
Selection: every STEP-th case of the file (default 100) plus EVERY case that is refused by the program, refused by makeblastdb or listed with --cases.
Usage: python3 -I scripts/alignment/valgrind_blastp_more_oracle.py CASES.tsv.gz [STEP] [--cases 12,34] [--shard K/N] > classification.tsv        (needs BLAST+ 2.12.0 and valgrind; CASES is a relative path)
Writes only into a temporary directory; prints one row per case: case, group, status, classification, valgrind error count."""
import gzip
import importlib.util
import json
import os
import subprocess
import sys
import re
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("gen", os.path.join(HERE, "generate_blastp_more_oracle.py"))
gen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gen)

if len(sys.argv) > 1 and "identifier" in os.path.basename(sys.argv[1]):
    # the identifier oracle reads the output as bytes (latin-1: the entities of the titles decode to single Latin-1 characters)
    spec_id = importlib.util.spec_from_file_location("ident", os.path.join(HERE, "generate_blastp_identifier_oracle.py"))
    ident = importlib.util.module_from_spec(spec_id)
    spec_id.loader.exec_module(ident)
    gen.run_blastp = ident.run_blastp


VALGRIND_LINE = re.compile(r"^==\d+==")
VALGRIND_REPORT = re.compile(r"^==\d+== (Invalid (read|write|free)|Conditional jump|Use of uninitialised|Syscall param|Mismatched free|Source and destination overlap|Process terminating)", re.MULTILINE)




def is_last_context_read(stderr):
    """True when every valgrind report is `Invalid read of size 4 or 8` (the three fields query_length, eff_searchsp and length_adjustment of the context) inside the OpenMP region of Blast_RedoAlignmentCore_MT, `N bytes after a block of size 32 * contexts alloc'd` by BlastQueryInfoNew (N < 32:
    a field of the context after the last one of the array)"""
    reports = re.split(r"^==\d+== \n", stderr, flags=re.MULTILINE)
    reports = [x for x in reports if re.search(r"^==\d+== (Invalid|Conditional|Use of|Syscall|Mismatched|Source)", x, re.MULTILINE)]
    if not reports:
        return False
    for x in reports:
        if not re.search(r"Invalid read of size (4|8)\n", x) or "Blast_RedoAlignmentCore_MT" not in x or "BlastQueryInfoNew" not in x:
            return False
        m = re.search(r"is (\d+) bytes after a block of size (\d+) alloc'd", x)
        if m is None or int(m.group(1)) >= 32 or int(m.group(2)) % 32 != 0:
            return False
    return True


def defined_prefix_equal(a, b):
    """the iterations before the last one are byte-equal"""
    pa, pb = a.split("<Iteration>"), b.split("<Iteration>")
    return len(pa) == len(pb) and pa[:-1] == pb[:-1]


def parse_options(text):
    o = {}
    for part in text.split(";"):
        if not part:
            continue
        k, v = part.split("=", 1)
        o[k] = True if k in gen.FLAGS and v == "1" else v
    return o


def main():
    args = sys.argv[1:]
    if not args:
        raise SystemExit(__doc__)
    path = args[0]
    if os.path.isabs(path) or ".." in path.replace("\\", "/").split("/") or path.startswith("~"):
        raise SystemExit("refused: the cases path must be relative (no absolute path, no .., no ~)")
    step = 100
    extra = set()
    shard = (0, 1)
    i = 1
    while i < len(args):
        if args[i] == "--cases":
            extra = set(args[i + 1].split(","))
            i += 2
        elif args[i] == "--shard":
            k, n = args[i + 1].split("/")
            shard = (int(k), int(n))
            i += 2
        else:
            step = int(args[i])
            i += 1
    rows = [l.rstrip("\n").split("\t") for l in gzip.open(path, "rt")][1:]
    print("case\tgroup\tstatus\tclassification\tvalgrind_errors")
    for r in rows:
        idx, group, _kind, opts, mode, status = r[0], r[1], r[2], r[3], r[4], r[5]
        if not (int(idx) % step == 0 or status in ("refused", "dbrefused") or idx in extra):
            continue
        if int(idx) % shard[1] != shard[0]:
            continue  # --shard K/N: this process takes the selected cases whose number is K modulo N
        queries = [tuple(x) for x in json.loads(r[15])]
        subjects = [tuple(x) for x in json.loads(r[16])]
        o = parse_options(opts)
        with tempfile.TemporaryDirectory() as d:
            plain, cmd = gen.run_blastp(d, queries, subjects, o, mode)
            if plain is None:
                print("\t".join([idx, group, status, "database-refused-by-makeblastdb", "0"]))
                continue
            original = gen.subprocess.run
            seen = []

            def under_valgrind(argv, *a, **k):
                if argv and argv[0] == "blastp":
                    argv = ["valgrind", "--error-exitcode=9", "-q", "--num-callers=24"] + list(argv)
                    run_ = original(argv, *a, **k)
                    seen.append(run_)
                    return run_
                return original(argv, *a, **k)

            gen.subprocess.run = under_valgrind
            try:
                gen.run_blastp(d, queries, subjects, o, mode)
            finally:
                gen.subprocess.run = original
            run = seen[0]
            if isinstance(run.stdout, bytes):
                run = ident._Out(run)
            errors = sum(1 for line in run.stderr.splitlines() if VALGRIND_LINE.match(line))  # every valgrind line starts with ==pid==
            # a report of valgrind itself (the program's own "Invalid specification of ..." messages are not one)
            memory_error = run.returncode == 9 or VALGRIND_REPORT.search(run.stderr) is not None
            if plain.returncode < 0:
                cls = "crash" if plain.returncode == -11 else "crash-signal-%d" % -plain.returncode
            elif status == "refused":
                cls = "valgrind-error" if memory_error else "refusal-clean"
            elif memory_error and is_last_context_read(run.stderr):
                cls = "ub-last-context" if defined_prefix_equal(run.stdout, plain.stdout) else "output-differs"
            elif memory_error:
                cls = "valgrind-error"
            elif run.stdout != plain.stdout:
                cls = "output-differs"
            else:
                cls = "clean"
            print("\t".join([idx, group, status, cls, str(errors)]))
            sys.stdout.flush()


if __name__ == "__main__":
    main()
