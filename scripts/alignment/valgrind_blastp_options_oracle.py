#!/usr/bin/env python3
"""B09 WP114c: valgrind classification of the cases of the blastp oracles (generate_blastp_options_oracle.py).
Re-runs selected cases of a `*_cases.tsv.gz` file with `blastp` under `valgrind --error-exitcode=9 -q` (the same makeblastdb + blastp command line as the generator) and classifies
each: `clean` (no valgrind report, same stdout as the oracle run), `valgrind-error` (the report is printed: the case is undefined behaviour of the program and must be refused or removed),
`output-differs` (valgrind-run stdout differs from the plain run: the case would depend on uninitialised memory).
Selection: every STEP-th case of the file (default 100) plus EVERY case that is refused by the program, refused by makeblastdb or listed with --cases (the cases that differ from an engine).
Usage: python3 -I scripts/alignment/valgrind_blastp_options_oracle.py CASES.tsv.gz [STEP] [--cases 12,34] > classification.tsv        (needs BLAST+ 2.12.0 and valgrind; CASES is a relative path)
Writes only into a temporary directory; prints one row per case: case, group, status, classification, valgrind error count."""
import gzip
import importlib.util
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("gen", os.path.join(HERE, "generate_blastp_options_oracle.py"))
gen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gen)


def parse_options(text):
    o = {}
    for part in text.split(";"):
        if not part:
            continue
        k, v = part.split("=", 1)
        o[k] = True if k in ("ungapped", "lcase_masking") and v == "1" else v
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
    i = 1
    while i < len(args):
        if args[i] == "--cases":
            extra = set(args[i + 1].split(","))
            i += 2
        else:
            step = int(args[i])
            i += 1
    rows = [l.rstrip("\n").split("\t") for l in gzip.open(path, "rt")][1:]
    print("case\tgroup\tstatus\tclassification\tvalgrind_errors")
    for r in rows:
        idx, group, _kind, opts, status = r[0], r[1], r[2], r[3], r[4]
        if not (int(idx) % step == 0 or status in ("refused", "dbrefused") or idx in extra):
            continue
        q = r[14]
        subjects = [s.split(":", 1)[1] for s in r[15].split(",")]
        o = parse_options(opts)
        with tempfile.TemporaryDirectory() as d:
            plain, cmd = gen.run_blastp(d, q, subjects, o)
            if plain is None:
                print("\t".join([idx, group, status, "database-refused-by-makeblastdb", "0"]))
                continue
            original = gen.subprocess.run
            seen = []

            def under_valgrind(argv, *a, **k):
                if argv and argv[0] == "blastp":
                    argv = ["valgrind", "--error-exitcode=9", "-q"] + list(argv)
                    run_ = original(argv, *a, **k)
                    seen.append(run_)
                    return run_
                return original(argv, *a, **k)

            gen.subprocess.run = under_valgrind
            try:
                gen.run_blastp(d, q, subjects, o)
            finally:
                gen.subprocess.run = original
            run = seen[0]
            errors = run.stderr.count("==")  # every valgrind line starts with ==pid==
            if status == "refused":
                cls = "refusal-clean" if run.returncode != 9 and not run.stderr.count("Invalid") and not run.stderr.count("uninitialised") else "valgrind-error"
            elif run.returncode == 9 or "uninitialised" in run.stderr or "Invalid" in run.stderr:
                cls = "valgrind-error"
            elif run.stdout != plain.stdout:
                cls = "output-differs"
            else:
                cls = "clean"
            print("\t".join([idx, group, status, cls, str(errors)]))
            sys.stdout.flush()


if __name__ == "__main__":
    main()
