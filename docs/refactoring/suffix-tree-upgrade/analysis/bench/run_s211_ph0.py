#!/usr/bin/env python3
"""Gates 3 and 5 of work package S2.11: the share of PH0 (scan + pack) in the build of a FASTA file and the RssAnon of that build, against the text path's, at one size.

  run_s211_ph0.py <bench build directory> <text file> <FASTA file> <rounds> <out.tsv> <work directory>

Four arms, one fresh process each, rotated by one place a round: `text` (the file of bytes), `fasta` (`--format fasta --no-record-table`), `fasta+table` (`--format fasta`) and `stream+table` (`--format fasta --stream true --chunk 1048576`: the stream is spooled
first, so its PH0 is the spool, the scan and the pack). Every row is one build (`--keep false`, four threads, the defaults): the phase timers of the Bench (`scan_s`, `pack_s`, `total_s`, `ph0_fraction`) and its RssAnon peak and PH0 figure. The summary (the medians
and the range of every arm, and the RssAnon of the FASTA arms against the text arm: the gate is 10 MB) is printed at the end. Python 3 standard library only."""
import os
import shutil
import statistics
import subprocess
import sys

ARMS = [("text", None, []), ("fasta", "fasta", ["--format", "fasta", "--no-record-table"]), ("fasta+table", "fasta", ["--format", "fasta"]),
        ("stream+table", "fasta", ["--format", "fasta", "--stream", "true", "--chunk", "1048576"])]
KEYS = ["total_s", "scan_s", "pack_s", "ph0_fraction", "rssanon_peak_mb", "rssanon_ph0_mb", "spool_bytes", "scratch_peak"]


def run(dll, source, work, extra):
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    p = subprocess.run(["dotnet", dll, "sesa", "build", "--input", source, "--work", work, "--threads", "4", "--keep", "false", "--label", "s211"] + extra, capture_output=True, text=True)
    rows = {}
    for line in p.stdout.splitlines():
        f = line.split("\t")
        if len(f) >= 4 and f[0] == "R" and f[1] == "sesa":
            rows[f[2]] = f[3]
    shutil.rmtree(work, ignore_errors=True)
    return p.returncode, rows


def main():
    bench, text, fasta, rounds, out, work = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5], sys.argv[6]
    dll = os.path.join(bench, "SuffixTree.Esa.Bench.dll")
    results = {name: [] for name, _, _ in ARMS}
    with open(out, "w") as f:
        f.write("round\tarm\t" + "\t".join(KEYS) + "\n")
        for r in range(rounds):
            order = ARMS[r % len(ARMS):] + ARMS[:r % len(ARMS)]
            for name, kind, extra in order:
                code, rows = run(dll, text if kind is None else fasta, work, extra)
                f.write("%d\t%s\t%s\n" % (r, name, "\t".join(rows.get(k, "") for k in KEYS)))
                f.flush()
                if code != 0:
                    print("round %d %s: FAILED (%d)" % (r, name, code))
                    continue
                results[name].append({k: float(rows[k]) for k in KEYS if k in rows})
                print("round %d %-13s total %.2f s, scan %.3f, pack %.3f, ph0 %.2f %%, RssAnon %.1f MB" % (r, name, float(rows["total_s"]), float(rows["scan_s"]), float(rows["pack_s"]), 100 * float(rows["ph0_fraction"]), float(rows["rssanon_peak_mb"])), flush=True)
    print("== %s, %d rounds" % (out, rounds))
    med = {}
    for name, _, _ in ARMS:
        v = results[name]
        if not v:
            continue
        for k in ("total_s", "scan_s", "pack_s", "ph0_fraction", "rssanon_peak_mb", "rssanon_ph0_mb"):
            xs = [x[k] for x in v if k in x]
            if xs:
                med[(name, k)] = statistics.median(xs)
                print("   %-13s %-16s median %10.4f  [%.4f - %.4f]  n=%d" % (name, k, med[(name, k)], min(xs), max(xs), len(xs)))
    for name, _, _ in ARMS[1:]:
        if (name, "rssanon_peak_mb") in med and ("text", "rssanon_peak_mb") in med:
            print("   %-13s RssAnon peak - text: %+.2f MB (the gate: within 10 MB)" % (name, med[(name, "rssanon_peak_mb")] - med[("text", "rssanon_peak_mb")]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
