#!/usr/bin/env python3
"""Oracle for the filter cascade of Plan7ProfileHmm (RunHmmerFilters) in the single precision of hmmsearch 3.4.

Usage: python3 -I hmmer_filter_thresholds_oracle.py FILTER_SCORES HMMSEARCH TESTDATA_PROFILE_DIR RESOURCES_DIR OUT.jsonl.gz
  FILTER_SCORES: program built from hmmer_filter_scores_oracle.c; HMMSEARCH: the hmmsearch 3.4 binary

Cases: the 150 + 150 artificial (profile, target) pairs of plan7_filters_oracle and plan7_filters_int_oracle, then the three bundled Pfam profiles x the 69
proteins of plan7_bundled_hmmsearch_oracle ("bundled"), and 10 of the proteins with every 7th residue
replaced by the next of BJOUXZ* ("letters"), with the scores and P-values from HMMER's own functions.
Check with the binary: for every protein pair, hmmsearch passes the MSV, bias and Forward filters with --F1 / --F3 equal to the P-value and rejects the
sequence at the next smaller double. The run stops at the first pair for which this is not so.
Output, one record per case: {"corpus", "i" (artificial) | "acc", "id" (proteins), "v": [nullsc, usc, filtersc, vfsc, fwdsc, msvP, biasP, vitP, fwdP, fwdP_nobias]};
null = not a finite number (+inf overflow of usc / vfsc, eslERANGE of the Forward parser).
"""
import gzip, json, math, pathlib, re, subprocess, sys, tempfile

scores, hmmsearch = sys.argv[1:3]
data, res, out = pathlib.Path(sys.argv[3]), pathlib.Path(sys.argv[4]), sys.argv[5]
PROFILES = {"PF00018": "PF00018_SH3_1.hmm", "PF00595": "PF00595_PDZ.hmm", "PF00400": "PF00400_WD40.hmm"}


def passed(stage, args, profile, fasta):
    text = subprocess.run([hmmsearch, "--noali", *args, str(profile), fasta], capture_output=True, text=True, check=True).stdout
    return re.search(rf"Passed {stage} filter: +(\d+)", text)[1] == "1"


with tempfile.TemporaryDirectory() as tmp:
    cases = []
    for corpus in ("plan7_filters_oracle", "plan7_filters_int_oracle"):
        for i, line in enumerate(gzip.open(data / f"{corpus}.jsonl.gz", "rt")):
            o = json.loads(line)
            path = pathlib.Path(tmp, f"{corpus}{i}.hmm")
            path.write_text(o["hmm"])
            cases.append(({"corpus": corpus, "i": i}, path, o["seq"]))
    proteins = [o for o in map(json.loads, gzip.open(data / "plan7_bundled_hmmsearch_oracle.jsonl.gz", "rt")) if "id" in o]
    cases += [({"corpus": "bundled", "acc": acc, "id": p["id"]}, res / f, p["seq"]) for acc, f in PROFILES.items() for p in proteins]
    for acc, f in PROFILES.items():
        for p in proteins[:10]:
            letters = "".join("BJOUXZ*"[i // 7 % 7] if i % 7 == 6 else c for i, c in enumerate(p["seq"]))
            cases.append(({"corpus": "letters", "acc": acc, "id": p["id"]}, res / f, letters))

    lines = subprocess.run([scores], input="".join(f"{p}\t{s}\n" for _, p, s in cases), capture_output=True, text=True, check=True).stdout.splitlines()
    assert len(lines) == len(cases)
    checks = 0
    with gzip.GzipFile(out, "wb", mtime=0) as gz:
        for (record, profile, seq), line in zip(cases, lines):
            v = [float(x) for x in line.split("\t")]
            if "acc" in record:
                fasta = pathlib.Path(tmp, "q.fa")
                fasta.write_text(f">q\n{seq}\n")
                open_f = ["--F1", "1", "--F2", "1"]
                for stage, p, args in (("MSV", v[5], ["--nobias", "--F1"]), ("bias", v[6], ["--F1"]),
                                       ("Fwd", v[8], [*open_f, "--F3"]), ("Fwd", v[9], ["--nobias", *open_f, "--F3"])):
                    if stage == "bias" and v[5] > v[6] or not 0 < p < 1:
                        continue  # the MSV test decides
                    for threshold, expected in ((p, True), (math.nextafter(p, 0), False)):
                        if passed(stage, [*args, repr(threshold)], profile, fasta) != expected:
                            sys.exit(f"{record}: {stage} P = {p!r}, threshold {threshold!r}: hmmsearch does not agree")
                        checks += 1
            record["v"] = [x if math.isfinite(x) else None for x in v]
            gz.write((json.dumps(record) + "\n").encode())
    print(len(cases), "cases,", checks, "threshold checks with hmmsearch", file=sys.stderr)
