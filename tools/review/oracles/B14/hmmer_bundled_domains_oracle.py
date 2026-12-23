#!/usr/bin/env python3
"""PROTMOTIF-HMM-001 oracle: real HMMER 3.4 hmmsearch of the three bundled Pfam profiles against UniProt proteins.

For every profile: `--cut_ga -Z 1000` (what Pfam does; FindDomainsByHmm / FindDomainHitsByHmm), `-T 10 --domT 10 -Z 1000`
(the minBitScore overloads) and `--max -T -1000 --domT -1000 -Z 1000` (ScoreDomainHmm / ScoreDomainHmmEValue).

Usage: hmmer_bundled_domains_oracle.py <resources dir> <seqs.fa> <out.jsonl.gz>
First record {"id": ..., "seq": ...} per protein, then one record per run:
{"acc","mode","rows": [[target, seq E, seq score, i-Evalue, dom score, dom bias, env from, env to], ...]}
"""
import gzip, json, pathlib, subprocess, sys, tempfile

res, fasta, out = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3]
seqs, name = {}, None
for line in open(fasta):
    if line.startswith(">"):
        name = line[1:].split()[0]
        name = name.split("|")[1] if "|" in name else name
        seqs[name] = ""
    else:
        seqs[name] += line.strip()
modes = {"ga": ["--cut_ga"], "t10": ["-T", "10", "--domT", "10"], "max": ["--max", "-T", "-1000", "--domT", "-1000"]}
with tempfile.TemporaryDirectory() as tmp, gzip.GzipFile(out, "wb", mtime=0) as gz:
    fa = pathlib.Path(tmp, "q.fa")
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in seqs.items()))
    emit = lambda o: gz.write((json.dumps(o) + "\n").encode())
    for n, s in seqs.items():
        emit({"id": n, "seq": s})
    for f in ("PF00018_SH3_1.hmm", "PF00595_PDZ.hmm", "PF00400_WD40.hmm"):
        for mode, args in modes.items():
            dom = pathlib.Path(tmp, "dom")
            subprocess.run(["hmmsearch", "--noali", "-Z", "1000", *args, "--domtblout", dom, "-o", "/dev/null", res / f, fa], check=True)
            rows = []
            for line in dom.read_text().splitlines():
                if line.startswith("#"):
                    continue
                t = line.split()
                rows.append([t[0], float(t[6]), float(t[7]), float(t[12]), float(t[13]), float(t[14]), int(t[19]), int(t[20])])
            emit({"acc": f[:7], "mode": mode, "rows": rows})
            print(f[:7], mode, len(rows), "domains", len({r[0] for r in rows}), "sequences", file=sys.stderr)
