#!/usr/bin/env python3
"""Oracle for ProteinMotifFinder.FindPrositeProfileMatches: runs the ORIGINAL ps_scan.pl 1.91 with pfscan as programs.

Usage: prosite_profile_ps_scan_oracle.py PS_SCAN.pl PFSCAN PROFILES.dat SEQUENCES.fa [HASH_SEEDS] > ORACLE.tsv
  PS_SCAN.pl: ebi-pf-team/interproscan, core/jms-implementation/support-mini-x86-32/bin/prosite/ps_scan.pl
  PFSCAN: /usr/bin/pfscan of the Debian/Ubuntu package pftools 3.2.12-1
Output, one line per match: options, sequence, accession, start, end, normalized score, level, level tag.
ps_scan applies the rules between entries in Perl hash order. Each scan is repeated with HASH_SEEDS (default 5) hash seeds; a
result that depends on it is reported on stderr and left out.
"""
import os
import re
import subprocess
import sys
import tempfile

OPTIONS = ["", "-l -1", "--nopp", "-l -1 --nopp"]

script, pfscan, dat, fasta = sys.argv[1:5]
seeds = int(sys.argv[5]) if len(sys.argv) > 5 else 5


def scan(options, seed):
    environment = {**os.environ, "PERL_HASH_SEED": str(seed), "PERL_PERTURB_KEYS": "0"}
    gff = subprocess.run(["perl", script, "-m", "-o", "gff", "--pfscan", pfscan, "-d", dat, *options.split(), upper.name],
                         check=True, capture_output=True, text=True, env=environment).stdout
    rows = {}
    for line in gff.splitlines():
        name, _, accession, start, end, score = line.split("\t")[:6]
        level = re.search(r"Level (-?\d+)", line)[1]
        tag = re.search(r'LevelTag "([^"]*)"', line)
        rows.setdefault(name, []).append((accession, int(start), int(end), score, level, tag[1] if tag else ""))
    return {name: sorted(hits) for name, hits in rows.items()}


# ps_scan deletes lower-case letters from FASTA sequences.
upper = tempfile.NamedTemporaryFile("w", suffix=".fa")
names = []
for record in open(fasta).read().split(">")[1:]:
    header, _, sequence = record.partition("\n")
    names.append(header.split()[0])
    upper.write(f">{names[-1]}\n{sequence.upper()}")
upper.flush()
for options in OPTIONS:
    results = [scan(options, seed) for seed in range(1, seeds + 1)]
    for name in names:
        hits = results[0].get(name, [])
        if any(r.get(name, []) != hits for r in results):
            print(f"{options}: {name} depends on the hash order", file=sys.stderr)
            continue
        for hit in hits:
            print(options, name, *hit, sep="\t")
