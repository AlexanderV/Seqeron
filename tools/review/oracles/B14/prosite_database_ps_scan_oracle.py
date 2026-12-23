#!/usr/bin/env python3
"""Oracle for ProteinMotifFinder.FindPrositeEntryMatches: runs the ORIGINAL ps_scan.pl 1.91 as a program.

Usage: prosite_database_ps_scan_oracle.py ps_scan.pl prosite_excerpt.dat > prosite_database_ps_scan_oracle.tsv
  ps_scan.pl: ebi-pf-team/interproscan, core/jms-implementation/support-mini-x86-32/bin/prosite/ps_scan.pl
  prosite_excerpt.dat: tests/Seqeron/Seqeron.Genomics.Tests/TestData/Prosite
Output: ps_scan options <tab> sequence <tab> hits "accession:start-end" (1-based, in ps_scan output order).
"""
import os
import subprocess
import sys
import tempfile

SEQUENCES = [
    "MKRGDNFTAACCCRGDPKPQQFFGLM",       # every kind of entry; substance P at the C-terminus
    "MAKNGSVDKFVGLMGAADAAAEKNAAQK",     # PS00267 through its G branch; two SYN00003 lengths
    "YKCPECGKSFSQSSNLQKHQRTHTGEKP",     # C2H2 zinc finger
    "MKNNSTSAACCACXDXXQKRGX",           # overlapping sites, X on residue positions
    "BGTARGBXGDZKACXCNXTADLLZK",        # ambiguity codes
    "NDAAEKA",                          # SYN00003 hit inside another one (-i)
    "AAAAAAAA",
]
OPTIONS = [
    "", "-s", "-g", "-v", "-i", "-x 0", "-x 1", "-x -1", "-s -g -v",
    "-p PS00016", "-s -p PS00016 -p PS00028", "-p SYN00003 -p PS00001",
]

scan, dat = sys.argv[1:3]
with tempfile.TemporaryDirectory() as tmp:
    fasta = os.path.join(tmp, "s.fa")
    with open(fasta, "w") as handle:
        for i, sequence in enumerate(SEQUENCES):
            handle.write(f">s{i}\n{sequence}\n")
    for options in OPTIONS:
        # -r (no profiles) is refused together with -p when the file has a profile entry
        command = ["perl", scan, "-o", "gff", "-d", dat, *options.split()] + ([] if "-p" in options else ["-r"])
        gff = subprocess.run(command + [fasta], check=True, capture_output=True, text=True).stdout
        hits = {f"s{i}": [] for i in range(len(SEQUENCES))}
        for line in gff.splitlines():
            name, _, accession, start, end = line.split("\t")[:5]
            hits[name].append(f"{accession}:{start}-{end}")
        for i, sequence in enumerate(SEQUENCES):
            print(options, sequence, " ".join(hits[f"s{i}"]), sep="\t")
