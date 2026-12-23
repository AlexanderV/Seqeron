#!/usr/bin/env python3
"""Oracle for PrositeProfile.FindMatches/FindBestMatch: runs the ORIGINAL pfscan 2.3 of the pftools as a program.

Usage: prosite_profile_pfscan_oracle.py PFSCAN PROFILES.dat SEQUENCES.fa > ORACLE.tsv
  PFSCAN: /usr/bin/pfscan of the Debian/Ubuntu package pftools 3.2.12-1 (GPL-3, https://github.com/sib-swiss/pftools3)
  PROFILES, SEQUENCES: tests/Seqeron/Seqeron.Genomics.Tests/TestData/Prosite/prosite_profile_*, or any prosite.dat
Output, one line per match: options, accession, sequence, raw score, normalized score, level, start, end, profile start,
profile end (pfscan notation), alignment. Lines are sorted by position; pfscan's own order is the one in which its algorithm
completes the matches. Sequence lines must be wrapped: pfscan reads at most 512 characters of a line.
"""
import re
import subprocess
import sys
import tempfile

OPTIONS = ["-C0", "-C-1", "-C-1 -r", "-C-1 -u", "-a"]
HEADER = re.compile(r"(\S+)? *(?:L=(\S+)|(NA)) *(-?[\d.]+)?? +(-?\d+) pos\. +(\d+) - +(\d+) \[ *(\d+), *(-?\d+)\] ([^| ]+)")

pfscan, dat, fasta = sys.argv[1:4]
entries = [e for e in open(dat).read().split("//\n") if re.search(r"^ID .*MATRIX", e, re.M)]
with tempfile.NamedTemporaryFile("w", suffix=".prf") as library:
    library.write("".join(e + "//\n" for e in entries))
    library.flush()
    for options in OPTIONS:
        for record in open(fasta).read().split(">")[1:]:
            name = record.split()[0]
            with tempfile.NamedTemporaryFile("w", suffix=".fa") as query:
                query.write(">" + record)
                query.flush()
                output = subprocess.run([pfscan, "-flxz", "-v", *options.split(), query.name, library.name],
                                        capture_output=True, text=True).stdout
            rows = []
            for match in ("\n" + output).split("\n>")[1:]:
                header, _, alignment = match.partition("\n")
                m = HEADER.match(header)
                rows.append((m[10], int(m[6]), "\t".join([options, m[10], name, m[5], m[4] or "", m[2] or "NA", m[6], m[7], m[8], m[9],
                                                         alignment.replace("\n", "")])))
            for row in sorted(rows):
                print(row[2])
