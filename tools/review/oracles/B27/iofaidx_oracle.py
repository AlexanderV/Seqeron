#!/usr/bin/env python3
"""IO-FAIDX-001 oracle: `samtools faidx` / `samtools fqidx` (htslib faidx) run on small constructed FASTA/FASTQ files.

What it computes, per constructed input (uneven last line, exact-multiple last line, CRLF, empty sequence, lower case,
N / IUPAC, long name with description, no final newline, duplicate names, inconsistent line widths, blank line inside a
record, FASTQ, bgzip-compressed): the `.fai` text written by `samtools faidx` (columns NAME LENGTH OFFSET LINEBASES
LINEWIDTH, plus QUALOFFSET for FASTQ), and, for a list of regions, the sequence returned by `samtools faidx [-i]`
(unwrapped with -n 0; header line recorded too), cross-checked in the same run against pysam.FastaFile.fetch
(0-based half-open and region-string forms). Inputs the tool refuses are recorded as status "error" with samtools'
own message, so the C# code can be held to the same refusals.

Source: samtools 1.19 / htslib 1.19 (apt `samtools`; pysam from PyPI), run as black boxes; the format rules they implement
are in htslib/faidx.h, faidx.c (fai_build_core, fai_retrieve), hts.c (hts_parse_region) - see
docs/Evidence/IO-FAIDX-001-Evidence.md. This script is independent of the C# code (it never reads src/ or tests/).

Output: TestData/Samtools/samtools_faidx_oracle.jsonl (one JSON object per case; line 1 is a "meta" row with the exact
tool versions), then gzip it losslessly with tools/review/oracles/B10/gzip_corpora.py (the plain file is removed).

usage:  python3 -I iofaidx_oracle.py OUT.jsonl
        python3 -I ../B10/gzip_corpora.py DIR_OF_OUT   # then commit the .jsonl.gz only
"""
import json
import os
import subprocess
import sys
import tempfile

import pysam


def run(args, **kw):
    r = subprocess.run(args, capture_output=True, **kw)
    # latin-1 keeps every byte (CR included) and never fails; the constructed inputs are ASCII.
    return subprocess.CompletedProcess(args, r.returncode, r.stdout.decode("latin-1"), r.stderr.decode("latin-1"))


def samtools_version():
    return run(["samtools", "--version"]).stdout.splitlines()[:2]


# --- constructed inputs (bytes as written to disk) ------------------------------------------------------------------
IUPAC = "ACGTUBDHKMNRSVWY" + "acgtubdhkmnrsvwy" + "EFIJLOPQXZ" + "efijlopqxz" + "-*."
CASES = []


def case(cid, content, regions, kind="fasta", note="", bgzip=False):
    CASES.append(dict(id=cid, content=content, regions=regions, kind=kind, note=note, bgzip=bgzip))


# 1: two records, width 10, uneven last line (23 bases), description after the first token
SEQ1 = "ACGTACGTAC" "GTACGTACGT" "ACG"
case("basic_uneven_last", ">chr1 first record\n" + "\n".join([SEQ1[:10], SEQ1[10:20], SEQ1[20:]]) + "\n>chr2\nTTTTCCCCGG\nAAAAC\n",
     ["chr1", "chr1:1-1", "chr1:1-10", "chr1:10-11", "chr1:5-15", "chr1:11-20", "chr1:21-23", "chr1:23-23",
      "chr1:1-23", "chr1:20-100", "chr1:24-30", "chr1:5", "chr1:1,0-1,5", "chr2:1-15", "chr2:6-6", "{chr1}:2-4",
      "chr1:0-5", "chr1:-5", "chr1:5-", "chrX", "chrX:1-5", "chr1:5-3"],
     note="width 10 bases / 11 bytes; last line of chr1 has 3 bases")

# 2: last line exactly full
case("last_line_full", ">s\nACGTACGTAC\nGTACGTACGT\n", ["s", "s:1-20", "s:11-20", "s:10-11", "s:20-20", "s:19-25"],
     note="length is an exact multiple of the line width")

# 3: CRLF line ends -> LINEWIDTH counts the CR
case("crlf", ">c1 desc\r\nACGTACGTAC\r\nGTACGTACGT\r\nACG\r\n>c2\r\nTTTT\r\n",
     ["c1", "c1:1-10", "c1:10-11", "c1:9-23", "c2", "c2:2-3"], note="CRLF: bases per line 10, bytes per line 12; CR never in output")

# 4: empty sequence record between two others; and as last record
case("empty_sequence_mid", ">a\nACGT\n>empty\n>b\nGGCC\n", ["a", "b", "empty"], note="record with no sequence lines")
case("empty_sequence_last", ">a\nACGT\n>empty\n", ["a", "empty"], note="last record with no sequence lines")

# 5: lower case, N and IUPAC letters keep their case in the output
case("case_iupac", ">m\nacgtNNNNnn\nACGTRYKMSW\nbdhvBDHVu\n", ["m", "m:1-4", "m:5-14", "m:21-29"], note="soft-masked and ambiguous bases")
case("revcomp_table", ">t\n" + IUPAC + "\n", ["t"], note="every letter once: -i complement table of samtools")

# 6: long name with description, tabs and extra spaces in the title line
LONG = "x" * 200
case("long_name", ">" + LONG + " | description with\ttab and  spaces\nACGTACGT\nAC\n>short\tdescription after tab\nGG\n",
     [LONG, LONG + ":3-9", "short"], note="NAME = text up to the first whitespace")

# 7: no final newline at EOF
case("no_final_newline", ">e\nACGTACGTAC\nGTAC", ["e", "e:9-14"], note="file ends without newline")

# 8: single line longer than any wrap
case("single_line", ">one\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n", ["one", "one:70-80"], note="80 bases on a single line")

# 9: duplicate names -> warning, first wins
case("duplicate_names", ">d\nAAAA\n>d\nCCCC\n", ["d"], note="samtools warns; retrieval from the first record")

# 10: refused inputs
case("err_width_longer", ">w\nACGTAC\nACGTACGT\nACG\n", [], note="a later line longer than the first")
case("err_width_short_in_middle", ">w\nACGTACGT\nACG\nACGTACGT\n", [], note="short line followed by another sequence line")
case("err_blank_line_inside", ">w\nACGT\n\nACGT\n", [], note="blank line inside a record")
case("err_no_header", "ACGT\n>a\nAC\n", [], note="data before the first header")
case("err_empty_file", "", [], note="zero-byte file")
case("err_header_only", ">only\n", [], note="a single record with no sequence")

# 11: FASTQ (fqidx): 6 columns, same wrapping of quality
case("fastq_basic", "@r1 d\nACGTACGTAC\n+\nIIIIIHHHHH\n@r2\nACG\n+\n#!5\n", ["r1", "r1:3-7", "r2"], kind="fastq", note="FASTQ index has a sixth column")

# 11b: blank lines between / after records are skipped; names that contain a region-like suffix
case("blank_lines_between", ">a\nACGT\nAC\n\n>b\nGG\n\n\n", ["a", "b"], note="blank lines after a record and at EOF are ignored")
case("ambiguous_names", ">chr1\nACGTACGT\n>chr1:100-200\nTTTTGGGG\n", ["chr1:100-200", "{chr1}:100-200", "{chr1:100-200}", "{chr1}:2-4", "chr1"],
     note="both chr1 and chr1:100-200 are names: curly braces disambiguate (faidx.h)")

# 11c: the worked example of htslib faidx.5 (LF: "one 66 5 30 31", "two 28 98 14 15"; CRLF: "one 66 6 30 32", "two 28 103 14 16")
EX = (">one\nATGCATGCATGCATGCATGCATGCATGCAT\nGCATGCATGCATGCATGCATGCATGCATGC\nATGCAT\n"
      ">two another chromosome\nATGCATGCATGCAT\nGCATGCATGCATGC\n")
case("faidx5_example_lf", EX, ["one", "one:28-34", "two:14-15"], note="published faidx.5 EXAMPLE, LF")
case("faidx5_example_crlf", EX.replace("\n", "\r\n"), ["one", "one:28-34", "two:14-15"], note="published faidx.5 EXAMPLE, CRLF")

# 12: bgzip-compressed copy of the first case: offsets are in UNCOMPRESSED bytes, a .gzi is built
case("bgzf_basic", CASES[0]["content"], ["chr1", "chr1:5-15", "chr2:1-15"], bgzip=True, note="same content as basic_uneven_last, BGZF-compressed")


def build(path, kind, bgzip):
    """Return (status, stderr, fai_text_or_None, gzi_size_or_None) for samtools faidx / fqidx on `path`."""
    exe = ["samtools", "fqidx" if kind == "fastq" else "faidx", path]
    p = run(exe)
    fai = path + ".fai"
    if p.returncode != 0 or not os.path.exists(fai):
        return "error", p.stderr.strip(), None, None
    gzi = path + ".gzi"
    return "ok", p.stderr.strip(), open(fai, newline="").read(), (os.path.getsize(gzi) if os.path.exists(gzi) else None)


def fetch(path, region, rc, kind):
    args = ["samtools", "faidx", "-n", "0"] + (["-i"] if rc else []) + ([] if kind == "fasta" else ["-f"]) + [path, region]
    p = run(args)
    out = p.stdout.split("\n")
    row = dict(region=region, rc=rc, exit=p.returncode, stderr=p.stderr.strip())
    if p.returncode != 0:
        row["status"] = "error"
        return row
    row["status"] = "ok"
    row["header"] = out[0][1:]
    row["seq"] = out[1] if len(out) > 1 else ""
    return row


def pysam_seq(path, region):
    try:
        with pysam.FastaFile(path) as f:
            return f.fetch(region=region)
    except Exception as e:  # noqa: BLE001 - recorded, compared against samtools below
        return None


def main(out_path):
    rows = [dict(row="meta", samtools=samtools_version(), pysam=pysam.__version__, pysam_samtools=pysam.__samtools_version__,
                 note="coordinates in `region` are 1-based inclusive (samtools); header is what samtools prints after '>'")]
    for c in CASES:
        with tempfile.TemporaryDirectory() as d:
            name = "x.fq" if c["kind"] == "fastq" else "x.fa"
            path = os.path.join(d, name)
            with open(path, "w", newline="") as fh:
                fh.write(c["content"])
            if c["bgzip"]:
                pysam.tabix_compress(path, path + ".gz", force=True)
                path = path + ".gz"
            status, err, fai, gzi = build(path, c["kind"], c["bgzip"])
            row = dict(row="case", id=c["id"], kind=c["kind"], note=c["note"], content=c["content"], bgzip=c["bgzip"],
                       status=status, stderr=err.replace(d, "<dir>"))
            if status == "ok":
                row["fai"] = fai
                if not c["bgzip"]:  # second, independent htslib build (pysam bundles its own samtools): same fai text expected
                    for stale in (path + ".fai",):
                        os.remove(stale)
                    if c["kind"] == "fasta":
                        pysam.faidx(path)
                        row["fai_pysam_agrees"] = open(path + ".fai", newline="").read() == fai
                row["gzi_bytes"] = gzi
                fetches = []
                for r in c["regions"]:
                    for rc in (False, True):
                        if c["kind"] == "fastq" and rc:
                            continue
                        f = fetch(path, r, rc, c["kind"])
                        f["stderr"] = f["stderr"].replace(d, "<dir>")
                        if f["status"] == "ok" and not rc and c["kind"] == "fasta":
                            ps = pysam_seq(path, r)
                            # pysam must agree with the samtools CLI whenever it can parse the region
                            if ps is not None and ps != f["seq"]:
                                raise SystemExit(f"pysam/samtools disagree on {c['id']} {r}: {ps!r} vs {f['seq']!r}")
                            f["pysam_agrees"] = ps is not None
                        fetches.append(f)
                row["fetches"] = fetches
            rows.append(row)
    with open(out_path, "w") as fh:
        for r in rows:
            fh.write(json.dumps(r, sort_keys=True) + "\n")
    print(f"{len(rows) - 1} cases -> {out_path}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(sys.argv[1])
