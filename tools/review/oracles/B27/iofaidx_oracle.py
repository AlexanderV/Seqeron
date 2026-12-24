#!/usr/bin/env python3
"""IO-FAIDX-001 oracle: `samtools faidx` / `samtools fqidx` (htslib faidx) run on small constructed FASTA/FASTQ files.

What it computes, per constructed input (uneven last line, exact-multiple last line, CRLF, empty sequence, lower case,
N / IUPAC, long name with description, no final newline, duplicate names, inconsistent line widths, blank line inside a
record, FASTQ, bgzip-compressed; plus, rows "bgzf"/"gzip", multi-block BGZF files with their .gzi and a plain gzip file): the `.fai` text written by `samtools faidx` (columns NAME LENGTH OFFSET LINEBASES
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
import base64
import gzip
import json
import os
import random
import struct
import subprocess
import sys
import tempfile
import zlib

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


# --- BGZF + .gzi (row "bgzf") ----------------------------------------------------------------------------------------
# BGZF blocks are written here (SAM specification section 4.1: gzip member with a 'BC' extra subfield holding the block
# size minus 1, raw deflate, CRC32, ISIZE) so that block boundaries, empty blocks and record splits are chosen by the
# test; one input is written by `bgzip` itself. In both cases samtools/htslib builds the .fai and .gzi and fetches.
def bgzf_block(data):
    comp = zlib.compressobj(6, zlib.DEFLATED, -15)
    body = comp.compress(data) + comp.flush()
    return (b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00" + struct.pack("<H", len(body) + 25)
            + body + struct.pack("<II", zlib.crc32(data), len(data)))


BGZF_EOF = bgzf_block(b"")


def big_fasta():
    rng = random.Random(27)
    out = []
    for i, n in enumerate((70000, 40000, 55001)):
        seq = "".join(rng.choice("ACGT") for _ in range(n))
        out.append(">big%d\n" % (i + 1) + "".join(seq[j:j + 70] + "\n" for j in range(0, n, 70)))
    return "".join(out).encode()


def bgzf_cases():
    tiny = [b">a\n", b"ACGTACGTAC\nGT", b"ACGTACGT\nACG\n", b">b\nTTTT\nGG", b"\n"]
    return [
        # id, blocks (None = compress `raw` with bgzip), eof marker, raw, regions
        ("split_records", tiny, True, None, ["a", "a:1-10", "a:10-13", "a:11-23", "a:23-23", "a:20-99", "b", "b:4-5"]),
        ("empty_blocks", [b"", b">a\nAC", b"", b"", b"GT\nAC\n", b"", b">b\nTT\n"], True, None, ["a", "a:2-5", "b"]),
        ("no_eof_marker", [b">a\nACGT", b"\n"], False, None, ["a", "a:3-4"]),
        ("fastq_split", [b"@r1\nACGTAC", b"GTAC\n+\nIIII", b"IHHHHH\n@r2\nAC", b"G\n+\n#!5\n"], True, None,
         ["r1", "r1:3-7", "r2"]),
        ("bgzip_multiblock", None, True, big_fasta(),
         ["big1:1-10", "big1:65270-65290", "big1:69990-70000", "big2", "big2:39990-40000", "big3:1-1",
          "big3:54990-55001", "big1:60001-70000"]),
    ]


def bgzf_rows():
    rows = []
    for cid, blocks, eof, raw, regions in bgzf_cases():
        kind = "fastq" if cid.startswith("fastq") else "fasta"
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "x.fq.gz" if kind == "fastq" else "x.fa.gz")
            if blocks is None:
                data = subprocess.run(["bgzip", "-c"], input=raw, capture_output=True, check=True).stdout
            else:
                raw = b"".join(blocks)
                data = b"".join(bgzf_block(b) for b in blocks) + (BGZF_EOF if eof else b"")
            with open(path, "wb") as fh:
                fh.write(data)
            status, err, fai, _ = build(path, kind, True)
            if status != "ok":
                raise SystemExit(f"samtools refused {cid}: {err}")
            gzi = open(path + ".gzi", "rb").read()
            fetches = []
            for r in regions:
                f = fetch(path, r, False, kind)
                if f["status"] != "ok":
                    raise SystemExit(f"fetch failed {cid} {r}: {f}")
                fetches.append(dict(region=r, seq=f["seq"]))
            os.remove(path + ".gzi")
            subprocess.run(["bgzip", "-r", path], check=True)  # second writer of the same format
            rows.append(dict(row="bgzf", id=cid, kind=kind, data=base64.b64encode(data).decode(), fai=fai,
                             gzi=base64.b64encode(gzi).decode(), reindex_same=open(path + ".gzi", "rb").read() == gzi,
                             raw_length=len(raw), fetches=fetches))
    with tempfile.TemporaryDirectory() as d:  # plain gzip is refused
        path = os.path.join(d, "x.fa.gz")
        data = gzip.compress(b">a\nACGT\n", mtime=0)
        with open(path, "wb") as fh:
            fh.write(data)
        status, err, _, _ = build(path, "fasta", False)
        rows.append(dict(row="gzip", id="plain_gzip", data=base64.b64encode(data).decode(), status=status,
                         stderr=err.replace(d, "<dir>")))
    return rows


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
    rows.extend(bgzf_rows())
    with open(out_path, "w") as fh:
        for r in rows:
            fh.write(json.dumps(r, sort_keys=True) + "\n")
    print(f"{len(rows) - 1} cases -> {out_path}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(sys.argv[1])
