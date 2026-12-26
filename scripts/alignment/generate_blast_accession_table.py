#!/usr/bin/env python3
"""B09 WP114i (F507, audit row R15-14h / WP114h leftover L1) - the accession table of `blastp -parse_deflines`, MEASURED from the installed BLAST+ 2.12.0.

A defline word that is neither a typed identifier (`gb|...`) nor a PDB / Swiss-Prot / PRF form is a "bare accession" for the NCBI C++ toolkit (CSeq_id::IdentifyAccession): the letters before the first digit
(the PREFIX) and the number of digits decide which kind of sequence identifier it is (GenBank, EMBL, DDBJ, TPA, RefSeq, ...) and whether the sequence is a nucleotide or a protein (the FASTA reader then
drops the letters that are not valid nucleotide codes). The toolkit keeps that decision in a table (`accguide.txt`) that is NOT copied here. This script re-measures it from the PROGRAM on OUR OWN inputs:

  1. TYPE    every prefix of every (letters, digits) format is given to `blastp -subject` as the defline of one subject sequence; the Hit_id the program prints names the identifier type
  2. FLAGS   the same prefix as a typed identifier (`gb|AB111111|`) of a query whose residues contain letters that no nucleotide code has: the length of the query that the program reports
             says whether the id marks the sequence as nucleotide (letters dropped), as protein (kept, and the first marked id decides) or as neither (a second id after it decides)
  3. SPECIAL a few prefixes change type with the NUMBER (TPA ranges inside an EMBL prefix): found by sampling every prefix of the small formats at 40 numbers, then every number of those prefixes is measured
The result is written as a C# data file (the type/flag RUNS over the sorted prefixes of each format, and the segment lists of the special prefixes as a compact binary resource).

  4. EXTRA   prefixes whose narrow ranges the 40-number sampling of step 3 cannot see (found by exhaustive scans of whole prefixes with this script): EXTRA_SPECIALS
  5. LISTED  (WP114j, row R15-14j) CANDIDATES: the (prefix, digits) pairs whose type changes with the number, found by reading the public-domain NCBI sources (the NAMES of the prefixes only; no type, no range
             and no text of the table is taken from there): EVERY number of every pair is measured from the program (`--merge-listed STATE_DIR`: resumable, one state file per pair)
  7. TPE     (WP114j) the molecule flag of an EMBL accession read as a tpe identifier changes with the number inside one EMBL range (AJ: 17 runs): EVERY number of every EMBL pair of the file is measured as a
             `tpe|ACCESSION|` subject and the segments are split where it changes (`--merge-tpe STATE_DIR`: resumable, one state file per pair)
  6. WGS     (WP114j) the 6-letter prefixes (head C) are measured for EVERY prefix (11 881 376) at three numbers (`--merge-wgs STATE_DIR`) and stored as RANGES of prefixes in the second section of the .bin file
Usage: python3 scripts/alignment/generate_blast_accession_table.py OUT.cs OUT.bin [--quick]   (needs BLAST+ 2.12.0; OUT paths are relative paths without `..`; --quick skips the exhaustive special scans
of the 7-digit prefixes and is for tests of the script only)
       python3 scripts/alignment/generate_blast_accession_table.py OUT.cs OUT.bin --merge PREFIX:DIGITS ...   (scans the given prefixes exhaustively and merges them into the existing OUT.bin)
       python3 scripts/alignment/generate_blast_accession_table.py OUT.cs OUT.bin --merge-listed STATE_DIR   (scans every pair of CANDIDATES that has no state file in STATE_DIR yet, then merges all of them)
       python3 scripts/alignment/generate_blast_accession_table.py OUT.cs OUT.bin --merge-wgs STATE_DIR      (the 6-letter prefixes of head C, 3 numbers each, as ranges of prefixes)
       python3 scripts/alignment/generate_blast_accession_table.py OUT.cs OUT.bin --merge-tpe STATE_DIR      (every number of every EMBL pair as a tpe identifier: splits the segments where the flag changes)
       python3 scripts/alignment/generate_blast_accession_table.py OUT.cs OUT.bin --merge-state STATE_DIR    (merges the `PREFIX_DIGITS.json` state files of exhaustive type scans, e.g. those of the hand-off package R15-14j-accession-scans)
A full run (no merge flag) writes the 1st section only; the exhaustive scans 5 - 7 are then run again in this order: --merge-listed, --merge-wgs, --merge-tpe (their state directories are the record of what was measured).
"""
import bisect
import collections
import json
import os
import random
import re
import string
import struct
import subprocess
import sys
import tempfile
from multiprocessing import Pool

A = string.ascii_uppercase
QSEQ = "ACGTEFILACGTEFIL"  # E F I L are no nucleotide codes: 16 = protein reading, 8 = nucleotide reading
PARTNER = "gb|AF%06d|"  # a nucleotide identifier that follows the id under test; every entry gets its own number: two queries that share an identifier confuse the object manager of the program
TAGS = ["gb", "emb", "dbj", "tpg", "tpe", "tpd", "sp", "ref", "nat", "lcl"]


def _run(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, **kw)


def types(ids):
    """ids -> list of (Hit_id, accession, length) of the subjects the program found (every subject hits the query)"""
    with tempfile.TemporaryDirectory() as d:
        with open(d + "/q.fa", "w") as f:
            f.write(">q\n" + "ACGTACGTACGTACGTACGTACGTACGTAC" + "\n")
        with open(d + "/s.fa", "w") as f:
            for i in ids:
                f.write(">%s\n%s\n" % (i, "ACGTACGTACGTACGTACGTACGTACGTAC"))
        o = _run(["blastp", "-query", d + "/q.fa", "-subject", d + "/s.fa", "-parse_deflines", "-comp_based_stats", "0", "-evalue", "1e9", "-max_target_seqs", "10000000", "-word_size", "2",
                  "-threshold", "1", "-seg", "no", "-outfmt", "6 sseqid sacc slen"])
        if o.returncode:
            raise SystemExit("blastp failed: " + o.stderr[:300])
        res = {}
        for line in o.stdout.splitlines():
            hid, acc, slen = line.split("\t")[:3]
            res[acc] = hid.split("|")[0] if "|" in hid else "lcl"
        return res


def lengths(words):
    """words -> list of the query lengths the program reports for a query of QSEQ whose defline is the word"""
    with tempfile.TemporaryDirectory() as d:
        with open(d + "/q.fa", "w") as f:
            for w in words:
                f.write(">%s\n%s\n" % (w, QSEQ))
        with open(d + "/s.fa", "w") as f:
            f.write(">s1\n%s\n" % QSEQ)
        o = _run(["blastp", "-query", d + "/q.fa", "-subject", d + "/s.fa", "-parse_deflines", "-comp_based_stats", "0", "-outfmt", "5"])
        if o.returncode:
            return None
        return [int(m) for m in re.findall(r"<Iteration_query-len>(\d+)</Iteration_query-len>", o.stdout)]


def _chunks(items, n):
    for i in range(0, len(items), n):
        yield items[i:i + n]


def _types_job(ids):
    return types(ids)


def measure_types(pool, ids):
    out = {}
    for r in pool.map(_types_job, list(_chunks(ids, 25000))):
        out.update(r)
    return out


def _len_job(words):
    r = lengths(words)
    if r is None or len(r) != len(words):
        # a refused word makes the whole run fail: measure one by one
        r = []
        for w in words:
            x = lengths([w])
            r.append(x[0] if x else -1)
    return r


def measure_lengths(pool, words):
    out = []
    for r in pool.map(_len_job, list(_chunks(words, 4000))):
        out += r
    return out


def flags_of(pool, entries):
    """entries: list of (tag, text) -> 'N' (nucleotide), 'P' (protein) or '-' (no flag) of the typed identifier tag|text|"""
    direct = measure_lengths(pool, ["%s|%s|" % (t, x) for t, x in entries])
    chain = measure_lengths(pool, ["%s|%s|%s" % (t, x, PARTNER % (100000 + i % 800000)) for i, (t, x) in enumerate(entries)])
    return ["N" if a == 8 else ("P" if b == 16 else "-") for a, b in zip(direct, chain)]


def prefixes(letters):
    if letters == 1:
        return list(A)
    if letters == 2:
        return [a + b for a in A for b in A]
    if letters == 3:
        return [a + b + c for a in A for b in A for c in A + "_"]
    return [a + b + c + d for a in A for b in A for c in A for d in A]


def discover(pool, rnd):
    """the formats (letters, digits) that the program does not read as a local identifier"""
    found = []
    for letters in (1, 2, 3):
        for digits in range(1, 13):
            ps = prefixes(letters)
            res = measure_types(pool, [p + "1" * digits for p in ps])
            if any(res.get(p + "1" * digits, "lcl") != "lcl" for p in ps):
                found.append((letters, digits))
    for letters in (4, 5, 6, 7, 8):
        for digits in range(1, 15):
            ps = sorted({a + b + "".join(rnd.choice(A) for _ in range(letters - 2)) for a in A for b in A for _ in range(3)})
            res = measure_types(pool, [p + "1" * digits for p in ps])
            if any(res.get(p + "1" * digits, "lcl") != "lcl" for p in ps):
                found.append((letters, digits))
    return found


def measure_format(pool, rnd, letters, digits):
    """prefix -> type for every prefix of the format (letters <= 4) or every head (letters 5 and 6, six random completions each, all agreeing)"""
    if letters <= 4:
        ps = prefixes(letters)
        res = measure_types(pool, [p + "1" * digits for p in ps])
        return {p: res.get(p + "1" * digits, "lcl") for p in ps}, False
    m = {}
    for a in A:
        for b in A:
            ps = [a + b + "".join(rnd.choice(A) for _ in range(letters - 2)) for _ in range(6)]
            res = measure_types(pool, [p + "1" * digits for p in ps])
            got = {res.get(p + "1" * digits, "lcl") for p in ps}
            if len(got) != 1:
                raise SystemExit("format (%d,%d): head %s%s is not decided by its first two letters: %s" % (letters, digits, a, b, got))
            m[a + b] = got.pop()
    return m, True


def measure_flags(pool, rnd, letters, digits, mapping, head_only, as_tag=None):
    """prefix (or head) -> flag of the typed identifier of the prefix's own type (or of `as_tag`); 12 random members per (head, type) must agree for letters >= 4.
    A prefix that the program reads as a LOCAL identifier when bare has no type in the toolkit's table but can still carry a molecule flag (most 2-letter + 6-digit prefixes are nucleotide, most 3-letter
    + 5-digit prefixes protein): `gb|PREFIX...|` then marks the molecule, because an accession without a type of its own takes the type of the identifier it is written in (measured with `gb`)."""
    todo = {}
    for k, t in mapping.items():
        if as_tag is not None and t != as_tag[0]:
            continue
        todo.setdefault((k[:2] if letters >= 4 and not head_only else k, t), []).append(k)
    entries, owners = [], []
    for (g, t), members in todo.items():
        pick = members if letters <= 3 or head_only else rnd.sample(members, min(12, len(members)))
        for k in pick:
            text = k + "".join(rnd.choice(A) for _ in range(letters - 2)) if head_only else k
            entries.append(((as_tag[1] if as_tag else ("gb" if t == "lcl" else t)), text + "1" * digits))
            owners.append((g, t, k))
    res = flags_of(pool, entries)
    got = {}
    for (g, t, k), f in zip(owners, res):
        got.setdefault((g, t), set()).add(f)
    for key, v in got.items():
        if len(v) != 1:
            raise SystemExit("format (%d,%d): flags of %s are not uniform: %s" % (letters, digits, key, v))
    out = {}
    for (g, t), members in todo.items():
        for k in members:
            out[k] = next(iter(got[(g, t)]))
    return out


GENERAL_DBS = ["SRA", "TI", "TRACE", "TRACE_ASSM", "TRACE_CHGR", "TR_ASSM_CH", "ENSEMBL", "DBSNP", "TAXON", "BL_ORD_ID", "GENBANK", "EMBL", "DDBJ", "REFSEQ", "UNIPROT",
               "PDB", "GEO", "SRP", "SRR", "SRX", "ERR", "DRR", "WGS", "TSA", "TPA", "CGD", "FLYBASE", "WORMBASE", "SGD", "MGI", "RGD", "ZFIN", "HGNC", "GENEID", "ENTREZ", "CCDS",
               "PIR", "PRF", "SWISSPROT", "TREMBL", "PATENT", "NCBI", "BLAST", "ASSEMBLY", "BIOSAMPLE", "BIOPROJECT", "GSS", "EST", "STS", "HTGS", "HTC", "CON", "MGA", "REF_SEQ",
               "SEQ_ASSEM", "SEQ_ID", "UNIGENE", "AFFY", "ILLUMINA", "DBEST", "DBGSS", "DBSTS", "ACEVIEW", "JGI", "BROAD", "SANGER", "TIGR", "TAIR", "ECOCYC"]


def measure_nz(pool, rnd):
    """the (letters after NZ_, digits) formats that the program reads as RefSeq accessions, their molecule flags (every random member agrees)"""
    out = []
    for k in range(1, 9):
        for d in range(1, 15):
            ws = ["NZ_" + "".join(rnd.choice(A) for _ in range(k)) + "1" * d for _ in range(12)]
            res = types(ws)
            got = {res.get(w, "lcl") for w in ws}
            if got - {"lcl"}:
                if len(got) != 1:
                    raise SystemExit("NZ_ format %d,%d is not uniform: %s" % (k, d, got))
                fl = set(flags_of(pool, [(got.copy().pop(), w) for w in ws]))
                if len(fl) != 1:
                    raise SystemExit("NZ_ flags %d,%d are not uniform: %s" % (k, d, fl))
                out.append((k, d, got.pop(), fl.pop()))
    return out


def measure_general_nucleotide_dbs(pool):
    """the database names of general identifiers (gnl|db|tag) that make the sequence a nucleotide one"""
    res = measure_lengths(pool, ["gnl|%s|x1" % d for d in GENERAL_DBS])
    return [d for d, n in zip(GENERAL_DBS, res) if n == 8]


def detect_specials(pool, rnd, letters, digits, mapping):
    """prefixes whose type changes with the number"""
    top = 10 ** digits
    vals = sorted({1, 2, 10, top // 10, top // 4, top // 2, 3 * top // 4, top - 2, top - 1} | {rnd.randrange(1, top) for _ in range(31 if letters <= 3 else 0)})
    if letters == 3:
        vals = sorted({1, 10, top // 10, top // 4, top // 2, 3 * top // 4, top - 1})
    if letters == 4:
        vals = [top // 3, 2 * top // 3, top - 7]
    # a prefix that is a local identifier at the sampled number can still hold typed ranges (N of the 5-digit format: GenBank from N2xxxx on): the prefixes of up to three letters are all sampled
    ps = [p for p, t in mapping.items() if t != "lcl" or letters <= 3]
    vary = {}
    for v in vals:
        res = measure_types(pool, [p + str(v).zfill(digits) for p in ps])
        for p in ps:
            t = res.get(p + str(v).zfill(digits), "lcl")
            if t != mapping[p]:
                vary.setdefault(p, {})[v] = t
    return sorted(vary)


def _scan_job(args):
    prefix, digits, start, stop = args
    vals = list(range(start, stop))
    res = types([prefix + str(v).zfill(digits) for v in vals])
    return [(v, res.get(prefix + str(v).zfill(digits), "lcl")) for v in vals]


def scan_prefix(pool, prefix, digits):
    """the segments (first number, type) of the numbers 0 .. 10^digits - 1 of one prefix"""
    top = 10 ** digits
    jobs = [(prefix, digits, s, min(top, s + 25000)) for s in range(0, top, 25000)]
    segs, prev = [], None
    for part in pool.map(_scan_job, jobs):
        for v, t in part:
            if t != prev:
                segs.append((v, t))
                prev = t
    return segs


EXTRA_SPECIALS = [("LN", 6)]  # an EMBL prefix with 33 TPA segments of a few numbers each: found by an exhaustive scan of the 6-digit format, not by the sampling of detect_specials


TYPE_CODES = ["lcl", "gb", "emb", "dbj", "tpg", "tpe", "tpd", "sp", "ref", "nat"]
FLAG_CODES = {"-": 0, "N": 1, "P": 2}


def entry(t, flag, as_tpe="-"):
    return TYPE_CODES.index(t) | (FLAG_CODES[flag] << 4) | (FLAG_CODES[as_tpe] << 6)


def varint(n):
    out = bytearray()
    while True:
        b = n & 0x7F
        n >>= 7
        if n:
            out.append(b | 0x80)
        else:
            out.append(b)
            return bytes(out)


def read_bin(path):
    """the records of a specials file: {(prefix, digits): [(start, entry byte)]} (the ranges of prefixes of the second section: read_bin_full)"""
    return read_bin_full(path)[0]


def read_bin_full(path):
    """(records, ranges): records {(prefix, digits): [(start, entry byte)]}, ranges [(first prefix, last prefix, digits, entry byte)] (second section; absent in old files)"""
    data = open(path, "rb").read()
    count = struct.unpack_from("<I", data, 0)[0]
    pos = 4
    out = {}
    for _ in range(count):
        n = data[pos]
        prefix = data[pos + 1:pos + 1 + n].decode()
        digits = data[pos + 1 + n]
        segs_n = struct.unpack_from("<I", data, pos + 2 + n)[0]
        pos += 6 + n
        prev = 0
        segs = []
        for _ in range(segs_n):
            delta = shift = 0
            while True:
                b = data[pos]
                pos += 1
                delta |= (b & 0x7F) << shift
                if not b & 0x80:
                    break
                shift += 7
            prev += delta
            segs.append((prev, data[pos]))
            pos += 1
        out[(prefix, digits)] = segs
    ranges = []
    if pos < len(data):
        rn = struct.unpack_from("<I", data, pos)[0]
        pos += 4
        for _ in range(rn):
            n = data[pos]
            lo = data[pos + 1:pos + 1 + n].decode()
            hi = data[pos + 1 + n:pos + 1 + 2 * n].decode()
            ranges.append((lo, hi, data[pos + 1 + 2 * n], data[pos + 2 + 2 * n]))
            pos += 3 + 2 * n
    return out, ranges


def write_bin(path, records, ranges=()):
    """records first (sorted), then the ranges of prefixes (first prefix, last prefix, digits, entry byte), sorted"""
    blob = bytearray(struct.pack("<I", len(records)))
    for (p, digits), segs in sorted(records.items()):
        blob += bytes([len(p)]) + p.encode() + bytes([digits]) + struct.pack("<I", len(segs))
        prev = 0
        for start, e in segs:
            blob += varint(start - prev) + bytes([e])
            prev = start
    if ranges:
        blob += struct.pack("<I", len(ranges))
        for lo, hi, digits, e in sorted(ranges):
            blob += bytes([len(lo)]) + lo.encode() + hi.encode() + bytes([digits, e])
    with open(path, "wb") as f:
        f.write(bytes(blob))


def segment_entries(pool, p, digits, segs):
    """the entry bytes of the segments of one scanned prefix: the type of every segment and its molecule flags (typed identifier of the segment's type; an EMBL segment also as a tpe identifier)"""
    kinds = sorted({t for _, t in segs})
    probes = []
    for t in kinds:
        v = next(v for v, tt in segs if tt == t)
        text = p + str(v).zfill(digits)
        probes.append((t, "gb" if t == "lcl" else t, text))
        if t == "emb":
            probes.append(("emb>tpe", "tpe", text))
    fl = flags_of(pool, [(tag, text) for _, tag, text in probes])
    fmap = {key: f for (key, _, _), f in zip(probes, fl)}
    return [(start, entry(t, fmap.get(t, "-"), fmap.get("emb>tpe", "-") if t == "emb" else "-")) for start, t in segs], fmap


def merge_main(out_bin, items, state_dir=None):
    """scans the items `PREFIX:DIGITS` exhaustively and merges them into OUT.bin; with a state directory a scanned pair is kept in `STATE/PREFIX_DIGITS.json` and not scanned again"""
    records, ranges = read_bin_full(out_bin)
    with Pool(4) as pool:
        for item in items:
            p, d = item.split(":")
            digits = int(d)
            state = None if state_dir is None else os.path.join(state_dir, "%s_%d.json" % (p, digits))
            if state is not None and os.path.exists(state):
                with open(state) as f:
                    segs = [(a, b) for a, b in json.load(f)]
            else:
                segs = scan_prefix(pool, p, digits)
                if state is not None:
                    with open(state, "w") as f:
                        json.dump(segs, f)
            entries, fmap = segment_entries(pool, p, digits, segs)
            records[(p, digits)] = entries
            print("merged", p, digits, len(segs), fmap, flush=True)
    write_bin(out_bin, records, ranges)


# (prefix, digits) pairs whose type changes with the number (WP114j, row R15-14j): NAMES found by reading the public-domain NCBI sources (CSeq_id::IdentifyAccession and its built-in table); neither a type nor a range
# nor any text of the table is taken from there. EVERY number of every pair is scanned by `--merge-listed` and the segments are what the PROGRAM prints.
CANDIDATES = ("C:5 CAD:5 CAE:5 CAF:5 CAG:5 CAH:5 CAI:5 CAJ:5 CAK:5 CAL:5 CAM:5 CAN:5 CAO:5 CAP:5 CAQ:5 CAR:5 CAU:5 CAV:5 CAX:5 CBF:5 CBK:5 CBL:5 CBM:5 CBN:5 CBV:5 CBX:5 CBY:5 CBZ:5 CCB:5 CCC:5 CCD:5 CCE:5 "
              "CCH:5 CCP:5 CCQ:5 CDG:5 CDI:5 CDK:5 CDM:5 CDW:5 CEL:5 CEO:5 CRI:5 CRK:5 CTQ:5 CUQ:5 CUS:5 D:5 DAA:5 F:5 L:5 M:5 N:5 SAI:5 SAQ:5 SCC:5 SFW:5 SNU:5 SOR:5 T:5 U:5 VDK:5 VDM:5 VZP:5 VZQ:5 X:5 Y:5 Z:5 "
              "AB:6 AF:6 AG:6 AJ:6 AL:6 AM:6 AU:6 AX:6 AY:6 BX:6 CP:6 CR:6 CT:6 CU:6 DE:6 DQ:6 DS:6 EF:6 EU:6 FJ:6 FM:6 FN:6 FO:6 FP:6 FQ:6 FR:6 GQ:6 GU:6 HE:6 HF:6 HG:6 HM:6 HQ:6 JN:6 KF:6 KJ:6 KM:6 LK:6 LM:6 LN:6 LR:6 LT:6 OB:6 "
              "CAA:7 CAB:7 CAD:7 CAF:7 CAG:7").split()


def merge_listed(out_bin, state_dir):
    os.makedirs(state_dir, exist_ok=True)
    merge_main(out_bin, CANDIDATES, state_dir)


def _tpe_job(args):
    """the numbers start .. stop - 1 of one prefix as subjects `tpe|ACCESSION|`: True where the program reads the sequence as a nucleotide one (its length drops from 16 to 8)"""
    prefix, digits, start, stop = args
    words = ["tpe|%s%s|" % (prefix, str(v).zfill(digits)) for v in range(start, stop)]
    with tempfile.TemporaryDirectory() as d:
        with open(d + "/q.fa", "w") as f:
            f.write(">q\n" + QSEQ + "\n")
        with open(d + "/s.fa", "w") as f:
            for w in words:
                f.write(">%s\n%s\n" % (w, QSEQ))
        o = _run(["blastp", "-query", d + "/q.fa", "-subject", d + "/s.fa", "-parse_deflines", "-comp_based_stats", "0", "-evalue", "1e9", "-max_target_seqs", "10000000", "-word_size", "2",
                  "-threshold", "1", "-seg", "no", "-outfmt", "6 sseqid slen"])
        if o.returncode:
            raise SystemExit("blastp failed: " + o.stderr[:300])
        res = {}
        for line in o.stdout.splitlines():
            hid, slen = line.split("\t")[:2]
            res[hid] = int(slen)
    return [res.get(w, 0) == 8 for w in words]


def scan_tpe(pool, prefix, digits):
    """the runs (first number, nucleotide?) of the tpe identifiers of every number of one prefix"""
    top = 10 ** digits
    jobs = [(prefix, digits, s, min(top, s + 25000)) for s in range(0, top, 25000)]
    runs, prev, v = [], None, 0
    for part in pool.map(_tpe_job, jobs):
        for nuc in part:
            if nuc != prev:
                runs.append((v, nuc))
                prev = nuc
            v += 1
    return runs


def merge_tpe(out_bin, state_dir):
    """the molecule flag of an EMBL accession read as a tpe identifier changes with the number inside one EMBL range: every number of every EMBL pair is measured (`tpe|ACCESSION|` as a subject) and the segments are split where it changes"""
    os.makedirs(state_dir, exist_ok=True)
    records, ranges = read_bin_full(out_bin)
    with Pool(4) as pool:
        for (p, digits), segs in sorted(records.items()):
            if not any((e & 15) == TYPE_CODES.index("emb") for _, e in segs):
                continue
            state = os.path.join(state_dir, "%s_%d.json" % (p, digits))
            if os.path.exists(state):
                with open(state) as f:
                    runs = [(a, b) for a, b in json.load(f)]
            else:
                runs = scan_tpe(pool, p, digits)
                with open(state, "w") as f:
                    json.dump(runs, f)
            # the flag of a run that is no nucleotide one: protein (P) or none (-), measured once per run at its first number
            probes = [("tpe", p + str(a).zfill(digits)) for a, nuc in runs if not nuc]
            others = iter(flags_of(pool, probes)) if probes else iter(())
            run_flag = {a: ("N" if nuc else next(others)) for a, nuc in runs}
            cuts = sorted({a for a, _ in segs} | {a for a, _ in runs})
            seg_starts, run_starts = [s0 for s0, _ in segs], sorted(run_flag)
            merged = []
            for a in cuts:
                e = segs[bisect.bisect_right(seg_starts, a) - 1][1]
                if (e & 15) == TYPE_CODES.index("emb"):
                    r = run_starts[bisect.bisect_right(run_starts, a) - 1]
                    e = (e & 0x3F) | (FLAG_CODES[run_flag[r]] << 6)
                if not merged or merged[-1][1] != e:
                    merged.append((a, e))
            records[(p, digits)] = merged
            print("tpe", p, digits, len(runs), len(merged), flush=True)
    write_bin(out_bin, records, ranges)


WGS_HEAD = "C"  # the 6-letter prefixes (6 letters, 9 digits) with a special range of numbers start with this letter
WGS_NUMBERS = (0, 500000000, 999999999)


def _wgs_job(args):
    first, rest_start, rest_stop = args
    words = []
    for k in range(rest_start, rest_stop):
        tail = ""
        v = k
        for _ in range(4):
            tail = A[v % 26] + tail
            v //= 26
        for n in WGS_NUMBERS:
            words.append(first + tail + "%09d" % n)
    res = types(words)
    out = []
    for i in range(0, len(words), len(WGS_NUMBERS)):
        got = [res.get(w, "lcl") for w in words[i:i + len(WGS_NUMBERS)]]
        out.append(got)
    return out


def merge_wgs(out_bin, state_dir):
    """every 6-letter prefix of head C (the first two letters C + one of 26, then 4 letters: 26^5 prefixes) at 3 numbers each: the type per prefix (all three numbers must agree) as RANGES of prefixes"""
    os.makedirs(state_dir, exist_ok=True)
    records, ranges = read_bin_full(out_bin)
    state = os.path.join(state_dir, "wgs_C_9.json")
    if os.path.exists(state):
        with open(state) as f:
            runs = json.load(f)
    else:
        runs = []
        prev = None
        with Pool(4) as pool:
            for second in A:
                first = WGS_HEAD + second
                jobs = [(first, s, min(26 ** 4, s + 6000)) for s in range(0, 26 ** 4, 6000)]
                k = 0
                for part in pool.imap(_wgs_job, jobs):
                    for got in part:
                        pfx = None
                        if len(set(got)) != 1:
                            raise SystemExit("a 6-letter prefix whose type depends on the number: %s" % got)
                        t = got[0]
                        # the prefix of this index: first + 4 letters of k
                        v, tail = k, ""
                        for _ in range(4):
                            tail = A[v % 26] + tail
                            v //= 26
                        pfx = first + tail
                        k += 1
                        if t != prev:
                            runs.append([pfx, pfx, t])
                            prev = t
                        else:
                            runs[-1][1] = pfx
                print("wgs head", first, "runs so far", len(runs), flush=True)
        with open(state, "w") as f:
            json.dump(runs, f)
    kinds = collections.Counter()
    for lo, hi, t in runs:
        kinds[t] += 1
    # the default is the type of most prefixes: what the format table gives (head-only 6 + 9); only the other runs are stored
    weights = collections.Counter()
    for lo, hi, t in runs:
        weights[t] += _prefix_count(lo, hi)
    default = weights.most_common(1)[0][0]
    stored = [(lo, hi, t) for lo, hi, t in runs if t != default]
    print("wgs default", default, dict(weights), "stored runs", len(stored), flush=True)
    new_ranges = [r for r in ranges if not (r[2] == 9 and len(r[0]) == 6)]
    with Pool(4) as pool:
        for lo, hi, t in stored:
            probes = [(t, "gb" if t == "lcl" else t, lo + "000000000")]
            if t == "emb":
                probes.append(("emb>tpe", "tpe", lo + "000000000"))
            fl = flags_of(pool, [(tag, text) for _, tag, text in probes])
            fmap = {key: f for (key, _, _), f in zip(probes, fl)}
            new_ranges.append((lo, hi, 9, entry(t, fmap.get(t, "-"), fmap.get("emb>tpe", "-") if t == "emb" else "-")))
    write_bin(out_bin, records, new_ranges)
    print("merged wgs ranges", len(new_ranges), flush=True)


def _prefix_count(lo, hi):
    def val(x):
        v = 0
        for c in x:
            v = v * 26 + ord(c) - 65
        return v
    return val(hi) - val(lo) + 1


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    out_cs, out_bin = sys.argv[1], sys.argv[2]
    if "--merge" in sys.argv:
        if os.path.isabs(out_bin) or out_bin.startswith("~") or ".." in out_bin.split("/"):
            raise SystemExit("refusing output path " + out_bin)
        merge_main(out_bin, sys.argv[sys.argv.index("--merge") + 1:])
        return
    if "--merge-state" in sys.argv:
        state_dir = sys.argv[sys.argv.index("--merge-state") + 1]
        if os.path.isabs(out_bin) or out_bin.startswith("~") or ".." in out_bin.split("/") or os.path.isabs(state_dir) or ".." in state_dir.split("/"):
            raise SystemExit("refusing output path")
        names = sorted(n for n in os.listdir(state_dir) if re.fullmatch(r"[A-Z]+_\d+\.json", n))
        # a pair that measured as ONE segment has no special range (its type is that of its format, which the table already holds): it is listed, not stored
        many = [n for n in names if len(json.load(open(os.path.join(state_dir, n)))) > 1]
        print("state files %d, with more than one segment (merged) %d, single-segment (not stored) %d" % (len(names), len(many), len(names) - len(many)), flush=True)
        merge_main(out_bin, [re.sub(r"_(\d+)\.json$", r":\1", n) for n in many], state_dir)
        return
    if "--merge-listed" in sys.argv or "--merge-wgs" in sys.argv or "--merge-tpe" in sys.argv:
        flag = next(f for f in ("--merge-listed", "--merge-wgs", "--merge-tpe") if f in sys.argv)
        state_dir = sys.argv[sys.argv.index(flag) + 1]
        if os.path.isabs(out_bin) or out_bin.startswith("~") or ".." in out_bin.split("/") or os.path.isabs(state_dir) or ".." in state_dir.split("/"):
            raise SystemExit("refusing output path")
        {"--merge-listed": merge_listed, "--merge-wgs": merge_wgs, "--merge-tpe": merge_tpe}[flag](out_bin, state_dir)
        return
    quick = "--quick" in sys.argv
    for p in (out_cs, out_bin):
        if os.path.isabs(p) or p.startswith("~") or ".." in p.split("/"):
            raise SystemExit("refusing output path " + p)
    rnd = random.Random(20261222)
    formats = {}
    specials = {}
    with Pool(4) as pool:
        found = discover(pool, rnd)
        print("formats", found, flush=True)
        for letters, digits in found:
            mapping, head_only = measure_format(pool, rnd, letters, digits)
            flags = measure_flags(pool, rnd, letters, digits, mapping, head_only)
            as_tpe = measure_flags(pool, rnd, letters, digits, mapping, head_only, as_tag=("emb", "tpe"))
            formats[(letters, digits)] = (mapping, head_only, flags, as_tpe)
            print("format", letters, digits, collections.Counter(mapping.values()), collections.Counter(flags.values()), flush=True)
            if letters <= 4 and not (letters == 4 and digits > 10):
                for p in detect_specials(pool, rnd, letters, digits, mapping):
                    specials.setdefault((p, digits), None)
        nz = measure_nz(pool, rnd)
        print("nz", nz, flush=True)
        gnl = measure_general_nucleotide_dbs(pool)
        print("general nucleotide dbs", gnl, flush=True)
        for p, d in EXTRA_SPECIALS:
            specials.setdefault((p, d), None)
        print("special prefixes", sorted(specials), flush=True)
        for (p, digits) in sorted(specials):
            if quick and digits >= 7:
                continue
            segs = scan_prefix(pool, p, digits)
            kinds = sorted({t for _, t in segs})
            probes = []  # (key, tag, text): the typed identifier of each segment type; an EMBL segment is also given as a tpe identifier
            for t in kinds:
                v = next(v for v, tt in segs if tt == t)
                text = p + str(v).zfill(digits)
                probes.append((t, "gb" if t == "lcl" else t, text))
                if t == "emb":
                    probes.append(("emb>tpe", "tpe", text))
            fl = flags_of(pool, [(tag, text) for _, tag, text in probes])
            fmap = {key: f for (key, _, _), f in zip(probes, fl)}
            specials[(p, digits)] = (segs, fmap)
            print("special", p, digits, len(segs), fmap, flush=True)
    emit(out_cs, out_bin, formats, specials, nz, gnl)


def emit(out_cs, out_bin, formats, specials, nz, gnl):
    lines = ["// <auto-generated> scripts/alignment/generate_blast_accession_table.py (B09 WP114i): the accession table of blastp 2.12.0 -parse_deflines MEASURED from the program; do not edit.",
             "namespace Seqeron.Genomics.Alignment;", "", "internal static partial class BlastAccessionGuide", "{",
             "    // (letters before the first digit, digits, head-only, sorted start prefixes of the runs, entry byte of every run)",
             "    private static readonly Format[] Formats ="]
    items = []
    for (letters, digits), (mapping, head_only, flags, as_tpe) in sorted(formats.items()):
        keys = sorted(mapping)
        starts, vals = [], []
        prev = None
        for k in keys:
            t = mapping[k]
            e = entry(t, flags.get(k, "-"), as_tpe.get(k, "-") if t == "emb" else "-")
            if e != prev:
                starts.append(k)
                vals.append(e)
                prev = e
        items.append('        new(%d, %d, %s, "%s", new byte[] { %s })' % (letters, digits, "true" if head_only else "false", ",".join(starts), ", ".join(str(v) for v in vals)))
    lines.append("    [")
    lines.append(",\n".join(items))
    lines.append("    ];")
    lines.append("")
    lines.append("    // NZ_ + letters, digits, entry byte (RefSeq accessions of whole-genome projects)")
    lines.append("    private static readonly (int Letters, int Digits, byte Code)[] NzFormats = [%s];" % ", ".join("(%d, %d, %d)" % (k, d, entry(t, f)) for k, d, t, f in nz))
    lines.append("    // the databases of general identifiers (gnl|db|tag) that mark a nucleotide sequence")
    lines.append("    internal static readonly string[] GeneralNucleotideDatabases = [%s];" % ", ".join('"%s"' % d for d in gnl))
    lines.append("    private static readonly string[] TypeCodes = [%s];" % ", ".join('"%s"' % t for t in TYPE_CODES))
    lines.append("}")
    with open(out_cs, "w") as f:
        f.write("\n".join(lines) + "\n")
    blob = bytearray()
    blob += struct.pack("<I", len([k for k, v in specials.items() if v]))
    for (p, digits), v in sorted(specials.items()):
        if not v:
            continue
        segs, fmap = v
        blob += bytes([len(p)]) + p.encode() + bytes([digits]) + struct.pack("<I", len(segs))
        prev = 0
        for start, t in segs:
            blob += varint(start - prev) + bytes([entry(t, fmap.get(t, "-"), fmap.get("emb>tpe", "-") if t == "emb" else "-")])
            prev = start
    with open(out_bin, "wb") as f:
        f.write(bytes(blob))


if __name__ == "__main__":
    main()
