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
Usage: python3 scripts/alignment/generate_blast_accession_table.py OUT.cs OUT.bin [--quick]   (needs BLAST+ 2.12.0; OUT paths are relative paths without `..`; --quick skips the exhaustive special scans
of the 7-digit prefixes and is for tests of the script only)
       python3 scripts/alignment/generate_blast_accession_table.py OUT.cs OUT.bin --merge PREFIX:DIGITS ...   (scans the given prefixes exhaustively and merges them into the existing OUT.bin)
"""
import collections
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
    """the records of a specials file: {(prefix, digits): (segs [(start, entry byte)])}"""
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
    return out


def write_bin(path, records):
    blob = bytearray(struct.pack("<I", len(records)))
    for (p, digits), segs in sorted(records.items()):
        blob += bytes([len(p)]) + p.encode() + bytes([digits]) + struct.pack("<I", len(segs))
        prev = 0
        for start, e in segs:
            blob += varint(start - prev) + bytes([e])
            prev = start
    with open(path, "wb") as f:
        f.write(bytes(blob))


def merge_main(out_bin, items):
    records = read_bin(out_bin)
    with Pool(4) as pool:
        for item in items:
            p, d = item.split(":")
            digits = int(d)
            segs = scan_prefix(pool, p, digits)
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
            records[(p, digits)] = [(start, entry(t, fmap.get(t, "-"), fmap.get("emb>tpe", "-") if t == "emb" else "-")) for start, t in segs]
            print("merged", p, digits, len(segs), fmap, flush=True)
    write_bin(out_bin, records)


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    out_cs, out_bin = sys.argv[1], sys.argv[2]
    if "--merge" in sys.argv:
        if os.path.isabs(out_bin) or out_bin.startswith("~") or ".." in out_bin.split("/"):
            raise SystemExit("refusing output path " + out_bin)
        merge_main(out_bin, sys.argv[sys.argv.index("--merge") + 1:])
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
