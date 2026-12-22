#!/usr/bin/env python3
"""Generate tests/.../MiRBaseCleavageFixture.cs for MIRNA-CLEAVAGE-001 (miRBase oracle).

Inputs (downloaded by hand, see docs/Evidence/MIRNA-CLEAVAGE-001-Evidence.md, all from https://mirbase.org/download/):
  hairpin.fa  mature.fa  hsa.gff3  README   (miRBase is public domain: README section 4 / download/LICENSE)

Usage (run isolated, inputs in their own directory):
  python3 -I gen_mirbase_cleavage_fixture.py select  <mirbase_dir> <work_dir>        # writes <work_dir>/selection.json
  python3 -I gen_mirbase_cleavage_fixture.py flanks  <work_dir> [stride] [pause_s]   # UCSC hg38 +-30 nt flanks (cached)
  python3 -I gen_mirbase_cleavage_fixture.py emit    <work_dir> <out.cs>             # writes the C# fixture

Selection rule: human hairpins (hsa.gff3) with BOTH a '-5p' and a '-3p' mature product (gff3 type miRNA, Name ends
-5p/-3p, Derives_from = the hairpin), hairpin length 55..120 nt, mature sequence of mature.fa found verbatim in the
hairpin (so the gff3 hairpin-relative coordinates agree with the sequence), one 5p and one 3p product per hairpin;
then every k-th (sorted by MI accession) so that the selection is ~400 hairpins.
Coordinates in the fixture: 0-based, inclusive, relative to the miRBase hairpin sequence (RNA alphabet).
Flanks: UCSC hg38 getData/sequence, 30 nt each side, only for hairpins whose genome sequence equals the miRBase
hairpin; paced (UCSC conditions of use: program-driven use <= 1 hit / 15 s by default, so a stride-limited subset).
"""
import json, os, sys, time, urllib.request

UA = "Seqeron-review/1.0"
FLANK = 30


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path, encoding="ascii"):
        line = line.rstrip("\n")
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v).upper().replace("T", "U") for k, v in seqs.items()}


def select(mb, work):
    hp = read_fasta(os.path.join(mb, "hairpin.fa"))
    mat = read_fasta(os.path.join(mb, "mature.fa"))
    ids = {}
    for line in open(os.path.join(mb, "hairpin.fa")):
        if line.startswith(">hsa-"):
            p = line[1:].split()
            ids[p[1]] = p[0]
    hairpins, products = {}, {}
    for line in open(os.path.join(mb, "hsa.gff3")):
        if line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        a = dict(kv.split("=", 1) for kv in c[8].split(";"))
        if c[2] == "miRNA_primary_transcript":
            hairpins[a["ID"]] = (c[0], int(c[3]), int(c[4]), c[6], a["Name"])
        elif c[2] == "miRNA":
            products.setdefault(a["Derives_from"], []).append((a["Name"], int(c[3]), int(c[4])))
    stats = dict(hairpins=len(hairpins), no_both_arms=0, length=0, mature_not_in_hairpin=0, coord_mismatch=0, ambiguous=0)
    rows = []
    for mi in sorted(hairpins):
        chrom, hs, he, strand, name = hairpins[mi]
        prods = products.get(mi, [])
        p5 = [p for p in prods if p[0].endswith("-5p")]
        p3 = [p for p in prods if p[0].endswith("-3p")]
        if not p5 or not p3:
            stats["no_both_arms"] += 1
            continue
        if len(p5) > 1 or len(p3) > 1:
            stats["ambiguous"] += 1
            continue
        seq = hp.get(name)
        if seq is None or not 55 <= len(seq) <= 120:
            stats["length"] += 1
            continue
        if he - hs + 1 != len(seq):
            stats["coord_mismatch"] += 1
            continue
        ok, co = True, []
        for (pn, ps, pe) in (p5[0], p3[0]):
            if strand == "+":
                s, e = ps - hs, pe - hs
            else:
                s, e = he - pe, he - ps
            ms = mat.get(pn)
            if ms is None or not (0 <= s <= e < len(seq)) or seq[s:e + 1] != ms:
                ok = False
            co += [s, e]
        if not ok:
            stats["mature_not_in_hairpin"] += 1
            continue
        if co[1] >= co[2]:  # 5p product must lie 5' of the 3p product on the hairpin
            stats["mature_not_in_hairpin"] += 1
            continue
        rows.append(dict(mi=mi, name=name, seq=seq, coords=co, chrom=chrom, start=hs, end=he, strand=strand))
    stats["eligible"] = len(rows)
    k = max(1, round(len(rows) / 400))
    sel = rows[::k]
    stats["stride"] = k
    stats["selected"] = len(sel)
    json.dump(dict(stats=stats, rows=sel), open(os.path.join(work, "selection.json"), "w"), indent=0)
    print(stats)


def ucsc(chrom, start0, end0):
    url = f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom={chrom};start={start0};end={end0}"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    return json.loads(urllib.request.urlopen(req, timeout=60).read().decode())["dna"].upper().replace("T", "U")


def flanks(work, stride=4, pause=1.0):
    sel = json.load(open(os.path.join(work, "selection.json")))["rows"]
    cache_path = os.path.join(work, "flanks.json")
    cache = json.load(open(cache_path)) if os.path.exists(cache_path) else {}
    for r in sel[::stride]:
        if r["mi"] in cache:
            continue
        s0, e0 = r["start"] - 1 - FLANK, r["end"] + FLANK
        dna = ucsc(r["chrom"], s0, e0)
        if r["strand"] == "-":
            comp = {"A": "U", "U": "A", "G": "C", "C": "G"}
            dna = "".join(comp.get(b, "N") for b in reversed(dna))
        cache[r["mi"]] = dna
        json.dump(cache, open(cache_path, "w"))
        time.sleep(pause)
        print(r["mi"], len(dna), flush=True)


def emit(work, out):
    d = json.load(open(os.path.join(work, "selection.json")))
    cache = json.load(open(os.path.join(work, "flanks.json"))) if os.path.exists(os.path.join(work, "flanks.json")) else {}
    hair, flk, mism = [], [], 0
    for r in d["rows"]:
        c = ",".join(map(str, r["coords"]))
        hair.append(f'        "{r["name"]}|{r["seq"]}|{c}",')
        g = cache.get(r["mi"])
        if g:
            if g[FLANK:len(g) - FLANK] == r["seq"]:
                flk.append(f'        "{r["name"]}|{g[:FLANK]}|{r["seq"]}|{g[len(g) - FLANK:]}|{c}",')
            else:
                mism += 1
    st = d["stats"]
    with open(out, "w", newline="\n") as f:
        f.write("// <auto-generated> docs/Validation/review-2026-09/B13-source-search/gen_mirbase_cleavage_fixture.py </auto-generated>\n")
        f.write("// Oracle for MIRNA-CLEAVAGE-001: miRBase release 23.1 (https://mirbase.org/download/hairpin.fa, mature.fa, hsa.gff3).\n")
        f.write('// Licence: miRBase README section 4 / https://mirbase.org/download/LICENSE: "miRBase is in the public domain. It is not\n')
        f.write('// copyrighted.  You may freely modify, redistribute, or use it for any purpose."\n')
        f.write("// Selection: human hairpins with one -5p and one -3p product (hsa.gff3), hairpin 55..120 nt, mature sequence found verbatim in the\n")
        f.write(f"// hairpin; eligible {st['eligible']}, every {st['stride']}-th by MI accession = {st['selected']} rows. Skipped by the generator: {st}.\n")
        f.write("// Coordinates: 0-based inclusive on the hairpin (RNA alphabet): 5p start,5p end,3p start,3p end.\n")
        f.write(f"// Flanked rows: UCSC hg38 ({FLANK} nt each side; genome = miRBase hairpin verified; GRCh38 is a public reference assembly,\n")
        f.write(f"// UCSC conditions of use: sequence data freely available for any use; ~{len(flk)} x {2 * FLANK} nt excerpts embedded).\n")
        f.write(f"// Genome/hairpin mismatches dropped from the flanked set: {mism}.\n")
        f.write("namespace Seqeron.Genomics.Tests.Unit.Annotation;\n\ninternal static class MiRBaseCleavageFixture\n{\n")
        f.write('    public const string Release = "miRBase 23.1";\n\n')
        f.write("    /// <summary>name|hairpin|5pStart,5pEnd,3pStart,3pEnd</summary>\n    public static readonly string[] Hairpins =\n    [\n")
        f.write("\n".join(hair) + "\n    ];\n\n")
        f.write("    /// <summary>name|5' flank|hairpin|3' flank|5pStart,5pEnd,3pStart,3pEnd</summary>\n    public static readonly string[] Flanked =\n    [\n")
        f.write("\n".join(flk) + "\n    ];\n}\n")
    print("rows", len(hair), "flanked", len(flk), "mismatch", mism)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "select":
        select(sys.argv[2], sys.argv[3])
    elif cmd == "flanks":
        flanks(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 4, float(sys.argv[4]) if len(sys.argv) > 4 else 1.0)
    elif cmd == "emit":
        emit(sys.argv[2], sys.argv[3])
