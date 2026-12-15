"""Real-gene check: annotated introns of Ensembl transcripts typed by the C# model (via a driver reading a TSV).
usage: python3 -I u12_realgene_check.py U12.bed out.tsv      (writes: gene, transcript, intron_no, chrom:start-end:strand, iaod_u12 (0/1), sequence)
Ensembl REST (rest.ensembl.org, GRCh38), neutral User-Agent."""
import sys, json, urllib.request, time
UA = {"User-Agent": "Seqeron-review/1.0", "Accept": "application/json", "Content-Type": "application/json"}
def get(url):
    for k in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r: return json.load(r)
        except Exception as e:
            time.sleep(2 ** k)
    raise RuntimeError(url)
bed = {}
for l in open(sys.argv[1]):
    f = l.split("\t"); ch, s, e = f[0], int(f[1]), int(f[2]); tx = f[3].split("@")[1].split("-")[0]
    bed.setdefault(tx, set()).add((ch, s, e))
CONTROL = {"HBB": "ENST00000335295", "TP53": "ENST00000269305", "CFTR": "ENST00000003084"}
# transcripts that carry U12 introns in IAOD (first 8 by number of U12 introns), plus the controls
tx_u12 = sorted(bed, key=lambda t: (-len(bed[t]), t))[:14]   # some IAOD transcripts are retired in the current Ensembl release: skipped
rows = []
for name, tx in list(CONTROL.items()) + [(t, t) for t in tx_u12]:
    try: info = get("https://rest.ensembl.org/lookup/id/%s?expand=1" % tx)
    except RuntimeError: print("skipped", tx); continue
    ex = sorted(info["Exon"], key=lambda e: e["start"]); strand = info["strand"]; ch = info["seq_region_name"]
    for k in range(len(ex) - 1):
        s, e = ex[k]["end"] + 1, ex[k + 1]["start"] - 1       # 1-based inclusive genomic intron
        seq = get("https://rest.ensembl.org/sequence/region/human/%s:%d..%d:%d" % (ch, s, e, strand))["seq"]
        no = k + 1 if strand == 1 else len(ex) - 1 - k
        u12 = int(any(c == ch and abs(bs - (s - 1)) <= 1 and abs(be - e) <= 1 for c, bs, be in bed.get(tx, ())))
        rows.append((name, tx, no, "%s:%d-%d:%d" % (ch, s, e, strand), u12, seq.upper()))
with open(sys.argv[2], "w") as f:
    for r in rows: f.write("\t".join(map(str, r)) + "\n")
print(len(rows), "introns")
