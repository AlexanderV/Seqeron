#!/usr/bin/env python3
"""ANNOT-REPEATLIB-001 evidence: planted-copy benchmark of RepeatLibraryAnnotator vs blastn vs a Smith-Waterman oracle.

Usage: repeatlib_compare.py <Dfam-RepeatMasker.lib> <workdir> <repeatlib_driver.dll> [seed]
Not part of the product; needs Biopython (PairwiseAligner) and NCBI BLAST+ (makeblastdb, blastn).
Truth: 90 mutated fragments of 45 random library consensuses planted into a 150 kb random background (GC 41%),
divergence 5..30% (substitutions ts:tv 2:1 + indels at d/8 of events, 1-3 bp), random strand.
"""
import json, os, random, subprocess, sys, statistics, collections
from Bio import Align

lib_path, work, driver = sys.argv[1:4]
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
os.makedirs(work, exist_ok=True)
rnd = random.Random(seed)
COMP = str.maketrans("ACGTN", "TGCAN")
rc = lambda s: s.translate(COMP)[::-1]

fam = []  # (name, label, seq)
name = label = None; parts = []
for line in open(lib_path):
    if line[0] == ">":
        if name: fam.append((name, label, "".join(parts)))
        h = line[1:].split()[0]; name, _, label = h.partition("#"); parts = []
    else:
        parts.append(line.strip().upper())
fam.append((name, label, "".join(parts)))
usable = [f for f in fam if 250 <= len(f[2]) <= 6000 and set(f[2]) <= set("ACGT")]
chosen = rnd.sample(usable, 45)

def mutate(s, d):
    out = []; i = 0
    while i < len(s):
        r = rnd.random()
        if r < d / 8 / 2:           # deletion of 1-3 bp
            i += rnd.randint(1, 3); continue
        if r < d / 8:               # insertion of 1-3 bp
            out.append("".join(rnd.choice("ACGT") for _ in range(rnd.randint(1, 3))))
        if rnd.random() < d:
            b = s[i]
            ts = {"A": "G", "G": "A", "C": "T", "T": "C"}[b]
            out.append(ts if rnd.random() < 2 / 3 else rnd.choice([x for x in "ACGT" if x not in (b, ts)]))
        else:
            out.append(s[i])
        i += 1
    return "".join(out)

def background(n):
    return "".join(rnd.choices("ACGT", weights=[29.5, 20.5, 20.5, 29.5], k=n))

truth = []; seq = []; pos = 0
divs = [0.05, 0.10, 0.15, 0.20, 0.25, 0.30]
jobs = [(f, d) for f in chosen for d in rnd.sample(divs, 2)]
rnd.shuffle(jobs)
for f, d in jobs:
    gap = background(rnd.randint(300, 1500)); seq.append(gap); pos += len(gap)
    cons = f[2]; L = rnd.randint(150, min(len(cons), 1200)); st = rnd.randint(0, len(cons) - L)
    frag = cons[st:st + L]; mut = mutate(frag, d); strand = rnd.choice("+-")
    ins = mut if strand == "+" else rc(mut)
    truth.append(dict(name=f[0], label=f[1], start=pos, end=pos + len(ins), strand=strand, div=d, cons_start=st, cons_end=st + L))
    seq.append(ins); pos += len(ins)
seq.append(background(500)); query = "".join(seq)
open(f"{work}/planted.fa", "w").write(">planted\n" + query + "\n")
json.dump(truth, open(f"{work}/truth.json", "w"))
print("query", len(query), "bp; copies", len(truth))

# --- Seqeron (seeded) -------------------------------------------------------------------------------------------
def run_driver(tag, env=None):
    out = f"{work}/hits_{tag}.tsv"
    e = dict(os.environ); e.update(env or {})
    import time; t = time.time()
    subprocess.run(["dotnet", driver, lib_path, f"{work}/planted.fa", out], check=True, env=e, stderr=subprocess.DEVNULL)
    hits = []
    for l in open(out):
        f = l.rstrip("\n").split("\t")
        hits.append(dict(name=f[0], label=f[1], start=int(f[2]), end=int(f[3]), strand=f[4], score=int(f[5]), ident=float(f[6]), lstart=int(f[7]), lend=int(f[8])))
    return hits, time.time() - t
seq_hits, t_seq = run_driver("seeded")
np_hits, t_np = run_driver("noprune", {"NO_PRUNE": "1"})

# --- blastn against the same library --------------------------------------------------------------------------
subprocess.run(["makeblastdb", "-in", lib_path, "-dbtype", "nucl", "-out", f"{work}/db", "-parse_seqids"], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
import time; t = time.time()
subprocess.run(["blastn", "-task", "blastn", "-db", f"{work}/db", "-query", f"{work}/planted.fa", "-word_size", "11", "-reward", "2", "-penalty", "-3",
                "-gapopen", "5", "-gapextend", "2", "-dust", "no", "-evalue", "1e-5", "-max_target_seqs", "100000", "-num_threads", "4",
                "-outfmt", "6 sseqid qstart qend sstart send bitscore pident evalue", "-out", f"{work}/blast.tsv"], check=True)
t_blast = time.time() - t
blast_hits = []
for l in open(f"{work}/blast.tsv"):
    f = l.split("\t"); q0, q1 = sorted((int(f[1]), int(f[2])))
    blast_hits.append(dict(name=f[0].split("#")[0], label=f[0].partition("#")[2], start=q0 - 1, end=q1, score=float(f[5]), ident=float(f[6])))

# --- Smith-Waterman oracle (Biopython) for every planted copy ------------------------------------------------
al = Align.PairwiseAligner(); al.mode = "local"; al.match_score = 9; al.mismatch_score = -12
al.open_gap_score = -30; al.extend_gap_score = -5   # gap of k = -25 - 5k = GapOpen + k*GapExtend
for t_ in truth:
    cons = next(f[2] for f in fam if f[0] == t_["name"])
    w0, w1 = max(0, t_["start"] - 300), min(len(query), t_["end"] + 300)
    win = query[w0:w1]
    t_["oracle"] = max(al.score(cons, win), al.score(rc(cons), win))

json.dump(truth, open(f"{work}/truth.json", "w"))   # now with the oracle score

def cover(a0, a1, hits):
    """bases of [a0,a1) covered by the union of hits"""
    iv = sorted((max(a0, h["start"]), min(a1, h["end"])) for h in hits if h["end"] > a0 and h["start"] < a1)
    tot = 0; cur = None
    for s, e in iv:
        if cur is None: cur = [s, e]
        elif s <= cur[1]: cur[1] = max(cur[1], e)
        else: tot += cur[1] - cur[0]; cur = [s, e]
    return tot + (cur[1] - cur[0] if cur else 0)

def evaluate(hits, label):
    res = dict(method=label, hits=len(hits))
    per_div = collections.defaultdict(lambda: [0, 0]); dstart = []; dend = []; fam_ok = 0; label_ok = 0; rec = 0
    det = [t_ for t_ in truth if t_["oracle"] >= 225]
    found_det = 0
    for t_ in truth:
        span = t_["end"] - t_["start"]
        ov = [h for h in hits if h["end"] > t_["start"] and h["start"] < t_["end"]]
        ok = cover(t_["start"], t_["end"], ov) >= 0.5 * span
        per_div[t_["div"]][1] += 1
        if ok:
            per_div[t_["div"]][0] += 1; rec += 1
            best = max(ov, key=lambda h: min(h["end"], t_["end"]) - max(h["start"], t_["start"]))
            dstart.append(abs(best["start"] - t_["start"])); dend.append(abs(best["end"] - t_["end"]))
            top = max(ov, key=lambda h: h["score"])      # best-scoring overlapping hit
            fam_ok += top["name"] == t_["name"]; label_ok += top["label"] == t_["label"]
            if t_["oracle"] >= 225: found_det += 1
    in_truth = sum(cover(h["start"], h["end"], [dict(start=t_["start"], end=t_["end"]) for t_ in truth]) for h in hits)
    total = sum(h["end"] - h["start"] for h in hits)
    false_hits = sum(1 for h in hits if cover(h["start"], h["end"], [dict(start=t_["start"], end=t_["end"]) for t_ in truth]) < 0.5 * (h["end"] - h["start"]))
    res.update(recall=f"{rec}/{len(truth)}", recall_by_div={f"{k:.2f}": f"{v[0]}/{v[1]}" for k, v in sorted(per_div.items())},
               recall_of_oracle_detectable=f"{found_det}/{len(det)}", best_hit_name_correct=f"{fam_ok}/{rec}", best_hit_class_family_correct=f"{label_ok}/{rec}",
               base_precision=round(in_truth / total, 4) if total else None, hits_outside_truth=false_hits,
               median_abs_start_err=statistics.median(dstart) if dstart else None, median_abs_end_err=statistics.median(dend) if dend else None,
               p90_abs_start_err=sorted(dstart)[int(0.9 * len(dstart))] if dstart else None, p90_abs_end_err=sorted(dend)[int(0.9 * len(dend))] if dend else None)
    return res

out = dict(query_bp=len(query), copies=len(truth), oracle_detectable=sum(1 for t_ in truth if t_["oracle"] >= 225),
           seconds=dict(seeded=round(t_seq, 1), seeded_no_prune=round(t_np, 1), blastn=round(t_blast, 1)),
           results=[evaluate(seq_hits, "Seqeron seeded + prune"), evaluate(np_hits, "Seqeron seeded, no prune"), evaluate(blast_hits, "blastn 2.12 (word 11, +2/-3, 5/2, evalue 1e-5)")])
# score agreement of the C# SW hit with the Biopython oracle on the same family
agree = []
for t_ in truth:
    ov = [h for h in seq_hits if h["name"] == t_["name"] and h["end"] > t_["start"] and h["start"] < t_["end"]]
    if ov: agree.append(max(h["score"] for h in ov) - t_["oracle"])
out["score_minus_oracle_same_family"] = dict(n=len(agree), equal=sum(1 for a in agree if a == 0), min=min(agree) if agree else None, max=max(agree) if agree else None)
json.dump(out, open(f"{work}/result.json", "w"), indent=1)
print(json.dumps(out, indent=1))
