"""Oracle of BlastNucleotideSearch: BLAST+ 2.12.0 ``blastn`` (default megablast task, ``-dust no -subject``).

Usage:
    python -I blastn_oracle.py gen N SEED            > cases.jsonl   # includes tandem repeats and N/R/Y codes
    python -I blastn_oracle.py plain N SEED          > cases.jsonl   # ambiguity codes replaced, no tandem inserts
    python -I blastn_oracle.py wide N SEED           > cases.jsonl   # word sizes 4-48, many ambiguity codes, long queries
    python -I blastn_oracle.py samb N SEED           > cases.jsonl   # IUPAC codes and N runs in the subjects
    dotnet run -c Release blastn_driver.cs -- cases.jsonl results.jsonl
    python -I blastn_oracle.py check cases.jsonl results.jsonl
"""
import json
import random
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

def dna(rng, n, low=False):
    if low:
        unit = "".join(rng.choice("ACGT") for _ in range(rng.randint(1, 6)))
        return (unit * (n // len(unit) + 1))[:n]
    return "".join(rng.choice("ACGT") for _ in range(n))

def mutate(rng, s, sub, indel, maxlen):
    out = []
    for c in s:
        r = rng.random()
        if r < indel / 2:
            continue
        if r < indel:
            out.append(dna(rng, rng.randint(1, maxlen)))
        out.append(rng.choice("ACGT".replace(c, "") if c in "ACGT" else "ACGT") if rng.random() < sub else c)
    return "".join(out) or "A"

RC = str.maketrans("ACGTRYN", "TGCAYRN")

def gen(n, seed, plain=False):
    rng = random.Random(seed)
    for _ in range(n):
        low = rng.random() < 0.15 and not plain
        base = dna(rng, rng.randint(40, 700))
        if low:
            p = rng.randrange(len(base))
            base = base[:p] + dna(rng, rng.randint(30, 150), True) + base[p:]
        subjects = [base]
        for i in range(rng.randint(0, 3)):
            subjects.append(mutate(rng, base, rng.choice([0.005, 0.03, 0.1]), rng.choice([0, 0.005, 0.02]), 4)
                            if rng.random() < 0.7 else dna(rng, rng.randint(40, 300)))
        parts = [dna(rng, rng.randint(0, 200))]
        for _ in range(rng.randint(1, 4)):
            s = rng.choice(subjects)
            a = rng.randrange(0, max(1, len(s) // 2))
            piece = s[a:rng.randint(a + 30, len(s) + 30)]
            mode = rng.random()
            piece = mutate(rng, piece, rng.choice([0, 0.01, 0.03, 0.08, 0.15]), rng.choice([0, 0, 0.005, 0.02, 0.05]),
                           rng.choice([1, 3, 8]))
            if mode < 0.2:  # large insertion
                p = rng.randrange(len(piece))
                piece = piece[:p] + dna(rng, rng.randint(5, 80)) + piece[p:]
            elif mode < 0.3:  # deletion
                p = rng.randrange(len(piece))
                piece = piece[:p] + piece[p + rng.randint(5, 80):]
            elif mode < 0.4:  # internal duplication
                p = rng.randrange(len(piece))
                piece = piece[:p] + piece[max(0, p - rng.randint(5, 80)):]
            if rng.random() < 0.15:
                p = rng.randrange(max(1, len(piece)))
                piece = piece[:p] + rng.choice(["N", "NNNNN", "R", "Y"]) + piece[p + 1:]
            if rng.random() < 0.5:
                piece = piece[::-1].translate(RC)
            parts.append(piece)
            parts.append(dna(rng, rng.choice([0, 0, 1, 20, 200])))
        query = "".join(parts) or "ACGT"
        if plain:
            query = query.replace("N", "A").replace("R", "G").replace("Y", "C")
        yield {"query": query, "subjects": subjects, "word": rng.choice([28, 28, 28, 11, 16]),
               "evalue": rng.choice([10, 10, 10, 1e-20]), "pid": rng.choice([0, 0, 80, 90, 95])}

def wide(n, seed):
    """Every lookup table type (small / megablast, direct / aligned / general extension) and the diagonal hash."""
    rng = random.Random(seed)
    for i, c in enumerate(gen(n, seed + 2)):
        c["word"] = rng.choice([4, 7, 8, 9, 10, 11, 12, 15, 20, 24, 28, 32, 48])
        q = list(c["query"])
        for _ in range(rng.choice([0, 0, 3, 15, 40])):
            q[rng.randrange(len(q))] = rng.choice("NRYKMSWBDHV")
        c["query"] = "".join(q)
        if i % 10 == 0:
            c["query"] += dna(rng, rng.choice([3000, 6000, 12000, 30000])) + c["query"][:200]
        if c["word"] <= 8:
            c["query"] = c["query"][:600]
        yield c

def samb(n, seed):
    """Ambiguity codes in the subjects: blastn -subject packs them as pseudo-random bases for seeding."""
    rng = random.Random(seed)
    for c in gen(n, seed):
        subjects = []
        for s in c["subjects"]:
            s = list(s)
            for _ in range(rng.choice([1, 3, 8])):
                p = rng.randrange(len(s))
                if rng.random() < 0.3:
                    s[p:p + rng.randint(2, 30)] = "N" * rng.randint(2, 30)
                else:
                    s[p] = rng.choice("NRYKMSWBDHV")
            subjects.append("".join(s))
        c["subjects"] = subjects
        yield c

def blastn(c):
    with tempfile.TemporaryDirectory() as d:
        open(f"{d}/q.fa", "w").write(f">q\n{c['query']}\n")
        open(f"{d}/s.fa", "w").write("".join(f">s{i}\n{s}\n" for i, s in enumerate(c["subjects"])))
        x = subprocess.run(["blastn", "-query", f"{d}/q.fa", "-subject", f"{d}/s.fa", "-outfmt", "5", "-dust", "no",
                            "-word_size", str(c["word"]), "-evalue", str(c["evalue"]), "-perc_identity", str(c["pid"])],
                           check=True, capture_output=True, text=True).stdout
    out = []
    for hit in ET.fromstring(x).iter("Hit"):
        sid = int((hit.findtext("Hit_def").split() + [""])[0].lstrip("s")) if hit.findtext("Hit_def").startswith("s") else int(hit.findtext("Hit_accession").split("_")[-1]) - 1
        for h in hit.iter("Hsp"):
            v = lambda k: h.findtext("Hsp_" + k)
            sf, st = int(v("hit-from")), int(v("hit-to"))
            out.append([sid, int(sf > st), int(v("score")), int(v("query-from")) - 1, int(v("query-to")) - 1,
                        min(sf, st) - 1, max(sf, st) - 1, int(v("identity")), int(v("gaps")), int(v("align-len")),
                        float(v("bit-score")), float(v("evalue"))])
    return out

if __name__ == "__main__":
    if sys.argv[1] in ("gen", "plain", "wide", "samb"):
        n, seed = int(sys.argv[2]), int(sys.argv[3])
        mode = sys.argv[1]
        for c in wide(n, seed) if mode == "wide" else samb(n, seed) if mode == "samb" else gen(n, seed, mode == "plain"):
            print(json.dumps(c))
    else:
        bad = total = hs = setbad = 0
        for i, (cl, rl) in enumerate(zip(open(sys.argv[2]), open(sys.argv[3]))):
            c, got = json.loads(cl), json.loads(rl)
            want = blastn(c)
            total += 1
            hs += len(want)
            eq = lambda a, b: a[:10] == b[:10] and abs(a[10] - b[10]) < 1e-3 * max(1, a[10]) and (abs(a[11] - b[11]) <= 1e-4 * a[11] or (a[11] == 0 and b[11] < 1e-180))
            if not (len(want) == len(got) and all(map(eq, want, got))):
                bad += 1
                if sorted(x[:10] for x in want) != sorted(x[:10] for x in got):
                    setbad += 1
                    if setbad <= int(sys.argv[4] if len(sys.argv) > 4 else 3):
                        print("case", i, c["word"], c["evalue"], c["pid"])
                        print(" only blast", [x for x in want if x[:10] not in [y[:10] for y in got]][:5])
                        print(" only c#   ", [x for x in got if x[:10] not in [y[:10] for y in want]][:5])
                elif bad - setbad <= 2:
                    print("order/stat case", i, want[:4], got[:4])
        print(f"cases {total}, differing {bad} (hit sets differing {setbad}), reference HSPs {hs}")
