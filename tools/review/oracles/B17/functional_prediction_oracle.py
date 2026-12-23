"""META-FUNC-001 oracle: BLAST+ blastp (default settings; -comp_based_stats 0-3 and -seg varied) for
PredictFunctionsByAlignment, SciPy/Biopython for the helpers.

Run: python -I functional_prediction_oracle.py gen N SEED      > cases.jsonl
     dotnet run -c Release meta_blastp_driver.cs -- func cases.jsonl results.jsonl
     python -I functional_prediction_oracle.py check cases.jsonl results.jsonl
     python -I functional_prediction_oracle.py fixed            (values locked in the unit tests)
(verified with ncbi-blast+ 2.12.0, Biopython 1.88, SciPy 1.18.1; needs makeblastdb/blastp on PATH)

A results line is what the C# side returns for the same case:
    {"hits": {queryId: [referenceId, evalue, bitscore]}}
"""
import json
import math
import os
import random
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

AA = "ARNDCQEGHILKMFPSTWYV"


def blastp(queries, refs, max_evalue=10.0, cbs=2, seg=False, extra=()):
    """Best hit per query {qid: (refid, evalue, bitscore, score)}: the first hit of blastp's report."""
    with tempfile.TemporaryDirectory() as d:
        for name, seqs in (("q.fa", queries), ("db.fa", refs)):
            with open(os.path.join(d, name), "w") as f:
                for i, s in seqs:
                    f.write(f">{i}\n{s}\n")
        subprocess.run(["makeblastdb", "-in", f"{d}/db.fa", "-dbtype", "prot"], check=True, capture_output=True)
        xml = subprocess.run(
            ["blastp", "-query", f"{d}/q.fa", "-db", f"{d}/db.fa", "-comp_based_stats", str(cbs),
             "-seg", "yes" if seg else "no", "-evalue", str(max_evalue), "-outfmt", "5", *extra],
            check=True, capture_output=True, text=True).stdout
    best = {}
    for it in ET.fromstring(xml).iter("Iteration"):
        hit = it.find("Iteration_hits/Hit")
        if hit is not None:
            h = hit.find("Hit_hsps/Hsp")
            best[it.findtext("Iteration_query-def")] = (
                hit.findtext("Hit_def"), float(h.findtext("Hsp_evalue")), float(h.findtext("Hsp_bit-score")),
                int(h.findtext("Hsp_score")))
    return best


def mutate(rng, s, rate):
    out = []
    for c in s:
        r = rng.random()
        if r < rate * 0.1:
            continue
        if r < rate * 0.2:
            out.append(c + rng.choice(AA))
        elif r < rate:
            out.append(rng.choice(AA))
        else:
            out.append(c)
    return "".join(out) or "A"


def gen(n, seed):
    rng = random.Random(seed)
    for _ in range(n):
        refs = [(f"r{i}", "".join(rng.choice(AA) for _ in range(rng.randint(20, 300))))
                for i in range(rng.randint(1, 12))]
        queries = []
        for j in range(rng.randint(1, 5)):
            src = rng.choice(refs)[1]
            a = rng.randrange(len(src) // 2 + 1)
            core = mutate(rng, src[a:a + rng.randint(10, len(src))], rng.random() * 0.8)
            flank = lambda: "".join(rng.choice(AA) for _ in range(rng.choice([0, 0, 5, 40])))
            query = flank() + core + flank()
            if rng.random() < 0.2:  # low-complexity insert
                p = rng.randrange(len(query))
                query = query[:p] + rng.choice(AA) * rng.randint(10, 30) + query[p:]
            queries.append((f"q{j}", query))
        print(json.dumps({"queries": queries, "refs": refs, "cbs": rng.choice([0, 1, 2, 2, 2, 3]),
                          "seg": rng.random() < 0.3}))


def check(cases, results):
    total = hits = bad = 0
    worst_e = worst_b = 0.0
    for case, res in zip(open(cases), open(results)):
        case, res = json.loads(case), json.loads(res)["hits"]
        ref = blastp(case["queries"], case["refs"], cbs=case["cbs"], seg=case["seg"])
        for qid, _ in case["queries"]:
            total += 1
            a, b = ref.get(qid), res.get(qid)
            if a is None and b is None:
                continue
            if a is None or b is None or a[0] != b[0]:
                bad += 1
                print("MISMATCH", qid, "blast", a, "seqeron", b)
                continue
            hits += 1
            worst_e = max(worst_e, abs(b[1] - a[1]) / a[1] if a[1] else abs(b[1]))
            worst_b = max(worst_b, abs(b[2] - a[2]) / a[2])
    print(f"queries={total} common_hits={hits} mismatches={bad} max_rel_evalue={worst_e:.3g} max_rel_bits={worst_b:.3g}")


def fixed():
    from Bio.Align import substitution_matrices
    from scipy.stats import entropy, hypergeom

    m = substitution_matrices.load("BLOSUM62")
    print("diagonal", {c: int(m[c, c]) for c in m.alphabet})
    lam, k = 0.3176, 0.134
    for s, qlen, n in ((33, 3, 3), (22, 6, 6), (33, 3, 1003)):
        print(f"S={s} m={qlen} n={n} bits={(lam * s - math.log(k)) / math.log(2)!r} E={k * qlen * n * math.exp(-lam * s)!r}")
    print("entropy [2,1,1]", float(entropy([2, 1, 1])))
    print("hypergeom N=8000 M=400 n=100 x=20", float(hypergeom.sf(19, 8000, 400, 100)))
    refs = [("lysozyme", "KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKKIVSDGNGMNAWVAWRNRCKGTDVQAWIRGCRL"),
            ("lactalbumin", "KQFTKCELSQLLKDIDGYGGIALPELICTMFHTSGYDTQAIVENNESTEYGLFQISNKLWCKSSQVPQSRNICDISCDKFLDDDITDDIMCAKKILDIKGIDYWLAHKALCTEKLEQWLCEKL"),
            ("ubiquitin", "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG")]
    queries = [("q1", "KVFERCELARTLKRLGMDGYRGISLANWMCLAKWESGYNTRATNYNAGDRSTDYGIFQINSRYWCNDGKTPGAVNACHLSCSALLQDNIADAVACAKRVVRDPQGIRAWVAWRNRCQNRDVRQYVQGCGV"),
               ("q2", "MQIFVKTLTGKTITLEVESSDTIDNVKSKIQDKEGIPPDQ"), ("q3", "GGGGGGPPPPPP")]
    print("blastp", blastp(queries, refs))


if __name__ == "__main__":
    if sys.argv[1] == "gen":
        gen(int(sys.argv[2]), int(sys.argv[3]))
    elif sys.argv[1] == "check":
        check(sys.argv[2], sys.argv[3])
    else:
        fixed()
