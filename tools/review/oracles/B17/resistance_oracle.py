"""META-RESIST-001 oracle.

ResFinder: the reference code itself - cgecore 2.0.1 ``cgecore.blaster.Blaster`` (the class ResFinder 4.7.3
calls for acquired genes) running BLAST+ ``blastn``. RGI: BLAST+ ``blastp`` with default settings plus the
classification rules of arpcard/rgi ``app/HomologModel.py`` and ``app/Base.py::results``.

Needs: blastn/blastp/makeblastdb (verified 2.12.0), Biopython, and cgecore importable
(``pip download --no-deps cgecore==2.0.1``, unzip, pass the directory as CGECORE_DIR).

Usage (run Python with -I; CGECORE_DIR is read from argv):
    python -I resistance_oracle.py gen N SEED                         > cases.jsonl
    dotnet run -c Release meta_blastp_driver.cs -- resfinder cases.jsonl results.jsonl
    python -I resistance_oracle.py check CGECORE_DIR cases.jsonl results.jsonl
    python -I resistance_oracle.py fixed CGECORE_DIR                  (values locked in the unit tests)
    python -I resistance_oracle.py genrgi N SEED                      > rgi.jsonl
    dotnet run -c Release meta_blastp_driver.cs -- rgi rgi.jsonl results.jsonl
    python -I resistance_oracle.py checkrgi rgi.jsonl results.jsonl

A results line returned by the C# side for the same case:
    ResFinder: {"hits": [[contig, gene, qstart, qend, identity, coverage, sstart, send], ...]}
    RGI:       {"hits": [[protein, model, category, bitscore], ...]}
"""
import json
import os
import random
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

AA = "ARNDCQEGHILKMFPSTWYV"


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def resfinder(cgecore, contigs, genes, min_cov=0.6, threshold=0.9, overlap=30):
    """Hits of cgecore's Blaster: [contig, gene, qstart, qend, identity, coverage, sstart, send].

    A gene may carry a third element, its antibiotic class: ResFinder keeps one database file per class and Blaster
    searches and selects each file separately (B17 A2-1)."""
    sys.path.insert(0, cgecore)
    from cgecore.blaster.blaster import Blaster
    with tempfile.TemporaryDirectory() as d:
        classes = {}
        for n, s, *c in genes:
            classes.setdefault(c[0] if c else "", []).append((n, s))
        names = [f"db{i}" for i in range(len(classes))]
        for name, members in zip(names, classes.values()):
            with open(f"{d}/{name}.fsa", "w") as f:
                for n, s in members:
                    f.write(f">{n}\n{s}\n")
        with open(f"{d}/q.fa", "w") as f:
            for n, s in contigs:
                f.write(f">{n}\n{s}\n")
        cwd = os.getcwd()
        os.chdir(d)
        try:
            results = Blaster(f"{d}/q.fa", names, d, f"{d}/out", min_cov=min_cov, threshold=threshold,
                              blast="blastn", allowed_overlap=overlap).results
        finally:
            os.chdir(cwd)
    out = []
    for h in (h for name in names if results[name] != "No hit found" for h in results[name].values()):
        cov = h["split_length"] / h["sbjct_length"] if "split_length" in h else h["coverage"]
        out.append([h["contig_name"], h["sbjct_header"], h["query_start"], h["query_end"],
                    h["perc_ident"] / 100, cov, h["sbjct_start"], h["sbjct_end"]])
    return out


def dna(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(rng, s, sub, indels):
    s = [rng.choice("ACGT".replace(c, "")) if rng.random() < sub else c for c in s]
    for _ in range(indels):
        p = rng.randrange(40, len(s) - 40)
        k = rng.randint(1, 3)
        if rng.random() < 0.5:
            del s[p:p + k]
        else:
            s[p:p] = dna(rng, k)
    return "".join(s)


def gen(n, seed):
    rng = random.Random(seed)
    for _ in range(n):
        genes = []
        for g in range(rng.randint(1, 4)):
            base = dna(rng, rng.randint(150, 500))
            genes.append([f"gene{g}a", base])
            if rng.random() < 0.4:  # allele / truncated variant of the same gene
                v = mutate(rng, base, rng.choice([0.005, 0.02, 0.06]), 0)
                if rng.random() < 0.4:
                    v = v[: int(len(v) * rng.uniform(0.6, 0.95))]
                genes.append([f"gene{g}b", v])
        classes = rng.randint(1, 3)      # database files
        genes = [[n, s, f"class{rng.randrange(classes)}"] for n, s in genes]
        contigs = []
        for c in range(rng.randint(1, 3)):
            parts = [dna(rng, rng.randint(0, 200))]
            for _ in range(rng.randint(0, 3)):
                name, s, _ = rng.choice(genes)
                s = mutate(rng, s, rng.choice([0, 0, 0.01, 0.03, 0.07, 0.12]), rng.choice([0, 0, 0, 1, 2]))
                mode = rng.random()
                if mode < 0.2:  # truncated copy
                    a = int(len(s) * rng.uniform(0, 0.6))
                    s = s[a:a + int(len(s) * rng.uniform(0.25, 0.8))]
                elif mode < 0.3:  # interrupted gene: two pieces separated by a long insertion
                    a = len(s) // 2
                    s = s[:a] + dna(rng, 600) + s[a:]
                if rng.random() < 0.5:
                    s = rc(s)
                parts += [s, dna(rng, rng.randint(0, 150))]
            contigs.append([f"c{c}", "".join(parts) or dna(rng, 50)])
        yield {"contigs": contigs, "genes": genes,
               "identity": rng.choice([0.8, 0.9, 0.9, 0.98]), "coverage": rng.choice([0.4, 0.6, 0.6, 0.9])}


def check(cgecore, cases, results):
    exact = hits = 0
    bad = []
    for i, (cl, rl) in enumerate(zip(open(cases), open(results), strict=True)):
        c, r = json.loads(cl), json.loads(rl)
        want = sorted(resfinder(cgecore, c["contigs"], c["genes"], c["coverage"], c["identity"]))
        got = sorted(r["hits"])
        hits += len(want)
        same = len(want) == len(got) and all(
            w[:4] == g[:4] and w[6:] == g[6:] and abs(w[4] - g[4]) < 1e-12 and abs(w[5] - g[5]) < 1e-12
            for w, g in zip(want, got))
        exact += same
        if not same:
            bad.append((i, want, got))
    print(f"cases {exact + len(bad)}, identical {exact}, differing {len(bad)}, reference hits {hits}")
    for i, w, g in bad[:8]:
        print(f"case {i}\n  ref  {w}\n  c#   {g}")


def blastp(queries, models):
    """{query: [(model, bitscore, identities, columns, qstart, qend, sstart, send)]} under blastp defaults (as RGI)."""
    with tempfile.TemporaryDirectory() as d:
        for name, seqs in (("q.fa", queries), ("db.fa", models)):
            with open(f"{d}/{name}", "w") as f:
                for i, s in seqs:
                    f.write(f">{i}\n{s}\n")
        subprocess.run(["makeblastdb", "-in", f"{d}/db.fa", "-dbtype", "prot"], check=True, capture_output=True)
        xml = subprocess.run(["blastp", "-query", f"{d}/q.fa", "-db", f"{d}/db.fa", "-outfmt", "5"],
                             check=True, capture_output=True, text=True).stdout
    out = {}
    for it in ET.fromstring(xml).iter("Iteration"):
        rows = out.setdefault(it.findtext("Iteration_query-def"), [])
        for hit in it.iter("Hit"):
            for h in hit.iter("Hsp"):
                v = lambda k: h.findtext("Hsp_" + k)
                rows.append((hit.findtext("Hit_def"), float(v("bit-score")), int(v("identity")), int(v("align-len")),
                             int(v("query-from")), int(v("query-to")), int(v("hit-from")), int(v("hit-to"))))
    return out


def rgi(queries, models):
    """RGI homolog classification: [protein, model, category, bitscore, qstart, qend, sstart, send] of every HSP of
    the best category per protein (HomologModel.py classifies every HSP; Base.results keeps the best category)."""
    hsps = blastp(queries, [[m[0], m[1]] for m in models])
    info = {m[0]: (m[1], m[2]) for m in models}
    rows = []
    for q, qs in queries:
        cand = []
        for mid, bits, ident, cols, *coords in hsps.get(q, []):
            seq, cut = info[mid]
            perfect = qs.upper() == seq.upper() or (ident == cols == len(seq))
            cat = "Perfect" if perfect else "Strict" if bits >= cut else "Loose"
            cand.append([q, mid, cat, bits, *coords])
        for cat in ("Perfect", "Strict", "Loose"):
            sel = [c for c in cand if c[2] == cat]
            if sel:
                rows += sel
                break
    return rows


def genrgi(n, seed):
    rng = random.Random(seed)

    def prot(k):
        return "".join(rng.choice(AA) for _ in range(k))

    def mut(s, p):
        return "".join(rng.choice(AA) if rng.random() < p else c for c in s)

    for _ in range(n):
        base = prot(rng.randint(60, 250))
        models = [["m0", base, rng.randint(60, 400)]]
        for i in range(1, rng.randint(2, 5)):
            s = mut(base, rng.choice([0.02, 0.2, 0.5])) if rng.random() < 0.6 else prot(rng.randint(60, 250))
            models.append([f"m{i}", s, rng.randint(40, 450)])
        queries = []
        for i in range(rng.randint(1, 4)):
            s = rng.choice(models)[1]
            mode = rng.random()
            if mode < 0.25:
                q = s
            elif mode < 0.35:
                q = prot(rng.randint(1, 30)) + s + prot(rng.randint(1, 30))
            elif mode < 0.45:
                q = s[rng.randrange(0, len(s) // 3):]
            elif mode < 0.6:  # two copies of a model region: several HSPs per model
                q = mut(s, 0.1) + prot(rng.randint(0, 40)) + mut(s[: len(s) // 2], 0.15)
            elif mode < 0.7:
                p = rng.randrange(len(s))
                q = mut(s[:p], 0.05) + rng.choice(AA) * rng.randint(10, 40) + mut(s[p:], 0.3)
            else:
                q = mut(s, rng.choice([0.01, 0.1, 0.3]))
            queries.append([f"q{i}", q])
        yield {"models": models, "queries": queries}


def checkrgi(cases, results):
    key = lambda h: (h[0], h[1], h[4:])
    exact = hits = 0
    bad = []
    for i, (cl, rl) in enumerate(zip(open(cases), open(results), strict=True)):
        c, r = json.loads(cl), json.loads(rl)
        want = sorted(rgi(c["queries"], c["models"]), key=key)
        got = sorted(r["hits"], key=key)
        hits += len(want)
        same = len(want) == len(got) and all(
            w[:3] == g[:3] and w[4:] == g[4:] and abs(w[3] - g[3]) < 1e-3 for w, g in zip(want, got))
        exact += same
        if not same:
            bad.append((i, want, got))
    print(f"cases {exact + len(bad)}, identical {exact}, differing {len(bad)}, reference hits {hits}")
    for i, w, g in bad[:8]:
        print(f"case {i}\n  ref  {w}\n  c#   {g}")


if __name__ == "__main__":
    cmd, args = sys.argv[1], sys.argv[2:]
    if cmd in ("gen", "genrgi"):
        for case in (gen if cmd == "gen" else genrgi)(int(args[0]), int(args[1])):
            print(json.dumps(case))
    elif cmd == "check":
        check(*args)
    elif cmd == "checkrgi":
        checkrgi(*args)
    elif cmd == "fixed":
        rng = random.Random(7)
        gene = dna(rng, 120)
        other = dna(rng, 100)
        flank = lambda k: dna(rng, k)
        sub = lambda s, ps: "".join(("A" if c != "A" else "C") if i in ps else c for i, c in enumerate(s))
        f1, f2, f3, f4 = flank(40), flank(30), flank(25), flank(35)
        genes = [["geneA", gene], ["geneB", other]]
        contigs = {
            "two_loci_both_strands": f1 + sub(gene, {10, 50, 90}) + f2 + rc(other) + f3,
            "indel": f1 + gene[:60] + gene[63:] + f4,
            "edge_70": f4 + gene[:84],
            "edge_50": f4 + gene[:60],
            "split_one_contig": f1 + gene[:50] + flank(300) + gene[50:] + f2,
        }
        print("geneA", gene)
        print("geneB", other)
        for name, seq in contigs.items():
            print(name, seq)
            print("   ", resfinder(args[0], [[name, seq]], genes))
        prng = random.Random(11)
        prot = "".join(prng.choice(AA) for _ in range(80))
        variant = "".join(("A" if c != "A" else "G") if i % 10 == 5 else c for i, c in enumerate(prot))
        queries = [["perfect", prot], ["flanked", "MKV" + prot + "LLT"], ["variant", variant], ["fragment", prot[:30]]]
        print("protein", prot)
        for name, seq in queries:
            print(name, seq, blastp([[name, seq]], [["m", prot]]).get(name))
        allele = sub(gene, {5})
        print("alleles", resfinder(args[0], [["c", f1 + gene + f2]], [["exact", gene], ["allele", allele]]))
        # B17 A2-1 (auditor repro): two classes with genes 98 % identical; one contig carrying the first.
        arng = random.Random(21)
        gene_a = dna(arng, 600)
        gene_b = sub(gene_a, set(range(20, 600, 50)))
        contig = dna(arng, 60) + gene_a + dna(arng, 60)
        print("geneA(600)", gene_a)
        print("contig", contig)
        print("two classes", resfinder(args[0], [["c", contig]],
                                       [["geneA", gene_a, "aminoglycoside"], ["geneB", gene_b, "quinolone"]]))
        print("one file", resfinder(args[0], [["c", contig]], [["geneA", gene_a], ["geneB", gene_b]]))
