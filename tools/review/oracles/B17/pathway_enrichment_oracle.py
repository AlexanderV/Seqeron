"""META-PATHWAY-001 oracle: hypergeometric ORA + Benjamini-Hochberg.

References: enrichit 0.2.8 ora_gson (clusterProfiler engine; via pathway_enrichment_enrichit.R), GSEApy 1.3.2
calc_pvalues, SciPy 1.18.1 hypergeom.sf / false_discovery_control.

  python pathway_enrichment_oracle.py gen  <dir>   # writes cases.json and cases.tsv
  Rscript pathway_enrichment_enrichit.R <enrichit dir> <dir>/cases.tsv <dir>/r.tsv
  python pathway_enrichment_oracle.py check <dir>  # compares r.tsv and cs.json (FindPathwayEnrichment output:
        {case: [[pathway, x, M, n, N, p, padj], ...]}, produced from cases.json by any C# driver)
  python pathway_enrichment_oracle.py fixed        # values locked by the unit tests
"""
import json, random, sys
from scipy.stats import hypergeom, false_discovery_control


def reference(c):
    """SciPy restatement of the conventions for every option combination."""
    db = {k: set(v) for k, v in c["db"].items()}
    annotated = set().union(*db.values())
    bg = set(c["background"] or [])
    if not bg:
        bg = annotated
    elif c["restrict"]:
        bg &= annotated
    q = set(c["query"]) & bg
    rows = []
    for k, m in db.items():
        m &= bg
        if not c["min"] <= len(m) <= c["max"]:
            continue
        x = len(q & m)
        p = float(hypergeom.sf(x - 1, len(bg), len(m), len(q))) if x > 0 else 1.0
        rows.append([k, x, len(m), len(q), len(bg), p, 1.0])
    tested = [r for r in rows if c["all"] or r[1] > 0]
    if tested:
        for r, a in zip(tested, false_discovery_control([r[5] for r in tested], method="bh")):
            r[6] = float(a)
    return rows


def gen(d, count=600):
    rng = random.Random(20261223)
    cases = {}
    for i in range(count):
        genes = [f"g{j}" for j in range(rng.randint(8, 120))]
        db = {f"P{k}": rng.sample(genes, rng.randint(1, len(genes) // 2)) for k in range(rng.randint(1, 12))}
        first = rng.choice(list(db.values()))
        query = rng.sample(genes, rng.randint(1, len(genes) // 2)) + rng.sample(first, rng.randint(1, len(first)))
        query += [f"z{j}" for j in range(rng.randint(0, 5))]  # genes outside every universe
        background = None
        if rng.random() < 0.6:
            background = rng.sample(genes, rng.randint(len(genes) // 2, len(genes))) + [f"u{j}" for j in range(rng.randint(0, 40))]
        sized = rng.random() < 0.3
        cases[str(i)] = dict(query=query, db=db, background=background,
                             min=rng.randint(1, 5) if sized else 1, max=rng.randint(10, 40) if sized else 10**9,
                             restrict=background is not None and (sized or rng.random() < 0.5), all=rng.random() < 0.2)
    json.dump(cases, open(f"{d}/cases.json", "w"))
    with open(f"{d}/cases.tsv", "w") as f:
        for i, c in cases.items():
            for k in ("min", "max"):
                f.write(f"{i}\topt\t{k}\t{c[k]}\n")
            f.write(f"{i}\topt\trestrict\t{int(c['restrict'])}\n")
            for g in c["query"]:
                f.write(f"{i}\tquery\t.\t{g}\n")
            for g in c["background"] or []:
                f.write(f"{i}\tbg\t.\t{g}\n")
            for k, m in c["db"].items():
                for g in m:
                    f.write(f"{i}\tdb\t{k}\t{g}\n")


def close(a, b):
    return abs(a - b) <= 1e-10 * max(abs(a), abs(b))


def check(d):
    from gseapy.stats import calc_pvalues
    cases = json.load(open(f"{d}/cases.json"))
    cs = json.load(open(f"{d}/cs.json"))
    r = {}
    for line in open(f"{d}/r.tsv"):
        i, k, x, m, n, N, p, a = line.rstrip("\n").split("\t")
        r.setdefault(i, {})[k] = (int(x), int(m), int(n), int(N), float(p), float(a))
    bad, rows, r_rows, g_rows = [], 0, 0, 0
    for i, c in cases.items():
        got = {row[0]: row[1:] for row in cs[i]}
        want = {row[0]: row[1:] for row in reference(c)}
        if got.keys() != want.keys():
            bad.append((i, "keys"))
            continue
        for k, w in want.items():
            g = got[k]
            rows += 1
            if g[:4] != w[:4] or not close(g[4], w[4]) or not close(g[5], w[5]):
                bad.append((i, k, g, w))
        # enrichit: only sets with Count > 0, BH over them; in force-universe mode its size filter sees unrestricted sets.
        sized = c["min"] > 1 or c["max"] < 10**9
        if not c["all"] and not (sized and c["background"] and not c["restrict"]):
            for k, w in r.get(i, {}).items():
                r_rows += 1
                g = got.get(k)
                if g is None or tuple(g[:4]) != w[:4] or not close(g[4], w[4]) or not close(g[5], w[5]):
                    bad.append((i, k, "R", g, w))
            if {k for k, g in got.items() if g[0] > 0} != set(r.get(i, {})):
                bad.append((i, "R keys"))
        # GSEApy: background used as supplied, query intersected with it.
        if c["background"] and not c["restrict"]:
            bg = set(c["background"])
            sets = {k: sorted(set(m) & bg) for k, m in c["db"].items() if set(m) & bg}
            res = list(calc_pvalues(set(c["query"]), sets, background=bg))  # (term, p, odds, x, m, hits) columns
            for k, v in zip(*res[:2]) if res else ():
                if k in got:
                    g_rows += 1
                    if not close(got[k][4], float(v)):
                        bad.append((i, k, "gseapy", got[k][4], v))
    print(f"cases {len(cases)}; rows vs SciPy {rows}; vs enrichit {r_rows}; vs GSEApy {g_rows}; mismatches {len(bad)}")
    for b in bad[:10]:
        print(b)


def fixed():
    def sf(x, N, M, n):
        return float(hypergeom.sf(x - 1, N, M, n))
    for t in [(20, 8000, 400, 100), (1, 20000, 1, 1), (60, 20000, 500, 300), (300, 20000, 500, 500),
              (5, 20000, 19990, 10), (900, 20000, 10000, 1500), (2, 20000, 3, 2), (150, 20000, 2000, 200),
              (1, 10, 0, 3), (1, 10, 5, 0), (1, 0, 0, 0)]:
        print("sf x=%d N=%d M=%d n=%d" % t, repr(sf(*t)))
    q = "g1 g2 g3 z1 z2".split()
    db = {"P1": "g1 g2 g3 g4 g5".split(), "P2": "g1 g6 g7".split(), "P3": "g2 g3 g8 y1".split(), "P4": "g9 g10".split()}
    bg = [f"g{i}" for i in range(1, 11)]
    for name, kw in [("background", {}), ("default", dict(background=None)), ("restrict", dict(restrict=True)),
                     ("all", dict(all=True)), ("size3to4", dict(min=3, max=4))]:
        c = dict(query=q, db=db, background=bg, restrict=False, all=False, min=0, max=10**9)
        c.update(kw)
        print(name, reference(c))


if __name__ == "__main__":
    if sys.argv[1] == "fixed":
        fixed()
    else:
        {"gen": gen, "check": check}[sys.argv[1]](sys.argv[2])
