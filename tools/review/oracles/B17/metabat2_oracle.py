#!/usr/bin/env python3
"""Differential oracle for META-BIN-001: MetagenomicsAnalyzer.BinContigsMetaBat2 vs the metabat2 2.15 binary.

Needs `apt-get install metabat` (2.15) and a built Seqeron solution. Usage (from the repo root):
    python3 -I tools/review/oracles/B17/metabat2_oracle.py [cases] [first_seed]
Random communities (order-3 Markov genomes, 0-6 samples, with and without depth variances, random options) are
binned by both; the partitions of binned contigs and the contents of the `--unbinned` files (unbinned, tooShort,
lowDepth) must be identical. The C# side reads the same depth file with ParseMetaBatDepthTable; some contigs have no
depth line. `metabat2` is run with `-t 1 -v`
(without -v, 2.15 never accumulates the short-contig total and so discards all short-contig recruitment).
"""
import json, os, random, subprocess, sys, tempfile

RUNNER_CS = r'''
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;
var options = new JsonSerializerOptions { PropertyNameCaseInsensitive = true };
foreach (var file in File.ReadAllLines(args[0]))
{
    var data = JsonSerializer.Deserialize<Case>(File.ReadAllText(file), options)!;
    IEnumerable<MetagenomicsAnalyzer.MetaBatContig> contigs;
    var depth = Path.Combine(Path.GetDirectoryName(file)!, "depth.tsv");
    if (File.Exists(depth))
    {
        using var reader = new StreamReader(depth);
        var table = MetagenomicsAnalyzer.ParseMetaBatDepthTable(reader, data.Contigs[0].Var is null);
        contigs = MetagenomicsAnalyzer.ToMetaBatContigs(data.Contigs.Select(c => (c.Id, c.Seq)), table);
    }
    else
    {
        contigs = data.Contigs.Select(c => new MetagenomicsAnalyzer.MetaBatContig(c.Id, c.Seq, c.Mean, c.Var));
    }
    var r = MetagenomicsAnalyzer.BinContigsMetaBat2WithUnbinned(contigs, data.Options);
    File.WriteAllText(file + ".out", JsonSerializer.Serialize(new { Bins = r.Bins.Select(b => b.ContigIds), r.Unbinned, r.TooShort, r.LowDepth }));
}
record Contig(string Id, string Seq, double[] Mean, double[]? Var);
record Case(Contig[] Contigs, MetagenomicsAnalyzer.MetaBat2Options Options);
'''


def markov_genome(rng, gc, skew):
    """Order-3 Markov source: per-context base weights, biased to a GC content."""
    table = {}
    def draw(ctx):
        if ctx not in table:
            base = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
            table[ctx] = [w * rng.random() ** skew + 1e-3 for w in base]
        return rng.choices("ACGT", table[ctx])[0]
    def make(n):
        s = "AAA"
        out = []
        for _ in range(n):
            c = draw(s)
            out.append(c)
            s = s[1:] + c
        return "".join(out)
    return make


def make_case(seed):
    rng = random.Random(seed)
    genomes = rng.randint(2, 6)
    samples = rng.choice([0, 1, 2, 3, 3, 4, 6])
    cv_ext = samples > 0 and rng.random() < 0.3
    min_contig = rng.choice([1500, 2500, 2500])
    # One case in three: few genomes, many contigs and quiet depths, so that recruitment takes place.
    dense = rng.random() < 0.33
    if dense:
        genomes, samples = rng.randint(2, 4), rng.choice([3, 4, 6, 10])
        cv_ext = rng.random() < 0.3
    sources, depths = [], []
    for _ in range(genomes):
        sources.append(markov_genome(rng, rng.uniform(0.3, 0.7), rng.choice([0.5, 1, 2])))
        depths.append([rng.choice([0.2, 2, 8, 20, 45, 100]) * rng.uniform(0.8, 1.2) for _ in range(samples)])
    contigs = []
    for i in range(rng.randint(150, 320) if dense else rng.randint(8, 140)):
        g = rng.randrange(genomes)
        kind = rng.random()
        if kind < 0.18:
            length = rng.randint(800, min_contig - 1)
        elif kind < 0.97:
            length = int(min_contig * 2 ** rng.uniform(0, 2 if dense else 4))
        else:
            length = rng.randint(200000, 230000)
        seq = sources[g](length)
        if rng.random() < 0.08:
            p = rng.randrange(length - 50)
            seq = seq[:p] + "N" * 20 + seq[p + 20:].lower()
        noise = rng.choice([0.01, 0.03] if dense else [0.02, 0.1, 0.3])
        mean = [round(max(0.0, d * rng.gauss(1, noise)), 4) for d in depths[g]]
        var = None if cv_ext else [round(m * rng.uniform(0.1, 4), 4) for m in mean]
        contigs.append({"Id": f"c{i}", "Seq": seq, "Mean": mean, "Var": var if samples else None})
    options = {
        "MinContig": min_contig,
        "MaxP": rng.choice([95, 95, 80, 60]),
        "MinS": rng.choice([60, 60, 40, 90]),
        "MaxEdges": rng.choice([200, 200, 5, 20]),
        "PTnf": rng.choice([0, 0, 0, 90]),
        "NoAdd": rng.random() < 0.1,
        "MinCV": rng.choice([1, 1, 0.5]),
        "MinClusterSize": rng.choice([10000, 50000, 200000]),
        "Seed": rng.randint(1, 10 ** 6),
    }
    return {"Contigs": contigs, "Options": options}


def run_metabat(case, work):
    o, contigs = case["Options"], case["Contigs"]
    fasta = os.path.join(work, "a.fa")
    with open(fasta, "w") as f:
        for c in contigs:
            f.write(f">{c['Id']}\n{c['Seq']}\n")
    out = os.path.join(work, "cls.tsv")
    cmd = ["metabat2", "-i", fasta, "-o", out, "--saveCls", "--unbinned", "--noBinOut", "-l", "-v", "-t", "1",
           "-m", str(o["MinContig"]), "--maxP", str(o["MaxP"]), "--minS", str(o["MinS"]),
           "--maxEdges", str(o["MaxEdges"]), "--pTNF", str(o["PTnf"]), "-x", str(o["MinCV"]),
           "-s", str(o["MinClusterSize"]), "--seed", str(o["Seed"])]
    if o["NoAdd"]:
        cmd.append("--noAdd")
    n = len(contigs[0]["Mean"])
    if n:
        cv_ext = contigs[0]["Var"] is None
        depth = os.path.join(work, "depth.tsv")
        # One case in four: some contigs have no depth line.
        rng = random.Random(len(contigs) * 7919 + n)
        listed = [c for c in contigs if rng.random() < 0.95] if rng.random() < 0.25 else contigs
        with open(depth, "w") as f:
            if cv_ext:
                f.write("contigName\t" + "\t".join(f"s{i}" for i in range(n)) + "\n")
                for c in listed:
                    f.write(c["Id"] + "\t" + "\t".join(map(str, c["Mean"])) + "\n")
                cmd.append("--cvExt")
            else:
                f.write("contigName\tcontigLen\ttotalAvgDepth\t" + "\t".join(f"s{i}\ts{i}-var" for i in range(n)) + "\n")
                for c in listed:
                    cols = [c["Id"], str(len(c["Seq"])), str(sum(c["Mean"]))]
                    for m, v in zip(c["Mean"], c["Var"]):
                        cols += [str(m), str(v)]
                    f.write("\t".join(cols) + "\n")
        cmd += ["-a", depth]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    if r.returncode != 0 or not os.path.exists(out):
        raise RuntimeError(r.stdout[-2000:] + r.stderr[-2000:])
    clusters = {}
    for line in open(out):
        name, label = line.split()
        if label != "0":
            clusters.setdefault(label, set()).add(name)
    sizes = {c["Id"]: len(c["Seq"]) for c in contigs}
    def labels(suffix):
        path = out + "." + suffix
        return [line.strip() for line in open(path) if line.strip()] if os.path.exists(path) else []

    # metabat2 writes lowDepth only when it reads a depth file.
    return {"Bins": sorted(sorted(m) for m in clusters.values() if sum(sizes[x] for x in m) >= o["MinClusterSize"]),
            "Unbinned": labels("unbinned"), "TooShort": labels("tooShort"), "LowDepth": labels("lowDepth")}


def main():
    cases = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    first = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    repo = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../.."))
    work = tempfile.mkdtemp(prefix="mb2_")  # honours TMPDIR
    runner = os.path.join(work, "runner")
    os.makedirs(runner)
    project = os.path.join(repo, "src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj")
    with open(os.path.join(runner, "runner.csproj"), "w") as f:
        f.write(f'<Project Sdk="Microsoft.NET.Sdk"><PropertyGroup><OutputType>Exe</OutputType>'
                f'<TargetFramework>net10.0</TargetFramework><ImplicitUsings>enable</ImplicitUsings>'
                f'<Nullable>enable</Nullable></PropertyGroup><ItemGroup><ProjectReference Include="{project}" />'
                f'</ItemGroup></Project>')
    with open(os.path.join(runner, "Program.cs"), "w") as f:
        f.write(RUNNER_CS)
    expected, files = [], []
    stats = {"cases": 0, "bins": 0, "multi_bins": 0, "contigs_binned": 0, "short_recruited": 0}
    for k in range(cases):
        case = make_case(first + k)
        d = os.path.join(work, str(first + k))
        os.makedirs(d)
        expected.append(run_metabat(case, d))
        path = os.path.join(d, "case.json")
        json.dump(case, open(path, "w"))
        files.append(path)
    listing = os.path.join(work, "list.txt")
    open(listing, "w").write("\n".join(files))
    subprocess.run(["dotnet", "run", "-c", "Release", "--project", runner, "--", listing], check=True)
    bad = []
    for k, path in enumerate(files):
        got = json.load(open(path + ".out"))
        got["Bins"] = sorted(sorted(b) for b in got["Bins"])
        stats["cases"] += 1
        bins = expected[k]["Bins"]
        stats["bins"] += len(bins)
        stats["multi_bins"] += sum(len(b) > 1 for b in bins)
        stats["contigs_binned"] += sum(map(len, bins))
        for key in ("Unbinned", "TooShort", "LowDepth"):
            stats[key] = stats.get(key, 0) + len(expected[k][key])
        case = json.load(open(path))
        length = {c["Id"]: len(c["Seq"]) for c in case["Contigs"]}
        stats["short_recruited"] += sum(length[i] < case["Options"]["MinContig"] for b in bins for i in b)
        if got != expected[k]:
            bad.append(first + k)
    print(stats, "mismatching seeds:", bad[:20], f"({len(bad)})", "work:", work)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
