#!/usr/bin/env python3
"""Differential oracle for META-CHECKM-001 marker files: LoadCheckMMarkerFile vs checkm-genome 1.4.0 MarkerSetParser.

Setup (outside the repository): pip install --target PYREF --no-deps checkm-genome; pip install --target PYREF xopen isal
zlib-ng. Run:  HOME=TMP/home python3 -I checkm_markerfile_oracle.py REPO PYREF TMP [cases] [seed]
Random taxonomic, lineage and HMM marker files (lines written by CheckM's own BinMarkerSets.write, and the older
set([...]) / u'...' spellings; some gzip-compressed; exclude lists; selected-marker-set tables with chains, cycles
and missing entries). Compared: per bin the marker sets, the selected set and genomeCheck in both modes.
"""
import gzip, json, os, random, subprocess, sys

repo, pyref, tmp = (os.path.abspath(a) for a in sys.argv[1:4])
cases = int(sys.argv[4]) if len(sys.argv) > 4 else 500
rng = random.Random(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
sys.path.insert(0, pyref)
from checkm.defaultValues import DefaultValues  # noqa: E402
from checkm.markerSets import BinMarkerSets, MarkerSet, MarkerSetParser  # noqa: E402

IDS = [f"PF{i:05d}.{i % 9 + 1}" for i in range(1, 25)] + ["TIGR00398", "TIGR00399", "TIGR00001", "PF00001"]
os.makedirs(tmp, exist_ok=True)


def marker_sets():
    return [set(rng.sample(IDS, rng.choice([0, 1, 1, 2, 3, 5]))) for _ in range(rng.choice([0, 1, 3, 6]))]


def old_spelling(sets):
    # u'...' is readable by CheckM 1.4.0 only inside braces (its ast fallback), not inside set([...]).
    u = rng.choice(["", "u"])
    body = lambda s: ", ".join(f"{u}'{m}'" for m in sorted(s))

    def one(s):
        if not s:
            return "set()" if u else rng.choice(["set()", "set([])"])
        return f"set([{body(s)}])" if not u and rng.random() < 0.7 else "{" + body(s) + "}"

    return "[" + ", ".join(map(one, sets)) + "]"


def bin_line(bin_id, uids):
    b = BinMarkerSets(bin_id, BinMarkerSets.TREE_MARKER_SET)
    for uid in uids:
        b.addMarkerSet(MarkerSet(uid, rng.choice(["k__Bacteria", "root", "p__X (1)"]), rng.randint(1, 500), marker_sets()))
    if rng.random() < 0.7:
        import io
        out = io.StringIO()
        b.write(out)
        return out.getvalue()
    fields = [bin_id, str(len(uids))]
    for m in b.markerSets:
        fields += [m.UID, m.lineageStr, str(m.numGenomes), old_spelling(m.markerSet)]
    return "\t".join(fields) + "\n"


def make(k):
    kind = rng.choice(["taxon", "lineage", "lineage", "hmm"])
    selected = None
    if kind == "taxon":
        text = DefaultValues.TAXON_MARKER_FILE_HEADER + "\n" + bin_line("g__T", [f"UID{i}" for i in range(rng.randint(1, 3))])
    elif kind == "lineage":
        lines, all_uids = [], [f"UID{i}" for i in range(12)]
        for i in range(rng.randint(1, 5)):
            lines.append(bin_line(f"bin.{i}", rng.sample(all_uids, rng.randint(1, 4))))
        text = DefaultValues.LINEAGE_MARKER_FILE_HEADER + "\n" + "".join(lines)
        selected = os.path.join(tmp, f"{k}.selected.tsv")
        with open(selected, "w") as f:
            for uid in all_uids:
                if rng.random() < 0.9:
                    f.write(f"{uid}\t{rng.choice(all_uids) if rng.random() < 0.5 else uid}\n")
    else:
        text = ""
        for i in range(rng.randint(1, 5)):
            acc = rng.choice(IDS)
            text += f"HMMER3/f [3.3 | Nov 2019]\nNAME  m{i}\n" + (f"ACC   {acc}\n" if rng.random() < 0.85 else "")
            text += "LENG  2\nGA    25.0 24.0;\nHMM          A        C\n  1  0.1 0.2\n//\n"
    path = os.path.join(tmp, f"{k}.ms")
    opener = gzip.open if kind != "hmm" and rng.random() < 0.2 else open  # HmmModelParser reads plain text
    with opener(path, "wt") as f:
        f.write(text)
    exclude = rng.sample(IDS, rng.choice([0, 0, 3]))
    hits = {m: rng.choice([1, 1, 2, 4]) for m in rng.sample(IDS, rng.randint(0, 20))}
    return {"MarkerFile": path, "Selected": selected, "Exclude": exclude, "Hits": hits}, kind


def reference(case, kind):
    exclude = None
    if case["Exclude"]:
        exclude = case["MarkerFile"] + ".exclude"
        open(exclude, "w").write("#excluded\n" + "".join(m + "\n" for m in case["Exclude"]))
    DefaultValues.SELECTED_MARKER_SETS = case["Selected"]
    bin_ids = ["bin.x"]
    try:
        bins = MarkerSetParser().getMarkerSets(tmp, bin_ids, case["MarkerFile"], exclude)
    except SystemExit:  # no selected marker set
        return {"Error": True}
    if kind == "taxon":
        bins = {bins["bin.x"].binId: bins["bin.x"]}
    elif kind == "hmm":
        bins = {"": bins["bin.x"]}
    out = {}
    for bin_id, b in bins.items():
        selected = b.selectedMarkerSet() if (b.markerSets and (kind != "lineage" or case["Selected"])) else None
        out[bin_id] = {"Selected": None if selected is None else str(selected.UID), "Sets": [
            {"Uid": str(m.UID), "Lineage": m.lineageStr, "NumGenomes": m.numGenomes,
             "Sets": sorted(sorted(s) for s in m.markerSet),
             "Quality": [list(m.genomeCheck({g: [0] * n for g, n in case["Hits"].items()}, mode)) if m.markerSet else [0.0, 0.0]
                         for mode in (False, True)]} for m in b.markerSets]}
    return out


expected, files, kinds = [], [], {}
for k in range(cases):
    case, kind = make(k)
    kinds[kind] = kinds.get(kind, 0) + 1
    path = os.path.join(tmp, f"{k}.json")
    json.dump(case, open(path, "w"))
    files.append(path)
    expected.append(reference(case, kind))

runner = os.path.join(tmp, "runner")
os.makedirs(runner, exist_ok=True)
project = os.path.join(repo, "src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj")
open(os.path.join(runner, "runner.csproj"), "w").write(
    '<Project Sdk="Microsoft.NET.Sdk"><PropertyGroup><OutputType>Exe</OutputType><TargetFramework>net10.0</TargetFramework>'
    '<ImplicitUsings>enable</ImplicitUsings><Nullable>enable</Nullable></PropertyGroup><ItemGroup>'
    f'<ProjectReference Include="{project}" /></ItemGroup></Project>')
src = os.path.join(repo, "tools/review/oracles/B17/checkm_markerfile_driver.cs")
open(os.path.join(runner, "Program.cs"), "w").write(open(src).read())
listing = os.path.join(tmp, "list.txt")
open(listing, "w").write("\n".join(files))
subprocess.run(["dotnet", "run", "-c", "Release", "--project", runner, "--", listing], check=True)

bad, errors, sets, checks = [], 0, 0, 0
for k, path in enumerate(files):
    got = json.load(open(path + ".out"))
    want = expected[k]
    if "Error" in want:
        errors += 1
        if "Error" not in got:
            bad.append(k)
        continue
    ok = got.keys() == want.keys()
    for bin_id in want if ok else []:
        a, b = got[bin_id], want[bin_id]
        ok &= a["Selected"] == b["Selected"] and len(a["Sets"]) == len(b["Sets"])
        for x, y in zip(a["Sets"], b["Sets"]):
            sets += 1
            ok &= all(x[key] == y[key] for key in ("Uid", "Lineage", "NumGenomes"))
            ok &= sorted(x["Sets"]) == y["Sets"]
            for p, q in zip(x["Quality"], y["Quality"]):
                checks += 1
                ok &= all(abs(i - j) < 1e-9 for i, j in zip(p, q))
    if not ok:
        bad.append(k)
print({"files": cases, **kinds, "errors_both": errors, "marker_sets": sets, "genome_checks": checks},
      "mismatches:", bad[:10], f"({len(bad)})")
sys.exit(1 if bad else 0)
