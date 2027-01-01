#!/usr/bin/env python3
"""The examples of the assemble_spades_rna, correct_spades_contigs and analyze_spades_series tool docs (B10 P38).

Builds three small seeded inputs, runs the apt spades 3.15.5 on them (rnaspades.py, spades-corrector-core,
spades.py --meta --series-analysis, all -t 1), calls the real MCP server with the same data and requires the same
result. With --write the inputs and the server outputs are written into docs/mcp/tools/alignment/<tool>.md/.mcp.json.

    python3 tools/review/oracles/B10/spades_doc_examples_p38.py [--write]
"""
import json
import os
import random
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "scripts", "skills"))
from seqeron_mcp_client import SeqeronToolClient  # noqa: E402
import spades_p24_real as P  # noqa: E402

CORE = "/usr/libexec/spades/spades-corrector-core"


def pairs(seq, read, insert, step):
    return [(seq[s:s + read], P.rc(seq[s + insert - read:s + insert])) for s in range(0, len(seq) - insert + 1, step)]


def fasta(path, records):
    with open(path, "w") as o:
        o.write("".join(f">{i}\n{r}\n" for i, r in enumerate(records)))


def readfa(path):
    if not os.path.exists(path):
        return []
    with open(path) as handle:
        return [(b.split("\n", 1)[0], b.split("\n", 1)[1].replace("\n", "")) for b in handle.read().split(">")[1:]]


def rna(work, client):
    transcript = P.dna(random.Random(3801), 141)
    reads = [transcript[s:s + 50] for s in range(0, len(transcript) - 49, 7)]
    fasta(f"{work}/s.fa", reads)
    subprocess.run(["rnaspades.py", "-s", f"{work}/s.fa", "-t", "1", "-o", f"{work}/rna"], check=True, capture_output=True)
    arguments = {"reads": reads}
    result = client.call("Alignment", "assemble_spades_rna", arguments)
    for key, name in (("transcripts", "transcripts"), ("softFilteredTranscripts", "soft_filtered_transcripts"), ("hardFilteredTranscripts", "hard_filtered_transcripts")):
        real = readfa(f"{work}/rna/{name}.fasta")
        assert [(t["name"], t["sequence"]) for t in result[key]] == real, (name, real, result[key])
    assert result["transcripts"], "the example has a transcript"
    return arguments, result


def corrector(work, client):
    rnd = random.Random(3802)
    genome = P.dna(rnd, 130)
    wrong = genome[:60] + {"A": "C", "C": "G", "G": "T", "T": "A"}[genome[60]] + genome[61:]
    mates = pairs(genome, 50, 100, 5)
    fasta(f"{work}/c.fa", [wrong])
    fasta(f"{work}/l.fa", [a for a, _ in mates])
    fasta(f"{work}/rr.fa", [b for _, b in mates])
    with open(f"{work}/ds.yaml", "w") as o:
        json.dump([{"orientation": "fr", "type": "paired-end", "left reads": [f"{work}/l.fa"], "right reads": [f"{work}/rr.fa"]}], o)
    with open(f"{work}/corrector.info", "w") as o:
        json.dump(dict(dataset=f"{work}/ds.yaml", work_dir=f"{work}/tmp", output_dir=f"{work}/corr", max_nthreads=1, strategy="mapped_squared",
                       bwa="/usr/bin/bwa", log_filename="log.properties"), o)
    os.mkdir(f"{work}/tmp")
    subprocess.run([CORE, f"{work}/corrector.info", f"{work}/c.fa"], check=True, capture_output=True, cwd=work)
    arguments = {"contigs": [wrong], "reads": [r for m in mates for r in m], "libraries": [{"insertSize": 100}]}
    result = client.call("Alignment", "correct_spades_contigs", arguments)
    real = [s for _, s in readfa(f"{work}/corr/corrected_contigs.fasta")]
    assert result["contigs"] == real == [genome] and result["changed"] == [0], (real, result)
    return arguments, result


def series(work, client):
    genome = P.dna(random.Random(3803), 190)
    mates = pairs(genome, 50, 120, 10)
    k = 15
    counts = [{min(genome[i:i + k], P.rc(genome[i:i + k])): depth + i % 3 for i in range(len(genome) - k + 1)} for depth in (12, 40)]
    P.fastq(f"{work}/s1.fq", [a for a, _ in mates])
    P.fastq(f"{work}/s2.fq", [b for _, b in mates])
    os.makedirs(f"{work}/sout")
    P.write_index(f"{work}/mult", k, counts)
    with open(f"{work}/s.yaml", "w") as o:
        o.write(f"k: {k}\nsample_cnt: 2\nkmer_mult: {work}/mult\nbin: b\nbin_prof: none\nmin_len: 50\n"
                f"edges_sqn: {work}/sout/sqn\nedges_mpl: {work}/sout/mpl\nedge_fragments_mpl: {work}/sout/frag\nfrag_size: 100\n")
    code = P.spades(["--meta", "-1", f"{work}/s1.fq", "-2", f"{work}/s2.fq", "-k", "21", "--series-analysis", f"{work}/s.yaml"], f"{work}/series")
    assert code == 0, code
    arguments = {"reads": [r for m in mates for r in m], "profileK": k, "minLength": 50, "fragmentSize": 100, "sampleKmerCounts": counts, "kSizes": [21]}
    result = client.call("Alignment", "analyze_spades_series", arguments)
    real = {key: P.read(f"{work}/sout/{name}") for key, name in (("edgesFasta", "sqn"), ("edgeProfiles", "mpl"), ("edgeFragmentProfiles", "frag"))}
    assert {key: result[key] for key in real} == real, (real, result)
    assert result["edgeProfiles"], "the example has a profile"
    return arguments, result


EXAMPLES = {
    "assemble_spades_rna": (rna, "One transcript from unpaired reads",
                            "Fourteen unpaired 50-base reads of one 141-base transcript (`spades.py --rna -s`, k = 29); `rnaspades.py -t 1` 3.15.5 writes the same records. "
                            "Paired libraries go into `libraries`; repeat resolution then needs an insert-size estimate (edges of at least 500 bases), "
                            "without which rnaSPAdes writes no transcripts."),
    "correct_spades_contigs": (corrector, "One contig with a wrong base and a paired library",
                               "The contig differs from the sequenced fragment at position 61 (1-based); seven read pairs (2 x 50 bases, insert 100) correct it, as `spades-corrector-core` 3.15.5 does."),
    "analyze_spades_series": (series, "Two samples",
                              "Eight read pairs (2 x 50 bases, insert 120) of one 190-base sequence and the 15-mer counts of two samples (`profileK` 15, assembly k 21); the three texts equal the files of `spades.py --meta --series-analysis` 3.15.5."),
}


def write_docs(tool, title, text, arguments, result):
    base = os.path.join(ROOT, "docs", "mcp", "tools", "alignment", tool)
    path = base + ".mcp.json"
    with open(path, encoding="utf-8") as handle:
        doc = json.load(handle)
    old = (doc.get("examples") or [{"name": None}])[0]
    doc["examples"] = [{("title" if "title" in old else "name"): title, "input": arguments, "output": result}]
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(doc, handle, indent=2, ensure_ascii=False)
        handle.write("\n")
    with open(base + ".md", encoding="utf-8") as handle:
        md = handle.read()
    start = md.index("## Examples")
    end = re.compile(r"^## (?!#)", re.M).search(md, start + 3)
    section = (f"## Examples\n\n### {title}\n\n{text}\n\n**Input**\n\n```json\n{json.dumps(arguments)}\n```\n\n"
               f"**Output**\n\n```json\n{json.dumps(result)}\n```\n\n")
    tail = md[end.start():] if end else ""
    with open(base + ".md", "w", encoding="utf-8") as handle:
        handle.write(md[:start] + (section + tail if tail else section.rstrip() + "\n"))


def main():
    with SeqeronToolClient(project_root=ROOT) as client:
        for tool, (build, title, text) in EXAMPLES.items():
            with tempfile.TemporaryDirectory(prefix="spades_doc_") as work:
                arguments, result = build(work, client)
            print(f"{tool}: server output equals the real tool")
            if "--write" in sys.argv:
                write_docs(tool, title, text, arguments, result)


if __name__ == "__main__":
    main()
