#!/usr/bin/env python3
"""Check the claims of the prose-only examples of the Chromosome / Alignment tool .md pages on the real server.

mcp_doc_examples.py runs the JSON examples; this script covers pages whose example is a sentence. Each case sends the
input the sentence describes and asserts the stated values (dictionaries: listed keys only; lists: element by element).
Run as mcp_doc_examples.py (same SEQERON_MCP_CMD_* overrides). Exit status 1 on any mismatch.
"""
import math
import random
import sys

from mcp_doc_examples import ROOT, SeqeronToolClient, SeqeronToolError


def rnd(seed, n):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def named(i, s):
    return {"id": i, "sequence": s}


def mismatch(expected, actual, where="$"):
    if isinstance(expected, dict):
        if not isinstance(actual, dict):
            return f"{where}: got {actual!r}"
        return next((m for k, v in expected.items() if (m := mismatch(v, actual.get(k), f"{where}.{k}"))), None)
    if isinstance(expected, list):
        if not isinstance(actual, list) or len(actual) != len(expected):
            return f"{where}: expected {len(expected)} items, got {actual!r}"[:300]
        return next((m for i, (e, a) in enumerate(zip(expected, actual)) if (m := mismatch(e, a, f"{where}[{i}]"))), None)
    if isinstance(expected, float):
        ok = isinstance(actual, (int, float)) and math.isclose(expected, actual, rel_tol=1e-4, abs_tol=1e-9)
    else:
        ok = expected == actual
    return None if ok else f"{where}: expected {expected!r}, got {actual!r}"[:300]


LENGTHS = [100, 90, 80, 70, 60, 50, 40, 30, 20, 10]
A, B, C = rnd(1, 150), rnd(2, 150), rnd(3, 150)
P = rnd(4, 5000)
G = rnd(5, 2500)
Q = G[:499] + "ACGT"[("ACGT".index(G[499]) + 1) % 4] + G[500:1500] + G[1503:]
BLOCK = dict(species1Chromosome="chr1", species2Chromosome="chrA", geneCount=3, sequenceIdentity=1.0)

CASES = [
    ("Chromosome", "arm_ratio", {"centromerePosition": 40, "chromosomeLength": 100}, {"armRatio": 40 / 60}),
    ("Chromosome", "au_n", {"lengths": LENGTHS}, {"auN": 70.0}),
    ("Chromosome", "classify_chromosome_by_arm_ratio", {"armRatio": 10.0}, {"classification": "Acrocentric"}),
    ("Chromosome", "classify_chromosome_by_arm_ratio", {"armRatio": 0.4}, {"classification": "Submetacentric"}),
    ("Chromosome", "compare_assemblies", {"assembly1": [named("a", "ACGTACGT")], "assembly2": [named("b", "ACGTAAAA")], "kmerSize": 4},
     {"sharedKmers": 2, "jaccardIndex": 1 / 3, "mashDistance": math.log(2) / 4}),
    ("Chromosome", "detect_ploidy", {"normalizedDepths": [1.0, 1.0, 1.0], "expectedDiploidDepth": 1.0}, {"ploidyLevel": 2, "unroundedPloidy": 2.0}),
    ("Chromosome", "detect_ploidy", {"normalizedDepths": [2.0, 2.0, 2.0], "expectedDiploidDepth": 1.0}, {"ploidyLevel": 4, "unroundedPloidy": 4.0}),
    ("Chromosome", "detect_rearrangements", {"syntenyBlocks": [
        dict(BLOCK, species1Start=1000, species1End=50000, species2Start=1000, species2End=50000, strand="+"),
        dict(BLOCK, species1Start=60000, species1End=100000, species2Start=60000, species2End=100000, strand="-")]},
     {"items": [{"type": "Inversion", "position1": 60000, "position2": 100000, "size": 40000}]}),
    ("Chromosome", "estimate_cell_divisions_from_telomere_length", {"currentLength": 10000}, {"cellDivisions": 100.0}),
    ("Chromosome", "estimate_telomere_length_from_ts_ratio", {"tsRatio": 2.0, "referenceLength": 7000}, {"telomereLength": 14000.0}),
    ("Chromosome", "estimate_telomere_length_from_ts_ratio", {"tsRatio": 1.0, "slope": 2413, "intercept": 3274}, {"telomereLength": 5687.0}),
    ("Chromosome", "extract_contigs", {"scaffolds": [named("s", "A" * 300 + "N" * 20 + "C" * 250)], "minContigLength": 200},
     {"items": [{"id": "s_contig1", "sequence": "A" * 300}, {"id": "s_contig2", "sequence": "C" * 250}]}),
    ("Chromosome", "extract_contigs", {"scaffolds": [named("s", "A" * 150 + "N" * 20 + "C" * 250)], "minContigLength": 200},
     {"items": [{"id": "s_contig2"}]}),
    ("Chromosome", "extract_contigs", {"scaffolds": [named("s", "A" * 300 + "N" * 9 + "C" * 300)], "minContigLength": 200},
     {"items": [{"sequence": "A" * 300 + "N" * 9 + "C" * 300}]}),
    ("Chromosome", "find_gaps", {"sequences": [named("s", "AAANNNNNGGG")]},
     {"items": [{"start": 3, "end": 7, "length": 5, "agpComponentType": "N"}]}),
    ("Chromosome", "find_repetitive_regions", {"sequences": [named("s", "ACGTACGT" * 100)], "kmerSize": 8, "windowSize": 50, "minCopies": 3},
     {"items": [{"start": 0, "end": 799, "copies": 398}]}),
    ("Chromosome", "find_suspicious_regions", {"sequences": [named("s", "A" * 600)]},
     {"items": [{"start": 0, "end": 599, "reason": "Low complexity", "maxDustScore": 299.0}]}),
    ("Chromosome", "find_syntenic_blocks_assemblies", {"assembly1": [named("s", P)], "assembly2": [named("s", P)], "minBlockSize": 1000, "kmerSize": 21},
     {"items": [{"start1": 0, "end1": 4999, "start2": 0, "end2": 4999, "isInverted": False}]}),
    ("Chromosome", "find_syntenic_blocks_assemblies", {"assembly1": [named("r", A + B + C)], "assembly2": [named("q", A + rc(B) + C)], "minBlockSize": 100, "kmerSize": 21},
     {"items": [{"isInverted": False}, {"isInverted": True}, {"isInverted": False}]}),
    ("Chromosome", "find_tandem_repeats", {"sequences": [named("s", "ATG" * 7 + "ATC" + "ATG" * 7)]},
     {"items": [{"unit": "ATG", "copies": 15, "purity": 40 / 42}]}),
    ("Chromosome", "nx_statistics", {"sortedLengths": LENGTHS, "totalLength": 550, "threshold": 50}, {"nx": 70, "lx": 4, "cumulativeLength": 340}),
    ("Chromosome", "length_distribution", {"lengths": [50, 150, 600]}, {"distribution": {"<100": 1, "<500": 1, "<1000": 1}}),
    ("Chromosome", "predict_g_bands", {"chromosomeName": "1", "sequence": "ATATATATATGCGCGCGCGCNNNNGCGCGCGCGCATATATATAT",
                                      "centromereStart": 20, "centromereEnd": 24, "localWindow": 4, "regionalWindow": 12, "step": 2}, None),
    ("Chromosome", "show_snps_assemblies", {"assembly1": [named("r", G)], "assembly2": [named("q", Q)]}, None),
]


def main():
    bad = 0
    with SeqeronToolClient(project_root=ROOT) as client:
        for server, tool, arguments, expected in CASES:
            try:
                actual = client.call(server, tool, arguments)
            except SeqeronToolError as error:
                actual = {"error": str(error)}
            if expected is None:  # shape claims checked below
                if tool == "predict_g_bands":
                    names = [(b.get("name"), b.get("stain"), b.get("start"), b.get("end")) for b in actual.get("items", [])]
                    wanted = [("1p3", "gneg", 0, 4), ("1p2", "gpos100", 4, 10), ("1p1", "gneg", 10, 20), ("1cen", "acen", 20, 24), ("1q1", "gneg", 24, 34)]
                    problem = None if names[:5] == wanted else f"bands {names}"
                else:
                    snps = [(s["referenceBase"], s["queryBase"]) for s in actual.get("snps", [])]
                    problem = None if len(snps) == 4 and sum(q == "." for _, q in snps) == 3 else f"records {snps}"
            else:
                problem = mismatch(expected, actual)
            if problem:
                bad += 1
                print(f"FAIL {tool}: {problem}")
    print(f"{len(CASES)} prose claims, {bad} failing")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
