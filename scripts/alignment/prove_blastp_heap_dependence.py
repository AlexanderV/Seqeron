#!/usr/bin/env python3
"""B09 WP114j: PROOF that the sequence `blastp -parse_deflines` 2.12.0 names for a subject whose identifier matches SEVERAL different identifiers of the queries depends on the heap of the program, not on the input.
The object manager walks the matching handles in the order of their memory addresses (`CSeq_id_Handle::operator<` compares the Info pointers, seq_id_handle.hpp). This script runs one subject `tr|X12345|NM42` against three queries that carry
the identifiers `ref|X12345.1|`, `emb|X12345.1|N1`, `dbj|X12345.1|N2`, `sp|X12345|`, `tpg|X12345.1|`, `ref|X12345.1|N3`, `pir||X12345` (every ordered choice of three), once as is and once with a title of 57 letters
appended to the three queries (the title is not part of any identifier): the SAME identifiers and sequences give another `Hit_id` in a number of the runs, so no rule over the identifiers can predict the answer there. The oracle generator
(generate_blastp_duplicate_oracle.py, `perturbations`) excludes every case in which such a change occurs and the engine models only the part that does not move (the same name first, then the rank of the identifier, then the later one).
Usage: python3 -I scripts/alignment/prove_blastp_heap_dependence.py [number of ordered choices, default 60]    (needs BLAST+ 2.12.0; writes nothing)
Prints one line per ordered choice whose answer changes with the title and the final count `changed / tried`."""
import itertools
import random
import re
import subprocess
import sys
import tempfile

AA = "ACDEFGHIKLMNPQRSTVWY"
IDS = {"A": "ref|X12345.1|", "B": "emb|X12345.1|N1", "C": "dbj|X12345.1|N2", "D": "sp|X12345|", "E": "tpg|X12345.1|", "F": "ref|X12345.1|N3", "G": "pir||X12345"}


def mutate(rnd, seq, n):
    seq = list(seq)
    for _ in range(n):
        seq[rnd.randrange(len(seq))] = rnd.choice(AA)
    return "".join(seq)


def hit_id(queries, subjects):
    with tempfile.TemporaryDirectory() as d:
        open(d + "/q.fa", "w").write("".join(">%s\n%s\n" % x for x in queries))
        open(d + "/s.fa", "w").write("".join(">%s\n%s\n" % x for x in subjects))
        out = subprocess.run(["blastp", "-query", d + "/q.fa", "-subject", d + "/s.fa", "-outfmt", "5", "-comp_based_stats", "0", "-parse_deflines"], capture_output=True, text=True, env={"PATH": "/usr/bin:/bin:/usr/local/bin", "LC_ALL": "C"}).stdout
    found = re.findall("<Hit_id>(.*?)<", out)
    return found[0] if found else None


def main():
    tries = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    rnd = random.Random(5)
    base = "".join(rnd.choice(AA) for _ in range(130))
    near, far = mutate(rnd, base, 1), mutate(rnd, base, 60)
    seqs = [mutate(rnd, base, 40), mutate(rnd, base, 5), mutate(rnd, base, 6), mutate(rnd, base, 7)]
    choices = list(itertools.permutations(IDS, 3))
    random.Random(1).shuffle(choices)
    changed = 0
    for choice in choices[:tries]:
        answers = []
        for pad in ("", " " + "u" * 57):
            queries = [("lcl|q1 a", seqs[0])] + [(IDS[k] + " t" + pad, seqs[i + 1]) for i, k in enumerate(choice)]
            answers.append(hit_id(queries, [("tr|X12345|NM42 x", near), ("lcl|far f", far)]))
        if answers[0] != answers[1]:
            changed += 1
            print("".join(choice), [IDS[k] for k in choice], "plain ->", answers[0], " longer titles ->", answers[1])
    print("changed / tried: %d / %d" % (changed, tries))


if __name__ == "__main__":
    main()
