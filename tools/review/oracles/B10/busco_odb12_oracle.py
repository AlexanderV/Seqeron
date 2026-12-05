#!/usr/bin/env python3
"""Oracle for B10 R4-WP11b (A21-37): BUSCO 6.1.0 hmmer.py `_sort_matches` for odb12 (legacy, no lengths_cutoff) and odb12.2.

`_sort_matches` is transcribed from BUSCO 6.1.0 src/busco/busco_tools/hmmer.py (gitlab.com/ezlab/busco, raw, read as text), the three
branches `datasets_version == "odb10"`, `os.path.exists(lengths_cutoff_file)` (odb12.2: size = tlen, lower = min(0.9 med,
med - min(25, 2 smad), 0.8 qlen), upper = 1.5 med) and the final else (legacy odb12: size >= 0.8 qlen complete, else fragment).
The rest of the pipeline (parse_hmmer_output, sum_hmm_len, duplicate and low-scoring removal, consolidate) is the oracle of
profile_hmm_completeness_oracle.py (odb10 part unchanged); only `parse_rows` is widened to carry tlen / qlen.

Usage (python3 -I): busco_odb12_oracle.py <seed> <in busco_hmmer_oracle.jsonl> <out.jsonl>
"""
import importlib.util
import json
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("pho", os.path.join(HERE, "profile_hmm_completeness_oracle.py"))
pho = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pho)


def parse_rows(rows, cut, proteins):
    recs = pho.__dict__["_orig_parse_rows"](rows, cut, proteins)
    first = {}
    for r in rows:
        first.setdefault(r["target"], r)
    for lst in recs.values():
        for rec in lst:
            rec["tlen"] = first[rec["orig"]]["tlen"]
            rec["qlen"] = first[rec["orig"]]["qlen"]
    return recs


def make_sort(version):
    def sort_matches(records, cut):
        comp, vl, fr, mc, mv, mf = {}, {}, {}, {}, {}, {}
        for gid, rec in records.items():
            for orig in dict.fromkeys(r["orig"] for r in rec):
                sub = [r for r in rec if r["orig"] == orig]
                size = sub[0]["hml"]
                if version == "odb10":
                    zeta = (cut["length"] - size) / cut["sigma"]
                    kind = "c" if -2 <= zeta <= 2 else ("v" if zeta < -2 else "f")
                elif version == "odb12_2":
                    profile_length = sub[0]["qlen"]
                    median_length = cut["length"]
                    smad = cut["sigma"]
                    margin = min(25.0, 2 * smad)
                    size = sub[0]["tlen"]
                    lower_bound = min(0.9 * median_length, median_length - margin, 0.8 * profile_length)
                    upper_bound = 1.5 * median_length
                    kind = "c" if lower_bound <= size <= upper_bound else ("v" if size > upper_bound else "f")
                else:
                    kind = "c" if size >= 0.8 * sub[0]["qlen"] else "f"
                d, m = {"c": (comp, mc), "v": (vl, mv), "f": (fr, mf)}[kind]
                d.setdefault(gid, []).append({"bitscore": sub[0]["score"]})
                m.setdefault(gid, []).append("Q")
        return comp, vl, fr, mc, mv, mf
    return sort_matches


def main():
    seed, src, out = int(sys.argv[1]), sys.argv[2], sys.argv[3]
    rng = random.Random(seed)
    pho.__dict__["_orig_parse_rows"] = pho.parse_rows
    pho.parse_rows = parse_rows
    n = 0
    classes = {}
    with open(src) as f, open(out, "w") as o:
        for line in f:
            c = json.loads(line)
            for version in ("odb12", "odb12_2", "odb12_2"):
                profs = []
                for p in c["profiles"]:
                    qlen = p["rows"][0]["qlen"] if p["rows"] else 250
                    q = dict(p)
                    q["length"] = round(qlen * rng.uniform(0.6, 1.3), 1)
                    q["sigma"] = round(rng.choice([0.0, rng.uniform(1, 40)]), 2) if version == "odb12_2" else 1.0
                    profs.append(q)
                cut = {p["id"]: {"score": p["score"], "length": p["length"], "sigma": p["sigma"]} for p in profs}
                pho.sort_matches = make_sort(version)
                exp = pho.busco_classify([(p["id"], p["rows"]) for p in profs], cut, [p["id"] for p in profs], c["proteins"])
                for k, v in exp.items():
                    classes[k] = classes.get(k, 0) + len(v)
                o.write(json.dumps({"version": version, "proteins": c["proteins"], "profiles": profs, "expect": exp}) + "\n")
                n += 1
    print(n, "cases", classes)


if __name__ == "__main__":
    main()
