#!/usr/bin/env python3
"""S3.6, row R17: runs the independent FASTA oracle (analysis/bench/gen/fasta_oracle.py) over every *.fa file of a directory in one process and prints one JSON object per file, in the order of the names:
  {"f": name, "ok": true, "n": letters, "text": hex of the cleaned text, "records": [[name hex, start, length], ...]}      or      {"f": name, "ok": false, "kind": ..., "line": ..., "offset": ...}
The options are those of the oracle: [--no-case-fold] [--n-policy keep|reject] [--records concatenate|first] [--separator CHAR]. The length of a record counts its letters only (the separator after it is not one).
  usage: python3 -I oracle_batch.py DIR [options]"""
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
GEN = os.path.join(HERE, "..", "..", "bench", "gen")


def load():
    spec = importlib.util.spec_from_file_location("fasta_oracle", os.path.join(GEN, "fasta_oracle.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    directory, rest = argv[0], argv[1:]
    fold = "--no-case-fold" not in rest
    reject = "--n-policy" in rest and rest[rest.index("--n-policy") + 1] == "reject"
    first = "--records" in rest and rest[rest.index("--records") + 1] == "first"
    separator = rest[rest.index("--separator") + 1] if "--separator" in rest else None
    oracle = load()
    for name in sorted(f for f in os.listdir(directory) if f.endswith(".fa")):
        with open(os.path.join(directory, name), "rb") as f:
            data = f.read()
        try:
            text, records, total = oracle.parse(data, fold=fold, reject=reject, only_first=first, separator=separator)
        except oracle.Refused as e:
            print(json.dumps({"f": name, "ok": False, "kind": e.kind, "line": e.line, "offset": e.offset}))
            continue
        rows = []
        for i, (rname, start) in enumerate(records):
            end = records[i + 1][1] - (1 if separator is not None else 0) if i + 1 < len(records) else total
            rows.append([rname.hex(), start, end - start])
        print(json.dumps({"f": name, "ok": True, "n": total, "text": text.hex(), "records": rows}))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
