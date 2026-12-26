#!/usr/bin/env python3
"""The one case of 1000 (sga_scaffold_real_oracle.py, seed 1, case 72: --strict with an A-statistic file) where Seqeron SgaScaffold and `sga scaffold` 0.10.15 differ (F3803).

SGA takes the first walk of a std::set ordered by node heap address (ScaffoldSearch::findVariantWalks -> GraphSearchTree::buildWalksContainingVertex), so its output depends on
the allocator: the same binary and input give another .scaf when the glibc thread cache is off (GLIBC_TUNABLES=glibc.malloc.tcache_count=0), and that one equals the port.
The row records both real outputs.

Usage: python3 -I sga_scaffold_heap_order.py <this directory> <work dir> <out.jsonl.gz>"""
import gzip, json, os, random, subprocess, sys

sys.path.insert(0, sys.argv[1])
import sga_scaffold_real_oracle as oracle


def main():
    work, out = sys.argv[2], sys.argv[3]
    os.makedirs(work, exist_ok=True)
    k = oracle.make(random.Random(1 * 100000 + 72))
    for name, key in (("contigs.fa", "contigs"), ("pe.de", "pe"), ("mp.de", "mp"), ("astat.txt", "astat")):
        open(f"{work}/{name}", "w").write(k[key])
    row = {x: k[x] for x in ("contigs", "pe", "mp", "astat", "opts")}
    for key, extra in (("default", {}), ("tcache_off", {"GLIBC_TUNABLES": "glibc.malloc.tcache_count=0"})):
        subprocess.run(["sga", "scaffold"] + k["args"] + ["--pe", "pe.de", "--mate-pair", "mp.de", "-o", "real.scaf", "contigs.fa"],
                       cwd=work, check=True, capture_output=True, env=dict(os.environ, **extra))
        row[key] = open(f"{work}/real.scaf").read()
    with gzip.GzipFile(out, "wb", mtime=0) as f:
        f.write((json.dumps(row, separators=(",", ":")) + "\n").encode())
    print("outputs differ:", row["default"] != row["tcache_off"])


if __name__ == "__main__":
    main()
