#!/usr/bin/env python3
"""R10-WP2 (F812): read sets for the node-route vs k-mer-route comparison (harness: velvet_node_vs_kmer_route_harness.cs.txt, run as an explicit NUnit test with
VELVET_EXPLORE=<out of this script>), and the 3000-case node-contig corpus used to extend the Velvet node-contig oracle.
  python3 -I velvet_route_cases_gen.py cases OUT.jsonl [N=1500] [SEED=20261215]       reads/k/clip/maxLen/div/gaps per line (generator of velvet_numbering_oracle.gen_case)
  python3 -I velvet_numbering_oracle.py nodes OUT.jsonl 3000 20261215 8000             the node-contig oracle corpus (reads + expected contigs)"""
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import velvet_numbering_oracle as V

if __name__ == '__main__' and sys.argv[1] == 'cases':
    out = sys.argv[2]; n = int(sys.argv[3]) if len(sys.argv) > 3 else 1500; seed = int(sys.argv[4]) if len(sys.argv) > 4 else 20261215
    rng = random.Random(seed)
    with open(out, 'w') as f:
        for _ in range(n):
            c = V.gen_case(rng)
            f.write(json.dumps(dict(reads=c['reads'], k=c['k'], clip=c['clip'], cutoff=c.get('cutoff', 0), auto=c.get('auto', False), maxLen=c.get('maxLen', 100),
                                    div=c.get('div', 0.2), gaps=c.get('gaps', 3))) + '\n')
