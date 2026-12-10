#!/usr/bin/env python3
"""R15-8b (B09 WP108c, F407) oracle, group `gapfill_stress`: the output and the standard error of minimap2 2.26 on inputs whose base-level alignment is dominated by the gap filling of ksw2
(ksw_extd2_sse of the end extension and of the inter-anchor fill, ksw_ll_i16), the code that the SSE-lane rewrite of the port made fast.

The inputs are cut from one command line of the F405 generator (generate_minimap2_kalloc_stress_oracle.py with the seed 11 instead of 77: its case 88, `-x asm5 -c`, a 372 kb reference of three
contigs that share sequence and carry tandem repeats, and the 62 kb read `read2` of it, which took 7 s in C and 57 minutes in the Debug build of the port with the scalar lane emulation). The first 20 kb of
that read were the smallest piece that still had the cost; the two committed rows are its windows 0 - 10000 and 10000 - 20000 against the whole reference (the C program needs 1 - 2 s per row, the Debug
build of the port 16 and 24 s, 232 and 380 s before the rewrite). The windows are fixed, the reference and the read are replayed from the seed (no minimap2 run is needed for the replay).
Every oracle line is {"set": "gapfill_stress", "args": [...], "files": {name: text}, "stdout": ..., "stderr": <normalised as in generate_minimap2_debug_oracle.py>, "exit": rc}, run twice by emit_row
(a row whose two runs differ is dropped).
Usage: python3 scripts/alignment/generate_minimap2_gapfill_stress_oracle.py > minimap2_gapfill_stress_oracle.jsonl      (needs minimap2 2.26 on PATH)
"""
import io, random, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0] if '/' in __file__ else '.')
import generate_minimap2_kalloc_stress_oracle as stress
import generate_minimap2_debug_oracle as base
from minimap2_oracle_lib import fasta

SEED = 11
REFERENCE_LENGTH = 372357              # the file of the case that is replayed
READ = 'read2'
WINDOWS = [(0, 10000), (10000, 20000)]


def replay():
    """The inputs of the cases of the F405 generator for SEED, without running the program, up to the case with the reference of REFERENCE_LENGTH bytes."""
    rnd = random.Random(SEED)
    stress.rnd = rnd
    stress.g.rnd = rnd
    base.rnd = rnd
    seen = []
    stress.row = lambda out, args, files: seen.append((args, files)) or True
    for _ in range(640):
        stress.case(io.StringIO())
        args, files = seen[-1]
        if len(files['r.fa']) == REFERENCE_LENGTH:
            return args, files
    raise SystemExit('the case with the reference of %d bytes was not found' % REFERENCE_LENGTH)


def main():
    args, files = replay()
    assert args == ['-t', '1', '--print-qname', '-x', 'asm5', '-c', 'r.fa', 'q.fa'], args
    reads = {}
    for rec in files['q.fa'].split('>')[1:]:
        name, _, text = rec.partition('\n')
        reads[name] = text.replace('\n', '')
    n = 0
    for a, b in WINDOWS:
        rows = {'r.fa': files['r.fa'], 'q.fa': fasta([READ], [reads[READ][a:b]])}
        if base.emit_row(sys.stdout, 'gapfill_stress', args, rows):
            n += 1
    print('rows %d dropped %d' % (n, base.DROPPED['n']), file=sys.stderr)


if __name__ == '__main__':
    main()
