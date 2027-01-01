#!/usr/bin/env python3
"""Oracle for the deep searches of ABySS 2.3.7 (P40): inputs on which the real binaries die of stack overflow with the default 8 MB
stack and finish with a larger one. Prints the expected output of the regression tests (needs apt `abyss`).

1. abyss-bloom-dbg on a saturated Bloom filter (ExtendPath.h trueBranch restarts its depth at every change of direction).
2. SimpleGraph on a self-loop contig with a far distance constraint (constrainedSearch recurses up to --max-cost).
"""
import hashlib, os, random, resource, subprocess, tempfile


def run(args, stack, cwd):
    limit = lambda: resource.setrlimit(resource.RLIMIT_STACK, (stack, stack))
    return subprocess.run(args, cwd=cwd, capture_output=True, timeout=300, preexec_fn=limit)


def bloom_reads():
    r = random.Random(41)
    genome = ''.join(r.choice('ACGT') for _ in range(600))
    return [genome[p:p + 50] for p in (r.randrange(0, 550) for _ in range(60))]


with tempfile.TemporaryDirectory() as d:
    reads = bloom_reads()
    with open(os.path.join(d, 'r.fa'), 'w') as f:
        f.writelines(f'>r{i}\n{s}\n' for i, s in enumerate(reads))
    args = ['/usr/lib/abyss/abyss-bloom-dbg', '-k31', '-b1200', '-H1', '-j1', 'r.fa']
    small, big = run(args, 8 << 20, d), run(args, 1 << 30, d)
    print('abyss-bloom-dbg: 8 MB stack rc', small.returncode, '; 1 GB stack rc', big.returncode,
          'contigs', big.stdout.count(b'>'), 'bytes', len(big.stdout), 'sha256', hashlib.sha256(big.stdout).hexdigest())
    print('reads:', *reads, sep='\n')

    graph = ('digraph g {\ngraph [k=21]\nedge [d=-20]\n"0+" [l=200]\n"0-" [l=200]\n"1+" [l=30]\n"1-" [l=30]\n"2+" [l=200]\n"2-" [l=200]\n'
             '"0+" -> "1+"\n"1-" -> "0-"\n"1+" -> "1+"\n"1-" -> "1-"\n"1+" -> "2+"\n"2-" -> "1-"\n}\n')
    open(os.path.join(d, 'g.dot'), 'w').write(graph)
    open(os.path.join(d, 'd.dist'), 'w').write('0 2+,3000000,20,10.0 ;\n')
    args = ['/usr/lib/abyss/SimpleGraph', '-k21', '-s100', '-n1', '--max-cost=400000', '-o', 'o.path', 'g.dot', 'd.dist']
    small, big = run(args, 8 << 20, d), run(args, 64 << 20, d)
    print('SimpleGraph: 8 MB stack rc', small.returncode, '; 64 MB stack rc', big.returncode,
          'paths', repr(open(os.path.join(d, 'o.path')).read()))
    print(big.stdout.decode(), end='')
