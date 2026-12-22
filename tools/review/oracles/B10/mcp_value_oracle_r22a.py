#!/usr/bin/env python3
"""R16-WP19 (C3): expected values for the MCP value tests of assemble_de_bruijn_multik, compare_assemblies_minhash and
genomescope_mixture_coefficients. Reuses the independent oracles (multik_oracle.multik, minhash_assembly_oracle sketch/compare,
genomescope_models P*T* transcribed from GenomeScope 2.0 model_functions.R). Sequences come from a 31-bit LCG that the C# tests re-implement.
Usage: python3 mcp_value_oracle_r22a.py   (prints the literals pasted into the tests)
"""
import importlib.util, os, json

here = os.path.dirname(os.path.abspath(__file__))


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(here, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def lcg_seq(seed, n):
    x, out = seed, []
    for _ in range(n):
        x = (x * 1103515245 + 12345) & 0x7FFFFFFF
        out.append('ACGT'[(x >> 16) & 3])
    return ''.join(out)


mk = load('multik_oracle')
mh = load('minhash_assembly_oracle')
gm = load('genomescope_models')

# multi-k: genome with a 14-base repeat, error-free forward reads of 40 every 3 bases, k = [9, 15], single strand
rep = lcg_seq(11, 14)
g = lcg_seq(12, 50) + rep + lcg_seq(13, 50) + rep + lcg_seq(14, 50)
reads = [g[i:i + 40] for i in range(0, len(g) - 39, 3)]
print('multik genome', g)
print('multik reads', len(reads))
print('multik k9  ', mk.multik(reads, [9], 0, 1, False))
print('multik k9,15', mk.multik(reads, [9, 15], 0, 1, False))
print('multik k9,15,21', mk.multik(reads, [9, 15, 21], 0, 1, False))

# MinHash: a = 600 bp random, b = a with every 40th base substituted + a 100 bp novel tail; k = 15, s = 100, seed 42
a = lcg_seq(21, 600)
bl = list(a)
for i in range(0, len(bl), 40):
    bl[i] = 'C' if bl[i] != 'C' else 'G'
b = ''.join(bl) + lcg_seq(22, 100)
for k, s in [(15, 100), (11, 50)]:
    sa, la = mh.sketch([['a', a]], k, s, 42)
    sb, lb = mh.sketch([['b', b]], k, s, 42)
    common, denom, jac, d = mh.compare(sa, sb, s, k)
    print('minhash', dict(k=k, s=s, len1=la, len2=lb, n1=len(sa), n2=len(sb), shared=common, denom=denom, jaccard=repr(jac), distance=repr(d)))

# GenomeScope mixture coefficients
for name, args in [('P2T1', ([0.01], 21, 0.1)), ('P2T1U', ([0.01], 21, 0.1)), ('P3T1', ([0.01, 0.02], 21, 0.1)), ('P4T1', ([0.005, 0.01, 0.02], 21, 0.15))]:
    print('gs', name, [repr(x) for x in getattr(gm, name)(*args)])


# nextseq_trim_index: the real cutadapt 5.2 function (pip/apt installed) on hand reads
def nextseq_cases():
    from types import SimpleNamespace
    from cutadapt.qualtrim import nextseq_trim_index
    cases = [("ACGTACGTAC", [40] * 6 + [2] * 4, 20), ("ACGTGGGGACGT", [40] * 12, 20), ("ACGTACGTACGTACGT", [40] * 8 + [20] * 4 + [2] * 4, 20),
             ("TTTTGGGGGGGGGGGG", [40] * 16, 10), ("ACGTACGTAC", [40] * 10, 20), ("ACGTACGTAG", [40, 40, 40, 40, 40, 40, 40, 40, 5, 40], 20)]
    for s, q, c in cases:
        qual = ''.join(chr(x + 33) for x in q)
        print('nextseq', s, q, c, nextseq_trim_index(SimpleNamespace(sequence=s, qualities=qual), c, 33))


if __name__ == '__main__':
    nextseq_cases()
