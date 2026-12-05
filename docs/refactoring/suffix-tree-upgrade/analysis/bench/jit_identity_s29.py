#!/usr/bin/env python3
"""The machine code of the byte path of S1 against the byte path of the head of S2.9 (the claim "the existing string path untouched" at the level where a 3 % timing cannot be resolved across processes): the JIT listings of the hot methods of SA-IS and of the
LCP scan (DOTNET_TieredCompilation=0, so every method is compiled once, fully optimised, without PGO) of the Bench of the S1 head and of the head, `build --sa-kernel pointer --lcp-kernel direct` of dna_1m, are compared line by line after the numbers that differ
between two builds (labels of the form G_M<number>_, addresses) are removed; the lines that remain different are named. Method names of the LCP kernel differ by the wrapper type (ScanDirect[byte] against ScanDirect[BufLcpText[byte]]): they are not instruction lines.
usage: jit_identity_s29.py <bin dir of S1 Bench> <bin dir of the head's Bench> <out dir> [input]"""
import os, re, subprocess, sys
s1, head, out = sys.argv[1], sys.argv[2], sys.argv[3]
inp = sys.argv[4] if len(sys.argv) > 4 else '/tmp/stbench/data/dna_1m.txt'
env = dict(os.environ, PATH=os.environ['PATH'] + ':/root/.dotnet', DOTNET_ROOT='/root/.dotnet', DOTNET_TieredCompilation='0', DOTNET_TieredPGO='0',
           DOTNET_JitDisasm='InduceL InduceS NameLmsSubstrings LmsSubstringsEqual Sais Level ScanDirect ResolveLong ResolveInTextOrder PlcpLoop FillPhi ClassifyTypes CountSymbols PlaceLmsSuffixes CompactSortedLms SolveReduced')
os.makedirs(out, exist_ok=True)
texts = {}
for label, d in (('s1', s1), ('head', head)):
    env['DOTNET_JitStdOutFile'] = f'{out}/jit_{label}.txt'
    subprocess.run(['dotnet', f'{d}/SuffixTree.Esa.Bench.dll', 'build', '--input', inp, '--name', 'x', '--sa-kernel', 'pointer', '--lcp-kernel', 'direct'], env=env, stdout=subprocess.DEVNULL, check=True)
    t = open(env['DOTNET_JitStdOutFile']).read()
    t = re.sub(r'G_M\d+_', 'G_M_', t)
    t = re.sub(r'0x[0-9A-Fa-f]+', '0xX', t)
    texts[label] = t.split('\n')
a, b = texts['s1'], texts['head']
methods = [l for l in b if l.startswith('; Assembly listing for method')]
instr = lambda ls: [l for l in ls if l and not l.startswith(';')]
print(f'{len(methods)} methods listed; instruction lines: S1 {len(instr(a))}, head {len(instr(b))}')
diff = [(x, y) for x, y in zip(instr(a), instr(b)) if x != y]
print(f'instruction lines that differ: {len(diff)} (and the numbers of instruction lines are {"equal" if len(instr(a)) == len(instr(b)) else "DIFFERENT"})')
for x, y in diff[:20]:
    print('  S1  :', x)
    print('  head:', y)
print('comment lines that differ (method names of the LCP kernel, counts of inlinees):')
for x, y in zip(a, b):
    if x != y and (x.startswith(';') or y.startswith(';')):
        print('  S1  :', x[:150])
        print('  head:', y[:150])
