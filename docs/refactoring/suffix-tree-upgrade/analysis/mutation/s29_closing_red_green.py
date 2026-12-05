#!/usr/bin/env python3
"""The red / green evidence of the closing of the audit of S2.9: for each mutant of s29_closed.py, the test that closes it is run ALONE (a) on the code (green) and (b) on the code with the mutant (red), in a worktree at the commit under test.
usage: s29_closing_red_green.py <worktree> <listed.json> <out.tsv>; the worktree must be clean; the build flags are those of run_s25b_mutants.py (analyzers off)."""
import json, os, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s29_closed import CLOSED
wt, listed, out = sys.argv[1:4]
env = dict(os.environ, PATH=os.environ['PATH'] + ':/root/.dotnet', DOTNET_ROOT='/root/.dotnet', DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1', SEQERON_BENCH_DIR=os.environ.get('SEQERON_BENCH_DIR', '/tmp/stbench'))
PROJ = 'tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj'
FLAGS = ['-p:RunAnalyzers=false', '-p:EnforceCodeStyleInBuild=false', '-p:TreatWarningsAsErrors=false']
mutants = {m['id']: m for m in json.load(open(listed))}


def sh(cmd, limit=900):
    p = subprocess.run(cmd, cwd=wt, env=env, capture_output=True, text=True, timeout=limit)
    return p.returncode, p.stdout + p.stderr


def run_test(name):
    rc, txt = sh(['dotnet', 'test', PROJ, '-c', 'Release', '--nologo', '--no-build', '--filter', f'FullyQualifiedName~{name}'])
    last = [l for l in txt.splitlines() if l.startswith(('Passed!', 'Failed!'))]
    return rc, (last[-1] if last else f'no result (rc {rc}): ' + ' '.join(txt.split())[-200:])


rows = []
for mid, test in CLOSED.items():
    m = mutants[mid]
    path = os.path.join(wt, m['file'])
    src = open(path, encoding='utf-8').read()
    assert src.count(m['old']) == 1, mid
    sh(['dotnet', 'build', PROJ, '-c', 'Release', '--nologo', '-v', 'q'] + FLAGS)
    grc, green = run_test(test)
    try:
        open(path, 'w', encoding='utf-8').write(src.replace(m['old'], m['new']))
        brc, _ = sh(['dotnet', 'build', PROJ, '-c', 'Release', '--nologo', '-v', 'q'] + FLAGS)
        rrc, red = run_test(test)
    finally:
        open(path, 'w', encoding='utf-8').write(src)
    rows.append((mid, test, 'green on the code: ' + green, 'red on the mutant: ' + red, 'ok' if grc == 0 and rrc != 0 else 'CHECK'))
    print(rows[-1], flush=True)
with open(out, 'w') as f:
    f.write('id\ttest\tcode\tmutant\tverdict\n')
    for r in rows: f.write('\t'.join(r) + '\n')
