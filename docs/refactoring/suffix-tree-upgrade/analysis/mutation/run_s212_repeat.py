#!/usr/bin/env python3
"""The repeat of the kills of the audit of work package S2.12 that rest on a counter, a timing or an open file (the brief: three runs alone on the final tests): each mutant of the list is built once in the worktree, and the test that killed it (the first
failing test of the joined result, by its method name, so that every case of it runs) is run three times in a row, alone. The mutant is confirmed when all three runs fail. The source file is restored after every mutant.
usage: run_s212_repeat.py <worktree> <listed.json> <joined.tsv> <ids file> <out.tsv>   (a line of the ids file is `id` or `id test method`; an id that the joined file does not give a killing test is run with the filter of its stage 1)"""
import json, os, re, signal, subprocess, sys

ROOT, LISTED, JOINED, IDS, OUT = sys.argv[1:6]
env = dict(os.environ, PATH=os.environ['PATH'] + ':/root/.dotnet', DOTNET_ROOT='/root/.dotnet', DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1')
PROJ = ROOT + '/tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj'
FLAGS = ['-p:RunAnalyzers=false', '-p:EnforceCodeStyleInBuild=false', '-p:TreatWarningsAsErrors=false']
LIMIT = int(os.environ.get('REPEAT_TEST_LIMIT', '900'))


def sh(args, limit):
    p = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env, start_new_session=True)
    try:
        txt, _ = p.communicate(timeout=limit)
        return txt, False
    except subprocess.TimeoutExpired:
        os.killpg(p.pid, signal.SIGKILL)
        txt, _ = p.communicate()
        return txt, True


mutants = {m['id']: m for m in json.load(open(LISTED))}
killer = {}
for line in list(open(JOINED))[1:]:
    p = line.rstrip('\n').split('\t')
    mm = re.search(r'first (\S+)', p[2])
    if mm:
        killer[p[0]] = re.sub(r'\(.*', '', mm.group(1)).rstrip(')')
ids = []
for l in open(IDS):
    if l.strip():
        parts = l.split()
        ids.append(parts[0])
        if len(parts) > 1:
            killer[parts[0]] = parts[1]  # a line 'id test': the test to run, when the test of the joined file is not the one that kills in the final tests
rows = []
originals = {}
try:
    for i in ids:
        m = mutants[i]
        path = os.path.join(ROOT, m['file'])
        if path not in originals:
            originals[path] = open(path).read()
        orig = originals[path]
        if orig.count(m['old']) != 1:
            rows.append((i, '?', 'PATTERN-NOT-UNIQUE'))
        else:
            open(path, 'w').write(orig.replace(m['old'], m['new']))
            txt, hung = sh(['dotnet', 'build', PROJ, '-c', 'Release', '--nologo', '-v', 'q'] + FLAGS, 900)
            if hung or re.search(r'error (CS|IDE|CA|S)\d+', txt) or 'Build FAILED' in txt:
                rows.append((i, '?', 'BUILD-ERROR'))
            else:
                test = killer.get(i)
                filt = f'FullyQualifiedName~{test}' if test else m['filter']
                failed = 0
                for _ in range(3):
                    out, hang = sh(['dotnet', 'test', PROJ, '-c', 'Release', '--nologo', '--no-build', '--filter', filt], LIMIT)
                    if hang or 'Failed!' in out or re.search(r'^\s+Failed ', out, re.M) or 'Test host process crashed' in out:
                        failed += 1
                rows.append((i, test or 'the stage 1 filter', f'{failed} of 3 runs failed'))
            open(path, 'w').write(orig)
        open(OUT, 'w').write('\n'.join('\t'.join(map(str, r)) for r in rows) + '\n')
finally:
    for path, orig in originals.items():
        open(path, 'w').write(orig)
