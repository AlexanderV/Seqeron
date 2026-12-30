#!/usr/bin/env python3
"""ST-S3 work package S3.9, row R14: the runner of the mutation audit (the method of S3.7 and S3.8: a worktree, one replacement that must occur exactly once, the product built with the analyzers, the tests, restore).
usage: run_s39_mutants.py <worktree> <results dir> <lane> <lanes> [<id prefix filter>]
       run_s39_mutants.py --check <worktree>   (every replacement occurs exactly once in the worktree and changes the text)
A lane takes the mutants whose index modulo <lanes> is <lane>; a mutant whose result file exists is skipped (the run resumes after a restart of the machine). Verdicts: killed (a test failed, or the test host hung and was ended by the blame timeout, or
crashed), survived (every test passed), unbuilt (the analyzers or the compiler rejected it: it is rewritten, never counted)."""
import json, os, re, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mutants_s39 import M

if sys.argv[1] == '--check':
    wt = sys.argv[2]
    bad = 0
    for mid, rel, old, new in M:
        text = open(os.path.join(wt, rel)).read()
        n = text.count(old)
        if n != 1 or old == new:
            print('BAD', mid, rel.split('/')[-1], 'occurrences', n)
            bad += 1
    ids = [m[0] for m in M]
    assert len(ids) == len(set(ids)), 'duplicate ids'
    print(len(M), 'mutants,', bad, 'bad')
    sys.exit(1 if bad else 0)

wt, out, lane, lanes = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
only = sys.argv[5] if len(sys.argv) > 5 else ''
os.makedirs(out, exist_ok=True)
env = dict(os.environ, DOTNET_gcServer='0', DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1')
dotnet_root = env.get('DOTNET_ROOT') or os.path.expanduser('~/.dotnet')
env['PATH'] = env['PATH'] + ':' + dotnet_root
env['DOTNET_ROOT'] = dotnet_root
csproj = 'tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj'
PACKAGE = 'FullyQualifiedName~SuffixTree.Esa.Tests.S3.Chaining'

def run(cmd, timeout):
    t0 = time.time()
    try:
        p = subprocess.run(cmd, cwd=wt, env=env, capture_output=True, text=True, timeout=timeout)
        return p.returncode, p.stdout + p.stderr, time.time() - t0
    except subprocess.TimeoutExpired as e:
        return 124, (e.stdout or b'').decode(errors='ignore') if isinstance(e.stdout, bytes) else (e.stdout or ''), time.time() - t0

for index, (mid, rel, old, new) in enumerate(M):
    if index % lanes != lane or (only and not mid.startswith(only)):
        continue
    result = os.path.join(out, mid + '.json')
    if os.path.exists(result):
        continue
    path = os.path.join(wt, rel)
    original = open(path).read()
    assert original.count(old) == 1, (mid, original.count(old))
    open(path, 'w').write(original.replace(old, new))
    record = {'id': mid, 'file': rel.split('/')[-1], 'start': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}
    try:
        rc, text, secs = run(['dotnet', 'build', csproj, '-c', 'Release', '--no-restore', '-p:NuGetAudit=false', '--nologo'], 900)
        record['build_s'] = round(secs, 1)
        if rc != 0:
            errs = sorted({re.sub(r' \[.*', '', l.strip()) for l in text.splitlines() if ': error ' in l})[:3]
            record.update(status='unbuilt', detail=[re.sub(r'^.*?/src/', 'src/', e) for e in errs])
        else:
            rc, text, secs = run(['dotnet', 'test', csproj, '-c', 'Release', '--no-build', '--no-restore', '--filter', PACKAGE, '--blame-hang', '--blame-hang-timeout', '4m', '--nologo'], 1200)
            record['test_s'] = round(secs, 1)
            failed = re.findall(r'^\s+Failed (\S+)', text, re.M)
            if rc != 0:
                record['status'] = 'killed'
                record['by'] = failed[:6] if failed else ['(the test host hung or crashed: ended by the blame timeout or the process limit)']
            else:
                record['status'] = 'survived'
    finally:
        open(path, 'w').write(original)
    record['end'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
    json.dump(record, open(result, 'w'))
