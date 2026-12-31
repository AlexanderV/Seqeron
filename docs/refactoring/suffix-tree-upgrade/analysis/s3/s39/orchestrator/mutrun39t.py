import os
WORK = os.environ.get('S39_WORK', os.getcwd())  # the scratch directory of the run (cases, outputs, lane directories)
REPO = os.environ.get('S39_REPO', os.getcwd())  # a checkout of the product head under test
DOTNET = os.environ.get('DOTNET_ROOT', os.path.expanduser('~/.dotnet'))
import json, os, subprocess, sys, time
lane = int(sys.argv[1]); nl = 2
W = f'{WORK}/m{lane}'; M = WORK + '/mut'
env = dict(os.environ, PATH=DOTNET + ':' + os.environ['PATH'], DOTNET_ROOT=DOTNET, DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1', NuGetAudit='false', DOTNET_gcServer='0')
muts = json.load(open(f'{M}/k2.json')); out = open(f'{M}/res_t_{lane}.jsonl', 'a')
def sh(cmd, cwd, to): return subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True, timeout=to)
for i, (f, ln, col, old, new) in enumerate(muts):
    if i % nl != lane: continue
    ln = int(ln); col = int(col); path = f'{W}/src/SuffixTree/Algorithms/SuffixTree.Esa/{f}'
    sh(['git', 'checkout', '--', '.'], W, 60)
    lines = open(path).read().split('\n'); s = lines[ln - 1]; assert s[col:col + len(old)] == old, (i, s, old)
    lines[ln - 1] = s[:col] + new + s[col + len(old):]; open(path, 'w').write('\n'.join(lines))
    rec = dict(i=i, file=f, line=ln, old=old, new=new); t0 = time.time()
    b = sh(['dotnet', 'build', 'tests/SuffixTree/SuffixTree.Esa.Tests', '-c', 'Release', '-p:NuGetAudit=false', '-nologo', '-v', 'q'], W, 1200)
    if b.returncode != 0: rec['status'] = 'rejected'; rec['why'] = [x for x in (b.stdout + b.stderr).split('\n') if 'error' in x][:1].__str__()[:200]
    else:
        try:
            t = sh(['dotnet', 'test', 'tests/SuffixTree/SuffixTree.Esa.Tests', '-c', 'Release', '--no-build', '--blame-hang-timeout', '5m', '--filter', 'FullyQualifiedName~SuffixTree.Esa.Tests.S3.Chaining&TestCategory!=Explicit'], W, 1500)
            txt = t.stdout
            failed = [x.strip() for x in txt.split('\n') if x.strip().startswith('Failed ')][:4]
            rec['status'] = 'killed' if (t.returncode != 0 or failed) else 'SURVIVED'; rec['killed_by'] = failed
            rec['summary'] = [x.strip() for x in txt.split('\n') if x.strip().startswith(('Passed!', 'Failed!'))][:1]
        except subprocess.TimeoutExpired: rec['status'] = 'killed'; rec['killed_by'] = ['timeout']
    rec['sec'] = round(time.time() - t0); out.write(json.dumps(rec) + '\n'); out.flush()
sh(['git', 'checkout', '--', '.'], W, 60)
