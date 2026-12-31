import os
WORK = os.environ.get('S39_WORK', os.getcwd())  # the scratch directory of the run (cases, outputs, lane directories)
REPO = os.environ.get('S39_REPO', os.getcwd())  # a checkout of the product head under test
DOTNET = os.environ.get('DOTNET_ROOT', os.path.expanduser('~/.dotnet'))
import json, os, subprocess, sys, time, shutil
lane = int(sys.argv[1]); nl = 2
W = f'{WORK}/m{lane}'; L = f'{WORK}/lane{lane}'; M = WORK + '/mut'
env = dict(os.environ, PATH=DOTNET + ':' + os.environ['PATH'], DOTNET_ROOT=DOTNET, DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1', NuGetAudit='false', DOTNET_gcServer='0')
muts = json.load(open(f'{M}/mutants2.json'))
ids = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 and sys.argv[2] != 'all' else list(range(len(muts)))
out = open(f'{M}/res2_{lane}.jsonl', 'a')
def sh(cmd, cwd, to, e=env): return subprocess.run(cmd, cwd=cwd, env=e, capture_output=True, text=True, timeout=to)
def same(path, base): return open(path, 'rb').read() == open(base, 'rb').read()
def kills():
    d = f'{L}/drv/drv39.dll'
    steps = [
        ('fwd', ['dotnet', d, 'probe', 'fwd'], 60, None, f'{M}/fwd.base'),
        ('cancelbuf', ['dotnet', d, 'probe', 'cancelbuf'], 120, None, f'{M}/cancelbuf.base'),
        ('edge', ['dotnet', d, 'probe', 'edge'], 60, None, f'{M}/edge.base'),
        ('dense', ['dotnet', d, 'prod', f'{M}/dense.txt', f'{L}/o.dense'], 120, None, f'{M}/dense.base'),
        ('many', ['dotnet', d, 'prod', f'{M}/many.txt', f'{L}/o.many'], 120, None, f'{M}/many.base'),
        ('args', ['dotnet', d, 'probe', 'args'], 60, None, f'{M}/args.base'),
        ('limits', ['dotnet', d, 'limits'], 120, dict(env, DOTNET_GCHeapHardLimit='0x40000000'), f'{M}/limits.base'),
        ('corpus', ['dotnet', d, 'prod', WORK + '/corpus.cases', f'{L}/o.corpus'], 120, None, f'{M}/corpus.base'),
        ('cases', ['dotnet', d, 'prod', f'{M}/cases.txt', f'{L}/o.cases'], 180, None, f'{M}/cases.base'),
        ('e2e', ['dotnet', d, 'e2e', WORK + '/mute2e.e2e', f'{L}/o.e2e', f'{L}/e2ework'], 180, None, f'{M}/e2e.base'),
    ]
    for name, cmd, to, e, base in steps:
        try:
            r = sh(cmd, L, to, e or env)
        except subprocess.TimeoutExpired:
            return f'{name}: timeout (hang)'
        if name in ('args', 'fwd', 'cancelbuf', 'edge'): got = r.stdout + r.stderr; ok = got.encode() == open(base, 'rb').read() if r.returncode == 0 else False
        elif name == 'limits': got = r.stdout + r.stderr; ok = got.encode() == open(base, 'rb').read() if r.returncode == 0 else False
        else:
            ok = r.returncode == 0 and os.path.exists(cmd[-1] if name != 'e2e' else cmd[-2]) and same(cmd[-1] if name != 'e2e' else cmd[-2], base)
        if not ok: return f'{name}: differs' + (f' rc={r.returncode}' if r.returncode else '')
    return None
for k, i in enumerate(ids):
    if k % nl != lane: continue
    f, ln, col, old, new = muts[i]; path = f'{W}/src/SuffixTree/Algorithms/SuffixTree.Esa/{f}'
    sh(['git', 'checkout', '--', '.'], W, 60)
    lines = open(path).read().split('\n'); s = lines[ln - 1]; assert s[col:col + len(old)] == old, (i, s, old)
    lines[ln - 1] = s[:col] + new + s[col + len(old):]; open(path, 'w').write('\n'.join(lines))
    rec = dict(i=i, file=f, line=ln, old=old, new=new, src=s.strip()[:120]); t0 = time.time()
    r = sh(['dotnet', 'build', 'src/SuffixTree/Algorithms/SuffixTree.Esa/SuffixTree.Esa.csproj', '-c', 'Release', '-o', f'{L}/out', '-p:NuGetAudit=false', '-nologo', '-v', 'q'], W, 900)
    if r.returncode != 0:
        rec['status'] = 'rejected'; rec['why'] = [x for x in (r.stdout + r.stderr).split('\n') if 'error' in x][:1].__str__()[:160]
    else:
        shutil.copy(f'{L}/out/SuffixTree.Esa.dll', f'{L}/drv/SuffixTree.Esa.dll')
        kb = kills(); rec['killed_by'] = kb; rec['status'] = 'killed' if kb else 'SURVIVED'
    rec['sec'] = round(time.time() - t0); out.write(json.dumps(rec) + '\n'); out.flush()
sh(['git', 'checkout', '--', '.'], W, 60)
