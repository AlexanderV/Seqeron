#!/usr/bin/env python3
"""Network-free self-test of run_cases.py against mock programs (about 3 seconds): a program that works, one that crashes (the pre-flight must stop), one that is not deterministic (the sets must be
listed, not returned), and the checks on the files that are written. Exit status 0 = ok."""
import gzip, json, os, stat, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
OK = '''#!/usr/bin/env python3
import sys, os
infile = [a for a in sys.argv[1:] if a.upper().startswith('-INFILE=')]
name = infile[0].split('=', 1)[1] if infile else sys.argv[1]
base = name.rsplit('.', 1)[0] + '.' if '.' in name else name + '.'
if any(a.upper() == '-ALIGN' for a in sys.argv[1:]):
    open(base + 'aln', 'w').write('CLUSTAL 2.1 multiple sequence alignment\\n')
    open(base + 'dnd', 'w').write('(a:0.1,b:0.1);\\n')
    print('CLUSTAL-Alignment file created  [' + base + 'aln]')
else:
    open(base + 'ph', 'w').write('(a:0.1,b:0.1);\\n')
    print('Phylogenetic tree file created:   [' + base + 'ph]')
'''
CRASH = '#!/usr/bin/env python3\nimport os, signal\nos.kill(os.getpid(), signal.SIGSEGV)\n'
RANDOM = OK + 'import random\nprint(random.random())\n'


def mock(d, name, body):
    p = os.path.join(d, name)
    open(p, 'w').write(body)
    os.chmod(p, os.stat(p).st_mode | stat.S_IEXEC)
    return p


def run(binary, out, limit='6'):
    return subprocess.run([sys.executable, '-I', os.path.join(HERE, 'run_cases.py'), '--bin', binary, '--out', out, '--limit', limit], capture_output=True, text=True)


def main():
    with tempfile.TemporaryDirectory() as d:
        # the mock lives under /usr/bin-less PATH: run_cases gives the program PATH=/usr/bin:/bin only, the interpreter is found through the shebang's env
        ok, crash, rnd = mock(d, 'ok', OK.replace('#!/usr/bin/env python3', '#!' + sys.executable)), mock(d, 'crash', CRASH.replace('#!/usr/bin/env python3', '#!' + sys.executable)), mock(d, 'rnd', RANDOM.replace('#!/usr/bin/env python3', '#!' + sys.executable))
        o1 = os.path.join(d, 'o1')
        r = run(ok, o1)
        assert 'preflight ok' in r.stdout, r.stdout + r.stderr
        rows = [json.loads(l) for l in gzip.open(os.path.join(o1, 'clustalw_upgma_tree_oracle.jsonl.gz'), 'rt')]
        assert len(rows) == 6 and all(x['rc'] == 0 and 'ph' in ''.join(x['out']) for x in rows), rows[:1]
        assert {'id', 'group', 'mode', 'args', 'files', 'stdout', 'stderr', 'rc', 'out'} <= set(rows[0])
        arows = [json.loads(l) for l in gzip.open(os.path.join(o1, 'clustalw_upgma_align_oracle.jsonl.gz'), 'rt')]
        assert len(arows) == 6 and all(x['rc'] == 0 for x in arows) and all(x['group'].startswith('upgma') for x in arows), arows[:1]
        assert open(os.path.join(o1, 'SUMMARY.txt')).read().startswith('12 oracle rows of 12 sets')
        o2 = os.path.join(d, 'o2')
        r = run(crash, o2)
        assert 'PREFLIGHT FAILED' in r.stdout and not os.path.exists(os.path.join(o2, 'clustalw_upgma_tree_oracle.jsonl.gz')), r.stdout
        o3 = os.path.join(d, 'o3')
        r = run(rnd, o3)
        assert 'preflight ok' not in r.stdout or open(os.path.join(o3, 'nondeterministic.txt')).read().count('nondeterministic') == 12, r.stdout
        o4 = os.path.join(d, 'o4')
        r = run(os.path.join(d, 'missing'), o4)
        assert 'PREFLIGHT FAILED' in r.stdout
    cases = [json.loads(l) for l in gzip.open(os.path.join(HERE, 'inputs', 'cases.jsonl.gz'), 'rt')]
    groups = {}
    for c in cases:
        groups[c['group']] = groups.get(c['group'], 0) + 1
        assert any(a.upper() == '-TREE' for a in c['args']) and any(a.upper() == '-CLUSTERING=UPGMA' for a in c['args']), c['id']
    assert len(groups) == 6 and all(n == 300 for n in groups.values()), groups
    align = [json.loads(l) for l in gzip.open(os.path.join(HERE, 'inputs', 'cases_align.jsonl.gz'), 'rt')]
    agroups, ids = {}, set()
    for c in align:
        agroups[c['group']] = agroups.get(c['group'], 0) + 1
        ids.add(c['id'])
        assert sum(a.upper() == '-CLUSTERING=UPGMA' for a in c['args']) == 1 and not any(a.upper().startswith('-CLUSTERING=') and a.upper() != '-CLUSTERING=UPGMA' for a in c['args']), c['id']
        assert not any(a.upper() in ('-TREE', '-BOOTSTRAP') or a.upper().startswith('-BOOTSTRAP=') for a in c['args']), c['id']
    assert len(agroups) == 7 and all(n == 300 for n in agroups.values()) and len(ids) == 2100, agroups
    print('selftest ok:', groups, agroups)


if __name__ == '__main__':
    main()
