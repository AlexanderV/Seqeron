#!/usr/bin/env python3
"""Self-test of the package A2-12b-s7-dali-shim without network and without DaliLite (B09 WP96, F387). Run: python3 -I selftest_shim.py   (about 5 seconds; prints SELFTEST OK or fails with an assertion)
(1) the shim's rule on the 272 REAL index.html files of run 10 (tcoffee_sap_dali_runs_oracle.tsv.gz, section s4f: the remaining files of every call of the real DaliLite 3.3): the lines it prints, read by the glue's
    regexes `/Query\\s+(\\S+)/` / `/Sbjct\\s+(\\S+)/`, give EXACTLY the rows that the same regexes give on the whole page (48 blocks); the 224 pages without an alignment add nothing; nothing is left unmatched;
(2) the shim script itself against a mock `real program` (DALI_SHIM_REAL): stdout = the real stdout + the block lines, stderr and return code unchanged, index.html absent / stale / tags / entities / a line of another shape /
    several alignments and chunks / a missing program / a working directory removed during the call; the JSON log;
(3) merge_deterministic.py and convert_tcoffee_dali_shim_returned.py on a synthetic run (a temporary directory, nothing is written to the repository)."""
import csv, gzip, importlib.util, json, os, re, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '../../../../..'))
csv.field_size_limit(10 ** 9)
spec = importlib.util.spec_from_file_location('dali_shim', HERE + '/dali_shim.py')
shim = importlib.util.module_from_spec(spec)
spec.loader.exec_module(shim)


def glue_rows(text):
    """The glue of tc_generic_method.pl (seq2pdb_pair) as the port reads it: first token after every Query / Sbjct, '.' -> '-'."""
    a = b = ''
    for line in text.split('\n'):
        m = re.search(r'Query\s+(\S+)', line)
        if m: a += m.group(1)
        else:
            m = re.search(r'Sbjct\s+(\S+)', line)
            if m: b += m.group(1)
    return a.replace('.', '-'), b.replace('.', '-')


# ---------------------------------------------------------------------------------------------------------------- (1) the 272 real pages
oracle = ROOT + '/tests/Seqeron/Seqeron.Genomics.TCoffee.Tests/TestData/Alignment/tcoffee_sap_dali_runs_oracle.tsv.gz'
calls = pages = blocks = lines_printed = 0
for l in gzip.open(oracle, 'rt'):
    if l.startswith('#'): continue
    f = l.rstrip('\n').split('\t')
    if f[1] != 's4f': continue
    for c in json.loads(f[6])['calls']:
        calls += 1
        s = c['saved']
        assert glue_rows(c['out']) == ('', ''), 'precondition: DaliLite itself prints no Query / Sbjct line'
        k = s.find('=== REMAINING index.html (')
        assert k >= 0, 'every call left an index.html'
        k = s.index('\n', k) + 1
        j = s.find('\n=== ', k)
        page = s[k:j if j >= 0 else len(s)]
        printed, unmatched = shim.block_lines(page)
        assert unmatched == [], unmatched
        whole = glue_rows(page)
        assert glue_rows(c['out'] + ''.join(x + '\n' for x in printed)) == whole
        if whole[0]:
            blocks += 1
            lines_printed += len(printed)
            assert len(printed) % 2 == 0 and len(whole[0]) == len(whole[1]) and re.fullmatch(r'[A-Za-z-]+', whole[0] + whole[1])
        else:
            assert printed == []
            pages += 1
assert (calls, blocks, pages, lines_printed) == (272, 48, 224, 96), (calls, blocks, pages, lines_printed)
print('(1) 272 real index.html files: 48 blocks (96 lines) read by the glue regexes exactly as the page is, 224 pages add nothing')

# ---------------------------------------------------------------------------------------------------------------- (2) the shim against a mock program
BLOCK = ('<a name=alignment-1><h3> No 1: Query=mol1A Sbjct=mol2A Z-score=7.1</h3>\n\n<A HREF="#mol1A">back to top</A>\n<PRE>\n'
         'DSSP  ---LLLLLLL--LLHHHHhhHLLLLLLLLHHHHHHHL\nQuery ---EASWFFN--GWMHPFydRIPTFEKTQMSCAAIWF   32\nident                                 |   |\nSbjct easSFFNGWMhyPFYDRI--PPFEKTQYMCQAAIWEF   35\nDSSP  lllLLLLLLLlhHHHHHL--LLLLLLLLHHHHHHHHL\n\n\n</PRE>')
PAGE = ('<HTML><H1>Results</H1>\n<h1>Query: <a name="mol1A">mol1A</a></h1>\n' + BLOCK +
        '<a name=alignment-2><h3> No 2: Query=mol1A Sbjct=mol3A Z-score=4.0</h3>\n<PRE>\nDSSP  ABC\n<b>Query</b> AC.<i>D</i>-F&#45;G    5\nident\nSbjct A-GD.F&#45;G    6\nDSSP  ABC\n\n\n'
        'DSSP  ABC\nQuery HIK    8\nident\nSbjct HIK    9\nDSSP  ABC\n\n\n</PRE>\nQuery  AC1D  4\nSbjct: nothing\n')
EXPECT_BLOCK = ['Query ---EASWFFN--GWMHPFydRIPTFEKTQMSCAAIWF   32', 'Sbjct easSFFNGWMhyPFYDRI--PPFEKTQYMCQAAIWEF   35',
                'Query AC.D-F-G    5', 'Sbjct A-GD.F-G    6', 'Query HIK    8', 'Sbjct HIK    9']


def mock(tmp, body):
    p = tmp + '/real.sh'
    open(p, 'w').write('#!/bin/bash\n' + body)
    os.chmod(p, 0o755)
    return p


def run_shim(tmp, body, args=('-pairwise', 'pdb1.pdb', 'pdb2.pdb'), preset=None):
    wd = tmp + '/wd'
    os.makedirs(wd, exist_ok=True)
    for n in os.listdir(wd): os.remove(wd + '/' + n) if os.path.isfile(wd + '/' + n) else None
    if preset: open(wd + '/index.html', 'w').write(preset)
    logd = tmp + '/log'
    for n in (os.listdir(logd) if os.path.isdir(logd) else []): os.remove(logd + '/' + n)
    env = dict(os.environ, DALI_SHIM_REAL=mock(tmp, body), DALI_LOG_DIR=logd)
    r = subprocess.run([sys.executable, '-I', HERE + '/dali_shim.py'] + list(args), cwd=wd, env=env, capture_output=True)
    logs = [json.load(open(logd + '/' + n)) for n in sorted(os.listdir(logd))] if os.path.isdir(logd) else []
    return r, logs


with tempfile.TemporaryDirectory() as tmp:
    page_sh = tmp + '/page.html'
    open(page_sh, 'w').write(PAGE)
    # a program that prints, writes the page and fails with 3
    r, logs = run_shim(tmp, 'echo "system_cmd: echo lock"; echo oops >&2; cat %s > index.html; exit 3\n' % page_sh)
    got = r.stdout.decode('latin-1').split('\n')
    assert got == ['system_cmd: echo lock'] + EXPECT_BLOCK + [''], got
    assert r.returncode == 3 and r.stderr == b'oops\n'
    assert len(logs) == 1
    g = logs[0]
    assert (g['args'], g['rc'], g['index_state'], g['block'], g['real_stdout'], g['real_stderr']) == ('-pairwise pdb1.pdb pdb2.pdb', 3, 'read', EXPECT_BLOCK, 'system_cmd: echo lock\n', 'oops\n')
    assert g['unmatched'] == ['Query  AC1D  4'], g['unmatched']       # starts with Query, has another shape: not printed, logged ("Query: .." and "Sbjct: .." are no candidates)
    assert g['shim_stdout'] == r.stdout.decode('latin-1') and g['index_html'] == PAGE and g['index_bytes'] == len(PAGE) and g['cwd'].endswith('/wd')
    assert glue_rows(r.stdout.decode('latin-1')) == ('---EASWFFN--GWMHPFydRIPTFEKTQMSCAAIWFAC-D-F-GHIK', 'easSFFNGWMhyPFYDRI--PPFEKTQYMCQAAIWEFA-GD-F-GHIK'), glue_rows(r.stdout.decode('latin-1'))
    # no page: nothing is added, a clean exit
    r, logs = run_shim(tmp, 'echo hello\n')
    assert r.stdout == b'hello\n' and r.returncode == 0 and logs[0]['index_state'] == 'absent' and logs[0]['block'] == []
    # a page of an earlier call that this call did not touch is not read
    r, logs = run_shim(tmp, 'echo hello\n', preset=PAGE)
    assert r.stdout == b'hello\n' and logs[0]['index_state'] == 'stale-not-read'
    # a page rewritten by this call is read even if an old one existed
    r, logs = run_shim(tmp, 'rm -f index.html; cat %s > index.html\n' % page_sh, preset='old\n')
    assert r.stdout.decode().split('\n') == EXPECT_BLOCK + [''] and logs[0]['index_state'] == 'read'
    # standard output that does not end with a newline stays as it is (nothing is added in between)
    r, logs = run_shim(tmp, 'printf "partial"; cat %s > index.html\n' % page_sh)
    assert r.stdout.decode().startswith('partialQuery ---EASW')
    # the program cannot be started: return code 127 and a message, as a shell does
    r = subprocess.run([sys.executable, '-I', HERE + '/dali_shim.py', '-pairwise', 'a', 'b'], capture_output=True, cwd=tmp, env=dict(os.environ, DALI_SHIM_REAL=tmp + '/nonexistent', DALI_LOG_DIR=tmp + '/log2'))
    assert r.returncode == 127 and b'cannot run' in r.stderr and r.stdout == b''
    # the working directory is removed during the call (t_coffee does this to the directories of its jobs): no crash, same return code
    r, logs = run_shim(tmp, 'echo hi; cd /; rm -rf "$OLDPWD"; exit 2\n')
    assert r.returncode == 2 and r.stdout == b'hi\n' and logs[0]['index_state'] == 'absent' and logs[0]['cwd'] is None
    os.makedirs(tmp + '/wd', exist_ok=True)
    # an unwritable log directory never changes the behaviour
    r = subprocess.run([sys.executable, '-I', HERE + '/dali_shim.py', 'x'], capture_output=True, cwd=tmp + '/wd', env=dict(os.environ, DALI_SHIM_REAL=mock(tmp, 'echo ok\n'), DALI_LOG_DIR='/proc/nonexistent/x'))
    assert r.stdout == b'ok\n' and r.returncode == 0
    print('(2) the shim against a mock program: stdout / stderr / return code, absent / stale / tags / entities / other shapes / two alignments + a second chunk / no program / removed directory / unwritable log')

# ---------------------------------------------------------------------------------------------------------------- (3) merge + converter on a synthetic run
with tempfile.TemporaryDirectory() as tmp:
    def mkrow(flags, seqs, rows, calls_spec, stderr=''):
        shim_logs, dali = {}, {}
        for n, (args, rc, real_out, block, state) in enumerate(calls_spec):
            ns = 1000 + n
            out = real_out + ''.join(x + '\n' for x in block)
            shim_logs['shim_%d_%d.json' % (ns, 77 + n)] = json.dumps({'args': args, 'cwd': '/tmp/x%d/y' % n, 'rc': rc, 'index_state': state, 'index_bytes': 10 if state == 'read' else 0, 'index_sha256': 'ab' * 32 if state == 'read' else None,
                                                                       'index_html': '', 'block': block, 'unmatched': [], 'real_stdout': real_out, 'real_stderr': '', 'shim_stdout': out})
            dali['call_%d_%d.txt' % (77 + n, ns)] = 'ARGS: %s\nCWD: /tmp/x%d/y\nRC: %d\n--- STDOUT\n%s--- STDERR\n' % (args, n, rc, real_out)
            dali['call_%d_%d.txt.saved' % (77 + n, ns)] = '=== REMAINING index.html (10 bytes)\nxx\n=== REMAINING mol1.dssp (5 bytes)\nyy\n'
        extra = {'pdb': ['AC', 'AD'], 'out': {}, 'shim': shim_logs, 'dali': dali, 'stderr': stderr, 'stdout': ''}
        return '\t'.join(['dali_pair', flags, seqs, rows, json.dumps(extra, separators=(',', ':'))])
    A = ('-pairwise pdb1.pdb pdb2.pdb', 0, 'system_cmd: x 1234567\n', ['Query ACD    3', 'Sbjct A-D    3'], 'read')
    N = ('-pairwise pdb1.pdb pdb2.pdb', 0, 'system_cmd: x 1234567\n', [], 'read')
    STOP = '\n******************ERROR: You have not provided any method or enough Sequences[FATAL]\n/tmp/abc/def\n'
    sets_a = [mkrow('-method dali_pair', 'AC|AD', 'AC-|A-D', [A]), mkrow('-method dali_pair', 'AA|AB', 'FAIL:1', [N], STOP), mkrow('-method dali_pair', 'AE|AF', 'x|y', [A]), mkrow('-method dali_pair', 'AG|AH', 'p|q', [A])]
    changed_rows = mkrow('-method dali_pair', 'AE|AF', 'x|z', [A])
    changed_block = mkrow('-method dali_pair', 'AG|AH', 'p|q', [('-pairwise pdb1.pdb pdb2.pdb', 0, 'system_cmd: x 1234567\n', ['Query ACE    3', 'Sbjct A-E    3'], 'read')])
    sets_b = [sets_a[0].replace('1234567', '7654321'), sets_a[1], changed_rows, changed_block]       # 5+ digit numbers (process ids) do not make a difference
    for d, sets in (('a', sets_a), ('b', sets_b)):
        os.makedirs(tmp + '/s7' + d)
        open(tmp + '/s7%s/tcoffee_external_oracle.tsv' % d, 'w').write('feature\tflags\tseqs\trows\textra\n' + '\n'.join(sets) + '\n')
    r = subprocess.run([sys.executable, '-I', HERE + '/merge_deterministic.py', tmp + '/s7a', tmp + '/s7b', tmp + '/run/out/s7'], capture_output=True, text=True)
    assert r.returncode == 0 and 'MERGE: 4 sets, 2 equal in both runs (1 alignments, 1 stops), 2 nondeterministic' in r.stdout, r.stdout + r.stderr
    nd = open(tmp + '/run/out/s7/nondeterministic.tsv').read().split('\n')
    assert nd[1].startswith('2\t') and 'rows differ' in nd[1] and nd[2].startswith('3\t') and 'call 0: block differs' in nd[2], nd
    open(tmp + '/run/out/ENV.txt', 'w').write('t_coffee: T-COFFEE 13.41\nDaliLite tarball: 85f6dd8d  x\nshim: abc  /opt/x\n')
    outgz = tmp + '/o.tsv.gz'
    r = subprocess.run([sys.executable, '-I', ROOT + '/scripts/alignment/convert_tcoffee_dali_shim_returned.py', outgz, tmp + '/run'], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.startswith('2 rows'), r.stdout + r.stderr
    text = gzip.open(outgz, 'rt').read().split('\n')
    prov = [l for l in text if l.startswith('#')]
    data = [l.split('\t') for l in text if l and not l.startswith('#')]
    assert any('differ (idx 2 3)' in l for l in prov) and len(data) == 2 and [d[0] for d in data] == ['0', '1'] and data[1][3] == 'FAIL:1'
    e0 = json.loads(data[0][4])
    c = e0['calls'][0]
    assert c['out'] == 'system_cmd: x 1234567\nQuery ACD    3\nSbjct A-D    3\n' and c['real_out'] == 'system_cmd: x 1234567\n' and c['block'] == ['Query ACD    3', 'Sbjct A-D    3'] and c['files'] == [['index.html', 10], ['mol1.dssp', 5]] and c['cwd'] == '/tmp/xN/y'
    e1 = json.loads(data[1][4])
    assert e1['stop'].startswith('******************ERROR') and '<p>' in e1['stop'] and e1['calls'][0]['block'] == []
    print('(3) merge_deterministic.py and the converter on a synthetic run (equal sets kept, stops kept, differing rows / blocks listed, process numbers ignored, shim and wrapper logs paired)')
print('SELFTEST OK')
