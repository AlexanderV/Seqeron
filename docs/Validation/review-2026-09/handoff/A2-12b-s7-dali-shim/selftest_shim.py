#!/usr/bin/env python3
"""Self-test of the package A2-12b-s7-dali-shim without network and without DaliLite (B09 WP96, F387). Run: python3 -I selftest_shim.py   (about 5 seconds; prints SELFTEST OK or fails with an assertion)
(1) the shim's rule on the 272 REAL index.html files of run 10 (tcoffee_sap_dali_runs_oracle.tsv.gz, section s4f: the remaining files of every call of the real DaliLite 3.3): the lines it prints, read by the glue's
    regexes `/Query\\s+(\\S+)/` / `/Sbjct\\s+(\\S+)/`, give EXACTLY the rows that the same regexes give on the whole page (48 blocks); the 224 pages without an alignment add nothing; nothing is left unmatched;
(2) the shim script itself against a mock `real program` (DALI_SHIM_REAL): stdout = the real stdout + the block lines, stderr and return code unchanged, index.html absent / stale / tags / entities / a line of another shape /
    several alignments and chunks / a missing program / a working directory removed during the call; the JSON log;
(3) merge_deterministic.py and convert_tcoffee_dali_shim_returned.py on a synthetic run (a temporary directory, nothing is written to the repository);
(4) the library mode of the package (B09 WP99, F390; `./run.sh lib`; B09 WP100 / F391: `./run.sh lib2` = control run + health check, 4d): merge_deterministic.py --lib --idx --reference and `convert_tcoffee_dali_shim_returned.py --lib` on a synthetic run with library texts, a stop without a library file, a run whose
    library or alignment differs, a reference mismatch; the generator's OUT_LIB switch (the commands it builds, against a mock t_coffee) and the shell scripts."""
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
    def make_logs(calls_spec):
        shim_logs, dali = {}, {}
        for n, (args, rc, real_out, block, state) in enumerate(calls_spec):
            ns = 1000 + n
            out = real_out + ''.join(x + '\n' for x in block)
            shim_logs['shim_%d_%d.json' % (ns, 77 + n)] = json.dumps({'args': args, 'cwd': '/tmp/x%d/y' % n, 'rc': rc, 'index_state': state, 'index_bytes': 10 if state == 'read' else 0, 'index_sha256': 'ab' * 32 if state == 'read' else None,
                                                                       'index_html': '', 'block': block, 'unmatched': [], 'real_stdout': real_out, 'real_stderr': '', 'shim_stdout': out})
            dali['call_%d_%d.txt' % (77 + n, ns)] = 'ARGS: %s\nCWD: /tmp/x%d/y\nRC: %d\n--- STDOUT\n%s--- STDERR\n' % (args, n, rc, real_out)
            dali['call_%d_%d.txt.saved' % (77 + n, ns)] = '=== LS\ntotal 8\n-rw-r--r-- 1 root root  3794 Dec  4 16:11 pdb1.pdb\n-rw-r--r-- 1 root root     1 Dec  4 16:11 pdb2.pdb\n=== REMAINING index.html (10 bytes)\nxx\n=== REMAINING mol1.dssp (5 bytes)\nyy\n'
        return shim_logs, dali

    def mkrow(flags, seqs, rows, calls_spec, stderr='', lib=None, calls_only=None, stderr_only='', tm=None):
        shim_logs, dali = make_logs(calls_spec)
        extra = {'pdb': ['AC', 'AD'], 'out': {} if tm is None else {'TMalign_pair': tm}, 'shim': shim_logs, 'dali': dali, 'stderr': stderr, 'stdout': ''}
        if lib is not None:       # library mode: extra.lib and the logs of the second (-lib_only) run
            extra['lib'] = lib
            extra['shim_only'], extra['dali_only'] = make_logs(calls_only if calls_only is not None else calls_spec)
            extra['stderr_only'], extra['stdout_only'] = stderr_only, ''
        return '\t'.join(['dali_pair', flags, seqs, rows, json.dumps(extra, separators=(',', ':'))])
    A = ('-pairwise pdb1.pdb pdb2.pdb', 0, 'system_cmd: x 1234567\n', ['Query ACD    3', 'Sbjct A-D    3'], 'read')
    N = ('-pairwise pdb1.pdb pdb2.pdb', 0, 'system_cmd: x 1234567\n', [], 'read')
    STOP = '\n******************ERROR: You have not provided any method or enough Sequences[FATAL]\n/tmp/abc/def\n'
    sets_a = [mkrow('-method dali_pair', 'AC|AD', 'AC-|A-D', [A]), mkrow('-method dali_pair', 'AA|AB', 'FAIL:1', [N], STOP), mkrow('-method dali_pair', 'AE|AF', 'x|y', [A]), mkrow('-method dali_pair', 'AG|AH', 'p|q', [A])]
    changed_rows = mkrow('-method dali_pair', 'AE|AF', 'x|z', [A])
    changed_block = mkrow('-method dali_pair', 'AG|AH', 'p|q', [('-pairwise pdb1.pdb pdb2.pdb', 0, 'system_cmd: x 1234567\n', ['Query ACE    3', 'Sbjct A-E    3'], 'read')])
    sets_b = [sets_a[0].replace('1234567', '7654321').replace('! CPU 160', '! CPU 0'), sets_a[1], changed_rows, changed_block]       # 5+ digit numbers (process ids) do not make a difference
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

# ---------------------------------------------------------------------------------------------------------------- (4) the library mode
LIB = '! TC_LIB_FORMAT_01\n2\nq000 3 ACD\nq001 3 A-D\n# 1 2\n 1 1 1000 1\n 3 2 1000 1\n! SEQ_1_TO_N\n'
with tempfile.TemporaryDirectory() as tmp:
    A = ('-pairwise pdb1.pdb pdb2.pdb', 0, 'system_cmd: x 1234567\n', ['Query ACD    3', 'Sbjct A-D    3'], 'read')
    N = ('-pairwise pdb1.pdb pdb2.pdb', 0, 'system_cmd: x 1234567\n', [], 'read')
    STOP = '\n******************ERROR: You have not provided any method or enough Sequences[FATAL]\n/tmp/abc/def\n'
    L = {'full': LIB, 'only': LIB, 'rc_full': 0, 'rc_only': 0}
    NOLIB = {'full': None, 'only': None, 'rc_full': 1, 'rc_only': 1}
    F = '-method dali_pair'
    # positions of the run: 0, 5, 11, 40 (--idx in any order); the reference = the run without -out_lib (idx -> rows, calls[].out)
    sets_a = [mkrow(F, 'AC|AD', 'AC-|A-D', [A], lib=dict(L, only=LIB + '! CPU 160\n')), mkrow(F, 'AA|AB', 'FAIL:1', [N], STOP, lib=NOLIB, stderr_only=STOP), mkrow(F, 'AE|AF', 'x|y', [A], lib=L), mkrow('-method TMalign_pair,dali_pair', 'AG|AH', 'p|q', [A], lib=L, tm={'0,1': 'TM text'})]
    ref_rows = ['AC-|A-D', 'FAIL:1', 'x|y', 'p|WRONG']                                  # the last set: the final alignment WITH -out_lib differs from the run without it
    lib_b = dict(L, only=LIB.replace('1000 1\n 3', '999 1\n 3'))
    sets_b = [sets_a[0].replace('1234567', '7654321').replace('! CPU 160', '! CPU 0'), sets_a[1], mkrow(F, 'AE|AF', 'x|y', [A], lib=lib_b), sets_a[3]]       # set 11: the -lib_only library differs between the runs
    for d, sets in (('a', sets_a), ('b', sets_b)):
        os.makedirs(tmp + '/lib' + d)
        open(tmp + '/lib%s/tcoffee_external_oracle.tsv' % d, 'w').write('feature\tflags\tseqs\trows\textra\n' + '\n'.join(sets) + '\n')
    ref = ['# provenance']
    for pos, (seqs, rows) in zip((0, 5, 11, 40), (('AC|AD', ref_rows[0]), ('AA|AB', ref_rows[1]), ('AE|AF', ref_rows[2]), ('AG|AH', ref_rows[3]))):
        calls_ref = [{'out': 'system_cmd: x 9999999\nQuery ACD    3\nSbjct A-D    3\n' if pos in (0, 11, 40) else 'system_cmd: x 9999999\n'}]
        ref.append('\t'.join([str(pos), '-method TMalign_pair,dali_pair' if pos == 40 else F, seqs, rows, json.dumps({'calls': calls_ref})]))
    with gzip.open(tmp + '/ref.tsv.gz', 'wt') as f: f.write('\n'.join(ref) + '\n')
    r = subprocess.run([sys.executable, '-I', HERE + '/merge_deterministic.py', tmp + '/liba', tmp + '/libb', tmp + '/run/out/lib', '--lib', '--idx', '40,0,11,5', '--reference', tmp + '/ref.tsv.gz'], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    assert 'MERGE: 4 sets, 3 equal in both runs (2 alignments, 1 stops), 1 nondeterministic' in r.stdout, r.stdout
    assert 'NONDET set 11 library (only) differs' in r.stdout, r.stdout
    assert 'REFERENCE: 2 of 3 kept sets equal the run without -out_lib (final alignment and shim output of every call), 1 differ' in r.stdout, r.stdout
    assert 'REFERENCE set 40 the final alignment with -out_lib differs from the reference: p|q / p|WRONG' in r.stdout, r.stdout
    kept = open(tmp + '/run/out/lib/tcoffee_external_oracle.tsv').read().split('\n')
    assert [l.split('\t')[0] for l in kept[1:] if l] == ['0', '5', '40'], kept         # positions sorted 0, 5, 11, 40 -> rows 0, 1, 2, 3
    assert open(tmp + '/run/out/lib/reference_check.tsv').read() == 'idx\tdifference\n40\tthe final alignment with -out_lib differs from the reference: p|q / p|WRONG\n'
    # a run without the library record is refused, not silently merged
    os.makedirs(tmp + '/old')
    open(tmp + '/old/tcoffee_external_oracle.tsv', 'w').write('feature\tflags\tseqs\trows\textra\n' + mkrow(F, 'AC|AD', 'AC-|A-D', [A]) + '\n')
    r = subprocess.run([sys.executable, '-I', HERE + '/merge_deterministic.py', tmp + '/old', tmp + '/old', tmp + '/o2', '--lib'], capture_output=True, text=True)
    assert 'NONDET set 0 a run has no library record' in r.stdout, r.stdout
    # the converter, library mode (set 11 is not recorded: differs between the runs)
    open(tmp + '/run/out/ENV.txt', 'w').write('t_coffee: T-COFFEE 13.41\nDaliLite tarball: 85f6dd8d  x\nshim: abc  /opt/x\n')
    open(tmp + '/run/out/merge.log', 'w').write('MERGE: ok\nREFERENCE: ok\n')
    outgz = tmp + '/lib.tsv.gz'
    r = subprocess.run([sys.executable, '-I', ROOT + '/scripts/alignment/convert_tcoffee_dali_shim_returned.py', '--lib', outgz, tmp + '/run'], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.startswith('3 rows'), r.stdout + r.stderr
    text = gzip.open(outgz, 'rt').read().split('\n')
    assert any('REFERENCE: ok' in l for l in text if l.startswith('#')) and any('1 differ (idx 11)' in l for l in text if l.startswith('#'))
    data = [l.split('\t') for l in text if l and not l.startswith('#')]
    assert [d[0] for d in data] == ['0', '5', '40'] and data[1][3] == 'FAIL:1' and data[0][3] == 'AC-|A-D'
    x0, x1 = json.loads(data[0][4]), json.loads(data[1][4])
    assert x0['full']['lib'] == LIB and x0['only']['lib'] == LIB + '! CPU 160\n' and x0['full']['rc'] == 0 and x0['full']['calls'] == [{'args': '-pairwise pdb1.pdb pdb2.pdb', 'rc': 0, 'pdb_bytes': [3794, 1], 'block': ['Query ACD    3', 'Sbjct A-D    3'], 'unmatched': [], 'index_state': 'read'}]
    assert 'tm' not in x0 and json.loads(data[2][4])['tm'] == {'0,1': 'TM text'}
    assert x1['full']['lib'] is None and x1['only']['lib'] is None and x1['full']['rc'] == 1 and x1['full']['stop'].startswith('******************ERROR') and x1['only']['stop'].startswith('******************ERROR') and x1['full']['calls'][0]['block'] == []
    print('(4a) merge --lib --idx --reference and the converter --lib on a synthetic run (libraries kept as written, a stop without a file, a differing library listed, a reference mismatch reported, positions mapped)')

# the generator's OUT_LIB switch against a mock t_coffee: the full run gets `-out_lib`, the second run `-lib_only -out_lib`, each in its own HOME with its own DaliLite log directory
with tempfile.TemporaryDirectory() as tmp:
    mockbin = tmp + '/bin'
    os.makedirs(mockbin)
    open(mockbin + '/t_coffee', 'w').write('#!/bin/bash\necho "$HOME $@" >> %s/calls.txt\nwhile [ $# -gt 0 ]; do case "$1" in -out_lib) shift; printf "LIB of %%s\\n" "$HOME" > "$1";; -outfile) shift; printf ">q000\\nAC\\n>q001\\nA-\\n" > "$1";; esac; shift; done\n' % tmp)
    os.chmod(mockbin + '/t_coffee', 0o755)
    r = subprocess.run([sys.executable, '-I', ROOT + '/scripts/alignment/generate_tcoffee_external_oracle.py', tmp + '/g', 'dali_pair'], capture_output=True, text=True,
                       env=dict(os.environ, PATH=mockbin + ':' + os.environ['PATH'], OUT_LIB='1', ONLY='3', WORKERS='1', TC_STDERR='1', FULL_BACKBONE='1'))
    assert r.returncode == 0, r.stdout + r.stderr
    rows = open(tmp + '/g/tcoffee_external_oracle.tsv').read().split('\n')
    ex = json.loads(rows[1].split('\t')[4])
    calls_txt = open(tmp + '/calls.txt').read().split('\n')
    assert len([c for c in calls_txt if c]) == 2, calls_txt
    full, only = calls_txt[0], calls_txt[1]
    assert '-outfile' in full and full.rstrip().endswith('-method dali_pair -out_lib ' + full.split()[-1]) and '-lib_only' not in full, full
    assert '-lib_only -out_lib' in only and '-outfile' not in only
    assert only.split()[-1] == 'dali_pair' and '-method' in only and only.index('-lib_only') < only.index('-method'), only
    assert ex['lib']['rc_full'] == 0 and ex['lib']['rc_only'] == 0 and ex['lib']['full'].startswith('LIB of ') and ex['lib']['only'].startswith('LIB of ') and ex['lib']['full'] != ex['lib']['only'], ex['lib']
    assert 'stderr_only' in ex and 'dali' not in ex                      # DALI_REAL not set here: no DaliLite logs
    # without OUT_LIB nothing of this appears (the old behaviour: one run, no -out_lib, no `lib`)
    os.remove(tmp + '/calls.txt')
    r = subprocess.run([sys.executable, '-I', ROOT + '/scripts/alignment/generate_tcoffee_external_oracle.py', tmp + '/g2', 'dali_pair'], capture_output=True, text=True,
                       env=dict(os.environ, PATH=mockbin + ':' + os.environ['PATH'], ONLY='3', WORKERS='1', FULL_BACKBONE='1'))
    assert r.returncode == 0, r.stdout + r.stderr
    assert len([c for c in open(tmp + '/calls.txt').read().split('\n') if c]) == 1 and 'out_lib' not in open(tmp + '/calls.txt').read()
    assert 'lib' not in json.loads(open(tmp + '/g2/tcoffee_external_oracle.tsv').read().split('\n')[1].split('\t')[4])
    print('(4b) the generator with OUT_LIB=1 against a mock t_coffee: `-out_lib` on the full run, `-lib_only -out_lib` in a second run with its own HOME; without OUT_LIB the old single run')
# (4d) B09 WP100 / F391, `./run.sh lib2`: CONTROL=1 hides the switches OUT_LIB / ONLY from t_coffee and makes two more runs (ctl, leak) with the command of the first run (no -out_lib) in their own HOME; the health check and the control check of the merge
with tempfile.TemporaryDirectory() as tmp:
    mockbin = tmp + '/bin'
    os.makedirs(mockbin)
    open(mockbin + '/t_coffee', 'w').write('#!/bin/bash\necho "$HOME OUT_LIB=${OUT_LIB:-} $@" >> %s/calls.txt\nwhile [ $# -gt 0 ]; do case "$1" in -out_lib) shift; printf "LIB of %%s\\n" "$HOME" > "$1";; -outfile) shift; printf ">q000\\nAC\\n>q001\\nA-\\n" > "$1";; esac; shift; done\n' % tmp)
    os.chmod(mockbin + '/t_coffee', 0o755)
    r = subprocess.run([sys.executable, '-I', ROOT + '/scripts/alignment/generate_tcoffee_external_oracle.py', tmp + '/g', 'dali_pair'], capture_output=True, text=True,
                       env=dict(os.environ, PATH=mockbin + ':' + os.environ['PATH'], OUT_LIB='1', CONTROL='1', ONLY='3', WORKERS='1', TC_STDERR='1', FULL_BACKBONE='1'))
    assert r.returncode == 0, r.stdout + r.stderr
    ex = json.loads(open(tmp + '/g/tcoffee_external_oracle.tsv').read().split('\n')[1].split('\t')[4])
    calls_txt = [c for c in open(tmp + '/calls.txt').read().split('\n') if c]
    assert len(calls_txt) == 4, calls_txt
    for ctl in calls_txt[2:]:
        assert '-outfile' in ctl and '-out_lib' not in ctl and '-lib_only' not in ctl and ctl.rstrip().endswith('-method dali_pair'), ctl                  # the command of the first run
    assert len({c.split()[0] for c in calls_txt}) == 4, 'every run has its own HOME'
    assert [c.split()[1] for c in calls_txt] == ['OUT_LIB=', 'OUT_LIB=', 'OUT_LIB=', 'OUT_LIB=1'], calls_txt      # the switches are hidden from t_coffee, except in the `leak` run
    for key in ('ctl', 'leak'): assert ex[key]['rc'] == 0 and ex[key]['rows'] == 'AC|A-' and 'stderr_head' in ex[key] and ex[key]['cache'] == {}, ex
    assert 'stderr_head' in ex
    # without CONTROL the library run is unchanged (two runs, no ctl)
    os.remove(tmp + '/calls.txt')
    r = subprocess.run([sys.executable, '-I', ROOT + '/scripts/alignment/generate_tcoffee_external_oracle.py', tmp + '/g3', 'dali_pair'], capture_output=True, text=True,
                       env=dict(os.environ, PATH=mockbin + ':' + os.environ['PATH'], OUT_LIB='1', ONLY='3', WORKERS='1', FULL_BACKBONE='1'))
    assert r.returncode == 0 and len([c for c in open(tmp + '/calls.txt').read().split('\n') if c]) == 2
    # the merge: a control that equals the reference passes, a control that differs is reported; the health lines count the failed DaliLite calls of every kind of run
    def shimlog(rc, block):
        return json.dumps({'args': '-pairwise pdb1.pdb pdb2.pdb', 'rc': rc, 'block': block, 'shim_stdout': ''.join(l + '\n' for l in block)})
    def hrow(rc, ctl_rows, ctl_rc=0):
        e = {'lib': {'full': 'L', 'only': 'L', 'rc_full': 0, 'rc_only': 0}, 'shim': {'shim_1_2.json': shimlog(rc, [] if rc else ['Query AC 2'])}, 'shim_only': {'shim_1_3.json': shimlog(rc, [] if rc else ['Query AC 2'])}, 'shim_ctl': {'shim_1_4.json': shimlog(ctl_rc, ['Query AC 2'])},
             'ctl': {'rows': ctl_rows, 'rc': 0}}
        return '\t'.join(['x', '-method dali_pair', 'AC|AD', 'AC|A-', json.dumps(e)])
    for name, rc, ctl_rows in (('hA', 255, 'AC|A-'), ('hB', 0, 'AC|WRONG')):
        os.makedirs(tmp + '/' + name)
        open(tmp + '/' + name + '/tcoffee_external_oracle.tsv', 'w').write('feature\tflags\tseqs\trows\textra\n' + hrow(rc, ctl_rows) + '\n')
    refgz = tmp + '/ref.tsv.gz'
    with gzip.open(refgz, 'wt') as f: f.write('0\t-method dali_pair\tAC|AD\tAC|A-\t' + json.dumps({'calls': [{'out': 'Query AC 2\n'}]}) + '\n')
    for name, expect in (('hA', ['HEALTH full run: 1 DaliLite calls, 1 with a return code != 0, 0 with a Query / Sbjct block', 'HEALTH FAILED', 'HEALTH ctl run: 1 DaliLite calls, 0 with a return code != 0, 1 with a Query / Sbjct block']),
                         ('hB', ['HEALTH full run: 1 DaliLite calls, 0 with a return code != 0', 'MERGE: 1 sets, 1 equal in both runs'])):
        r = subprocess.run([sys.executable, '-I', HERE + '/merge_deterministic.py', tmp + '/' + name, tmp + '/' + name, tmp + '/m' + name, '--lib', '--idx', '0', '--reference', refgz], capture_output=True, text=True)
        for x in expect: assert x in r.stdout, (x, r.stdout)
    assert 'FAILED' not in subprocess.run([sys.executable, '-I', HERE + '/merge_deterministic.py', tmp + '/hB', tmp + '/hB', tmp + '/mhB2', '--lib', '--idx', '0'], capture_output=True, text=True).stdout
    r = subprocess.run([sys.executable, '-I', HERE + '/merge_deterministic.py', tmp + '/hB', tmp + '/hB', tmp + '/mhB3', '--lib', '--idx', '0', '--reference', refgz], capture_output=True, text=True)
    assert 'CONTROL (the command of the first run, no -out_lib) differs from the reference: AC|WRONG / AC|A-' in r.stdout, r.stdout
    r = subprocess.run([sys.executable, '-I', HERE + '/merge_deterministic.py', '--health', tmp + '/hA'], capture_output=True, text=True)
    assert 'CANARY set rows: AC|A- | control rows: AC|A- | leak rows: -' in r.stdout and 'HEALTH FAILED' in r.stdout, r.stdout
    print('(4d) CONTROL=1: switches hidden from t_coffee, two more runs (ctl, leak) with the command of the first run in their own HOME; the merge reports a control that differs from the reference and the HEALTH of the DaliLite calls (a run in which every call failed is flagged); --health for the canary')
# (5) B09 WP101 / F392, `./run.sh lib3`: the cause of the dead lib / lib2 runs and the pre-flight. t_coffee's embedded perl script `extract_from_pdb` starts with `use Env;` (every environment variable becomes a perl global) and tests the global $MODE:
# MODE=lib / lib2 (what `docker run -e MODE` handed down) made it print a newline instead of the structure = 1-byte pdb1.pdb / pdb2.pdb in every DaliLite / TMalign call.
GEN = ROOT + '/scripts/alignment/generate_tcoffee_external_oracle.py'
with tempfile.TemporaryDirectory() as tmp:
    # (5a) the package never names its own variable MODE, and never hands MODE to the container
    for sh in ('run.sh', 'in_container.sh'):
        text = open(HERE + '/' + sh).read()
        code = '\n'.join(l for l in text.split('\n') if not l.lstrip().startswith('#'))
        assert not re.search(r'-e\s+MODE\b', code), sh
        assert not re.search(r'(?<![A-Z_])MODE=|\$\{?MODE\b', code.replace('unset S7_RUN_MODE MODE', '').replace('echo "MODE=${MODE-<unset>}"', '')), sh
    assert 'unset S7_RUN_MODE MODE' in open(HERE + '/in_container.sh').read() and 'S7_RUN_MODE="$RUN_MODE"' in open(HERE + '/run.sh').read()
    # (5b) the generator hides MODE from t_coffee in every kind of run (even in the `leak` run and in the default run), against a mock t_coffee that records it
    mockbin = tmp + '/bin'
    os.makedirs(mockbin)
    open(mockbin + '/t_coffee', 'w').write('#!/bin/bash\necho "MODE=[${MODE:-}] OUT_LIB=[${OUT_LIB:-}]" >> %s/calls.txt\nwhile [ $# -gt 0 ]; do case "$1" in -outfile) shift; printf ">q000\\nAC\\n>q001\\nA-\\n" > "$1";; esac; shift; done\n' % tmp)
    os.chmod(mockbin + '/t_coffee', 0o755)
    for name, extra_env in (('p1', dict(OUT_LIB='1', CONTROL='1', ONLY='3')), ('p2', dict(ONLY='3'))):
        if os.path.exists(tmp + '/calls.txt'): os.remove(tmp + '/calls.txt')
        r = subprocess.run([sys.executable, '-I', GEN, tmp + '/' + name, 'dali_pair'], capture_output=True, text=True, env=dict(os.environ, PATH=mockbin + ':' + os.environ['PATH'], MODE='lib3', WORKERS='1', FULL_BACKBONE='1', **extra_env))
        assert r.returncode == 0, r.stdout + r.stderr
        seen = [c for c in open(tmp + '/calls.txt').read().split('\n') if c]
        assert seen and all(c.startswith('MODE=[]') for c in seen), seen                 # includes the `leak` run (OUT_LIB=[1] there)
    assert any('OUT_LIB=[1]' in c for c in open(tmp + '/calls.txt').read().split('\n')) is False                  # (p2 has no OUT_LIB at all)
    # (5c) with the REAL t_coffee (only where it is installed; the Docker image has it): the cause, shown directly, and the generator's structures reaching a DaliLite stand-in with their full size although MODE=lib2 is in the environment
    if subprocess.run('command -v t_coffee', shell=True, capture_output=True).returncode == 0:
        pdb = tmp + '/p.pdb'
        open(pdb, 'w').write('HEADER    SYNTHETIC                               01-JAN-00   0SYN\n' + ''.join('ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00           C\n' % (i + 1, i + 1, 3.8 * i, 0.0, 0.0) for i in range(30)))
        def extract(**env): return len(subprocess.run(['t_coffee', '-other_pg', 'extract_from_pdb', '-infile', pdb, '-atom', 'ALL', '-chain', 'FIRST', '-nodiagnostic'], capture_output=True, env=dict({k: v for k, v in os.environ.items() if k != 'MODE'}, HOME=tmp, **env)).stdout)
        assert extract() > 100 and extract(MODE='lib2') == 1 and extract(MODE='lib') == 1 and extract(MODE='s7') == 1, 'the cause of the dead runs: a MODE variable in the environment'
        dbin = tmp + '/dbin'                                                                       # only the DaliLite stand-in (the real t_coffee must stay first-found)
        os.makedirs(dbin)
        open(dbin + '/DaliLite', 'w').write('#!/bin/bash\necho "$(stat -c %%s pdb1.pdb pdb2.pdb | tr "\\n" " ")" >> %s/sizes.txt\nexit 255\n' % tmp)
        os.chmod(dbin + '/DaliLite', 0o755)
        r = subprocess.run([sys.executable, '-I', GEN, tmp + '/real', 'dali_pair'], capture_output=True, text=True, timeout=600,
                           env=dict(os.environ, PATH=dbin + ':' + os.environ['PATH'], MODE='lib2', ONLY='45', WORKERS='1', FULL_BACKBONE='1', OUT_LIB='1', CONTROL='1'))
        sizes = [int(x) for x in open(tmp + '/sizes.txt').read().split()]
        assert r.returncode == 0 and len(sizes) == 8 and min(sizes) > 1000, (r.stdout + r.stderr, sizes)      # full, only, ctl, leak: two extracts each
        print('(5c) with the real t_coffee: MODE=lib / lib2 / s7 in the environment gives a 1-byte extract (the cause of the dead runs); the generator hides MODE and DaliLite gets %d-%d byte structures in all four runs' % (min(sizes), max(sizes)))
    else:
        print('(5c) skipped: t_coffee is not installed here (the Docker image has it)')
    # (5d) the pre-flight and the health exit status on synthetic runs (the real files of the first run and of the dead lib2 run were checked by hand in WP101)
    def wrap_log(sz):
        return 'ARGS: -pairwise pdb1.pdb pdb2.pdb\nRC: 0\n=== LS\ntotal 36\n-rw-r--r-- 1 root root %5d Dec  4 15:15 pdb1.pdb\n-rw-r--r-- 1 root root %5d Dec  4 15:15 pdb2.pdb\n-rw-r--r-- 1 root root     0 Dec  4 15:15 tmp1\n' % (sz, sz)
    def shimlog2(rc, block): return json.dumps({'args': '-pairwise pdb1.pdb pdb2.pdb', 'rc': rc, 'block': block, 'shim_stdout': ''.join(l + '\n' for l in block)})
    def prerow(rows, rc, size, ncalls=1, block=('Query AC 2', 'Sbjct A- 2')):
        e = {'dali': {'call_1_%d.txt.saved' % k: wrap_log(size) for k in range(ncalls)}, 'shim': {'shim_1_%d.json' % (k + 2): shimlog2(rc, [] if rc else list(block)) for k in range(ncalls)}}
        return '\t'.join(['dali_pair', '-method dali_pair', 'AC|AD', rows, json.dumps(e)])
    refgz = tmp + '/pre_ref.tsv.gz'
    with gzip.open(refgz, 'wt') as f: f.write('45\t-method dali_pair\tAC|AD\tAC|A-\t' + json.dumps({'calls': [{'out': 'Query AC 2\nSbjct A- 2\n'}]}) + '\n')
    for name, row, expect_rc, words in (('okA', prerow('AC|A-', 0, 3793), 0, ['PREFLIGHT OK', 'equals the first run']), ('rc', prerow('FAIL:1', 255, 3793), 1, ['1 of 1 DaliLite calls failed']),
                                        ('tiny', prerow('AC|A-', 0, 1), 1, ['fewer than 100 bytes']), ('none', prerow('AC|A-', 0, 3793, ncalls=0), 1, ['no DaliLite call']),
                                        ('other', prerow('AC|AA', 0, 3793), 1, ['final alignment differs'])):
        os.makedirs(tmp + '/' + name)
        open(tmp + '/' + name + '/tcoffee_external_oracle.tsv', 'w').write('feature\tflags\tseqs\trows\textra\n' + row + '\n')
        r = subprocess.run([sys.executable, '-I', HERE + '/merge_deterministic.py', '--preflight', tmp + '/' + name, '--idx', '45', '--reference', refgz], capture_output=True, text=True)
        assert r.returncode == expect_rc and all(w in r.stdout for w in words), (name, r.returncode, r.stdout)
    print('(5) B09 WP101 (lib3): no variable MODE in the package, the generator hides MODE from t_coffee in every run, the real t_coffee shows the 1-byte extract of MODE=lib / lib2, the pre-flight passes the first run\'s set and fails on a failing call, a 1-byte extract, no call, another alignment')
for sh in ('run.sh', 'in_container.sh'):
    assert subprocess.run(['bash', '-n', HERE + '/' + sh]).returncode == 0, sh
print('(4c) bash -n run.sh in_container.sh')
print('SELFTEST OK')
