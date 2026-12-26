#!/usr/bin/env python3
"""B09 WP61 (F280): the common part of the oracles of the EMBOSS 6.6.0 sequence programs (getorf, transeq, revseq, sixpack, ...): the installed program is run as
    <program> -auto <args> ...      in a work directory that holds the input files
and the standard output, the error stream, the exit status and every file it wrote are kept (JSONL.GZ rows: id, prog, args, files, rc, out, err, outfiles, hang). The C# test
EmbossPrograms_Oracle_Tests runs EmbossProgramRunner.Run(prog, args, files) on every row and compares the four results byte for byte.
A program-specific script defines gen(rnd, i) -> (args, files) and calls main(program, gen, default_n)."""
import gzip, json, os, random, re, resource, subprocess, sys, tempfile, shutil

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import generate_seqret_oracle as S  # noqa: E402

IUPAC_N = 'RYSWKMBDHVN'


def dna(rnd, n, orfs=True, iupac=0.0, case='upper', rna=False, x=False):
    """a random DNA sequence of n bases with planted ORFs (ATG ... stop) and, optionally, ambiguity codes, lower case, U"""
    s = []
    while len(s) < n:
        if orfs and rnd.random() < 0.25:
            body = ''.join(rnd.choice(['GCT', 'GAA', 'AAA', 'CTG', 'GGT', 'AGC', 'CAG', 'TTC', 'CCA', 'GTT', 'ATG', 'TAC']) for _ in range(rnd.randint(2, 40)))
            s.extend('ATG' + body + rnd.choice(['TAA', 'TAG', 'TGA']))
        else:
            s.extend(rnd.choice('ACGT') for _ in range(rnd.randint(1, 30)))
    s = s[:n]
    if iupac:
        s = [rnd.choice(IUPAC_N) if rnd.random() < iupac else c for c in s]
    if x and s and rnd.random() < 0.5:
        s[rnd.randrange(len(s))] = rnd.choice('Xx')
    t = ''.join(s)
    if case == 'lower':
        t = t.lower()
    elif case == 'mixed':
        t = ''.join(c.lower() if rnd.random() < 0.3 else c for c in t)
    if rna:
        t = t.replace('T', 'U').replace('t', 'u')
    return t


def protein(rnd, n, extra=0.05):
    return ''.join(rnd.choice('ACDEFGHIKLMNPQRSTVWY') if rnd.random() > extra else rnd.choice('BZX*') for _ in range(n))


def fasta(rnd, seqs, width=None):
    """seqs: list of (name, desc, residues)"""
    out = ''
    for name, desc, s in seqs:
        w = width or rnd.choice([60, 60, 60, 70, 80, 50, 1000, 10])
        out += '>' + name + (' ' + desc if desc else '') + '\n' + ''.join(s[j:j + w] + '\n' for j in range(0, len(s), w))
    return out


def rand_seqs(rnd, kind='n', nseq=None, lens=(0, 300), **kw):
    """a list of (name, desc, residues)"""
    res = []
    for i in range(nseq or rnd.choice([1, 1, 1, 2, 2, 3, 4])):
        n = rnd.choice([rnd.randint(lens[0], lens[1]), rnd.randint(lens[0], max(lens[0], 60)), rnd.randint(1, 12)])
        s = dna(rnd, n, **kw) if kind == 'n' else protein(rnd, n)
        res.append((S.rand_name(rnd) + ('' if i == 0 else str(i)), S.rand_desc(rnd), s))
    return res


def convert(text, fmt, d):
    """the text in another sequence format, by the installed seqret"""
    if fmt == 'fasta':
        return text
    p = os.path.join(d, 'conv.fa')
    open(p, 'w', newline='\n', encoding='latin-1').write(text)
    r = subprocess.run(['seqret', '-auto', '-sequence', 'conv.fa', '-osformat', fmt, '-outseq', 'stdout'], cwd=d, capture_output=True, timeout=10)
    return r.stdout.decode('latin-1') if r.returncode == 0 and r.stdout else text


def clock_shim(d):
    """compiles scripts/alignment/faketime.c (time() = $FAKE_EPOCH, gettimeofday() = $FAKE_EPOCH / $FAKE_USEC) into d and returns its path"""
    shim = os.path.join(d, 'faketime.so')
    subprocess.run(['gcc', '-shared', '-fPIC', '-o', shim, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'faketime.c'), '-ldl'], check=True)
    return shim


NO_PROSITE = ['unshare', '-m', 'sh', '-c', 'mount -t tmpfs none /usr/share/EMBOSS/data/PROSITE && exec "$@"', 'sh']


def launcher(prog, edata):
    """the command that starts the program: a run with an EMBOSS data directory of its own (edata) sees no PROSITE data of the installation (a private mount over its directory), so that the data are the files of the row"""
    return NO_PROSITE + [prog] if edata else [prog]


SAFE_DEVICES = ('/dev/null', '/dev/stdout', '/dev/stderr')


def _tilde_home(v):
    """`~` and `~user` (a user of this machine) are expanded by the library (ajFilenameExpand: getpwnam) to a home directory outside the work directory; `~text` that is no user stays a name"""
    if not v.startswith('~'):
        return False
    import pwd
    user = v[1:].split('/', 1)[0]
    if user == '':
        return True
    try:
        pwd.getpwnam(user)
        return True
    except KeyError:
        return False


def refuse_unsafe(args):
    """B09 WP112l: a generator must never let a program write outside its work directory (the first generator of WP112k left files in `/` and next to the work directory): an argument (or the value after `=`) that is an absolute
    path (but /dev/null, /dev/stdout, /dev/stderr and a `/qualifier` token) or has a `..` component is REFUSED with SystemExit before the program runs"""
    for t in args:
        v = t.split('=', 1)[1] if '=' in t and t.lstrip('-/').split('=', 1)[0].replace('_', '').isalnum() else t
        v = v.split('::', 1)[-1] if '::' in v else v
        if re.fullmatch(r'/[A-Za-z_][A-Za-z0-9_]*(=.*)?', t) or v in SAFE_DEVICES:
            continue
        if v.startswith('/') or _tilde_home(v) or '..' in v.replace('\\', '/').split('/'):
            raise SystemExit('refused: the argument %r names a path outside the work directory (absolute or with ..)' % t)


def _outside(work):
    """what is in the root directory and next to the work directory: a program that writes outside its directory changes it"""
    return sorted(os.listdir('/')), sorted(os.listdir(os.path.dirname(work)))


def run(prog, args, files, work, timeout=8, env=None, timetoday=None, edata=False, maskwork=False, auto=True, stdin_text=None, press=None):
    """runs the program; returns (rc, stdout, stderr, outfiles, hang). timetoday: the value of the EMBOSS variable of that name (HOME = the work directory with a .embossrc that holds `SET timetoday "VALUE"`): the date of the run and seed 0.
    maskwork: the work directory is replaced by <WORK> in the output (a configuration file the program names in a message: HOME = the work directory and, with EMBOSSRC, one of its subdirectories)
    auto: the program is started as `prog -auto <args>` (False: the arguments are the whole command line: B09 WP112u, -help / -noauto / prompts); stdin_text: the standard input of the run (None: empty)
    press: the name of an X display (B09 WP112c): the helper xpress.py presses Return in the windows of that display while the program runs (the x11 device waits for a key after every page; the run must have DISPLAY=press in env)
    edata: the run has the data directory WORK/edata/ (EMBOSS_DATA; its subdirectory PROSITE exists) and no PROSITE data of the installation; the work directory is cut from the paths of the output"""
    refuse_unsafe(args)
    outside = _outside(work)
    for nme in os.listdir(work):
        path = os.path.join(work, nme)
        shutil.rmtree(path) if os.path.isdir(path) else os.remove(path)
    if edata:
        os.makedirs(os.path.join(work, 'edata', 'PROSITE'))
        env = dict(env or os.environ, EMBOSS_DATA=os.path.join(work, 'edata') + '/')
    if timetoday is not None:
        rc_text = 'SET timetoday "%s"\n' % timetoday
        open(os.path.join(work, '.embossrc'), 'w').write(rc_text)
        env = dict(env or os.environ, HOME=work)
        files = dict(files)
        files['.embossrc'] = rc_text
    for k, v in files.items():
        if '/' in k:
            os.makedirs(os.path.join(work, os.path.dirname(k)), exist_ok=True)
        open(os.path.join(work, k), 'w', newline='\n', encoding='latin-1').write(v)

    def limit():
        resource.setrlimit(resource.RLIMIT_FSIZE, (8 << 20, 8 << 20))
    hang = False
    proc = subprocess.Popen(launcher(prog, edata) + (['-auto'] if auto else []) + args, cwd=work, stdout=subprocess.PIPE, stderr=subprocess.PIPE, stdin=subprocess.DEVNULL if stdin_text is None else subprocess.PIPE, preexec_fn=limit, env=env)
    presser = None
    if press:
        presser = subprocess.Popen([sys.executable, '-I', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'xpress.py'), press, str(proc.pid), str(timeout)], env={k: v for k, v in os.environ.items() if k != 'LD_PRELOAD'}, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try:
        outb, errb = proc.communicate(input=None if stdin_text is None else stdin_text.encode('latin-1'), timeout=timeout)
        rc = proc.returncode
        if rc in (-25, -11, -6):
            hang = rc == -25
    except subprocess.TimeoutExpired:
        proc.kill()
        outb, errb = proc.communicate()
        rc, hang = -9, True
        outb = errb = b''
    if presser is not None:
        if presser.poll() is None:
            presser.terminate()
        presser.wait()
    if _outside(work) != outside:
        raise SystemExit('refused: the program wrote outside its work directory: ' + ' '.join(args))
    outfiles = {}
    for root, _, names in os.walk(work):
        for nme in names:
            rel = os.path.relpath(os.path.join(root, nme), work)
            if rel not in files or open(os.path.join(root, nme), 'rb').read().decode('latin-1') != files[rel]:
                outfiles[os.fsencode(rel).decode('latin-1')] = open(os.path.join(root, nme), 'rb').read().decode('latin-1')     # the name as its bytes, as every text of a row
    out, err = outb.decode('latin-1'), errb.decode('latin-1')
    if edata:
        cut = lambda t: t.replace(work + '/', '')
        out, err, outfiles = cut(out), cut(err), {k: cut(v) for k, v in outfiles.items()}
    if maskwork:
        cut = lambda t: t.replace(work, '<WORK>')
        out, err, outfiles = cut(out), cut(err), {k: cut(v) for k, v in outfiles.items()}
    return rc, out, err, outfiles, hang


def _in_padding(record):
    """a valgrind record of a one byte write into the padding behind a heap block"""
    place = re.search(rb'is (\d+) bytes after a block of size (\d+) alloc', record)
    if not place or not re.search(rb'Invalid write of size 1\b', record):
        return False
    behind, size = int(place.group(1)), int(place.group(2))
    return size + behind < max(24, (size + 8 + 15) // 16 * 16 - 8)


def valgrind_bad(prog, args, files, work, env=None, tolerate_underflow=False, auto=True, stdin_text=None, tolerate_slack=False):
    """True when the run reads or writes invalid memory (valgrind -q reports an error): such a run has no defined result and is refused by the port"""
    valgrind = shutil.which('valgrind')
    if not valgrind:
        return False
    refuse_unsafe(args)
    for nme in os.listdir(work):
        path = os.path.join(work, nme)
        shutil.rmtree(path) if os.path.isdir(path) else os.remove(path)
    for k, v in files.items():
        if '/' in k:
            os.makedirs(os.path.join(work, os.path.dirname(k)), exist_ok=True)
        open(os.path.join(work, k), 'w', newline='\n', encoding='latin-1').write(v)
    try:
        vg = subprocess.run([valgrind, '-q', '--error-exitcode=99', prog] + (['-auto'] if auto else []) + args, cwd=work, capture_output=True, timeout=120, env=env, stdin=subprocess.DEVNULL if stdin_text is None else None, input=None if stdin_text is None else stdin_text.encode('latin-1'))
    except subprocess.TimeoutExpired:
        raise TimeoutError('valgrind did not finish: the row is dropped (a slow machine must not make a refusal)')
    if tolerate_slack:
        # B09 WP113f: a write of one byte behind a heap block that stays in the padding of its glibc chunk (usable size max(24, (n + 8 + 15) // 16 * 16 - 8)) changes nothing the program ever reads: the NUL that
        # ajfeatdb.c puts at the length of the prefix of a query into the buffer of a name that is shorter
        records = [r for r in re.split(rb'\n==\d+== \n', vg.stderr) if r.strip() and not _in_padding(r)]
        return any(re.search(rb'(Invalid|Conditional|Use of|Syscall|Mismatched|Source and destination|Process terminating)', r) for r in records)
    if tolerate_underflow:
        # a read of one byte before a heap block is the high byte of the size field of the chunk header (always 0): the loop `for(...; p[pos]; ...)` of the programs stops there as at a NUL (benign, deterministic)
        records = re.split(rb'\n==\d+== \n', vg.stderr)
        records = [r for r in records if not (re.search(rb'Invalid read of size 1\b', r) and re.search(rb'is 1 bytes before a block of size', r))]
        return vg.returncode == 99 and any(re.search(rb'(Invalid|Conditional|Use of|Syscall|Mismatched|Source and destination|Process terminating)', r) for r in records) or any(re.search(rb'^==\d+== (Invalid|Conditional|Use of|Syscall|Mismatched|Source and destination|Process terminating)', r, re.M) for r in records)
    return vg.returncode == 99 or re.search(rb'^==\d+== (Invalid|Conditional|Use of|Syscall|Mismatched|Source and destination|Process terminating)', vg.stderr, re.M) is not None


_run_once = run


def run_unbounded(prog, args, files, work, **kw):
    """a run that does not end in 8 s is run again with 20 s (the programs of the sets end in milliseconds): one that still runs (100% of a CPU, no output) is a loop without an end in the
    reference; it is stored as a row that hangs (status -25, no output) and the port refuses it with InvalidOperationException (B09 WP112f; installed by enable_unbounded)"""
    r = _run_once(prog, args, files, work, **kw)
    if r[4] and r[0] == -9:
        r2 = _run_once(prog, args, files, work, **dict(kw, timeout=20))
        if r2[4] and r2[0] == -9:
            return -25, '', '', {}, True
        return r2
    return r


def enable_unbounded():
    """the rows of the set that run for more than 8 s are run again with 20 s and stored as hanging rows instead of being dropped"""
    global run
    run = run_unbounded


def undefined_shuffle_count(prog, rc, args, err):
    """shuffleseq -shuffle <= 0: the loop of main() never runs, `seq_str` is never assigned and `ajStrDel(&seq_str)` after it reads the uninitialised pointer (emboss/shuffleseq.c): the result is whatever the stack held. valgrind sees it
    on some inputs only (a stale pointer that happens to be NULL or valid is not an error), so the rule is the source's: a run that ends without an error after such a count is undefined and refused by the port."""
    if prog != 'shuffleseq' or rc != 0 or 'No sequences written' not in err:
        return False
    vals = [args[i + 1] for i, a in enumerate(args[:-1]) if a == '-shuffle']
    return bool(vals) and vals[-1].lstrip('-').isdigit() and int(vals[-1]) <= 0


def undefined_clustalw_matrix(prog, rc, hang, err):
    """emma: clustalw is a child process that valgrind does not follow. A matrix file (-mamatrixfile / -pairwisedatafile) with a row that has fewer values than the header has letters is read beyond the vector: the child dies without a word,
    emma then reports the alignment file it cannot open. The matrix warnings are printed, no ERROR line of clustalw is (a refusal of the matrix prints one)."""
    return prog == 'emma' and rc >= 0 and not hang and 'Problem writing out EMBOSS alignment file' in err and 'WARNING: residue' in err and 'ERROR' not in err


def main(prog, gen, default_n=300, default_seed=20261701, binary=None):
    """gen(rnd, i, dir) -> (args, files) or (args, files, extra): extra = {'usec': N} (the microseconds gettimeofday returns when the random number generator is seeded) or {'timetoday': 'yyyy-mm-dd hh:mm:ss'} (the value of the variable).
    binary: the name of the installed executable when it differs from the program (Debian installs `cons` as `em_cons`).
    Every row also holds 'epoch': the date of the run (time() of the run; the writers of genbank / embl / ... print it), drawn from a generator of its own so that the rows do not depend on it."""
    out = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else default_n
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else default_seed
    rnd = random.Random(seed)
    rows = []
    with tempfile.TemporaryDirectory() as d:
        work = os.path.join(d, 'w')
        os.mkdir(work)
        gdir = os.path.join(d, 'g')
        os.mkdir(gdir)
        shim = clock_shim(d)
        while len(rows) < n:
            got = gen(rnd, len(rows), gdir)
            args, files = got[0], got[1]
            extra = dict(got[2]) if len(got) > 2 else {}
            rprog = extra.pop('prog', prog)                            # a set of several programs: the generator names the program of the row
            rbin = binary if (binary and rprog == prog) else {'cons': 'em_cons'}.get(rprog, rprog)
            epoch = random.Random(seed * 1000003 + len(rows)).randint(978307200, 2051222400)
            env = dict(os.environ, LD_PRELOAD=shim, FAKE_EPOCH=str(epoch), TZ='UTC')
            if 'usec' in extra:
                env['FAKE_USEC'] = str(extra['usec'])
            if 'pid' in extra:
                env['FAKE_PID'] = str(extra['pid'])                    # getpid() of the run (emma names its temporary files by the process id)
            if extra.get('without'):                                   # the program that `without` names is not in the PATH (a directory that holds only the program under test)
                nobin = os.path.join(d, 'nobin')
                os.makedirs(nobin, exist_ok=True)
                if not os.path.exists(os.path.join(nobin, rbin)):
                    os.symlink(shutil.which(rbin), os.path.join(nobin, rbin))
                env['PATH'] = nobin
            if 'emboss_clustalw' in extra:                             # EMBOSS_CLUSTALW: the command emma runs instead of `clustalw` (a name found in the PATH, a path, or something that does not exist)
                env['EMBOSS_CLUSTALW'] = extra['emboss_clustalw']
            if extra.get('clustalw_link'):                             # a second name of the program, in a PATH directory of its own
                alias = os.path.join(d, 'alias')
                os.makedirs(alias, exist_ok=True)
                if not os.path.exists(os.path.join(alias, extra['clustalw_link'])):
                    os.symlink(shutil.which('clustalw'), os.path.join(alias, extra['clustalw_link']))
                env['PATH'] = alias + os.pathsep + env['PATH']
            if extra.get('acdroot'):                                       # B09 WP112u: the ACD files of the run are the files acd/<program>.acd of the row (EMBOSS_ACDROOT = the relative directory acd/)
                env['EMBOSS_ACDROOT'] = 'acd/'
            env.update(extra.get('env', {}))                               # B09 WP112z: environment variables of the row (the function @(value:name) of an ACD file)
            ukw = {'auto': extra.get('auto', True), 'stdin_text': extra.get('stdin')}
            rkw = dict(ukw)
            if 'display' in extra:                                         # B09 WP112c: a run with an X display (the helper presses Return in its windows) or one without (DISPLAY removed)
                if extra['display']:
                    env['DISPLAY'] = os.environ['XPRESS_DISPLAY']
                    rkw['press'] = env['DISPLAY']
                else:
                    env.pop('DISPLAY', None)
            R = lambda *a, **k: run(*a, **k, **rkw)
            VB = lambda *a, **k: valgrind_bad(*a, **k, **ukw)
            maskwork = bool(extra.get('rc_home'))                      # the configuration files of the run: $HOME/.embossrc (HOME = the work directory), $EMBOSSRC/.embossrc (a subdirectory of it), EMBOSS_RCHOME
            if maskwork:
                env['HOME'] = work
                if extra.get('rc_dir'):
                    env['EMBOSSRC'] = os.path.join(work, extra['rc_dir'])
                if 'rchome_env' in extra:
                    env['EMBOSS_RCHOME'] = extra['rchome_env']
            rc, o, e, outfiles, hang = R(rbin, args, files, work, env=env, timetoday=extra.get('timetoday'), edata=extra.get('edata', False), maskwork=maskwork)
            rc2, o2, e2, outfiles2, hang2 = R(rbin, args, files, work, env=env, timetoday=extra.get('timetoday'), edata=extra.get('edata', False), maskwork=maskwork)
            if hang and rc == -9:
                print('row', len(rows), 'timed out: dropped', args, file=sys.stderr)       # slow rather than defined (e.g. the 28 s of an NCBI header with two barred tokens): no row
                continue
            nondet = (rc, o, e, outfiles) != (rc2, o2, e2, outfiles2)
            if nondet and not (extra.get('vg') and rc >= 0 and rc2 >= 0 and not hang and not hang2):
                print('row', len(rows), 'not deterministic: dropped', args, file=sys.stderr)
                continue
            try:
                vgbad = extra.get('vg') and rc >= 0 and not hang and VB(rbin, args, dict(files, **({'.embossrc': 'SET timetoday "%s"\n' % extra['timetoday']} if extra.get('timetoday') is not None else {})), work, dict(env, **({'HOME': work} if extra.get('timetoday') is not None else {})), tolerate_underflow=extra['vg'] == 'underflow', tolerate_slack=extra['vg'] == 'slack')
            except TimeoutError as ex:
                print('row', len(rows), ex, args, file=sys.stderr)
                continue
            if nondet and not vgbad:
                print('row', len(rows), 'not deterministic (valgrind clean): dropped', args, file=sys.stderr)
                continue                                                            # a run that differs from its twin and reads valid memory only is not an oracle value
            if rc == -11 and not hang and extra.get('vg') and os.environ.get('VG_CONFIRM_SIGNAL', '1') == '1':
                try:
                    confirmed = VB(rbin, args, dict(files, **({'.embossrc': 'SET timetoday "%s"\n' % extra['timetoday']} if extra.get('timetoday') is not None else {})), work, dict(env, **({'HOME': work} if extra.get('timetoday') is not None else {})), tolerate_underflow=extra['vg'] == 'underflow', tolerate_slack=extra['vg'] == 'slack')
                except TimeoutError as ex:
                    print('row', len(rows), ex, args, file=sys.stderr)
                    continue
                if not confirmed:
                    print('row', len(rows), 'killed by a signal that valgrind does not report: dropped', args, file=sys.stderr)
                    continue
            if not vgbad and extra.get('beyond') and rc >= 0 and not hang:
                # a run in which a string function copies bytes behind the terminating NUL of its text (the heap behind the string: zeros, stale bytes of an earlier line or an invalid read): the shim of faketime.c
                # (ajStrAssignSubC) notes it; such a result is undefined behaviour of the reference and is refused by the port
                logfile = os.path.join(d, 'beyond.log')
                if os.path.exists(logfile):
                    os.remove(logfile)
                R(rbin, args, files, work, env=dict(env, STRBEYOND_LOG=logfile), timetoday=extra.get('timetoday'), edata=extra.get('edata', False), maskwork=maskwork)
                if os.path.exists(logfile):
                    vgbad = True
            if vgbad:
                rc, hang, o, e, outfiles = -11, False, '', '', {}                  # invalid memory access in the reference (the result may depend on the heap): refused by the port
            if rc == -8 and extra.get('sigfpe'):
                rc, hang, o, e, outfiles = -11, False, '', '', {}                  # an integer division by zero in an ACD expression (acdExpDiv: ia/ib): the program is killed by SIGFPE, no defined result
            if undefined_shuffle_count(rprog, rc, args, e):
                rc, hang, o, e, outfiles = -11, False, '', '', {}
            if undefined_clustalw_matrix(rprog, rc, hang, e):
                rc, hang, o, e, outfiles = -11, False, '', '', {}              # the child clustalw died while it read a matrix file (a row with fewer values than the header has letters: it reads beyond the vector): no defined result
            if rc >= 0 and not hang and 'Memory allocation failed' in e:
                rc, hang, o, e, outfiles = -11, False, '', '', {}              # the allocation of a gigantic array (an unsigned index below 0): the result depends on the memory of the machine: refused by the port
            if rc == -25:
                o, e, outfiles = '', '', {}                                         # killed by the file size limit (an endless or gigantic output): the partial output is not an oracle value, the port refuses the run
            after = extra.pop('after', None)                                       # B09 WP113f: after(extra, rc, out, err) adds what the runs did to the servers of the generator (the statements they sent)
            if after:
                after(extra, rc, o, e)
            row = {'id': len(rows), 'prog': rprog, 'args': args, 'files': {k: v for k, v in files.items()}, 'rc': rc, 'out': o, 'err': e, 'outfiles': outfiles, 'hang': hang, 'epoch': epoch}
            row.update({k: v for k, v in extra.items()})
            rows.append(row)
    with gzip.open(out, 'wt', encoding='utf-8', newline='\n', compresslevel=9) as fh:
        for r in rows:
            fh.write(json.dumps(r, ensure_ascii=True) + '\n')
    from collections import Counter
    print(len(rows), 'rows;', 'rc', sorted(Counter(r['rc'] for r in rows).items()), 'nonempty out', sum(1 for r in rows if r['out'] or r['outfiles']), 'err', sum(1 for r in rows if r['err']))
