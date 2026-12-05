#!/usr/bin/env python3
"""Single-site mutants of the production code of work package S2.5, re-run by S2.5b (the list is make_s25_mutants.py plus make_s25b_mutants.py; ids selected with an ids file): each built and run in the Release configuration with a WATCHDOG (a mutant may hang the test host:
   the whole process group is killed on expiry, a hang or a host crash counts as killed). Stage 1 runs the test classes that own the mutated file (the filter of the mutant); a survivor of stage 1 runs stage 2, every default-set test class of the navigation
   side (the list below; the sum of its test durations is a few minutes, it ends well inside MUTANT_STAGE2_LIMIT = 1500 s: S2.5 ran it with a limit of 600 s on a loaded machine, counted the watchdog as a kill and so left 49 stage-1 survivors
   unjudged); a survivor of stage 2 runs stage 3, the Large tests over the generated sections and the sparse shells; a survivor of all three is reported as `survived` and is a gap to close or an equivalent mutant to argue. A watchdog in stage 2
   or 3 is reported as `inconclusive (watchdog, stage N)`, never as a kill. Analyzers are off for the mutant builds. The source file is restored after every mutant (and at the end, also on an exception). Run it in a separate git worktree, never in the working checkout.
   usage: run_s25b_mutants.py <worktree> <listed.json> <result.tsv> [<start>:<end> slice] ; environment: MUTANT_BUILD_FLAGS (extra flags of the build, S2.5c), MUTANT_IDS (a file with one id per line: only these ids run), MUTANT_BUILD_LIMIT (s, default 400), MUTANT_TEST_LIMIT (stage 1, s, default 300),
   MUTANT_STAGE2_LIMIT (s, default 1500), MUTANT_LARGE_LIMIT (s, default 900), MUTANT_FAILFAST (S2.12: 1 stops a test run at the first failing test, its name is the verdict: a mutant that the first stage kills does not wait for the long tests of the class; default off); paths are repo-relative in the list"""
import json, os, re, signal, subprocess, sys, threading


def printable(s):
    """A failure text may hold control characters: a TSV that carries them is a binary file for git, so they are written as \\xNN escapes."""
    return re.sub(r'[\x00-\x08\x0b-\x1f\x7f]', lambda m: '\\x%02x' % ord(m.group()), s)


ROOT = sys.argv[1]
BUILD_LIMIT = int(os.environ.get('MUTANT_BUILD_LIMIT', '400'))
TEST_LIMIT = int(os.environ.get('MUTANT_TEST_LIMIT', '300'))
T = 'FullyQualifiedName~SuffixTree.Esa.Tests.'
STAGE2 = ('(' + T + 'Navigation.|' + T + 'Views.|' + T + 'Search.|' + T + 'Contract.|' + T + 'External.Rmq|' + T + 'External.SesaReader|' + T + 'External.SesaLayout|' + T + 'External.SesaBuilderTests|' + T + 'Large.Navigation|' + T + 'Large.ClosedFormSelfTests|'
          + T + 'Tree.|' + T + 'Analysis.|' + T + 'Facade.FileBacked)&FullyQualifiedName!~Large.NavigationGeneratedLargeTests&FullyQualifiedName!~Large.NavigationSparseLargeTests')
STAGE3 = '(' + T + 'Large.NavigationGeneratedLargeTests|' + T + 'Large.NavigationSparseLargeTests)'
LARGE_LIMIT = int(os.environ.get('MUTANT_LARGE_LIMIT', '900'))
STAGE2_LIMIT = int(os.environ.get('MUTANT_STAGE2_LIMIT', '1500'))
env = dict(os.environ, PATH=os.environ['PATH'] + ':/root/.dotnet', DOTNET_ROOT='/root/.dotnet', DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1')
mutants_file, out = sys.argv[2], sys.argv[3]
sl = sys.argv[4] if len(sys.argv) > 4 else ''
PROJ = ROOT + '/tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj'
mutants = json.load(open(mutants_file))
if os.environ.get('MUTANT_IDS'):
    wanted = [l.strip() for l in open(os.environ['MUTANT_IDS']) if l.strip() and not l.startswith('#')]
    byid = {m['id']: m for m in mutants}
    missing = [w for w in wanted if w not in byid]
    if missing:
        sys.exit('ids not in the list: ' + ' '.join(missing))
    mutants = [byid[w] for w in wanted]
if sl:
    a, b = sl.split(':')
    mutants = mutants[int(a or 0):int(b) if b else None]
FLAGS = ['-p:RunAnalyzers=false', '-p:EnforceCodeStyleInBuild=false', '-p:TreatWarningsAsErrors=false'] + os.environ.get('MUTANT_BUILD_FLAGS', '').split()  # S2.5c: MUTANT_BUILD_FLAGS='-p:EsaBounds=true' (with ESA_EXPECT_BOUNDS=true in the environment) runs the audit on the checked build
originals = {}


FAILFAST = os.environ.get('MUTANT_FAILFAST') == '1'
FAILED_LINE = re.compile(r'^\s+Failed \S')


def sh(args, limit, failfast=False):
    p = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env, start_new_session=True)
    if failfast:
        lines = []
        stopped = threading.Event()

        def pump():
            for line in p.stdout:
                lines.append(line)
                if FAILED_LINE.match(line) and not stopped.is_set():
                    stopped.set()
                    try:
                        os.killpg(p.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass

        reader = threading.Thread(target=pump, daemon=True)
        reader.start()
        try:
            p.wait(timeout=limit)
            hung = False
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL)
            p.wait()
            hung = True
        reader.join(30)
        return ''.join(lines), hung and not stopped.is_set()
    try:
        txt, _ = p.communicate(timeout=limit)
        return txt, False
    except subprocess.TimeoutExpired:
        os.killpg(p.pid, signal.SIGKILL)
        txt, _ = p.communicate()
        return txt, True


def build():
    txt, hung = sh(['dotnet', 'build', PROJ, '-c', 'Release', '--nologo', '-v', 'q'] + FLAGS, BUILD_LIMIT)
    if hung:
        return 'BUILD-TIMEOUT'
    if re.search(r'error (CS|IDE|CA|S)\d+', txt) or 'Build FAILED' in txt:
        mm = re.search(r'error ((CS|IDE|CA|S)\d+)', txt)
        return 'BUILD-ERROR ' + (mm.group(1) if mm else '')
    return ''


def verdict(txt, hung, what):
    if hung:
        # a watchdog in stage 1 is a kill (the mutant made the owning classes hang: no test of the unmutated code does); in a later stage it only says that the limit was too short
        return 'killed(hang, %s)' % what if what.startswith('stage 1') else 'inconclusive (watchdog, %s)' % what
    if 'Test host process crashed' in txt or 'test run was aborted' in txt:
        mm = re.search(r'(System\.\w+Exception|Fatal error[^\n]*)', txt)
        return 'killed(host crash: %s, %s)' % (mm.group(1) if mm else '?', what)
    failed = re.findall(r'^\s+Failed (\S+)', txt, re.M)
    if 'Failed!' in txt or failed:
        return 'killed(%s: %d failed, first %s)' % (what, len(failed), printable(failed[0]) if failed else '?')
    if 'Passed!' in txt:
        return 'survived'
    return 'NO-RESULT'


def unit(filt, limit, what):
    txt, hung = sh(['dotnet', 'test', PROJ, '-c', 'Release', '--nologo', '--no-build'] + (['--filter', filt] if filt else []), limit, FAILFAST)
    return verdict(txt, hung, what)


results = []
try:
    for m in mutants:
        path = os.path.join(ROOT, m['file'])
        if path not in originals:
            originals[path] = open(path).read()
        orig = originals[path]
        if orig.count(m['old']) != 1:
            results.append((m['id'], m['desc'], 'PATTERN-NOT-UNIQUE'))
            continue
        open(path, 'w').write(orig.replace(m['old'], m['new']))
        b = build()
        if b:
            results.append((m['id'], m['desc'], b))
        else:
            r = unit(m['filter'], TEST_LIMIT, 'stage 1, the owning classes')
            if r == 'survived':
                r = unit(m.get('stage2', STAGE2), STAGE2_LIMIT, 'stage 2, the default-set classes of the navigation side')
                if r == 'survived':
                    r = unit(m.get('stage3', STAGE3), LARGE_LIMIT, 'stage 3, the Large navigation tests')
                    if r == 'survived':
                        r = 'survived (stages 1, 2 and 3)'
            results.append((m['id'], m['desc'], r))
        open(path, 'w').write(orig)
        open(out, 'w').write('\n'.join('\t'.join(map(str, r)) for r in results) + '\n')
finally:
    for path, orig in originals.items():
        open(path, 'w').write(orig)
    subprocess.run(['git', '-C', ROOT, 'diff', '--stat', '--', 'src', 'tests'], env=env)
