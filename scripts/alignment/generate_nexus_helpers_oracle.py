#!/usr/bin/env python3
"""B09 WP108 (F401, R15-7a items 1, 2 and 6) oracle: the analysis helpers of Bio.Nexus.Nexus, NEXUS commands named like internal helpers, and the reference cases that do not terminate (Biopython 1.88).

Seqeron API: BioNexus.Constant / CStatus / WeightedStepMatrix / CropMatrix / Bootstrap / ExportPhylip / ExportFasta / Combine, NexusStepMatrix, PythonRandom (Seqeron.Genomics.Alignment).
Reference (run here): the methods of `Bio.Nexus.Nexus.Nexus` on generated NEXUS texts (the text generators of generate_nexus_reader_oracle.py), `Nexus.combine`, `StepMatrix`, `random.seed(n)` + `bootstrap`, and the reader on texts
whose command is `_<helper>` of the class.
Groups (JSONL rows {id, group, ...}):
  constant / cstatus / stepmatrix / crop / bootstrap / export_phylip / export_fasta   {text, filename?, args, result}
  stepmatrix_class     {symbols, gap, ops: [[name, args...]], result}   (StepMatrix by itself)
  combine              {texts: [[name, text]], result: {kind: ok, nexus: <snapshot>, write: [...]} | error}   (combine() mutates a dict while it iterates: RuntimeError for every non-empty set, the message depends on a key clash)
  dict_mutation        {keys, name, result}   the loop `for k in d: d[name + "." + k] = d[k]; del d[k]` alone (CPython dict iterator + resize rules), for 0 - 40 keys with clashing names
  helper_command       {text, result}   a NEXUS command `<helper>` whose `_<helper>` is an attribute of the class (the dunder names, `get_nexus_block`, `resolve`, ...), result as of the reader
  nonterminating       {text, kind, limit_hits, control_text}  the reference does not return: bounded-resource form (below)
Bounded-resource form of a non-terminating case: the reference runs under a wall-clock limit of 0.6 s (SIGALRM) and an address-space limit of 3 GiB; a row is kept only when THREE runs in a row all hit a limit (time or memory) and
a run of the same text with its closing quote / first-row match character repaired returns at once (the control that shows the limit is not the cause). `limit_hits` is the number of runs (3) that hit a limit; `control_text` is the unmodified text that returns.
Usage: python3 scripts/alignment/generate_nexus_helpers_oracle.py OUT.jsonl.gz [casesPerGroup=330] [seed=20261209]   (needs Biopython 1.88; the output is byte-identical on every run)
"""
import gzip, io, json, os, random, re, resource, signal, sys, tempfile, warnings

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import generate_nexus_reader_oracle as rg  # noqa: E402
import Bio  # noqa: E402
from Bio.Nexus import Nexus  # noqa: E402

warnings.simplefilter('ignore')


def capture(fn):
    try:
        return {'kind': 'ok', 'value': fn()}
    except rg.Timeout:
        raise
    except MemoryError:
        raise
    except BaseException as e:  # noqa
        return {'kind': 'error', 'type': type(e).__name__, 'message': str(e)}


def seqmap(d):
    if d is None:
        return None
    return [[k, str(v), type(v).__name__] for k, v in d.items()]


def parse(text):
    try:
        return rg.guarded(lambda: Nexus.Nexus(io.StringIO(text)))
    except BaseException:  # noqa
        return None


def make_ok(rnd, need_matrix=True):
    for _ in range(200):
        text = rg.make_text(rnd)
        if rnd.random() < 0.15:
            text = rg.fault(rnd, text)
        nx = parse(text)
        if nx is not None and (not need_matrix or nx.matrix):
            return text, nx
    raise RuntimeError('no text')


def pick_taxa(rnd, nx):
    labels = list(nx.taxlabels)
    out = [t for t in labels if rnd.random() < 0.3]
    if rnd.random() < 0.08:
        out.append('nobody')
    return out


def pick_sites(rnd, nx):
    n = int(nx.nchar) if nx.nchar else 5
    out = [i for i in range(n) if rnd.random() < 0.15]
    if rnd.random() < 0.08:
        out.append(n + 3)
    return out


def filename_for(rnd):
    return rnd.choice([None, None, 'x.nex', 'x.nexus', 'dir.d/y.NEX', 'z.dat', 'w.paup', 'plain', 'a.b.fas', 'q.txt'])


def group_helper(rnd, group):
    text, nx = make_ok(rnd)
    row = {'group': group, 'text': text, 'args': {}}
    fn = filename_for(rnd)
    if fn is not None and group in ('export_phylip', 'export_fasta'):
        nx.filename = fn
    row['filename'] = nx.filename
    a = row['args']
    if group == 'constant':
        a['delete'] = pick_taxa(rnd, nx)
        a['exclude'] = pick_sites(rnd, nx)
        a['matrix'] = rnd.choice(['self', 'self', 'cropped', 'empty'])
        a['gapmode'] = rnd.choice([None, None, 'newstate', 'Missing', 'MISSING'])
        if a['gapmode']:
            nx.options['gapmode'] = a['gapmode']

        def go():
            m = None
            if a['matrix'] == 'cropped':
                a['crop_delete'] = pick_taxa(rnd, nx)
                a['crop_exclude'] = pick_sites(rnd, nx)
                m = nx.crop_matrix(delete=a['crop_delete'], exclude=a['crop_exclude'])
            elif a['matrix'] == 'empty':
                m = {}
            return nx.constant(matrix=m, delete=a['delete'], exclude=a['exclude'])
    elif group == 'cstatus':
        n = int(nx.nchar) if nx.nchar else 5
        a['site'] = rnd.choice([0, 1, n - 1, n // 2, n, -1, n + 2, -2])
        a['delete'] = pick_taxa(rnd, nx)
        a['narrow'] = rnd.random() < 0.6
        a['gapmode'] = rnd.choice([None, None, 'newstate'])
        if a['gapmode']:
            nx.options['gapmode'] = a['gapmode']
        def go():
            return nx.cstatus(a['site'], a['delete'], a['narrow'])
    elif group == 'stepmatrix':
        a['name'] = rnd.choice(['your_name_here', 'sm', 'step matrix', ''])
        a['delete'] = pick_taxa(rnd, nx)
        a['exclude'] = pick_sites(rnd, nx)
        a['gapmode'] = rnd.choice([None, None, 'newstate'])
        if a['gapmode']:
            nx.options['gapmode'] = a['gapmode']
        def go():
            return nx.weighted_stepmatrix(name=a['name'], exclude=a['exclude'], delete=a['delete'])
    elif group == 'crop':
        a['delete'] = pick_taxa(rnd, nx)
        a['exclude_kind'] = rnd.choice(['default', 'list', 'list', 'list'])
        a['exclude'] = pick_sites(rnd, nx) if a['exclude_kind'] == 'list' and rnd.random() < 0.85 else []
        a['matrix'] = rnd.choice(['self', 'self', 'empty'])
        def go():
            m = {} if a['matrix'] == 'empty' else None
            if a['exclude_kind'] == 'default':
                return seqmap(nx.crop_matrix(matrix=m, delete=a['delete']))
            return seqmap(nx.crop_matrix(matrix=m, delete=a['delete'], exclude=a['exclude']))
    elif group == 'bootstrap':
        a['seed'] = rnd.choice([0, 1, 2, 7, 42, 12345, 2 ** 32, 2 ** 40 + 5, 10 ** 20, -5, rnd.randint(0, 10 ** 9)])
        a['delete'] = pick_taxa(rnd, nx) if rnd.random() < 0.5 else []
        a['exclude'] = pick_sites(rnd, nx) if rnd.random() < 0.5 else []
        a['matrix'] = rnd.choice(['self', 'self', 'empty'])
        def go():
            import random as pyrandom
            pyrandom.seed(a['seed'])
            m = {} if a['matrix'] == 'empty' else None
            return seqmap(nx.bootstrap(matrix=m, delete=a['delete'], exclude=a['exclude']))
    else:
        a['explicit'] = rnd.random() < 0.3
        suffix = '.phy' if group == 'export_phylip' else '.fas'
        def go():
            with tempfile.TemporaryDirectory() as d:
                cwd = os.getcwd()
                os.chdir(d)
                try:
                    target = None
                    if a['explicit']:
                        target = 'out' + suffix
                    if group == 'export_phylip':
                        name = nx.export_phylip(target)
                    else:
                        a['width'] = rnd.choice([70, 10, 1, 0, 5, 33])
                        name = nx.export_fasta(target, width=a['width']) if a['width'] else nx.export_fasta(target, width=a['width'])
                    # the derived name may hold a directory part: create nothing, the call would have failed
                    with open(name) as fh:
                        return {'name': name, 'text': fh.read()}
                finally:
                    os.chdir(cwd)
    row['result'] = rg.guarded(lambda: capture(go))
    return row


def group_stepmatrix_class(rnd):
    symbols = rnd.choice(['ACGT', 'ACGU', '01', 'ACDEFGHIKLMNPQRSTVWY*', 'AC', 'A', '', list('ACGT'), 'acgt', 'aAcC'])
    gap = rnd.choice(['-', '-', '', None, '?'])
    ops = []
    sm_syms = sorted(symbols)
    pool = sm_syms + ([gap] if gap else []) + ['Z']
    for _ in range(rnd.choice([0, 1, 3, 8, 20])):
        kind = rnd.choice(['add', 'add', 'add', 'set'])
        x, y = rnd.choice(pool), rnd.choice(pool)
        ops.append([kind, x, y, rnd.choice([0, 1, 1, 2, 5, 0.5])])
    for k in rnd.choice([[], ['sum'], ['transformation'], ['transformation', 'weighting'], ['transformation', 'weighting', 'smprint'], ['weighting', 'smprint'], ['smprint']]):
        ops.append([k] + (['nm'] if k == 'smprint' and rnd.random() < 0.5 else []))
    row = {'group': 'stepmatrix_class', 'symbols': symbols if isinstance(symbols, str) else list(symbols), 'gap': gap, 'ops': ops}

    def go():
        m = Nexus.StepMatrix(symbols, gap)
        outs = []
        for op in ops:
            if op[0] in ('add', 'set'):
                getattr(m, op[0])(op[1], op[2], op[3])
                outs.append(None)
            elif op[0] == 'smprint':
                outs.append(m.smprint(*op[1:]))
            else:
                r = getattr(m, op[0])()
                outs.append(r if op[0] == 'sum' else None)
        return {'outs': outs, 'data': [[k, v] for k, v in m.data.items()], 'symbols': m.symbols}
    row['result'] = capture(go)
    return row


def group_combine(rnd):
    k = rnd.choice([0, 1, 2, 2, 3])
    texts = []
    base = None
    for i in range(k):
        text, nx = make_ok(rnd)
        if base is not None and rnd.random() < 0.5:
            text = base
        else:
            base = text
        texts.append([rnd.choice(['m%d' % i, 'first', 'part 2', 'x.y']), text])
    row = {'group': 'combine', 'texts': texts}

    def go():
        pairs = []
        for name, text in texts:
            pairs.append((name, Nexus.Nexus(io.StringIO(text))))
        c = Nexus.combine(pairs)
        if c is None:
            return {'combined': None}
        return {'combined': rg.snapshot(c), 'write': rg.write_text(c)}
    row['result'] = rg.guarded(lambda: capture(go))
    return row


def group_dict_mutation(rnd):
    n = rnd.choice([0, 1, 2, 3, 4, 5, 6, 8, 11, 12, 16, 17, 22, 23, 30, 40])
    base_keys = ['k%d' % i for i in range(n)] if rnd.random() < 0.7 else [rnd.choice(['a', 'b', 'c', 'n.a', 'n.b', 'n.n.a', 'x']) + str(rnd.randint(0, 3)) for _ in range(n)]
    keys = list(dict.fromkeys(base_keys))
    if rnd.random() < 0.4 and keys:
        keys += [('n.' + rnd.choice(keys)) for _ in range(rnd.choice([1, 2]))]
        keys = list(dict.fromkeys(keys))
    name = rnd.choice(['n', 'n', 'm'])
    row = {'group': 'dict_mutation', 'keys': keys, 'name': name}

    def go():
        d = {}
        for k in keys:
            d[k] = [k]
        try:
            for cn, cs in d.items():
                d[f'{name}.{cn}'] = cs
                del d[cn]
        except RuntimeError as e:
            return {'error': str(e), 'keys': list(d)}
        return {'error': None, 'keys': list(d)}
    row['result'] = capture(go)
    return row


NONTERMINATION_SECONDS = 0.6
HELPERS = [n[1:] for n in dir(Nexus.Nexus) if n.startswith('_')]
HELPER_BASE = "#NEXUS\nbegin data;\ndimensions ntax=2 nchar=4;\nformat datatype=dna;\n%s\nmatrix\na ACGT\nb ACGA\n;\nend;\n"


def group_helper_command(rnd):
    cmd = rnd.choice(HELPERS)
    opts = rnd.choice(['', '', 'x', 'x=y', 'a b=c', '1-3', 'a=b c=d', '"q"'])
    place = rnd.choice(['before', 'before', 'after', 'mid'])
    line = (cmd + (' ' + opts if opts else '')) + ';'
    if place == 'before':
        text = HELPER_BASE % line
    elif place == 'after':
        text = (HELPER_BASE % '').replace('end;\n', line + '\nend;\n', 1)
    else:
        text = HELPER_BASE % ('title t;\n' + line)
    if rnd.random() < 0.08:
        text = text.replace('dimensions ntax=2 nchar=4;', '')
    if rnd.random() < 0.2:
        text = text.replace('format datatype=dna;', rnd.choice(['format datatype=protein;', 'format datatype=standard symbols="01";', '']))
    row = {'group': 'helper_command', 'text': text, 'command': cmd}

    def go():
        nx = Nexus.Nexus(io.StringIO(text))
        return {'nexus': rg.snapshot(nx)}
    row['result'] = rg.guarded(lambda: capture(go))
    return row


def guarded_for(seconds, fn):
    signal.signal(signal.SIGALRM, rg._alarm)
    signal.setitimer(signal.ITIMER_REAL, seconds)
    try:
        return fn()
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)


def hits_limit(text):
    """One run of the reference under the bounded-resource form: 'time' / 'memory' when a limit is hit, None when it returns."""
    def go():
        Nexus.Nexus(io.StringIO(text))
    try:
        guarded_for(NONTERMINATION_SECONDS, go)
    except rg.Timeout:
        return 'time'
    except MemoryError:
        return 'memory'
    except BaseException:  # noqa
        return None
    return None


def two_quotes(rnd, text):
    """A stray quote in front of a matrix row and a second one later in the text: the scanner of the reader (cnexus / _kill_comments_and_break_lines) pairs them and the matrix word reader
    (CharBuffer.next_word) finds a quoted word that is never closed."""
    m = text.find('\nmatrix\n')
    if m < 0:
        return None
    rows = [mm.start() for mm in re.finditer(r'\n(?=[A-Za-z0-9])', text[m + 8:])]
    if not rows:
        return None
    p = m + 8 + rnd.choice(rows) + 1
    t = text[:p] + "'" + text[p:]
    end = t.find('\n;', p)
    if end < 0:
        return None
    q = rnd.randrange(end + 2, len(t) + 1)
    return t[:q] + "'" + t[q:]


def make_nonterminating(rnd):
    """A text that makes the reference loop for ever and the unmodified control text that does not."""
    for _ in range(400):
        text = rg.make_text(rnd)
        if 'matchchar' in text or 'datatype=standard' in text.lower():
            continue
        if rnd.random() < 0.45:
            if 'format ' not in text:
                continue
            bad, kind = text.replace('format ', 'format matchchar=' + rnd.choice('ACGT') + ' ', 1), 'matchchar'
        else:
            bad, kind = two_quotes(rnd, text), 'quote'
            if bad is None:
                continue
        if hits_limit(bad) is None:
            continue
        if None in [hits_limit(bad) for _ in range(2)] or hits_limit(text) is not None:
            continue
        # the limit that was hit (time / memory) depends on the machine: only the fact is recorded
        return {'group': 'nonterminating', 'text': bad, 'kind': kind, 'limit_hits': 3, 'control_text': text}
    return None


def main(outfile, per, seed):
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3, 3 * 1024 ** 3))
    rnd = random.Random(seed)
    rows = []
    def retry(fn, *args):
        while True:
            try:
                return fn(*args)
            except (rg.Timeout, MemoryError):
                continue

    for group in ('constant', 'cstatus', 'stepmatrix', 'crop', 'bootstrap', 'export_phylip', 'export_fasta'):
        for _ in range(per):
            rows.append(retry(group_helper, rnd, group))
    for _ in range(per):
        rows.append(group_stepmatrix_class(rnd))
    for _ in range(per):
        rows.append(retry(group_combine, rnd))
    for _ in range(per):
        rows.append(group_dict_mutation(rnd))
    for _ in range(max(per, len(HELPERS) * 12)):
        rows.append(retry(group_helper_command, rnd))
    count = 0
    while count < per:
        r = make_nonterminating(rnd)
        if r is not None:
            rows.append(r)
            count += 1
    for i, r in enumerate(rows):
        r['id'] = i
    with open(outfile, 'wb') as raw, gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as f:
        f.write(('\n'.join(json.dumps(r) for r in rows) + '\n').encode())
    print(len(rows), 'rows')


if __name__ == '__main__':
    if Bio.__version__ != '1.88':
        print('WARNING: Biopython', Bio.__version__, 'is not 1.88', file=sys.stderr)
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 330, int(sys.argv[3]) if len(sys.argv) > 3 else 20261209)
