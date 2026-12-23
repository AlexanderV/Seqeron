#!/usr/bin/env python3
"""B09 WP112x (R15-12n3): the oracle rows of the groups acdhelp, acdprompt, acdattr and acdreal for the program `emma` (and the set emma.outname: the names of its output files), the sets of the test project of
Seqeron.Genomics.Emboss.ProgressiveAlignment. The groups are those of generate_emboss_prog_wp112u_oracle.py (their generators are reused); emma adds what only it has:
  * the external program clustalw: runs with a PATH without it, with EMBOSS_CLUSTALW and with a configuration file .embossrc (also one with a warning or an error: the library reads it before anything else);
  * its many optional items with expressions (additional: "$(slowalign)", "@(!$(acdprotein))", variable: usermatrix ...): the prompt walks give valid values to the items in front of a depth drawn at random and stop there,
    with protein and nucleotide input;
  * complete runs (clustalw runs, the process id that names the temporary files is fixed) and the default names of -outseq / -dendoutfile.
No text of an installed ACD file is stored: the rows of acdhelp, acdprompt, acdattr and emma.outname hold synthetic ACD directories (emboss_acd_synth.py, owner decision O-15); the rows of acdreal hold the hash and the
length of the error stream of a run with the installed file.

    python3 -I generate_emboss_prog_wp112x_oracle.py <acdhelp|acdprompt|acdattr|acdreal|outname> <out.jsonl.gz> [rows] [seed]

The committed sets (the output path is relative to the work directory; EMBOSS 6.6.0, clustalw 2.1, faketime shim, valgrind):
    acdhelp 100 (the default seed), acdprompt 300 555, acdattr 400 555, acdreal 200 555, outname 400 555;
    emboss_prog_acdhelpexpr_emma_oracle: generate_emboss_prog_wp112w_oracle.py emma <out> 240 909.
"""
import os
import random
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import emboss_acd_synth as A  # noqa: E402
import generate_emboss_prog_wp112u_oracle as U  # noqa: E402

PROG = 'emma'
FLAGS = [[], ['-noauto'], ['-options'], ['-noauto', '-options'], ['-options']]
NAMES = ['seqa', 'SeqB', 'ab_1', 'Q9-x', 'sp|P1|NAME', 'a.b.c', 'X']


def inputs(rnd):
    """the input files of a row: n.fa (nucleotide) and p.fa (protein) of two to four related sequences, a guide tree and a matrix file"""
    files, names = {}, {}
    for fname, kind in (('n.fa', 'n'), ('p.fa', 'p')):
        base = L.dna(rnd, rnd.randint(8, 70), orfs=False) if kind == 'n' else L.protein(rnd, rnd.randint(8, 60), extra=0.0).replace('*', 'A')
        alphabet = 'ACGT' if kind == 'n' else 'ACDEFGHIKLMNPQRSTVWY'
        stem = rnd.choice(NAMES)
        seqs = []
        for i in range(rnd.choice([2, 2, 3, 4])):
            text = ''.join(c if rnd.random() > 0.12 else rnd.choice(alphabet) for c in base[:rnd.randint(max(1, len(base) - 5), len(base))])
            seqs.append((stem if i == 0 else '%s%d' % (stem, i), '', text))
        files[fname] = L.fasta(rnd, seqs)
        names[fname] = [s[0] for s in seqs]
    return files, names


def tree_of(names):
    text = '%s:0.1' % names[0]
    for n in names[1:]:
        text = '(%s,\n%s:0.2):0.05' % (text, n)
    return text + ';\n'


def matrix_file(rnd):
    letters = 'ARNDCQEGHILKMFPSTWYVBZX*'
    lines = ['# synthetic matrix', '   ' + '  '.join(letters)]
    for i, a in enumerate(letters):
        lines.append(a + ' ' + ' '.join('%2d' % (5 if i == j else -1) for j in range(len(letters))))
    return '\n'.join(lines) + '\n'


def environment(rnd, files, extra, p):
    """with probability p the run has another environment: no clustalw in the PATH, EMBOSS_CLUSTALW, a configuration file"""
    if rnd.random() >= p:
        return
    kind = rnd.choice(['without', 'without', 'env', 'rc', 'rc', 'rcwarning', 'rcerror'])
    if kind == 'without':
        extra['without'] = 'clustalw'
    elif kind == 'env':
        command = rnd.choice(['cwalt', 'nosuchprogram', shutil.which('clustalw'), 'clustalw'])
        extra['emboss_clustalw'] = command
        if command == 'cwalt':
            extra.update(clustalw_link='cwalt', executable=['cwalt'])
        elif command == shutil.which('clustalw'):
            extra['executable'] = [command]
        if rnd.random() < 0.3:
            extra['without'] = 'clustalw'
    else:
        extra['rc_home'] = True
        if kind == 'rc':
            command = rnd.choice(['cwalt', 'nosuchprogram', 'clustalw'])
            lines = ['SET emboss_clustalw %s' % command]
            if command == 'cwalt':
                extra.update(clustalw_link='cwalt', executable=['cwalt'])
        elif kind == 'rcwarning':
            lines = [rnd.choice(['DBNAME zzdb [ type: N bad: 1 method: direct ]', 'DBNAME zzdb [ type: N method: direct method: direct ]', 'SET zz $nosuchvariable'])]
        else:
            lines = [rnd.choice(['SET', 'SET onlyname', 'FOO bar', 'INCLUDE nosuchfile'])]
            if rnd.random() < 0.3:
                lines.insert(0, 'DBNAME zzdb [ type: N bad: 1 method: direct ]')
        files['.embossrc'] = '\n'.join(lines) + '\n'


def menu_value(rnd, entry, code):
    """a value of the list item that means the code: the code itself or the whole description of the ACD file of the row (the descriptions of a synthetic file are invented)"""
    a = dict(entry['attrs'])
    for part in (a.get('values') or a.get('value') or '').split((a.get('delimiter') or ';')[0]):
        key, _, description = part.strip().partition((a.get('codedelimiter') or ':')[0])
        if key.strip() == code and description.strip() and rnd.random() < 0.4:
            return description.strip()
    return code


def value(rnd, entry, files, names, fname, state):
    """a valid value of an item of emma, as command-line arguments ([] = leave the item to its default)"""
    name = entry['name']
    q = '-' + name
    if name == 'sequence':
        return [q, fname]
    if name in ('onlydend', 'dendreuse', 'slowalign', 'nopercent', 'endgaps', 'norgap', 'nohgap'):
        v = rnd.random() < {'onlydend': 0.2, 'dendreuse': 0.25, 'slowalign': 0.5, 'endgaps': 0.7}.get(name, 0.25)
        state[name] = v
        return rnd.choice([[q], ['%s=Y' % q], [q, 'Y']] if v else [['-no' + name], ['%s=N' % q], [q, 'N']])
    if name == 'dendfile':
        if not state.get('dendreuse') and rnd.random() < 0.8:
            return []
        files['tree.dnd'] = tree_of(names[fname])
        return [q, 'tree.dnd']
    if name in ('pwmatrix', 'matrix', 'pwdnamatrix', 'dnamatrix'):
        state[name] = rnd.choice('ico' if 'dna' in name else 'bpgio')
        return [q, menu_value(rnd, entry, state[name])]
    if name in ('pairwisedatafile', 'mamatrixfile'):
        own = state.get('pwmatrix') == 'o' if name == 'pairwisedatafile' else state.get('matrix') == 'o' or state.get('dnamatrix') == 'o'
        if not own and rnd.random() < 0.9:
            return []
        files['user.mat'] = matrix_file(rnd)
        return [q, 'user.mat']
    if name in ('pwgapopen', 'pwgapextend', 'gapopen', 'gapextend'):
        return [q, rnd.choice(['0', '0.1', '1', '2.5', '10', '10.0', '15.25'])]
    if name == 'ktup':
        return [q, rnd.choice(['1', '2', '3', '4'])]
    if name in ('gapw', 'topdiags', 'window'):
        return [q, str(rnd.randint(1, 12))]
    if name == 'gapdist':
        return [q, str(rnd.randint(0, 20))]
    if name == 'maxdiv':
        return [q, str(rnd.randint(0, 100))]
    if name == 'hgapres':
        return [q, rnd.choice(['GPSNDQEKR', 'AC', 'gpsn', 'DEKR'])]
    if name == 'outseq':
        return [q, rnd.choice(['stdout', 'a.out', 'fasta::x.seq', 'stderr', '/dev/null'])]
    if name == 'dendoutfile':
        return [q, rnd.choice(['stdout', 'tree.out', 'stderr', '/dev/null'])]
    raise ValueError(name)


GENERAL = ('auto', 'stdout', 'filter', 'options', 'debug', 'verbose', 'help', 'warning', 'error', 'fatal', 'die', 'version')


def walk(rnd, entries, files, names, flags, depth=None):
    """the arguments that give values to the items in front of a depth drawn at random (all of them: a complete run) -> (args, the item the walk stops at or None, the items given)"""
    items = [e for e in U.items_of(entries) if e['name'] not in GENERAL]
    fname = rnd.choice(['n.fa', 'n.fa', 'p.fa', 'p.fa'])
    options = '-options' in flags
    if depth is None:
        depth = rnd.choice([0, 1] + list(range(len(items))) + [len(items)] * (6 if not options else 10))
    state, args, given = {}, [], []
    for i, e in enumerate(items):
        name = e['name']
        always = name in ('sequence', 'outseq', 'dendoutfile')
        if i >= depth:
            return args, e, given
        if not always and not options and rnd.random() > 0.12:
            continue
        if options and not always and rnd.random() < 0.06:
            continue                                                    # left unset: the walk stops here when the item is prompted
        a = value(rnd, e, files, names, fname, state)
        if a:
            args += a
            given.append(e)
    return args, None, given


def row_extra(rnd, real):
    return {'prog': PROG, 'auto': False, 'acdroot': not real, 'pid': rnd.randint(1, 99999999), 'vg': True}


def gen_walk(rnd, real=False):
    """a prompt run (or a complete run) of the depth walk"""
    flags = rnd.choice(FLAGS)
    if real:
        files, entries = {}, A.structure(PROG)
    else:
        files, entries = A.synth(rnd, PROG, p_flip=rnd.choice([0.0, 0.0, 0.0, 0.1, 0.25]), p_code=0.06, p_prompt=0.35)
    inp, names = inputs(rnd)
    files.update(inp)
    args, _, _ = walk(rnd, entries, files, names, flags)
    args = flags + args if rnd.random() < 0.85 else args + flags
    extra = row_extra(rnd, real)
    environment(rnd, files, extra, 0.12)
    return args, files, extra


def gen_help(rnd, i):
    files, entries = A.synth(rnd, PROG, p_flip=rnd.choice([0.0, 0.0, 0.1, 0.25]), p_code=0.08)
    args = U.help_args(rnd, entries, i) if i < 4 or rnd.random() < 0.7 else None
    if args is None:
        inp, names = inputs(rnd)
        files.update(inp)
        walked, _, _ = walk(rnd, entries, files, names, ['-options'])
        args = walked + ['-help'] if rnd.random() < 0.5 else ['-help'] + walked
        args = rnd.choice([[], ['-options'], ['-noauto'], ['-verbose']]) + args
    extra = row_extra(rnd, False)
    del extra['vg']
    environment(rnd, files, extra, 0.2)
    return args, files, extra


def gen_prompt(rnd, i):
    if i % 4 == 0:                                                       # the scenarios of the group over the programs of the other families
        args, files, meta = U.gen_prompt(rnd, i, None, [PROG])
        extra = row_extra(rnd, False)
        environment(rnd, files, extra, 0.12)
        return args, files, extra
    return gen_walk(rnd)


GENERAL_ATTRS = ['', '', 'default', 'isdefined', 'type', 'information']
ITEM_ATTRS = ['', '', '', 'default', 'default', 'information', 'help', 'prompt', 'minimum', 'maximum', 'isdefined', 'standard', 'additional', 'parameter', 'type', 'knowntype']


def gen_attr(rnd, i):
    """a prompt run whose ACD file refers, in the message or the default of the prompted item, to the values and attributes of the items in front of it, to the variable: items and to acdprotein"""
    if i % 4 == 0:                                                       # the generator of the group over the other families
        args, files, meta = U.gen_attr(rnd, i, None, [PROG])
        extra = row_extra(rnd, False)
        return args, files, extra
    flags = rnd.choice([['-options'], ['-options'], ['-noauto', '-options'], ['-noauto']])
    state = {}

    def mutate(rnd, entries):
        files, names = inputs(rnd)
        args, target, given = walk(rnd, entries, files, names, flags, depth=rnd.randint(1, len(U.items_of(entries))))
        state.update(files=files, args=flags + args)
        if target is None:
            return entries
        # the items in front of the target are processed; -noauto without -options processes the ones it does not ask for as well
        items = [e for e in U.items_of(entries) if e['name'] not in GENERAL]
        front = items[:items.index(target)]
        variables = [e['name'] for e in entries[:entries.index(target)] if e['kind'] == 'variable']
        refs = []
        for _ in range(rnd.randint(1, 3)):
            r = rnd.random()
            if r < 0.14 and variables:
                refs.append('$(%s)' % rnd.choice(variables))
            elif r < 0.22 and any(e['name'] == 'sequence' for e in front):
                refs.append(rnd.choice(['$(acdprotein)', '$(sequence.%s)' % rnd.choice(['begin', 'end', 'length', 'protein', 'nucleic', 'name', 'usa', 'type'])]))
            elif r < 0.28 or not front:
                refs.append('$(%s%s)' % (rnd.choice(['today', 'auto', 'options', 'verbose', 'help']), rnd.choice(['', '.default', '.isdefined'])))
            else:
                src = rnd.choice(front)
                if src['kind'] in ('sequence', 'seqall', 'seqoutset', 'outfile'):
                    continue
                att = rnd.choice(ITEM_ATTRS)
                refs.append('$(%s%s)' % (src['name'], '.' + att if att else ''))
        if not refs:
            return entries
        words = [A.word(rnd) for _ in range(len(refs) + 1)]
        text = ' '.join(w + ' ' + r for w, r in zip(words, refs)) + ' ' + words[-1]
        if rnd.random() < 0.15:
            text = '@(%s == %s)' % (refs[0], rnd.choice([refs[-1], 'b', 'i', 'Y', 'N', '10.000', '8'])) if rnd.random() < 0.5 else '@($(acdprotein) ? %s : %s)' % (words[0], refs[0])
        where = rnd.choice(['prompt', 'prompt', 'information', 'default'])
        if where == 'default' and target['kind'] not in ('integer', 'float', 'string'):
            where = 'prompt'
        if where == 'default':
            text = refs[0]
        target['attrs'] = [(k, v) for k, v in target['attrs'] if k != where] + [(where, text)]
        return entries

    files, _ = A.synth(rnd, PROG, p_flip=rnd.choice([0.0, 0.0, 0.0, 0.1]), p_code=0.03, p_prompt=0.35, mutate=mutate)
    files.update(state['files'])
    return state['args'], files, row_extra(rnd, False)


def gen_real(rnd, i):
    """the installed ACD file of emma: -help (also in the other environments and after other qualifiers) and prompt runs"""
    if i < 8 or rnd.random() < 0.08:
        files = {}
        base = [['-help'], ['-help', '-verbose'], ['-auto', '-help'], ['-help', '-auto', '-verbose']]
        if i < 4:
            args = base[i]
        else:
            inp, names = inputs(rnd)
            files.update(inp)
            walked, _, _ = walk(rnd, A.structure(PROG), files, names, ['-options'])
            args = walked + rnd.choice(base) if rnd.random() < 0.5 else rnd.choice(base) + walked
        extra = row_extra(rnd, True)
        del extra['vg']
        environment(rnd, files, extra, 0.3)
        return args, files, extra
    return gen_walk(rnd, real=True)


def output_attributes(rnd, e):
    """the entry of outseq / dendoutfile with other attributes that make its name: default, name, extension, nullok, nulldefault"""
    names = ['stdout', 'stderr', 'my.out', 'a.b', 'Out', '$(sequence.name).zz', '', '', '']
    if e['name'] == 'outseq':
        names += ['fasta::x.seq', 'embl::stdout', '$(sequence.name).out']
    default = rnd.choice(names)
    attrs = [(k, v) for k, v in e['attrs'] if k not in ('default', 'nullok', 'nulldefault', 'name') and not (k == 'extension' and rnd.random() < 0.3)]
    if default:
        attrs.append(('default', default))
    if rnd.random() < 0.15:
        attrs.append(('extension', rnd.choice(['ext', 'X'])))
    if rnd.random() < 0.15:
        attrs.append(('name', rnd.choice(['nm', 'two words'])))
    if rnd.random() < 0.15:
        attrs.append(('nullok', 'Y'))
        if rnd.random() < 0.5:
            attrs.append(('nulldefault', 'Y'))
    return dict(e, attrs=attrs)


VALUE_DEFAULTS = {
    'toggle': ['Y', 'N', 'true', '$(acdprotein)', '@(!$(acdprotein))'], 'boolean': ['Y', 'N', '$(acdprotein)', '1', 'maybe'],
    'integer': ['0', '1', '3', '7', '25', '150', '-3', '@($(acdprotein)?2:3)', '2.5', '$(gapdist.default)'], 'float': ['0', '0.5', '3', '12.25', '-1', '@($(acdprotein)?2.0:4.0)', 'x'],
    'list': ['p', 'g', 'i', 'c', 'o', '@($(acdprotein)?p:c)', 'zz', ''], 'string': ['GP', 'DEKRQ', 'a b', '$(sequence.name)', ''],
}


def data_attributes(rnd, entries):
    """the data attributes of some items differ: the values the program gets come from the ACD file of the run (the default of a value, the limits, the names of the outputs)"""
    out = []
    for e in entries:
        if e['name'] in ('outseq', 'dendoutfile') and e['kind'] not in U.DATAKINDS:
            if rnd.random() < 0.5:
                e = output_attributes(rnd, e)
        elif e['kind'] in VALUE_DEFAULTS and e['name'] not in GENERAL and rnd.random() < 0.1:
            attrs = [(k, v) for k, v in e['attrs'] if k != 'default']
            default = rnd.choice(VALUE_DEFAULTS[e['kind']])
            if default:
                attrs.append(('default', default))
            if e['kind'] in ('integer', 'float') and rnd.random() < 0.4:
                bound = rnd.choice(['minimum', 'maximum'])
                attrs = [(k, v) for k, v in attrs if k != bound] + [(bound, rnd.choice(['2', '6', '40']))]
            e = dict(e, attrs=attrs)
        out.append(e)
    return out


def gen_outname(rnd, i):
    """the names of the output files of emma: complete runs without -outseq / -dendoutfile under -auto (the name of the first sequence, the output qualifiers), and prompt runs that end behind the outputs (the files they opened)"""
    if i % 2 == 0:
        kind = rnd.choice(['n', 'p'])
        seqs = []
        for j in range(rnd.choice([1, 2, 2, 3])):
            name = rnd.choice(NAMES) + ('' if j == 0 else str(j))
            seqs.append((name, rnd.choice(['', 'first', 'a longer description']), L.dna(rnd, rnd.randint(4, 60)) if kind == 'n' else L.protein(rnd, rnd.randint(4, 50), extra=0.0).replace('*', 'A')))
        fname = rnd.choice(['n.fa', 'n.fa', 'In.FASTA', 'my_seqs.txt', 'data', 'x.y.z', 'sub/n.fa'])
        usa = rnd.choice(['%s', '%s', '%s', 'fasta::%s', '%s:' + seqs[0][0] if '|' not in seqs[0][0] else '%s']) % fname
        args = ['-auto', '-sequence', usa]
        for q, values, p in (('-osformat2', ['fasta', 'embl', 'genbank', 'msf', 'clustal'], 0.25), ('-osextension2', ['out', 'Seq', ''], 0.2), ('-osname2', ['other', 'Two Words', ''], 0.2),
                             ('-osdirectory2', ['.', 'nodir'], 0.08), ('-ossingle2', ['Y', 'N'], 0.1), ('-odirectory3', ['.', 'nodir'], 0.08), ('-odirectory', ['.', 'nodir'], 0.04),
                             ('-sformat1', ['fasta', 'pearson'], 0.1), ('-sreverse1', ['Y'], 0.05), ('-outseq', ['stdout', 'sub/x.aln', 'x.aln', ''], 0.15),
                             ('-dendoutfile', ['stdout', 'x.dnd', 'sub/x.dnd', '', 'stderr', '/dev/null', '/dev/stdout', '/dev/stderr'], 0.2)):
            if rnd.random() < p:
                args += [q.rstrip('123') if rnd.random() < 0.7 else q, rnd.choice(values)]
        if rnd.random() < 0.08:
            args += ['-onlydend']
        acd = {}
        changed = rnd.random() < 0.4                                     # a synthetic ACD file whose data attributes differ from the installed ones (names, extensions, defaults, limits)
        if changed:
            acd, _ = A.synth(rnd, PROG, mutate=data_attributes)
        files = {fname: L.fasta(rnd, seqs)}
        files.update(acd)
        if any('sub/' in a for a in args):
            files['sub/keep'] = 'x'
        extra = {'prog': PROG, 'auto': False, 'pid': rnd.randint(1, 99999999), 'vg': True}
        if changed:
            extra['acdroot'] = True
        environment(rnd, files, extra, 0.06)
        return args, files, extra

    # a prompt behind the outputs: the attributes of outseq / dendoutfile are varied, an item of our own after them ends the run
    def mutate(rnd, entries):
        out = []
        for e in entries:
            if e['name'] in ('outseq', 'dendoutfile') and e['kind'] not in U.DATAKINDS:
                e = output_attributes(rnd, e)
                if rnd.random() < 0.3:
                    e['attrs'] = [(k, v) for k, v in e['attrs'] if k not in ('parameter', 'standard', 'additional')] + [(rnd.choice(['additional', 'standard']), 'Y')]
            if e['kind'] == 'endsection' and e['name'] == 'output':
                out.append({'kind': 'boolean', 'name': 'zzlater', 'attrs': [('standard', 'Y'), ('prompt', A.prose(rnd, 1, 4, 0, 0))], 'value': None})
            out.append(e)
        return out

    files, _ = A.synth(rnd, PROG, mutate=mutate)
    fname = rnd.choice(['n.fa', 'n.fa', 'In.FASTA', 'data', 'x.y.z'])
    name = rnd.choice(NAMES)
    files[fname] = L.fasta(rnd, [(name, '', L.dna(rnd, rnd.randint(1, 30))), (name + '1', '', L.dna(rnd, rnd.randint(1, 30)))])
    args = ['-noauto', '-sequence', fname]
    if rnd.random() < 0.3:
        args.append('-options')
    for q, values, p in (('-outseq', ['given.out', 'stdout', 'stderr', 'x.y', 'embl::z'], 0.2), ('-dendoutfile', ['given.dnd', 'stdout'], 0.15), ('-osname', ['other', 'Two Words'], 0.15),
                         ('-osextension', ['out', 'Seq'], 0.15), ('-osformat', ['embl', 'msf'], 0.1), ('-ossingle', ['Y', 'N'], 0.1), ('-osdirectory', ['.'], 0.1), ('-odirectory', ['.'], 0.08)):
        if rnd.random() < p:
            args += [q, rnd.choice(values)]
    return args, files, {'prog': PROG, 'auto': False, 'acdroot': True, 'pid': rnd.randint(1, 99999999), 'vg': True}


GROUPS = {'acdhelp': gen_help, 'acdprompt': gen_prompt, 'acdattr': gen_attr, 'acdreal': gen_real, 'outname': gen_outname}

if __name__ == '__main__':
    group, out = sys.argv[1], sys.argv[2]
    if os.path.isabs(out) or '..' in out.replace('\\', '/').split('/') or out.startswith('~'):
        raise SystemExit('refused: the output path must be relative to the work directory (no absolute path, no .., no ~)')
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 240
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 20261224
    gen = GROUPS[group]
    sys.argv = [sys.argv[0], out, str(n), str(seed)]
    L.main(PROG, lambda rnd, i, gdir: gen(rnd, i), n, seed)
    if group == 'acdreal':
        U.hash_streams(out)
