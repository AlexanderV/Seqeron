#!/usr/bin/env python3
"""B09 WP112y (F577): the oracle rows of the interactive remainder of the ACD library, groups acdprompt_<family>.y (synthetic ACD files: emboss_acd_synth.py, invented prose) and acdreal_<family>.y (the installed ACD file of
the reference program; the error stream is stored as hash and length, owner decision O-15) over the programs of a family of the port. Every row runs `<program> <args>` with a standard input of its own:

    replies   items left to the prompts, answered line by line: valid, refused (and asked again), empty, too few lines (end of the standard input), surplus lines; blanks and CR around a reply
    bad       every required item given, one to three values that cannot be read (items and associated qualifiers) or lie beyond the limits of their item, under -auto and without it
    ask       -sask of the sequence inputs (single sequences, streams and sets) with replies for begin, end and reverse
    names     the default names of the outputs: -stdout, -filter (sequences on the standard input), -odirectory / -rdirectory / -adirectory / -osdirectory, after inputs that are no sequences

and the complete runs of patmatmotifs with PROSITE data of the row and of newseq with replies or (under -auto) with unset strings; after them one row for every program with -options and blank replies (the reply defaults of its
items). Values and files are invented here.

    python3 -I generate_emboss_prog_wp112y_oracle.py <group> <family> <out.jsonl.gz> [rows-per-program] [seed]
"""
import gzip
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import emboss_acd_synth as A  # noqa: E402
import generate_emboss_prog_wp112u_oracle as U  # noqa: E402

AA = 'ACDEFGHIKLMNPQRSTVWY'
SEQ = U.INPUT_SEQ
INPUTS = SEQ | {'features', 'infile', 'datafile', 'codon', 'matrix', 'matrixf', 'directory', 'pattern', 'regexp', 'range', 'array', 'string', 'list', 'select'}
OUTPUTS = {'outfile', 'seqout', 'seqoutall', 'seqoutset', 'align', 'report', 'featout', 'outresource', 'graph', 'xygraph'}
NUMBERS = {'integer', 'float', 'boolean', 'toggle'}
QUIET = {'auto', 'stdout', 'filter', 'options', 'debug', 'verbose', 'help', 'warning', 'error', 'fatal', 'die', 'version'}

SEQ_ASSOC = [('sbegin', 'integer'), ('send', 'integer'), ('sreverse', 'boolean'), ('sask', 'boolean'), ('snucleotide', 'boolean'), ('sprotein', 'boolean'), ('slower', 'boolean'), ('supper', 'boolean'), ('scircular', 'boolean'),
             ('squick', 'boolean'), ('ioffset', 'integer')]
ASSOC_BAD = {'sequence': SEQ_ASSOC, 'seqall': SEQ_ASSOC, 'seqset': SEQ_ASSOC, 'seqsetall': SEQ_ASSOC,
             'align': [('awidth', 'integer'), ('aaccshow', 'boolean'), ('adesshow', 'boolean'), ('ausashow', 'boolean'), ('aglobal', 'boolean')],
             'report': [('rmaxall', 'integer'), ('rmaxseq', 'integer'), ('raccshow', 'boolean'), ('rdesshow', 'boolean'), ('rusashow', 'boolean'), ('rstrandshow', 'boolean'), ('rscoreshow', 'boolean')],
             'seqout': [('ossingle', 'boolean')], 'seqoutall': [('ossingle', 'boolean')], 'seqoutset': [('ossingle', 'boolean')]}


def extra_files(rnd):
    codons = [a + b + c for a in 'ACGT' for b in 'ACGT' for c in 'ACGT']
    aas = 'KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF'
    cut = ''.join('%s %s     %.3f   %6.3f  %5d\n' % (c, aas[i], 0.25, 15.625, 100) for i, c in enumerate(codons))
    files = dict(U.SUPPLY_FILES)
    files['u.cut'] = cut
    files['f.gff'] = '##gff-version 3\n##sequence-region seqa 1 68\nseqa\t.\tCDS\t3\t32\t.\t+\t0\tID=seqa.1\nseqa\t.\tmisc_feature\t10\t20\t.\t-\t.\tID=seqa.2\n'
    files['sub/keep'] = 'x\n'
    return files


def seq_type(e):
    return U.seq_file(e)


# the rows of a run with the installed ACD file hold no text of it (owner decision O-15): their replies name a value of a list by its code, not by its description
INSTALLED = [False]


def values_of(e):
    a = dict(e['attrs'])
    delim = (a.get('delimiter') or ';')[:1]
    codedelim = (a.get('codedelimiter') or ':')[:1]
    out = []
    for part in (a.get('values') or a.get('value') or '').split(delim):
        part = part.strip()
        if part:
            code, _, desc = part.partition(codedelim)
            out.append((code.strip(), desc.strip()))
    return out


def reply(rnd, e, good):
    """one reply for the prompt of the item; good: a value the item takes"""
    t = e['kind']
    if t in SEQ:
        f = seq_type(e)
        return rnd.choice([f, f, f + ':seqb', f + '[2:9]', 'fasta::' + f] if good else ['', 'nosuch.fa', 'nosuch.fa:x', 'f.gff', 'genbank::' + f, 'sub'])
    if t == 'integer':
        return rnd.choice(['', '', '2', '3', 'default'] if good else ['abc', '1.5', '-7', '1000000', '0', ' 4 ', '2147483648', '1e3'])
    if t == 'float':
        return rnd.choice(['', '', '1.5', '2'] if good else ['x', '-1', '1e6', '.', '0,5', '100000'])
    if t in ('boolean', 'toggle'):
        return rnd.choice(['', 'Y', 'N', 'yes', 'no'] if good else ['maybe', '2', 'ye s', 'TRUE', 'f'])
    if t in ('list', 'select'):
        v = values_of(e)
        if not v:
            return ''
        if good:
            return rnd.choice(['', v[0][0], v[-1][0], rnd.choice(v)[0], (rnd.choice(v)[0 if INSTALLED[0] else 1] or v[0][0])])
        return rnd.choice(['zz', (rnd.choice(v)[1] or 'q')[:2], v[0][0] + ',' + v[-1][0], '*', ',,', 'a b'])
    if t == 'string':
        return rnd.choice(['', 'abc', 'AT', 'seqb'] if good else ['a b', 'x"y', '*?', 'a' * 70])
    if t == 'range':
        return rnd.choice(['', '2-9', '1-5,8-12', '3 7'] if good else ['x', '9-1', 'a-b', '1-5,7', '0-0'])
    if t in ('pattern', 'regexp'):
        return rnd.choice(['ACG', 'AT', 'A[CG]T', 'N(2,3)' if t == 'pattern' else 'A{2}'] if good else ['', '(', '@nosuch', '[', '*'])
    if t in OUTPUTS and t not in ('graph', 'xygraph'):
        n = e['name']                                    # a name of its own per item: two outputs in one file write over each other (not the matter here)
        return rnd.choice(['', '', 'out.' + n, 'stdout'] if good else ['nodir/x', 'sub', 'a ' + n, 'stderr', 'fasta::y.' + n, 'zz::y.' + n, 'sub/y.' + n])
    if t in ('graph', 'xygraph'):
        return rnd.choice(['none', 'data'] if good else ['zz', 'nonee', 'q q'])
    if t == 'infile':
        return rnd.choice(['', 'n.fa', 'p.fa'] if good else ['nosuch', 'sub', 'n.fa '])
    if t in ('matrix', 'matrixf'):
        return rnd.choice(['', 'EBLOSUM62', 'EDNAFULL', 'EPAM250'] if good else ['nosuch', 'n.fa', 'EBLOSUM999'])
    if t == 'datafile':
        return '' if good else rnd.choice(['nosuch', 'sub/nosuch', 'n.fa'])
    if t == 'directory':
        return rnd.choice(['', '.', 'sub'] if good else ['nosuch', 'nosuch/', 'n.fa'])
    if t == 'array':
        return rnd.choice(['', '1.5,1.0,0.5', '2 1 0'] if good else ['x', '1,2', '1,2,3,4', '-1,1,1'])
    if t == 'codon':
        return rnd.choice(['', 'u.cut'] if good else ['nosuch', 'n.fa'])
    if t == 'features':
        return rnd.choice(['n.fa', 'f.gff', 'gff::f.gff'] if good else ['nosuch', '', 'zz::f.gff'])
    return ''


def valid_args(rnd, e):
    """the command-line arguments that give a valid value to the item (None: the generator has none for the type)"""
    t, name = e['kind'], e['name']
    if t == 'pattern' or t == 'regexp':
        return ['-' + name, rnd.choice(['ACG', 'AT', 'GC'])]
    if t in ('graph', 'xygraph'):
        return ['-' + name, 'none']
    if t == 'features':
        return ['-' + name, 'f.gff']
    if t == 'codon':
        return ['-' + name, 'u.cut']
    if t == 'infile':
        return ['-' + name, 'n.fa']
    if t == 'directory':
        return ['-' + name, 'sub']
    if t in OUTPUTS:
        return ['-' + name, rnd.choice(['stdout', 'o.' + name, 'stdout'])]
    return U.supply(rnd, e)


def items_of(entries):
    return [e for e in U.items_of(entries) if e['name'] not in QUIET]


def load(rnd, prog, real, mutate=None):
    if real:
        return {}, A.structure(prog)
    return A.synth(rnd, prog, p_flip=rnd.choice([0.0, 0.0, 0.0, 0.1]), p_code=0.06, p_prompt=0.3, mutate=mutate)


def quiet_graphs(items, args):
    for e in items:                                      # a graph item that is not given would use the graph device of the machine
        if e['kind'] in ('graph', 'xygraph') and ('-' + e['name']) not in args:
            args += ['-' + e['name'], 'none']


def stdin_of(rnd, replies):
    lines = list(replies)
    r = rnd.random()
    if r < 0.12 and lines:
        lines = lines[:rnd.randrange(len(lines))]        # end of the standard input at a prompt
    elif r < 0.2:
        lines += ['surplus', '7']
    lines = [(' ' + x + ' ' if rnd.random() < 0.04 else x + '\r' if rnd.random() < 0.04 else x) for x in lines]
    text = ''.join(x + '\n' for x in lines)
    if text and rnd.random() < 0.1:
        text = text[:-1]
    return text


def case_replies(rnd, prog, items):
    flags = rnd.choice([[], ['-noauto'], ['-options'], ['-noauto', '-options'], ['-options']])
    options = '-options' in flags
    args = list(flags)
    replies = []
    for e in items:
        need = U.required(e, options)
        if not need:
            if rnd.random() < 0.08 and e['kind'] in NUMBERS:
                args += U.supply(rnd, e) or []
            continue
        if rnd.random() < 0.3:
            s = valid_args(rnd, e)
            if s is not None:
                args += s
                continue
        if e['kind'] in ('graph', 'xygraph') and rnd.random() < 0.5:
            args += ['-' + e['name'], 'none']
            continue
        good = rnd.random() < 0.72
        replies.append(reply(rnd, e, good))
        if not good and rnd.random() < 0.85:
            again = rnd.random() < 0.7
            replies.append(reply(rnd, e, again))
        if e['kind'] in SEQ and rnd.random() < 0.1:
            args.append('-sask')
            replies += [rnd.choice(['', '2', 'start']), rnd.choice(['', '9', 'end', 'x']), rnd.choice(['', 'Y', 'N'])]
    for e in items:
        if e['kind'] in ('graph', 'xygraph') and not U.required(e, options) and ('-' + e['name']) not in args:
            args += ['-' + e['name'], 'none']
    return args, stdin_of(rnd, replies)


def complete_args(rnd, items, options=False, skip=()):
    args = []
    for e in items:
        if e['name'] in skip or not U.required(e, options):
            continue
        s = valid_args(rnd, e)
        if s is not None:
            args += s
    return args


def bad_value(rnd, kind):
    return rnd.choice({'integer': ['x', '1.5', '', '2e2', '--3'], 'float': ['x', '', '1,5', 'e'], 'boolean': ['maybe', '2', 'x'], 'toggle': ['maybe', '2', 'x']}[kind])


def limited(e):
    a = dict(e['attrs'])
    return e['kind'] in ('integer', 'float') and ('minimum' in a or 'maximum' in a)


def case_bad(rnd, prog, items):
    flags = rnd.choice([['-auto'], ['-auto'], ['-auto'], [], ['-noauto']])
    pool = [('-' + e['name'], e['kind']) for e in items if e['kind'] in NUMBERS]
    for e in items:
        pool += [('-' + q, k) for q, k in ASSOC_BAD.get(e['kind'], [])]
    far = [e for e in items if limited(e)]
    args = complete_args(rnd, items)
    for _ in range(rnd.choice([1, 2, 2, 3])):
        if far and rnd.random() < 0.45:
            e = rnd.choice(far)
            # a word longer than every sequence (wordmatch frees a pointer it never set) and a trim window longer than the sequence (trimseq reads the memory around it): not defined in the reference
            if e['name'] == 'wordsize' or (prog, e['name']) == ('trimseq', 'window'):
                value = rnd.choice(['-5', '0'])
            else:
                value = rnd.choice(['-5', '0', '100000', '999999999'] if e['kind'] == 'integer' else ['-5', '0', '100000', '1e9'])
            extra = ['-' + e['name'], value]
        elif pool:
            name, kind = rnd.choice(pool)
            extra = [name + '=' + bad_value(rnd, kind)] if kind in ('boolean', 'toggle') else [name, bad_value(rnd, kind)]
        else:
            break
        args = args + extra if rnd.random() < 0.5 else extra + args
    lists = [e for e in items if e['kind'] in ('list', 'select', 'range', 'matrix', 'matrixf', 'datafile', 'codon', 'infile', 'directory')]
    if lists and rnd.random() < 0.35:
        e = rnd.choice(lists)
        args += ['-' + e['name'], reply(rnd, e, False)]
    quiet_graphs(items, args)
    return flags + args, None


def case_ask(rnd, prog, items):
    inputs = [e for e in items if e['kind'] in SEQ and U.required(e, False)]
    if not inputs:
        return None
    args = complete_args(rnd, items, skip={e['name'] for e in items if e['kind'] in OUTPUTS and rnd.random() < 0.25})
    args += [rnd.choice(['-sask', '-sask', '-sask1', '-sask2'])]
    if rnd.random() < 0.25:
        args += rnd.choice([['-sbegin', '3'], ['-send', '20'], ['-sreverse'], ['-sbegin1', '0'], ['-nosask2']])
    quiet_graphs(items, args)
    replies = []
    for _ in range(len(inputs)):
        for choices in (['', '', '2', '5', 'start', 'START', '-9'], ['', '', '20', 'end', '-2', '999'], ['', '', 'Y', 'N']):
            if rnd.random() < 0.12:
                replies.append(rnd.choice(['x', '1.5', 'maybe']))
            replies.append(rnd.choice(choices))
    replies += [''] * 6
    return args, stdin_of(rnd, replies)


def case_names(rnd, prog, items):
    outputs = [e for e in items if e['kind'] in OUTPUTS and e['kind'] not in ('graph', 'xygraph') and U.required(e, False)]
    if not outputs:
        return None
    args = complete_args(rnd, items, skip={e['name'] for e in outputs})
    stdin = None
    pick = rnd.random()
    first = next((e for e in items if e['kind'] in SEQ), None)
    if pick < 0.2:
        args += ['-stdout']
    elif pick < 0.4 and first is not None:
        args = [a for i, a in enumerate(args) if not (a == '-' + first['name'] or (i and args[i - 1] == '-' + first['name']))]
        args += ['-filter']
        stdin = rnd.choice([U.SUPPLY_FILES[seq_type(first)], U.SUPPLY_FILES[seq_type(first)], ''])
    elif pick < 0.75:
        for q, kinds in (('-odirectory', {'outfile'}), ('-rdirectory', {'report'}), ('-adirectory', {'align'}), ('-osdirectory', {'seqout', 'seqoutall', 'seqoutset'})):
            if any(e['kind'] in kinds for e in outputs):
                args += [q, rnd.choice(['sub', 'sub/', 'nodir', '.'])]
    else:
        args += rnd.choice([['-ofname', 'zz'], ['-osextension', 'q'], ['-osformat', 'embl'], ['-rextension', 'q'], ['-aextension', 'q'], ['-rformat', 'gff'], ['-offormat', 'embl']])
    flags = rnd.choice([['-auto'], ['-auto'], []])
    if not flags:
        stdin = (stdin or '') if stdin is not None else ''.join('\n' for _ in outputs)
    quiet_graphs(items, args)
    return flags + args, stdin


def prosite(rnd, files):
    """made-up entries of PROSITE/prosite.lines: identifier and accession, description, pattern, regular expression"""
    lines = ''
    sites = []
    for n in range(rnd.randint(1, 5)):
        parts = [rnd.sample(AA, rnd.choice([1, 1, 2, 3])) for _ in range(rnd.randint(2, 5))]
        pattern = '-'.join(p[0] if len(p) == 1 else '[' + ''.join(p) + ']' for p in parts) + '.'
        regexp = ''.join(p[0] if len(p) == 1 else '[' + ''.join(p) + ']' for p in parts)
        ident, acc = 'ZZ%s_SITE_%d' % (A.word(rnd).upper()[:6], n), 'ZZ%05d' % rnd.randint(1, 99999)
        lines += '%s %s\n %s\n %s\n^%s\n\n' % (ident, acc, A.word(rnd).capitalize(), pattern, regexp)
        sites.append(''.join(rnd.choice(p) for p in parts))
        if rnd.random() < 0.8:
            files['edata/PROSITE/' + acc] = A.prose(rnd, 3, 30) + '\n'
    files['edata/PROSITE/prosite.lines'] = lines
    return sites


def case_patmatmotifs(rnd, prog, items, files):
    sites = prosite(rnd, files)
    seq = ''
    for _ in range(rnd.randint(1, 4)):
        seq += ''.join(rnd.choice(AA) for _ in range(rnd.randint(2, 30))) + rnd.choice(sites)
    seq += ''.join(rnd.choice(AA) for _ in range(rnd.randint(1, 30)))
    files['q.fa'] = '>q%s made up\n%s\n' % (A.word(rnd), seq)
    flags = rnd.choice([[], ['-noauto'], ['-auto'], ['-options']])
    args = list(flags)
    if '-auto' in flags or rnd.random() < 0.35:
        args += ['-sequence', 'q.fa']
        replies = []
    else:
        replies = ['q.fa']
    if rnd.random() < 0.4:
        args.append('-full')
    if rnd.random() < 0.4:
        args.append('-noprune')
    if '-options' in flags:
        replies += [rnd.choice(['', 'Y', 'N']), rnd.choice(['', 'Y', 'N'])]
    if '-auto' not in flags:
        replies.append(rnd.choice(['', 'out.pm', 'stdout']))
    return args, stdin_of(rnd, replies) if '-auto' not in flags else None


def case_newseq(rnd, prog, items, files):
    flags = rnd.choice([[], ['-noauto'], ['-options'], ['-auto']])
    args = list(flags)
    replies = []
    for e in items:
        if not U.required(e, '-options' in flags):
            continue
        if '-auto' in flags:                             # the items that are not on the command line have no value (a string is empty then)
            if rnd.random() < 0.4:
                args += valid_args(rnd, e) or []
            continue
        if rnd.random() < 0.15:
            args += valid_args(rnd, e) or []
            continue
        if e['kind'] == 'string':
            replies.append(rnd.choice(['', 'ACGTACGT', 'MKT', 'seq1', 'a b', 'ACGT ACGT', '>x', 'acgt1234']))
        elif e['kind'] == 'list':
            replies.append(reply(rnd, e, rnd.random() < 0.8))
        else:
            replies.append(reply(rnd, e, rnd.random() < 0.85))
    return args, stdin_of(rnd, replies) if '-auto' not in flags else None


def case_defaults(rnd, prog, items):
    """every additional item asked, every reply blank: the reply defaults of the items of the program, in the prompts"""
    typed = SEQ | {'infile', 'features', 'string', 'pattern', 'regexp'}
    args = ['-options'] + complete_args(rnd, items, skip={e['name'] for e in items if e['kind'] not in typed})
    quiet_graphs(items, args)
    return args, '\n' * 60


OUTPUT_TYPES = ['outassembly', 'outcodon', 'outcpdb', 'outdata', 'outdiscrete', 'outdistance', 'outfreq', 'outmatrix', 'outmatrixf', 'outobo', 'outproperties', 'outrefseq',
                'outresource', 'outscop', 'outtaxon', 'outtext', 'outtree', 'outurl', 'outvariation', 'outxml']
# the output types whose table has the attributes name and extension (acdSetOutType stops for the others), and the types whose value is a name
NAMED_OUTPUTS = ['outassembly', 'outcodon', 'outobo', 'outrefseq', 'outresource', 'outtaxon', 'outtext', 'outtree', 'outurl', 'outvariation', 'outxml']
PATH_TYPES = ['dirlist', 'filelist', 'outdir']
DATA_TYPES = ['tree', 'distances', 'frequencies', 'discretestates', 'properties']


def case_extra(rnd, prog, items, files):
    """items of the types that no installed ACD file of these programs declares, added to the synthetic one: their standard prompts, reply defaults and replies"""
    text, stdin, added = 'section: zzextra [\n  information: "extra"\n  type: "page"\n]\n', [], []
    types = [rnd.choice(NAMED_OUTPUTS * 3 + PATH_TYPES * 4 + DATA_TYPES * 2 + ['selection'] * 12 + OUTPUT_TYPES + ['scop', 'cpdb']) for _ in range(rnd.randint(2, 5))]
    types.sort(key=lambda t: t not in DATA_TYPES)                    # their blank replies come first: no data of these types is read, and a refused reply of a later item does not move them
    for n, t in enumerate(types):
        name = 'zz' + 'abcde'[n]                                     # the library takes alphabetic names only
        attrs = ['additional: "Y"']
        if rnd.random() < 0.3 or t in DATA_TYPES:                    # no data of these types is read: a blank name must do
            attrs.append('nullok: "Y"')
        if rnd.random() < 0.2:
            # an expression the library cannot evaluate, warned where it is resolved: before the choice to prompt (additional, standard), for the reply, or for the message
            attr = rnd.choice(['additional', 'additional', 'standard', 'information', 'help'])
            attrs = [a for a in attrs if not a.startswith(attr + ':')]
            attrs.append('%s: "@(%s)"' % (attr, rnd.choice(['made', 'no such', '1 ? 2', 'x==', ''])))
            if attr != 'additional' and not any(a.startswith('additional') for a in attrs):
                attrs.append('additional: "Y"')
        if rnd.random() < 0.15 and t in OUTPUT_TYPES:
            attrs.append('nulldefault: "Y"')
        if rnd.random() < 0.2 and t in NAMED_OUTPUTS:
            attrs.append('name: "%s"' % rnd.choice(['made', 'n', 'a b']))
        if rnd.random() < 0.2 and t in NAMED_OUTPUTS:
            attrs.append('extension: "%s"' % rnd.choice(['ex', 'q9']))
        if rnd.random() < 0.2:
            attrs.append('prompt: "Made prompt %d"' % n)
        if t == 'selection':
            attrs.append('values: "alpha;beta;gamma;alfresco"')
            if rnd.random() < 0.4:
                attrs.append('header: "Made choices"')
            if rnd.random() < 0.4:
                attrs.append('maximum: "3"')
            reply = rnd.choice(['', 'beta', 'B', 'al', 'alpha', '2', '4', '9', '*', 'zz', 'alpha,beta', 'gamma,al', 'beta,gamma,alpha,alfresco'])
        elif t in OUTPUT_TYPES:
            reply = rnd.choice(['', '', 'out.%d' % n, 'stdout', 'sub/y.%d' % n])
        elif t in DATA_TYPES:
            reply = ''
        else:
            reply = rnd.choice(['', '', '.', 'sub', 'sub/', 'nosuch', 'nosuch/', 'n.fa'])
        text += '  %s: %s [\n%s  ]\n' % (t, name, ''.join('    %s\n' % a for a in attrs))
        added.append(name)
        stdin += [reply] if rnd.random() < 0.85 or t in DATA_TYPES else [reply, rnd.choice(['', 'sub', 'alpha'])]
    text += 'endsection: zzextra\n'
    key = 'acd/%s.acd' % prog
    files[key] = files[key] + text
    # every item of the program itself is given, so that the replies are those of the added items
    if any(t in DATA_TYPES for t in types):
        stdin = []                                                   # no typed reply may reach an item whose data is not read
    args = rnd.choice([['-options'], ['-options'], ['-options'], ['-options'], ['-auto'], [], ['-help', '-verbose']]) + complete_args(rnd, items)
    quiet_graphs(items, args)
    if '-auto' in args or '-help' in args:
        return args, None
    return args, ''.join(x + '\n' for x in stdin + [''] * 30)


def reorder(prog):
    """a user's ACD file with an input that is no sequence in front of a sequence: acdInFileSave names the outputs after it. featreport: the features first; makenucseq: a sequence behind the codon usage file
    (which does not fix the name); every other program with a sequence input: an added input file in front of it"""
    def mutate(rnd, entries):
        at = next((i for i, e in enumerate(entries) if e['kind'] in SEQ), None)
        if prog == 'featreport':
            entries.insert(at, entries.pop(next(i for i, e in enumerate(entries) if e['kind'] == 'features')))
        elif prog == 'makenucseq':
            for e in entries:
                if e['name'] == 'outseq':
                    e['attrs'] = [(k, v) for k, v in e['attrs'] if k != 'name']
            entries.insert(next(i for i, e in enumerate(entries) if e['kind'] == 'codon') + 1,
                           {'kind': 'sequence', 'name': 'zzsequence', 'attrs': [('standard', 'Y'), ('type', 'any')], 'value': None})
        elif at is not None:
            entries.insert(at, {'kind': 'infile', 'name': 'zzfile', 'attrs': [('standard', 'Y')], 'value': None})
        return entries
    return mutate


def case_order(rnd, prog, items, files):
    """a run of a reordered ACD file (reorder) with no output name given"""
    added = {'featreport': 'features', 'makenucseq': 'zzsequence'}.get(prog, 'zzfile')
    if not any(e['name'] == added for e in items):
        return None
    name = rnd.choice(['My.List.txt', 'in.txt', 'sub/Other_2.dat', 'noext', 'Two.dots.in'])
    given = {'featreport': ['-features', 'g.gff'], 'makenucseq': ['-zzsequence', 'n.fa']}.get(prog, ['-zzfile', name])
    if prog == 'featreport':
        files['g.gff'] = files['f.gff'].replace('seqa', rnd.choice(['Other', 'Reg.Two', 'a_B']))
    elif prog != 'makenucseq':
        files[name] = 'made text\n'
    skip = {e['name'] for e in items if e['kind'] in OUTPUTS and e['kind'] not in ('graph', 'xygraph')} | {added}
    flags = rnd.choice([['-auto'], ['-auto'], [], ['-options']])
    args = flags + complete_args(rnd, items, skip=skip) + given
    quiet_graphs(items, args)
    return args, None if '-auto' in flags else '\n' * 60


CASES = [case_replies, case_bad, case_replies, case_ask, case_names, case_replies, case_bad, case_names]


def make(rnd, i, progs, real, per_program):
    prog = progs[i % len(progs)]
    j = i // len(progs)
    INSTALLED[0] = real
    synth_files, entries = load(rnd, prog, real, reorder(prog) if j == per_program + 2 else None)
    items = items_of(entries)
    files = dict(synth_files)
    files.update(extra_files(rnd))
    extra = {'prog': prog, 'auto': False, 'acdroot': not real}
    if j == per_program + 2:
        got = case_order(rnd, prog, items, files)
        args, stdin = got if got is not None else case_defaults(rnd, prog, items)
        if prog == 'patmatmotifs':                            # the PROSITE data of the row, not those of the installation
            files['q.fa'] = '>qmade\n%s\n' % ''.join(prosite(rnd, files))
            args[args.index('-sequence') + 1] = 'q.fa'
            extra['edata'] = True
    elif j == per_program + 1:
        args, stdin = case_extra(rnd, prog, items, files)
    elif j == per_program:
        args, stdin = case_defaults(rnd, prog, items)
        if prog == 'patmatmotifs':                            # the installed EMBOSS has PROSITE data of its own: the run reads that of the row
            files['q.fa'] = '>qmade\n%s\n' % ''.join(prosite(rnd, files))
            args = ['-options', '-sequence', 'q.fa']
            extra['edata'] = True
    elif prog == 'patmatmotifs' and j % 2 == 0:
        args, stdin = case_patmatmotifs(rnd, prog, items, files)
        extra['edata'] = True
    elif prog == 'newseq' and j % 2 == 0:
        args, stdin = case_newseq(rnd, prog, items, files)
    else:
        got = CASES[(j + (0 if real else 3)) % len(CASES)](rnd, prog, items)
        if got is None:
            got = (case_bad if j % 2 else case_replies)(rnd, prog, items)
        args, stdin = got
    if stdin is not None:
        extra['stdin'] = stdin
    if prog in ('shuffleseq', 'msbar', 'makenucseq', 'makeprotseq'):
        extra['usec'] = rnd.randrange(1000000)
    return args, files, extra


def drop_overwriting(out):
    """a reply or a value can name an input file for an output: the program then truncates the file it reads (not the matter of these rows); such rows are left out"""
    with gzip.open(out, 'rt') as f:
        rows = [json.loads(line) for line in f]
    kept = [r for r in rows if not set(r['outfiles']) & set(r['files'])]
    with gzip.open(out, 'wt') as f:
        for r in kept:
            f.write(json.dumps(r) + '\n')
    print('%d rows kept, %d overwrite an input' % (len(kept), len(rows) - len(kept)))


def run_group(group, family, out, per_program, seed):
    progs = sorted(U.FAMILIES[family])
    real = group == 'acdreal'
    rows = (per_program + (1 if real else 3)) * len(progs)  # one more row for every program: case_defaults; with a synthetic ACD file two more: case_extra, case_order
    sys.argv = [sys.argv[0], out, str(rows), str(seed)]
    L.main(progs[0], lambda rnd, i, gdir: make(rnd, i, progs, real, per_program), rows, seed)
    drop_overwriting(out)
    if real:
        U.hash_streams(out)


if __name__ == '__main__':
    group, family, out = sys.argv[1], sys.argv[2], sys.argv[3]
    if group not in ('acdprompt', 'acdreal'):
        raise SystemExit('the group is acdprompt or acdreal')
    if os.path.isabs(out) or '..' in out.replace('\\', '/').split('/') or out.startswith('~'):
        raise SystemExit('refused: the output path must be relative to the work directory (no absolute path, no .., no ~)')
    run_group(group, family, out, int(sys.argv[4]) if len(sys.argv) > 4 else 5, int(sys.argv[5]) if len(sys.argv) > 5 else 20263001)
