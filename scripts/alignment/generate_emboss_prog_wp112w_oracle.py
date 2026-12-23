#!/usr/bin/env python3
"""B09 WP112w (R15-12n2): the oracle rows of the group acdhelpexpr_<family>: -help of an ACD file whose printed attributes hold $(...) / @(...) expressions, run by the installed program. Every row holds a SYNTHETIC ACD
directory of its own (emboss_acd_synth.py: the structure of the installed ACD file of the program, invented prose; owner decision O-15: no third-party ACD text is committed) with references and functions put into the
attributes the help printer reads (documentation, version number, help, information, prompt, the coded texts, default, expected, valid, the limits, the flags standard / additional / parameter / aligned / maxreads / word,
the list values, the name of a codon table), sometimes with further qualifiers of our own, and is run as `<program> <args>` with EMBOSS_ACDROOT=acd/ (no -auto in front: the arguments are the whole command line), twice,
with the clock shim and the valgrind classification of emboss_prog_oracle_lib.main.

    python3 -I generate_emboss_prog_wp112w_oracle.py <family> <out.jsonl.gz> [rows-per-program] [seed]

The families are those of generate_emboss_prog_wp112u_oracle.py and `emma` (rows of the test project of Seqeron.Genomics.Emboss.ProgressiveAlignment).
"""
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import emboss_acd_synth as A  # noqa: E402
import generate_emboss_prog_wp112u_oracle as U  # noqa: E402

FAMILIES = dict(U.FAMILIES, emma=['emma'])

GENERAL = ['auto', 'stdout', 'filter', 'options', 'debug', 'verbose', 'help', 'warning', 'error', 'fatal', 'die', 'version']
GENERAL_ATTRS = ['', '', '', '', 'default', 'default', 'isdefined', 'type', 'information', 'help', 'prompt', 'standard', 'parameter', 'code', 'zzz', 'def', 'IsDefined', 'p']
ITEM_ATTRS = ['', '', '', '', 'default', 'default', 'information', 'help', 'prompt', 'minimum', 'maximum', 'isdefined', 'standard', 'type', 'parameter', 'length', 'begin', 'protein', 'value', 'knowntype', 'expected', 'valid', 'zzz']
SEQ = ('sequence', 'seqall', 'seqset', 'seqsetall', 'features')


class Row:
    """the items of the ACD file of one row and the references that can be written into them"""

    def __init__(self, rnd, prog, entries):
        self.rnd, self.prog = rnd, prog
        self.items = [e for e in entries if e['kind'] not in U.DATAKINDS and e['kind'] != 'relations']
        self.variables = [e['name'] for e in entries if e['kind'] == 'variable']
        self.relations = [e['name'] for e in entries if e['kind'] == 'relations' and e['name']]
        self.has_seq = any(e['kind'] in SEQ for e in self.items)
        self.assoc = []
        number = 0
        for e in self.items:
            a = dict(e['attrs'])
            par = a.get('parameter', '').lower() in U.TRUE
            number += par
            for q in U.ASSOC.get(e['kind'], []):
                self.assoc.append((q, number if par else 0))

    def reference(self, earlier_only=None):
        """a $(...) reference that -help can resolve"""
        r = self.rnd.random()
        rnd = self.rnd
        if r < 0.30 and self.items:
            e = rnd.choice(self.items)
            name = e['name']
            if rnd.random() < 0.12:                                   # an abbreviation: the one item with the prefix, else the error of the library
                cut = name[:max(1, len(name) - rnd.randint(1, 2))]
                others = [x['name'] for x in self.items if x is not e] + GENERAL + self.variables + ['today', 'acdprotein', self.prog] + [q for q, _ in self.assoc]
                if not any(o.startswith(cut) for o in others):
                    name = cut
            att = rnd.choice(ITEM_ATTRS)
            return '$(%s%s)' % (name, '.' + att if att else '')
        if r < 0.55:
            name = rnd.choice(GENERAL)
            att = rnd.choice(GENERAL_ATTRS)
            return '$(%s%s)' % (name, '.' + att if att else '')
        if r < 0.62:
            return '$(today%s)' % rnd.choice(['', '', '.isdefined', '.default', '.information'])
        if r < 0.70 and self.has_seq:
            return '$(acdprotein%s)' % rnd.choice(['', '', '.isdefined', '.default'])
        if r < 0.82 and self.variables:
            return '$(%s%s)' % (rnd.choice(self.variables), rnd.choice(['', '', '', '.isdefined', '.default', '.']))
        if r < 0.92 and self.assoc:
            q, n = rnd.choice(self.assoc)
            return '$(%s%s%s)' % (q, n if n and rnd.random() < 0.6 else '', rnd.choice(['', '.default', '.information']))
        return rnd.choice(['$(help)', '$(today)', '$(verbose)', '$(auto.default)', '$(warning.default)'])

    def bad_reference(self):
        rnd = self.rnd
        if self.relations and rnd.random() < 0.08:
            return '$(%s)' % rnd.choice(self.relations)            # a relations entry has no default attribute
        return rnd.choice(['$(zzq%s)' % A.word(rnd), '$(ver)', '$(s)', '$(a)', '$(%s)' % self.prog, '$(%s.documentation)' % self.prog, '$(zzq.default)', '$(warning7)', '$(123)' if rnd.random() < 0.2 else '$(e)',
                           '$(today1)', '$(%sq)' % (self.items[0]['name'] if self.items else 'x')])

    def function(self, bad=False):
        rnd = self.rnd
        x, y = self.reference(), self.reference()
        n, m = rnd.randint(-5, 40), rnd.randint(1, 12)
        forms = ['@(%d+%d)' % (n, m), '@(%d - %d)' % (n, m), '@(%d*%d)' % (n, m), '@(%d / %d)' % (n, m), '@(%d.5 / %d)' % (n, m), '@(%d.25+%d)' % (n, m), '@(%s == %s)' % (x, y), '@(%s != %s)' % (x, y),
                 '@(%s ? abc : def)' % x, '@(!%s)' % x, '@(not %s)' % x, '@(%s | N)' % x, '@(%s & Y)' % x, '@(%d > %d)' % (n, m), '@(%d < %d)' % (n, m), '@(abc == ABC)', '@(abc > abd)',
                 '@(%s == {Y | N | %s})' % (x, A.word(rnd)), '@(%s != {No|Yes})' % x, '@(%s = Y:one, N:two, else:three)' % x, '@(file: /a/b/%s.txt)' % A.word(rnd), '@(is: %s)' % x, '@(value: zz%s)' % A.word(rnd),
                 '@(value:%s)' % A.word(rnd), '@($(help) ? @(2+%d) : 0)' % m]
        if rnd.random() < 0.08 or bad:
            forms = ['@(%s)' % A.prose(rnd, 1, 3, 0, 0).replace('(', '').replace(')', '').replace('\\', ''), '@(%s %s)' % (x, y), '@(1 +)', '@($(today) x)']
        return rnd.choice(forms)

    def expr(self):
        return self.function() if self.rnd.random() < 0.3 else self.reference()

    def text(self, lo=1, hi=3, breaks=0.04, bad=False):
        """invented prose with references and functions between the words; sometimes a line break in front of one (the library does not resolve references behind the first line of a text)"""
        rnd = self.rnd
        parts = []
        for _ in range(rnd.randint(lo, hi)):
            if rnd.random() < 0.7:
                parts.append(A.prose(rnd, 1, 6, 0.03, 0.0))
            e = self.expr()
            if rnd.random() < 0.1:
                e = A.word(rnd) + e + A.word(rnd)
            if parts and rnd.random() < breaks:
                parts.append('\\')
            parts.append(e)
        if bad:
            parts.insert(rnd.randrange(len(parts) + 1), self.bad_reference() if rnd.random() < 0.75 else self.function(bad=True))
        if rnd.random() < 0.6:
            parts.append(A.prose(rnd, 1, 5, 0.03, 0.0))
        return ' '.join(parts).replace('"', '').replace("'", '')


def set_attr(e, key, value):
    e['attrs'] = [(k, v) for k, v in e['attrs'] if k != key] + [(key, value)]


def extra_items(row, n):
    """further qualifiers of our own (zx...) with the attributes that the programs of the port do not all have: codon name, maxreads of the query inputs, aligned sets, the string and list attributes"""
    rnd = row.rnd
    out = []
    for i in range(n):
        name = 'zx' + A.word(rnd) + 'q' + 'abcdefgh'[i]
        kind = rnd.choice(['codon', 'codon', 'text', 'url', 'obo', 'taxon', 'xml', 'variation', 'resource', 'seqset', 'seqsetall', 'string', 'string', 'integer', 'float', 'boolean', 'toggle', 'dirlist', 'filelist', 'regexp', 'list',
                           'select', 'range', 'matrix', 'datafile', 'outfile', 'align', 'report', 'featout', 'directory', 'graph', 'seqout', 'sequence'])
        attrs = []
        if kind == 'codon':
            if rnd.random() < 0.85:
                attrs.append(('name', row.expr() if rnd.random() < 0.8 else row.text(1, 2)))
        elif kind in ('text', 'url', 'obo', 'taxon', 'xml', 'variation', 'resource'):
            if rnd.random() < 0.8:
                attrs.append(('maxreads', rnd.choice(['@(1+%d)' % rnd.randint(0, 3), '@(%d - 1)' % rnd.randint(1, 3), '$(sbegin)' if rnd.random() < 0.1 else '1', '2', '@($(help) ? 3 : 1)', '@($(verbose) ? 3 : 0)'])))
        elif kind in ('seqset', 'seqsetall', 'sequence'):
            attrs.append(('type', rnd.choice(['any', 'protein', 'gapdna', 'gapany', '@($(acdprotein)?protein:dna)', '$(today)'])))
            if kind != 'sequence' and rnd.random() < 0.85:
                attrs.append(('aligned', rnd.choice(['$(auto)', '$(verbose)', '$(help)', '$(today.isdefined)', '@(1==1)', '@(%d)' % rnd.randint(0, 3), '@(!$(filter))', '$(warning)', 'Y', 'N',
                                                     '@(1+1)', '$(warning.default)'])))
        elif kind in ('list', 'select') and rnd.random() < 0.95:
            values = '; '.join(('%s:%s' % (k, A.word(rnd))) if kind == 'list' else A.word(rnd) for k in 'ab'[:rnd.randint(1, 2)])
            attrs.append(('values', values if rnd.random() < 0.7 else values + '; z:' + row.reference()))
        out.append({'kind': kind, 'name': name, 'attrs': attrs, 'value': None})
    return out


def edge_item(row):
    """one more qualifier of our own whose attribute stops the library, or is at the edge of what it accepts: the words of a string (ajFatal, silent with -nofatal), a list or selection without values, maxreads and aligned that are
    no number / no boolean, an integer as a boolean"""
    rnd = row.rnd
    kind, attrs = rnd.choice([
        ('string', [('word', rnd.choice(['$(today)', '@(1==1)', '$(verbose)', '$(help)', 'perhaps', 'Y', 'N']))]),
        ('list', []), ('select', []),
        ('text', [('maxreads', rnd.choice(['$(today)', '@(abc)', 'many', '1.5', '@($(help) ? x : 1)', '$(zzq)', '-3', '+4']))]),
        ('seqset', [('type', 'any'), ('aligned', rnd.choice(['$(today)', '@(abc)', 'perhaps', '2', '0', '-1', '$(zzq)', '$(ver)', 'True', 'yes']))]),
        ('codon', [('name', rnd.choice(['$(zzq)', '@(a b c)', '$(today)x$(help)', '@($(help) ? $(verbose) : no)']))])])
    return {'kind': kind, 'name': 'zz' + A.word(rnd) + 'edge', 'attrs': attrs, 'value': None}


def mutate_row(rnd, prog, entries, state):
    """references into the printed attributes of the ACD file of a row"""
    mode = state['mode']
    entries = list(entries)
    if mode == 'prompt':
        row = Row(rnd, prog, entries)
        set_attr(entries[0], 'documentation', prompted_documentation(rnd, row))
        state['row'], state['codes'] = row, {}
        return entries
    if rnd.random() < 0.45:
        probe = Row(rnd, prog, entries)
        entries += extra_items(probe, rnd.randint(1, 4))
    variables = []
    if rnd.random() < 0.4:
        for i in range(rnd.randint(1, 3)):
            variables.append({'kind': 'variable', 'name': 'v' + A.word(rnd) + 'abc'[i], 'attrs': [], 'value': ''})
        entries += variables
    row = Row(rnd, prog, entries)
    for i, v in enumerate(variables):
        later = row.variables
        row.variables = [x['name'] for x in variables[i + 1:]]           # a variable refers to the later ones only: no loop
        v['value'] = row.expr() if rnd.random() < 0.5 else row.text(1, 2, breaks=0.0) if rnd.random() < 0.8 else ''
        row.variables = later
    application = entries[0]
    if rnd.random() < 0.6:
        set_attr(application, 'documentation', row.text(1, rnd.choice([2, 3, 8])))
    if rnd.random() < 0.3:
        set_attr(application, 'versionnumber', rnd.choice([row.reference(), row.function(), 'v' + row.expr(), '@(%d+1)' % rnd.randint(0, 9)]))
    p = rnd.choice([0.25, 0.4, 0.6])
    codes = {}
    for e in row.items:
        a = dict(e['attrs'])
        kind = e['kind']
        if rnd.random() >= p:
            continue
        for _ in range(rnd.choice([1, 1, 2, 3])):
            what = rnd.choice(['help', 'help', 'information', 'prompt', 'default', 'default', 'expected', 'valid', 'limits', 'flags', 'code', 'type'])
            if what in ('help', 'information', 'prompt'):
                for k in ('help', 'information', 'prompt'):
                    e['attrs'] = [(x, v) for x, v in e['attrs'] if x != k or (what, k) in (('prompt', 'information'), ('information', 'prompt'))]
                set_attr(e, what, row.text(1, rnd.choice([1, 2, 4])))
            elif what == 'default':
                if a.get('parameter') in (None, '') or rnd.random() < 0.8:
                    set_attr(e, 'default', row.expr() if rnd.random() < 0.7 else row.text(1, 2, breaks=0.02))
            elif what in ('expected', 'valid'):
                set_attr(e, what, row.text(1, 2, breaks=0.02))
            elif what == 'limits':
                if kind in ('integer', 'float'):
                    keys = ['minimum', 'maximum', 'precision'] if kind == 'float' else ['minimum', 'maximum']
                    for k in rnd.sample(keys, rnd.randint(1, len(keys))):
                        set_attr(e, k, rnd.choice([row.reference(), row.function(), str(rnd.randint(0, 5))]))
                elif kind in ('string', 'regexp', 'pattern'):
                    for k in rnd.sample(['minlength', 'maxlength', 'pattern'], rnd.randint(1, 2)):
                        set_attr(e, k, rnd.choice([row.reference(), row.function(), str(rnd.randint(1, 5))]))
                    if rnd.random() < 0.03 and kind == 'string':
                        set_attr(e, 'word', rnd.choice(['$(today)', '$(help)', '@(1==1)', '$(verbose)', 'Y']))
                elif kind in ('list', 'select'):
                    k = rnd.choice(['value', 'value', 'delimiter', 'codedelimiter'])
                    if k == 'value':
                        old = a.get('value') or a.get('values') or 'a:b'
                        set_attr(e, 'values' if 'values' in a else 'value', old + '; z:' + row.reference() + ' ' + A.word(rnd))
                    elif rnd.random() < 0.3:
                        set_attr(e, k, row.reference())
            elif what == 'flags':
                flag = rnd.choice(['standard', 'additional'])
                value = rnd.choice(['$(help)', '$(auto)', '@($(verbose))', '@(1==1)', '@(!$(help))', row.reference(), row.function()])
                if a.get('parameter', '').lower() in U.TRUE and '$(' not in value:
                    value = rnd.choice(['@(1==1)', '@(1==0)', '@($(value: x))', '@(2-1)'])          # acdProcess reads the flag of a parameter that holds no variable
                set_attr(e, flag, value)
                if rnd.random() < 0.5:
                    e['attrs'] = [(k, v) for k, v in e['attrs'] if k != ('additional' if flag == 'standard' else 'standard')]
            elif what == 'code':
                for k in ('help', 'information', 'prompt'):
                    e['attrs'] = [(x, v) for x, v in e['attrs'] if x != k]
                code = rnd.choice(['ZZALPHA', 'ZZBETA', 'ZZGAMMA', 'HELP' + kind.upper()])
                if not code.startswith('HELP') and kind not in ('list', 'select'):
                    set_attr(e, 'code', code)
                codes[code] = row.text(1, 2, breaks=0.0)
            elif what == 'type' and kind in SEQ[:4]:
                set_attr(e, 'type', rnd.choice(['$(today)', '@($(acdprotein)?protein:dna)', 'gapprotein', '@(protein)']))
    if mode == 'error':
        e = rnd.choice(row.items) if row.items and rnd.random() < 0.85 else application
        r = rnd.random()
        if e is application:
            set_attr(e, rnd.choice(['documentation', 'versionnumber']), row.text(1, 2, bad=True))
        elif r < 0.6:
            set_attr(e, 'help', row.text(1, 2, bad=True))
        elif r < 0.68:
            set_attr(e, rnd.choice(['standard', 'additional']), rnd.choice(['maybe', 'perhaps', 'Z9']))
        elif r < 0.74 and dict(e['attrs']).get('parameter', '').lower() in U.TRUE:
            set_attr(e, 'standard', rnd.choice(['@(nonsense here)', '@(abc)', 'whatever']))
        elif r < 0.80 and e['kind'] in ('seqset', 'seqsetall'):
            e['attrs'] = [(x, v) for x, v in e['attrs'] if x not in ('help', 'information', 'prompt', 'code')]
            set_attr(e, 'aligned', rnd.choice(['$(today)', '@(abc)', 'perhaps', '$(sbegin)']))
        elif r < 0.84 and e['kind'] in ('text', 'url', 'obo', 'taxon', 'xml', 'variation', 'resource'):
            e['attrs'] = [(x, v) for x, v in e['attrs'] if x not in ('help', 'information', 'prompt', 'code')]
            set_attr(e, 'maxreads', rnd.choice(['$(today)', '@(abc)', 'many']))
        elif r < 0.88 and e['kind'] in ('list', 'select'):
            e['attrs'] = [(x, v) for x, v in e['attrs'] if x not in ('value', 'values', 'knowntype')]
        elif r < 0.90 and e['kind'] == 'string':
            set_attr(e, 'word', rnd.choice(['$(today)', '@(1==1)']))
        else:
            set_attr(e, 'information', row.text(1, 2, bad=True))
            e['attrs'] = [(x, v) for x, v in e['attrs'] if x not in ('help', 'code')]
    elif mode == 'divide' and row.items:
        e = rnd.choice(row.items)
        set_attr(e, 'help', 'a @(%d / %s) b' % (rnd.randint(1, 9), rnd.choice(['0', '@(1-1)'])))
    elif mode == 'loop' and row.items:
        e = rnd.choice(row.items)
        set_attr(e, 'default', rnd.choice(['$(%s)', '$(%s.default)', 'a$(%s)']) % e['name'])
        set_attr(e, 'help', 'see $(%s)' % e['name'])
        e['attrs'] = [(x, v) for x, v in e['attrs'] if x != 'parameter']
    if mode == 'edge':
        entries.append(edge_item(row))
    state['codes'] = codes
    state['row'] = row
    return entries


def help_args(rnd, row, j):
    fixed = [['-help'], ['-help', '-verbose'], ['-auto', '-help'], ['-help', '-auto', '-verbose']]
    if j < len(fixed):
        args = list(fixed[j])
    else:
        args = ['-help']
        if rnd.random() < 0.35:
            args.append('-verbose')
        if rnd.random() < 0.2:
            args.insert(0, '-auto')
        for flag, prob in (('-filter', 0.08), ('-stdout', 0.08), ('-options', 0.08), ('-nowarning', 0.08), ('-noerror', 0.02), ('-nodie', 0.02), ('-nofatal', 0.02), ('-warning', 0.03)):
            if rnd.random() < prob:
                args.insert(rnd.randrange(len(args) + 1), flag)
    # the values of the command line are the defaults the help shows and the references take
    if j >= 2 and row.items:
        for e in rnd.sample(row.items, min(len(row.items), rnd.randint(0, 3))):
            if e['name'].startswith('zx') and rnd.random() < 0.5:
                continue
            q = U.qualifier_args(rnd, e)
            if rnd.random() < 0.15 and len(q) == 2 and e['kind'] not in ('boolean', 'toggle'):
                q = [q[0], rnd.choice(['$(today)', '$(help)', 'x$(verbose)y', '@(1+2)', ''])]
            args = q + args if rnd.random() < 0.5 else args + q
        if rnd.random() < 0.05:
            args.insert(0, rnd.choice(['n.fa', 'in.txt']))
    return args


def prompted_documentation(rnd, row):
    """the documentation of a run without -auto and -help: acdSetAppl resolves it (every general qualifier has its value, no item has: a reference to one is an error), then the first prompt meets the end of the standard input.
    It refers to general qualifiers and functions of them; the rest of the file stays as synthesised (the expressions of the prompts are the rows R15-12o2 / R15-12t3)"""
    general = ['$(%s%s)' % (rnd.choice(GENERAL), rnd.choice(['', '.default', '.isdefined', '.information'])) for _ in range(rnd.randint(1, 4))]
    general += ['$(today)', '@($(help) ? a : b)', '@(1+%d)' % rnd.randint(0, 9), '$(acdprotein.isdefined)']
    if rnd.random() < 0.15:
        general.append(rnd.choice(['$(zzq%s)' % A.word(rnd)] + ['$(%s)' % e['name'] for e in row.items[:3]]))
    return ' '.join(A.word(rnd) + ' ' + rnd.choice(general) for _ in range(rnd.randint(1, 4)))


def gen(rnd, i, gdir, progs, per_program):
    prog = progs[i % len(progs)]
    j = i // len(progs)
    state = {}
    r = rnd.random()
    state['mode'] = 'error' if r < 0.13 else 'divide' if r < 0.136 else 'loop' if r < 0.142 else 'edge' if r < 0.21 else 'text'
    if j >= 4 and rnd.random() < 0.06:
        state['mode'] = 'prompt'
    files, entries = A.synth(rnd, prog, p_flip=rnd.choice([0.0, 0.0, 0.05]), p_code=0.03, mutate=lambda rnd, entries: mutate_row(rnd, prog, entries, state))
    codes = files['acd/codes.english'].split('\n')
    for code, text in state['codes'].items():
        codes = [c for c in codes if not c.startswith(code + ' ')] + ['%s "%s"' % (code, text.replace('\\', ''))]
    files['acd/codes.english'] = '\n'.join(codes) + '\n'
    args = help_args(rnd, state['row'], j)
    if state['mode'] == 'edge':
        args = args + [f for f, prob in (('-nofatal', 0.25), ('-noerror', 0.1), ('-nodie', 0.05)) if rnd.random() < prob and f not in args]
    if state['mode'] == 'prompt':
        args = rnd.choice([[], ['-noauto'], ['-options']])
    return args, files, {'prog': prog, 'auto': False, 'acdroot': True, 'vg': True, 'sigfpe': True}


if __name__ == '__main__':
    family, out = sys.argv[1], sys.argv[2]
    if os.path.isabs(out) or '..' in out.replace('\\', '/').split('/') or out.startswith('~'):
        raise SystemExit('refused: the output path must be relative to the work directory (no absolute path, no .., no ~)')
    per_program = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 20261222
    progs = sorted(FAMILIES[family])
    sys.argv = [sys.argv[0], out, str(per_program * len(progs)), str(seed)]
    L.enable_unbounded()
    L.main(progs[0], lambda rnd, i, gdir: gen(rnd, i, gdir, progs, per_program), per_program * len(progs), seed)
