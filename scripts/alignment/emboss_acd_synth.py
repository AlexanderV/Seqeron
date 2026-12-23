#!/usr/bin/env python3
"""B09 WP112u (owner decision O-15): synthetic ACD files for the oracle rows of -help, the prompts and the attribute values.

The ACD files of the installed EMBOSS 6.6.0 (acd/<program>.acd) are third-party text and are NOT committed. A row of the oracle sets holds instead an ACD file of its own that this module writes at generation time:
the STRUCTURE of the installed file of the program (the items, their types and names, the data attributes: defaults, minimum, maximum, precision, parameter numbers, list values, expressions) is kept, the PROSE
(information, help, prompt, expected, valid, documentation, comment, relations, groups, the descriptions of the values of a list, the values of a selection, the headers of the menus, the titles of the graphs) is replaced by invented text of our own, the layout is varied (comments, quotes, one line or
many) and the flags that decide which block of -help an item is in (standard, additional) are varied. The installed file is only read, at generation time, from the installation (default /usr/share/EMBOSS/acd/).

    synth(rnd, program, options) -> {'acd/<program>.acd': text, 'acd/codes.english': text, 'acd/knowntypes.standard': text}
"""
import os
import random
import re

ACD_DIR = os.environ.get('EMBOSS_ACD_INSTALLED', '/usr/share/EMBOSS/acd')

SYL = ['zor', 'vel', 'quin', 'mar', 'tok', 'bel', 'nur', 'plex', 'dra', 'fim', 'lo', 'sar', 'ket', 'umb', 'wyn', 'ox', 'ria', 'gan', 'pho', 'tri', 'sul', 'cae', 'hob', 'yar', 'ned', 'ivo', 'jun', 'ald', 'esk', 'ut']
PUNCT = ['', '', '', '.', ',', ';', ':', ')', '?', '!']


def word(rnd):
    return ''.join(rnd.choice(SYL) for _ in range(rnd.randint(1, 4)))


def prose(rnd, lo=2, hi=12, long_word=0.04, breaks=0.02):
    """invented text: words of syllables, sometimes with digits, a bracketed word, a very long word (wraps in the middle of it) or the line break ` \\ ` of ACD texts"""
    n = rnd.randint(lo, hi)
    out = []
    for i in range(n):
        w = word(rnd)
        r = rnd.random()
        if r < long_word:
            w = ''.join(word(rnd) for _ in range(rnd.randint(8, 14)))
        elif r < 0.12:
            w += str(rnd.randint(0, 99))
        elif r < 0.17:
            w = '(' + w
            w += ')'
        elif r < 0.2:
            w = w.upper()
        elif r < 0.23:
            w = w + '-' + word(rnd)
        if i and rnd.random() < breaks:
            out.append('\\')
        if rnd.random() < 0.08:
            w += rnd.choice(PUNCT)
        out.append(w)
    s = ' '.join(out)
    if rnd.random() < 0.5:
        s = s[:1].upper() + s[1:]
    if s.endswith('\\'):
        s = s[:-1].rstrip()
    return s


def tokenize(text):
    words = []
    for line in text.split('\n'):
        i = line.find('#')
        if i >= 0:
            line = line[:i]
        words += line.split()
    return words


def read_value(words, i):
    w = words[i]
    if w[0] in '"\'':
        q = w[0]
        if len(w) > 1 and w.endswith(q):
            return w[1:-1], i + 1
        parts = [w]
        j = i + 1
        while not words[j].endswith(q):
            parts.append(words[j])
            j += 1
        parts.append(words[j])
        return ' '.join(parts)[1:-1], j + 1
    return w, i + 1


def parse(text):
    """-> list of entries {'kind': 'application' | type | 'section' | 'endsection' | 'variable', 'name', 'attrs': [(k, v)], 'value'}"""
    words = tokenize(text)
    entries = []
    i = 0
    while i < len(words):
        kind = words[i]
        assert kind.endswith(':'), (kind, i)
        kind = kind[:-1]
        name = words[i + 1]
        i += 2
        e = {'kind': kind, 'name': name, 'attrs': [], 'value': None}
        if kind == 'variable':
            e['value'], i = read_value(words, i)
        elif kind == 'endsection':
            pass
        else:
            assert words[i] == '[', (kind, name, words[i])
            i += 1
            while words[i] != ']':
                k = words[i]
                assert k.endswith(':'), (kind, name, k)
                v, i = read_value(words, i + 1)
                e['attrs'].append((k[:-1], v))
            i += 1
        entries.append(e)
    return entries


PROSE_ATTRS = {'information', 'help', 'prompt', 'expected', 'valid', 'documentation', 'comment', 'relations', 'groups', 'keywords', 'code'}


def quote(rnd, v):
    if '"' in v:
        return "'" + v + "'"
    if "'" in v:
        return '"' + v + '"'
    if re.fullmatch(r'[A-Za-z0-9_.+-]+', v) and rnd.random() < 0.5:
        return v
    return '"' + v + '"'


def invented_name(rnd):
    """one invented word or a few, without the punctuation that separates the values of a list"""
    return ' '.join(word(rnd) for _ in range(rnd.randint(1, 3)))


def retext_values(rnd, v, delimiter, codedelimiter, select):
    """the values of a list or selection ("1:Standard; 2:Vertebrate" of a list: the codes are data, the descriptions are prose and replaced; the values of a selection are prose as a whole) -> (text, {old value: new value})"""
    out, renamed = [], {}
    for part in v.split(delimiter):
        part = part.strip()
        if not part:
            continue
        if not select and codedelimiter in part:
            code = part.partition(codedelimiter)[0].strip()
            out.append(code + codedelimiter + invented_name(rnd))
        else:
            new = renamed.setdefault(part, invented_name(rnd))
            out.append(new)
    return (delimiter + ' ').join(out), renamed


def retext_keeping_references(rnd, v):
    """a title of a graph: the references $(...) are data, the words between them are replaced"""
    pieces = re.split(r'(\$\([A-Za-z0-9_.]+\))', v)
    return ''.join(p if p.startswith('$(') else (' ' + invented_name(rnd) + ' ' if p.strip() else p) for p in pieces).strip()


TITLE_ATTRS = ('header', 'gtitle', 'gdesc', 'gxtitle', 'gytitle')


def own_random(name, attribute, value):
    """the generator of the text that replaces one value of the installed file: of its own, so that the rows drawn from the generator of the row are the same whatever is replaced"""
    return random.Random('%s\0%s\0%s' % (name, attribute, value))


def synth_entries(rnd, entries, opt):
    """the entries with the prose replaced"""
    p_help = opt.get('p_help', 0.35)
    p_info = opt.get('p_info', 0.9)
    p_prompt = opt.get('p_prompt', 0.2)
    p_expected = opt.get('p_expected', 0.12)
    p_valid = opt.get('p_valid', 0.1)
    p_flip = opt.get('p_flip', 0.0)
    p_code = opt.get('p_code', 0.0)
    out = []
    for e in entries:
        e = {'kind': e['kind'], 'name': e['name'], 'attrs': list(e['attrs']), 'value': e['value']}
        if e['kind'] in ('variable', 'endsection'):
            out.append(e)
            continue
        attrs = []
        have = {k for k, _ in e['attrs']}
        renamed = {}
        for k, v in e['attrs']:
            if k in ('relations', 'groups', 'keywords', 'comment'):
                if k == 'groups':
                    attrs.append((k, 'Synthetic:' + word(rnd)))
                elif rnd.random() < 0.5:
                    attrs.append((k, prose(rnd, 1, 5)))
                continue
            if k == 'code':
                continue
            if k == 'documentation':
                attrs.append((k, prose(rnd, 3, rnd.choice([8, 30, 60]), 0.03, 0.02)))
            elif k in ('information', 'help', 'prompt', 'expected', 'valid'):
                continue                                             # decided below
            elif k in ('value', 'values') and e['kind'] in ('list', 'select'):
                data = dict(e['attrs'])
                text, renamed = retext_values(own_random(e['name'], k, v), v, (data.get('delimiter') or ';')[:1], (data.get('codedelimiter') or ':')[:1], e['kind'] == 'select')
                attrs.append((k, text))
            elif k in TITLE_ATTRS:
                attrs.append((k, retext_keeping_references(own_random(e['name'], k, v), v)))
            else:
                attrs.append((k, v))
        if e['kind'] == 'application':
            if rnd.random() < 0.25 and 'versionnumber' not in have:
                attrs.append(('versionnumber', '%d.%d' % (rnd.randint(0, 9), rnd.randint(0, 9))))
            if 'documentation' not in have or rnd.random() < 0.04:
                attrs = [(k, v) for k, v in attrs if k != 'documentation']
        elif e['kind'] == 'section':
            if 'information' in have:
                attrs.append(('information', prose(rnd, 1, 4)))
        else:
            def add(k, text):
                attrs.append((k, text))
            if rnd.random() < p_info and ('information' in have or rnd.random() < 0.5):
                add('information', prose(rnd, 2, 8))
            if rnd.random() < p_help or ('help' in have and rnd.random() < 0.3):
                add('help', prose(rnd, 3, rnd.choice([10, 25, 50]), 0.06, 0.05))
            if rnd.random() < p_prompt or ('prompt' in have and rnd.random() < 0.5):
                add('prompt', prose(rnd, 2, 6))
            if rnd.random() < p_expected or 'expected' in have:
                add('expected', prose(rnd, 1, 5, 0.02, 0.0))
            if rnd.random() < p_valid or 'valid' in have:
                add('valid', prose(rnd, 2, 8))
            if rnd.random() < p_code and e['kind'] != 'list':           # `code` is an attribute of the type list itself: a duplicate (an error of the ACD file)
                add('code', rnd.choice(['ZZALPHA', 'zzbeta', 'ZZGAMMA']))
            if p_flip and e['kind'] not in ('relations',):
                for flag in ('standard', 'additional'):
                    if rnd.random() < p_flip:
                        attrs = [(k, v) for k, v in attrs if k != flag]
                        attrs.append((flag, rnd.choice(['Y', 'N', 'Y', 'yes', 'no', 'true', 'false', '1', '0'])))
        if renamed and e['kind'] == 'select':
            attrs = [(k, renamed.get(v, v) if k == 'default' else v) for k, v in attrs]
        if opt.get('shuffle'):
            rnd.shuffle(attrs)
        e['attrs'] = attrs
        out.append(e)
    return out


def emit(rnd, entries, program):
    lines = ['# synthetic ACD file of the program %s (B09 WP112u): invented text, structure of an installed file' % program]
    inline = rnd.random() < 0.25
    for e in entries:
        if rnd.random() < 0.15:
            lines.append('# ' + prose(rnd, 2, 6, 0, 0))
        if e['kind'] == 'variable':
            lines.append('variable: %s %s' % (e['name'], quote(rnd, e['value'])))
        elif e['kind'] == 'endsection':
            lines.append('endsection: %s' % e['name'])
        else:
            if inline and rnd.random() < 0.8:
                lines.append('%s: %s [ %s ]' % (e['kind'], e['name'], ' '.join('%s: %s' % (k, quote(rnd, v)) for k, v in e['attrs'])))
            else:
                ind = rnd.choice(['  ', '    ', '\t'])
                lines.append('%s: %s [' % (e['kind'], e['name']))
                for k, v in e['attrs']:
                    lines.append('%s%s: %s' % (ind, k, quote(rnd, v)))
                lines.append(']')
        if rnd.random() < 0.3:
            lines.append('')
    return '\n'.join(lines) + '\n'


CODES = ['DEFALIGN', 'DEFREPORT', 'DEFINTEGER', 'DEFFLOAT', 'DEFBOOL', 'DEFDIRECTORY', 'DEFOUTFILE', 'DEFFEATOUT', 'DEFSEQOUT', 'DEFSEQOUTSET', 'DEFSEQOUTALL', 'DEFSEQUENCE', 'DEFSEQSET', 'DEFSEQALL', 'DEFSTRING',
         'DEFGRAPH', 'DEFXYGRAPH', 'DEFRANGE', 'HELPDIRECTORY', 'HELPOUTFILE', 'HELPALIGN', 'HELPREPORT', 'HELPFEATOUT', 'HELPSEQOUT', 'HELPSEQOUTSET', 'HELPSEQOUTALL', 'HELPSEQUENCE', 'HELPSEQSET', 'HELPSEQALL',
         'HELPGRAPH', 'HELPXYGRAPH', 'HELPCODON', 'HELPOUTCODON', 'HELPOBO', 'HELPOUTOBO', 'HELPRESOURCE', 'HELPOUTRESOURCE', 'GAP', 'GAPEXT', 'CIAO', 'ZZALPHA', 'ZZBETA', 'ZZGAMMA']


def codes_file(rnd):
    lines = ['# synthetic coded prompts and help texts (B09 WP112u): invented text']
    for c in CODES:
        if rnd.random() < 0.1:
            lines.append('# ' + prose(rnd, 2, 5, 0, 0))
        lines.append('%-14s "%s"' % (c, prose(rnd, 1, 7, 0.02, 0.0)))
    return '\n'.join(lines) + '\n'


def knowntypes_file(rnd, names, installed):
    lines = ['# synthetic table of known types (B09 WP112u): the names used by the synthetic ACD files']
    for n in sorted(names):
        lines.append('%s | %s | | %s' % (n, installed.get(n, 'file'), prose(rnd, 1, 3, 0, 0)))
    return '\n'.join(lines) + '\n'


_installed_types = None


def installed_knowntypes():
    global _installed_types
    if _installed_types is None:
        _installed_types = {}
        with open(os.path.join(ACD_DIR, 'knowntypes.standard'), errors='replace') as fh:
            for line in fh:
                if line.startswith('#') or '|' not in line:
                    continue
                f = [x.strip() for x in line.split('|')]
                _installed_types[f[0]] = f[1]
    return _installed_types


def structure(program):
    return parse(open(os.path.join(ACD_DIR, program + '.acd'), errors='replace').read())


def synth(rnd, program, **opt):
    """the files of a row: the synthetic ACD file of the program and the two files the library reads next to it"""
    entries = synth_entries(rnd, structure(program), opt)
    if opt.get('mutate'):
        entries = opt['mutate'](rnd, entries)         # the generator of a group puts its own references into the attributes
    known = {v for e in entries for k, v in e['attrs'] if k == 'knowntype'}
    return {'acd/%s.acd' % program: emit(rnd, entries, program), 'acd/codes.english': codes_file(rnd), 'acd/knowntypes.standard': knowntypes_file(rnd, known, installed_knowntypes())}, entries
