#!/usr/bin/env python3
"""B09 WP112u (F478 - F480): the oracle rows of the groups acdhelp_<family> (-help), acdprompt_<family> (-noauto, -options, a missing required parameter with an empty or given standard input) and
acdattr_<family> (the attribute values of the ACD files) over the programs of a family of the port. Every row holds a SYNTHETIC ACD directory of its own (emboss_acd_synth.py: the structure of the installed ACD file of the program,
invented prose; owner decision O-15: no third-party ACD text is committed) and is run as `<program> <args>` with EMBOSS_ACDROOT=acd/ (no -auto in front: the arguments are the whole command line), twice, with the clock shim
and (valgrind classification of the runs that read input) by emboss_prog_oracle_lib.main.

    python3 -I generate_emboss_prog_wp112u_oracle.py <group> <family> <out.jsonl.gz> [rows-per-program] [seed]
"""
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import emboss_acd_synth as A  # noqa: E402

FAMILIES = {
 "regexp": [
  "dreg",
  "preg"
 ],
 "repeats": [
  "dotpath",
  "dottup",
  "einverted",
  "equicktandem",
  "etandem",
  "palindrome",
  "polydot",
  "seqmatchall",
  "wordmatch"
 ],
 "motifs": [
  "consambig",
  "fuzznuc",
  "fuzzpro",
  "fuzztran",
  "marscan",
  "patmatdb",
  "patmatmotifs",
  "prosextract",
  "showseq",
  "tfscan",
  "vectorstrip"
 ],
 "featuretools": [
  "coderet",
  "extractfeat",
  "featreport",
  "maskfeat",
  "showfeat",
  "twofeat"
 ],
 "pairwise": [
  "aligncopy",
  "aligncopypair",
  "cons",
  "diffseq",
  "distmat",
  "dotmatcher",
  "est2genome",
  "infoalign",
  "matcher",
  "megamerger",
  "merger",
  "needle",
  "needleall",
  "plotcon",
  "prettyplot",
  "profit",
  "prophecy",
  "prophet",
  "stretcher",
  "supermatcher",
  "tranalign",
  "water",
  "wordfinder"
 ],
 "sequenceformats": [
  "cutseq",
  "dbtell",
  "degapseq",
  "descseq",
  "drfinddata",
  "entret",
  "extractalign",
  "extractseq",
  "infoseq",
  "listor",
  "makenucseq",
  "makeprotseq",
  "maskambignuc",
  "maskambigprot",
  "maskseq",
  "msbar",
  "newseq",
  "noreturn",
  "nospace",
  "notab",
  "notseq",
  "nthseq",
  "nthseqset",
  "pasteseq",
  "prettyseq",
  "revseq",
  "seqcount",
  "seqret",
  "seqretsetall",
  "seqretsplit",
  "seqxref",
  "showdb",
  "showorf",
  "shuffleseq",
  "sizeseq",
  "skipseq",
  "splitsource",
  "splitter",
  "transeq",
  "trimest",
  "trimseq",
  "trimspace",
  "union",
  "wordcount",
  "yank"
 ],
 "orf": [
  "checktrans",
  "getorf",
  "plotorf",
  "sixpack",
  "tcode"
 ]
}

ASSOC = {'sequence': ['sformat', 'sbegin', 'send', 'sreverse', 'slower'], 'seqall': ['sformat', 'sbegin', 'send', 'sreverse', 'supper'], 'seqset': ['sformat', 'sbegin', 'send'],
         'seqsetall': ['sformat', 'sbegin'], 'align': ['aformat', 'aextension', 'awidth'], 'report': ['rformat', 'rextension', 'rmaxall'], 'seqout': ['osformat', 'ossingle', 'osextension'],
         'seqoutall': ['osformat', 'ossingle'], 'seqoutset': ['osformat'], 'featout': ['offormat', 'ofname'], 'outfile': [], 'infile': [], 'range': []}
VALUES = {'sformat': 'fasta', 'sbegin': '2', 'send': '15', 'aformat': 'fasta', 'rformat': 'gff', 'osformat': 'fasta', 'offormat': 'gff', 'awidth': '40', 'ossingle': 'Y', 'rmaxall': '5', 'aextension': 'ali',
          'rextension': 'rep', 'osextension': 'seq', 'ofname': 'feat', 'sreverse': 'Y', 'slower': 'Y', 'supper': 'Y'}
DATAKINDS = ('application', 'section', 'endsection', 'variable')


def items_of(entries):
    return [e for e in entries if e['kind'] not in DATAKINDS]


def value_of(rnd, e):
    t, a = e['kind'], dict(e['attrs'])
    if t == 'integer':
        return str(rnd.randint(-3, 120))
    if t == 'float':
        return '%.2f' % rnd.uniform(0, 50)
    if t == 'list':
        first = a.get('value', 'x').split(';')[0].split(':')[0].strip()
        return first or 'x'
    if t in ('sequence', 'seqall', 'seqset', 'seqsetall', 'infile', 'datafile', 'features', 'matrix', 'matrixf', 'codon'):
        return rnd.choice(['in.fa', 'a.fasta', 'x.txt', 'EBLOSUM62'])
    if t in ('range', 'array', 'pattern', 'string', 'directory', 'graph', 'xygraph'):
        return rnd.choice(['1-5', '3', 'abc', 'ATGC', 'ps', 'png'])
    return rnd.choice(['out.txt', 'stdout', 'o.out'])


def qualifier_args(rnd, e, with_assoc=True):
    name, t = e['name'], e['kind']
    if t in ('boolean', 'toggle'):
        return rnd.choice([['-' + name], ['-no' + name], ['-%s=%s' % (name, rnd.choice('YN'))], ['-%s' % name, rnd.choice(['Y', 'N'])]])
    if with_assoc and ASSOC.get(t) and rnd.random() < 0.4:
        q = rnd.choice(ASSOC[t])
        return ['-' + q, VALUES[q]]
    return ['-' + name, value_of(rnd, e)]


def random_qualifiers(rnd, entries, lo=1, hi=3):
    items = items_of(entries)
    args = []
    for e in rnd.sample(items, min(len(items), rnd.randint(lo, hi))):
        args += qualifier_args(rnd, e)
    return args


def help_args(rnd, entries, j):
    base = [['-help'], ['-help', '-verbose'], ['-auto', '-help'], ['-verbose', '-help', '-auto'], ['-help', '-nohelp'] if False else ['-help', '-auto', '-verbose']][j] if j < 5 else None
    if base is not None:
        return base
    args = random_qualifiers(rnd, entries)
    args = args + ['-help'] if rnd.random() < 0.5 else ['-help'] + args
    if rnd.random() < 0.25:
        args.append('-verbose')
    if rnd.random() < 0.2:
        args.insert(0, '-auto')
    return args


def gen_help(rnd, i, gdir, progs):
    prog = progs[i % len(progs)]
    j = i // len(progs)
    files, entries = A.synth(rnd, prog, p_flip=rnd.choice([0.0, 0.0, 0.1, 0.25]), p_code=0.08)
    return help_args(rnd, entries, j), files, {'prog': prog, 'auto': False, 'acdroot': True}


TRUE = ('y', 'yes', 'true', '1')
SUPPLY_FILES = {'n.fa': '>seqa first\nACGTACGTAGCTAGCTAGCATCGATCGATCGATCGACTAGCTAGCTAGCATGCATCGATGCATCGATCGA\n>seqb\nATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG\n',
                'p.fa': '>prota first\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV\n>protb\nMGSSHHHHHHSSGLVPRGSHMASMTGGQQMGRGS\n'}
REPLY_OK = {'integer', 'float', 'boolean', 'toggle', 'string', 'list', 'select', 'range', 'pattern', 'sequence', 'seqall', 'seqset', 'seqsetall', 'infile', 'features', 'outfile', 'seqout', 'seqoutall', 'seqoutset', 'align', 'report', 'featout', 'directory', 'codon', 'graph', 'xygraph'}
INPUT_SEQ = {'sequence', 'seqall', 'seqset', 'seqsetall'}
OUTPUT_NAMED = {'outfile', 'seqout', 'seqoutall', 'seqoutset', 'align', 'report', 'featout'}
NEEDS_DATA = {'patmatmotifs', 'newseq', 'shuffleseq'}              # patmatmotifs reads the PROSITE data of the installation; newseq with an unset -name (row WP112w); shuffleseq writes a random order (not repeatable)
OUTPUT_ALL = OUTPUT_NAMED | {'align', 'report', 'featout', 'graph', 'xygraph'}


def is_true(v):
    return v is not None and v.strip().lower() in TRUE


def required(e, options):
    a = dict(e['attrs'])
    std = a.get('standard')
    if (std is None or std == '') and a.get('parameter') not in (None, '') and '$(' not in a.get('standard', ''):
        std = 'Y'
    if std not in (None, ''):
        return is_true(std)
    add = a.get('additional')
    return bool(options and add and is_true(add))


def seq_file(e):
    t = dict(e['attrs']).get('type', '').lower()
    if t.startswith('@(') and '?' in t and ':' in t:
        t = t.rsplit(':', 1)[1]                      # acdprotein is false: the second alternative
    return 'p.fa' if 'prot' in t else 'n.fa'


def supply(rnd, e):
    """the command-line arguments that give a valid value to an item, or None when the generator does not supply this type"""
    t, name, a = e['kind'], e['name'], dict(e['attrs'])
    if t in INPUT_SEQ:
        return ['-' + name, seq_file(e)]
    if t in ('integer', 'float') and '$(' in a.get('minimum', '') + a.get('maximum', ''):
        return None                                  # a value out of the limits of an expression: the range warnings of the items (row WP112w)
    if t == 'integer':
        d = a.get('default', '')
        v = int(d) if d.lstrip('-').isdigit() else 1
        for key, pick in (('minimum', max), ('maximum', min)):
            lim = a.get(key, '')
            if lim.lstrip('-').isdigit():
                v = pick(v, int(lim))
        return ['-' + name, str(v)]
    if t == 'float':
        d = a.get('default', '')
        try:
            v = float(d)
        except ValueError:
            v = 1.5
        for key, pick in (('minimum', max), ('maximum', min)):
            try:
                v = pick(v, float(a.get(key, '')))
            except ValueError:
                pass
        return ['-' + name, repr(v)]
    if t in ('boolean', 'toggle'):
        return [rnd.choice(['-' + name, '-no' + name])]
    if t == 'string':
        d = a.get('default', '')
        if '$(' in d or '@(' in d or a.get('pattern'):
            return None
        v = d if d else 'abc'
        lo, hi = a.get('minlength', ''), a.get('maxlength', '')
        if len(v) < (int(lo) if lo.isdigit() else 0):
            v = 'a' * int(lo)
        if hi.isdigit() and len(v) > int(hi):
            v = v[:int(hi)]
        return ['-' + name, v] if v else None
    if t in ('list', 'select'):
        first = (a.get('values') or a.get('value') or '').split(a.get('delimiter') or ';')[0].split(a.get('codedelimiter') or ':')[0].strip()
        return ['-' + name, first] if first and '$(' not in first else None
    if t == 'range':
        return ['-' + name, '1-5']
    if t == 'pattern':
        return None
    return None


def gen_prompt(rnd, i, gdir, progs, real=False):
    prog = progs[i % len(progs)]
    j = i // len(progs)
    if real:
        files, entries = {}, A.structure(prog)           # the installed ACD file of the reference program (owner decision O-15: its prose is not stored)
    else:
        files, entries = A.synth(rnd, prog, p_flip=rnd.choice([0.0, 0.0, 0.1, 0.25]), p_code=0.08, p_prompt=0.35)
    items = items_of(entries)
    flags = [[], ['-noauto'], ['-options'], ['-noauto', '-options']][j] if j < 4 else rnd.choice([[], ['-noauto'], ['-options'], ['-noauto', '-options'], ['-options']])
    options = '-options' in flags
    args = list(flags)
    given_inputs = 0
    if j >= 4:
        want_complete = j >= 6
        target = None
        for e in items:
            if e['name'] in ('auto', 'stdout', 'filter'):
                continue
            if not required(e, options):
                if rnd.random() < 0.2 and e['kind'] in ('boolean', 'integer', 'float'):
                    s = supply(rnd, e)
                    args += s or []
                continue
            if want_complete or rnd.random() < 0.6:
                s = supply(rnd, e)
                if s is not None:
                    args += s
                    given_inputs += e['kind'] in INPUT_SEQ
                    continue
                if e['kind'] in OUTPUT_ALL and want_complete:
                    args += ['-' + e['name'], 'none' if e['kind'] in ('graph', 'xygraph') else e['name'] + '.out' if e['kind'] == 'featout' else 'stdout']
                    continue
            target = e
            break
        if target is None:
            for e in items:                          # the program runs: a graph item that is not given would use the graph device of the machine
                if e['kind'] in ('graph', 'xygraph') and ('-' + e['name']) not in args:
                    args += ['-' + e['name'], 'none']
        if target is not None and (target['kind'] not in REPLY_OK or (target['kind'] in OUTPUT_NAMED and given_inputs)):
            args = list(flags)                      # a prompt of a type whose reply default the port does not make: the first prompt of the program instead
        if target is None and prog in NEEDS_DATA:
            args = list(flags)                       # the program reads a data file of the installation (the port does not have it): the first prompt instead
        for f, text in SUPPLY_FILES.items():
            files[f] = text
    return args, files, {'prog': prog, 'auto': False, 'acdroot': not real}


def gen_real(rnd, i, gdir, progs):
    """the installed ACD file of the reference program (owner decision O-15: the rows store the hash and the length of the error stream, not its text): -help and the prompts"""
    j = i // len(progs)
    if j < 2:
        return [['-help'], ['-help', '-verbose']][j], {}, {'prog': progs[i % len(progs)], 'auto': False, 'acdroot': False}
    return gen_prompt(rnd, i, gdir, progs, real=True)


SRC_KINDS = {'boolean', 'toggle', 'integer', 'float', 'string', 'list'}
SEQ_ATTRS = ['', '', 'begin', 'end', 'length', 'protein', 'nucleic', 'name', 'usa', 'default', 'isdefined', 'type']
GENERAL = {'auto', 'stdout', 'filter', 'options', 'debug', 'verbose', 'help', 'warning', 'error', 'fatal', 'die', 'version'}
SRC_ATTRS = ['', '', '', 'default', 'default', 'information', 'minimum', 'maximum', 'isdefined', 'standard', 'additional', 'parameter', 'type', 'prompt']


def gen_attr(rnd, i, gdir, progs):
    """a prompt run whose ACD file refers to the values and the attributes of the items in front of the prompted item: $(item), $(item.default), $(item.minimum) ..., variable: items (B09 WP112u, R15-12t2)"""
    prog = progs[i % len(progs)]
    j = i // len(progs)
    flags = [['-noauto'], ['-options'], [], ['-noauto', '-options']][j % 4]
    options = '-options' in flags
    state = {}

    def mutate(rnd, entries):
        items = items_of(entries)
        args = list(flags)
        sources = []
        target = None
        for e in items:
            if e['name'] in GENERAL:
                continue
            if not required(e, options):
                if e['kind'] in SRC_KINDS and '$(' not in dict(e['attrs']).get('default', '') and '@(' not in dict(e['attrs']).get('default', ''):
                    sources.append(e)
                if rnd.random() < 0.3 and e['kind'] in SRC_KINDS:
                    s = supply(rnd, e)
                    args += s or []
                continue
            s = supply(rnd, e)
            if s is not None and rnd.random() < 0.85:
                args += s
                if e['kind'] in SRC_KINDS or e['kind'] in ('sequence', 'seqall', 'seqset'):
                    sources.append(e)
                continue
            target = e
            break
        state['args'] = args
        if target is None and prog in NEEDS_DATA:
            state['args'] = list(flags)
            return entries
        if target is not None and target['kind'] not in REPLY_OK:
            state['args'] = list(flags)               # a prompt of a type whose reply default the port does not make (row WP112w): no references here
            return entries
        if target is None or not sources:
            return entries
        attrs = [(k, v) for k, v in target['attrs']]
        names = [k for k, _ in attrs]
        refs = []
        for _ in range(rnd.randint(1, 3)):
            src = rnd.choice(sources)
            att = rnd.choice(SEQ_ATTRS + (['count', 'totweight'] if src['kind'] == 'seqset' else []) if src['kind'] in ('sequence', 'seqall', 'seqset') else SRC_ATTRS + (['length'] if src['kind'] == 'string' else []))
            refs.append('$(%s%s)' % (src['name'], '.' + att if att else ''))
        var = None
        if rnd.random() < 0.3:
            var = 'v' + A.word(rnd) + 'x'
            refs.append('$(%s)' % var)
        words = [A.word(rnd) for _ in range(len(refs) + 1)]
        text = ' '.join(w + ' ' + r for w, r in zip(words, refs)) + ' ' + words[-1]
        where = rnd.choice(['prompt', 'prompt', 'information', 'default'])
        if where == 'default' and (target['kind'] not in ('integer', 'float', 'string') or 'default' in names):
            where = 'prompt'
        if where == 'default':
            text = refs[0]
        attrs = [(k, v) for k, v in attrs if k != where]
        attrs.append((where, text))
        target['attrs'] = attrs
        out = []
        for e in entries:
            if var is not None and e is target:
                out.append({'kind': 'variable', 'name': var, 'attrs': [], 'value': A.prose(rnd, 1, 3)})
            out.append(e)
        return out

    files, entries = A.synth(rnd, prog, p_flip=rnd.choice([0.0, 0.0, 0.1]), p_code=0.05, p_prompt=0.35, mutate=mutate)
    for f, text in SUPPLY_FILES.items():
        files[f] = text
    return state['args'], files, {'prog': prog, 'auto': False, 'acdroot': True}


GROUPS = {'acdhelp': gen_help, 'acdprompt': gen_prompt, 'acdattr': gen_attr, 'acdreal': gen_real}


def run_group(group, family, out, per_program, seed):
    progs = sorted(FAMILIES[family])
    gen = GROUPS[group]
    sys.argv = [sys.argv[0], out, str(per_program * len(progs)), str(seed)]
    L.main(progs[0], lambda rnd, i, gdir: gen(rnd, i, gdir, progs), per_program * len(progs), seed)
    if group == 'acdreal':
        hash_streams(out)


def hash_streams(out):
    """owner decision O-15: the error stream of a run with the installed ACD file holds its prose; the row keeps the SHA-256 and the length of the stream, the number of its lines and the text of the lines that the library prints itself"""
    import gzip, hashlib, json
    rows = [json.loads(line) for line in gzip.open(out, 'rt')]
    for r in rows:
        err = r.pop('err')
        raw = err.encode('utf-8', 'surrogateescape')
        r['err_sha256'] = hashlib.sha256(raw).hexdigest()
        r['err_len'] = len(raw)
        r['err_lines'] = err.count('\n')
        r['err_class'] = 'help' if 'Standard (Mandatory) qualifiers' in err or 'General qualifiers' in err else 'prompt-eof' if 'Error: Unable to get reply from user - end of standard input' in err else 'died' if 'Died:' in err else 'text' if err else 'empty'
        r['err_died'] = [ln for ln in err.split('\n') if ln.startswith('Died: ')]
        r['real'] = True
    with gzip.open(out, 'wt', compresslevel=9) as f:
        for r in rows:
            f.write(json.dumps(r, ensure_ascii=True) + '\n')


if __name__ == '__main__':
    group, family, out = sys.argv[1], sys.argv[2], sys.argv[3]
    if os.path.isabs(out) or '..' in out.replace('\\', '/').split('/') or out.startswith('~'):
        raise SystemExit('refused: the output path must be relative to the work directory (no absolute path, no .., no ~)')
    run_group(group, family, out, int(sys.argv[4]) if len(sys.argv) > 4 else 8, int(sys.argv[5]) if len(sys.argv) > 5 else 20261901)
