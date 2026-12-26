#!/usr/bin/env python3
"""B09 WP112n (F460 -) oracle of four classes of the command line of the ACD library of EMBOSS 6.6.0 that WP112l skipped, for every ported program (the programs of the six Seqeron.Genomics.Emboss.* assemblies that have a command-line runner):
    acdsquick_<family>     R15-12p  `-squick` (seqin->Minimal: the swissprot reader takes the identifier, the accession, the simple description and the sequence only)
    acdvar_<family>        R15-12q  a value of the command line that holds a variable reference `$(name)` / `$(name.attribute)` or an expression `@(...)` (acdVarResolve: `Failed to resolve variable`, `Variable ... not yet defined`, ...)
    acdprompt_<family>     R15-12o  the interactive mode: `-noauto`, `-options`, a missing mandatory parameter (the standard input is empty: `Unable to get reply from user`)
    acdhelp_<family>       R15-12n  `-help` (and `-help -verbose`) of every program
    <family> = sequenceformats repeats orf motifs pairwise emma (the families of generate_emboss_prog_wp112l_oracle.py)
    <program> -auto ARGS ...      every row: arguments, input files, standard output, error stream, exit status, written files (see emboss_prog_oracle_lib.py)
The rows are generated over the full list of ported programs (round robin, so that every program gets the same number of rows); a row is an ordinary run of the program (a row of its earlier oracle set) with changes of the class.
The ACD text of the rows of acdprompt / acdhelp: the prose of an ACD file (the one-line documentation of the program, the `information:` / `help:` / `prompt:` texts, the descriptions of the list values) is text of EMBOSS and is NOT committed
(B09 WP112n, owner decision O-15): those rows run the installed program on an ACD file of the row's own (`acd/<program>.acd`, EMBOSS_ACDROOT = the directory `acd/` of the work directory) that has the structure of the installed ACD file of the program and
SYNTHETIC prose (generated here: invented words, the length and the word shapes of the original so that the wrapping of the library is exercised), the file is part of the row (`files`), and the port reads the ACD text of the run from it.
The clock of the run is fixed (time() = the epoch of the row), every row is run twice and a row whose two runs differ is dropped; a row whose run reads or writes invalid memory (valgrind; only rows that get beyond the command line)
or dies by a signal is stored with the status -11 (the port refuses it).
The generator writes only into its own work directories (a temporary directory). It REFUSES (SystemExit) an output path (the first argument) that is absolute, starts with `~` or has a `..` component, and the library (emboss_prog_oracle_lib.py
`refuse_unsafe`, `run`) refuses to run a row whose arguments name an absolute path (but /dev/null, /dev/stdout, /dev/stderr) or a `..` component, and stops when a run changed the root directory or the directory of the work directory.
Usage: python3 scripts/alignment/generate_emboss_prog_wp112n_oracle.py SET OUT.jsonl.gz [n] [seed]      (needs EMBOSS 6.6.0; OUT is a relative path without `..`)"""
import os, re, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_wp112l_oracle as W  # noqa: E402
import generate_emboss_prog_wp112f_oracle as F  # noqa: E402

GROUPS = ('acdsquick', 'acdvar', 'acdprompt', 'acdhelp')
# the number of rows of a family set: about five rows per program (every program has at least three), each group has more than 200 rows over the 73 programs
NUMBER = {'sequenceformats': 200, 'repeats': 40, 'orf': 30, 'motifs': 50, 'pairwise': 70, 'emma': 30}
STATS = {}
AAS = 'ACDEFGHIKLMNPQRSTVWY'


# ---------------------------------------------------------------------------------------------------------------- -squick: Swiss-Prot entries of the sequences of a row

def de_lines(rnd, key):
    """the DE lines of an entry: the forms of the reader (RecName / AltName / SubName / Includes / Contains / Flags, the old one-line form, EC / Short / Allergen / CD_antigen / INN / Biotech fields, fields without a name)"""
    words = F.WORDS
    r = rnd.random()
    w = lambda k=3: ' '.join(rnd.choice(words) for _ in range(rnd.randint(1, k)))
    o = []
    if r < 0.12:
        return []
    if r < 0.30:
        return ['DE   %s (EC %s) (%s).' % (w(), rnd.choice(['1.1.1.1', '2.3.4.5']), rnd.choice(['Fragment', 'Precursor']))]
    if r < 0.38:
        return ['DE   %s' % w(5)]
    top = rnd.choice(['RecName', 'RecName', 'RecName', 'SubName', 'AltName'])
    o.append('DE   %s: Full=%s;' % (top, w()))
    for _ in range(rnd.choice([0, 0, 1, 2])):
        o.append('DE            %s=%s;' % (rnd.choice(['Short', 'EC', 'Short', 'Allergen', 'CD_antigen', 'INN', 'Biotech', 'Other']), rnd.choice(words + ['1.1.1.1', 'CD4', '3.4.-.-', ''])))
    for _ in range(rnd.choice([0, 0, 1, 2])):
        o.append('DE   AltName: %s=%s;' % (rnd.choice(['Full', 'Full', 'Allergen', 'CD_antigen', 'Short']), w(2)))
        if rnd.random() < 0.5:
            o.append('DE            EC=%s;' % rnd.choice(['5.5.1.1', '4.2.1.-']))
    if rnd.random() < 0.25:
        o.append('DE   SubName: Full=%s;' % w(2))
    if rnd.random() < 0.3:
        o += ['DE   Includes:', 'DE     RecName: Full=%s;' % w(2), 'DE              EC=3.1.1.1;']
    if rnd.random() < 0.2:
        o += ['DE   Contains:', 'DE     RecName: Full=%s;' % w(2), 'DE              CD_antigen=CD5;']
    if rnd.random() < 0.25:
        o.append('DE   Flags: ' + rnd.choice(['Precursor;', 'Fragment;', 'Fragments;', 'Precursor; Fragment;', 'Other;']))
    if rnd.random() < 0.08:
        o.append('DE   Unknown: ' + w(2) + ';')
    return o


def swiss_text(rnd, entries):
    """a Swiss-Prot file of the entries (name, description, residues): every kind of annotation line the reader of the library knows, so that the lines the minimal reading skips are present"""
    out = ''
    for name, _desc, seq in entries:
        n = len(seq)
        org = F.organism(rnd)
        o = ['ID   %s    Reviewed;    %d AA.' % (name, n), 'AC   %s;' % '; '.join('P%05d' % rnd.randint(1, 99999) for _ in range(rnd.choice([1, 1, 2, 3])))]
        if rnd.random() < 0.8:
            o.append('DT   01-JAN-2000, integrated into UniProtKB/Swiss-Prot.')
            o.append('DT   01-FEB-2001, sequence version %d.' % rnd.randint(1, 4))
            o.append('DT   01-MAR-2002, entry version %d.' % rnd.randint(1, 150))
        o += de_lines(rnd, name)
        if rnd.random() < 0.7:
            o.append('GN   Name=%s; Synonyms=%s;' % (rnd.choice(F.WORDS), rnd.choice(F.WORDS)))
        o += ['OS   %s (%s).' % (org[0], org[1] or 'x'), 'OC   Eukaryota; Metazoa.']
        if rnd.random() < 0.8:
            o.append('OX   NCBI_TaxID=%s;' % org[2])
        for k in range(rnd.choice([0, 1, 2])):
            o += ['RN   [%d]' % (k + 1), 'RP   NUCLEOTIDE SEQUENCE.', 'RA   A.B.;', 'RT   "' + ' '.join(rnd.choice(F.WORDS) for _ in range(4)) + '";', 'RL   J. Test 1:1-2(2000).']
        if rnd.random() < 0.5:
            o.append('CC   -!- FUNCTION: ' + ' '.join(rnd.choice(F.WORDS) for _ in range(6)))
        for _ in range(rnd.choice([0, 1, 3])):
            o.append(F.dr_line(rnd))
        if rnd.random() < 0.6:
            o.append('KW   %s.' % '; '.join(rnd.sample(['Kinase', 'Transferase', 'ATP-binding', 'Cytoplasm'], rnd.choice([1, 2]))))
        if rnd.random() < 0.4:
            o.append('FT   CHAIN         1    %d       %s.' % (max(n, 1), rnd.choice(F.WORDS)))
        o.append('SQ   SEQUENCE   %d AA;  1000 MW;  ABCD CRC64;' % n)
        for j in range(0, n, 60):
            chunk = seq[j:j + 60]
            o.append('     ' + ' '.join(chunk[k:k + 10] for k in range(0, len(chunk), 10)))
        o.append('//')
        out += '\n'.join(o) + '\n'
    return out


def fasta_entries(text):
    """(name, description, residues) of a FASTA text of one or more entries; None when the text is no FASTA file"""
    if not text.startswith('>'):
        return None
    res = []
    for block in text.split('>')[1:]:
        head, _, body = block.partition('\n')
        name, _, desc = head.partition(' ')
        seq = ''.join(body.split())
        if not name or len(name) > 20 or not re.fullmatch(r'[A-Za-z0-9_.|-]+', name) or not re.fullmatch(r'[A-Za-z*-]*', seq):
            return None
        res.append((name, desc, seq))
    return res or None


def squick_tokens(rnd, items):
    """a spelling of -squick of the program: the plain qualifier, its abbreviations, numbered and mastered forms, `=` forms, the `no` prefix, a bad value"""
    quick = [i for i in items if i[0] == 'A' and i[2] == 'squick']
    if quick and rnd.random() < 0.93:
        k, master, nme, pnum, typ = rnd.choice(quick)
        sp = rnd.choice([nme, nme, nme + (str(pnum) if pnum else ''), nme + '_' + master, 'squi', 'sq', 'squic', 'SQUICK'])
        form = rnd.random()
        if form < 0.45:
            return ['-' + sp]
        if form < 0.6:
            return ['-no' + nme]
        if form < 0.7:
            return ['-' + sp, rnd.choice(['y', 'Y', 'yes', 'true', 'n', 'N', 'false', '1', '0', 'maybe'])]
        if form < 0.8:
            return ['-%s=%s' % (sp, rnd.choice(['Y', 'y', 'N', 'true', 'bad']))]
        return ['-' + nme]
    return ['-' + rnd.choice(['squick', 'sq', 'squick1'])] + ([rnd.choice(['y', 'n'])] if rnd.random() < 0.3 else [])


def squick_row(rnd, prog, base, items):
    args = list(base['args'])
    files = dict(base['files'])
    # the sequence files of the row become Swiss-Prot files (most rows), so that the minimal reading is exercised
    if rnd.random() < 0.85:
        for fname in sorted(files):
            ents = fasta_entries(files[fname])
            if ents and not fname.startswith('edata/') and (fname in args or fname == 'in.dat' or any(a.endswith(fname) for a in args)):
                files[fname] = swiss_text(rnd, ents)
    args = W.insert(rnd, args, items, squick_tokens(rnd, items))
    if rnd.random() < 0.3:
        args = W.insert(rnd, args, items, squick_tokens(rnd, items))
    if rnd.random() < 0.3:                                                      # the output as a Swiss-Prot / EMBL file shows the annotation the reading keeps
        fmt = rnd.choice(['swiss', 'embl', 'fasta', 'genbank', 'pir', 'gff'])
        if any(i[0] in ('P', 'Q', 'A') and i[2] == 'osformat' for i in items):
            args = W.insert(rnd, args, items, ['-osformat', fmt])
    return args, files, {}


# ---------------------------------------------------------------------------------------------------------------- variables: $(name) in a value

def acd_order(prog):
    """acdList of the program in processing order, as the port builds it (EmbossAcdProfile.Parse): [(name, pnum, key)]; key = ('G', name) | ('A', master, name, pnum) | ('M', name) | None (the application, today, variables, acdprotein)"""
    lines = [l.split(' ') for l in W.P.profile(prog)]
    main = {f[1]: f for f in lines if f[0] in ('P', 'Q')}
    assoc = {}
    for f in lines:
        if f[0] == 'A':
            assoc.setdefault(f[1], []).append(f)
    hidden = [f[1] for f in lines if f[0] == 'H']
    names = [f[1] for f in lines if f[0] == 'N']
    order = [(f[1], 0, ('G', f[1])) for f in lines if f[0] == 'G'] + [(prog, 0, None), ('today', 0, None)]       # acdNewAppl creates the general qualifiers before the application
    protein = 'acdprotein' not in hidden
    for nme in names[1:]:
        if nme in main:
            f = main[nme]
            order += [(a[2], int(a[3]), ('A', a[1], a[2], a[3])) for a in assoc.get(nme, [])]
            order.append((nme, int(f[2]) if f[0] == 'P' else 0, ('M', nme)))
            if not protein and (f[3] if f[0] == 'P' else f[2]) in ('sequence', 'seqall', 'seqset', 'seqsetall', 'features', 'featuresall'):
                order.append(('acdprotein', 0, None))
                protein = True
        else:
            order.append((nme, 0, None))
    return order


def item_key(item):
    kind, master, nme, pnum, typ = item
    return ('G', nme) if kind == 'G' else (('A', master, nme, str(pnum)) if kind == 'A' else ('M', nme))


def find_item(order, word):
    """acdFindItem: the index of the item a reference resolves to (the first exact match, else the one item that has the word as a prefix), -1 when it is no item or is ambiguous"""
    lower = word.lower()
    number = 0
    m = re.search(r'\d+$', lower)
    if m:
        number = int(m.group(0))
        lower = lower[:m.start()]
        if not lower:
            return -1
    hits = [i for i, e in enumerate(order) if e[0].startswith(lower) and (not number or number == e[1])]
    for i in hits:
        if order[i][0] == lower:
            return i
    return hits[0] if len(hits) == 1 else -1


def var_word(rnd, order, here, kind):
    """the name of a reference that CANNOT resolve to an item defined earlier (that would be a substitution of its value, not ported: row R15-12t): a name that is no item, an ambiguous abbreviation, an item that is processed later (or the item itself)"""
    names = [e[0] for e in order]
    for _ in range(200):
        if kind == 0:                                                         # no such item
            w = rnd.choice(['x', 'y', 'zz', 'nosuch', 'foo', 'q', 'abc', 'val', 'k9', 'Unknown', 'a_b', 'ZZZ', 'u', 'w']) if rnd.random() < 0.5 else W.random_word(rnd)
        elif kind == 1:                                                       # the name of an item (the item itself or one that is processed later)
            w = rnd.choice([e[0] for e in order if e[2] is not None])
        elif kind == 2:                                                       # a prefix of an item name: ambiguous, or the unique prefix of a later item
            n = rnd.choice(names)
            w = n[:rnd.randint(1, max(1, len(n) - 1))]
        else:                                                                 # a numbered reference
            e = rnd.choice([e for e in order if e[1]] or order)
            w = e[0] + str(e[1] if rnd.random() < 0.7 else rnd.choice([1, 2, 3, 9]))
        if w.rstrip('0123456789') == '':
            continue
        i = find_item(order, w)
        if i < 0 or (order[i][2] is not None and i >= here):                 # a variable (today, acdprotein, the application) is defined from the start: its reference is a substitution (row R15-12t)
            return w
    return 'nosuch'


def var_value(rnd, order, here):
    w = lambda: var_word(rnd, order, here, rnd.choice([0, 0, 0, 1, 1, 2, 2, 3]))
    ref = lambda: '$(%s%s)' % (w(), rnd.choice(['', '', '', '.length', '.name', '.min', '.x']))
    r = rnd.random()
    if r < 0.55:
        return ref()
    if r < 0.7:
        return rnd.choice(['a', '1', 'x ', ' ']) + ref() + rnd.choice(['', 'b', '2'])
    if r < 0.85:
        return ref() + ref()
    if r < 0.93:
        return ref() + rnd.choice(['$', '$(', '$()', '$(a b)', ')', '@(x', '${x}'])
    return rnd.choice(['$(', '$()', '$(x', '$ (x)', '$(x )', '$$(x)', '$(-)', '$(x-y)', '@(x', '$x', '{$(x)}'])


def var_row(rnd, prog, base, items):
    args = list(base['args'])
    order = acd_order(prog)
    keys = [e[2] for e in order]
    cands = [i for i in items if i[0] in ('P', 'Q', 'A', 'G')]
    for _ in range(1 + (rnd.random() < 0.25)):
        it = rnd.choice(cands)
        here = keys.index(item_key(it))
        v = var_value(rnd, order, here)
        nme = W.numbered(it, rnd)
        if it[4] in ('boolean', 'toggle') or rnd.random() < 0.3:
            args = W.insert(rnd, args, items, ['-%s=%s' % (nme, v)])
        else:
            args = W.insert(rnd, args, items, ['-' + nme, v])
    return args, dict(base['files']), {}


GENS = {'acdsquick': squick_row, 'acdvar': var_row}


def make_gen(group, progs):
    cache = {}

    def gen(rnd, i, d):
        prog = progs[i % len(progs)]
        if prog not in cache:
            cache[prog] = (W.base_rows(prog), W.profile(prog))
        rows, items = cache[prog]
        base = rnd.choice(rows)
        args, files, extra = GENS[group](rnd, prog, base, items)
        extra = dict(extra)
        extra.update({k: v for k, v in base.items() if k not in ('id', 'prog', 'args', 'files', 'rc', 'out', 'err', 'outfiles', 'hang', 'epoch') and k not in W.SKIP_EXTRAS})
        extra['prog'] = prog
        with tempfile.TemporaryDirectory() as t:
            w = os.path.join(t, 'w')
            os.mkdir(w)
            rc, o, e, of, hang = L.run('em_cons' if prog == 'cons' else prog, args, files, w, env=dict(os.environ, TZ='UTC'), timetoday=extra.get('timetoday'), edata=extra.get('edata', False))
        skipped = W.classify_unported(e, of, prog) if group != 'acdsquick' else ''
        if skipped and group not in ('acdhelp', 'acdprompt', 'acdvar'):
            STATS[skipped] = STATS.get(skipped, 0) + 1
            return gen(rnd, i, d)
        if (rc == 0 and not hang and 'Version: EMBOSS' not in e and e != 'EMBOSS:6.6.0.0\n') or (rc == 1 and 'terminated:' in e):
            extra['vg'] = 'underflow' if base.get('vg') == 'underflow' else True                                # an 'underflow' of the base row (a read of the byte before a block that the program is known to make) stays the tolerance
        return args, files, extra
    return gen


if __name__ == '__main__':
    name = sys.argv.pop(1)
    W.safe_output(sys.argv[1])
    group, family = name.split('_', 1)
    assert group in GROUPS and ('acdcmd_' + family) in W.FAMILIES, name
    progs = W.FAMILIES['acdcmd_' + family]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else NUMBER[family]
    L.enable_unbounded()
    L.main(progs[0], make_gen(group, progs), n)
    print('rows skipped:', STATS, file=sys.stderr)
