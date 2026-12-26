#!/usr/bin/env python3
"""B09 WP106 (F398, R15-7) oracle: the NEXUS reader beyond the data block, Bio.Nexus.Nexus of Biopython 1.88.

Seqeron API: BioNexus (Seqeron.Genomics.Alignment) = Bio.Nexus.Nexus.Nexus(text); NexusTree = Bio.Nexus.Trees.Tree; NexusStandardData = Bio.Nexus.StandardData.StandardData.
Reference (run here): `Nexus.Nexus(io.StringIO(text))` on generated NEXUS texts (data / characters / taxa / sets / codons / trees / unknown blocks, comments and quotes, interleaved and sequential matrices, matchchar, parenthesised
ambiguity codes, standard multistate / uncertain data, charlabels / charstatelabels, charset / taxset / charpartition / taxpartition / codonposset, translate tables and trees) and mutated variants of them (the refusals).
Output JSONL.GZ rows: {id, text, result: {kind: ok, nexus: {...every public attribute...}, trees: [...], write: <the text write_nexus_data gives>, align: <Bio.Align.parse rows or error>} | {kind: error, type, message}}.
Cases whose reference does not terminate (an unterminated quoted word, a match character that stands in the first row) are not recorded.
Usage: python3 scripts/alignment/generate_nexus_reader_oracle.py OUT.jsonl.gz [okCases=330] [seed=20261209]   (needs Biopython 1.88; the output is byte-identical on every run)
"""
import gzip, io, json, random, resource, signal, sys, warnings
import Bio
from Bio import Align
from Bio.Nexus import Nexus
warnings.simplefilter('ignore')

NAMES = ['Homo', 'Pan_troglodytes', 'Gorilla', 'Pongo', 'Mus', 'Rattus', 'Bos', "'Homo sapiens'", "'O''Neil'", "'a(b)'", 'taxon1', 'taxon2', 'A', 'B', 'x.copy', 'sp|P1', "'quoted name'", '1', '2', '3']
DNA = 'ACGT'
AMB_DNA = 'MRWSYKVHDBN'
AMB_PROT_EXTRA = 'BZX*'


class Timeout(Exception):
    pass


def _alarm(signum, frame):
    raise Timeout()


def guarded(fn):
    signal.signal(signal.SIGALRM, _alarm)
    signal.setitimer(signal.ITIMER_REAL, 1.5)
    try:
        return fn()
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)


def rseq(rnd, n, dt, gapr=0.1, ambr=0.05, lower=False):
    if dt == 'standard':
        pool = '01'
    elif dt == 'protein':
        pool = 'ACDEFGHIKLMNPQRSTVWY'
    elif dt == 'rna':
        pool = 'ACGU'
    else:
        pool = DNA
    out = []
    for _ in range(n):
        r = rnd.random()
        if r < gapr:
            out.append(rnd.choice('-?'))
        elif r < gapr + ambr and dt in ('dna', 'rna', 'nucleotide'):
            out.append(rnd.choice(AMB_DNA))
        elif r < gapr + ambr and dt == 'protein':
            out.append(rnd.choice('BZX'))
        else:
            out.append(rnd.choice(pool))
    s = ''.join(out)
    return s.lower() if lower else s


def paren_ambig(rnd, s, dt):
    if dt == 'protein':
        opts = ['DN', 'EQ']
    elif dt == 'rna':
        opts = ['AC', 'AG', 'ACG', 'ACGU', 'CU']
    else:
        opts = ['AC', 'AG', 'ACG', 'ACGT', 'CT', 'ca']
    out, i = [], 0
    while i < len(s):
        if rnd.random() < 0.08 and len(out) < len(s):
            out.append('(' + rnd.choice(opts) + ')')
        else:
            out.append(s[i])
        i += 1
    return ''.join(out)


def standard_multi(rnd, s):
    out = []
    for ch in s:
        r = rnd.random()
        out.append('(01)' if r < 0.06 else '{01}' if r < 0.1 else ch)
    return ''.join(out)


def comment(rnd):
    return rnd.choice(['[a comment]', '[nested [comment] here]', '[x;y]', '[&R]', '[ ]'])


def make_data_block(rnd, kind='data'):
    dt = rnd.choice(['dna', 'dna', 'dna', 'rna', 'protein', 'nucleotide', 'standard', 'DNA', 'Protein'])
    dtl = dt.lower()
    ntax = rnd.choice([1, 2, 3, 3, 4, 5, 6, 8])
    nchar = rnd.choice([1, 5, 9, 12, 20, 33, 60, 120, 75])
    names = []
    for i in range(ntax):
        nm = rnd.choice(NAMES) if rnd.random() < 0.7 else 'T%d' % (i + 1)
        names.append(nm)
    interleave = rnd.random() < 0.35
    matchchar = rnd.choice(['.', '.', None]) if rnd.random() < 0.3 else None
    seqs = []
    first = rseq(rnd, nchar, dtl, ambr=0.03)
    for i in range(ntax):
        s = first if i == 0 else rseq(rnd, nchar, dtl, ambr=0.03)
        if i > 0 and matchchar and dtl != 'standard':
            lst = [(matchchar if (c == first[j] and rnd.random() < 0.6) else c) for j, c in enumerate(s)]
            # the match character must not stand at a position where the first row has it
            s = ''.join(lst)
        seqs.append(s)
    lowers = rnd.random() < 0.1
    seqs2 = []
    for i, s in enumerate(seqs):
        if lowers and i % 2:
            s = s.lower()
        if rnd.random() < 0.18 and dtl in ('dna', 'rna', 'protein', 'nucleotide') and matchchar is None:
            s = paren_ambig(rnd, s, dtl)
            # parenthesised groups lengthen the text: keep the alignment length by cutting plain letters
        if dtl == 'standard' and rnd.random() < 0.25:
            s = standard_multi(rnd, s)
        seqs2.append(s)
    seqs = seqs2
    fmt = ['format datatype=%s' % dt]
    if dtl == 'standard' or rnd.random() < 0.25:
        fmt.append('symbols="%s"' % rnd.choice(['01', '0 1', '012', 'ACGT']))
    if rnd.random() < 0.4:
        fmt.append('missing=?')
    if rnd.random() < 0.4:
        fmt.append('gap=-')
    if matchchar:
        fmt.append('matchchar=%s' % matchchar)
    if interleave:
        fmt.append(rnd.choice(['interleave', 'interleave=yes', 'interleave=no']))
    if rnd.random() < 0.1:
        fmt.append('respectcase')
    if rnd.random() < 0.08:
        fmt.append(rnd.choice(['equate="a=b"', 'labels=left', 'tokens', 'notokens']))
    lines = []
    if kind == 'characters':
        lines.append('begin taxa; dimensions ntax=%d; taxlabels %s; end;' % (ntax, ' '.join(names)))
        lines.append('begin characters;')
        lines.append('dimensions nchar=%d;' % nchar)
    else:
        lines.append('begin data;')
        lines.append('dimensions ntax=%d nchar=%d;' % (ntax, nchar))
    if rnd.random() < 0.97:
        lines.append(' '.join(fmt) + ';')
    if rnd.random() < 0.3:
        lines.append('title t1;')
    if rnd.random() < 0.25:
        labs = ', '.join('%d %s' % (i + 1, rnd.choice(['a', "'b c'", "'x y'", 'gene_%d' % i])) for i in range(min(3, nchar)))
        lines.append('charlabels %s;' % labs)
    elif rnd.random() < 0.2:
        parts = []
        for i in range(min(3, nchar)):
            parts.append('%d %s / %s' % (i + 1, rnd.choice(['c1', 'c2', "'char 3'"]), ' '.join(rnd.choice(['absent', 'present', 'both']) for _ in range(2))) if rnd.random() < 0.7 else '%d chr%d' % (i + 1, i))
        lines.append('charstatelabels %s;' % ', '.join(parts))
    if rnd.random() < 0.1:
        lines.append('options gapmode=newstate;')
    lines.append('matrix')
    if rnd.random() < 0.15:
        lines.append(comment(rnd))
    if interleave:
        block = rnd.choice([10, 20, 25])
        for off in range(0, max(len(s) for s in seqs), block):
            for nm, s in zip(names, seqs):
                lines.append('%s %s' % (nm, ' '.join([s[off:off + block][k:k + 5] for k in range(0, len(s[off:off + block]), 5)]) if rnd.random() < 0.3 else s[off:off + block]))
            lines.append('')
    else:
        for nm, s in zip(names, seqs):
            if rnd.random() < 0.3:
                lines.append(nm)
                for off in range(0, len(s), 30):
                    lines.append(s[off:off + 30])
            else:
                lines.append('%s %s' % (nm, s))
    lines.append(';')
    lines.append('end;')
    return '\n'.join(lines), names, ntax, nchar


def make_sets_block(rnd, names, ntax, nchar):
    lines = ['begin sets;']
    n = rnd.choice([0, 1, 2, 3])
    cs = []
    for i in range(n):
        spec = rnd.choice(['1-3', '1 3 5', '2-%d' % nchar, '1-%d\\2' % nchar, '4-6 9', '1 - 3', '%d' % nchar, '1-3 7-9', '1-3', '2 4', '1-3 5-8\\2'] * 3 + ['3-1', 'all', 'first'])
        name = rnd.choice(['cs%d' % i, "'my set %d'" % i, 'gene%d' % i, 'first', 'all'])
        lines.append('charset %s = %s;' % (name, spec))
        cs.append(name)
    for i in range(rnd.choice([0, 1, 2])):
        lines.append('taxset %s = %s;' % (rnd.choice(['ts%d' % i, 'apes', "'out group'"]), ' '.join(rnd.choice(names[:max(1, ntax)] + ['1', '2', 'nope']) for _ in range(rnd.choice([1, 2, 3])))))
    if rnd.random() < 0.3:
        lines.append('taxset rng = %s - %s;' % (names[0], names[-1]))
    if rnd.random() < 0.4:
        lines.append('charpartition byGene = a: 1-3, b: 4-%d;' % max(4, min(nchar, 9)))
    if rnd.random() < 0.2:
        lines.append("charpartition 'my part' = first: 1-2, second: 3-%d;" % max(3, nchar))
    if rnd.random() < 0.3:
        lines.append('taxpartition tp = g1: %s, g2: %s;' % (' '.join(names[:1]), ' '.join(names[1:2] or names[:1])))
    if rnd.random() < 0.2:
        lines.append('codonposset * cp = N: 1-3, 1: 4-%d\\3, 2: 5-%d\\3, 3: 6-%d\\3;' % ((nchar,) * 3))
    lines.append('end;')
    return '\n'.join(lines)


def make_tree(rnd, names, numeric=False):
    leaves = names[:]
    rnd.shuffle(leaves)
    if numeric and rnd.random() < 0.97:
        leaves = [str(i + 1) for i in range(len(names))]
        rnd.shuffle(leaves)

    def build(items):
        if len(items) == 1:
            t = items[0]
            if rnd.random() < 0.7:
                t += ':%s' % rnd.choice(['0.1', '0.05', '1', '2.5e-2', '0'])
            return t
        k = rnd.randint(1, len(items) - 1)
        left, right = build(items[:k]), build(items[k:])
        t = '(%s,%s)' % (left, right)
        r = rnd.random()
        if r < 0.3:
            t += rnd.choice(['0.9', '100', '0.5:0.1', ':0.3', 'node:0.2', '[&x=1]', '0.7[&c=2]:0.1'])
        return t
    t = build(leaves)
    if rnd.random() < 0.05:
        t = t.replace(',', ', ')
    return t


def make_trees_block(rnd, names):
    lines = ['begin trees;']
    numeric = False
    if rnd.random() < 0.6:
        tl = ',\n'.join('%d %s' % (i + 1, nm) for i, nm in enumerate(names))
        lines.append('translate\n%s;' % tl)
        numeric = True
    for i in range(rnd.choice([1, 1, 2, 3])):
        pre = rnd.choice(['', '', '[&R] ', '[&U] ', '[&W 0.5] ', '[&R] [&W 2] ', '[&W 0.3333] '])
        star = rnd.choice(['', '', '* '])
        cmd = rnd.choice(['tree', 'tree', 'tree', 'utree'])
        lines.append('%s %s%s = %s%s;' % (cmd, star, rnd.choice(['t%d' % i, "'tree %d'" % i, 'PAUP_%d' % i]), pre, make_tree(rnd, names, numeric)))
    lines.append('end;')
    return '\n'.join(lines)


def make_unknown_block(rnd):
    return rnd.choice(['begin notes;\ntext taxon=1 text="hello";\nend;', 'begin paup;\nset autoclose=yes;\nexecute x;\nend;', 'begin assumptions;\ncharset a = 1-2;\nend;', 'begin mrbayes;\nlset nst=6;\nend;', 'begin unaligned;\nend;'])


def make_text(rnd):
    parts = []
    kind = rnd.choice(['data', 'data', 'data', 'characters'])
    data, names, ntax, nchar = make_data_block(rnd, kind)
    head = rnd.choice(['#NEXUS', '#NEXUS', '#NEXUS', '#NEXUS\n[a header comment]', ''])
    blocks = [data]
    if rnd.random() < 0.5:
        blocks.append(make_sets_block(rnd, names, ntax, nchar))
    if rnd.random() < 0.5:
        blocks.append(make_trees_block(rnd, names))
    if rnd.random() < 0.15:
        blocks.insert(rnd.randint(0, len(blocks)), make_unknown_block(rnd))
    if rnd.random() < 0.1:
        blocks.append(make_trees_block(rnd, names).replace('begin trees', 'begin data'))
    if rnd.random() < 0.25:
        blocks.insert(0, make_trees_block(rnd, names))
    text = head + '\n' + '\n'.join(blocks) + '\n'
    if rnd.random() < 0.1:
        text = text.replace('\n', '\r\n')
    return text


def mutate(rnd, text):
    kind = rnd.choice(['drop', 'dup', 'swap', 'ins', 'cut', 'quote', 'paren', 'bracket', 'semicolon'])
    if not text:
        return text
    i = rnd.randrange(len(text))
    if kind == 'drop':
        return text[:i] + text[i + rnd.randint(1, 6):]
    if kind == 'dup':
        return text[:i] + text[i:i + 8] + text[i:]
    if kind == 'swap':
        j = rnd.randrange(len(text))
        a, b = sorted((i, j))
        return text[:a] + text[b] + text[a + 1:b] + text[a] + text[b + 1:]
    if kind == 'ins':
        return text[:i] + rnd.choice(['(', ')', '[', ']', "'", ';', '=', ',', '-', 'Z', '99', '.', '{', '}']) + text[i:]
    if kind == 'cut':
        return text[:i]
    if kind == 'quote':
        return text[:i] + "'" + text[i:]
    if kind == 'paren':
        return text.replace('(', '((', 1) if rnd.random() < 0.5 else text.replace(')', '', 1)
    if kind == 'bracket':
        return text.replace('[', '', 1) if rnd.random() < 0.5 else text + ']'
    return text.replace(';', '', 1)


def fault(rnd, text):
    """A targeted defect of a valid text: wrong counts, a bad number, a non-ASCII residue, a missing line, an unknown datatype or command."""
    import re
    kind = rnd.choice(['ntax+', 'ntax-', 'nchar+', 'nchar-', 'ntaxbad', 'ntaxnone', 'nonascii', 'lastrow', 'datatype', 'command', 'wbad', 'wnone', 'noformat', 'duprow', 'matchfirst', 'translatebad', 'taxsetbad'])
    if kind in ('ntax+', 'ntax-'):
        return re.sub(r'ntax=(\d+)', lambda m: 'ntax=%d' % max(0, int(m.group(1)) + (1 if kind == 'ntax+' else -1)), text, count=1)
    if kind in ('nchar+', 'nchar-'):
        return re.sub(r'nchar=(\d+)', lambda m: 'nchar=%d' % max(0, int(m.group(1)) + (1 if kind == 'nchar+' else -1)), text, count=1)
    if kind == 'ntaxbad':
        return re.sub(r'ntax=(\d+)', 'ntax=3x', text, count=1)
    if kind == 'ntaxnone':
        return re.sub(r'ntax=(\d+)', 'ntax', text, count=1)
    if kind == 'nonascii':
        i = text.find('matrix')
        return text if i < 0 else text[:i + 12] + '\u00e9' + text[i + 12:]
    if kind == 'lastrow':
        i = text.rfind('\n;\nend;')
        return text if i < 0 else text[:text.rfind('\n', 0, i)] + text[i:]
    if kind == 'datatype':
        return re.sub(r'datatype=\w+', rnd.choice(['datatype=foo', 'datatype', 'datatype=mixed']), text, count=1)
    if kind == 'command':
        return text.replace('matrix', rnd.choice(['matrix2', 'bogus x', 'resolve y']) + '\nmatrix', 1) if rnd.random() < 0.5 else text.replace('dimensions', 'dimension', 1)
    if kind == 'wbad':
        return text.replace('[&R]', '[&W abc]', 1).replace('[&U]', '[&W x]', 1).replace('[&W 0.5]', '[&W 1_0]', 1).replace('[&W 2]', '[&W inf]', 1)
    if kind == 'wnone':
        return text.replace('[&R]', '[&W', 1)
    if kind == 'noformat':
        return re.sub(r'format [^;]*;\n', '', text, count=1)
    if kind == 'duprow':
        m = re.search(r'matrix\n([^\n]*)\n', text)
        return text if not m else text.replace(m.group(0), m.group(0) + m.group(1) + '\n', 1)
    if kind == 'matchfirst':
        return text.replace('matrix\n', 'matrix\n', 1).replace('format datatype', 'format matchchar=A datatype', 1)
    if kind == 'translatebad':
        return text.replace('translate', 'translate\nx foo,', 1)
    return text.replace('taxset', 'taxset ghost = nobody;\ntaxset', 1)


def pairs(d):
    return None if d is None else [[k, v] for k, v in d.items()]


def snapshot(n):
    def commandline(cl):
        return {'command': cl.command, 'options': cl.options if isinstance(cl.options, str) else pairs(cl.options)}
    out = {
        'ntax': n.ntax, 'nchar': n.nchar, 'unaltered_taxlabels': n.unaltered_taxlabels, 'taxlabels': n.taxlabels,
        'charlabels': pairs(n.charlabels), 'statelabels': pairs(n.statelabels), 'datatype': n.datatype, 'respectcase': n.respectcase, 'missing': n.missing, 'gap': n.gap,
        'symbols': n.symbols, 'equate': n.equate, 'matchchar': n.matchchar, 'labels': n.labels, 'transpose': n.transpose, 'interleave': n.interleave, 'tokens': n.tokens,
        'eliminate': pairs(n.eliminate), 'matrix': None if n.matrix is None else [[k, str(v)] for k, v in n.matrix.items()],
        'unknown_blocks': [[b.title, b.commandlines[0]] for b in n.unknown_blocks],
        'taxsets': pairs(n.taxsets), 'charsets': pairs(n.charsets),
        'charpartitions': [[k, pairs(v)] for k, v in n.charpartitions.items()], 'taxpartitions': [[k, pairs(v)] for k, v in n.taxpartitions.items()],
        'translate': pairs(n.translate), 'structured': [[b.title, [commandline(c) for c in b.commandlines]] for b in n.structured],
        'set': pairs(n.set), 'options': pairs(n.options), 'codonposset': n.codonposset, 'filename': n.filename,
    }
    trees = []
    for t in n.trees:
        def nd(i):
            d = t.node(i).data
            return [i, t.node(i).prev, list(t.node(i).succ), d.taxon, d.branchlength, d.support, d.comment]
        row = {'name': t.name, 'weight': t.weight, 'rooted': t.rooted, 'root': t.root, 'terminals': t.get_terminals(), 'nodes': [nd(i) for i in t.all_ids()],
               'plain': str(t), 'full': t.to_string(plain=False), 'support': t.to_string(support_as_branchlengths=True), 'blen': t.to_string(branchlengths_only=True),
               'newick': t.to_string(plain_newick=True, plain=False), 'left': t.to_string(plain=False, ladderize='left'), 'right': t.to_string(plain_newick=True, ladderize='RIGHT'),
               'counts': [t.count_terminals(i) for i in t.all_ids()]}
        trees.append(row)
    out['trees'] = trees
    return out


def write_text(n):
    results = []
    for kw in [dict(), dict(interleave=True), dict(interleave=True, blocksize=7), dict(exclude=[0, 2] if n.nchar > 3 else [0]), dict(interleave_by_partition=next(iter(n.charpartitions), 'nope')),
               dict(mrbayes=True, omit_NEXUS=True, comment='hello'), dict(codons_block=False), dict(delete=n.taxlabels[:1])]:
        buf = io.StringIO()
        try:
            n.write_nexus_data(buf, **kw)
            results.append({'kind': 'text', 'value': buf.getvalue()})
        except Exception as e:  # noqa
            results.append({'kind': 'error', 'type': type(e).__name__, 'message': str(e)})
    return results


def run(text):
    def go():
        n = Nexus.Nexus(io.StringIO(text))
        snap = snapshot(n)
        snap_write = write_text(n)
        try:
            al = next(Align.parse(io.StringIO(text), 'nexus'), None)
            align = None if al is None else {'kind': 'ok', 'rows': [[r.id, str(r.seq)] for r in al.sequences], 'printed': [str(a_) for a_ in list(al)], 'molecule_type': al.sequences[0].annotations.get('molecule_type')}
        except Exception as e:  # noqa
            align = {'kind': 'error', 'type': type(e).__name__, 'message': str(e)}
        return {'kind': 'ok', 'nexus': snap, 'write': snap_write, 'align': align}
    try:
        return guarded(go)
    except Timeout:
        return None
    except MemoryError:
        return None
    except BaseException as e:  # noqa
        return {'kind': 'error', 'type': type(e).__name__, 'message': str(e)}


def main(outfile, ok_cases, seed):
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3, 3 * 1024 ** 3))
    rnd = random.Random(seed)
    rows = []
    n_ok = n_err = 0
    attempts = 0
    while (n_ok < ok_cases or n_err < ok_cases // 3) and attempts < 20000:
        attempts += 1
        text = make_text(rnd)
        if rnd.random() < 0.22:
            text = fault(rnd, text)
        for _ in range(rnd.choice([0, 0, 0, 0, 1, 1, 2])):
            text = mutate(rnd, text)
        result = run(text)
        if result is None:
            continue
        if result['kind'] == 'ok':
            if n_ok >= ok_cases and rnd.random() < 0.9:
                continue
            n_ok += 1
        else:
            if n_err >= ok_cases // 3 and rnd.random() < 0.9:
                continue
            n_err += 1
        rows.append(json.dumps({'id': len(rows), 'text': text, 'result': result}))
    with open(outfile, 'wb') as raw, gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as f:
        f.write(('\n'.join(rows) + '\n').encode())
    print(len(rows), 'rows;', n_ok, 'parsed,', n_err, 'refused')


if __name__ == '__main__':
    if Bio.__version__ != '1.88':
        print('WARNING: Biopython', Bio.__version__, 'is not 1.88', file=sys.stderr)
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 330, int(sys.argv[3]) if len(sys.argv) > 3 else 20261209)
