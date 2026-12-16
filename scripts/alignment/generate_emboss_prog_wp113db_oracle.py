#!/usr/bin/env python3
"""B09 WP113 (F492 -) oracle of `dbtell`, `showdb` and `drfinddata -odirectory` over USER configuration files (row A5-8c3h-db): the databases and servers of a `.embossrc` (HOME = the work directory; `<WORK>` in the messages), the validation
of the definitions (`namValid`: the attributes, the access methods and formats of the ten data types, the required attributes, the aliases), `-server`, the options of both programs and the output directory of drfinddata.
The configuration files are our own (generated here; no third-party data): databases and aliases with random attributes, variables, comments, IF / ELSE blocks, and damaged definitions.
    <program> -auto ARGS ...      every row: arguments, files (the configuration), standard output, error stream, exit status, written files (see emboss_prog_oracle_lib.py); the set names are `dbtell.userdb`, `showdb.userdb`, `drfinddata.userdb`.
The generator writes only into its own work directory; it REFUSES (SystemExit) an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_emboss_prog_wp113db_oracle.py PROGRAM OUT.jsonl.gz [n] [seed]      (needs EMBOSS 6.6.0; OUT is a relative path without `..`)"""
import os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402

TYPES = ['N', 'P', 'Nucleotide', 'Protein', 'Sequence', 'Nucfeatures', 'Protfeatures', 'Features', 'Assembly', 'Obo', 'Refseq', 'Resource', 'Taxonomy', 'Html', 'Text', 'Url', 'Variation', 'Xml', 'Unknown', 'nucleotide', 'PROTEIN']
SEQ_FORMATS = ['fasta', 'embl', 'swiss', 'genbank', 'gcg', 'pir', 'ncbi', 'raw', 'nbrf', 'gff', 'uniprot', 'refseq', 'swissprot', 'text', 'obo', 'xml', 'nosuchformat']
METHODS = ['direct', 'emboss', 'blast', 'srs', 'srswww', 'srsfasta', 'url', 'app', 'sql', 'mysql', 'embossgcg', 'gcg', 'dbfetch', 'wsdbfetch', 'entrez', 'mrs', 'mrs3', 'mrs4', 'ebeye', 'das', 'biomart', 'ensembl', 'ensemblgenomes', 'seqhound', 'cache', 'nosuchmethod']
NAMES = ['mydb', 'prot1', 'swiss2', 'local_dna', 'genes', 'x', 'my-db', 'DBone', 'refseqlocal', 'est2', 'a1', 'taxlocal', 'oboX', 'feat', 'edam', 'embl', 'srsdb', 'zz']
WORDS = ['alpha', 'kinase', 'human', 'mouse', 'draft', 'curated', 'test data', 'x', 'a quoted "word"']


def q(rnd, s):
    return rnd.choice(['"%s"' % s.replace('"', "'"), '"%s"' % s.replace('"', "'"), '%s' % s if ' ' not in s else '"%s"' % s.replace('"', "'"), "'%s'" % s.replace("'", '')])


def attr(rnd, key, value):
    sep = rnd.choice([': ', ':  ', ': ', ': ', ': ', ':'] if rnd.random() < 0.1 else [': ', ':  ', ': ', ': '])
    return '  %s%s%s' % (key, sep, value)


VALID = [('N', 'fasta embl swiss genbank gcg pir ncbi raw nbrf gff uniprot refseq'), ('P', 'fasta swiss uniprot pir ncbi raw nbrf genbank'), ('Nucleotide', 'fasta embl genbank gcg'),
         ('Protein', 'fasta swiss gcg pir'), ('Sequence', 'fasta embl swiss'), ('Nucfeatures', 'embl genbank gff gff3'), ('Protfeatures', 'swiss uniprot gff'), ('Features', 'embl gff'),
         ('Obo', 'obo'), ('Refseq', 'embl'), ('Resource', 'drcat'), ('Taxonomy', 'ncbi taxonomy'), ('Text', 'text'), ('Html', 'text'), ('Unknown', 'text'), ('Assembly', 'sam bam maf')]
VALID_METHODS = ['direct', 'emboss', 'srs', 'srswww', 'srsfasta', 'url', 'app', 'dbfetch', 'wsdbfetch', 'entrez', 'mrs', 'mrs3', 'mrs4', 'ebeye', 'seqhound', 'obda', 'external', 'emblcd']
SEQ_METHODS = ['blast', 'gcg', 'embossgcg', 'das']


def database(rnd, name, variables, valid=False):
    t = rnd.choice(TYPES) if rnd.random() < 0.9 else rnd.choice(['', 'X', 'nuc', 'seq'])
    vformats = None
    vmethods = VALID_METHODS
    if valid:
        t, fm = rnd.choice(VALID)
        vformats = fm.split()
        if t in ('N', 'P', 'Nucleotide', 'Protein', 'Sequence'):
            vmethods = VALID_METHODS + SEQ_METHODS
        elif t == 'Taxonomy':
            vmethods = VALID_METHODS + ['embosstax']
        elif t in ('Nucfeatures', 'Protfeatures', 'Features'):
            vmethods = VALID_METHODS + ['das', 'gcg', 'embossgcg']
    lines = ['DBNAME %s [' % name]
    pieces = []
    if t != '' or rnd.random() < 0.2:
        pieces.append(attr(rnd, 'type', q(rnd, t) if t else '""'))
    if valid:
        pieces.append(attr(rnd, 'format', q(rnd, rnd.choice(vformats))))
    elif rnd.random() < 0.93:
        pieces.append(attr(rnd, 'format', q(rnd, rnd.choice(SEQ_FORMATS))))
    m = rnd.choice(vmethods if valid else METHODS)
    r = rnd.random()
    if valid and r >= 0.9:
        r = 0.0
    if r < 0.7:
        pieces.append(attr(rnd, 'method', q(rnd, m)))
    elif r < 0.8:
        pieces.append(attr(rnd, 'methodentry', q(rnd, m)))
        if valid or rnd.random() < 0.7:
            pieces.append(attr(rnd, 'methodquery', q(rnd, rnd.choice(vmethods if valid else METHODS))))
        if rnd.random() < 0.4:
            pieces.append(attr(rnd, 'methodall', q(rnd, rnd.choice(vmethods if valid else METHODS))))
    elif r < 0.9:
        pieces.append(attr(rnd, 'method', q(rnd, m)))
        pieces.append(attr(rnd, 'methodall', q(rnd, rnd.choice(vmethods if valid else METHODS))))
    if rnd.random() < 0.6:
        pieces.append(attr(rnd, 'directory', '"$%s"' % rnd.choice(variables) if variables and rnd.random() < 0.4 else q(rnd, rnd.choice(['/data/seq', '/tmp/db', 'dbdir', '/x y/z']))))
    if rnd.random() < 0.5:
        pieces.append(attr(rnd, 'filename', q(rnd, rnd.choice(['*.fa', 'all.dat', '*.seq', 'x*.fasta']))))
    if rnd.random() < 0.4:
        pieces.append(attr(rnd, 'fields', q(rnd, rnd.choice(['id acc', 'id acc des', 'des org key', 'id', 'acc sv']))))
    if rnd.random() < 0.3:
        for _ in range(rnd.randint(1, 3)):
            pieces.append(attr(rnd, 'field', q(rnd, rnd.choice(['id', 'acc ! accession', 'des ! description words', 'org ! organism', 'key', 'sv ! version']))))
    if rnd.random() < 0.3:
        for _ in range(rnd.randint(1, 3)):
            pieces.append(attr(rnd, 'example', q(rnd, rnd.choice(['id:abc', 'acc:P12345', 'des:kinase', 'xyz', 'a b']))))
    if rnd.random() < 0.25:
        pieces.append(attr(rnd, 'taxon', q(rnd, rnd.choice(['9606 Homo sapiens', 'Mus musculus', 'viruses', '10090']))))
    if rnd.random() < 0.5:
        pieces.append(attr(rnd, 'comment', q(rnd, rnd.choice(WORDS))))
    if rnd.random() < 0.4:
        pieces.append(attr(rnd, 'release', q(rnd, rnd.choice(['1.0', '2024.1', 'v3', '14']))))
    if rnd.random() < 0.15:
        pieces.append(attr(rnd, 'dbalias', q(rnd, rnd.choice(NAMES))))
    if rnd.random() < 0.15:
        pieces.append(attr(rnd, 'hasaccession', q(rnd, rnd.choice(['Y', 'N', 'yes', 'no', 'true', 'x']))))
    if rnd.random() < 0.1:
        pieces.append(attr(rnd, 'caseidmatch', q(rnd, rnd.choice(['Y', 'N']))))
    if rnd.random() < 0.1:
        pieces.append(attr(rnd, 'indexdirectory', q(rnd, '/idx')))
    if rnd.random() < 0.1:
        pieces.append(attr(rnd, 'url', q(rnd, 'http://example.org/get?id=%s')))
    if rnd.random() < 0.08:
        pieces.append(attr(rnd, 'app', q(rnd, 'getseq %s')))
    if not valid and rnd.random() < 0.06:
        pieces.append(attr(rnd, rnd.choice(['nosuchattr', 'Type', 'dbname', 'special']), q(rnd, 'v')))
    if not valid and rnd.random() < 0.05:
        pieces.append(attr(rnd, rnd.choice(['type', 'format', 'method']), q(rnd, rnd.choice(TYPES))))      # a repeated attribute
    if rnd.random() < 0.3:
        rnd.shuffle(pieces)
    sep = rnd.choice(['\n', '\n', '\n', ' ']) if not valid else '\n'
    if sep == ' ':
        return 'DBNAME %s [ %s ]' % (name, ' '.join(p.strip() for p in pieces))
    return '\n'.join(lines + pieces + [']'])


def configuration(rnd):
    valid = rnd.random() < 0.7
    variables, out = [], []
    for _ in range(rnd.choice([0, 0, 1, 2])):
        v = rnd.choice(['dbroot', 'mydir', 'DATA', 'x1'])
        variables.append(v)
        out.append('SET %s %s' % (v, q(rnd, rnd.choice(['/data/seq', '/tmp', 'rel/dir']))))
    names = rnd.sample([n for n in NAMES if not valid or n not in ('my-db', 'x')], rnd.randint(1, 5))
    block = []
    for n in names:
        block.append(database(rnd, n, variables, valid))
        if rnd.random() < 0.15:
            block.append(rnd.choice(['# a comment', '', '# another one'] if valid else ['# a comment', '', '  # indented comment']))
    if rnd.random() < 0.12:
        block.insert(rnd.randint(0, len(block)), 'ALIAS %s %s' % (rnd.choice(['al1', 'mydbx', 'prot']), rnd.choice(names)))
    if rnd.random() < 0.08:
        block = ['IFDEF %s' % rnd.choice(variables or ['nosuchvar'])] + block + ['ELSE'] + [database(rnd, 'elsedb', variables, valid)] + ['ENDIF']
    if not valid and rnd.random() < 0.06:
        block.append(rnd.choice(['DBNAME', 'DBNAME bad', 'DBNAME bad [', 'SERVER mysrv [ type: "N" ]', 'SERVER srv2 [ method: "srs" url: "http://x/" ]', 'RESOURCE res1 [ type: "Resource" comment: "x" ]', 'FOO', ']']))
    out += block
    return '\n'.join(out) + '\n', names


def gen_dbtell(rnd, i, d):
    text, names = configuration(rnd)
    files = {'.embossrc': text}
    name = rnd.choice(names + ['nosuch', 'edam', 'embl', 'taxon', 'drcat'] + [n.upper() for n in names[:1]]) if rnd.random() < 0.9 else rnd.choice(['', ' '])
    args = ['-database', name]
    if rnd.random() < 0.3:
        args.append('-full')
    if rnd.random() < 0.12:
        args += ['-server', rnd.choice(['', 'nosuch', 'embl', 'unknownsrv'] + ([] if 'SERVER' in text else ['mysrv']))]      # a DEFINED server needs its cache file (row A5-8c3h-svr)
    r = rnd.random()
    if r < 0.4:
        args += ['-outfile', 'stdout']
    elif r < 0.55:
        args += ['-outfile', 'out.txt']
    return args, files, {'rc_home': True}


def gen_showdb(rnd, i, d):
    text, names = configuration(rnd)
    files = {'.embossrc': text}
    args = []
    flags = ['html', 'protein', 'nucleic', 'sequence', 'feature', 'text', 'taxonomy', 'resource', 'assembly', 'obo', 'xml', 'standard', 'user', 'include', 'full', 'access', 'methods', 'taxscope', 'fields', 'numfields',
             'aliases', 'numaliases', 'examples', 'numexamples', 'defined', 'release', 'only', 'heading', 'type', 'id', 'query', 'all', 'comment']
    p = rnd.choice([0.05, 0.15, 0.3])
    for f in flags:
        if rnd.random() < p:
            args.append(('-' if rnd.random() < 0.55 else '-no') + f)
    if rnd.random() < 0.35:
        args += ['-database', rnd.choice(names + ['nosuch', 'embl'])]
    r = rnd.random()
    if r < 0.4:
        args += ['-outfile', 'stdout']
    elif r < 0.5:
        args += ['-outfile', 'out.txt']
    return args, files, {'rc_home': True}


def gen_drfinddata(rnd, i, d):
    text, names = configuration(rnd)
    # the catalogue queries read the databases edam (EDAM ontology) and drcat: a user database of these names changes the queries and is another row (A5-8c3h-edam)
    text = text.replace('DBNAME edam ', 'DBNAME edamx ').replace('DBNAME drcat ', 'DBNAME drcatx ').replace('DBNAME taxon ', 'DBNAME taxonx ')
    files = {'.embossrc': text, 'sub/keep': ''}
    q_ = rnd.choice(['embl*', 'swiss*', 'ensembl*', 'prosite*', 'taxon*', 'ncbi*', 'gff*', 'fasta*', 'pfam*', 'uniprot*', 'fasta', 'edam*', 'nosuch', 'drcat'])      # the quick queries: a query that scans the whole catalogue (protein, format, sequence, *seq*) takes seconds a run
    args = ['-query', q_]
    r = rnd.random()
    if r < 0.5:
        args += ['-outfile', 'stdout']
    elif r < 0.8:
        args += ['-outfile', rnd.choice(['out.res', 'sub/out.res'])]
    args += ['-odirectory', rnd.choice(['sub', 'sub', 'nodir', '', 'sub/', '.'])]
    return args, files, {'rc_home': True}


GENS = {'dbtell': gen_dbtell, 'showdb': gen_showdb, 'drfinddata': gen_drfinddata}

if __name__ == '__main__':
    prog = sys.argv.pop(1)
    out = sys.argv[1]
    if os.path.isabs(out) or '..' in out.replace('\\', '/').split('/') or out.startswith('~'):
        raise SystemExit('refused: the output path must be relative to the work directory (no absolute path, no .., no ~)')
    L.enable_unbounded()
    L.main(prog, lambda rnd, i, d: GENS[prog](rnd, i, d), 330)
