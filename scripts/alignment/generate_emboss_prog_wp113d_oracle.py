#!/usr/bin/env python3
"""B09 WP113d (R15-13d) oracle of the queries on the catalogues `edam`, `drcat` and `taxon` when a user database of that name replaces the definition of emboss.standard. The sets (names with '.': at least 300 rows):
    drfinddata.catalogue   drfinddata: the queries edam-id/acc/nam, <prefix>-isa and drcat-edat through user definitions (type, format, access method, fields, index, files, case) over an ontology and a catalogue of our own
    dbtell.catalogue       dbtell: the query drcat:<name> through a user database drcat, and the description of the user databases edam, drcat, taxon
    seqret.catalogue       seqret: a name that is no database is looked up in the catalogue (queryDbfind, ajResourceNewDrcat); the catalogue names as sequence databases and as sequence queries; and the data inputs
                           (obo, resource, taxon) of a synthetic ACD file (emboss_acd_synth.py) that query the user databases
All data are invented here (no third-party data); the indexes are written by dbxobo, dbxresource and dbxtax of the installation into the work directory.
The programs run in a namespace of their own (unshare -mn): the installation directory /usr/share/EMBOSS is mounted read only and there is no network.
    python3 -I generate_emboss_prog_wp113d_oracle.py PROGRAM OUT.jsonl.gz [rows] [seed]      (needs EMBOSS 6.6.0 and root; OUT is a relative path without `..`)"""
import gzip
import json
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_wp112y2_oracle as W  # noqa: E402

ISOLATED = 'WP113D_ISOLATED'
# the programs that the methods app / external / srs of the definitions start and that no PATH has
MISSING = ['nosuchcmd', 'getz']


def isolate():
    """runs this script again in new mount and network namespaces in which the installation of EMBOSS cannot be written"""
    if os.environ.get(ISOLATED):
        return
    os.environ[ISOLATED] = '1'
    script = 'mount --bind /usr/share/EMBOSS /usr/share/EMBOSS && mount -o remount,bind,ro /usr/share/EMBOSS && exec "$@"'
    os.execvp('unshare', ['unshare', '-mn', 'sh', '-c', script, 'sh', sys.executable, '-I', os.path.abspath(__file__)] + sys.argv[1:])


def term(ident, name, namespace='data', isa=(), extra=()):
    return '\n'.join(['[Term]', 'id: ' + ident, 'name: ' + name, 'namespace: ' + namespace] + ['is_a: ' + p for p in isa] + list(extra)) + '\n\n'


# our ontology: the prefixes of EDAM (the subclass query goes to the database edam_data ...), no prefix and `edam` (it goes to this database), and a prefix that is no database (it goes to the data resource catalogue)
OBO = ('format-version: 1.2\n\n'
       + term('EDAM_data:9001', 'Own alpha data', extra=['def: "Our alpha thing." []'])
       + term('EDAM_data:9002', 'Own beta data', isa=['EDAM_data:9001 ! Own alpha data'], extra=['def: "Our beta thing." []'])
       + term('EDAM_format:9003', 'Own gamma format', 'format', extra=['synonym: "delta synonym" EXACT []'])
       + term('EDAM_data:9004', 'Own delta record', isa=['EDAM_data:9002', 'EDAM_format:9003'], extra=['alt_id: EDAM_data:9009'])
       + term('9005', 'Plain epsilon term', extra=['def: "words: unprefixed alpha." []'])
       + term('9006', 'Plain zeta', isa=['9005'])
       + term('EDAM_data:0907', 'Own family annotation', isa=['EDAM_data:9001'])
       + term('zz:9007', 'Own eta of nowhere')
       + term('zz:9008', 'Own theta', isa=['zz:9007'])
       + term('edam:9010', 'Own iota self')
       + term('edam:9011', 'Own kappa', isa=['edam:9010'])
       + term('9012', 'Alpha Capital Lambda', isa=['9006'])
       + '[Typedef]\nid: has_input\nname: has input\n\n')


def resource(ident, lines):
    return 'ID      %s\n' % ident + ''.join('%-8s%s\n' % (k, v) for k, v in lines) + '\n'


# our data resource catalogue: the queries of its entries are HTML pages only (a query of a sequence format would be read from the server)
DRCAT = (resource('OwnRes1', [('IDalt', 'AltOne'), ('Acc', 'DB-9001'), ('Name', 'Own resource one'), ('Desc', 'A test resource.'), ('URL', 'http://example.org/one'), ('Cat', 'Own category'), ('Taxon', '9606 | Homo sapiens'),
                              ('EDAMtpc', '0001 | Own topic'), ('EDAMdat', '9001 | Own alpha data'), ('EDAMfmt', '2331 | HTML'), ('Query', 'Own alpha data | HTML | Own alpha data | http://example.org/q?%s'), ('Example', 'Own alpha data | X1')])
         + resource('OwnRes2', [('Acc', 'DB-9002'), ('Name', 'Own resource two'), ('EDAMdat', '9002 | Own beta data'), ('EDAMdat', '9001 | Own alpha data')])
         + resource('OwnRes3', [('IDalt', 'Pfam'), ('Acc', 'DB-0073'), ('Name', 'Own namesake of an installed accession'), ('Desc', 'alpha and beta words'), ('URL', 'http://example.org/three'), ('EDAMdat', '0907 | Protein family annotation')])
         + resource('OwnRes4', [('Name', 'Unprefixed terms'), ('EDAMdat', '9005 | Plain epsilon'), ('EDAMdat', '9010 | iota'), ('EDAMdat', '9012 | lambda'), ('EDAMdat', '9007 | eta')])
         + resource('own.x-5', [('Acc', 'DB-0005'), ('EDAMdat', '9004 | delta'), ('EDAMdat', '9003 | gamma'), ('EDAMdat', '0006 | Data')])
         + resource('ownlast', [('Name', 'Last entry'), ('EDAMtpc', '0003 | Topic')]))
TAXA = {n: W.DB_SOURCES[n] for n in ('nodes.dmp', 'names.dmp', 'merged.dmp', 'delnodes.dmp', 'citations.dmp', 'division.dmp', 'gencode.dmp')}

# sequences with organisms, for a catalogue name that the user has made a sequence database with the index of dbxflat
EMBL = ''.join('ID   %s; SV 1; linear; mRNA; STD; UNC; %d BP.\nXX\nAC   %s;\nXX\nDE   %s\nXX\nOS   %s\nXX\nSQ   Sequence %d BP;\n     %-70s%10d\n//\n' % (i, len(q), a, d, o, len(q), q, len(q))
               for i, a, d, o, q in (('E1', 'X00001', 'first human entry', 'Homo sapiens (human)', 'acgtacgt'), ('E2', 'X00002', 'second mouse entry', 'Mus musculus (house mouse)', 'gggccc'),
                                     ('E3', 'X00003', 'third human entry', 'Homo sapiens (human)', 'ttttaaaacc'), ('E4', 'X00004', 'fourth entry of yeast', 'Saccharomyces cerevisiae', 'atgatgatg')))

# the indexes: (program, database name, resource definition, data files, fields, index directory)
BUILDS = {
    'edam': ('dbxobo', 'edam', 'edamresource', {'own.obo': OBO}, 'id,acc,nam,isa,des,ns', 'idx'),
    'myobo': ('dbxobo', 'myobo', 'edamresource', {'own.obo': OBO}, 'id,acc,nam,isa,des,ns', 'idx'),
    'drcat': ('dbxresource', 'drcat', 'drcatresource', {'own.dat': DRCAT}, 'id,acc,nam,des,edat,etpc', 'idx'),
    'myres': ('dbxresource', 'myres', 'drcatresource', {'own.dat': DRCAT}, 'id,acc,nam,des,edat,etpc', 'idx'),
    'taxon': ('dbxtax', 'taxon', 'taxresource', TAXA, 'id,acc,tax', 'idx'),
    'seq-edam': ('dbxflat', 'edam', 'emblresource', {'seqs.embl': EMBL}, 'id,acc,des,org', 'sidx'),
    'seq-drcat': ('dbxflat', 'drcat', 'emblresource', {'seqs.embl': EMBL}, 'id,acc,des,org', 'sidx'),
    'seq-taxon': ('dbxflat', 'taxon', 'emblresource', {'seqs.embl': EMBL}, 'id,acc,des,org', 'sidx'),
}
INDEXES = {}


def index(work, key):
    """the files of the index `key` (<index directory>/<name>.*) and of the data it was built from"""
    if key not in INDEXES:
        program, name, res, data, fields, idx = BUILDS[key]
        d = os.path.join(work, 'build-' + key)
        os.makedirs(os.path.join(d, idx))
        for n, text in data.items():
            open(os.path.join(d, n), 'w', newline='\n', encoding='latin-1').write(text)
        cmd = [program, '-auto', '-dbname', name, '-dbresource', res, '-directory', '.', '-fields', fields, '-indexoutdir', idx, '-outfile', 'log', '-date', '01/01/24']
        if program == 'dbxflat':
            cmd += ['-idformat', 'EMBL', '-filenames', next(iter(data))]
        elif program != 'dbxtax':                                 # dbxtax indexes the files of the NCBI taxonomy dump by their names
            cmd += ['-standardname', name, '-filenames', next(iter(data))]
        subprocess.run(cmd, cwd=d, env=dict(os.environ, HOME=d, TZ='UTC'), check=True, capture_output=True, stdin=subprocess.DEVNULL)
        files = {idx + '/' + n: open(os.path.join(d, idx, n), encoding='latin-1', newline='').read() for n in sorted(os.listdir(os.path.join(d, idx)))}
        files.update(data)
        INDEXES[key] = files
    return INDEXES[key]


# ---- the definitions of the user ------------------------------------------------------------------------------------------------------------------------

CATALOGUES = {
    'edam': {'type': ['obo', 'Obo', 'OBO'], 'format': ['obo', 'obo', 'OBO'], 'method': 'emboss', 'file': 'own.obo', 'alias': 'myobo',
             'fields': ['id acc nam isa des', 'id acc nam isa des ns', 'nam isa', 'acc nam isa', 'id acc isa', 'id acc nam des', 'id nam', '']},
    'drcat': {'type': ['resource', 'Resource'], 'format': ['drcat', 'drcat', 'DRCAT'], 'method': 'emboss', 'file': 'own.dat', 'alias': 'myres',
              'fields': ['id acc nam des edat etpc', 'id acc nam des edat etpc', 'edat', 'id edat', 'id acc nam des', 'acc nam edat', '']},
    'taxon': {'type': ['taxonomy', 'Taxonomy'], 'format': ['ncbi', 'taxonomy'], 'method': 'embosstax', 'file': None, 'alias': None,
              'fields': ['id acc tax rnk up gc mgc', 'id acc tax', 'id', '']},
}
FAULTY_METHODS = ['gcg', 'nosuchmethod', 'blast', '']
# methods that ask no server here: SOAP (the library is built without it), a definition without url, an OBDA index that is not there; entrez has a built-in address and is left out
SERVERLESS_METHODS = ['wsdbfetch', 'ebeye', 'dbfetch', 'srswww', 'seqhound', 'mrs', 'mrs3', 'mrs4', 'obda', 'obda']


def installation_copy(rnd, db):
    """the definition of emboss.standard, taken over by the user (the installation's data and indexes) with other fields and restrictions"""
    c = CATALOGUES[db]
    a = {'type': rnd.choice(c['type']), 'format': rnd.choice(c['format']), 'method': 'emboss', 'indexdirectory': '$emboss_standard/index/', 'directory': '$emboss_standard/data/', 'fields': rnd.choice(c['fields'][:-1])}
    if db == 'edam' and rnd.random() < 0.5:
        a['namespace'] = rnd.choice(['data', 'format', 'data format', 'data,format', 'topic', 'x'])
    if rnd.random() < 0.2:
        a['caseidmatch'] = 'Y'
    if rnd.random() < 0.2:
        a['exclude'] = rnd.choice(['*.zz', 'EDAM.obo' if db == 'edam' else 'DRCAT.dat', '*.d?t', '*.ob?'])
    if rnd.random() < 0.15:
        a[rnd.choice(['methodquery', 'methodentry', 'methodall'])] = rnd.choice(['emboss', 'srs', 'app'])
    return 'DBNAME %s [\n%s\n]\n' % (db, '\n'.join('  %s: "%s"' % kv for kv in a.items())), {}


def definition(rnd, work, db, plain=0.45, faults=True):
    """(the text of `DBNAME db [...]`, the files it needs): `plain` of them are complete definitions that answer; the others change one or more of the attributes"""
    c = CATALOGUES[db]
    if faults and db != 'taxon' and rnd.random() < 0.14:
        return installation_copy(rnd, db)
    a = {'type': rnd.choice(c['type']), 'format': rnd.choice(c['format']), 'method': c['method'], 'indexdirectory': 'idx', 'directory': '.', 'fields': c['fields'][0]}
    files = {}
    name = db
    if rnd.random() >= plain:
        for _ in range(rnd.choice([1, 1, 1, 2, 2, 3])):
            what = rnd.choice(['fields', 'fields', 'method', 'method', 'method', 'type', 'format', 'index', 'alias', 'case', 'query', 'file', 'extra'] if faults else ['fields', 'alias', 'case', 'extra', 'file'])
            if what == 'fields':
                a['fields'] = rnd.choice(c['fields'])
            elif what == 'method':
                m = rnd.choice(['direct', 'direct', 'direct', 'emblcd', 'app', 'external', 'srs', 'srsfasta', 'url'] + (FAULTY_METHODS if rnd.random() < 0.3 else []))
                if rnd.random() < 0.3:
                    m = rnd.choice(SERVERLESS_METHODS)
                a['method'] = m
                if m == 'obda' and rnd.random() < 0.3:
                    a['indexdirectory'] = rnd.choice(['', '', 'idx/', 'nodir'])
                if m in ('app', 'external') and rnd.random() < 0.8:
                    a['app'] = rnd.choice(['nosuchcmd', 'nosuchcmd', 'nosuchcmd -x=%s'])
                if m == 'srs' and rnd.random() < 0.3:
                    a[rnd.choice(['app', 'namespace', 'organisms', 'identifier'])] = rnd.choice(['nosuchcmd', 'ns1', 'org1,org2', 'gi'])
                if m == 'direct':
                    a['filename'] = c['file'] or 'names.dmp'
            elif what == 'type':
                a['type'] = rnd.choice(['N', 'obo resource', 'resource, obo', 'taxonomy', 'Text', '', c['type'][0] + ' N'])
            elif what == 'format':
                a['format'] = rnd.choice(['', 'fasta', 'drcat', 'obo', 'ncbi', 'unknown', 'nosuchformat'])
            elif what == 'index':
                a['indexdirectory'] = rnd.choice(['', 'nodir', '.'])
            elif what == 'alias' and c['alias']:
                name = c['alias']
                a['dbalias'] = name
            elif what == 'case':
                a['caseidmatch'] = rnd.choice(['Y', 'Y', 'N'])
            elif what == 'query':
                a[rnd.choice(['methodquery', 'methodentry', 'methodall', 'formatquery'])] = rnd.choice(['emboss', 'direct', 'emblcd', 'app', 'srs'] if rnd.random() < 0.85 else [c['format'][0], 'nosuchmethod', 'fasta'])
                if a.get('formatquery') in ('emboss', 'direct', 'emblcd', 'app', 'srs'):
                    a['formatquery'] = c['format'][0]
                a.setdefault('filename', c['file'] or 'names.dmp')
            elif what == 'file':
                a['filename'] = rnd.choice([c['file'] or 'names.dmp', '*.' + (c['file'] or 'x.dmp').split('.')[1], 'nosuch.file', ''])
                if rnd.random() < 0.3:
                    a['exclude'] = rnd.choice(['own.*', '*.zz'])
            else:
                k = rnd.choice(['comment', 'release', 'hasaccession', 'requirements', 'url', 'namespace', 'namespace'])
                a[k] = rnd.choice(['data', 'format', 'data format', 'data,format', 'x'] if k == 'namespace' else ['x', 'N', 'our own catalogue'])
    if a['method'] == 'url' or a['method'] in SERVERLESS_METHODS:
        a.pop('url', None)                                        # a url would be read from a server
    if a.get('indexdirectory') == 'idx' or a.get('indexdirectory') == '.' or 'filename' in a or a['method'] in ('emboss', 'embosstax'):
        built = index(work, name)
        used = {a.get('method'), a.get('methodquery'), a.get('methodentry'), a.get('methodall')}
        if used & {'emboss', 'embosstax', 'emblcd'}:
            files.update(built)
        else:
            files.update({n: t for n, t in built.items() if not n.startswith('idx/')})
    lines = []
    for k, v in a.items():
        if v == '':
            continue
        if k == 'fields' and rnd.random() < 0.3:
            lines += ['  field: "%s"' % f for f in v.split()]
        else:
            lines.append('  %s: "%s"' % (k, v))
    if rnd.random() < 0.15:
        rnd.shuffle(lines)
    return 'DBNAME %s [\n%s\n]\n' % (db, '\n'.join(lines)), files


def configuration(rnd, work, wanted, plain=0.45, faults=True):
    """the .embossrc with the user definitions of the catalogues `wanted`, and their files"""
    text, files = '', {}
    for db in wanted:
        t, f = definition(rnd, work, db, plain, faults)
        text += t
        files.update(f)
    if 'edam' in wanted and rnd.random() < 0.25:                       # the databases of the prefixes of EDAM, redefined as well
        for prefix in rnd.sample(['edam_data', 'edam_format'], rnd.choice([1, 2])):
            t, f = definition(rnd, work, 'edam', 0.8, False)
            text += t.replace('DBNAME edam [', 'DBNAME %s [' % prefix, 1)
            files.update(f)
    files['.embossrc'] = text
    return files


# ---- drfinddata -----------------------------------------------------------------------------------------------------------------------------------------

OWN_WORDS = ['own', 'alpha', 'Alpha', 'beta', 'gamma', 'delta', 'epsilon', 'zeta', 'eta', 'theta', 'iota', 'kappa', 'lambda', 'data', 'family', 'synonym', 'record', 'capital', '9001', '9002', '9003', '9004', '9005',
             '9006', '9007', '9009', '9010', '9012', '0907', 'EDAM_data:9001', 'data_9001', 'alp*', 'del*', '*eta', 'ow?', '900*1', 'own alpha data', 'zzz', 'self', 'nowhere', 'has input']
INSTALLED_WORDS = ['0907', 'clan*', 'pairwise*', '2531', 'phylogenetic*character', 'lipid*structure', 'zzz']
OPERATORS = ['%s|%s', '%s&%s', '%s!%s', '%s^%s', '%s,%s', '%s,%s,%s', '{%s|%s}', '(%s)%.0s']


def keywords(rnd, words):
    w = rnd.choice(words)
    if rnd.random() < 0.18:
        form = rnd.choice(OPERATORS)
        w = form % tuple(rnd.choice(words) for _ in range(form.count('%')))
    return w


def gen_drfinddata(rnd, i, d):
    r = rnd.random()
    wanted = ['edam', 'drcat'] if r < 0.6 else ['edam'] if r < 0.8 else ['drcat'] if r < 0.92 else ['edam', 'drcat', 'taxon']
    files = configuration(rnd, d, wanted)
    # an ontology or a catalogue of the installation answers, not ours: no definition of the user, or a definition that names the files of the installation
    definitions = dict(re.findall(r'(?ms)^DBNAME (\w+) \[(.*?)^\]', files['.embossrc']))
    installed = {db for db in ('edam', 'drcat') if db not in wanted or '$emboss_standard' in definitions[db]}
    words = INSTALLED_WORDS if 'edam' in installed else OWN_WORDS
    args = ['-query', keywords(rnd, words)]
    if rnd.random() < 0.45:
        args.append(rnd.choice(['-nosubclasses', '-nosubclasses', '-subclasses']))
    if rnd.random() < 0.1:
        args.append('-sensitive')
    r = rnd.random()
    if r < 0.7:
        args += ['-outfile', 'stdout']
    elif r < 0.8:
        args += ['-outfile', 'out.res']
    fmt = rnd.choice(['list', 'list', 'list', 'basic', 'drcat', None])
    if installed:
        fmt = rnd.choice(['list', 'list', 'basic'])                   # the installed catalogue answers with long entries
    if fmt:
        args += ['-oformat_outfile', fmt]
    return args, files, {'rc_home': True, 'missing': MISSING}


# ---- dbtell ---------------------------------------------------------------------------------------------------------------------------------------------

NAMES = ['OwnRes1', 'ownres1', 'OWNRES2', 'OwnRes2', 'OwnRes3', 'OwnRes4', 'own.x-5', 'ownlast', 'AltOne', 'DB-9001', 'db-9002', 'DB-0005', 'DB-0073', 'Pfam', 'PDB', 'edam', 'drcat', 'taxon', 'nosuch', 'ownres*', 'OwnRes?',
         'own*', '*last', 'id:OwnRes1', 'acc:DB-9001', 'nam:Last', 'OwnRes1|OwnRes2', 'OwnRes1,OwnRes2', '{OwnRes1|ownlast}', 'ownres1&ownres2', 'edat:9001', 'des:alpha', 'xyz:abc', 'own.x', 'EDAM_data', 'myres']


def gen_dbtell(rnd, i, d):
    r = rnd.random()
    wanted = ['drcat'] if r < 0.6 else ['edam', 'drcat'] if r < 0.75 else ['taxon', 'drcat'] if r < 0.85 else [rnd.choice(['edam', 'taxon'])]
    files = configuration(rnd, d, wanted, plain=0.5)
    if not rnd.random() < 0.12:                                       # dbtell needs no index data of the other databases
        files = {n: t for n, t in files.items() if '.embossrc' == n or 'drcat' in wanted}
    name = rnd.choice(NAMES if rnd.random() < 0.85 else wanted)
    args = ['-database', name]
    if rnd.random() < 0.25:
        args.append('-full')
    r = rnd.random()
    if r < 0.5:
        args += ['-outfile', 'stdout']
    elif r < 0.65:
        args += ['-outfile', 'out.txt']
    return args, files, {'rc_home': True, 'missing': MISSING}


# ---- seqret ---------------------------------------------------------------------------------------------------------------------------------------------

CAUGHT = ['OwnRes1', 'ownres2', 'AltOne', 'DB-9001', 'ownlast', 'own.x-5', 'OwnRes4', 'nosuch', 'Pfam', 'nosuchres', 'DB-0073']
SEQS = '>s1 first\nACGTACGTTAGC\n>s2 second\nGGGTTTAAACCC\n>9606 third\nATATATGCGC\n'


def usa(rnd):
    name = rnd.choice(CAUGHT)
    ident = rnd.choice(['x', 'X1', 's1', 's*', 'OwnRes1', 'id:x', 'acc:DB-1', 'zz'])
    form = rnd.choice(['{n}:{i}', '{n}:{i}', '{n}:{i}', '{n}', '{n}-id:{i}', '{n}{{{i}}}', '{n}%3', '{n}-{i}', '{n}:', 'fasta::{n}:{i}', '{n}:{i}[1:3]', '{n}[2:4]', '{n}-acc:{i}', '{n}:{i}|zz', 'embl::{n}'])
    return name, form.format(n=name, i=ident)


def sequence_definition(rnd, work, db):
    """(a user database of a catalogue name that holds sequences, its files, the queries of it): a FASTA file read directly, or an EMBL file with the index of dbxflat and, mostly, a restriction to organisms"""
    if rnd.random() < 0.5:
        lines = ['  type: "N"', '  format: "fasta"', '  method: "direct"', '  directory: "."', '  filename: "seqs.fa"']
        if rnd.random() < 0.3:
            lines.append('  fields: "id acc"')
        if rnd.random() < 0.2:
            lines[2] = '  method: "%s"' % rnd.choice(['nosuchmethod', 'app', 'srs', ''])
            lines = [x for x in lines if x != '  method: ""']
        if rnd.random() < 0.2:                                    # a restriction turns a query of everything into a query of the field org, tax or ns
            lines.append('  %s: "%s"' % (rnd.choice(['organisms', 'organisms', 'namespace']), rnd.choice(['Homo sapiens', 'data', 'x y'])))
            if rnd.random() < 0.3:
                lines.append('  field: "%s"' % rnd.choice(['org', 'tax', 'ns']))
        queries = [':s1', ':9606', ':*', '', ':zz', '-id:s2', ':acc:s1', '{s1}', ':s*', ':s1,s2']
        files = {'seqs.fa': SEQS}
    else:
        lines = ['  type: "N"', '  format: "embl"', '  method: "emboss"', '  indexdirectory: "sidx"', '  directory: "."', '  fields: "id acc des org"']
        if rnd.random() < 0.8:
            lines.append('  organisms: "%s"' % rnd.choice(['Homo sapiens', 'homo SAPIENS', 'Mus musculus', 'human', 'Homo sapiens,Mus musculus', 'Homo sapiens|Saccharomyces cerevisiae', 'viruses', 'house mouse;human',
                                                            'Homo,sapiens', 'Homo*', 'human mouse', 'Saccharomyces cerevisiae']))
        queries = [':E1', ':E2', ':E4', ':*', '', ':zz', '-des:entry', '-des:human', '-org:human', '-acc:X0000*', ':E1,E2', ':{E1|E4}', '-id:E?', ':X00003', '-des:entry&yeast', ':E*', '-key:alpha', ':acc:X00002']
        files = index(work, 'seq-' + db)
    return 'DBNAME %s [\n%s\n]\n' % (db, '\n'.join(lines)), dict(files), queries


def gen_usa(rnd, d):
    r = rnd.random()
    if r < 0.5:                                                       # a name that is no database: the catalogue
        files = configuration(rnd, d, ['drcat'], plain=0.35)
        name, value = usa(rnd)
        if rnd.random() < 0.3:
            files['drcat'] = SEQS
        if rnd.random() < 0.35:
            files[name] = SEQS
    elif r < 0.62:                                                     # the catalogue databases as sources of a sequence query
        db = rnd.choice(['edam', 'drcat', 'taxon'])
        files = configuration(rnd, d, [db], plain=0.5)
        value = db + rnd.choice([':alpha', ':OwnRes1', ':9606', '', ':*', '-nam:alpha', '-id:9001', '{9606}', ':nam:alpha', ':zz', '-isa:9001'])
    else:                                                             # a catalogue name that the user has made a sequence database
        db = rnd.choice(['edam', 'drcat', 'taxon'])
        text, files, queries = sequence_definition(rnd, d, db)
        files['.embossrc'] = text
        value = db + rnd.choice(queries)
    args = ['-sequence', value, '-outseq', 'stdout']
    return args, files, {'rc_home': True, 'missing': MISSING}


DATA_VALUES = {
    'obo': ['edam:9001', 'edam:EDAM_data:9001', 'edam:id:9002', 'edam:nam:alpha', 'edam:nam:own', 'edam:acc:data_9001', 'edam:*', 'edam:900*', 'edam', 'edam-nam:data', 'edam-isa:9001', 'edam{nam:beta}', 'edam:ns:format',
            'edam:des:words', 'edam:!9001', 'edam:9001|9003', 'edam:nam:own&nam:data', 'edam:zz', 'edam:Alpha', 'edam:EDAM_FORMAT:9003', 'edam:9009', 'edam_data:9002', 'edam_format:gamma', 'drcat:OwnRes1'],
    'resource': ['drcat:OwnRes1', 'drcat:ownres2', 'drcat:AltOne', 'drcat:acc:DB-9001', 'drcat:nam:resource', 'drcat:nam:own', 'drcat:*', 'drcat:own*', 'drcat', 'drcat-edat:9001', 'drcat-edat:0907', 'drcat{id:ownlast}',
                 'drcat:des:alpha', 'drcat:OwnRes1|OwnRes2', 'drcat:!own*', 'drcat:zz', 'drcat:Pfam', 'drcat:OWNRES1', 'drcat:etpc:0001', 'edam:9001'],
    'taxon': ['taxon:9606', 'taxon:1', 'taxon:2', 'taxon:acc:7', 'taxon:tax:Homo*', 'taxon:tax:human', 'taxon:*', 'taxon', 'taxon:9606,2', 'taxon:{9606|2}', 'taxon:!1', 'taxon:999', 'taxon-id:9606', 'taxon:tax:bacteria', 'taxon:rnk:species'],
}


def data_input(work):
    def query(rnd, t, name):
        """the input `t` of the synthetic ACD file: the attributes, the value, the files of the run and the qualifiers"""
        attrs = [('standard', 'Y')]
        if rnd.random() < 0.3:
            attrs.append(('nullok', 'Y'))
        if rnd.random() < 0.3:
            attrs.append(('entry', rnd.choice(['Y', 'N'])))
        if rnd.random() < 0.15:
            attrs.append(('maxreads', rnd.choice(['1', '2', '3'])))
        db = {'obo': 'edam', 'resource': 'drcat', 'taxon': 'taxon'}[t]
        value = rnd.choice(DATA_VALUES[t])
        wanted = [db] if value.startswith(db) else [db, value.split(':')[0].split('_')[0]]
        files = configuration(rnd, work, wanted, plain=0.6)
        qualifiers = []
        if rnd.random() < 0.05:
            qualifiers = ['-iquery_zzdata', rnd.choice(['id:zz', 'nam:alpha', '9001', 'id:9606'])]
        return attrs, value, files, qualifiers
    return query


def gen_seqret(rnd, i, d):
    if rnd.random() < 0.68:
        return gen_usa(rnd, d)
    args, files, extra = W.make(rnd, 'catalogue', [rnd.choice(['obo', 'obo', 'resource', 'resource', 'taxon'])], query=data_input(d))
    extra.pop('prog')
    extra.pop('type')
    extra['rc_home'] = '.embossrc' in files
    extra['missing'] = MISSING
    return args, files, extra


def endless(out):
    """a walk over the descendants of a term that is its own descendant ends only when the reference has no file descriptor left (at a point that depends on ulimit -n): such a row is stored as one that never ends"""
    with gzip.open(out, 'rt', encoding='utf-8') as fh:
        rows = [json.loads(line) for line in fh]
    for r in rows:
        if 'Too many open files' in r['err']:
            r.update(rc=-25, hang=True, out='', err='', outfiles={})
    W.write_rows(out, rows)


GENS = {'drfinddata': gen_drfinddata, 'dbtell': gen_dbtell, 'seqret': gen_seqret}

if __name__ == '__main__':
    isolate()
    prog = sys.argv.pop(1)
    out = sys.argv[1]
    if os.path.isabs(out) or '..' in out.replace('\\', '/').split('/') or out.startswith('~'):
        raise SystemExit('refused: the output path must be relative to the work directory (no absolute path, no .., no ~)')
    W.PROGRAMS['catalogue'] = ['seqret']
    L.enable_unbounded()
    L.main(prog, GENS[prog], 330)
    endless(out)
