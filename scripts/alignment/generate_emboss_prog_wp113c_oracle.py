#!/usr/bin/env python3
"""B09 WP113c (R15-13c) oracle of `dbtell -server` of a DEFINED server and of the configuration parser it rests on (ajnam.c: ajNamDbDetailsSvr, ajNamDatabaseServer, namSvrCacheOpen / namSvrCacheParse, namListParse).
Every file is our own, generated here: the SERVER blocks, databases, aliases and variables of a `.embossrc` (HOME = the work directory; `<WORK>` in the messages), the server cache files of the user (`.embossdata/`) and those of the
installation. The installation files of a row (the field 'install': name -> text) are put over /usr/share/EMBOSS by a READ-ONLY overlay mount inside a private mount namespace (`unshare -m`; needs root): the installation itself is
never written, and the cache files server.* of the installation (third-party data) are hidden by whiteouts, so that no run can read them: a row has those of its field 'install' only.
    <program> -auto ARGS ...      every row: arguments, files, installation files, standard output, error stream, exit status, written files (see emboss_prog_oracle_lib.py)
Sets: `dbtell.server` (dbtell -server), `dbtell.config` and `showdb.config` (the parser of the configuration files: definitions without "[", INCLUDE, punctuation of keywords, the variables of the installation).
The generator writes only into its own temporary directory; it REFUSES (SystemExit) an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_emboss_prog_wp113c_oracle.py SET OUT.jsonl.gz [n] [seed]      (needs EMBOSS 6.6.0; OUT is a relative path without `..`)"""
import os, re, stat, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_wp113db_oracle as DB  # noqa: E402

TOP = [None]          # the directory of the installation files of the current row
MOUNT = 'mount -t overlay overlay -o lowerdir="$1":/usr/share/EMBOSS /usr/share/EMBOSS && shift && exec "$@"'
L.launcher = lambda prog, edata: ['unshare', '-m', 'sh', '-c', MOUNT, 'sh', TOP[0], prog]

STANDARD_SERVERS = ['srs', 'dkfz', 'ensembl', 'ensemblgenomes', 'das', 'biomart', 'mrs', 'mrs4', 'mrs3', 'entrez', 'dbfetch']
REAL_FILES = ['server.' + s for s in ['biomart', 'dasregistry', 'dbfetch', 'dkfz', 'ebeye', 'ensembl', 'ensemblgenomes', 'entrez', 'mrs', 'mrs3', 'mrs4', 'srs', 'wsdbfetch']]
SERVERS = ['mysrv', 'Srv2', 'lab', 'data_srv', 'remote1', 'xsrv', 'ws']
DBS = ['db1', 'db2', 'DbThree', 'unilocal', 'embl', 'taxon', 'genes', 'x1', 'swiss', 'my_db', 'drcat', 'edam', 'go', 'ab', 'zz9']
ALIASES = ['al1', 'AL1', 'mine', 'prot', 'a.very.long.alias.name', 'x:y', 'al_2', 'z', 'MyAl']
DATES = ['2024-01-01 10:00:00', '2024-01-01 10:00:01', '2024-01-01 09:59:59', '2024-01-02', '2023-12-31 23:59:59', '2025', '1999-06-15 12:00:00', '99-06-15', '2024-13-45 25:61:61', '2024-00-00', '', 'today',
         '  2024-03-04', '+2024-1-1', '-5-01-01', '2024/01/02', '2024-01-02x', '20240102', '9999-12-31', '1899-12-31', '1899-12-30', '70-01-01', '2024-1-1\t0:0:0', '2024 - 01 - 03', '1900-01-01', '2024-01-01 24:00', '2038-01-19 03:14:08']
SVR_TYPES = ['N', 'P', 'Nucleotide', 'Protein', 'Sequence', 'Taxonomy', 'Obo', 'Url', 'n', 'p', 'xyz', '']
SVR_METHODS = ['srs', 'srswww', 'ebeye', 'dbfetch', 'wsdbfetch', 'entrez', 'mrs', 'das', 'ensembl', 'biomart', 'direct', 'emboss', 'blast', 'url', 'seqhound', 'nosuch']


def attr(rnd, key, value):
    return DB.attr(rnd, key, DB.q(rnd, value))


def server_block(rnd, name, cachefile):
    """a SERVER definition of our own: the attributes a server can have (and some it cannot)"""
    if cachefile is None and rnd.random() < 0.07:
        return 'SERVER %s ]' % name
    pieces = []
    if rnd.random() < 0.8:
        t = rnd.choice(SVR_TYPES)
        pieces.append(DB.attr(rnd, 'type', DB.q(rnd, t) if t else '""'))
    r = rnd.random()
    if r < 0.6:
        pieces.append(attr(rnd, 'method', rnd.choice(SVR_METHODS)))
    elif r < 0.8:
        for key in ('methodentry', 'methodquery', 'methodall'):
            if rnd.random() < 0.55:
                pieces.append(attr(rnd, key, rnd.choice(SVR_METHODS)))
    if rnd.random() < 0.5:
        pieces.append(attr(rnd, 'comment', rnd.choice(['our own server', 'lab server', 'x'])))
    if rnd.random() < 0.5:
        pieces.append(attr(rnd, 'url', 'http://example.org/' + name))
    if rnd.random() < 0.25:
        pieces.append(attr(rnd, 'format', rnd.choice(['fasta', 'embl', 'nosuchformat'])))
    for key, values, p in (('field', ['id', 'acc ! accession', 'des ! words'], 0.2), ('taxon', ['9606 ! human', '1 all'], 0.15), ('edamid', ['1176 ! identifier'], 0.1), ('edamtpc', ['0089 ! topic'], 0.08),
                           ('special', ['one', 'two'], 0.06)):
        if rnd.random() < p:
            for _ in range(rnd.randint(1, 2)):
                pieces.append(attr(rnd, key, rnd.choice(values)))
    for key, p in (('directory', 0.15), ('proxy', 0.08), ('httpversion', 0.06), ('identifier', 0.06), ('accession', 0.05), ('sequence', 0.04), ('return', 0.04), ('view', 0.04), ('cachedirectory', 0.08), ('serverversion', 0.05),
                   ('release', 0.04), ('example', 0.03), ('nosuchattr', 0.04), ('fields', 0.03)):
        if rnd.random() < p:
            pieces.append(attr(rnd, key, rnd.choice(['v', 'two words', '1.0'])))
    if rnd.random() < 0.05:
        pieces.append(attr(rnd, rnd.choice(['comment', 'method', 'url']), 'again'))
    if cachefile is not None:
        pieces.insert(rnd.randint(0, len(pieces)), DB.attr(rnd, 'cachefile', DB.q(rnd, cachefile) if cachefile else '""'))
    if rnd.random() < 0.25:
        rnd.shuffle(pieces)
    if rnd.random() < 0.1:
        return 'SERVER %s [ %s ]' % (name, ' '.join(p.strip() for p in pieces))
    return '\n'.join(['SERVER %s [' % name] + pieces + [']'])


def cache_body(rnd, includes):
    """the definitions of a cache file: DBNAME and ALIAS entries, comments, INCLUDE, and text the parser does not take"""
    names = rnd.sample(DBS, rnd.randint(0, 5))
    block = []
    for n in names:
        if rnd.random() < 0.12:
            block.append(rnd.choice(['DBNAME %s [ ]' % n, 'DBNAME %s ]' % n, 'DBNAME %s type: N method: direct ]' % n, 'DBNAME %s [ type: N method: ensembl ]' % n, 'DBNAME %s [ comment: "only" ]' % n,
                                     'DBNAME %s [ methodentry: ebeye ]' % n, 'db %s [ type: protein method: srs ]' % n, 'dbn: %s [ type: P methodquery: mrs ]' % n]))
        else:
            block.append(DB.database(rnd, n, [], rnd.random() < 0.75))
        r = rnd.random()
        if r < 0.08:
            block.append(rnd.choice(['# a comment', '', '  # indented']))
        elif r < 0.12:
            block.append('DBNAME %s [ type: N method: direct format: fasta comment: "second" ]' % rnd.choice([n, n.upper()]))
    if rnd.random() < 0.15:
        block.insert(rnd.randint(0, len(block)), 'ALIAS %s %s' % (rnd.choice(ALIASES), rnd.choice(DBS)))
    if rnd.random() < 0.04:
        block += ['ALIAS twice one', 'ALIAS TWICE two']
    if includes and rnd.random() < 0.5:
        block.insert(rnd.randint(0, len(block)), 'INCLUDE %s' % rnd.choice(includes))
    if rnd.random() < 0.18:
        damaged = ['SERVER s [ type: N ]', 'SET x y', 'IF x', 'ENDIF', 'RESOURCE r [ ]', 'FOO', '::', ':', '] extra', 'DBNAME', 'DBNAME q1 [ type: N', 'DBNAME q2 [ comment: "open ]', "DBNAME q3 [ comment: 'a b' type: N ]",
                   'DBNAME q4 [ bad: 1 type: N ]', 'DBNAME q5 [ type N method direct ]', 'DBNAME q6 [ comment: " ]', 'DBNAME 1bad [ type: N ]', 'DBNAME q7 [ type:: N ]', 'DBNAME q8 [ type: ] DBNAME q9 [ "zz" ]',
                   'ALIAS one', 'DBNAME q10 [ type: N type: P method: direct method: srs ]', 'DBNAME q11 [ field: a field: "b ! c" taxon: 1 ]', 'DBNAME q12 [ directory: $nosuchvar comment: $myvar ]',
                   'DBNAME:: q13 [ ]', 'DBNAME q14 [ type: "N" ]]', 'include', 'DBNAME q15 [ method: direct type: ', 'DBNAME q16 [ type: ] ALIAS a1 "b c"', 'DBNAME q17 [ x y ]']
        for _ in range(rnd.choice([1, 1, 2])):
            block.insert(rnd.randint(0, len(block)), rnd.choice(damaged))
    if rnd.random() < 0.012:
        block.insert(rnd.randint(0, len(block)), rnd.choice(['DBNAME ]', 'DBNAME [ ]', 'ALIAS ab "c d"']))       # faults of the reference: the port refuses
    return names, '\n'.join(block) + '\n'


def first_line(rnd, cachename):
    name = cachename.rsplit('/', 1)[-1] if rnd.random() < 0.05 else cachename
    r = rnd.random()
    date = rnd.choice(DATES)
    if r < 0.8:
        return '# %s %s' % (name, date)
    return rnd.choice(['#%s %s' % (name, date), '%s %s' % (name, date), '##  %s\t%s' % (name, date), '# wrong %s' % date, '# %s' % name, '', '#', '#  ', '# %s %s' % (name.upper(), date), '\t# %s # %s' % (name, date),
                       '# %s#%s' % (name, date)])


def cache_text(rnd, cachename, includes):
    names, body = cache_body(rnd, includes)
    if rnd.random() < 0.03:
        return names, ''
    text = first_line(rnd, cachename) + '\n' + body
    if rnd.random() < 0.06:
        text = text.replace('\n', '\r\n')
    return names, text


def gen_server(rnd, i, d):
    files, install, rc = {}, {}, []
    variables = []
    if rnd.random() < 0.15:
        variables.append('cf')
        rc.append('SET cf %s' % rnd.choice(['server.var', 'varcache', 'sub/varcache']))
    include_names = []
    if rnd.random() < 0.12:
        include_names = ['more.db', 'nofile.db', './more.db', 'mo?e.db', 'inc/more.db', '~/more.db']
        text = rnd.choice(['DBNAME inc1 [ type: N method: direct format: fasta ]\n', 'ALIAS incal %s\n' % rnd.choice(DBS), 'DBNAME inc2 [ type: N\n', 'SET incvar x\nDBNAME inc3 ]\n', 'BADWORD x\n', ''])
        files['more.db'] = text
        if rnd.random() < 0.5:
            files['inc/more.db'] = 'DBNAME inc4 [ type: P method: srs comment: "included" ]\n'

    standard = rnd.random() < 0.3
    if standard:
        server = rnd.choice(STANDARD_SERVERS)
        cachefile = None
        default_cache = 'server.dasregistry' if server == 'das' else 'server.%s' % server          # the attribute cachefile of emboss.standard
        if rnd.random() < 0.25:                                   # the user's own definition replaces the standard one
            cachefile = rnd.choice([None, 'own.%s' % server, 'server.%s' % server])
            rc.append(server_block(rnd, server, cachefile))
            default_cache = None
    else:
        server = rnd.choice(SERVERS)
        r = rnd.random()
        if r < 0.55:
            cachefile = None
        elif r < 0.63:
            cachefile = rnd.choice(['own.cache', 'server.other', 'My.Cache', 'server.ensembl', 'server.srs'])
        elif r < 0.71:
            cachefile = rnd.choice(['sub/own.cache', './own.cache', '//own.cache', 'sub//own.cache', 'sub/../own.cache', '../own.cache', 'own.cache/', 'nodir/own.cache', 'own.cache/x', '/own.cache', '../../own.cache'])
        elif r < 0.78:
            cachefile = rnd.choice(['own*', 'own.cach?', 'o*n.cache', 'zzno*', 'sub/own*', 'no?dir/own.cache', 'own.cache.?'])
        elif r < 0.82:
            cachefile = rnd.choice(['own.cache|', 'nosuchcmd_wp113c|', 'emboss.standard|', 'sub|', '|', 'own.cache -x|'])
        elif r < 0.855:
            cachefile = rnd.choice(['.', 'sub', 'data', 'sub/', '..'])
        elif r < 0.9:
            cachefile = '$cf' if variables else '$nosuchvar'
        elif r < 0.93:
            cachefile = ''
        elif r < 0.94:
            cachefile = 'emboss.standard'
        else:
            cachefile = rnd.choice(['a cache', 'c#1', 'c.[x]'])
        default_cache = None
        if rnd.random() < 0.93:
            rc.append(server_block(rnd, server, cachefile))
            if rnd.random() < 0.06:
                rc.append(server_block(rnd, rnd.choice([server, server.upper(), 'another']), rnd.choice([None, cachefile])))
        else:
            rc.append('SERVER otherone [ method: srs type: N ]')                     # the server of the command line is not defined

    typed = server if rnd.random() < 0.88 else rnd.choice([server.upper(), server.capitalize(), server.lower()])
    cachename = cachefile if cachefile else (default_cache or 'server.' + typed)
    if cachefile == '$cf' and variables:
        cachename = rc[0].split()[2]

    # the cache files: of the installation and / or of the user
    where = rnd.choice(['system', 'user', 'both', 'both', 'both', 'none'])
    names = []
    target = cachename
    if any(c in cachename for c in '*?'):
        head, _, _ = cachename.rpartition('/')
        target = (head + '/' if head else '') + rnd.choice(['own.cache', 'own.cache.1', 'own.cachZ'])
        if any(c in head for c in '*?'):
            target = 'own.cache'
    plain = os.path.normpath(target).lstrip('/')
    if '|' in target:
        plain = target.rstrip('|').split(' ')[0].lstrip('/')
    usable = plain not in ('', '.', '..', 'data', 'sub', 'emboss.standard') and not plain.startswith('..')
    if target.endswith('/x'):
        plain = target[:-2]
    if usable:
        date = rnd.choice(DATES)
        for place in (['system', 'user'] if where == 'both' else [] if where == 'none' else [where]):
            n, text = cache_text(rnd, target, include_names)
            names += n
            if rnd.random() < 0.12 and text:
                text = '# %s %s\n' % (target, date) + text.split('\n', 1)[1]                 # equal dates
            if place == 'system':
                install[plain] = text
            else:
                files['.embossdata/' + plain] = text
    if cachefile in ('sub', 'sub/'):
        files['.embossdata/sub/y'] = 'x\n'
        if rnd.random() < 0.5:
            install['sub/y'] = 'x\n'
    if cachefile == 'data' and rnd.random() < 0.5:
        install['data/own.dat'] = 'x\n'
    if cachefile and ('..' in cachefile) and rnd.random() < 0.7:
        files.setdefault('.embossdata/sub/keep', '')
        install.setdefault('sub/keep', '')
    # the cache file of the installation of a public server is the row's own file (the files of the installation are hidden)
    for real in (cachename, 'server.' + typed, default_cache or ''):
        if real in REAL_FILES and real not in install and rnd.random() < 0.8:
            n, text = cache_text(rnd, real, include_names)
            names += n
            install[real] = text

    # aliases of the configuration (ajNamAliasDatabase looks at the databases of the configuration; -full lists the aliases)
    pool = names or DBS
    for _ in range(rnd.choice([0, 0, 1, 1, 2, 4])):
        target_db = rnd.choice(pool + ['taxon', 'edam', 'go'])
        rc.append('ALIAS %s %s' % (rnd.choice(ALIASES), rnd.choice([target_db.lower(), target_db.lower(), target_db, target_db.upper()])))
    if rnd.random() < 0.1:
        rc.append(DB.database(rnd, rnd.choice(DBS), [], True))                       # a database of the configuration of the same name: the server's is told
    r = rnd.random()
    if r < 0.8 and names:
        database = rnd.choice(names)
        if rnd.random() < 0.25:
            database = rnd.choice([database.upper(), database.lower(), database.capitalize()])
    elif r < 0.9:
        database = rnd.choice(ALIASES)
    else:
        database = rnd.choice(DBS + ['nosuch', 'uniprot', 'embl', 'inc1', 'inc3', 'q1', 'q5', 'q8', 'q9', 'q10', 'q11'])
    full = rnd.random() < 0.3
    if rnd.random() < 0.15:                                   # aliases of the database that is asked for: -full lists them
        full = True
        for alias in rnd.sample(ALIASES + ['q', 'alias_of_it', 'b2'], rnd.randint(1, 4)):
            rc.append('ALIAS %s %s' % (alias, database.lower() if rnd.random() < 0.9 else database))
        if rnd.random() < 0.3:
            rc.append('ALIAS %s %s' % (rnd.choice(['AL1', 'MINE', 'Q']), database.lower()))        # a later definition of an alias gives its spelling
    if rnd.random() < 0.06:
        rc = ['IFDEF %s' % rnd.choice(['emboss_sql', 'emboss_mysql', 'emboss_postgresql', 'emboss_axis2c', 'nosuchvar'])] + rc + ['ENDIF']
    files['.embossrc'] = '\n'.join(rc) + '\n'
    if rnd.random() < 0.2 and rc and not rc[0].startswith('IFDEF'):      # a part of the definitions is in the site's file of the installation (emboss.default), read first
        k = rnd.randint(1, len(rc))
        install['emboss.default'] = '\n'.join(rc[:k]) + '\n'
        if rc[k:]:
            files['.embossrc'] = '\n'.join(rc[k:]) + '\n'
        else:
            del files['.embossrc']
    args = ['-database', database, '-server', typed if rnd.random() < 0.96 else rnd.choice(['', 'nosuch', 'ebeye'])]
    if full:
        args.append('-full')
    r = rnd.random()
    if r < 0.3:
        args += ['-outfile', 'stdout']
    elif r < 0.45:
        args += ['-outfile', 'out.txt']
    return args, files, install


INCLUDED = ['DBNAME inc1 [ type: N method: direct format: fasta ]\n', 'DBNAME inc2 [ type: N\n', 'ALIAS incal db1\n', 'SET incvar x\nDBNAME inc3 ]\n', 'BADWORD x\n', '', 'DBNAME inc4 type: P method: srs ]\n',
            'SERVER incsrv [ method: srs type: N ]\n', 'IFDEF incvar\nDBNAME inc5 [ type: N ]\nENDIF\n', 'INCLUDE other.db\n', 'DBNAME inc6 [ comment: "x" ]\nDBNAME inc7 [ comment: "y ]\n']


def config_piece(rnd, i, files):
    n = rnd.choice(DBS)
    r = rnd.randrange(20)
    if r == 0:
        return n, rnd.choice(['DBNAME:: %s [ type: N method: direct format: fasta ]', 'DBNAME %s [ type:: N format: fasta method: direct ]', 'DBNAME: %s [ type: N format:: fasta method: direct ]',
                              'dbn: %s [ type: N method: direct format: fasta ]', 'DB %s [ type: P method: srs format: fasta ]']) % n
    if r == 1:
        return n, rnd.choice([': ab', ':', ':: x', ': %s val' % n, 'e: v1 %s' % n, 's v2 x', 'se: v3 y', 'r %s [ type: Resource ]' % n, 'a al9 %s' % n, 'i nofile', 'if: emboss_sql\nendif', 'el', 'en'])
    if r == 2:
        return n, rnd.choice(['DBNAME %s ]' % n, 'DBNAME %s type: N method: direct format: fasta ]' % n, 'DBNAME %s comment: "no bracket" ]' % n, 'DBNAME %s [ ]' % n, 'DBNAME [ %s type: N method: direct format: fasta ]' % n])
    if r == 3:
        return n, rnd.choice(['SERVER s%d type: N method: srs ]' % i, 'SERVER s%d ]' % i, 'SERVER s%d [ ]' % i, 'SERVER s%d comment: "x" ]\nDBNAME %s [ type: N method: direct format: fasta ]' % (i, n),
                              'RESOURCE res%d ]' % i, 'RESOURCE res%d type: Index ]' % i, 'RESOURCE res%d [ ]' % i])
    if r == 4:
        guard = rnd.choice(['emboss_mysql', 'emboss_sql', 'emboss_postgresql', 'emboss_axis2c', 'mysql', 'sql', 'EMBOSS_SQL', 'emboss_hts'])
        kind = rnd.choice(['IFDEF', 'IFDEF', 'IF'])
        return n, '%s %s\nDBNAME %s [ type: N method: direct format: fasta comment: "guarded" ]\nELSE\nDBNAME %s [ type: P method: srs format: fasta comment: "else" ]\nENDIF' % (kind, guard, n, n)
    if r in (5, 6, 7):
        files.setdefault('inc.db', rnd.choice(INCLUDED).replace('inc1', n if rnd.random() < 0.5 else 'inc1'))
        files.setdefault('sub/i1.db', rnd.choice(INCLUDED))
        if rnd.random() < 0.4:
            files.setdefault('other.db', rnd.choice(['DBNAME oth [ type: N method: direct format: fasta ]\n', 'INCLUDE inc.db\n', 'ALIAS oa db1\n']))
        spec = rnd.choice(['inc.db', 'inc.db', 'inc.db', 'sub/i1.db', './sub//i1.db', '~/inc.db', '"inc.db"', 'sub/*.db', 'in?.db', 'nofile', 'sub/nofile.db', 'zz*.db', '~/nofile', '~nosuchuser_wp113c/x', '$incvar', '$nosuchvar',
                           'inc.db/', 'inc.db/x', 'nodir/inc.db', 'sub/../inc.db', '/usr/share/EMBOSS/nosuch', 'sub', '.', 'nosuch:cmd|', './inc.db|', './sub|', './nodir/x|'])
        if spec in ('sub', '.') and rnd.random() < 0.6:
            spec = 'inc.db'
        piece = 'INCLUDE %s' % spec
        if rnd.random() < 0.2:
            piece += '\nINCLUDE %s' % rnd.choice([spec, 'inc.db'])
        if spec == '$incvar':
            piece = 'SET incvar inc.db\n' + piece
        return rnd.choice([n, 'inc1', 'inc3', 'inc4', 'inc5', 'oth']), piece
    if r == 8:
        a = rnd.choice(['al1', 'Al1', 'AL1', 'mine'])
        return n, 'DBNAME %s [ type: N method: direct format: fasta ]\nALIAS al1 %s\nALIAS %s %s' % (n, n.lower(), a, rnd.choice([n.lower(), n.lower(), n]))
    if r == 9:
        return n, rnd.choice(['DBNAME %s [ type: N method: direct format: fasta comment: " ]' % n, 'SET v "', 'ALIAS q "\nDBNAME %s [ type: N method: direct format: fasta ]' % n,
                              "DBNAME %s [ type: ' method: direct format: fasta ]" % n, 'DBNAME %s [ comment: "a b c" type: N method: direct format: fasta ]' % n])
    if r == 10:
        return n, rnd.choice(['DBNAME %s [ type:' % n, 'DBNAME %s [ type: N comment:' % n, 'DBNAME %s [ comment: "open ]' % n, 'SERVER s%d [ method:' % i, 'DBNAME %s [ type: N method: direct format:' % n])
    if r == 11:
        return n, rnd.choice(['DBNAME %s [ "zz" ]' % n, 'DBNAME %s [ comment: c ] ]' % n, 'DBNAME %s [ type: N type: P method: direct format: fasta ]' % n])
    if r == 12 and rnd.random() < 0.15:
        return n, rnd.choice(['DBNAME ]', 'SERVER ]', 'RESOURCE ]', 'DBNAME [ ]'])                  # faults of the reference: the port refuses
    return n, DB.database(rnd, n, [], rnd.random() < 0.7)


def gen_config(rnd, i, showdb):
    files, pieces, names = {}, [], []
    if i in (3, 77, 150):                                                                          # aliases that lead back to themselves: the reference never stops (dbtell), the port refuses
        files['.embossrc'] = 'DBNAME db1 [ type: N method: direct format: fasta ]\nALIAS aa bb\nALIAS bb %s\n' % ('cc\nALIAS cc aa' if i == 77 else 'aa')
        return ([] if showdb else ['-database', 'aa']), files, {}
    for _ in range(rnd.choice([1, 1, 2, 2, 3, 4])):
        if rnd.random() < 0.3:                                        # a plain valid definition
            n = rnd.choice(DBS)
            n, piece = n, DB.database(rnd, n, [], True)
        else:
            n, piece = config_piece(rnd, i, files)
        names.append(n)
        pieces.append(piece)
    files['.embossrc'] = '\n'.join(pieces) + '\n'
    extra_rc = None
    if rnd.random() < 0.1:
        extra_rc = 'rcd'
        files['rcd/.embossrc'] = rnd.choice(['DBNAME sp1 [ type:', 'DBNAME sp2 [ type: N method: direct format: fasta ]\n', 'DBNAME sp3 [ comment:', 'IFDEF nosuchvar\n', 'SERVER sp4 [ method:', 'ALIAS sp5'])
        if rnd.random() < 0.5:
            files['.embossrc'] = 'DBNAME yy [ "zz" method: direct format: fasta ]\n' + files['.embossrc']
    install, user_file = {}, True
    if rnd.random() < 0.2:                                             # the site's file of the installation (emboss.default) is read before the user's
        site = []
        for _ in range(rnd.choice([1, 1, 2, 3])):
            if rnd.random() < 0.75:
                n = rnd.choice(DBS)
                piece = DB.database(rnd, n, [], True)
                if rnd.random() < 0.3:
                    piece += '\nALIAS %s %s' % (rnd.choice(ALIASES), n.lower())
            else:
                n, piece = config_piece(rnd, i, files)
            names.append(n)
            site.append(piece)
        install['emboss.default'] = '\n'.join(site) + '\n'
        user_file = rnd.random() < 0.8
    if showdb:
        args = []
        for f in ['standard', 'user', 'type', 'id', 'query', 'all', 'comment', 'defined', 'methods', 'fields', 'numfields', 'aliases', 'numaliases', 'release', 'heading', 'only', 'resource', 'taxonomy', 'obo']:
            if rnd.random() < 0.08:
                args.append(('-' if rnd.random() < 0.55 else '-no') + f)
        if rnd.random() < 0.4:
            args += ['-database', rnd.choice(names + ['nosuch'])]
    else:
        args = ['-database', rnd.choice(names + ['al1', 'mine', 'yy', 'sp2', 'taxon', 'nosuch'])]
        if rnd.random() < 0.3:
            args.append('-full')
            if rnd.random() < 0.4:
                for alias in rnd.sample(ALIASES + ['q', 'b2'], rnd.randint(1, 3)):
                    files['.embossrc'] += 'ALIAS %s %s\n' % (alias, args[1].lower())
        if rnd.random() < 0.08:
            args += ['-server', rnd.choice(['nosuch', 'incsrv', 's%d' % i, ''])]
    r = rnd.random()
    if r < 0.35:
        args += ['-outfile', 'stdout']
    elif r < 0.45:
        args += ['-outfile', 'out.txt']
    if not user_file:
        del files['.embossrc']
    return (args, files, install, extra_rc) if extra_rc else (args, files, install)


def not_of_the_catalogue(files, install):
    """a database of the configuration named edam, drcat or taxon replaces the one the catalogue queries read (worklist row R15-13d): the definitions of the configuration take other names (cache files keep them)"""
    for holder, k in [(files, k) for k in files if not k.startswith('.embossdata/')] + [(install, k) for k in install if k == 'emboss.default']:
        holder[k] = re.sub(r'(?i)^((?:dbname|db|dbn)(?::|::)?[ \t]+(?:\[[ \t]+)?)(edam|drcat|taxon)\b', r'\1\2x', holder[k], flags=re.M)


def no_alias_cycles(files, install):
    """the reference never stops on aliases that lead back to themselves: only the rows made for that hold such a cycle (each costs a minute); the ALIAS lines that would close a cycle are dropped here"""
    aliases = {}
    # the order of reading: the site's file, rcd/.embossrc, .embossrc
    for holder, k in [(install, k) for k in install if k == 'emboss.default'] + [(files, k) for k in sorted(files, reverse=True) if not k.startswith('.embossdata/')]:
        kept = []
        for line in holder[k].split('\n'):
            word = line.split()
            if len(word) == 3 and word[0] == 'ALIAS':
                seen, at = {word[1].lower()}, word[2].lower()
                while at in aliases and at not in seen:
                    seen.add(at)
                    at = aliases[at]
                if at in seen:
                    continue
                aliases[word[1].lower()] = word[2].lower()
            kept.append(line)
        holder[k] = '\n'.join(kept)


def row(rnd, i, d, got):
    """the installation files of the row in a directory of their own (the top layer of the overlay) and the fields of the row"""
    args, files, install = got[0], got[1], got[2]
    not_of_the_catalogue(files, install)
    if i not in (3, 77, 150):
        no_alias_cycles(files, install)
    TOP[0] = os.path.join(d, 'inst%d' % i)
    for attempt in range(1000):
        if not os.path.exists(TOP[0]):
            break
        TOP[0] = os.path.join(d, 'inst%d_%d' % (i, attempt))
    os.makedirs(TOP[0])
    for k, v in install.items():
        assert k and not k.startswith('/') and '..' not in k.split('/'), k
        os.makedirs(os.path.dirname(os.path.join(TOP[0], k)), exist_ok=True)
        open(os.path.join(TOP[0], k), 'w', newline='\n', encoding='latin-1').write(v)
    for real in REAL_FILES:                                       # a whiteout hides the cache file of the installation: no run can read third-party data
        if real not in install:
            os.mknod(os.path.join(TOP[0], real), stat.S_IFCHR | 0o600, os.makedev(0, 0))
    extra = {'rc_home': True, 'install': install}
    if len(got) > 3:
        extra['rc_dir'] = got[3]
    return args, files, extra


SETS = {
    'dbtell.server': ('dbtell', gen_server, 600),
    'dbtell.config': ('dbtell', lambda rnd, i, d: gen_config(rnd, i, False), 420),
    'showdb.config': ('showdb', lambda rnd, i, d: gen_config(rnd, i, True), 320),
}

if __name__ == '__main__':
    name = sys.argv.pop(1)
    out = sys.argv[1]
    if os.path.isabs(out) or '..' in out.replace('\\', '/').split('/') or out.startswith('~'):
        raise SystemExit('refused: the output path must be relative to the work directory (no absolute path, no .., no ~)')
    program, make, count = SETS[name]
    L.enable_unbounded()
    L.main(program, lambda rnd, i, d: row(rnd, i, d, make(rnd, i, d)), count, 20261225)
