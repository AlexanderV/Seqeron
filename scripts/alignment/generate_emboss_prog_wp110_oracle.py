#!/usr/bin/env python3
"""B09 WP110 (F417, R15-9b) oracle of the EMBOSS 6.6.0 program emma (the wrapper of ClustalW):
    emma -auto ARGS ...      every row: arguments, input files, standard output (the text of clustalw is part of it), error stream, exit status, written files
                             (including the temporary files `%08d` + A / B / C that emma leaves behind when clustalw does not produce what it expects), see emboss_prog_oracle_lib.py
The clock of the run is fixed (time() = the epoch of the row) and so is the process id (emma names its temporary files by it: FAKE_PID, scripts/alignment/faketime.c; the id of a row is in the row as `pid`);
a row with `without` = clustalw is run with a PATH that holds only emma (clustalw is not found); every run is done twice and a row whose two runs differ is dropped.
Most rows are real alignments (valid options, 2 to 8 related sequences); about a quarter carry the bad values the ACD library or clustalw refuses.
With the environment variable EMMA_CLUSTALW_ENV=1 every row sets EMBOSS_CLUSTALW (B09 WP110b, F423): a second name of clustalw found in the PATH (`clustalw_link`), the absolute path of clustalw, the name `clustalw` itself, or the name of
a program that does not exist (emma dies with the message about the missing program even though clustalw is in the PATH); some rows also have no clustalw in the PATH (`without`). The names that exist and are executable are in the row (`executable`).
With EMMA_CLUSTALW_RC=1 (B09 WP110d, F434) the command is given the other way, by the configuration files the library reads (ajNamInit / ajNamGetValueS): `SET emboss_clustalw cwalt` (also ENV / SETENV, the variable
as `clustalw` without the prefix, quotes, `$name` values, comments, IF / IFDEF / ELSE / ENDIF blocks, wrong definitions that stop the program) in `$HOME/.embossrc` (HOME = the work directory), in `$EMBOSSRC/.embossrc` (a subdirectory) or
both (the home file replaces the definitions of the other), with EMBOSS_RCHOME switching the home file off, and with the environment variable EMBOSS_CLUSTALW set as well (it wins). The work directory is `<WORK>` in the messages.
Usage: python3 scripts/alignment/generate_emboss_prog_wp110_oracle.py OUT.jsonl.gz [n=300] [seed]      (needs EMBOSS 6.6.0 and clustalw 2.1)"""
import os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_seq_oracle as G  # noqa: E402
import generate_emboss_prog_wp109_oracle as W  # noqa: E402

BLOSUM = '/usr/share/EMBOSS/data/EBLOSUM62'


def pick(rnd, good, bad, p_bad):
    return rnd.choice(bad) if rnd.random() < p_bad else rnd.choice(good)


def gen_emma(rnd, i, d):
    messy = rnd.random() < 0.28
    pb = 0.35 if messy else 0.0                                         # probability that a value of an option is a bad one
    kind = rnd.choice(['n', 'n', 'p', 'p', 'p'])
    nseq = rnd.choice([2, 2, 3, 3, 3, 4, 4, 5, 6, 8]) if rnd.random() > (0.12 if messy else 0.0) else 1
    lens = rnd.choice([(8, 30), (20, 80), (40, 150), (60, 260)])
    items = G.seqs_for(rnd, 'x', kind, nseq, lens)
    items = [(n, de, s.replace('*', 'A').replace('-', 'A')) for n, de, s in items]
    if rnd.random() < 0.8:                                               # related sequences: mutations of the first
        base = items[0][2]
        alpha = 'ACGT' if kind == 'n' else 'ACDEFGHIKLMNPQRSTVWY'
        items = [items[0]] + [(n, de, ''.join(c if rnd.random() > 0.1 else rnd.choice(alpha) for c in base[:rnd.randint(max(1, len(base) - 6), len(base))])) for n, de, _ in items[1:]]
    if rnd.random() < 0.06:
        items = [(n, de, s.lower()) for n, de, s in items]
    names = [n for n, _, _ in items]
    text, fmt = G.seq_file(rnd, d, items, rnd.choice(['fasta'] * 8 + ['embl', 'genbank', 'gcg', 'nbrf', 'clustal']))
    files = {'in.dat': text}
    args = ['-sequence', 'in.dat'] + G.seq_quals(rnd, fmt, '', 0.04 if not messy else 0.15)
    only_dend = rnd.random() < 0.12
    reuse = (not only_dend) and rnd.random() < 0.12
    if only_dend:
        args += ['-onlydend']
    if reuse:
        args += ['-dendreuse']
        if rnd.random() < (0.97 if not messy else 0.7):
            files['tree.dnd'] = W.tree_text(rnd, names) if (messy and rnd.random() < 0.3) else W.tree_text(random_state(rnd), names)
            args += ['-dendfile', 'tree.dnd' if rnd.random() > pb / 3 else 'nonexist.dnd']
    slow = rnd.random() < 0.55
    if not slow:
        args += ['-noslowalign'] if rnd.random() < 0.8 else ['-slowalign', 'N']
    if rnd.random() < 0.3:
        args += ['-pwmatrix', pick(rnd, ['b', 'p', 'g', 'i', 'blosum', 'pam', 'gonnet'], ['x', 'o', 'zz', ''], pb)]
    if rnd.random() < 0.3:
        args += ['-pwdnamatrix', pick(rnd, ['i', 'c', 'iub', 'clustalw'], ['x', 'o', ''], pb)]
    if rnd.random() < 0.1:
        files['pw.mat'] = open(BLOSUM).read()
        args += ['-pairwisedatafile', 'pw.mat']
        if rnd.random() < 0.6:
            args += ['-pwmatrix', 'o']
    if rnd.random() < 0.3:
        args += ['-pwgapopen', pick(rnd, ['10', '5', '12.5', '0', '20.25', '3'], ['-1', 'x', ''], pb)]
    if rnd.random() < 0.3:
        args += ['-pwgapextend', pick(rnd, ['0.1', '0.5', '0', '1', '2.5'], ['-1', 'x'], pb)]
    if rnd.random() < 0.3:
        args += ['-matrix', pick(rnd, ['b', 'p', 'g', 'i', 'blosum', 'gonnet'], ['x', 'zz'], pb)]
    if rnd.random() < 0.3:
        args += ['-dnamatrix', pick(rnd, ['i', 'c', 'iub', 'clustalw'], ['x', ''], pb)]
    if rnd.random() < 0.07:
        files['ma.mat'] = open(BLOSUM).read()
        args += ['-mamatrixfile', 'ma.mat']
        if rnd.random() < 0.6:
            args += [rnd.choice(['-matrix', '-dnamatrix']), 'o']
    if rnd.random() < 0.4:
        args += ['-gapopen', pick(rnd, ['10', '5', '15.5', '0', '25', '2', '7.25'], ['-2', 'x'], pb)]
    if rnd.random() < 0.4:
        args += ['-gapextend', pick(rnd, ['5', '1', '0.5', '0', '2.25', '0.2', '6.66'], ['-2', 'x'], pb)]
    if rnd.random() < 0.15:
        args.append('-noendgaps')
    if rnd.random() < 0.15:
        args.append('-norgap')
    if rnd.random() < 0.15:
        args.append('-nohgap')
    if rnd.random() < 0.2:
        args += ['-gapdist', pick(rnd, ['8', '4', '0', '16', '2', '25'], ['-1', 'x'], pb)]
    if rnd.random() < 0.15:
        args += ['-hgapres', pick(rnd, ['GPSNDQEKR', 'AC', 'X', 'gpsn', 'GPSN', 'DEKR'], ['', 'A C', 'a-b'], pb)]
    if rnd.random() < 0.25:
        args += ['-maxdiv', pick(rnd, ['30', '0', '50', '100', '10', '75'], ['101', '-1', 'x'], pb)]
    for o, good, bad in [('-ktup', ['1', '2', '3', '4'], ['5', '0', '-1', 'x']), ('-gapw', ['3', '5', '1', '10', '2'], ['0', '-1', 'x']), ('-topdiags', ['5', '4', '1', '10', '2'], ['0', '-3']), ('-window', ['5', '4', '2', '10', '1'], ['0', '-3'])]:
        if rnd.random() < 0.2:
            args += [o, pick(rnd, good, bad, pb)]
    if rnd.random() < 0.12:
        args.append('-nopercent')
    args += W.seqout_opts(rnd, 0.3) if (messy or rnd.random() < 0.4) else rnd.choice([['-outseq', 'stdout'], ['-outseq', 'a.out'], ['-outseq', 'stdout', '-osformat', rnd.choice(['msf', 'clustal', 'fasta', 'phylip', 'mega', 'nexus', 'selex', 'a2m'])]])
    r = rnd.random()
    args += ['-dendoutfile', 'stdout'] if r < 0.45 else (['-dendoutfile', 'tree.out'] if r < 0.85 else ([] if r < 0.95 else ['-dendoutfile', 'sub/t.out']))
    if any('sub/' in a for a in args):
        files['sub/keep'] = 'x'
    extra = {'pid': rnd.randint(1, 99999999)}
    if rnd.random() < 0.04:
        extra['without'] = 'clustalw'                                      # clustalw is not in the PATH
    extra['vg'] = True
    return args, files, extra


def gen_emma_env(rnd, i, d):
    args, files, extra = gen_emma(rnd, i, d)
    kind = rnd.choice(['link', 'link', 'abs', 'same', 'nosuch', 'nosuch'])
    extra.pop('without', None)
    if rnd.random() < 0.35:
        extra['without'] = 'clustalw'
    if kind == 'link':
        extra.update(emboss_clustalw='cwalt', clustalw_link='cwalt', executable=['cwalt'])
    elif kind == 'abs':
        extra.update(emboss_clustalw=shutil.which('clustalw'), executable=[shutil.which('clustalw')])
    elif kind == 'same':
        extra.update(emboss_clustalw='clustalw', executable=[])
    else:
        extra.update(emboss_clustalw=rnd.choice(['nosuchprogram', '/nonexistent/clustalw', 'clustalw2', 'cwalt']), executable=[])
    return args, files, extra


RC_NAMES = ['emboss_clustalw', 'EMBOSS_CLUSTALW', 'Emboss_ClustalW', 'clustalw', 'CLUSTALW']


def rc_definition(rnd, command, variant):
    """the lines of a configuration file that define the command of clustalw (variant: how)"""
    name = rnd.choice(RC_NAMES)
    quote = rnd.choice(['', '', '"', "'"])
    value = f'{quote}{command}{quote}'
    word = rnd.choice(['SET', 'set', 'Set', 'ENV', 'env', 'SETENV'])
    if variant == 'indirect':
        return [f'{word} cwcommand {value}', f'{word} {name} $cwcommand']
    if variant == 'if':
        return [f'IF emboss_clustalw', f'{word} {name} {value}', 'ENDIF'] if rnd.random() < 0.5 else [f'IFDEF {rnd.choice(["emboss_standard", "nosuchvariable"])}', f'{word} {name} {value}', 'ELSE', f'{word} emboss_clustalw nosuchprogram', 'ENDIF']
    if variant == 'twice':
        return [f'{word} {name} nosuchprogram', f'{word} {rnd.choice(RC_NAMES)} {value}']
    return [f'{word} {name} {value}']


def gen_emma_rc(rnd, i, d):
    args, files, extra = gen_emma(rnd, i, d)
    extra.pop('without', None)
    if rnd.random() < 0.3:
        extra['without'] = 'clustalw'
    extra['rc_home'] = True
    kind = rnd.choice(['link', 'link', 'abs', 'same', 'nosuch', 'nosuch'])
    if kind == 'link':
        command = 'cwalt'
        extra.update(clustalw_link='cwalt', executable=['cwalt'])
    elif kind == 'abs':
        command = shutil.which('clustalw')
        extra.update(executable=[command])
    elif kind == 'same':
        command = 'clustalw'
        extra.update(executable=[])
    else:
        command = rnd.choice(['nosuchprogram', '/nonexistent/clustalw', 'clustalw2', 'cwalt'])
        extra.update(executable=[])
    if rnd.random() < 0.3:                                              # the link exists in the PATH even if the file names another command
        extra.setdefault('clustalw_link', 'cwalt')
        extra['executable'] = sorted(set(extra['executable']) | {'cwalt'})
    variant = rnd.choice(['plain'] * 5 + ['indirect', 'if', 'twice'])
    where = rnd.choice(['home'] * 5 + ['dir', 'both', 'both-other'])
    lines = rnd.choice([[], ['# the command of clustalw'], ['', '# comment', '']]) + rc_definition(rnd, command, variant)
    if rnd.random() < 0.08:
        lines.append(rnd.choice(['FOO bar', 'SET', 'SET onlyname', 'DBNAME', 'INCLUDE nosuchfile', 'ENDIF', 'ELSE']))      # a wrong definition: the library stops the program (or ignores the line)
    text = '\n'.join(lines) + '\n'
    other = '\n'.join(rc_definition(rnd, rnd.choice(['nosuchprogram', 'clustalw']), 'plain')) + '\n'
    if where == 'home':
        files['.embossrc'] = text
    elif where == 'dir':
        files['rcdir/.embossrc'] = text
        extra['rc_dir'] = 'rcdir'
    elif where == 'both':                                               # the home file is read last: it replaces the definition of the other file
        files['rcdir/.embossrc'] = other
        files['.embossrc'] = text
        extra['rc_dir'] = 'rcdir'
    else:                                                               # the directory file replaces nothing: the home file is read after it, so the definition of the directory file is the one that stays only if the home file does not set the variable
        files['rcdir/.embossrc'] = text
        files['.embossrc'] = '# nothing\n' if rnd.random() < 0.5 else 'SET unrelated 1\n'
        extra['rc_dir'] = 'rcdir'
    if rnd.random() < 0.15:
        extra['rchome_env'] = rnd.choice(['N', 'Y', 'no', 'yes', '0', '1', 'false', 'true', '', 'x', 'F', '5'])
    if rnd.random() < 0.12:                                             # the environment variable wins over the files
        other_cmd = rnd.choice(['clustalw', 'nosuchprogram', 'cwalt'])
        extra['emboss_clustalw'] = other_cmd
        if other_cmd == 'cwalt':
            extra.setdefault('clustalw_link', 'cwalt')
            extra['executable'] = sorted(set(extra['executable']) | {'cwalt'})
    return args, files, extra


def random_state(rnd):
    import random
    return random.Random(rnd.getrandbits(64))


if __name__ == '__main__':
    if os.environ.get('EMMA_CLUSTALW_RC'):
        L.main('emma', gen_emma_rc, 240, default_seed=20261712)
    elif os.environ.get('EMMA_CLUSTALW_ENV'):
        L.main('emma', gen_emma_env, 240, default_seed=20261711)
    else:
        L.main('emma', gen_emma, 300, default_seed=20261710)
