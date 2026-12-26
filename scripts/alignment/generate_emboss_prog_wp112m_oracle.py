#!/usr/bin/env python3
"""B09 WP112l (F459 -) oracle of the output of the programs of EMBOSS 6.6.0 that write a sequence output (`-outseq`, the ACD types seqout / seqoutall / seqoutset) and of those that open an output file with a library
function of their own (`-outfile`: the ACD types outfile, report, align, outresource):
    <program>.outseq      trimseq nthseq notseq pasteseq revseq transeq extractseq cutseq degapseq trimest newseq maskseq shuffleseq msbar emma makenucseq extractalign einverted tranalign cons merger consambig
    <program>.outfile     sixpack checktrans vectorstrip showseq tcode drfinddata dbtell tfscan marscan patmatmotifs patmatdb
    <program> -auto ARGS ...      every row: arguments, input files, standard output, error stream, exit status, written files (see emboss_prog_oracle_lib.py)
Every row is a row of the earlier oracle set of the program (valid input and options; tests/Seqeron/*/TestData/Alignment/emboss_prog_<program>_oracle.jsonl.gz) whose output is replaced by one of the cases of the library: a file name (also with
a directory, `./`, `//`, a blank, `format::name`), `stdout` / `stderr` / /dev/null, `-osdirectory` / `-odirectory` (a directory that does not exist: error 2, a file in the path: error 20, a directory or `.` as the file name: error 21), the input file as the
output file, an empty name, no name at all (the default name of the program: the ACD attributes `name` and `extension` of the item, the name of the first sequence), `-osformat` (known and unknown formats, also empty), `-osextension`, `-osname`,
`-ossingle`, `-osdbname`; about a fifth of the rows keep the ordinary output of the program.
The clock of the run is fixed (time() = the epoch of the row), every row is run twice and a row whose two runs differ is dropped; a row whose run reads or writes invalid memory (valgrind) or dies by a signal is stored with the status -11 (the port
refuses it). The generator writes only into its own work directories (a temporary directory) and REFUSES an output path (the first argument) that is absolute or has a `..` component; the names it puts on the command line have no `..` and no absolute path
(but /dev/null, /dev/stdout, /dev/stderr: emboss_prog_oracle_lib.py `refuse_unsafe`).
Usage: python3 scripts/alignment/generate_emboss_prog_wp112m_oracle.py SET OUT.jsonl.gz [n] [seed]      (SET = <program>.outseq or <program>.outfile; needs EMBOSS 6.6.0; OUT is a relative path without `..`)"""
import os, re, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_wp112l_oracle as W  # noqa: E402

OUTSEQ = ['trimseq', 'nthseq', 'notseq', 'pasteseq', 'revseq', 'transeq', 'extractseq', 'cutseq', 'degapseq', 'trimest', 'newseq', 'maskseq', 'shuffleseq', 'msbar', 'emma', 'makenucseq', 'extractalign', 'einverted', 'tranalign', 'cons', 'merger', 'consambig']
OUTFILE = ['sixpack', 'checktrans', 'vectorstrip', 'showseq', 'tcode', 'drfinddata', 'dbtell', 'tfscan', 'marscan', 'patmatmotifs', 'patmatdb']

SEQNAMES = ['stdout', 'stdout', 'o.fa', 'o.fa', 'sub/o.fa', 'nosuch/o.fa', 'sub', 'sub/', '.', './', 'sub/sub', 'sub//o.fa', './o.fa', 'a b', 'o', 'fasta::o.fa', 'embl::sub/o.x', 'embl::nosuch/o.x', 'fasta::sub', 'sub/keep', 'sub/keep/o.fa',
            'IN', '', 'stderr', '/dev/null', 'stdout.x', 'plain', 'x::o', 'genbank::stdout', 'fasta::stdout', 'o.fa ', 'STDOUT', '-', 'fasta::', 'sub/./o.fa', 'o.x.y']
FILENAMES = ['out.txt', 'out.txt', 'out.txt', 'stdout', 'stdout', 'sub/o.txt', 'sub/o.txt', 'nosuch/o.txt', 'nosuch/sub/o.txt', 'sub', 'sub/', 'sub//', '.', './', 'sub/sub', 'sub/sub/', 'sub/keep', 'a b', './o.txt', 'sub//o.txt', 'o', 'o.x.y', '',
             'stderr', 'IN', '/dev/null', '/dev/stdout', '/dev/stderr', 'sub/./o.txt', 'STDOUT', 'Stdout', 'sub/stdout', '-', 'o.txt ', ' o.txt', 'sub/keep/o.txt', 'x:y', 'fasta::o.txt', 'stdout.txt']
DIRS = ['sub', 'sub', 'sub/', 'nosuch', '.', '', 'sub/sub', 'sub//', 'sub/keep', 'sub/sub/', 'nosuch/', './sub', 'sub/nosuch', 'stdout', ' ', 'sub/./sub']
FORMATS = ['fasta', 'fasta', 'embl', 'genbank', 'gff', 'swiss', 'pir', 'nbrf', 'fastq', 'msf', 'clustal', 'phylip', 'selex', 'staden', 'raw', 'text', 'listfile', 'debug', 'ncbi', 'codata', 'gcg', 'mega', 'meganon', 'bad', 'FASTA', '', 'sam', 'bam', 'hennig86', 'treecon', 'jackknifer', 'nexus', 'strider', 'asn1', 'pdbseq', 'abi']
EXTS = ['x', 'seq', 'fa', '', 'a b', 'fasta', 'rev', 'longextensionname', 'x.y']


def strip_seqout(args):
    """the arguments without the sequence output (-outseq and its qualifiers -osformat -osdirectory -osextension -osname -ossingle -osdbname, any numbered / mastered form)"""
    out, i = [], 0
    while i < len(args):
        a = args[i]
        m = re.match(r'^-(outseq|os[a-z]+)(_[a-z]+)?[0-9]*(=.*)?$', a)
        if m:
            if m.group(1) == 'ossingle' or '=' in a:
                i += 1
            else:
                i += 2
            continue
        out.append(a)
        i += 1
    return out


def master_assoc(items, master, suffix):
    """the name of the associated qualifier of `master` that ends in `suffix` (directory: odirectory / rdirectory / adirectory)"""
    for kind, m, name, pnum, typ in items:
        if kind == 'A' and m == master and name.endswith(suffix):
            return name, pnum
    return None, 0


def strip_outfile(args, item):
    out, i = [], 0
    while i < len(args):
        a = args[i]
        m = re.match(r'^-(%s)(_[a-z]+)?[0-9]*(=.*)?$' % item, a)
        if m:
            i += 1 if '=' in a else 2
            continue
        out.append(a)
        i += 1
    return out


def first_input(files):
    for k in files:
        if not k.startswith('sub/'):
            return k
    return 'o.fa'


def make_gen(prog, kind):
    cache = {}

    def gen(rnd, i, d):
        if prog not in cache:
            # a MEGA input with identity characters ('.') reads heap bytes behind the first sequence in the reference (the result changes with the command line): no row of this set starts from one
            cache[prog] = ([r for r in W.base_rows(prog) if not any('#mega' in t.lower() for t in r['files'].values())], W.profile(prog))
        rows, items = cache[prog]
        base = rnd.choice(rows)
        args = list(base['args'])
        files = dict(base['files'])
        files['sub/keep'] = 'x'
        files['sub/sub/k'] = 'y'
        extra = {k: v for k, v in base.items() if k not in ('id', 'prog', 'args', 'files', 'rc', 'out', 'err', 'outfiles', 'hang', 'epoch') and k not in W.SKIP_EXTRAS}
        extra['prog'] = prog
        if rnd.random() >= 0.2:
            if kind == 'outseq':
                args = strip_seqout(args)
                name = rnd.choice(SEQNAMES)
                if name == 'IN':
                    name = first_input(files)
                if rnd.random() < 0.8:
                    args += ['-outseq', name]
                if rnd.random() < 0.35:
                    args += ['-osdirectory', rnd.choice(DIRS)]
                if rnd.random() < 0.3:
                    args += ['-osformat', rnd.choice(FORMATS)]
                if rnd.random() < 0.15:
                    args += ['-osextension', rnd.choice(EXTS)]
                if rnd.random() < 0.15:
                    args += ['-osname', rnd.choice(['nm', 'a b', '', 'x.y', 'sub/n', 'NAME'])]
                if rnd.random() < 0.2:
                    args += ['-ossingle']
                if rnd.random() < 0.05:
                    args += ['-osdbname', rnd.choice(['db', '', 'a b'])]
            else:
                dname, _ = master_assoc(items, 'outfile', 'directory')
                args = strip_outfile(args, 'outfile')
                if dname:
                    args = strip_outfile(args, dname)
                name = rnd.choice(FILENAMES)
                if name == 'IN':
                    name = first_input(files)
                if rnd.random() < 0.85:
                    args += ['-outfile', name]
                if dname and rnd.random() < 0.4:
                    args += ['-' + dname, rnd.choice(DIRS)]
        with tempfile.TemporaryDirectory() as t:
            w = os.path.join(t, 'w')
            os.mkdir(w)
            rc, o, e, of, hang = L.run('em_cons' if prog == 'cons' else prog, args, files, w, env=dict(os.environ, TZ='UTC'), timetoday=extra.get('timetoday'), edata=extra.get('edata', False))
        skipped = W.classify_unported(e, of, prog)
        if skipped or W.mentions_squick(args):
            return gen(rnd, i, d)
        if (rc == 0 and not hang) or (rc == 1 and 'terminated:' in e):
            # the policy of the generators of the report programs (WP112, WP112k): the read of the byte in front of a heap block (the size field of the chunk, always 0) is tolerated ('underflow'); the sequence output sets check every invalid access
            extra['vg'] = 'underflow' if kind == 'outfile' else True
        return args, files, extra
    return gen


if __name__ == '__main__':
    name = sys.argv.pop(1)
    W.safe_output(sys.argv[1])
    prog, kind = name.split('.')
    assert (kind == 'outseq' and prog in OUTSEQ) or (kind == 'outfile' and prog in OUTFILE), name
    n = int(sys.argv[2]) if len(sys.argv) > 2 else (300 if kind == 'outseq' else 200)
    L.enable_unbounded()
    L.main(prog, make_gen(prog, kind), n, binary='em_cons' if prog == 'cons' else None)
