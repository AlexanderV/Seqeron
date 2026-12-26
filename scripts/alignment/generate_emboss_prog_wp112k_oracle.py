#!/usr/bin/env python3
"""B09 WP112k (F457 -) oracle of the output file of the older programs of EMBOSS 6.6.0 (the ACD type `outfile`: -outfile NAME, -odirectory DIR; for nthseqset the sequence output -outseq NAME, -osdirectory DIR):
    wordcount.outfile showorf.outfile prettyseq.outfile listor.outfile yank.outfile seqcount.outfile infoseq.outfile nthseqset.outseq trimspace.outfile nospace.outfile notab.outfile noreturn.outfile
    <program> -auto ARGS ...      every row: arguments, input files, standard output, error stream, exit status, written files (see emboss_prog_oracle_lib.py)
Every row is a row of the earlier generator of the program (the ordinary input and options: scripts/alignment/generate_emboss_prog_report_oracle.py, generate_emboss_prog_seq_oracle.py) in which the output file is
replaced by one of the cases of the library: a file name (also with a directory, `./`, `//`, a blank), `stdout` / `stderr` / /dev files, `-odirectory` (also with `stdout`), a directory that does not exist (error:2), a directory
or `.` as the file name (error:21), a file that exists (yank appends), the input file as the output file, an empty name, the default name with and without -odirectory; about a third of the rows keep the ordinary output of the program.
The clock of the run is fixed (time() = the epoch of the row), every row is run twice and a row whose two runs differ is dropped; a row whose run reads or writes invalid memory (valgrind) or dies
by a signal is stored with the status -11 (the port refuses it).
Usage: python3 scripts/alignment/generate_emboss_prog_wp112k_oracle.py SET OUT.jsonl.gz [n] [seed]      (needs EMBOSS 6.6.0)
The committed files: the sets of the first eight programs and trimspace are the default run (240 rows, trimspace 200) plus a second run `SET OUT 80 7` (trimspace: `100 7` and `60 11`), merged by scripts/alignment/merge_oracle_runs.py (a row that repeats the arguments and
files of an earlier row is dropped); nospace, notab and noreturn are one run of 300 rows.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_seq_oracle as G  # noqa: E402
import generate_emboss_prog_report_oracle as RP  # noqa: E402
import generate_emboss_prog_wp112d_oracle as D  # noqa: E402

NAMES = ['out.txt', 'out.txt', 'out.txt', 'stdout', 'stdout', 'sub/o.txt', 'sub/o.txt', 'nosuch/o.txt', 'nosuch/sub/o.txt', 'sub', 'sub/', 'sub//', '.', './', 'sub/sub', 'sub/sub/', 'sub/keep', 'a b', './o.txt', 'sub//o.txt', 'o', 'o.x.y', '',
         'stderr', 'in.dat', '/dev/null', '/dev/stdout', '/dev/stderr', '/', 'sub/./o.txt', 'STDOUT', 'Stdout', 'sub/stdout', '-', 'o.txt ', ' o.txt', '..', 'sub/..', 'sub/../o.txt', 'sub/keep/o.txt', 'x:y', 'fasta::o.txt', 'stdout.txt']
ODIRS = ['sub', 'sub', 'sub/', 'nosuch', '.', '', 'sub/sub', 'sub//', 'sub/keep', 'sub/sub/', 'nosuch/', './sub', 'sub/nosuch', 'sub/..', 'stdout', ' ', 'sub/../sub', 'nosuch/..']


def pick_outfile(rnd, files):
    """(the name of the output file or None, the directory or None)"""
    name = rnd.choice(NAMES) if rnd.random() < 0.9 else None
    odir = rnd.choice(ODIRS) if rnd.random() < 0.45 else None
    if name == 'in.dat':
        first = next(iter(files))
        name = first if sum(len(v) for k, v in files.items() if k == first) < 3000 else 'out.txt'
    return name, odir


def strip_outfile(args):
    """the arguments without -outfile NAME"""
    out, i = [], 0
    while i < len(args):
        if args[i] == '-outfile':
            i += 2
            continue
        out.append(args[i])
        i += 1
    return out


def gen_outfile(gen, vg='underflow', preexist=False, ordinary=0.3):
    def g(rnd, i, d):
        got = gen(rnd, i, d)
        args, files = list(got[0]), dict(got[1])
        extra = dict(got[2]) if len(got) > 2 else {}
        extra.setdefault('vg', True if vg is True else vg)
        files['sub/keep'] = 'x'
        files['sub/sub/k'] = 'y'
        if rnd.random() < ordinary:
            return args, files, extra
        name, odir = pick_outfile(rnd, files)
        args = strip_outfile(args)
        if name is not None:
            args += ['-outfile', name]
        if odir is not None:
            args += ['-odirectory', odir]
        if preexist and name is not None and rnd.random() < 0.5 and name not in files and not name.endswith('/') and name not in ('', '.', '..', '/', 'stdout', 'stderr', '-') and not name.startswith(('/', 'sub/keep/', 'sub/sub/k/', 'nosuch', 'sub//')) and name not in ('sub', 'sub/sub', 'sub/..', 'sub/../o.txt', 'sub/.', 'sub/./o.txt'):
            files[name] = rnd.choice(['earlier line\n', 'a\nb\n', 'no newline', ''])
        if preexist and name is None and odir is not None and rnd.random() < 0.5:
            pass
        return args, files, extra
    return g


def gen_nthseqset_outseq(rnd, i, d):
    """the sequence output of nthseqset: -outseq NAME, -osdirectory DIR, -ossingle, -osextension"""
    got = RP.gen_nthseqset(rnd, i, d)
    args, files = list(got[0]), dict(got[1])
    extra = dict(got[2]) if len(got) > 2 else {}
    files['sub/keep'] = 'x'
    files['sub/sub/k'] = 'y'
    extra['vg'] = True
    if rnd.random() < 0.3:
        return args, files, extra
    k = len(args) - 1 - args[::-1].index('-outseq')
    del args[k:k + 2]
    name = rnd.choice(['stdout'] * 2 + ['o.fa', 'o.fa', 'sub/o.fa', 'nosuch/o.fa', 'sub', 'sub/', '.', 'sub/sub', 'sub//o.fa', './o.fa', 'a b', 'o', 'fasta::o.fa', 'embl::sub/o.x', 'embl::nosuch/o.x', 'fasta::sub', 'sub/keep', 'in.dat', '', 'stderr', '/dev/null', 'stdout.x', 'plain', 'x::o'])
    args += ['-outseq', name]
    if rnd.random() < 0.5:
        args += ['-osdirectory', rnd.choice(ODIRS)]
    if rnd.random() < 0.15:
        args += ['-ossingle']
        if rnd.random() < 0.5:
            args += ['-osextension', rnd.choice(['x', 'seq', 'fa', ''])]
    return args, files, extra


GENS = {
    'wordcount.outfile': ('wordcount', gen_outfile(RP.gen_wordcount), 240, None),
    'showorf.outfile': ('showorf', gen_outfile(RP.gen_showorf), 240, None),
    'prettyseq.outfile': ('prettyseq', gen_outfile(RP.gen_prettyseq), 240, None),
    'listor.outfile': ('listor', gen_outfile(RP.gen_listor), 240, None),
    'yank.outfile': ('yank', gen_outfile(G.gen_yank, preexist=True), 240, None),
    'seqcount.outfile': ('seqcount', gen_outfile(G.gen_seqcount), 240, None),
    'infoseq.outfile': ('infoseq', gen_outfile(RP.gen_infoseq), 240, None),
    'nthseqset.outseq': ('nthseqset', gen_nthseqset_outseq, 320, None),
    'trimspace.outfile': ('trimspace', gen_outfile(G.gen_trimspace), 200, None),
    'nospace.outfile': ('nospace', gen_outfile(G.gen_nospace), 300, None),
    'notab.outfile': ('notab', gen_outfile(G.gen_notab), 300, None),
    'noreturn.outfile': ('noreturn', gen_outfile(G.gen_noreturn), 300, None),
}

if __name__ == '__main__':
    name = sys.argv.pop(1)
    prog, gen, n, binary = GENS[name]
    L.enable_unbounded()
    L.main(prog, gen, n, binary=binary)
