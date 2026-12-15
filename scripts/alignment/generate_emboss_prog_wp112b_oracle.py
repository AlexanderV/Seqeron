#!/usr/bin/env python3
"""B09 WP112b (F445 -) oracle of the data-directory matrix files of EMBOSS 6.6.0 as `-matrixfile` / `-datafile` / `-scorefile` / `-matrix` of the matrix-reading programs, and of showseq -mfile:
    prettyplot.datafiles plotcon.datafiles cons.datafiles infoalign.datafiles merger.datafiles wordfinder.datafiles prophecy.datafiles profit.datafiles prophet.datafiles showseq.mfile
The rows are the rows of the ordinary generator of the program (the earlier work packages) in which the matrix option names one of the nine data-directory files that the matrix reader of EMBOSS accepts
(Ehth.dat Ehth87.dat Esig.euk Esig.pro Matrices.proteinstructure SSSUB tp400_dna tp400_prot tp400_trans) or, for profit and prophet (which have no data-directory lookup of their profile),
the profile file. The rows are run twice by the installed program (clock fixed), a row whose run reads invalid memory (valgrind) is stored with the status -11 (the port refuses it).
Usage: python3 scripts/alignment/generate_emboss_prog_wp112b_oracle.py SET OUT.jsonl.gz [n] [seed]      (needs EMBOSS 6.6.0)"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_wp109_oracle as W9  # noqa: E402
import generate_emboss_prog_wp63_oracle as W63  # noqa: E402
import generate_emboss_prog_wp111_oracle as W111  # noqa: E402
import generate_emboss_aformat_debug_oracle as AD  # noqa: E402
import generate_emboss_prog_wp112_oracle as W112  # noqa: E402

NINE = ['Ehth.dat', 'Ehth87.dat', 'Esig.euk', 'Esig.pro', 'Matrices.proteinstructure', 'SSSUB', 'tp400_dna', 'tp400_prot', 'tp400_trans']


def strip_opt(args, name):
    """the arguments without the option `name` (and its value)"""
    out, i = [], 0
    while i < len(args):
        if args[i] == name:
            i += 2
            continue
        out.append(args[i])
        i += 1
    return out


def with_file(gen, option, p=0.85, extra_args=None):
    """the generator `gen` with the matrix option `option` set to one of the nine files in the part p of the rows"""
    def g(rnd, i, d):
        got = gen(rnd, i, d)
        args, files = list(got[0]), dict(got[1])
        extra = got[2] if len(got) > 2 else {}
        if '-aformat' in args and args[args.index('-aformat') + 1] == 'sam' and any(x.startswith('-sreverse') for x in args):
            args[args.index('-aformat') + 1] = 'pair'        # the writer of the SAM format reads past the sequence string of a reversed sequence (valgrind; the result depends on the heap): another format
        if rnd.random() < p:
            args = strip_opt(args, option) + [option, NINE[i % len(NINE)] if rnd.random() < 0.5 else rnd.choice(NINE)]
            if extra_args:
                args = extra_args(rnd, args)
        return args, files, dict(extra, vg=True)
    return g


# the files of the data directory that showseq reads without a signal as the methylation file and whose result the port reproduces (the other six quote lines of the file in warnings: O-14)
MFILES = ['Efeatures.emboss', 'Efeatures.protein', 'EnsemblAliases.dat', 'Etags.emboss', 'Etags.gff2protein', 'Etags.gff3protein', 'Etags.pir', 'Etags.protein', 'Etags.refseqp', 'Etags.swiss', 'Edayhoff.freq', 'Eenergy.dat', 'Epk.dat']


def gen_showseq_mfile(rnd, i, d):
    """restriction maps (showseq -format 7 / 8, enzyme file of the row) with -methylation -mfile NAME, NAME a file of the data directory"""
    got = W112.gen_showseq_rebase(rnd, i, d)
    args, files = list(got[0]), dict(got[1])
    extra = got[2] if len(got) > 2 else {}
    if '-methylation' not in args and '-format' in args and args[args.index('-format') + 1] in ('7', '8'):
        args.append('-methylation')
    if '-methylation' in args:
        args = strip_opt(args, '-mfile') + ['-mfile', MFILES[i % len(MFILES)] if rnd.random() < 0.5 else rnd.choice(MFILES)]
    return args, files, dict(extra)


def prophecy_type_h(rnd, args):
    """prophecy reads the matrix at the start; the type H (Henikoff) is the one that uses it"""
    if rnd.random() < 0.6:
        args = strip_opt(args, '-type') + ['-type', 'H']
    return args


def with_profile(gen, p=0.2):
    """profit / prophet: the profile file of the row replaced by a data-directory name (the programs have no data directory for it)"""
    def g(rnd, i, d):
        got = gen(rnd, i, d)
        args, files = list(got[0]), dict(got[1])
        extra = got[2] if len(got) > 2 else {}
        for k in files:
            files[k] = re.sub(r'(?m)^(Length\s+)(\d{8,})', r'\g<1>12', files[k])     # a damaged profile whose length makes the program allocate a matrix of gigabytes: the result depends on the memory of the machine (WP111 L3)
        if rnd.random() < p:
            args = strip_opt(args, '-infile') + ['-infile', rnd.choice(NINE)]
        return args, files, dict(extra, vg=True)
    return g


GENS = {
    'prettyplot.datafiles': ('prettyplot', with_file(W111.gen_prettyplot, '-matrixfile'), 320, None),
    'plotcon.datafiles': ('plotcon', with_file(W63.gen_plotcon, '-scorefile'), 320, None),
    'cons.datafiles': ('cons', with_file(W9.gen_cons, '-datafile'), 320, 'em_cons'),
    'infoalign.datafiles': ('infoalign', with_file(W9.gen_infoalign, '-matrix'), 320, None),
    'merger.datafiles': ('merger', with_file(AD.gen_merger, '-datafile'), 320, None),
    'wordfinder.datafiles': ('wordfinder', with_file(AD.gen_wordfinder, '-datafile'), 320, None),
    'prophecy.datafiles': ('prophecy', with_file(W111.gen_prophecy, '-datafile', extra_args=prophecy_type_h), 320, None),
    'showseq.mfile': ('showseq', gen_showseq_mfile, 320, None),
    'profit.datafiles': ('profit', with_profile(W111.gen_profit), 320, None),
    'prophet.datafiles': ('prophet', with_profile(W111.gen_prophet), 320, None),
}

if __name__ == '__main__':
    name = sys.argv.pop(1)
    prog, gen, n, binary = GENS[name]
    L.main(prog, gen, n, binary=binary)
