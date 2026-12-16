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


GROUPS = {'acdhelp': gen_help}


def run_group(group, family, out, per_program, seed):
    progs = sorted(FAMILIES[family])
    gen = GROUPS[group]
    sys.argv = [sys.argv[0], out, str(per_program * len(progs)), str(seed)]
    L.main(progs[0], lambda rnd, i, gdir: gen(rnd, i, gdir, progs), per_program * len(progs), seed)


if __name__ == '__main__':
    group, family, out = sys.argv[1], sys.argv[2], sys.argv[3]
    if os.path.isabs(out) or '..' in out.replace('\\', '/').split('/') or out.startswith('~'):
        raise SystemExit('refused: the output path must be relative to the work directory (no absolute path, no .., no ~)')
    run_group(group, family, out, int(sys.argv[4]) if len(sys.argv) > 4 else 8, int(sys.argv[5]) if len(sys.argv) > 5 else 20261901)
