#!/usr/bin/env python3
"""B09 WP112w: the oracle rows emboss_prog_<program>.outname_oracle.jsonl.gz of the programs that read a sequence set or stream and write sequences (getorf, nthseqset, seqretsetall, sizeseq) when -outseq is NOT given:
the output is the file named after the input (acdOutFilename) and not the standard output. Run by the installed programs through emboss_prog_oracle_lib.main (`<program> -auto <args>`).

The sets of infoseq and seqret (sequence and feature outputs) are prompt runs (no -auto, standard input ends) over small ACD files of our own (EMBOSS_ACDROOT=acd/, invented text): the output item is processed (and its file opened) before a later prompt
ends the run, so the files left show the name of the reply: the value given, the default attribute of the item (also a reference, stdout, stderr, format::name) or the name made of the input (with the output qualifiers of the command line); the prompts also show when
" (optional)" is written. Only the codes and knowntypes files come from emboss_acd_synth.

    python3 -I generate_emboss_prog_wp112w_outname_oracle.py <program> <out.jsonl.gz> [rows] [seed]
"""
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_acd_synth as A  # noqa: E402
import emboss_prog_oracle_lib as L  # noqa: E402

INPUT = {'getorf': 'sequence', 'nthseqset': 'sequence', 'seqretsetall': 'sequence', 'sizeseq': 'sequences'}


PROMPTED = {'infoseq': ('outfile', 'outfile', 'html'), 'seqret': ('seqoutall', 'outseq', 'again')}


def gen_prompted(rnd, prog):
    kind, item, later = PROMPTED[prog]
    if prog == 'seqret' and rnd.random() < 0.3:
        kind, item = 'featout', 'outfeat'
    names = ['stdout', 'stderr', 'my.out', 'a.b', 'Out', '$(sequence.name).zz', '', '', '']
    if kind == 'featout':
        names += ['swiss::x.ft', 'embl::stdout', '$(sequence.name).out']
    if kind == 'seqoutall':
        names += ['fasta::x.seq', 'embl::stdout', '$(sequence.name).out']
    default = rnd.choice(names)
    attrs = ''.join(a for a, p in (('  default: "%s"\n' % default, 1.0 if default else 0.0), ('  extension: "%s"\n' % rnd.choice(['ext', 'X']), 0.15), ('  nullok: Y\n', 0.15)) if rnd.random() < p)
    if 'nullok' in attrs and rnd.random() < 0.5:
        attrs += '  nulldefault: Y\n'
    body = [('boolean: feature [\n  default: N\n]\n' if prog == 'seqret' else ''), 'seqall: sequence [\n  parameter: Y\n  type: "gapany"\n]\n']
    out = '%s: %s [\n  %s: Y\n%s]\n' % (kind, item, rnd.choice(['additional', 'additional', 'parameter', 'standard']), attrs)
    ask = 'boolean: %s [\n  standard: Y\n  prompt: "%s"\n]\n' % (later, rnd.choice(['Say more', 'Again', 'One more thing']))
    acd = ('application: %s [\n  documentation: "synthetic outputs"\n  groups: "Synthetic:a"\n]\nsection: input [\n  type: page\n  information: "in"\n]\n%sendsection: input\n'
           'section: output [\n  type: page\n  information: "out"\n]\n%s%sendsection: output\n') % (prog, ''.join(body), out, ask)
    syn, _ = A.synth(random.Random(1), prog)
    name = rnd.choice(['seqa', 'SeqB', 'ab_1', 'Q9-x'])
    files = {'n.fa': L.fasta(rnd, [(name, '', L.dna(rnd, rnd.randint(1, 30)))]), 'acd/%s.acd' % prog: acd,
             'acd/codes.english': syn['acd/codes.english'], 'acd/knowntypes.standard': syn['acd/knowntypes.standard']}
    args = ['-noauto', '-sequence', 'n.fa']
    if kind == 'featout':
        for q, values in (('-ofname', ['other']), ('-offormat', ['embl', 'gff']), ('-ofdirectory', ['.'])):
            if rnd.random() < 0.2:
                args += [q, rnd.choice(values)]
    if rnd.random() < 0.15:
        args += ['-' + item, rnd.choice(['given.out', 'stdout', 'stderr', 'x.y'])]
    if kind == 'seqoutall' and rnd.random() < 0.1:
        args += rnd.choice([['-ossingle'], ['-osdirectory', '.'], ['-osformat', 'embl']])
    return args, files, {'auto': False, 'acdroot': True}


def gen(rnd, prog):
    if prog in PROMPTED:
        return gen_prompted(rnd, prog)
    seqs = []
    for i in range(rnd.choice([1, 1, 2, 3])):
        name = rnd.choice(['seqa', 'SeqB', 'X', 'ab_1', 'sp|P1|NAME', 'a.b.c', 'Q9-x']) + ('' if i == 0 else str(i))
        seqs.append((name, rnd.choice(['', 'first', 'a longer description']), L.dna(rnd, rnd.randint(1, 120), orfs=True)))
    fname = rnd.choice(['n.fa', 'n.fa', 'In.FASTA', 'my_seqs.txt', 'data', 'x.y.z', 'sub/n.fa'])
    usa = rnd.choice(['%s', '%s', '%s', 'fasta::%s', '%s:' + seqs[0][0] if '|' not in seqs[0][0] else '%s']) % fname
    args = ['-' + INPUT[prog], usa]
    for q, values, p in (('-osformat2', ['fasta', 'embl', 'genbank', 'raw', 'text'], 0.25), ('-osextension2', ['out', 'Seq', ''], 0.2), ('-osname2', ['other', 'Two Words', ''], 0.2),
                         ('-osdirectory2', ['.', 'nodir'], 0.08), ('-sformat1', ['fasta', 'pearson'], 0.1)):
        if rnd.random() < p:
            args += [q.rstrip('12') if rnd.random() < 0.7 else q, rnd.choice(values)]
    return args, {fname: L.fasta(rnd, seqs)}


if __name__ == '__main__':
    program, out = sys.argv[1], sys.argv[2]
    if os.path.isabs(out) or '..' in out.replace('\\', '/').split('/') or out.startswith('~'):
        raise SystemExit('refused: the output path must be relative to the work directory (no absolute path, no .., no ~)')
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 60
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 20261223
    sys.argv = [sys.argv[0], out, str(n), str(seed)]
    L.main(program, lambda rnd, i, gdir: gen(rnd, program), n, seed)
