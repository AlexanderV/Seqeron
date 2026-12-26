#!/usr/bin/env python3
"""B09 WP91 (F382): oracle of `mafft` with ONE input sequence (plain, --seedtable, --dash --excludehomologs --merge ends in this case) from the INSTALLED mafft 7.505-1 (Debian): the chain of programs of the script stops one after the other
(disttbfast / tbfast / splittbfast write the sequence back with "Warning: Only 1 sequence found."; dndpre and splittbfast refuse it; `--reorder` finds no file `order`; `--treeout` / `--distout` print the random name of the temporary directory).
Writes tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/mafft_single_sequence_oracle.jsonl.gz: {"id","args":[...],"files":{name:text},"rc","stdout","stderr","nondet":bool}
(nondet = the stderr holds the name of a temporary directory /tmp/mafft.XXXXXXXXXX: two runs differ, the port refuses). Usage: python3 -I scripts/alignment/gen_mafft_single_oracle.py"""
import gzip, io, json, os, subprocess, sys, tempfile

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tests', 'Seqeron', 'Seqeron.Genomics.Tests', 'TestData', 'Alignment', 'mafft_single_sequence_oracle.jsonl.gz')

UBI = '>ubiquitin\nMQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG\n'
DNA = '>dna1 a description\nacgtacgtaaccggttacgtnacgtacgtaaccggtt\n'
GAPPY = '>gappy\nMQIF--VKTLTG-KTITLEV\n'
LOWER = '>lower\nmqifvktltgktitlevepsdtienvkakiqdkegippdqq\n'
HAT3 = ''.join('0 1 1 %.5f %d %d %d %d k\n' % (9.0 - (i % 4), i, i, i, i) for i in range(12))
MERGE = '1 2\n3 4\n'

SEEDS = ['--seedtable', 'hat3.seed']
LINES = [
    [], ['--retree', '1'], ['--retree', '2', '--maxiterate', '2'], ['--retree', '1', '--maxiterate', '5'], ['--maxiterate', '5'], ['--retree', '3', '--maxiterate', '5'], ['--6merpair', '--retree', '1', '--maxiterate', '5'], ['--nofft'], ['--nofft', '--maxiterate', '3'],
    ['--fft', '--maxiterate', '3'], ['--text', '--maxiterate', '3'], ['--text'], ['--quiet', '--maxiterate', '3'], ['--quiet'], ['--localpair'], ['--localpair', '--maxiterate', '5'], ['--globalpair'], ['--globalpair', '--maxiterate', '5', '--thread', '2'],
    ['--genafpair'], ['--genafpair', '--maxiterate', '5', '--reorder'], ['--ep', '0.3', '--maxiterate', '2', '--localpair'], ['--auto'], ['--auto', '--quiet'], ['--parttree'], ['--dpparttree'], ['--dpparttree', '--retree', '1'], ['--parttree', '--partsize', '100', '--retree', '1'],
    ['--parttree', '--maxiterate', '3'], ['--large'], ['--memsavetree'], ['--reorder'], ['--reorder', '--clustalout'], ['--reorder', '--phylipout'], ['--inputorder', '--clustalout'], ['--clustalout'], ['--phylipout'], ['--namelength', '5', '--clustalout'], ['--outnum'],
    ['--anysymbol'], ['--anysymbol', '--reorder'], ['--op', '2', '--ep', '0.1'], ['--nuc'], ['--amino', '--quiet'], ['--thread', '2'], ['--treeout'], ['--distout'], ['--treeout', '--distout'],
    SEEDS + ['--localpair', '--maxiterate', '100'], SEEDS + ['--globalpair', '--maxiterate', '3'], SEEDS + ['--genafpair', '--maxiterate', '3'], SEEDS + ['--maxiterate', '3'], SEEDS + ['--retree', '2', '--maxiterate', '3'], SEEDS, SEEDS + ['--merge', 'm.txt'],
    SEEDS + ['--localpair'], SEEDS + ['--localpair', '--maxiterate', '0'], SEEDS + ['--globalpair', '--maxiterate', '0', '--quiet'], SEEDS + ['--6merpair'], SEEDS + ['--fft', '--maxiterate', '5'], SEEDS + ['--localpair', '--maxiterate', '5', '--merge', 'm.txt'],
    SEEDS + ['--retree', '1', '--maxiterate', '3'], SEEDS + ['--retree', '1'], SEEDS + ['--quiet'], SEEDS + ['--maxiterate', '3', '--quiet'], SEEDS + ['--localpair', '--maxiterate', '100', '--quiet'], SEEDS + ['--globalpair', '--maxiterate', '3', '--thread', '2'],
    SEEDS + ['--localpair', '--maxiterate', '3', '--op', '2', '--ep', '0.2'], SEEDS + ['--localpair', '--maxiterate', '3', '--reorder'], SEEDS + ['--localpair', '--maxiterate', '3', '--reorder', '--clustalout'], SEEDS + ['--localpair', '--maxiterate', '3', '--reorder', '--phylipout'],
    SEEDS + ['--localpair', '--maxiterate', '3', '--inputorder'], SEEDS + ['--localpair', '--maxiterate', '0', '--reorder'], SEEDS + ['--localpair', '--maxiterate', '3', '--anysymbol'], SEEDS + ['--localpair', '--maxiterate', '3', '--anysymbol', '--quiet'],
    SEEDS + ['--localpair', '--maxiterate', '3', '--treeout'], SEEDS + ['--localpair', '--maxiterate', '3', '--distout'], SEEDS + ['--localpair', '--maxiterate', '3', '--text'], SEEDS + ['--maxiterate', '3', '--anysymbol'], SEEDS + ['--maxiterate', '3', '--reorder'],
    SEEDS + ['--localpair', '--maxiterate', '3', '--namelength', '5', '--clustalout'], SEEDS + ['--localpair', '--maxiterate', '3', '--outnum'], SEEDS + ['--localpair', '--maxiterate', '3', '--nuc'], SEEDS + ['--localpair', '--maxiterate', '3', '--amino'],
    SEEDS + ['--localpair', '--maxiterate', '3', '--thread', '2'], SEEDS + ['--localpair', '--maxiterate', '3', '--weighti', '0'], SEEDS + ['--localpair', '--maxiterate', '3', '--unalignlevel', '0.3'], SEEDS + ['--globalpair', '--maxiterate', '1000'],
    SEEDS + ['--genafpair', '--maxiterate', '1000', '--retree', '1'],
]


def run(args, text):
    with tempfile.TemporaryDirectory() as td:
        files = {'in.fa': text, 'hat3.seed': HAT3, 'm.txt': MERGE}
        for n, v in files.items():
            with open(os.path.join(td, n), 'w') as f:
                f.write(v)
        p = subprocess.run(['mafft'] + args + ['in.fa'], cwd=td, capture_output=True, text=True, env=dict(os.environ, TMPDIR='/tmp'))
        return p


def main():
    cases = []
    for k, text in enumerate([UBI, DNA, GAPPY, LOWER]):
        for j, args in enumerate(LINES):
            if k > 0 and j % 4 != 0 and '--text' not in args:
                continue  # the other sequences on every fourth line and on the lines with --text
            p = run(args, text)
            nondet = '/tmp/mafft.' in p.stderr
            if nondet:
                p2 = run(args, text)
                assert p2.stderr != p.stderr, 'the temporary name did not change: ' + ' '.join(args)
            files = {'hat3.seed': HAT3, 'm.txt': MERGE} if (args[:1] == ['--seedtable'] or '--merge' in args) else {}
            cases.append({'id': 'single-%d-%03d' % (k, j), 'args': args, 'input': text, 'files': files, 'rc': p.returncode, 'stdout': p.stdout, 'stderr': p.stderr, 'nondet': nondet})
    with gzip.GzipFile(OUT, 'wb', 9, mtime=0) as gz:
        w = io.TextIOWrapper(gz, encoding='utf-8', newline='\n')
        for c in cases:
            w.write(json.dumps(c, ensure_ascii=False, separators=(',', ':')) + '\n')
        w.flush()
    print('cases', len(cases), 'nondet', sum(c['nondet'] for c in cases), file=sys.stderr)


if __name__ == '__main__':
    main()
