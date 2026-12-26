#!/usr/bin/env python3
"""Real spades.py 3.15.5 (apt) output for the F3120 separating case (round 16): a `--sc -k 25` read set on which GraphCore::IncomingEdges' order (ascending conjugate edge
id) and ascending edge id give different contigs. The reads were found by a random search over small repeat genomes (port with either order); this script reruns the binary
on the reads of the frozen row (or on a FASTA file) and records contigs.fasta.

Usage: python3 -I spades_incoming_order_real.py <reads.fa | previous.jsonl.gz> <work dir> <out.jsonl.gz>"""
import gzip, json, shutil, subprocess, sys


def fasta(path):
    out = []
    for line in open(path):
        if line.startswith('>'):
            out.append('')
        else:
            out[-1] += line.strip()
    return out


def main():
    source, work, out = sys.argv[1], sys.argv[2], sys.argv[3]
    reads = json.loads(gzip.open(source, 'rt').readline())['reads'] if source.endswith('.gz') else fasta(source)
    shutil.rmtree(work, ignore_errors=True)
    path = work + '.fa'
    with open(path, 'w') as f:
        for i, s in enumerate(reads):
            f.write(f'>r{i}\n{s}\n')
    subprocess.run(['spades.py', '--sc', '--only-assembler', '-t', '1', '-k', '25', '-s', path, '-o', work], check=True, stdout=subprocess.DEVNULL)
    with gzip.GzipFile(out, 'wb', mtime=0) as f:
        f.write((json.dumps(dict(k=25, reads=reads, contigs=fasta(work + '/contigs.fasta')), separators=(',', ':')) + '\n').encode())


if __name__ == '__main__':
    main()
