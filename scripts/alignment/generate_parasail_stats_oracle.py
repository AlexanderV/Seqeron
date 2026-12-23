#!/usr/bin/env python3
"""Records the oracle data of the program parasail_stats (B09 WP115b) from the program of the Ubuntu package (2.6.2+dfsg-1ubuntu2, /usr/bin/parasail_stats; PARASAIL_STATS names another one)
on generated inputs: FASTA / FASTQ texts with the irregularities kseq accepts, and gzip files with flush blocks, header fields, several members, truncations and damaged bytes (the program reads
them with zlib's gzread in calls of 16384 bytes, so what a damaged file still gives depends on where the units of 16384 bytes of each member lie).

  python3 scripts/alignment/generate_parasail_stats_oracle.py
      writes tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/parasail_stats_oracle.jsonl.gz
  python3 scripts/alignment/generate_parasail_stats_oracle.py OUT.jsonl SEED SMALL LARGE
      writes a larger sample (for a local comparison)
"""
import base64
import gzip
import json
import os
import random
import struct
import subprocess
import sys
import tempfile
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, os.pardir, os.pardir))
TARGET = os.path.join(ROOT, 'tests', 'Seqeron', 'Seqeron.Genomics.Tests', 'TestData', 'Alignment', 'parasail_stats_oracle.jsonl.gz')
PROGRAM = os.environ.get('PARASAIL_STATS', '/usr/bin/parasail_stats')


def small_text(rng):
    """A short FASTA / FASTQ text: comments before the first record, empty names and sequences, CRLF, control bytes, wrong quality lengths, cut anywhere."""
    out = bytearray()
    if rng.random() < 0.2:
        out += bytes(rng.choice(b'xyz \n#;') for _ in range(rng.randint(0, 20)))
    n = rng.choice([0, 1, 1, 2, 2, 3, 5, 20, 100])
    many = rng.random() < 0.02
    if many:
        n = rng.choice([50, 400])
    eol = rng.choice([b'\n', b'\n', b'\r\n'])
    fastq = rng.random() < 0.3
    for i in range(n):
        length = rng.choice([0, 1, rng.randint(0, 30), rng.randint(0, 200)])
        if many:
            length = rng.randint(20, 90)
        seq = bytes(rng.choice(b'ACGTacgtN-* ' if rng.random() < 0.1 else b'ACGT') for _ in range(length))
        if rng.random() < 0.05 and length:
            seq = seq[:length // 2] + bytes([rng.choice([0, 9, 200, ord('>'), ord('@'), ord('+')])]) + seq[length // 2 + 1:]
        name = rng.choice([b'', b's%d' % i, b'name with comment %d' % i, b'n\tc', b'x' * rng.randint(1, 40)])
        head = rng.choice([b'@' if fastq else b'>'] * 9 + [b'>', b'@'])
        out += head + name + eol
        width = rng.choice([1000, 7, 60])
        out += b''.join(seq[k:k + width] + eol for k in range(0, len(seq), width)) or (eol if rng.random() < 0.5 else b'')
        if head == b'@' or rng.random() < 0.03:
            q = len(seq) + rng.choice([0] * 12 + [-1, 1, 5])
            out += b'+' + rng.choice([b'', name]) + eol
            qual = bytes(rng.choice(b'IJ#@>+') for _ in range(max(0, q)))
            out += b''.join(qual[k:k + width] + eol for k in range(0, len(qual), width)) or eol
        if rng.random() < 0.05:
            out += eol
    if rng.random() < 0.3 and out:
        out = out[:rng.randint(0, len(out))]
    return bytes(out)


def damaged(rng, data):
    """The text as it is, gzipped, or gzipped and damaged."""
    if rng.random() < 0.45:
        return data
    g = bytearray(gzip.compress(data, rng.choice([1, 6, 9]), mtime=0))
    r = rng.random()
    if r < 0.3:
        return bytes(g)
    if r < 0.45:
        return bytes(g[:rng.randint(0, len(g))])
    if r < 0.55:
        g[-rng.randint(1, 8)] ^= 1 << rng.randrange(8)
        return bytes(g)
    if r < 0.65:
        for _ in range(rng.randint(1, 4)):
            g[rng.randrange(len(g))] ^= 1 << rng.randrange(8)
        return bytes(g)
    if r < 0.8:
        o = gzip.compress(small_text(rng), mtime=0)
        if rng.random() < 0.5:
            o = o[:rng.randint(0, len(o))] if rng.random() < 0.5 else o[:-4] + b'\0\0\0\0'
        return bytes(g) + o
    if r < 0.9:
        return bytes(g) + bytes(rng.choice(b'\x00\x1f\x8b>ACGT\n') for _ in range(rng.randint(1, 30)))
    return b'\x1f\x8b' + bytes(rng.randrange(256) for _ in range(rng.randint(0, 12)))


def large_text(rng, total):
    """A text of the given length made of few distinct records (it stays small compressed)."""
    records = []
    for i in range(rng.randint(2, 6)):
        length = rng.randint(0, 900)
        seq = (bytes(rng.choice(b'ACGT') for _ in range(rng.randint(1, 30))) * 900)[:length]
        if rng.random() < 0.3:
            q = length if rng.random() < 0.9 else length + 1
            records.append(b'@q%d\n' % i + seq + b'\n+\n' + b'I' * q + rng.choice([b'\n', b'\r\n']))
        else:
            records.append(b'>s%d c\n' % i + seq + b'\n')
    out = bytearray()
    while len(out) < total:
        out += rng.choice(records)
    return bytes(out[:total])


def member(rng, data):
    """One gzip member: any level, strategy and flush points; sometimes the optional header fields."""
    level = rng.choice([1, 4, 6, 9]) if len(data) > 2000 else rng.choice([0, 1, 4, 6, 9])
    c = zlib.compressobj(level, 8, -15, rng.choice([1, 8, 9]), rng.choice([0, 0, 1, 2, 3, 4]) if len(data) <= 40000 else 0)
    body, at = b'', 0
    while at < len(data) and rng.random() < 0.4:
        k = rng.randint(1, len(data) - at)
        body += c.compress(data[at:at + k]) + c.flush(rng.choice([zlib.Z_SYNC_FLUSH, zlib.Z_FULL_FLUSH, zlib.Z_PARTIAL_FLUSH]))
        at += k
    body += c.compress(data[at:]) + c.flush()
    head, fields = bytearray(b'\x1f\x8b\x08\x00\0\0\0\0\0\x03'), b''
    flags = 0
    if rng.random() < 0.2:
        flags = rng.choice([1, 2, 4, 8, 16, 2 | 8, 4 | 8 | 16 | 2])
        if flags & 4:
            extra = bytes(rng.randrange(256) for _ in range(rng.randint(0, 20)))
            fields += struct.pack('<H', len(extra)) + extra
        if flags & 8:
            fields += b'name\0'
        if flags & 16:
            fields += b'comment\0'
        head[3] = flags
    header = bytes(head) + fields
    if flags & 2:
        crc = zlib.crc32(header) & 0xffff
        header += struct.pack('<H', crc ^ (1 if rng.random() < 0.2 else 0))
    return header + body + struct.pack('<II', zlib.crc32(data), len(data) & 0xffffffff)


def large_file(rng):
    """One to three members around the 16384-byte units, then perhaps damaged."""
    g = bytearray()
    for _ in range(rng.choice([1, 1, 1, 2, 3])):
        total = rng.choice([0, 1, rng.randint(1, 300), 16383, 16384, 16385, 32768, rng.randint(1, 60000)])
        g += member(rng, large_text(rng, total))
    r = rng.random()
    if r < 0.3:
        g = g[:rng.randint(2, len(g))]
    elif r < 0.65:
        for _ in range(rng.randint(1, 3)):
            g[rng.randrange(2, len(g))] ^= 1 << rng.randrange(8)
    elif r < 0.75:
        i = rng.randrange(2, len(g))
        g[i:i + rng.randint(1, 50)] = bytes(rng.randrange(256) for _ in range(rng.randint(0, 50)))
    elif r < 0.8:
        g += bytes(rng.choice([0, 0x1f, 0x8b, 8, 65]) for _ in range(rng.randint(1, 20)))
    return bytes(g)


def command_line(rng, data):
    r = rng.random()
    files, stdin = {'in.fa': data}, None
    if r < 0.85:
        args = ['in.fa']
    elif r < 0.91:
        args, files, stdin = [rng.choice(['stdin', 'stdin.fa'])], {}, data
    elif r < 0.94:
        args = ['nosuch']
    elif r < 0.97:
        args = []
    else:
        args = ['in.fa'] + [rng.choice(['x', '-h', 'in.fa'])] * rng.randint(1, 2)
    return args, files, stdin


def record(work, args, files, stdin):
    for name, content in files.items():
        with open(os.path.join(work, name), 'wb') as f:
            f.write(content)
    p = subprocess.run([PROGRAM] + args, input=stdin or b'', capture_output=True, env={'LC_ALL': 'C'}, cwd=work)
    for name in files:
        os.remove(os.path.join(work, name))
    case = {'args': args, 'files': {k: base64.b64encode(v).decode() for k, v in files.items()}}
    if stdin is not None:
        case['stdin'] = base64.b64encode(stdin).decode()
    return {'case': case, 'expected': {'exit': p.returncode, 'stdout': p.stdout.decode('latin1'), 'stderr': p.stderr.decode('latin1')}}


def main():
    local = sys.argv[1:]
    target, seed, small, large = (local[0], int(local[1]), int(local[2]), int(local[3])) if local else (TARGET, 115, 700, 350)
    rng = random.Random(seed)
    work = tempfile.mkdtemp(prefix='parasail-stats-')
    records = [record(work, *command_line(rng, damaged(rng, small_text(rng)))) for _ in range(small)]
    records += [record(work, ['in.fa'], {'in.fa': large_file(rng)}, None) for _ in range(large)]
    text = ''.join(json.dumps(r, separators=(',', ':')) + '\n' for r in records).encode()
    if local:
        open(target, 'wb').write(text)
    else:
        with open(target, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as f:
            f.write(text)
    print(len(records), 'command lines,', os.path.getsize(target), 'bytes')


if __name__ == '__main__':
    main()
