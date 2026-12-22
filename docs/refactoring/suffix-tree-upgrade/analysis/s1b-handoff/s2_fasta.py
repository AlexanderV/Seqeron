#!/usr/bin/env python3
"""FASTA helpers of the S2 hand-off package (work package S2.16). Python 3 standard library only; nothing is held in memory but one block (1 MiB) and the record table; nothing is sent anywhere.
  s2_fasta.py clean INPUT --text OUT.txt --table OUT.tsv [--no-case-fold] [--n-policy keep|reject] [--records concatenate|first]
      a STREAMING parser of the grammar of ADR-005 section 7.2.1 (the rulings of S2.11), independent of the C# reader: it writes the cleaned letters (one byte per letter, no header, no line break) and the record table
      (index TAB name as hex TAB start TAB length) and prints `OK <letters> <records> <sha256 of the letters>`; on a grammar error nothing is promised about the output files, it prints `ERROR <kind> <line> <offset>` and exits 2.
      The oracle analysis/bench/gen/fasta_oracle.py reads the whole file into memory (a genome of 3 GB does not fit the 8 GB of a VM): the two agree on every file of the test corpus (test_s2_fasta.py).
  s2_fasta.py make --text TEXT --out FASTA [--records K] [--seed S] [--limit N]
      a deterministic multi-record FASTA from the first N bytes of a text file of upper-case letters: K records of unequal length (the sum is the text), the line width 60, 70, 80 or unwrapped by record, the line ends LF or CRLF by
      record, lower case in some records, one name in UTF-8, one empty record, a header with an empty name; the cleaned letters of the file are exactly the text (the S2.11 fold maps lower case to upper case).
exit code: 0 ok, 2 usage or grammar error."""
import hashlib
import re
import sys

MAX_NAME = 1 << 20
BOM = b'\xef\xbb\xbf'
BLOCK = 1 << 20
FOLD = bytes.maketrans(bytes(range(97, 123)), bytes(range(65, 91)))
KEEP_BAD = re.compile(rb'[\x00-\x20\x7f]')
REJECT_BAD = re.compile(rb'[^ACGT]')


class Refused(Exception):
    def __init__(self, kind, line, offset):
        super().__init__(kind)
        self.kind, self.line, self.offset = kind, line, offset


def classify(byte):
    if byte == 0x0D:
        return 'lone-cr'
    if byte < 0x21 or byte == 0x7F:
        return 'control-byte'
    return 'not-nucleotide'


def pieces(fh, size_limit=BLOCK):
    """(piece, ends_line, line number, offset of the line's first byte, is_first_piece) of the file: a line longer than the block comes in several pieces; at the end of a line the LF, and the CR before it, are cut off"""
    line, offset, start, first, held = 1, 0, 0, True, b''
    if hasattr(fh, 'peek') and fh.peek(3)[:3] == BOM:
        fh.seek(3)
        offset = start = 3
    while True:
        chunk = fh.readline(size_limit)
        if not chunk:
            if held or not first:
                yield held, True, line, start, first
            return
        offset += len(chunk)
        chunk = held + chunk
        held = b''
        if chunk.endswith(b'\n'):
            body = chunk[:-1]
            if body.endswith(b'\r'):
                body = body[:-1]
            yield body, True, line, start, first
            first, line, start = True, line + 1, offset
        else:
            if chunk.endswith(b'\r'):          # the CR may belong to a CRLF whose LF opens the next piece
                held, chunk = b'\r', chunk[:-1]
            if chunk:
                yield chunk, False, line, start, first
                first = False


def clean(path, text_out, table_out, fold=True, reject=False, first_only=False, block=BLOCK):
    """returns (letters, records, sha256 hex); raises Refused"""
    sha = hashlib.sha256()
    letters = 0
    records = []        # (name bytes, start)
    bad = REJECT_BAD if reject else KEEP_BAD
    kind = None         # 'header', 'seq' or 'blank' for the line in progress
    name = bytearray()
    with open(path, 'rb') as fh, open(text_out, 'wb') as out:
        for chunk, ends, line, start, first in pieces(fh, block):
            if first:
                if chunk[:1] == b'>':
                    if first_only and records:
                        break
                    kind, name = 'header', bytearray(chunk[1:])
                elif chunk[:1] == b';':
                    raise Refused('comment', line, start)
                elif not chunk and ends:
                    kind = 'blank'
                else:
                    if not records:
                        raise Refused('sequence-before-header', line, start)
                    kind = 'seq'
            elif kind == 'header':
                name += chunk
            if kind == 'header':
                if ends:
                    if b'\r' in name:
                        raise Refused('lone-cr', line, start + 1 + name.index(b'\r'))
                    if len(name) > MAX_NAME:
                        raise Refused('name-too-long', line, start)
                    try:
                        bytes(name).decode('utf-8')
                    except UnicodeDecodeError as e:
                        raise Refused('name-not-utf8', line, start + 1 + e.start)
                    records.append((bytes(name), letters))
                continue
            if kind == 'seq' and chunk:
                m = bad.search(chunk)
                if m:
                    raise Refused(classify(chunk[m.start()]), line, start + m.start())
                data = chunk.translate(FOLD) if fold else chunk
                out.write(data)
                sha.update(data)
                letters += len(data)
    with open(table_out, 'w') as tf:
        for i, (nm, st) in enumerate(records):
            end = records[i + 1][1] if i + 1 < len(records) else letters
            tf.write(f'{i}\t{nm.hex()}\t{st}\t{end - st}\n')
    return letters, len(records), sha.hexdigest()


class SplitMix:
    def __init__(self, seed):
        self.s = seed & ((1 << 64) - 1)

    def next(self):
        m = (1 << 64) - 1
        self.s = (self.s + 0x9E3779B97F4A7C15) & m
        z = self.s
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & m
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & m
        return z ^ (z >> 31)

    def below(self, n):
        return self.next() % n


def make(text_path, out_path, records=6, seed=20261215, limit=None):
    """K records that partition the text (unequal lengths), plus an empty record after the third; the cleaned letters of the file are the text"""
    with open(text_path, 'rb') as fh:
        data = fh.read(limit) if limit else fh.read()
    n = len(data)
    if n == 0 or records < 1:
        raise ValueError('an empty text or no record')
    rng = SplitMix(seed)
    bounds = [0] + sorted(rng.below(n + 1) for _ in range(records - 1)) + [n]
    names = ['chr1 first record, 80 columns', 'seq2', 'scaffold_3 \u00e9\u00fc\u03b1 (utf-8 name)', '', 'contig5 lower case', 'record6 crlf and 70 columns', 'record7 unwrapped', 'record8 60 columns']
    widths = [80, 60, 70, 0, 80, 70, 0, 60]
    out = bytearray()

    def record(i, name, seg, eol, width, lower):
        out.extend(b'>' + name.encode('utf-8') + eol)
        if lower:
            seg = seg.lower()
        if width == 0:
            if seg:
                out.extend(seg + eol)
        else:
            for p in range(0, len(seg), width):
                out.extend(seg[p:p + width] + eol)

    for i in range(records):
        record(i, names[i % len(names)] + ('' if i < len(names) else f' copy {i}'), data[bounds[i]:bounds[i + 1]], b'\r\n' if i % 3 == 2 else b'\n', widths[i % len(widths)], i % 4 == 1 or i == 4)
        if i == min(2, records - 1):
            record(i, 'an empty record', b'', b'\n', 80, False)
    with open(out_path, 'wb') as fh:
        fh.write(bytes(out))
    return n, records + 1, hashlib.sha256(data).hexdigest()


def main(argv):
    if len(argv) < 2 or argv[0] not in ('clean', 'make'):
        print(__doc__)
        return 2
    opt, pos, i = {}, [], 1
    while i < len(argv):
        a = argv[i]
        if a == '--no-case-fold':
            opt['fold'] = False
            i += 1
        elif a.startswith('--') and i + 1 < len(argv):
            opt[a[2:]] = argv[i + 1]
            i += 2
        else:
            pos.append(a)
            i += 1
    if argv[0] == 'clean':
        if len(pos) != 1 or 'text' not in opt or 'table' not in opt:
            print(__doc__)
            return 2
        try:
            letters, recs, sha = clean(pos[0], opt['text'], opt['table'], fold=opt.get('fold', True), reject=opt.get('n-policy', 'keep') == 'reject', first_only=opt.get('records', 'concatenate') == 'first')
        except Refused as e:
            print(f'ERROR {e.kind} {e.line} {e.offset}')
            return 2
        print(f'OK {letters} {recs} {sha}')
        return 0
    if 'text' not in opt or 'out' not in opt:
        print(__doc__)
        return 2
    n, recs, sha = make(opt['text'], opt['out'], int(opt.get('records', 6)), int(opt.get('seed', 20261215)), int(opt['limit']) if 'limit' in opt else None)
    print(f'OK {n} {recs} {sha}')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
