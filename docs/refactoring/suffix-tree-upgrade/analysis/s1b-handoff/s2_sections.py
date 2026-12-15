#!/usr/bin/env python3
"""Section reader of the S2 hand-off package (work package S2.16): a decoder of the SESA container written from ADR-003 (the header page and the section table) and ADR-005 section 7.2.2 (DOCMAP) only. No code of the
product is used, nothing is held in memory but one block (1 MiB) and, for the record table, its own payload. It reads format 1.0 and 1.1 (minor version 1), POS_WIDTH 4 and 5, and every section kind (the kind 14, DOCMAP, and 15 included).
  s2_sections.py header  <container>                          the header as JSON (version, n, node count, LRS depth and rank, sigma, POS_WIDTH, TEXT_SHA256, the section table)
  s2_sections.py hash    <container> [--crc-c BINARY]          one line per section: kind NAME offset length SHA-256 [crc ok]; with --crc-c the CRC-32C of every section is computed by the independent C program
                                                              (analysis/em/crc32c_ref.c: BINARY <file> <offset> <length> prints the hex value) and compared with the table; without it the CRC is not checked here
                                                              (the Sections level of the product checks it, `sesa handoff open --level sections`)
  s2_sections.py docmap  <container>                          the record table: the number of records and, for every record, index, start, length and the name as hex, as JSON
  s2_sections.py compare-docmap <container> <records.tsv>      the record table of the container against the table of the streaming cleaner (index, name hex, start, length): JSON {present, records, equal, first_difference}; exit 0 when equal
  s2_sections.py tsv     <container> <kind> <n> <profile>      the rows of reference_hashes_s2.tsv for this container: kind n profile item sha256 bytes note (item = section:NAME)
Exit code 0 = read; 2 = usage; 3 = not a SESA container, a table that does not parse, or a CRC that differs."""
import hashlib
import json
import struct
import subprocess
import sys

MAGIC = b'\x89SESA\r\n\x1a'
NAMES = {1: 'TEXT', 2: 'ALPHABET', 3: 'SA', 4: 'LCP', 5: 'LCP_OVERFLOW', 6: 'CHILD', 9: 'RMQ', 11: 'BUILD_INFO', 12: 'PSI', 13: 'COUNTS', 14: 'DOCMAP', 15: 'CHILD_ESC'}
BLOCK = 1 << 20


class FormatError(Exception):
    pass


def read_header(fh):
    """(header dict, sections list) of an open container; raises FormatError"""
    page = fh.read(4096)
    if len(page) != 4096:
        raise FormatError('shorter than the header page')
    if page[:8] != MAGIC:
        raise FormatError('not a SESA container (magic)')
    magic, major, minor, probe, n, nodes, size, toff, count, esize, lrsd, lrsr, posw, sigma = struct.unpack_from('<8sHHIqqqqiiqqii', page, 0)
    if major != 1 or toff != 128 or esize != 64 or count < 0 or 128 + 64 * count > 4096:
        raise FormatError(f'unreadable header: major {major}, table offset {toff}, entry size {esize}, {count} sections')
    sections = []
    for i in range(count):
        e = struct.unpack_from('<iiqqqiiqqII', page, toff + esize * i)
        sections.append({'kind': e[0], 'name': NAMES.get(e[0], f'KIND{e[0]}'), 'flags': e[1], 'offset': e[2], 'length': e[3], 'count': e[4], 'elem': e[5], 'codec': e[6], 'p0': e[7], 'p1': e[8], 'crc': e[9]})
    flags, _reserved, hcrc = struct.unpack_from('<qII', page, 112)
    header = {'major': major, 'minor': minor, 'n': n, 'node_count': nodes, 'file_size': size, 'sections': count, 'lrs_depth': lrsd, 'lrs_rank': lrsr, 'pos_width': posw, 'sigma': sigma,
              'text_sha256': page[80:112].hex(), 'flags': flags, 'header_crc': hcrc}
    return header, sections


def blocks(fh, offset, length):
    fh.seek(offset)
    left = length
    while left > 0:
        b = fh.read(min(BLOCK, left))
        if not b:
            raise FormatError(f'short read at {offset + length - left}')
        left -= len(b)
        yield b


def section_hashes(path, crc_binary=None):
    """list of (section, sha256 hex, crc status) in table order; crc status is 'ok', 'MISMATCH %08x != %08x' or '' when not checked"""
    out = []
    with open(path, 'rb') as fh:
        header, sections = read_header(fh)
        fh.seek(0, 2)
        if fh.tell() != header['file_size']:
            raise FormatError(f"FILE_SIZE {header['file_size']} but the file has {fh.tell()} bytes")
        for s in sections:
            h = hashlib.sha256()
            for b in blocks(fh, s['offset'], s['length']):
                h.update(b)
            status = ''
            if crc_binary:
                got = int(subprocess.check_output([crc_binary, path, str(s['offset']), str(s['length'])]).decode().strip(), 16)
                status = 'ok' if got == s['crc'] else f"MISMATCH {got:08x} != {s['crc']:08x}"
            out.append((s, h.hexdigest(), status))
    return header, out


def decode_docmap(path):
    """the record table (ADR-005 section 7.2.2): START[0..r-1], NAME[0..r] (r + 1 offsets) in w bytes each, then the name area of P bytes; w = POS_WIDTH. Returns None when the container has no DOCMAP."""
    with open(path, 'rb') as fh:
        header, sections = read_header(fh)
        s = next((x for x in sections if x['kind'] == 14), None)
        if s is None:
            return None
        w, r, p = header['pos_width'], s['count'], s['p0']
        need = w * (2 * r + 1) + p + (3 if w == 5 else 0)
        if s['length'] != need or s['elem'] != w or s['codec'] != 1 or s['p1'] != 0 or r < 1:
            raise FormatError(f"DOCMAP entry does not fit its layout: length {s['length']} (expected {need}), elem {s['elem']}, codec {s['codec']}, count {r}")
        fh.seek(s['offset'])
        data = fh.read(s['length'])

    def num(i):
        return int.from_bytes(data[i * w:(i + 1) * w], 'little')
    starts = [num(i) for i in range(r)]
    names = [num(r + i) for i in range(r + 1)]
    area = data[w * (2 * r + 1):w * (2 * r + 1) + p]
    if names[0] != 0 or names[r] != p or any(b < a for a, b in zip(names, names[1:])):
        raise FormatError('DOCMAP name offsets are not ascending from 0 to P')
    records = []
    for i in range(r):
        end = starts[i + 1] if i + 1 < r else header['n']
        records.append({'index': i, 'start': starts[i], 'length': end - starts[i], 'name_hex': area[names[i]:names[i + 1]].hex()})
    return {'records': r, 'name_bytes': p, 'pos_width': w, 'table': records}


def compare_docmap(path, records_tsv):
    """the container's record table against the cleaner's table: {present, records, equal, first_difference}"""
    d = decode_docmap(path)
    with open(records_tsv) as fh:
        expected = [line.rstrip('\n').split('\t') for line in fh if line.strip()]
    if d is None:
        return {'present': False, 'records': 0, 'expected_records': len(expected), 'equal': not expected, 'first_difference': None if not expected else 'no DOCMAP section, the FASTA has records'}
    first = None
    if d['records'] != len(expected):
        first = f"{d['records']} records in the container, {len(expected)} in the FASTA"
    else:
        for rec, exp in zip(d['table'], expected):
            got = (rec['index'], rec['name_hex'], rec['start'], rec['length'])
            want = (int(exp[0]), exp[1], int(exp[2]), int(exp[3]))
            if got != want:
                first = f'record {rec["index"]}: container {got}, FASTA {want}'
                break
    return {'present': True, 'records': d['records'], 'expected_records': len(expected), 'equal': first is None, 'first_difference': first}


def tsv_rows(path, kind, n, profile):
    header, hashed = section_hashes(path)
    rows = []
    for s, sha, _ in hashed:
        rows.append((kind, n, profile, f"section:{s['name']}", sha, s['length'], f"offset {s['offset']}"))
    return rows


def main(argv):
    if len(argv) < 2 or argv[0] not in ('header', 'hash', 'docmap', 'tsv', 'compare-docmap'):
        print(__doc__)
        return 2
    cmd, path = argv[0], argv[1]
    try:
        if cmd == 'header':
            with open(path, 'rb') as fh:
                header, sections = read_header(fh)
            print(json.dumps({**header, 'section_table': sections}, indent=1))
        elif cmd == 'hash':
            crc = argv[argv.index('--crc-c') + 1] if '--crc-c' in argv else None
            header, hashed = section_hashes(path, crc)
            bad = 0
            for s, sha, status in hashed:
                print(f"{s['kind']} {s['name']} {s['offset']} {s['length']} {sha}{' crc ' + status if status else ''}")
                bad += status.startswith('MISMATCH')
            print(f"header n={header['n']} nodecount={header['node_count']} lrsdepth={header['lrs_depth']} lrsrank={header['lrs_rank']} sigma={header['sigma']} width={header['pos_width']} minor={header['minor']} textsha={header['text_sha256']}")
            if bad:
                return 3
        elif cmd == 'docmap':
            d = decode_docmap(path)
            print(json.dumps(d if d is not None else {'records': 0, 'table': []}, indent=1))
        elif cmd == 'compare-docmap':
            if len(argv) != 3:
                print(__doc__)
                return 2
            result = compare_docmap(path, argv[2])
            print(json.dumps(result))
            if not result['equal']:
                return 3
        else:
            if len(argv) != 5:
                print(__doc__)
                return 2
            for r in tsv_rows(path, argv[2], argv[3], argv[4]):
                print('\t'.join(str(x) for x in r))
    except (FormatError, OSError, ValueError, subprocess.SubprocessError) as e:
        print(f's2_sections: {e}', file=sys.stderr)
        return 3
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
