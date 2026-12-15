#!/usr/bin/env python3
"""Tests of the FASTA and section helpers of the S2 package (work package S2.16): the streaming cleaner s2_fasta.py against the independent oracle of the S2.11 package (analysis/bench/gen/fasta_oracle.py: it reads the whole file, so
it is the oracle of the tests and not the tool of a genome) on a corpus of files and of faults, at every block size down to 1 byte (a line, a CRLF or a header cut at a block border); the generator of multi-record files; the section reader
s2_sections.py on containers written here from ADR-003 and ADR-005 section 7.2.2 (POS_WIDTH 4 and 5, the record table, the faults).
usage: python3 -I test_s2_fasta.py"""
import hashlib
import importlib.util
import json
import os
import struct
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ORACLE = os.path.join(HERE, '..', 'bench', 'gen', 'fasta_oracle.py')


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


FA = load('s2_fasta')
SE = load('s2_sections')


def oracle(data, *opts):
    with tempfile.TemporaryDirectory() as d:
        src = os.path.join(d, 'in.fa')
        with open(src, 'wb') as fh:
            fh.write(data)
        p = subprocess.run([sys.executable, '-I', ORACLE, src, '--text', os.path.join(d, 't'), '--table', os.path.join(d, 'r'), *opts], capture_output=True, text=True)
        if p.returncode == 0:
            with open(os.path.join(d, 't'), 'rb') as t, open(os.path.join(d, 'r')) as r:
                return 'OK', t.read(), r.read()
        return p.stdout.split()[1] if p.stdout.startswith('ERROR') else 'ERROR?', None, None


def mine(data, block=1 << 20, **kw):
    with tempfile.TemporaryDirectory() as d:
        src = os.path.join(d, 'in.fa')
        with open(src, 'wb') as fh:
            fh.write(data)
        try:
            letters, recs, sha = FA.clean(src, os.path.join(d, 't'), os.path.join(d, 'r'), block=block, **kw)
        except FA.Refused as e:
            return e.kind, None, None
        with open(os.path.join(d, 't'), 'rb') as t, open(os.path.join(d, 'r')) as r:
            text, table = t.read(), r.read()
        assert letters == len(text) and sha == hashlib.sha256(text).hexdigest() and recs == len(table.splitlines())
        return 'OK', text, table


CORPUS = {
    'plain': b'>one\nACGT\nAC\n',
    'crlf': b'>one\r\nACGT\r\nAC\r\n>two\r\nGG\r\n',
    'mixed ends': b'>one\nAC\r\nGT\n>two\r\nT\n',
    'lower case': b'>one\nacgtnACGTN\n',
    'blank lines': b'\n\n>one\n\nAC\n\n\nGT\n\n',
    'bom': b'\xef\xbb\xbf>one\nACGT\n',
    'no final newline': b'>one\nACGT',
    'header only': b'>one\n>two\n',
    'empty name': b'>\nACGT\n>x\nT\n',
    'utf-8 name': '>éü café\nACGT\n'.encode(),
    'empty file': b'',
    'blank file': b'\n\n\r\n',
    'letters kept': b'>x\nAC*-GT\xc3\xa9\n',
    'n letters': b'>x\nACNNNNGT\n',
    'long line': b'>x\n' + b'ACGT' * 5000 + b'\n',
    'a million records': b''.join(b'>r%d\nAC\n' % i for i in range(300)),
}
FAULTS = {
    'lone cr in a sequence': b'>x\nAC\rGT\n',
    'lone cr at the end': b'>x\nACGT\r',
    'lone cr at the start of a line': b'>x\n\rACGT\n',
    'comment': b'>x\n;note\nACGT\n',
    'sequence before the first header': b'ACGT\n>x\nAC\n',
    'control byte': b'>x\nAC\x01GT\n',
    'space in a sequence': b'>x\nAC GT\n',
    'delete byte': b'>x\nAC\x7fGT\n',
    'bad utf-8 name': b'>\xff\xfe\nACGT\n',
    'cr inside a name': b'>a\rb\nACGT\n',
    'name of 2^20 + 1 bytes': b'>' + b'a' * ((1 << 20) + 1) + b'\nAC\n',
}


class CleanerAgainstTheOracle(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not os.path.exists(ORACLE):
            raise unittest.SkipTest('the oracle fasta_oracle.py of the S2.11 package is not here (it is a repository file, not in the image)')

    def test_every_file_of_the_corpus_gives_the_same_letters_and_table(self):
        for name, data in CORPUS.items():
            with self.subTest(name=name):
                self.assertEqual(mine(data), oracle(data))

    def test_every_block_size_down_to_one_byte_gives_the_same_answer(self):
        for name in ('crlf', 'mixed ends', 'blank lines', 'bom', 'utf-8 name', 'no final newline', 'empty name', 'lower case'):
            for block in (1, 2, 3, 5, 7, 64):
                with self.subTest(name=name, block=block):
                    self.assertEqual(mine(CORPUS[name], block=block), oracle(CORPUS[name]))

    def test_every_fault_is_refused_by_both(self):
        for name, data in FAULTS.items():
            with self.subTest(name=name):
                got, want = mine(data)[0], oracle(data)[0]
                self.assertNotEqual(got, 'OK', name)
                self.assertEqual(got, want)

    def test_the_faults_are_refused_at_every_block_size_too(self):
        for name in ('lone cr in a sequence', 'lone cr at the end', 'comment', 'control byte', 'bad utf-8 name'):
            for block in (1, 2, 3):
                with self.subTest(name=name, block=block):
                    self.assertEqual(mine(FAULTS[name], block=block)[0], oracle(FAULTS[name])[0])

    def test_the_options_agree(self):
        data = b'>a\nacgtnn\n>b\nTT\n'
        self.assertEqual(mine(data, fold=False), oracle(data, '--no-case-fold'))
        self.assertEqual(mine(data, reject=True)[0], oracle(data, '--n-policy', 'reject')[0])
        self.assertEqual(mine(b'>a\nACGT\n>b\nTT\n>c\nGG\n', first_only=True), oracle(b'>a\nACGT\n>b\nTT\n>c\nGG\n', '--records', 'first'))
        self.assertEqual(mine(b'>a\nACGT\n>b\n;x\n', first_only=True)[0], 'OK', 'the rest of the input is not looked at')

    def test_the_benchmark_files_agree_when_they_are_here(self):
        base = os.environ.get('SEQERON_BENCH_DIR', '')
        for name in ('dna_1m.fa', 'dna_1m.crlf.fa', 'dna_1m.lower.fa', 'dna_1m.nrec.fa', 'dna_1m.blank.fa', 'dna_1m.fa60.fa'):
            path = os.path.join(base, 'data', name)
            if not base or not os.path.exists(path):
                continue
            with self.subTest(name=name), open(path, 'rb') as fh:
                data = fh.read()
                self.assertEqual(mine(data), oracle(data))


class CleanerCommandLine(unittest.TestCase):
    def run_cli(self, *args):
        return subprocess.run([sys.executable, '-I', os.path.join(HERE, 's2_fasta.py'), *args], capture_output=True, text=True)

    def test_clean_prints_the_count_and_the_hash_and_a_fault_exits_2(self):
        with tempfile.TemporaryDirectory() as d:
            src = os.path.join(d, 'a.fa')
            with open(src, 'wb') as fh:
                fh.write(b'>a\nACGT\n>b\nGG\n')
            p = self.run_cli('clean', src, '--text', os.path.join(d, 't'), '--table', os.path.join(d, 'r'))
            self.assertEqual(p.returncode, 0, p.stdout)
            self.assertEqual(p.stdout.split()[:3], ['OK', '6', '2'])
            self.assertEqual(p.stdout.split()[3], hashlib.sha256(b'ACGTGG').hexdigest())
            with open(src, 'wb') as fh:
                fh.write(b'>a\nAC\x01\n')
            p = self.run_cli('clean', src, '--text', os.path.join(d, 't'), '--table', os.path.join(d, 'r'))
            self.assertEqual((p.returncode, p.stdout.split()[:2]), (2, ['ERROR', 'control-byte']))
            self.assertEqual(self.run_cli('clean', src).returncode, 2)
            self.assertEqual(self.run_cli().returncode, 2)

    def test_options_reach_the_parser(self):
        with tempfile.TemporaryDirectory() as d:
            src = os.path.join(d, 'a.fa')
            with open(src, 'wb') as fh:
                fh.write(b'>a\nacgt\n>b\nNN\n')
            t, r = os.path.join(d, 't'), os.path.join(d, 'r')
            self.assertEqual(self.run_cli('clean', src, '--text', t, '--table', r, '--no-case-fold').stdout.split()[:2], ['OK', '6'])
            with open(t, 'rb') as fh:
                self.assertEqual(fh.read(), b'acgtNN')
            self.assertEqual(self.run_cli('clean', src, '--text', t, '--table', r, '--n-policy', 'reject').returncode, 2)
            self.assertEqual(self.run_cli('clean', src, '--text', t, '--table', r, '--records', 'first').stdout.split()[:3], ['OK', '4', '1'])


class Generator(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.d = self._tmp.name
        self.text = os.path.join(self.d, 'text')
        with open(self.text, 'wb') as fh:
            fh.write(bytes(b'ACGT'[(i * 7 + i // 5) % 4] for i in range(5000)))

    def tearDown(self):
        self._tmp.cleanup()

    def make(self, **kw):
        out = os.path.join(self.d, 'x.fa')
        FA.make(self.text, out, **kw)
        with open(out, 'rb') as fh:
            return fh.read()

    def test_the_letters_of_the_file_are_exactly_the_text(self):
        data = self.make(records=6)
        got = mine(data)
        with open(self.text, 'rb') as fh:
            self.assertEqual(got[1], fh.read())

    def test_the_records_are_unequal_one_is_empty_one_has_a_utf8_name_and_lines_end_two_ways(self):
        data = self.make(records=6)
        status, text, table = mine(data)
        rows = [line.split('\t') for line in table.splitlines()]
        self.assertEqual(len(rows), 7)
        self.assertIn('0', [r[3] for r in rows], 'an empty record')
        names = [bytes.fromhex(r[1]).decode() for r in rows]
        self.assertTrue(any(ord(c) > 127 for n in names for c in n))
        self.assertIn(b'\r\n', data)
        self.assertIn(b'\n>', data)
        self.assertTrue(any(c.islower() for c in data.decode('utf-8', 'ignore') if c in 'acgt'), 'lower case in some record')
        self.assertGreater(len({int(r[3]) for r in rows}), 3)

    def test_the_same_seed_gives_the_same_bytes_and_another_seed_another_file(self):
        self.assertEqual(self.make(records=5, seed=1), self.make(records=5, seed=1))
        self.assertNotEqual(self.make(records=5, seed=1), self.make(records=5, seed=2))

    def test_one_record_and_a_limit(self):
        data = self.make(records=1, limit=1000)
        status, text, table = mine(data)
        self.assertEqual(len(text), 1000)
        self.assertEqual(len(table.splitlines()), 2, 'the one record and the empty one that follows it')
        with self.assertRaises(ValueError):
            FA.make(self.text, os.path.join(self.d, 'y.fa'), records=0)

    def test_make_without_its_options_is_a_usage_error(self):
        self.assertEqual(subprocess.run([sys.executable, '-I', os.path.join(HERE, 's2_fasta.py'), 'make', '--records', '3'], capture_output=True, text=True).returncode, 2)

    def test_the_command_line_makes_and_prints(self):
        out = os.path.join(self.d, 'cli.fa')
        p = subprocess.run([sys.executable, '-I', os.path.join(HERE, 's2_fasta.py'), 'make', '--text', self.text, '--out', out, '--records', '4'], capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(p.stdout.split()[:3], ['OK', '5000', '5'])
        self.assertEqual(subprocess.run([sys.executable, '-I', os.path.join(HERE, 's2_fasta.py'), 'make'], capture_output=True, text=True).returncode, 2)


# ---------------------------------------------------------------------------------------------------------------------------------- the section reader on a container written here
def container(n=10, width=4, docmap=None, minor=0, wrong_size=False, bad_magic=False):
    """a container of the layout of ADR-003 (a 4096-byte header page, a table of 64-byte entries at 128) with a few sections; docmap = list of (name, start) or None"""
    payloads = [(1, b'T' * 5), (3, bytes(range(40))), (4, b'\x00' * (n + 1))]
    if docmap is not None:
        w, names, starts = width, [nm.encode() for nm, _ in docmap], [st for _, st in docmap]
        body = b''.join(s.to_bytes(w, 'little') for s in starts)
        off, area = 0, b''
        offsets = []
        for nm in names:
            offsets.append(off)
            off += len(nm)
            area += nm
        offsets.append(off)
        body += b''.join(o.to_bytes(w, 'little') for o in offsets) + area + (b'\x00\x00\x00' if w == 5 else b'')
        payloads.insert(1, (14, body, len(docmap), len(area)))
    entries, blob, offset = [], b'', 8192
    for item in payloads:
        kind, data = item[0], item[1]
        count, p0 = (item[2], item[3]) if kind == 14 else (len(data), 0)
        entries.append(struct.pack('<iiqqqiiqqII', kind, 0, offset, len(data), count, width if kind == 14 else 1, 1, p0, 0, 0, 0))
        blob += data + b'\x00' * (-len(data) % 4096)
        offset += len(data) + (-len(data) % 4096)
    page = bytearray(4096)
    size = 8192 + len(blob) - (1 if wrong_size else 0)
    struct.pack_into('<8sHHIqqqqiiqqii', page, 0, b'\x89SESA\r\n\x1a' if not bad_magic else b'XXXXXXXX', 1, minor, 0x01020304, n, 2 * n + 1, size, 128, len(entries), 64, 7, 3, width, 4)
    page[80:112] = bytes(range(32))
    for i, e in enumerate(entries):
        page[128 + 64 * i:128 + 64 * (i + 1)] = e
    return bytes(page) + b'\x00' * 4096 + blob


class SectionReader(unittest.TestCase):
    def write(self, data):
        d = tempfile.mkdtemp()
        self.addCleanup(lambda: __import__('shutil').rmtree(d, ignore_errors=True))
        path = os.path.join(d, 'c.sesa')
        with open(path, 'wb') as fh:
            fh.write(data)
        return path

    def test_header_and_sections_are_read(self):
        path = self.write(container(minor=1, docmap=[('a', 0), ('bb', 4)]))
        header, hashed = SE.section_hashes(path)
        self.assertEqual((header['n'], header['minor'], header['pos_width'], header['sigma'], header['lrs_depth'], header['lrs_rank']), (10, 1, 4, 4, 7, 3))
        self.assertEqual(header['text_sha256'], bytes(range(32)).hex())
        self.assertEqual([s['name'] for s, _, _ in hashed], ['TEXT', 'DOCMAP', 'SA', 'LCP'])
        self.assertEqual(hashed[0][1], hashlib.sha256(b'T' * 5).hexdigest())
        self.assertEqual(hashed[2][0]['length'], 40)

    def test_the_record_table_is_decoded_at_both_widths(self):
        for width in (4, 5):
            with self.subTest(width=width):
                path = self.write(container(width=width, docmap=[('one', 0), ('', 4), ('té', 4)]))
                d = SE.decode_docmap(path)
                self.assertEqual((d['records'], d['pos_width']), (3, width))
                self.assertEqual([(r['start'], r['length']) for r in d['table']], [(0, 4), (4, 0), (4, 6)])
                self.assertEqual([bytes.fromhex(r['name_hex']).decode() for r in d['table']], ['one', '', 'té'])

    def test_a_container_without_a_table_has_none(self):
        self.assertIsNone(SE.decode_docmap(self.write(container())))

    def test_the_table_is_compared_with_the_cleaners_table(self):
        path = self.write(container(docmap=[('a', 0), ('bb', 4)]))
        tsv = os.path.join(os.path.dirname(path), 'r.tsv')
        with open(tsv, 'w') as fh:
            fh.write(f'0\t{"a".encode().hex()}\t0\t4\n1\t{"bb".encode().hex()}\t4\t6\n')
        self.assertEqual(SE.compare_docmap(path, tsv), {'present': True, 'records': 2, 'expected_records': 2, 'equal': True, 'first_difference': None})
        with open(tsv, 'w') as fh:
            fh.write(f'0\t{"a".encode().hex()}\t0\t4\n1\t{"bc".encode().hex()}\t4\t6\n')
        r = SE.compare_docmap(path, tsv)
        self.assertFalse(r['equal'])
        self.assertIn('record 1', r['first_difference'])
        with open(tsv, 'w') as fh:
            fh.write(f'0\t{"a".encode().hex()}\t0\t10\n')
        self.assertIn('2 records in the container, 1 in the FASTA', SE.compare_docmap(path, tsv)['first_difference'])
        none = self.write(container())
        self.assertEqual(SE.compare_docmap(none, tsv), {'present': False, 'records': 0, 'expected_records': 1, 'equal': False, 'first_difference': 'no DOCMAP section, the FASTA has records'})
        with open(tsv, 'w') as fh:
            fh.write('')
        self.assertTrue(SE.compare_docmap(none, tsv)['equal'])

    def test_faults_are_format_errors(self):
        for name, data in (('magic', container(bad_magic=True)), ('size', container(wrong_size=True)), ('short', b'\x89SESA\r\n\x1a' + b'\x00' * 10)):
            with self.subTest(name=name):
                with self.assertRaises(SE.FormatError):
                    SE.section_hashes(self.write(data))
        bad = bytearray(container(docmap=[('a', 0)]))
        # the DOCMAP entry says 5 records of a table that holds 1
        entry = 128 + 64 * 1
        struct.pack_into('<q', bad, entry + 24, 5)
        with self.assertRaises(SE.FormatError):
            SE.decode_docmap(self.write(bytes(bad)))

    def test_the_command_line(self):
        path = self.write(container(minor=1, docmap=[('a', 0)]))
        run = lambda *a: subprocess.run([sys.executable, '-I', os.path.join(HERE, 's2_sections.py'), *a], capture_output=True, text=True)  # noqa: E731
        p = run('hash', path)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIn('14 DOCMAP', p.stdout)
        self.assertIn('minor=1', p.stdout)
        self.assertEqual(json.loads(run('header', path).stdout)['minor'], 1)
        self.assertEqual(json.loads(run('docmap', path).stdout)['records'], 1)
        self.assertEqual(json.loads(run('docmap', self.write(container())).stdout)['records'], 0)
        self.assertEqual(run('hash', self.write(container(bad_magic=True))).returncode, 3)
        self.assertEqual(run().returncode, 2)
        rows = run('tsv', path, 'dna', '10', 'full').stdout.splitlines()
        self.assertEqual(rows[0].split('\t')[:5], ['dna', '10', 'full', 'section:TEXT', hashlib.sha256(b'T' * 5).hexdigest()])
        self.assertEqual(run('tsv', path).returncode, 2)

    def test_the_compare_command(self):
        path = self.write(container(minor=1, docmap=[('a', 0), ('bb', 4)]))
        tsv = os.path.join(os.path.dirname(path), 'r.tsv')
        run = lambda *a: subprocess.run([sys.executable, '-I', os.path.join(HERE, 's2_sections.py'), *a], capture_output=True, text=True)  # noqa: E731
        with open(tsv, 'w') as fh:
            fh.write(f'0\t{"a".encode().hex()}\t0\t4\n1\t{"bb".encode().hex()}\t4\t6\n')
        p = run('compare-docmap', path, tsv)
        self.assertEqual((p.returncode, json.loads(p.stdout)['equal']), (0, True))
        with open(tsv, 'w') as fh:
            fh.write(f'0\t{"a".encode().hex()}\t0\t5\n')
        p = run('compare-docmap', path, tsv)
        self.assertEqual((p.returncode, json.loads(p.stdout)['equal']), (3, False))
        self.assertEqual(run('compare-docmap', path).returncode, 2)

    def test_a_header_that_cannot_be_read_and_a_section_that_runs_past_the_end(self):
        bad = bytearray(container())
        struct.pack_into('<q', bad, 40, 256)          # the table offset is not 128
        with self.assertRaises(SE.FormatError) as e:
            SE.section_hashes(self.write(bytes(bad)))
        self.assertIn('unreadable header', str(e.exception))
        long_section = bytearray(container())
        struct.pack_into('<q', long_section, 128 + 16, 10_000_000)       # the first section is far longer than the file
        with self.assertRaises(SE.FormatError) as e:
            SE.section_hashes(self.write(bytes(long_section)))
        self.assertIn('short read', str(e.exception))

    def test_name_offsets_that_do_not_ascend_are_refused(self):
        data = bytearray(container(docmap=[('a', 0), ('bb', 4)]))
        # the DOCMAP payload starts at 8192 + 4096 (the TEXT section is first): START[2], NAME[3]; make NAME[1] smaller than NAME[0]
        header = struct.unpack_from('<iiqq', data, 128 + 64)
        off = header[2]
        struct.pack_into('<I', data, off + 4 * 2 + 4, 0xFFFFFFF0)
        with self.assertRaises(SE.FormatError) as e:
            SE.decode_docmap(self.write(bytes(data)))
        self.assertIn('not ascending', str(e.exception))

    def test_a_crc_binary_that_disagrees_is_reported_and_exit_code_3(self):
        path = self.write(container())
        fake = os.path.join(os.path.dirname(path), 'crc')
        with open(fake, 'w') as fh:
            fh.write('#!/bin/sh\necho 0000beef\n')
        os.chmod(fake, 0o755)
        p = subprocess.run([sys.executable, '-I', os.path.join(HERE, 's2_sections.py'), 'hash', path, '--crc-c', fake], capture_output=True, text=True)
        self.assertEqual(p.returncode, 3)
        self.assertIn('crc MISMATCH 0000beef != 00000000', p.stdout)


if __name__ == '__main__':
    unittest.main(verbosity=1)
