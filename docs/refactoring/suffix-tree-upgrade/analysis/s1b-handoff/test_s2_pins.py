#!/usr/bin/env python3
"""Tests of s2_pins.py (work package S2.16): the pins are made from the committed result files of the S2.15 gate (a scratch copy of their format here), and the table that the package's scripts wrote is compared with them: equal,
differing (named, with both values, exit code 1), not measured (not a fault unless --require). The committed pins file is read and has what the brief names: the container of dna 10^8 Full `d6717e64...` and of dna 5x10^8 Full `ab8da4b1...`.
usage: python3 -I test_s2_pins.py"""
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
PINS = os.path.join(HERE, 's2_pins.py')


def write(path, text):
    with open(path, 'w') as fh:
        fh.write(text)


def bench_dir(d):
    write(os.path.join(d, 'results_s215_g0_pins.txt'),
          'G0.1 head 9f404305\ndna_100m\tfull\t1325019393\t' + 'a1' * 32 + '\t1325019393\t' + 'a1' * 32 + '\tMET\t152\n'
          'sections of the Full container of dna_100m:\n1 TEXT 4096 25000064 ' + 'b1' * 32 + '\n3 SA 25006080 400000004 ' + 'b2' * 32 + '\nheader n=100000000 nodecount=1 lrsdepth=26 lrsrank=2 sigma=4 textsha=' + 'c' * 32 + '\n'
          'dna_100m\tcore\t925016321\t' + 'a2' * 32 + '\t-\t-\treported\t154\nsections of the Core container of dna_100m:\n1 TEXT 4096 25000064 ' + 'b1' * 32 + '\n')
    write(os.path.join(d, 'results_s215_g2_sections.txt'), '1 TEXT 4096 125000064 ' + 'd1' * 32 + ' crc ok\n3 SA 125005824 2000000004 ' + 'd2' * 32 + ' crc ok\nheader n=500000000 nodecount=8 lrsdepth=28 lrsrank=2 sigma=4 textsha=' + 'e' * 32 + '\n')
    write(os.path.join(d, 'results_s215_g2_sections_core.txt'), '1 TEXT 4096 125000064 ' + 'd1' * 32 + ' crc ok\n3 SA 125005824 2000000004 ' + 'd2' * 32 + ' crc ok\n')
    write(os.path.join(d, 'results_s215_g2_chain.txt'), '06:18:37 text bytes 500000000 sha256 ' + 'f1' * 32 + '\n06:23:05 G2.3 container sha256 ' + 'f2' * 32 + ' length 6625019137 (reference x length 6625019137): MET\n'
          '06:35:02 core build rc=0: path=facade total_s=95.4 file_size=4625016065 scratch_peak=6000000000\n')


def run(*args):
    return subprocess.run([sys.executable, '-I', PINS, *args], capture_output=True, text=True)


class Pins(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.d = self._tmp.name
        bench_dir(self.d)
        p = run('make', self.d)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.pins = os.path.join(self.d, 'pins.tsv')
        write(self.pins, p.stdout)

    def tearDown(self):
        self._tmp.cleanup()

    def table(self, rows):
        path = os.path.join(self.d, 'table.tsv')
        write(path, '# t\nkind\tn\tprofile\titem\tsha256\tbytes\tnote\n' + ''.join('\t'.join(r) + '\t\n' for r in rows))
        return path

    def test_the_pins_hold_what_the_result_files_hold(self):
        rows = [line.split('\t') for line in open(self.pins).read().splitlines()[1:]]
        keys = {(r[1], r[2], r[3]): (r[4], r[5]) for r in rows}
        self.assertEqual(keys[('100000000', 'full', 'container')], ('a1' * 32, '1325019393'))
        self.assertEqual(keys[('100000000', 'core', 'container')], ('a2' * 32, '925016321'))
        self.assertEqual(keys[('100000000', 'full', 'section:SA')], ('b2' * 32, '400000004'))
        self.assertEqual(keys[('500000000', 'full', 'container')], ('f2' * 32, '6625019137'))
        self.assertEqual(keys[('500000000', 'full', 'input')], ('f1' * 32, '500000000'))
        self.assertEqual(keys[('500000000', 'core', 'section:SA')], ('d2' * 32, '2000000004'))
        self.assertEqual(keys[('500000000', 'core', 'container_bytes')], ('-', '4625016065'))

    def test_a_table_equal_to_the_pins_passes(self):
        rows = [r.split('\t')[:6] for r in open(self.pins).read().splitlines()[1:] if '\tcontainer_bytes\t' not in r]
        rows.append(['dna', '500000000', 'core', 'container', '0' * 64, '4625016065'])
        p = run('check', self.table(rows), '--pins', self.pins, '--require')
        self.assertEqual(p.returncode, 0, p.stdout)
        self.assertIn('0 differ, 0 not measured', p.stdout)

    def test_a_hash_that_differs_is_named_with_both_values(self):
        rows = [r.split('\t')[:6] for r in open(self.pins).read().splitlines()[1:] if '\tcontainer_bytes\t' not in r]
        rows[0][4] = '9' * 64
        p = run('check', self.table(rows), '--pins', self.pins)
        self.assertEqual(p.returncode, 1, p.stdout)
        self.assertIn('DIFFERS dna 100000000 full container', p.stdout)
        self.assertIn('9999999999999999', p.stdout)
        self.assertIn('a1a1a1a1a1a1a1a1', p.stdout)

    def test_a_length_that_differs_is_a_difference_too(self):
        rows = [r.split('\t')[:6] for r in open(self.pins).read().splitlines()[1:] if '\tcontainer_bytes\t' not in r]
        rows[0][5] = '1325019394'
        self.assertEqual(run('check', self.table(rows), '--pins', self.pins).returncode, 1)

    def test_the_size_of_the_core_container_is_compared(self):
        rows = [r.split('\t')[:6] for r in open(self.pins).read().splitlines()[1:] if '\tcontainer_bytes\t' not in r]
        rows.append(['dna', '500000000', 'core', 'container', '0' * 64, '4625016066'])
        p = run('check', self.table(rows), '--pins', self.pins)
        self.assertEqual(p.returncode, 1)
        self.assertIn('container bytes', p.stdout)

    def test_a_pin_that_the_table_does_not_measure_is_not_a_fault_unless_required(self):
        p = run('check', self.table([['dna', '100000000', 'full', 'container', 'a1' * 32, '1325019393']]), '--pins', self.pins)
        self.assertEqual(p.returncode, 0, p.stdout)
        self.assertIn('not measured', p.stdout)
        self.assertEqual(run('check', self.table([['dna', '100000000', 'full', 'container', 'a1' * 32, '1325019393']]), '--pins', self.pins, '--require').returncode, 1)

    def test_usage(self):
        self.assertEqual(run().returncode, 2)
        self.assertEqual(run('check').returncode, 2)

    def test_the_committed_pins_name_the_two_hashes_of_the_brief(self):
        text = open(os.path.join(HERE, 'reference_pins_s215.tsv')).read()
        self.assertIn('dna\t100000000\tfull\tcontainer\td6717e642c1b1a1e51118b1d3c91154f0f1a61fcac89eb150b728c52b719b916\t1325019393', text)
        self.assertIn('dna\t500000000\tfull\tcontainer\tab8da4b17cbf71226784d6214cd1707a03073fdbc33531c4f33e5c8358c6cfed\t6625019137', text)
        self.assertIn('dna\t500000000\tcore\tsection:SA\t63a3fa7f2ecf16aaf78dd841e07a86ab2f4db294333c3855156e06e2a5012973\t2000000004', text)


if __name__ == '__main__':
    unittest.main(verbosity=1)
