#!/usr/bin/env python3
"""Tests of the S2 stage of the pre-flight (work package S2.16): the arithmetic of s2lib.sh (the scratch of the Structure level, 12 bytes a symbol and 14 above 2^32 - 4, the bitmap n / 8, the need at the peak of a run) and the three refusals
with the numbers in the message: too little disk, too little memory, n above the limit of the 4-byte container; the S1 stage is unchanged. The pre-flight runs as a program on a scratch data directory (--quick --no-form: the write test of the
volume is skipped), the memory of the machine is faked with a /proc tree the way the S1 self-test does it, the free disk with S1B_FREE_OVERRIDE.
usage: python3 -I test_s2_preflight.py"""
import os
import subprocess
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
PRE = os.path.join(HERE, 'preflight.sh')


def bash_value(expr):
    p = subprocess.run(['bash', '-c', f'. "{HERE}/s1blib.sh"; . "{HERE}/s2lib.sh"; {expr}'], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    return p.stdout.strip()


def preflight(*args, env=None, proc=None):
    with tempfile.TemporaryDirectory() as d:
        e = dict(os.environ, S1B_DATA=d, S1B_BENCH='/nonexistent/SuffixTree.Esa.Bench.dll')
        e.pop('S1B_FREE_OVERRIDE', None)
        if proc:
            e['E8_PROC'] = proc
        e.update(env or {})
        p = subprocess.run(['bash', PRE, '--quick', '--no-form', *args], capture_output=True, text=True, env=e)
        return p.returncode, p.stdout


def refusals(out):
    return [x.strip() for x in out.splitlines() if x.strip().startswith('[REFUSE]')]


class Arithmetic(unittest.TestCase):
    def test_the_scratch_of_the_structure_level_is_12_bytes_a_symbol_and_14_above_2_to_the_32_minus_4(self):
        self.assertEqual(bash_value('s2_struct_scratch 3000000000'), '36000000000')
        self.assertEqual(bash_value('s2_struct_scratch 4294967292'), str(12 * 4294967292))
        self.assertEqual(bash_value('s2_struct_scratch 4294967293'), str(14 * 4294967293))

    def test_the_bitmap_is_n_plus_one_bits(self):
        self.assertEqual(bash_value('s2_bitmap 3000000000'), '375000000')
        self.assertEqual(bash_value('s2_bitmap 7'), '1')

    def test_the_reported_memory_model_of_the_structure_level(self):
        self.assertEqual(bash_value('s2_struct_rss_model 3000000000'), '1375000000')

    def test_the_container_per_symbol_of_the_two_profiles(self):
        self.assertEqual(bash_value('s2_container_bpc dna full'), '13.25')
        self.assertEqual(bash_value('s2_container_bpc dna core'), '9.25')
        self.assertEqual(bash_value('s2_container_bpc genome core'), '9.50')

    def test_the_need_at_the_peak_of_a_run_at_5e8_and_3e9(self):
        # (n x (1 + container) + the larger scratch) x 1.02 + 2 GB; the larger scratch is 12 n (the build's and the Structure level's are equal below 2^32 - 4)
        self.assertEqual(bash_value('s2_need_bytes 500000000 dna full'), str(round((500_000_000 * 14.25 + 6e9) * 1.02 + 2e9)))
        self.assertEqual(bash_value('s2_need_bytes 3000000000 genome full'), str(round((3_000_000_000 * 14.5 + 36e9) * 1.02 + 2e9)))
        self.assertEqual(bash_value('s2_need_bytes 3000000000 genome core'), str(round((3_000_000_000 * 10.5 + 36e9) * 1.02 + 2e9)))
        self.assertEqual(bash_value('s2_need_bytes 1000000000 dna full 1016000000'), str(round((1e9 * 14.25 + 12e9 + 1016000000) * 1.02 + 2e9)))

    def test_the_label_of_a_run(self):
        self.assertEqual(bash_value('s2_label dna 500000000 full ""'), 'dna-n500000000')
        self.assertEqual(bash_value('s2_label dna 500000000 core b'), 'dna-n500000000-core-b')

    def test_the_width_of_the_container_the_builder_writes(self):
        self.assertEqual(bash_value('s2_width_for 3000000000'), '4')
        self.assertEqual(bash_value('s2_width_for 4294967292'), '4')
        self.assertEqual(bash_value('s2_width_for 4294967293'), 'none')


class Refusals(unittest.TestCase):
    def test_too_little_disk_is_refused_with_the_need_and_its_parts(self):
        code, out = preflight('--stage', 's2', '--n', '3g', '--kind', 'genome', env={'S1B_FREE_OVERRIDE': '1000000000'})
        self.assertEqual(code, 3, out)
        line = [r for r in refusals(out) if 'needs about' in r]
        self.assertTrue(line, out)
        for text in ('83.1 GB', '1.0 GB are free', 'text 3.0 GB', 'container 40.5 GB', 'scratch of the build 36.0 GB', 'Structure level in --work 36.0 GB'):
            self.assertIn(text, line[0])
        self.assertIn('RESULT: REFUSED', out)

    def test_the_disk_table_names_the_scratch_in_work_for_every_size(self):
        code, out = preflight('--stage', 's2', '--n', '3g', env={'S1B_FREE_OVERRIDE': '1000000000'})
        self.assertIn('Structure scratch in --work 36.0 GB', out)
        self.assertIn('Structure scratch in --work 6.0 GB', out)

    def test_a_disk_that_fits_is_not_refused(self):
        code, out = preflight('--stage', 's2', '--n', '3g', env={'S1B_FREE_OVERRIDE': '200000000000'})
        self.assertFalse([r for r in refusals(out) if 'needs about' in r], out)
        self.assertIn('the run at n = 3000000000 fits with room', out)

    def test_a_fasta_input_is_counted(self):
        # 83.1 GB without a FASTA file, 86.3 GB with one of 3.1 GB: 85 GB free fits the first and not the second
        code, out = preflight('--stage', 's2', '--n', '3g', '--kind', 'genome', env={'S1B_FREE_OVERRIDE': '85000000000'})
        self.assertFalse([r for r in refusals(out) if 'needs about' in r], out)
        code, out = preflight('--stage', 's2', '--n', '3g', '--kind', 'genome', '--fasta-bytes', '3100000000', env={'S1B_FREE_OVERRIDE': '85000000000'})
        line = [r for r in refusals(out) if 'needs about' in r]
        self.assertTrue(line, out)
        self.assertIn('86.3 GB', line[0])

    def test_too_little_memory_is_refused_with_the_bitmap_and_the_expected_peak(self):
        with tempfile.TemporaryDirectory() as fake:
            for f in ('cpuinfo', 'mounts'):
                src = f'/proc/{f}'
                if os.path.exists(src):
                    with open(src) as fh, open(os.path.join(fake, f), 'w') as out:
                        out.write(fh.read())
            with open(os.path.join(fake, 'meminfo'), 'w') as fh:
                fh.write('MemTotal:        1572864 kB\nMemFree:          900000 kB\nSwapTotal:             0 kB\n')
            code, out = preflight('--stage', 's2', '--n', '3g', env={'S1B_FREE_OVERRIDE': '200000000000'}, proc=fake)
            self.assertEqual(code, 3, out)
            line = [r for r in refusals(out) if 'Structure level needs' in r]
            self.assertTrue(line, out)
            for text in ('1.6 GB of memory', '1.4 GB', 'bitmap 375 MB', 'n = 3000000000'):
                self.assertIn(text, line[0])
            code, out = preflight('--stage', 's2', '--n', '1m', env={'S1B_FREE_OVERRIDE': '200000000000'}, proc=fake)
            self.assertFalse([r for r in refusals(out) if 'Structure level needs' in r], out)
            code, out = preflight('--stage', 's2', '--n', '3g', '--reader', 'no', env={'S1B_FREE_OVERRIDE': '200000000000'}, proc=fake)
            self.assertFalse([r for r in refusals(out) if 'Structure level needs' in r], out)

    def test_n_above_the_four_byte_container_is_refused_with_the_limit(self):
        code, out = preflight('--stage', 's2', '--n', '4294967293', env={'S1B_FREE_OVERRIDE': '900000000000'})
        self.assertEqual(code, 3, out)
        line = [r for r in refusals(out) if 'is above' in r]
        self.assertTrue(line, out)
        for text in ('n = 4294967293', '4294967292', '2^32 - 4', 'IndexLimits.MaxContainer4', 'owner decision O2'):
            self.assertIn(text, line[0])

    def test_n_at_the_limit_and_the_run_of_3e9_are_inside(self):
        for n in ('4294967292', '3g'):
            code, out = preflight('--stage', 's2', '--n', n, env={'S1B_FREE_OVERRIDE': '900000000000'})
            self.assertFalse([r for r in refusals(out) if 'is above' in r], out)
            self.assertIn('is inside the width-4 container (4294967292) and the Structure level (68719476736)', out)

    def test_the_limits_are_quoted(self):
        code, out = preflight('--stage', 's2', '--n', '3g', env={'S1B_FREE_OVERRIDE': '900000000000'})
        for text in ('4294967292 symbols (2^32 - 4)', '68719476736 (2^36)', '2147483590', 'OpenIndex', '268435456 symbols (2^28)'):
            self.assertIn(text, out)
        self.assertIn('above the 32-bit surface (2147483590)', out)
        code, out = preflight('--stage', 's2', '--n', '1g', env={'S1B_FREE_OVERRIDE': '900000000000'})
        self.assertIn('inside the 32-bit surface', out)

    def test_a_stage_or_profile_that_does_not_exist_is_a_usage_error(self):
        self.assertEqual(preflight('--stage', 's3')[0], 2)
        self.assertEqual(preflight('--stage', 's2', '--profile', 'x')[0], 2)

    def test_the_s1_stage_is_unchanged(self):
        code, out = preflight('--n', '1m', env={'S1B_FREE_OVERRIDE': '900000000000'})
        self.assertTrue(out.startswith('S1B pre-flight'))
        self.assertNotIn('Limits of the code of S2', out)
        self.assertIn('the Structure level of the reader needs about', out)
        code, out = preflight('--stage', 's2', '--n', '1m', env={'S1B_FREE_OVERRIDE': '900000000000'})
        self.assertTrue(out.startswith('S2 pre-flight'))
        self.assertIn('the Structure level (stage S2) holds a bitmap', out)


if __name__ == '__main__':
    unittest.main(verbosity=1)
