#!/usr/bin/env python3
"""Tests of the summary of the step perf-cell, s2_perfcell.py (work package S2.16): the per-process figures are read out of the probe's lines, the figure of the cell is the median over the processes with q25 - q75, min - max and n, the null
beside it, the host line is made of what lscpu says (and of `unknown` where it says nothing), and a probe file without a figure is a failure of the step, not a figure of 0.
usage: python3 -I test_s2_perfcell.py"""
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('s2_perfcell', os.path.join(HERE, 's2_perfcell.py'))
PC = importlib.util.module_from_spec(spec)
spec.loader.exec_module(PC)


def probe_file(path, ratios, op='locate'):
    with open(path, 'w') as fh:
        for i, r in enumerate(ratios, 1):
            fh.write(f'# proc {i}\nSIZEOF SaView A 24 B 24  CompactLcp(ref type) -  ChildTable A 8 B 8\nEXACT bytes per {op} call on the calling thread: A 51.07  B 51.07   (patterns 1000)\n')
            fh.write(f'PROBE {op} threads 4 A: calls/s 1000000  bytes/call 51.07  gen0/s 2.50  gen1 per pass 0\nPROBE {op} threads 4 B: calls/s 1010000  bytes/call 51.07  gen0/s 2.50  gen1 per pass 0\n')
            fh.write(f'PROBE {op} threads 4 B/A median-of-paired {r:.4f}  p25 0.99 p75 1.01  n 9\n')


class Figures(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.d = self._tmp.name

    def tearDown(self):
        self._tmp.cleanup()

    def path(self, name):
        return os.path.join(self.d, name)

    def test_the_figures_are_the_b_over_a_lines_of_the_locate_probe_in_order(self):
        probe_file(self.path('ab'), [1.01, 0.99, 1.0])
        self.assertEqual(PC.figures(self.path('ab')), [1.01, 0.99, 1.0])

    def test_lines_of_another_operation_or_of_the_blocks_are_not_figures(self):
        probe_file(self.path('ab'), [1.2], op='count_present')
        with open(self.path('ab'), 'a') as fh:
            fh.write('PROBE locate threads 4 A: calls/s 1  bytes/call 1  gen0/s 1  gen1 per pass 0\nPROBE locate threads 4 B/A median-of-paired nonsense\n')
        self.assertEqual(PC.figures(self.path('ab')), [])

    def test_the_description_is_the_median_the_quartiles_and_the_range(self):
        d = PC.describe([1.0, 0.9, 1.1, 1.05, 0.95])
        self.assertEqual(d, {'median': 1.0, 'q25': 0.95, 'q75': 1.05, 'min': 0.9, 'max': 1.1, 'n': 5})
        self.assertEqual(PC.describe([1.0, 1.1])['median'], 1.05)
        self.assertEqual(PC.describe([0.97])['n'], 1)
        self.assertIsNone(PC.describe([]))

    def test_quantile_never_runs_off_the_list(self):
        self.assertEqual(PC.quantile([1, 2, 3], 0.99), 3)
        self.assertEqual(PC.quantile([1, 2, 3], 0.0), 1)

    def test_the_summary_holds_the_cell_the_heads_the_two_figures_and_the_host(self):
        probe_file(self.path('ab'), [1.01, 0.99, 1.0])
        probe_file(self.path('null'), [1.0, 1.0, 1.01])
        s = PC.summarize(self.path('ab'), self.path('null'), 'abc12345', '56456a72', 3, {'cpu_name': 'x'})
        self.assertEqual((s['cell'], s['operation'], s['head'], s['s1_head'], s['procs_requested']), ('prot_1m:mem:4', 'locate', 'abc12345', '56456a72', 3))
        self.assertEqual((s['ab']['median'], s['ab']['n'], s['null']['median'], s['null']['n']), (1.0, 3, 1.0, 3))
        self.assertEqual(s['host'], {'cpu_name': 'x'})

    def test_a_missing_null_is_none(self):
        probe_file(self.path('ab'), [1.0])
        open(self.path('null'), 'w').close()
        self.assertIsNone(PC.summarize(self.path('ab'), self.path('null'), 'h', 's', 1, {})['null'])

    def test_the_host_line_is_read_from_lscpu_and_dotnet(self):
        from unittest import mock

        def fake(cmd, **kw):
            if cmd[0] == 'lscpu':
                return subprocess.CompletedProcess(cmd, 0, 'Architecture:  aarch64\nModel name:    Apple M\nModel:         5\nStepping:      r1p1\nL3 cache:      16 MiB\nCPU(s):        8\n', '')
            if cmd[0] == 'uname':
                return subprocess.CompletedProcess(cmd, 0, '6.1.0\n', '')
            return subprocess.CompletedProcess(cmd, 0, 'Microsoft.AspNetCore.App 10.0.1 [x]\nMicrosoft.NETCore.App 10.0.3 [/usr/share/dotnet]\n', '')
        with mock.patch.object(PC.subprocess, 'run', fake):
            h = PC.host()
        self.assertEqual(h, {'cpu_name': 'Apple M', 'cpu_model': '5', 'stepping': 'r1p1', 'l3': '16 MiB', 'cores': '8', 'kernel': '6.1.0', 'runtime': '10.0.3', 'arch': 'aarch64'})

    def test_a_machine_without_lscpu_or_dotnet_gives_unknown(self):
        from unittest import mock

        def fake(cmd, **kw):
            raise OSError('not found')
        with mock.patch.object(PC.subprocess, 'run', fake):
            h = PC.host()
        self.assertEqual({v for k, v in h.items()}, {'unknown'})

    def test_the_host_has_every_key_even_without_lscpu(self):
        h = PC.host()
        for key in ('cpu_name', 'cpu_model', 'stepping', 'l3', 'cores', 'kernel', 'runtime', 'arch'):
            self.assertIn(key, h)
            self.assertTrue(h[key])


class CommandLine(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.d = self._tmp.name

    def tearDown(self):
        self._tmp.cleanup()

    def run_cli(self, *args):
        return subprocess.run([sys.executable, '-I', os.path.join(HERE, 's2_perfcell.py'), *args], capture_output=True, text=True)

    def test_summarize_writes_the_json_and_prints_one_line(self):
        ab, nu, out, host = (os.path.join(self.d, x) for x in ('ab', 'nu', 'out.json', 'host.json'))
        probe_file(ab, [1.02, 1.0, 0.98])
        probe_file(nu, [1.0, 1.0, 1.0])
        with open(host, 'w') as fh:
            json.dump({'cpu_name': 'CPU X', 'cpu_model': '9', 'stepping': '3', 'l3': '32 MiB'}, fh)
        p = self.run_cli('summarize', '--ab', ab, '--null', nu, '--head', 'h1', '--s1-head', '56456a72', '--out', out, '--procs', '3', '--host-json', host)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIn('B / A against the S1 head: 1.0', p.stdout)
        self.assertIn('over 3 process(es)', p.stdout)
        self.assertIn('host CPU X model 9 stepping 3 L3 32 MiB', p.stdout)
        with open(out) as fh:
            doc = json.load(fh)
        self.assertEqual(doc['ab']['n'], 3)
        self.assertEqual(doc['host']['cpu_name'], 'CPU X')

    def test_a_probe_file_without_a_figure_is_a_failure(self):
        ab, nu, out = (os.path.join(self.d, x) for x in ('ab', 'nu', 'out.json'))
        open(ab, 'w').close()
        probe_file(nu, [1.0])
        p = self.run_cli('summarize', '--ab', ab, '--null', nu, '--head', 'h', '--s1-head', 's', '--out', out)
        self.assertEqual(p.returncode, 1)
        self.assertIn('no figure', p.stdout)

    def test_usage_errors_and_the_host_command(self):
        self.assertEqual(self.run_cli().returncode, 2)
        self.assertEqual(self.run_cli('summarize', '--ab', 'x').returncode, 2)
        p = self.run_cli('host')
        self.assertEqual(p.returncode, 0)
        self.assertIn('cpu_name', json.loads(p.stdout))


if __name__ == '__main__':
    unittest.main(verbosity=1)
