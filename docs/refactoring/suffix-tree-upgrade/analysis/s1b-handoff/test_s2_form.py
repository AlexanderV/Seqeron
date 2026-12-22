#!/usr/bin/env python3
"""Tests of the S2 part of the form builder s1b_form.py and of the S2 table writer s1b_refs.py (work package S2.16). A data directory is made of the files that the steps of s2.sh leave (the rows of the programs, the sampler
summaries, the sections, the plan), the form is built from it with --stage s2, and what the checker will read is looked at: the sections and their SHA-256, the Structure level with its scratch and where it lived, the engine step by
operation, the FASTA record table and its twin, the libsais comparison, the disk plan against the sampled peaks. The S2 table must be deterministic, hold verified runs only, and be the same for a second set of runs (tag b).
usage: python3 -I test_s2_form.py"""
import json
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.join(HERE, 's1b_form.py')
REFS = os.path.join(HERE, 's1b_refs.py')
N = 1_000_000
SECTIONS = ['1 TEXT 4096 250064 ' + '01' * 32, '2 ALPHABET 254208 8 ' + '02' * 32, '13 COUNTS 254272 32 ' + '03' * 32, '3 SA 258048 4000004 ' + '04' * 32, '6 CHILD 4258816 4000004 ' + '05' * 32,
            '12 PSI 8258816 4000004 ' + '06' * 32, '11 BUILD_INFO 12258816 195 ' + '07' * 32, '4 LCP 12263424 1000001 ' + '08' * 32]
HEADER_LINE = 'header n=1000000 nodecount=1622961 lrsdepth=18 lrsrank=216576 sigma=4 width=4 minor=0 textsha=' + '0a' * 32


def put(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        fh.write(text)


def sampler(rss=150.0, total=2_000_000_000, scratch=1_200_000_000, source='proc'):
    return json.dumps({'source': source, 'samples': 10, 'rssanon_peak_mb': rss, 'total_peak_bytes': total, 'scratch_peak_bytes': scratch, 'free_min_bytes': 5, 'free_start_bytes': 9, 'wall_s': 12.0})


def make_run(data, label='dna-n1000000', tag='', psi=True, kind='dna', n=N, structure_rc=0, verify_rc=0, sections_rc=0, queries_rc=0, engine_rc=0, libsais=False, fasta=False, plan=True, in_work=True, sections=None):
    r = os.path.join(data, 'runs', label)
    put(os.path.join(r, 'run.json'), json.dumps({'kind': kind, 'n': n, 'threads': 4, 'psi': psi, 'resume': False, 'fsync': True, 'tag': tag}))
    put(os.path.join(r, 'run.s2.json'), json.dumps({'stage': 's2', 'profile': 'full' if psi else 'core', 'reader': 'yes', 'walk': 'auto', 'traverse64': 'yes', 'input_kind': 'fasta' if fasta else 'text',
                                                    'fasta': {'name': 'g.fa', 'bytes': 1_016_751, 'record_table': True} if fasta else None}))
    put(os.path.join(r, 'input.sums'), f'n={n}\nsha256={"ab" * 32}\ngenerator=test\n')
    put(os.path.join(r, 'container.sha256'), f'{"cd" * 32}  13267521\n')
    put(os.path.join(r, 'build.1.out'), 'R\tsesa\ttotal_s\t0.5\ts\t\nR\tsesa\tfile_size\t13267521\tbytes\tPSI True, LCP U8\nR\tsesa\trssanon_peak_mb\t35.0\tMB\tverdict Within\nR\tsesa\tscratch_peak\t12000000\tbytes\t\n')
    put(os.path.join(r, 'build.1.rc'), '0\n')
    put(os.path.join(r, 'build.1.sampler.json'), sampler(rss=21.0, total=26_000_000))
    put(os.path.join(r, 'verify.out'), '\n'.join(f'R\tE8\tx\tverify_{c}\tpass\t\t' for c in ['files', 'meta', 'text', 'input', 'sa_permutation', 'sa_order', 'lcp_values', 'lcp_width', 'stats', 'child', 'sha256']) + '\nR\tE8\tx\tverify_all\tpass\t\t\nR\tE8\tx\tverify_wall_s\t0.2\ts\t\n')
    put(os.path.join(r, 'verify.rc'), f'{verify_rc}\n')
    put(os.path.join(r, 'sections.tsv'), '\n'.join(sections or SECTIONS) + '\n' + HEADER_LINE + '\n')
    put(os.path.join(r, 'sections.rc'), f'{sections_rc}\n')
    put(os.path.join(r, 'sections_level.out'), 'R\thandoff\topen_result\tok\t\tx\n')
    put(os.path.join(r, 'sections_level.rc'), '0\n')
    scratch_note = f'x 2 scans of the suffix array; scratch in /data/work/{label}/structure.tmp.d' if in_work else 'x 2 scans of the suffix array; scratch in /tmp'
    put(os.path.join(r, 'structure.out'), f'R\thandoff\topen_result\tok\t\tx\nR\thandoff\topen_seconds\t0.3\ts\tx\nR\thandoff\topen_rssanon_peak_mb\t23.0\tMB\tx\nR\thandoff\topen_structure_s\t0.29\ts\tx bitmap 125008 bytes, buffers 5 bytes\nR\thandoff\topen_structure_scratch_peak_bytes\t11990160\tbytes\t{scratch_note}\n')
    put(os.path.join(r, 'structure.rc'), f'{structure_rc}\n')
    put(os.path.join(r, 'structure.sampler.json'), sampler(rss=23.5, total=14_000_000))
    put(os.path.join(r, 'queries.out'), 'R\thandoff\tq_result\tPASS\t\tx\nR\thandoff\tq_total\t1500\t\tx\nR\thandoff\tq_sa_mismatches\t0\t\tx\nR\thandoff\tq_engine_status\tskipped\t\tx\nR\thandoff\tq_engine_mismatches\t0\t\tx\n'
                                       'R\thandoff\tq_oracle_present_without_hit\t0\t\tx\nR\thandoff\tq_oracle_hits_total\t933\t\tx\nR\thandoff\tq_set_sha256\t' + 'ee' * 32 + '\t\tx\n')
    put(os.path.join(r, 'queries.rc'), f'{queries_rc}\n')
    ops = ['open', 'count', 'walk']
    rows = ['R\tengine\te_status\tok\t\tx', 'R\tengine\te_result\tPASS\t\tx', 'R\tengine\te_total\t1500\tqueries\tx', 'R\tengine\te_set_sha256\t' + 'ee' * 32 + '\t\tx', 'R\tengine\te_oracle_hits_total\t933\toccurrences\tx',
            'R\tengine\te_checks_total\t3000\tchecks\tx', 'R\tengine\te_mismatches_total\t0\tmismatches\tx', 'R\tengine\te_container\tn 1000000, POS_WIDTH 4, format minor 0, header node count 1622961, LRS depth 18 at rank 216576\t\tx',
            'R\tengine\te_traverse_status\tok\t\tx', 'R\tengine\te_traverse_nodes\t1622961\tnodes\tx', 'R\tengine\te_traverse_leaves\t1000001\tnodes\tx', 'R\tengine\te_traverse_depth\t18\tsymbols\tx',
            'R\tengine\te_traverse64_status\tok\t\tx', 'R\tengine\te_traverse64_nodes\t1622961\tnodes\tx', 'R\tengine\te_traverse64_leaves\t1000001\tnodes\tx', 'R\tengine\te_traverse64_depth\t18\tsymbols\tx',
            'R\tengine\te_traverse64_edge_sum\t23456789\tsymbols\tx', 'R\tengine\te_traverse64_s\t0.5\ts\tx',
            'R\tengine\te_walk_mode\tfull\t\tx', 'R\tengine\te_walk_nodes\t1622961\tnodes\tx', 'R\tengine\te_walk_leaves\t1000001\tnodes\tx', 'R\tengine\te_walk_depth\t18\tsymbols\tx', 'R\tengine\te_walk_edge_sum\t23456789\tsymbols\tx', 'R\tengine\te_walk_s\t0.25\ts\tx',
            'R\tengine\te_lrs_length\t18\tsymbols\tx', 'R\tengine\te_lrs_header_depth\t18\tsymbols\tx', 'R\tengine\te_seconds\t0.7\ts\tx', 'R\tengine\te_rssanon_peak_mb\t33.5\tMB\tx', 'R\tengine\te_support_SuffixLink\tDegraded\t\tx',
            'R\tengine\te_mismatch\tcount: query 3\t\tx']
    for op in ops:
        rows += [f'R\tengine\te_op_{op}_checks\t100\tchecks\tx', f'R\tengine\te_op_{op}_mismatches\t0\tmismatches\tx']
    put(os.path.join(r, 'engine.out'), '\n'.join(rows) + '\n')
    put(os.path.join(r, 'engine.rc'), f'{engine_rc}\n')
    put(os.path.join(r, 'engine.sampler.json'), sampler(rss=420.0, total=14_100_000))
    if plan:
        put(os.path.join(r, 'plan.tsv'), f'plan_n\t{n}\nplan_profile\t{"full" if psi else "core"}\nplan_peak_bytes\t2026775000\nplan_text_bytes\t{n}\nplan_container_bytes\t13250000\nplan_build_scratch_bytes\t12000000\nplan_structure_scratch_bytes\t12000000\n')
    if libsais:
        put(os.path.join(r, 'libsais.out'), f'G2.4 sa_entries {n} differing 0 first_difference_index -1 container 0 libsais 0\nG2.4 container_sa_sha256 {"11" * 32}\nG2.4 libsais_sa_sha256   {"11" * 32}\nG2.4 sa_hashes_equal 1\n'
                                            f'G2.5 lcp_entries {n} differing 0 first_difference_index -1 container 0 libsais 0 max_lcp 18\nG2.5 container_lcp_sha256 {"22" * 32}\nG2.5 libsais_lcp_sha256   {"22" * 32}\nG2.5 lcp_hashes_equal 1\nRESULT NO DIFFERENCE\n')
        put(os.path.join(r, 'libsais.rc'), '0\n')
    if fasta:
        put(os.path.join(r, 'docmap.json'), json.dumps({'present': True, 'records': 3, 'expected_records': 3, 'equal': True, 'first_difference': None}))
        put(os.path.join(r, 'twin.sha256'), f'{"ef" * 32}  13267000\n')
        put(os.path.join(r, 'twin.sections.tsv'), '\n'.join(SECTIONS[:3]) + '\n' + HEADER_LINE + '\n')
    return r


def make_env(data):
    put(os.path.join(data, 'env', 'env.tsv'), 'arch\tx86_64\nplan_n\t1000000\nplan_profile\tfull\nplan_peak_bytes\t2026775000\ncores\t4\n')
    put(os.path.join(data, 'env', 'handoff.out'), 'R\thandoff\tenv_process_arch\tX64\t\tx\n')


def build_form(data, stage='s2'):
    out = os.path.join(data, 'form.json')
    p = subprocess.run([sys.executable, '-I', FORM, data, '--stage', stage, '--commit', 'abc'], capture_output=True, text=True)
    assert p.returncode == 0, p.stdout + p.stderr
    with open(out) as fh:
        return json.load(fh)


class FormTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.data = self._tmp.name
        make_env(self.data)

    def tearDown(self):
        self._tmp.cleanup()

    def run_of(self, label='dna-n1000000'):
        return build_form(self.data)['runs'][label]

    def test_the_s2_form_has_its_own_name_and_version_and_the_s1_form_keeps_its_own(self):
        make_run(self.data)
        f = build_form(self.data)
        self.assertEqual((f['form'], f['form_version']), ('s2-handoff', 2))
        self.assertIn('perf_cell', f)
        self.assertEqual(f['environment']['plan']['peak_bytes'], 2026775000)
        self.assertEqual(f['environment']['plan']['profile'], 'full')
        g = build_form(self.data, 's1b')
        self.assertEqual((g['form'], g['form_version']), ('s1b-handoff', 1))
        self.assertNotIn('sections', g['runs']['dna-n1000000'])
        self.assertNotIn('perf_cell', g)

    def test_the_attempts_carry_what_the_resume_reported_and_none_where_a_row_was_not_printed(self):
        # S2.17: a build killed before it printed its rows has no state_found / skipped (None, not an empty string: the checker tells "did not report" from "kept nothing"); a resumed attempt that reports them has them as written
        make_run(self.data)
        r = os.path.join(self.data, 'runs', 'dna-n1000000')
        put(os.path.join(r, 'build.1.out'), '')
        put(os.path.join(r, 'build.1.rc'), '137\n')
        put(os.path.join(r, 'build.2.out'), 'R\tresume\ttotal_s\t0.5\ts\t\nR\tresume\tfile_size\t13267521\tbytes\tLCP U8\nR\tresume\tskipped\tpacked,sa\tstages\tx\nR\tresume\tstate_found\tyes\tbool\tx no reason\n')
        put(os.path.join(r, 'build.2.rc'), '0\n')
        put(os.path.join(r, 'build.2.sampler.json'), sampler(rss=21.0, total=26_000_000))
        attempts = self.run_of()['build']['attempts']
        self.assertEqual(len(attempts), 2)
        self.assertEqual((attempts[0]['skipped'], attempts[0]['state_found']), (None, None))
        self.assertEqual((attempts[1]['skipped'], attempts[1]['state_found']), ('packed,sa', 'yes'))
        put(os.path.join(r, 'build.2.out'), 'R\tresume\ttotal_s\t0.5\ts\t\nR\tresume\tskipped\t\tstages\tx\nR\tresume\tstate_found\tno\tbool\tx no state file\n')
        attempts = self.run_of()['build']['attempts']
        self.assertEqual((attempts[1]['skipped'], attempts[1]['state_found']), ('', 'no'), 'a build that kept nothing prints an empty list: it did report')

    def test_a_stage_that_is_not_known_is_refused(self):
        make_run(self.data)
        p = subprocess.run([sys.executable, '-I', FORM, self.data, '--stage', 's3'], capture_output=True, text=True)
        self.assertEqual(p.returncode, 2)

    def test_the_sections_are_read_with_their_hashes_and_the_header_facts(self):
        make_run(self.data)
        s = self.run_of()['sections']
        self.assertEqual(s['status'], 'pass')
        self.assertEqual([i['name'] for i in s['items']], ['TEXT', 'ALPHABET', 'COUNTS', 'SA', 'CHILD', 'PSI', 'BUILD_INFO', 'LCP'])
        self.assertEqual(s['items'][3], {'kind': 3, 'name': 'SA', 'offset': 258048, 'length': 4000004, 'sha256': '04' * 32, 'crc': ''})
        self.assertEqual((s['minor'], s['pos_width'], s['sigma'], s['node_count'], s['lrs_depth']), (0, 4, 4, 1622961, 18))

    def test_a_failed_sections_step_or_level_is_a_fail_status(self):
        make_run(self.data, sections_rc=3)
        self.assertEqual(self.run_of()['sections']['status'], 'fail')

    def test_a_run_without_sections_says_not_run(self):
        r = make_run(self.data)
        os.unlink(os.path.join(r, 'sections.tsv'))
        self.assertEqual(self.run_of()['sections'], {'status': 'not_run'})

    def test_the_structure_level_carries_its_scratch_and_where_it_lived(self):
        make_run(self.data)
        st = self.run_of()['structure']
        self.assertEqual(st['status'], 'pass')
        self.assertEqual(st['scratch_peak_bytes'], 11990160)
        self.assertIs(st['scratch_in_work'], True)
        self.assertEqual(st['bitmap_bytes'], 125008)
        self.assertEqual(st['independent']['rssanon_peak_mb'], 23.5)
        self.assertEqual(st['exit_code'], 0)

    def test_a_scratch_outside_the_work_directory_is_told(self):
        make_run(self.data, in_work=False)
        self.assertIs(self.run_of()['structure']['scratch_in_work'], False)

    def test_the_engine_step_is_read_by_operation(self):
        make_run(self.data)
        e = self.run_of()['engine']
        self.assertEqual((e['status'], e['result'], e['exit_code'], e['total'], e['mismatches_total']), ('ok', 'PASS', 0, 1500, 0))
        self.assertEqual(sorted(e['ops']), ['count', 'open', 'walk'])
        self.assertEqual(e['ops']['walk'], {'checks': 100, 'mismatches': 0})
        self.assertEqual(e['header_node_count'], 1622961)
        self.assertEqual(e['traverse'], {'status': 'ok', 'nodes': 1622961, 'leaves': 1000001, 'depth': 18})
        self.assertEqual((e['walk']['mode'], e['walk']['nodes'], e['walk']['leaves']), ('full', 1622961, 1000001))
        # S2.18: the 64-bit traversal of the whole tree and the sum of the edges of the walk are read as the checker needs them
        self.assertEqual({k: e['traverse64'][k] for k in ('status', 'nodes', 'leaves', 'depth', 'edge_sum', 'seconds')}, {'status': 'ok', 'nodes': 1622961, 'leaves': 1000001, 'depth': 18, 'edge_sum': 23456789, 'seconds': 0.5})
        self.assertEqual(e['walk']['edge_sum'], 23456789)
        self.assertEqual(e['lrs'], {'length': '18', 'header_depth': 18})
        self.assertEqual(e['set_sha256'], 'ee' * 32)
        self.assertEqual(e['support'], {'SuffixLink': 'Degraded'})
        self.assertEqual(e['independent']['rssanon_peak_mb'], 420.0)
        self.assertEqual(e['own_rssanon_peak_mb'], 33.5)
        self.assertEqual(e['first_mismatch'], 'x')

    def test_the_64_bit_traversal_that_the_run_switched_off_or_that_was_refused_is_told_with_its_note(self):
        r = make_run(self.data)
        rows = open(os.path.join(r, 'engine.out')).read().splitlines()
        rows = [x for x in rows if '\te_traverse64_' not in x] + ['R\tengine\te_traverse64_status\tskipped\t\t--traverse64 no', 'R\tengine\te_traverse64_s\t0.0\ts\tx']
        put(os.path.join(r, 'engine.out'), '\n'.join(rows) + '\n')
        put(os.path.join(r, 'run.s2.json'), json.dumps({'stage': 's2', 'profile': 'full', 'reader': 'yes', 'walk': 'auto', 'traverse64': 'no', 'input_kind': 'text', 'fasta': None}))
        run = self.run_of()
        self.assertEqual(run['traverse64_requested'], 'no')
        self.assertEqual((run['engine']['traverse64']['status'], run['engine']['traverse64']['nodes'], run['engine']['traverse64']['note']), ('skipped', None, '--traverse64 no'))
        rows = [x for x in rows if '\te_traverse64_' not in x] + ['R\tengine\te_traverse64_status\trefused\t\tthe traversal of this tree needs more than 16777216 open levels']
        put(os.path.join(r, 'engine.out'), '\n'.join(rows) + '\n')
        self.assertIn('16777216 open levels', self.run_of()['engine']['traverse64']['note'])

    def test_a_run_that_does_not_say_whether_it_asked_for_the_64_bit_traversal_asked_for_it(self):
        r = make_run(self.data)
        put(os.path.join(r, 'run.s2.json'), json.dumps({'stage': 's2', 'profile': 'full', 'reader': 'yes', 'walk': 'auto', 'input_kind': 'text', 'fasta': None}))
        self.assertEqual(self.run_of()['traverse64_requested'], 'yes')

    def test_an_engine_step_that_was_not_run(self):
        r = make_run(self.data)
        os.unlink(os.path.join(r, 'engine.out'))
        self.assertEqual(self.run_of()['engine'], {'status': 'not_run'})

    def test_the_libsais_comparison_is_read_when_it_ran(self):
        make_run(self.data, libsais=True)
        ls = self.run_of()['libsais']
        self.assertEqual((ls['sa_entries'], ls['sa_differing'], ls['lcp_entries'], ls['lcp_differing']), (N, 0, N, 0))
        self.assertIs(ls['sa_hashes_equal'], True)
        self.assertIs(ls['lcp_hashes_equal'], True)
        self.assertEqual((ls['libsais_sa_sha256'], ls['result'], ls['exit_code']), ('11' * 32, 'NO DIFFERENCE', 0))
        make_run(self.data, label='dna-n1000000-b', tag='b')
        self.assertIsNone(self.run_of('dna-n1000000-b')['libsais'])

    def test_the_fasta_record_table_and_the_twin_are_read(self):
        make_run(self.data, fasta=True)
        fa = self.run_of()['fasta']
        self.assertEqual((fa['name'], fa['bytes'], fa['record_table_requested']), ('g.fa', 1_016_751, True))
        self.assertEqual(fa['docmap'], {'present': True, 'records': 3, 'expected_records': 3, 'equal': True, 'first_difference': None})
        self.assertEqual(fa['twin']['container_sha256'], 'ef' * 32)
        self.assertEqual(sorted(fa['twin']['sections']), ['ALPHABET', 'COUNTS', 'TEXT'])
        self.assertEqual(self.run_of()['input_kind'], 'fasta')

    def test_the_switches_of_the_run_are_in_the_form(self):
        r = make_run(self.data)
        self.assertIs(self.run_of()['queries_requested'], True)
        put(os.path.join(r, 'run.s2.json'), json.dumps({'stage': 's2', 'profile': 'full', 'reader': 'no', 'queries': 'no', 'input_kind': 'text', 'fasta': None}))
        run = self.run_of()
        self.assertIs(run['queries_requested'], False)
        self.assertEqual(run['reader'], 'no')

    def test_a_text_run_has_no_fasta_section(self):
        make_run(self.data)
        r = self.run_of()
        self.assertIsNone(r['fasta'])
        self.assertEqual(r['input_kind'], 'text')

    def test_the_disk_plan_and_the_measured_peak(self):
        make_run(self.data)
        w = self.run_of()['work']
        self.assertEqual(w['plan']['peak_bytes'], 2026775000)
        self.assertEqual(w['plan']['profile'], 'full')
        self.assertEqual(w['plan']['structure_scratch_bytes'], 12_000_000)
        # the largest sampled total over the steps (build 26 MB, structure 14 MB, engine 14.1 MB) plus the text
        self.assertEqual(w['step_peaks_bytes'], {'build': 26_000_000, 'structure': 14_000_000, 'engine': 14_100_000})
        self.assertEqual(w['measured_peak_bytes'], 26_000_000 + N)

    def test_the_fasta_file_counts_in_the_measured_peak(self):
        make_run(self.data, fasta=True)
        w = self.run_of()['work']
        self.assertEqual(w['fasta_bytes'], 1_016_751)
        self.assertEqual(w['measured_peak_bytes'], 26_000_000 + N + 1_016_751)

    def test_without_a_plan_the_plan_is_empty_and_without_samples_there_is_no_peak(self):
        r = make_run(self.data, plan=False)
        for name in os.listdir(r):
            if name.endswith('.sampler.json'):
                os.unlink(os.path.join(r, name))
        w = self.run_of()['work']
        self.assertEqual(w['plan'], {})
        self.assertIsNone(w['measured_peak_bytes'])

    def test_the_profile_of_a_core_run_and_the_perf_cell_file(self):
        make_run(self.data, label='dna-n1000000-core', tag='core', psi=False)
        self.assertEqual(self.run_of('dna-n1000000-core')['profile'], 'core')
        put(os.path.join(self.data, 'perf_cell.json'), json.dumps({'cell': 'prot_1m:mem:4', 'ab': {'median': 1.0}}))
        self.assertEqual(build_form(self.data)['perf_cell']['cell'], 'prot_1m:mem:4')

    def test_the_markdown_form_is_written_for_an_s2_run(self):
        make_run(self.data)
        build_form(self.data)
        with open(os.path.join(self.data, 'form.md')) as fh:
            self.assertIn('dna-n1000000', fh.read())


def refs(data, *extra):
    table = os.path.join(data, 't.tsv')
    p = subprocess.run([sys.executable, '-I', REFS, data, '--stage', 's2', '--table', table, '--source', 'test source', *extra], capture_output=True, text=True)
    text = ''
    if os.path.exists(table):
        with open(table) as fh:
            text = fh.read()
    return p.returncode, p.stdout, text


class RefsTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.data = self._tmp.name

    def tearDown(self):
        self._tmp.cleanup()

    def test_a_verified_run_gives_container_input_sections_in_table_order(self):
        make_run(self.data)
        code, out, text = refs(self.data)
        self.assertEqual(code, 0, out)
        rows = [line.split('\t') for line in text.splitlines() if not line.startswith('#')]
        self.assertEqual(rows[0], ['kind', 'n', 'profile', 'item', 'sha256', 'bytes', 'note'])
        self.assertEqual([r[3] for r in rows[1:]], ['container', 'input'] + ['section:' + x for x in ('TEXT', 'ALPHABET', 'COUNTS', 'SA', 'CHILD', 'PSI', 'BUILD_INFO', 'LCP')])
        self.assertEqual(rows[1][:6], ['dna', str(N), 'full', 'container', 'cd' * 32, '13267521'])
        self.assertEqual(rows[2][4], 'ab' * 32)
        self.assertEqual(rows[6][3:6], ['section:SA', '04' * 32, '4000004'])
        self.assertIn('# source: test source', text)

    def test_only_verified_runs_are_written(self):
        make_run(self.data, label='dna-n1000000', verify_rc=0)
        for label, kw in (('v', dict(verify_rc=1)), ('s', dict(sections_rc=3)), ('t', dict(structure_rc=3)), ('q', dict(queries_rc=3)), ('e', dict(engine_rc=3))):
            make_run(self.data, label=label, kind='rep', **kw)
        r = make_run(self.data, label='nosections', kind='prot')
        os.unlink(os.path.join(r, 'sections.rc'))
        code, out, text = refs(self.data)
        self.assertIn('1 verified run', out)
        self.assertIn('dna\t', text)
        for kind in ('rep', 'prot'):
            self.assertNotIn(kind + '\t', text)

    def test_an_optional_step_that_did_not_run_does_not_block_the_run(self):
        r = make_run(self.data)
        for name in ('structure.rc', 'queries.rc', 'engine.rc'):
            os.unlink(os.path.join(r, name))
        code, out, text = refs(self.data)
        self.assertEqual(code, 0, out)
        self.assertIn('container', text)

    def test_the_libsais_row_is_written_for_an_equal_comparison_only(self):
        make_run(self.data, libsais=True)
        code, out, text = refs(self.data)
        self.assertIn(f'dna\t{N}\tfull\tsa_libsais\t{"11" * 32}\t{N * 4}\t', text)
        r = os.path.join(self.data, 'runs', 'dna-n1000000')
        with open(os.path.join(r, 'libsais.out'), 'a') as fh:
            fh.write('')
        with open(os.path.join(r, 'libsais.out')) as fh:
            body = fh.read().replace('sa_hashes_equal 1', 'sa_hashes_equal 0')
        with open(os.path.join(r, 'libsais.out'), 'w') as fh:
            fh.write(body)
        code, out, text = refs(self.data, '--fresh', 'true')
        self.assertNotIn('sa_libsais', text)

    def test_the_core_profile_comes_from_the_tag_or_from_psi(self):
        make_run(self.data, label='dna-n1000000-core', tag='core', psi=False)
        make_run(self.data, label='rep-n1000000', kind='rep', tag='', psi=False)
        code, out, text = refs(self.data)
        self.assertIn(f'dna\t{N}\tcore\tcontainer', text)
        self.assertIn(f'rep\t{N}\tcore\tcontainer', text)

    def test_a_second_independent_set_with_tag_b_writes_the_same_file_byte_for_byte(self):
        make_run(self.data, label='dna-n1000000', tag='')
        make_run(self.data, label='dna-n1000000-b', tag='b')
        make_run(self.data, label='dna-n1000000-core', tag='core', psi=False)
        make_run(self.data, label='dna-n1000000-core-b', tag='core-b', psi=False)
        code, out, first = refs(self.data)
        self.assertEqual(code, 0, out)
        self.assertEqual(first.count('\tcontainer\t'), 2)
        code, out, second = refs(self.data, '--tag-filter', 'b')
        self.assertEqual(code, 0, out)
        self.assertEqual(first, second)

    def test_the_default_is_a_merge_and_fresh_replaces_the_file(self):
        make_run(self.data, label='dna-n1000000')
        refs(self.data)
        table = os.path.join(self.data, 't.tsv')
        with open(table, 'a') as fh:
            fh.write('prot\t5\tfull\tcontainer\t' + '9' * 64 + '\t1\t\n')
        code, out, merged = refs(self.data)
        self.assertIn('prot\t5\tfull', merged)
        code, out, fresh = refs(self.data, '--fresh', 'true')
        self.assertNotIn('prot\t5', fresh)
        self.assertIn('dna\t', fresh)

    def test_a_directory_without_a_readable_run_json_is_skipped(self):
        make_run(self.data, label='dna-n1000000')
        os.makedirs(os.path.join(self.data, 'runs', 'empty'))
        put(os.path.join(self.data, 'runs', 'broken', 'run.json'), '{not json')
        code, out, text = refs(self.data)
        self.assertIn('1 verified run', out)

    def test_no_run_is_a_failure_exit_code(self):
        code, out, text = refs(self.data)
        self.assertEqual(code, 1)

    def test_rows_are_sorted_by_kind_and_size_not_by_the_order_of_the_runs(self):
        make_run(self.data, label='prot-n1000000', kind='prot', n=1_000_000)
        make_run(self.data, label='dna-n10000000', kind='dna', n=10_000_000)
        make_run(self.data, label='dna-n1000000', kind='dna', n=1_000_000)
        code, out, text = refs(self.data)
        keys = [tuple(line.split('\t')[:3]) for line in text.splitlines() if '\tcontainer\t' in line]
        self.assertEqual(keys, [('dna', '1000000', 'full'), ('dna', '10000000', 'full'), ('prot', '1000000', 'full')])


if __name__ == '__main__':
    unittest.main(verbosity=1)
