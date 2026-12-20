#!/usr/bin/env python3
"""Tests of the S2 branches of the result checker s1b_check.py (work package S2.16): a clean form of stage s2 passes, and each fault that the run on the reader's machine could show, or that a doctored form would hide, makes the gate
that owns it print FAIL: the sections (C1), the Structure level with its scratch (S2), the S1 oracle's queries (Q1), the production engine's queries (E1), the libsais comparison (L1), the FASTA step (F1), the disk plan (W1), the S2 reference
hashes (I3, I4). What is REPORTED and must never turn a PASS into a FAIL is tested the same way: the RssAnon of the Structure level (R3), of the engine (E2), the plan above the measurement (W2), the figure of perf-cell (PC1).
The S1 form and its 35 tests (test_s1b_check.py) are not touched. Every test runs the checker as a program on a form file, as the owner's machine does.
usage: python3 -I test_s2_check.py"""
import copy
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
CHECK = os.path.join(HERE, 's1b_check.py')

CHECKS = ['files', 'meta', 'text', 'input', 'sa_permutation', 'sa_order', 'lcp_values', 'lcp_width', 'stats', 'child', 'sha256']
SECTIONS = [('TEXT', 25_000_064), ('ALPHABET', 8), ('COUNTS', 32), ('SA', 400_000_004), ('CHILD', 400_000_004), ('PSI', 400_000_004), ('BUILD_INFO', 197), ('LCP', 100_000_001)]
N = 100_000_000
OPS = {op: {'checks': 100, 'mismatches': 0} for op in ('open', 'oracle', 'count', 'exists', 'locate', 'paging', 'enumerate', 'int32', 'lrs', 'descent', 'parent_child', 'suffix_link', 'suffixat', 'lcpat', 'rankof', 'lcp', 'lca', 'traverse', 'traverse64', 'walk')}
CONT_SHA = 'a' * 64
INPUT_SHA = 'b' * 64


def sections(profile='full', minor=0, width=4):
    items = [{'kind': i, 'name': name, 'offset': 4096 * (i + 1), 'length': length, 'sha256': f'{i:064x}', 'crc': ''} for i, (name, length) in enumerate(SECTIONS) if not (name == 'PSI' and profile == 'core')]
    return {'status': 'pass', 'exit_code': 0, 'level_exit_code': 0, 'level_result': 'ok', 'items': items, 'minor': minor, 'pos_width': width, 'sigma': 4, 'node_count': 162_145_805, 'lrs_depth': 26}


def engine(n=N, **kw):
    e = {'status': 'ok', 'result': 'PASS', 'exit_code': 0, 'total': 1500, 'set_sha256': 'c' * 64, 'oracle_hits_total': 933, 'checks_total': 1_000_000, 'mismatches_total': 0, 'ops': copy.deepcopy(OPS),
         'support': {'Count': 'Native'}, 'header_node_count': 162_145_805,
         'traverse': {'status': 'ok', 'nodes': 162_145_805, 'leaves': n + 1, 'depth': 26} if n + 1 <= 2_147_483_647 else {'status': 'refused', 'nodes': None, 'leaves': None, 'depth': None},
         'traverse64': {'status': 'ok', 'nodes': 162_145_805, 'leaves': n + 1, 'depth': 26, 'edge_sum': 7_777_777_777, 'seconds': 50.0, 'note': ''},
         'walk': {'mode': 'full', 'nodes': 162_145_805, 'leaves': n + 1, 'depth': 26, 'edge_sum': 7_777_777_777, 'seconds': 100.0}, 'lrs': {'length': '26', 'header_depth': 26}, 'seconds': 200.0, 'own_rssanon_peak_mb': 150.0,
         'independent': {'rssanon_peak_mb': 150.0}, 'first_mismatch': None}
    e.update(kw)
    return e


def run_entry(n=N, kind='dna', profile='full', reader='yes'):
    return {
        'kind': kind, 'n': n, 'threads': 4, 'psi': profile == 'full', 'resume': False, 'fsync': True, 'stage': 's2', 'profile': profile, 'reader': reader, 'input_kind': 'text', 'traverse64_requested': 'yes',
        'input': {'sha256': INPUT_SHA, 'generator': 's1b_gen', 'bytes': n},
        'build': {'exit_code': 0, 'attempts': [{'exit_code': 0, 'total_s': 17.0, 'wall_s': 17.1, 'skipped': '', 'rssanon_in_process_mb': 152.0, 'rssanon_external_mb': 153.0, 'samples': 170}],
                  'phases_s': {'scan': 1.0, 'pack': 2.0, 'ph1': 3.0, 'ph23': 9.0, 'ph45': 12.0, 'bwt': 1.5, 'psi': 1.0, 'crc': 0.3, 'seal': 0.1}, 'total_s_sum': 17.0, 'wall_s_sum': 17.1,
                  'container_bytes': 1_325_019_393, 'scratch_peak_bytes': 1_200_000_000, 'arena_peak_bytes': 160_000_000},
        'rss': {'gate_mb': 320, 'in_process_peak_mb': 152.0, 'external_peak_mb': 153.0, 'external_source': 'proc', 'verdict': 'Within'},
        'disk': {'scratch_peak_bytes_sampled': 1_190_000_000, 'total_peak_bytes_sampled': 2_700_000_000, 'free_min_bytes': 5_000_000_000},
        'container': {'bytes': 1_325_019_393, 'sha256': CONT_SHA, 'reference_key': f'{kind}:{n}:psi', 'reference_sha256': None},
        'verify': {'status': 'pass', 'exit_code': 0, 'seconds': 6.2, 'all': 'pass', 'checks': {c: 'pass' for c in CHECKS}},
        'sections': sections(profile),
        'structure': {'status': 'pass', 'seconds': 27.0, 'rssanon_peak_mb': 80.0, 'message': '', 'scratch_peak_bytes': 1_199_000_000, 'scratch_in_work': True, 'bitmap_bytes': 12_500_008,
                      'independent': {'rssanon_peak_mb': 80.0}, 'exit_code': 0},
        'queries': {'status': 'pass', 'total': 1500, 'sa_mismatches': 0, 'engine_status': 'skipped', 'engine_mismatches': 0, 'set_sha256': 'c' * 64, 'oracle_present_without_hit': 0, 'oracle_hits_total': 933},
        'engine': engine(n), 'libsais': None, 'fasta': None,
        'work': {'plan': {'n': n, 'profile': profile, 'peak_bytes': 3_000_000_000}, 'step_peaks_bytes': {'build': 2_600_000_000}, 'text_bytes': n, 'fasta_bytes': 0, 'measured_peak_bytes': 2_700_000_000},
    }


def form(**kw):
    return {
        'form': 's2-handoff', 'form_version': 2, 'generated_utc': '2026-12-15T00:00:00Z', 'package_commit': 'deadbeef',
        'environment': {'arch': 'aarch64', 'image_arch': 'arm64', 'process_arch': 'Arm64', 'os_arch': 'Arm64', 'emulation': 'no', 'cores': 18, 'mem_total_bytes': 8_317_202_432,
                        'cgroup_version': '2', 'fs_type': 'ext4', 'dotnet': '10.0.15', 'crc32c_hardware': True, 'crc32c_instruction': 'Crc32.Arm64.ComputeCrc32C',
                        'crc32c_check_value': 'ok', 'crc32c_table_equals_hardware': True, 'preflight_result': 'OK', 'rssanon_source': 'proc'},
        'runs': {'dna-n100000000': run_entry(**kw)}, 'tests': {}, 'notes': [], 'perf_cell': None,
    }


REF1 = 'kind\tn\tpsi\tcontainer_sha256\tcontainer_bytes\tinput_sha256\tsource\n'
HEAD2 = '# reference_hashes_s2.tsv\n# source: test\nkind\tn\tprofile\titem\tsha256\tbytes\tnote\n'


def ref2_text(container=CONT_SHA, nbytes='1325019393', inp=INPUT_SHA, sections_=None, libsais=None, profile='full'):
    rows = [f'dna\t{N}\t{profile}\tcontainer\t{container}\t{nbytes}\t', f'dna\t{N}\t{profile}\tinput\t{inp}\t{N}\t']
    for i, (name, length) in enumerate(SECTIONS):
        if name == 'PSI' and profile == 'core':
            continue
        sha = (sections_ or {}).get(name, f'{i:064x}')
        rows.append(f'dna\t{N}\t{profile}\tsection:{name}\t{sha}\t{length}\t')
    if libsais:
        rows.append(f'dna\t{N}\t{profile}\tsa_libsais\t{libsais}\t{N * 4}\t')
    return HEAD2 + '\n'.join(rows) + '\n'


def check(f, *extra, raw=None, ref1=None, ref2=None):
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'form.json')
        with open(path, 'w') as fh:
            fh.write(raw if raw is not None else json.dumps(f))
        r1, r2 = os.path.join(d, 'ref1.tsv'), os.path.join(d, 'ref2.tsv')
        with open(r1, 'w') as fh:
            fh.write(ref1 if ref1 is not None else REF1)
        with open(r2, 'w') as fh:
            fh.write(ref2 if ref2 is not None else HEAD2)
        p = subprocess.run([sys.executable, '-I', CHECK, path, '--reference', r1, '--reference-s2', r2, *extra], capture_output=True, text=True)
        return p.returncode, p.stdout


def lines(out, tag):
    return [x for x in out.splitlines() if x.lstrip().startswith(tag)]


def doctored(mutate, **kw):
    f = form(**kw)
    mutate(f['runs'][next(iter(f['runs']))])
    return f


class Base(unittest.TestCase):
    def failing(self, f, gate, text=None, **kw):
        code, out = check(f, **kw)
        self.assertEqual(code, 1, out)
        hit = [x for x in lines(out, 'FAIL') if f' {gate} ' in x]
        self.assertTrue(hit, f'no FAIL line for {gate}:\n{out}')
        if text:
            self.assertTrue(any(text in x for x in hit), f'{text!r} not in {hit}')
        return out

    def passing(self, f, gate=None, tag='PASS', **kw):
        code, out = check(f, **kw)
        self.assertEqual(code, 0, out)
        if gate:
            self.assertTrue([x for x in lines(out, tag) if f' {gate} ' in x], f'no {tag} line for {gate}:\n{out}')
        return out

    def incomplete(self, f, gate):
        code, out = check(f)
        self.assertEqual(code, 3, out)
        self.assertTrue([x for x in lines(out, 'NOT RUN') if f' {gate} ' in x], out)


class FormTests(Base):
    def test_a_clean_s2_form_passes_and_says_s2(self):
        out = self.passing(form())
        self.assertIn('S2 result check', out)
        self.assertIn('RESULT: PASS', out)
        for gate in ('B1', 'R1', 'R2', 'V1', 'C1', 'S2', 'R3', 'Q1', 'E1', 'E2', 'W1'):
            self.assertTrue([x for x in lines(out, 'PASS') if f' {gate} ' in x], gate + '\n' + out)

    def test_the_forms_and_their_versions_are_told_apart(self):
        f = form()
        f['form_version'] = 1
        code, out = check(f)
        self.assertEqual(code, 2)
        self.assertIn('version 2', out)
        g = form()
        g['form'] = 's1b-handoff'
        code, out = check(g)
        self.assertEqual(code, 2, 'an S1 form that carries version 2 is not readable')
        h = form()
        h['form'] = 'other'
        self.assertEqual(check(h)[0], 2)

    def test_a_missing_sections_section_is_a_fail_and_a_missing_engine_too(self):
        out = self.failing(doctored(lambda r: r.pop('sections')), 'S', "missing section 'sections'")
        self.assertIn('sections', out)
        self.failing(doctored(lambda r: r.pop('engine')), 'E', "missing section 'engine'")

    def test_a_missing_queries_section_is_a_fail_and_no_crash(self):
        self.failing(doctored(lambda r: r.pop('queries')), 'Q', "missing section 'queries'")

    def test_without_the_reader_the_engine_is_not_required_and_the_structure_level_is_not_applicable(self):
        def off(r):
            r.pop('engine')
            r['structure'] = {'status': 'not_run'}
        out = self.passing(doctored(off, reader='no'), 'S2', tag='N/A')
        self.assertIn('--reader no', out)
        self.assertFalse([x for x in lines(out, 'NOT RUN')])

    def test_the_builder_has_no_writer_above_the_four_byte_container(self):
        f = form(n=4_294_967_293)
        self.failing(f, 'B1', 'above the 4-byte container')


class SectionTests(Base):
    def test_sections_not_hashed_is_incomplete(self):
        self.incomplete(doctored(lambda r: r.__setitem__('sections', {'status': 'not_run'})), 'C1')

    def test_the_sections_level_that_fails_is_a_fail(self):
        def bad(r):
            r['sections']['status'] = 'fail'
            r['sections']['level_result'] = 'corrupt'
            r['sections']['level_exit_code'] = 3
        self.failing(doctored(bad), 'C1', 'corrupt')

    def test_a_missing_section_is_a_fail_for_every_required_name(self):
        for name in ('TEXT', 'ALPHABET', 'COUNTS', 'SA', 'CHILD', 'LCP', 'BUILD_INFO', 'PSI'):
            with self.subTest(name=name):
                self.failing(doctored(lambda r: r['sections'].__setitem__('items', [i for i in r['sections']['items'] if i['name'] != name])), 'C1', name)

    def test_a_core_container_has_no_psi_and_a_full_one_has(self):
        self.passing(form(profile='core'), 'C1')
        self.failing(doctored(lambda r: r['sections'].__setitem__('items', sections('full')['items']), profile='core'), 'C1', 'a Core container has a PSI')

    def test_a_container_of_five_byte_positions_is_not_what_the_builder_writes(self):
        self.failing(doctored(lambda r: r['sections'].__setitem__('pos_width', 5)), 'C1', 'POS_WIDTH 5')


class StructureTests(Base):
    def test_a_structure_level_that_ran_in_a_scratch_outside_the_work_directory_fails(self):
        self.failing(doctored(lambda r: r['structure'].__setitem__('scratch_in_work', False)), 'S2', '--work')

    def test_a_scratch_peak_above_twelve_bytes_a_symbol_fails_and_below_passes(self):
        self.failing(doctored(lambda r: r['structure'].__setitem__('scratch_peak_bytes', 13 * N)), 'S2', 'above')
        self.passing(doctored(lambda r: r['structure'].__setitem__('scratch_peak_bytes', 12 * N + 60_000_000)), 'S2')
        self.failing(doctored(lambda r: r['structure'].__setitem__('scratch_peak_bytes', 12 * N + 70_000_000)), 'S2')

    def test_the_scratch_bound_is_inclusive(self):
        # 12 bytes a symbol and 64 MB of slack: a peak exactly at the bound passes
        self.passing(doctored(lambda r: r['structure'].__setitem__('scratch_peak_bytes', 12 * N + 64_000_000)), 'S2')
        self.failing(doctored(lambda r: r['structure'].__setitem__('scratch_peak_bytes', 12 * N + 64_000_001)), 'S2')

    def test_a_form_that_does_not_say_where_the_scratch_was_fails(self):
        self.failing(doctored(lambda r: r['structure'].pop('scratch_in_work')), 'S2', '--work')
        self.failing(doctored(lambda r: r['structure'].__setitem__('scratch_in_work', None)), 'S2', '--work')
        self.failing(doctored(lambda r: r['structure'].__setitem__('scratch_in_work', 'yes')), 'S2', '--work')

    def test_the_limit_of_the_structure_level_is_inclusive(self):
        code, out = check(form(n=1 << 36))
        self.assertTrue([x for x in lines(out, 'PASS') if ' S2 ' in x], out)
        self.assertFalse([x for x in lines(out, 'N/A') if ' S2 ' in x], out)
        code, out = check(form(n=(1 << 36) + 1))
        self.assertTrue([x for x in lines(out, 'N/A') if ' S2 ' in x], out)

    def test_the_scratch_peak_must_be_there(self):
        self.failing(doctored(lambda r: r['structure'].pop('scratch_peak_bytes')), 'S2', 'scratch_peak_bytes')

    def test_every_status_that_is_not_a_pass_is_judged(self):
        self.incomplete(doctored(lambda r: r['structure'].__setitem__('status', 'not_run')), 'S2')
        self.failing(doctored(lambda r: r['structure'].update({'status': 'fail', 'message': 'a damaged child table'})), 'S2', 'damaged child table')
        self.failing(doctored(lambda r: r['structure'].update({'status': 'not_applicable', 'message': 'too long'})), 'S2', 'within its limit')
        self.failing(doctored(lambda r: r['structure'].update({'status': 'error', 'message': 'IOException: disk'})), 'S2', 'IOException')
        self.failing(doctored(lambda r: r['structure'].__setitem__('status', 'weird')), 'S2', "unknown status 'weird'")

    def test_above_the_limit_of_the_structure_level_it_is_not_applicable(self):
        code, out = check(form(n=(1 << 36) + 5))
        self.assertTrue([x for x in lines(out, 'N/A') if ' S2 ' in x], out)

    def test_the_memory_of_the_structure_level_is_reported_and_never_a_fail(self):
        # a model of n / 8 + 0.3 n + 100 MB = 142.5 MB at 10^8: 5 GB is far above it
        out = self.passing(doctored(lambda r: r['structure'].__setitem__('independent', {'rssanon_peak_mb': 5000.0})), 'R3', tag='WARN')
        self.assertIn('REPORTED', out)
        out = self.passing(doctored(lambda r: r['structure'].__setitem__('independent', {'rssanon_peak_mb': 142.0})), 'R3')
        self.assertIn('not the gate', out)

    def test_a_memory_exactly_at_the_model_is_no_warning(self):
        # n / 8 + 0.3 n + 100 MB = 142.5 MB at 10^8 symbols
        out = self.passing(doctored(lambda r: r['structure'].__setitem__('independent', {'rssanon_peak_mb': 142.5})), 'R3')
        self.assertEqual([x for x in lines(out, 'WARN') if ' R3 ' in x], [], out)
        out = self.passing(doctored(lambda r: r['structure'].__setitem__('independent', {'rssanon_peak_mb': 142.51})), 'R3', tag='WARN')

    def test_the_own_figure_of_the_structure_level_is_used_when_the_independent_one_is_missing(self):
        self.passing(doctored(lambda r: r['structure'].update({'independent': {}, 'rssanon_peak_mb': 9000.0})), 'R3', tag='WARN')


class QueryTests(Base):
    def test_a_mismatch_of_the_suffix_array_search_fails(self):
        self.failing(doctored(lambda r: r['queries'].__setitem__('sa_mismatches', 2)), 'Q1', 'suffix-array search')

    def test_too_few_queries_fail(self):
        self.failing(doctored(lambda r: r['queries'].__setitem__('total', 499)), 'Q1', 'only 499')
        self.passing(doctored(lambda r: r['queries'].__setitem__('total', 500)), 'Q1')

    def test_a_query_cut_from_the_text_that_the_oracle_does_not_find_fails(self):
        self.failing(doctored(lambda r: r['queries'].__setitem__('oracle_present_without_hit', 1)), 'Q1', 'not found by the oracle')

    def test_the_engine_being_skipped_in_the_s1_step_is_no_warning_in_s2(self):
        out = self.passing(form(), 'Q1')
        self.assertFalse([x for x in lines(out, 'WARN')], out)

    def test_queries_not_run_is_incomplete(self):
        self.incomplete(doctored(lambda r: r['queries'].__setitem__('status', 'not_run')), 'Q1')

    def test_queries_that_were_switched_off_on_purpose_are_not_applicable(self):
        def off(r):
            r['queries'] = {'status': 'not_run'}
            r['queries_requested'] = False
        out = self.passing(doctored(off), 'Q1', tag='N/A')
        self.assertIn('--queries no', out)
        # a run that did not say so, or said yes, and did not run them is still incomplete
        self.incomplete(doctored(lambda r: r.update({'queries': {'status': 'not_run'}, 'queries_requested': True})), 'Q1')


class EngineTests(Base):
    def test_an_engine_that_differs_from_the_oracle_fails(self):
        self.failing(doctored(lambda r: r['engine'].__setitem__('mismatches_total', 3)), 'E1', '3 answers')
        self.failing(doctored(lambda r: r['engine'].update({'status': 'fail', 'result': 'FAIL', 'exit_code': 3, 'first_mismatch': 'count: query 7'})), 'E1', 'count: query 7')
        self.failing(doctored(lambda r: r['engine'].__setitem__('exit_code', 1)), 'E1')

    def test_the_engine_step_not_run_is_incomplete(self):
        self.incomplete(doctored(lambda r: r['engine'].__setitem__('status', 'not_run')), 'E1')

    def test_fewer_than_1500_queries_fail(self):
        self.failing(doctored(lambda r: r['engine'].__setitem__('total', 1499)), 'E1', 'only 1499')

    def test_every_required_operation_must_have_been_checked(self):
        for op in ('count', 'exists', 'locate', 'paging', 'lrs', 'descent', 'suffixat', 'lcpat'):
            with self.subTest(op=op):
                self.failing(doctored(lambda r: r['engine']['ops'].pop(op)), 'E1', f'operation {op} was never checked')
        self.failing(doctored(lambda r: r['engine']['ops']['count'].__setitem__('checks', 0)), 'E1', 'operation count')

    def test_a_mismatch_in_any_operation_is_named(self):
        for op in ('walk', 'traverse', 'lca', 'suffix_link'):
            with self.subTest(op=op):
                self.failing(doctored(lambda r: r['engine']['ops'][op].__setitem__('mismatches', 1)), 'E1', op)

    def test_traverse_is_refused_above_two_to_the_31_and_runs_below(self):
        n = 3_000_000_000
        self.passing(form(n=n), 'E1')
        self.failing(doctored(lambda r: r['engine']['traverse'].__setitem__('status', 'ok'), n=n), 'E1', 'must be refused by name')
        self.failing(doctored(lambda r: r['engine']['traverse'].__setitem__('status', 'refused')), 'E1', 'within the 32-bit surface')
        self.failing(doctored(lambda r: r['engine']['traverse'].__setitem__('status', 'fail')), 'E1', 'within the 32-bit surface')
        out = self.passing(doctored(lambda r: r['engine']['traverse'].__setitem__('status', 'skipped')), 'E1')
        self.assertIn('Traverse skipped', out)

    def test_traverse_is_refused_exactly_when_n_plus_one_does_not_fit_an_int(self):
        # n + 1 = 2^31 - 1 fits: Traverse must run; n + 1 = 2^31 does not: it must be refused
        self.passing(form(n=2_147_483_646), 'E1')
        self.failing(doctored(lambda r: r['engine']['traverse'].update({'status': 'refused'}), n=2_147_483_646), 'E1', 'within the 32-bit surface')
        self.passing(form(n=2_147_483_647), 'E1')
        self.failing(doctored(lambda r: r['engine']['traverse'].update({'status': 'ok'}), n=2_147_483_647), 'E1', 'must be refused by name')

    def test_traverse_statistics_are_compared_with_the_header(self):
        self.failing(doctored(lambda r: r['engine']['traverse'].__setitem__('leaves', N)), 'E1', 'leaves')
        self.failing(doctored(lambda r: r['engine']['traverse'].__setitem__('nodes', 1)), 'E1', 'Traverse saw 1 nodes')

    def test_the_walk_is_compared_with_the_header(self):
        self.failing(doctored(lambda r: r['engine']['walk'].__setitem__('nodes', 5)), 'E1', 'visited 5 nodes')
        self.failing(doctored(lambda r: r['engine']['walk'].__setitem__('leaves', N)), 'E1', 'walk found')
        out = self.passing(doctored(lambda r: r['engine']['walk'].update({'mode': 'sample', 'nodes': 7})), 'E1')
        self.assertIn('sampled subtrees', out)
        out = self.passing(doctored(lambda r: r['engine']['walk'].update({'mode': 'none'})), 'E1')
        self.assertIn('walk switched off', out)
        self.failing(doctored(lambda r: r['engine']['walk'].__setitem__('mode', 'missing')), 'E1', 'walk mode')

    # ---- S2.18: the whole tree in one call at 64 bits (EsaSuffixTree.TraverseLong) ---------------------------------------------------------------------------------------------------------------------------------

    def test_a_clean_form_passes_with_the_64_bit_traversal_and_says_so(self):
        out = self.passing(form(), 'E1')
        self.assertTrue(any('TraverseLong ok' in x and '162,145,805 nodes' in x for x in lines(out, 'PASS')), out)
        out = self.passing(form(n=3_000_000_000), 'E1')   # above 2^31 the 32-bit Traverse is refused and the 64-bit one is what walks the tree
        self.assertTrue(any('TraverseLong ok' in x for x in lines(out, 'PASS')), out)

    def test_a_form_without_the_64_bit_traversal_fails_naming_it(self):
        self.failing(doctored(lambda r: r['engine'].pop('traverse64')), 'E1', 'the 64-bit traversal has status None')
        self.failing(doctored(lambda r: r['engine'].__setitem__('traverse64', {})), 'E1', 'has status None')
        self.failing(doctored(lambda r: r['engine']['traverse64'].__setitem__('status', 'missing')), 'E1', 'status missing')
        self.failing(doctored(lambda r: r['engine']['traverse64'].__setitem__('status', 'fail')), 'E1', 'status fail')
        self.failing(doctored(lambda r: r['engine'].__setitem__('traverse64', 'ok')), 'E1', 'has status None')

    def test_a_64_bit_traversal_that_is_ok_must_have_every_count_in_the_form(self):
        for key in ('nodes', 'leaves', 'depth', 'edge_sum'):
            with self.subTest(key=key):
                self.failing(doctored(lambda r: r['engine']['traverse64'].__setitem__(key, None)), 'E1', f'traverse64.{key}')
                self.failing(doctored(lambda r: r['engine']['traverse64'].pop(key)), 'E1', f'traverse64.{key}')
        self.failing(doctored(lambda r: r['engine']['traverse64'].__setitem__('nodes', '162145805')), 'E1', 'traverse64.nodes')

    def test_the_counts_of_the_64_bit_traversal_are_compared_with_the_header(self):
        self.failing(doctored(lambda r: r['engine']['traverse64'].__setitem__('leaves', N)), 'E1', 'the 64-bit traversal saw 100000000 leaves')
        self.failing(doctored(lambda r: r['engine']['traverse64'].__setitem__('nodes', 1)), 'E1', 'the 64-bit traversal saw 1 nodes')
        self.failing(doctored(lambda r: r['engine']['traverse64'].__setitem__('depth', 25)), 'E1', 'header LRS depth is 26')
        self.failing(doctored(lambda r: r['engine'].__setitem__('header_node_count', None)), 'E1', 'the 64-bit traversal cannot be compared')
        self.failing(doctored(lambda r: r['engine']['lrs'].__setitem__('header_depth', None)), 'E1', 'the depth of the 64-bit traversal cannot be compared')

    def test_the_64_bit_traversal_and_the_32_bit_one_must_agree_where_both_ran(self):
        self.failing(doctored(lambda r: r['engine']['traverse'].__setitem__('depth', 25)), 'E1', 'and the 32-bit one')
        self.failing(doctored(lambda r: r['engine']['traverse64'].__setitem__('depth', 25)), 'E1', 'disagree')
        out = self.passing(doctored(lambda r: r['engine']['traverse'].update({'status': 'skipped', 'nodes': None, 'leaves': None, 'depth': None})), 'E1')
        self.assertIn('TraverseLong ok', out)

    def test_the_64_bit_traversal_and_the_full_walk_must_agree_in_everything_they_count(self):
        for key in ('nodes', 'leaves', 'depth', 'edge_sum'):
            with self.subTest(key=key):
                self.failing(doctored(lambda r: r['engine']['walk'].__setitem__(key, 5)), 'E1')
        self.failing(doctored(lambda r: r['engine']['traverse64'].__setitem__('edge_sum', 7_777_777_778)), 'E1', 'the full walk')
        self.failing(doctored(lambda r: r['engine']['walk'].pop('edge_sum')), 'E1', 'walk.edge_sum')
        self.failing(doctored(lambda r: r['engine']['walk'].__setitem__('edge_sum', None)), 'E1', 'no sum of the edges')
        # where the walk was sampled or switched off there is no walk to compare with: the header still is
        self.passing(doctored(lambda r: r['engine']['walk'].update({'mode': 'sample', 'edge_sum': None})), 'E1')
        self.passing(doctored(lambda r: r['engine']['walk'].update({'mode': 'none', 'edge_sum': None})), 'E1')
        self.failing(doctored(lambda r: (r['engine']['walk'].update({'mode': 'sample'}), r['engine']['traverse64'].__setitem__('nodes', 3))), 'E1', 'the 64-bit traversal saw 3 nodes')

    def test_a_refusal_of_the_64_bit_traversal_is_accepted_only_for_a_tree_deeper_than_its_stack(self):
        limit = (1 << 24) - 1
        refused = lambda depth: (lambda r: (r['engine']['traverse64'].update({'status': 'refused', 'nodes': None, 'leaves': None, 'depth': None, 'edge_sum': None}), r['engine']['lrs'].update({'length': str(depth), 'header_depth': depth})))
        self.failing(doctored(refused(26)), 'E1', 'cannot need more open levels')
        self.failing(doctored(refused(limit - 1)), 'E1', 'cannot need more open levels')
        out = self.passing(doctored(refused(limit)), 'E1')
        self.assertIn('refused by name', out)
        out = self.passing(doctored(refused(limit + 1)), 'E1')
        self.assertIn('refused by name', out)
        r = form()
        eng = r['runs']['dna-n100000000']['engine']
        eng['traverse64'].update({'status': 'refused'})
        eng['lrs'].pop('header_depth')
        self.failing(r, 'E1', 'cannot need more open levels')

    def test_a_skip_of_the_64_bit_traversal_is_accepted_only_when_the_run_asked_for_it(self):
        skipped = lambda r: r['engine']['traverse64'].update({'status': 'skipped', 'nodes': None, 'leaves': None, 'depth': None, 'edge_sum': None})
        self.failing(doctored(skipped), 'E1', 'did not ask for that')
        self.failing(doctored(lambda r: (skipped(r), r.pop('traverse64_requested'))), 'E1', 'did not ask for that')

        def asked(r):
            skipped(r)
            r['traverse64_requested'] = 'no'
        out = self.passing(doctored(asked), 'E1')
        self.assertIn('switched off (--traverse64 no)', out)

    def test_the_64_bit_traversal_is_a_gated_item_not_a_reported_one(self):
        code, out = check(doctored(lambda r: r['engine']['traverse64'].__setitem__('nodes', 1)))
        self.assertEqual(code, 1, out)

    def test_the_longest_repeated_substring_must_have_the_depth_of_the_header(self):
        self.failing(doctored(lambda r: r['engine']['lrs'].__setitem__('length', '25')), 'E1', 'longest repeated substring')
        self.failing(doctored(lambda r: r['engine']['lrs'].__setitem__('length', 'refused')), 'E1')
        def deep(depth):   # a header depth at or above the longest string: the LRS is refused by name; the 64-bit traversal, the 32-bit one and the walk count the same depth, so that only the rule of the refusal can fail
            def mutate(r):
                r['engine']['lrs'].update({'length': 'refused', 'header_depth': depth})
                r['engine']['traverse64']['depth'] = r['engine']['walk']['depth'] = r['engine']['traverse']['depth'] = depth
            return mutate
        self.passing(doctored(deep(1_073_741_792)), 'E1')
        self.failing(doctored(deep(1_073_741_791)), 'E1', 'longest repeated substring')

    def test_the_two_oracles_must_have_run_the_same_set(self):
        self.failing(doctored(lambda r: r['engine'].__setitem__('set_sha256', 'd' * 64)), 'E1', 'different query sets')
        self.failing(doctored(lambda r: r['engine'].__setitem__('oracle_hits_total', 934)), 'E1', 'the two oracles disagree')

    # ---- S2.16b: the four silent skips. A comparison needs its field; a form that lacks the field is a FAIL (or says in a field of its own that the step was not asked for), never a comparison that is not made

    def test_a_form_without_the_lrs_object_fails(self):
        self.failing(doctored(lambda r: r['engine'].pop('lrs')), 'E1', 'no longest repeated substring')

    def test_an_lrs_object_without_its_length_or_its_header_depth_fails(self):
        self.failing(doctored(lambda r: r['engine']['lrs'].pop('length')), 'E1', 'no longest repeated substring')
        self.failing(doctored(lambda r: r['engine']['lrs'].pop('header_depth')), 'E1', 'no longest repeated substring')
        self.failing(doctored(lambda r: r['engine'].__setitem__('lrs', 'missing')), 'E1', 'no longest repeated substring')
        self.failing(doctored(lambda r: r['engine'].__setitem__('lrs', None)), 'E1', 'no longest repeated substring')

    def test_a_form_without_the_header_node_count_fails_where_traverse_or_the_walk_compare_with_it(self):
        # (S2.18: the 64-bit traversal compares with it as well; here it is switched off, as the run can ask for with --traverse64 no, so that the rules of Traverse and of the walk are the ones that fail)
        def off64(r):
            r['engine']['traverse64'].update({'status': 'skipped', 'nodes': None, 'leaves': None, 'depth': None, 'edge_sum': None})
            r['traverse64_requested'] = 'no'

        def without(mutate):
            def go(r):
                off64(r)
                mutate(r)
            return go

        self.failing(doctored(without(lambda r: r['engine'].pop('header_node_count'))), 'E1', 'header_node_count')
        self.failing(doctored(without(lambda r: r['engine'].__setitem__('header_node_count', None))), 'E1', 'header_node_count')
        self.failing(doctored(without(lambda r: r['engine'].__setitem__('header_node_count', 'many'))), 'E1', 'header_node_count')
        # either of the two comparisons needs it: Traverse skipped and the walk full, or the walk sampled and Traverse run
        self.failing(doctored(without(lambda r: (r['engine'].pop('header_node_count'), r['engine']['traverse'].__setitem__('status', 'skipped')))), 'E1', 'header_node_count')
        self.failing(doctored(without(lambda r: (r['engine'].pop('header_node_count'), r['engine']['walk'].update({'mode': 'sample', 'nodes': 7})))), 'E1', 'header_node_count')

    def test_the_header_node_count_is_optional_where_no_comparison_uses_it(self):
        # above 2^31 Traverse is refused by name and a walk over a sampled subtree has no total to compare: nothing needs the count
        # (S2.18: the 64-bit traversal compares its nodes with the header, so it is switched off too, as the run asks for with --traverse64 no)
        def off64(r):
            r['engine']['traverse64'].update({'status': 'skipped', 'nodes': None, 'leaves': None, 'depth': None, 'edge_sum': None})
            r['traverse64_requested'] = 'no'

        def none_needs_it(r):
            r['engine'].pop('header_node_count')
            r['engine']['walk'].update({'mode': 'sample', 'nodes': 7})
            off64(r)
        self.passing(doctored(none_needs_it, n=3_000_000_000), 'E1')
        def skipped_and_sampled(r):
            r['engine'].pop('header_node_count')
            r['engine']['traverse'].__setitem__('status', 'skipped')
            r['engine']['walk'].update({'mode': 'none'})
            off64(r)
        self.passing(doctored(skipped_and_sampled), 'E1')

    def test_a_query_step_that_ran_without_the_hash_of_its_set_or_its_hit_total_fails(self):
        self.failing(doctored(lambda r: r['queries'].pop('set_sha256')), 'E1', 'set_sha256')
        self.failing(doctored(lambda r: r['queries'].__setitem__('set_sha256', '')), 'E1', 'set_sha256')
        self.failing(doctored(lambda r: r['queries'].__setitem__('set_sha256', None)), 'E1', 'set_sha256')
        self.failing(doctored(lambda r: r['queries'].pop('oracle_hits_total')), 'E1', 'oracle_hits_total')
        self.failing(doctored(lambda r: r['queries'].__setitem__('oracle_hits_total', None)), 'E1', 'oracle_hits_total')
        self.failing(doctored(lambda r: r['queries'].__setitem__('oracle_hits_total', 'many')), 'E1', 'oracle_hits_total')

    def test_a_query_step_without_its_status_fails_naming_the_field_also_when_the_hash_of_its_set_is_gone_too(self):
        # S2.17 (carried from S2.16b): the branch of E1 was keyed on queries.status and an absent status read as "the step did not run", so a form that lacked the status AND the hash of the set passed
        def both(r):
            r['queries'].pop('status')
            r['queries'].pop('set_sha256')
        for gate in ('Q1', 'E1'):
            self.failing(doctored(both), gate, 'queries.status')
        self.failing(doctored(lambda r: r['queries'].pop('status')), 'Q1', 'queries.status')
        self.failing(doctored(lambda r: r['queries'].__setitem__('status', None)), 'Q1', 'queries.status')
        self.failing(doctored(lambda r: r['queries'].__setitem__('status', '')), 'Q1', 'queries.status')
        self.failing(doctored(lambda r: (r['queries'].pop('status'), r['queries'].pop('oracle_hits_total'))), 'E1', 'queries.status')

    def test_a_query_step_whose_status_is_there_is_judged_as_before(self):
        # the guard of the test above: every status that the form builder writes (pass, fail, not_run) is still read as it was
        self.passing(doctored(lambda r: r['queries'].__setitem__('status', 'pass')), 'Q1')
        self.incomplete(doctored(lambda r: r['queries'].__setitem__('status', 'not_run')), 'Q1')
        out = self.passing(doctored(lambda r: r.update({'queries': {'status': 'not_run'}, 'queries_requested': False})), 'Q1', tag='N/A')
        self.assertNotIn('queries.status', out)

    def test_an_engine_step_without_the_hash_of_its_set_or_its_hit_total_fails_against_the_s1_step(self):
        self.failing(doctored(lambda r: r['engine'].pop('set_sha256')), 'E1', 'different query sets')
        self.failing(doctored(lambda r: r['engine'].pop('oracle_hits_total')), 'E1', 'the two oracles disagree')

    def test_the_two_oracles_are_not_compared_where_the_query_set_was_switched_off_and_the_line_says_so(self):
        def off(r):
            r['queries'] = {'status': 'not_run'}
            r['queries_requested'] = False
            r['engine'].pop('set_sha256')
            r['engine'].pop('oracle_hits_total')
        out = self.passing(doctored(off), 'E1')
        self.assertIn('not compared with the S1 oracle', [x for x in lines(out, 'PASS') if ' E1 ' in x][0])
        self.assertIn('--queries no', [x for x in lines(out, 'PASS') if ' E1 ' in x][0])

    def test_where_the_query_set_was_asked_for_and_did_not_run_the_run_is_incomplete_and_the_engine_line_says_what_was_not_compared(self):
        def not_run(r):
            r['queries'] = {'status': 'not_run'}
            r['queries_requested'] = True
        code, out = check(doctored(not_run))
        self.assertEqual(code, 3, out)
        self.assertIn('not compared with the S1 oracle', [x for x in lines(out, 'PASS') if ' E1 ' in x][0])

    def test_a_form_without_the_queries_object_is_a_missing_section_and_fails_whatever_the_form_says_about_the_step(self):
        # the object itself is a required section (the gate of the sections, not Q1): a form that drops it fails there, also where it says that the query set was switched off
        self.failing(doctored(lambda r: r.pop('queries')), 'Q', "missing section 'queries'")
        self.failing(doctored(lambda r: (r.pop('queries'), r.__setitem__('queries_requested', False))), 'Q', "missing section 'queries'")
        self.failing(doctored(lambda r: r.__setitem__('queries', None)), 'Q', "missing section 'queries'")

    def test_the_memory_of_the_engine_step_is_reported_and_never_a_fail(self):
        out = self.passing(doctored(lambda r: r['engine'].__setitem__('independent', {'rssanon_peak_mb': 99_999.0})), 'E2')
        self.assertIn('REPORTED', out)
        self.assertEqual(lines(out, 'FAIL'), [])


class WorkTests(Base):
    def test_no_plan_and_no_sample_are_not_applicable(self):
        self.passing(doctored(lambda r: r['work'].update({'plan': {}})), 'W1', tag='N/A')
        self.passing(doctored(lambda r: r['work'].__setitem__('measured_peak_bytes', None)), 'W1', tag='N/A')

    def test_a_pre_flight_that_under_counted_the_disk_fails(self):
        self.failing(doctored(lambda r: r['work'].__setitem__('measured_peak_bytes', 3_000_000_001)), 'W1', 'under-counted')
        self.passing(doctored(lambda r: r['work'].__setitem__('measured_peak_bytes', 3_000_000_000)), 'W1')

    def test_a_plan_far_above_the_measurement_is_reported_from_5_to_the_8(self):
        big = 500_000_000
        out = self.passing(doctored(lambda r: r['work'].update({'measured_peak_bytes': 2_000_000_000}), n=big), 'W2', tag='WARN')
        self.assertIn('REPORTED', out)
        out = self.passing(doctored(lambda r: r['work'].update({'measured_peak_bytes': 2_400_000_000}), n=big))
        self.assertFalse([x for x in lines(out, 'WARN') if ' W2 ' in x], out)
        out = self.passing(doctored(lambda r: r['work'].update({'measured_peak_bytes': 2_000_000_000}), n=499_999_999))
        self.assertFalse([x for x in lines(out, 'WARN') if ' W2 ' in x], out)


class ReferenceTests(Base):
    def test_a_run_equal_to_the_s2_table_passes(self):
        out = self.passing(form(), 'I3', ref2=ref2_text())
        self.assertIn('8 section hashes', out)

    def test_every_part_of_the_reference_is_compared(self):
        self.failing(form(), 'I3', 'container', ref2=ref2_text(container='e' * 64))
        self.failing(form(), 'I3', 'bytes', ref2=ref2_text(nbytes='1325019394'))
        self.failing(form(), 'I3', 'input text', ref2=ref2_text(inp='f' * 64))
        self.failing(form(), 'I3', 'section SA', ref2=ref2_text(sections_={'SA': '9' * 64}))
        self.failing(form(), 'I3', 'section LCP', ref2=ref2_text(sections_={'LCP': '9' * 64}))

    def test_a_run_without_an_entry_is_not_applicable(self):
        self.passing(form(), 'I3', tag='N/A')

    def test_the_core_and_full_entries_are_kept_apart(self):
        self.passing(form(profile='core'), 'I3', tag='N/A', ref2=ref2_text())
        self.passing(form(profile='core'), 'I3', ref2=ref2_text(profile='core'))

    def test_the_libsais_hash_of_the_run_is_compared_with_the_table(self):
        f = doctored(lambda r: r.__setitem__('libsais', libsais()))
        self.passing(f, 'I3', ref2=ref2_text(libsais='1' * 64))
        self.failing(f, 'I3', 'libsais suffix array', ref2=ref2_text(libsais='2' * 64))

    def test_the_two_tables_must_not_disagree(self):
        ref1 = REF1 + f'dna\t{N}\tpsi\t{"9" * 64}\t1325019393\t{INPUT_SHA}\ttest\n'
        self.failing(form(), 'I4', 'disagree', ref1=ref1, ref2=ref2_text())
        ref1 = REF1 + f'dna\t{N}\tpsi\t{CONT_SHA}\t1325019393\t{INPUT_SHA}\ttest\n'
        code, out = check(form(), ref1=ref1, ref2=ref2_text())
        self.assertEqual(code, 0, out)

    def test_the_s1_table_is_still_applied_to_an_s2_run(self):
        ref1 = REF1 + f'dna\t{N}\tpsi\t{"9" * 64}\t1325019393\t{INPUT_SHA}\ttest\n'
        self.failing(form(), 'I1', ref1=ref1)


def libsais(**kw):
    ls = {'exit_code': 0, 'sa_entries': N, 'sa_differing': 0, 'lcp_entries': N, 'lcp_differing': 0, 'container_sa_sha256': '1' * 64, 'libsais_sa_sha256': '1' * 64, 'sa_hashes_equal': True, 'lcp_hashes_equal': True, 'result': 'NO DIFFERENCE'}
    ls.update(kw)
    return ls


class LibsaisTests(Base):
    def test_no_comparison_no_line(self):
        out = self.passing(form())
        self.assertFalse(lines(out, ' L1 ') or [x for x in out.splitlines() if ' L1 ' in x])

    def test_an_equal_comparison_passes(self):
        out = self.passing(doctored(lambda r: r.__setitem__('libsais', libsais())), 'L1')
        self.assertIn('all 100,000,000 entries', out)

    def test_every_difference_is_a_fail(self):
        for kw, text in ((dict(sa_differing=1), '1 SA'), (dict(lcp_differing=2), '2 LCP'), (dict(exit_code=1), 'exit code'), (dict(sa_entries=N - 1), 'covered'),
                         (dict(lcp_entries=5), 'covered'), (dict(sa_hashes_equal=False), 'SHA-256'), (dict(lcp_hashes_equal=False), 'SHA-256')):
            with self.subTest(kw=kw):
                self.failing(doctored(lambda r: r.__setitem__('libsais', libsais(**kw))), 'L1', text)


def fasta(**kw):
    fa = {'name': 'genome.fa', 'bytes': 101_666_671, 'record_table_requested': True,
          'docmap': {'present': True, 'records': 25, 'expected_records': 25, 'equal': True, 'first_difference': None}, 'twin': None}
    fa.update(kw)
    return fa


def as_fasta(r, **kw):
    r['input_kind'] = 'fasta'
    r['fasta'] = fasta(**kw)
    r['sections']['minor'] = 1


class FastaTests(Base):
    def test_a_clean_fasta_run_passes(self):
        out = self.passing(doctored(as_fasta), 'F1')
        self.assertIn('25 record(s)', out)
        self.assertIn('no twin', out)

    def test_a_text_run_has_no_fasta_line(self):
        out = self.passing(form())
        self.assertFalse([x for x in out.splitlines() if ' F1 ' in x])

    def test_the_record_table_must_equal_the_fasta(self):
        self.failing(doctored(lambda r: as_fasta(r, docmap={'present': True, 'records': 24, 'expected_records': 25, 'equal': False, 'first_difference': '24 records in the container, 25 in the FASTA'})), 'F1', '24 records')
        self.failing(doctored(lambda r: as_fasta(r, docmap=None)), 'F1', 'was not compared')
        self.failing(doctored(lambda r: as_fasta(r, docmap={'present': False, 'records': 0, 'expected_records': 25, 'equal': False, 'first_difference': None})), 'F1', 'no DOCMAP')

    def test_a_container_with_a_record_table_is_format_one_point_one(self):
        def old(r):
            as_fasta(r)
            r['sections']['minor'] = 0
        self.failing(doctored(old), 'F1', 'format 1.0')

    def test_without_a_record_table_there_is_no_docmap_and_the_format_is_one_point_zero(self):
        def nrt(r, present=False, minor=0):
            as_fasta(r, record_table_requested=False, docmap={'present': present, 'records': 0, 'expected_records': 25, 'equal': False, 'first_difference': None})
            r['sections']['minor'] = minor
        self.passing(doctored(nrt), 'F1')
        self.failing(doctored(lambda r: nrt(r, present=True)), 'F1', 'although --no-record-table')
        self.failing(doctored(lambda r: nrt(r, minor=1)), 'F1', 'format 1.1 without')

    def test_the_twin_every_section_but_docmap_must_equal(self):
        def with_twin(r, **kw):
            same = {i['name']: i['sha256'] for i in r['sections']['items']}
            same.update(kw)
            as_fasta(r, twin={'container_sha256': CONT_SHA, 'bytes': 1, 'sections': {**same, 'DOCMAP': 'x' * 64}})
        self.passing(doctored(with_twin), 'F1')
        self.failing(doctored(lambda r: with_twin(r, SA='7' * 64)), 'F1', 'section SA')
        # BUILD_INFO is the same bytes with and without a record table (S2.11, ruling 8)
        self.failing(doctored(lambda r: with_twin(r, BUILD_INFO='7' * 64)), 'F1', 'section BUILD_INFO')

    def test_without_a_record_table_the_container_must_equal_the_twin_byte_for_byte(self):
        def nrt(r, twin_sha):
            as_fasta(r, record_table_requested=False, docmap={'present': False, 'records': 0, 'expected_records': 1, 'equal': False, 'first_difference': None},
                     twin={'container_sha256': twin_sha, 'bytes': 1, 'sections': {i['name']: i['sha256'] for i in r['sections']['items']}})
            r['sections']['minor'] = 0
        self.passing(doctored(lambda r: nrt(r, CONT_SHA)), 'F1')
        self.failing(doctored(lambda r: nrt(r, 'd' * 64)), 'F1', 'byte for byte')
        # with a record table the containers differ (the header, the table), and that is no fault
        def with_table(r):
            as_fasta(r, twin={'container_sha256': 'd' * 64, 'bytes': 1, 'sections': {i['name']: i['sha256'] for i in r['sections']['items']}})
        self.passing(doctored(with_table), 'F1')


class FastaIdentityTests(Base):
    def two_runs(self, requested_b, sha_b):
        f = form()
        a = f['runs']['dna-n100000000']
        as_fasta(a)
        b = copy.deepcopy(a)
        b['fasta']['record_table_requested'] = requested_b
        b['container']['sha256'] = sha_b
        f['runs']['dna-n100000000-b'] = b
        return f

    def test_a_container_with_and_one_without_a_record_table_are_not_each_others_reference(self):
        code, out = check(self.two_runs(False, 'd' * 64), '--run', 'dna-n100000000')
        self.assertEqual([x for x in lines(out, 'FAIL') if ' I1 ' in x], [], out)

    def test_two_containers_of_the_same_fasta_and_the_same_options_must_be_equal(self):
        code, out = check(self.two_runs(True, 'd' * 64), '--run', 'dna-n100000000')
        self.assertEqual(code, 1, out)
        self.assertTrue([x for x in lines(out, 'FAIL') if ' I1 ' in x], out)
        code, out = check(self.two_runs(True, CONT_SHA), '--run', 'dna-n100000000')
        self.assertEqual([x for x in lines(out, 'FAIL') if ' I1 ' in x], [], out)


class PerfCellTests(Base):
    def pc(self, median=1.0, n=60, null=1.0, host=True):
        return {'cell': 'prot_1m:mem:4', 'operation': 'locate', 'head': 'abc', 's1_head': '56456a72', 'procs_requested': n,
                'ab': {'median': median, 'q25': 0.99, 'q75': 1.01, 'min': 0.9, 'max': 1.1, 'n': n}, 'null': {'median': null, 'q25': 0.99, 'q75': 1.01, 'min': 0.9, 'max': 1.1, 'n': n} if null is not None else None,
                'host': {'cpu_name': 'CPU', 'cpu_model': '1', 'stepping': '2', 'l3': '32 MiB'} if host else {}}

    def with_pc(self, **kw):
        f = form()
        f['perf_cell'] = self.pc(**kw)
        return f

    def test_no_figure_no_line_unless_required(self):
        out = self.passing(form())
        self.assertFalse([x for x in out.splitlines() if ' PC1 ' in x])
        code, out = check(form(), '--require-perf-cell')
        self.assertEqual(code, 3, out)

    def test_the_figure_is_printed_with_its_null_and_host(self):
        out = self.passing(self.with_pc(), 'PC1')
        self.assertIn('prot_1m:mem:4', out)
        self.assertIn('model 1 stepping 2 L3 32 MiB', out)

    def test_a_figure_below_097_over_30_processes_is_a_warn_never_a_fail(self):
        out = self.passing(self.with_pc(median=0.95), 'PC1', tag='WARN')
        self.assertIn('below 0.97', out)
        out = self.passing(self.with_pc(median=0.95, n=3), 'PC1')
        self.assertIn('fewer than 30', out)
        self.passing(self.with_pc(median=0.97), 'PC1')

    def test_thirty_processes_are_enough_for_the_warning_and_twenty_nine_are_not(self):
        out = self.passing(self.with_pc(median=0.95, n=30), 'PC1', tag='WARN')
        self.assertIn('below 0.97', out)
        out = self.passing(self.with_pc(median=0.95, n=29), 'PC1')
        self.assertIn('fewer than 30', out)

    def test_a_null_off_its_band_or_missing_is_a_warn(self):
        self.passing(self.with_pc(null=1.04), 'PC1', tag='WARN')
        self.passing(self.with_pc(null=0.96), 'PC1', tag='WARN')
        self.passing(self.with_pc(null=1.03), 'PC1')
        self.passing(self.with_pc(null=0.97), 'PC1')
        self.passing(self.with_pc(null=None), 'PC1', tag='WARN')


class ReportedNeverFails(Base):
    def test_everything_reported_can_be_absurd_and_the_result_is_still_pass(self):
        f = form(n=500_000_000)
        r = f['runs']['dna-n100000000']
        r['structure']['independent'] = {'rssanon_peak_mb': 50_000.0}
        r['engine']['independent'] = {'rssanon_peak_mb': 50_000.0}
        r['work']['measured_peak_bytes'] = 1_000_000_000
        f['perf_cell'] = PerfCellTests().pc(median=0.5, null=2.0)
        code, out = check(f)
        self.assertEqual(code, 0, out)
        self.assertIn('RESULT: PASS', out)
        self.assertEqual(sorted(x.split()[1] for x in lines(out, 'WARN')), ['PC1', 'R3', 'W2'], out)

    def test_every_gated_item_fails_a_form_that_is_otherwise_clean(self):
        faults = {
            'R1': lambda r: r['rss'].__setitem__('in_process_peak_mb', 321.0),
            'R2': lambda r: r['rss'].__setitem__('external_peak_mb', 321.0),
            'B1': lambda r: r['build'].__setitem__('exit_code', 1),
            'V1': lambda r: r['verify']['checks'].__setitem__('child', 'fail'),
            'C1': lambda r: r['sections'].__setitem__('status', 'fail'),
            'S2': lambda r: r['structure'].__setitem__('status', 'fail'),
            'Q1': lambda r: r['queries'].__setitem__('sa_mismatches', 1),
            'E1': lambda r: r['engine'].__setitem__('mismatches_total', 1),
            'W1': lambda r: r['work'].__setitem__('measured_peak_bytes', 4_000_000_000),
        }
        for gate, fault in faults.items():
            with self.subTest(gate=gate):
                self.failing(doctored(fault), gate)

    def test_the_gates_option_prints_the_gated_and_the_reported_lists(self):
        p = subprocess.run([sys.executable, '-I', CHECK, '--gates'], capture_output=True, text=True)
        self.assertEqual(p.returncode, 0)
        for text in ('STRUCTURE_LIMIT_N = 68719476736', 'CONTAINER4_LIMIT_N = 4294967292', 'FACADE_LIMIT_N = 2147483590', 'ENGINE_MIN_TOTAL = 1500', 'PLAN_SLACK = 1.25', 'PERF_CELL_MIN = 0.97', 'RSSANON_GATE_MB = 320',
                     'S2 GATED', 'S2 REPORTED', 'R3 RssAnon of the Structure level', 'PC1 the figure of perf-cell'):
            self.assertIn(text, p.stdout)
        gated = [x for x in p.stdout.splitlines() if x.startswith('S2 GATED')][0]
        for gate in ('R1', 'R2', 'E1', 'S2', 'C1', 'W1', 'I3'):
            self.assertIn(gate, gated.split())
        for reported in ('R3', 'E2', 'PC1'):
            self.assertNotIn(reported, gated.split())


class ResumeTests(Base):
    """S2.17: a run whose Resume was on and that took more than one attempt (a kill, then the same command again): every attempt after the first must report what the resume found (state_found, yes or no) and kept (skipped, a list of
    stages, possibly empty); a form that lacks it FAILs naming the field, a form that has it PASSes with a line that says what was kept. A run with one attempt, or with Resume off, has no such line."""

    @staticmethod
    def killed(first_exit=137):
        return {'exit_code': first_exit, 'total_s': None, 'wall_s': 12.0, 'skipped': None, 'state_found': None, 'rssanon_in_process_mb': None, 'rssanon_external_mb': 150.0, 'samples': 100}

    @staticmethod
    def second(**kw):
        a = {'exit_code': 0, 'total_s': 9.0, 'wall_s': 9.5, 'skipped': 'packed,sa', 'state_found': 'yes', 'rssanon_in_process_mb': 152.0, 'rssanon_external_mb': 153.0, 'samples': 90}
        a.update(kw)
        return a

    def resumed(self, *later, resume=True, fasta=False):
        def mutate(r):
            r['resume'] = resume
            r['build']['attempts'] = [self.killed(), *later]
            if fasta:
                as_fasta(r)
        return doctored(mutate)

    def lines_of(self, out, tag='PASS'):
        return [x for x in lines(out, tag) if ' R4 ' in x]

    def test_a_resumed_attempt_that_reports_what_it_found_and_kept_passes_and_says_so(self):
        out = self.passing(self.resumed(self.second()), 'R4')
        line = self.lines_of(out)[0]
        self.assertIn('attempt 2', line)
        self.assertIn('packed,sa', line)

    def test_an_attempt_that_found_no_state_after_a_kill_before_the_first_checkpoint_is_a_pass(self):
        out = self.passing(self.resumed(self.second(skipped='', state_found='no')), 'R4')
        self.assertIn('no state', self.lines_of(out)[0])

    def test_a_state_that_was_found_and_could_not_be_used_keeps_nothing_and_passes(self):
        out = self.passing(self.resumed(self.second(skipped='', state_found='yes')), 'R4')
        self.assertIn('kept nothing', self.lines_of(out)[0])

    def test_every_attempt_after_the_first_is_judged(self):
        three = self.resumed(self.second(skipped='packed', state_found='yes'), self.second(skipped='packed,sa,lcp', state_found='yes'))
        out = self.passing(three, 'R4')
        self.assertIn('attempt 3', self.lines_of(out)[0])
        self.failing(self.resumed(self.second(), self.second(state_found=None)), 'R4', 'attempt 3')

    def test_a_form_whose_resumed_attempt_lacks_what_the_resume_reports_fails_naming_the_field(self):
        for field in ('skipped', 'state_found'):
            gone = self.second()
            gone.pop(field)
            self.failing(self.resumed(gone), 'R4', field)
            self.failing(self.resumed(self.second(**{field: None})), 'R4', field)
        self.failing(self.resumed(self.second(state_found='')), 'R4', 'state_found')
        self.failing(self.resumed(self.second(state_found='maybe')), 'R4', 'state_found')
        self.failing(self.resumed(self.second(skipped=5)), 'R4', 'skipped')

    def test_every_stage_that_a_build_records_is_a_name_that_may_be_kept(self):
        for kept in ('packed', 'packed,ranks', 'packed,sa', 'packed,sa,lcp', 'packed,sa,lcp,bwt', 'packed,sa,lcp,psi', 'packed,ranks,sa,lcp'):
            out = self.passing(self.resumed(self.second(skipped=kept)), 'R4')
            self.assertIn(kept, self.lines_of(out)[0], kept)

    def test_a_kept_stage_that_the_builder_has_no_name_for_fails(self):
        self.failing(self.resumed(self.second(skipped='packed,weird')), 'R4', 'weird')
        self.failing(self.resumed(self.second(skipped='sa,packed')), 'R4', 'order')
        self.failing(self.resumed(self.second(skipped='packed,packed')), 'R4', 'order')
        self.failing(self.resumed(self.second(skipped='packed,sa', state_found='no')), 'R4', 'no state')

    def test_an_attempt_that_ended_before_it_could_report_is_not_judged_and_the_one_that_finished_is(self):
        # a kill, a refusal (exit code 5) and a full disk (3) print no state_found: only the attempts that finished are asked for it
        for code in (137, 5, 3):
            out = self.passing(self.resumed(self.killed(code), self.second()), 'R4')
            line = self.lines_of(out)[0]
            self.assertIn(f'attempt 2 ended with exit code {code}', line)
            self.assertIn('attempt 3 found the state', line)
        self.failing(self.resumed(self.killed(), self.second(state_found=None)), 'R4', 'attempt 3')

    def test_a_run_of_one_attempt_or_without_resume_has_no_such_line(self):
        out = self.passing(form())
        self.assertFalse(self.lines_of(out), out)
        self.assertFalse(self.lines_of(self.passing(self.resumed(self.second(), resume=False))), 'Resume was off: nothing is judged')
        one = doctored(lambda r: r.__setitem__('resume', True))
        self.assertFalse(self.lines_of(self.passing(one)), 'a run that took one attempt had nothing to resume')

    def test_the_gate_is_the_same_for_a_fasta_run(self):
        out = self.passing(self.resumed(self.second(), fasta=True), 'R4')
        self.assertTrue(self.lines_of(out))
        gone = self.second()
        gone.pop('state_found')
        self.failing(self.resumed(gone, fasta=True), 'R4', 'state_found')


class FunctionTests(unittest.TestCase):
    """the pure functions of the S2 block, imported"""

    @classmethod
    def setUpClass(cls):
        spec = importlib.util.spec_from_file_location('s1b_check_under_test', CHECK)
        cls.m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.m)

    def test_the_scratch_bound_is_12_bytes_a_symbol_and_14_above_two_to_the_32_minus_4(self):
        m = self.m
        self.assertEqual(m.structure_scratch_bound(1000), 12_000 + 64_000_000)
        self.assertEqual(m.structure_scratch_bound(m.CONTAINER4_LIMIT_N), 12 * m.CONTAINER4_LIMIT_N + 64_000_000)
        self.assertEqual(m.structure_scratch_bound(m.CONTAINER4_LIMIT_N + 1), 14 * (m.CONTAINER4_LIMIT_N + 1) + 64_000_000)

    def test_the_memory_model_of_the_structure_level(self):
        m = self.m
        self.assertAlmostEqual(m.structure_rss_model_mb(3_000_000_000), (375_000_000 + 900_000_000 + 100_000_000) / 1e6)
        self.assertAlmostEqual(m.structure_rss_model_mb(0), 100.0)

    def test_required_sections_depend_on_the_stage_and_the_reader(self):
        m = self.m
        self.assertEqual(m.required_sections({}, None), ('input', 'build', 'rss', 'container', 'verify', 'structure', 'queries'))
        self.assertEqual(m.required_sections({'reader': 'yes'}, {}), ('input', 'build', 'rss', 'container', 'verify', 'structure', 'queries', 'sections', 'engine'))
        self.assertEqual(m.required_sections({'reader': 'no'}, {}), ('input', 'build', 'rss', 'container', 'verify', 'structure', 'queries', 'sections'))

    def test_the_s2_table_is_read_by_key_and_item(self):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, 't.tsv')
            with open(path, 'w') as fh:
                fh.write(ref2_text(libsais='1' * 64))
            t = self.m.load_reference_s2(path)
            row = t[('dna', str(N), 'full')]
            self.assertEqual(row['container'], (CONT_SHA, '1325019393'))
            self.assertEqual(row['input'], INPUT_SHA)
            self.assertEqual(len(row['sections']), 8)
            self.assertEqual(row['sa_libsais'], '1' * 64)
            self.assertEqual(self.m.load_reference_s2(os.path.join(d, 'missing.tsv')), {})
            with open(path, 'w') as fh:
                fh.write(HEAD2 + 'dna\t1\n\n')
            self.assertEqual(self.m.load_reference_s2(path), {})
            with open(path, 'w') as fh:
                fh.write(HEAD2 + f'dna\t{N}\tfull\tcontainer\t{CONT_SHA}\t77\n')
            self.assertEqual(self.m.load_reference_s2(path)[('dna', str(N), 'full')]['container'], (CONT_SHA, '77'), 'a row without the note column is read')

    def test_conflicts_between_the_tables_are_found_by_key(self):
        m = self.m
        s2 = {('dna', '5', 'full'): {'container': ('a' * 64, '1'), 'sections': {}}, ('dna', '5', 'core'): {'container': ('b' * 64, '1'), 'sections': {}}}
        s1 = {'dna:5:psi': {'container_sha256': 'a' * 64}, 'dna:5:nopsi': {'container_sha256': 'c' * 64}}
        self.assertEqual(m.table_conflicts(s1, s2), [('dna', '5', 'core', 'c' * 64, 'b' * 64)])
        self.assertEqual(m.table_conflicts({}, s2), [])


if __name__ == '__main__':
    unittest.main(verbosity=1)
