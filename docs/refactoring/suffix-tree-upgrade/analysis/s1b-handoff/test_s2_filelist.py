#!/usr/bin/env python3
"""Tests of the offline check of the image's file list s2_filelist.py (work package S2.16): on a scratch repository that has the shape of this package (a Dockerfile with two targets, an allow-list, scripts that use their neighbours and a file of
a sibling directory) the check passes; and each fault that would break the image build, or make a script fail inside the image, is refused with the NAME of the file: a COPY of a path that does not exist, a file that the allow-list removes
(a plain pattern, a directory, a later pattern that wins over a `!`), a file a script uses that is not tracked, a file of a sibling directory that no COPY puts at the place where the script looks for it, a published project that is missing, a missing entry
point, no chmod. At the head of the real repository the check passes (this is the row H7).
usage: python3 -I test_s2_filelist.py"""
import importlib.util
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('s2_filelist', os.path.join(HERE, 's2_filelist.py'))
FL = importlib.util.module_from_spec(spec)
spec.loader.exec_module(FL)

PKG = 'analysis/s1b-handoff'
DOCKERFILE = '''# syntax=docker/dockerfile:1
FROM sdk AS chain-build
WORKDIR /chain
COPY . .
RUN rm -f /chain/Directory.Packages.props \\
 && for proj in apps/Bench/Bench.csproj apps/Gate/Gate.csproj; do \\
      dotnet publish "$proj" -o "/out/$(basename "$(dirname "$proj")")" || exit 1; \\
    done

FROM runtime AS chain
COPY --from=chain-build /out/Bench /opt/s1b/bin/bench
COPY analysis/s1b-handoff /opt/s1b/analysis/s1b-handoff
COPY analysis/e8/e8lib.sh /opt/s1b/analysis/e8/e8lib.sh
COPY analysis/gen/gen.py /opt/s1b/analysis/gen/gen.py
RUN chmod +x /opt/s1b/analysis/s1b-handoff/*.sh
ENTRYPOINT ["/opt/s1b/analysis/s1b-handoff/s2.sh"]

FROM sdk AS full
WORKDIR /src
COPY . .
RUN mkdir -p /opt/s1b/analysis/e8 /opt/s1b/analysis/gen \\
 && cp /src/analysis/gen/gen.py /opt/s1b/analysis/gen/gen.py \\
 && cp -r /src/analysis/s1b-handoff /opt/s1b/analysis/s1b-handoff \\
 && cp /src/analysis/e8/e8lib.sh /opt/s1b/analysis/e8/e8lib.sh \\
 && chmod +x /opt/s1b/analysis/s1b-handoff/*.sh
ENTRYPOINT ["/opt/s1b/analysis/s1b-handoff/s2.sh"]
'''
IGNORE = '''*
!apps/Bench
!apps/Gate
!analysis/s1b-handoff
!analysis/e8
!analysis/gen
**/bin
**/obj
analysis/e8/results
'''
FILES = {
    f'{PKG}/Dockerfile': DOCKERFILE,
    f'{PKG}/Dockerfile.dockerignore': IGNORE,
    f'{PKG}/s2.sh': '#!/bin/bash\nHERE=$(cd "$(dirname "$0")" && pwd)\n. "$HERE/lib.sh"\nsource "$HERE/step.sh"\npython3 "$HERE/tool.py"\n',
    f'{PKG}/lib.sh': '#!/bin/bash\nS1B_HERE=x\nE8_DIR=${E8_DIR:-$S1B_HERE/../e8}\n. "$E8_DIR/e8lib.sh"\n',
    f'{PKG}/step.sh': '#!/bin/bash\necho "$HERE/table.tsv"\n',
    f'{PKG}/table.tsv': 'a\tb\n',
    f'{PKG}/tool.py': "import os\nHERE = os.path.dirname(os.path.abspath(__file__))\np = os.path.join(HERE, '..', 'gen', 'gen.py')\nq = os.path.join(HERE, 'table.tsv')\n",
    f'{PKG}/s1b-docker.sh': '#!/bin/bash\nHERE=$(cd "$(dirname "$0")" && pwd)\nROOT=$(cd "$HERE/../.." && pwd)\nDOCKERFILE=analysis/s1b-handoff/Dockerfile\n',
    f'{PKG}/selftest_x.sh': '#!/bin/bash\nHERE=x\n. "$HERE/../em/not_in_the_image.py"\n',
    'analysis/e8/e8lib.sh': '#!/bin/bash\n',
    'analysis/gen/gen.py': 'x = 1\n',
    'apps/Bench/Bench.csproj': '<Project/>\n',
    'apps/Gate/Gate.csproj': '<Project/>\n',
    'apps/Bench/Program.cs': 'class P {}\n',
}


def make_repo(root, files=None):
    for rel, text in (files or FILES).items():
        path = os.path.join(root, rel)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, 'w') as fh:
            fh.write(text)
    subprocess.run(['git', 'init', '-q', root], check=True)
    subprocess.run(['git', '-C', root, 'add', '-A'], check=True)


def run(root, **kw):
    return FL.check(root, kw.get('package_dir', PKG), f'{PKG}/Dockerfile', f'{PKG}/Dockerfile.dockerignore')


class OfflineCheck(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.root = self._tmp.name

    def tearDown(self):
        self._tmp.cleanup()

    def edit(self, rel, fn):
        path = os.path.join(self.root, rel)
        with open(path) as fh:
            text = fh.read()
        with open(path, 'w') as fh:
            fh.write(fn(text))
        subprocess.run(['git', '-C', self.root, 'add', '-A'], check=True)

    def named(self, problems, text):
        hit = [p for p in problems if text in p]
        self.assertTrue(hit, f'{text!r} not named in {problems}')

    def test_a_package_that_has_everything_is_accepted(self):
        make_repo(self.root)
        problems, facts = run(self.root)
        self.assertEqual(problems, [])
        self.assertGreater(facts['used_files'], 3)
        self.assertEqual(facts['published_projects'], 2)
        self.assertEqual(facts['image_targets'], 2)

    def test_a_script_that_names_a_file_that_is_not_in_the_repository_is_refused_by_name(self):
        make_repo(self.root)
        self.edit(f'{PKG}/s2.sh', lambda t: t + '. "$HERE/missing_helper.sh"\n')
        problems, _ = run(self.root)
        self.named(problems, 'missing_helper.sh')
        self.named(problems, 'not tracked')

    def test_a_file_that_exists_but_is_not_tracked_by_git_is_missing(self):
        make_repo(self.root)
        with open(os.path.join(self.root, PKG, 'extra.sh'), 'w') as fh:
            fh.write('#!/bin/bash\n')
        self.edit(f'{PKG}/s2.sh', lambda t: t + '. "$HERE/extra.sh"\n')
        subprocess.run(['git', '-C', self.root, 'reset', '-q', '--', f'{PKG}/extra.sh'], check=True)
        problems, _ = run(self.root)
        self.named(problems, 'extra.sh')

    def test_a_copy_of_a_path_that_does_not_exist_is_refused(self):
        make_repo(self.root)
        self.edit(f'{PKG}/Dockerfile', lambda t: t.replace('COPY analysis/e8/e8lib.sh', 'COPY analysis/e8/gone.sh'))
        problems, _ = run(self.root)
        self.named(problems, "COPY of 'analysis/e8/gone.sh'")
        self.named(problems, 'no such file')

    def test_a_file_that_the_allow_list_removes_is_refused(self):
        make_repo(self.root)
        self.edit(f'{PKG}/Dockerfile.dockerignore', lambda t: t + f'{PKG}/table.tsv\n')
        problems, _ = run(self.root)
        self.named(problems, 'table.tsv')
        self.named(problems, 'removes')

    def test_a_directory_that_the_allow_list_does_not_let_in_is_refused(self):
        make_repo(self.root)
        self.edit(f'{PKG}/Dockerfile.dockerignore', lambda t: t.replace('!analysis/e8\n', ''))
        problems, _ = run(self.root)
        self.named(problems, "COPY of 'analysis/e8/e8lib.sh'")
        self.named(problems, 'e8lib.sh')

    def test_a_later_pattern_wins_over_a_re_inclusion(self):
        make_repo(self.root)
        self.edit(f'{PKG}/Dockerfile.dockerignore', lambda t: t + '!analysis/e8/e8lib.sh\n**/e8lib.sh\n')
        problems, _ = run(self.root)
        self.named(problems, 'e8lib.sh')

    def test_a_file_of_a_sibling_directory_must_be_copied_to_where_the_script_looks_for_it(self):
        make_repo(self.root)
        self.edit(f'{PKG}/Dockerfile', lambda t: t.replace('COPY analysis/e8/e8lib.sh /opt/s1b/analysis/e8/e8lib.sh', 'COPY analysis/e8/e8lib.sh /opt/s1b/e8lib.sh'))
        problems, _ = run(self.root)
        self.named(problems, '/opt/s1b/analysis/e8/e8lib.sh')
        self.named(problems, 'target chain')

    def test_a_file_that_a_python_script_joins_from_a_sibling_directory_must_be_in_the_image(self):
        make_repo(self.root)
        self.edit(f'{PKG}/Dockerfile', lambda t: t.replace('COPY analysis/gen/gen.py /opt/s1b/analysis/gen/gen.py\n', ''))
        problems, _ = run(self.root)
        self.named(problems, "tool.py uses '../gen/gen.py'")
        self.named(problems, 'target chain')
        self.assertFalse([p for p in problems if 'target full' in p], 'the full target puts it there with cp')

    def test_a_published_project_that_is_missing_or_dropped_is_refused(self):
        make_repo(self.root)
        self.edit(f'{PKG}/Dockerfile', lambda t: t.replace('apps/Gate/Gate.csproj', 'apps/Nope/Nope.csproj'))
        problems, _ = run(self.root)
        self.named(problems, "'apps/Nope/Nope.csproj'")
        make_repo_again = self.edit
        make_repo_again(f'{PKG}/Dockerfile', lambda t: t.replace('apps/Nope/Nope.csproj', 'apps/Gate/Gate.csproj'))
        self.edit(f'{PKG}/Dockerfile.dockerignore', lambda t: t.replace('!apps/Gate\n', ''))
        problems, _ = run(self.root)
        self.named(problems, "'apps/Gate/Gate.csproj'")
        self.named(problems, 'removes')

    def test_the_entry_point_and_the_executable_bit_are_checked(self):
        make_repo(self.root)
        self.edit(f'{PKG}/Dockerfile', lambda t: t.replace('ENTRYPOINT ["/opt/s1b/analysis/s1b-handoff/s2.sh"]\n\nFROM', 'ENTRYPOINT ["/opt/s1b/analysis/s1b-handoff/nope.sh"]\n\nFROM'))
        problems, _ = run(self.root)
        self.named(problems, 'ENTRYPOINT /opt/s1b/analysis/s1b-handoff/nope.sh')
        self.edit(f'{PKG}/Dockerfile', lambda t: t.replace('RUN chmod +x /opt/s1b/analysis/s1b-handoff/*.sh\n', ''))
        problems, _ = run(self.root)
        self.named(problems, 'executable')

    def test_the_wrapper_must_name_a_tracked_dockerfile(self):
        make_repo(self.root)
        self.edit(f'{PKG}/s1b-docker.sh', lambda t: t.replace('analysis/s1b-handoff/Dockerfile', 'analysis/s1b-handoff/Nope'))
        problems, _ = run(self.root)
        self.named(problems, 'analysis/s1b-handoff/Nope')

    def test_scripts_that_never_run_in_the_image_do_not_count(self):
        make_repo(self.root)
        problems, facts = run(self.root)
        self.assertEqual(problems, [])
        self.assertNotIn('not_in_the_image', ' '.join(problems))

    def test_a_package_file_that_the_allow_list_drops_is_named_even_if_no_script_uses_it(self):
        make_repo(self.root)
        self.edit(f'{PKG}/helper.py', lambda t: t) if os.path.exists(os.path.join(self.root, PKG, 'helper.py')) else None
        with open(os.path.join(self.root, PKG, 'helper.py'), 'w') as fh:
            fh.write('x = 1\n')
        subprocess.run(['git', '-C', self.root, 'add', '-A'], check=True)
        self.edit(f'{PKG}/Dockerfile.dockerignore', lambda t: t + f'{PKG}/helper.py\n')
        problems, _ = run(self.root)
        self.named(problems, "the package file 'helper.py'")

    def test_a_dockerfile_that_ends_in_a_continuation_line_is_read(self):
        stages = FL.parse_dockerfile('FROM x AS a\nCOPY a b \\')
        self.assertEqual(stages[0]['copies'], [(['a'], '/b', None)])

    def test_without_git_the_checker_says_so(self):
        from unittest import mock
        import io
        import contextlib
        out = io.StringIO()
        with mock.patch.object(FL.subprocess, 'run', lambda *a, **k: subprocess.CompletedProcess(a[0], 128, '', 'not a git repository')), contextlib.redirect_stdout(out):
            self.assertEqual(FL.main([]), 2)
        self.assertIn('needs the repository checkout', out.getvalue())
        with tempfile.TemporaryDirectory() as d:
            import shutil
            shutil.copy(os.path.join(HERE, 's2_filelist.py'), d)
            p = subprocess.run([sys.executable, '-I', os.path.join(d, 's2_filelist.py')], capture_output=True, text=True)
            self.assertEqual(p.returncode, 2)

    def test_no_dockerfile_is_a_refusal(self):
        make_repo(self.root)
        problems, _ = FL.check(self.root, PKG, f'{PKG}/NoDockerfile', f'{PKG}/Dockerfile.dockerignore')
        self.assertTrue(problems and 'NoDockerfile' in problems[0])

    def test_the_command_line_prints_the_numbers_and_the_result(self):
        make_repo(self.root)
        cmd = [sys.executable, '-I', os.path.join(HERE, 's2_filelist.py'), '--root', self.root, '--package-dir', PKG]
        p = subprocess.run(cmd, capture_output=True, text=True)
        self.assertIn('RESULT: OK', p.stdout)
        self.assertRegex(p.stdout, r'\d+ tracked files, \d+ in the build context, \d+ COPY sources')
        self.assertEqual(p.returncode, 0, p.stdout)
        self.edit(f'{PKG}/Dockerfile.dockerignore', lambda t: t + f'{PKG}/table.tsv\n')
        p = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(p.returncode, 3)
        self.assertIn('MISSING', p.stdout)
        self.assertIn('table.tsv', p.stdout)
        self.assertEqual(subprocess.run(cmd[:3] + ['--bogus'], capture_output=True, text=True).returncode, 2)


class Pieces(unittest.TestCase):
    def test_the_ignore_rules_are_those_of_the_docker_client(self):
        pats = FL.load_patterns('*\n!apps\n!docs/a\n**/obj\ndocs/a/r/*.txt\n# comment\n\n')
        ex = lambda p: FL.excluded(p, pats)  # noqa: E731
        self.assertTrue(ex('README.md'))
        self.assertFalse(ex('apps/x/Program.cs'))
        self.assertTrue(ex('apps/x/obj/y.dll'))
        self.assertFalse(ex('docs/a/b.py'))
        self.assertTrue(ex('docs/other/b.py'))
        self.assertTrue(ex('docs/a/r/z.txt'))
        self.assertFalse(ex('docs/a/r/z.tsv'))

    def test_a_dockerfile_is_parsed_with_continuations_and_workdir(self):
        stages = FL.parse_dockerfile(DOCKERFILE)
        self.assertEqual([s['name'] for s in stages], ['chain-build', 'chain', 'full'])
        self.assertEqual(stages[0]['publish'], ['apps/Bench/Bench.csproj', 'apps/Gate/Gate.csproj'])
        self.assertEqual(stages[0]['copies'], [(['.'], '/chain', None)])
        self.assertEqual(stages[1]['copies'][0], (['/out/Bench'], '/opt/s1b/bin/bench', 'chain-build'))
        self.assertEqual(stages[2]['copies'], [(['.'], '/src', None)])
        self.assertIn(('/src/analysis/s1b-handoff', '/opt/s1b/analysis/s1b-handoff'), stages[2]['cps'])
        self.assertEqual(stages[1]['entrypoint'], '/opt/s1b/analysis/s1b-handoff/s2.sh')
        self.assertTrue(any('*.sh' in c for c in stages[1]['chmod']))

    def test_a_double_star_at_the_end_of_a_pattern_crosses_directories(self):
        rx = FL.glob_re('a/**')
        self.assertTrue(rx.match('a/b/c/d.txt'))
        self.assertFalse(rx.match('b/a/c'))
        self.assertTrue(FL.glob_re('**/obj').match('x/y/obj'))
        self.assertTrue(FL.glob_re('**/obj').match('obj'))

    def test_matching_of_copy_sources(self):
        tracked = ['a/b.txt', 'a/c/d.txt', 'e.txt', 'ab/f.txt']
        self.assertEqual(FL.matches('a', tracked), ['a/b.txt', 'a/c/d.txt'])
        self.assertEqual(FL.matches('e.txt', tracked), ['e.txt'])
        self.assertEqual(FL.matches('.', tracked), tracked)
        self.assertEqual(sorted(FL.matches('a/*.txt', tracked)), ['a/b.txt'])

    def test_the_references_of_the_scripts_are_found(self):
        used = FL.used_files({'x.sh': '. "$HERE/a.sh"\nsource "$S1B_HERE/b.py"\n. "$E8_DIR/e8lib.sh"\ncd "$HERE/../../../.."\n', 'y.py': "os.path.join(HERE, '..', 'bench', 'gen', 'gen_inputs.py')\nos.path.join(HERE, 'ref.tsv')\n",
                              'selftest_z.sh': '. "$HERE/skipped.sh"\n', 'test_t.py': "os.path.join(HERE, 'skipped.py')\n", 's2_filelist.py': "os.path.join(HERE, 'skipped2.py')\n"})
        self.assertEqual(sorted(used), ['../bench/gen/gen_inputs.py', '../e8/e8lib.sh', 'a.sh', 'b.py', 'ref.tsv'])

    def test_a_fallback_path_next_to_the_script_is_dropped_when_the_sibling_one_is_named(self):
        used = FL.used_files({'g.py': "for cand in (os.path.join(HERE, '..', 'bench', 'gen', 'gen_inputs.py'), os.path.join(HERE, 'gen_inputs.py')):\n    pass\n"})
        self.assertEqual(sorted(used), ['../bench/gen/gen_inputs.py'])


@unittest.skipUnless(subprocess.run(['git', '-C', HERE, 'rev-parse', '--show-toplevel'], capture_output=True).returncode == 0, 'needs the repository checkout')
class TheRealRepository(unittest.TestCase):
    def test_the_package_of_the_head_passes(self):
        p = subprocess.run([sys.executable, '-I', os.path.join(HERE, 's2_filelist.py')], capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stdout)
        self.assertIn('RESULT: OK', p.stdout)

    def test_the_static_closure_of_the_projects_passes_too(self):
        p = subprocess.run([sys.executable, '-I', os.path.join(HERE, 's2_filelist.py'), '--closure'], capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stdout)
        self.assertIn('static closure', p.stdout)

    # S2.16b: `s2.sh filelist` ran s2_filelist.py without --closure, while the wrapper's `filelist` (s1b-docker.sh) runs it with it: a source file of a published project that the ignore list removes was seen by the wrapper and not by the step

    def test_the_step_filelist_of_s2_sh_runs_the_closure_as_the_wrapper_does(self):
        p = subprocess.run(['bash', os.path.join(HERE, 's2.sh'), 'filelist'], capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        self.assertIn('static closure (analysis/e8/check_docker_context.py --static-only): ok', p.stdout)
        self.assertIn('RESULT: OK', p.stdout)

    def test_the_step_and_the_wrapper_make_the_same_call_to_the_file_list_check(self):
        with open(os.path.join(HERE, 's2.sh')) as fh:
            step = [x for x in fh.read().splitlines() if x.startswith('cmd_filelist()')]
        with open(os.path.join(HERE, 's1b-docker.sh')) as fh:
            wrapper = [x for x in fh.read().splitlines() if x.lstrip().startswith('filelist)')]
        self.assertEqual(len(step), 1)
        self.assertEqual(len(wrapper), 1)
        self.assertIn('--closure', step[0], step[0])
        self.assertIn('--closure', wrapper[0], wrapper[0])


if __name__ == '__main__':
    unittest.main(verbosity=1)
