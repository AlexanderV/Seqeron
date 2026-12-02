#!/usr/bin/env python3
"""Tests of check_deep_workflow.py as they stand after work package S2.8 (the CI of S2.2 is closed): no job of the deep workflow has `continue-on-error` (the job `large` had it until the last two red Large tests turned green),
the stale comment that nine Large tests are red by design is gone, and the list of the Large tests that are red by design (large_expected_red.txt) has no row. The checker is run on the committed workflow and on copies of it with the line put back.
`python3 -m unittest discover -s <this directory> -p "test_*.py"`."""
import os
import re
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, *[os.pardir] * 5))
WORKFLOW = os.path.join(ROOT, ".github", "workflows", "suffix-tree-deep.yml")
EXPECTED_RED = os.path.join(HERE, "large_expected_red.txt")


def run_checker(path):
    p = subprocess.run([sys.executable, os.path.join(HERE, "check_deep_workflow.py"), path], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


class ContinueOnError(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.dir.cleanup)
        with open(WORKFLOW, encoding="utf-8") as f:
            self.text = f.read()

    def variant(self, text):
        path = os.path.join(self.dir.name, "wf.yml")
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        return run_checker(path)

    def test_the_committed_workflow_passes(self):
        rc, out = run_checker(WORKFLOW)
        self.assertEqual(rc, 0, out)
        self.assertIn("all checks hold", out)

    def test_the_large_job_has_no_continue_on_error(self):
        self.assertNotRegex(self.text, r"(?m)^\s*continue-on-error\s*:", "the workflow has no continue-on-error line at all")

    def test_continue_on_error_true_on_the_large_job_is_refused(self):
        patched = self.text.replace("    timeout-minutes: 60        # about 30 s", "    continue-on-error: true\n    timeout-minutes: 60        # about 30 s", 1)
        self.assertNotEqual(patched, self.text, "the anchor of the test exists in the workflow")
        rc, out = self.variant(patched)
        self.assertEqual(rc, 1, out)
        self.assertRegex(out, r"large: continue-on-error is True")

    def test_continue_on_error_false_is_refused_too_the_rule_is_absence(self):
        patched = self.text.replace("    timeout-minutes: 60        # about 30 s", "    continue-on-error: false\n    timeout-minutes: 60        # about 30 s", 1)
        rc, out = self.variant(patched)
        self.assertEqual(rc, 1, out)
        self.assertRegex(out, r"large: continue-on-error is False")

    def test_continue_on_error_on_another_job_is_refused(self):
        patched = re.sub(r"(?m)^(  checked:\n)", r"\1    continue-on-error: true\n", self.text, count=1)
        self.assertNotEqual(patched, self.text, "the job `checked` exists")
        rc, out = self.variant(patched)
        self.assertEqual(rc, 1, out)
        self.assertRegex(out, r"checked: continue-on-error is True")

    def test_the_stale_comment_about_nine_red_tests_is_refused(self):
        patched = self.text.replace("    # No Large test is red by design any more:", "    # 9 of the Large tests are RED BY DESIGN until S2.8, and no Large test is red by design any more:", 1)
        self.assertNotEqual(patched, self.text)
        rc, out = self.variant(patched)
        self.assertEqual(rc, 1, out)
        self.assertIn("9 of the Large tests", out)


class ExpectedRedList(unittest.TestCase):
    def test_the_list_of_the_tests_that_are_red_by_design_has_no_row(self):
        with open(EXPECTED_RED, encoding="utf-8") as f:
            rows = [line for line in f.read().splitlines() if line.strip() and not line.lstrip().startswith("#")]
        self.assertEqual(rows, [], "S2.8 emptied the list: the last two red Large tests (the Structure level) are green")

    def test_the_list_keeps_its_header_comment(self):
        with open(EXPECTED_RED, encoding="utf-8") as f:
            header = [line for line in f.read().splitlines() if line.startswith("#")]
        self.assertGreaterEqual(len(header), 4)
        self.assertTrue(any("Columns (TAB)" in line for line in header))


if __name__ == "__main__":
    unittest.main()
