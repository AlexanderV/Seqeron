#!/usr/bin/env python3
"""Regression tests of scripts/docs/sync_mcp_tool_docs.py (R15-9c, B09 WP110b): "0 stale" must not be printable when a server was not read or a document has no parameter rows.
No dotnet needed (synthetic dumps and documents):   python3 scripts/docs/test_sync_mcp_tool_docs.py
"""
import importlib.util
import json
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sync_mcp_tool_docs', os.path.join(HERE, 'sync_mcp_tool_docs.py'))
sync = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sync)


def tool(server, name, params=()):
    return {'server': server, 'name': name, 'description': 'd', 'method': 'C.M',
            'parameters': [{'name': p, 'clr': 'System.String', 'json': 'string', 'hasDefault': False, 'required': True, 'description': 'x'} for p in params]}


class DumpCoverage(unittest.TestCase):
    def test_default_selection_covers_every_owned_server(self):
        # the servers read without --server include every owned server (EmbossSequenceFormats was skipped before R15-9c) and each is known to the dump
        for key in sync.OWNED_SERVERS:
            self.assertIn(key, sync.DEFAULT_SERVERS, key)
            self.assertIn(key, sync.SERVER_NAMES, key)
        self.assertIn('embosssequenceformats', sync.DEFAULT_SERVERS)
        self.assertEqual(len(sync.DEFAULT_SERVERS), len(set(sync.DEFAULT_SERVERS)))

    def test_a_server_without_a_tool_in_the_dump_is_a_problem(self):
        with tempfile.TemporaryDirectory() as d:
            problems = sync.dump_problems([tool('Alignment', 'a')], ['alignment', 'embosssequenceformats'], d)
            self.assertEqual(1, len(problems))
            self.assertIn('embosssequenceformats', problems[0])

    def test_a_document_of_an_owned_server_without_a_tool_is_a_problem(self):
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, 'embosssequenceformats'))
            for n in ('extractalign', 'gone'):
                open(os.path.join(d, 'embosssequenceformats', n + '.mcp.json'), 'w').write('{}')
            problems = sync.dump_problems([tool('EmbossSequenceFormats', 'extractalign')], ['embosssequenceformats'], d)
            self.assertEqual(1, len(problems))
            self.assertIn('gone', problems[0])

    def test_complete_dump_has_no_problem(self):
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, 'embosssequenceformats'))
            open(os.path.join(d, 'embosssequenceformats', 'extractalign.mcp.json'), 'w').write('{}')
            self.assertEqual([], sync.dump_problems([tool('EmbossSequenceFormats', 'extractalign')], ['embosssequenceformats'], d))


class MarkdownRows(unittest.TestCase):
    def md(self, body):
        d = tempfile.mkdtemp()
        p = os.path.join(d, 't.md')
        open(p, 'w', encoding='utf-8', newline='').write(body)
        return p

    def doc(self, params):
        return {'description': 'd', 'inputSchema': {'type': 'object', 'properties': {p: {'type': 'string', 'description': 'x'} for p in params}, 'required': list(params)}}

    def test_missing_parameter_row_is_restored(self):
        t = tool('X', 't', ['a', 'b'])
        p = self.md('# t\n\nd\n\n## Input Schema\n\n| Parameter | Type | Required | Description |\n|---|---|---|---|\n| `a` | string | Yes | x |\n\n## Output Schema\n')
        old, new = sync.update_md(p, self.doc(['a', 'b']), t, 'd')
        self.assertNotEqual(old, new)
        self.assertIn('| `b` |', new)

    def test_document_without_input_schema_table_for_a_tool_with_parameters_is_an_error(self):
        t = tool('X', 't', ['a'])
        p = self.md('# t\n\nd\n\n## Output Schema\n')
        with self.assertRaises(ValueError):
            sync.update_md(p, self.doc(['a']), t, 'd')

    def test_tool_without_parameters_needs_no_table(self):
        t = tool('X', 't', [])
        p = self.md('# t\n\nd\n\n## Output Schema\n')
        old, new = sync.update_md(p, self.doc([]), t, 'd')
        self.assertEqual(old, new)


if __name__ == '__main__':
    unittest.main()
