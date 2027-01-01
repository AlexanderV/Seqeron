#!/usr/bin/env python3
"""Recomputes the expected values of the transcription corpora for their stored inputs (B10 R49: the oracles now follow IDBA's
hash-table order and strand). Inputs and case selection are unchanged. Usage: idba_regenerate_expected.py <TestData/Assembly>"""
import gzip, json, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import idba_oracle as B
import idba_contig_graph_oracle as A
import idba_scaffold_oracle as S


def plain(c):
    c2 = dict(c)
    c2['correct'] = False
    c2['firstHash'] = False
    return B.multik(c2)


def hashgraph(c):
    c['exp'] = B.multik(c)


def ops(c):
    c['exp'] = A.graph_ops(c)


def pipeline(c):
    r = A.idba_run(c)
    c['exp'], c['trace'] = r['final'], r['trace']


def pipeline_ud(c):
    r = S.idba_ud(c)
    c['exp'] = r['final']
    if 'scaffold' in r:
        c['expScaffold'] = r['scaffold']


for name, update in (('idba_hashgraph_oracle', hashgraph), ('idba_contig_graph_ops_oracle', ops),
                     ('idba_contig_graph_pipeline_oracle', pipeline), ('idba_pipeline_ud_oracle', pipeline_ud)):
    path = os.path.join(sys.argv[1], name + '.jsonl.gz')
    rows = [json.loads(line) for line in gzip.open(path, 'rt')]
    changed = 0
    for c in rows:
        before = json.dumps(c, sort_keys=True)
        update(c)
        changed += json.dumps(c, sort_keys=True) != before
    with open(path, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as z:
        for c in rows:
            z.write((json.dumps(c) + '\n').encode())
    print(name, len(rows), 'rows,', changed, 'changed')
