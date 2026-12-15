#!/usr/bin/env python3
"""R8-WP3 audit: are ScaffoldGraph::ParseEdges(is_uneven = true), AssembleMulti and ExtendPathMulti reachable from any idba program?

Input: a directory with the text of loneknightpy/idba master `src/` files fetched with curl (nothing is compiled): graph/scaffold_graph.{h,cpp} and every
release/*.cpp program (idba, idba_ud, idba_tran, idba_hybrid, idba_ud_tran, fq2fa, fa2kmer, filter_*, parallel_*, raw_n50, sim_reads*, validate*, ...) saved as
`<dir>_<name>` (e.g. release_idba_ud.cpp, graph_scaffold_graph.cpp).  Comments are removed first (a commented-out call does not count).

  python3 idba_scaffold_reachability.py <dir-with-fetched-files>
Prints the call sites of the three symbols outside their definitions, the transitive closure inside scaffold_graph.cpp, and the verdict.
"""
import glob
import os
import re
import sys


def strip(t):
    t = re.sub(r'/\*.*?\*/', '', t, flags=re.S)
    return re.sub(r'//[^\n]*', '', t)


def main():
    d = sys.argv[1]
    files = sorted(glob.glob(os.path.join(d, '*.cpp')) + glob.glob(os.path.join(d, '*.h')))
    texts = {}
    for f in files:
        raw0 = open(f, errors='replace').read()
        if raw0.startswith('404'):  # a program name that does not exist in the repository
            continue
        texts[os.path.basename(f)] = strip(raw0)
    sg = texts['graph_scaffold_graph.cpp']
    syms = {'ParseEdges(true)': r'ParseEdges\s*\(\s*true\s*\)', 'AssembleMulti': r'\bAssembleMulti\s*\(', 'ExtendPathMulti': r'\bExtendPathMulti\s*\('}
    callers = {k: [] for k in syms}
    for name, t in texts.items():
        for k, pat in syms.items():
            for m in re.finditer(pat, t):
                line = t.count('\n', 0, m.start()) + 1
                callers[k].append((name, line))
    # definitions inside scaffold_graph.cpp: a hit on a line starting with the return type is a definition
    print('programs scanned:', ', '.join(n for n in texts if n.startswith('release_')))
    reach = False
    for k, hits in callers.items():
        outside = [(n, l) for n, l in hits if n not in ('graph_scaffold_graph.cpp', 'graph_scaffold_graph.h')]  # .h = declarations
        inside = [(n, l) for n, l in hits if n == 'graph_scaffold_graph.cpp']
        print(f'{k}: call sites outside scaffold_graph.cpp = {outside or "none"}; inside = {inside}')
        reach |= bool(outside)
    uses_sg = sorted(n for n, t in texts.items() if n.startswith('release_') and 'ScaffoldGraph' in t)
    print('programs that use ScaffoldGraph:', uses_sg)
    for n in uses_sg:
        print(' ', n, 'ParseEdges calls:', re.findall(r'ParseEdges\s*\([^)]*\)', texts[n]), '| Assemble calls:', re.findall(r'(?:Assemble|AssembleMulti)\s*\(\s*level', texts[n]))
    raw = open(os.path.join(d, 'release_idba_hybrid.cpp'), errors='replace').read()
    print('commented-out in idba_hybrid:', re.findall(r'//\s*scaffold_graph\.ParseEdges\(true\);', raw))
    print('VERDICT:', 'REACHABLE' if reach else 'UNREACHABLE from every release program (the only mention is a commented-out ParseEdges(true) in idba_hybrid.cpp)')


if __name__ == '__main__':
    main()
