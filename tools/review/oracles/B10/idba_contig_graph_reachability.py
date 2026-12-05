#!/usr/bin/env python3
"""R6-WP2 audit: which ContigGraph methods are reachable from idba_ud, and are they all ported?

Input: a directory with the text of loneknightpy/idba master `src/` (graph/contig_graph.cpp, release/idba_ud.cpp, assembly/local_assembler.cpp, graph/scaffold_graph.cpp,
assembly/assembly_utility.cpp) fetched with curl (nothing is compiled).  Reachability = the ContigGraph method is called from idba_ud.cpp / local_assembler.cpp /
scaffold_graph.cpp / assembly_utility.cpp, or from another reachable ContigGraph method (transitive closure over calls inside contig_graph.cpp).

  python3 idba_contig_graph_reachability.py <idba-src-dir>
"""
import re, sys

PORTED = {  # SequenceAssembler.IdbaContigGraph.cs (IdbaContigGraph) + IdbaLocalAssembler.cs
    'Initialize', 'RefreshEdges', 'RefreshVertices', 'Refresh', 'MergeSimplePaths', 'Assemble', 'Trim', 'RemoveDeadEnd', 'RemoveBubble', 'MergeSimilarPath',
    'RemoveLowCoverage', 'RemoveLocalLowCoverage', 'LocalCoverage', 'LocalCoverageSingle', 'IterateCoverage', 'IterateLocalCoverage', 'GetContigs',
    'GetSimilarity', 'ClearStatus', 'BuildBeginKmerMap',
}


def main():
    root = sys.argv[1]
    cg = open(root + '/graph/contig_graph.cpp').read()
    methods = sorted(set(re.findall(r'ContigGraph::(\w+)\(', cg)) - {'ContigGraph'})
    # body of each method for the transitive closure
    bodies = {}
    for m in methods:
        starts = [x.start() for x in re.finditer(r'\n[\w:<>&\* ]+ ContigGraph::' + m + r'\(', cg)]
        text = ''
        for st in starts:
            end = cg.find('\n}\n', st)
            text += cg[st:end]
        bodies[m] = text
    roots = ''
    for f in ('release/idba_ud.cpp', 'assembly/local_assembler.cpp', 'graph/scaffold_graph.cpp', 'assembly/assembly_utility.cpp'):
        txt = open(root + '/' + f).read()
        txt = re.sub(r'//.*', '', txt)  # commented-out calls do not count
        txt = re.sub(r'/\*.*?\*/', '', txt, flags=re.S)
        roots += txt
    reach = set(m for m in methods if re.search(r'contig_graph\w*(\.|->)' + m + r'\(|ContigGraph\b.*\b' + m + r'\(', roots))
    changed = True
    while changed:
        changed = False
        for m in list(reach):
            body = re.sub(r'//.*', '', bodies[m])
            for n in methods:
                if n not in reach and re.search(r'\b' + n + r'\(', body):
                    reach.add(n)
                    changed = True
    print('methods in contig_graph.cpp:', len(methods))
    print('reachable from idba_ud:', sorted(reach))
    print('reachable and NOT ported:', sorted(reach - PORTED))
    print('unreachable:', sorted(set(methods) - reach))
    return 1 if reach - PORTED else 0


if __name__ == '__main__':
    sys.exit(main())
